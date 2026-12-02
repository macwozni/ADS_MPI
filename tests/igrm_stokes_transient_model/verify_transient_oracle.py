#!/usr/bin/env python3
"""Independent basis-and-integral oracle for transient 3D iGRM Stokes.

The oracle deliberately does not import or call the production ADS assembler or
solver.  It constructs the one-element degree-4 trial and degree-5 test bases
as Bernstein polynomials, integrates every one-dimensional matrix and every
three-dimensional load with Gauss quadrature, and solves the tiny directional
iGRM saddle systems with a local dense Gaussian eliminator.

With ``--dump`` it compares every production coefficient snapshot, including
all velocity and pressure-correction substeps.  Without a dump it still checks
the complete two-step evolution and runs mutation probes for the couplings,
Gram, time level, and previous state.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import itertools
import math
from pathlib import Path
from typing import Callable, Iterable, Sequence


Vector = list[float]
Matrix = list[list[float]]

TRIAL_DEGREE = 4
TEST_DEGREE = 5
TRIAL_SIZE = TRIAL_DEGREE + 1
TEST_SIZE = TEST_DEGREE + 1
DT = 0.05
STEPS = 2
NU = 1.0
COEFFICIENT_TOLERANCE = 2.0e-8
FIELD_TOLERANCE = 5.0e-9
EXPECTED_COEFFICIENT_FIELD_COUNT = 23


def max_abs(values: Iterable[float]) -> float:
    return max((abs(value) for value in values), default=0.0)


def vector_delta(left: Sequence[float], right: Sequence[float]) -> float:
    if len(left) != len(right):
        raise AssertionError(f"vector sizes differ: {len(left)} != {len(right)}")
    return max_abs(a - b for a, b in zip(left, right))


def solve_dense(matrix: Matrix, rhs: Sequence[float]) -> Vector:
    """Solve a tiny dense system by Gaussian elimination with pivoting."""
    n = len(rhs)
    if len(matrix) != n or any(len(row) != n for row in matrix):
        raise ValueError("dense oracle matrix must be square")
    work = [row[:] + [float(value)] for row, value in zip(matrix, rhs)]
    scale = max((abs(value) for row in matrix for value in row), default=1.0)
    threshold = max(1.0, scale)*2.0e-14

    for column in range(n):
        pivot = max(range(column, n), key=lambda row: abs(work[row][column]))
        if abs(work[pivot][column]) <= threshold:
            raise ValueError("singular dense oracle matrix")
        work[column], work[pivot] = work[pivot], work[column]
        diagonal = work[column][column]
        for entry in range(column, n + 1):
            work[column][entry] /= diagonal
        for row in range(n):
            if row == column:
                continue
            factor = work[row][column]
            if factor == 0.0:
                continue
            for entry in range(column, n + 1):
                work[row][entry] -= factor*work[column][entry]
    return [work[row][n] for row in range(n)]


def gauss_legendre(count: int) -> tuple[Vector, Vector]:
    """Gauss-Legendre rule mapped independently from [-1,1] to [0,1]."""
    points = [0.0]*count
    weights = [0.0]*count
    half = (count + 1)//2
    for i in range(half):
        root = math.cos(math.pi*(i + 0.75)/(count + 0.5))
        for _ in range(100):
            p0 = 1.0
            p1 = root
            for degree in range(2, count + 1):
                p0, p1 = p1, (
                    (2*degree - 1)*root*p1 - (degree - 1)*p0
                )/degree
            derivative = count*(root*p1 - p0)/(root*root - 1.0)
            update = p1/derivative
            root -= update
            if abs(update) < 2.0e-16:
                break
        weight = 2.0/((1.0 - root*root)*derivative*derivative)
        points[i] = 0.5*(1.0 - root)
        points[count - 1 - i] = 0.5*(1.0 + root)
        weights[i] = 0.5*weight
        weights[count - 1 - i] = 0.5*weight
    return points, weights


def bernstein_values(degree: int, x: float) -> Vector:
    return [
        math.comb(degree, index)*x**index*(1.0 - x)**(degree - index)
        for index in range(degree + 1)
    ]


def bernstein_derivatives(degree: int, x: float) -> Vector:
    lower = bernstein_values(degree - 1, x)
    result = []
    for index in range(degree + 1):
        left = lower[index - 1] if index > 0 else 0.0
        right = lower[index] if index < degree else 0.0
        result.append(degree*(left - right))
    return result


def matrix_sum(left: Matrix, right: Matrix, scale: float) -> Matrix:
    return [
        [a + scale*b for a, b in zip(left_row, right_row)]
        for left_row, right_row in zip(left, right)
    ]


def integrate_matrix(
    row_degree: int, column_degree: int, row_derivative: int,
    column_derivative: int, points: Sequence[float], weights: Sequence[float],
) -> Matrix:
    rows = row_degree + 1
    columns = column_degree + 1
    matrix = [[0.0]*columns for _ in range(rows)]
    for point, weight in zip(points, weights):
        row_basis = (
            bernstein_derivatives(row_degree, point)
            if row_derivative else bernstein_values(row_degree, point)
        )
        column_basis = (
            bernstein_derivatives(column_degree, point)
            if column_derivative else bernstein_values(column_degree, point)
        )
        for row in range(rows):
            for column in range(columns):
                matrix[row][column] += weight*row_basis[row]*column_basis[column]
    return matrix


def flat_index(indices: Sequence[int], dims: Sequence[int]) -> int:
    x, y, z = indices
    return x + dims[0]*(y + dims[1]*z)


def index_tuples(dims: Sequence[int]) -> Iterable[tuple[int, int, int]]:
    return itertools.product(range(dims[0]), range(dims[1]), range(dims[2]))


def apply_axis_matrix(
    values: Sequence[float], dims: Sequence[int], axis: int, matrix: Matrix,
) -> tuple[Vector, list[int]]:
    input_size = dims[axis]
    if any(len(row) != input_size for row in matrix):
        raise ValueError("axis matrix/input dimension mismatch")
    output_dims = list(dims)
    output_dims[axis] = len(matrix)
    output = [0.0]*math.prod(output_dims)
    for output_index in index_tuples(output_dims):
        row = output_index[axis]
        total = 0.0
        for column in range(input_size):
            input_index = list(output_index)
            input_index[axis] = column
            total += matrix[row][column]*values[flat_index(input_index, dims)]
        output[flat_index(output_index, output_dims)] = total
    return output, output_dims


def solve_axis(
    values: Sequence[float], dims: Sequence[int], axis: int, matrix: Matrix,
) -> Vector:
    if len(matrix) != dims[axis]:
        raise ValueError("axis solve dimension mismatch")
    output = list(values)
    other_axes = [candidate for candidate in range(3) if candidate != axis]
    ranges = [range(dims[candidate]) for candidate in other_axes]
    for transverse in itertools.product(*ranges):
        coordinate = [0, 0, 0]
        coordinate[other_axes[0]] = transverse[0]
        coordinate[other_axes[1]] = transverse[1]
        line = []
        for active in range(dims[axis]):
            coordinate[axis] = active
            line.append(values[flat_index(coordinate, dims)])
        solution = solve_dense(matrix, line)
        for active, value in enumerate(solution):
            coordinate[axis] = active
            output[flat_index(coordinate, dims)] = value
    return output


def constrain_matrix(matrix: Matrix, fixed: Sequence[int]) -> Matrix:
    result = [row[:] for row in matrix]
    for index in fixed:
        for column in range(len(result)):
            result[index][column] = 0.0
        for row in range(len(result)):
            result[row][index] = 0.0
        result[index][index] = 1.0
    return result


def zero_boundary(values: Vector, dims: Sequence[int]) -> None:
    for indices in index_tuples(dims):
        if any(index == 0 or index == dims[axis] - 1
               for axis, index in enumerate(indices)):
            values[flat_index(indices, dims)] = 0.0


def profile(x: float) -> float:
    return x*x*(1.0 - x)*(1.0 - x)


def profile_d1(x: float) -> float:
    return 2.0*x - 6.0*x*x + 4.0*x*x*x


def profile_d2(x: float) -> float:
    return 2.0 - 12.0*x + 12.0*x*x


def profile_d3(x: float) -> float:
    return -12.0 + 24.0*x


def exact_velocity(point: Sequence[float], time: float) -> Vector:
    a = [profile(value) for value in point]
    d = [profile_d1(value) for value in point]
    decay = math.exp(-time)
    return [
        decay*a[0]*(3.0*d[1]*a[2] - 2.0*a[1]*d[2]),
        decay*a[1]*(a[0]*d[2] - 3.0*d[0]*a[2]),
        decay*a[2]*(2.0*d[0]*a[1] - a[0]*d[1]),
    ]


def exact_velocity_laplacian(point: Sequence[float], time: float) -> Vector:
    a = [profile(value) for value in point]
    d = [profile_d1(value) for value in point]
    dd = [profile_d2(value) for value in point]
    ddd = [profile_d3(value) for value in point]
    decay = math.exp(-time)
    first = (
        3.0*(dd[0]*d[1]*a[2] + a[0]*ddd[1]*a[2] + a[0]*d[1]*dd[2])
        - 2.0*(dd[0]*a[1]*d[2] + a[0]*dd[1]*d[2] + a[0]*a[1]*ddd[2])
    )
    second = (
        dd[0]*a[1]*d[2] + a[0]*dd[1]*d[2] + a[0]*a[1]*ddd[2]
        - 3.0*(ddd[0]*a[1]*a[2] + d[0]*dd[1]*a[2] + d[0]*a[1]*dd[2])
    )
    third = (
        2.0*(ddd[0]*a[1]*a[2] + d[0]*dd[1]*a[2] + d[0]*a[1]*dd[2])
        - (dd[0]*d[1]*a[2] + a[0]*ddd[1]*a[2] + a[0]*d[1]*dd[2])
    )
    return [decay*first, decay*second, decay*third]


def exact_pressure(point: Sequence[float], time: float) -> float:
    x = point[0]
    return math.exp(-time)*(x*(1.0 - x) - 1.0/6.0)


def exact_pressure_gradient(point: Sequence[float], time: float) -> Vector:
    return [math.exp(-time)*(1.0 - 2.0*point[0]), 0.0, 0.0]


def body_force(point: Sequence[float], time: float) -> Vector:
    velocity = exact_velocity(point, time)
    laplacian = exact_velocity_laplacian(point, time)
    pressure_gradient = exact_pressure_gradient(point, time)
    return [
        -velocity[component] - NU*laplacian[component]
        + pressure_gradient[component]
        for component in range(3)
    ]


@dataclass(frozen=True)
class Mutation:
    pressure_scale: float = 1.0
    divergence_scale: float = 1.0
    velocity_gram_mass_only: bool = False
    source_at_old_time: bool = False
    stale_second_step: bool = False


class ProjectionOracle:
    def __init__(self, mutation: Mutation = Mutation()) -> None:
        self.mutation = mutation
        self.points, self.weights = gauss_legendre(7)
        self.trial_values = [
            bernstein_values(TRIAL_DEGREE, point) for point in self.points
        ]
        self.trial_derivatives = [
            bernstein_derivatives(TRIAL_DEGREE, point) for point in self.points
        ]
        self.test_values = [
            bernstein_values(TEST_DEGREE, point) for point in self.points
        ]
        self.test_derivatives = [
            bernstein_derivatives(TEST_DEGREE, point) for point in self.points
        ]
        self.mass_trial = integrate_matrix(
            TRIAL_DEGREE, TRIAL_DEGREE, 0, 0, self.points, self.weights
        )
        self.stiffness_trial = integrate_matrix(
            TRIAL_DEGREE, TRIAL_DEGREE, 1, 1, self.points, self.weights
        )
        self.mass_test = integrate_matrix(
            TEST_DEGREE, TEST_DEGREE, 0, 0, self.points, self.weights
        )
        self.stiffness_test = integrate_matrix(
            TEST_DEGREE, TEST_DEGREE, 1, 1, self.points, self.weights
        )
        self.mass_mixed = integrate_matrix(
            TEST_DEGREE, TRIAL_DEGREE, 0, 0, self.points, self.weights
        )
        self.stiffness_mixed = integrate_matrix(
            TEST_DEGREE, TRIAL_DEGREE, 1, 1, self.points, self.weights
        )
        self.mass_trial_dirichlet = constrain_matrix(
            self.mass_trial, (0, TRIAL_SIZE - 1)
        )

    def basis(self, degree: int, q: int, derivative: bool) -> Vector:
        if degree == TRIAL_DEGREE:
            return self.trial_derivatives[q] if derivative else self.trial_values[q]
        if degree == TEST_DEGREE:
            return self.test_derivatives[q] if derivative else self.test_values[q]
        raise ValueError("unexpected oracle degree")

    def evaluate(
        self, coefficients: Sequence[float], point: Sequence[float],
        derivatives: Sequence[int] = (0, 0, 0),
    ) -> float:
        basis = []
        for axis in range(3):
            basis.append(
                bernstein_derivatives(TRIAL_DEGREE, point[axis])
                if derivatives[axis] else
                bernstein_values(TRIAL_DEGREE, point[axis])
            )
        dims = [TRIAL_SIZE]*3
        return math.fsum(
            coefficients[flat_index(indices, dims)]
            * basis[0][indices[0]]*basis[1][indices[1]]*basis[2][indices[2]]
            for indices in index_tuples(dims)
        )

    def evaluate_at_quadrature(
        self, coefficients: Sequence[float], q: Sequence[int],
        derivatives: Sequence[int] = (0, 0, 0),
    ) -> float:
        basis = [
            self.trial_derivatives[q[axis]] if derivatives[axis]
            else self.trial_values[q[axis]]
            for axis in range(3)
        ]
        dims = [TRIAL_SIZE]*3
        return math.fsum(
            coefficients[flat_index(indices, dims)]
            * basis[0][indices[0]]*basis[1][indices[1]]*basis[2][indices[2]]
            for indices in index_tuples(dims)
        )

    def project(self, function: Callable[[Sequence[float]], float]) -> Vector:
        dims = [TRIAL_SIZE]*3
        load = [0.0]*math.prod(dims)
        for q in index_tuples([len(self.points)]*3):
            point = [self.points[q[axis]] for axis in range(3)]
            weight = math.prod(self.weights[q[axis]] for axis in range(3))
            value = function(point)
            for indices in index_tuples(dims):
                basis = math.prod(
                    self.trial_values[q[axis]][indices[axis]] for axis in range(3)
                )
                load[flat_index(indices, dims)] += weight*value*basis
        result = load
        for axis in range(3):
            result = solve_axis(result, dims, axis, self.mass_trial)
        return result

    def mixed_basis_product(
        self, active_axis: int, indices: Sequence[int], q: Sequence[int],
        derivative_axis: int | None = None,
    ) -> float:
        product = 1.0
        for axis in range(3):
            degree = TEST_DEGREE if axis == active_axis else TRIAL_DEGREE
            derivative = axis == derivative_axis
            product *= self.basis(degree, q[axis], derivative)[indices[axis]]
        return product

    def velocity_load(
        self, active_axis: int, component: int, old: Sequence[float],
        predictor: Sequence[float], source_time: float,
    ) -> tuple[Vector, list[int]]:
        dims = [TRIAL_SIZE]*3
        dims[active_axis] = TEST_SIZE
        load = [0.0]*math.prod(dims)
        for q in index_tuples([len(self.points)]*3):
            point = [self.points[q[axis]] for axis in range(3)]
            weight = math.prod(self.weights[q[axis]] for axis in range(3))
            gradient = [
                self.evaluate_at_quadrature(
                    old, q, tuple(1 if axis == direction else 0 for axis in range(3))
                )
                for direction in range(3)
            ]
            mixed = self.evaluate_at_quadrature(old, q, (1, 1, 1))
            predicted_pressure = self.evaluate_at_quadrature(predictor, q)
            force = body_force(point, source_time)[component]
            for indices in index_tuples(dims):
                if any(index == 0 or index == dims[axis] - 1
                       for axis, index in enumerate(indices)):
                    continue
                value = self.mixed_basis_product(active_axis, indices, q)
                test_gradient = [
                    self.mixed_basis_product(
                        active_axis, indices, q, derivative_axis=direction
                    )
                    for direction in range(3)
                ]
                xyz = math.prod(
                    self.basis(
                        TEST_DEGREE if axis == active_axis else TRIAL_DEGREE,
                        q[axis], True,
                    )[indices[axis]]
                    for axis in range(3)
                )
                integrand = DT*(
                    force*value
                    + self.mutation.pressure_scale*predicted_pressure
                    * test_gradient[component]
                    - NU*math.fsum(a*b for a, b in zip(gradient, test_gradient))
                ) - 0.25*DT**3*NU**3*mixed*xyz
                load[flat_index(indices, dims)] += weight*integrand
        return load, dims

    def divergence_load(
        self, active_axis: int, velocity: Sequence[Sequence[float]],
    ) -> tuple[Vector, list[int]]:
        dims = [TRIAL_SIZE]*3
        dims[active_axis] = TEST_SIZE
        load = [0.0]*math.prod(dims)
        for q in index_tuples([len(self.points)]*3):
            weight = math.prod(self.weights[q[axis]] for axis in range(3))
            divergence = math.fsum(
                self.evaluate_at_quadrature(
                    velocity[component], q,
                    tuple(1 if axis == component else 0 for axis in range(3)),
                )
                for component in range(3)
            )
            for indices in index_tuples(dims):
                value = self.mixed_basis_product(active_axis, indices, q)
                load[flat_index(indices, dims)] += (
                    -self.mutation.divergence_scale*weight*divergence*value/DT
                )
        return load, dims

    def mass_load(
        self, coefficients: Sequence[float], active_axis: int,
        impose_boundary: bool,
    ) -> tuple[Vector, list[int]]:
        result = list(coefficients)
        dims = [TRIAL_SIZE]*3
        for axis in range(3):
            matrix = self.mass_mixed if axis == active_axis else self.mass_trial
            result, dims = apply_axis_matrix(result, dims, axis, matrix)
        if impose_boundary:
            zero_boundary(result, dims)
        return result, dims

    def directional_stage(
        self, load: Sequence[float], load_dims: Sequence[int], active_axis: int,
        coefficient: float, impose_boundary: bool, gram_mass_only: bool = False,
    ) -> Vector:
        expected_dims = [TRIAL_SIZE]*3
        expected_dims[active_axis] = TEST_SIZE
        if list(load_dims) != expected_dims:
            raise ValueError("mixed load dimensions do not match active direction")

        operator = matrix_sum(self.mass_mixed, self.stiffness_mixed, coefficient)
        gram_coefficient = 0.0 if gram_mass_only else coefficient
        gram = matrix_sum(self.mass_test, self.stiffness_test, gram_coefficient)
        size = TEST_SIZE + TRIAL_SIZE
        saddle = [[0.0]*size for _ in range(size)]
        for row in range(TEST_SIZE):
            for column in range(TEST_SIZE):
                saddle[row][column] = gram[row][column]
            for column in range(TRIAL_SIZE):
                saddle[row][TEST_SIZE + column] = operator[row][column]
                saddle[TEST_SIZE + column][row] = operator[row][column]
        fixed: tuple[int, ...] = ()
        if impose_boundary:
            fixed = (
                0, TEST_SIZE - 1, TEST_SIZE, TEST_SIZE + TRIAL_SIZE - 1,
            )
            saddle = constrain_matrix(saddle, fixed)

        trial_dims = [TRIAL_SIZE]*3
        result = [0.0]*math.prod(trial_dims)
        other_axes = [axis for axis in range(3) if axis != active_axis]
        for transverse in itertools.product(*(range(TRIAL_SIZE) for _ in other_axes)):
            mixed_index = [0, 0, 0]
            trial_index = [0, 0, 0]
            for position, axis in enumerate(other_axes):
                mixed_index[axis] = transverse[position]
                trial_index[axis] = transverse[position]
            rhs = [0.0]*size
            for active in range(TEST_SIZE):
                mixed_index[active_axis] = active
                rhs[active] = load[flat_index(mixed_index, load_dims)]
            for index in fixed:
                rhs[index] = 0.0
            solution = solve_dense(saddle, rhs)
            for active in range(TRIAL_SIZE):
                trial_index[active_axis] = active
                result[flat_index(trial_index, trial_dims)] = solution[TEST_SIZE + active]

        passive_matrix = self.mass_trial_dirichlet if impose_boundary else self.mass_trial
        for axis in other_axes:
            result = solve_axis(result, trial_dims, axis, passive_matrix)
        return result

    def pressure_mean(self, coefficients: Sequence[float]) -> float:
        integral = 1.0/TRIAL_SIZE
        return math.fsum(coefficients)*integral**3

    def normalize_pressure(self, coefficients: Sequence[float]) -> Vector:
        mean = self.pressure_mean(coefficients)
        return [value - mean for value in coefficients]

    def run(self) -> dict[str, Vector | float | int]:
        velocity = [
            self.project(lambda point, component=component: exact_velocity(point, 0.0)[component])
            for component in range(3)
        ]
        for field in velocity:
            zero_boundary(field, [TRIAL_SIZE]*3)
        pressure = self.normalize_pressure(
            self.project(lambda point: exact_pressure(point, 0.0))
        )
        phi = self.project(
            lambda point: exact_pressure(point, 0.5*DT) - exact_pressure(point, 0.0)
        )
        initial_velocity = [field[:] for field in velocity]
        result: dict[str, Vector | float | int] = {
            "initial_vx": velocity[0][:],
            "initial_vy": velocity[1][:],
            "initial_vz": velocity[2][:],
            "initial_p": pressure[:],
            "initial_phi": phi[:],
        }

        for step in range(1, STEPS + 1):
            predictor = [a + b for a, b in zip(pressure, phi)]
            source_time = (step - 0.5)*DT
            if self.mutation.source_at_old_time:
                source_time = (step - 1.0)*DT
            new_velocity: list[Vector] = []
            for component in range(3):
                old = velocity[component]
                rhs_state = old
                if self.mutation.stale_second_step and step == 2:
                    rhs_state = initial_velocity[component]
                load, dims = self.velocity_load(
                    0, component, rhs_state, predictor, source_time
                )
                increment = self.directional_stage(
                    load, dims, 0, 0.5*DT, True,
                    gram_mass_only=self.mutation.velocity_gram_mass_only,
                )
                stages = [increment]
                for active_axis in (1, 2):
                    load, dims = self.mass_load(increment, active_axis, True)
                    increment = self.directional_stage(
                        load, dims, active_axis, 0.5*DT, True,
                        gram_mass_only=self.mutation.velocity_gram_mass_only,
                    )
                    stages.append(increment)
                updated = [a + b for a, b in zip(old, increment)]
                zero_boundary(updated, [TRIAL_SIZE]*3)
                new_velocity.append(updated)
                if step == STEPS:
                    prefix = ("vx", "vy", "vz")[component]
                    for stage, values in enumerate(stages, start=1):
                        result[f"{prefix}_stage{stage}"] = values[:]
            velocity = new_velocity

            load, dims = self.divergence_load(0, velocity)
            correction = self.directional_stage(
                load, dims, 0, 1.0, False, gram_mass_only=True
            )
            pressure_stages = [correction]
            for active_axis in (1, 2):
                load, dims = self.mass_load(correction, active_axis, False)
                correction = self.directional_stage(
                    load, dims, active_axis, 1.0, False,
                    gram_mass_only=True,
                )
                pressure_stages.append(correction)
            phi = correction
            pressure = self.normalize_pressure(
                [a + b for a, b in zip(pressure, phi)]
            )
            if step == STEPS:
                result["predictor"] = predictor[:]
                for stage, values in enumerate(pressure_stages, start=1):
                    result[f"phi_stage{stage}"] = values[:]

        result.update({
            "vx": velocity[0],
            "vy": velocity[1],
            "vz": velocity[2],
            "p": pressure,
            "phi": phi,
            "steps": STEPS,
            "velocity_time": STEPS*DT,
            "pressure_time": (STEPS - 0.5)*DT,
        })
        return result


def parse_dump(path: Path) -> dict[str, Vector | float | int | tuple[int, int, int]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or lines[0].strip() != "STOKES_COEFFICIENT_DUMP 1":
        raise AssertionError("missing coefficient-dump version marker")
    result: dict[str, Vector | float | int | tuple[int, int, int]] = {}
    line = 1
    while line < len(lines):
        parts = lines[line].split()
        if not parts:
            line += 1
            continue
        key = parts[0]
        if key == "DIMS":
            result["dims"] = tuple(int(value) for value in parts[1:4])
        elif key == "STEPS":
            result["steps"] = int(parts[1])
        elif key == "VELOCITY_TIME":
            result["velocity_time"] = float(parts[1])
        elif key == "PRESSURE_TIME":
            result["pressure_time"] = float(parts[1])
        elif key == "FIELD":
            name = parts[1]
            count = int(parts[2])
            values = [0.0]*count
            for offset in range(count):
                line += 1
                index_text, value_text = lines[line].split()
                index = int(index_text)
                if index != offset:
                    raise AssertionError(
                        f"field {name}: expected coefficient {offset}, found {index}"
                    )
                values[index] = float(value_text)
            result[name] = values
        else:
            raise AssertionError(f"unknown dump record: {lines[line]}")
        line += 1
    return result


def compare_fields(
    oracle: ProjectionOracle,
    expected: dict[str, Vector | float | int],
    actual: dict[str, Vector | float | int | tuple[int, int, int]],
) -> tuple[float, float, float]:
    coefficient_maximum = 0.0
    expected_fields = [
        key for key, value in expected.items() if isinstance(value, list)
    ]
    missing = sorted(set(expected_fields) - set(actual))
    if missing:
        raise AssertionError(f"dump is missing fields: {', '.join(missing)}")
    for name in expected_fields:
        expected_values = expected[name]
        actual_values = actual[name]
        assert isinstance(expected_values, list)
        if not isinstance(actual_values, list):
            raise AssertionError(f"dump record {name} is not a coefficient vector")
        if len(expected_values) != len(actual_values):
            raise AssertionError(
                f"field {name}: coefficient counts differ: "
                f"{len(expected_values)} != {len(actual_values)}"
            )
        difference = 0.0
        for coefficient_index, (expected_value, actual_value) in enumerate(
            zip(expected_values, actual_values)
        ):
            if not math.isfinite(expected_value):
                raise AssertionError(
                    f"field {name} coefficient {coefficient_index}: "
                    f"expected side is non-finite ({expected_value!r})"
                )
            if not math.isfinite(actual_value):
                raise AssertionError(
                    f"field {name} coefficient {coefficient_index}: "
                    f"actual side is non-finite ({actual_value!r})"
                )
            difference = max(difference, abs(expected_value - actual_value))
        coefficient_maximum = max(coefficient_maximum, difference)
        if difference > COEFFICIENT_TOLERANCE:
            raise AssertionError(
                f"field {name}: coefficient difference {difference:.4e} exceeds "
                f"{COEFFICIENT_TOLERANCE:.4e}"
            )

    sample_points = (
        (0.17, 0.29, 0.43),
        (0.51, 0.38, 0.72),
        (0.81, 0.64, 0.23),
    )
    field_maximum = 0.0
    gradient_maximum = 0.0
    for point in sample_points:
        for name in ("vx", "vy", "vz", "p"):
            expected_values = expected[name]
            actual_values = actual[name]
            assert isinstance(expected_values, list) and isinstance(actual_values, list)
            field_maximum = max(
                field_maximum,
                abs(oracle.evaluate(expected_values, point)
                    - oracle.evaluate(actual_values, point)),
            )
            for axis in range(3):
                derivative = tuple(1 if candidate == axis else 0 for candidate in range(3))
                gradient_maximum = max(
                    gradient_maximum,
                    abs(oracle.evaluate(expected_values, point, derivative)
                        - oracle.evaluate(actual_values, point, derivative)),
                )
    if field_maximum > FIELD_TOLERANCE or gradient_maximum > FIELD_TOLERANCE:
        raise AssertionError(
            f"field/gradient differences are {field_maximum:.4e}/"
            f"{gradient_maximum:.4e}"
        )
    return coefficient_maximum, field_maximum, gradient_maximum


def clone_coefficient_dataset(
    source: dict[str, Vector | float | int],
) -> dict[str, Vector | float | int]:
    return {
        name: value[:] if isinstance(value, list) else value
        for name, value in source.items()
    }


def verify_nonfinite_comparison_regressions(
    oracle: ProjectionOracle,
    baseline: dict[str, Vector | float | int],
) -> int:
    """Exercise the public comparator directly with one shared valid result."""
    valid_actual = clone_coefficient_dataset(baseline)
    if compare_fields(oracle, baseline, valid_actual) != (0.0, 0.0, 0.0):
        raise AssertionError("identical finite oracle data did not compare exactly")

    cases = 0
    for field in ("vx_stage1", "vx"):
        for nonfinite in (math.nan, math.inf, -math.inf):
            for side in ("expected", "actual"):
                expected = clone_coefficient_dataset(baseline)
                actual = clone_coefficient_dataset(baseline)
                target = expected if side == "expected" else actual
                values = target[field]
                assert isinstance(values, list)
                values[0] = nonfinite
                try:
                    compare_fields(oracle, expected, actual)
                except AssertionError as error:
                    message = str(error)
                    required = (field, "coefficient 0", f"{side} side")
                    if not all(token in message for token in required):
                        raise AssertionError(
                            "non-finite comparison error lacks field/index/side: "
                            f"{message}"
                        ) from error
                else:
                    raise AssertionError(
                        f"{field}: comparator accepted {nonfinite!r} on {side} side"
                    )
                cases += 1
    return cases


def require_dump_metadata(
    actual: dict[str, Vector | float | int | tuple[int, int, int]],
) -> None:
    if actual.get("dims") != (TRIAL_SIZE, TRIAL_SIZE, TRIAL_SIZE):
        raise AssertionError(f"unexpected dump dimensions: {actual.get('dims')}")
    if actual.get("steps") != STEPS:
        raise AssertionError(f"unexpected completed-step count: {actual.get('steps')}")
    velocity_time = actual.get("velocity_time")
    pressure_time = actual.get("pressure_time")
    if not isinstance(velocity_time, float) or not math.isclose(
        velocity_time, STEPS*DT, rel_tol=0.0, abs_tol=2.0e-15
    ):
        raise AssertionError(f"wrong velocity time level: {velocity_time}")
    if not isinstance(pressure_time, float) or not math.isclose(
        pressure_time, (STEPS - 0.5)*DT, rel_tol=0.0, abs_tol=2.0e-15
    ):
        raise AssertionError(f"wrong pressure time level: {pressure_time}")


def mutation_delta(
    baseline: dict[str, Vector | float | int], mutation: Mutation,
    fields: Sequence[str],
) -> float:
    changed = ProjectionOracle(mutation).run()
    differences = []
    for field in fields:
        left = baseline[field]
        right = changed[field]
        assert isinstance(left, list) and isinstance(right, list)
        differences.append(vector_delta(left, right))
    return max(differences)


def verify_sensitivity(baseline: dict[str, Vector | float | int]) -> dict[str, float]:
    probes = {
        "missing_pressure": mutation_delta(
            baseline, Mutation(pressure_scale=0.0), ("vx", "p")
        ),
        "reversed_pressure": mutation_delta(
            baseline, Mutation(pressure_scale=-1.0), ("vx", "p")
        ),
        "wrong_velocity_gram": mutation_delta(
            baseline, Mutation(velocity_gram_mass_only=True), ("vx", "vy", "vz")
        ),
        "reversed_divergence": mutation_delta(
            baseline, Mutation(divergence_scale=-1.0), ("phi", "p")
        ),
        "old_source_time": mutation_delta(
            baseline, Mutation(source_at_old_time=True), ("vx", "vy", "vz")
        ),
        "stale_second_step": mutation_delta(
            baseline, Mutation(stale_second_step=True), ("vx", "vy", "vz")
        ),
    }
    for name, difference in probes.items():
        if difference <= 1.0e-7:
            raise AssertionError(
                f"oracle mutation {name} is not observable: delta={difference:.4e}"
            )
    return probes


def verify_invariants(
    oracle: ProjectionOracle, result: dict[str, Vector | float | int],
) -> tuple[float, float]:
    boundary_maximum = 0.0
    dims = [TRIAL_SIZE]*3
    for name in ("vx", "vy", "vz"):
        values = result[name]
        assert isinstance(values, list)
        boundary_maximum = max(
            boundary_maximum,
            max_abs(
                values[flat_index(indices, dims)]
                for indices in index_tuples(dims)
                if any(index == 0 or index == dims[axis] - 1
                       for axis, index in enumerate(indices))
            ),
        )
    pressure = result["p"]
    assert isinstance(pressure, list)
    pressure_mean = abs(oracle.pressure_mean(pressure))
    if boundary_maximum > 2.0e-13:
        raise AssertionError(f"velocity boundary coefficients: {boundary_maximum:.4e}")
    if pressure_mean > 2.0e-13:
        raise AssertionError(f"pressure mean: {pressure_mean:.4e}")
    return boundary_maximum, pressure_mean


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--dump", type=Path,
        help="production ADS_STOKES_DUMP from the 1x1x1, p=4/5, two-step case",
    )
    parser.add_argument(
        "--skip-mutations", action="store_true",
        help="skip the slower mutation-sensitivity probes",
    )
    parser.add_argument(
        "--self-test-nonfinite", action="store_true",
        help="run only direct NaN/Inf coefficient-comparison regressions",
    )
    args = parser.parse_args()

    oracle = ProjectionOracle()
    baseline = oracle.run()
    regression_cases = verify_nonfinite_comparison_regressions(oracle, baseline)
    if args.self_test_nonfinite:
        print(
            "PASS oracle nonfinite coefficient comparison regressions "
            f"cases={regression_cases} valid=1"
        )
        return 0

    boundary_maximum, pressure_mean = verify_invariants(oracle, baseline)
    probes: dict[str, float] = {}
    if not args.skip_mutations:
        probes = verify_sensitivity(baseline)

    coefficient_maximum = 0.0
    field_maximum = 0.0
    gradient_maximum = 0.0
    if args.dump is not None:
        actual = parse_dump(args.dump)
        require_dump_metadata(actual)
        coefficient_maximum, field_maximum, gradient_maximum = compare_fields(
            oracle, baseline, actual
        )

    coefficient_field_count = sum(
        isinstance(value, list) for value in baseline.values()
    )
    if coefficient_field_count != EXPECTED_COEFFICIENT_FIELD_COUNT:
        raise AssertionError(
            f"oracle produced {coefficient_field_count} coefficient fields, "
            f"expected {EXPECTED_COEFFICIENT_FIELD_COUNT}"
        )
    print(
        "PASS transient projection oracle "
        f"steps={STEPS} fields={coefficient_field_count}"
    )
    print(
        "PASS oracle nonfinite coefficient comparison regressions "
        f"cases={regression_cases} valid=1"
    )
    print(f"MAX coefficient difference={coefficient_maximum:.4e}")
    print(f"MAX sampled-field difference={field_maximum:.4e}")
    print(f"MAX sampled-gradient difference={gradient_maximum:.4e}")
    print(f"MAX velocity-boundary coefficient={boundary_maximum:.4e}")
    print(f"ABS pressure mean={pressure_mean:.4e}")
    for name, difference in probes.items():
        print(f"MUTATION {name} coefficient delta={difference:.4e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
