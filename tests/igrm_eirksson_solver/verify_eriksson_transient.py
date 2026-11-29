#!/usr/bin/env python3
"""Independent transient oracle and MPI/OpenMP matrix for igrm_eirksson.

The dense oracle below implements its own open B-splines, Gauss integration,
mixed residual-minimization blocks, and dense linear algebra.  It never calls
the production assembler or solver.  The executable under test is used only
to obtain the coefficients which are compared with that oracle.
"""

from __future__ import annotations

import argparse
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field

import numpy as np


ABS_TOL = 8.0e-10
REL_TOL = 8.0e-10
LINEAR_RESIDUAL_TOL = 5.0e-9
STAGE_EQUATION_TOL = 2.0e-11
DIRICHLET_TOL = 2.0e-11
GRAM_SENSITIVITY_MIN = 1.0e-7
STEPS = 2
DT = 0.025
NELEM = (4, 3, 2)
P_TEST = (3, 3, 3)
C_TEST = (1, 1, 1)
P_TRIAL = (2, 2, 2)
C_TRIAL = (1, 1, 1)
EPSILON = 0.01
BETA = (1.0, 0.0, 0.0)
SAMPLE_POINTS = {
    1: np.array((0.23, 0.41, 0.67), dtype=float),
    2: np.array((0.71, 0.19, 0.53), dtype=float),
    3: np.array((0.37, 0.83, 0.29), dtype=float),
}


@dataclass(frozen=True)
class ParallelCase:
    name: str
    ranks: int
    threads: int
    grid: tuple[int, int, int]


PARALLEL_CASES = (
    ParallelCase("mpi1_omp1", 1, 1, (1, 1, 1)),
    ParallelCase("mpi1_omp4", 1, 4, (1, 1, 1)),
    ParallelCase("mpi2_omp1", 2, 1, (2, 1, 1)),
    ParallelCase("mpi4_omp1", 4, 1, (2, 2, 1)),
    ParallelCase("mpi2_omp2", 2, 2, (1, 2, 1)),
)


@dataclass
class DriverResult:
    coefficients: dict[int, dict[tuple[int, int, int], float]] = field(
        default_factory=dict
    )
    samples: dict[int, dict[int, np.ndarray]] = field(default_factory=dict)
    sample_points: dict[int, dict[int, np.ndarray]] = field(default_factory=dict)
    sample_times: dict[int, dict[int, float]] = field(default_factory=dict)
    boundary_maxima: dict[int, float] = field(default_factory=dict)
    times: dict[int, float] = field(default_factory=dict)
    source_times: dict[int, float] = field(default_factory=dict)
    linear_residuals: dict[int, float] = field(default_factory=dict)
    solution_l2: dict[int, float] = field(default_factory=dict)
    exact_l2: dict[int, float] = field(default_factory=dict)
    error_l2: dict[int, float] = field(default_factory=dict)
    relative_error_l2: dict[int, float] = field(default_factory=dict)
    activity: dict[int, dict[int, tuple[int, int, int]]] = field(
        default_factory=dict
    )
    completed_steps: int | None = None
    final_time: float | None = None
    contract_status: str | None = None
    blocked_acknowledged: bool | None = None
    returncode: int | None = None
    stdout: str = ""


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--driver", type=Path, required=True)
    parser.add_argument("--mpiexec", type=Path, required=True)
    parser.add_argument("--timeout-seconds", type=int, default=240)
    parser.add_argument("--allow-known-boundary-blocker", action="store_true")
    return parser.parse_args()


def driver_arguments(scheme: str, grid: tuple[int, int, int]) -> list[str]:
    values: list[object] = [
        *NELEM,
        *P_TEST,
        *C_TEST,
        *P_TRIAL,
        *C_TRIAL,
        *grid,
        STEPS,
        DT,
        scheme,
    ]
    return [str(value) for value in values]


def run_driver(
    args: argparse.Namespace,
    scheme: str,
    case: ParallelCase,
    run_directory: Path,
    write_vtk: bool,
) -> DriverResult:
    environment = os.environ.copy()
    environment.update(
        {
            "ASAN_OPTIONS": "detect_leaks=0",
            "OMP_DYNAMIC": "FALSE",
            "OMP_NUM_THREADS": str(case.threads),
            "OMP_PROC_BIND": "close",
            "OMP_PLACES": "cores",
            "ADS_ERIKSSON_DIAGNOSTICS": "1",
            "ADS_ERIKSSON_WRITE_VTK": "1" if write_vtk else "0",
        }
    )
    environment.pop("ADS_ERIKSSON_ALLOW_BLOCKED_DIRICHLET", None)
    if args.allow_known_boundary_blocker:
        environment["ADS_ERIKSSON_ALLOW_BLOCKED_DIRICHLET"] = "1"
    command = [
        str(args.mpiexec),
        "-n",
        str(case.ranks),
        str(args.driver),
        *driver_arguments(scheme, case.grid),
    ]
    completed = subprocess.run(
        command,
        cwd=run_directory,
        env=environment,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        timeout=args.timeout_seconds,
        check=False,
    )
    expected_returncode = 0 if args.allow_known_boundary_blocker else 2
    if completed.returncode != expected_returncode:
        raise RuntimeError(
            f"{scheme}/{case.name} returned {completed.returncode}, "
            f"expected {expected_returncode}\n"
            f"{completed.stdout}"
        )
    result = parse_driver_output(completed.stdout)
    result.returncode = completed.returncode
    result.stdout = completed.stdout
    if write_vtk:
        expected = [run_directory / f"step{step}.vti" for step in range(STEPS + 1)]
        missing = [str(path.name) for path in expected if not path.is_file()]
        if missing:
            raise RuntimeError(
                f"{scheme}/{case.name} did not write VTK files: {missing}"
            )
    return result


def parse_driver_output(output: str) -> DriverResult:
    result = DriverResult()
    for raw_line in output.splitlines():
        fields = raw_line.split()
        if not fields:
            continue
        tag = fields[0]
        if tag == "ERIKSSON_COEFF" and len(fields) == 6:
            step, ix, iy, iz = map(int, fields[1:5])
            result.coefficients.setdefault(step, {})[(ix, iy, iz)] = float(fields[5])
        elif tag == "ERIKSSON_SAMPLE" and len(fields) == 11:
            step, sample = map(int, fields[1:3])
            result.sample_times.setdefault(step, {})[sample] = float(fields[3])
            result.sample_points.setdefault(step, {})[sample] = np.array(
                [float(value) for value in fields[4:7]], dtype=float
            )
            # The comparison vector is field value followed by its gradient.
            result.samples.setdefault(step, {})[sample] = np.array(
                [float(value) for value in fields[7:11]], dtype=float
            )
        elif tag == "ERIKSSON_BOUNDARY_MAX" and len(fields) == 3:
            result.boundary_maxima[int(fields[1])] = float(fields[2])
        elif tag == "ERIKSSON_TIME" and len(fields) == 3:
            result.times[int(fields[1])] = float(fields[2])
        elif tag == "ERIKSSON_SOURCE_TIME" and len(fields) == 3:
            result.source_times[int(fields[1])] = float(fields[2])
        elif tag == "ERIKSSON_MUMPS_SCALED_RESIDUAL" and len(fields) == 3:
            result.linear_residuals[int(fields[1])] = float(fields[2])
        elif tag == "ERIKSSON_SOLUTION_L2" and len(fields) == 3:
            result.solution_l2[int(fields[1])] = float(fields[2])
        elif tag == "ERIKSSON_EXACT_L2" and len(fields) == 3:
            result.exact_l2[int(fields[1])] = float(fields[2])
        elif tag == "ERIKSSON_ERROR_L2" and len(fields) == 3:
            result.error_l2[int(fields[1])] = float(fields[2])
        elif tag == "ERIKSSON_RELATIVE_ERROR_L2" and len(fields) == 3:
            result.relative_error_l2[int(fields[1])] = float(fields[2])
        elif tag == "ERIKSSON_PARALLEL" and len(fields) == 6:
            step, rank, active, maximum = map(int, fields[1:5])
            calls = int(fields[5])
            result.activity.setdefault(step, {})[rank] = (active, maximum, calls)
        elif tag == "ERIKSSON_COMPLETED_STEPS" and len(fields) == 2:
            result.completed_steps = int(fields[1])
        elif tag == "ERIKSSON_FINAL_TIME" and len(fields) == 2:
            result.final_time = float(fields[1])
        elif tag == "ERIKSSON_CONTRACT_STATUS" and len(fields) == 2:
            result.contract_status = fields[1]
        elif tag == "ERIKSSON_BLOCKED_DIRICHLET_ACKNOWLEDGED" and len(fields) == 2:
            if fields[1] not in ("0", "1"):
                raise ValueError(
                    "invalid ERIKSSON_BLOCKED_DIRICHLET_ACKNOWLEDGED value "
                    f"{fields[1]!r}"
                )
            result.blocked_acknowledged = fields[1] == "1"
    return result


def flattened_coefficients(result: DriverResult, step: int) -> np.ndarray:
    entries = result.coefficients.get(step, {})
    expected_count = spline_dofs(NELEM[0], P_TRIAL[0], C_TRIAL[0])
    expected_count *= spline_dofs(NELEM[1], P_TRIAL[1], C_TRIAL[1])
    expected_count *= spline_dofs(NELEM[2], P_TRIAL[2], C_TRIAL[2])
    if len(entries) != expected_count:
        raise ValueError(
            f"step {step}: got {len(entries)} coefficients, expected {expected_count}"
        )
    return np.array([entries[index] for index in sorted(entries)], dtype=float)


def coefficient_tensor(result: DriverResult, step: int) -> np.ndarray:
    shape = tuple(
        spline_dofs(NELEM[axis], P_TRIAL[axis], C_TRIAL[axis])
        for axis in range(3)
    )
    tensor = np.empty(shape, dtype=float)
    entries = result.coefficients.get(step, {})
    if len(entries) != math.prod(shape):
        raise ValueError(
            f"step {step}: got {len(entries)} coefficients, expected {math.prod(shape)}"
        )
    for index, value in entries.items():
        tensor[index] = value
    return tensor


def compare_vectors(reference: np.ndarray, candidate: np.ndarray) -> tuple[float, float]:
    if not np.all(np.isfinite(reference)) or not np.all(np.isfinite(candidate)):
        return math.inf, math.inf
    difference = candidate - reference
    maximum = float(np.max(np.abs(difference))) if difference.size else 0.0
    denominator = float(np.linalg.norm(reference.ravel()))
    difference_norm = float(np.linalg.norm(difference.ravel()))
    # A relative error is undefined for the exactly zero initial state.  Use
    # the absolute L2 difference there instead of dividing by an artificial
    # tiny denominator.
    relative = difference_norm / denominator if denominator > 1.0e-14 else difference_norm
    return maximum, relative


def validate_contract(
    result: DriverResult,
    scheme: str,
    case: ParallelCase,
    allow_blocked_dirichlet: bool,
    failures: list[str],
) -> None:
    expected_steps = set(range(STEPS + 1))
    if set(result.times) != expected_steps:
        failures.append(f"{scheme}/{case.name}: incomplete physical-time diagnostics")
    for step in expected_steps:
        expected_time = step * DT
        if not math.isclose(
            result.times.get(step, math.nan), expected_time, rel_tol=0.0, abs_tol=1.0e-14
        ):
            failures.append(
                f"{scheme}/{case.name}: step {step} time is "
                f"{result.times.get(step)}, expected {expected_time}"
            )
        try:
            coefficients = flattened_coefficients(result, step)
        except ValueError as error:
            failures.append(f"{scheme}/{case.name}: {error}")
        else:
            if not np.all(np.isfinite(coefficients)):
                failures.append(
                    f"{scheme}/{case.name}: non-finite coefficient at step {step}"
                )
        if set(result.samples.get(step, {})) != set(SAMPLE_POINTS):
            failures.append(
                f"{scheme}/{case.name}: incomplete samples at step {step}"
            )
        for sample, expected_point in SAMPLE_POINTS.items():
            point = result.sample_points.get(step, {}).get(sample)
            values = result.samples.get(step, {}).get(sample)
            sample_time = result.sample_times.get(step, {}).get(sample, math.nan)
            if point is None or values is None:
                continue
            if not np.all(np.isfinite(point)) or not np.all(np.isfinite(values)):
                failures.append(
                    f"{scheme}/{case.name}: non-finite sample {sample} at step {step}"
                )
            if not np.allclose(point, expected_point, rtol=0.0, atol=1.0e-15):
                failures.append(
                    f"{scheme}/{case.name}: sample {sample} point is {point}, "
                    f"expected {expected_point}"
                )
            if not math.isclose(
                sample_time, expected_time, rel_tol=0.0, abs_tol=1.0e-14
            ):
                failures.append(
                    f"{scheme}/{case.name}: sample {sample} time is {sample_time}, "
                    f"expected {expected_time}"
                )
        boundary = result.boundary_maxima.get(step, math.nan)
        if not math.isfinite(boundary):
            failures.append(
                f"{scheme}/{case.name}: non-finite boundary diagnostic at step {step}"
            )
        for label, values in (
            ("solution L2", result.solution_l2),
            ("exact L2", result.exact_l2),
            ("PDE error L2", result.error_l2),
            ("relative PDE error L2", result.relative_error_l2),
        ):
            value = values.get(step, math.nan)
            if not math.isfinite(value) or value < 0.0:
                failures.append(
                    f"{scheme}/{case.name}: invalid {label} {value} at step {step}"
                )
    _, abscissa = scheme_parameters(scheme)
    for step in range(1, STEPS + 1):
        expected_source_time = ((step - 1) + abscissa) * DT
        if not math.isclose(
            result.source_times.get(step, math.nan),
            expected_source_time,
            rel_tol=0.0,
            abs_tol=2.0e-14,
        ):
            failures.append(
                f"{scheme}/{case.name}: step {step} source time is "
                f"{result.source_times.get(step)}, expected {expected_source_time}"
            )
        residual = result.linear_residuals.get(step, math.nan)
        if (
            not math.isfinite(residual)
            or residual < 0.0
            or residual > LINEAR_RESIDUAL_TOL
        ):
            failures.append(
                f"{scheme}/{case.name}: MUMPS scaled residual {residual}"
            )
        rank_activity = result.activity.get(step, {})
        if set(rank_activity) != set(range(case.ranks)):
            failures.append(
                f"{scheme}/{case.name}: activity ranks are {sorted(rank_activity)}"
            )
        for rank, (active, maximum, calls) in rank_activity.items():
            if active != case.threads or maximum != case.threads or calls <= 0:
                failures.append(
                    f"{scheme}/{case.name}: rank {rank} activity "
                    f"active={active}, maximum={maximum}, calls={calls}"
                )
    if result.completed_steps != STEPS:
        failures.append(
            f"{scheme}/{case.name}: completed {result.completed_steps}, expected {STEPS}"
        )
    if not math.isclose(
        result.final_time if result.final_time is not None else math.nan,
        STEPS * DT,
        rel_tol=0.0,
        abs_tol=1.0e-14,
    ):
        failures.append(
            f"{scheme}/{case.name}: final time {result.final_time}, expected {STEPS * DT}"
        )
    if result.contract_status != "BLOCKED_DIRICHLET_API":
        failures.append(
            f"{scheme}/{case.name}: contract status is {result.contract_status!r}"
        )
    if result.blocked_acknowledged is not allow_blocked_dirichlet:
        failures.append(
            f"{scheme}/{case.name}: blocked acknowledgement is "
            f"{result.blocked_acknowledged!r}, expected {allow_blocked_dirichlet}"
        )
    expected_returncode = 0 if allow_blocked_dirichlet else 2
    if result.returncode != expected_returncode:
        failures.append(
            f"{scheme}/{case.name}: process return code is {result.returncode}, "
            f"expected {expected_returncode}"
        )


def compare_parallel_results(
    scheme: str,
    baseline: DriverResult,
    candidate: DriverResult,
    case: ParallelCase,
    failures: list[str],
) -> tuple[float, float, float, float]:
    coefficient_maximum = 0.0
    coefficient_relative = 0.0
    sample_maximum = 0.0
    sample_relative = 0.0
    for step in range(STEPS + 1):
        ref_coefficients = flattened_coefficients(baseline, step)
        got_coefficients = flattened_coefficients(candidate, step)
        absolute, relative = compare_vectors(ref_coefficients, got_coefficients)
        coefficient_maximum = max(coefficient_maximum, absolute)
        coefficient_relative = max(coefficient_relative, relative)

        ref_samples = np.concatenate(
            [baseline.samples[step][sample] for sample in sorted(baseline.samples[step])]
        )
        got_samples = np.concatenate(
            [candidate.samples[step][sample] for sample in sorted(candidate.samples[step])]
        )
        absolute, relative = compare_vectors(ref_samples, got_samples)
        sample_maximum = max(sample_maximum, absolute)
        sample_relative = max(sample_relative, relative)

        boundary_difference = abs(
            baseline.boundary_maxima[step] - candidate.boundary_maxima[step]
        )
        if boundary_difference > ABS_TOL:
            failures.append(
                f"{scheme}/{case.name}: boundary diagnostic differs by "
                f"{boundary_difference:.3e} at step {step}"
            )

    if coefficient_maximum > ABS_TOL and coefficient_relative > REL_TOL:
        failures.append(
            f"{scheme}/{case.name}: coefficient max={coefficient_maximum:.3e}, "
            f"relative={coefficient_relative:.3e}"
        )
    if sample_maximum > ABS_TOL and sample_relative > REL_TOL:
        failures.append(
            f"{scheme}/{case.name}: sample max={sample_maximum:.3e}, "
            f"relative={sample_relative:.3e}"
        )
    return (
        coefficient_maximum,
        coefficient_relative,
        sample_maximum,
        sample_relative,
    )


def scheme_parameters(scheme: str) -> tuple[float, float]:
    """Return theta and the source abscissa from the documented equations.

    This is deliberately expressed as the mathematical method definition,
    independently of the production TimeScheme3D coefficient arrays.
    """
    if scheme == "dg":
        return 0.5, 0.5
    if scheme == "pr":
        return 2.0 / 3.0, 2.0 / 3.0
    if scheme == "be":
        return 1.0, 1.0
    raise ValueError(scheme)


def spline_dofs(nelem: int, degree: int, continuity: int) -> int:
    return degree + 1 + (nelem - 1) * (degree - continuity)


def open_knots(nelem: int, degree: int, continuity: int) -> np.ndarray:
    knots = [0.0] * (degree + 1)
    multiplicity = degree - continuity
    for element in range(1, nelem):
        knots.extend([element / nelem] * multiplicity)
    knots.extend([1.0] * (degree + 1))
    return np.array(knots, dtype=float)


def all_basis_and_derivative(
    knots: np.ndarray, degree: int, point: float
) -> tuple[np.ndarray, np.ndarray]:
    # Recurrence on all basis functions; quadrature points are strictly inside
    # elements, so the endpoint convention cannot affect these integrals.
    level = np.array(
        [
            1.0 if knots[index] <= point < knots[index + 1] else 0.0
            for index in range(len(knots) - 1)
        ],
        dtype=float,
    )
    previous = level.copy()
    for current_degree in range(1, degree + 1):
        previous = level.copy()
        next_level = np.zeros(len(knots) - current_degree - 1, dtype=float)
        for index in range(len(next_level)):
            left_denominator = knots[index + current_degree] - knots[index]
            right_denominator = (
                knots[index + current_degree + 1] - knots[index + 1]
            )
            if left_denominator > 0.0:
                next_level[index] += (
                    (point - knots[index]) / left_denominator * level[index]
                )
            if right_denominator > 0.0:
                next_level[index] += (
                    (knots[index + current_degree + 1] - point)
                    / right_denominator
                    * level[index + 1]
                )
        level = next_level

    basis_count = len(knots) - degree - 1
    values = level[:basis_count]
    derivatives = np.zeros(basis_count, dtype=float)
    if degree == 0:
        return values, derivatives
    lower = previous
    for index in range(basis_count):
        left_denominator = knots[index + degree] - knots[index]
        right_denominator = knots[index + degree + 1] - knots[index + 1]
        if left_denominator > 0.0:
            derivatives[index] += degree * lower[index] / left_denominator
        if right_denominator > 0.0:
            derivatives[index] -= degree * lower[index + 1] / right_denominator
    return values, derivatives


@dataclass
class AxisForms:
    mass: np.ndarray
    stiffness: np.ndarray
    derivative_trial: np.ndarray
    derivative_test: np.ndarray


def assemble_forms(
    row_knots: np.ndarray,
    row_degree: int,
    column_knots: np.ndarray,
    column_degree: int,
    nelem: int,
) -> AxisForms:
    rows = len(row_knots) - row_degree - 1
    columns = len(column_knots) - column_degree - 1
    mass = np.zeros((rows, columns), dtype=float)
    stiffness = np.zeros_like(mass)
    derivative_trial = np.zeros_like(mass)
    derivative_test = np.zeros_like(mass)
    points, weights = np.polynomial.legendre.leggauss(
        max(row_degree, column_degree) + 1
    )
    for element in range(nelem):
        left = element / nelem
        right = (element + 1) / nelem
        jacobian = 0.5 * (right - left)
        for point, weight in zip(points, weights, strict=True):
            physical = 0.5 * ((right - left) * point + right + left)
            row_value, row_derivative = all_basis_and_derivative(
                row_knots, row_degree, physical
            )
            column_value, column_derivative = all_basis_and_derivative(
                column_knots, column_degree, physical
            )
            factor = jacobian * weight
            mass += factor * np.outer(row_value, column_value)
            stiffness += factor * np.outer(row_derivative, column_derivative)
            derivative_trial += factor * np.outer(row_value, column_derivative)
            derivative_test += factor * np.outer(row_derivative, column_value)
    return AxisForms(mass, stiffness, derivative_trial, derivative_test)


def integrate_basis_function(
    knots: np.ndarray,
    degree: int,
    nelem: int,
    function,
    quadrature_points: int,
) -> np.ndarray:
    values = np.zeros(len(knots) - degree - 1, dtype=float)
    points, weights = np.polynomial.legendre.leggauss(quadrature_points)
    for element in range(nelem):
        left = element / nelem
        right = (element + 1) / nelem
        jacobian = 0.5 * (right - left)
        for point, weight in zip(points, weights, strict=True):
            physical = 0.5 * ((right - left) * point + right + left)
            basis, _ = all_basis_and_derivative(knots, degree, physical)
            values += jacobian * weight * function(physical) * basis
    return values


def integrate_scalar_function(nelem: int, function, quadrature_points: int) -> float:
    total = 0.0
    points, weights = np.polynomial.legendre.leggauss(quadrature_points)
    for element in range(nelem):
        left = element / nelem
        right = (element + 1) / nelem
        jacobian = 0.5 * (right - left)
        for point, weight in zip(points, weights, strict=True):
            physical = 0.5 * ((right - left) * point + right + left)
            total += jacobian * weight * function(physical)
    return float(total)


def apply_axis(tensor: np.ndarray, matrix: np.ndarray, axis: int) -> np.ndarray:
    transformed = np.tensordot(matrix, tensor, axes=(1, axis))
    return np.moveaxis(transformed, 0, axis)


def tensor_transform(coefficients: np.ndarray, matrices: list[np.ndarray]) -> np.ndarray:
    result = coefficients
    for axis, matrix in enumerate(matrices):
        result = apply_axis(result, matrix, axis)
    return result


def outer_three(first: np.ndarray, second: np.ndarray, third: np.ndarray) -> np.ndarray:
    return np.einsum("i,j,k->ijk", first, second, third)


@dataclass
class DenseOracle:
    trial_knots: list[np.ndarray]
    test_knots: list[np.ndarray]
    uu: list[AxisForms]
    vu: list[AxisForms]
    vv: list[AxisForms]
    sin_integrals_u: list[np.ndarray]
    sin_integrals_v: list[np.ndarray]
    cos_integrals_u: list[np.ndarray]
    cos_integrals_v: list[np.ndarray]
    sin_integrals_u_reference: list[np.ndarray]
    sin_integrals_v_reference: list[np.ndarray]
    cos_integrals_u_reference: list[np.ndarray]
    cos_integrals_v_reference: list[np.ndarray]

    @classmethod
    def build(cls) -> "DenseOracle":
        trial_knots = [
            open_knots(NELEM[a], P_TRIAL[a], C_TRIAL[a]) for a in range(3)
        ]
        test_knots = [
            open_knots(NELEM[a], P_TEST[a], C_TEST[a]) for a in range(3)
        ]
        uu = [
            assemble_forms(
                trial_knots[a],
                P_TRIAL[a],
                trial_knots[a],
                P_TRIAL[a],
                NELEM[a],
            )
            for a in range(3)
        ]
        vu = [
            assemble_forms(
                test_knots[a],
                P_TEST[a],
                trial_knots[a],
                P_TRIAL[a],
                NELEM[a],
            )
            for a in range(3)
        ]
        vv = [
            assemble_forms(
                test_knots[a],
                P_TEST[a],
                test_knots[a],
                P_TEST[a],
                NELEM[a],
            )
            for a in range(3)
        ]
        sin_integrals_u = [
            integrate_basis_function(
                trial_knots[a], P_TRIAL[a], NELEM[a],
                lambda x: math.sin(math.pi * x), P_TEST[a] + 1
            )
            for a in range(3)
        ]
        sin_integrals_v = [
            integrate_basis_function(
                test_knots[a], P_TEST[a], NELEM[a],
                lambda x: math.sin(math.pi * x), P_TEST[a] + 1
            )
            for a in range(3)
        ]
        cos_integrals_u = [
            integrate_basis_function(
                trial_knots[a], P_TRIAL[a], NELEM[a],
                lambda x: math.cos(math.pi * x), P_TEST[a] + 1
            )
            for a in range(3)
        ]
        cos_integrals_v = [
            integrate_basis_function(
                test_knots[a], P_TEST[a], NELEM[a],
                lambda x: math.cos(math.pi * x), P_TEST[a] + 1
            )
            for a in range(3)
        ]
        sin_integrals_u_reference = [
            integrate_basis_function(
                trial_knots[a], P_TRIAL[a], NELEM[a],
                lambda x: math.sin(math.pi * x), 16
            )
            for a in range(3)
        ]
        sin_integrals_v_reference = [
            integrate_basis_function(
                test_knots[a], P_TEST[a], NELEM[a],
                lambda x: math.sin(math.pi * x), 16
            )
            for a in range(3)
        ]
        cos_integrals_u_reference = [
            integrate_basis_function(
                trial_knots[a], P_TRIAL[a], NELEM[a],
                lambda x: math.cos(math.pi * x), 16
            )
            for a in range(3)
        ]
        cos_integrals_v_reference = [
            integrate_basis_function(
                test_knots[a], P_TEST[a], NELEM[a],
                lambda x: math.cos(math.pi * x), 16
            )
            for a in range(3)
        ]
        return cls(
            trial_knots,
            test_knots,
            uu,
            vu,
            vv,
            sin_integrals_u,
            sin_integrals_v,
            cos_integrals_u,
            cos_integrals_v,
            sin_integrals_u_reference,
            sin_integrals_v_reference,
            cos_integrals_u_reference,
            cos_integrals_v_reference,
        )

    def mixed_form(self, row_axis: int, operator_axis: int, kind: str) -> np.ndarray:
        forms = self.vu[operator_axis] if row_axis == operator_axis else self.uu[operator_axis]
        return getattr(forms, kind)

    def source_tensor(
        self, active_axis: int, source_time: float, source_rule: str
    ) -> np.ndarray:
        if source_rule == "discrete":
            sin_u = self.sin_integrals_u
            sin_v = self.sin_integrals_v
            cos_u = self.cos_integrals_u
            cos_v = self.cos_integrals_v
        elif source_rule == "reference":
            sin_u = self.sin_integrals_u_reference
            sin_v = self.sin_integrals_v_reference
            cos_u = self.cos_integrals_u_reference
            cos_v = self.cos_integrals_v_reference
        else:
            raise ValueError(source_rule)
        sine_vectors = [
            (sin_v[a] if a == active_axis else sin_u[a])
            for a in range(3)
        ]
        cosine_x = (
            cos_v[0]
            if active_axis == 0
            else cos_u[0]
        )
        temporal_sine = math.sin(math.pi * source_time)
        common = (
            math.pi * math.cos(math.pi * source_time)
            + 3.0 * EPSILON * math.pi**2 * temporal_sine
        )
        source = common * outer_three(*sine_vectors)
        transport_vectors = list(sine_vectors)
        transport_vectors[0] = cosine_x
        source += math.pi * temporal_sine * outer_three(*transport_vectors)
        return source

    def field_and_gradient(
        self, coefficients: np.ndarray, point: np.ndarray
    ) -> np.ndarray:
        values: list[np.ndarray] = []
        derivatives: list[np.ndarray] = []
        for axis in range(3):
            value, derivative = all_basis_and_derivative(
                self.trial_knots[axis], P_TRIAL[axis], float(point[axis])
            )
            values.append(value)
            derivatives.append(derivative)
        field = float(
            np.einsum(
                "ijk,i,j,k->", coefficients, values[0], values[1], values[2]
            )
        )
        gradient = np.empty(3, dtype=float)
        for axis in range(3):
            factors = list(values)
            factors[axis] = derivatives[axis]
            gradient[axis] = np.einsum(
                "ijk,i,j,k->", coefficients, factors[0], factors[1], factors[2]
            )
        return np.concatenate((np.array((field,)), gradient))

    def continuous_l2_measures(
        self, coefficients: np.ndarray, time: float, quadrature_rule: str
    ) -> tuple[float, float, float]:
        mass_action = tensor_transform(
            coefficients, [forms.mass for forms in self.uu]
        )
        solution_squared = float(np.sum(coefficients * mass_action))
        amplitude = math.sin(math.pi * time)
        if quadrature_rule == "discrete":
            exact_load = outer_three(*self.sin_integrals_u)
            sine_squared_integrals = [
                integrate_scalar_function(
                    NELEM[axis],
                    lambda x: math.sin(math.pi * x) ** 2,
                    P_TEST[axis] + 1,
                )
                for axis in range(3)
            ]
            exact_squared = amplitude * amplitude * math.prod(
                sine_squared_integrals
            )
        elif quadrature_rule == "reference":
            exact_load = outer_three(*self.sin_integrals_u_reference)
            exact_squared = amplitude * amplitude / 8.0
        else:
            raise ValueError(quadrature_rule)
        cross = amplitude * float(np.sum(coefficients * exact_load))
        error_squared = solution_squared + exact_squared - 2.0 * cross
        return (
            math.sqrt(max(0.0, solution_squared)),
            math.sqrt(max(0.0, exact_squared)),
            math.sqrt(max(0.0, error_squared)),
        )

    def solve_stage(
        self,
        current: np.ndarray,
        old: np.ndarray,
        active_axis: int,
        theta: float,
        source_time: float,
        gram_kind: str,
        source_rule: str,
    ) -> tuple[np.ndarray, float, float]:
        """Solve one stage from the Douglas correction equations.

        Stage x uses

          M u0 + h(F - (Dx+Dy+Dz)u0) + theta*h*Dx*u0,

        while stages y and z use ``M current + theta*h*D_axis*u0``.
        This mathematical derivation is independent of the production
        ``TimeScheme3D`` coefficient arrays.
        """
        row_mass = [
            self.vu[a].mass if a == active_axis else self.uu[a].mass
            for a in range(3)
        ]
        rhs = tensor_transform(current, row_mass)

        def directional_action(operator_axis: int) -> np.ndarray:
            matrices = list(row_mass)
            matrices[operator_axis] = self.mixed_form(
                active_axis, operator_axis, "stiffness"
            )
            action = EPSILON * tensor_transform(old, matrices)
            if BETA[operator_axis] != 0.0:
                matrices = list(row_mass)
                matrices[operator_axis] = self.mixed_form(
                    active_axis, operator_axis, "derivative_trial"
                )
                action += BETA[operator_axis] * tensor_transform(old, matrices)
            return action

        active_old_action = directional_action(active_axis)
        if active_axis == 0:
            rhs += DT * self.source_tensor(active_axis, source_time, source_rule)
            for operator_axis in range(3):
                rhs -= DT * directional_action(operator_axis)
            rhs += theta * DT * active_old_action
        else:
            rhs += theta * DT * active_old_action

        active_forms = self.vu[active_axis]
        coupling = active_forms.mass + theta * DT * (
            EPSILON * active_forms.stiffness
            + BETA[active_axis] * active_forms.derivative_trial
        )
        if gram_kind == "l2":
            gram = self.vv[active_axis].mass
        elif gram_kind == "h1":
            gram = self.vv[active_axis].mass + self.vv[active_axis].stiffness
        else:
            raise ValueError(gram_kind)

        test_size, trial_size = coupling.shape
        saddle = np.block(
            [
                [gram, coupling],
                [coupling.T, np.zeros((trial_size, trial_size), dtype=float)],
            ]
        )
        inverse_action = np.linalg.solve(
            saddle,
            np.vstack(
                [
                    np.eye(test_size, dtype=float),
                    np.zeros((trial_size, test_size), dtype=float),
                ]
            ),
        )
        residual_map = inverse_action[:test_size, :]
        trial_map = inverse_action[test_size:, :]
        active_residual = apply_axis(rhs, residual_map, active_axis)
        active_result = apply_axis(rhs, trial_map, active_axis)

        rhs_columns = np.moveaxis(rhs, active_axis, 0).reshape(test_size, -1)
        residual_columns = np.moveaxis(
            active_residual, active_axis, 0
        ).reshape(test_size, -1)
        trial_columns = np.moveaxis(
            active_result, active_axis, 0
        ).reshape(trial_size, -1)
        first_block_error = (
            gram @ residual_columns + coupling @ trial_columns - rhs_columns
        )
        second_block_error = coupling.T @ residual_columns
        equation_scale = max(1.0, float(np.linalg.norm(rhs_columns)))
        stage_equation_error = max(
            float(np.linalg.norm(first_block_error)),
            float(np.linalg.norm(second_block_error)),
        ) / equation_scale
        residual_energy = float(
            np.sum(residual_columns * (gram @ residual_columns))
        )
        residual_measure = math.sqrt(max(0.0, residual_energy))

        result = active_result
        for axis in range(3):
            if axis != active_axis:
                result = apply_axis(
                    result, np.linalg.inv(self.uu[axis].mass), axis
                )
        return result, residual_measure, stage_equation_error

    def advance(
        self,
        scheme: str,
        old: np.ndarray,
        source_time: float,
        gram_kind: str = "l2",
        source_rule: str = "discrete",
    ) -> tuple[np.ndarray, list[np.ndarray], float, float]:
        theta, _ = scheme_parameters(scheme)
        current = old
        intermediates: list[np.ndarray] = []
        maximum_residual_measure = 0.0
        maximum_stage_equation_error = 0.0
        for active_axis in range(3):
            current, residual_measure, stage_error = self.solve_stage(
                current, old, active_axis, theta, source_time, gram_kind,
                source_rule
            )
            intermediates.append(current.copy())
            maximum_residual_measure = max(
                maximum_residual_measure, residual_measure
            )
            maximum_stage_equation_error = max(
                maximum_stage_equation_error, stage_error
            )
        return (
            current,
            intermediates,
            maximum_residual_measure,
            maximum_stage_equation_error,
        )

    def run(
        self, scheme: str, gram_kind: str = "l2", source_rule: str = "discrete"
    ) -> tuple[list[np.ndarray], list[list[np.ndarray]], float, float]:
        shape = tuple(forms.mass.shape[1] for forms in self.uu)
        states = [np.zeros(shape, dtype=float)]
        all_intermediates: list[list[np.ndarray]] = []
        maximum_residual_measure = 0.0
        maximum_stage_equation_error = 0.0
        _, abscissa = scheme_parameters(scheme)
        for step in range(1, STEPS + 1):
            source_time = ((step - 1) + abscissa) * DT
            state, intermediates, residual_measure, stage_error = self.advance(
                scheme, states[-1], source_time, gram_kind, source_rule
            )
            states.append(state)
            all_intermediates.append(intermediates)
            maximum_residual_measure = max(
                maximum_residual_measure, residual_measure
            )
            maximum_stage_equation_error = max(
                maximum_stage_equation_error, stage_error
            )
        return (
            states,
            all_intermediates,
            maximum_residual_measure,
            maximum_stage_equation_error,
        )


def run_invalid_cli_checks(
    args: argparse.Namespace, directory: Path, failures: list[str]
) -> None:
    environment = os.environ.copy()
    environment.update(
        {
            "ASAN_OPTIONS": "detect_leaks=0",
            "OMP_DYNAMIC": "FALSE",
            "OMP_NUM_THREADS": "1",
            "ADS_ERIKSSON_WRITE_VTK": "0",
        }
    )
    environment.pop("ADS_ERIKSSON_ALLOW_BLOCKED_DIRICHLET", None)
    invalid_cases = {
        "wrong-argument-count": (2, ["1"], 5, "proper usage"),
        "non-enriched-test": (2, [
            "2", "2", "2", "2", "2", "2", "1", "1", "1",
            "2", "2", "2", "1", "1", "1", "1", "1", "1",
            "1", "0.1", "dg",
        ], 5, "must be greater than trial-space dimension"),
        "invalid-scheme-with-acknowledgement": (2, [
            "2", "2", "2", "3", "3", "3", "1", "1", "1",
            "2", "2", "2", "1", "1", "1", "1", "1", "1",
            "1", "0.1", "cn",
        ], 5, "unknown time scheme"),
        "zero-test-degree": (2, [
            "2", "2", "2", "0", "3", "3", "0", "1", "1",
            "2", "2", "2", "1", "1", "1", "1", "1", "1",
            "1", "0.1", "dg",
        ], 5, "test polynomial degree must be positive"),
        "zero-trial-degree": (2, [
            "2", "2", "2", "3", "3", "3", "1", "1", "1",
            "0", "2", "2", "0", "1", "1", "1", "1", "1",
            "1", "0.1", "dg",
        ], 5, "trial polynomial degree must be positive"),
        "discontinuous-test-space": (2, [
            "2", "2", "2", "3", "3", "3", "-1", "1", "1",
            "2", "2", "2", "1", "1", "1", "1", "1", "1",
            "1", "0.1", "dg",
        ], 5, "test continuity must be between zero"),
        "discontinuous-trial-space": (2, [
            "2", "2", "2", "3", "3", "3", "1", "1", "1",
            "2", "2", "2", "-1", "1", "1", "1", "1", "1",
            "1", "0.1", "dg",
        ], 5, "trial continuity must be between zero"),
        "process-grid-mismatch": (
            2, driver_arguments("dg", (1, 1, 1)), 4, "Process-grid size mismatch"
        ),
    }
    for name, (ranks, driver_args, expected_status, message) in invalid_cases.items():
        case_environment = environment.copy()
        if name == "invalid-scheme-with-acknowledgement":
            case_environment["ADS_ERIKSSON_ALLOW_BLOCKED_DIRICHLET"] = "1"
        completed = subprocess.run(
            [str(args.mpiexec), "-n", str(ranks), str(args.driver), *driver_args],
            cwd=directory,
            env=case_environment,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=args.timeout_seconds,
            check=False,
        )
        if completed.returncode != expected_status:
            failures.append(
                f"invalid CLI case {name} returned {completed.returncode}, "
                f"expected {expected_status}"
            )
        elif message not in completed.stdout:
            failures.append(
                f"invalid CLI case {name} omitted diagnostic containing {message!r}"
            )
        else:
            print(
                f"PASS invalid CLI/status case {name}: ranks={ranks} "
                f"return={completed.returncode}"
            )


def main() -> int:
    args = parse_arguments()
    failures: list[str] = []
    blocked: list[str] = []
    oracle = DenseOracle.build()
    all_results: dict[tuple[str, str], DriverResult] = {}

    if not args.driver.is_file():
        print(f"FAIL driver does not exist: {args.driver}", file=sys.stderr)
        return 1

    with tempfile.TemporaryDirectory(prefix="eriksson-transient-matrix-") as temporary:
        root = Path(temporary)
        for scheme in ("dg", "pr", "be"):
            for case_index, case in enumerate(PARALLEL_CASES):
                run_directory = root / scheme / case.name
                run_directory.mkdir(parents=True)
                try:
                    failure_count_before = len(failures)
                    result = run_driver(
                        args,
                        scheme,
                        case,
                        run_directory,
                        write_vtk=(case_index == 0),
                    )
                    validate_contract(
                        result,
                        scheme,
                        case,
                        args.allow_known_boundary_blocker,
                        failures,
                    )
                    all_results[(scheme, case.name)] = result
                    status = (
                        "PASS" if len(failures) == failure_count_before else "FAIL"
                    )
                    print(
                        f"{status} public driver {scheme}/{case.name}: "
                        f"ranks={case.ranks}, threads={case.threads}, grid={case.grid}"
                    )
                except (RuntimeError, ValueError, subprocess.TimeoutExpired) as error:
                    failures.append(str(error))

            baseline = all_results.get((scheme, PARALLEL_CASES[0].name))
            if baseline is None:
                continue
            for case in PARALLEL_CASES[1:]:
                candidate = all_results.get((scheme, case.name))
                if candidate is None:
                    continue
                metrics = compare_parallel_results(
                    scheme, baseline, candidate, case, failures
                )
                print(
                    f"METRIC {scheme}/{case.name} "
                    f"coefficient_max_abs={metrics[0]:.16e} "
                    f"coefficient_relative_l2={metrics[1]:.16e} "
                    f"sample_gradient_max_abs={metrics[2]:.16e} "
                    f"sample_gradient_relative_l2={metrics[3]:.16e}"
                )

            (
                oracle_states,
                oracle_intermediates,
                oracle_residual,
                stage_equation_error,
            ) = oracle.run(scheme)
            for step, expected in enumerate(oracle_states):
                actual = coefficient_tensor(baseline, step)
                maximum, relative = compare_vectors(expected, actual)
                print(
                    f"ORACLE {scheme} step={step} coefficient_max_abs={maximum:.16e} "
                    f"coefficient_relative_l2={relative:.16e}"
                )
                if maximum > ABS_TOL and relative > REL_TOL:
                    failures.append(
                        f"dense oracle {scheme}/step{step}: max={maximum:.3e}, "
                        f"relative={relative:.3e}"
                    )
                for sample, point in SAMPLE_POINTS.items():
                    expected_sample = oracle.field_and_gradient(expected, point)
                    actual_sample = baseline.samples[step][sample]
                    sample_maximum, sample_relative = compare_vectors(
                        expected_sample, actual_sample
                    )
                    print(
                        f"ORACLE_SAMPLE {scheme} step={step} sample={sample} "
                        f"max_abs={sample_maximum:.16e} "
                        f"relative_l2={sample_relative:.16e}"
                    )
                    if sample_maximum > ABS_TOL and sample_relative > REL_TOL:
                        failures.append(
                            f"independent field/gradient {scheme}/step{step}/"
                            f"sample{sample}: max={sample_maximum:.3e}, "
                            f"relative={sample_relative:.3e}"
                        )

                expected_norms = oracle.continuous_l2_measures(
                    expected, step * DT, "discrete"
                )
                reference_norms = oracle.continuous_l2_measures(
                    expected, step * DT, "reference"
                )
                actual_norms = (
                    baseline.solution_l2[step],
                    baseline.exact_l2[step],
                    baseline.error_l2[step],
                )
                norm_maximum, norm_relative = compare_vectors(
                    np.array(expected_norms), np.array(actual_norms)
                )
                print(
                    f"ORACLE_L2 {scheme} step={step} max_abs={norm_maximum:.16e} "
                    f"relative_l2={norm_relative:.16e}"
                )
                if norm_maximum > ABS_TOL and norm_relative > REL_TOL:
                    failures.append(
                        f"independent continuous L2 measures {scheme}/step{step}: "
                        f"max={norm_maximum:.3e}, relative={norm_relative:.3e}"
                    )
                print(
                    f"L2_QUADRATURE {scheme} step={step} "
                    f"error_abs_difference="
                    f"{abs(expected_norms[2] - reference_norms[2]):.16e}"
                )

            for step_index, stages in enumerate(oracle_intermediates, start=1):
                for stage_index, intermediate in enumerate(stages, start=1):
                    if not np.all(np.isfinite(intermediate)):
                        failures.append(
                            f"dense oracle {scheme}/step{step_index}/stage"
                            f"{stage_index}: non-finite intermediate state"
                        )
            print(
                f"ORACLE {scheme} gram_residual_norm={oracle_residual:.16e} "
                f"stage_equation_relative_residual={stage_equation_error:.16e}"
            )
            if not math.isfinite(oracle_residual) or oracle_residual <= 1.0e-10:
                failures.append(
                    f"dense oracle {scheme}: residual-sensitive case is not nonzero"
                )
            if (
                not math.isfinite(stage_equation_error)
                or stage_equation_error > STAGE_EQUATION_TOL
            ):
                failures.append(
                    f"dense oracle {scheme}: stage equation residual is "
                    f"{stage_equation_error:.3e}"
                )

            wrong_gram_states, _, _, _ = oracle.run(scheme, gram_kind="h1")
            gram_maximum, gram_relative = compare_vectors(
                oracle_states[-1], wrong_gram_states[-1]
            )
            print(
                f"SENSITIVITY {scheme} wrong_gram_max_abs={gram_maximum:.16e} "
                f"wrong_gram_relative_l2={gram_relative:.16e}"
            )
            if (
                not math.isfinite(gram_maximum)
                or gram_maximum < GRAM_SENSITIVITY_MIN
            ):
                failures.append(
                    f"dense oracle {scheme}: case is insufficiently sensitive "
                    f"to an incorrect H1 Gram ({gram_maximum:.3e})"
                )

            reference_source_states, _, _, _ = oracle.run(
                scheme, source_rule="reference"
            )
            quadrature_maximum, quadrature_relative = compare_vectors(
                oracle_states[-1], reference_source_states[-1]
            )
            print(
                f"QUADRATURE {scheme} discrete_vs_16point_max_abs="
                f"{quadrature_maximum:.16e} relative_l2="
                f"{quadrature_relative:.16e}"
            )
            if not math.isfinite(quadrature_maximum):
                failures.append(
                    f"dense oracle {scheme}: non-finite source quadrature metric"
                )

            scheme_boundaries = [
                value
                for (result_scheme, _), result in all_results.items()
                if result_scheme == scheme
                for step, value in result.boundary_maxima.items()
                if step > 0
            ]
            maximum_boundary = max(scheme_boundaries, default=math.nan)
            if math.isfinite(maximum_boundary) and maximum_boundary > DIRICHLET_TOL:
                blocked.append(
                    f"{scheme}: max boundary-plane coefficient over every step "
                    f"and MPI/OpenMP case is {maximum_boundary:.16e} > "
                    f"{DIRICHLET_TOL:.1e}; public "
                    "MultiStep has no boundary-condition API"
                )
            elif math.isfinite(maximum_boundary):
                print(
                    f"PASS homogeneous Dirichlet diagnostic for {scheme}: "
                    f"maximum={maximum_boundary:.16e}"
                )
            else:
                failures.append(
                    f"{scheme}: boundary diagnostics are missing or non-finite"
                )

        invalid_directory = root / "invalid"
        invalid_directory.mkdir()
        run_invalid_cli_checks(args, invalid_directory, failures)

    for message in failures:
        print(f"FAIL {message}")
    for message in blocked:
        print(f"BLOCKED {message}")

    if failures:
        print(
            f"FAIL transient verification: {len(failures)} failure(s), "
            f"{len(blocked)} blocked contract(s)"
        )
        return 1
    print("PASS non-boundary independent oracle and MPI/OpenMP checks")
    if blocked and not args.allow_known_boundary_blocker:
        print(
            f"BLOCKED transient verification: {len(blocked)} homogeneous-Dirichlet "
            "contract(s) cannot be implemented without changing the protected engine"
        )
        return 2
    if blocked:
        print(
            f"OVERALL BLOCKED-ACKNOWLEDGED homogeneous-Dirichlet "
            f"contracts={len(blocked)}"
        )
    else:
        print("OVERALL PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
