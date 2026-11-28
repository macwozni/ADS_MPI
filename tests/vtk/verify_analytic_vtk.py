#!/usr/bin/env python3
"""Validate controlled analytic exports through the real VTK XML reader."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
from typing import Any, Iterator

from vtk_reader_common import (
    ReaderError,
    VTKUnavailable,
    read_xml_dataset,
    require_vtk,
    vtk_version,
)


ABS_TOL = 5.0e-12
REL_TOL = 5.0e-12
MAX_REPORTED_ERRORS = 20


class Errors:
    """Count every mismatch while retaining only a short diagnostic sample."""

    def __init__(self) -> None:
        self.count = 0
        self.sample: list[str] = []

    def add(self, message: str) -> None:
        self.count += 1
        if len(self.sample) < MAX_REPORTED_ERRORS:
            self.sample.append(message)


def close(actual: float, expected: float) -> bool:
    return math.isclose(actual, expected, abs_tol=ABS_TOL, rel_tol=REL_TOL)


def expected_spacing(
    dimensions: tuple[int, int, int],
    origin: tuple[float, float, float],
    end: tuple[float, float, float],
) -> tuple[float, float, float]:
    return tuple(
        1.0 if count == 1 else (last - first) / (count - 1)
        for count, first, last in zip(dimensions, origin, end)
    )


def expected_points(
    dimensions: tuple[int, int, int],
    origin: tuple[float, float, float],
    spacing: tuple[float, float, float],
) -> Iterator[tuple[int, tuple[int, int, int], tuple[float, float, float]]]:
    """Yield VTK point ids and coordinates in the required X-fastest order."""

    nx, ny, nz = dimensions
    point_id = 0
    for iz in range(nz):
        for iy in range(ny):
            for ix in range(nx):
                yield (
                    point_id,
                    (ix, iy, iz),
                    (
                        origin[0] + ix * spacing[0],
                        origin[1] + iy * spacing[1],
                        origin[2] + iz * spacing[2],
                    ),
                )
                point_id += 1


def check_image_contract(
    path: Path,
    data: Any,
    dimensions: tuple[int, int, int],
    origin: tuple[float, float, float],
    end: tuple[float, float, float],
    errors: Errors,
) -> tuple[float, float, float]:
    expected_extent = (
        0,
        dimensions[0] - 1,
        0,
        dimensions[1] - 1,
        0,
        dimensions[2] - 1,
    )
    point_count = math.prod(dimensions)
    cell_count = math.prod(max(count - 1, 1) for count in dimensions)
    spacing = expected_spacing(dimensions, origin, end)

    if tuple(data.GetExtent()) != expected_extent:
        errors.add(f"{path}: extent {data.GetExtent()} != {expected_extent}")
    if data.GetNumberOfPoints() != point_count:
        errors.add(f"{path}: points {data.GetNumberOfPoints()} != {point_count}")
    if data.GetNumberOfCells() != cell_count:
        errors.add(f"{path}: cells {data.GetNumberOfCells()} != {cell_count}")
    if not all(close(actual, expected) for actual, expected in zip(data.GetOrigin(), origin)):
        errors.add(f"{path}: origin {data.GetOrigin()} != {origin}")
    if not all(close(actual, expected) for actual, expected in zip(data.GetSpacing(), spacing)):
        errors.add(f"{path}: spacing {data.GetSpacing()} != {spacing}")

    expected_bounds = (
        origin[0],
        end[0],
        origin[1],
        end[1],
        origin[2],
        end[2],
    )
    bounds = data.GetBounds()
    if not all(math.isfinite(value) for value in bounds):
        errors.add(f"{path}: bounds contain NaN or infinity: {bounds}")
    elif not all(close(actual, expected) for actual, expected in zip(bounds, expected_bounds)):
        errors.add(f"{path}: bounds {bounds} != {expected_bounds}")
    return spacing


def require_array(
    path: Path, data: Any, name: str, components: int, errors: Errors
) -> Any:
    array = data.GetPointData().GetArray(name)
    if array is None:
        raise ReaderError(f"{path}: missing PointData array {name!r}")
    if array.GetNumberOfComponents() != components:
        errors.add(
            f"{path}:{name}: components {array.GetNumberOfComponents()} != {components}"
        )
    if array.GetNumberOfTuples() != data.GetNumberOfPoints():
        errors.add(
            f"{path}:{name}: tuples {array.GetNumberOfTuples()} "
            f"!= {data.GetNumberOfPoints()}"
        )
    if array.GetDataTypeAsString().lower() != "double":
        errors.add(
            f"{path}:{name}: type {array.GetDataTypeAsString()} != double"
        )
    return array


def finish_result(kind: str, files: list[str], errors: Errors, **metrics: object) -> dict[str, object]:
    return {
        "kind": kind,
        "files": files,
        **metrics,
        "status": "PASS" if errors.count == 0 else "FAIL",
        "error_count": errors.count,
        "errors": errors.sample,
    }


def verify_common(directory: Path) -> dict[str, object]:
    """Check PrintSolution output; the contract is shared by p=1, p=2, and p=4."""

    states = (("step0.vti", 0), ("step7.vti", 1), ("step42.vti", 2))
    dimensions = (31, 31, 31)
    origin = (-2.5, 1.25, -5.5)
    end = (4.0, 8.75, 1.75)
    errors = Errors()
    max_coordinate_error = 0.0
    max_value_error = 0.0
    values_by_state: list[list[float]] = []
    files: list[str] = []

    for filename, state in states:
        path = directory / filename
        files.append(str(path))
        data = read_xml_dataset(path, "vtkImageData")
        spacing = check_image_contract(path, data, dimensions, origin, end, errors)
        result = require_array(path, data, "Result", 1, errors)
        values: list[float] = []
        for point_id, index, expected_point in expected_points(dimensions, origin, spacing):
            actual_point = data.GetPoint(point_id)
            coordinate_error = max(
                abs(actual - expected)
                for actual, expected in zip(actual_point, expected_point)
            )
            max_coordinate_error = max(max_coordinate_error, coordinate_error)
            if not all(
                math.isfinite(actual) and close(actual, expected)
                for actual, expected in zip(actual_point, expected_point)
            ):
                errors.add(
                    f"{path}: point {point_id} index {index} coordinate "
                    f"{actual_point} != {expected_point}"
                )

            actual = result.GetTuple1(point_id)
            x, y, z = expected_point
            expected = 1.0 + 2.0 * x + 3.0 * y + 5.0 * z + 11.0 * state
            max_value_error = max(max_value_error, abs(actual - expected))
            if not math.isfinite(actual) or not close(actual, expected):
                errors.add(
                    f"{path}: point {point_id} index {index} value "
                    f"{actual:.17g} != {expected:.17g}"
                )
            values.append(actual)
        values_by_state.append(values)

    max_increment_error = 0.0
    for before, after in zip(values_by_state, values_by_state[1:]):
        for point_id, (first, second) in enumerate(zip(before, after)):
            increment = second - first
            max_increment_error = max(max_increment_error, abs(increment - 11.0))
            if not math.isfinite(increment) or not close(increment, 11.0):
                errors.add(
                    f"PrintSolution temporal increment at point {point_id}: "
                    f"{increment:.17g} != 11"
                )

    point_count = math.prod(dimensions)
    return finish_result(
        "common-PrintSolution",
        files,
        errors,
        supported_degrees=[1, 2, 4],
        points_per_file=point_count,
        points_checked=len(states) * point_count,
        max_coordinate_error=max_coordinate_error,
        max_value_error=max_value_error,
        max_increment_error=max_increment_error,
    )


def verify_stokes(path: Path) -> dict[str, object]:
    dimensions = (51, 51, 51)
    origin = (0.0, 0.0, 0.0)
    end = (1.0, 1.0, 1.0)
    errors = Errors()
    data = read_xml_dataset(path, "vtkImageData")
    spacing = check_image_contract(path, data, dimensions, origin, end, errors)
    velocity = require_array(path, data, "Velocity", 3, errors)
    pressure = require_array(path, data, "Pressure", 1, errors)
    max_coordinate_error = 0.0
    max_velocity_error = 0.0
    max_pressure_error = 0.0

    for point_id, index, expected_point in expected_points(dimensions, origin, spacing):
        actual_point = data.GetPoint(point_id)
        coordinate_error = max(
            abs(actual - expected)
            for actual, expected in zip(actual_point, expected_point)
        )
        max_coordinate_error = max(max_coordinate_error, coordinate_error)
        if not all(
            math.isfinite(actual) and close(actual, expected)
            for actual, expected in zip(actual_point, expected_point)
        ):
            errors.add(
                f"{path}: point {point_id} index {index} coordinate "
                f"{actual_point} != {expected_point}"
            )

        x, y, z = expected_point
        actual_velocity = velocity.GetTuple3(point_id)
        expected_velocity = (x + 2.0 * y, 3.0 * y - z, 5.0 * z + 7.0 * x)
        for component, (actual, expected) in enumerate(
            zip(actual_velocity, expected_velocity)
        ):
            max_velocity_error = max(max_velocity_error, abs(actual - expected))
            if not math.isfinite(actual) or not close(actual, expected):
                errors.add(
                    f"{path}: velocity point {point_id} index {index} "
                    f"component {component}: {actual:.17g} != {expected:.17g}"
                )

        actual_pressure = pressure.GetTuple1(point_id)
        expected_pressure = 11.0 + x - 2.0 * y + 3.0 * z
        max_pressure_error = max(max_pressure_error, abs(actual_pressure - expected_pressure))
        if not math.isfinite(actual_pressure) or not close(actual_pressure, expected_pressure):
            errors.add(
                f"{path}: pressure point {point_id} index {index}: "
                f"{actual_pressure:.17g} != {expected_pressure:.17g}"
            )

    point_count = math.prod(dimensions)
    return finish_result(
        "Stokes-Velocity-Pressure",
        [str(path)],
        errors,
        points_per_file=point_count,
        points_checked=point_count,
        max_coordinate_error=max_coordinate_error,
        max_velocity_error=max_velocity_error,
        max_pressure_error=max_pressure_error,
        pressure_at_origin=pressure.GetTuple1(0),
    )


def verify_pollution(prefix: Path) -> dict[str, object]:
    dimensions = (5, 5, 5)
    origin = (0.0, 0.0, 0.0)
    end = (4.0, 4.0, 4.0)
    errors = Errors()
    files: list[str] = []
    values_by_state: list[list[float]] = []
    max_coordinate_error = 0.0
    max_value_error = 0.0

    for state in range(3):
        path = Path(f"{prefix}_{state}.vti")
        files.append(str(path))
        data = read_xml_dataset(path, "vtkImageData")
        spacing = check_image_contract(path, data, dimensions, origin, end, errors)
        result = require_array(path, data, "Result", 1, errors)
        values: list[float] = []
        for point_id, index, expected_point in expected_points(dimensions, origin, spacing):
            actual_point = data.GetPoint(point_id)
            coordinate_error = max(
                abs(actual - expected)
                for actual, expected in zip(actual_point, expected_point)
            )
            max_coordinate_error = max(max_coordinate_error, coordinate_error)
            if not all(
                math.isfinite(actual) and close(actual, expected)
                for actual, expected in zip(actual_point, expected_point)
            ):
                errors.add(
                    f"{path}: point {point_id} index {index} coordinate "
                    f"{actual_point} != {expected_point}"
                )

            actual = result.GetTuple1(point_id)
            x, y, z = expected_point
            expected = 1.0 + 2.0 * x + 3.0 * y + 5.0 * z + 11.0 * state
            max_value_error = max(max_value_error, abs(actual - expected))
            if not math.isfinite(actual) or not close(actual, expected):
                errors.add(
                    f"{path}: point {point_id} index {index} value "
                    f"{actual:.17g} != {expected:.17g}"
                )
            values.append(actual)
        values_by_state.append(values)

    max_increment_error = 0.0
    for before, after in zip(values_by_state, values_by_state[1:]):
        for point_id, (first, second) in enumerate(zip(before, after)):
            increment = second - first
            max_increment_error = max(max_increment_error, abs(increment - 11.0))
            if not math.isfinite(increment) or not close(increment, 11.0):
                errors.add(
                    f"Pollution temporal increment at point {point_id}: "
                    f"{increment:.17g} != 11"
                )

    point_count = math.prod(dimensions)
    return finish_result(
        "Pollution-Result",
        files,
        errors,
        points_per_file=point_count,
        points_checked=3 * point_count,
        max_coordinate_error=max_coordinate_error,
        max_value_error=max_value_error,
        max_increment_error=max_increment_error,
    )


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Read analytic VTI output through VTK and check every sample."
    )
    parser.add_argument("--output", type=Path, help="optional JSON result path")
    subparsers = parser.add_subparsers(dest="kind", required=True)
    common = subparsers.add_parser("common", help="validate PrintSolution output")
    common.add_argument("directory", type=Path)
    stokes = subparsers.add_parser("stokes", help="validate Stokes output")
    stokes.add_argument("file", type=Path)
    pollution = subparsers.add_parser("pollution", help="validate Pollution output")
    pollution.add_argument("prefix", type=Path)
    return parser.parse_args()


def main() -> int:
    arguments = parse_arguments()
    try:
        require_vtk()
    except VTKUnavailable as error:
        print(f"NOT RUN: real VTK analytic validation unavailable: {error}", file=sys.stderr)
        return 2

    try:
        if arguments.kind == "common":
            result = verify_common(arguments.directory.resolve())
        elif arguments.kind == "stokes":
            result = verify_stokes(arguments.file.resolve())
        else:
            result = verify_pollution(arguments.prefix.resolve())
    except (OSError, ReaderError, RuntimeError) as error:
        result = {
            "kind": arguments.kind,
            "status": "FAIL",
            "error_count": 1,
            "errors": [str(error)],
        }

    document = {
        "reader": "vtkXMLImageDataReader",
        "vtk_version": vtk_version(),
        "absolute_tolerance": ABS_TOL,
        "relative_tolerance": REL_TOL,
        "result": result,
    }
    rendered = json.dumps(document, indent=2, sort_keys=True)
    if arguments.output:
        arguments.output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)
    return 0 if result["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
