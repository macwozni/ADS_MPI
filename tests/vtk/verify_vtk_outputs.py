#!/usr/bin/env python3
"""Validate production VTI/VTS output with a real VTK Python reader."""

from __future__ import annotations

import argparse
import json
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

from vtk_reader_common import (
    ReaderError,
    VTKUnavailable,
    read_xml_dataset,
    require_result_array,
    vtk_version,
)

TOLERANCE = 1.0e-12


@dataclass(frozen=True)
class ImageCase:
    filename: str
    dimensions: tuple[int, int, int]
    origin: tuple[float, float, float]
    spacing: tuple[float, float, float]


IMAGE_CASES = (
    ImageCase("reader_image.vti", (3, 2, 4), (-2.0, 1.0, -1.0), (2.5, 3.0, 1.0)),
    ImageCase(
        "reader_singleton_x.vti",
        (1, 3, 4),
        (-2.5, 1.25, -5.5),
        (1.0, 0.5, 2.0),
    ),
    ImageCase(
        "reader_singleton_y.vti",
        (3, 1, 4),
        (-4.5, 2.75, -3.0),
        (1.75, 1.0, 1.5),
    ),
    ImageCase(
        "reader_singleton_z.vti",
        (3, 4, 1),
        (0.5, -7.25, 9.0),
        (2.5, 0.5, 1.0),
    ),
    ImageCase(
        "reader_singleton_all.vti",
        (1, 1, 1),
        (-3.0, 2.0, 5.0),
        (1.0, 1.0, 1.0),
    ),
)


def close(actual: float, expected: float) -> bool:
    return math.isclose(actual, expected, rel_tol=0.0, abs_tol=TOLERANCE)


def require_tuple_close(
    label: str, actual: Iterable[float], expected: Iterable[float]
) -> None:
    actual_tuple = tuple(float(value) for value in actual)
    expected_tuple = tuple(float(value) for value in expected)
    if len(actual_tuple) != len(expected_tuple) or any(
        not close(got, want) for got, want in zip(actual_tuple, expected_tuple)
    ):
        raise ReaderError(f"{label}: got {actual_tuple}, expected {expected_tuple}")


def controlled_value(x: float, y: float, z: float) -> float:
    return 17.0 + 2.0 * x - 3.0 * y + 5.0 * z


def validate_image(directory: Path, case: ImageCase) -> dict[str, Any]:
    path = directory / case.filename
    dataset = read_xml_dataset(path, "vtkImageData")
    nx, ny, nz = case.dimensions
    point_count = nx * ny * nz

    expected_extent = (0, nx - 1, 0, ny - 1, 0, nz - 1)
    if tuple(dataset.GetExtent()) != expected_extent:
        raise ReaderError(
            f"{path}: extent {tuple(dataset.GetExtent())}, expected {expected_extent}"
        )
    if tuple(dataset.GetDimensions()) != case.dimensions:
        raise ReaderError(
            f"{path}: dimensions {tuple(dataset.GetDimensions())}, "
            f"expected {case.dimensions}"
        )
    require_tuple_close(f"{path}: origin", dataset.GetOrigin(), case.origin)
    require_tuple_close(f"{path}: spacing", dataset.GetSpacing(), case.spacing)
    if dataset.GetNumberOfPoints() != point_count:
        raise ReaderError(
            f"{path}: {dataset.GetNumberOfPoints()} points, expected {point_count}"
        )

    values = require_result_array(dataset, path, point_count)
    max_coordinate_error = 0.0
    max_index_error = 0.0
    max_value_error = 0.0

    for iz in range(nz):
        for iy in range(ny):
            for ix in range(nx):
                point_id = ix + nx * (iy + ny * iz)
                expected_point = (
                    case.origin[0] + ix * case.spacing[0],
                    case.origin[1] + iy * case.spacing[1],
                    case.origin[2] + iz * case.spacing[2],
                )
                point = tuple(float(value) for value in dataset.GetPoint(point_id))
                coordinate_errors = tuple(
                    abs(got - want) for got, want in zip(point, expected_point)
                )
                max_coordinate_error = max(max_coordinate_error, *coordinate_errors)
                require_tuple_close(f"{path}: point {point_id}", point, expected_point)

                expected_value = controlled_value(*expected_point)
                value = float(values.GetTuple1(point_id))
                max_value_error = max(max_value_error, abs(value - expected_value))
                if not close(value, expected_value):
                    raise ReaderError(
                        f"{path}: Result[{point_id}]={value}, expected {expected_value}"
                    )

                continuous_index = [math.nan, math.nan, math.nan]
                dataset.TransformPhysicalPointToContinuousIndex(
                    point, continuous_index
                )
                expected_index = (float(ix), float(iy), float(iz))
                index_errors = tuple(
                    abs(got - want)
                    for got, want in zip(continuous_index, expected_index)
                )
                max_index_error = max(max_index_error, *index_errors)
                require_tuple_close(
                    f"{path}: continuous index for point {point_id}",
                    continuous_index,
                    expected_index,
                )

                found = int(dataset.FindPoint(point))
                if found != point_id:
                    raise ReaderError(
                        f"{path}: FindPoint(point {point_id}) returned {found}"
                    )

    return {
        "file": case.filename,
        "dimensions": list(case.dimensions),
        "points": point_count,
        "max_coordinate_error": max_coordinate_error,
        "max_continuous_index_error": max_index_error,
        "max_value_error": max_value_error,
    }


def validate_structured(directory: Path) -> dict[str, Any]:
    path = directory / "reader_structured.vts"
    dataset = read_xml_dataset(path, "vtkStructuredGrid")
    dimensions = (3, 2, 4)
    point_count = math.prod(dimensions)
    actual_dimensions = [0, 0, 0]
    dataset.GetDimensions(actual_dimensions)
    if tuple(dataset.GetExtent()) != (0, 2, 0, 1, 0, 3):
        raise ReaderError(f"{path}: unexpected extent {tuple(dataset.GetExtent())}")
    if tuple(actual_dimensions) != dimensions:
        raise ReaderError(f"{path}: unexpected dimensions {tuple(actual_dimensions)}")
    if dataset.GetNumberOfPoints() != point_count:
        raise ReaderError(f"{path}: unexpected point count {dataset.GetNumberOfPoints()}")

    values = require_result_array(dataset, path, point_count)
    z_axis = (-1.0, -0.75, 0.5, 2.0)
    max_coordinate_error = 0.0
    max_value_error = 0.0
    nx, ny, nz = dimensions
    for iz in range(nz):
        for iy in range(ny):
            for ix in range(nx):
                point_id = ix + nx * (iy + ny * iz)
                expected_point = (
                    -2.0 + 1.4 * ix + 0.05 * iy,
                    1.0 + 0.6 * iy**2 + 0.02 * iz,
                    z_axis[iz] + 0.03 * ix,
                )
                point = tuple(float(value) for value in dataset.GetPoint(point_id))
                errors = tuple(
                    abs(got - want) for got, want in zip(point, expected_point)
                )
                max_coordinate_error = max(max_coordinate_error, *errors)
                require_tuple_close(f"{path}: point {point_id}", point, expected_point)
                expected_value = controlled_value(*expected_point)
                value = float(values.GetTuple1(point_id))
                max_value_error = max(max_value_error, abs(value - expected_value))
                if not close(value, expected_value):
                    raise ReaderError(
                        f"{path}: Result[{point_id}]={value}, expected {expected_value}"
                    )

    return {
        "file": path.name,
        "dimensions": list(dimensions),
        "points": point_count,
        "max_coordinate_error": max_coordinate_error,
        "max_value_error": max_value_error,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path, help="directory containing reader_*.vti/vts")
    parser.add_argument("--json", type=Path, dest="json_path")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    try:
        version = vtk_version()
        image_results = [validate_image(args.directory, case) for case in IMAGE_CASES]
        structured_result = validate_structured(args.directory)
    except VTKUnavailable as exc:
        print(f"NOT RUN: real VTK reader unavailable: {exc}", file=sys.stderr)
        return 2
    except (ReaderError, OSError) as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        return 1

    result = {
        "status": "PASS",
        "vtk_version": version,
        "image_cases": image_results,
        "structured_case": structured_result,
    }
    if args.json_path is not None:
        args.json_path.parent.mkdir(parents=True, exist_ok=True)
        args.json_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    print(f"PASS: real VTK {version} validated VTI/VTS and singleton transforms")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
