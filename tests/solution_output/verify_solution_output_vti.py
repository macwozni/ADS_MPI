#!/usr/bin/env python3
"""Verify real PrintSolution VTI output without third-party readers."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET


EXPECTED_EXTENT = (0, 30, 0, 30, 0, 30)
EXPECTED_ORIGIN = (-2.5, 1.25, -5.5)
EXPECTED_END = (4.0, 8.75, 1.75)
EXPECTED_SPACING = tuple(
    (last - first) / 30.0
    for first, last in zip(EXPECTED_ORIGIN, EXPECTED_END)
)
EXPECTED_POINT_COUNT = 31**3
EXPECTED_STATES = {
    "step0.vti": 0,
    "step7.vti": 1,
    "step42.vti": 2,
}
ABS_TOLERANCE = 2.0e-12
REL_TOLERANCE = 2.0e-12


class VerificationError(RuntimeError):
    """An emitted file does not satisfy the controlled VTI contract."""


@dataclass(frozen=True)
class ImageData:
    extent: tuple[int, ...]
    origin: tuple[float, ...]
    spacing: tuple[float, ...]
    values: tuple[float, ...]


def local_tag(element: ET.Element) -> str:
    return element.tag.rsplit("}", 1)[-1]


def first_element(root: ET.Element, tag: str) -> ET.Element:
    for element in root.iter():
        if local_tag(element) == tag:
            return element
    raise VerificationError(f"missing {tag} element")


def parse_int_tuple(value: str, label: str) -> tuple[int, ...]:
    try:
        return tuple(int(item) for item in value.split())
    except ValueError as error:
        raise VerificationError(f"invalid {label}: {value!r}") from error


def parse_float_tuple(value: str, label: str) -> tuple[float, ...]:
    try:
        result = tuple(float(item) for item in value.split())
    except ValueError as error:
        raise VerificationError(f"invalid {label}: {value!r}") from error
    if not all(math.isfinite(item) for item in result):
        raise VerificationError(f"{label} contains NaN or infinity")
    return result


def close_tuple(
    actual: tuple[float, ...], expected: tuple[float, ...], tolerance: float
) -> bool:
    return len(actual) == len(expected) and all(
        math.isclose(left, right, rel_tol=0.0, abs_tol=tolerance)
        for left, right in zip(actual, expected)
    )


def read_image(path: Path) -> ImageData:
    if not path.is_file():
        raise VerificationError(f"missing output file: {path.name}")
    try:
        root = ET.parse(path).getroot()
    except ET.ParseError as error:
        raise VerificationError(f"{path.name}: malformed XML: {error}") from error

    if local_tag(root) != "VTKFile" or root.get("type") != "ImageData":
        raise VerificationError(f"{path.name}: root is not VTK ImageData")
    if root.get("version") != "0.1" or root.get("byte_order") != "LittleEndian":
        raise VerificationError(
            f"{path.name}: unexpected VTK version or byte order"
        )

    image = first_element(root, "ImageData")
    try:
        extent = parse_int_tuple(image.attrib["WholeExtent"], "WholeExtent")
        origin = parse_float_tuple(image.attrib["Origin"], "Origin")
        spacing = parse_float_tuple(image.attrib["Spacing"], "Spacing")
    except KeyError as error:
        raise VerificationError(
            f"{path.name}: missing ImageData attribute {error.args[0]}"
        ) from error

    if extent != EXPECTED_EXTENT:
        raise VerificationError(
            f"{path.name}: extent {extent}, expected {EXPECTED_EXTENT}"
        )
    if not close_tuple(origin, EXPECTED_ORIGIN, 1.0e-14):
        raise VerificationError(
            f"{path.name}: origin {origin}, expected {EXPECTED_ORIGIN}"
        )
    if not close_tuple(spacing, EXPECTED_SPACING, 1.0e-14):
        raise VerificationError(
            f"{path.name}: spacing {spacing}, expected {EXPECTED_SPACING}"
        )

    piece = first_element(root, "Piece")
    try:
        piece_extent = parse_int_tuple(piece.attrib["Extent"], "Piece Extent")
    except KeyError as error:
        raise VerificationError(f"{path.name}: Piece has no Extent") from error
    if piece_extent != EXPECTED_EXTENT:
        raise VerificationError(
            f"{path.name}: Piece extent {piece_extent}, expected {EXPECTED_EXTENT}"
        )

    point_data = first_element(root, "PointData")
    if point_data.get("Scalars") != "Result":
        raise VerificationError(f"{path.name}: PointData Scalars is not Result")

    arrays = [
        element
        for element in point_data
        if local_tag(element) == "DataArray" and element.get("Name") == "Result"
    ]
    if len(arrays) != 1:
        raise VerificationError(
            f"{path.name}: expected one Result DataArray, found {len(arrays)}"
        )
    result = arrays[0]
    if result.get("type") != "Float64" or result.get("format") != "ascii":
        raise VerificationError(
            f"{path.name}: Result must be an ASCII Float64 DataArray"
        )
    if result.get("NumberOfComponents", "1") != "1":
        raise VerificationError(f"{path.name}: Result must be scalar")

    values = parse_float_tuple(result.text or "", "Result values")
    if len(values) != EXPECTED_POINT_COUNT:
        raise VerificationError(
            f"{path.name}: {len(values)} values, expected {EXPECTED_POINT_COUNT}"
        )
    return ImageData(extent, origin, spacing, values)


def affine_value(x: float, y: float, z: float, state: int) -> float:
    return 1.0 + 2.0 * x + 3.0 * y + 5.0 * z + 11.0 * state


def verify_values(path: Path, data: ImageData, state: int) -> None:
    index = 0
    maximum_error = -1.0
    maximum_location = (0, 0, 0)
    maximum_pair = (0.0, 0.0)
    for iz in range(31):
        z = data.origin[2] + iz * data.spacing[2]
        for iy in range(31):
            y = data.origin[1] + iy * data.spacing[1]
            for ix in range(31):
                x = data.origin[0] + ix * data.spacing[0]
                expected = affine_value(x, y, z, state)
                actual = data.values[index]
                error = abs(actual - expected)
                if error > maximum_error:
                    maximum_error = error
                    maximum_location = (ix, iy, iz)
                    maximum_pair = (actual, expected)
                if not math.isclose(
                    actual,
                    expected,
                    rel_tol=REL_TOLERANCE,
                    abs_tol=ABS_TOLERANCE,
                ):
                    raise VerificationError(
                        f"{path.name}: value {index} at {maximum_location}: "
                        f"got {actual:.17g}, expected {expected:.17g}"
                    )
                index += 1
    print(
        f"PASS {path.name}: {index} X-fastest affine samples; "
        f"max error {maximum_error:.3g} at {maximum_location} "
        f"({maximum_pair[0]:.12g} vs {maximum_pair[1]:.12g})"
    )


def verify_temporal_offsets(images: dict[str, ImageData]) -> None:
    ordered = [images[name].values for name in EXPECTED_STATES]
    for first, second in zip(ordered, ordered[1:]):
        for index, (before, after) in enumerate(zip(first, second)):
            if not math.isclose(
                after - before, 11.0, rel_tol=REL_TOLERANCE, abs_tol=ABS_TOLERANCE
            ):
                raise VerificationError(
                    f"temporal increment at value {index} is {after - before:.17g}, "
                    "expected 11"
                )
    print("PASS three temporal states have the expected +11 affine increment")


def verify_directory(directory: Path) -> dict[str, ImageData]:
    directory = directory.resolve()
    if not directory.is_dir():
        raise VerificationError(f"not a directory: {directory}")

    unexpected = sorted(
        path.name
        for path in directory.glob("step*.vti")
        if path.name not in EXPECTED_STATES
    )
    if unexpected:
        raise VerificationError(f"unexpected VTI outputs: {', '.join(unexpected)}")

    images: dict[str, ImageData] = {}
    for filename, state in EXPECTED_STATES.items():
        path = directory / filename
        data = read_image(path)
        verify_values(path, data, state)
        images[filename] = data
    verify_temporal_offsets(images)
    return images


def compare_directories(
    reference: dict[str, ImageData], candidate: dict[str, ImageData]
) -> None:
    maximum_difference = -1.0
    maximum_location = ("", -1)
    comparisons = 0
    for filename in EXPECTED_STATES:
        left = reference[filename]
        right = candidate[filename]
        if left.extent != right.extent:
            raise VerificationError(
                f"{filename}: process configurations have different extents"
            )
        if not close_tuple(left.origin, right.origin, 1.0e-14):
            raise VerificationError(
                f"{filename}: process configurations have different origins"
            )
        if not close_tuple(left.spacing, right.spacing, 1.0e-14):
            raise VerificationError(
                f"{filename}: process configurations have different spacing"
            )
        if len(left.values) != len(right.values):
            raise VerificationError(
                f"{filename}: process configurations have different point counts"
            )
        for index, (first, second) in enumerate(zip(left.values, right.values)):
            difference = abs(first - second)
            if difference > maximum_difference:
                maximum_difference = difference
                maximum_location = (filename, index)
            if not math.isclose(
                first,
                second,
                rel_tol=REL_TOLERANCE,
                abs_tol=ABS_TOLERANCE,
            ):
                raise VerificationError(
                    f"{filename}: process configurations differ at value {index}: "
                    f"{first:.17g} versus {second:.17g}"
                )
            comparisons += 1
    print(
        f"PASS process-configuration comparison: {comparisons} values; "
        f"max difference {maximum_difference:.3g} at "
        f"{maximum_location[0]} value {maximum_location[1]}"
    )


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "directories",
        nargs="+",
        type=Path,
        metavar="DIRECTORY",
        help=(
            "one directory containing step*.vti, or two directories to verify "
            "and compare point by point"
        ),
    )
    return parser.parse_args()


def main() -> int:
    arguments = parse_arguments()
    try:
        if len(arguments.directories) > 2:
            raise VerificationError("expected one or two output directories")
        verified = [verify_directory(path) for path in arguments.directories]
        if len(verified) == 2:
            compare_directories(verified[0], verified[1])
    except VerificationError as error:
        print(f"FAIL {error}", file=sys.stderr)
        return 1
    if len(verified) == 2:
        print("OK (real PrintSolution VTI outputs verified and compared)")
    else:
        print("OK (real PrintSolution VTI output verified)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
