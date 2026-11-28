#!/usr/bin/env python3
"""Independently verify three controlled Pollution VTI regression outputs."""

import math
import re
import sys
import xml.etree.ElementTree as ET


RESOLUTION = 4
POINTS_PER_AXIS = RESOLUTION + 1
TOLERANCE = 5.0e-12
FLOAT64_TOKEN = re.compile(r"^[+-]?\d\.\d{16}E[+-]\d{3}$")


class VerificationError(Exception):
    pass


def require(condition, message):
    if not condition:
        raise VerificationError(message)


def parse_tuple(value, conversion, count, label):
    try:
        result = tuple(conversion(token) for token in value.split())
    except (AttributeError, ValueError) as error:
        raise VerificationError("invalid {}".format(label)) from error
    require(len(result) == count, "{} has the wrong length".format(label))
    return result


def verify_file(path, step):
    root = ET.parse(path).getroot()
    require(root.tag == "VTKFile", "{}: root is not VTKFile".format(path))
    require(root.get("type") == "ImageData",
            "{}: VTK type is not ImageData".format(path))
    image = root.find("ImageData")
    require(image is not None, "{}: missing ImageData".format(path))

    extent = (0, RESOLUTION, 0, RESOLUTION, 0, RESOLUTION)
    require(parse_tuple(image.get("WholeExtent"), int, 6, "WholeExtent") == extent,
            "{}: wrong WholeExtent".format(path))
    origin = parse_tuple(image.get("Origin"), float, 3, "Origin")
    spacing = parse_tuple(image.get("Spacing"), float, 3, "Spacing")
    require(all(FLOAT64_TOKEN.fullmatch(token)
                for token in image.get("Spacing").split()),
            "{}: Spacing lacks explicit three-digit exponents".format(path))
    require(all(math.isfinite(value) for value in origin + spacing),
            "{}: non-finite geometry".format(path))
    require(max(abs(value) for value in origin) <= TOLERANCE,
            "{}: wrong Origin".format(path))
    require(max(abs(value - 1.0) for value in spacing) <= TOLERANCE,
            "{}: wrong Spacing".format(path))

    piece = image.find("Piece")
    require(piece is not None, "{}: missing Piece".format(path))
    require(parse_tuple(piece.get("Extent"), int, 6, "Piece Extent") == extent,
            "{}: wrong Piece Extent".format(path))
    point_data = piece.find("PointData")
    require(point_data is not None, "{}: missing PointData".format(path))
    require(point_data.get("Scalars") == "Result",
            "{}: wrong active scalar".format(path))
    arrays = point_data.findall("DataArray")
    require(len(arrays) == 1 and arrays[0].get("Name") == "Result",
            "{}: expected only the Result array".format(path))
    array = arrays[0]
    require(array.get("type") == "Float64",
            "{}: Result is not Float64".format(path))
    require(array.get("format") == "ascii",
            "{}: Result is not ASCII".format(path))
    require(array.get("NumberOfComponents") == "1",
            "{}: Result is not scalar".format(path))

    tokens = (array.text or "").split()
    require(all(FLOAT64_TOKEN.fullmatch(token) for token in tokens),
            "{}: Result lacks explicit three-digit exponents".format(path))
    try:
        values = [float(token) for token in tokens]
    except ValueError as error:
        raise VerificationError(
            "{}: Result contains a non-numeric value".format(path)) from error
    point_count = POINTS_PER_AXIS ** 3
    require(len(values) == point_count,
            "{}: Result has {} values; expected {}".format(
                path, len(values), point_count))
    require(all(math.isfinite(value) for value in values),
            "{}: Result contains a non-finite value".format(path))

    max_error = 0.0
    for iz in range(POINTS_PER_AXIS):
        z = float(iz)
        for iy in range(POINTS_PER_AXIS):
            y = float(iy)
            for ix in range(POINTS_PER_AXIS):
                x = float(ix)
                point = ix + POINTS_PER_AXIS * (iy + POINTS_PER_AXIS * iz)
                expected = 1.0 + 2.0 * x + 3.0 * y + 5.0 * z + 11.0 * step
                max_error = max(max_error, abs(values[point] - expected))
    require(max_error <= TOLERANCE,
            "{}: scalar error {:.3e} exceeds tolerance".format(path, max_error))
    return values, max_error


def main():
    if len(sys.argv) != 4:
        print("Usage: verify_pollution_vti.py step0.vti step1.vti step2.vti",
              file=sys.stderr)
        return 2
    try:
        states = [verify_file(path, step) for step, path in enumerate(sys.argv[1:])]
        for step in (1, 2):
            previous = states[step - 1][0]
            current = states[step][0]
            drift = max(abs((new - old) - 11.0)
                        for old, new in zip(previous, current))
            require(drift <= TOLERANCE,
                    "step {} increment error {:.3e} exceeds tolerance".format(
                        step, drift))
    except (ET.ParseError, OSError, VerificationError) as error:
        print("FAIL: {}".format(error), file=sys.stderr)
        return 1
    print("OK: Pollution VTI steps 0..2; max scalar error={:.3e}".format(
        max(state[1] for state in states)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
