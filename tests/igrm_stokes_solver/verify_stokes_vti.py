#!/usr/bin/env python3
"""Independently verify the controlled Stokes VTI regression output."""

import math
import re
import sys
import xml.etree.ElementTree as ET


RESOLUTION = 50
POINTS_PER_AXIS = RESOLUTION + 1
TOLERANCE = 5.0e-12
FLOAT64_TOKEN = re.compile(r"^[+-]?\d\.\d{16}E[+-]\d{3}$")


class VerificationError(Exception):
    pass


def require(condition, message):
    if not condition:
        raise VerificationError(message)


def parse_int_tuple(value, count, label):
    try:
        result = tuple(int(token) for token in value.split())
    except (AttributeError, ValueError) as error:
        raise VerificationError("invalid {}".format(label)) from error
    require(len(result) == count, "{} has the wrong length".format(label))
    return result


def parse_float_tuple(value, count, label):
    try:
        result = tuple(float(token) for token in value.split())
    except (AttributeError, ValueError) as error:
        raise VerificationError("invalid {}".format(label)) from error
    require(len(result) == count, "{} has the wrong length".format(label))
    require(all(math.isfinite(item) for item in result),
            "{} contains a non-finite value".format(label))
    return result


def parse_values(data_array, expected_count):
    tokens = (data_array.text or "").split()
    require(all(FLOAT64_TOKEN.fullmatch(token) for token in tokens),
            "{} does not use explicit three-digit exponents".format(
                data_array.get("Name")))
    try:
        values = [float(token) for token in tokens]
    except ValueError as error:
        raise VerificationError(
            "{} contains a non-numeric value".format(data_array.get("Name"))
        ) from error
    require(len(values) == expected_count,
            "{} has {} values; expected {}".format(
                data_array.get("Name"), len(values), expected_count))
    require(all(math.isfinite(value) for value in values),
            "{} contains a non-finite value".format(data_array.get("Name")))
    return values


def validate_array(array, name, components):
    require(array.get("type") == "Float64", "{} is not Float64".format(name))
    require(array.get("format") == "ascii", "{} is not ASCII".format(name))
    require(array.get("NumberOfComponents") == str(components),
            "{} has the wrong component count".format(name))


def verify(path):
    root = ET.parse(path).getroot()
    require(root.tag == "VTKFile", "root element is not VTKFile")
    require(root.get("type") == "ImageData", "VTK type is not ImageData")

    image = root.find("ImageData")
    require(image is not None, "missing ImageData")
    extent = (0, RESOLUTION, 0, RESOLUTION, 0, RESOLUTION)
    require(parse_int_tuple(image.get("WholeExtent"), 6, "WholeExtent") == extent,
            "wrong WholeExtent")
    origin = parse_float_tuple(image.get("Origin"), 3, "Origin")
    spacing = parse_float_tuple(image.get("Spacing"), 3, "Spacing")
    require(all(FLOAT64_TOKEN.fullmatch(token)
                for token in image.get("Spacing").split()),
            "Spacing does not use explicit three-digit exponents")
    require(max(abs(value) for value in origin) <= TOLERANCE, "wrong Origin")
    require(max(abs(value - 1.0 / RESOLUTION) for value in spacing) <= TOLERANCE,
            "wrong Spacing")

    piece = image.find("Piece")
    require(piece is not None, "missing Piece")
    require(parse_int_tuple(piece.get("Extent"), 6, "Piece Extent") == extent,
            "wrong Piece Extent")
    point_data = piece.find("PointData")
    require(point_data is not None, "missing PointData")
    require(point_data.get("Scalars") == "Pressure", "wrong active scalar")
    require(point_data.get("Vectors") == "Velocity", "wrong active vector")

    arrays = point_data.findall("DataArray")
    require(len(arrays) == 2, "PointData must contain exactly two arrays")
    by_name = {array.get("Name"): array for array in arrays}
    require(set(by_name) == {"Velocity", "Pressure"}, "wrong DataArray names")
    validate_array(by_name["Velocity"], "Velocity", 3)
    validate_array(by_name["Pressure"], "Pressure", 1)

    point_count = POINTS_PER_AXIS ** 3
    velocity = parse_values(by_name["Velocity"], 3 * point_count)
    pressure = parse_values(by_name["Pressure"], point_count)
    max_velocity_error = 0.0
    max_pressure_error = 0.0

    for iz in range(POINTS_PER_AXIS):
        z = iz / RESOLUTION
        for iy in range(POINTS_PER_AXIS):
            y = iy / RESOLUTION
            for ix in range(POINTS_PER_AXIS):
                x = ix / RESOLUTION
                point = ix + POINTS_PER_AXIS * (iy + POINTS_PER_AXIS * iz)
                expected_velocity = (x + 2.0 * y, 3.0 * y - z,
                                     5.0 * z + 7.0 * x)
                for component, expected in enumerate(expected_velocity):
                    error = abs(velocity[3 * point + component] - expected)
                    max_velocity_error = max(max_velocity_error, error)
                expected_pressure = 11.0 + x - 2.0 * y + 3.0 * z
                max_pressure_error = max(
                    max_pressure_error, abs(pressure[point] - expected_pressure))

    require(max_velocity_error <= TOLERANCE,
            "velocity error {:.3e} exceeds tolerance".format(max_velocity_error))
    require(max_pressure_error <= TOLERANCE,
            "pressure error {:.3e} exceeds tolerance".format(max_pressure_error))
    require(abs(pressure[0] - 11.0) <= TOLERANCE,
            "the pressure constant was not preserved")
    return max_velocity_error, max_pressure_error


def main():
    if len(sys.argv) != 2:
        print("Usage: verify_stokes_vti.py output.vti", file=sys.stderr)
        return 2
    try:
        velocity_error, pressure_error = verify(sys.argv[1])
    except (ET.ParseError, OSError, VerificationError) as error:
        print("FAIL: {}".format(error), file=sys.stderr)
        return 1
    print("OK: Stokes VTI; max velocity error={:.3e}, "
          "max pressure error={:.3e}".format(velocity_error, pressure_error))
    return 0


if __name__ == "__main__":
    sys.exit(main())
