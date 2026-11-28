#!/usr/bin/env python3
"""Compare version-1 Pollution DPG parallel-run snapshots.

The accepted format is deliberately strict and starts with
``pollution_dpg_snapshot_v1``.  Each candidate is checked against the reference
with the standard mixed criterion

    max_abs <= abs_tol + rel_tol * reference_scale

where ``reference_scale`` is the largest absolute reference value in the
category.  The report also includes normalized maximum and L2 error norms;
neither diagnostic is substituted for the mixed acceptance criterion.

The default absolute and relative tolerances are both 1e-12.  This is roughly
4500 binary64 machine epsilons: tight enough to detect solver drift while
allowing harmless changes in MPI/OpenMP reduction ordering.
"""

import argparse
from dataclasses import dataclass
import math
from pathlib import Path
import sys
from typing import List, Optional, Sequence, Tuple


FORMAT_VERSION = "pollution_dpg_snapshot_v1"
DEFAULT_TOLERANCE = 1.0e-12


class SnapshotError(Exception):
    """A concise, user-facing snapshot or comparison error."""


@dataclass(frozen=True)
class Snapshot:
    path: Path
    shape: Tuple[int, int, int]
    coefficients: Tuple[float, ...]
    sample_coordinate_text: Tuple[Tuple[str, str, str], ...]
    field_values: Tuple[float, ...]
    phase_l2: Tuple[float, ...]


class _LineReader:
    def __init__(self, path: Path, lines: Sequence[str]) -> None:
        self.path = path
        self.lines = lines
        self.index = 0

    def take(self, description: str) -> str:
        if self.index >= len(self.lines):
            raise SnapshotError(
                "{}: expected {}, reached end of file".format(
                    self.path, description
                )
            )
        line_number = self.index + 1
        line = self.lines[self.index]
        self.index += 1
        stripped = line.strip()
        if not stripped:
            raise SnapshotError(
                "{}:{}: unexpected blank line while reading {}".format(
                    self.path, line_number, description
                )
            )
        return stripped

    def expect(self, literal: str) -> None:
        actual = self.take(repr(literal))
        if actual != literal:
            raise SnapshotError(
                "{}:{}: expected {!r}, got {!r}".format(
                    self.path, self.index, literal, actual
                )
            )

    def require_end(self) -> None:
        if self.index != len(self.lines):
            raise SnapshotError(
                "{}:{}: unexpected content after 'end'".format(
                    self.path, self.index + 1
                )
            )


def _parse_integer_directive(
    reader: _LineReader, keyword: str, positive: bool
) -> int:
    line = reader.take("{} VALUE".format(keyword))
    fields = line.split()
    if len(fields) != 2 or fields[0] != keyword:
        raise SnapshotError(
            "{}:{}: expected '{} VALUE', got {!r}".format(
                reader.path, reader.index, keyword, line
            )
        )
    try:
        value = int(fields[1])
    except ValueError:
        raise SnapshotError(
            "{}:{}: invalid integer {!r} for {}".format(
                reader.path, reader.index, fields[1], keyword
            )
        )
    if positive and value <= 0:
        raise SnapshotError(
            "{}:{}: {} must be positive, got {}".format(
                reader.path, reader.index, keyword, value
            )
        )
    if not positive and value < 0:
        raise SnapshotError(
            "{}:{}: {} must be nonnegative, got {}".format(
                reader.path, reader.index, keyword, value
            )
        )
    return value


def _parse_finite(token: str, path: Path, line_number: int) -> float:
    try:
        value = float(token)
    except ValueError:
        raise SnapshotError(
            "{}:{}: invalid floating-point value {!r}".format(
                path, line_number, token
            )
        )
    if not math.isfinite(value):
        raise SnapshotError(
            "{}:{}: non-finite floating-point value {!r}".format(
                path, line_number, token
            )
        )
    return value


def _parse_scalar_block(
    reader: _LineReader, count: int, description: str
) -> Tuple[float, ...]:
    values: List[float] = []
    for _ in range(count):
        line = reader.take(description)
        fields = line.split()
        if len(fields) != 1:
            raise SnapshotError(
                "{}:{}: expected one {} value, got {!r}".format(
                    reader.path, reader.index, description, line
                )
            )
        values.append(_parse_finite(fields[0], reader.path, reader.index))
    return tuple(values)


def read_snapshot(path: Path) -> Snapshot:
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as exc:
        raise SnapshotError("{}: cannot read snapshot: {}".format(path, exc))

    lines = text.splitlines()
    while lines and not lines[-1].strip():
        lines.pop()
    reader = _LineReader(path, lines)

    reader.expect(FORMAT_VERSION)

    shape_line = reader.take("shape NX NY NZ")
    shape_fields = shape_line.split()
    if len(shape_fields) != 4 or shape_fields[0] != "shape":
        raise SnapshotError(
            "{}:{}: expected 'shape NX NY NZ', got {!r}".format(
                path, reader.index, shape_line
            )
        )
    try:
        shape = tuple(int(token) for token in shape_fields[1:])
    except ValueError:
        raise SnapshotError(
            "{}:{}: shape dimensions must be integers".format(
                path, reader.index
            )
        )
    if any(dimension <= 0 for dimension in shape):
        raise SnapshotError(
            "{}:{}: shape dimensions must be positive, got {}".format(
                path, reader.index, shape
            )
        )

    coefficient_count = _parse_integer_directive(
        reader, "coefficient_count", positive=True
    )
    expected_count = shape[0] * shape[1] * shape[2]
    if coefficient_count != expected_count:
        raise SnapshotError(
            "{}:{}: coefficient_count {} does not match shape product {}".format(
                path, reader.index, coefficient_count, expected_count
            )
        )
    reader.expect("coefficients")
    coefficients = _parse_scalar_block(
        reader, coefficient_count, "coefficient"
    )

    sample_count = _parse_integer_directive(
        reader, "sample_count", positive=True
    )
    reader.expect("samples")
    coordinate_text: List[Tuple[str, str, str]] = []
    field_values: List[float] = []
    for _ in range(sample_count):
        line = reader.take("sample x y z value")
        fields = line.split()
        if len(fields) != 4:
            raise SnapshotError(
                "{}:{}: expected four sample values, got {!r}".format(
                    path, reader.index, line
                )
            )
        for token in fields:
            _parse_finite(token, path, reader.index)
        coordinate_text.append((fields[0], fields[1], fields[2]))
        field_values.append(float(fields[3]))

    phase_count = _parse_integer_directive(
        reader, "phase_count", positive=True
    )
    reader.expect("phase_l2")
    phase_l2 = _parse_scalar_block(reader, phase_count, "phase L2")
    reader.expect("end")
    reader.require_end()

    return Snapshot(
        path=path,
        shape=(shape[0], shape[1], shape[2]),
        coefficients=coefficients,
        sample_coordinate_text=tuple(coordinate_text),
        field_values=tuple(field_values),
        phase_l2=phase_l2,
    )


def _check_layout(reference: Snapshot, candidate: Snapshot) -> None:
    if candidate.shape != reference.shape:
        raise SnapshotError(
            "{}: shape {} does not match reference shape {}".format(
                candidate.path, candidate.shape, reference.shape
            )
        )
    if len(candidate.coefficients) != len(reference.coefficients):
        raise SnapshotError(
            "{}: coefficient count {} does not match reference count {}".format(
                candidate.path,
                len(candidate.coefficients),
                len(reference.coefficients),
            )
        )
    if len(candidate.field_values) != len(reference.field_values):
        raise SnapshotError(
            "{}: sample count {} does not match reference count {}".format(
                candidate.path,
                len(candidate.field_values),
                len(reference.field_values),
            )
        )
    if len(candidate.phase_l2) != len(reference.phase_l2):
        raise SnapshotError(
            "{}: phase count {} does not match reference count {}".format(
                candidate.path, len(candidate.phase_l2), len(reference.phase_l2)
            )
        )
    for index, (reference_xyz, candidate_xyz) in enumerate(
        zip(reference.sample_coordinate_text, candidate.sample_coordinate_text),
        start=1,
    ):
        if candidate_xyz != reference_xyz:
            raise SnapshotError(
                "{}: sample {} coordinates {} do not exactly match serialized "
                "reference coordinates {}".format(
                    candidate.path, index, candidate_xyz, reference_xyz
                )
            )


def _category_metrics(
    reference: Sequence[float], candidate: Sequence[float]
) -> Tuple[float, float, float, float, float]:
    differences = tuple(
        candidate_value - reference_value
        for reference_value, candidate_value in zip(reference, candidate)
    )
    max_abs = max(abs(value) for value in differences)
    reference_scale = max(abs(value) for value in reference)
    max_rel = max_abs / max(reference_scale, sys.float_info.min)
    l2_abs = math.sqrt(math.fsum(value * value for value in differences))
    reference_l2 = math.sqrt(math.fsum(value * value for value in reference))
    l2_rel = l2_abs / max(reference_l2, sys.float_info.min)
    return max_abs, max_rel, l2_abs, l2_rel, reference_scale


def compare_snapshots(
    reference: Snapshot,
    candidates: Sequence[Snapshot],
    abs_tol: float,
    rel_tol: float,
) -> None:
    print("format={}".format(FORMAT_VERSION))
    print(
        "criterion: max_abs <= abs_tol + rel_tol * reference_scale "
        "(abs_tol={:.3e}, rel_tol={:.3e})".format(abs_tol, rel_tol)
    )
    print("reference={}".format(reference.path))

    failures: List[str] = []
    for candidate in candidates:
        _check_layout(reference, candidate)
        print("candidate={}".format(candidate.path))
        categories = (
            ("coefficients", reference.coefficients, candidate.coefficients),
            ("field_values", reference.field_values, candidate.field_values),
            ("phase_l2", reference.phase_l2, candidate.phase_l2),
        )
        for name, reference_values, candidate_values in categories:
            max_abs, max_rel, l2_abs, l2_rel, reference_scale = _category_metrics(
                reference_values, candidate_values
            )
            allowed = abs_tol + rel_tol * reference_scale
            passed = max_abs <= allowed
            print(
                "  {}: max_abs={:.17e} max_rel={:.17e} "
                "l2_abs={:.17e} l2_rel={:.17e} "
                "reference_scale={:.17e} allowed={:.17e} {}".format(
                    name,
                    max_abs,
                    max_rel,
                    l2_abs,
                    l2_rel,
                    reference_scale,
                    allowed,
                    "PASS" if passed else "FAIL",
                )
            )
            if not passed:
                failures.append("{}:{}".format(candidate.path, name))

    if failures:
        raise SnapshotError(
            "mixed tolerance exceeded for {}".format(", ".join(failures))
        )
    print("OVERALL PASS")


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Compare Pollution DPG snapshot candidates against one reference "
            "using a strict mixed absolute/relative tolerance."
        )
    )
    parser.add_argument(
        "--abs-tol",
        type=float,
        default=DEFAULT_TOLERANCE,
        help="absolute tolerance (positive and finite; default: 1e-12)",
    )
    parser.add_argument(
        "--rel-tol",
        type=float,
        default=DEFAULT_TOLERANCE,
        help="relative tolerance (positive and finite; default: 1e-12)",
    )
    parser.add_argument("reference", type=Path, help="reference snapshot")
    parser.add_argument(
        "candidates",
        type=Path,
        nargs="+",
        help="one or more candidate snapshots",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _build_parser().parse_args(argv)
    try:
        for name, value in (
            ("--abs-tol", args.abs_tol),
            ("--rel-tol", args.rel_tol),
        ):
            if not math.isfinite(value) or value <= 0.0:
                raise SnapshotError(
                    "{} must be positive and finite, got {!r}".format(name, value)
                )
        reference = read_snapshot(args.reference)
        candidates = [read_snapshot(path) for path in args.candidates]
        compare_snapshots(reference, candidates, args.abs_tol, args.rel_tol)
    except SnapshotError as exc:
        sys.stdout.flush()
        print("ERROR: {}".format(exc), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
