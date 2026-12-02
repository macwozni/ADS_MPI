#!/usr/bin/env python3
"""MPI/OpenMP and independent-oracle checks for public ``igrm_stokes``."""

from __future__ import annotations

from dataclasses import dataclass
import math
import os
from pathlib import Path
import shlex
import signal
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET


COEFFICIENT_ABS_TOL = 3.0e-9
DIAGNOSTIC_ABS_TOL = 2.0e-10
DIAGNOSTIC_REL_TOL = 2.0e-9


@dataclass(frozen=True)
class Configuration:
    label: str
    ranks: int
    threads: int
    grid: tuple[int, int, int]


@dataclass
class Result:
    config: Configuration
    output: str
    dump: dict[str, list[float] | float | int | tuple[int, int, int]]
    directory: Path


CONFIGURATIONS = (
    Configuration("MPI1-OMP1", 1, 1, (1, 1, 1)),
    Configuration("MPI1-OMP4", 1, 4, (1, 1, 1)),
    Configuration("MPI2-OMP1-uneven-X", 2, 1, (2, 1, 1)),
    Configuration("MPI4-OMP1-uneven-XY", 4, 1, (2, 2, 1)),
    Configuration("MPI2-OMP2-Y", 2, 2, (1, 2, 1)),
    Configuration("MPI2-OMP2-Z", 2, 2, (1, 1, 2)),
)


EXPECTED_COEFFICIENT_FIELDS = (
    "initial_vx", "initial_vy", "initial_vz", "initial_p", "initial_phi",
    "predictor", "vx", "vy", "vz", "p", "phi",
    "vx_stage1", "vx_stage2", "vx_stage3",
    "vy_stage1", "vy_stage2", "vy_stage3",
    "vz_stage1", "vz_stage2", "vz_stage3",
    "phi_stage1", "phi_stage2", "phi_stage3",
)


STEP_TAGS = (
    "STOKES_VELOCITY_TIME",
    "STOKES_PRESSURE_TIME",
    "STOKES_VELOCITY_L2_ERROR",
    "STOKES_VELOCITY_GRADIENT_L2_ERROR",
    "STOKES_PRESSURE_L2_ERROR",
    "STOKES_PRESSURE_GRADIENT_L2_ERROR",
    "STOKES_DIVERGENCE_L2",
    "STOKES_PRESSURE_MEAN",
    "STOKES_BOUNDARY_MAX",
    "STOKES_MUMPS_SCALED_RESIDUAL",
)


def terminate(process: subprocess.Popen[str]) -> str:
    if process.poll() is None:
        try:
            os.killpg(process.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    try:
        output, _ = process.communicate(timeout=5)
        return output
    except subprocess.TimeoutExpired:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        output, _ = process.communicate()
        return output


def parse_dump(path: Path) -> dict[str, list[float] | float | int | tuple[int, int, int]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or lines[0].strip() != "STOKES_COEFFICIENT_DUMP 1":
        raise AssertionError(f"{path}: missing dump marker")
    result: dict[str, list[float] | float | int | tuple[int, int, int]] = {}
    line = 1
    while line < len(lines):
        parts = lines[line].split()
        if not parts:
            line += 1
            continue
        if parts[0] == "DIMS":
            result["dims"] = tuple(int(value) for value in parts[1:4])
        elif parts[0] == "STEPS":
            result["steps"] = int(parts[1])
        elif parts[0] == "VELOCITY_TIME":
            result["velocity_time"] = float(parts[1])
        elif parts[0] == "PRESSURE_TIME":
            result["pressure_time"] = float(parts[1])
        elif parts[0] == "FIELD":
            name = parts[1]
            count = int(parts[2])
            values = [0.0]*count
            for expected_index in range(count):
                line += 1
                index_text, value_text = lines[line].split()
                index = int(index_text)
                if index != expected_index:
                    raise AssertionError(
                        f"{path}: {name} index {index}, expected {expected_index}"
                    )
                values[index] = float(value_text)
            result[name] = values
        else:
            raise AssertionError(f"{path}: unknown record {lines[line]!r}")
        line += 1
    return result


def tagged_integers(output: str, tag: str) -> tuple[int, ...]:
    matches = []
    for line in output.splitlines():
        fields = line.split()
        if fields and fields[0] == tag:
            matches.append(tuple(int(value) for value in fields[1:]))
    if len(matches) != 1:
        raise AssertionError(f"expected one {tag} record, found {len(matches)}")
    return matches[0]


def tagged_steps(output: str, tag: str) -> dict[int, float]:
    result: dict[int, float] = {}
    for line in output.splitlines():
        fields = line.split()
        if not fields or fields[0] != tag:
            continue
        if len(fields) != 3:
            raise AssertionError(f"malformed {tag} record: {line}")
        step = int(fields[1])
        if step in result:
            raise AssertionError(f"duplicate {tag} step {step}")
        result[step] = float(fields[2].replace("D", "E").replace("d", "e"))
    return result


def activity(output: str) -> tuple[dict[int, int], dict[int, tuple[int, int]]]:
    callbacks: dict[int, int] = {}
    threads: dict[int, tuple[int, int]] = {}
    for line in output.splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] == "STOKES_RANK_CALLBACKS" and len(fields) == 3:
            callbacks[int(fields[1])] = int(fields[2])
        elif fields[0] == "STOKES_THREAD_ACTIVITY" and len(fields) == 4:
            threads[int(fields[1])] = (int(fields[2]), int(fields[3]))
    return callbacks, threads


def validate_output(result: Result) -> None:
    output = result.output
    config = result.config
    required_lines = (
        "igrm_stokes transient 3D",
        "STOKES_ALGORITHM stokes_projection exact-product CN extension",
        "STOKES_SCHEME projection",
        "STOKES_MUMPS_MODE local-wrapper MPI_COMM_SELF",
        "STOKES_MUMPS_LIBRARY_TARGET sequential link-fix-deferred",
        "STOKES_STATUS PASS",
    )
    for required in required_lines:
        if output.splitlines().count(required) != 1:
            raise AssertionError(
                f"{config.label}: expected exactly one {required!r} line"
            )
    if not output.rstrip().endswith("STOKES_STATUS PASS"):
        raise AssertionError(
            f"{config.label}: final PASS marker was not emitted after cleanup"
        )
    expected_integer_tags = {
        "STOKES_MPI_RANKS": (config.ranks,),
        "STOKES_PROCESS_GRID": config.grid,
        "STOKES_NELEM": (3, 2, 2),
        "STOKES_TEST_DEGREE": (5, 5, 5),
        "STOKES_TEST_CONTINUITY": (3, 3, 3),
        "STOKES_TRIAL_DEGREE": (4, 4, 4),
        "STOKES_TRIAL_CONTINUITY": (3, 3, 3),
        "STOKES_REQUESTED_STEPS": (2,),
        "STOKES_COMPLETED_STEPS": (2,),
    }
    for tag, expected in expected_integer_tags.items():
        actual = tagged_integers(output, tag)
        if actual != expected:
            raise AssertionError(f"{config.label}: {tag}={actual}, expected {expected}")

    series = {tag: tagged_steps(output, tag) for tag in STEP_TAGS}
    for tag, values in series.items():
        if set(values) != {0, 1, 2}:
            raise AssertionError(
                f"{config.label}: {tag} steps are {sorted(values)}, "
                "expected [0, 1, 2]"
            )
        if not all(math.isfinite(value) for value in values.values()):
            raise AssertionError(f"{config.label}: non-finite {tag}")
    if not math.isclose(series["STOKES_VELOCITY_TIME"][2], 0.05, abs_tol=1e-15):
        raise AssertionError(f"{config.label}: wrong final velocity time")
    if not math.isclose(
        series["STOKES_PRESSURE_TIME"][2], 0.0375, abs_tol=1e-15
    ):
        raise AssertionError(f"{config.label}: wrong final pressure time")
    if series["STOKES_VELOCITY_L2_ERROR"][0] > 1.0e-10:
        raise AssertionError(f"{config.label}: inaccurate initial velocity projection")
    if series["STOKES_PRESSURE_L2_ERROR"][0] > 1.0e-9:
        raise AssertionError(f"{config.label}: inaccurate initial pressure projection")
    if series["STOKES_VELOCITY_L2_ERROR"][2] > 2.0e-3:
        raise AssertionError(f"{config.label}: excessive velocity error")
    if series["STOKES_VELOCITY_GRADIENT_L2_ERROR"][2] > 3.0e-3:
        raise AssertionError(f"{config.label}: excessive velocity-gradient error")
    if series["STOKES_PRESSURE_L2_ERROR"][2] > 2.0e-2:
        raise AssertionError(f"{config.label}: excessive pressure error")
    if series["STOKES_PRESSURE_GRADIENT_L2_ERROR"][2] > 5.0e-2:
        raise AssertionError(f"{config.label}: excessive pressure-gradient error")
    if series["STOKES_DIVERGENCE_L2"][2] > 2.0e-3:
        raise AssertionError(f"{config.label}: excessive divergence")
    if max(abs(value) for value in series["STOKES_PRESSURE_MEAN"].values()) > 1e-10:
        raise AssertionError(f"{config.label}: pressure is not mean-zero")
    if max(abs(value) for value in series["STOKES_BOUNDARY_MAX"].values()) > 1e-12:
        raise AssertionError(f"{config.label}: velocity boundary is not zero")
    if max(series["STOKES_MUMPS_SCALED_RESIDUAL"].values()) > 2e-8:
        raise AssertionError(f"{config.label}: MUMPS residual is too large")

    expected_dump_metadata = {
        "dims": (7, 6, 6),
        "steps": 2,
        "velocity_time": 0.05,
        "pressure_time": 0.0375,
    }
    for name, expected in expected_dump_metadata.items():
        actual = result.dump.get(name)
        if isinstance(expected, float):
            valid = isinstance(actual, float) and math.isclose(
                actual, expected, rel_tol=0.0, abs_tol=1.0e-15
            )
        else:
            valid = actual == expected
        if not valid:
            raise AssertionError(
                f"{config.label}: dump {name}={actual}, expected {expected}"
            )

    coefficient_fields = {
        name for name, value in result.dump.items() if isinstance(value, list)
    }
    if coefficient_fields != set(EXPECTED_COEFFICIENT_FIELDS):
        missing = sorted(set(EXPECTED_COEFFICIENT_FIELDS) - coefficient_fields)
        unexpected = sorted(coefficient_fields - set(EXPECTED_COEFFICIENT_FIELDS))
        raise AssertionError(
            f"{config.label}: coefficient fields differ; "
            f"missing={missing}, unexpected={unexpected}"
        )

    callbacks, thread_counts = activity(output)
    expected_ranks = set(range(config.ranks))
    if set(callbacks) != expected_ranks or set(thread_counts) != expected_ranks:
        raise AssertionError(f"{config.label}: incomplete rank activity diagnostics")
    for rank in expected_ranks:
        if callbacks[rank] <= 0:
            raise AssertionError(f"{config.label}: rank {rank} did no assembly work")
        used, available = thread_counts[rank]
        if used != config.threads or available != config.threads:
            raise AssertionError(
                f"{config.label}: rank {rank} used {used}/{available} threads, "
                f"expected {config.threads}/{config.threads}"
            )


def compare_results(reference: Result, candidate: Result) -> tuple[float, float]:
    coefficient_maximum = 0.0
    reference_fields = {
        name: values for name, values in reference.dump.items()
        if isinstance(values, list)
    }
    candidate_fields = {
        name: values for name, values in candidate.dump.items()
        if isinstance(values, list)
    }
    if set(reference_fields) != set(candidate_fields):
        raise AssertionError(
            f"{candidate.config.label}: coefficient field names differ from serial"
        )
    for name in sorted(reference_fields):
        expected = reference_fields[name]
        actual = candidate_fields[name]
        if len(expected) != len(actual):
            raise AssertionError(f"{candidate.config.label}: {name} size differs")
        difference = 0.0
        for coefficient_index, (left, right) in enumerate(zip(expected, actual)):
            if not math.isfinite(left):
                raise AssertionError(
                    f"{candidate.config.label}: field {name} coefficient "
                    f"{coefficient_index}: serial/reference side is non-finite "
                    f"({left!r})"
                )
            if not math.isfinite(right):
                raise AssertionError(
                    f"{candidate.config.label}: field {name} coefficient "
                    f"{coefficient_index}: candidate side is non-finite "
                    f"({right!r})"
                )
            difference = max(difference, abs(left - right))
        coefficient_maximum = max(coefficient_maximum, difference)
        if difference > COEFFICIENT_ABS_TOL:
            raise AssertionError(
                f"{candidate.config.label}: {name} differs by {difference:.4e}"
            )

    diagnostic_maximum = 0.0
    for tag in STEP_TAGS:
        expected = tagged_steps(reference.output, tag)
        actual = tagged_steps(candidate.output, tag)
        for step in expected:
            difference = abs(expected[step] - actual[step])
            diagnostic_maximum = max(diagnostic_maximum, difference)
            if not math.isclose(
                actual[step], expected[step], rel_tol=DIAGNOSTIC_REL_TOL,
                abs_tol=DIAGNOSTIC_ABS_TOL,
            ):
                raise AssertionError(
                    f"{candidate.config.label}: {tag} step {step} is "
                    f"{actual[step]:.12e}, serial {expected[step]:.12e}"
                )
    return coefficient_maximum, diagnostic_maximum


def clone_result(result: Result) -> Result:
    dump = {
        name: value[:] if isinstance(value, list) else value
        for name, value in result.dump.items()
    }
    return Result(result.config, result.output, dump, result.directory)


def verify_nonfinite_comparison_regressions() -> int:
    """Call compare_results directly on one shared, finite synthetic result."""
    output = "\n".join(
        f"{tag} 0 {index + 1}.0" for index, tag in enumerate(STEP_TAGS)
    )
    finite_dump: dict[str, list[float] | float | int | tuple[int, int, int]] = {
        "initial_vx": [0.0, 1.0],
        "vx_stage1": [0.25, 0.5],
        "vx": [0.75, 1.0],
    }
    reference = Result(
        Configuration("NONFINITE-REFERENCE", 1, 1, (1, 1, 1)),
        output,
        finite_dump,
        Path("."),
    )
    candidate = Result(
        Configuration("NONFINITE-CANDIDATE", 1, 1, (1, 1, 1)),
        output,
        {
            name: value[:] if isinstance(value, list) else value
            for name, value in finite_dump.items()
        },
        Path("."),
    )
    if compare_results(reference, candidate) != (0.0, 0.0):
        raise AssertionError("identical finite parallel data did not compare exactly")

    cases = 0
    for field in ("vx_stage1", "vx"):
        for nonfinite in (math.nan, math.inf, -math.inf):
            for side in ("reference", "candidate"):
                expected = clone_result(reference)
                actual = clone_result(candidate)
                target = expected if side == "reference" else actual
                values = target.dump[field]
                assert isinstance(values, list)
                values[0] = nonfinite
                try:
                    compare_results(expected, actual)
                except AssertionError as error:
                    message = str(error)
                    required = (
                        actual.config.label,
                        field,
                        "coefficient 0",
                        f"{side} side",
                    )
                    if not all(token in message for token in required):
                        raise AssertionError(
                            "parallel non-finite error lacks config/field/index/side: "
                            f"{message}"
                        ) from error
                else:
                    raise AssertionError(
                        f"{field}: comparator accepted {nonfinite!r} on {side} side"
                    )
                cases += 1
    return cases


def validate_vti(path: Path) -> None:
    if not path.is_file() or path.stat().st_size == 0:
        raise AssertionError("serial Stokes VTI was not written")
    root = ET.parse(path).getroot()
    arrays = {
        element.attrib.get("Name"): element
        for element in root.findall(".//DataArray")
    }
    if "Velocity" not in arrays or "Pressure" not in arrays:
        raise AssertionError("Stokes VTI lacks Velocity or Pressure")
    if arrays["Velocity"].attrib.get("NumberOfComponents") != "3":
        raise AssertionError("Stokes VTI velocity is not a three-component vector")
    for name in ("Velocity", "Pressure"):
        text = arrays[name].text or ""
        values = [float(value) for value in text.split()]
        if not values or not all(math.isfinite(value) for value in values):
            raise AssertionError(f"Stokes VTI {name} is empty or non-finite")


def run_case(
    work: Path, mpi_command: list[str], executable: Path,
    config: Configuration, timeout: float,
) -> Result:
    directory = work / config.label
    directory.mkdir()
    dump_path = directory / "coefficients.dat"
    arguments = [
        3, 2, 2, 5, 5, 5, 4, 4, 4, 2, 0.025, "projection", *config.grid,
    ]
    command = [
        *mpi_command, "-n", str(config.ranks), str(executable),
        *(str(value) for value in arguments),
    ]
    environment = os.environ.copy()
    environment.update({
        "OMP_DYNAMIC": "FALSE",
        "OMP_NUM_THREADS": str(config.threads),
        "OMP_PROC_BIND": "close",
        "ADS_STOKES_DUMP": str(dump_path),
        "ADS_STOKES_WRITE_VTK": "1" if config == CONFIGURATIONS[0] else "0",
    })
    current_asan = environment.get("ASAN_OPTIONS", "")
    environment["ASAN_OPTIONS"] = (
        f"{current_asan}:detect_leaks=0" if current_asan else "detect_leaks=0"
    )
    process = subprocess.Popen(
        command, cwd=directory, env=environment,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        start_new_session=True,
    )
    try:
        output, _ = process.communicate(timeout=timeout)
    except subprocess.TimeoutExpired as error:
        output = terminate(process)
        raise AssertionError(f"{config.label}: timeout\n{output}") from error
    if process.returncode != 0:
        raise AssertionError(
            f"{config.label}: exit status {process.returncode}\n{output}"
        )
    (directory / "driver.log").write_text(output, encoding="utf-8")
    result = Result(config, output, parse_dump(dump_path), directory)
    validate_output(result)
    if config == CONFIGURATIONS[0]:
        validate_vti(directory / "igrm_stokes_transient.vti")
    return result


def run_oracle_comparison(
    work: Path, mpi_command: list[str], executable: Path,
    timeout: float, repository: Path,
) -> str:
    directory = work / "independent-oracle"
    directory.mkdir()
    dump_path = directory / "coefficients.dat"
    command = [
        *mpi_command, "-n", "1", str(executable),
        "1", "1", "1", "5", "5", "5", "4", "4", "4",
        "2", "0.05", "projection", "1", "1", "1",
    ]
    environment = os.environ.copy()
    environment.update({
        "OMP_DYNAMIC": "FALSE",
        "OMP_NUM_THREADS": "1",
        "OMP_PROC_BIND": "close",
        "ADS_STOKES_DUMP": str(dump_path),
    })
    current_asan = environment.get("ASAN_OPTIONS", "")
    environment["ASAN_OPTIONS"] = (
        f"{current_asan}:detect_leaks=0" if current_asan else "detect_leaks=0"
    )
    production = subprocess.run(
        command, cwd=directory, env=environment, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, text=True, timeout=timeout, check=False,
    )
    if production.returncode != 0:
        raise AssertionError(
            f"oracle production run failed ({production.returncode})\n"
            f"{production.stdout}"
        )
    oracle_script = (
        repository / "tests" / "igrm_stokes_transient_model"
        / "verify_transient_oracle.py"
    )
    oracle = subprocess.run(
        [sys.executable, "-B", str(oracle_script), "--dump", str(dump_path)],
        cwd=directory, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True, timeout=timeout, check=False,
    )
    if oracle.returncode != 0:
        raise AssertionError(
            f"independent oracle failed ({oracle.returncode})\n{oracle.stdout}"
        )
    if "PASS transient projection oracle" not in oracle.stdout:
        raise AssertionError("independent oracle did not print its PASS marker")
    return oracle.stdout


def main() -> int:
    arguments = sys.argv[1:]
    if arguments not in ([], ["--self-test-nonfinite"]):
        raise SystemExit(
            "usage: test_igrm_stokes_projection.py [--self-test-nonfinite]"
        )
    regression_cases = verify_nonfinite_comparison_regressions()
    if arguments:
        print(
            "PASS parallel nonfinite coefficient comparison regressions "
            f"cases={regression_cases} valid=1"
        )
        return 0

    repository = Path(__file__).resolve().parents[2]
    mpi_command = shlex.split(
        os.environ.get("MPIEXEC", "/opt/lib/mpich-5.0.0/bin/mpiexec")
    )
    if not mpi_command:
        raise SystemExit("MPIEXEC must not be empty")
    executable = (
        Path(os.environ.get("EXEC_DIR", "../../mymake/EXEC")).resolve()
        / "igrm_stokes"
    )
    if not executable.is_file():
        raise SystemExit(f"missing igrm_stokes executable: {executable}")
    timeout = float(os.environ.get("DRIVER_INTEGRATION_TIMEOUT", "90"))

    with tempfile.TemporaryDirectory(prefix="mpi-ads-stokes-projection.") as temporary:
        work = Path(temporary)
        results = [
            run_case(work, mpi_command, executable, config, timeout)
            for config in CONFIGURATIONS
        ]
        reference = results[0]
        coefficient_maximum = 0.0
        diagnostic_maximum = 0.0
        for candidate in results[1:]:
            coefficient_difference, diagnostic_difference = compare_results(
                reference, candidate
            )
            coefficient_maximum = max(coefficient_maximum, coefficient_difference)
            diagnostic_maximum = max(diagnostic_maximum, diagnostic_difference)
        oracle_output = run_oracle_comparison(
            work, mpi_command, executable, timeout, repository
        )

    print(
        "PASS igrm_stokes MPI/OpenMP projection matrix "
        f"cases={len(CONFIGURATIONS)} steps=2 fields={len(EXPECTED_COEFFICIENT_FIELDS)}"
    )
    print(
        "PASS parallel nonfinite coefficient comparison regressions "
        f"cases={regression_cases} valid=1"
    )
    print(f"MAX parallel coefficient difference={coefficient_maximum:.4e}")
    print(f"MAX parallel diagnostic difference={diagnostic_maximum:.4e}")
    for line in oracle_output.splitlines():
        print(f"ORACLE {line}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
