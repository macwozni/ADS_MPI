#!/usr/bin/env python3
"""Hermetic regression tests for the hierarchical GNU Make interface.

The production tree is copied to a temporary directory and built with this
file acting as a deterministic compiler, archiver, and MPI launcher.  No real
Fortran compiler, MPI installation, external library, or repository artifact
directory is used by this suite.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import time
import unittest


SCRIPT_PATH = Path(__file__).resolve()
REPOSITORY_ROOT = SCRIPT_PATH.parents[2]

CORE_SOURCES = [
    "Setup.F90",
    "Interfaces.F90",
    "argument_parser.F90",
    "knot_vector.F90",
    "parallelism.F90",
    "communicators.F90",
    "gauss.F90",
    "basis.F90",
    "math.F90",
    "reorderRHS.F90",
    "my_mpi.F90",
    "sparse.F90",
    "RHS_eq.F90",
    "igrm_space.F90",
    "operator_assembly.F90",
    "rhs_assembly.F90",
    "solution_reconstruction.F90",
    "projection_engine.F90",
    "ads_lifecycle.F90",
    "mumps_solver.F90",
    "ads_directional_solve.F90",
    "utils.F90",
    "plot.F90",
    "gnuplot.F90",
    "vtk.F90",
    "solution_output.F90",
    "ADS.F90",
    "time_scheme.F90",
]

CORE_MODULES = [
    "setup",
    "interfaces",
    "argument_parser",
    "knot_vector",
    "parallelism",
    "communicators",
    "gauss",
    "basis",
    "math",
    "reorderrhs",
    "my_mpi",
    "sparse",
    "rhs_eq",
    "igrm_space",
    "operator_assembly",
    "rhs_assembly",
    "solution_reconstruction",
    "projection_engine",
    "ads_lifecycle",
    "mumps_solver",
    "ads_directional_solve",
    "utils",
    "plot",
    "gnuplot",
    "vtk",
    "solution_output",
    "adss",
    "time_scheme",
]

# These files remain in src as historical references and are deliberately not
# part of the active library.  Keeping the exception list explicit makes a new
# unregistered production source fail this regression test.
INACTIVE_CORE_SOURCES = ["_sparse.F90", "debug.F90"]

PROBLEMS = {
    "l2": ("L2Projection", ["input_data.F90", "RHS_fun.F90", "main.F90"]),
    "heat": ("heat", ["input_data.F90", "RHS_fun.F90", "main.F90"]),
    "eriksson": ("eriksson", ["input_data.F90", "RHS_fun.F90", "main.F90"]),
    "pure_diffusion_igrm": (
        "pure_diffusion_igrm",
        ["input_data.F90", "RHS_fun.F90", "main.F90"],
    ),
    "oil": ("oil", ["input_data.F90", "RHS_fun.F90", "main.F90"]),
    "igrm_l2": (
        "igrm_L2Projection",
        ["input_data.F90", "RHS_fun.F90", "main.F90"],
    ),
    "igrm_heat": (
        "igrm_heat",
        ["input_data.F90", "RHS_fun.F90", "main.F90"],
    ),
    "igrm_eirksson": (
        "igrm_eirksson",
        [
            "input_data.F90",
            "RHS_fun.F90",
            "transient_scheme.F90",
            "diagnostics.F90",
            "main.F90",
        ],
    ),
    "igrm_stokes": (
        "igrm_stokes",
        ["input_data.F90", "RHS_fun.F90", "igrm_stokes_solver.F90", "main.F90"],
    ),
    "igrm_pollution": (
        "igrm_pollution",
        ["input_data.F90", "RHS_fun.F90", "pollution_dpg_solver.F90", "main.F90"],
    ),
}


def _append_json(path_variable: str, payload: dict[str, object]) -> None:
    path_text = os.environ.get(path_variable)
    if not path_text:
        return
    with Path(path_text).open("a", encoding="utf-8") as stream:
        stream.write(json.dumps(payload, sort_keys=True) + "\n")


def _module_output_directory(arguments: list[str], output: Path) -> Path:
    for index, argument in enumerate(arguments):
        if argument.startswith("-J") and len(argument) > 2:
            return Path(argument[2:])
        if argument == "-J" and index + 1 < len(arguments):
            return Path(arguments[index + 1])
        if argument == "-module" and index + 1 < len(arguments):
            return Path(arguments[index + 1])
    return output.parent


def _fake_compiler(arguments: list[str]) -> int:
    try:
        output = Path(arguments[arguments.index("-o") + 1])
    except (ValueError, IndexError):
        print("fake compiler: missing -o OUTPUT", file=sys.stderr)
        return 2

    output.parent.mkdir(parents=True, exist_ok=True)
    if "-c" in arguments:
        try:
            source = Path(arguments[arguments.index("-c") + 1])
        except IndexError:
            print("fake compiler: missing source after -c", file=sys.stderr)
            return 2
        output.write_text(f"object={source.resolve()}\n", encoding="utf-8")
        module_directory = _module_output_directory(arguments, output)
        module_directory.mkdir(parents=True, exist_ok=True)
        module_pattern = re.compile(
            r"^\s*module\s+(?!procedure\b|function\b|subroutine\b)([A-Za-z]\w*)",
            re.IGNORECASE | re.MULTILINE,
        )
        for module_name in module_pattern.findall(source.read_text(encoding="utf-8")):
            (module_directory / f"{module_name.lower()}.mod").write_text(
                f"module={module_name.lower()}\nsource={source.resolve()}\n",
                encoding="utf-8",
            )
        kind = "compile"
        source_text: str | None = str(source.resolve())
    else:
        program = """#!/usr/bin/env python3
import json
import os
from pathlib import Path
import sys

payload = {
    "argv": sys.argv[1:],
    "cwd": os.getcwd(),
    "environment": {
        name: os.environ.get(name)
        for name in (
            "ADS_OIL_RANDOM_SEED",
            "FORWARDED",
            "OMP_DYNAMIC",
            "OMP_NUM_THREADS",
            "OMP_PROC_BIND",
        )
    },
}
with Path(os.environ["FAKE_RUN_LOG"]).open("a", encoding="utf-8") as stream:
    stream.write(json.dumps(payload, sort_keys=True) + "\\n")
"""
        output.write_text(program, encoding="utf-8")
        output.chmod(output.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
        kind = "link"
        source_text = None

    _append_json(
        "FAKE_TOOL_LOG",
        {
            "argv": arguments,
            "kind": kind,
            "output": str(output.resolve()),
            "source": source_text,
            "tool": "compiler",
        },
    )
    return 0


def _fake_archiver(arguments: list[str]) -> int:
    if len(arguments) < 2:
        print("fake archiver: expected FLAGS ARCHIVE [OBJECT ...]", file=sys.stderr)
        return 2
    archive = Path(arguments[1])
    archive.parent.mkdir(parents=True, exist_ok=True)
    archive.write_text(
        "\n".join(str(Path(item).resolve()) for item in arguments[2:]) + "\n",
        encoding="utf-8",
    )
    _append_json(
        "FAKE_TOOL_LOG",
        {
            "argv": arguments,
            "kind": "archive",
            "output": str(archive.resolve()),
            "tool": "archiver",
        },
    )
    return 0


def _fake_mpiexec(arguments: list[str]) -> int:
    _append_json(
        "FAKE_TOOL_LOG",
        {"argv": arguments, "kind": "launch", "tool": "mpiexec"},
    )
    for index, argument in enumerate(arguments):
        candidate = Path(argument)
        if candidate.is_file() and os.access(candidate, os.X_OK):
            completed = subprocess.run(
                [str(candidate), *arguments[index + 1 :]],
                check=False,
                env=os.environ.copy(),
            )
            return completed.returncode
    print("fake mpiexec: executable argument not found", file=sys.stderr)
    return 2


def _fake_benchmark_python(arguments: list[str]) -> int:
    _append_json(
        "BENCHMARK_PYTHON_LOG",
        {
            "argv": arguments,
            "environment": {
                name: os.environ.get(name)
                for name in (
                    "BENCHMARK_LAUNCHER_TEMPLATE",
                    "MPIEXEC",
                    "MPIEXEC_FLAGS",
                    "MPI_NP_FLAG",
                )
            },
            "tool": "benchmark-python",
        },
    )
    return 0


def _dispatch_fake_tool() -> int | None:
    tool_name = Path(sys.argv[0]).name
    if tool_name == "fake-ff":
        return _fake_compiler(sys.argv[1:])
    if tool_name == "fake-ar":
        return _fake_archiver(sys.argv[1:])
    if tool_name == "fake-mpiexec":
        return _fake_mpiexec(sys.argv[1:])
    if tool_name == "fake-benchmark-python":
        return _fake_benchmark_python(sys.argv[1:])
    return None


class MakeFixture:
    """A private, disposable repository with deterministic build tools."""

    def __init__(self) -> None:
        self._temporary_directory = tempfile.TemporaryDirectory(
            prefix="ads-make-hierarchy-"
        )
        self.root = Path(self._temporary_directory.name) / "repository"
        self.root.mkdir()
        self.build_root = self.root / "artifacts"
        self.config = self.root / "fake-config.mk"
        self.tool_log = self.root / "fake-tools.jsonl"
        self.run_log = self.root / "fake-runs.jsonl"
        self.performance_log = self.root / "fake-performance.jsonl"
        self.benchmark_log = self.root / "fake-benchmark.tsv"
        self.benchmark_python_log = self.root / "fake-benchmark-python.jsonl"
        self._copy_repository_inputs()
        self._install_fake_tools()
        self._write_configuration()
        self.environment = os.environ.copy()
        # A suite launched by recursive make receives every command-line
        # override as both a make flag and an exported environment variable.
        # Remove those inputs so the disposable fixture is governed solely by
        # its fake configuration and by overrides made explicitly in a test.
        for variable in (
            "ARGS",
            "BENCHMARK_ANALYZE_ARGS",
            "BENCHMARK_BASELINE_REF",
            "BENCHMARK_BASELINE_RESULTS",
            "BENCHMARK_BUILD_ROOT",
            "BENCHMARK_CANDIDATE_REF",
            "BENCHMARK_CANDIDATE_RESULTS",
            "BENCHMARK_COMPARE_ARGS",
            "BENCHMARK_COMPARE_PROFILE",
            "BENCHMARK_CONVERGENCE_PROFILE",
            "BENCHMARK_H_CONVERGENCE_PROFILE",
            "BENCHMARK_LAUNCHER_TEMPLATE",
            "BENCHMARK_PLAN_ARGS",
            "BENCHMARK_P_CONVERGENCE_PROFILE",
            "BENCHMARK_PROFILE",
            "BENCHMARK_RESUME_PROFILE",
            "BENCHMARK_RUN_ID",
            "BENCHMARK_RUN_LOG",
            "BENCHMARK_SHARD_COUNT",
            "BENCHMARK_SHARD_PROFILE",
            "BENCHMARK_SHARD_STRATEGY",
            "BENCHMARK_STRONG_PROFILE",
            "BENCHMARK_VALIDATION_PROFILE",
            "BENCHMARK_WEAK_PROFILE",
            "BENCHMARK_WORKSPACE_PARENT",
            "BUILD",
            "BUILD_ROOT",
            "COMPILER",
            "CONFIG",
            "CORE_OBJ_DIR",
            "COVERAGE_BUILD_ROOT",
            "COVERAGE_FLAGS",
            "COVERAGE_MIN_BRANCHES",
            "COVERAGE_MIN_FUNCTIONS",
            "COVERAGE_MIN_LINES",
            "COVERAGE_ROOT",
            "EXEC",
            "EXEC_DIR",
            "FC",
            "FF",
            "FFLAGS",
            "GNUMAKEFLAGS",
            "GCOV",
            "GENHTML",
            "LCOV",
            "MAKEFLAGS",
            "MAKELEVEL",
            "MAKEOVERRIDES",
            "MFLAGS",
            "MPIEXEC",
            "MPIEXEC_FLAGS",
            "MPI_NP_FLAG",
            "MPIFC",
            "OIL_SEED",
            "OMP_DYNAMIC",
            "OMP_NUM_THREADS",
            "OMP_PLACES",
            "OMP_PROC_BIND",
            "PERFORMANCE_BASELINE",
            "PERFORMANCE_BUILD_ROOT",
            "PERFORMANCE_MAX_REGRESSION",
            "PERFORMANCE_MIN_SPEEDUP",
            "PERFORMANCE_OUTPUT",
            "PERFORMANCE_SAMPLES",
            "PERFORMANCE_SUITE_TIMEOUT",
            "PERFORMANCE_TIMEOUT",
            "PERFORMANCE_WARMUP",
            "PERFORMANCE_WARMUPS",
            "PARENT_RUN_ID",
            "PROBLEM",
            "PROBLEM_OBJ_DIR",
            "RUN_DIR",
            "RUN_ENV",
            "RUN_ID",
            "SHARD_INDEX",
            "SHARD_RUNS",
            "SOURCE_ALL",
            "USER_LIB",
        ):
            self.environment.pop(variable, None)
        self.environment.update(
            {
                "FAKE_RUN_LOG": str(self.run_log),
                "FAKE_TOOL_LOG": str(self.tool_log),
                "BENCHMARK_RUN_LOG": str(self.benchmark_log),
                "BENCHMARK_PYTHON_LOG": str(self.benchmark_python_log),
                "PERFORMANCE_RUN_LOG": str(self.performance_log),
                "LC_ALL": "C",
            }
        )

    def close(self) -> None:
        self._temporary_directory.cleanup()

    def _copy_repository_inputs(self) -> None:
        shutil.copy2(REPOSITORY_ROOT / "Makefile", self.root / "Makefile")

        source_destination = self.root / "src"
        source_destination.mkdir()
        for name in ("GNUmakefile", "sources.mk"):
            shutil.copy2(REPOSITORY_ROOT / "src" / name, source_destination / name)
        for source_path in sorted((REPOSITORY_ROOT / "src").glob("*.F90")):
            shutil.copy2(source_path, source_destination / source_path.name)

        problems_destination = self.root / "problems"
        problems_destination.mkdir()
        for name in ("GNUmakefile", "problems.mk", "problem.mk"):
            shutil.copy2(
                REPOSITORY_ROOT / "problems" / name,
                problems_destination / name,
            )
        problem_directories = sorted(
            path
            for path in (REPOSITORY_ROOT / "problems").iterdir()
            if path.is_dir() and (path / "GNUmakefile").is_file()
        )
        for source_directory in problem_directories:
            directory_name = source_directory.name
            destination = problems_destination / directory_name
            destination.mkdir()
            shutil.copy2(
                source_directory / "GNUmakefile",
                destination / "GNUmakefile",
            )
            for source_path in sorted(source_directory.glob("*.F90")):
                shutil.copy2(
                    source_path,
                    destination / source_path.name,
                )

        mymake_destination = self.root / "mymake"
        mymake_destination.mkdir()
        for name in ("makefile", "m_files", "legacy-source-build.mk"):
            shutil.copy2(REPOSITORY_ROOT / "mymake" / name, mymake_destination / name)

        # Root benchmark targets are tested as pure delegation.  Planner and
        # executor behavior belongs to tests/benchmarking, while these tiny
        # owned fixtures record target mapping and the forwarded Python tool.
        benchmarking_destination = self.root / "benchmarking"
        benchmarking_destination.mkdir()
        (benchmarking_destination / "GNUmakefile").write_text(
            ".PHONY: plan build smoke convergence h-convergence p-convergence "
            "validate strong weak shard-plan run-shard merge-shards resume analyze compare "
            "clean-build\n"
            "plan clean-build:\n"
            "\t@printf '%s\\t%s\\n' '$@' '$(PYTHON)' >> '$(BENCHMARK_RUN_LOG)'\n"
            "build:\n"
            "\t@test -n '$(CONFIG)'\n"
            "\t@printf '%s\\t%s\\n' '$@' '$(PYTHON)' >> '$(BENCHMARK_RUN_LOG)'\n"
            "smoke:\n"
            "\t@test -n '$(CONFIG)'\n"
            "\t@test -n '$(BENCHMARK_RUN_ID)'\n"
            "\t@printf '%s\\t%s\\n' '$@' '$(PYTHON)' >> '$(BENCHMARK_RUN_LOG)'\n"
            "convergence:\n"
            "\t@test -n '$(CONFIG)'\n"
            "\t@test -n '$(RUN_ID)'\n"
            "\t@test -n '$(BENCHMARK_CONVERGENCE_PROFILE)'\n"
            "\t@printf '%s\\t%s\\n' '$@' '$(PYTHON)' >> '$(BENCHMARK_RUN_LOG)'\n"
            "resume:\n"
            "\t@test -n '$(CONFIG)'\n"
            "\t@test -n '$(RUN_ID)'\n"
            "\t@test -n '$(BENCHMARK_RESUME_PROFILE)'\n"
            "\t@printf '%s\\t%s\\t%s\\t%s\\n' '$@' '$(PYTHON)' '$(RUN_ID)' "
            "'$(BENCHMARK_RESUME_PROFILE)' >> '$(BENCHMARK_RUN_LOG)'\n"
            "h-convergence:\n"
            "\t@test -n '$(CONFIG)'\n"
            "\t@test -n '$(RUN_ID)'\n"
            "\t@test -n '$(BENCHMARK_H_CONVERGENCE_PROFILE)'\n"
            "\t@printf '%s\\t%s\\t%s\\t%s\\n' '$@' '$(PYTHON)' '$(RUN_ID)' "
            "'$(BENCHMARK_H_CONVERGENCE_PROFILE)' >> '$(BENCHMARK_RUN_LOG)'\n"
            "p-convergence:\n"
            "\t@test -n '$(CONFIG)'\n"
            "\t@test -n '$(RUN_ID)'\n"
            "\t@test -n '$(BENCHMARK_P_CONVERGENCE_PROFILE)'\n"
            "\t@printf '%s\\t%s\\t%s\\t%s\\n' '$@' '$(PYTHON)' '$(RUN_ID)' "
            "'$(BENCHMARK_P_CONVERGENCE_PROFILE)' >> '$(BENCHMARK_RUN_LOG)'\n"
            "validate:\n"
            "\t@test -n '$(CONFIG)'\n"
            "\t@test -n '$(RUN_ID)'\n"
            "\t@test -n '$(BENCHMARK_VALIDATION_PROFILE)'\n"
            "\t@printf '%s\\t%s\\t%s\\t%s\\n' '$@' '$(PYTHON)' '$(RUN_ID)' "
            "'$(BENCHMARK_VALIDATION_PROFILE)' >> '$(BENCHMARK_RUN_LOG)'\n"
            "strong:\n"
            "\t@test -n '$(CONFIG)'\n"
            "\t@test -n '$(RUN_ID)'\n"
            "\t@test -n '$(BENCHMARK_STRONG_PROFILE)'\n"
            "\t@printf '%s\\t%s\\t%s\\t%s\\n' '$@' '$(PYTHON)' '$(RUN_ID)' "
            "'$(BENCHMARK_STRONG_PROFILE)' >> '$(BENCHMARK_RUN_LOG)'\n"
            "weak:\n"
            "\t@test -n '$(CONFIG)'\n"
            "\t@test -n '$(RUN_ID)'\n"
            "\t@test -n '$(BENCHMARK_WEAK_PROFILE)'\n"
            "\t@test -n \"$$BENCHMARK_LAUNCHER_TEMPLATE\"\n"
            "\t@printf '%s\\t%s\\t%s\\t%s\\t%s\\n' '$@' '$(PYTHON)' '$(RUN_ID)' "
            "'$(BENCHMARK_WEAK_PROFILE)' \"$$BENCHMARK_LAUNCHER_TEMPLATE\" "
            ">> '$(BENCHMARK_RUN_LOG)'\n"
            "shard-plan:\n"
            "\t@test -n '$(RUN_ID)'\n"
            "\t@test -n '$(BENCHMARK_SHARD_PROFILE)'\n"
            "\t@test -n '$(BENCHMARK_SHARD_STRATEGY)'\n"
            "\t@printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "
            "'$@' '$(PYTHON)' '$(RUN_ID)' '$(BENCHMARK_SHARD_PROFILE)' "
            "'$(BENCHMARK_SHARD_STRATEGY)' '$(BENCHMARK_SHARD_COUNT)' "
            "\"$$BENCHMARK_LAUNCHER_TEMPLATE\" '$(BENCHMARK_PLAN_ARGS)' "
            ">> '$(BENCHMARK_RUN_LOG)'\n"
            "run-shard:\n"
            "\t@test -n '$(CONFIG)'\n"
            "\t@test -n '$(PARENT_RUN_ID)'\n"
            "\t@test -n '$(SHARD_INDEX)'\n"
            "\t@test -n '$(RUN_ID)'\n"
            "\t@printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "
            "'$@' '$(PYTHON)' '$(PARENT_RUN_ID)' '$(SHARD_INDEX)' "
            "'$(RUN_ID)' \"$$BENCHMARK_LAUNCHER_TEMPLATE\" "
            "'$(BENCHMARK_PLAN_ARGS)' >> '$(BENCHMARK_RUN_LOG)'\n"
            "merge-shards:\n"
            "\t@test -n '$(PARENT_RUN_ID)'\n"
            "\t@test -n '$(SHARD_RUNS)'\n"
            "\t@printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "
            "'$@' '$(PYTHON)' '$(PARENT_RUN_ID)' '$(SHARD_RUNS)' "
            "\"$$BENCHMARK_LAUNCHER_TEMPLATE\" '$(BENCHMARK_ANALYZE_ARGS)' "
            ">> '$(BENCHMARK_RUN_LOG)'\n"
            "analyze:\n"
            "\t@test -n '$(RUN_ID)'\n"
            "\t@printf '%s\\t%s\\n' '$@' '$(PYTHON)' >> '$(BENCHMARK_RUN_LOG)'\n"
            "compare:\n"
            "\t@printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "
            "'$@' '$(PYTHON)' '$(BENCHMARK_BASELINE_RESULTS)' "
            "'$(BENCHMARK_CANDIDATE_RESULTS)' '$(BENCHMARK_BASELINE_REF)' "
            "'$(BENCHMARK_CANDIDATE_REF)' '$(RUN_ID)' "
            "'$(BENCHMARK_COMPARE_PROFILE)' >> '$(BENCHMARK_RUN_LOG)'\n",
            encoding="utf-8",
        )

        # Exercise the real performance-target delegation hierarchy.  The
        # unrelated groups remain tiny owned fixtures so root cleanup stays
        # hermetic and inexpensive.
        tests_destination = self.root / "tests"
        tests_destination.mkdir()
        shutil.copy2(
            REPOSITORY_ROOT / "tests" / "GNUmakefile",
            tests_destination / "GNUmakefile",
        )
        benchmark_tests_destination = tests_destination / "benchmarking"
        benchmark_tests_destination.mkdir()
        (benchmark_tests_destination / "GNUmakefile").write_text(
            ".PHONY: all run clean\n"
            "all clean:\n"
            "\t@:\n"
            "run:\n"
            "\t@printf '%s\\t%s\\n' 'self-test' '$(PYTHON)' "
            ">> '$(BENCHMARK_RUN_LOG)'\n",
            encoding="utf-8",
        )
        test_make_destination = tests_destination / "make"
        test_make_destination.mkdir()
        shutil.copy2(
            REPOSITORY_ROOT / "tests" / "make" / "group.mk",
            test_make_destination / "group.mk",
        )
        test_driver_destination = tests_destination / "driver"
        test_driver_destination.mkdir()
        shutil.copy2(
            REPOSITORY_ROOT / "tests" / "driver" / "GNUmakefile",
            test_driver_destination / "GNUmakefile",
        )
        driver_cli_destination = tests_destination / "driver_cli"
        driver_cli_destination.mkdir()
        shutil.copy2(
            REPOSITORY_ROOT / "tests" / "driver_cli" / "GNUmakefile",
            driver_cli_destination / "GNUmakefile",
        )
        (driver_cli_destination / "test_openmp_performance.py").write_text(
            """#!/usr/bin/env python3
import json
import os
from pathlib import Path
import sys

names = (
    "MPIEXEC",
    "MPIEXEC_FLAGS",
    "MPI_NP_FLAG",
    "OMP_PLACES",
    "OMP_PROC_BIND",
    "PERFORMANCE_BASELINE",
    "PERFORMANCE_BUILD_ROOT",
    "PERFORMANCE_MAX_REGRESSION",
    "PERFORMANCE_MIN_SPEEDUP",
    "PERFORMANCE_OUTPUT",
    "PERFORMANCE_SAMPLES",
    "PERFORMANCE_SUITE_TIMEOUT",
    "PERFORMANCE_TIMEOUT",
    "PERFORMANCE_WARMUPS",
)
record = {
    "argv": sys.argv[1:],
    "cwd": os.getcwd(),
    "environment": {name: os.environ.get(name) for name in names},
}
with Path(os.environ["PERFORMANCE_RUN_LOG"]).open("a", encoding="utf-8") as stream:
    stream.write(json.dumps(record, sort_keys=True) + "\\n")

if "--self-test" not in sys.argv[1:]:
    output = Path(os.environ["PERFORMANCE_OUTPUT"])
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text('{"fake": true}\\n', encoding="utf-8")
""",
            encoding="utf-8",
        )

        for group in ("src", "problems", "build"):
            group_destination = tests_destination / group
            group_destination.mkdir()
            cleanup = (
                "\t$(RM) -- ../generated-test-artifact\n"
                if group == "src"
                else "\t@:\n"
            )
            (group_destination / "GNUmakefile").write_text(
                ".PHONY: all run clean list list-inline\n"
                "all run:\n\t@:\n"
                f"clean:\n{cleanup}"
                f"list list-inline:\n\t@printf '%s\\n' '{group}-fixture'\n",
                encoding="utf-8",
            )

    def _install_fake_tools(self) -> None:
        tools_directory = self.root / "fake-tools"
        tools_directory.mkdir()
        for tool_name in (
            "fake-ff",
            "fake-ar",
            "fake-mpiexec",
            "fake-benchmark-python",
        ):
            destination = tools_directory / tool_name
            shutil.copy2(SCRIPT_PATH, destination)
            destination.chmod(
                destination.stat().st_mode
                | stat.S_IXUSR
                | stat.S_IXGRP
                | stat.S_IXOTH
            )
        self.fake_compiler = tools_directory / "fake-ff"
        self.fake_archiver = tools_directory / "fake-ar"
        self.fake_mpiexec = tools_directory / "fake-mpiexec"
        self.fake_benchmark_python = tools_directory / "fake-benchmark-python"

    def _write_configuration(self) -> None:
        self.config.write_text(
            f"""COMPILER = {self.fake_compiler}
MODULE_OUTPUT = -J.
BUILD ?= debug
ifeq ($(BUILD),debug)
BUILD_OPTS = --profile=debug
else ifeq ($(BUILD),release)
BUILD_OPTS = --profile=release
else
$(error unsupported test BUILD='$(BUILD)')
endif
FF = $(COMPILER) $(BUILD_OPTS)
FFLAGS =
AR = {self.fake_archiver}
USER_LIB =
MPIEXEC = {self.fake_mpiexec}
MPIEXEC_FLAGS = --fixture-bind core
MPI_NP_FLAG = --fixture-ranks
MPIFC = $(COMPILER)
PYTHON = {sys.executable}
PFUNIT_ROOT = unused
MUMPS_DIR = unused
DOXYGEN = false
SUITE_TIMEOUT = 30s
DRIVER_CLI_TIMEOUT = 1s
DRIVER_SMOKE_TIMEOUT = 1s
DRIVER_INTEGRATION_TIMEOUT = 1
SKIP_MPI_CASES = 1
PERFORMANCE_SUITE_TIMEOUT = 30s
""",
            encoding="utf-8",
        )

    def make(
        self,
        *targets: str,
        directory: Path | None = None,
        variables: dict[str, str | Path | int] | None = None,
        expect_success: bool = True,
    ) -> subprocess.CompletedProcess[str]:
        effective_variables: dict[str, str | Path | int] = {
            "CONFIG": self.config,
            "BUILD_ROOT": self.build_root,
        }
        if variables:
            effective_variables.update(variables)
        command = [
            "make",
            "--no-print-directory",
            "-j1",
            "-C",
            str(directory or self.root),
            *(f"{name}={value}" for name, value in effective_variables.items()),
            *targets,
        ]
        completed = subprocess.run(
            command,
            check=False,
            capture_output=True,
            encoding="utf-8",
            env=self.environment,
            timeout=30,
        )
        if expect_success and completed.returncode != 0:
            raise AssertionError(
                f"command failed ({completed.returncode}): {' '.join(command)}\n"
                f"stdout:\n{completed.stdout}\nstderr:\n{completed.stderr}"
            )
        if not expect_success and completed.returncode == 0:
            raise AssertionError(
                f"command unexpectedly succeeded: {' '.join(command)}\n"
                f"stdout:\n{completed.stdout}\nstderr:\n{completed.stderr}"
            )
        return completed

    def clear_logs(self) -> None:
        self.tool_log.unlink(missing_ok=True)
        self.run_log.unlink(missing_ok=True)
        self.performance_log.unlink(missing_ok=True)
        self.benchmark_log.unlink(missing_ok=True)
        self.benchmark_python_log.unlink(missing_ok=True)

    def tool_records(self) -> list[dict[str, object]]:
        return self._json_lines(self.tool_log)

    def run_records(self) -> list[dict[str, object]]:
        return self._json_lines(self.run_log)

    def performance_records(self) -> list[dict[str, object]]:
        return self._json_lines(self.performance_log)

    def benchmark_records(self) -> list[tuple[str, ...]]:
        if not self.benchmark_log.exists():
            return []
        return [
            tuple(line.split("\t"))
            for line in self.benchmark_log.read_text(encoding="utf-8").splitlines()
        ]

    def benchmark_python_records(self) -> list[dict[str, object]]:
        return self._json_lines(self.benchmark_python_log)

    @staticmethod
    def _json_lines(path: Path) -> list[dict[str, object]]:
        if not path.exists():
            return []
        return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()]


class HierarchicalMakeTests(unittest.TestCase):
    def setUp(self) -> None:
        self.fixture = MakeFixture()

    def tearDown(self) -> None:
        self.fixture.close()

    def assert_failed_with(
        self, result: subprocess.CompletedProcess[str], message: str
    ) -> None:
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(message, result.stdout + result.stderr)

    @staticmethod
    def _records_of_kind(
        records: list[dict[str, object]], kind: str
    ) -> list[dict[str, object]]:
        return [record for record in records if record.get("kind") == kind]

    def test_manifests_incremental_recovery_full_build_run_and_clean(self) -> None:
        copied_core_sources = sorted(
            path.name for path in (self.fixture.root / "src").glob("*.F90")
        )
        self.assertEqual(
            copied_core_sources,
            sorted([*CORE_SOURCES, *INACTIVE_CORE_SOURCES]),
        )
        listed_sources = self.fixture.make(
            "-s", "list-sources", directory=self.fixture.root / "src"
        ).stdout.splitlines()
        self.assertEqual(listed_sources, CORE_SOURCES)

        listed_problems = self.fixture.make("-s", "list-problems").stdout.splitlines()
        self.assertEqual(listed_problems, list(PROBLEMS))
        copied_problem_directories = sorted(
            path.name
            for path in (self.fixture.root / "problems").iterdir()
            if path.is_dir() and (path / "GNUmakefile").is_file()
        )
        self.assertEqual(
            copied_problem_directories,
            sorted(directory_name for directory_name, _ in PROBLEMS.values()),
        )
        directory_lines = self.fixture.make(
            "-s", "list-directories", directory=self.fixture.root / "problems"
        ).stdout.splitlines()
        self.assertEqual(
            dict(line.split() for line in directory_lines),
            {name: description[0] for name, description in PROBLEMS.items()},
        )
        for problem_name, (directory_name, expected_sources) in PROBLEMS.items():
            self.assertTrue(
                (self.fixture.root / "problems" / directory_name / "GNUmakefile").is_file()
            )
            copied_problem_sources = sorted(
                path.name
                for path in (self.fixture.root / "problems" / directory_name).glob(
                    "*.F90"
                )
            )
            self.assertEqual(
                copied_problem_sources,
                sorted(expected_sources),
                problem_name,
            )
            actual_sources = self.fixture.make(
                "-s",
                "list-sources",
                directory=self.fixture.root / "problems",
                variables={"PROBLEM": problem_name},
            ).stdout.splitlines()
            self.assertEqual(actual_sources, expected_sources, problem_name)

        self.fixture.clear_logs()
        self.fixture.make("build", variables={"PROBLEM": "heat"})
        records = self.fixture.tool_records()
        compiles = self._records_of_kind(records, "compile")
        self.assertEqual(len(compiles), len(CORE_SOURCES) + 3)
        self.assertEqual(len(self._records_of_kind(records, "archive")), 1)
        self.assertEqual(len(self._records_of_kind(records, "link")), 1)
        self.assertEqual(
            [Path(str(record["source"])).name for record in compiles[: len(CORE_SOURCES)]],
            CORE_SOURCES,
        )

        self.fixture.clear_logs()
        self.fixture.make("build", variables={"PROBLEM": "heat"})
        self.assertEqual(self.fixture.tool_records(), [], "no-op build ran a tool")

        self.fixture.clear_logs()
        self.fixture.make(
            "build", variables={"PROBLEM": "heat", "BUILD": "release"}
        )
        records = self.fixture.tool_records()
        self.assertEqual(len(self._records_of_kind(records, "compile")), 31)
        self.assertEqual(len(self._records_of_kind(records, "archive")), 1)
        self.assertEqual(len(self._records_of_kind(records, "link")), 1)
        for record in self._records_of_kind(records, "compile"):
            self.assertIn("--profile=release", record["argv"])

        self.fixture.clear_logs()
        self.fixture.make(
            "build", variables={"PROBLEM": "heat", "BUILD": "release"}
        )
        self.assertEqual(self.fixture.tool_records(), [])

        time.sleep(0.02)
        (self.fixture.build_root / "setup.mod").unlink()
        self.fixture.clear_logs()
        self.fixture.make(
            "build", variables={"PROBLEM": "heat", "BUILD": "release"}
        )
        records = self.fixture.tool_records()
        self.assertEqual(len(self._records_of_kind(records, "compile")), 31)
        self.assertEqual(len(self._records_of_kind(records, "archive")), 1)
        self.assertEqual(len(self._records_of_kind(records, "link")), 1)
        self.assertTrue((self.fixture.build_root / "setup.mod").is_file())

        heat_objects = self.fixture.root / "problems" / "heat" / "_OBJ"
        time.sleep(0.02)
        (heat_objects / "input_data.mod").unlink()
        self.fixture.clear_logs()
        self.fixture.make(
            "build", variables={"PROBLEM": "heat", "BUILD": "release"}
        )
        records = self.fixture.tool_records()
        self.assertEqual(len(self._records_of_kind(records, "compile")), 3)
        self.assertEqual(len(self._records_of_kind(records, "archive")), 0)
        self.assertEqual(len(self._records_of_kind(records, "link")), 1)
        self.assertTrue((heat_objects / "input_data.mod").is_file())

        self.fixture.clear_logs()
        self.fixture.make("all", variables={"BUILD": "release"})
        records = self.fixture.tool_records()
        expected_new_problem_sources = sum(
            len(sources) for _, sources in PROBLEMS.values()
        ) - len(PROBLEMS["heat"][1])
        self.assertEqual(
            len(self._records_of_kind(records, "compile")),
            expected_new_problem_sources,
        )
        self.assertEqual(len(self._records_of_kind(records, "archive")), 0)
        self.assertEqual(len(self._records_of_kind(records, "link")), 9)
        for problem_name in PROBLEMS:
            self.assertTrue(
                (self.fixture.build_root / "EXEC" / problem_name).is_file(),
                problem_name,
            )

        self.fixture.clear_logs()
        self.fixture.make("all", variables={"BUILD": "release"})
        self.assertEqual(self.fixture.tool_records(), [], "no-op all ran a tool")

        heat_executable = self.fixture.build_root / "EXEC" / "heat"
        heat_executable.unlink()
        self.fixture.clear_logs()
        self.fixture.make(
            "build", variables={"PROBLEM": "heat", "BUILD": "release"}
        )
        records = self.fixture.tool_records()
        self.assertEqual(len(self._records_of_kind(records, "compile")), 0)
        self.assertEqual(len(self._records_of_kind(records, "archive")), 0)
        self.assertEqual(len(self._records_of_kind(records, "link")), 1)

        time.sleep(0.02)
        (self.fixture.build_root / "LIB" / "libads.a").touch()
        self.fixture.clear_logs()
        self.fixture.make(
            "build", variables={"PROBLEM": "heat", "BUILD": "release"}
        )
        records = self.fixture.tool_records()
        self.assertEqual(len(self._records_of_kind(records, "compile")), 3)
        self.assertEqual(len(self._records_of_kind(records, "archive")), 0)
        self.assertEqual(len(self._records_of_kind(records, "link")), 1)

        self.fixture.clear_logs()
        self.fixture.make("all", variables={"BUILD": "release"})
        records = self.fixture.tool_records()
        self.assertEqual(
            len(self._records_of_kind(records, "compile")),
            expected_new_problem_sources,
        )
        self.assertEqual(len(self._records_of_kind(records, "archive")), 0)
        self.assertEqual(len(self._records_of_kind(records, "link")), 9)

        runtime_variables = {
            "ARGS": "arg-one arg-two",
            "BUILD": "release",
            "MPIEXEC_FLAGS": "--fake-option",
            "MPI_NP_FLAG": "--ranks",
            "NP": 3,
            "OIL_SEED": 4242,
            "OMP_DYNAMIC": "TRUE",
            "OMP_NUM_THREADS": 6,
            "OMP_PROC_BIND": "spread",
            "PROBLEM": "oil",
            "RUN_DIR": "custom-run",
            "RUN_ENV": "FORWARDED=visible",
        }
        shown = self.fixture.make("show-run", variables=runtime_variables).stdout
        for expected_line in (
            r"(?m)^PROBLEM\s+oil$",
            r"(?m)^ARGS\s+arg-one arg-two$",
            r"(?m)^NP\s+3$",
            r"(?m)^MPI_NP_FLAG\s+--ranks$",
            r"(?m)^OMP_NUM_THREADS\s+6$",
            r"(?m)^OMP_DYNAMIC\s+TRUE$",
            r"(?m)^OMP_PROC_BIND\s+spread$",
            r"(?m)^OIL_SEED\s+4242$",
            r"(?m)^PROBLEM_RUN_ENV\s+ADS_OIL_RANDOM_SEED=4242$",
        ):
            self.assertRegex(shown, expected_line)
        self.assertRegex(
            shown,
            rf"(?m)^RUN_DIR\s+{re.escape(str(self.fixture.root / 'custom-run'))}$",
        )

        self.fixture.clear_logs()
        self.fixture.make("run", variables=runtime_variables)
        tool_records = self.fixture.tool_records()
        self.assertEqual(self._records_of_kind(tool_records, "compile"), [])
        launches = self._records_of_kind(tool_records, "launch")
        self.assertEqual(len(launches), 1)
        launch_arguments = launches[0]["argv"]
        self.assertEqual(launch_arguments[0:3], ["--fake-option", "--ranks", "3"])
        self.assertEqual(Path(launch_arguments[3]).name, "oil")
        self.assertEqual(launch_arguments[4:], ["arg-one", "arg-two"])
        run_records = self.fixture.run_records()
        self.assertEqual(len(run_records), 1)
        self.assertEqual(run_records[0]["argv"], ["arg-one", "arg-two"])
        self.assertEqual(run_records[0]["cwd"], str(self.fixture.root / "custom-run"))
        self.assertEqual(
            run_records[0]["environment"],
            {
                "ADS_OIL_RANDOM_SEED": "4242",
                "FORWARDED": "visible",
                "OMP_DYNAMIC": "TRUE",
                "OMP_NUM_THREADS": "6",
                "OMP_PROC_BIND": "spread",
            },
        )

        core_sentinel = self.fixture.build_root / "_OBJ" / "foreign.keep"
        executable_sentinel = self.fixture.build_root / "EXEC" / "foreign.keep"
        module_sentinel = self.fixture.build_root / "foreign.mod"
        problem_sentinel = heat_objects / "foreign.keep"
        for sentinel in (
            core_sentinel,
            executable_sentinel,
            module_sentinel,
            problem_sentinel,
        ):
            sentinel.parent.mkdir(parents=True, exist_ok=True)
            sentinel.write_text("foreign\n", encoding="utf-8")

        documentation_artifact = self.fixture.root / "doxygen" / "owned"
        documentation_artifact.parent.mkdir()
        documentation_artifact.write_text("generated\n", encoding="utf-8")
        test_artifact = self.fixture.root / "tests" / "generated-test-artifact"
        test_artifact.write_text("generated\n", encoding="utf-8")

        self.fixture.make("clean", variables={"BUILD": "release"})
        self.fixture.make("clean", variables={"BUILD": "release"})
        for sentinel in (
            core_sentinel,
            executable_sentinel,
            module_sentinel,
            problem_sentinel,
        ):
            self.assertEqual(sentinel.read_text(encoding="utf-8"), "foreign\n")
        self.assertTrue(self.fixture.config.is_file())
        self.assertFalse(documentation_artifact.exists())
        self.assertFalse(test_artifact.exists())
        self.assertFalse((self.fixture.build_root / "LIB" / "libads.a").exists())
        for source_name in CORE_SOURCES:
            self.assertFalse(
                (self.fixture.build_root / "_OBJ" / Path(source_name).with_suffix(".o")).exists()
            )
        for module_name in CORE_MODULES:
            self.assertFalse((self.fixture.build_root / f"{module_name}.mod").exists())
        for problem_name, (directory_name, sources) in PROBLEMS.items():
            self.assertFalse((self.fixture.build_root / "EXEC" / problem_name).exists())
            object_directory = self.fixture.root / "problems" / directory_name / "_OBJ"
            for source_name in sources:
                self.assertFalse((object_directory / Path(source_name).with_suffix(".o")).exists())

    def test_benchmark_targets_delegate_without_entering_build_or_test_flows(self) -> None:
        results = self.fixture.root / "benchmarks" / "igrm_strong_scaling"
        results.mkdir(parents=True)
        sentinel = results / "user-results.csv"
        sentinel.write_text("preserve-me\n", encoding="utf-8")

        self.fixture.clear_logs()
        self.fixture.make(
            "benchmark-plan", variables={"BENCHMARK_PROFILE": "temporal-full"}
        )
        self.fixture.make("benchmark-self-test")
        self.assertEqual(
            self.fixture.benchmark_records(),
            [("plan", sys.executable), ("self-test", sys.executable)],
        )
        self.assertEqual(self.fixture.tool_records(), [])

        self.fixture.make("benchmark-build", variables={"BUILD": "release"})
        self.fixture.make(
            "benchmark-smoke", variables={"BENCHMARK_RUN_ID": "hierarchy-smoke"}
        )
        self.fixture.make(
            "benchmark-convergence", variables={"RUN_ID": "hierarchy-convergence"}
        )
        self.fixture.make(
            "benchmark-resume", variables={"RUN_ID": "hierarchy-convergence"}
        )
        self.fixture.make(
            "benchmark-analyze", variables={"RUN_ID": "hierarchy-convergence"}
        )
        self.fixture.make(
            "benchmark-strong",
            variables={
                "RUN_ID": "hierarchy-strong",
                "BENCHMARK_STRONG_PROFILE": "strong-scaling-smoke",
            },
        )
        self.fixture.make(
            "benchmark-compare",
            variables={
                "BENCHMARK_BASELINE_RESULTS": "benchmarks/baseline",
                "BENCHMARK_CANDIDATE_RESULTS": "benchmarks/candidate",
            },
        )
        self.assertEqual(
            self.fixture.benchmark_records(),
            [
                ("plan", sys.executable),
                ("self-test", sys.executable),
                ("build", sys.executable),
                ("smoke", sys.executable),
                ("convergence", sys.executable),
                (
                    "resume",
                    sys.executable,
                    "hierarchy-convergence",
                    "temporal-full",
                ),
                ("analyze", sys.executable),
                (
                    "strong",
                    sys.executable,
                    "hierarchy-strong",
                    "strong-scaling-smoke",
                ),
                (
                    "compare",
                    sys.executable,
                    str(self.fixture.root / "benchmarks" / "baseline"),
                    str(self.fixture.root / "benchmarks" / "candidate"),
                    "",
                    "",
                    "",
                    "strong-scaling-smoke",
                ),
            ],
        )
        self.assertEqual(self.fixture.tool_records(), [])

        self.fixture.clear_logs()
        self.fixture.make(
            "benchmark-compare",
            variables={
                "RUN_ID": "hierarchy-ab",
                "BENCHMARK_BASELINE_REF": "baseline-ref",
                "BENCHMARK_CANDIDATE_REF": "candidate-ref",
                "BENCHMARK_COMPARE_PROFILE": "strong-scaling-smoke",
            },
        )
        self.assertEqual(
            self.fixture.benchmark_records(),
            [
                (
                    "compare",
                    sys.executable,
                    "",
                    "",
                    "baseline-ref",
                    "candidate-ref",
                    "hierarchy-ab",
                    "strong-scaling-smoke",
                )
            ],
        )
        self.assertEqual(self.fixture.tool_records(), [])

        self.fixture.clear_logs()
        self.fixture.make("-s", "list-problems")
        self.assertEqual(self.fixture.benchmark_records(), [])

        self.fixture.make("clean-benchmark-build")
        self.fixture.make("clean-benchmark-build")
        self.assertEqual(
            self.fixture.benchmark_records(),
            [("clean-build", sys.executable), ("clean-build", sys.executable)],
        )
        self.assertEqual(sentinel.read_text(encoding="utf-8"), "preserve-me\n")

        self.fixture.clear_logs()
        self.fixture.make("clean")
        self.assertEqual(
            self.fixture.benchmark_records(), [("clean-build", sys.executable)]
        )
        self.assertEqual(sentinel.read_text(encoding="utf-8"), "preserve-me\n")

    def test_spatial_convergence_targets_forward_run_id_and_profile(self) -> None:
        self.fixture.make(
            "benchmark-h-convergence",
            variables={
                "RUN_ID": "hierarchy-h-convergence",
                "BENCHMARK_H_CONVERGENCE_PROFILE": "h-convergence-smoke",
            },
        )
        self.fixture.make(
            "benchmark-p-convergence",
            variables={
                "RUN_ID": "hierarchy-p-convergence",
                "BENCHMARK_P_CONVERGENCE_PROFILE": "p-anisotropic-smoke",
            },
        )
        self.fixture.make(
            "benchmark-resume",
            variables={
                "RUN_ID": "hierarchy-h-resume",
                "BENCHMARK_RESUME_PROFILE": "h-convergence-smoke",
            },
        )

        self.assertEqual(
            self.fixture.benchmark_records(),
            [
                (
                    "h-convergence",
                    sys.executable,
                    "hierarchy-h-convergence",
                    "h-convergence-smoke",
                ),
                (
                    "p-convergence",
                    sys.executable,
                    "hierarchy-p-convergence",
                    "p-anisotropic-smoke",
                ),
                (
                    "resume",
                    sys.executable,
                    "hierarchy-h-resume",
                    "h-convergence-smoke",
                ),
            ],
        )
        self.assertEqual(self.fixture.tool_records(), [])

    def test_validation_target_forwards_run_id_and_profile(self) -> None:
        self.fixture.make(
            "benchmark-validate",
            variables={
                "RUN_ID": "hierarchy-field-validation",
                "BENCHMARK_VALIDATION_PROFILE": "validation-smoke",
            },
        )
        self.assertEqual(
            self.fixture.benchmark_records(),
            [
                (
                    "validate",
                    sys.executable,
                    "hierarchy-field-validation",
                    "validation-smoke",
                )
            ],
        )
        self.assertEqual(self.fixture.tool_records(), [])

    def test_weak_target_forwards_run_id_profile_and_launcher_template(self) -> None:
        self.fixture.make(
            "benchmark-weak",
            variables={
                "RUN_ID": "hierarchy-weak-scaling",
                "BENCHMARK_WEAK_PROFILE": "weak-scaling-smoke",
                "BENCHMARK_LAUNCHER_TEMPLATE": (
                    "srun --ntasks={ranks} --cpus-per-task={threads} {payload}"
                ),
            },
        )
        self.assertEqual(
            self.fixture.benchmark_records(),
            [
                (
                    "weak",
                    sys.executable,
                    "hierarchy-weak-scaling",
                    "weak-scaling-smoke",
                    "srun --ntasks={ranks} --cpus-per-task={threads} {payload}",
                )
            ],
        )
        self.assertEqual(self.fixture.tool_records(), [])

    def test_shard_targets_forward_profiles_resources_and_launcher(self) -> None:
        launcher = (
            "srun --label='weak scaling shard' --ntasks={ranks} "
            "--cpus-per-task={threads} {payload}"
        )
        capacity = "--available-mpi-slots 16 --available-cpu-slots 32"
        self.fixture.make(
            "benchmark-shard-plan",
            variables={
                "RUN_ID": "weak-parent",
                "BENCHMARK_SHARD_PROFILE": "local-weak-scaling",
                "BENCHMARK_SHARD_STRATEGY": "index",
                "BENCHMARK_SHARD_COUNT": 3,
                "BENCHMARK_LAUNCHER_TEMPLATE": launcher,
                "BENCHMARK_PLAN_ARGS": capacity,
            },
        )
        self.fixture.make(
            "benchmark-run-shard",
            variables={
                "PARENT_RUN_ID": "weak-parent",
                "SHARD_INDEX": 1,
                "RUN_ID": "weak-parent-001",
                "BENCHMARK_LAUNCHER_TEMPLATE": launcher,
                "BENCHMARK_PLAN_ARGS": capacity,
            },
        )
        self.fixture.make(
            "benchmark-merge-shards",
            variables={
                "PARENT_RUN_ID": "weak-parent",
                "SHARD_RUNS": "weak-parent-000 weak-parent-001 weak-parent-002",
                "BENCHMARK_LAUNCHER_TEMPLATE": launcher,
                "BENCHMARK_ANALYZE_ARGS": "--plot",
            },
        )

        self.assertEqual(
            self.fixture.benchmark_records(),
            [
                (
                    "shard-plan",
                    sys.executable,
                    "weak-parent",
                    "local-weak-scaling",
                    "index",
                    "3",
                    launcher,
                    capacity,
                ),
                (
                    "run-shard",
                    sys.executable,
                    "weak-parent",
                    "1",
                    "weak-parent-001",
                    launcher,
                    capacity,
                ),
                (
                    "merge-shards",
                    sys.executable,
                    "weak-parent",
                    "weak-parent-000 weak-parent-001 weak-parent-002",
                    launcher,
                    "--plot",
                ),
            ],
        )
        self.assertEqual(self.fixture.tool_records(), [])

    def test_plan_commands_use_configured_mpi_and_safe_launcher_environment(
        self,
    ) -> None:
        shutil.copy2(
            REPOSITORY_ROOT / "benchmarking" / "GNUmakefile",
            self.fixture.root / "benchmarking" / "GNUmakefile",
        )
        launcher = (
            "srun --label='two word allocation' --ntasks={ranks} "
            "--cpus-per-task={threads} {payload}"
        )

        self.fixture.make(
            "benchmark-plan",
            variables={
                "BENCHMARK_LAUNCHER_TEMPLATE": launcher,
                "BENCHMARK_PLAN_ARGS": "--show-commands",
                "BENCHMARK_PROFILE": "weak-scaling-smoke",
                "PYTHON": self.fixture.fake_benchmark_python,
            },
        )

        records = self.fixture.benchmark_python_records()
        self.assertEqual(len(records), 1)
        record = records[0]
        self.assertEqual(record["tool"], "benchmark-python")
        self.assertIn("--show-commands", record["argv"])
        self.assertIn("weak-scaling-smoke", record["argv"])
        self.assertEqual(
            record["environment"],
            {
                "BENCHMARK_LAUNCHER_TEMPLATE": launcher,
                "MPIEXEC": str(self.fixture.fake_mpiexec),
                "MPIEXEC_FLAGS": "--fixture-bind core",
                "MPI_NP_FLAG": "--fixture-ranks",
            },
        )

    def test_performance_targets_release_forwarding_cleanup_and_guards(self) -> None:
        performance_root = (
            self.fixture.root / "build" / "openmp-performance-fixture"
        )
        baseline = self.fixture.root / "known-good-performance.json"
        baseline.write_text('{"summary": {}}\n', encoding="utf-8")
        performance_variables: dict[str, str | Path | int] = {
            "PERFORMANCE_BUILD_ROOT": performance_root,
            "PERFORMANCE_SUITE_TIMEOUT": "19s",
            "PERFORMANCE_TIMEOUT": "17.5",
            "PERFORMANCE_WARMUPS": 2,
            "PERFORMANCE_SAMPLES": 5,
            "PERFORMANCE_MIN_SPEEDUP": "1.23",
            "PERFORMANCE_MAX_REGRESSION": "1.07",
            "PERFORMANCE_BASELINE": baseline,
            "MPIEXEC_FLAGS": "--fake-mpi-option value",
            "MPI_NP_FLAG": "--ranks",
            "OMP_PROC_BIND": "spread",
            "OMP_PLACES": "threads",
        }
        expected_forwarded = {
            "MPIEXEC": str(self.fixture.fake_mpiexec),
            "MPIEXEC_FLAGS": "--fake-mpi-option value",
            "MPI_NP_FLAG": "--ranks",
            "OMP_PLACES": "threads",
            "OMP_PROC_BIND": "spread",
            "PERFORMANCE_BASELINE": str(baseline.resolve()),
            "PERFORMANCE_BUILD_ROOT": str(performance_root.resolve()),
            "PERFORMANCE_MAX_REGRESSION": "1.07",
            "PERFORMANCE_MIN_SPEEDUP": "1.23",
            "PERFORMANCE_SAMPLES": "5",
            "PERFORMANCE_SUITE_TIMEOUT": "19s",
            "PERFORMANCE_TIMEOUT": "17.5",
            "PERFORMANCE_WARMUPS": "2",
        }

        self.fixture.make(
            "test-performance-self-test", variables=performance_variables
        )
        self_test_records = self.fixture.performance_records()
        self.assertEqual(len(self_test_records), 1)
        self.assertEqual(self_test_records[0]["argv"], ["--self-test"])
        self.assertEqual(
            self_test_records[0]["cwd"],
            str(self.fixture.root / "tests" / "driver_cli"),
        )
        self_test_environment = self_test_records[0]["environment"]
        for name, value in expected_forwarded.items():
            self.assertEqual(self_test_environment[name], value, name)
        self.assertIsNone(self_test_environment["PERFORMANCE_OUTPUT"])
        self.assertEqual(self.fixture.tool_records(), [])

        ordinary_sentinel = self.fixture.build_root / "ordinary.keep"
        ordinary_sentinel.parent.mkdir(parents=True)
        ordinary_sentinel.write_text("ordinary\n", encoding="utf-8")
        self.fixture.clear_logs()
        self.fixture.make("test-performance", variables=performance_variables)

        performance_records = self.fixture.performance_records()
        self.assertEqual(
            [record["argv"] for record in performance_records],
            [["--self-test"], []],
        )
        measurement_environment = performance_records[1]["environment"]
        for name, value in expected_forwarded.items():
            self.assertEqual(measurement_environment[name], value, name)
        performance_result = performance_root / "openmp-performance.json"
        self.assertEqual(
            measurement_environment["PERFORMANCE_OUTPUT"],
            str(performance_result),
        )
        self.assertTrue(performance_result.is_file())

        tool_records = self.fixture.tool_records()
        compiles = self._records_of_kind(tool_records, "compile")
        links = self._records_of_kind(tool_records, "link")
        archives = self._records_of_kind(tool_records, "archive")
        self.assertEqual(len(compiles), len(CORE_SOURCES) + 3)
        self.assertEqual(len(links), 1)
        self.assertEqual(len(archives), 1)
        problem_compile_sources = [
            Path(str(record["source"]))
            for record in compiles
            if f"{os.sep}problems{os.sep}" in str(record["source"])
        ]
        self.assertEqual(
            [path.name for path in problem_compile_sources],
            PROBLEMS["igrm_l2"][1],
        )
        self.assertTrue(
            all(
                path.parent.name == PROBLEMS["igrm_l2"][0]
                for path in problem_compile_sources
            )
        )
        for record in (*compiles, *links):
            self.assertIn("--profile=release", record["argv"])
        for record in tool_records:
            output = Path(str(record["output"]))
            self.assertTrue(
                output.resolve().is_relative_to(performance_root.resolve()),
                output,
            )
        self.assertEqual(ordinary_sentinel.read_text(encoding="utf-8"), "ordinary\n")
        self.assertFalse((self.fixture.build_root / "LIB" / "libads.a").exists())
        self.assertTrue((performance_root / "EXEC" / "igrm_l2").is_file())
        self.assertTrue((performance_root / "LIB" / "libads.a").is_file())
        performance_marker = performance_root / ".ads-openmp-performance-root"
        self.assertEqual(
            performance_marker.read_text(encoding="utf-8"),
            "ADS_MPI_OPENMP_PERFORMANCE_ROOT="
            f"{performance_root.resolve()}\n",
        )

        performance_sentinel = performance_root / "foreign.keep"
        performance_sentinel.write_text("foreign\n", encoding="utf-8")
        self.fixture.clear_logs()
        self.fixture.make("clean-performance", variables=performance_variables)
        self.fixture.make("clean-performance", variables=performance_variables)
        self.assertEqual(self.fixture.tool_records(), [])
        self.assertEqual(self.fixture.performance_records(), [])
        self.assertEqual(ordinary_sentinel.read_text(encoding="utf-8"), "ordinary\n")
        self.assertEqual(performance_sentinel.read_text(encoding="utf-8"), "foreign\n")
        self.assertTrue(performance_marker.is_file())
        self.assertFalse(performance_result.exists())
        self.assertFalse((performance_root / "EXEC" / "igrm_l2").exists())
        self.assertFalse((performance_root / "LIB" / "libads.a").exists())
        self.assertFalse((performance_root / "igrm_l2_OBJ" / "main.o").exists())
        self.assertFalse((performance_root / "_OBJ" / "Setup.o").exists())

        driver_cli = self.fixture.root / "tests" / "driver_cli"
        symlink = self.fixture.root / "build" / "unsafe-performance-link"
        symlink.symlink_to(self.fixture.root / "src", target_is_directory=True)
        unsafe_roots = (
            Path("/"),
            self.fixture.root,
            self.fixture.root / "src",
            self.fixture.root / "problems",
            self.fixture.root / "tests",
            self.fixture.build_root,
            symlink,
        )
        for unsafe_root in unsafe_roots:
            with self.subTest(unsafe_performance_root=unsafe_root):
                self.fixture.clear_logs()
                result = self.fixture.make(
                    "validate-performance-paths",
                    directory=driver_cli,
                    variables={"PERFORMANCE_BUILD_ROOT": unsafe_root},
                    expect_success=False,
                )
                self.assert_failed_with(result, "Unsafe PERFORMANCE_BUILD_ROOT")
                self.assertEqual(self.fixture.tool_records(), [])
                self.assertEqual(self.fixture.performance_records(), [])

    def test_coverage_root_ownership_cleanup_and_guards(self) -> None:
        coverage_root = self.fixture.root / "build" / "coverage-fixture"
        coverage_build = coverage_root / "instrumented-build"
        variables = {
            "COVERAGE_ROOT": coverage_root,
            "COVERAGE_BUILD_ROOT": coverage_build,
        }
        marker = coverage_root / ".ads-coverage-root"

        self.fixture.make("prepare-coverage-root", variables=variables)
        self.assertEqual(
            marker.read_text(encoding="utf-8"),
            f"ADS_MPI_COVERAGE_ROOT={coverage_root.resolve()}\n",
        )

        generated = (
            coverage_build / "_OBJ" / "Setup.gcno",
            coverage_build / "problem-objects" / "heat" / "main.gcno",
            coverage_root / "html" / "index.html",
            coverage_root / "coverage.info",
            coverage_root / "coverage-summary.json",
        )
        for path in generated:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("generated\n", encoding="utf-8")
        foreign = coverage_root / "foreign.keep"
        foreign.write_text("foreign\n", encoding="utf-8")

        self.fixture.make("clean-coverage", variables=variables)
        self.fixture.make("clean-coverage", variables=variables)
        self.assertTrue(marker.is_file())
        self.assertEqual(foreign.read_text(encoding="utf-8"), "foreign\n")
        for path in generated:
            self.assertFalse(path.exists(), path)

        foreign.unlink()
        self.fixture.make("clean-coverage", variables=variables)
        self.assertFalse(coverage_root.exists())

        unowned_root = self.fixture.root / "build" / "unowned-coverage"
        unowned_root.mkdir(parents=True)
        unowned_file = unowned_root / "foreign.keep"
        unowned_file.write_text("foreign\n", encoding="utf-8")
        result = self.fixture.make(
            "prepare-coverage-root",
            variables={"COVERAGE_ROOT": unowned_root},
            expect_success=False,
        )
        self.assert_failed_with(result, "Refusing non-empty unowned COVERAGE_ROOT")
        self.assertEqual(unowned_file.read_text(encoding="utf-8"), "foreign\n")

        symlink = self.fixture.root / "build" / "unsafe-coverage-link"
        symlink.symlink_to(self.fixture.root / "src", target_is_directory=True)
        unsafe_roots = (
            Path("/"),
            self.fixture.root,
            self.fixture.root / "build",
            self.fixture.root / "src",
            self.fixture.root / "problems",
            self.fixture.root / "tests",
            self.fixture.build_root,
            symlink,
        )
        for unsafe_root in unsafe_roots:
            with self.subTest(unsafe_coverage_root=unsafe_root):
                result = self.fixture.make(
                    "validate-coverage-paths",
                    variables={"COVERAGE_ROOT": unsafe_root},
                    expect_success=False,
                )
                self.assert_failed_with(result, "Unsafe COVERAGE_ROOT")

        performance_root = self.fixture.root / "build" / "shared-root"
        result = self.fixture.make(
            "validate-coverage-paths",
            variables={
                "COVERAGE_ROOT": performance_root,
                "PERFORMANCE_BUILD_ROOT": performance_root,
            },
            expect_success=False,
        )
        self.assert_failed_with(result, "COVERAGE_ROOT overlaps another build root")

        result = self.fixture.make(
            "validate-coverage-paths",
            variables={
                "COVERAGE_ROOT": self.fixture.root / "build" / "safe-coverage",
                "COVERAGE_BUILD_ROOT": self.fixture.root / "build" / "outside",
            },
            expect_success=False,
        )
        self.assert_failed_with(
            result, "COVERAGE_BUILD_ROOT must be inside COVERAGE_ROOT"
        )

    def test_unsafe_path_guards_fail_before_invoking_tools(self) -> None:
        checks = [
            (
                self.fixture.root / "src",
                {"BUILD_ROOT": self.fixture.root},
                "Unsafe BUILD_ROOT",
            ),
            (
                self.fixture.root / "src",
                {"CORE_OBJ_DIR": self.fixture.root / "src"},
                "Unsafe CORE_OBJ_DIR",
            ),
            (
                self.fixture.root / "problems" / "heat",
                {"BUILD_ROOT": self.fixture.root},
                "Unsafe BUILD_ROOT",
            ),
            (
                self.fixture.root / "problems" / "heat",
                {"PROBLEM_OBJ_DIR": self.fixture.root / "problems" / "heat"},
                "Unsafe PROBLEM_OBJ_DIR",
            ),
            (
                self.fixture.root / "problems" / "heat",
                {"EXEC_DIR": self.fixture.root / "problems"},
                "Unsafe EXEC_DIR",
            ),
        ]
        self.fixture.clear_logs()
        for directory, variables, expected_message in checks:
            with self.subTest(message=expected_message, variables=variables):
                result = self.fixture.make(
                    "build",
                    directory=directory,
                    variables=variables,
                    expect_success=False,
                )
                self.assert_failed_with(result, expected_message)

        legacy_source = self.fixture.root / "src" / "Setup.F90"
        result = self.fixture.make(
            "build",
            directory=self.fixture.root / "mymake",
            variables={
                "BUILD_ROOT": self.fixture.root,
                "EXEC": "legacy_safe",
                "SOURCE_ALL": legacy_source,
            },
            expect_success=False,
        )
        self.assert_failed_with(result, "Unsafe legacy BUILD_ROOT")
        result = self.fixture.make(
            "build",
            directory=self.fixture.root / "mymake",
            variables={"EXEC": "../escape", "SOURCE_ALL": legacy_source},
            expect_success=False,
        )
        self.assert_failed_with(result, "Unsafe legacy EXEC")
        self.assertEqual(self.fixture.tool_records(), [])

    def test_legacy_build_validation_and_atomic_marker_cleanup(self) -> None:
        source_all = " ".join(
            str(self.fixture.root / "src" / source_name)
            for source_name in ("Setup.F90", "Interfaces.F90")
        )
        legacy_root = self.fixture.build_root / "_LEGACY_OBJ"
        legacy_root.mkdir(parents=True)
        unowned = legacy_root / "foreign.keep"
        unowned.write_text("foreign\n", encoding="utf-8")
        result = self.fixture.make(
            "build",
            directory=self.fixture.root / "mymake",
            variables={"EXEC": "legacy_a", "SOURCE_ALL": source_all},
            expect_success=False,
        )
        self.assert_failed_with(result, "Refusing to adopt non-empty unmarked directory")
        self.assertEqual(unowned.read_text(encoding="utf-8"), "foreign\n")
        shutil.rmtree(legacy_root)

        self.fixture.clear_logs()
        self.fixture.make(
            "build",
            directory=self.fixture.root / "mymake",
            variables={"EXEC": "legacy_a", "SOURCE_ALL": source_all},
        )
        records = self.fixture.tool_records()
        self.assertEqual(len(self._records_of_kind(records, "compile")), 2)
        self.assertEqual(len(self._records_of_kind(records, "link")), 1)
        self.assertEqual(len(self._records_of_kind(records, "archive")), 0)
        legacy_a_directory = legacy_root / "legacy_a"
        legacy_a_executable = self.fixture.build_root / "EXEC" / "legacy_a"
        self.assertTrue(legacy_a_directory.is_dir())
        self.assertTrue(legacy_a_executable.is_file())

        self.fixture.clear_logs()
        self.fixture.make(
            "build",
            directory=self.fixture.root / "mymake",
            variables={"EXEC": "legacy_a", "SOURCE_ALL": source_all},
        )
        self.assertEqual(self.fixture.tool_records(), [])

        inherited_manifest = self.fixture.make(
            "-s",
            "list-problems",
            directory=self.fixture.root / "mymake",
            variables={"EXEC": "legacy_a", "SOURCE_ALL": source_all},
        ).stdout.splitlines()
        self.assertEqual(inherited_manifest, list(PROBLEMS))

        invalid_cases: list[tuple[dict[str, str | Path], str]] = [
            ({"EXEC": "empty", "SOURCE_ALL": ""}, "SOURCE_ALL was supplied but is empty"),
            (
                {
                    "EXEC": "lowercase",
                    "SOURCE_ALL": self.fixture.root / "unsupported.f90",
                },
                "ordered .F90 files only",
            ),
        ]
        (self.fixture.root / "unsupported.f90").write_text(
            "program unsupported\nend program unsupported\n", encoding="utf-8"
        )
        duplicate_one = self.fixture.root / "duplicate-one" / "same.F90"
        duplicate_two = self.fixture.root / "duplicate-two" / "same.F90"
        duplicate_one.parent.mkdir()
        duplicate_two.parent.mkdir()
        duplicate_one.write_text("module same_one\nend module\n", encoding="utf-8")
        duplicate_two.write_text("module same_two\nend module\n", encoding="utf-8")
        invalid_cases.append(
            (
                {
                    "EXEC": "duplicates",
                    "SOURCE_ALL": f"{duplicate_one} {duplicate_two}",
                },
                "duplicate basenames",
            )
        )
        for variables, expected_message in invalid_cases:
            with self.subTest(legacy_validation=expected_message):
                result = self.fixture.make(
                    "build",
                    directory=self.fixture.root / "mymake",
                    variables=variables,
                    expect_success=False,
                )
                self.assert_failed_with(result, expected_message)

        self.fixture.make(
            "build",
            directory=self.fixture.root / "mymake",
            variables={"EXEC": "legacy_z", "SOURCE_ALL": source_all},
        )
        legacy_z_directory = legacy_root / "legacy_z"
        legacy_z_executable = self.fixture.build_root / "EXEC" / "legacy_z"
        corrupt_marker = legacy_z_directory / ".ads-legacy-object-dir"
        corrupt_marker.write_text("corrupt\n", encoding="utf-8")

        def snapshot(directory: Path) -> dict[str, bytes]:
            return {
                str(path.relative_to(directory)): path.read_bytes()
                for path in directory.rglob("*")
                if path.is_file()
            }

        before = snapshot(legacy_root)
        result = self.fixture.make(
            "legacy-clean-all",
            directory=self.fixture.root / "mymake",
            expect_success=False,
        )
        self.assert_failed_with(result, "Refusing unmarked legacy child")
        self.assertEqual(snapshot(legacy_root), before)
        self.assertTrue(legacy_a_executable.is_file())
        self.assertTrue(legacy_z_executable.is_file())

        corrupt_marker.write_text(
            "ADS_MPI_LEGACY_EXEC=legacy_z\n"
            f"ADS_MPI_LEGACY_DIR={legacy_z_directory}\n",
            encoding="utf-8",
        )
        executable_sentinel = self.fixture.build_root / "EXEC" / "foreign.keep"
        executable_sentinel.write_text("foreign\n", encoding="utf-8")
        self.fixture.make(
            "legacy-clean-all", directory=self.fixture.root / "mymake"
        )
        self.assertFalse(legacy_root.exists())
        self.assertFalse(legacy_a_executable.exists())
        self.assertFalse(legacy_z_executable.exists())
        self.assertEqual(executable_sentinel.read_text(encoding="utf-8"), "foreign\n")
        self.assertTrue(
            (self.fixture.build_root / "EXEC" / ".ads-legacy-exec-dir").is_file()
        )
        self.fixture.make(
            "legacy-clean-all", directory=self.fixture.root / "mymake"
        )
        self.assertEqual(executable_sentinel.read_text(encoding="utf-8"), "foreign\n")


def main() -> int:
    fake_tool_result = _dispatch_fake_tool()
    if fake_tool_result is not None:
        return fake_tool_result
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(HierarchicalMakeTests)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(main())
