#!/usr/bin/env bash

set -u

MPIEXEC=${MPIEXEC:-/opt/lib/mpich-5.0.0/bin/mpiexec}
MPIEXEC_FLAGS=${MPIEXEC_FLAGS:-}
MPI_NP_FLAG=${MPI_NP_FLAG:--n}
PYTHON=${PYTHON:-python3}
PROBE=${PROBE:-./solution_output_mpi_probe}
VERIFIER=${VERIFIER:-./verify_solution_output_vti.py}
SOLUTION_OUTPUT_CASES=${SOLUTION_OUTPUT_CASES:-'1x1x1:1 1x1x1:4 2x1x1:1 1x2x2:1 2x1x1:2'}
SOLUTION_OUTPUT_DEGREES=${SOLUTION_OUTPUT_DEGREES:-'1 4'}
SOLUTION_OUTPUT_DEGREE_CASES=${SOLUTION_OUTPUT_DEGREE_CASES:-'1x1x1:1 2x1x1:2'}
SOLUTION_OUTPUT_FAILURE_GRID=${SOLUTION_OUTPUT_FAILURE_GRID:-2x1x1}
SOLUTION_OUTPUT_FAILURE_OMP_THREADS=${SOLUTION_OUTPUT_FAILURE_OMP_THREADS:-2}
SOLUTION_OUTPUT_TIMEOUT=${SOLUTION_OUTPUT_TIMEOUT:-60s}
SOLUTION_OUTPUT_ARTIFACT_ROOT=${SOLUTION_OUTPUT_ARTIFACT_ROOT:-}
REQUIRE_VTK_READER=${REQUIRE_VTK_READER:-0}
VTK_PYTHON=${VTK_PYTHON:-}
VTK_VERIFIER=${VTK_VERIFIER:-}
OMP_PROC_BIND=${OMP_PROC_BIND:-close}
OMP_PLACES=${OMP_PLACES:-cores}

read -r -a mpi_command <<<"$MPIEXEC"
read -r -a mpi_flags <<<"$MPIEXEC_FLAGS"
probe_path=$(realpath -- "$PROBE")
verifier_path=$(realpath -- "$VERIFIER")
vtk_reader_enabled=0
if [[ $REQUIRE_VTK_READER == 1 ]]; then
    if [[ -z $VTK_PYTHON ]]; then
        printf '%s\n' \
            'NOT RUN: set VTK_PYTHON to a Python interpreter with vtkmodules' >&2
        exit 2
    fi
    if ! command -v -- "$VTK_PYTHON" >/dev/null 2>&1; then
        printf 'NOT RUN: VTK_PYTHON is not executable: %s\n' "$VTK_PYTHON" >&2
        exit 2
    fi
    if ! "$VTK_PYTHON" -c \
        'from vtkmodules.vtkCommonCore import vtkVersion' >/dev/null 2>&1; then
        printf 'NOT RUN: %s cannot import vtkmodules\n' "$VTK_PYTHON" >&2
        exit 2
    fi
    if [[ -z $VTK_VERIFIER || ! -f $VTK_VERIFIER ]]; then
        printf 'NOT RUN: actual-VTK verifier not found: %s\n' "$VTK_VERIFIER" >&2
        exit 2
    fi
    vtk_verifier_path=$(realpath -- "$VTK_VERIFIER")
    vtk_reader_enabled=1
elif [[ $REQUIRE_VTK_READER != 0 ]]; then
    printf 'FAIL invalid REQUIRE_VTK_READER=%q; expected 0 or 1\n' \
        "$REQUIRE_VTK_READER" >&2
    exit 1
fi
if [[ -n $SOLUTION_OUTPUT_ARTIFACT_ROOT ]]; then
    mkdir -p -- "$SOLUTION_OUTPUT_ARTIFACT_ROOT"
    artifact_root=$(realpath -- "$SOLUTION_OUTPUT_ARTIFACT_ROOT")
    work_dir=$(mktemp -d "$artifact_root/printsolution-degrees.XXXXXX")
    preserve_artifacts=1
else
    work_dir=$(mktemp -d "${TMPDIR:-/tmp}/mpi-ads-solution-output.XXXXXX")
    preserve_artifacts=0
fi
checks=0
failures=0

ASAN_OPTIONS="${ASAN_OPTIONS:+${ASAN_OPTIONS}:}detect_leaks=0"
export ASAN_OPTIONS

cleanup() {
    if [[ $preserve_artifacts -eq 1 ]]; then
        printf 'ARTIFACT_ROOT=%s\n' "$work_dir"
        return
    fi
    chmod -R u+w -- "$work_dir" 2>/dev/null || :
    case "$work_dir" in
        "${TMPDIR:-/tmp}"/mpi-ads-solution-output.*)
            rm -rf -- "$work_dir"
            ;;
    esac
}
trap cleanup EXIT

parse_grid() {
    local grid=$1
    local extra

    IFS=x read -r grid_x grid_y grid_z extra <<<"$grid"
    if [[ -n ${extra:-} || ! ${grid_x:-} =~ ^[1-9][0-9]*$ || \
          ! ${grid_y:-} =~ ^[1-9][0-9]*$ || ! ${grid_z:-} =~ ^[1-9][0-9]*$ ]]; then
        printf 'FAIL invalid process grid %q; expected AxBxC\n' "$grid" >&2
        return 1
    fi
    grid_ranks=$((grid_x * grid_y * grid_z))
}

run_success_case() {
    local grid=$1
    local threads=$2
    local degree=$3
    local case_dir="$work_dir/success-p${degree}-${grid}-omp${threads}"
    local log_file="$case_dir/probe.log"
    local status

    if ! parse_grid "$grid"; then
        failures=$((failures + 1))
        return
    fi
    if [[ ! $threads =~ ^[1-9][0-9]*$ ]]; then
        printf 'FAIL invalid OpenMP thread count %q\n' "$threads" >&2
        failures=$((failures + 1))
        return
    fi

    mkdir -p -- "$case_dir"
    (
        cd "$case_dir" || exit 1
        OMP_DYNAMIC=FALSE OMP_NUM_THREADS="$threads" \
            OMP_PROC_BIND="$OMP_PROC_BIND" OMP_PLACES="$OMP_PLACES" \
            timeout "$SOLUTION_OUTPUT_TIMEOUT" \
            "${mpi_command[@]}" "${mpi_flags[@]}" "$MPI_NP_FLAG" "$grid_ranks" \
            "$probe_path" "$grid_x" "$grid_y" "$grid_z" success "$degree"
    ) >"$log_file" 2>&1
    status=$?
    checks=$((checks + 1))
    if [[ $status -ne 0 ]]; then
        printf 'FAIL PrintSolution success p=%s grid=%s OMP=%s (status %d)\n' \
            "$degree" "$grid" "$threads" "$status"
        sed 's/^/  /' "$log_file"
        failures=$((failures + 1))
        return
    fi

    if ! PYTHONDONTWRITEBYTECODE=1 "$PYTHON" -B "$verifier_path" "$case_dir" \
        >>"$log_file" 2>&1; then
        printf 'FAIL VTI verification p=%s grid=%s OMP=%s\n' \
            "$degree" "$grid" "$threads"
        sed 's/^/  /' "$log_file"
        failures=$((failures + 1))
        return
    fi

    if [[ $vtk_reader_enabled -eq 1 ]] && \
        ! PYTHONDONTWRITEBYTECODE=1 "$VTK_PYTHON" -B \
            "$vtk_verifier_path" common "$case_dir" >>"$log_file" 2>&1; then
        printf 'FAIL actual-VTK verification p=%s grid=%s OMP=%s\n' \
            "$degree" "$grid" "$threads"
        sed 's/^/  /' "$log_file"
        failures=$((failures + 1))
        return
    fi

    sed -n 's/^PASS /  PASS /p' "$log_file"
    printf 'PASS real PrintSolution p=%s grid=%s ranks=%d OMP=%s\n' \
        "$degree" "$grid" "$grid_ranks" "$threads"
    if [[ $vtk_reader_enabled -eq 1 ]]; then
        printf 'PASS actual-VTK PrintSolution p=%s grid=%s OMP=%s\n' \
            "$degree" "$grid" "$threads"
    fi
}

compare_degree_cases() {
    local degree=$1
    shift
    local first_dir=$1
    local second_dir=$2
    local log_file="$work_dir/compare-p${degree}.log"

    checks=$((checks + 1))
    if ! PYTHONDONTWRITEBYTECODE=1 "$PYTHON" -B "$verifier_path" \
        "$first_dir" "$second_dir" >"$log_file" 2>&1; then
        printf 'FAIL process-configuration comparison p=%s\n' "$degree"
        sed 's/^/  /' "$log_file"
        failures=$((failures + 1))
        return
    fi
    sed -n 's/^PASS process-configuration/  PASS process-configuration/p' \
        "$log_file"
    printf 'PASS PrintSolution p=%s MPI/OMP comparison\n' "$degree"
}

choose_unwritable_directory() {
    local candidate="$work_dir/unwritable"
    local marker=.ads-write-check-$$

    mkdir -- "$candidate"
    chmod 500 -- "$candidate"
    if (cd "$candidate" && : >"$marker") 2>/dev/null; then
        chmod 700 -- "$candidate"
        rm -f -- "$candidate/$marker"
        candidate=/proc
    fi
    if (cd "$candidate" && : >"$marker") 2>/dev/null; then
        rm -f -- "$candidate/$marker" 2>/dev/null || :
        printf 'FAIL could not obtain a directory that rejects file creation\n' >&2
        return 1
    fi
    failure_directory=$candidate
}

run_failure_case() {
    local grid=$SOLUTION_OUTPUT_FAILURE_GRID
    local threads=$SOLUTION_OUTPUT_FAILURE_OMP_THREADS
    local log_file="$work_dir/write-failure.log"
    local status

    if ! parse_grid "$grid"; then
        failures=$((failures + 1))
        return
    fi
    if [[ ! $threads =~ ^[1-9][0-9]*$ ]]; then
        printf 'FAIL invalid failure-mode OpenMP thread count %q\n' "$threads" >&2
        failures=$((failures + 1))
        return
    fi
    if ! choose_unwritable_directory; then
        failures=$((failures + 1))
        return
    fi

    (
        cd "$failure_directory" || exit 1
        OMP_DYNAMIC=FALSE OMP_NUM_THREADS="$threads" \
            OMP_PROC_BIND="$OMP_PROC_BIND" OMP_PLACES="$OMP_PLACES" \
            timeout "$SOLUTION_OUTPUT_TIMEOUT" \
            "${mpi_command[@]}" "${mpi_flags[@]}" "$MPI_NP_FLAG" "$grid_ranks" \
            "$probe_path" "$grid_x" "$grid_y" "$grid_z" write-failure
    ) >"$log_file" 2>&1
    status=$?
    checks=$((checks + 1))
    if [[ $status -eq 0 ]]; then
        printf 'PASS write failure propagated on grid=%s ranks=%d OMP=%s\n' \
            "$grid" "$grid_ranks" "$threads"
        return
    fi

    printf 'FAIL write-failure propagation grid=%s OMP=%s (status %d)\n' \
        "$grid" "$threads" "$status"
    sed 's/^/  /' "$log_file"
    failures=$((failures + 1))
}

for test_case in $SOLUTION_OUTPUT_CASES; do
    IFS=: read -r grid threads extra <<<"$test_case"
    if [[ -n ${extra:-} || -z ${grid:-} || -z ${threads:-} ]]; then
        printf 'FAIL invalid test case %q; expected AxBxC:OMP_THREADS\n' \
            "$test_case" >&2
        failures=$((failures + 1))
        continue
    fi
    run_success_case "$grid" "$threads" 2
done

for degree in $SOLUTION_OUTPUT_DEGREES; do
    if [[ $degree != 1 && $degree != 4 ]]; then
        printf 'FAIL invalid additional degree %q; expected 1 or 4\n' \
            "$degree" >&2
        failures=$((failures + 1))
        continue
    fi
    degree_case_dirs=()
    for test_case in $SOLUTION_OUTPUT_DEGREE_CASES; do
        IFS=: read -r grid threads extra <<<"$test_case"
        if [[ -n ${extra:-} || -z ${grid:-} || -z ${threads:-} ]]; then
            printf 'FAIL invalid degree test case %q; expected AxBxC:OMP_THREADS\n' \
                "$test_case" >&2
            failures=$((failures + 1))
            continue
        fi
        run_success_case "$grid" "$threads" "$degree"
        degree_case_dirs+=("$work_dir/success-p${degree}-${grid}-omp${threads}")
    done
    if [[ ${#degree_case_dirs[@]} -ne 2 ]]; then
        printf 'FAIL degree p=%s requires exactly two comparison cases\n' \
            "$degree" >&2
        failures=$((failures + 1))
    else
        compare_degree_cases "$degree" "${degree_case_dirs[@]}"
    fi
done
run_failure_case

if [[ $failures -ne 0 ]]; then
    printf 'FAILED (%d failure(s) in %d real solution-output cases)\n' \
        "$failures" "$checks"
    exit 1
fi

printf 'OK (%d real solution-output MPI/OpenMP cases)\n' "$checks"
