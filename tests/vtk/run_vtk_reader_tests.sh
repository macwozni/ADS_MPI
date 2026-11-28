#!/usr/bin/env bash
set -euo pipefail

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
repo_root=$(cd -- "$script_dir/../.." && pwd -P)
vtk_python=${VTK_PYTHON:-}
compiler=${FC:-gfortran}

if [[ -z "$vtk_python" ]]; then
    echo "NOT RUN: set VTK_PYTHON to a Python interpreter with vtkmodules" >&2
    exit 2
fi
if ! command -v -- "$vtk_python" >/dev/null 2>&1; then
    echo "NOT RUN: VTK_PYTHON is not executable: $vtk_python" >&2
    exit 2
fi
if ! "$vtk_python" -c 'from vtkmodules.vtkCommonCore import vtkVersion' >/dev/null 2>&1; then
    echo "NOT RUN: $vtk_python cannot import vtkmodules" >&2
    exit 2
fi

work_dir=$(mktemp -d "${TMPDIR:-/tmp}/ads-vtk-reader.XXXXXX")
cleanup() {
    rm -rf -- "$work_dir"
}
trap cleanup EXIT
mkdir -p "$work_dir/modules" "$work_dir/output"

flags=(
    -std=f2003
    -fimplicit-none
    -pedantic
    -O0
    -g
    -fcheck=all
    -fbounds-check
    -finit-real=snan
    -cpp
    -J"$work_dir/modules"
    -I"$work_dir/modules"
    -I"$repo_root/src"
)

"$compiler" "${flags[@]}" -c "$script_dir/plot_stub.F90" -o "$work_dir/plot_stub.o"
"$compiler" "${flags[@]}" -c "$repo_root/src/vtk.F90" -o "$work_dir/vtk.o"
"$compiler" "${flags[@]}" -c "$script_dir/vtk_reader_probe.F90" -o "$work_dir/vtk_reader_probe.o"
"$compiler" "${flags[@]}" \
    "$work_dir/plot_stub.o" "$work_dir/vtk.o" "$work_dir/vtk_reader_probe.o" \
    -o "$work_dir/vtk_reader_probe"

(
    cd -- "$work_dir/output"
    "$work_dir/vtk_reader_probe"
)

verifier_args=("$script_dir/verify_vtk_outputs.py" "$work_dir/output")
if [[ -n "${VTK_RESULTS_JSON:-}" ]]; then
    verifier_args+=(--json "$VTK_RESULTS_JSON")
fi
"$vtk_python" "${verifier_args[@]}"
