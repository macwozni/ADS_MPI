# VTK export tests

The default lightweight suite parses the generated XML and does not require
VTK:

```sh
make run
```

The optional reader suite builds a fresh probe in a temporary directory,
generates new VTI/VTS files, and reads them through the selected VTK Python
installation:

```sh
make run-vtk-reader VTK_PYTHON=/path/to/python-with-vtk
```

It checks every coordinate and `Result` value, x-fastest point numbering, and
the metadata of regular image and structured grids.  Its singleton-x,
singleton-y, singleton-z, and all-singleton image cases additionally check
`TransformPhysicalPointToContinuousIndex` and `FindPoint` for every point.
Singleton axes must have conventional positive spacing `1.0`; their coordinate
is preserved by `Origin` and extent `0 0`.

`VTK_RESULTS_JSON=/path/result.json` can be supplied to retain a machine-readable
result.  If `VTK_PYTHON` is absent or cannot import `vtkmodules`, the target
exits with status 2 and prints `NOT RUN`; it never reports that situation as a
pass.  The ordinary `run` target remains independent of VTK.

Controlled analytic outputs can also be checked through the real reader.  The
Stokes and Pollution targets regenerate their outputs before validation:

```sh
make -C tests/igrm_stokes_solver run-analytic-vtk \
  VTK_PYTHON=/path/to/python-with-vtk
make -C tests/igrm_pollution_solver run-analytic-vtk \
  VTK_PYTHON=/path/to/python-with-vtk
```

The production `PrintSolution` target builds into a caller-selected fresh
location, runs the existing p=2 MPI/OpenMP matrix plus the p=1 and p=4 cases,
and applies both the lightweight and real-VTK validators:

```sh
build_root=$(mktemp -d)
make -C tests/solution_output run-real-integration-vtk \
  CONFIG="$PWD/m_options" \
  BUILD_ROOT="$build_root/core" \
  REAL_OBJ_DIR="$build_root/solution-obj" \
  REAL_PROBE="$build_root/solution-output-probe" \
  VTK_PYTHON=/path/to/python-with-vtk
```

For a freshly generated `PrintSolution` output directory (degree 1, 2, or 4),
run the shared verifier directly:

```sh
/path/to/python-with-vtk -B tests/vtk/verify_analytic_vtk.py \
  common /path/to/output-directory
```

The other explicit verifier modes are `stokes FILE` and `pollution PREFIX`.
They check every point coordinate and every controlled value.  A Python without
`vtkmodules` exits with status 2 and an explicit `NOT RUN` diagnostic.
