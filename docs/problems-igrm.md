# iGRM and DPG problem drivers

[Running guide](running.md) · [Core architecture](architecture.md) · [Documentation index](README.md) · [Repository README](../README.md)

All paths and commands are relative to the repository root.

## Pure Diffusion iGRM

Arguments:

```text
<size> <order> <procx> <procy> <procz> <steps> <dt> [scheme]
```

The optional `scheme` argument selects the iGRM time scheme:

```text
dg    Douglas-Gunn, default
pr    stabilized first-order 3D PR selector
be    Backward Euler
```

Example:

```bash
/opt/lib/mpich-5.0.0/bin/mpiexec -n 1 ./mymake/EXEC/pure_diffusion_igrm 3 1 1 1 1 1 0.1 dg
```

Scheme-selection examples:

```bash
/opt/lib/mpich-5.0.0/bin/mpiexec -n 1 ./mymake/EXEC/pure_diffusion_igrm 2 1 1 1 1 1 0.1 dg
/opt/lib/mpich-5.0.0/bin/mpiexec -n 1 ./mymake/EXEC/pure_diffusion_igrm 2 1 1 1 1 1 0.1 pr
/opt/lib/mpich-5.0.0/bin/mpiexec -n 1 ./mymake/EXEC/pure_diffusion_igrm 2 1 1 1 1 1 0.1 be
```

## iGRM L2 Projection

Arguments expected by the parser:

```text
<nelem_x> <nelem_y> <nelem_z> <ptest_x> <ptest_y> <ptest_z> <ptrial_x> <ptrial_y> <ptrial_z> <procx> <procy> <procz>
<nelem_x> <nelem_y> <nelem_z> <ptest_x> <ptest_y> <ptest_z> <ptrial_x> <ptrial_y> <ptrial_z> <procx> <procy> <procz> <scheme>
<nelem_x> <nelem_y> <nelem_z> <ptest_x> <ptest_y> <ptest_z> <ptrial_x> <ptrial_y> <ptrial_z> <procx> <procy> <procz> <tau> <scheme>
```

The three `ptest_*` values configure the enriched iGRM test-space degrees.
The three `ptrial_*` values configure the trial-space degrees.

The optional `scheme` argument selects the iGRM time scheme. Forward Euler is
not accepted here because this driver exercises the `MultiStep` iGRM schemes:

```text
dg    Douglas-Gunn, default
pr    stabilized first-order 3D PR selector
be    Backward Euler
```

Example:

```bash
/opt/lib/mpich-5.0.0/bin/mpiexec -n 1 ./mymake/EXEC/igrm_l2 2 2 2 3 3 3 1 1 1 1 1 1 pr
/opt/lib/mpich-5.0.0/bin/mpiexec -n 1 ./mymake/EXEC/igrm_l2 2 2 2 3 3 3 1 1 1 1 1 1 1.0 be
```

## iGRM Heat

Arguments:

```text
<nelem_x> <nelem_y> <nelem_z> \
<ptest_x> <ptest_y> <ptest_z> \
<ptrial_x> <ptrial_y> <ptrial_z> \
<procx> <procy> <procz> <steps> <dt> [scheme]
```

The test-space degree must be greater than the trial-space degree in every
direction. `steps` is the number of physical heat steps after the initial
mass-only projection. The optional scheme is `dg` (the default), `pr`, or
`be`; all three physical schemes are configured without transport terms.

Example with one initial projection and one physical time step:

```bash
/opt/lib/mpich-5.0.0/bin/mpiexec -n 1 ./mymake/EXEC/igrm_heat \
  2 2 2 3 3 3 2 2 2 \
  1 1 1 1 0.1 dg
```

## iGRM Eriksson (MUMPS)

The executable is named `igrm_eirksson` to match the repository target name.
It is a stationary 3D tensor-product extension of the upstream 2D Eriksson
iGRM problem on the unit cube:

```text
-0.01 Laplace(u) + (1, 1, 1) dot grad(u) = f,
u = 0 on the boundary.
```

The manufactured solution is `u(x,y,z) = g(x)g(y)g(z)`, where
`g(x) = x - (exp(-(1-x)/0.01) - exp(-100))/(1-exp(-100))`. This retains the
Eriksson outflow layer while evaluating its exponential without overflow.
The driver assembles the complete saddle-point system

```text
[ G   -B ] [ r ] = [ -f ]
[ B^T  0 ] [ u ]   [  0 ]
```

and performs one MUMPS factorization and solve. This is a direct iGRM-MUMPS
driver; it has no time-step or iterative defect-correction loop.
The test and trial spaces share one uniform mesh and differ by polynomial
enrichment. Upstream subdivision/adaptation modes are not exposed by this
baseline driver.

The saddle formulation and one-shot direct solve follow
[`examples/erikkson/erikkson_mumps.hpp`](https://github.com/marcinlos/iga-ads/blob/959ac6e03b6b0e7332c1e253c1907bc502269d74/examples/erikkson/erikkson_mumps.hpp)
at upstream revision `959ac6e03b6b0e7332c1e253c1907bc502269d74`; this repository extends
that two-dimensional reference problem tensorially to three dimensions.

Arguments:

```text
<nelem_x> <nelem_y> <nelem_z> \
<ptest_x> <ptest_y> <ptest_z> \
<ptrial_x> <ptrial_y> <ptrial_z> \
<procx> <procy> <procz>
```

Trial-space degrees must be positive, and each test-space degree must be
strictly greater than the corresponding trial-space degree.

The reference implementation assembles and solves the complete system on MPI
rank zero with MUMPS on `MPI_COMM_SELF`, then broadcasts the solution to the
other ranks. It is intended as a correctness baseline and is not scalable to
large distributed 3D systems. A scalable version requires distributed matrix
assembly and a collective MUMPS solve.

Example:

```bash
/opt/lib/mpich-5.0.0/bin/mpiexec -n 1 ./mymake/EXEC/igrm_eirksson \
  4 4 4 3 3 3 2 2 2 1 1 1
```

## 3D DG-iGRM Stokes

`igrm_stokes` implements the manufactured, stationary three-dimensional
Stokes problem from the upstream `DGiGRM_stokes_3D` example:

```text
-Laplace(v) + grad(p) = f,
div(v) = 0
```

The manufactured velocity boundary values are imposed weakly with Nitsche
terms. The residual/test fields are discontinuous between elements, while the
trial velocity and pressure use conforming tensor-product B-spline spaces. The
problem-local assembler includes the volume velocity/pressure coupling and the
DG facet jump, average, and penalty terms. It forms the complete mixed iGRM
saddle system, augments it with a Lagrange multiplier enforcing zero mean
trial pressure, and solves it once with MUMPS.

The formulation follows
[`DGiGRM_stokes_3D`](https://github.com/marcinlos/iga-ads/blob/959ac6e03b6b0e7332c1e253c1907bc502269d74/examples/dg/laplace.cpp#L1552)
at upstream revision `959ac6e03b6b0e7332c1e253c1907bc502269d74`.

Arguments:

```text
<nelem_x> <nelem_y> <nelem_z> \
<ptest_x> <ptest_y> <ptest_z> \
<ptrial_x> <ptrial_y> <ptrial_z> \
<procx> <procy> <procz>
```

All polynomial degrees must be positive. Each test-space degree must be
greater than or equal to its trial-space counterpart. The test space is
discontinuous and the trial space uses the upstream `C1` continuity (`C0` for
linear splines, where `C1` is impossible). The default of four elements and
equal degree two in every direction exactly selects the upstream spaces.

The root rank assembles and solves this correctness baseline, then broadcasts
the four trial fields. `result.vti` contains a three-component `Velocity`
array and a scalar `Pressure` array. The driver also reports algebraic RMS and
relative residuals, velocity and pressure L2 errors, and the L2 divergence.

```bash
/opt/lib/mpich-5.0.0/bin/mpiexec -n 1 ./mymake/EXEC/igrm_stokes \
  4 4 4 2 2 2 2 2 2 1 1 1
```

## 3D DPG/iGRM Pollution

`igrm_pollution` implements the transient three-dimensional
advection-diffusion source problem from the upstream `pollution_dpg_3d`
example on the cube `[0, 5000]^3`:

```text
du/dt - div(D grad(u)) + wind(t) dot grad(u) = emission,
u(0) = 0,
D = (50, 50, 0.5).
```

The compact source is centered at `(3000, 2000, 2000)` with radius `25`.
For `r2 = min(sum(((x - center) / 25)^2), 1)`, its value is
`(r2 - 1)^2 (r2 + 1)^2`. The time step is the upstream value `1.8`; each of
the three directional phases uses the literal reference weight `dt/2`.
The first physical step uses the constructor wind `(0,5,0)`. After completing
one-based step `k`, the driver evaluates the wind law at `t=(k-1)*dt`, so the
value produced at `t=0` is used by the second step. This one-step schedule is
intentional because it is the behavior of the pinned reference, even though it
is unusual.

The driver clock and the literal phase weights are not normalized to the same
physical increment. The reported clock advances by `dt` per complete update,
but three directional phases each use `h=dt/2`. For the diagnostic equation
`u_t=1`, zero initial state, zero diffusion and zero wind, two updates with
`dt=0.3` report `t=0.6`, while the three-phase prototype produces `u=0.9`
(the final-step x/y/z L2 norms are `0.6`, `0.75`, and `0.9`). The corresponding
PDE solution at physical time `0.6` is `0.6`. The automated check therefore
confirms literal reproduction of the reference phase weights, not a physically
normalized time discretization. The weights, source, and reported clock remain
unchanged here; deciding whether to revise the scheme is a separate task.

The trial and enriched test spaces have independently selectable degrees and
continuities (`-1 <= C <= p-1`).  `C=-1` reproduces the reference's fully
broken knot construction; it should not be interpreted as a complete DG
method because the reference has no facet flux or trace unknowns. `adapt=1`
enables the upstream nonuniform knot map in the x direction; `adapt=0` uses a
uniform mesh.  The mixed assembler uses `max(p_trial,p_test)+1` Gauss points
in every axis, as does the reference.

As in the upstream prototype, diffusion uses the natural zero-flux boundary
condition. Advection remains in the strong volume form and has no separately
imposed inflow value. These conditions are part of the comparison model.

The formulation follows
[`pollution_dpg_3d.hpp`](https://github.com/marcinlos/iga-ads/blob/d31d5ddd71cf9d23865362ed2420c004a4078798/examples/pollution/pollution_dpg_3d.hpp)
and
[`dpg3d.cpp`](https://github.com/marcinlos/iga-ads/blob/d31d5ddd71cf9d23865362ed2420c004a4078798/examples/pollution/dpg3d.cpp)
at upstream revision `d31d5ddd71cf9d23865362ed2420c004a4078798`.
Copy-and-paste index/buffer defects, overlapping in-place transposes, and the
invalid rectangular-band transpose stride are corrected according to the
operator dimensions rather than reproduced.

Arguments:

```text
<N> <adapt:0|1> <p_trial> <C_trial> <p_test> <C_test> \
<steps> <procx> <procy> <procz>
```

`N` is the number of elements in every direction. `steps` is the number of
physical updates and must be at least one for an actual simulation. The
process-grid product must equal the number of MPI ranks.

The initial field is written to `out_0.vti`, followed by `out_1.vti` through
`out_<steps>.vti`. The default output resolution is 100 intervals per
direction, matching upstream. Set `ADS_POLLUTION_OUTPUT_RESOLUTION` to a
positive integer for smaller diagnostic files; automated tests use `4`.

The three normal-equation phases run through the common distributed
gather/solve/scatter path and its OpenMP-parallel assembly and reconstruction.
The complete coefficient tensor is gathered and replicated only for the
public result object and VTI output. The active direction uses the reference
test Gram `M_VV+S_VV`; passive directions use trial mass. The reported
`maximum coefficient abs` diagnostic is the largest trial coefficient
magnitude, not a separately sampled field maximum. `directional L2` reports
one scalar norm of the states after x, y, and z respectively; these three
numbers are not snapshots of the complete intermediate tensors. The reported
maximum scaled solve residual is the world maximum of MUMPS `RINFOG(6)` over
all right-hand sides, solving faces, directions, and completed steps. It checks
the direct saddle solves and must not be confused with the DPG
error-representative norm induced by `M_VV+S_VV`.

The compact radius-25 source can be missed completely by coarse tensor Gauss
rules. In particular, the example command below (`N=4,p_test=2`) intentionally
produces a zero discrete forcing. Use a verified source-resolving configuration
when testing nonzero physics; zero output from the coarse smoke case is not a
nonzero-solution validation.

The exact integral of the default emission over `[0,5000]^3` is
`2,000,000*pi/231 = 27199.936394716824`. By contrast, the retained reference
tensor rule for `N=7`, linear trial functions, and two Gauss points per axis
samples only one point inside the radius-25 source and gives approximately
`37009365.67287707`, about `1360.64162562` times the exact integral. The
production `source integral` field is this distributed tensor-Gauss sum (with
last-digit variation from floating-point knot construction), not the analytic
integral. The N=7 test confirms nonzero source sampling and execution of the
distributed algorithm; it does not establish emission-integration accuracy or
physical accuracy of the computed solution. The reference quadrature is kept
unchanged for compatibility.

```bash
ADS_POLLUTION_OUTPUT_RESOLUTION=4 \
  /opt/lib/mpich-5.0.0/bin/mpiexec -n 1 \
  ./mymake/EXEC/igrm_pollution 4 0 1 0 2 1 1 1 1 1
```
