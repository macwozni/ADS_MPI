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
It advances the transient advection-diffusion model on the unit cube:

```text
u_t - 0.01 Laplace(u) + (1, 0, 0) dot grad(u) = f,
u = 0 on the boundary.
```

The manufactured field and source are

```text
S = sin(pi*x) sin(pi*y) sin(pi*z)
u = sin(pi*t) S
f = pi*cos(pi*t) S + 0.03*pi^2*sin(pi*t) S
    + pi*sin(pi*t)*cos(pi*x)*sin(pi*y)*sin(pi*z).
```

The initial field is therefore zero. The problem layer calls the existing
`Initialize_igrm` and `MultiStep` path; directional assembly and solves continue
to use the engine's MPI decomposition, OpenMP RHS work, and MUMPS integration.
After writing state zero, the driver executes exactly `steps` complete `x-y-z`
updates and reports state `n` at physical time `n*dt`.

The selectors expose the actual Fortran configurations: `dg` is the 3D
Douglas-Gunn half-step factorization, `pr` is the engine's Douglas correction
with `theta=2/3`, and `be` is the approximate-factorization backward-Euler
correction. These selectors are not automatically algebraically identical to
the same names in the C++ implementation. The available transient C++
reference is two-dimensional; this 3D manufactured model is a documented
extension. No comparison with an executed C++ run has been performed.

Arguments:

```text
<nelem_x> <nelem_y> <nelem_z> \
<ptest_x> <ptest_y> <ptest_z> \
<ctest_x> <ctest_y> <ctest_z> \
<ptrial_x> <ptrial_y> <ptrial_z> \
<ctrial_x> <ctrial_y> <ctrial_z> \
<procx> <procy> <procz> <steps> <dt> <dg|pr|be>
```

Both test and trial degrees must be between 1 and 9. In every direction,
continuity must satisfy `0 <= C <= p-1`; discontinuous `C=-1` spaces are not a
supported configuration of this model because its diffusion form has no jump
or numerical-flux terms. The resulting test-space dimension must be greater
than the trial-space dimension in every direction. This is a dimension check,
not an arbitrary requirement that `p_test > p_trial`, so valid combinations of
degrees and continuities remain available. The MPI rank count must equal
`procx*procy*procz`. `steps=0` is allowed.

Strict example (the numerical diagnostics are produced, cleanup completes, and
the known boundary-contract blocker makes the process return status 2):

```bash
/opt/lib/mpich-5.0.0/bin/mpiexec -n 1 ./mymake/EXEC/igrm_eirksson \
  4 3 2  3 3 3  1 1 1  2 2 2  1 1 1  1 1 1  2 0.025 dg
```

The public directional engine has no problem-level API for imposing the six
homogeneous Dirichlet traces, and the computed boundary coefficients are known
to violate the strict condition. Every completed run therefore prints
`ERIKSSON_CONTRACT_STATUS BLOCKED_DIRICHLET_API`. By default it returns 2 after
successful cleanup. Setting `ADS_ERIKSSON_ALLOW_BLOCKED_DIRICHLET=1` explicitly
acknowledges the limitation for a diagnostic run and changes only that final
status code to 0; it does not alter the model, matrices, right-hand side,
solution, or contract marker. The additional
`ERIKSSON_BLOCKED_DIRICHLET_ACKNOWLEDGED 0|1` line records the selected mode.
Invalid CLI input, an inconsistent MPI grid, solver/output failures, and cleanup
failures retain their own nonzero error statuses and are never converted to a
diagnostic success.

## Transient 3D projection-iGRM Stokes

`igrm_stokes` solves

```text
u_t - nu Laplacian(u) + grad(p) = f,
div(u) = 0,  nu = 1,
```

for three velocity components and mean-zero pressure. Its reference is the
active `stokes_projection` path (`prob_manufactured_poly`, `Re=1`,
`navier_stokes=false`) from `iga-ads` revision
`d31d5ddd71cf9d23865362ed2420c004a4078798`. That 2D C++ source was analysed
statically and was not executed. This implementation is not the global DG
`stokes_dg_split` formulation.

For `alpha=dt*nu/2`, `P_i=I+alpha*A_i`, and `Q_i=I-alpha*A_i`, the documented
3D extension is

```text
P_z P_y P_x u^(n+1) = Q_z Q_y Q_x u^n + dt (f-grad(p*))^(n+1/2).
```

The code solves for the increment with three directional iGRM stages. Its
first RHS includes `dt[f-grad(p*)-nu*(A_x+A_y+A_z)u^n]` and the exact product
correction `-dt^3*nu^3/4*A_x*A_y*A_z*u^n`; the following two stages transfer
that result by mass. Each velocity stage uses `P_i` for both its trial
operator and test Gram. Strong homogeneous coefficients impose the exact
velocity trace.

Pressure initialization projects `p(0)` and
`phi(0)=p(dt/2)-p(0)`. Every step forms `p*=p+phi`, then computes

```text
(I+A_z)(I+A_y)(I+A_x) phi = -div(u^(n+1))/dt
```

with a mass-only test Gram and no pressure boundary constraint. The active
reference has `chi=0`, so the mass corrector is `p<-p+phi`, followed by
zero-mean normalization. Velocity is reported at `t_n+dt`; pressure and the
midpoint source are at `t_n+dt/2`.

Arguments:

```text
<nelem_x> <nelem_y> <nelem_z> \
<ptest_x> <ptest_y> <ptest_z> \
<ptrial_x> <ptrial_y> <ptrial_z> \
<steps> <dt> projection <procx> <procy> <procz>
```

The verified space contract is `p_trial>=4`, `p_test>p_trial`, and
`c_trial=c_test=p_trial-1` in each direction, with degrees at most 9. On the
same mesh this degree elevation nests the trial space in the test space. For a
passive direction, `C=M_test*E` implies
`C^T*M_test^(-1)*C=M_trial`; therefore the existing directionally enriched
solve is the exact tensor reduction of the full passive test factor.

MPI distributes data, assembly, and directional redistribution. Each
directional communicator gathers its one-dimensional systems to its own
coordinate-zero rank; the existing `SolveOneDirection` invokes the MUMPS
wrapper with `MPI_COMM_SELF`, then scatters the results. This is not a global
Stokes solve on world rank 0. OpenMP remains active for local assembly.
`MPI_COMM_SELF` identifies the local wrapper execution, not the linked library
variant. Sequential MUMPS remains the required library target; effective-link
verification or correction is deferred and no link setting is changed here.

```bash
/opt/lib/mpich-5.0.0/bin/mpiexec -n 2 ./mymake/EXEC/igrm_stokes \
  3 2 2 5 5 5 4 4 4 2 0.025 projection 2 1 1
```

Set `ADS_STOKES_WRITE_VTK=1` to write the existing three-component `Velocity`
and scalar `Pressure` VTI output. The full stage table, manufactured field,
diagnostics, independent oracle, and exact scope are documented in
[`problems/igrm_stokes/README.md`](../problems/igrm_stokes/README.md).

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
