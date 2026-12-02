# Transient 3D iGRM Stokes projection

Status: **implemented and functionally verified**.

The public `igrm_stokes` driver solves, on the unit cube,

```text
u_t - nu Laplacian(u) + grad(p) = f,
div(u) = 0,
nu = 1,
```

with three velocity components and one pressure. The implementation is a
problem-layer composition of the existing scalar ADS data structures,
directional assemblers, MPI redistribution, OpenMP assembly, and local MUMPS
wrapper calls. It does not add a global four-field solver and does not change
`src/` or the link configuration.

## Reference and manufactured problem

The active reference is the two-dimensional `stokes_projection` example in
`iga-ads` commit `d31d5ddd71cf9d23865362ed2420c004a4078798`, specifically
`main_projection.cpp`, `stokes_projection.hpp`, and `space_set.hpp`, with
`prob_manufactured_poly`, `Re=1`, and `navier_stokes=false`. The reference was
analysed statically; its C++ program was not built or run. This method is not
claimed to be equivalent to the separate global `stokes_dg_split` method.

The three-dimensional manufactured velocity retained by this driver is

```text
a(s) = s^2 (1-s)^2,
Phi(x,y,z) = a(x) a(y) a(z),
u(x,y,z,t) = exp(-t) curl(Phi (1,2,3)).
```

It is divergence-free and every velocity component vanishes on all six cube
faces. The pressure is the mean-zero version of the reference polynomial,

```text
p(x,y,z,t) = exp(-t) [x(1-x) - 1/6].
```

Only its spatial constant differs from the point-normalized form, so the
pressure gradient and momentum forcing are unchanged. The force is evaluated
as `f=u_t-nu*Laplacian(u)+grad(p)`.

## Projection algorithm and 3D extension

Let `A_x`, `A_y`, and `A_z` be the one-dimensional positive diffusion
operators after division by the corresponding mass matrices. For
`alpha=dt*nu/2`, define

```text
P_i = I + alpha A_i,
Q_i = I - alpha A_i.
```

The active 2D reference factors the Crank--Nicolson velocity operator into its
coordinate directions and uses the midpoint force and predicted pressure. The
3D extension used here is the symmetric tensor-product identity

```text
P_z P_y P_x u^(n+1) = Q_z Q_y Q_x u^n + dt g^(n+1/2),
g = f - grad(p*).
```

It is implemented for the increment `delta=u^(n+1)-u^n`. Expanding the two
products gives the exact factored right-hand side

```text
P_x P_y P_z delta =
  dt [g - nu (A_x+A_y+A_z)u^n]
  - dt^3 nu^3/4 A_x A_y A_z u^n.
```

Thus a full step has one midpoint source contribution, not three `dt/2`
contributions. The last term is assembled as the weak mixed-derivative form
`-(dt^3 nu^3/4) (d_xyz u^n, d_xyz v)`.

The stages are:

| Stage | Trial operator `B` | Test Gram `R` | Right-hand side / result |
|---|---|---|---|
| velocity x | `P_x` | `P_x` | full increment RHS above; produces `delta_x` |
| velocity y | `P_y` | `P_y` | mass transfer of `delta_x`; produces `delta_y` |
| velocity z | `P_z` | `P_z` | mass transfer of `delta_y`; `u^(n+1)=u^n+delta_z` |
| correction x | `I+A_x` | `I` | `-div(u^(n+1))/dt`; produces `phi_x` |
| correction y | `I+A_y` | `I` | mass transfer of `phi_x`; produces `phi_y` |
| correction z | `I+A_z` | `I` | mass transfer of `phi_y`; produces `phi` |
| pressure update | mass projection | mass | `p <- p+phi`, then mean normalization |

Velocity stages impose homogeneous Dirichlet coefficients. Pressure-correction
stages impose no boundary condition, matching the reference's
`is_pressure_fixed=false`. The velocity Gram is the active stage operator;
the pressure-correction Gram is mass only.

Initialization projects `u(0)` and `p(0)` and sets
`phi(0)=p(dt/2)-p(0)`. Before every velocity update, `p*=p+phi`. The midpoint
force and `p*` use time `t_n+dt/2`; the computed velocity is at `t_n+dt`.
The correction is formed from the computed velocity divergence, and the
updated pressure is at `t_n+dt/2`. The active reference has `chi=0`, so the
pressure corrector contains no divergence-average term.

## Tensor factorization and spaces

Every operator above is a tensor product of commuting one-dimensional mass
and stiffness factors. A directional iGRM stage enriches only its active axis.
This is equivalent to eliminating the full tensor test residual in a passive
axis when the trial space is nested in the test space. If `E` is the inclusion
and `C` is the passive mixed mass matrix, then

```text
C = M_test E,
C^T M_test^(-1) C = E^T M_test E = M_trial.
```

The CLI enforces this construction on the same mesh:

- `p_trial >= 4`, so the verified polynomial velocity is represented;
- `p_test > p_trial`, providing strict test enrichment;
- `c_trial = c_test = p_trial-1`.

Degree elevation then increases each internal-knot multiplicity by exactly the
degree increment and preserves `V_trial` as a subspace of `V_test`. Degrees
above 9 are rejected by the existing engine limit.

## MPI, OpenMP, and the MUMPS execution/library distinction

The problem owns six scalar `ADS_compute_data` states: three velocity
components, pressure, correction, and predictor. MPI distributes their data
and assembly work. For each one-dimensional factor, existing gather and
reordering routines collect a directional system on coordinate zero of that
directional communicator; `SolveOneDirection` calls the existing MUMPS wrapper
with `MPI_COMM_SELF`; existing scatter and redistribution routines return the
result. This is repeated on the appropriate ranks and axes. It is not a solve
of the entire Stokes problem on world rank 0. OpenMP remains enabled for local
assembly callbacks.

`MPI_COMM_SELF` describes the wrapper's local execution context; by itself it
does not identify the MUMPS library variant selected by the effective link.
The required target remains the sequential MUMPS library. Verifying and, if
needed, correcting that effective link is explicitly deferred to a separate
task; this implementation does not change libraries, symbols, or link flags.

## Command line and output

```text
igrm_stokes \
  <nelem_x> <nelem_y> <nelem_z> \
  <ptest_x> <ptest_y> <ptest_z> \
  <ptrial_x> <ptrial_y> <ptrial_z> \
  <steps> <dt> projection <procx> <procy> <procz>
```

`steps` and `dt` must be positive, and the MPI rank count must equal
`procx*procy*procz`. Example:

```bash
/opt/lib/mpich-5.0.0/bin/mpiexec -n 2 \
  ./mymake/EXEC/igrm_stokes \
  3 2 2 5 5 5 4 4 4 2 0.025 projection 2 1 1
```

The program reports velocity/pressure times, L2 and gradient errors,
divergence, pressure mean, boundary coefficients, directional-solve residuals,
and per-rank/per-thread callback activity. Set `ADS_STOKES_WRITE_VTK=1` to
write `igrm_stokes_transient.vti` through the existing vector/pressure VTI
path. `ADS_STOKES_DUMP=<path>` writes all initial, intermediate-stage, and
final coefficients for the independent oracle.

The runtime marker `STOKES_MUMPS_MODE local-wrapper MPI_COMM_SELF` reports the
wrapper execution context. The separate
`STOKES_MUMPS_LIBRARY_TARGET sequential link-fix-deferred` marker records the
library target and the deliberately deferred link task without claiming that
the communicator proves the linked variant.

## Verification scope

`tests/igrm_stokes_transient_model/verify_transient_oracle.py` independently
constructs Bernstein bases, Gauss integrals, trial/test matrices, dense saddle
solves, initialization, and two full steps without importing production
assemblers or solvers. The integration test runs the public program with
MPI/OpenMP `(1,1)`, `(1,4)`, `(2,1)`, `(4,1)`, `(2,2)` on `1x2x1`, and
`(2,2)` on `1x1x2`. Every case executes two full steps. The matrix includes
uneven and multi-axis process grids and compares all 23 initial, intermediate,
and final coefficient fields plus every diagnostic at steps 0, 1, and 2.

The verified scope is the linear manufactured Stokes case with `nu=1`, the
single projection scheme above, a unit cube, homogeneous velocity data, and
the nested spaces enforced by the CLI. The 3D exact-product formula is a
documented extension of the 2D reference; it is not presented as a result of
executing a 3D upstream C++ implementation.
