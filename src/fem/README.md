# `src/fem/` — finite elements and time integration

The numerical core. Nothing here knows about projects, files, MCP or the app: it takes a mesh, materials and loads,
and returns a solution. That separation is why the same solver serves the app, the socket and an agent.

Up: [module map](../../docs/map/MODULES.md#srcfem--finite-elements-and-time-integration) · [AGENTS.md](../../AGENTS.md).

## Read first

| File | What it gives you |
|---|---|
| `solid.h` | `solid_solve` — static small-strain linear elasticity; and `solid_check_constraints`, which reports rigid-body motion *before* a solve |
| `thermal.h` | transient heat conduction on hex8, tet4 and tet10 (`ThermalModel.elem_type`): theta method, Picard iterations, enthalpy formulation with phase change, discrete energy balance |
| `orchestrator.h` | one lifecycle for coupled solvers: participants, plan, iterated cycles with Aitken relaxation, commit-all or rollback-all |
| `hex8.h` | the element: shape functions, full and incompatible-mode stiffness, initial-strain loads, stress recovery |
| `tet.h` | TET4 and quadratic TET10: elements, loads on curved faces, stress recovery, an initial strain per quadrature point (`SolidLoads.eps0_gp`, the thermal strain of an interpolated temperature), and the static solve `solid_solve` dispatches to when `HexModel.elem_type` is a tetrahedron (with a two-level PCG whose coarse space is the TET4 problem) |
| `sparse.h` | CSR assembly, PCG and the up-looking sparse Cholesky `chol_factor` (the independent reference of the direct solver below, and still the factor of `thermal.c`, `nlsolid.c` and the multigrid coarse levels) |
| `direct.h` | the direct solve of the static paths since 2026-11-04 (`solid.c`, `tet.c` and its two-level coarse level, `ortho_solve`): the plane-cut ordering, analysis, memory guard and factorisation by `snchol.h` in one call; `SolidOptions.direct_reference` runs the path before it; verified by `tools/directsolvetest.c` ([analysis.md](../../docs/analysis.md#the-direct-solver-supernodal-cholesky-in-every-static-solve-2026-11-04)) |
| `cmap.h` | the linear constraint map both structural solvers assemble through: prescribed components, sliding in rotated frames (symmetry planes at any angle, curved frictionless supports), a displacement shared by a face (generalized plane strain), ties turned by a rotation (cyclic periodicity) and the hanging nodes of adaptive meshes; verified by `tools/cmaptest.c` |
| `shapesens.h` | the shape sensitivity of linear statics on TET4 and TET10 by the discrete adjoint (2026-11-07): dJ/dX at every node for the compliance (self-adjoint) or a selection's mean displacement (one more solve), the element terms as analytic derivatives of the isoparametric element (stiffness, body force, traction, following pressure, a pressure applied along a given direction and turning with the face, face areas), the loads differentiated from their definitions on the faces, and a local per-patch surface density; `analysis_run` `sensitivity` reaches it ([analysis.md](../../docs/analysis.md#shape-sensitivity-the-discrete-adjoint-on-tet4-and-tet10-2026-11-07)); verified by `tools/shapesenstest.c` |
| `amg.h` | smoothed-aggregation algebraic multigrid (Vanek, Mandel and Brezina 1996) as the PCG preconditioner `PRECOND_AMG`: aggregation on nodes with a near-null space from the caller (the constant for heat, `amg_rigid_modes` for elasticity), Chebyshev-smoothed symmetric V-cycles; what `solid.c`, `tet.c` and `thermal.c` use for large systems (`linear_solver` in `analysis_run`) |

Also here: `thermal_integrator.h` (transactional fixed and adaptive steps), `timestep.h` (event schedule, PI
controller), `thermal_participant.h`, `krylov.h` (BiCGSTAB + ILU(0) for advection), `flow.h` (a steady laminar field
from the lattice Boltzmann kernel, used for conjugate heat transfer), `dense.h`, and `snchol.h` (2026-10-29: a supernodal
multifrontal Cholesky with blocked dense kernels on the thread pool, the same bits on any number of threads, and a
plane-cut nested dissection of a mesh's nodes; the LPBF build's direct solver, checked against `chol_factor` in
`mechtest --printing`, [lpbf-build.md section 18](../../docs/contracts/lpbf-build.md); since 2026-11-04 also the static
solves' through `direct.h`, with a progress callback that can cancel it and the pivot range; since 2026-11-07
`snchol_nd_graph`, a nested dissection of a matrix's graph alone, and the physics kernel's sparse solve off macOS through
`src/lab/magnet/spdirect.h`, checked by `tools/spdirecttest.c`).

## Talks to

- [`geom/`](../geom/README.md) — the hex mesh it solves on.
- [`ctl/`](../ctl/README.md) — `static_run.c` and `thermal_run.c` call in from a job; results go back as arrays.
- [`core/`](../core/README.md) — only for basic utilities.

## Tests

```bash
make headless
./build/femtest      # against exact and analytical solutions
./build/amgtest      # multigrid: iterations against refinement (heat, elasticity), the direct solver's answer, symmetry
./build/amgtest --large  # the 605 000-unknown timing case against block-Jacobi (run it detached)
./build/steadytest   # steady_thermal / steady_thermomechanical through the operations, against transients at steady state
./build/tettest      # the tetrahedral mesh and the TET4 / TET10 elements: patch, cantilever, Kirsch, fillet, balance
./build/shapesenstest  # the shape sensitivity: element derivatives, central differences of full solves, cantilever and Lame tube closed forms, invariances, analysis_run sensitivity (S0 to S6)
./build/directsolvetest  # the static solves' supernodal Cholesky against chol_factor: five systems, an unheld body, cancel; speed measured
./build/directsolvetest --timing  # the same with the speed criterion (S4) judged, on the Mac of docs/analysis.md
./build/directsolvetest --bridge demo/geometry/truss_bridge.stl  # the FFF bridge's release-step factor (analysis only)
./build/thermtest    # conduction, phase change (Stefan), energy balance
./build/tetthermtest # conduction on TET4 / TET10: quadrature, patch tests, curved cylinder, convergence, series transient, thermal stress
./build/thermtest --radiation # independent polynomial face flux, tangent, nonlinear and transient radiation checks
./build/tsteptest    # adaptive integration
./build/orchtest     # the orchestrator, with thermal participants
./build/advtest      # nonsymmetric solver and advective transport
```

The structural path is additionally cross-checked against CalculiX 2.23 in
[../../release/evaluation/EVALUATION_REPORT.md](../../release/evaluation/EVALUATION_REPORT.md) §2 (same assembled
problem to ~1e-7; an independently built model to 0.0015 %). Stage evidence for the thermal work:
[../../Thermal Sim/verification/](../../Thermal%20Sim/verification/).

Radiation uses the interpolated temperature at 3 x 3 surface quadrature points for its Stefan-Boltzmann flux,
Newton tangent and energy ledger. This integrates bilinear temperatures exactly on planar parallelogram faces;
warped-face geometry remains a quadrature approximation. Accurate integration on a voxel face does not correct
the staircase surface-area bias relative to the original STL.

Tetrahedra in the thermal solver (GOALS.md G22 item 4): one code path for every element, the element kind setting the
nodes, the rules and the lumping ("element kinds" at the top of `thermal.c`). TET10: a 14-point volume rule of degree 5
and a 36-point face rule exact to degree 10 on flat faces, so the convection, flux and radiation integrals of the curved
six-node faces are exact on flat ones and accurate on curved ones; the lumped capacity is HRZ diagonal scaling (row sums
would make the corners negative), with the secant enthalpy capacity at the nodes so that latent heat stays conserved.
The hex8 path performs exactly its earlier operations: its results are bit-for-bit those before the change. Advection
and open faces stay hexahedral. The numbering of the unknowns and the scatter into the global system are the separate
functions `number_equations`, `build_pattern` and `scatter_element`, where a constraint map can enter.

## Known numerical limits

- Small strain, linear elasticity: large deformation is **detected and reported**, not modelled.
- Stress at a sharp re-entrant corner or an ideal support is singular and grows with refinement; it is flagged, never
  reported as a design value.
- One recorded criterion is **not met**: the enthalpy-flux form of the energy balance in conjugate heat transfer
  closes only to 2.4e-4 of the source because the mapped flow is not discretely divergence-free
  (`Thermal Sim/STATUS.md`, stage E5c).
