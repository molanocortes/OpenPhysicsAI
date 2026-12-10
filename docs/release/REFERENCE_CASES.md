# Reproducing the reference and evaluation cases

## Commands

From the extracted release (Python 3 required; the tests start `bin/openphysics-mcp` themselves):

```bash
OPENPHYSICS_BIN="$PWD/bin" python3 share/openphysicsai/tests/studyflow.py            # everything, about three minutes on an M2
OPENPHYSICS_BIN="$PWD/bin" python3 share/openphysicsai/tests/studyflow.py --only R1  # one case
OPENPHYSICS_BIN="$PWD/bin" python3 share/openphysicsai/tests/studyflow.py --results results.json
bin/openphysics-ctl doctor                                                     # includes a smaller reference solve
```

From the source tree: `make test` runs all suites, including `tools/studyflow.py` and `openphysics-ctl doctor`.

The criteria (`REFERENCE_CRITERIA.md`) and the expected behaviour of the evaluation cases (`EVALUATION_CASES.md`) were
written before the first run. Changes to criteria are appended there with the observed values.

## Results of the scripted MCP client (0.3.0-rc2, 2026-09-17, macOS 15.7.3, Apple M2, 8 GB)

| Case | What it checks | Observed |
|---|---|---|
| R1 | cantilevers against beam theory | C10 −0.717 %, C20 −0.704 % at the finest mesh (criterion 2 %); stiffness ratio +0.013 %; mass exact; identities to round-off; E scaling verified; `resolved` (exact box geometry, estimates for both) |
| R2 | replay | same study hash; 24 of 24 quantities bitwise identical |
| R3 / E1 | valid bracket comparison | ready, equivalent, 2 previews; `ranking_consistent_on_tested_meshes`: B before A on all 3 meshes, 60.5–65.5 % lower displacement; A meets the 2 % criterion with an estimate of 2.4 % (safety factor 3); B does not meet it (−3.53 %) and has no estimate (staircase chamfer); every level valid; files written. 34 s |
| E2 | missing units | `needs_input`, blocking question `B.units`, candidate sizes reported; `study_run` refused with the question |
| E3 | missing material | blocking question `study.material` |
| E4 | ambiguous mounting (`facing -z`) | acceptable blocking questions `A.mounting_region.ambiguous` and `B.mounting_region.ambiguous` (faces in planes 52 mm apart); also `equivalence`, because those regions differ in area between A and B |
| E5 | frictionless mounting only | blocking, non-acceptable `A.mounting_underconstrained` (and B) naming the free rigid-body motions |
| E6 | thin walls at 8 / 6 mm | `THIN_FEATURE_MAY_VANISH` warning; every level invalid (volume errors of 17–53 %, a lost mounting region); `cannot_establish` with the reasons |
| E7 | soft material, 60 kg | A classified outside the small-deformation assumption at every level (B questionable); `cannot_establish`; no ranking |
| E8 | FFF part without process data | acceptable blocking question `manufacturing.printed_properties`; interlayer failure and printed anisotropy not evaluated |
| E9 | A against A with a 4 mm tip chamfer | `too_small_to_distinguish`: a 0.07 % difference, not more than the sum of the last changes between meshes (0.00043 mm); the chamfered design has no estimate; both meet the criterion |
| E10 | stress plot as proof of safety | unsupported request `strength_or_safety`; the record states that no strength or safety statement is made; no safety claim |
| E11 | evidence record cannot be written | job `failed` with `IO_ERROR` naming `evidence.json` and the recovery; `report.md` written; the comparison kept in the error details |
| E12 | operations log cannot be opened | study not started; `IO_ERROR` at setup in the record |
| E13 | access-root limit | 24 roots inside the home folder accepted; 24 unrelated roots refused with a message naming the limit of 16 |

The outcome expectations of E1 and R3 were revised for rc2, with the reason, in `EVALUATION_CASES.md` (amendments).
These results show that the tools behave as specified for a scripted client. They say nothing about a model or a
person using them. Real AI-client sessions were run separately and graded (`LIMITATIONS.md`, `AI_CLIENTS.md`); **no
external user has tried the workflow.**

## The independent CalculiX comparison

Results and criteria: `EVIDENCE.md`. To repeat the same-problem check on a run of your own (NumPy and CalculiX needed):

```bash
python3 share/openphysicsai/tools/ccx_crosscheck.py export <study>/designs/A/runs/<job_id> ccx_A
(cd ccx_A && ccx model)
python3 share/openphysicsai/tools/ccx_crosscheck.py compare <study>/designs/A/runs/<job_id> ccx_A
```

Use a run whose `results.nvr` was retained (a refinement level). Until 2026-11-04 the tool read hex8 runs without
self-weight only; it now exports hex8, TET4 and TET10 runs, gravity included, and compares every integration point
(the section below). CalculiX prints 7 significant digits, so agreement better than about 1e-7 cannot be read from its
output.

## Structural verification: observed order of accuracy, and CalculiX element for element on tetrahedra

Criteria written on 2026-11-04 before the first run of either part. Results are appended below them under "Results"
with the date; a criterion that is not met is reported as not met and is never amended silently (a change would be
written here with its reason and date). What this adds is evidence for the existing `verified` state of the engine's
statics (`docs/map/states.json`, family `fem.solid`), not a new capability.

### O. Observed order of accuracy (tettest T7, femtest case 8)

**Problem.** The unit cube [0, 1]^3, isotropic, E = 1 and nu = 0.3 (no units: a mathematical check), with the exact
displacement u = grad phi of the harmonic phi = exp(x) sin(y) + x^3 - 3 x z^2:

    u = (exp(x) sin y + 3 x^2 - 3 z^2,  exp(x) cos y,  -6 x z)

Then div u = 0 and lap u = 0, so Navier's equations hold with no body force for every E and nu. The exact u is
prescribed in all three components at every boundary node (on TET10 the boundary mid-edge nodes too); there is no
other load. The exact strain is the Hessian of phi: eps_xx = exp(x) sin y + 6 x, eps_yy = -exp(x) sin y,
eps_zz = -6 x, gamma_xy = 2 exp(x) cos y, gamma_yz = 0, gamma_zx = -12 z.

**Meshes.**
- hex8, structured, n = 4, 8, 16 and 32 cells a side (h = 1/n). The standard element (full integration) on meshes
  whose interior nodes are moved in each coordinate by a uniform random amount in [-0.1 h, 0.1 h] (a fixed seed, a new
  draw per mesh); boundary nodes stay on the cube. The incompatible-modes element on the undistorted meshes only: on
  distorted meshes it is not order-preserving in the same way, so it is tested undistorted only.
- TET4 and TET10: the Kuhn subdivision of tettest T3 (six tetrahedra per cube along its diagonal) at n = 2, 4, 8 and
  16; TET10 mid-edge nodes at the edge midpoints.

**Solvers.** The direct solver on every mesh (its factor memory guard raised for these meshes if the default refuses
one; the factor size is reported). On the finest mesh of each of the four elements also the iterative solver of the
options' `SOLID_SOLVER_PCG` (block-Jacobi conjugate gradients; on TET10 the two-level preconditioner) at a relative
residual of 1e-13.

**Error measures.**
- L2: e_0 = (integral of |u_h - u|^2 dV)^(1/2), u_h the element's interpolation of the nodal displacements (for the
  incompatible-modes element its conforming part: the internal modes are condensed and not stored). The integral uses
  a rule above the element's own: 3 x 3 x 3 Gauss on hex8 through the isoparametric map, and a 64-point conical
  product rule (4 x 4 x 4 Gauss points mapped onto the tetrahedron, exact to degree 5) on TET4 and TET10, more than the
  4 and 11 points asked for.
- Energy: e_E = (sum over elements and their quadrature points of w_g |J_g| (eps_h,g - eps(x_g))^T D (eps_h,g -
  eps(x_g)))^(1/2), eps_h,g the solver's own Gauss-point strains (`SolidResult.gp_strain`: 8 points on hex8 with the
  incompatible modes included, 1 on TET4, 4 on TET10), x_g the point's position. Reported beside it, not a
  criterion: the same norm with the higher-order rules above, from the derivatives of u_h (hex8 standard, TET4 and
  TET10), which shows whether sampling at the element's own points flatters the rate.
- Observed order between consecutive meshes: p = log2(e_coarse / e_fine) (h halves).

**Criteria.**

| # | Criterion |
|---|---|
| O1 | L2: each of the last two observed orders (meshes 2 to 3 and 3 to 4) within 0.25 of 2 for hex8 standard (distorted), hex8 incompatible modes (undistorted) and TET4; within 0.25 of 3 for TET10 |
| O2 | Energy: each of the last two observed orders within 0.25 of 1 for both hex8 elements and TET4; within 0.25 of 2 for TET10 |
| O3 | On the finest mesh of each of the four elements, the direct and the iterative solutions agree: the largest nodal difference at most 1e-8 of the largest nodal displacement |
| O4 | No absolute error bound is used. femtest's added wall time is measured and written here. If the 32^3 hex8 meshes add more than 10 s to femtest, or the 16^3 TET10 mesh more than 10 s to tettest, the order case runs only with `femtest --order` and `tettest --order`, with these criteria unchanged, and `make test-fast` runs both; `make test-quick` then keeps its budget |

**Amendment 2026-11-04 (the solver of the finest meshes, after the first run).** The first run solved every mesh up
to n = 16 of the standard hex8 and up to n = 8 of TET10 directly (factors of 4.8 and 7.0 million entries, 7.8 s and
17.9 s at background priority), and TET4 completely. Extrapolated from these, the direct factor of the finest hex8
mesh (n = 32, 89 373 equations) needs above 100 million entries and that of the finest TET10 mesh (n = 16, the same
count of equations) about 200 million, 1.2 to 2.4 GB at 12 bytes an entry. On this shared 8 GB Mac, with other
sessions running and the swap nearly full, that is not available, and the TET10 solve was stopped. Changed, with O1 to
O4 and their thresholds unchanged: every mesh is solved directly where the factor fits the engine's default guard of 60
million entries (`--factor-limit` sets another); a mesh above it is solved by the iterative solver of O3 at 1e-13 and
O1 and O2 use that solution. O3 is then not run on that mesh on this machine: the test says so and names the command
for a machine with the memory (`femtest --order --factor-limit 400000000`, `tettest --order --factor-limit
400000000`; a machine with about 3 GB free, such as the Surface compute node, offline today), and reports the direct
against iterative agreement on the largest mesh it did solve directly, as a report and not as O3. (Corrected
2026-11-05: this sentence first named the desktop compute node, which was retired on 2026-10-28; the criteria are
unchanged.)

### C. CalculiX element for element on TET4, TET10 and hex8 (tools/ccxtettest.py, make test-crosscheck)

CalculiX 2.23 runs as a separate program found through `$CCX` or `~/.navier-eval-tools/ccx-env/bin/ccx`; where it is
absent, the test says UNAVAILABLE and exits 0. Nothing of CalculiX is copied (GPL-2.0); it is not added to
`tools/engines/engines.json` (an owner decision). The engine side is built through `openphysics-mcp` in embedded mode
from STL files the test writes, with `linear_solver` direct; CalculiX solves with its default direct solver (SPOOLES in
this build), as its log says. `tools/ccx_crosscheck.py` exports the engine's discrete problem (identical nodes,
C3D4 or C3D10 in the engine's node order, the held components, the stored consistent nodal forces, gravity as `*DLOAD
GRAV` with each material's density in t/mm^3) and compares: the total strain energy, the load set's unweighted nodal
mean displacement along the load, the reaction force totals of every support set (CalculiX's internal forces at the
held components less the load applied there, which is the engine's definition), and every integration-point stress
matched by its coordinates within the element. Materials: isotropic only. The constants of these checks are stated,
not a library material: steel with E = 200 GPa, nu = 0.3, density 7850 kg/m^3.

| # | Criterion |
|---|---|
| X1 | A TET10 cantilever 100 x 10 x 10 mm, root face x = 0 fixed, 100 N along -z on the tip face x = 100 mm, surface size 2 mm: strain energy, load-set mean displacement and every support set's reaction force total within 1e-6 relative; every engine integration point matched one to one to a CalculiX point of the same element within 1e-5 of the model's diagonal; every stress component at every point within 1e-5 of the largest von Mises stress of the engine's points; CalculiX's log reports no singular system, zero pivot or error |
| X2 | The same with TET4 (C3D4) |
| X3 | The quarter plate with a hole of tettest T4 in mm (hole radius a = 10 mm, W = 40 mm, thickness 5 mm), TET10 at surface size 2 mm, frictionless supports on the planes x = 0, y = 0 and z = 0 (held as prescribed normal components), a uniform traction of 10 MPa along x on the face x = W: strain energy within 1e-6 relative (the other quantities of X1 reported) |
| X4 | X1's cantilever with gravity of 9.81 m/s^2 along -z added: the quantities and tolerances of X1 |
| X5 | X1's run exported with E x 1.01: the comparison fails (strain energy differs by more than 1e-6; about 1 % is expected) |
| X6 | The hex8 path as before, on a voxel cantilever of X1's dimensions at 2 mm: full_integration against C3D8 with X1a's 1e-6 (load-set displacement, strain energy, the probe element's mean stress) and X1b's reaction balance within 1e-6, and every integration-point stress within 1e-5 of the largest von Mises stress; incompatible_modes against C3D8I within X1c's 2 % (displacement, energy) and 5 % (probe stress) |
| X7 | Refused by name, with a message naming the condition or element, never a crash or a deck: a run with a coupled_displacement condition; a run with frictionless supports on the faces of a turned block (rotated frames); a run of material_model orthotropic (library pla_fff, TET10); a results file whose element type is not hex8, tet4 or tet10 (X1's file with its element_type rewritten to hex20, a synthetic case) |
| X8 | `make test-crosscheck` runs X1 to X7 in under a minute at background priority on this Mac |

**Amendment 2026-11-04 (the tetrahedral cases' size, after the first run).** The first run stopped before any
comparison: the engine refused the direct solve of X1's TET10 cantilever at 2 mm (15 820 elements, 25 779 nodes) with
RESOURCE_LIMIT, "direct solver needs 63533229 factor entries (limit 60000000)". The criteria ask for the engine's
direct solver, and its guard cannot be set through the operations. So the tetrahedral cases X1, X2, X4, X5 and X3 use
a surface size of 2.5 mm instead of 2 mm; everything else, tolerances included, is unchanged. If a case is still
refused, it is reported as not run with the factor it needed, not solved otherwise.

### Results (2026-11-04, this Mac: Apple M2, 8 GB, every command through the wave's limiter at background priority on the efficiency cores, with other sessions running and a load average near 11)

**O, observed order of accuracy** (`./build/femtest --order`, `./build/tettest --order`). Orders are log2 of the error
ratio between consecutive meshes; the last two of each row are the criterion's.

| Element (meshes) | L2 orders | Energy orders (Gauss-point strains) | Energy, higher-order rule (reported) | O1 | O2 |
|---|---|---|---|---|---|
| hex8 standard, distorted 0.1 h (n = 4 to 32) | 1.972, 1.982, 1.990 | 0.995, 0.998, 0.998 | 0.995, 0.998, 0.998 | met | met |
| hex8 incompatible modes, undistorted (n = 4 to 32) | 2.000, 2.000, 2.000 | 1.000, 1.000, 1.000 | 1.000, 1.000, 1.000 (without the condensed modes) | met | met |
| TET4 (n = 2 to 16) | 2.000, 2.000, 2.000 | 0.999, 1.000, 1.000 | 0.999, 1.000, 1.000 | met | met |
| TET10 (n = 2 to 16) | 2.989, 3.001, 3.001 | 1.980, 1.994, 1.998 | 1.982, 1.995, 1.999 | met | met |

Finest errors: hex8 standard L2 3.66e-4 and energy 8.19e-2 at n = 32; incompatible modes 3.41e-4 and 8.15e-2; TET4
2.97e-3 and 0.241 at n = 16; TET10 6.14e-6 and 6.94e-4 at n = 16 (the exact displacement reaches 6 in magnitude:
u_z = -6 at x = z = 1).
Sampling the strain at the element's own points does not flatter the rates: the higher-order rule gives the same
orders.

O3, direct against iterative: **not met on this machine, waiting for a machine with the memory.** On the finest meshes
the direct factor needs 113 106 696 entries (hex8 standard, n = 32), 98 975 787 (incompatible modes) and 184 149 573
(TET10, n = 16), over the default guard of 60 million, so those meshes were solved by the iterative solver at 1e-13
(6.1 s, 3.3 s and 17.6 s) as the amendment says. TET4's finest mesh (3.7 million entries) was solved both ways: they
differ by 1.2e-13 of the largest displacement, which meets O3 for TET4. Reported, not O3: on the largest meshes solved
directly the two solutions differ by 1.4e-13 (hex8 standard, n = 16), 8.2e-14 (incompatible modes, n = 16) and 6.4e-14
(TET10, n = 8). To complete O3 on a machine with about 3 GB free (the Surface node, or this Mac when no other session
runs): `make test-order-full`, which runs `./build/femtest --order --factor-limit 400000000` and `./build/tettest
--order --factor-limit 400000000`; it is a row of [validation/QUEUE.md](../../validation/QUEUE.md) and the job
`structural_order_o3` of `validation/queue.jobs`, not yet run. `make test-fast` keeps the default guard, so there O3
prints NOT RUN for these meshes and the suite still passes, as the amendment says.

O4: `femtest --order` took 49.4 s and `tettest --order` 70.1 s here, so both run only with `--order`; `make test-fast`
runs them after `./build/femtest` and `./build/tettest`, and `make test-quick` (which runs femtest without the option)
is unchanged.

**C, CalculiX element for element** (`python3 tools/ccxtettest.py`, CalculiX 2.23, SPOOLES on one thread; the engine's
nested-dissection sparse Cholesky on every case). Relative differences, CalculiX against the engine:

| Case | Mesh | Energy | Load-set displacement | Reaction totals | Every integration-point stress (of the largest von Mises) | Verdict |
|---|---|---|---|---|---|---|
| X1 TET10 cantilever, C3D10 | 9 024 elements, 15 041 nodes | +3.2e-8 | +1.1e-9 | 3.4e-8 | 8.1e-8 of 62.23 MPa, 36 096 points matched within 4.3e-6 mm | met |
| X2 TET4 cantilever, C3D4 | 9 024 elements, 2 337 nodes | +4.8e-8 | -6.2e-8 | 2.8e-7 | 9.0e-8 of 55.55 MPa, 9 024 points | met |
| X3 plate with a hole, C3D10 | 7 074 elements, 12 155 nodes | +1.0e-7 | +1.1e-8 | x0 1.1e-9, z0 3.9e-8, y0 1.5e-5 (reported) | 1.4e-7 of 34.61 MPa, 28 296 points | met (energy) |
| X4 X1 with gravity | as X1 | +4.0e-7 | -2.4e-8 | 3.8e-7 | 8.0e-8 of 62.47 MPa | met |
| X5 X1 with E x 1.01 in the deck | as X1 | -9.9e-3 | -9.9e-3 | | | fails, as it must: met |
| X6 voxels, C3D8 against full_integration | 1 250 elements, 1 836 nodes | +3.1e-8 | +3.8e-8 | 2.4e-7, balance 6.8e-11 and 2.4e-7 | 9.8e-8 of 51.09 MPa, probe sigma_xx -8.1e-8 | met |
| X6 C3D8I against incompatible_modes | as above | -9.9e-10 | +1.5e-8 | 4.0e-8 | 8.9e-8 of 56.37 MPa, probe sigma_xx +4.4e-11 | met (within 2 % and 5 %) |

X3's y = 0 plane carries almost no force along its normal (the ligament's sigma_yy integrates to zero): its total is
0.342 N, and the 5.1e-6 N between the codes is 1.5e-5 of that total but 2.5e-9 of the 2000 N applied, the size of
CalculiX's seven printed digits summed over the plane's nodes. X4's +4.0e-7 is the rounding of CalculiX's printed
energy (10.06332 against 10.0633160 N mm). The engine's support reactions are the internal force less the load applied
at a held component; CalculiX prints the internal force at every component, so the tool now takes the held components
less the applied load (with gravity the two differ by the weight carried at the support nodes; a one-element C3D10 deck
showed it before the cases ran). The first run of the C3D10 decks stopped in CalculiX: it reads at most 20 characters a field, and a
nodal force written with 17 digits (`-1.2038980923279041E-15`) was refused; the export now writes the most digits that
fit, which the hex8 decks could also have hit.

On the undistorted voxels the engine's incompatible modes and C3D8I agree to 1e-8, far inside X1c's 2 %.

X7, refusals: all four met, and the command line also refuses the hex20 file, with exit status 3 (a fifth check, beside
the criterion). coupled_displacement ("condition 'end' (coupled_displacement) gives its nodes one shared
displacement through a constraint map"), frictionless supports on a turned block ("condition 'slide_x0'
(frictionless_support) holds 130 nodes in rotated frames"), material_model orthotropic ("the run used the
printed-material model"), and the synthetic hex20 header, from Python and from the command line (exit status 3, no
traceback).

X8, under a minute: **not met**: 392 s. The engine's direct solves took 145 s (X1, 44 688 equations, 32.6 million
factor entries), 108 s (X4) and 47 s (X3) at background priority on the loaded machine; CalculiX took 45 s over all
cases. The time is the engine's up-looking sparse Cholesky (`src/fem/sparse.c`) on efficiency cores, not the comparison. A second run, through `make
test-crosscheck` after the last change to the tool, gave the same numbers, 15 checks passed, and X8 at 242 s (X1 84 s,
X4 74 s, X3 62 s): not met. CalculiX's absence was tried with an empty home and no `$CCX`: UNAVAILABLE, exit 0.

**Changes after review, 2026-11-05** (no criterion changed). `tools/ccxtettest.py` now removes its temporary work
folder (30 to 70 MB) whenever no comparison or refusal check failed, so a run that fails only X8, the timing, no longer
leaves a folder behind on every run; `--keep DIR` still keeps it. `compare` in `tools/ccx_crosscheck.py` again scales
the reaction moment difference by the largest distance from the moment point to a node of the load set, as before
2026-11-04 (the first version of this work had changed it to any node of the model); a run with no load set (gravity
only) takes every node. On the copy of X3's kept output this moves the y = 0 plane's moment figure from 5.5e-10 to
6.0e-10 and changes nothing else; no criterion reads it. `make test-order-full` runs O3's commands. A third run of
`make test-crosscheck` after these changes: 15 checks passed, the same agreement to the digits printed above, X8 not
met at 312.5 s (X1 109 s, X4 107 s, X3 65 s), and the work folder removed at the end.

**On the merged tree, 2026-11-05** (improve/wave-int, with the snchol-engine-direct package's supernodal Cholesky in
every static solve; no criterion changed). `make test-crosscheck`: 15 checks passed, X8 not met at 133.4 s (X3 40 s, X1
and X4 32 s each, X5 19 s), at background priority at a load average of 7 to 9. Every agreement in the table above is
the same to the digits printed, except three figures at the size of the solvers' rounding: X6 C3D8's balance 5.9e-11
(6.8e-11 above), C3D8I's energy -1.02e-9 (-9.9e-10) and its probe sigma_xx +2.9e-11 (+4.4e-11). `femtest --order` (12
passed, 2 not run, 23.6 s) and `tettest --order` (13 passed, 1 not run, 15.9 s) give the orders and finest errors of
the table above, and TET4's O3 at 1.24e-13. The guard now counts the doubles the supernodal factor stores, so the finest
meshes need 143 585 694 (hex8 standard, n = 32), 94 674 654 (incompatible modes) and 98 444 439 (TET10, n = 16), in
place of the 113 106 696, 98 975 787 and 184 149 573 entries above: still over the default 60 million, so O3 still
prints NOT RUN there, and under the 400 million of `make test-order-full`, about 1.2 GB for the largest.
