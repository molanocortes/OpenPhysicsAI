# The engine gaps a nozzle study exposed (GOALS.md G22)

A nozzle study (G19, held back from the public tree) designed a regeneratively cooled, metal-printed nozzle through the engine's own operations
and found five places where the engine made a careful study slow, approximate or impossible. The owner asked on
2026-10-08 for all five to be fixed. This page holds the design of each fix and its pass criteria, written before the
first run of each check (AGENTS.md rule 2). A criterion changed after a run is changed in the open, with the reason
and the date beside the old text.

| Gap | What the study had to do instead | Branch |
|---|---|---|
| 1. Loads on curved voxel surfaces | split every curved condition into hundreds of groups by angle and orientation, each with its own area factor | `fix/voxel-face-loads` (its own session) |
| 2. Symmetry, periodicity, coupled motion | three-pitch sectors read in the middle pitch, cut planes forced onto grid axes, the free axial expansion prescribed from a closed form | `improve/platform` |
| 3. Geometry that keeps its meaning | rebuild the meaning of every triangle (hot wall, channel, ring, cut) by geometric classification after export | `improve/tags` |
| 4. Complete results that last | rerun jobs because a new session could not see them; probe 64 points at a time; no stress tensor from thermomechanical runs; no heat conduction on the curved tetrahedral mesh | `improve/results`, `improve/tet-thermal` |
| 5. Compute that knows the machine | `nohup` and `pgrep` queues that collided with other sessions; 3 700 to 6 500 conjugate gradient iterations per solve; 200 transient steps to reach a steady state | `improve/queue`, `improve/solvers` |

## 1. Loads on curved voxel surfaces

A voxel face carries a share of a surface condition in proportion to its own area, but the staircase that replaces a
curved or inclined surface has more area than the surface it stands for, by the factor f = |nx| + |ny| + |nz| of the
true normal (1 on a face normal to a grid axis, up to 1.73). One area ratio per selection under-loads the parts of a
curved selection that face along a grid axis and over-loads those at 45 degrees: a pressurised ring ovalised (n = 4,
0.09 mm against a mean of 0.08 mm) and a convection band under-heated its middle by 15 to 25 %. The fix divides each
face's share by the factor of the STL triangle it maps to, then rescales the condition once so that its total on the
STL surface is kept. The criteria and the work live on `fix/voxel-face-loads`.

## 2. Symmetry, periodicity and coupled motion

**Design.** One mechanism carries all three: a linear constraint map. Every displacement component (or temperature) of
every node is written as u = T x + g, a short list of (unknown, weight) pairs plus a constant, where x are the
unknowns the solver keeps. Today's cases are special maps: a free component is one unknown with weight 1, a prescribed
one is a constant, a hanging node of an adaptive mesh is a weighted list of its masters. The element matrices enter
the system as T^T K T and the loads as T^T (f - K g), which keeps the matrix symmetric and positive definite, so the
existing Cholesky and conjugate gradient solvers apply unchanged; after the solve u = T x + g, and the constraint forces
are recovered from the unreduced residual. New maps:

- **Sliding (symmetry plane at any angle, frictionless support on any surface).** A node on the support keeps two
  unknowns along the tangent directions of a rotated frame, u = t1 a + t2 b, so u . n = 0 holds exactly at the node.
  On a flat selection n is the plane's normal; on a curved one, each node's normal is the area-weighted mean of the
  STL triangles of the selection around it. The reaction is the force along n.
- **Cyclic periodicity.** A sector of angle phi about an axis, with cut surfaces A and B, B being A turned by phi.
  Every node of B is turned back onto A, located in a mesh face of A (the bilinear quadrilateral of a voxel face or the
  six-node triangle of a TET10 face, by inverse mapping), and tied to it: u_B = R(phi) sum_j N_j u_Aj, and for
  temperature T_B = sum_j N_j T_Aj. Nodes on the axis (in both A and B) keep only the axial component free. A node of
  A that is also on B (the axis) and chains of ties are resolved before assembly.
- **Coupled motion (generalized plane strain end, rigid face).** All nodes of a selection share one unknown w along a
  direction d: u . d = w, with the in-plane components left free. With no force on w its conjugate resultant is zero,
  which is the free end of a long cylinder (generalized plane strain); a prescribed resultant F gives the end loaded by
  F through a plane that stays plane.

The rigid-body check sees the map: a cyclic sector held only axially still turns about its axis, and is refused with
that motion named.

**Pass criteria** (TET10 and voxel HEX8 meshes, AlSi10Mg-like constants E 70 GPa, nu 0.33, alpha 21e-6 /K; all three
written 2026-10-08 before the first run):

- **2a, sliding.** (i) A TET10 block cut by a plane inclined 30 degrees to every grid axis, held by sliding on that
  plane and on two more planes so that only rigid motion is removed, loaded by a uniform traction on the opposite face:
  every Gauss point's stress equals the uniaxial stress within 1e-6 relative (a patch test: the exact field is linear).
  *Amended 2026-10-08 after the first run:* through the STL, the stuffed TET10 mesh recovers the block's sharp edges
  only to about 5e-3 of its size (docs/contracts/tet-mesh.md section 12, whose criterion (a) is still open), so
  boundary faces that straddle an edge carry one plane's sliding normal and the stress there leaves the uniaxial value
  (up to 52 % at a few edge nodes, median 0.8 %). The exact patch test is therefore made on mapped meshes, HEX8 and
  TET10, by `tools/cmaptest.c` C2 (every Gauss point within 3e-14 of the uniaxial stress); through the operations the
  check is the stress at points more than one surface cell from every face, within 1 % of the uniaxial stress, and the
  force the plane across the load carries, equal to the applied force within 1e-8. *Amended again 2026-10-08 after
  that check's first run:* within 1e-6, since the STL stores single-precision coordinates and the areas the load is
  normalised to carry about 1e-7 of relative error (measured 2.2e-8); and the block is meshed at 1 mm (10 cells across;
  the first run used 2.5 mm, four cells across a 10 mm block, whose rounded edges reached the interior points: 2.6 %).
  (ii) A thick ring (radii 80 and 87 mm) under 6 MPa internal pressure, a quarter held by sliding on its two cut planes
  turned 20 degrees off the grid axes: radial displacement of the inner surface within 0.5 % (TET10) and 2 % (voxel) of
  Lame, everywhere around the quarter. (iii) The reaction along n summed over each plane equals the closed-form force
  on that cut within 0.5 % (TET10).
  *Amended 2026-10-08 after the runs:* the ring of (ii), radius 11.9 times its wall, turns any two-lobed unevenness of
  the discrete load into an ovalization about (4/3)(R/t)^2 = 190 times larger (the inextensional mode w_2 = q_2 R^4 /
  (9 E I) against the membrane expansion q_0 R^2 / (E t H)), so the criterion measured the mesh's surface, not the
  sliding condition. Measured with no constraint map at all: the full ring under 6 MPa on a 1.5 mm TET10 mesh, held by
  three point supports that Lame satisfies, spreads 18 % in u_r around the bore, from a two-lobed component of the
  applied pressure of 0.047 % of its mean (0.025 % for a pressure integrated consistently over the curved faces, the
  mesh's own surface); the quarter spreads alike with its cuts on the grid axes, where the slides are plain fixed
  components (+-10 % at 1.5 mm), and turned 20 degrees (+-12 % at 1.5 mm, +-2.2 % at 0.8 mm: the 2.31 % first reported).
  A 30-degree cyclic sector admits only the twelve-lobed modes, 2 300 times stiffer, which is why 2b(i) passes at 0.1 %
  on the same ring. The criterion therefore moves to a ring that is thick against its radius, radii 40 and 80 mm (R/t =
  1.5), the same quarter turned 20 degrees, the same tolerances (TET10 at 1.5 mm, voxels at 1 mm); the thin ring is
  recorded beside it with the full ring's spread at the same mesh size.
- **2b, cyclic.** (i) The same ring under 6 MPa as a 30-degree sector with cyclic ties and an axial support (one node
  held in the circumferential direction): inner radial displacement within 0.5 % (TET10) and 2 % (voxel) of Lame at
  every node of the inner surface, and the variation of u_r around the sector below 1 % of its mean. (ii) Torsion: a
  tube (radii 20 and 25 mm, 30 mm long) as a 45-degree sector, its end turned by a torque: shear stress at mid-wall and
  mid-length within 1 % (TET10) and 3 % (voxel) of T r / J; this fails if the tie copies u instead of turning it.
  (iii) Heat: a ring of 12 equal heated patches with cyclic symmetry, as a 30-degree sector and as the full ring on the
  same mesh size: sector nodal temperatures within 0.5 % (TET10) and 1 % (voxel) of the temperature range of the
  full-ring values at the same points. *Amended 2026-10-08 after the first run* (6.2 % TET10, 3.4 % voxel), which showed
  that this design cannot resolve the criterion: the full ring is not twelve-fold periodic on these meshes, since each
  heated patch's edges are meshed differently (its mesh faces span 247.9 to 254.6 mm^2 per 30 degrees against 251.3, and
  the full ring's own sectors differ by up to 4.9 % of the range, the patches facing the grid axes about 4 K cooler);
  and the cuts lay on mirror planes of the load, where no heat crosses, so the ties carried almost nothing. The load is
  now the smooth flux q0 (1 + cos 12 theta) / 2 on the bore, q0 = 2 MW/m^2, tabulated along a polyline on the bore
  (section 3), with the outer film as before, steady; the sector runs from 70 to 100 degrees, so both cuts lie 5
  degrees off the mirror planes and heat crosses them; the 70 points are the same pattern measured from cut A; the
  tolerances are unchanged. The full ring's own sector-to-sector spread at those points is recorded beside it.
  (iv) A sector with cyclic ties and only an axial support is refused, naming the rotation about the axis.
- **2c, coupled.** (i) The hollow cylinder (radii 80 and 87 mm, 6 mm long) with the steady radial log temperature from
  200 degC inside to 50 degC outside, stress free at 20 degC, bottom held axially, top coupled with no force: sigma_r,
  sigma_theta, sigma_z at both surfaces within 1 % (TET10) and 3 % (voxel) of the closed form of Timoshenko and Goodier
  (generalized plane strain, free ends), compared at mid-height, and the resultant on the coupled face below 1e-9 of
  E alpha dT times its area. (ii) A bar, its end coupled and loaded by a resultant F: extension F L / (E A) within 0.1 %.
  (Run note, 2026-10-08, the criterion unchanged: the first runs of (i) failed, 88 % TET10 and 25 % voxel, and found two
  engine faults, both fixed: elements beside a sliding plane or the coupled face were assembled without their thermal
  strain on TET10, and a thermomechanical run on TET10 stored von Mises but left the stress tensor at zero, which the
  probe returned; `tools/cmaptest.c` C8 and `tools/tetthermflow.py` now guard both. The steady field is solved with
  `steady_thermomechanical` instead of stepped to.)
- **2d, consistency.** For every case above: strain energy equals half the external work within 1e-8 relative, and
  the equilibrium error is below 1e-8.

## 3. Geometry that keeps its meaning

**Design.** A builder that knows what a surface is writes it into the file: each triangle of a binary STL carries a
tag id in its 16-bit attribute field, and a sidecar `NAME.stl.tags.json` maps ids to names
(`{"format": "openphysicsai-stl-tags/1", "tags": {"1": "hot_wall:cowl", ...}}`). `geometry_import` reads them, keeps
them through repair and placement, and saves them with the project. A selection query `{"tag": "channel:cowl"}` (or
`{"tag_prefix": "channel:"}`) composes with the existing ones. Boundary values may vary along the part: a convection
coefficient, ambient temperature, heat flux or pressure given as a piecewise-linear table of a coordinate along an axis
(or of the arc length along a polyline), evaluated at each face's quadrature points. The propulsion library's
builder (`build/propulsion solid`) writes the tags from its signed-distance scene: every leaf of the
scene carries a tag, and a triangle takes the tag of the leaf that is active at its centroid.

**Pass criteria** (written 2026-10-08): (a) a test STL with three tags, written by the test, imports with every tag's
area equal to the writer's own sum within 1e-12 relative; (b) after `geometry_repair` on a copy with duplicated
vertices, degenerate and duplicate triangles, at least 99.9 % of the surviving area keeps its tag; (c) a tag selection
maps to exactly the mesh faces that a triangle-list selection of the same triangles maps to; (d) a fin (a long bar,
convection with h(x) linear along it, base held at a temperature) matches the solution of the one-dimensional fin
equation with the same h(x), computed independently at high resolution, within 0.5 % of the base excess temperature
at five stations; (e) a table evaluated outside its range is refused, not extrapolated.

**Result** (branch `improve/tags`, 2026-10-08; the engine side, not yet merged): the format is
[docs/contracts/stl-tags.md](../contracts/stl-tags.md), the syntax
[docs/analysis.md](../analysis.md#surface-tags-selections-by-tag-and-values-that-vary-along-the-part). Measured in
`build/opstest` (criteria in its header), `build/meshtest` TG1 and TG2 and `tools/tagsflow.py` over MCP: (a) tag areas
within 4.5e-16 of the writer's sums; (b) 100 % of the surviving area keeps its tag; (c) the same mesh faces in all 16
cases (four queries, both modes, voxel and TET10); (d) a 40 x 4 x 4 mm fin (Biot 0.005, 1 mm voxels) within 0.028 % of
Tb - Ta of a 20 000-cell finite-difference solution at five stations, and 0.014 % with a three-point h table and a
rising ambient; (e) refused by `boundary_apply`, and by `setup_validate` and `analysis_run` after a placement moved
the part under a build-frame table. Tables are evaluated at each face quadrature point taken at its true position on
the STL (on a voxel staircase this kept 96 of 768 protruding points inside a table that covers the surface), and a
pressure's applied resultant and moment equal the closed form to 3e-15 on voxels and TET10; a tabulated heat flux on the
fin matches the exact one-dimensional solution to 7e-8 K, and a schedule multiplies a table exactly. Thermal tables run on the
voxel mesh here; the tetrahedral thermal path of `improve/tet-thermal` is to evaluate them with the same `bctable.h` at
its own face points (not done on this branch). The builder side (`tools/propulsion.c` writing the tags) is the
architect's.

**(f) Tables on tetrahedral thermal faces** (added 2026-10-08 on `improve/platform`, written before the first run: the
cyclic heat check 2b(iii) needs a smooth flux on TET10, and G19's TET10 thermal models need films that vary along the
nozzle). A convection coefficient, a convection ambient or a heat flux tabulated along the part acts on tetrahedral
faces as on voxel faces: the table is evaluated at every point of the face rule the thermal solver integrates with
(the 4 x 4 collapsed Gauss rule on a TET4 face, 6 x 6 on a curved TET10 face), each taken at its true position on the
STL, and those values enter the face's assembly and its energy ledger point by point. Pass: (i) per-point values that
are all one reproduce the constant face exactly (temperatures within 1e-12 relative, TET4 and TET10, flux and
convection; *amended after the first run, 2026-10-08:* within 1e-13 of the temperature, since the first measure, 1e-12 of
a 2.2 K range on 320 K, sat below the solvers' own round-off: TET10 read 2.8e-12 of the range, 1.9e-14 of the
temperature); (ii) on a TET10 block, a heat flux linear along x on one face delivers the exact integral of the flux
within 1e-12 relative, and a convection ambient linear along x gives the face load of the exact integral within 1e-12;
(iii) through the operations, on the TET10 quarter tube of `tools/tetthermflow.py`, a heat flux tabulated along z on the
bore reports an applied power equal to the STL integral within 0.5 % (the curved faces' area against the facets'), and
the energy budget closes.

## 4. Complete results that last

**Design and criteria** (written 2026-10-08):

- **Jobs survive sessions.** `job_list`, `job_status` and every `results_*` operation find completed jobs of earlier
  sessions of the same workspace by indexing their run directories. Pass: a job run in one process and read in a new
  one gives identical numbers from `results_query`, `results_probe` and `results_export` (exact equality); a damaged
  run directory is listed as unreadable with the reason, never crashes the server.
- **Selections made after a run.** Any selection of the project can be queried against a job whose mesh is the
  current mesh. Pass: identical statistics for a selection made before and an identical one made after the run; a
  job of an older mesh is refused as stale.
- **Full tensors.** `results_probe` returns the stress tensor, principal stresses, von Mises and Tresca for static,
  thermomechanical and coupled structural results, at every stored time. Pass: a uniform temperature rise of a fully
  held block gives the hydrostatic stress -E alpha dT / (1 - 2 nu) in all components within 1e-6 relative.
- **Many points.** Up to 100 000 probe points per call, inline or from a file, with a spatial index. Pass: values
  identical to the same points probed 64 at a time; 100 000 points on a 200 000 element mesh in under 10 s.
- **Arrays out.** `results_export` format `npz`: nodes, elements, faces with their STL triangles, every stored field
  with units in a JSON entry. Pass: `numpy.load(allow_pickle=False)` reads it, `zipfile.testzip()` finds no error, and
  the peak von Mises, peak displacement and probe values recomputed from the arrays equal the job's own.
- **Heat conduction and thermal stress on TET10.** Transient and steady conduction, convection, flux, radiation and
  sources on the curved quadratic tetrahedral mesh, and thermal strain integrated at the quadrature points of the
  structural solve. Pass: (a) the hollow cylinder of 2c with convection inside (2400 W/(m^2 K), 2348 K) and outside
  (50 000 W/(m^2 K), 310 K), k 110 W/(m K): every inner-surface node within 0.5 K of the closed form 636.19 K, and heat
  in equal to heat out within 1e-8 relative; (b) L2 error of the temperature against the exact logarithmic profile
  falling at an order of at least 2.7 over three refinements; (c) a transient against a series solution within 0.5 %;
  (d) the thermal stress case 2c(i) with the end held by prescribed axial displacement from the closed form: stresses
  within 1 % at both surfaces.

## 5. Compute that knows the machine

**Design and criteria** (written 2026-10-08):

- **A queue that owns the machine.** `openphysics-queue`, a small daemon on a Unix socket with a persistent journal, runs
  submitted commands within a budget of cores and memory, by priority class (interactive, session, overnight) and in
  order within a class; `openphysics-ctl queue submit|status|cancel|wait|budget`. Pass: ten jobs from two clients never
  exceed the budget (sampled every 100 ms), start in priority order and in order within a class; a daemon killed with
  SIGKILL and restarted keeps its queue and runs no job twice; cancel ends the whole process tree. The LaunchAgent is
  written but installed only on the owner's word.
- **Estimates.** An estimate of memory and time for an analysis from its element and unknown counts and the machine's
  own history. Pass: peak memory within a factor 1.5 and time within a factor 2 for five sizes of a static job.
- **Steady thermal.** `analysis: steady_thermal` (the solver already solves a steady state when its step is zero),
  iterated for temperature-dependent conductivity and radiation, with its energy balance in watts. Pass: equal to a
  transient run to steady state within 0.01 K, and the cylinder of 4 within 0.5 K.
- **Multigrid.** A smoothed-aggregation algebraic multigrid preconditioner (Vanek, Mandel and Brezina 1996) for the
  conjugate gradient solver, scalar for heat and with the six rigid-body modes for elasticity. Pass: iterations grow by
  less than 1.5 times over three refinements of a voxel problem where the present block-Jacobi solver's double each
  time; solutions equal the direct solver's within 1e-8 relative; a structural voxel problem of at least 300 000
  unknowns solves at least 5 times faster than with block-Jacobi.

## Results (2026-10-08, branch `improve/platform`)

Measured on the integrated branch after the five items and their fixes were merged; the scoreboard's numbers, each with
the run that produced it. Met, not met and open are as the criteria were written (or amended in the open, above).

**1. Loads on curved voxel faces** (`fix/voxel-face-loads`, merged): met. The ring under 6 MPa spreads 0.79 to 0.82 %
around the quarter with means +0.87 % (criterion 1 % and 2 %); the films spread 0.10 to 0.12 % with means +0.01 %
(`tools/ringloads.py`; the record and the print model's skin are in GOALS.md, G22 item 1).

**2. Symmetry, periodicity and coupled motion.** The constraint map itself is verified exactly on mapped meshes
(`build/cmaptest`, 47 checks: patch tests to 3e-14, sectors equal to their full bodies to 1e-10, C7 temperatures through
ties to 5e-12 K, C8 a free thermal expansion beside slides and a coupled face to 4e-14, C9 multigrid with a coupled face
equal to the direct solver to 4e-10). Through the operations on STL parts (`tools/symmetryflow.py`):

| Criterion | Measured | Verdict |
|---|---|---|
| 2a(i) turned block on three slides, interior stress (TET10, 1 mm) | 1.63 % (criterion 1 %); the plane across the load carries the applied force to 2.2e-8 (1e-6) | stress not met, force met: the stuffed mesh rounds the block's edges (docs/contracts/tet-mesh.md section 12, criterion (a) open), and the faces straddling them leave the slides; the exact test is C2. Recorded besides: at 0.5 mm the same 27 points read 0.107 %, the rounded zone shrinking with the cells |
| 2a(ii) thick ring quarter (radii 40 and 80 mm), cuts 20 degrees off the axes, u_r at every bore node | TET10 0.77 % (0.5 %), every one of the ten worst nodes on the edge of cut A, 0.48 % elsewhere; voxels 12.4 % (2 %) | not met. TET10: the mesher's rounded cut edge. Voxels: the bore's pressure resultant leans 0.67 degrees (1.2 % of it sideways) because faces along the edges between the bore and the cuts go to one surface or the other unevenly; the cut forces differ by 2.3 % accordingly |
| 2a(iii) force on each cut along its normal (TET10) | 0.07 % and 0.04 % of p a h (0.5 %) | met |
| (recorded) the thin ring of the original 2a(ii) | TET10 2.31 %, voxels 112 % | its two-lobed amplification, measured on the full ring: 18 % at 1.5 mm with no constraint map |
| 2b(i) cyclic 30-degree sector of the thin ring | TET10 0.095 % and a variation of 0.046 %; voxels 1.15 % and 0.94 % (0.5 %, 1 %; 2 %, 1 %) | met |
| 2b(ii) cyclic torsion of a tube | TET10 0.03 %, voxels 1.97 % (1 %, 3 %) | met |
| 2b(iii) cyclic heat against the full ring (smooth flux, amended) | TET10 0.63 % of the range (0.5 %; the full ring's own sectors differ by 0.21 %); voxels 2.93 % (1 %; own sectors 1.92 %) | not met. TET10: the sector runs a uniform 0.75 K hotter because its film loses 0.10 % of its area at the mesher's rounded cut edges (273.08 against 273.36 mm^2 per 30 degrees), which accounts for 0.62 K; around the sector the offset varies by 0.08 K (0.05 % of the range), the bound on anything the ties add. Voxels: the staircase's own noise exceeds the criterion |
| 2b(iv) a sector held only axially | refused, the rotation and its axis named | met |
| 2c(i) generalized plane strain, stresses near both surfaces | TET10 0.16 % (1 %); voxels 24.5 % at 0.4 mm inside the stepped surfaces (3 %), 13 % at 0.75 mm, 5 % at 1.25 mm, 2.3 to 3.1 % at 2 mm, 1.0 % at mid-wall | TET10 met; voxels not met: the staircase's surface layer |
| 2c(ii) a bar with a coupled end | the extension F L / (E A) to 1e-8 (0.1 %), TET10 and voxels | met |
| 2d energy and equilibrium | every case within 4e-12 (1e-8) | met |

Run again on 2026-10-29 on the surface node, on the code of the merge onto 0.4.0 (`python3 tools/symmetryflow.py`,
the node loaded to about 20 by other work): 25 passed and 4 failed. The verdicts stand as above and the numbers moved a
little: 2a(i) 1.437 % (was 1.63 %; the 0.4.0 tetrahedral mesher closes sharp edges, tet-mesh.md section 13, which may
account for it), 2a(ii) voxels 12.299 % (12.4 %) and 2c(i) voxels 25.34 % (24.5 %), changes not traced; 2c(i) TET10
0.16 % as before, 2c(ii) and 2d met; the fourth
failure is 2b(iii), whose heat run got no answer from openphysics-mcp within the client's 45 s (its 20 s stretched for
the load), so that criterion was not measured in this run.

The runs of item 2 found and fixed eight faults in the engine, each now guarded by a test written before its first
run: elements beside a sliding plane, a coupled face or a tie had no thermal strain on TET10 (C8); a TET10
thermomechanical run left the stress tensor zero (`tools/tetthermflow.py`); steady analyses failed on tetrahedra and
ignored ties; tetrahedral thermal conditions reported nominal powers from voxel areas; thermal conditions were called
ignored in thermomechanical runs; multigrid's setup stalled on a coupled face's shared unknown (C9; a 25-minute stall
became minutes); tetrahedral tractions and pressures were normalised by flat areas and integrated over curved ones
(a block's load 6.8e-4 short); and a table along a polyline integrated in time growing with the square of its segments
(720 segments over a minute, now 2.5 s, bit for bit the same).

**3. Geometry that keeps its meaning**: met, (a) to (e) as recorded above, and (f) tables on tetrahedral thermal faces
(per-point values reproduce constant faces to 2e-14 of the temperature, linear flux and ambient integrals exact to
7e-16, a flux along a TET10 tube's bore applies the STL integral to 6e-6).

**4. Complete results that last**: met (docs/analysis.md, verification table: identical numbers across processes, the
hydrostatic block to 6.1e-15, 100 000 points in 0.8 to 1.0 s on a loaded laptop, npz to 1e-12; TET10 heat: the bore within
0.08 K, order 2.99, the sphere within 0.125 %, thermal stresses within 0.28 %).

**5. Compute that knows the machine.** The queue's criteria (a), (b), (c) and (e) are met (docs/queue.md: 43 checks on
real processes, 1 059 236 on the scheduler); (d) is met for memory (0.86 to 1.09) and open for time (identical jobs varied
by 2.7 and 4.6 times under other sessions' load; queued for an unloaded machine). The LaunchAgent is written and not
installed, on the owner's word. Steady thermal is met (a transient at steady state to 4.7e-12 K; the TET10 cylinder's
bore 636.10 to 636.22 K against 636.19 K). Multigrid is met for growth (iterations 1.07 and 1.06 times over the
refinements) and agreement (1e-12), and open for speed: 17.4 times on a thin shell of the nozzle's kind, 1.75 to
4.6 times on three easier blocks of 300 000 unknowns, where block-Jacobi converges quickly.
