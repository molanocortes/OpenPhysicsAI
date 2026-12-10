# From a nozzle contour to thrust, and from the flow to the wall loads

Two steps between the exact CAD part of a nozzle and its structural analysis, for an agent driving the lab over MCP.
Up: [docs/lab/README.md](README.md) · solver: [gas.md](gas.md) · code: [tools/nozzle_flow.py](../../tools/nozzle_flow.py) ·
checks: [tools/nozzleflowtest.py](../../tools/nozzleflowtest.py) · structure side: [docs/analysis.md](../analysis.md)

## The two tools

`openphysics-mcp --lab REPO --lab-results DIR` lists them beside `lab_run` and `cad_part`; both run
`tools/nozzle_flow.py`, which also works from a shell (`python3 tools/nozzle_flow.py flow REQUEST.json OUTDIR`, the record
on its last line).

Files: `nozzle_flow` keeps its request and result under `LAB_RESULTS/nozzle_flow/NAME/` (apart from `nozzle_design`'s
`nozzle/NAME/`, so a design and its flow may share a name); every `nozzle_wall_loads` call gets a folder of its own,
`LAB_RESULTS/nozzle_wall_loads/STAMP-PID-N/`, so no call overwrites another's request (2026-10-29).

**`nozzle_flow`** takes the nozzle's inner contour `contour_mm` `[[axial, radius], ...]` (the list `cad_part`'s
`revolve_profile_shell` takes, so one list makes the part and its flow; the first point is the inlet, the last the exit,
the smallest radius the throat), the gas (`air` or `nitrogen`), the reservoir's total `p0_Pa` and `T0_K`, the room's
`pa_Pa` (and `Ta_K`, the reservoir's T0 when not given, said in the answer), a `level` (0 fast, 1 finer) and the room's
size in exit radii. It writes an axisymmetric scenario of the lab's gas solver ([gas.md](gas.md): Euler, block AMR, cut
cells) and runs it with `build/labrun`:

- the reservoir side at the inlet (total pressure and temperature, subsonic inflow), the nozzle's wall as a cut-cell
  body (the inner contour, a lip face at the exit, a cylinder at the lip's top back to a plate near the inlet), the
  room behind ambient sides at the top and past the exit, the axis below;
- a quasi-one-dimensional start inside the nozzle (`initial_profile`), the room at rest;
- measurements averaged over the last part of the run ([gas_measure.h](../../src/lab/gas/gas_measure.h)): mass flow and
  momentum through the inlet, the throat, the exit plane (below the exit radius) and a plane downstream; the inner wall's
  pressure force in a box round it; wall probes one cell off the wall.

Level 0 has 24 cells per throat radius (`cells_per_throat_radius`), level 1 refines once at walls and gradients. Run
times, measured on 2026-10-29 on the surface node under load 15 to 19 on 8 threads: 3 to 5 minutes at level 0 (300 s
in `nozzleflowtest` M1; 8 minutes for two contours in the cold-gas campaign) and tens of minutes at level 1; not timed
on an idle machine. A client of `nozzle_flow` needs a timeout of at least 10 minutes; the tool stops a run at
`wall_limit_s` (default 540 s), and `run: false` answers the scenario for `lab_run`, which runs in the background.

It answers:

| key | meaning |
|---|---|
| `mdot_kg_s` | the throat plane's mass flow (also `mdot_planes_kg_s` at the inlet, throat and exit: their spread shows how steady the run is) |
| `Cd` | `mdot_kg_s` over the isentropic choked mass flow at the smallest radius; `throat.hall_cd` gives Hall's transonic value for the wall curvature measured at the throat |
| `thrust_N` | by the walls (inlet momentum flux minus the inner wall's axial pressure force) and by the exit plane (its momentum flux, `rho u^2 + p - pa`); full revolution, positive against the exhaust |
| `Cf`, `Cf_exit_plane` | the two thrusts over p0 At |
| `exit_plane` | the stream-thrust mean Mach number and static pressure of the exit plane: the uniform stream with its mass flow, momentum flux and total enthalpy (Heiser and Pratt 1994, 4.3), not an area mean |
| `quasi_1d` | the one-dimensional exit Mach number, pressure and Cf of the area ratio, for comparison |
| `lab` | the .lab result (`lab_render` draws it, `lab_probe` reads it) and its measurement file |
| `wall_pressure_table` | `[[x_mm, p_Pa], ...]` along the inner wall from the inlet to the exit; where the first or last probe falls short of an end, the end holds its value (`wall_table_ends_held_mm`), so that a boundary table built from it covers the whole wall |

**`nozzle_wall_loads`** turns `wall_pressure_table` into conditions for `boundary_apply` on the inner wall's selection
(`{"tag": "inner_wall"}` for a `revolve_profile_shell` part imported with its tag sidecar, [docs/cad.md](../cad.md)):

- a `pressure` tabulated along the part's axis (`along`, by default `{"axis": "z", "frame": "body"}`, the axis
  `revolve_profile_shell` builds round), the table's x and p passed on unchanged, in Pa; `gauge: "relative_to_pa"`
  subtracts the room's pressure when the part's outside sits in the room;
- `scale` (k above 0, default 1; the proof factor, say) multiplies the pressure above the room's, so that the table's
  values become `pa_Pa + k (p - pa_Pa)`, or `k (p - pa_Pa)` with `gauge: "relative_to_pa"`; `pa_Pa` is required when k is
  not 1, the answer gives the `scale` applied, and the `heat` model keeps the unscaled flow (checked by
  `tools/nozzleflowtest.py quick`, W1 to W4);
- with `heat` (`gas`, `p0_Pa`, `T0_K`, `contour_mm`, `wall_temperature_K`, optionally the measured `mdot_kg_s`), a
  `convection` whose coefficient is Bartz's (J. Jet Propulsion 27, 1957: transport at the total temperature by
  Sutherland's law with White's constants, his sigma for the wall temperature, the throat's wall curvature from the
  contour, c* from the mass flow) and whose ambient is the adiabatic-wall temperature T + Pr^(1/3) (T0 - T), the local
  Mach number from the wall pressure by the isentrope (the rules of
  [src/lab/propulsion/regen.c](../../src/lab/propulsion/regen.c)).

Boundary tables are never extrapolated ([docs/analysis.md](../analysis.md)): the selection must lie within the table's
range along `along`.

## Passing the contour and the wall table by name (2026-11-07)

Every hand-off of the nozzle chain asked the agent to type a long list again: `nozzle_design`'s contour into
`nozzle_flow`'s `contour_mm` and into `cad_part`'s `revolve_profile_shell`, and `nozzle_flow`'s 200-row
`wall_pressure_table` into `nozzle_wall_loads`, every design iteration, as output tokens that invite rounding and
truncation. The files are on disk already, so the tools take them by name (package mcp-agent-tools, survey candidate
agent-experience-nozzle-chain-by-reference, with the skeptic's corrections). Decided before the first run:

- `nozzle_flow` takes `design: NAME` in place of `contour_mm`: the server reads `<lab results>/nozzle/NAME/design.json`
  (what `nozzle_design` keeps) and writes its `contour.points_mm` as `contour_mm` into the request it runs, so the run
  is the run of the literal call; the answer adds `contour_from {design, path, sha256}`. Exactly one of the two is given.
- `nozzle_flow` keeps its last answer as `<lab results>/nozzle_flow/NAME/record.json`, written when the answer holds a
  `wall_pressure_table` (a run, not `run: false`), whether the call waited or ran in the background; a new call of that
  name removes it before it starts, so a record never outlives the run it describes.
- `nozzle_wall_loads` takes `flow: NAME` in place of `wall_pressure_table`, the table of that `record.json`; the answer
  adds `table_from {flow, path, sha256}`. Exactly one of the two is given.
- `nozzle_wall_loads` takes `apply: true`: each condition of its answer is then sent to `boundary_apply` through the
  same engine, and an open campaign records the wall-loads call and then each `boundary_apply` as a call of its own;
  the answer adds `applied: [{name, ok, revision or error}]`, stopping at the first refusal.
- In `cad_part`, a `revolve_profile_shell` feature takes `contour_from: {nozzle_design: NAME}` in place of
  `contour_mm`: the `contour_mm` of the design's ready `revolve_profile_shell` feature, and its `contour_curve` and
  `start_tangent` where the feature gives none; the model the server writes holds the literal values, and the answer
  adds `contour_from: [{feature, design, path, sha256}]`. `nozzle_design`'s answer is unchanged (its D checks and the
  drivers read it).
- A name whose run is still computing in the background is refused `BUSY`; a name with no file `NOT_FOUND`, the message
  listing the names that have one. Literal inputs work as before. A reused name could hand on a stale file: the
  path and SHA-256 echoed in every answer (and recorded by a campaign) make that visible.

Criteria, written 2026-11-07 before the first run (`tools/mcplabtest.py`, R1 to R5; no flow solve, the Mac):

- **R1** after `nozzle_design D` (the conical design of the test's L7), `nozzle_flow {name: A, design: D, gas, p0_Pa,
  T0_K, pa_Pa, run: false}` writes a scenario file byte for byte the one `nozzle_flow {name: B, contour_mm: D's
  design.json contour.points_mm, the same keys, run: false}` writes, the two answers' `scenario` are equal, and A's
  `contour_from` names D's design.json with its SHA-256.
- **R2** on a stub lab whose `tools/nozzle_flow.py` prints a fixed flow record with a 200-row `wall_pressure_table`
  for a run and hands everything else to the real script: `nozzle_flow F` writes `record.json` equal to its answer's
  value; `nozzle_wall_loads {flow: F, selection, pa_Pa, scale: 1.5}` answers the same `boundary_conditions` as the call
  with F's table given literally, and `table_from` names that record.json with its SHA-256; a later `nozzle_flow F`
  with `run: false` leaves no record.json.
- **R3** in an embedded project (a 30 x 20 x 10 mm box imported in mm, a selection of its +z face),
  `nozzle_wall_loads {flow: F, selection, along: {axis: z, frame: body}, apply: true}` answers `applied` with one ok
  entry per condition, `boundary_list` then lists exactly those conditions, and the open campaign holds the
  `nozzle_wall_loads` event followed by one `boundary_apply` call event per condition.
- **R4** refused, and no folder made: `nozzle_flow` with both `design` and `contour_mm`, and with neither; a design name
  with no design.json (`NOT_FOUND`, naming D among the designs there); `nozzle_wall_loads` with both `flow` and
  `wall_pressure_table`, with neither, and with a flow name with no record.json (`NOT_FOUND`, naming F); `cad_part` with
  `contour_from` naming no design (`NOT_FOUND`) and with both `contour_from` and `contour_mm` (`INVALID_ARGUMENT`); and
  `nozzle_wall_loads {flow: G}` while G's `nozzle_flow` runs in the background on the stub lab (`BUSY`). And on the stub
  lab, whose `build/openphysics-cad` prints a fixed record, `cad_part` with `contour_from {nozzle_design: D}` writes a
  model.json byte for byte the one of `cad_part` with D's ready feature copied literally (`contour_mm`,
  `contour_curve`, `start_tangent` when D has one) and the same other keys, and its `contour_from` names D's
  design.json with its SHA-256.
- **R5** the characters of the compact JSON arguments an agent writes, by name against literally: `nozzle_flow` and
  `cad_part`'s model on D, `nozzle_wall_loads` on F's 200-row table. Each by-name request is at most a quarter of the
  literal one; the six numbers are printed and recorded here.

Amendment of 2026-11-08, to R1 (and so to the D of R4 and R5), after its first run on 2026-11-07: D is L7's conical design
with the convergent of [nozzle-design.md](nozzle-design.md)'s example, `convergent {contraction_area_ratio: 9,
half_angle_deg: 30}`. Without a convergent the contour starts at the throat, and `tools/nozzle_flow.py` refuses it ("its
smallest radius (the throat) must lie between the inlet and the exit") whether it comes by name or literally, so the
first run wrote no scenario for either call and R1 could not be met by any implementation. Nothing else in R1 to R5
changed. The same first run failed R3 on the test's own slice of the event list (it compared one event too few); that
was a fault of the test, mended, and R3's words are unchanged.

Results, on the development Mac at background priority (no flow solve: a stub flow script for the runs, the real
`tools/nozzle_flow.py` for `run: false` and the real `build/propulsion` for the designs):

- First run, 2026-11-07: R2, R4 and R5 met; R1 failed (no scenario written by either call, see the amendment) and R3
  failed on the test's slice. R5 on the divergent-only D: `nozzle_flow` 109 characters by name against 909 literally,
  `cad_part` 160 against 983, `nozzle_wall_loads` 62 against 5 048.
- 2026-11-08, after the amendment: `python3 tools/mcplabtest.py` 52 passed, 0 failed in 27.5 s, R1 to R5 met. R1: the
  scenario file by name is byte for byte the literal call's and `contour_from` names D's design.json with its SHA-256.
  R3: one condition applied (`applied` one ok entry), `boundary_list` lists exactly it, and the campaign holds
  `nozzle_wall_loads` then one `boundary_apply`. R5 on D with its convergent (44 contour points): `nozzle_flow` 109
  characters by name against 1 789 literally (0.061), `cad_part` 160 against 1 899 (0.084), `nozzle_wall_loads` 62
  against 5 048 (0.012), every one within the quarter. An agent writes about 8 400 characters fewer for one pass of the
  chain, every design iteration.

## What it does not do

Inviscid flow: no boundary layer, so no viscous loss in Cd beyond the transonic one, no separation in an overexpanded
nozzle (the Euler jet's shocks stand where an inviscid flow puts them), no wall heating from the flow itself (the heat
condition is a correlation, not computed). Calorically perfect gas, gamma 1.4. Axisymmetric only. Bartz's correlation
was made for rocket chambers; for a cold-gas nozzle it is an estimate of the order of magnitude (with a cold gas the
heat a wall takes is small, and the adiabatic-wall temperature is below T0).

## Checks (`tools/nozzleflowtest.py`, criteria written 2026-10-29 before the first run)

The flow case is a conical nozzle in air: throat radius 10 mm, circular-arc throat of wall radius 2 throat radii,
30 degree convergence from the inlet at -16 mm, 15 degree divergence to area ratio 4.2346 (design Mach number 3),
p0 1 MPa, T0 300 K, pa the design exit pressure 27 224 Pa.

| check | criterion | result |
|---|---|---|
| F1 discharge coefficient | level 1 within 0.2 % of Hall's 0.99618 (Hall 1962, Kliegel and Levine 1969) and within 0.1 % of this solver's earlier level-1 record on this nozzle (0.99674); level 0 within 0.5 % of Hall's | level 1: 0.99527, 0.092 % below Hall's (pass) and 0.148 % below the earlier record (FAIL); level 0: 0.99560, 0.058 % below Hall's (pass) |
| F2 mass flow through inlet, throat and exit | spread under 0.2 % (level 1), 0.5 % (level 0) | FAIL at both levels: level 1 inlet 0.73105, throat 0.72958, exit 0.72905 kg/s (0.275 %); level 0 0.73195, 0.72982, 0.72379 kg/s (1.12 %). Level 0 rerun 2026-11-04 after the plane-flux clip's correction (below): 0.73195, 0.72982, 0.72844 kg/s (0.481 %), pass |
| F3 thrust by the walls against the exit plane | within 0.5 % (level 1), 1 % (level 0) | level 1: 446.594 N and 446.704 N (0.025 %); level 0: 447.494 N and 443.509 N (0.90 %); pass. Level 0 rerun 2026-11-04: 447.494 N and 446.190 N (0.292 %), pass |
| F4 Cf against Cd lambda Cf_ideal (lambda = (1 + cos 15 deg) / 2, Malina 1940) | within 1 % (level 1), 1.5 % (level 0) | level 1: 1.42155 against 1.42103 (+0.037 %); level 0: 1.42442 against 1.42151 (+0.205 %); pass |
| F5 the wall table | covers inlet to exit, x increasing, at least 150 rows, every p between pa / 2 and p0 | 202 rows (level 1) and 201 (level 0), -16 to 42.111 mm, 27 080 to 998 389 Pa (one range written for both levels on 2026-10-29, its level not recorded); pass. Level 0 rerun 2026-11-04: 201 rows, -16 to 42.111 mm, 26 087 to 994 057 Pa, pass. The wall probes do not use the plane-flux clip and the rerun's flow equals the node's level-0 flow in every other recorded digit, so the 2026-10-29 range is most likely level 1's; unverified until the node's log can be read (the node is offline, 2026-11-05) |
| M1 the MCP tools | listed with `--lab`; `run: false` answers the scenario without running; a contour whose smallest radius is at an end is refused; level 0 runs through `nozzle_flow` itself | pass (level 0 through the tool: 300 s on the loaded node) |
| S1 Lame (TET10) | a thick ring sector (radii 20 and 30 mm, 45 degrees, frictionless cuts and base) under a two-point pressure table of 10 MPa: bore hoop stress within 2 % of p (b^2 + a^2) / (b^2 - a^2); the wall's mean hoop stress within 0.5 % of p a / t; bore radial displacement within 0.5 % of Lame's at every bore node | bore hoop 25.929, 25.867, 26.188 MPa (worst 0.72 %); mean hoop 19.985 MPa (-0.074 %); displacement within 0.057 % at 1222 nodes; 19 797 TET10; pass |
| S2 thin-wall hoop stress (TET10) | a tube sector (radii 20 and 22 mm, 60 mm long) under a pressure rising linearly from 4 to 12 MPa along z: the wall's mean hoop stress at z = 25, 30, 35 mm within 1 % of the local p(z) a / t | +0.030 %, +0.042 %, -0.003 % (28 313 TET10); pass |
| S3 the hand-off | the level-0 flow's wall table through `nozzle_wall_loads` and `boundary_apply` on the inner wall of the nozzle's own revolved wall: `boundary_list`'s table equal to the flow table at every point; the axial resultant within 0.5 % of `nozzle_wall_loads`' own; Bartz coefficients positive and adiabatic-wall temperatures between the static and the total temperature | 201 points identical; resultant 364.974 N against 365.213 N (0.065 %); h 606 to 3574 W/(m^2 K), T_aw 278.8 to 299.9 K; the convection condition accepted by boundary_apply; pass |

Run 2026-10-29 on the surface compute node (Linux, clang, load 15 to 19 on 8 threads from other work): level 0 and
the structure 17 of 18 passed, level 1 4 of 6 (794 s). The exit Mach number by stream-thrust averaging was 2.808 at
level 1 and 2.816 at level 0 (quasi-one-dimensional 3.000; recorded, not a criterion: the conical exit flow is not
uniform), its pressure 30 145 and 29 797 Pa.

**The failures, as measured, criteria unchanged.** F2: the three planes' mass flows differ by more than allowed, at
level 0 mostly through the exit plane (0.83 % below the throat; that plane lies on the lip's face, where the cut cells
of the lip meet the plane's radius limit, a likely but unproven cause), at level 1 mostly through the inlet (0.20 % above
the throat, as if the converging part were still filling in the averaging window from 0.50 ms). F1's second half: at
level 1 Cd is 0.148 % below the earlier record of 0.99674 on this nozzle, made with outflow sides and a room bounded
by a sloped outer wall instead of ambient sides and a plate; it lies 0.092 % from Hall's value where the earlier one
lay 0.056 % above it. Not yet done: a longer averaging window and a plane inside the exit, to tell the measurement from
the flow.

Run: `make build/labrun openphysics-mcp`, then `python3 tools/nozzleflowtest.py` (level 0, the MCP tools and the
structure; `quick` runs only the scale checks W1 to W4, in seconds) and `python3 tools/nozzleflowtest.py level1 OUTDIR` (detached: tens of minutes on a loaded machine). `python3 tools/nozzleflowtest.py level0 OUTDIR` runs F1 to F5
at level 0 through `tools/nozzle_flow.py` alone (no MCP, no structure; wall limit 7200 s), for a detached rerun on a slow
machine.

## The plane-flux clip, corrected 2026-11-04

**What was wrong.** The exit plane measures the mass flow and momentum flux through x = x_e below y_max = r_e
(`gas_plane_flux_below`, [gas.h](../../src/lab/gas/gas.h)). The plane is the face of each leaf nearest x_e, up to half a
cell inside the exit. A face carries flow only through its open part (cut by the wall), but where a row straddled y_max
the code multiplied that open part by the fraction of the WHOLE row below y_max, as if the face were fully open. On this
nozzle at level 0 (cells of 10/24 mm from x = -16 mm, x_e = 42.111 mm, 139.47 cells) the plane snaps to the face at
41.917 mm, and r_e = 20.578 mm lies in row 49 (20.417 to 20.833 mm). The solver's face is open where the level set (the
signed distance to the body polygon) is positive, taken linearly between its values at the face's two ends, as
`block_geometry` builds the open areas: +0.1056 mm at 20.417 mm and -0.1943 mm at 20.833 mm, where the nearest surface
is the lip's face at x_e, 0.194 mm downstream, not the 15 degree wall (0.297 mm away). The open part therefore ends at
20.417 + 0.352 x 0.4167 = 20.563 mm, above the geometric wall's 20.526 mm at this x, and its area, 0.5 (20.563^2 -
20.417^2) = 3.007 mm^2 per radian, was scaled by (20.578^2 - 20.417^2) / (20.833^2 - 20.417^2) = 0.385 although none of
it lies above r_e. That drops 1.849 of the plane's 211.43 mm^2 per radian below r_e from the exit's mass flow and
momentum flux: the corrected plane has 0.88 % more open area than the old one counted (211.43 against 209.58 mm^2 per
radian). (Corrected 2026-11-05 after review. The first version of this paragraph, written 2026-11-04, and the message of
commit b6ff504 took the open part from the geometric wall at r = 20.526 mm: 2.238 mm^2 per radian, a drop of 1.376 of
210.66 mm^2 per radian, 0.65 %. The figures above come from the level set of the scenario the level-0 rerun wrote,
`cone_l0.json` from `tools/nozzleflowtest.py level0`, evaluated with `body_phi` and `edge_open` as `src/lab/gas/gas.c`
has them, reproduced twice, independently, in Python, to the same digits.) At level 1 the plane snaps to the face at
42.125 mm, past the lip, which is fully open (the level set +0.160 and +0.014 mm at the ends of the row that holds r_e),
and the old formula was right there. The inlet plane (the whole plane) and the throat plane (y_max half a lip above the
wall, in the solid) are not touched.

**The correction.** A face that straddles y_max now takes its open interval [y0, y1] from the same level set at its
two ends that built its open area, clips it at y_max and counts 0.5 (min(y1, y_max)^2 - y0^2) per radian
(min(y1, y_max) - y0 planar), nothing when y0 >= y_max. Faces wholly below y_max are untouched (bit for bit), and a fully
open face gives the old formula's value to round-off. Verified by G14 of [tools/gastest.c](../../tools/gastest.c)
([gas.md](gas.md)): a pipe, an annulus and fully open rows against their exact open areas to 1e-12; it failed on the
code before the correction (the pipe's wall row clipped at R + 0.4 dx: 1.78 % too little).

**Records measured before the correction** (kept as they were, not re-asserted): the level-0 F2, F3 and F4 numbers of
the 2026-10-29 table above (exit 0.72379 kg/s, exit-plane thrust 443.509 N); the flagship campaign's exit-plane thrusts
9.948 N (bell80) and 9.956 N (cone12) and its mass-flow spreads 1.23 % and 0.97 %
([docs/agent-pipeline.md](../agent-pipeline.md), section 6), whose own contours were not rechecked here; and the planes
of the paused, held-back nozzle study G19 (not in the public tree: an exit plane at y_max = the lip's radius, and planes
half a millimetre to a millimetre above the lip and the cowl), with its check S2 among them (the smooth nozzle's wall
thrust against its exit-plane momentum, 0.36 % at level 2). Added
2026-11-05: the same holds for every other record made before 2026-11-04 from a gas scenario whose
`measure.planes_y_max_m` is above zero, among them the reruns, sweeps, flow passes and lip-plane mass flows of that
held-back study. Whether each moves depends on
where its y_max falls in its row relative to the wall there, so none is assumed to shift by the same amount: each holds
until it is rerun. The level-1 records (F1 to F5) are unchanged by construction: their exit face is fully open, which
G14 (d) checks to 1e-14.

**Expected, not promised, at level 0:** the exit's mass flow about 0.65 % higher (if the wall row carries the mean flux
per area), F2's spread about 0.47 % against 0.5 %, the F3 gap about 0.25 %; the remaining difference also comes from
the two-cell average of states across the plane, which this correction does not change. The rerun with F1 to F5
unchanged: see below.

(Note of 2026-11-05: the expectation above is kept as it was written before the rerun, but it was derived from the
geometric wall's 0.65 %. From the level set's open interval, which the solver and the corrected clip use, the plane
gains 0.88 % of open area, and the same assumption would have given an exit mass flow about 0.88 % higher, F2's
spread about 0.29 % and the F3 gap about 0.02 %.)

**The level-0 rerun, 2026-11-04** (`python3 tools/nozzleflowtest.py level0 OUT`, this Mac at background priority on its
efficiency cores, 189 s of wall time for the flow; F1 to F5 as written on 2026-10-29): 5 of 5 pass. The flow is the same
as on the node: Cd 0.99560, inlet 0.73195 and throat 0.72982 kg/s, thrust by the walls 447.494 N and Cf 1.42442, each
equal to the 2026-10-29 record to every digit printed there. The exit plane moved in the direction the correction says:
its mass flow 0.72379 to 0.72844 kg/s (+0.643 %), F2's spread 1.12 % to 0.481 % (limit 0.5 %, now a pass), its thrust
443.509 to 446.190 N (+0.605 %), F3's gap 0.90 % to 0.292 %; F4 does not use the exit plane and is unchanged (+0.205 %).
The rise is smaller than the 0.88 % of open area the wall row gained: with the flow unchanged, the wall row's two-cell
average carries about 73 % of the plane's mean mass flux per area (0.643 % times 209.58 / 1.849) and about 69 % of its
mean momentum flux, so the expectation's assumption (the mean flux per area in the wall row) does not hold there, and
its 0.65 % lay close to the measured rise only by coincidence (corrected 2026-11-05; the first version of this paragraph
called +0.643 % a match for the expected 0.65 %). Why the wall row carries less was not investigated. The exit's
stream-thrust mean Mach number is now 2.805 and its pressure 30 172 Pa (2.816 and 29 797 Pa before; level 1 2.808 and 30
145 Pa). F5's table: 201 rows, -16 to 42.111 mm, 26 087 to 994 057 Pa (the wall probes do not use the clip; the single
range of the 2026-10-29 table above was written for both levels, see F5's row). So most of the level-0 F2 failure of
2026-10-29 was the instrument, not the flow. What remains at level 0: the inlet 0.29 % above the throat and the exit
0.19 % below it, not investigated here (the two-cell average of states across a plane, and a converging part still
filling in the averaging window, are candidates, not shown); level 1's F2 (the inlet 0.20 % above the throat) and F1's
second half are untouched by this correction and still fail as measured. Level 1 was not rerun: its exit face is fully
open, where the corrected clip gives the old value to round-off (G14 (d)), and the flow itself does not read the
measurement.

