# An agent's guide to the design pipeline: a cold-gas nozzle from brief to compensated print

Up: [AGENTS.md](../AGENTS.md) · every tool of the pipeline on one page: [design-pipeline.md](design-pipeline.md) · the MCP
server: [mcp-clients.md](mcp-clients.md) · the campaign record: [campaign.md](campaign.md)

This page is for an agent (or a person) that is handed a brief such as "design a rocket nozzle to be printed in metal
and tested using cold-gas thrusters" and has to carry it through the MCP tools alone: size the nozzle, draw it exactly,
compute its flow, load it with its own wall pressure at proof, analyse it, go back to the CAD when a result asks for it,
simulate its LPBF print and compensate the distortion, and leave a report in which every number is traced. It was
written from a complete run of that chain on 2026-10-29, driven only through the tools, by a script that is kept in the
repository so that the run can be repeated: [tools/pipeline/coldgas_nozzle.py](../tools/pipeline/coldgas_nozzle.py),
with its brief [examples/pipeline/coldgas_brief.json](../examples/pipeline/coldgas_brief.json).

The brief is a **demonstration requirement**, written to exercise the pipeline, not a customer's data and not a rig of
record: nitrogen from a chamber at 2.0 MPa and 293 K into the room at 101325 Pa, about 10 N, printed by LPBF in IN718
with the engine's sourced inherent strain, a flange to bolt it to the stand, proof at 1.5 times the chamber pressure.
Nothing in this chain is validated by measurement (AGENTS.md rule 4).

## 1. Connect

One server, `openphysics-mcp`, in its design profile (60 tools, 232 363 characters of definitions, measured by
`tools/campaigntest.py` P1 on 2026-10-29; 230 636 before `lpbf_build_run` gained `yield_check`):

```
openphysics-mcp --embedded --workspace RUN/ws --allow-read RUN --allow-write RUN \
    --lab REPO --lab-results RUN/lab --campaigns RUN/campaigns --profile design
```

`RUN` is one folder for everything the run writes. `--embedded` keeps the engine in the server's process: projects
live in `RUN/ws` on disk and a background job (an analysis, a build) runs inside it, so keep the process alive while a
job runs and poll `job_status` with `wait_seconds`. Every answer is `structuredContent` `{"ok", "value"}` or
`{"ok": false, "error": {"code", "message", "hint"}}`; pictures come as MCP image content blocks.

What runs where. `cad_part` and `cad_check` need Open CASCADE, built only on the Mac (`build/openphysics-cad`); the
gas solver, the FEM and the LPBF builds are compute work for a node ([compute-nodes.md](compute-nodes.md)). The same
server binary serves both machines; build it on each (`make openphysics-mcp build/propulsion build/labrun`, and on a
node `python3 tools/remote.py build NODE ...` in its lane).

## 2. The calls, in order, and what each answers

Every call after `campaign_start` is recorded in `RUN/campaigns/ID/events.jsonl` with its stage and iteration. The
state column is that of the capability ([map/states.json](map/states.json)); a number in a `campaign_note` carries
the state `demonstration` whenever its inputs come from a demonstration brief, as here.

| Step | Tool and the arguments that matter | What it answers | State of its numbers |
|---|---|---|---|
| Open the record | `campaign_start {title, brief, root}`; later `{resume: ID, root}` | `id`, `folder` | (record) |
| Size the candidates | `nozzle_design {gas: "N2", p0_Pa, T0_K, pa_Pa, thrust_N, expansion: "optimal", contour: {type: "conical", half_angle_deg} or {type: "bell", length_fraction}, convergent: {contraction_area_ratio, half_angle_deg}}` | `throat_radius_m`, `area_ratio`, `ideal` and `estimated` (`thrust_N`, `Isp_s`, `Cf`, `mdot_kg_s`), `losses` (Hall's Cd, divergence, boundary layer, each with its source), `checks.separation` and `checks.condensation`, `contour.points_mm`, and a ready `revolve_profile_shell` feature | verified (`tools/nozzledesigntest.c`, D12b on record) |
| Note the choice | `campaign_note {text, numbers: {name: {value, unit, state}}, decision, stage, iteration}` | the event | (record) |
| Exact CAD | `cad_part {name, model: {features: [the design's revolve_profile_shell + wall_mm, wall_measured, inlet_flange {outer_radius_mm, thickness_mm, bolts}], result}}` | `files.stl`, `files.step`, `files.tags` (face names for later selections), `files.preview_png`, volumes, `wall_min_mm` | verified (`make test-cad`, Mac) |
| Printability | `cad_check {part: STL, process: "powder_bed_fusion", overhang_deg, min_wall_mm, build_direction}` (the two limits are the process's, never guessed: the brief cites them) | `overhang.area_mm2`, `orientations` (all six), `walls.thinnest_mm` and where, `voids`, `issues`, `files.preview_png` | verified (`make test-cad`) |
| Flow | `nozzle_flow {name, contour_mm, gas: "nitrogen", p0_Pa, T0_K, pa_Pa, level: 0}` (3 to 5 minutes on a loaded node) | `mdot_kg_s`, `Cd`, `thrust_N.walls` and `.exit_plane`, `Cf` and `Cf_exit_plane`, `mdot_planes_kg_s`, `lab` (the .lab file), `wall_pressure_table` [[x_mm, p_Pa]] | verified except F2 (the mass-flow spread over the planes is about 1 %, limit 0.5 %; on record) |
| Flow pictures | `lab_render {result: LAB, field: "mach" or "p"}` (an axisymmetric gas result is drawn `"flat"` by default since 2026-10-29; `"auto"` asked for by name stands the section in a room behind a grey solid) | a PNG, the field's unit and range, the list of fields | verified (`tools/campaigntest.py` L1) |
| Proof structure | `project_create`, `geometry_import {path: STL, units: "mm"}` (the tag sidecar beside the STL is read), `material_assign {body, material: "in718_lpbf", source: "user"}` (answers the yield strength and its source), `selection_create {query: {tag: "inner_wall"}}` and `{tag: "inlet_face"}`, `boundary_apply {kind: "fixed"}` on the face bolted to the stand, `nozzle_wall_loads {wall_pressure_table: the flow's table, scale: the proof factor, selection: "inner_wall", gauge: "relative_to_pa", pa_Pa}` then `boundary_apply` of its pressure condition, `mesh_generate {method: "tet", surface_size, order: 2}`, `analysis_run {analysis: "static_structural"}`, `job_status` | `summary.von_mises.gauss_point_max_mpa`, `.nodal_average_max_mpa`, `.nodal_p99_mpa`, `result_warnings` (`PEAK_STRESS_AT_SUPPORT` when the peak sits on the held face), equilibrium checks | verified (Lame and p a / t through `tools/nozzleflowtest.py`, which `make test` never ran: since 2026-11-04 its full run is `make test-nozzle-flow`, detached, and its proof-scale checks W1 to W4 are `python3 tools/nozzleflowtest.py quick`) |
| Structure pictures | `results_render {job_id, quantity: "von_mises"}`, `"displacement"` | PNG | verified |
| Back to CAD | `cad_part` with the new wall, `cad_check`, then the structure again | as above | as above |
| Print set-up | `project_create`, `geometry_import`, `geometry_place {z_offset: "3 mm", position: [0, 0]}`, `material_assign`, `mesh_generate {method: "voxel", element_size: "0.5 mm"}` | | |
| Supports | `lpbf_supports_generate {supports: {type: "block", rule: "overhang", critical_angle_deg, height_above_plate}, cut, layer_thickness_sim, inherent_strain: {library: ID}}` | support and part elements, volume, contact area, every parameter with its provenance (the defaults are listed as assumed) | verified (docs/contracts/supports.md) |
| The build | `lpbf_build_run {the same, layer_report: true, recoater: {clearance, source}}`, `job_status` | `results.distortion` per state (after the build; after the cut and the support removal), `layer_report`, `recoater` (flagged layers, largest uplift), peak von Mises before and after the cut (over every element, and `_part_` apart from the supports), the Gauss-point peak of the part (`peak_von_mises_gauss_point_part`) apart from the supports' (`_supports`), `YIELD_EXCEEDED` when the part of an elastic build passes the yield (`yield_check: {scope: "all_elements"}` to include the supports) | verified (contract sections 6, 15, 16); the strain is calibrated on another part and never tested blind |
| Named places | `results_probe {job_id, points_mm: [throat, exit], history: true}` (build frame: the STL's frame lifted by `z_offset`) | displacement and von Mises at each point and at every stored time (the report plots the histories) | verified |
| Stress maps | `results_render {quantity: "principal_stress", component: "max" or "min", groups: ["part"]}`, `"displacement"`, `"von_mises"` | PNG | verified |
| Compensation | `lpbf_compensate {the build's settings (the assigned material and `inherent_strain: {library: ID}` as for the build), locations: [{name, point_mm}], compensation: {iterations, alpha, tolerance}}` | per iteration the largest and RMS deviation over the surface and at the named places, `compensated_stl.path` | verified (contract section 17, A1 to C) |
| The report | `python3 tools/campaign/report.py RUN/campaigns/ID`, `dossier.py`, `check.py` | `report/report.md` with its SVG plots, `dossier.png`, and the check that every number is traced | `tools/campaign/check.py` |

Since 2026-11-08 (package mcp-agent-tools; the run recorded here is older and used the literal forms above) an agent
without a shell can do the last row with `campaign_report {campaign?}` (served by `--profile full`, not recorded; it
answers the check's summary and the dossier as a picture, [campaign.md](campaign.md#the-report-through-mcp-campaign_report-2026-11-07)),
and the hand-offs can go by name instead of copying numbers: `nozzle_flow {design: NAME}`, `cad_part` with
`contour_from: {nozzle_design: NAME}` in the `revolve_profile_shell` feature, and `nozzle_wall_loads {flow: NAME,
apply: true}`, which applies the conditions it makes ([lab/nozzle-flow.md](lab/nozzle-flow.md#passing-the-contour-and-the-wall-table-by-name-2026-11-07)).
Each answer names the file it read and its SHA-256, which the campaign records.

## 3. The decisions, as rules of the brief

An agent decides; the script applies the brief's rules to the tools' own numbers, so the same run comes out the same:

- **Which candidates go on**: the two with the highest estimated specific impulse at pa, unless separation or
  condensation is expected. **Which one is built**: the higher thrust coefficient of `nozzle_flow`.
- **A wall the CAD refuses**: a wall measured square to the contour folds round the throat's arc when it is thicker
  than the arc's radius (1.5 throat radii); the refusal says so and advises `"wall_measured": "radial"`, which the
  script then takes and notes.
- **The wall from the structure**: margin = the material's yield strength over the peak von Mises at proof (the
  Gauss-point peak, which the held face's singularity inflates, so the margin is conservative). Below the required
  margin the wall thickens; far above it (the brief's threshold) the wall thins towards the least printable wall.
- **The wall from printability**: a wall that `cad_check` finds thinner than the least printable wall anywhere sets a
  floor (wall times least wall over thinnest, rounded up), which the wall never goes below again. A radial wall is
  thinner square to a 30 degree convergent by cos 30 degrees, which is what this rule caught in the run.

## 4. Resume, and split a run between the Mac and a node

`campaign_start {resume: ID, root}` in a new server goes on with the next `seq`, the last iteration and the last
note's stage. That is how one campaign spans several processes and machines: the script runs `design` and `cad` on the
Mac, copies the run folder to the node, runs the next stage there with the node's server resuming the same campaign,
and copies the record back.

**The run folder no longer has to have the same absolute path on both machines** (2026-10-29, the recorder as of the
commit that made campaigns relocatable). The recorder keeps a file a result names (the STL, the .lab, the result files)
with its SHA-256 and a path relative to the campaign folder, the lab results folder or the workspace, with that root named
once in `campaign.json` (`file_roots`, rewritten by `campaign_start {resume}` on each machine); `report.py` and `check.py`
take `--root NAME=DIR` when the folders sit elsewhere ([campaign.md](campaign.md), "Relocatable paths"). Files outside every
root, and campaigns recorded before, keep their absolute paths. The flagship script was run with the older rule and still
uses `/tmp/opai-coldgas` on both machines: a real folder on the node and, on the Mac, a symbolic link to wherever the files
should live. The Mac only needs the campaign folder and the CAD files back; the projects
(about 90 MB per structural run) and the flow and print results stay on the node, and the report is made there.

```
# once: the node's lane holds this checkout and is built
python3 tools/remote.py --lane LANE sync NODE --untracked
python3 tools/remote.py --lane LANE build NODE openphysics-mcp build/propulsion build/labrun
# the run: design and cad here, flow, structure, print and the report on the node
ln -sfn /path/for/the/files /tmp/opai-coldgas
python3 tools/pipeline/coldgas_nozzle.py --brief examples/pipeline/coldgas_brief.json --run /tmp/opai-coldgas \
    --node NODE --lane LANE
# one stage only (and it resumes the campaign recorded in RUN/state.json)
python3 tools/pipeline/coldgas_nozzle.py --brief ... --run /tmp/opai-coldgas --stages structure --node NODE --lane LANE
```

On one machine that has Open CASCADE and the time for the flow and the builds, leave out `--node`.

## 5. Pictures

Pictures that a result carries as image content (`lab_render`, `results_render`, `view_render`) are saved by the
recorder in `images/` with their SHA-256 and shown by the report. Since 2026-10-29 a picture a result names by its path
in `files.preview_png` (`cad_part`, `cad_check`) is copied there too, so the CAD stage has its pictures in the report, and
so is each picture that `lpbf_compensate`'s summary names in `history[k].render` and `compensated_stl.render`;
the script checks that each copy's SHA-256 equals the file's. `dossier.py` lays the stages out on one sheet.

## 6. The run of 2026-10-29

Run `tools/pipeline/coldgas_nozzle.py --node surface` from the Mac (Open CASCADE) with the flow, the FEM, the LPBF
builds and the report on the `surface` node, one campaign of 146 events and 26 pictures (campaign
`20261029-153202-cold-gas-nozzle-for-a-10-n-nitrogen-thru`, kept outside the repository). `check.py` on it: 613
numbers traced by key, 97 files hashed, **0 failures, 0 untraced**; `dossier.py` drew 66 numbers and 9 pictures on one
sheet. Two earlier runs of the same day found the frictions below and are not the record. Every number is
`demonstration` in the campaign (the brief is), and each comes from a capability whose state is given; none is validated
by measurement. The wall clock: design 22 s and CAD a few seconds on the Mac; the flow 8 minutes for two contours; each
proof analysis under a minute; the print stage 15 minutes (a build 67 s, each compensated build about 260 s, the
plastic build 3.5 minutes).

**Candidates** (`nozzle_design`, verified; nitrogen 2.0 MPa and 293 K into 101325 Pa, optimal expansion, area ratio
2.878, a 9:1 convergent at 30 degrees; separation not expected at pe = pa, condensation not possible: exit 125.0 K
against nitrogen's 77.3 K saturation at the exit pressure):

| Candidate | Throat radius | Length | Estimated Isp | Estimated Cf | Divergence factor |
|---|---|---|---|---|---|
| cone15 (conical 15 degrees) | 1.091 mm | 7.27 mm | 59.06 s | 1.3368 | 0.98296 |
| cone12 (conical 12 degrees) | 1.088 mm | 7.94 mm | 59.41 s | 1.3447 | 0.98907 |
| bell80 (ideal bell of 60 characteristics, truncated at 80 %, throat curvature ratio 1.5) | 1.085 mm | 10.02 mm | 59.76 s | 1.3524 | 0.99550 |

bell80 and cone12 went on. Hall's discharge coefficient for the 1.5 throat curvature: 0.99405.

**Flow** (`nozzle_flow` level 0, inviscid, verified except F2):

| | bell80 | cone12 |
|---|---|---|
| mdot | 0.017061 kg/s (nozzle_design's estimate times 0.9998) | 0.017144 kg/s |
| Cd | 0.99374 (Hall 0.99405) | 0.99285 |
| thrust by the walls / by the exit plane | 10.167 N / 9.948 N | 10.083 N / 9.956 N |
| Cf by the walls / by the exit plane | 1.3751 / 1.3454 (estimate 1.3524) | 1.3558 / 1.3388 |
| exit Mach (stream-thrust mean) | 2.596 (one-dimensional 2.593) | 2.520 |
| mass-flow spread over the inlet, throat and exit planes | 1.23 % (F2's limit 0.5 %) | 0.97 % |

The exit-plane numbers in this table (thrust, Cf, exit Mach and the spread) were measured before the plane-flux clip was
corrected on 2026-11-04 ([docs/lab/nozzle-flow.md](lab/nozzle-flow.md#the-plane-flux-clip-corrected-2026-11-04)); they
stand as measured and are not re-asserted. Whether they move depends on where each exit radius falls in its row of
cells, which was not rechecked for these two contours; the thrust by the walls, the throat's mass flow and Cd do not
use the clip.

The thrust by the walls is 1.7 % above the 10 N target, within the brief's 5 %; the inviscid flow has no boundary-layer
loss, which the estimate includes. bell80 had the higher Cf and was built.

**The design changes driven by the results** (iterations 0 to 3):

| Iteration | What happened | Number that drove it |
|---|---|---|
| 0 | `cad_part` refused a 2 mm wall measured square to the contour (it folds round the 1.63 mm throat arc); the wall was measured radially | the refusal |
| 0 | proof analysis of the 2 mm wall: peak von Mises 16.34 MPa (Gauss point, at the held face), 99th percentile 3.85 MPa, against 683.5 MPa | margin 41.8 > 6: thin to 1.5 mm |
| 1 | 1.5 mm: peak 16.75 MPa, p99 4.13 MPa | margin 40.8 > 6: thin to 1.0 mm |
| 2 | `cad_check` of the 1.0 mm radial wall: 0.864 mm at its thinnest (square to the 30 degree convergent), below the 1 mm least printable wall | floor and wall 1.2 mm |
| 3 | 1.2 mm: `cad_check` thinnest 1.037 mm, no overhang along +z; peak 16.98 MPa, p99 4.39 MPa | margin 40.2: accepted |

The margin barely moves with the wall because the peak sits on the clamp's singularity; the 99th percentile, the
wall's own level, rose from 3.85 to 4.39 MPa as the wall thinned. The part is 1793 mm3.

**Print** (`lpbf_build_run`, verified; strain `in718_ammt_amb2022_bridge`, calibrated on NIST's AM-Bench 2022 bridge
and never tested blind; 0.5 mm voxels and simulation layers as fitted, 26 layers; the part 3 mm above the plate on
block supports of 599 mm3, 13320 support and 14516 part elements, cut at 1.5 mm):

| Quantity | Elastic build (as the strain was fitted) | Plastic build (sensitivity) |
|---|---|---|
| largest distortion after the build | 0.120 mm (flange rim) | 0.098 mm |
| largest distortion after the cut and the support removal | 0.195 mm (flange centre, downwards: the flange dishes) | 0.118 mm |
| throat, middle of the wall, after the cut: displacement (its z part) | 0.186 mm (-0.186 mm) | |
| exit, middle of the wall, after the cut: displacement (its z part) | 0.179 mm (-0.179 mm) | |
| von Mises at the throat / exit after the cut | 730 / 562 MPa (above the 683.5 MPa yield at the throat) | |
| peak von Mises before / after the cut (every element, supports included; as the run was made, before the part's own peaks were reported) | 2150 / 1187 MPa (`YIELD_EXCEEDED`) | 1800 / 651 MPa |
| recoater check at 0.04 mm | 0 layers flagged, largest uplift 0.0137 mm | |

**Compensation** (`lpbf_compensate`, verified, three builds, stopped at its 0.01 mm tolerance): the largest deviation
over the surface 0.195 mm to 0.0143 mm to 0.000575 mm (residual 0.29 %), RMS 0.135 mm to 0.000295 mm, the throat
0.186 mm to 0.000298 mm and the exit 0.179 mm to 0.000297 mm. The compensated STL (111744 triangles) imports as a body.
This makes the model's part land on the design; it is as good as the strain, and the plastic build shows how much the
elastic answer could be off (0.118 against 0.195 mm).

## 7. What an agent will trip over

Each of these cost a run or a reading of the source on 2026-10-29; the ones marked fixed were fixed that day.

1. **The bureau's structural wall folds round the throat.** A 2 mm wall measured square to the contour is refused near
   the throat, whose downstream arc has a radius of 1.5 throat radii (1.6 mm here). The refusal names the cause and the
   cure (`"wall_measured": "radial"`). A radial wall is then thinner square to the cone by the cosine of its angle, which
   `cad_check` reports as a thin wall: read both answers before choosing the wall.
2. **`cad_check` flags the acute exit edge of a conical nozzle** (the depth along the inward normal of the outer cone
   runs out through the end face): 0.32 mm "walls" in a 2 mm conical part. It is a real thin edge, not a thin wall;
   decide on it, do not average it away.
3. **The campaign recorded absolute paths** (fixed): a campaign that moved between machines had to keep the same absolute
   path on both (a symbolic link on the Mac) and the report to be made where the result files were. Files now carry a path
   relative to a root named once in `campaign.json`; `--root NAME=DIR` tells the readers where a root sits on their machine.
4. **Pictures named by path were not pictures** (fixed): `cad_part` and `cad_check` answer `files.preview_png`, a path,
   so the report listed the CAD pictures as hashed files and did not show them. The recorder now copies them into
   `images/`, and so does `lpbf_compensate`'s summary for its per-iteration pictures (`history[k].render`,
   `compensated_stl.render`, which `results_query` and `job_status` return). Since 2026-11-08 the model sees them too:
   an answer that names a PNG by path under the server's read roots carries it as image content (at most two;
   `--no-inline-pictures` leaves them out), and `results_render {job_id, iteration?}` answers a compensation job's
   picture of one build with its numbers, where it refused `UNSUPPORTED` before
   ([mcp-clients.md](mcp-clients.md#pictures-a-result-names-by-path-2026-11-07)).
5. **`lab_render`'s default view hid a nozzle flow** (fixed 2026-10-29): `"auto"` stands the axisymmetric section in a
   room behind the solid's grey body. An axisymmetric gas result is now drawn `"flat"` when no `view` (and no
   `azim_deg` or `elev_deg`) is given; `"view": "auto"` asked for by name still gives the room. The run of 2026-10-29
   asked for `"flat"` itself.
6. **`nozzle_flow` took longer than its description said** (fixed 2026-10-29): 3 to 5 minutes per contour at level 0
   on a loaded node (load 15 to 19 on 8 threads), where the description said about a minute; it now states the
   measured time and asks for a client timeout of at least 10 minutes (not timed on an idle machine). Its mass flow
   differs by about 1 % between the inlet, throat and exit planes (criterion F2, failed and on record), and its thrust
   by the walls and by the exit plane differ by about 2 % for the same reason.
7. **`nozzle_wall_loads` had no scale factor** (fixed 2026-10-29): a proof load was the agent's own product of the
   flow's table and the proof factor, which with `gauge: "relative_to_pa"` gave k p - pa and not k (p - pa). It now takes
   `scale` (k, with `pa_Pa`): the pressure above the room's is multiplied, `k (p - pa_Pa)`; the answer gives the scale
   applied and the call's arguments record it. The run of 2026-10-29 below used the product, so its proof pressure is
   (k - 1) pa_Pa = 50.7 kPa higher than `scale` gives at k = 1.5, the same everywhere on the wall (1.7 % of the 3 MPa
   at the inlet, more in the divergent part where the wall pressure is lower): conservative, and not rerun. (The product is the absolute wall pressure of a run at 1.5 p0, since the inviscid wall
   pressure is proportional to p0; `scale` is the proof of 1.5 times the gauge load. The brief's load note says which.)
8. **The static peak sits on the held face** (`PEAK_STRESS_AT_SUPPORT`): an ideal clamp is a singularity. The margin
   taken on the Gauss-point peak is conservative; the 99th percentile shows the wall's own level.
9. **`lpbf_compensate` did not take what `lpbf_build_run` takes** (fixed): it refused without `material` and wanted the
   inherent strain as three numbers. It now reads the body's assigned material and `inherent_strain {"library": ID}`
   through the build's own code ([contracts/lpbf-build.md](contracts/lpbf-build.md), section 15.4); with no strain at
   all it is refused `PRECONDITION_FAILED` and names the library. A driver written before the fix, which copies the
   build's values into the call, still works (an inline modulus that agrees with the assigned one is accepted).
10. **`lpbf_compensate` failed on a part standing on supports that are removed** (fixed): after the removal the part is
    held 3-2-1 on its lowest plane, which was looked for on the pre-deformed mesh, where the flange's nodes are no
    longer level. It is now found on the nominal positions ([contracts/lpbf-build.md](contracts/lpbf-build.md), section
    17, amendment of 2026-10-29); `tools/lpbfflow.py --compensate` passes as before (45 checks).
11. **The library strain was fitted elastic, and an elastic build of IN718 passes the yield strength by far**
    (`YIELD_EXCEEDED`): its residual stresses are not design values. `plasticity: {}` caps them with the material's
    yield and hardening, outside the entry's fitted settings; the run keeps both, the elastic one as the answer.
12. **A note's numbers could only claim `demonstration`** (fixed) because their tool is `campaign_note`, which no family of
    [map/states.json](map/states.json) lists. A number now names where it came from, `source_seq` (the recorded call) or
    `source_tool`, and `check.py` holds its state against that tool's families ([campaign.md](campaign.md), "Numbers from a
    tool"); a number with no source still gets `demonstration` only.
13. **Results are large**: a TET10 proof run of this 1900 mm3 part writes an 88 MB results file, so a laptop that is
    short of disk should keep the projects on the node.
14. **`--embedded` runs the jobs inside the server**: a client that closes the server while `analysis_run` or
    `lpbf_build_run` is running loses the job. Keep it open and poll `job_status` with `wait_seconds`.
15. **The LPBF build's peak von Mises was taken over every element, the supports included** (fixed): in the run
    above its peak sat in a support element 0.25 mm above the plate, far above anything in the part (the plastic
    build's own peak equivalent plastic strain, about 1.4 %, shows the part's level), and `YIELD_EXCEEDED` fired on it.
    The old keys (`peak_von_mises_gauss_point`, `peak_von_mises_before_cut_mpa`, `_after_cut_mpa`) keep that meaning;
    beside them are `peak_von_mises_gauss_point_part` and `_supports` and `peak_von_mises_part_before_cut_mpa` and
    `_after_cut_mpa`, and the yield check is on the part unless `yield_check: {"scope": "all_elements"}` asks for every
    element (section 15.4 of the contract). For the stress field itself read `results_render` `groups: ["part"]` or
    `results_probe`.
