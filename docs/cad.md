# Printed-part geometry: exact parts and lattice cores, made by agents

Up: [AGENTS.md](../AGENTS.md) · the goal: [ROADMAP.md](../ROADMAP.md) G23

The owner, 2026-10-08, after a scored comparison of this project's geometry for agents with Onshape, Fusion and
SolidWorks: "go ahead with OpenCascade, focus on printed-part geometry". So: exact solids as far as printed parts need
them (Open CASCADE Technology 7.9.3), and where the lab leads, the skin and lattice core of a printed part, made so that
the result is always a closed, manifold solid (Manifold 3.5.4), measured and checked before anyone prints it.

Both run in one program of their own, `build/openphysics-cad` ([src/bin/openphysics_cad.cpp](../src/bin/openphysics_cad.cpp)), as
`labrun` does for the lab: the app and openphysics-mcp never load the libraries, and a fault in them cannot take the app
down. Every command prints one JSON record on stdout.

## Build

```bash
make                  # builds openphysics-cad only once its libraries exist (make cad); it never starts their hour by itself
make cad              # only the libraries: Open CASCADE 7.9.3, Manifold 3.5.4 (and on macOS CMake 3.31.12), fetched, checked, built static
make build/openphysics-cad
make test-cad         # tools/cadtest.cpp, tools/cadparttest.py (P1 to P19), tools/cadlatticetest.py, tools/cadprinttest.py
```

`tools/build_cad.py` fetches the pinned archives, checks their SHA-256 and builds with two jobs (`CAD_JOBS` to change
it); no Homebrew. Everything lands in one place per machine, `~/.openphysicsai/third_party/` (`CAD_TP` to change it),
shared by every copy of the repository on that machine: the hour is paid once per machine, not once per worktree.
On Linux the distribution's CMake builds them (Ubuntu: `sudo apt install cmake`). Licences and checksums:
[THIRD_PARTY.md](THIRD_PARTY.md).

## An exact part from a feature list

```bash
build/openphysics-cad part MODEL.json OUTDIR [--deflection-mm 0.01] [--allow-read DIR]... [--max-step-bytes N] [--step-unit mm]
```

`--allow-read`, `--max-step-bytes` and `--step-unit` are for the operator, never for the model: the folders a `step`
feature may read besides the defaults, the largest STEP file it reads (1 GiB, the engine's own limit for geometry
files), and the unit `part.step` is written in (`mm` by default; `cm`, `m`, `um`, `inch`, `ft`: Open CASCADE's
`write.step.unit`, the part itself always built in mm).

`MODEL.json` lists features in millimetres, each with an `id`, built in order; `result` names the part (the last
feature by default). On success the program writes `OUTDIR/part.step` and `OUTDIR/part.stl` (closed and manifold,
chordal deflection 0.01 mm by default) and prints every feature's measures and the part's named faces.

```json
{"features": [
  {"id": "plate", "op": "box", "size_mm": [60, 40, 8]},
  {"id": "boss", "op": "cylinder", "radius_mm": 8, "height_mm": 20, "at_mm": [30, 20, 0], "axis": "z"},
  {"id": "body", "op": "union", "of": ["plate", "boss"]},
  {"id": "bore", "op": "cylinder", "radius_mm": 4, "height_mm": 40, "at_mm": [30, 20, -10]},
  {"id": "part", "op": "cut", "from": "body", "remove": ["bore"]},
  {"id": "round", "op": "fillet", "of": "part", "edges": {"parallel": "z", "between": "planes"}, "radius_mm": 5}
]}
```

| op | keys |
|---|---|
| `box` | `size_mm` [x, y, z]; `at_mm` (its lowest corner) or `centre_mm` |
| `cylinder` | `radius_mm`, `height_mm`, `at_mm` (the base's centre), `axis` (`"z"` by default, `"-x"`, or [x, y, z]) |
| `cone` | `radius1_mm` (base), `radius2_mm` (top), `height_mm`, `at_mm`, `axis` |
| `sphere` | `radius_mm`, `centre_mm` |
| `sketch` | `plane` `"xy"`, `"xz"` or `"yz"`, `offset_mm`; `points_mm` [[u, v], ...] (a closed outline, `edge_names` optional) or `circle` {`centre_mm` [u, v], `radius_mm`, `name`} or `start_mm` [u, v] with `segments` (lines, arcs, splines: [below](#smooth-outlines-arcs-and-splines)) |
| `extrude` | `sketch`, `distance_mm` along the plane's normal (+z, +y, +x; negative goes the other way) |
| `revolve` | `sketch`, `axis`, `axis_point_mm`, `angle_deg` (360 by default) |
| `union`, `intersect` | `of` [ids] |
| `cut` | `from` id, `remove` [ids] |
| `translate`, `rotate` | `of`; `by_mm`; or `axis`, `about_mm`, `angle_deg` |
| `pattern` | `of`, `count`; `step_mm` (a row) or `axis`, `about_mm`, `angle_deg` (a ring) |
| `fillet`, `chamfer` | `of`, `edges` (a selector), `radius_mm` or `distance_mm` |
| `shell` | `of`, `open_faces` (a selector), `thickness_mm` (the walls, inwards) |
| `revolve_profile_shell` | `contour_mm` [[axial, radius], ...], `wall_mm` and more: [below](#a-wall-of-revolution-round-a-contour-revolve_profile_shell) |
| `helix`, `path` | a curve to sweep along: `radius_mm`, `pitch_mm`, `turns`, `axis`, `at_mm`, `start_angle_deg`, `hand`; or `points_mm` [[x, y, z], ...], `curve` |
| `sweep` | `path`, `profile` ({`circle`}, {`rectangle`} or {`sketch`}), `name`, `start_name`, `end_name`: [below](#sweeps-along-a-helix-or-a-path) |
| `name_faces` | `of`, `faces` (a selector), `name`: the shape unchanged, the faces named ([below](#named-faces-in-the-stl)) |
| `step` | `path`, `solid` (1, 2... or `"all"`), `heal`: anyone's part read from a STEP file in its own unit ([below](#a-step-file-as-a-feature-step)) |

Edges and faces are chosen by their geometry, never by index, since an index changes whenever the part does:
`{"parallel": "z"}` (edges along z; planar faces facing along z), `{"between": "planes"}` (edges between two planar
faces: not a seam, not a curved edge), `{"extreme": "+z"}` (furthest along +z), `{"kind": "circle"}` (or `line`;
faces `plane`, `cylinder`, `cone`, `sphere`, `torus`, `revolution`, `extrusion`, `bspline`; edges also `bspline`),
`{"near_mm": [x, y, z], "count": n}`, `{"label": "inner_wall"}` (faces by the name the feature list gave them). Every
key of a selector must hold; a list of selectors chooses what any of them chooses. The record says how many entities
each selector chose.

A feature that cannot be made, or that leaves an invalid solid, refuses the whole part: `{"ok": false, "error":
{"feature", "op", "message"}}`, and nothing is written. `build/openphysics-cad measure PART.step` measures a STEP file
(anyone's) and names its faces.

Besides `part.step` and `part.stl`, a part writes `part.stl.tags.json` (its surface tags, [below](#named-faces-in-the-stl))
and `part.png` (its picture, [below](#the-picture)); the record's `files` gives their paths (`tags`, `preview_png`).

### Smooth outlines: arcs and splines

A sketch can be a closed outline of segments, each from where the last one ended:

```json
{"id": "slot", "op": "sketch", "plane": "xy", "start_mm": [0, -5], "segments": [
  {"line_to_mm": [30, -5]},
  {"arc_to_mm": [30, 5], "centre_mm": [30, 0], "turn": "ccw", "name": "end_round"},
  {"line_to_mm": [0, 5]},
  {"arc_to_mm": [0, -5], "via_mm": [-5, 0]}]}
```

- `{"line_to_mm": [u, v]}`: a straight line.
- `{"arc_to_mm": [u, v], "via_mm": [u, v]}`: a circular arc through a point on it; or `{"arc_to_mm", "centre_mm",
  "turn": "ccw" | "cw"}` about a centre (seen with u to the right and v up; the end must be as far from the centre as
  the start, within 1e-6).
- `{"spline_through_mm": [[u, v], ...], "start_tangent": [du, dv], "end_tangent": [du, dv]}`: a B-spline that passes
  through the current point and every point listed, ending at the last (Open CASCADE's `GeomAPI_Interpolate`,
  parameters by chord length). The tangents are optional, and only their directions count: they are taken at unit
  length, unscaled, since Open CASCADE's own scaling set a circle's spline swinging by 4e-3 mm at one end.
- `"name"` on any segment names the face that extruding or revolving it makes.

If the last segment does not end at `start_mm` (within 1e-6 of the outline's size), a straight line closes it
(`close_name` names it). An outline that crosses itself is refused. An arc revolved about the axis through its centre
is a sphere, off it a torus; a spline revolved is one surface of revolution, not one cone per point: a bell of 21
points is 3 faces where the polygon through the same points made 22, and its volume is 1.6e-8 from the closed form
where the polygon's was 2.4e-3 (cadparttest P8).

### A wall of revolution round a contour (`revolve_profile_shell`)

The shape a nozzle, a diffuser or a duct needs: an inner flow surface given by its contour, a wall of a thickness
round it, flanges at its ends, one closed solid with every face named. The contour comes from the caller (a
propulsion design, a measurement, a drawing); this operation does not design it. The example's contour is a
demonstration line through chosen points, not a nozzle design:

```json
{"id": "nozzle", "op": "revolve_profile_shell",
 "contour_mm": [[0, 14], [6, 14], [12, 11], [17, 6.5], [20, 5], [23, 5.6], [30, 7.6], [40, 9.8], [52, 11.8]],
 "start_tangent": [1, 0], "wall_mm": 1.5,
 "inlet_flange": {"outer_radius_mm": 26, "thickness_mm": 4, "bolts": {"count": 6, "circle_radius_mm": 21, "hole_radius_mm": 1.7}},
 "exit_flange": {"outer_radius_mm": 17, "thickness_mm": 2.5}}
```

| key | meaning |
|---|---|
| `contour_mm` | [[axial, radius], ...] of the inner surface, at least two points, axial strictly increasing, radius above 0; the first point is the inlet |
| `contour_from` | through openphysics-mcp, in place of `contour_mm`: `{"nozzle_design": NAME}`, the contour of that `nozzle_design` run's ready feature, with its `contour_curve` and `start_tangent` where the feature gives none; the model written for the CAD program holds the literal values, and the answer names the design.json and its SHA-256 (since 2026-11-08, [lab/nozzle-flow.md](lab/nozzle-flow.md#passing-the-contour-and-the-wall-table-by-name-2026-11-07)) |
| `contour_curve` | `"spline"` (default: one smooth B-spline through the points) or `"polyline"` |
| `start_tangent`, `end_tangent` | [d_axial, d_radius] of the spline at its ends, optional |
| `wall_mm`, `wall_measured` | the wall's thickness, `"normal"` (default: square to the contour, a constant printed wall) or `"radial"` (outer radius = inner + wall at each axial place) |
| `inlet_flange`, `exit_flange` | optional `{outer_radius_mm, thickness_mm, bolts: {count, circle_radius_mm, hole_radius_mm}}`: a ring from the end face back along the axis, holes through it parallel to the axis, the first on the frame's +x |
| `axis`, `axis_point_mm` | where the axis goes (`"z"` through the origin by default); the contour's axial 0 is at `axis_point_mm` |

The outer surface is the inner one moved out by the wall: for a spline, the moved points of the spline (carried on
straight along its end tangents beyond its ends) sampled 10 times per contour point (at least 100) and interpolated
again; for a polyline, each segment moved square to itself with mitred corners, or each point moved out radially. It
is cut square to the axis at the end faces and at the flanges' backs, so every end face is a flat annulus. A wall that
folds (a contour that bends more sharply than the wall is thick, on its outer side), a spline that turns back along
the axis or crosses it, flanges no wider than the wall behind them, bolt holes that reach past the rim, cut into the
wall or overlap, and flanges as long as the contour are refused with the reason.

Faces: `inner_wall`, `outer_wall`, `inlet_face`, `exit_face`, `flange_inlet_rim`, `flange_inlet_back`,
`flange_inlet_bolts`, `flange_exit_rim`, `flange_exit_back`, `flange_exit_bolts`. The record adds `wall_min_mm` (the
least distance between the inner and outer surfaces, measured on the solid) and `inner_radius_min_mm`. The example
above is one valid solid of 14 faces and 11604.4 mm^3, its least wall 1.49989 mm, its STL closed (41044 triangles at
0.01 mm). Fillets, cuts and the other features apply to it as to any solid, and the names follow.

### Sweeps along a helix or a path

```json
{"id": "hx", "op": "helix", "radius_mm": 10, "pitch_mm": 8, "turns": 3, "axis": "z", "at_mm": [0, 0, 0]},
{"id": "channel", "op": "sweep", "path": "hx", "profile": {"circle": {"radius_mm": 1.5}}, "name": "channel:coolant"},
{"id": "body", "op": "cylinder", "radius_mm": 14, "height_mm": 34, "at_mm": [0, 0, -5]},
{"id": "part", "op": "cut", "from": "body", "remove": ["channel"]}
```

`helix` makes a curve, not a solid: a line on the cylinder's (angle, height) surface turned into a 3D curve within
1e-7 mm (`start_angle_deg`, `hand` `"right"` or `"left"`); `path` a spline or polyline through 3D points
(`start_tangent`, `end_tangent`). The record gives each one's `length_mm`. `sweep` moves a profile along it (Open
CASCADE's `BRepOffsetAPI_MakePipeShell`, Frenet's frame on a helix, the corrected one elsewhere): `{"circle":
{"radius_mm"}}` or `{"rectangle": {"width_mm", "height_mm"}}` placed square to the path at its start, centred on it,
the width towards the centre of the bend (for a helix, towards its axis); or `{"sketch": id}`, an outline placed by the
caller. A profile wider than the path's tightest bend, or one along a helix as tall as its pitch (neighbouring turns
would touch), is refused. `name` names the swept walls, `start_name` and `end_name` its two ends. Cut from a body, it
is an exact internal channel, written to STEP with the rest. The record adds `path_length_mm`.

### Named faces in the STL

Names given to faces (by a sketch's segments, `revolve_profile_shell`, `sweep` or `name_faces`) follow the faces
through every later feature by Open CASCADE's history of each operation: a face cut in two keeps its name on both
pieces, a face moved or rounded keeps it, a face removed loses it; the first name a face got stays. The final record
gives every face's `label` in `named_faces` and, in `part.labels`, each name's number of faces and area.

The STL carries them as surface tags, in the format of the platform's contract `openphysicsai-stl-tags/1`
(`docs/contracts/stl-tags.md` and `src/ctl/stltags.c` on branch `improve/platform`, written for `geometry_import`):
each triangle's tag id in the 16-bit attribute of its record, and beside the STL the sidecar `part.stl.tags.json`
with `format`, `generator`, `description`, `triangles` (the STL's count), `stl_sha256` (the file's) and `tags` (id to
name). One tag for each name, then one for each face left unnamed, called by its place (`F1`, `F2`, ... as in
`named_faces`), so every triangle carries a tag. Names are 1 to 63 characters of `A-Z a-z 0-9 _ - . : /`, and a name
of `F` and digits is refused. Once that branch lands, `geometry_import` reads the sidecar beside the STL by itself and
`{"tag": "inner_wall"}` or `{"tag_prefix": "flange_"}` selects the surfaces for loads and boundaries. cadparttest P11
has improve/platform's own reader (`stltags_read`, `stltags_check`) accept a sidecar written here.

### A STEP file as a feature (`step`)

Someone's part, drawn in any CAD program and exported to STEP, becomes the start of a feature list: drill it, round
it, shell it, name its faces, then mesh and analyse it as any other part.

```json
{"features": [
  {"id": "theirs", "op": "step", "path": "/data/parts/bracket.step"},
  {"id": "drill", "op": "cylinder", "radius_mm": 3, "height_mm": 10, "at_mm": [10, 10, -1]},
  {"id": "holed", "op": "cut", "from": "theirs", "remove": ["drill"]},
  {"id": "named", "op": "name_faces", "of": "holed", "faces": {"extreme": "-z", "kind": "plane"}, "name": "base"}
]}
```

- **The unit is the file's.** STEP carries its own length unit, so none is asked or taken: a `units` key is refused.
  Open CASCADE's STEP reader reads at the millimetre session unit (`xstep.cascade.unit` MM) and converts every length
  from the unit its representation declares. The feature's record (`step`) says what it found and did: `file_units`
  (each length unit as the file names it, with its size in mm, from Open CASCADE's own unit context), `file_unit`
  (`mm`, `inch`, `m`... or `mixed`), `mm_per_file_unit`, `reader_unit` and `reader_unit_mm`, and `scale_applied`. A
  file that declares no length unit is refused: its numbers have no size, and guessing one is what this avoids.
- **Solids.** The file's solids are counted and measured (`solids_in_file`, `solid_volumes_mm3`). One is taken as it
  is; with several, `solid` chooses one (1, 2... in the order `solid_volumes_mm3` and the refusal list them, the
  order of Open CASCADE's reader after ShapeFix, which for the two boxes of P19 (b) is the order they were written) or
  `"all"`, and without it the part is refused with every solid's volume listed. A file of surfaces only (no closed
  solid) is refused.
- **Repairs only when asked.** Open CASCADE's STEP translation alone is not a finished solid (with its reader's own
  shape processing switched off, P1's own file comes out not closed and unorientable, 17390.44 of its 20607.43
  mm^3), and its reader always finishes the translation with ShapeFix. Here the reader's processing is switched off
  (`shape_processing: "off"`) and ShapeFix runs on every import in the open (`shape_fix`: precision 1e-7 mm,
  tolerances up to 0.01 mm, the levels it worked on, the face and edge counts before and after), with a registrar of
  the messages by which ShapeFix names its repairs (faces reoriented, wires reversed, seams added, gaps closed). The
  translation's own state before it is kept (`raw_valid`, `raw_findings`, `raw_volume_mm3`), and the largest
  tolerance of any vertex, edge or face, of the translation (`raw_tolerance_mm`) and of the chosen solid after
  ShapeFix (`tolerance_mm`): the widest gap Open CASCADE bridges in it. Without `heal`, a solid is taken only when
  ShapeFix named no repair and its tolerance is at most ShapeFix's limit (0.01 mm); otherwise the file is refused,
  the repairs and the tolerance named. `heal: true` accepts them, and `repairs` lists each in ShapeFix's words with
  its count (`by: "ShapeFix"`) and any gap above the limit (`by: "tolerance"`). What `heal` does not gate: the
  closing and orienting of the shells that every translation needs, which ShapeFix does without a message (P1's own
  file: `shape_fix.worked_on` free shells, 17390.44 mm^3 before it), is taken in both modes; `raw_valid`,
  `raw_findings` and `raw_volume_mm3` show it. Either way the result must pass Open CASCADE's checker (BRepCheck), or
  the part is refused with its findings. (The work package asked for ShapeFix only with `heal`; the first run showed
  that this cannot give a solid, and the design was changed openly. The review of 2026-11-05 showed that a gate on
  messages alone let a corner 0.5 mm off its edges through, and the tolerance gate was added with criteria written
  first: `tools/cadparttest.py` says how.)
- **Faces by place.** Imported faces carry no names: they are F1, F2... in `named_faces` and in the tag sidecar until
  `name_faces` names them, and every later feature, `part.stl`, the tags, `cad_check` and the tet mesh then treat the
  part like any other.
- **Paths.** The real path, every link resolved, must lie below a read root, as for the engine's own path-taking
  operations: `$HOME`, `/tmp`, `/private/tmp`, `/Volumes` and the working folder (the engine's defaults), the folder
  that holds OUTDIR (where openphysics-mcp's `cad_part` keeps every part, so an earlier part can be read back), and
  each `--allow-read`. A file over the size limit, a missing file, a folder and a file that is not STEP are refused,
  and nothing is written.

Through openphysics-mcp, `cad_part` takes the same feature; the STEP path is any file below the read roots, for
instance an earlier answer's `files.step`.

### The picture

Every part (`part.png`) and every printability check (`check.png`) comes with a small picture made by the software
renderer of [src/render](../src/render/swrender.h), without a window ([src/cad/cadpreview.cpp](../src/cad/cadpreview.cpp)):
960 pixels wide, two views from the same corner, the whole part and the half beyond a cut through its centre along
its longest side (the inside of a nozzle or a channel), a strip under them naming the colours. A part's named faces
have their own colours, the rest is metal; a check shows the coloured STL's colours (overhang red, too thin blue,
both magenta, an enclosed void's surface orange). The MCP answers carry only its path (`files.preview_png`), so the
answer stays small and a client that shows images can open it. A picture that cannot be made does not refuse the
part; the record then says why (`preview_error`).

## A printed part's skin and lattice core

```bash
build/openphysics-cad lattice REQUEST.json OUTDIR
```

```json
{"part": "part.step", "skin_mm": 1, "resolution_mm": 0.15,
 "core": {"kind": "gyroid", "form": "sheet", "cell_mm": 6, "solid_fraction": 0.3}}
```

The part (STEP or STL) keeps a solid skin of `skin_mm` under its surface; its core is a lattice: `gyroid`,
`schwarz_p` or `diamond` (triply periodic minimal surfaces) as a `sheet` of `wall_mm` or as a `network` (one of the
surface's two labyrinths; `level` shifts it), or `bcc` or `octet` struts of diameter `wall_mm`, or `none` (a hollow
part) or `solid`. `solid_fraction` may be asked for instead of a wall: the wall (or level, or strut) that gives it on
one periodic cell is found by bisection, and the fraction the part's core really has is measured afterwards.

How: the part's signed distance is computed on a grid of `resolution_mm` from its triangles (exact within a band
under and over the surface, its sign from the crossings along each column), combined with the lattice's field, and
Manifold's level set turns the whole into one mesh, closed and manifold by construction. The record gives the part's
volume, the skin's (and its thinnest depth where sampled), the core's region, solid volume and solid fraction, the
result's triangles and genus, how far any vertex lies outside the part, and whether the written STL's edges close.
A wall or skin thinner than two grid steps, a solid fraction outside 0.05 to 0.95, an unknown kind or a part that
cannot be read are refused with the reason.

A closed skin round a core leaves enclosed voids: the gyroid's two labyrinths, cut off by the skin, or the whole inside
of a hollow part. They keep their powder (or resin) when printed, so the record counts them (`result.enclosed_voids`),
and `"drains"` drills holes: `{"radius_mm": 1}` drills one along each void's shortest way out of the solid (found as
the check below finds it) and looks again, up to three rounds, until none is left; `[{"from_mm", "to_mm",
"radius_mm"}]` drills the holes given; `drains` in the record lists them. Each hole is a round-ended cylinder (a
capsule) from the point in the void to its radius past the point outside, put into the same field as the skin and the
core, and the solid is made again by the level set, so the holes come out as clean as the rest (the first try, cutting
them from the mesh with Manifold's booleans, ran holes tangent to the skin's flat inner faces and left slivers that a
32-bit STL joins wrongly). A void that touches the outside at a single point is drilled too: nothing drains through a
point. Each round costs one more level set, about as long as the first.

## A cell's stiffness

```bash
build/openphysics-cad cell REQUEST.json
```

```json
{"core": {"kind": "gyroid", "form": "band", "cell_mm": 6, "solid_fraction": 0.3}, "poisson_ratio": 0.33, "voxels": 48}
```

One periodic cell of a core (the same `core` object as the lattice's; `"form": "band"` is the sheet most papers use,
the band |G| < level, beside our sheet of constant thickness) is voxelised, each voxel's solid fraction from 4 x 4 x 4
samples, and homogenised by the support module's periodic solver (`support_cell_stiffness` in
[src/mech/support_cell.h](../src/mech/support_cell.h): hex8 voxels scaled by their fraction, six macro strains,
periodic fluctuations). The record gives the cell's stiffness over the solid's modulus (6 x 6, order xx, yy, zz, xy,
yz, zx, engineering shear), the moduli, shear moduli and Poisson's ratios along the cube axes, the cubic constants
and Zener ratio, the solid fraction the voxels hold, the Voigt bound's margin and Hashin and Shtrikman's bound on the
bulk modulus. `poisson_ratio` is the solid's and is required. 48 voxels across the cell take about a minute (64: about
three, within 0.4 per cent of 48 for the band gyroid). openphysics-mcp offers it as `cad_cell`.

A periodic cell is an infinite lattice. Printed cubes of six cells measured 35 to 45 per cent softer than it in two
studies (below): use it as the lattice's upper value.

```bash
build/openphysics-cad specimen REQUEST.json
```

```json
{"core": {"kind": "gyroid", "form": "band", "cell_mm": 6, "solid_fraction": 0.3}, "poisson_ratio": 0.33,
 "cells": [6, 6, 6], "voxels_per_cell": 10, "platens": "both"}
```

A whole test cube of the core instead of one cell ([src/cad/specimen.h](../src/cad/specimen.h)): voxelised from the
lattice's origin, its sides free and its sheets cut where it ends, the largest connected piece kept, and compressed
along z between rigid platens, frictionless (only the axial displacement held) and bonded (all three held), by the
same elements (`src/fem/solid.c`, PCG on the performance cores). The record gives each platen's apparent modulus over
E_s, the periodic cell's at the same voxels, and their ratio, the size factor. A 6 x 6 x 6 gyroid cube at 10 voxels
per cell is about 0.6 million unknowns and solves in half a minute; `max_unknowns` (1.6 million by default) refuses
larger ones. Li et al.'s cubes came out within a few per cent of the infinite lattice (size factor 0.97 to 1.09), so
specimen size does not explain why printed cubes measure softer. At 16 voxels per cell (about 2 million unknowns, more than the
8 GB laptop holds; on the desktop compute node, 2 to 6 minutes a solve) the size factors moved by 1.1 per cent at most
from 10 (GOALS.md G23, S5).

## Printability

```bash
build/openphysics-cad check REQUEST.json OUTDIR
```

```json
{"part": "part.step", "process": "powder_bed_fusion", "overhang_deg": 45, "min_wall_mm": 0.4, "build_direction": "+z"}
```

The process is named by its ISO/ASTM 52900 category: `powder_bed_fusion`, `binder_jetting`,
`vat_photopolymerization`, `material_jetting` or `material_extrusion`. `overhang_deg` (the least angle between a
downward surface and the plate that prints without support) and `min_wall_mm` (the thinnest wall) are the process's
or the machine's own values: they are required and never guessed (AGENTS.md rule 3). `build_direction` is the part's
own +z when not given, and the record says so.

- Overhangs: the downward surfaces at less than `overhang_deg` to the plate, in connected regions, each with its area,
  its lowest angle and the support under it: every piece of such a surface, projected on the plate, times its drop to
  the part below or to the plate. The angle is followed across a curved surface from its corners' normals (each the
  mean of the normals around a vertex within 30 degrees of the triangle's own), so the 45 degree line on a sphere is
  found between the triangles' corners; a flat face keeps its own normal exactly. A downward face within 0.01 mm of the
  plate rests on it. The same is computed along each of the six axis directions, and the one that needs the least
  support is named.
- Thin walls: each triangle's depth of solid along its inward normal, to the surface on the far side; the triangles
  thinner than `min_wall_mm`, in connected regions, each with its thinnest point.
- Enclosed voids: closed surfaces inside the solid, each with its volume, its box and its shortest way out (the point
  of the void nearest an outer surface, that outer point, and the depth of solid between). They keep powder in powder
  bed fusion and binder jetting, resin in vat photopolymerization and support material in material jetting; in
  material extrusion they print as closed cavities and are noted, not counted as an issue.

The record's `issues` say each problem in a sentence (`needs_support`, `too_thin`, `traps_material` as flags), with the
twenty largest regions and voids of each kind; `OUTDIR/check.json` holds all of them, and `OUTDIR/checked.stl` the part
with its triangles coloured in the VisCAM and SolidView convention (overhang red, too thin blue, both magenta, a void's
surface orange). A part whose surface is not closed and manifold is refused, as are missing or unknown values.

## Verified, and not yet

All on 2026-10-08, criteria written before the first runs (GOALS.md G23 and the tops of the test files):

- The libraries (`tools/cadtest.cpp`, 8 s): Open CASCADE's volumes of a box less a hole, a rounded edge and a revolved
  rectangle against their closed forms within 1.6e-16, 1.1e-16 and 5.8e-16 relative; STEP out and back exact; the box's
  STL at 0.01 mm closed and manifold within 2.9e-5; Manifold's gyroid network 0.49984 solid against an exact 0.5 (1.8
  million triangles); two spheres' union and difference exact by inclusion and exclusion. All passed at the first run.
- Exact parts (`tools/cadparttest.py`, 0.7 s): every feature of the plate, boss and hole at its closed form within
  1e-9; four vertical edges chosen by a selector and rounded, 18400 + 648 pi mm^3; an L profile revolved (Pappus); a
  box shelled open at the top, 8672 mm^3 exactly; STEP read back exactly, the STL closed; the hole named a cylinder
  of radius 4 mm along z through (30, 20); three refusals with the feature's id, nothing written. All passed at the
  first run.
- Skins and cores (`tools/cadlatticetest.py`, about 100 s): the gyroid network 0.49989 solid; a gyroid sheet's mesh
  within 0.07 per cent of an independent count of its field and 1.5 per cent of the thin-sheet value; a 40 mm cube's
  1 mm skin 9128.00 mm^3 exactly; the plate with a 1 mm skin and a gyroid core asked at 0.3: 0.3033 measured, no vertex
  outside the part (0.0001 mm), the skin at least 0.994 mm where sampled, 37 s; every STL closed and manifold by
  Manifold, by the program and by the test; four refusals. The first run failed three checks, each a fault of the
  program, fixed without changing a criterion: walls came out 3.6 per cent thin (0.5785 mm for 0.6, the distance
  taken as G / |grad G| at the point; now the point is projected onto the surface, and 0.6 mm measures 0.5994 mm);
  1459 points where two pieces of the solid touch broke the STL once its floats were joined (each copy of such a point
  is now moved 0.1 micrometre into its own piece); and the skin's depth was read from points within a grid step of a
  sharp edge, which the level set rounds (now measured from where the solid begins, that start reported apart).
- For agents (`tools/cadagenttest.py`): both tools in openphysics-mcp's default and lean profiles (the lean list is now 14
  tools in about 4 200 tokens, 1 000 more than before); through MCP a part, its lattice (core 0.3033) and the part
  brought into a project by `geometry_import` (20607.10 mm^3 against 20607.43, the STL's facets). The first run found
  that openphysics-mcp's own engine could not read the lab folder its tools write into; it now can. With `--real-model`,
  Claude Haiku 4.5 through Claude Code, one sentence: both made in one turn of 70 s for $0.05, the model correcting
  itself after a refusal (a grid too coarse for the wall it needed), the core at 0.3031; the model read "a boss
  standing 20 mm from the plate's floor" as 20 mm above the plate, so it made a different part than the test meant
  (18400 + 1032 pi mm^3, exactly that part's volume), which the criterion records as such.
- Printability (`tools/cadprinttest.py`, 2026-10-08, about five minutes; the third run, no criterion changed): a
  sphere's overhang below 45
  degrees 183.565 mm^2 against 184.030 (0.25 per cent) and its support 216.409 mm^3 against 216.882 (0.22 per cent);
  the prism's 30 degree underside alone, 200 mm^2 and 1000 sqrt 3 mm^3 exactly (its 60 degree one not); the table
  exactly along each of the six axes, -z named the best; the fin's thinnest wall 0.5 mm and thin area 240 mm^2 in two
  regions, exactly; the tube's 0.399876 mm and 1231.38 mm^2 against 1231.50; the cube's hidden void 522.63 mm^3
  against 523.60, its way out 10.0000 mm; the latticed plate's 295 voids (9489.81 mm^3 of powder) found in 3.5 s,
  the outer surface less the voids equal to the written solid within 4e-7, the outer surface within 0.05 per cent of
  the part; every refusal; `cad_check` through openphysics-mcp; and the plate drained by `cad_lattice` itself: 299 holes of
  1 mm in two rounds (107 s for the whole), no enclosed void left, its STL closed and manifold, and the check of it
  finds no void. The first run's holes, cut from the mesh with booleans, left 12 edges its STL joined wrongly; the
  second's, drilled in the level set, left 4 tiny voids touching the outside at a single point, until such points
  were passed over as ways out.
- Checked as it is, the gyroid bracket of step 3 shows what a lattice still needs: 298 enclosed voids (9432 mm^3 of
  powder), two specks of 0.00001 mm^3 apart from the solid, slivers thinner than 0.4 mm (24 mm^2 in all, in 2827
  places) where its sheets meet the skin, and 2957 mm^2 of its sheets' own downward faces counted as overhangs, which
  a lattice usually prints without; the check says all of it, and does not yet tell a lattice's inside from the part's
  outside.
- A cell's stiffness (`tools/cellstifftest.c`, `tools/cadcelltest.py`, first run 2026-10-08): a full cell gives the
  solid's matrix within 1.2e-13 and a plate a quarter of the cell's height its plane-stress terms exactly; every
  gyroid, Schwarz P and diamond cell, sheet or network, cubic within 4e-5; the band gyroid at a solid fraction of 0.3
  E/Es 0.12089, 0.11858 and 0.11817 at 32, 48 and 64 voxels; every cell inside the Voigt bound, the sheets' bulk
  moduli at 87 to 88 per cent of Hashin and Shtrikman's bound. Against others, it failed both criteria set for it:
  Li, Liao, Dai and Xie (Materials 12:2183, 2019) homogenised the same two gyroids in ABAQUS at 0.0749 and 0.0477
  (ours 58 and 47 per cent higher), and printed them in an SLA resin, 36 mm cubes of 6 x 6 x 6 cells, measured at
  62.51 and 39.21 MPa where E_s times our fraction predicts 100.46 and 59.50 MPa. DeValk and Lakes (Physica Status
  Solidi B 258:2100081, 2021) measured laser-sintered PA2200 gyroid sheets at 0.062 of the feedstock's modulus at 0.3.
- The printed specimen (`tools/specimentest.cpp`, `tools/cadspecimentest.py`, 2026-10-08): a solid cube and a wall
  between platens exactly; Li et al.'s 36 mm cubes at 8 and 10 voxels per cell, size factors converged within 2 per
  cent (0.97 frictionless, 1.04 bonded for the sheet; 1.01 and 1.09 for the network); predicted 97 to 104 MPa and 60
  to 65 MPa against the measured 62.51 and 39.21: the criterion failed, and the six-cell cube is not why.
- Smooth parts, sweeps, names, tags and pictures (`tools/cadparttest.py` P8 to P13, 2026-10-29, criteria written
  before the first run; about 30 s with P1 to P7): the region under an arc of radius 20 revolved, a spherical zone,
  within 2.9e-16 (by its centre) and 1.5e-15 (by a point on it), 3 faces, a sphere of radius 20; a spline through 21
  points of a parabola revolved within 1.6e-8 in 3 faces (the polygon through the same points: 2.4e-3, 22 faces); a
  slot of lines and arcs extruded exactly. The profile shell round a circle of radius 20 with a 2 mm wall square to it
  within 2.7e-8 of pi (22^2 - 20^2) 26, its least wall 1.99999955 mm; a polyline contour with a radial wall, two
  flanges and six bolt holes within 8.9e-16 of its closed form, every name there; a parabola within 2.3e-7; the same
  shell along x exactly; three refusals. A helix's length within 3.6e-11; a circle and a rectangle swept along it
  within 3.8e-7 of area times length; that channel cut inside a cylinder within 3.8e-7 of the channel's volume, its
  STEP read back exactly; a straight sweep exactly; a profile whose turns would touch refused. The tag sidecar: its
  keys, format, triangle count and SHA-256 right, every triangle tagged, each name's triangles within 4.1e-4 of its
  faces' area, and improve/platform's own reader accepting it. Both pictures written. A name carried through a cut
  and a fillet onto one face of exactly 2400 - 16 pi - 4 (25 - 25 pi / 4) mm^2. The first run failed one check, P9
  (a): 3.7e-5 against 1e-5, the inner spline swinging by 4e-3 mm at its exit end when its end tangents were given;
  Open CASCADE's tangent scaling was the cause, and the tangents are now taken at unit length, unscaled (2.6e-6 mm,
  2.7e-8 in volume), the criterion unchanged. After it `build/cadtest` and `tools/cadagenttest.py` A1 and A2 pass;
  the lean MCP list is 16 tools in 22 666 characters. `tools/cadprinttest.py` was not run again: the check only
  gained its picture.
- A STEP file as a feature (op `step`, [above](#a-step-file-as-a-feature-step); `tools/cadparttest.py` P14 to P19,
  2026-11-04 on this Mac at background priority, criteria written before the first run: the work package's P13 to
  P17, renumbered because P13 was taken, and P19 for healing and the choice of solids). P1's part read back from its
  own STEP: volume and area equal to P1's record, 10 faces of the same kinds, every face's area equal; the
  translation before ShapeFix not a valid solid (not closed, unorientable, 17390.44 mm^3), after it valid with no
  repair named. A hole of radius 3 mm cut into it: V - 72 pi within 5.4e-16, its wall named, one face of 48 pi mm^2,
  the names in the tag sidecar. Inches: Open CASCADE's writer with `write.step.unit` INCH put the file's points in
  inches (60 / 25.4 within 1.9e-13), and the import gave P1's volume within 1.5e-12 and its box within 1.2e-11 mm,
  the record saying INCH, 25.4 mm and the scale 25.4; P1's numbers declared inches by the test alone gave
  25.4^3 V within 3.5e-16. FreeCAD 1.1.3's plate with a pocketed hole and a rounded corner, through STEP: FreeCAD's own
  volume within 1.9e-16 (both at the closed form 19000 - 78 pi). Refused with the feature's id and nothing written: a
  surface model, a missing file, a link to /etc/hosts outside the read roots, a file over `--max-step-bytes`, a
  `units` key, a text file. One face turned inside out: refused without `heal`, the three repairs ShapeFix names
  given; with `heal`, valid and V within 1.8e-16. Two solids: refused without `solid`, both volumes named; 1000 and
  2000 mm^3 each within 3.5e-16, `"all"` 3000 mm^3. The first run failed P14 to P17 at the import: the design asked
  for ShapeFix only with `heal`, and Open CASCADE's translation without it is not a valid solid even of its own file,
  so ShapeFix now runs on every import and `heal` consents to its repairs (amended openly in the test, the thresholds
  unchanged); it also showed that `write.step.unit` was reset to MM when the first STEP writer started. The second
  run failed only P16 (a)'s reading of the file (a 2D point of a pcurve read as a position); the third passed every
  check, P1 to P19, in 66 s. Through openphysics-mcp (`tools/cadagenttest.py` A4, scripted, no model, criterion
  written before its first run): `cad_part` with [step of A2's part.step, a radius 3 mm cylinder, cut, three
  `name_faces`] answered 20381.23884 mm^3 against 19200 + 376 pi, the record saying the file's unit mm;
  `geometry_import` of its part.stl in the unit the record gave made a body of 20381.28 mm^3 (1.8e-6) carrying the
  tags bolt_hole, base and boss_top; a TET10 mesh of 11189 elements at 3 mm; base held by its tag and 1 MPa along -z
  on boss_top by its tag; the static job succeeded, largest von Mises 2.29 MPa; every call ok. Its first run stopped
  in the test's own reading of `geometry_import`'s answer (the tag table is under `diagnostics`), fixed without
  changing the criterion; the second passed A1, A2 and A4 in 13 min 42 s at background priority, 662 s of it A2's
  gyroid lattice on a loaded laptop.
- The review of 2026-11-05 found that `heal: false` gated only the repairs ShapeFix names in messages: a corner vertex
  of P1's file moved 0.5 mm off its edges was accepted, valid, with no repair named. Criteria written before the first
  run of the change, in `tools/cadparttest.py`: P19 (c) that file refused without `heal` for its tolerance and taken
  with it, the gap listed; P19 (d) a 0.005 mm move, under the 0.01 mm limit, taken without `heal`; P14's record giving
  the tolerances; P19 (b) asserting the order of the solids; P19 (a) reworded to what runs, its checks unchanged.
  The import now measures the largest vertex, edge and face tolerance before and after ShapeFix and refuses one above
  0.01 mm without `heal`. Run 4 and run 5 of cadparttest (2026-11-05, this Mac, background priority) passed every
  check, P1 to P19: the 0.5 mm corner refused without `heal` ("meet only within a tolerance of 0.5 mm"), taken with it
  at a tolerance of 0.5000005 mm, the gap listed, P1's volume to 0.0e+00; the translation itself had raised that vertex
  to 0.5000005 mm before ShapeFix ran (`raw_tolerance_mm`), so the gap came from Open CASCADE's reader, not from
  ShapeFix; the 0.005 mm corner taken without `heal` at 0.005000005 mm; P1's own file at 1e-7 mm before and after;
  solids 1 and 2 of P19 (b) 1000 and 2000 mm^3 in that order. Every earlier number of P14 to P18 was unchanged.
  `tools/cadagenttest.py` run 3 passed A1, A2 and A4 with the same numbers as run 2 (20381.23884 mm^3, a body of
  20381.28 mm^3 with its three tags, 11189 TET10 elements, largest von Mises 2.29 MPa) in 10 min 48 s; mcptest 545
  passed. The lean MCP list grew to 54 297 characters with the longer `cad_part` description.
- Not yet for STEP files through openphysics-mcp (read from the code, not run; that file belongs to another package
  of this wave, and the fix is left to it). `cad_run` in `src/bin/openphysics_mcp.c` reads at most 64 KiB of
  openphysics-cad's record and gives `cad_part` 120 s. `named_faces` fills the record at 116 bytes a face for P1's
  planes and cylinders (measured), so a foreign part of some 400 faces or more overflows it while the program itself
  succeeds. `run_capture` then stops reading: if the rest of the record still fits in the pipe's own buffer, the
  program ends and the cut record comes back as "openphysics-cad gave no record"; a larger one blocks the program on
  the full pipe until it is killed at 120 s, and the answer is TIMEOUT with the hint "give a coarser resolution_mm",
  which is the lattice's hint and wrong for a part. A large file whose import, ShapeFix, checks and STL take more than
  120 s ends the same way. Through `build/openphysics-cad part` directly neither limit applies. Assemblies
  are read as their solids (no product structure, no colours or names from the file), and a file of several length
  units is reported as `mixed`, each representation converted by Open CASCADE in its own unit.
- Not yet for smooth parts: lofts, threads, drafts; the outer wall of
  `revolve_profile_shell` is the inner one moved out, so a wall of varying thickness needs a second shell or a cut;
  `geometry_import` on this branch does not read the tag sidecar yet (it does on `improve/platform`).
- Not yet: why printed lattices measure about 0.6 of their designed geometry (the printed walls' solid and thickness,
  the test), the homogenised core inside a part's analysis, specks dropped and slivers smoothed in the lattice, overhangs inside a lattice told apart, the core's
  strength (step 5), graded cores, 3MF, lofts, threads, and the parts in the app's window
  and the headset. A gyroid part's STL is large (the plate: 0.46 million triangles written, 5.8 million in the level
  set before it is simplified).

Many variants of a part in one call, with their checks and analyses, sampled or optimised: [design-sweep.md](design-sweep.md) (`design_sweep`).
