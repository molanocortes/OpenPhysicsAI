#!/usr/bin/env python3
"""cadparttest.py - GOALS.md G23 step 2: exact parts from a feature list, through build/openphysics-cad as the engine runs it.

    make build/openphysics-cad && python3 tools/cadparttest.py      (make test-cad runs it)

Criteria, written 2026-10-08 before the first run (GOALS.md G23 step 2), amended only openly below them:
P1 a 60 x 40 x 8 mm plate, a boss of radius 8 mm standing 20 mm from the plate's floor, both through a hole of radius
   4 mm: every feature's measured volume is its closed form (19200, 1280 pi, the union 19200 + 768 pi, the hole's tool
   640 pi, the part 19200 + 448 pi mm^3) within 1e-9 relative
P2 the plate's four vertical outer edges, chosen by a selector (edges along z between two planes) and not by index,
   rounded at 5 mm: 18400 + 648 pi mm^3 within 1e-7 relative, and the selector picks exactly those four
P3 an L-shaped profile sketched in the xz plane and revolved a full turn about z: the sum of 2 pi R A over its two
   rectangles (Pappus) within 1e-9 relative
P4 a 40 x 40 x 20 mm box shelled to 2 mm walls, open at its top face (chosen by a selector): 8672 mm^3 within 1e-9
   relative
P5 the part of P1 as STEP read back: one valid solid of the same volume within 1e-9 relative, and as STL: closed and
   manifold, its volume within 0.1 per cent
P6 an unknown operation, a missing size and a rounding radius larger than the part allows are each refused with the
   feature's id and the reason, and no file is written
P7 the final record names every face with its kind and parameters (P1's hole: a cylinder of radius 4 mm along z through
   x 30, y 20)

Smooth curves, the profile shell, sweeps, named faces, tags and pictures: criteria written 2026-10-29 before the first
run of any of them (docs/cad.md), amended only openly below them:
P8 sketches of segments. (a) the region under a circular arc of radius 20 mm about the origin, from axial -10 to 12,
   revolved about z (lines, an arc about its centre, the closing line on the axis): the spherical zone
   pi [R^2 (z1 - z0) - (z1^3 - z0^3) / 3] within 1e-9 relative, its curved face a sphere of radius 20 mm, at most 4
   faces; the same arc given by a point on it (via_mm) within 1e-9 of it. (b) the region under r = 5 + 0.05 z^2 for z
   from -10 to 10, a spline through 21 points of it with its exact end tangents, revolved: pi 933.33.. within 1e-5
   relative and at most 4 faces (the polygon through the same points, as before, is recorded beside it, not judged).
   (c) a slot (two lines, two half circles about their centres) of length 30 and radius 5 extruded 4: (2 r L + pi r^2) h
   within 1e-9, 6 faces, two of them cylinders.
P9 the profile shell. (a) an inner contour of 27 points of the circle of radius 20 mm about axial 0, from axial -12 to
   14, with its exact end tangents, a wall of 2 mm square to it: pi (22^2 - 20^2) 26 mm^3 within 1e-5 relative, the
   face named inner_wall pi 40 26 mm^2 within 1e-5, the least wall 2 mm within 1e-4 mm, the names inner_wall,
   outer_wall, inlet_face and exit_face all there, at most 8 faces, one valid solid and a closed STL. (b) a polyline
   contour (0, 12), (15, 6), (40, 14), a radial wall of 2, an inlet flange of radius 22 and 4 thick with 6 bolt holes of
   radius 1.5 on a circle of 18, an exit flange of radius 24 and 3 thick: its closed form (the walls and flanges
   integrated over the piecewise-linear contour, less the holes) within 1e-9 relative, every name of the shell there
   (the bolts' too, on 6 cylinders of radius 1.5). (c) the parabola r = 4 + 0.02 (x - 20)^2 for x 0 to 40, 21 points
   with exact end tangents, a radial wall of 1.5: pi (2 t integral(r) + t^2 40) within 1e-5 relative, at most 6 faces.
   (d) (a) along x through (5, 0, 0): (a)'s volume within 1e-9, its box 26 mm long along x from 5 - 12. (e) refused,
   with the reason and nothing written: a wall that folds (2 mm round a throat of 1 mm curvature radius), a flange no
   wider than the wall behind it, axial positions that do not increase.
P10 helix and sweep. (a) a helix of radius 10, pitch 8, 3 turns: length 3 sqrt((20 pi)^2 + 8^2) within 1e-6 relative.
   (b) a circle of radius 1.5 swept along it: pi 1.5^2 L within 1e-4 relative (the centroid on the path: A L exactly),
   one valid solid, its swept faces named. (c) that channel cut inside a cylinder of radius 14 from z -5 to 29:
   pi 14^2 34 - pi 1.5^2 L, the difference within 1e-4 of the channel's own volume; STEP read back as one valid solid of
   the record's volume within 1e-9 relative; the STL closed. (d) a 2 x 1.5 mm rectangle along the helix: 3 L within
   1e-4. (e) a straight two-point path of 50 mm, circle of 2: pi 4 50 within 1e-6. (f) refused: a circle of radius 5
   along the helix of pitch 8 (neighbouring turns touch).
P11 the tag sidecar of P9 (b)'s STL: exactly the keys of openphysicsai-stl-tags/1 that it writes, its format string,
   its triangle count the STL's, its SHA-256 the file's, every attribute id named (none 0: every face is tagged), names
   unique and of the allowed characters; each label's triangle area within 1e-3 relative of the record's area for it;
   and, when the branch improve/platform is in this repository, its own reader (src/ctl/stltags.c: stltags_read and
   stltags_check) accepts the sidecar against the STL.
P12 pictures: cad_part's part.png and check's check.png are PNG files at most 1200 x 1200 pixels and under 400 kB, and
   not of one colour.
P13 names carried through operations: a 60 x 40 x 8 plate's top face named "top" by a selector, a hole of radius 4 cut
   through it and its vertical edges rounded at 5: the face named top keeps its name, one face of area
   2400 - 16 pi - 4 (25 - 25 pi / 4) within 1e-9 relative; a selector {"label": "top"} chooses exactly that face.
First run, 2026-10-29: all passed but P9 (a), 3.7e-5 against 1e-5: with its end tangents given, the inner spline swung
by 4e-3 mm at its exit end (Open CASCADE's tangent scaling). The program now takes tangents at unit length, unscaled;
the second run passed it at 2.7e-8, no criterion changed.

A STEP file as a feature (op "step"): criteria written 2026-11-04 before the first run of the feature (docs/cad.md),
amended only openly below them. The work package named them P13 to P17; P13 was already taken (names carried through
operations), so they are P14 to P18 here, and P19 adds the heal and solid choices the package asked for:
P14 (the package's P13) P1's part as openphysics-cad writes it (part.step, millimetres), imported by a step feature
   alone (heal false): ok, one valid solid; its volume and area those of P1's record within 1e-9 relative, its face
   count the same; the sorted list of its face kinds identical to P1's, and each face's area, the faces paired in the
   order of (kind, area), within 1e-9 relative; the feature's record ("step") says the file's length unit is mm
   (mm_per_file_unit 1), the reader's unit mm (reader_unit "mm" from xstep.cascade.unit, reader_unit_mm 1), the scale
   applied 1, one solid in the file, heal false, the reader's shape processing off and no fixes; every imported face
   named by its place (F1, F2...), none labelled.
P15 (the package's P14) the imported part, a cylinder of radius 3 mm along z through (10, 10) from z -1 to 9 cut from
   it, the hole's wall named "hole3" (name_faces, selector kind cylinder near (10, 10, 4)) and the boss's top named
   "boss_top" (extreme +z, kind plane): volume V - 72 pi mm^3 within 1e-9 relative, V the imported part's; the label
   hole3 one face of 48 pi mm^2 within 1e-9 relative, boss_top one face; the tag sidecar names both; the STL closed and
   manifold.
P16 (the package's P15) units carried by the file, never guessed. (a) P1 written by openphysics-cad with --step-unit
   inch (write.step.unit INCH): the file itself, read here as text, declares a length unit named INCH and its largest
   CARTESIAN_POINT x is 60 / 25.4 within 1e-9 relative (its numbers are inches); imported, the record says file_unit
   inch, mm_per_file_unit 25.4 within 1e-12 relative, reader_unit mm (xstep.cascade.unit MM), scale_applied 25.4 within
   1e-12; the volume P1's (19200 + 448 pi mm^3, so 25.4^3 times the volume of the file's own numbers) within 1e-9
   relative and the box [0, 0, 0, 60, 40, 20] mm within 1e-9 mm. (b) P1's millimetre STEP with only its length unit
   rewritten by this test as a CONVERSION_BASED_UNIT 'INCH' of 25.4 mm, its numbers unchanged: the imported volume
   25.4^3 (19200 + 448 pi) mm^3 within 1e-9 relative, the box 25.4 times P1's within 1e-9 relative, the record inch and
   scale 25.4.
P17 (the package's P16) an independent producer: FreeCAD 1.1.3 (tools/engines/engine.py cad_freecad, as the MCP tool
   runs it) pads a 60 x 40 x 8 mm plate from a sketch, pockets a hole of radius 4 mm at (30, 20) through it and rounds
   the vertical edge at the origin at 5 mm, and exports it to STEP; imported by a step feature: one valid solid whose
   volume is FreeCAD's own reported volume_mm3 within 1e-9 relative, the record's file unit mm. (19000 - 78 pi mm^3,
   the closed form, is printed beside it, not judged.) Where FreeCAD is not installed P17 is reported as not run.
P18 (the package's P17) refused with the step feature's id, the reason and no file written: (a) a surface-only STEP
   (P1's plate rewritten by this test as a SHELL_BASED_SURFACE_MODEL of an OPEN_SHELL), the reason saying "no solid";
   (b) a path to no file, "no file"; (c) a path outside the read roots (a link in the test folder to /etc/hosts),
   "read roots"; (d) P1's STEP with --max-step-bytes 1000, "limit"; (e) a "units" key (the file names its own),
   "unit"; (f) a text file that is not STEP, "not a STEP".
P19 heal and solids. (a) heal false refuses a file for which ShapeFix names a repair (reworded 2026-11-05, below;
   it read "heal false leaves the shape as the reader translated it"): P1's STEP with one ADVANCED_FACE's
   orientation flag reversed by this test (one face turned inside out) is refused with heal false ("not a valid solid"),
   nothing written; with heal true it is accepted, the record lists at least one fix in ShapeFix's own words, the solid
   is valid and its volume 19200 + 448 pi mm^3 within 1e-9 relative. (b) a STEP of two disjoint boxes (10 x 10 x 10
   and 20 x 10 x 10 mm, one union): without "solid" refused, the reason naming both solids' volumes; with solid 1 and
   with solid 2 the volumes {1000, 2000} mm^3, each within 1e-9 relative; with "all" 3000 mm^3 within 1e-9 and 2 solids.
First run of P14 to P19, 2026-11-04: P18 (a) to (f) and P19 passed; P14 to P17 failed at the import itself, and the
design was changed openly (the package said "ShapeFix runs only when heal is true"). With the reader's own shape
processing switched off, Open CASCADE's STEP translation does not give a valid solid even of P1's own file (BRepCheck:
NotClosed, UnorientableShape; 17390.44 mm^3 where the file's solid has 20607.43), nor of FreeCAD's (NoCurveOnSurface,
SelfIntersectingWire, UnorientableShape): its reader is built to finish every translation with ShapeFix. Now every
import runs ShapeFix itself, in the open, with a registrar of the messages by which ShapeFix names its repairs (faces
reoriented, wires reversed, seams added, gaps closed); the record keeps the translation's own validity and volume
before it (raw_valid, raw_findings, raw_volume_mm3). heal false accepts a solid only when ShapeFix named no repair, and
refuses one that needed repairs, naming them; heal true accepts the repairs and lists them (repairs). So, amended
openly with the thresholds unchanged: in P14 "the reader's shape processing off and no fixes" now reads "the reader's
shape processing off, ShapeFix run by the import (shape_fix) and no repair named (repairs empty)"; in P19 (a) heal
false is refused because the file needs repairs, the reason saying "repair" where it said "not a valid solid", and
heal true lists at least one repair. P16 (a) also failed in the writer: write.step.unit was set before the first STEP
object existed, and Open CASCADE's controller then set it back to MM; it is now set after the writer is made.
Second run, 2026-11-04: all passed but P16 (a)'s reading of the file: its largest x was 6.28318530718, the u of a 2D
point of a pcurve (parameter space, where u reaches 2 pi), which the test had read as a position. The test now reads
the 3D points only, as the criterion means; nothing else changed.
Review of 2026-11-05, criteria written before the first run of the change, amended only openly below them. Two
reviewers found that heal false gated only the repairs ShapeFix names in messages. P1's STEP with the VERTEX_POINT of
its corner (0, 0, 0) moved 0.5 mm off the two edges that meet there was accepted with heal false: valid, no repair
named, P1's volume, the gap bridged by a vertex tolerance of some 0.5 mm that the record did not show (the 0.01 mm of
shape_fix.max_tolerance_mm bounds what ShapeFix may raise, not what the translation brings). The import now measures
the largest tolerance of any vertex, edge or face (Open CASCADE's ShapeAnalysis_ShapeTolerance), of the translation
before ShapeFix (raw_tolerance_mm) and of the chosen solid after it (tolerance_mm). A solid whose tolerance exceeds
shape_fix.max_tolerance_mm needs heal like a named repair, and with heal the gap is listed among the repairs. What heal
does not gate is said too: ShapeFix's work at the free-shells level that Open CASCADE's translation always needs
(closing and orienting the shells, done without a message; P1's own file is not closed and 17390.44 mm^3 before it) is
taken in both modes, and raw_valid, raw_findings, raw_volume_mm3 and shape_fix.worked_on show it. So:
P19 (a) is reworded, its checks unchanged: "heal false leaves the shape as the reader translated it" is not what runs
   (the solid taken with heal false is ShapeFix's, not the translation); it reads "heal false refuses a file for which
   ShapeFix names a repair".
P19 (b) now also asserts the order: solid 1 is the 1000 mm^3 box and solid 2 the 2000 mm^3 box, the order in which
   the union wrote them and the order of the record's solid_volumes_mm3, each within 1e-9 relative (the two volumes
   were compared sorted, so swapped indices would have passed).
P14 adds: the record's tolerance_mm and raw_tolerance_mm are given, and tolerance_mm is at most
   shape_fix.max_tolerance_mm.
P19 (c) a gap bridged by tolerance: P1's STEP with the VERTEX_POINT at the corner (0, 0, 0) moved by this test to
   (0, 0, 0.5): with heal false refused, the reason saying "tolerance", nothing written; with heal true accepted, one
   valid solid, tolerance_mm at least 0.49 and at most 1 mm, a repair listed whose message says "tolerance", the volume
   P1's (19200 + 448 pi mm^3) within 1e-9 relative. (d) the same corner moved to (0, 0, 0.005), under the limit:
   accepted with heal false, one valid solid, tolerance_mm at least 0.0049 and at most 0.01 mm, repairs empty.
"""
import json, math, pathlib, shutil, struct, subprocess, sys, tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
CAD = ROOT / "build" / "openphysics-cad"
failures = []
PI = math.pi


def check(ok, what):
    print(("  ok    " if ok else "  FAIL  ") + what)
    if not ok:
        failures.append(what)
    return ok


def rel(a, b):
    return abs(a - b) / abs(b)


def run(features, out, result=None, args=(), cwd=None):
    model = {"features": features}
    if result:
        model["result"] = result
    f = out / "model.json"
    f.write_text(json.dumps(model))
    r = subprocess.run([str(CAD), "part", str(f), str(out)] + list(args), capture_output=True, text=True, timeout=300, cwd=cwd)
    try:
        return json.loads(r.stdout.strip().splitlines()[-1])
    except (ValueError, IndexError):
        return {"ok": False, "error": {"message": "no record: %s" % (r.stderr or r.stdout)[-300:]}}


def stl_volume(path):
    b = pathlib.Path(path).read_bytes()
    n = struct.unpack("<I", b[80:84])[0]
    v = 0
    for i in range(n):
        x = struct.unpack("<12f", b[84 + 50 * i:84 + 50 * i + 48])
        a, p, q = x[3:6], x[6:9], x[9:12]
        v += (a[0] * (p[1] * q[2] - p[2] * q[1]) - a[1] * (p[0] * q[2] - p[2] * q[0]) + a[2] * (p[0] * q[1] - p[1] * q[0])) / 6
    return v


PLATE = [
    {"id": "plate", "op": "box", "size_mm": [60, 40, 8]},
    {"id": "boss", "op": "cylinder", "radius_mm": 8, "height_mm": 20, "at_mm": [30, 20, 0], "axis": "z"},
    {"id": "body", "op": "union", "of": ["plate", "boss"]},
    {"id": "bore", "op": "cylinder", "radius_mm": 4, "height_mm": 40, "at_mm": [30, 20, -10], "axis": "z"},
    {"id": "part", "op": "cut", "from": "body", "remove": ["bore"]},
]


def png_info(path):
    """(width, height, bytes, distinct colours in the first rows) of a PNG, or None"""
    import zlib
    b = pathlib.Path(path).read_bytes() if pathlib.Path(path).exists() else b""
    if b[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    w, h = struct.unpack(">II", b[16:24])
    data, i = b"", 8
    while i < len(b):
        n = struct.unpack(">I", b[i:i + 4])[0]
        if b[i + 4:i + 8] == b"IDAT":
            data += b[i + 8:i + 8 + n]
        i += 12 + n
    raw = zlib.decompress(data)
    stride = 1 + 3 * w  # 8-bit RGB; the filter byte left as it is: colours are only counted, not shown
    seen = {raw[r * stride + 1 + 3 * x:r * stride + 4 + 3 * x] for r in range(0, h, 7) for x in range(0, w, 5)}
    return w, h, len(b), len(seen)


def stl_tris(path):
    """[(a, b, c, attribute)] of a binary STL"""
    b = pathlib.Path(path).read_bytes()
    n = struct.unpack("<I", b[80:84])[0]
    out = []
    for i in range(n):
        x = struct.unpack("<12fH", b[84 + 50 * i:84 + 50 * i + 50])
        out.append((x[3:6], x[6:9], x[9:12], x[12]))
    return out


def tri_area(a, b, c):
    u = [b[k] - a[k] for k in range(3)]
    v = [c[k] - a[k] for k in range(3)]
    w = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
    return 0.5 * math.sqrt(sum(q * q for q in w))


def feature(r, fid):
    return next((f for f in r.get("features", []) if f.get("id") == fid), {})


def labels_of(r):
    return (r.get("part") or {}).get("labels") or {}


def platform_reader(tmp, stl, sidecar):
    """improve/platform's own sidecar reader (src/ctl/stltags.c) built here: (ran, accepted, message)"""
    have = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--verify", "-q", "improve/platform"], capture_output=True, text=True)
    if have.returncode:
        return False, False, "improve/platform is not in this repository"
    d = tmp / "platform-reader"
    for f in ["src/core/json.c", "src/core/json.h", "src/core/sbuf.c", "src/core/sbuf.h", "src/core/paths.c", "src/core/paths.h", "src/ctl/stltags.c", "src/ctl/stltags.h"]:
        q = d / f
        q.parent.mkdir(parents=True, exist_ok=True)
        q.write_bytes(subprocess.run(["git", "-C", str(ROOT), "show", "improve/platform:" + f], capture_output=True).stdout)
    (d / "drive.c").write_text(r"""
#include "src/ctl/stltags.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
int main(int argc, char **argv) {
    StlTagTable t; char err[400];
    if (!stltags_read(argv[2], &t, err, sizeof err)) { printf("refused: %s\n", err); return 1; }
    FILE *f = fopen(argv[1], "rb"); unsigned char head[84];
    if (!f || fread(head, 1, 84, f) != 84) return 2;
    uint32_t n; memcpy(&n, head + 80, 4);
    uint16_t *attr = malloc(2 * (size_t)n); unsigned char rec[50];
    for (uint32_t k = 0; k < n; k++) { if (fread(rec, 1, 50, f) != 50) return 2; attr[k] = (uint16_t)(rec[48] | rec[49] << 8); }
    int unused = 0;
    if (!stltags_check(&t, attr, n, argv[3], &unused, err, sizeof err)) { printf("refused: %s\n", err); return 1; }
    printf("accepted: %d tags, %u triangles, %d unused\n", t.n, n, unused);
    return 0;
}
""")
    cc = subprocess.run(["cc", "-std=c11", "-O1", "-o", str(d / "drive"), str(d / "drive.c"), str(d / "src/ctl/stltags.c"), str(d / "src/core/json.c"),
                         str(d / "src/core/sbuf.c"), str(d / "src/core/paths.c"), "-lm"], capture_output=True, text=True, cwd=str(d))
    if cc.returncode:
        return False, False, "could not build it: " + cc.stderr[-300:]
    import hashlib
    sha = hashlib.sha256(pathlib.Path(stl).read_bytes()).hexdigest()
    r = subprocess.run([str(d / "drive"), str(stl), str(sidecar), sha], capture_output=True, text=True)
    return True, r.returncode == 0, r.stdout.strip()


def smooth_tests(tmp):
    print("P8 sketches of segments")
    R, z0, z1 = 20.0, -10.0, 12.0
    r0, r1 = math.sqrt(R * R - z0 * z0), math.sqrt(R * R - z1 * z1)
    zone = PI * (R * R * (z1 - z0) - (z1 ** 3 - z0 ** 3) / 3)
    for form, arc in (("centre", {"arc_to_mm": [r1, z1], "centre_mm": [0, 0], "turn": "ccw"}), ("via", {"arc_to_mm": [r1, z1], "via_mm": [R, 0]})):
        r = run([{"id": "s", "op": "sketch", "plane": "xz", "start_mm": [0, z0], "segments": [{"line_to_mm": [r0, z0]}, arc, {"line_to_mm": [0, z1]}]},
                 {"id": "zone", "op": "revolve", "sketch": "s", "axis": "z"}], tmp)
        part = r.get("part") or {}
        sph = [f for f in part.get("named_faces", []) if f.get("kind") == "sphere"]
        v = part.get("volume_mm3", float("nan"))
        check(r.get("ok") and rel(v, zone) < 1e-9 and len(sph) == 1 and abs(sph[0].get("radius_mm", 0) - R) < 1e-9 and part.get("faces", 99) <= 4,
              "(a) arc by its %s: %.10g mm^3 against %.10g (relative %.1e), %s faces, sphere %s" % (form, v, zone, rel(v, zone) if v == v else 1, part.get("faces"),
                                                                                                   sph[0].get("radius_mm") if sph else None))
        if not r.get("ok"):
            print("        %s" % r.get("error"))
    rz = lambda z: 5 + 0.05 * z * z
    want = PI * (25 * 20 + 2 * 5 * 0.05 * 2000 / 3 + 0.0025 * 40000)
    zs = list(range(-10, 11))
    r = run([{"id": "s", "op": "sketch", "plane": "xz", "start_mm": [0, -10], "segments": [
                {"line_to_mm": [rz(-10), -10]},
                {"spline_through_mm": [[rz(z), z] for z in zs[1:]], "start_tangent": [-1, 1], "end_tangent": [1, 1], "name": "bell"},
                {"line_to_mm": [0, 10]}]},
             {"id": "body", "op": "revolve", "sketch": "s", "axis": "z"}], tmp)
    part = r.get("part") or {}
    v = part.get("volume_mm3", float("nan"))
    check(r.get("ok") and rel(v, want) < 1e-5 and part.get("faces", 99) <= 4,
          "(b) spline through 21 points of a parabola, revolved: %.10g mm^3 against %.10g (relative %.1e), %s faces, labels %s" % (
              v, want, rel(v, want) if v == v else 1, part.get("faces"), sorted(labels_of(r))))
    if not r.get("ok"):
        print("        %s" % r.get("error"))
    r = run([{"id": "s", "op": "sketch", "plane": "xz", "points_mm": [[0, -10]] + [[rz(z), z] for z in zs] + [[0, 10]]},
             {"id": "body", "op": "revolve", "sketch": "s", "axis": "z"}], tmp)
    pv = (r.get("part") or {}).get("volume_mm3", float("nan"))
    print("  note  the polygon through the same points, as before: %.10g mm^3 (relative %.1e), %s faces" % (pv, rel(pv, want) if pv == pv else 1, (r.get("part") or {}).get("faces")))
    L, rr, h = 30.0, 5.0, 4.0
    r = run([{"id": "s", "op": "sketch", "plane": "xy", "start_mm": [0, -rr], "segments": [
                {"line_to_mm": [L, -rr]}, {"arc_to_mm": [L, rr], "centre_mm": [L, 0], "turn": "ccw", "name": "end_round"},
                {"line_to_mm": [0, rr]}, {"arc_to_mm": [0, -rr], "centre_mm": [0, 0], "turn": "ccw", "name": "start_round"}]},
             {"id": "slot", "op": "extrude", "sketch": "s", "distance_mm": h}], tmp)
    part = r.get("part") or {}
    want = (2 * rr * L + PI * rr * rr) * h
    v = part.get("volume_mm3", float("nan"))
    cyl = [f for f in part.get("named_faces", []) if f.get("kind") == "cylinder"]
    check(r.get("ok") and rel(v, want) < 1e-9 and part.get("faces") == 6 and len(cyl) == 2,
          "(c) a slot extruded: %.10g mm^3 against %.10g, %s faces, %d cylinders, labels %s" % (v, want, part.get("faces"), len(cyl), sorted(labels_of(r))))

    print("P9 the profile shell")
    xs = list(range(-12, 15))
    contour = [[x, math.sqrt(400 - x * x)] for x in xs]
    tan = lambda x: [1, -x / math.sqrt(400 - x * x)]
    shell_a = {"id": "shell", "op": "revolve_profile_shell", "contour_mm": contour, "start_tangent": tan(-12), "end_tangent": tan(14), "wall_mm": 2}
    r = run([shell_a], tmp)
    part, fe = r.get("part") or {}, feature(r, "shell")
    want = PI * (22 ** 2 - 20 ** 2) * 26
    v = part.get("volume_mm3", float("nan"))
    lab = labels_of(r)
    ia = (lab.get("inner_wall") or {}).get("area_mm2", float("nan"))
    va = v
    check(r.get("ok") and rel(v, want) < 1e-5, "(a) a spherical contour, a wall of 2 square to it: %.10g mm^3 against %.10g (relative %.1e)" % (v, want, rel(v, want) if v == v else 1))
    if not r.get("ok"):
        print("        %s" % r.get("error"))
    check(rel(ia, PI * 40 * 26) < 1e-5 if ia == ia else False, "    inner_wall %.10g mm^2 against %.10g" % (ia, PI * 40 * 26))
    check(abs(fe.get("wall_min_mm", 0) - 2) < 1e-4, "    the least wall %.8f mm" % fe.get("wall_min_mm", float("nan")))
    check(all(k in lab for k in ("inner_wall", "outer_wall", "inlet_face", "exit_face")) and part.get("faces", 99) <= 8 and part.get("solids") == 1 and part.get("valid")
          and (r.get("stl") or {}).get("closed_manifold"),
          "    named %s, %s faces, %s valid solid(s), STL closed %s" % (sorted(lab), part.get("faces"), part.get("solids"), (r.get("stl") or {}).get("closed_manifold")))

    pts = [(0.0, 12.0), (15.0, 6.0), (40.0, 14.0)]
    t, R1, h1, R2, h2, nb, rb = 2.0, 22.0, 4.0, 24.0, 3.0, 6, 1.5

    def r_at(x):
        for (xa, ra), (xb, rb_) in zip(pts, pts[1:]):
            if x <= xb:
                return ra + (x - xa) / (xb - xa) * (rb_ - ra)
        return pts[-1][1]

    def integral(f, a, b, n=2000):  # Simpson on each linear piece: exact for the quadratics integrated here
        cuts = sorted({a, b} | {x for x, _ in pts if a < x < b})
        tot = 0.0
        for p, q in zip(cuts, cuts[1:]):
            m = 0.5 * (p + q)
            tot += (q - p) / 6 * (f(p) + 4 * f(m) + f(q))
        return tot
    want = (PI * integral(lambda x: (r_at(x) + t) ** 2 - r_at(x) ** 2, h1, 40 - h2) + PI * integral(lambda x: R1 * R1 - r_at(x) ** 2, 0, h1)
            + PI * integral(lambda x: R2 * R2 - r_at(x) ** 2, 40 - h2, 40) - nb * PI * rb * rb * h1)
    out_b = tmp / "shell-b"
    out_b.mkdir()
    r = run([{"id": "nozzle", "op": "revolve_profile_shell", "contour_mm": [list(p) for p in pts], "contour_curve": "polyline", "wall_mm": t, "wall_measured": "radial",
              "inlet_flange": {"outer_radius_mm": R1, "thickness_mm": h1, "bolts": {"count": nb, "circle_radius_mm": 18, "hole_radius_mm": rb}},
              "exit_flange": {"outer_radius_mm": R2, "thickness_mm": h2}}], out_b)
    part = r.get("part") or {}
    v = part.get("volume_mm3", float("nan"))
    lab = labels_of(r)
    names = ["inner_wall", "outer_wall", "inlet_face", "exit_face", "flange_inlet_rim", "flange_inlet_back", "flange_exit_rim", "flange_exit_back", "flange_inlet_bolts"]
    bolts = [f for f in part.get("named_faces", []) if f.get("label") == "flange_inlet_bolts" and f.get("kind") == "cylinder" and abs(f.get("radius_mm", 0) - rb) < 1e-9]
    check(r.get("ok") and rel(v, want) < 1e-9, "(b) polyline, radial wall, two flanges, six bolts: %.10g mm^3 against %.10g (relative %.1e)" % (v, want, rel(v, want) if v == v else 1))
    if not r.get("ok"):
        print("        %s" % r.get("error"))
    check(all(k in lab for k in names) and len(bolts) == nb, "    named %s; %d bolt cylinders" % (sorted(lab), len(bolts)))
    rec_b = r

    rp = lambda x: 4 + 0.02 * (x - 20) ** 2
    t = 1.5
    want = PI * (2 * t * (160 + 0.02 * 2 * 8000 / 3) + t * t * 40)
    r = run([{"id": "bell", "op": "revolve_profile_shell", "contour_mm": [[x, rp(x)] for x in range(0, 41, 2)], "start_tangent": [1, -0.8], "end_tangent": [1, 0.8],
              "wall_mm": t, "wall_measured": "radial"}], tmp)
    part = r.get("part") or {}
    v = part.get("volume_mm3", float("nan"))
    check(r.get("ok") and rel(v, want) < 1e-5 and part.get("faces", 99) <= 6,
          "(c) a parabolic contour, radial wall 1.5: %.10g mm^3 against %.10g (relative %.1e), %s faces" % (v, want, rel(v, want) if v == v else 1, part.get("faces")))
    if not r.get("ok"):
        print("        %s" % r.get("error"))
    r = run([dict(shell_a, axis="x", axis_point_mm=[5, 0, 0])], tmp)
    part = r.get("part") or {}
    v, box = part.get("volume_mm3", float("nan")), part.get("box_mm", [0] * 6)
    check(r.get("ok") and rel(v, va) < 1e-9 and abs(box[0] - (5 - 12)) < 1e-6 and abs(box[3] - box[0] - 26) < 1e-6,
          "(d) along x through (5, 0, 0): %.10g mm^3 against (a)'s %.10g, x from %.6g to %.6g" % (v, va, box[0], box[3]))
    folds = [[x / 10, 6 - math.sqrt(1 - (x / 10) ** 2)] for x in range(-9, 10)]
    for what, f, word in (
            ("a wall folding round a tight throat", {"contour_mm": folds, "wall_mm": 2}, "folds"),
            ("a flange no wider than the wall", {"contour_mm": [[0, 10], [20, 10]], "wall_mm": 2, "inlet_flange": {"outer_radius_mm": 11, "thickness_mm": 2}}, "outer_radius_mm"),
            ("axial positions that do not increase", {"contour_mm": [[0, 10], [5, 10], [4, 11]], "wall_mm": 2}, "increase")):
        out = tmp / ("refuse-shell-" + word)
        out.mkdir()
        r = run([dict({"id": "s", "op": "revolve_profile_shell"}, **f)], out)
        err = r.get("error") or {}
        wrote = sorted(p.name for p in out.iterdir() if p.name != "model.json")
        check(r.get("ok") is False and err.get("feature") == "s" and word in err.get("message", "") and not wrote,
              "(e) %s refused: %s; files written %s" % (what, err.get("message"), wrote))

    print("P10 helix and sweep")
    Rh, p, n = 10.0, 8.0, 3
    Lh = n * math.hypot(2 * PI * Rh, p)
    helix = {"id": "hx", "op": "helix", "radius_mm": Rh, "pitch_mm": p, "turns": n}
    r = run([helix, {"id": "ch", "op": "sweep", "path": "hx", "profile": {"circle": {"radius_mm": 1.5}}, "name": "channel"}], tmp)
    lh = feature(r, "hx").get("length_mm", float("nan"))
    check(rel(lh, Lh) < 1e-6 if lh == lh else False, "(a) the helix: %.10g mm against %.10g (relative %.1e)" % (lh, Lh, rel(lh, Lh) if lh == lh else 1))
    part = r.get("part") or {}
    v = part.get("volume_mm3", float("nan"))
    want = PI * 1.5 ** 2 * Lh
    check(r.get("ok") and rel(v, want) < 1e-4 and part.get("solids") == 1 and part.get("valid") and "channel" in labels_of(r),
          "(b) a circle of 1.5 along it: %.10g mm^3 against %.10g (relative %.1e), named %s" % (v, want, rel(v, want) if v == v else 1, sorted(labels_of(r))))
    if not r.get("ok"):
        print("        %s" % r.get("error"))
    out_c = tmp / "channel"
    out_c.mkdir()
    r = run([helix, {"id": "ch", "op": "sweep", "path": "hx", "profile": {"circle": {"radius_mm": 1.5}}, "name": "channel"},
             {"id": "body", "op": "cylinder", "radius_mm": 14, "height_mm": 34, "at_mm": [0, 0, -5]},
             {"id": "part", "op": "cut", "from": "body", "remove": ["ch"]}], out_c)
    part = r.get("part") or {}
    v = part.get("volume_mm3", float("nan"))
    want = PI * 14 ** 2 * 34 - PI * 1.5 ** 2 * Lh
    check(r.get("ok") and abs(v - want) / (PI * 1.5 ** 2 * Lh) < 1e-4 and "channel" in labels_of(r),
          "(c) the channel inside a cylinder: %.10g mm^3 against %.10g (%.1e of the channel), named %s" % (v, want, abs(v - want) / (PI * 1.5 ** 2 * Lh) if v == v else 1, sorted(labels_of(r))))
    if r.get("ok"):
        m = subprocess.run([str(CAD), "measure", str(out_c / "part.step")], capture_output=True, text=True, timeout=120)
        mp = (json.loads(m.stdout.strip().splitlines()[-1]) if m.stdout.strip() else {}).get("part", {})
        check(mp.get("solids") == 1 and mp.get("valid") and rel(mp.get("volume_mm3", 0), v) < 1e-9 and (r.get("stl") or {}).get("closed_manifold"),
              "    STEP read back: %s solid(s), valid %s, %.10g mm^3; STL closed %s" % (mp.get("solids"), mp.get("valid"), mp.get("volume_mm3", float("nan")),
                                                                                     (r.get("stl") or {}).get("closed_manifold")))
    else:
        check(False, "    STEP read back: no part")
    r = run([helix, {"id": "ch", "op": "sweep", "path": "hx", "profile": {"rectangle": {"width_mm": 2, "height_mm": 1.5}}}], tmp)
    v = (r.get("part") or {}).get("volume_mm3", float("nan"))
    check(r.get("ok") and rel(v, 3 * Lh) < 1e-4, "(d) a 2 x 1.5 rectangle along it: %.10g mm^3 against %.10g (relative %.1e)" % (v, 3 * Lh, rel(v, 3 * Lh) if v == v else 1))
    r = run([{"id": "line", "op": "path", "points_mm": [[0, 0, 0], [0, 0, 50]]}, {"id": "rod", "op": "sweep", "path": "line", "profile": {"circle": {"radius_mm": 2}}}], tmp)
    v = (r.get("part") or {}).get("volume_mm3", float("nan"))
    check(r.get("ok") and rel(v, PI * 4 * 50) < 1e-6, "(e) a straight path: %.10g mm^3 against %.10g" % (v, PI * 200))
    out = tmp / "refuse-sweep"
    out.mkdir()
    r = run([helix, {"id": "ch", "op": "sweep", "path": "hx", "profile": {"circle": {"radius_mm": 5}}}], out)
    err = r.get("error") or {}
    wrote = sorted(q.name for q in out.iterdir() if q.name != "model.json")
    check(r.get("ok") is False and err.get("feature") == "ch" and "touch" in err.get("message", "") and not wrote, "(f) a circle of 5 along a pitch of 8 refused: %s" % err.get("message"))

    print("P11 the tag sidecar")
    stl, side = out_b / "part.stl", out_b / "part.stl.tags.json"
    ok = rec_b.get("ok") and stl.exists() and side.exists()
    sc = json.loads(side.read_text()) if ok else {}
    tris = stl_tris(stl) if ok else []
    import hashlib
    sha = hashlib.sha256(stl.read_bytes()).hexdigest() if ok else ""
    tags = sc.get("tags") or {}
    import re
    names_ok = len(set(tags.values())) == len(tags) and all(re.fullmatch(r"[A-Za-z0-9_.:/-]{1,63}", n) for n in tags.values()) and all(re.fullmatch(r"[1-9][0-9]{0,4}", k) and int(k) <= 65535 for k in tags)
    check(ok and set(sc) == {"format", "generator", "description", "triangles", "stl_sha256", "tags"} and sc.get("format") == "openphysicsai-stl-tags/1"
          and sc.get("triangles") == len(tris) and sc.get("stl_sha256") == sha and names_ok,
          "keys %s, format %s, %s triangles (STL %d), SHA-256 %s, names valid and unique %s" % (sorted(sc), sc.get("format"), sc.get("triangles"), len(tris),
                                                                                                 "matches" if sc.get("stl_sha256") == sha else "differs", names_ok))
    ids = {a for _, _, _, a in tris}
    check(ok and 0 not in ids and all(str(i) in tags for i in ids), "every triangle tagged with a named id (%d ids used, %d named)" % (len(ids), len(tags)))
    area = {}
    for a, b, c, g in tris:
        area[tags.get(str(g), "?")] = area.get(tags.get(str(g), "?"), 0) + tri_area(a, b, c)
    worst = max((rel(area.get(k, 0), v["area_mm2"]), k) for k, v in labels_of(rec_b).items()) if labels_of(rec_b) else (1, "none")
    check(ok and worst[0] < 1e-3, "each label's triangles against its faces' area: worst %s at %.1e" % (worst[1], worst[0]))
    ran, accepted, msg = platform_reader(tmp, stl, side) if ok else (False, False, "no STL")
    if ran:
        check(accepted, "improve/platform's own reader: %s" % msg)
    else:
        print("  note  improve/platform's reader not run: %s" % msg)

    print("P12 pictures")
    pi = png_info(out_b / "part.png")
    check(pi is not None and pi[0] <= 1200 and pi[1] <= 1200 and pi[2] < 400000 and pi[3] > 8, "part.png: %s" % (("%d x %d px, %d bytes, %d colours sampled" % pi) if pi else "missing"))
    req = tmp / "check.json"
    req.write_text(json.dumps({"part": str(out_b / "part.step"), "process": "powder_bed_fusion", "overhang_deg": 45, "min_wall_mm": 0.4}))
    out = tmp / "check"
    out.mkdir()
    c = subprocess.run([str(CAD), "check", str(req), str(out)], capture_output=True, text=True, timeout=600)
    cr = json.loads(c.stdout.strip().splitlines()[-1]) if c.stdout.strip() else {}
    pi = png_info(((cr.get("files") or {}).get("preview_png")) or out / "check.png")
    check(cr.get("ok") and pi is not None and pi[0] <= 1200 and pi[1] <= 1200 and pi[2] < 400000 and pi[3] > 8,
          "check.png: %s" % (("%d x %d px, %d bytes, %d colours sampled" % pi) if pi else "missing: %s" % cr.get("error")))

    print("P13 names carried through operations")
    r = run([{"id": "plate", "op": "box", "size_mm": [60, 40, 8]},
             {"id": "named", "op": "name_faces", "of": "plate", "faces": {"extreme": "+z", "kind": "plane"}, "name": "top"},
             {"id": "bore", "op": "cylinder", "radius_mm": 4, "height_mm": 40, "at_mm": [30, 20, -10]},
             {"id": "holed", "op": "cut", "from": "named", "remove": ["bore"]},
             {"id": "round", "op": "fillet", "of": "holed", "edges": {"parallel": "z", "between": "planes"}, "radius_mm": 5},
             {"id": "again", "op": "name_faces", "of": "round", "faces": {"label": "top"}, "name": "top_again"}], tmp, result="round")
    top = labels_of(r).get("top") or {}
    want = 2400 - 16 * PI - 4 * (25 - 25 * PI / 4)
    check(r.get("ok") and top.get("faces") == 1 and rel(top.get("area_mm2", 0), want) < 1e-9 and feature(r, "again").get("chosen") == 1,
          "top: %s face(s), %.10g mm^2 against %.10g; the selector by label chose %s" % (top.get("faces"), top.get("area_mm2", float("nan")), want, feature(r, "again").get("chosen")))


def written(out):
    return sorted(p.name for p in out.iterdir() if p.name != "model.json")


def fresh(tmp, name):
    d = tmp / name
    d.mkdir()
    return d


def inch_unit(text):
    """the same STEP with its millimetre length unit declared as a conversion-based INCH of 25.4 mm, numbers unchanged"""
    import re
    m = re.search(r"#(\d+)\s*=\s*\(\s*LENGTH_UNIT\(\)\s*NAMED_UNIT\(\*\)\s*SI_UNIT\(\.MILLI\.,\.METRE\.\)\s*\)\s*;", text)
    if not m:
        return None
    top = max(int(x) for x in re.findall(r"^#(\d+)\s*=", text, re.M))
    a, b, c = top + 1, top + 2, top + 3
    unit = "#%s = ( CONVERSION_BASED_UNIT('INCH',#%d) LENGTH_UNIT() NAMED_UNIT(#%d) );" % (m.group(1), a, b)
    extra = ("#%d = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#%d);\n#%d = DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n"
             "#%d = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n" % (a, c, b, c))
    text = text[:m.start()] + unit + text[m.end():]
    k = text.index("ENDSEC;", text.index("DATA;"))
    return text[:k] + extra + text[k:]


def step_tests(tmp):
    import os, re
    P1V = 19200 + 448 * PI
    src = fresh(tmp, "step-src")
    p1 = run(PLATE, src)
    p1step = src / "part.step"
    p1p = p1.get("part") or {}

    print("P14 a STEP file as a feature: P1's part read back")
    r = run([{"id": "imp", "op": "step", "path": str(p1step)}], fresh(tmp, "step-p14"))
    part, st = r.get("part") or {}, feature(r, "imp").get("step") or {}
    v, a = part.get("volume_mm3", float("nan")), part.get("area_mm2", float("nan"))
    check(r.get("ok") and part.get("solids") == 1 and part.get("valid") and rel(v, p1p.get("volume_mm3", 1)) < 1e-9
          and rel(a, p1p.get("area_mm2", 1)) < 1e-9 and part.get("faces") == p1p.get("faces"),
          "one valid solid: %.10g mm^3 (P1 %.10g), %.10g mm^2 (P1 %.10g), %s faces (P1 %s)" % (v, p1p.get("volume_mm3", float("nan")), a,
                                                                                             p1p.get("area_mm2", float("nan")), part.get("faces"), p1p.get("faces")))
    if not r.get("ok"):
        print("        %s" % r.get("error"))
    mine = sorted((f.get("kind"), f.get("area_mm2", 0)) for f in part.get("named_faces", []))
    theirs = sorted((f.get("kind"), f.get("area_mm2", 0)) for f in p1p.get("named_faces", []))
    worst = max((rel(x[1], y[1]) for x, y in zip(mine, theirs)), default=1)
    check(len(mine) == len(theirs) and [k for k, _ in mine] == [k for k, _ in theirs] and worst < 1e-9,
          "face kinds %s, each face's area within %.1e" % ([k for k, _ in mine], worst))
    check(st.get("file_unit") == "mm" and abs(st.get("mm_per_file_unit", 0) - 1) < 1e-12 and st.get("reader_unit") == "mm"
          and abs(st.get("reader_unit_mm", 0) - 1) < 1e-12 and abs(st.get("scale_applied", 0) - 1) < 1e-12 and st.get("solids_in_file") == 1
          and st.get("heal") is False and st.get("shape_processing") == "off" and bool(st.get("shape_fix")) and st.get("repairs") == [],
          "the record: file unit %s (%s mm), reader %s (%s mm), scale %s, %s solid(s), heal %s, shape processing %s, ShapeFix run %s, repairs %s" % (
              st.get("file_unit"), st.get("mm_per_file_unit"), st.get("reader_unit"), st.get("reader_unit_mm"), st.get("scale_applied"),
              st.get("solids_in_file"), st.get("heal"), st.get("shape_processing"), bool(st.get("shape_fix")), st.get("repairs")))
    print("  note  the translation before ShapeFix: valid %s (%s), %s mm^3; ShapeFix worked on %s" % (
        st.get("raw_valid"), st.get("raw_findings", "no finding"), st.get("raw_volume_mm3"), (st.get("shape_fix") or {}).get("worked_on")))
    tol, rawtol, lim = st.get("tolerance_mm"), st.get("raw_tolerance_mm"), (st.get("shape_fix") or {}).get("max_tolerance_mm")
    check(isinstance(tol, (int, float)) and isinstance(rawtol, (int, float)) and isinstance(lim, (int, float)) and tol <= lim,
          "tolerances: the solid's largest %s mm (the limit %s mm), the translation's %s mm" % (tol, lim, rawtol))
    nf = part.get("named_faces", [])
    check(bool(nf) and all(f.get("name") == "F%d" % (i + 1) and "label" not in f for i, f in enumerate(nf)),
          "faces named by place: %s" % [f.get("name") for f in nf])
    V = v

    print("P15 a hole cut into the imported part, and its faces named")
    out = fresh(tmp, "step-p15")
    r = run([{"id": "imp", "op": "step", "path": str(p1step)},
             {"id": "drill", "op": "cylinder", "radius_mm": 3, "height_mm": 10, "at_mm": [10, 10, -1]},
             {"id": "holed", "op": "cut", "from": "imp", "remove": ["drill"]},
             {"id": "n1", "op": "name_faces", "of": "holed", "faces": {"kind": "cylinder", "near_mm": [10, 10, 4]}, "name": "hole3"},
             {"id": "n2", "op": "name_faces", "of": "n1", "faces": {"extreme": "+z", "kind": "plane"}, "name": "boss_top"}], out)
    part, lab = r.get("part") or {}, labels_of(r)
    v = part.get("volume_mm3", float("nan"))
    want = V - 72 * PI
    check(r.get("ok") and rel(v, want) < 1e-9, "%.10g mm^3 against V - 72 pi = %.10g (relative %.1e)" % (v, want, rel(v, want) if v == v else 1))
    if not r.get("ok"):
        print("        %s" % r.get("error"))
    h3, bt = lab.get("hole3") or {}, lab.get("boss_top") or {}
    check(h3.get("faces") == 1 and rel(h3.get("area_mm2", 0), 48 * PI) < 1e-9 and bt.get("faces") == 1,
          "hole3: %s face(s), %.10g mm^2 against 48 pi; boss_top: %s face(s)" % (h3.get("faces"), h3.get("area_mm2", float("nan")), bt.get("faces")))
    side = out / "part.stl.tags.json"
    tags = set((json.loads(side.read_text()).get("tags") or {}).values()) if side.exists() else set()
    check({"hole3", "boss_top"} <= tags and (r.get("stl") or {}).get("closed_manifold"),
          "the sidecar names %s; the STL closed and manifold %s" % (sorted(t for t in tags if not re.fullmatch(r"F\d+", t)), (r.get("stl") or {}).get("closed_manifold")))

    print("P16 units carried by the file")
    inch = fresh(tmp, "step-inch")
    ri = run(PLATE, inch, args=["--step-unit", "inch"])
    txt = (inch / "part.step").read_text() if (inch / "part.step").exists() else ""
    names = re.findall(r"CONVERSION_BASED_UNIT\s*\(\s*'([^']*)'", txt)
    num = r"[-+0-9.Ee]+"
    xs = [float(x) for x in re.findall(r"CARTESIAN_POINT\s*\(\s*'[^']*'\s*,\s*\(\s*(%s)\s*,\s*%s\s*,\s*%s\s*\)" % (num, num, num), txt)]
    xmax = max(xs) if xs else float("nan")
    check(ri.get("ok") and "INCH" in names and rel(xmax, 60 / 25.4) < 1e-9,
          "(a) written with write.step.unit INCH: the file's units %s, its largest x %.13g against 60 / 25.4 = %.13g" % (names, xmax, 60 / 25.4))
    r = run([{"id": "imp", "op": "step", "path": str(inch / "part.step")}], fresh(tmp, "step-p16a"))
    part, st = r.get("part") or {}, feature(r, "imp").get("step") or {}
    v, box = part.get("volume_mm3", float("nan")), part.get("box_mm", [float("nan")] * 6)
    check(r.get("ok") and st.get("file_unit") == "inch" and rel(st.get("mm_per_file_unit", 0), 25.4) < 1e-12 and st.get("reader_unit") == "mm"
          and rel(st.get("scale_applied", 0), 25.4) < 1e-12,
          "    the record: file unit %s (%s, %s mm), reader %s, scale %s" % (st.get("file_unit"), st.get("file_units"), st.get("mm_per_file_unit"),
                                                                           st.get("reader_unit"), st.get("scale_applied")))
    if not r.get("ok"):
        print("        %s" % r.get("error"))
    check(rel(v, P1V) < 1e-9 and max(abs(b - w) for b, w in zip(box, [0, 0, 0, 60, 40, 20])) < 1e-9,
          "    %.10g mm^3 against %.10g (relative %.1e), box %s mm" % (v, P1V, rel(v, P1V) if v == v else 1, box))
    redo = inch_unit(p1step.read_text())
    relabelled = tmp / "p1-numbers-in-inch.step"
    if redo:
        relabelled.write_text(redo)
    r = run([{"id": "imp", "op": "step", "path": str(relabelled)}], fresh(tmp, "step-p16b"))
    part, st = r.get("part") or {}, feature(r, "imp").get("step") or {}
    v, box = part.get("volume_mm3", float("nan")), part.get("box_mm", [float("nan")] * 6)
    want = 25.4 ** 3 * P1V
    boxw = [25.4 * x for x in (p1p.get("box_mm") or [0] * 6)]
    check(bool(redo) and r.get("ok") and rel(v, want) < 1e-9 and all(abs(b - w) <= 1e-9 * max(1, abs(w)) for b, w in zip(box, boxw))
          and st.get("file_unit") == "inch" and rel(st.get("scale_applied", 0), 25.4) < 1e-12,
          "(b) P1's numbers declared inches: %.10g mm^3 against 25.4^3 x %.10g = %.10g (relative %.1e), box %s, file unit %s, scale %s" % (
              v, P1V, want, rel(v, want) if v == v else 1, box, st.get("file_unit"), st.get("scale_applied")))
    if not r.get("ok"):
        print("        %s" % r.get("error"))

    print("P17 a part made by FreeCAD")
    fc = pathlib.Path.home() / ".openphysicsai" / "engines" / "mamba" / "envs" / "freecad" / "bin" / "freecadcmd"
    if not fc.exists():
        print("  note  not run: FreeCAD is not installed (python3 tools/engines/engines.py install freecad)")
    else:
        fdir = fresh(tmp, "freecad")
        req = fdir / "request.json"
        req.write_text(json.dumps({"name": "fcplate", "model": {"parts": [{"name": "fcplate", "features": [
            {"id": "s", "op": "sketch", "plane": "XY", "shapes": [{"rectangle": {"corner_mm": [0, 0], "size_mm": [60, 40]}}]},
            {"id": "p", "op": "pad", "sketch": "s", "length_mm": 8},
            {"id": "h", "op": "sketch", "plane": "XY", "offset_mm": 8, "shapes": [{"circle": {"centre_mm": [30, 20], "radius_mm": 4}}]},
            {"id": "k", "op": "pocket", "sketch": "h", "through_all": True},
            {"id": "f", "op": "fillet", "edges": {"parallel": "z", "near_mm": [0, 0, 4], "count": 1}, "radius_mm": 5}]}]}}))
        e = subprocess.run([sys.executable, str(ROOT / "tools" / "engines" / "engine.py"), "cad_freecad", str(req), str(fdir)],
                           capture_output=True, text=True, timeout=900)
        lines = [l for l in e.stdout.splitlines() if l.startswith("{")]
        fr = json.loads(lines[-1]) if lines else {"ok": False, "error": {"message": (e.stderr or e.stdout)[-300:]}}
        fp = (fr.get("parts") or {}).get("fcplate") or {}
        fv, fstep = fp.get("volume_mm3", float("nan")), (fp.get("files") or {}).get("step", "")
        if not fr.get("ok"):
            print("        FreeCAD: %s" % fr.get("error"))
        r = run([{"id": "imp", "op": "step", "path": fstep}], fresh(tmp, "step-p17"))
        part, st = r.get("part") or {}, feature(r, "imp").get("step") or {}
        v = part.get("volume_mm3", float("nan"))
        check(fr.get("ok") and r.get("ok") and part.get("solids") == 1 and part.get("valid") and rel(v, fv) < 1e-9 and st.get("file_unit") == "mm",
              "FreeCAD %s: %.12g mm^3; imported %.12g mm^3 (relative %.1e), %s valid solid(s), file unit %s" % (
                  fr.get("version"), fv, v, rel(v, fv) if v == v and fv == fv else 1, part.get("solids"), st.get("file_unit")))
        if not r.get("ok"):
            print("        %s" % r.get("error"))
        print("  note  the closed form 19000 - 78 pi = %.12g mm^3 (FreeCAD relative %.1e)" % (19000 - 78 * PI, rel(fv, 19000 - 78 * PI) if fv == fv else 1))

    print("P18 refusals")
    txt = p1step.read_text()
    surf = re.sub(r"MANIFOLD_SOLID_BREP\('([^']*)',(#\d+)\)", r"SHELL_BASED_SURFACE_MODEL('\1',(\2))", txt)
    surf = surf.replace("CLOSED_SHELL", "OPEN_SHELL").replace("ADVANCED_BREP_SHAPE_REPRESENTATION", "MANIFOLD_SURFACE_SHAPE_REPRESENTATION")
    (tmp / "surfaces.step").write_text(surf)
    link = tmp / "outside.step"
    os.symlink("/etc/hosts", link)
    (tmp / "notes.step").write_text("these are notes, not a STEP file\n")
    cases = [("a surface-only STEP", {"path": str(tmp / "surfaces.step")}, (), "no solid", surf != txt),
             ("a path to no file", {"path": str(tmp / "nothing-here.step")}, (), "no file", True),
             ("a path outside the read roots", {"path": str(link)}, (), "read roots", True),
             ("a file over the size limit", {"path": str(p1step)}, ("--max-step-bytes", "1000"), "limit", True),
             ("a unit given beside the file", {"path": str(p1step), "units": "mm"}, (), "unit", True),
             ("a file that is not STEP", {"path": str(tmp / "notes.step")}, (), "not a STEP", True)]
    for k, (what, f, args, word, made) in enumerate(cases):
        out = fresh(tmp, "refuse-step-%d" % k)
        r = run([dict({"id": "imp", "op": "step"}, **f)], out, args=args, cwd=str(tmp))
        err = r.get("error") or {}
        check(made and r.get("ok") is False and err.get("feature") == "imp" and word in err.get("message", "") and not written(out),
              "(%s) %s refused: %s; files written %s" % ("abcdef"[k], what, err.get("message"), written(out)))

    print("P19 heal and the choice of solids")
    flipped, n = re.subn(r"(ADVANCED_FACE\('[^']*',\([^)]*\),#\d+,\.)([TF])(\.\))", lambda m: m.group(1) + ("F" if m.group(2) == "T" else "T") + m.group(3), txt, count=1)
    (tmp / "flipped.step").write_text(flipped)
    out = fresh(tmp, "step-p19-noheal")
    r = run([{"id": "imp", "op": "step", "path": str(tmp / "flipped.step")}], out)
    err = r.get("error") or {}
    check(n == 1 and r.get("ok") is False and err.get("feature") == "imp" and "repair" in err.get("message", "") and not written(out),
          "(a) one face turned inside out, heal false: refused: %s; files written %s" % (err.get("message"), written(out)))
    r = run([{"id": "imp", "op": "step", "path": str(tmp / "flipped.step"), "heal": True}], fresh(tmp, "step-p19-heal"))
    part, st = r.get("part") or {}, feature(r, "imp").get("step") or {}
    v = part.get("volume_mm3", float("nan"))
    fixes = st.get("repairs") or []
    check(r.get("ok") and len(fixes) >= 1 and all(x.get("message") for x in fixes) and part.get("valid") and rel(v, P1V) < 1e-9,
          "    heal true: fixes %s; valid %s; %.10g mm^3 against %.10g (relative %.1e)" % ([x.get("message") for x in fixes], part.get("valid"), v, P1V,
                                                                                         rel(v, P1V) if v == v else 1))
    if not r.get("ok"):
        print("        %s" % r.get("error"))
    print("        ShapeFix: %s; before it: valid %s (%s)" % (st.get("shape_fix"), st.get("raw_valid"), st.get("raw_findings")))
    two = fresh(tmp, "step-two")
    r2 = run([{"id": "a", "op": "box", "size_mm": [10, 10, 10]}, {"id": "b", "op": "box", "size_mm": [20, 10, 10], "at_mm": [30, 0, 0]},
              {"id": "ab", "op": "union", "of": ["a", "b"]}], two)
    out = fresh(tmp, "step-p19-which")
    r = run([{"id": "imp", "op": "step", "path": str(two / "part.step")}], out)
    err = r.get("error") or {}
    msg = err.get("message", "")
    check(r2.get("ok") and (r2.get("part") or {}).get("solids") == 2 and r.get("ok") is False and err.get("feature") == "imp" and "solid" in msg
          and "1000 mm3" in msg and "2000 mm3" in msg and not written(out),
          "(b) two solids, none chosen: refused: %s" % msg)
    got = []
    for k in (1, 2):
        r = run([{"id": "imp", "op": "step", "path": str(two / "part.step"), "solid": k}], fresh(tmp, "step-p19-solid%d" % k))
        got.append((r.get("part") or {}).get("volume_mm3", float("nan")))
    check(all(g == g for g in got) and rel(got[0], 1000) < 1e-9 and rel(got[1], 2000) < 1e-9,
          "    solid 1 and solid 2, in this order: %s mm^3 against [1000, 2000]" % got)
    r = run([{"id": "imp", "op": "step", "path": str(two / "part.step"), "solid": "all"}], fresh(tmp, "step-p19-all"))
    part = r.get("part") or {}
    check(r.get("ok") and rel(part.get("volume_mm3", 0), 3000) < 1e-9 and part.get("solids") == 2,
          "    all: %.10g mm^3, %s solids" % (part.get("volume_mm3", float("nan")), part.get("solids")))

    # (c) and (d): P1's corner vertex moved off the edges that meet there, so only a tolerance bridges the gap
    corner = None
    vps = {m.group(2): m.group(1) for m in re.finditer(r"#(\d+) = VERTEX_POINT\('[^']*',#(\d+)\)", txt)}
    for m in re.finditer(r"#(\d+) = CARTESIAN_POINT\('[^']*',\(0\.,0\.,0\.\)\);", txt):
        if m.group(1) in vps:
            corner = m.group(1)
            break
    for k, dz in (("c", "0.5"), ("d", "0.005")):
        moved, n = re.subn(r"#%s = CARTESIAN_POINT\('[^']*',\(0\.,0\.,0\.\)\);" % corner, "#%s = CARTESIAN_POINT('',(0.,0.,%s));" % (corner, dz), txt)
        f = tmp / ("corner-moved-%s.step" % dz)
        f.write_text(moved)
        out = fresh(tmp, "step-p19-%s-noheal" % k)
        r = run([{"id": "imp", "op": "step", "path": str(f)}], out)
        err, part, st = r.get("error") or {}, r.get("part") or {}, feature(r, "imp").get("step") or {}
        if k == "c":
            check(corner is not None and n == 1 and r.get("ok") is False and err.get("feature") == "imp" and "tolerance" in err.get("message", "")
                  and not written(out),
                  "(c) the corner vertex moved 0.5 mm off its edges, heal false: refused: %s; files written %s" % (err.get("message"), written(out)))
            r = run([{"id": "imp", "op": "step", "path": str(f), "heal": True}], fresh(tmp, "step-p19-c-heal"))
            part, st = r.get("part") or {}, feature(r, "imp").get("step") or {}
            v, tol = part.get("volume_mm3", float("nan")), st.get("tolerance_mm", float("nan"))
            gaps = [x for x in st.get("repairs") or [] if "tolerance" in x.get("message", "")]
            check(r.get("ok") and part.get("solids") == 1 and part.get("valid") and 0.49 <= tol <= 1 and gaps and rel(v, P1V) < 1e-9,
                  "    heal true: %s valid solid(s), tolerance %s mm (the translation's %s), repairs %s, %.10g mm^3 against %.10g (relative %.1e)" % (
                      part.get("solids"), tol, st.get("raw_tolerance_mm"), [x.get("message") for x in st.get("repairs") or []], v, P1V,
                      rel(v, P1V) if v == v else 1))
            if not r.get("ok"):
                print("        %s" % r.get("error"))
        else:
            tol = st.get("tolerance_mm", float("nan"))
            check(corner is not None and n == 1 and r.get("ok") and part.get("solids") == 1 and part.get("valid") and 0.0049 <= tol <= 0.01
                  and st.get("repairs") == [],
                  "(d) the corner moved 0.005 mm, under the limit, heal false: ok %s, %s valid solid(s), tolerance %s mm (the translation's %s), "
                  "repairs %s" % (r.get("ok"), part.get("solids"), tol, st.get("raw_tolerance_mm"), st.get("repairs")))
            if not r.get("ok"):
                print("        %s" % r.get("error"))


def main():
    if not CAD.exists():
        print("cadparttest: build/openphysics-cad is not built (make build/openphysics-cad)")
        return 2
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="openphysics-cadpart-"))
    try:
        print("P1 a plate, a boss and a hole")
        r = run(PLATE, tmp)
        want = {"plate": 19200, "boss": 1280 * PI, "body": 19200 + 768 * PI, "bore": 640 * PI, "part": 19200 + 448 * PI}
        got = {f["id"]: f["volume_mm3"] for f in r.get("features", [])}
        for k, v in want.items():
            check(k in got and rel(got[k], v) < 1e-9, "%s: %.10g mm^3 against %.10g" % (k, got.get(k, float("nan")), v))
        part = r.get("part") or {}
        check(r.get("ok") and rel(part.get("volume_mm3", 0), want["part"]) < 1e-9 and part.get("valid") and part.get("solids") == 1,
              "the part: ok, one valid solid of %.10g mm^3" % part.get("volume_mm3", float("nan")))

        print("P7 the faces named")
        holes = [f for f in part.get("named_faces", []) if f.get("kind") == "cylinder" and abs(f.get("radius_mm", 0) - 4) < 1e-9]
        h = holes[0] if holes else {}
        ax, th = h.get("axis", [0, 0, 0]), h.get("through_mm", [0, 0, 0])
        check(len(holes) == 1 and abs(abs(ax[2]) - 1) < 1e-12 and abs(th[0] - 30) < 1e-9 and abs(th[1] - 20) < 1e-9,
              "the hole: a cylinder of radius 4 mm along z through (30, 20): %s" % json.dumps(h)[:160])
        kinds = sorted({f.get("kind") for f in part.get("named_faces", [])})
        check(all(f.get("name") and f.get("kind") and f.get("area_mm2", 0) > 0 for f in part.get("named_faces", [])) and kinds == ["cylinder", "plane"],
              "every face named with its kind and area (%d faces, kinds %s)" % (len(part.get("named_faces", [])), kinds))

        print("P5 STEP and STL")
        step, stl = tmp / "part.step", tmp / "part.stl"
        m = subprocess.run([str(CAD), "measure", str(step)], capture_output=True, text=True, timeout=120)
        mp = (json.loads(m.stdout.strip().splitlines()[-1]) if m.stdout.strip() else {}).get("part", {})
        check(mp.get("solids") == 1 and mp.get("valid") and rel(mp.get("volume_mm3", 0), want["part"]) < 1e-9,
              "STEP read back: %s solid(s), valid %s, %.10g mm^3" % (mp.get("solids"), mp.get("valid"), mp.get("volume_mm3", float("nan"))))
        sr = r.get("stl") or {}
        sv = stl_volume(stl) if stl.exists() else 0
        check(sr.get("closed_manifold") and rel(sv, want["part"]) < 1e-3,
              "STL: %s triangles, closed and manifold %s, %.6g mm^3 (relative %.2e)" % (sr.get("triangles"), sr.get("closed_manifold"), sv, rel(sv, want["part"]) if sv else 1))

        print("P2 four vertical edges rounded, chosen by a selector")
        r = run(PLATE + [{"id": "round", "op": "fillet", "of": "part", "edges": {"parallel": "z", "between": "planes"}, "radius_mm": 5}], tmp)
        rf = [f for f in r.get("features", []) if f["id"] == "round"]
        v = rf[0]["volume_mm3"] if rf else float("nan")
        check(r.get("ok") and rf and rf[0].get("chosen") == 4 and rel(v, 18400 + 648 * PI) < 1e-7,
              "chose %s edges; %.10g mm^3 against %.10g" % (rf[0].get("chosen") if rf else None, v, 18400 + 648 * PI))

        print("P3 an L-shaped profile revolved (Pappus)")
        r = run([{"id": "L", "op": "sketch", "plane": "xz", "points_mm": [[10, 0], [30, 0], [30, 5], [15, 5], [15, 20], [10, 20]]},
                 {"id": "ring", "op": "revolve", "sketch": "L", "axis": "z"}], tmp)
        e = 2 * PI * (20 * 100 + 12.5 * 75)
        v = (r.get("part") or {}).get("volume_mm3", float("nan"))
        check(r.get("ok") and rel(v, e) < 1e-9, "%.10g mm^3 against %.10g" % (v, e))

        print("P4 a box shelled, open at the top")
        r = run([{"id": "box", "op": "box", "size_mm": [40, 40, 20]},
                 {"id": "cup", "op": "shell", "of": "box", "open_faces": {"extreme": "+z", "kind": "plane"}, "thickness_mm": 2}], tmp)
        cf = [f for f in r.get("features", []) if f["id"] == "cup"]
        v = (r.get("part") or {}).get("volume_mm3", float("nan"))
        check(r.get("ok") and cf and cf[0].get("chosen") == 1 and rel(v, 8672) < 1e-9, "%.10g mm^3 against 8672, %s face(s) open" % (v, cf[0].get("chosen") if cf else None))

        print("P6 refusals")
        cases = [
            ([{"id": "w", "op": "wedge", "size_mm": [1, 1, 1]}], "w", "not known"),
            ([{"id": "b", "op": "box"}], "b", "size_mm"),
            ([{"id": "b", "op": "box", "size_mm": [10, 10, 10]},
              {"id": "r", "op": "fillet", "of": "b", "edges": {"parallel": "z"}, "radius_mm": 50}], "r", "round"),
        ]
        for features, fid, word in cases:
            out = tmp / ("refuse-" + fid)
            out.mkdir()
            r = run(features, out)
            err = r.get("error") or {}
            wrote = sorted(p.name for p in out.iterdir() if p.name != "model.json")
            check(r.get("ok") is False and err.get("feature") == fid and word in err.get("message", "") and not wrote,
                  "refused at %s: %s; files written %s" % (err.get("feature"), err.get("message"), wrote))
        smooth_tests(tmp)
        step_tests(tmp)
    finally:
        if not failures:
            shutil.rmtree(tmp, ignore_errors=True)
        else:
            print("kept for a look: %s" % tmp)
    print("cadparttest: %s" % ("all checks passed" if not failures else "%d failed" % len(failures)))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
