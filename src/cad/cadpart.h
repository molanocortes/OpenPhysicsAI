/* cadpart.h - exact parts from a feature list, for printed-part design by agents (GOALS.md G23 step 2, docs/cad.md).
 *
 * A part is a list of features in millimetres, each with an id, built in order with Open CASCADE 7.9.3: primitives
 * (box, cylinder, sphere, cone), a sketch (a closed polygon, a circle, or an outline of lines, arcs and splines in the
 * xy, xz or yz plane) extruded or revolved, a wall of revolution round a given inner contour with flanges
 * (revolve_profile_shell), a profile swept along a helix or a path (sweep), booleans (union, cut, intersect), linear
 * and circular patterns, edges rounded (fillet) or bevelled (chamfer), a solid hollowed to walls of a thickness with
 * chosen faces left open (shell), moves (translate, rotate), faces named (name_faces), and anyone's part read from a
 * STEP file (step: its own length unit read from the file and reported, its solids counted and checked, finished by
 * ShapeFix in the open on every import; the repairs ShapeFix names and any gap wider than its 0.01 mm tolerance limit
 * are taken only when asked (heal), while the closing and orienting of shells that every translation needs is done
 * either way; its faces named by place F1, F2...). Names follow the faces
 * through every later feature and are written as surface tags beside the STL. Edges and faces are chosen by geometric
 * selectors, never by index (an index changes when the part does):
 *
 *   {"parallel": "z"}           edges along z; planar faces facing along z (either way)
 *   {"between": "planes"}       edges whose two faces are both planes (not a seam, not a curved edge)
 *   {"extreme": "+z"}           the faces (by centroid) or edges (by midpoint) furthest along +z; also -z, +x...
 *   {"kind": "circle"}          edges that are circles (or lines); faces that are planes, cylinders, cones, spheres
 *   {"near_mm": [x, y, z], "count": n}   the n entities nearest to a point (1 by default)
 *   {"label": "inner_wall"}     faces by the name the feature list gave them
 *
 * every key of one selector must hold; a list of selectors chooses what any of them chooses. Every feature's result is
 * measured (volume, area, box, solids, validity) and returned, a selector says how many entities it chose, and the
 * finished part names every face with its kind and parameters. A feature that cannot be made, or that leaves an
 * invalid solid, refuses the whole part with its id and the reason; nothing is written then.
 *
 * It runs in its own program (build/openphysics-cad, src/bin/openphysics_cad.cpp), so that the libraries never run inside the
 * app or openphysics-mcp. */
#pragma once

#include <string>
#include <vector>

extern "C" {
#include "../core/json.h"
}

/* builds the part of `model` ({"features": [...], "result": id}); on success writes OUTDIR/part.step, OUTDIR/part.stl
 * (chordal deflection `deflection_mm`, each triangle's surface tag in its attribute), OUTDIR/part.stl.tags.json (the
 * tags' names, format openphysicsai-stl-tags/1) and OUTDIR/part.png (a picture), and returns the record {"ok": true,
 * "features": [...], "part": {...}, "stl": {...}, "files": {...}}; on refusal returns {"ok": false, "error":
 * {"feature", "op", "message"}} and writes nothing. The caller owns the returned value. */
JsonValue *cadpart_build(const JsonValue *model, const std::string &outdir, double deflection_mm);

/* what the caller (the operator of openphysics-cad, never the model) sets for a build */
struct CadPartOptions {
    /* a step feature's file must lie below one of these, every link resolved (cadpart_default_read_roots) */
    std::vector<std::string> read_roots;
    /* a step feature's file may be at most this large: 1 GiB, as the engine's own limit for geometry files */
    unsigned long long max_step_bytes = 1ull << 30;
    /* the unit part.step is written in (Open CASCADE's write.step.unit: MM, CM, M, UM, INCH, FT); the shape is in mm */
    std::string step_unit = "MM";
};

/* the engine's own default read roots (src/ctl/engine.c: $HOME, /tmp, /private/tmp, /Volumes, the working folder
 * unless it is /) and the folder that holds OUTDIR (where openphysics-mcp's cad_part keeps every part it made) */
std::vector<std::string> cadpart_default_read_roots(const std::string &outdir);

JsonValue *cadpart_build(const JsonValue *model, const std::string &outdir, double deflection_mm, const CadPartOptions &opt);

/* the record of an existing STEP file: its solids measured and its faces named, as the "part" of cadpart_build */
JsonValue *cadpart_measure_step(const std::string &path);
