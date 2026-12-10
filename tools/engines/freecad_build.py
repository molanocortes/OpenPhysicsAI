# freecad_build.py - run by FreeCAD's console (freecadcmd), never imported by the lab (GOALS.md G26 step 2).
# Builds parts in FreeCAD's PartDesign from a typed model: sketches whose every shape is fully constrained by FreeCAD's
# own sketch solver, pads, pockets, revolutions, fillets and chamfers, then places parts into an assembly. Writes the
# FreeCAD document, STEP and a closed STL per part, and prints one JSON record on its last line.
#
#   G26_MODEL=model.json G26_OUT=dir freecadcmd tools/engines/freecad_build.py
#
# model: {"params": {"name": mm}, "parts": [{"name", "features": [...]}], "assembly": {"name", "items": [{"part",
# "at_mm": [x, y, z], "rotate": {"axis": [x, y, z], "angle_deg"}}]}}. Features, in order, each with an "id":
#   sketch {plane XY|XZ|YZ, offset_mm, shapes: [{rectangle: {corner_mm, size_mm}} | {circle: {centre_mm, radius_mm}} |
#           {polygon: {points_mm}}]}   any number may be a parameter's name: its constraint takes that name
#   pad {sketch, length_mm, reversed}   pocket {sketch, length_mm | through_all: true, reversed}
#   revolution {sketch, axis: "V_Axis"|"H_Axis", angle_deg}
#   fillet {radius_mm, edges}   chamfer {size_mm, edges}   edges: {parallel: "x"|"y"|"z", near_mm: [x, y, z], count}
import json
import math
import os
import sys
import traceback

import FreeCAD as App
import Part
import Sketcher

V = App.Vector
REC = {"ok": False}


def finish():
    print(json.dumps(REC))
    sys.stdout.flush()
    os._exit(0)  # the console would otherwise wait for more input


def fail(msg):
    REC.update(ok=False, error={"code": "INVALID_ARGUMENT", "message": msg})
    finish()


def num(v, params, what):
    """a number, or a parameter's name: (value, the name or None)"""
    if isinstance(v, str):
        if v not in params:
            fail("%s: %s is not a parameter (params: %s)" % (what, v, sorted(params)))
        return float(params[v]), v
    return float(v), None


def plane_of(body, name):
    for f in body.Origin.OriginFeatures:
        if getattr(f, "Role", "") == name + "_Plane":
            return f
    fail("plane %s: one of XY, XZ, YZ" % name)


def constrain(sk, kind, *args, name=None):
    c = sk.addConstraint(Sketcher.Constraint(kind, *args))
    if name:
        sk.renameConstraint(c, name)
    return c


def add_shape(sk, sh, params, fid):
    if "rectangle" in sh:
        r = sh["rectangle"]
        (x, nx), (y, ny) = (num(v, params, fid) for v in r["corner_mm"])
        (w, nw), (h, nh) = (num(v, params, fid) for v in r["size_mm"])
        p = [V(x, y, 0), V(x + w, y, 0), V(x + w, y + h, 0), V(x, y + h, 0)]
        g = [sk.addGeometry(Part.LineSegment(p[i], p[(i + 1) % 4]), False) for i in range(4)]
        for i in range(4):
            constrain(sk, "Coincident", g[i], 2, g[(i + 1) % 4], 1)
        constrain(sk, "Horizontal", g[0]), constrain(sk, "Horizontal", g[2])
        constrain(sk, "Vertical", g[1]), constrain(sk, "Vertical", g[3])
        constrain(sk, "DistanceX", g[0], 1, g[0], 2, w, name=nw)
        constrain(sk, "DistanceY", g[1], 1, g[1], 2, h, name=nh)
        constrain(sk, "DistanceX", -1, 1, g[0], 1, x, name=nx)
        constrain(sk, "DistanceY", -1, 1, g[0], 1, y, name=ny)
    elif "circle" in sh:
        c = sh["circle"]
        (cx, ncx), (cy, ncy) = (num(v, params, fid) for v in c["centre_mm"])
        r, nr = num(c["radius_mm"], params, fid)
        g = sk.addGeometry(Part.Circle(V(cx, cy, 0), V(0, 0, 1), r), False)
        constrain(sk, "Radius", g, r, name=nr)
        constrain(sk, "DistanceX", -1, 1, g, 3, cx, name=ncx)
        constrain(sk, "DistanceY", -1, 1, g, 3, cy, name=ncy)
    elif "polygon" in sh:
        pts = [[num(v, params, fid)[0] for v in q] for q in sh["polygon"]["points_mm"]]
        n = len(pts)
        if n < 3:
            fail("%s: a polygon needs at least three points" % fid)
        g = [sk.addGeometry(Part.LineSegment(V(*pts[i], 0), V(*pts[(i + 1) % n], 0)), False) for i in range(n)]
        for i in range(n):
            constrain(sk, "Coincident", g[i], 2, g[(i + 1) % n], 1)
            constrain(sk, "DistanceX", -1, 1, g[i], 1, pts[i][0])
            constrain(sk, "DistanceY", -1, 1, g[i], 1, pts[i][1])
    else:
        fail("%s: a shape is a rectangle, a circle or a polygon" % fid)


def pick_edges(shape, sel, fid):
    axis = {"x": V(1, 0, 0), "y": V(0, 1, 0), "z": V(0, 0, 1)}.get(sel.get("parallel", ""))
    cands = []
    for i, e in enumerate(shape.Edges):
        if axis is not None:
            if not isinstance(e.Curve, Part.Line):
                continue
            d = e.Vertexes[-1].Point - e.Vertexes[0].Point
            if d.Length == 0 or abs(abs(d.normalize().dot(axis)) - 1) > 1e-9:
                continue
        dist = e.distToShape(Part.Vertex(V(*sel["near_mm"])))[0] if "near_mm" in sel else 0.0
        cands.append((dist, i))
    cands.sort()
    k = int(sel.get("count", 1 if "near_mm" in sel else len(cands)))
    if not cands or k < 1:
        fail("%s: no edge matches %s" % (fid, json.dumps(sel)))
    return ["Edge%d" % (i + 1) for _, i in cands[:k]]


def props(shape):
    """volume, centroid and inertia about the centroid (unit density). A body's shape is a compound of one solid: that
    solid's own. A compound of several (an assembly): FreeCAD's volume and centre of gravity of the compound, and the
    inertia of each of its solids, as FreeCAD computes it for the placed solid, carried to the compound's centroid by the
    parallel-axis theorem (FreeCAD gives a compound no inertia of its own)"""
    bb = shape.BoundBox
    sols = shape.Solids
    if len(sols) == 1:
        s = sols[0]
        c, M = s.CenterOfMass, s.MatrixOfInertia
        I = [[M.A11, M.A12, M.A13], [M.A21, M.A22, M.A23], [M.A31, M.A32, M.A33]]
        how = "the solid's own"
    else:
        c = shape.CenterOfGravity
        I = [[0.0] * 3 for _ in range(3)]
        for s in sols:
            m, cs, M = s.Volume, s.CenterOfMass, s.MatrixOfInertia
            Is = [[M.A11, M.A12, M.A13], [M.A21, M.A22, M.A23], [M.A31, M.A32, M.A33]]
            d = [cs.x - c.x, cs.y - c.y, cs.z - c.z]
            dd = sum(x * x for x in d)
            for i in range(3):
                for j in range(3):
                    I[i][j] += Is[i][j] + m * ((dd if i == j else 0.0) - d[i] * d[j])
        how = "each placed solid's own (FreeCAD), carried to the compound's centroid by the parallel-axis theorem"
    return {"volume_mm3": shape.Volume, "area_mm2": shape.Area, "centroid_mm": [c.x, c.y, c.z], "inertia_about_centroid_mm5": I,
            "inertia_from": how, "box_mm": [[bb.XMin, bb.YMin, bb.ZMin], [bb.XMax, bb.YMax, bb.ZMax]], "solids": len(sols),
            "valid": shape.isValid()}


def export(shape, base):
    import MeshPart
    shape.exportStep(base + ".step")
    m = MeshPart.meshFromShape(Shape=shape, LinearDeflection=0.01, AngularDeflection=0.0872664626, Relative=False)
    m.write(base + ".stl")
    return {"step": base + ".step", "stl": base + ".stl", "stl_triangles": m.CountFacets, "stl_closed": m.isSolid()}


def main():
    model = json.load(open(os.environ["G26_MODEL"]))
    out = os.environ["G26_OUT"]
    params = {k: float(v) for k, v in (model.get("params") or {}).items()}
    REC.update(ok=True, engine="FreeCAD", version=".".join(App.Version()[:3]), parts={}, files={})
    shapes = {}
    for part in model.get("parts") or []:
        name = part.get("name", "")
        if not name.replace("_", "").replace("-", "").isalnum():
            fail("part name %r: letters, digits, _ and -" % name)
        doc = App.newDocument(name)
        body = doc.addObject("PartDesign::Body", "Body")
        objs, sketches, last = {}, [], None
        for f in part.get("features") or []:
            fid, op = f.get("id", "?"), f.get("op", "")
            if op == "sketch":
                sk = body.newObject("Sketcher::SketchObject", "Sketch")
                sk.AttachmentSupport = [(plane_of(body, f.get("plane", "XY")), "")]
                sk.MapMode = "FlatFace"
                sk.AttachmentOffset = App.Placement(V(0, 0, num(f.get("offset_mm", 0), params, fid)[0]), App.Rotation())
                for sh in f.get("shapes") or []:
                    add_shape(sk, sh, params, fid)
                doc.recompute()
                sk.solve()
                fully = getattr(sk, "FullyConstrained", None)
                sketches.append({"id": fid, "constraints": len(sk.Constraints), "fully_constrained": fully,
                                 "named": [c.Name for c in sk.Constraints if c.Name]})
                objs[fid] = sk
                continue
            if op in ("pad", "pocket", "revolution"):
                sk = objs.get(f.get("sketch", ""))
                if sk is None:
                    fail("%s: sketch %r is not defined before it" % (fid, f.get("sketch")))
                if op == "pad":
                    o = body.newObject("PartDesign::Pad", "Pad")
                    o.Profile = sk
                    o.Length = num(f["length_mm"], params, fid)[0]
                    o.Reversed = bool(f.get("reversed", False))
                elif op == "pocket":
                    o = body.newObject("PartDesign::Pocket", "Pocket")
                    o.Profile = sk
                    if f.get("through_all"):
                        o.Type = "ThroughAll"
                    else:
                        o.Length = num(f["length_mm"], params, fid)[0]
                    o.Reversed = bool(f.get("reversed", False))
                else:
                    o = body.newObject("PartDesign::Revolution", "Revolution")
                    o.Profile = sk
                    o.ReferenceAxis = (sk, [f.get("axis", "V_Axis")])
                    o.Angle = num(f.get("angle_deg", 360), params, fid)[0]
            elif op in ("fillet", "chamfer"):
                if last is None:
                    fail("%s: a %s needs a solid before it" % (fid, op))
                doc.recompute()
                edges = pick_edges(last.Shape, f.get("edges") or {}, fid)
                o = body.newObject("PartDesign::Fillet" if op == "fillet" else "PartDesign::Chamfer", op.capitalize())
                o.Base = (last, edges)
                if op == "fillet":
                    o.Radius = num(f["radius_mm"], params, fid)[0]
                else:
                    o.Size = num(f["size_mm"], params, fid)[0]
            else:
                fail("%s: op %r is not sketch, pad, pocket, revolution, fillet or chamfer" % (fid, op))
            doc.recompute()
            if not o.Shape.isValid() or o.Shape.Volume <= 0:
                fail("%s: FreeCAD could not make this %s (its shape is empty or invalid)" % (fid, op))
            objs[fid], last = o, o
        if last is None:
            fail("part %s has no solid feature" % name)
        doc.recompute()
        shape = body.Shape.copy()
        if len(shape.Solids) == 1:
            shape = shape.Solids[0]
        base = os.path.join(out, name)
        doc.saveAs(base + ".FCStd")
        rec = props(shape)
        rec["sketches"] = sketches
        rec["files"] = export(shape, base)
        rec["files"]["freecad"] = base + ".FCStd"
        REC["parts"][name] = rec
        shapes[name] = shape
    asm = model.get("assembly")
    if asm:
        placed = []
        for it in asm.get("items") or []:
            s = shapes.get(it.get("part", ""))
            if s is None:
                fail("assembly: part %r is not among the parts" % it.get("part"))
            s = s.copy()
            rot = it.get("rotate") or {}
            pl = App.Placement(V(*it.get("at_mm", [0, 0, 0])), App.Rotation(V(*rot.get("axis", [0, 0, 1])), float(rot.get("angle_deg", 0))))
            s.Placement = pl
            placed.append(s)
        comp = Part.makeCompound(placed)
        an = asm.get("name", "assembly")
        rec = props(comp)
        rec["files"] = export(comp, os.path.join(out, an))
        rec["items"] = asm.get("items")
        REC["assembly"] = rec
    finish()


try:
    main()
except SystemExit:
    raise
except Exception as ex:  # noqa
    REC.update(ok=False, error={"code": "ENGINE_FAILED", "message": "%s: %s" % (type(ex).__name__, ex),
                                "hint": "".join(traceback.format_exc().splitlines(True)[-4:])})
    finish()
