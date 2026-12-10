#!/usr/bin/env python3
"""engine.py - the one door from openphysics-mcp to the outside engines (GOALS.md G26, docs/engines.md).

    python3 tools/engines/engine.py TOOL REQUEST.json OUT_DIR

TOOL is the MCP tool's name (engines_status, print_slice, ...). The request is the tool's arguments; OUT_DIR is the
run's folder in the lab's results. One JSON record on the last line of stdout: {"ok": true, ...} or {"ok": false,
"error": {"code", "message", "hint"?}}. Each engine is a separate program, never linked into the lab.
"""
import json
import sys
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))


def fail(code, message, hint=None):
    e = {"code": code, "message": message}
    if hint:
        e["hint"] = hint
    return {"ok": False, "error": e}


def t_engines_status(req, out):
    import io, contextlib
    import engines
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rows = engines.status(as_json=False)
    return {"ok": True, "engines": rows, "note": "each engine is a separate program run by OpenPhysicsAI, never linked into it; "
            "an engine on a compute node is reached through tools/remote.py (docs/engines.md)"}


def t_print_slice(req, out):
    import slicing
    part = req.get("part", "")
    p = Path(part)
    if not p.is_file() or p.suffix.lower() != ".stl":
        return fail("INVALID_ARGUMENT", "part: the path of an STL file (cad_part writes part.stl in its folder)")
    rec = slicing.slice_record(req.get("engine", "prusaslicer"), p, Path(out) / (p.stem + ".gcode"), req.get("profile", {}))
    if rec.get("ok"):
        s = rec["gcode_summary"]
        rec["next"] = ("mech_print_run with toolpath {gcode: this file} prints it along this path; geometry_import with the same STL and "
                       "units mm first")
        import math
        d = float(s["settings"].get("filament_diameter", "1.75").split(",")[0])
        fl = float(str(s["header"].get("filament used [mm]", "nan")).split(",")[0])
        part = sum(s["volume_cm3"]["by_feature"].values())
        beside = sum(s["volume_cm3"].get("beside_the_part", {}).values())
        rec["check"] = {"toolpath_volume_cm3": part + beside, "part_and_supports_cm3": part, "beside_the_part_cm3": beside,
                        "slicer_reported_cm3": 1e-3 * fl * math.pi * d * d / 4,
                        "definition": "every extruded move of the toolpath (the part, its supports, and the skirt, brim and purge line beside "
                                      "it), read by tools/gcode_read.py, against the slicer's own filament length times the filament's section"}
    return rec


def t_cad_freecad(req, out):
    import os, subprocess
    import engines
    exe = engines.where("freecad")
    if not exe:
        return fail("UNAVAILABLE", "FreeCAD is not installed on this Mac", "python3 tools/engines/engines.py install freecad")
    model = req.get("model")
    if not isinstance(model, dict) or not model.get("parts"):
        return fail("INVALID_ARGUMENT", "model: {params?, parts: [{name, features: [...]}], assembly?} (docs/engines.md)")
    mfile = Path(out) / "model.json"
    mfile.write_text(json.dumps(model, indent=1))
    env = dict(os.environ, G26_MODEL=str(mfile), G26_OUT=str(Path(out).resolve()))
    r = subprocess.run([str(exe), str(HERE / "freecad_build.py")], capture_output=True, text=True, env=env, timeout=900)
    lines = [l for l in (r.stdout or "").splitlines() if l.startswith("{")]
    if not lines:
        return fail("ENGINE_FAILED", "FreeCAD gave no record", (r.stderr or r.stdout)[-800:])
    rec = json.loads(lines[-1])
    if rec.get("ok"):
        rec["licence"] = "LGPL-2.0-or-later, run as a separate program"
        rec["next"] = "geometry_import with a part's stl (units mm) analyses it; the .FCStd opens in FreeCAD, where each named constraint can be changed"
    return rec


def t_struct_aster(req, out):
    import aster
    case = {k: v for k, v in req.items() if k not in ("name", "node")}
    for k in ("model", "mesh", "materials", "analysis"):
        if k not in case:
            return fail("INVALID_ARGUMENT", "%s is missing: {model, mesh, materials, supports, loads, analysis, output} (tools/engines/aster.py)" % k)
    batch = Path(out) / "batch"
    batch.mkdir(parents=True, exist_ok=True)
    (batch / "case.json").write_text(json.dumps(case))
    try:
        aster.build(case, Path(out) / "deck")  # the deck is written here first: a request Code_Aster cannot take is refused before it travels
    except (ValueError, KeyError, TypeError) as ex:
        return fail("INVALID_ARGUMENT", "%s: %s" % (type(ex).__name__, ex))
    r = aster.remote(batch, req.get("node", "surface"))
    if not r.get("ok"):
        return r
    rec = r["records"].get("case") or {}
    if not rec.get("ok"):
        return rec
    if (case.get("output") or {}).get("whole_field") and case["analysis"]["kind"] in ("static", "plastic"):
        try:
            rec["result"] = aster.write_lab(case, rec, Path(out) / "result.lab")
        except (ValueError, KeyError) as ex:
            rec["result"] = {"error": "no .lab written: %s" % ex}
        rec.get("nodes", {}).pop("ALL_NO", None)  # the whole field is in result.lab; the record keeps the asked groups
    rec.update(engine="code_aster", licence="GPL-3.0, run as a separate program", node=r["node"], job=r["job"],
               deck=str(Path(out) / "deck"), note="units mm, N, MPa, t/mm^3; the deck (mesh.mail, case.comm) is Code_Aster's own input, "
                                                   "readable and rerunnable with run_aster")
    rec.pop("ok", None)
    return dict(rec, ok=True)


def t_lab_moose(req, out):
    import moose
    sc = req.get("scenario")
    if not isinstance(sc, dict):
        return fail("INVALID_ARGUMENT", "scenario: a physics-kernel scenario (docs/lab/kernel.md) with a Gmsh mesh file")
    rec = moose.remote(sc, Path(out) / "moose", req.get("node", "surface"))
    if rec.get("ok"):
        rec.update(engine="moose", licence="LGPL-2.1, run as a separate program",
                   note="probes in the kernel's record shape; a stress at a point is MOOSE's second-order projection in its element")
    return rec


def node_of(engine, req):
    """the node an engine runs on: the request's, else where engines.json says it is installed; None when it is
    installed nowhere"""
    import engines
    m = engines.PINS["engines"][engine]["machine"]
    return req.get("node") or (None if m in ("none", "mac") else m)


def not_installed(engine):
    import engines
    p = engines.PINS["engines"][engine]
    return fail("UNAVAILABLE", "%s is not installed on any machine (it was on %s)" % (p["name"], p.get("was_on", "no machine")),
                engines.install_hint(engine) + "; then set machine in tools/engines/engines.json")


def t_flow_foam(req, out):
    import foam
    node = node_of("openfoam", req)
    if not node:
        return not_installed("openfoam")
    if req.get("job"):  # a run started earlier: fetch what it has
        folder = req.get("node_folder")
        if not folder:
            return fail("INVALID_ARGUMENT", "node_folder: the run's folder on the node, as the first answer gave it")
        rec = foam.collect(node, req["job"], folder, Path(out) / "case", poll=5, timeout=float(req.get("wait_s", 10)))
        if rec.get("exit") is None:
            return {"ok": True, "state": "running", "job": req["job"], "node_folder": folder, "node": node}
        return dict(rec, ok=rec.get("exit") == "0", state="done", licence="GPL-3.0, run as a separate program")
    case = {k: v for k, v in req.items() if k not in ("name", "node", "wait_s")}
    rec = foam.remote(case, Path(out) / "case", node, wait=False)
    if rec.get("ok"):
        rec["node_folder"] = rec.pop("folder")  # openphysics-mcp's answer carries its own local folder under "folder"
        rec.update(state="running", next="flow_foam again with {job, node_folder} fetches the forces, coefficients and wall shear when it is done",
                   licence="GPL-3.0, run as a separate program")
    return rec


TOOLS = {"engines_status": t_engines_status, "print_slice": t_print_slice, "cad_freecad": t_cad_freecad, "struct_aster": t_struct_aster,
         "lab_moose": t_lab_moose, "flow_foam": t_flow_foam}


def main():
    if len(sys.argv) != 4 or sys.argv[1] not in TOOLS:
        print(json.dumps(fail("INVALID_ARGUMENT", "usage: engine.py TOOL REQUEST.json OUT_DIR; tools: %s" % sorted(TOOLS))))
        sys.exit(2)
    try:
        req = json.loads(Path(sys.argv[2]).read_text())
        Path(sys.argv[3]).mkdir(parents=True, exist_ok=True)
        rec = TOOLS[sys.argv[1]](req, sys.argv[3])
    except Exception as ex:  # an adapter's fault is reported, never a crash of the server
        rec = fail("ENGINE_FAILED", "%s: %s" % (type(ex).__name__, ex), "".join(traceback.format_exc().splitlines(True)[-3:]))
    print(json.dumps(rec))


if __name__ == "__main__":
    main()
