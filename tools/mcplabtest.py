#!/usr/bin/env python3
"""mcplabtest.py - the MCP tools no other test called, called and checked: the lab's tools, mech_component_remove, the
window's approve and setup_confirm, nozzle_design against build/propulsion, the nozzle chain by name and the picture of
a compensation job.

An MCP client over stdio (tools/mcptest.py's, Python standard library) drives openphysics-mcp --embedded the way an agent
would, against temporary folders (lab results, workspace, campaigns, approvals) deleted when every check passes. Every
criterion below was written before the first run (2026-11-07, package mcp-agent-tools); they are kept in the documents
named, and a failure prints FAIL with what was expected.

  docs/release/GATES.md, "Every MCP tool exercised" (a server on this repository's lab, --lab REPO):
    L1  lab_scenarios: the names under scenarios are exactly the stems of examples/lab/*.json, each with its file's title
        and domain; made_here is empty in the new folder and, after L3, names exactly the run made.
    L2  lab_scenario_get of every example: scenario deep-equal to the file, path the example's, documentation equal to
        docs/lab/DOMAIN.md (its first 60 000 bytes) when that exists; an unknown name NOT_FOUND.
    L3  lab_run {name: mcplab_heat, scenario: heat_volume's, wait_seconds: 120} ends within its wait (running false,
        exit_code 0) with a record whose frames equals build/labrun's on the same file; build/labdiff of the two results
        says largest_relative_difference 0.
    L4  lab_run under an example's own name and under names that break the pattern (Heat, ../x, the empty name) is refused
        INVALID_ARGUMENT and writes nothing into the lab results folder; lab_run_status of mcplab_heat answers L3's record.
    L5  mech_component_remove: with a body on a joint to the world, an actuator and a sensor, removing the sensor leaves
        mech_assembly_inspect listing the actuator and not the sensor; removing it again is refused.
    L6  approve and setup_confirm through the approvals folder: the new .req names the tool and holds its input; allow
        gives the raw text {"behavior":"allow","updatedInput": the input}, deny and "maybe later" behavior deny;
        setup_confirm allow confirmed true, deny false; each answers within 5 s of its .ans, and both files are gone after.
    L7  nozzle_design (conical 15 deg, N2, 0.5 MPa, 293.15 K into 101325 Pa, 10 N, optimal expansion) answers
        build/propulsion design's record on the same request (ok out, folder in), and the design.json it keeps is that
        record with ok out.
  docs/lab/nozzle-flow.md, "Passing the contour and the wall table by name" (a stub lab: build/propulsion is the real
  program, build/openphysics-cad prints a fixed record, tools/nozzle_flow.py prints a fixed flow record for a run and
  hands everything else to the real script):
    R1  nozzle_flow by design name with run false writes a scenario byte for byte the literal call's; contour_from names
        the design.json and its SHA-256. D is L7's conical design with a convergent (contraction_area_ratio 9, half_angle_deg
        30; amended 2026-11-08, see nozzle-flow.md: without one the contour starts at the throat and nozzle_flow refuses it).
    R2  a nozzle_flow run writes record.json equal to its answer's value; nozzle_wall_loads {flow} answers the literal
        table's boundary_conditions, table_from names record.json and its SHA-256; a later run false leaves no record.json.
    R3  nozzle_wall_loads {flow, apply: true} in a project: applied, one ok entry per condition; boundary_list lists
        exactly those; the open campaign holds the wall-loads event and then one boundary_apply event per condition.
    R4  the refusals (both or neither of a literal and a name, names with no file, a name still computing: BUSY), each
        making no folder; cad_part with contour_from writes model.json byte for byte the literal feature's.
    R5  the characters an agent writes by name are at most a quarter of the literal requests' (printed).
  docs/mcp-clients.md, "Pictures a result names by path":
    I5  results_render of an lpbf_compensate job answers the PNG of history[best_iteration].render (and of iteration 0
        when asked), the build's max_deviation_mm; an iteration not held is refused INVALID_PARAMS naming those held;
        job_status's answer carries the first two distinct PNGs its value names.

Run from the repository root after make openphysics-mcp build/labrun build/labdiff build/propulsion:
    python3 tools/mcplabtest.py [--keep]
"""
import base64
import hashlib
import json
import os
import shutil
import stat
import struct
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mcptest import Client, MCP, ROOT, box_stl, list_all, structured  # noqa: E402

LABRUN, LABDIFF, PROPULSION = ROOT / "build" / "labrun", ROOT / "build" / "labdiff", ROOT / "build" / "propulsion"
PASS = FAIL = 0


def check(cond, what):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print(f"  FAIL: {what}", flush=True)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def value(r):
    sc = structured(r) or {}
    return sc.get("value") if sc.get("ok") else None


def error(r):
    return (structured(r) or {}).get("error") or {}


def images(r):
    return [base64.b64decode(it["data"]) for it in r["result"].get("content", []) if it.get("type") == "image"]


def tree(d):
    """every path under d, for 'writes nothing'"""
    return sorted(str(p.relative_to(d)) for p in d.rglob("*")) if d.exists() else []


def voxel_stl(path, cells, h=1.0):
    """the closed boundary of a set of unit cells (i, j, k), as a binary STL in mm (tools/lpbfflow.py's writer)"""
    faces = {(-1, 0, 0): ((0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0)), (1, 0, 0): ((1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)),
             (0, -1, 0): ((0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)), (0, 1, 0): ((0, 1, 0), (0, 1, 1), (1, 1, 1), (1, 1, 0)),
             (0, 0, -1): ((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)), (0, 0, 1): ((0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))}
    tris = []
    for (i, j, k) in sorted(cells):
        for d, cs in faces.items():
            if (i + d[0], j + d[1], k + d[2]) in cells:
                continue
            q = [((i + c[0]) * h, (j + c[1]) * h, (k + c[2]) * h) for c in cs]
            tris.append((d, q[0], q[1], q[2]))
            tris.append((d, q[0], q[2], q[3]))
    with open(path, "wb") as f:
        f.write(b"mcplabtest voxel part".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for n, a, b, c in tris:
            f.write(struct.pack("<3f", *n) + struct.pack("<3f", *a) + struct.pack("<3f", *b) + struct.pack("<3f", *c) + b"\0\0")


def walk_pictures(v, out):
    """the distinct preview_png and render paths of a value, in key order (independent of the server's walker)"""
    if isinstance(v, dict):
        for k, x in v.items():
            if k in ("preview_png", "render") and isinstance(x, str):
                if x not in out:
                    out.append(x)
            else:
                walk_pictures(x, out)
    elif isinstance(v, list):
        for x in v:
            walk_pictures(x, out)
    return out


# ---- the lab's tools, the window, the mechanism and nozzle_design (GATES.md L1 to L7) ----

def lab_checks(tmp):
    labres, appr = tmp / "labres", tmp / "approvals"
    c = Client(["--embedded", "--workspace", str(tmp / "ws"), "--lab", str(ROOT), "--lab-results", str(labres),
                "--campaigns", str(tmp / "campaigns"), "--approvals", str(appr), "--allow-read", str(tmp)])
    c.initialize()
    names = {t["name"] for t in list_all(c)}
    check({"lab_scenarios", "lab_scenario_get", "lab_run", "lab_run_status", "approve", "setup_confirm", "nozzle_design",
           "mech_component_remove"} <= names, "the tools under test are listed")

    print("== L1 lab_scenarios")
    examples = {p.stem: json.loads(p.read_text()) for p in sorted((ROOT / "examples" / "lab").glob("*.json"))}
    v = value(c.call("lab_scenarios", {})) or {}
    got = {s["name"]: s for s in v.get("scenarios", [])}
    check(set(got) == set(examples) and len(v.get("scenarios", [])) == len(examples),
          f"L1: the scenarios are exactly the {len(examples)} examples (differences {sorted(set(got) ^ set(examples))})")
    check(all(got[n].get("title") == examples[n].get("title", "") and got[n].get("domain") == examples[n].get("domain", "") for n in got if n in examples),
          "L1: each with its file's title and domain")
    check(v.get("made_here") == [], f"L1: made_here is empty in a new folder ({v.get('made_here')})")

    print("== L2 lab_scenario_get of every example")
    bad = []
    for n, sc in examples.items():
        g = value(c.call("lab_scenario_get", {"name": n})) or {}
        doc = ROOT / "docs" / "lab" / f"{sc.get('domain', '')}.md"
        want_doc = doc.read_bytes()[:60000].decode() if doc.exists() else None
        if g.get("scenario") != sc or g.get("path") != str(ROOT / "examples" / "lab" / f"{n}.json") or g.get("documentation") != want_doc:
            bad.append(n)
    check(not bad, f"L2: all {len(examples)} examples answered deep-equal, with their path and documentation (wrong: {bad[:5]})")
    check(error(c.call("lab_scenario_get", {"name": "no_such_scenario"})).get("code") == "NOT_FOUND", "L2: an unknown name is NOT_FOUND")

    print("== L3 lab_run against build/labrun")
    heat = examples["heat_volume"]
    r = c.call("lab_run", {"name": "mcplab_heat", "scenario": heat, "wait_seconds": 120})
    run = value(r) or {}
    rec = run.get("record") or {}
    ref = subprocess.run([str(LABRUN), str(ROOT / "examples" / "lab" / "heat_volume.json"), str(tmp / "ref_heat.lab"), "--quiet"],
                         capture_output=True, text=True, timeout=300)
    ref_rec = json.loads([ln for ln in ref.stdout.splitlines() if ln.startswith("{")][-1])
    check(run.get("running") is False and run.get("exit_code") == 0 and rec.get("frames") == ref_rec.get("frames") and rec.get("frames", 0) > 1,
          f"L3: lab_run ended within its wait with labrun's frame count ({run.get('running')}, {run.get('exit_code')}, {rec.get('frames')} / {ref_rec.get('frames')})")
    d = subprocess.run([str(LABDIFF), str(labres / "mcplab_heat.lab"), str(tmp / "ref_heat.lab")], capture_output=True, text=True, timeout=120)
    last = d.stdout.strip().splitlines()[-1] if d.stdout.strip() else "{}"
    check(d.returncode == 0 and json.loads(last).get("largest_relative_difference") == 0, f"L3: labdiff of the two results is 0 ({last})")
    v = value(c.call("lab_scenarios", {})) or {}
    check([m.get("name") for m in v.get("made_here", [])] == ["mcplab_heat"], f"L1: made_here names the run made ({v.get('made_here')})")

    print("== L4 lab_run refusals, lab_run_status")
    before = tree(labres)
    codes = [error(c.call("lab_run", {"name": n, "scenario": heat, "wait_seconds": 1})).get("code") for n in ("heat_volume", "Heat", "../x", "")]
    check(codes == ["INVALID_ARGUMENT"] * 4 and tree(labres) == before, f"L4: an example's name and malformed names are refused, nothing written ({codes})")
    st = value(c.call("lab_run_status", {"name": "mcplab_heat"})) or {}
    check(st.get("running") is False and st.get("record") == rec, "L4: lab_run_status answers L3's record")

    print("== L5 mech_component_remove")
    stl = tmp / "arm.stl"
    box_stl(stl, 40.0, 10.0, 10.0)
    ok = [value(c.call("project_create", {"name": "mcplab_mech"})) is not None,
          value(c.call("geometry_import", {"path": str(stl), "units": "mm", "name": "arm_part"})) is not None,
          value(c.call("mech_assembly_import", {"name": "rig", "parts": [{"body": "arm_part", "name": "arm",
                                                "fill": {"model": "solid", "density": "1240 kg/m^3", "source": "user"}}]})) is not None,
          value(c.call("mech_joint_define", {"joint": {"name": "slide", "type": "prismatic", "parent": "world", "child": "arm",
                                                       "parent_frame": {}, "child_frame": {}, "axis": [1, 0, 0], "motion": "actuated"}})) is not None,
          value(c.call("mech_component_define", {"kind": "actuator", "definition": {"name": "act", "type": "effort", "joint": "slide",
                                                                                    "effort_limit": "5 N"}})) is not None,
          value(c.call("mech_component_define", {"kind": "sensor", "definition": {"name": "enc", "type": "joint_position", "joint": "slide",
                                                                                  "period": "1 ms"}})) is not None]
    check(all(ok), f"L5: the mechanism is set up ({ok})")

    def components():
        v = value(c.call("mech_assembly_inspect", {"analyze": False, "include_document": True})) or {}
        found = {"actuators": set(), "sensors": set()}

        def walk(x):
            if isinstance(x, dict):
                for k, y in x.items():
                    if k in found and isinstance(y, list):
                        found[k] |= {e.get("name") for e in y if isinstance(e, dict)}
                    walk(y)
            elif isinstance(x, list):
                for y in x:
                    walk(y)
        walk(v)
        return found
    c0 = components()
    r1 = c.call("mech_component_remove", {"kind": "sensor", "name": "enc"})
    c1 = components()
    r2 = c.call("mech_component_remove", {"kind": "sensor", "name": "enc"})
    check("enc" in c0["sensors"] and "act" in c0["actuators"], f"L5: inspect lists the actuator and the sensor before ({c0})")
    check(value(r1) is not None and "enc" not in c1["sensors"] and "act" in c1["actuators"], f"L5: after the removal only the actuator ({c1}, {error(r1)})")
    check((structured(r2) or {}).get("ok") is False, f"L5: removing it again is refused ({error(r2)})")

    print("== L6 approve and setup_confirm through the approvals folder")
    for tool, args, answer, want in (("approve", {"tool_name": "Bash", "input": {"command": "ls -la", "n": 3}}, "allow", "allow"),
                                     ("approve", {"tool_name": "Write", "input": {"file_path": "/tmp/x"}}, "deny", "deny"),
                                     ("approve", {"tool_name": "Edit", "input": {"a": [1, 2]}}, "maybe later", "deny"),
                                     ("setup_confirm", {"summary": "held at the base, 20 N down at the tip"}, "allow", True),
                                     ("setup_confirm", {"summary": "held at the base, 20 N down at the tip"}, "deny", False)):
        seen = {}

        def answer_it():
            t_end = time.time() + 30
            while time.time() < t_end:
                reqs = sorted(appr.glob("*.req")) if appr.exists() else []
                if reqs:
                    seen["req"] = json.loads(reqs[0].read_text())
                    ans = reqs[0].with_suffix(".ans")
                    ans.write_text(answer)
                    seen["t"] = time.time()
                    return
                time.sleep(0.05)
        th = threading.Thread(target=answer_it)
        th.start()
        r = c.call(tool, args)
        t_answer = time.time()
        th.join(5)
        req_ok = seen.get("req", {}).get("tool_name") == (args.get("tool_name") if tool == "approve" else "setup_confirm")
        req_ok = req_ok and seen["req"].get("input") == (args.get("input") if tool == "approve" else {"summary": args["summary"]})
        fast = "t" in seen and t_answer - seen["t"] <= 5
        gone = not list(appr.glob("*.req")) and not list(appr.glob("*.ans"))
        if tool == "approve":
            text = r["result"]["content"][0].get("text", "{}")
            d = json.loads(text)
            right = d.get("behavior") == want and (d.get("updatedInput") == args["input"] if want == "allow" else "updatedInput" not in d)
        else:
            right = (value(r) or {}).get("confirmed") is want
        check(req_ok and fast and gone and right, f"L6: {tool} answered {answer!r}: {want} (request {req_ok}, within 5 s {fast}, files gone {gone}, {r['result']['content'][0].get('text', '')[:120]})")

    print("== L7 nozzle_design against build/propulsion")
    req = {"gas": "N2", "p0_Pa": 500000, "T0_K": 293.15, "pa_Pa": 101325, "thrust_N": 10, "expansion": "optimal",
           "contour": {"type": "conical", "half_angle_deg": 15}}
    v = value(c.call("nozzle_design", dict(req, name="mcplab_con"))) or {}
    (tmp / "con.json").write_text(json.dumps(req))
    p = subprocess.run([str(PROPULSION), "design", str(tmp / "con.json")], capture_output=True, text=True, timeout=120)
    own = json.loads([ln for ln in p.stdout.splitlines() if ln.startswith("{")][-1])
    own.pop("ok", None)
    folder = labres / "nozzle" / "mcplab_con"
    check(v == dict(own, folder=str(folder)), f"L7: nozzle_design answers build/propulsion's record ({sorted(set(v) ^ set(own) ^ {'folder'})})")
    check(json.loads((folder / "design.json").read_text()) == own, "L7: design.json is that record")
    c.close()


# ---- the nozzle chain by name (nozzle-flow.md R1 to R5) and a compensation job's picture (I5), on a stub lab ----

STUB_FLOW = '''import json, os, sys, time
REAL = %r
req = json.load(open(sys.argv[2])) if len(sys.argv) > 2 else {}
if sys.argv[1] != "flow" or req.get("run", True) is False:
    os.execv(sys.executable, [sys.executable, REAL] + sys.argv[1:])
if "slow" in req.get("name", ""):
    time.sleep(6)
rows = [[round(0.2 * i, 6), 101325.0 + 4.0e5 * (1 - i / 199.0) ** 2] for i in range(200)]
print(json.dumps({"ok": True, "stub": "nozzle_flow", "thrust_N": 3.25, "mdot_kg_s": 0.0042, "wall_pressure_table": rows},
                 separators=(",", ":")), flush=True)
'''
STUB_CAD = """#!/bin/sh
echo '{"ok":true,"stub":"openphysics-cad","part":{"volume_mm3":321.5},"faces":["inner_wall","outer_wall"]}'
"""


def chain_checks(tmp):
    stub = tmp / "stublab"
    (stub / "build").mkdir(parents=True)
    (stub / "tools").mkdir()
    os.symlink(PROPULSION, stub / "build" / "propulsion")
    (stub / "build" / "openphysics-cad").write_text(STUB_CAD)
    os.chmod(stub / "build" / "openphysics-cad", 0o755)
    (stub / "tools" / "nozzle_flow.py").write_text(STUB_FLOW % str(ROOT / "tools" / "nozzle_flow.py"))
    labb = tmp / "labb"
    c = Client(["--embedded", "--workspace", str(tmp / "wsb"), "--lab", str(stub), "--lab-results", str(labb),
                "--campaigns", str(tmp / "campb"), "--allow-read", str(tmp)])
    c.initialize()
    gas = {"gas": "nitrogen", "p0_Pa": 500000, "T0_K": 293.15, "pa_Pa": 101325}
    D = "mcplab_con"
    # D is L7's conical design with the convergent of docs/lab/nozzle-design.md's example (R1 amended 2026-11-08: without
    # a convergent the contour starts at the throat, and nozzle_flow refuses it whether it is given by name or literally)
    dv = value(c.call("nozzle_design", {"name": D, "gas": "N2", "p0_Pa": 500000, "T0_K": 293.15, "pa_Pa": 101325, "thrust_N": 10,
                                        "expansion": "optimal", "contour": {"type": "conical", "half_angle_deg": 15},
                                        "convergent": {"contraction_area_ratio": 9, "half_angle_deg": 30}})) or {}
    dpath = labb / "nozzle" / D / "design.json"
    design = json.loads(dpath.read_text()) if dpath.exists() else {}
    points = (design.get("contour") or {}).get("points_mm")
    check(bool(dv) and bool(points), "the design D is made on the stub lab (the real build/propulsion)")

    print("== R1 nozzle_flow by design name, run false")
    a_args = dict(gas, name="r1a", design=D, run=False)
    b_args = dict(gas, name="r1b", contour_mm=points, run=False)
    ra, rb = value(c.call("nozzle_flow", a_args)) or {}, value(c.call("nozzle_flow", b_args)) or {}
    fa, fb = labb / "nozzle_flow" / "r1a" / "r1a.json", labb / "nozzle_flow" / "r1b" / "r1b.json"
    check(fa.exists() and fb.exists() and fa.read_bytes() == fb.read_bytes(), "R1: the scenario file is byte for byte the literal call's")
    check(ra.get("scenario") is not None and ra.get("scenario") == rb.get("scenario"), "R1: the two answers' scenarios are equal")
    check(ra.get("contour_from") == {"design": D, "path": str(dpath), "sha256": sha(dpath.read_bytes())}, f"R1: contour_from names D's design.json ({ra.get('contour_from')})")

    print("== R2 record.json and nozzle_wall_loads {flow}")
    contour = [[0, 10], [5, 5], [12, 9]]
    fv = value(c.call("nozzle_flow", dict(gas, name="r2flow", contour_mm=contour))) or {}
    recp = labb / "nozzle_flow" / "r2flow" / "record.json"
    check(recp.exists() and json.loads(recp.read_text()) == fv and len(fv.get("wall_pressure_table", [])) == 200,
          f"R2: record.json equals the run's answer ({recp.exists()})")
    table = fv.get("wall_pressure_table")
    by_name = {"flow": "r2flow", "selection": "top", "pa_Pa": 101325, "scale": 1.5}
    literal = {"wall_pressure_table": table, "selection": "top", "pa_Pa": 101325, "scale": 1.5}
    ln, ll = value(c.call("nozzle_wall_loads", by_name)) or {}, value(c.call("nozzle_wall_loads", literal)) or {}
    check(ln.get("boundary_conditions") is not None and ln.get("boundary_conditions") == ll.get("boundary_conditions"),
          "R2: by name, the literal table's boundary_conditions")
    check(ln.get("table_from") == {"flow": "r2flow", "path": str(recp), "sha256": sha(recp.read_bytes())}, f"R2: table_from names record.json ({ln.get('table_from')})")
    c.call("nozzle_flow", dict(gas, name="r2flow", contour_mm=contour, run=False))
    check(not recp.exists(), "R2: a later run false leaves no record.json")

    print("== R3 nozzle_wall_loads {flow, apply: true} in a project")
    c.call("nozzle_flow", dict(gas, name="r3flow", contour_mm=contour))
    stl = tmp / "r3box.stl"
    box_stl(stl, 30.0, 20.0, 10.0)
    setup = [value(c.call("project_create", {"name": "mcplab_r3"})) is not None,
             value(c.call("geometry_import", {"path": str(stl), "units": "mm"})) is not None,
             value(c.call("selection_create", {"name": "top", "query": {"all": [{"facing": {"direction": "up"}}, {"plane": {"axis": "z", "at": "max"}}]}})) is not None,
             value(c.call("campaign_start", {"title": "mcplab r3"})) is not None]
    r = c.call("nozzle_wall_loads", {"flow": "r3flow", "selection": "top", "along": {"axis": "z", "frame": "body"}, "apply": True})
    v = value(r) or {}
    conds = [x.get("name") for x in v.get("boundary_conditions", [])]
    applied = v.get("applied") or []
    check(all(setup) and conds and [a.get("name") for a in applied] == conds and all(a.get("ok") for a in applied),
          f"R3: applied, one ok entry per condition ({setup}, {applied}, {error(r)})")
    bl = value(c.call("boundary_list", {})) or {}
    listed = sorted(b.get("name") for b in bl.get("conditions", bl.get("boundary_conditions", [])) if isinstance(b, dict))
    check(listed == sorted(conds), f"R3: boundary_list lists exactly those conditions ({listed})")
    st = value(c.call("campaign_status", {})) or {}
    evs = [json.loads(ln) for ln in (Path(st.get("folder", "/nonexistent")) / "events.jsonl").read_text().splitlines()] if st.get("folder") else []
    tools = [e["tool"] for e in evs]
    check(tools[-2 - len(conds):-1] == ["nozzle_wall_loads"] + ["boundary_apply"] * len(conds) and tools[-1] == "boundary_list",
          f"R3: the campaign holds the wall-loads call, then one boundary_apply per condition ({tools[-5:]})")

    print("== R4 refusals and cad_part contour_from")
    nf, wl, cad = labb / "nozzle_flow", labb / "nozzle_wall_loads", labb / "cad"
    nwl = len(tree(wl))

    def refused(tool, args, code, folder, must=None):
        r = c.call(tool, args)
        e = error(r)
        text = (e.get("message", "") + " " + (e.get("hint") or ""))
        return e.get("code") == code and not folder.exists() and (must is None or must in text), e
    for tool, args, code, folder, must, what in (
            ("nozzle_flow", dict(gas, name="r4a", design=D, contour_mm=points), "INVALID_ARGUMENT", nf / "r4a", None, "both design and contour_mm"),
            ("nozzle_flow", dict(gas, name="r4b"), "INVALID_ARGUMENT", nf / "r4b", None, "neither design nor contour_mm"),
            ("nozzle_flow", dict(gas, name="r4c", design="no_such_design"), "NOT_FOUND", nf / "r4c", D, "a design name with no design.json"),
            ("cad_part", {"name": "r4d", "model": {"features": [{"id": "n", "op": "revolve_profile_shell", "contour_from": {"nozzle_design": "no_such_design"},
                                                                 "wall_mm": 1}], "result": "n"}}, "NOT_FOUND", cad / "r4d", None, "contour_from naming no design"),
            ("cad_part", {"name": "r4g", "model": {"features": [{"id": "n", "op": "revolve_profile_shell", "contour_from": {"nozzle_design": D},
                                                                 "contour_mm": points, "wall_mm": 1}], "result": "n"}}, "INVALID_ARGUMENT", cad / "r4g", None,
             "both contour_from and contour_mm")):
        okr, e = refused(tool, args, code, folder, must)
        check(okr, f"R4: {tool} with {what}: {code}, no folder ({e})")
    for args, code, must, what in (({"flow": "r2flow", "wall_pressure_table": table, "selection": "top"}, "INVALID_ARGUMENT", None, "both flow and the table"),
                                   ({"selection": "top"}, "INVALID_ARGUMENT", None, "neither flow nor the table"),
                                   ({"flow": "no_such_flow", "selection": "top"}, "NOT_FOUND", "r3flow", "a flow name with no record.json")):
        e = error(c.call("nozzle_wall_loads", args))
        text = e.get("message", "") + " " + (e.get("hint") or "")
        check(e.get("code") == code and len(tree(wl)) == nwl and (must is None or must in text), f"R4: nozzle_wall_loads with {what}: {code}, no folder ({e})")
    r = c.call("nozzle_flow", dict(gas, name="slowflow", contour_mm=contour, wait_seconds=0))
    started = (value(r) or {}).get("running") is True
    e = error(c.call("nozzle_wall_loads", {"flow": "slowflow", "selection": "top"}))
    check(started and e.get("code") == "BUSY" and len(tree(wl)) == nwl, f"R4: nozzle_wall_loads of a flow still computing is BUSY ({started}, {e})")
    c.call("run_status", {"tool": "nozzle_flow", "name": "slowflow", "wait_seconds": 30})
    rf = design.get("revolve_profile_shell") or {}
    lit_feature = {"id": "nozzle", "op": "revolve_profile_shell", "contour_mm": rf.get("contour_mm"), "contour_curve": rf.get("contour_curve")}
    if "start_tangent" in rf:
        lit_feature["start_tangent"] = rf["start_tangent"]
    lit_feature["wall_mm"] = 1.2
    name_feature = {"id": "nozzle", "op": "revolve_profile_shell", "contour_from": {"nozzle_design": D}, "wall_mm": 1.2}
    cad_name = {"name": "r4e", "model": {"features": [name_feature], "result": "nozzle"}}
    cad_lit = {"name": "r4f", "model": {"features": [lit_feature], "result": "nozzle"}}
    ce, cf = value(c.call("cad_part", cad_name)) or {}, value(c.call("cad_part", cad_lit)) or {}
    me, mf = cad / "r4e" / "model.json", cad / "r4f" / "model.json"
    check(me.exists() and mf.exists() and me.read_bytes() == mf.read_bytes(), "R4: cad_part's model.json by name is byte for byte the literal feature's")
    check(ce.get("contour_from") == [{"feature": "nozzle", "nozzle_design": D, "path": str(dpath), "sha256": sha(dpath.read_bytes())}] and "contour_from" not in cf,
          f"R4: cad_part's contour_from names D's design.json ({ce.get('contour_from')})")

    print("== R5 characters an agent writes, by name against literally")
    n = lambda a: len(json.dumps(a, separators=(",", ":")))  # noqa: E731
    pairs = (("nozzle_flow", a_args, b_args), ("cad_part", cad_name, cad_lit), ("nozzle_wall_loads", by_name, literal))
    for tool, a, b in pairs:
        print(f"   {tool:18s} by name {n(a):6d}, literal {n(b):6d} characters ({n(a) / n(b):.3f})")
        check(n(a) * 4 <= n(b), f"R5: {tool} by name is at most a quarter of the literal request ({n(a)} / {n(b)})")

    print("== I5 the picture of a compensation job")
    vstl = tmp / "comp_block.stl"
    voxel_stl(vstl, {(i, j, k) for i in range(12) for j in range(4) for k in range(4)})
    mat = {"id": "alsi10mg_test", "name": "AlSi10Mg, test values", "family": "metal", "status": "user_supplied", "processes": ["lpbf"],
           "provenance": "the elastic constants of tools/lpbfflow.py's compensation test, used here only to exercise the operation",
           "density_kg_m3": {"value": 2680}, "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}
    setup = [value(c.call("project_create", {"name": "mcplab_comp"})) is not None,
             value(c.call("geometry_import", {"path": str(vstl), "units": "mm", "name": "part"})) is not None,
             value(c.call("material_define", {"material": mat})) is not None,
             value(c.call("material_assign", {"body": "part", "material": "alsi10mg_test", "source": "user"})) is not None,
             value(c.call("mesh_generate", {"element_size": "0.5 mm"})) is not None]
    small = {"exx": -1e-4, "eyy": -2e-4, "ezz": -1e-3, "provenance": "user", "source": "a test tensor, not a calibration"}
    r = c.call("lpbf_compensate", {"body": "part", "layer_thickness_sim": "1 mm", "inherent_strain": small,
                                   "material": {"youngs_modulus": "70000 MPa", "poissons_ratio": 0.33, "provenance": "user"},
                                   "compensation": {"iterations": 1, "alpha": 1}})
    job = (value(r) or {}).get("job_id", "")
    st, js = {}, None
    for _ in range(40):
        js = c.call("job_status", {"job_id": job, "wait_seconds": 30})
        st = value(js) or {}
        if st.get("state") in ("succeeded", "failed", "cancelled"):
            break
    summary = st.get("summary") or {}
    hist = summary.get("history") or []
    best = summary.get("best_iteration")
    check(all(setup) and st.get("state") == "succeeded" and len(hist) == 2 and best is not None,
          f"I5: the compensation job succeeded ({setup}, {st.get('state')}, {len(hist)} builds, {json.dumps(st.get('error'))[:200]})")
    if st.get("state") == "succeeded" and hist:
        hb = next(h for h in hist if h.get("iteration") == best)
        r = c.call("results_render", {"job_id": job})
        v, ims = value(r) or {}, images(r)
        check(len(ims) == 1 and sha(ims[0]) == sha(Path(hb["render"]).read_bytes()) and v.get("iteration") == best
              and v.get("max_deviation_mm") == hb.get("max_deviation_mm"),
              f"I5: results_render answers the best build's picture and numbers ({len(ims)} images, iteration {v.get('iteration')} / {best}, {error(r)})")
        r = c.call("results_render", {"job_id": job, "iteration": 0})
        ims = images(r)
        check(len(ims) == 1 and sha(ims[0]) == sha(Path(hist[0]["render"]).read_bytes()), "I5: iteration 0 answers history[0]'s picture")
        e = error(c.call("results_render", {"job_id": job, "iteration": 7}))
        check(e.get("code") == "INVALID_PARAMS" and "0, 1" in e.get("message", ""), f"I5: an iteration not held is refused naming those held ({e})")
        want = [p for p in walk_pictures(value(js), []) if Path(p).is_file() and Path(p).read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"][:2]
        ims = images(js)
        check(len(want) == 2 and ims == [Path(p).read_bytes() for p in want],
              f"I5: job_status carries the first two distinct PNGs its value names ({len(ims)} images, {[Path(p).name for p in want]})")
    c.close()


def main():
    for exe in (MCP, LABRUN, LABDIFF, PROPULSION):
        if not exe.exists():
            print(f"{exe} is not built (make {exe.relative_to(ROOT)})")
            return 2
    t0 = time.time()
    tmp = Path(tempfile.mkdtemp(prefix="mcplab"))
    lab_checks(tmp)
    chain_checks(tmp)
    took = time.time() - t0
    print(f"\n{'MCP LAB TESTS FAILED' if FAIL else 'ALL MCP LAB TESTS PASSED'}: {PASS} passed, {FAIL} failed ({took:.1f} s)")
    if FAIL == 0 and "--keep" not in sys.argv:
        shutil.rmtree(tmp, ignore_errors=True)
    else:
        print(f"   scratch kept: {tmp}")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
