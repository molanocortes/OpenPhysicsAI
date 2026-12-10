#!/usr/bin/env python3
"""cadagenttest.py - GOALS.md G23 step 4: printed-part geometry for agents, through openphysics-mcp as an AI client calls it.

    python3 tools/cadagenttest.py                  A1, A2 and A4: no model, nothing spent
    python3 tools/cadagenttest.py --real-model     also A3: one turn of Claude Haiku 4.5 through Claude Code (a few cents)

Criteria, written 2026-10-08 before the first run (GOALS.md G23 step 4), amended only openly below them:
A1 openphysics-mcp lists cad_part and cad_lattice in its default and lean profiles, the lean list's size reported
A2 through openphysics-mcp over stdio: cad_part with P1's model answers with the part's volume 19200 + 448 pi mm^3 within
   1e-9 relative and its STEP and STL paths; cad_lattice with that part's name, a 1 mm skin and a gyroid sheet at 0.3
   answers with a core fraction within 0.02 of 0.3; geometry_import of the part's STL in millimetres makes it a body of
   a new project, its volume within 0.1 per cent of the part's
A3 one run with a real model (Claude Haiku 4.5 through Claude Code with openphysics-mcp --lean, as the app's voice session
   runs it), asked in one sentence for the bracket of P2 (the plate, the boss, the hole, the four vertical corners
   rounded at 5 mm) with a 1 mm skin and a 30 per cent gyroid core: it makes both with the tools in one turn; the part's
   volume 18400 + 648 pi mm^3 within 1e-6 relative if it built that part; the core's fraction within 0.02 of 0.3; the
   time and the cost reported, the result said as it is

A STEP file through the design chain, criterion written 2026-11-04 before the first run (docs/cad.md), scripted, no
model:
A4 through openphysics-mcp over stdio: cad_part with [step (A2's part.step), a cylinder of radius 3 mm through (10, 10),
   cut, name_faces of the hole's wall "bolt_hole", of the plate's underside "base" and of the boss's top "boss_top"]
   answers with the volume 19200 + 376 pi mm^3 within 1e-9 relative and its step record says the file's unit mm;
   geometry_import of its part.stl with the unit the record gives (reader_unit, never typed by this test) makes a body
   within 0.1 per cent of that volume, its tag table naming bolt_hole, base and boss_top; mesh_generate tet (order 2,
   3 mm) succeeds; a verification material is assigned; base, selected by its tag, is held fixed and boss_top,
   selected by its tag, carries a traction of 1 MPa along -z; analysis_run's job succeeds and results_query gives a
   largest von Mises stress that is finite and above 0. Every call answers ok.
First run of A4, 2026-11-04: cad_part passed (20381.23884 mm^3 against 20381.23884, the file's unit mm), then the test
stopped in its own reading of geometry_import's answer (the body's surface_tags is a count; the table is under
diagnostics); it now reads the table there, the criterion unchanged.
"""
import json, math, os, pathlib, shutil, subprocess, sys, tempfile, time

ROOT = pathlib.Path(__file__).resolve().parents[1]
MCP = ROOT / "openphysics-mcp"
PI = math.pi
failures = []


def check(ok, what):
    print(("  ok    " if ok else "  FAIL  ") + what)
    if not ok:
        failures.append(what)
    return ok


class Mcp:
    def __init__(self, tmp, lean):
        args = [str(MCP), "--embedded", "--workspace", str(tmp / "ws"), "--lab", str(ROOT), "--lab-results", str(tmp / "res")]
        self.p = subprocess.Popen(args + (["--lean"] if lean else []), cwd=ROOT, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                  stderr=subprocess.DEVNULL, text=True)
        self.n = 0
        self.rpc("initialize", {"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "cadagenttest", "version": "1"}})
        self.p.stdin.write(json.dumps({"jsonrpc": "2.0", "method": "notifications/initialized"}) + "\n")
        self.p.stdin.flush()

    def rpc(self, method, params=None):
        self.n += 1
        self.p.stdin.write(json.dumps({"jsonrpc": "2.0", "id": self.n, "method": method, "params": params or {}}) + "\n")
        self.p.stdin.flush()
        while True:
            m = json.loads(self.p.stdout.readline())
            if m.get("id") == self.n:
                return m

    def call(self, name, args):
        r = self.rpc("tools/call", {"name": name, "arguments": args})["result"]
        return r.get("structuredContent") or json.loads(r["content"][-1]["text"])

    def stop(self):
        self.p.kill()
        self.p.wait()


def find(o, key):
    """the first value of key anywhere in o"""
    if isinstance(o, dict):
        if key in o:
            return o[key]
        o = list(o.values())
    if isinstance(o, list):
        for x in o:
            v = find(x, key)
            if v is not None:
                return v
    return None


P1 = {"features": [
    {"id": "plate", "op": "box", "size_mm": [60, 40, 8]},
    {"id": "boss", "op": "cylinder", "radius_mm": 8, "height_mm": 20, "at_mm": [30, 20, 0], "axis": "z"},
    {"id": "body", "op": "union", "of": ["plate", "boss"]},
    {"id": "bore", "op": "cylinder", "radius_mm": 4, "height_mm": 40, "at_mm": [30, 20, -10], "axis": "z"},
    {"id": "part", "op": "cut", "from": "body", "remove": ["bore"]},
]}


def real_model(tmp):
    """A3: one turn of the voice model with the lean tools, as the app's conversation runs it"""
    claude = shutil.which("claude")
    if not claude:
        print("  (A3 skipped: Claude Code is not installed)")
        return
    cfg = tmp / "mcp.json"
    cfg.write_text(json.dumps({"mcpServers": {"openphysics": {"command": str(MCP), "args": [
        "--embedded", "--workspace", str(tmp / "ws3"), "--lab", str(ROOT), "--lab-results", str(tmp / "res3"), "--lean"]}}}))
    ask = ("Design a mounting bracket for 3D printing: a 60 by 40 by 8 mm plate with its corner at the origin, a round boss "
           "of radius 8 mm standing 20 mm from the plate's floor at the plate's centre, a hole of radius 4 mm through the "
           "boss and the plate, and the plate's four vertical corner edges rounded at 5 mm. Then make the printed version "
           "lighter: a 1 mm skin and a 30 percent gyroid core. Say the volumes and the core's solid fraction.")
    cmd = [claude, "-p", "--input-format", "stream-json", "--output-format", "stream-json", "--verbose", "--tools", "",
           "--mcp-config", str(cfg), "--strict-mcp-config", "--allowedTools", "mcp__openphysics", "--model", "haiku", "--permission-mode", "default"]
    env = dict(os.environ, ENABLE_TOOL_SEARCH="false", MCP_TOOL_TIMEOUT="900000")
    p = subprocess.Popen(cmd, cwd=tmp, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, env=env)
    time.sleep(8)
    t0 = time.time()
    p.stdin.write(json.dumps({"type": "user", "message": {"role": "user", "content": [{"type": "text", "text": ask}]}}) + "\n")
    p.stdin.flush()
    calls, results, out = [], {}, None
    for line in p.stdout:
        try:
            e = json.loads(line)
        except ValueError:
            continue
        if e.get("type") == "assistant":
            for c in e["message"].get("content", []):
                if c.get("type") == "tool_use":
                    calls.append((round(time.time() - t0, 1), c["name"].replace("mcp__openphysics__", ""), c.get("input"), c["id"]))
        elif e.get("type") == "user":
            for c in e.get("message", {}).get("content", []) if isinstance(e.get("message", {}).get("content"), list) else []:
                if c.get("type") == "tool_result":
                    txt = c.get("content")
                    txt = "".join(x.get("text", "") for x in txt) if isinstance(txt, list) else str(txt)
                    results[c["tool_use_id"]] = txt
        elif e.get("type") == "result":
            out = e
            break
    secs = time.time() - t0
    p.stdin.close()
    p.kill()
    p.wait()
    print("  A3: %.1f s, %s USD, %s turns" % (secs, (out or {}).get("total_cost_usd"), (out or {}).get("num_turns")))
    for t, name, inp, cid in calls:
        res = results.get(cid, "")
        print("    %5.1f s  %s %s -> %s" % (t, name, json.dumps(inp)[:160], res[:160].replace("\n", " ")))
    said = ((out or {}).get("result") or "").strip()
    print("    said: %s" % said[:500])
    parts = [c for c in calls if c[1] == "cad_part"]
    lats = [c for c in calls if c[1] == "cad_lattice"]
    vol = frac = None
    for c in parts:
        try:
            r = json.loads(results.get(c[3], "").splitlines()[-1])
            vol = find(r.get("value", r).get("part", {}), "volume_mm3") or vol
        except (ValueError, IndexError, AttributeError):
            pass
    for c in lats:
        try:
            r = json.loads(results.get(c[3], "").splitlines()[-1])
            frac = find(r.get("value", r).get("core", {}), "solid_fraction") or frac
        except (ValueError, IndexError, AttributeError):
            pass
    want = 18400 + 648 * PI
    check(bool(parts) and bool(lats) and out is not None and not (out or {}).get("is_error"), "A3 the part and its lattice made with the tools in one turn")
    print("    the part's volume %s mm^3 (P2's closed form %.6f; %s)" % (vol, want, "the same part" if vol and abs(vol - want) / want < 1e-6 else "not the same part, or none"))
    check(frac is not None and abs(frac - 0.3) <= 0.02, "A3 the core's fraction %s against 0.3" % frac)


def a4(tmp, servers, step_path):
    """A4: anyone's STEP part through the design chain, as an agent would drive it (scripted, no model)"""
    print("A4 a STEP file through the design chain")
    m = Mcp(tmp, False)
    servers.append(m)
    calls = []

    def ok(name, args):
        r = m.call(name, args)
        calls.append((name, bool(r.get("ok"))))
        if not r.get("ok"):
            print("        %s: %s" % (name, json.dumps(r.get("error"))[:400]))
        return r.get("value") or {}

    model = {"features": [
        {"id": "imp", "op": "step", "path": step_path},
        {"id": "drill", "op": "cylinder", "radius_mm": 3, "height_mm": 10, "at_mm": [10, 10, -1]},
        {"id": "holed", "op": "cut", "from": "imp", "remove": ["drill"]},
        {"id": "n1", "op": "name_faces", "of": "holed", "faces": {"kind": "cylinder", "near_mm": [10, 10, 4]}, "name": "bolt_hole"},
        {"id": "n2", "op": "name_faces", "of": "n1", "faces": {"extreme": "-z", "kind": "plane"}, "name": "base"},
        {"id": "n3", "op": "name_faces", "of": "n2", "faces": {"extreme": "+z", "kind": "plane"}, "name": "boss_top"}]}
    v = ok("cad_part", {"name": "imported", "model": model})
    vol = (v.get("part") or {}).get("volume_mm3", float("nan"))
    step = next((f.get("step") for f in v.get("features", []) if f.get("id") == "imp"), None) or {}
    want = 19200 + 376 * PI
    check(abs(vol - want) / want < 1e-9 and step.get("file_unit") == "mm",
          "cad_part [step, cylinder, cut, name_faces x3]: %.10g mm^3 against %.10g; the file's unit %s, read in %s" % (
              vol, want, step.get("file_unit"), step.get("reader_unit")))
    unit = step.get("reader_unit")
    ok("project_create", {"name": "cadstep", "directory": str(tmp / "project-step")})
    gi = ok("geometry_import", {"path": (v.get("files") or {}).get("stl", ""), "units": unit, "units_source": "user", "name": "imported",
                                "units_note": "the STEP file's own unit (%s), converted to mm by cad_part's step feature" % step.get("file_unit")})
    bv = find(gi, "volume_mm3")
    st = find(gi.get("diagnostics") or {}, "surface_tags")  # the body itself carries only the count of its tags
    tags = {x.get("name") for x in (st.get("tags", []) if isinstance(st, dict) else [])}
    check(bv is not None and abs(bv - vol) / vol < 1e-3 and {"bolt_hole", "base", "boss_top"} <= tags,
          "geometry_import in %s: a body of %s mm^3, tags %s" % (unit, bv, sorted(t for t in tags if t and not t.startswith("F"))))
    ok("material_define", {"material": {"id": "cadagent_iso", "name": "isotropic verification material", "family": "metal", "status": "user_supplied",
                                        "provenance": "cadagenttest.py: verification values, not data for any material",
                                        "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.3}, "density_kg_m3": {"value": 2700}}})
    ok("material_assign", {"body": "imported", "material": "cadagent_iso", "source": "user"})
    mesh = ok("mesh_generate", {"method": "tet", "surface_size": "3 mm", "order": 2})
    ok("selection_create", {"name": "base", "query": {"tag": "base"}, "mode": "triangle", "source": "user"})
    ok("selection_create", {"name": "boss_top", "query": {"tag": "boss_top"}, "mode": "triangle", "source": "user"})
    ok("boundary_apply", {"name": "held", "kind": "fixed", "selection": "base", "source": "user"})
    ok("boundary_apply", {"name": "push", "kind": "traction", "selection": "boss_top", "traction": [0, 0, "-1 MPa"], "source": "user"})
    job = ok("analysis_run", {"label": "an imported STEP part"}).get("job_id")
    state, smax, unit_s = None, float("nan"), ""
    for _ in range(120):
        if not job:
            break
        st = ok("job_status", {"job_id": job, "wait_seconds": 10})
        state = st.get("state")
        if state not in ("queued", "running"):
            break
    if state == "succeeded":
        q = ok("results_query", {"job_id": job, "quantity": "von_mises", "value_kind": "nodal_average", "top": 1})
        top = q.get("largest") or []
        smax, unit_s = (top[0].get("value", float("nan")) if top else float("nan")), q.get("unit", "")
    bad = [n for n, g in calls if not g]
    check(not bad and state == "succeeded" and math.isfinite(smax) and smax > 0,
          "tet mesh (%s elements), held on base, 1 MPa on boss_top: job %s, largest von Mises %s %s; calls not ok: %s" % (
              ((mesh.get("mesh") or {}).get("elements")), state, smax, unit_s, bad))


def main():
    if not MCP.exists() or not (ROOT / "build" / "openphysics-cad").exists():
        print("cadagenttest: openphysics-mcp and build/openphysics-cad must be built (make openphysics-mcp build/openphysics-cad)")
        return 2
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="openphysics-cadagent-"))
    servers = []
    try:
        print("A1 the tools offered")
        for lean in (False, True):
            m = Mcp(tmp, lean)
            servers.append(m)
            tools = m.rpc("tools/list")["result"]["tools"]
            names = {t["name"] for t in tools}
            size = len(json.dumps(tools))
            check({"cad_part", "cad_lattice"} <= names, "%s profile: cad_part and cad_lattice among %d tools (%d characters, about %d tokens)"
                  % ("lean" if lean else "default", len(tools), size, size // 4))
        m = servers[0]

        print("A2 a part, its lattice, and the part in a project")
        r = m.call("cad_part", {"name": "bracket", "model": P1})
        v = r.get("value") or {}
        vol = (v.get("part") or {}).get("volume_mm3", float("nan"))
        files = v.get("files") or {}
        check(r.get("ok") and abs(vol - (19200 + 448 * PI)) / (19200 + 448 * PI) < 1e-9 and os.path.exists(files.get("step", "")) and os.path.exists(files.get("stl", "")),
              "cad_part: %.10g mm^3, STEP and STL written (%s)" % (vol, (r.get("error") or {}).get("message", "")))
        r = m.call("cad_lattice", {"name": "bracket_gyroid", "part": "bracket", "skin_mm": 1, "resolution_mm": 0.15,
                                   "core": {"kind": "gyroid", "form": "sheet", "cell_mm": 6, "solid_fraction": 0.3}})
        lv = r.get("value") or {}
        f = (lv.get("core") or {}).get("solid_fraction", float("nan"))
        check(r.get("ok") and abs(f - 0.3) <= 0.02, "cad_lattice: core fraction %.4f, %s s (%s)" % (f, lv.get("seconds"), (r.get("error") or {}).get("message", "")))
        pr = m.call("project_create", {"name": "cadagent", "directory": str(tmp / "project")})
        gi = m.call("geometry_import", {"path": files.get("stl", ""), "units": "mm", "units_source": "user", "name": "bracket"})
        bv = find(gi, "volume_mm3")
        check(pr.get("ok") and gi.get("ok") and bv is not None and abs(bv - vol) / vol < 1e-3,
              "geometry_import: a body of %s mm^3 against the part's %.6g (%s)" % (bv, vol, (gi.get("error") or pr.get("error") or {}).get("message", "")))
        a4(tmp, servers, files.get("step", ""))
        for s in servers:
            s.stop()
        servers.clear()
        if "--real-model" in sys.argv:
            print("A3 a real model, one sentence")
            real_model(tmp)
    finally:
        for s in servers:
            s.stop()
        if not failures:
            shutil.rmtree(tmp, ignore_errors=True)
        else:
            print("kept for a look: %s" % tmp)
    print("cadagenttest: %s" % ("all checks passed" if not failures else "%d failed" % len(failures)))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
