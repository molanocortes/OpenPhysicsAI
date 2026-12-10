#!/usr/bin/env python3
"""enginesflow.py - GOALS.md G26 steps 1 and 2 through openphysics-mcp, as an agent drives them: a part drawn in FreeCAD,
sliced by PrusaSlicer, and printed by the lab along the slicer's own path. Each engine runs as a separate program.

    make openphysics-mcp && python3 tools/enginesflow.py      (needs FreeCAD and PrusaSlicer: tools/engines/engines.py install)

Criteria, written 2026-10-09 before the first run:
E1 the default profile offers engines_status, cad_freecad and print_slice
E2 engines_status lists the eight engines (openfoam, additivefoam, exaca, code_aster, moose, freecad, prusaslicer,
   orcaslicer), each with a version and a licence; freecad and prusaslicer installed on this Mac
E3 cad_freecad builds a 24 x 6 x 6 mm wall whose width is the parameter "length": its sketch fully constrained by
   FreeCAD's solver with the constraint named "length", volume 864 mm^3 within 1e-9 relative, centroid (12, 3, 3) mm
   within 1e-9 mm, a closed STL; a model with no parts and a sketch naming an unknown parameter are refused
   (INVALID_ARGUMENT) with the reason
E4 print_slice slices that STL (0.2 mm layers, 100 % infill): the extruded volume read from the G-code within 5 % of
   864 mm^3, and within 1 % of the slicer's own filament length times its section; an unknown profile key is refused
   (first run, 2026-10-09: the second check failed at -2.3 %, because the sum left out the skirt that the slicer's
   filament includes; the reader now reports what is extruded beside the part and the check sums every extruded move,
   as the criterion says; the 1 % is unchanged)
E5 the same STL imported, meshed at 2 mm and printed with mech_print_run's toolpath {that G-code, 4 chunks per layer}:
   the job succeeds, the summary's deposition.toolpath reaches every element of the mesh, every thermal step closes
   its heat balance within 1e-6, and the scope no longer lists the toolpath within a layer as not modelled
E6 (written 2026-10-09 before its first run) struct_aster: tools/astertest.py's Euler column (A5) through openphysics-mcp,
   run by Code_Aster on the Surface node: the lowest buckling load within 0.1 % of pi^2 E I / L^2, the deck returned;
   a plastic analysis whose material has no yield stress refused (INVALID_ARGUMENT) before anything is sent
E7 (written 2026-10-09 before its first run) lab_moose: a slab of steel 100 mm long held at 520 K at one end and cooled
   by 15 W/(m^2 K) of air at 293 K at the other, the sides insulated, run by MOOSE on the Surface node: its far end
   within 1e-6 K of the closed form (520 + Bi 293) / (1 + Bi), Bi = h L / k; a scenario with a box mesh (the kernel's,
   not a file) refused as UNSUPPORTED with the reason
E8 (written 2026-10-10 before its first run; only with --foam, minutes on the desktop node) flow_foam: Schaefer and
   Turek's 2D-1 started through openphysics-mcp answers at once with its job and folder (state running); called again
   with them until done, its drag coefficient within 1 % of 5.5795; a request without the fluid refused
   (INVALID_ARGUMENT) before anything is sent
   E8's runs, 2026-10-10: the first two polls failed in the adapter, not in OpenFOAM (the poll's own folder had no copy
   of the case's record; then openphysics-mcp's answer overwrote the node's folder with its own `folder` key, now
   `node_folder`); the third: drag coefficient 5.5827 through openphysics-mcp, the refusal as written. PASS.
"""
import json, math, pathlib, shutil, struct, subprocess, sys, tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
MCP = ROOT / "openphysics-mcp"
failures = []


def check(ok, what):
    print(("  ok    " if ok else "  FAIL  ") + what, flush=True)
    if not ok:
        failures.append(what)
    return ok


class Mcp:
    def __init__(self, tmp):
        args = [str(MCP), "--embedded", "--workspace", str(tmp / "ws"), "--allow-read", str(tmp), "--lab", str(ROOT),
                "--lab-results", str(tmp / "res")]
        self.p = subprocess.Popen(args, cwd=ROOT, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        self.n = 0
        self.rpc("initialize", {"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "enginesflow", "version": "1"}})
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

    def ok(self, name, args, what=None):
        r = self.call(name, args)
        check(r.get("ok") is True, "%s %s" % (what or name, "" if r.get("ok") else json.dumps(r.get("error"))[:500]))
        return r.get("value") or {}

    def stop(self):
        self.p.kill()
        self.p.wait()


WALL = {"params": {"length": 24},
        "parts": [{"name": "wall", "features": [
            {"id": "s", "op": "sketch", "plane": "XY", "shapes": [{"rectangle": {"corner_mm": [0, 0], "size_mm": ["length", 6]}}]},
            {"id": "p", "op": "pad", "sketch": "s", "length_mm": 6}]}]}

PROCESS = {"layer_height": "1 mm", "printed_layer_height": "0.2 mm", "nozzle_temperature": "210 degC", "bed_temperature": "60 degC",
           "ambient_temperature": "30 degC", "deposition_rate": "8 mm^3/s", "min_layer_time": "8 s", "cooldown_bed_on": "120 s",
           "cooldown_bed_off": "300 s", "thermal_substeps": 4, "provenance": "user"}


def main():
    if not MCP.exists():
        print("enginesflow: openphysics-mcp is not built (make openphysics-mcp)")
        return 2
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="openphysics-enginesflow-"))
    m = Mcp(tmp)
    try:
        print("E1 the tools")
        names = {t["name"] for t in m.rpc("tools/list")["result"]["tools"]}
        check({"engines_status", "cad_freecad", "print_slice"} <= names, "offered: engines_status, cad_freecad, print_slice")

        print("E2 engines_status")
        v = m.ok("engines_status", {"name": "status"})
        rows = v.get("engines") or {}
        want = {"openfoam", "additivefoam", "exaca", "code_aster", "moose", "freecad", "prusaslicer", "orcaslicer"}
        check(want <= set(rows), "the eight engines listed (%s)" % sorted(rows))
        check(all(rows[e].get("version") and rows[e].get("licence") for e in want & set(rows)), "each with a version and a licence")
        check(all(rows.get(e, {}).get("installed") for e in ("freecad", "prusaslicer")), "FreeCAD and PrusaSlicer installed on this Mac")

        print("E3 cad_freecad")
        v = m.ok("cad_freecad", {"name": "wall", "model": WALL})
        p = (v.get("parts") or {}).get("wall", {})
        sk = (p.get("sketches") or [{}])[0]
        check(sk.get("fully_constrained") is True and "length" in sk.get("named", []), "sketch fully constrained, constraint 'length' named (%s)" % sk)
        vol, c = p.get("volume_mm3", 0), p.get("centroid_mm", [0, 0, 0])
        check(abs(vol / 864 - 1) < 1e-9, "volume %.12g mm^3 against 864" % vol)
        check(max(abs(a - b) for a, b in zip(c, (12, 3, 3))) < 1e-9, "centroid %s mm against (12, 3, 3)" % c)
        files = p.get("files") or {}
        check(files.get("stl_closed") is True and pathlib.Path(files.get("stl", "")).is_file(), "a closed STL written")
        stl = files.get("stl", "")
        r = m.call("cad_freecad", {"name": "noparts", "model": {"parts": []}})
        check(r.get("ok") is False and (r.get("error") or {}).get("code") == "INVALID_ARGUMENT", "a model with no parts refused (%s)" % (r.get("error") or {}).get("message"))
        bad = json.loads(json.dumps(WALL))
        bad["parts"][0]["features"][0]["shapes"][0]["rectangle"]["size_mm"] = ["width", 6]
        r = m.call("cad_freecad", {"name": "badparam", "model": bad})
        e = r.get("error") or {}
        check(r.get("ok") is False and e.get("code") == "INVALID_ARGUMENT" and "width" in e.get("message", ""), "an unknown parameter refused (%s)" % e.get("message"))

        print("E4 print_slice")
        v = m.ok("print_slice", {"name": "wall_slice", "part": stl, "profile": {"layer_height_mm": 0.2, "fill_density_percent": 100}})
        chk = v.get("check") or {}
        pv, tv, sv = chk.get("part_and_supports_cm3", 0), chk.get("toolpath_volume_cm3", 0), chk.get("slicer_reported_cm3", 1)
        check(abs(pv / 0.864 - 1) < 0.05, "the part's extruded volume %.4f cm^3 against 0.864" % pv)
        check(abs(tv / sv - 1) < 0.01, "toolpath volume against the slicer's filament %.4f cm^3 (%.3f %%)" % (sv, 100 * (tv / sv - 1)))
        gcode = v.get("gcode", "")
        r = m.call("print_slice", {"name": "wall_bad", "part": stl, "profile": {"layer_height": 0.2}})
        check(r.get("ok") is False and "layer_height" in json.dumps(r.get("error")), "an unknown profile key refused")

        print("E5 mech_print_run along the slicer's path")
        m.ok("project_create", {"name": "engines_wall", "description": "a wall drawn in FreeCAD, sliced by PrusaSlicer"})
        m.ok("geometry_import", {"path": stl, "units": "mm", "name": "wall"})
        m.ok("material_assign", {"body": "wall", "material": "pla_generic_demo", "source": "user"})
        m.ok("mesh_generate", {"element_size": "2 mm"})
        v = m.ok("mech_print_run", {"process": PROCESS, "toolpath": {"gcode": gcode, "chunks_per_layer": 4}, "label": "along the path"})
        job, st = v.get("job_id", ""), {}
        for _ in range(180):
            st = m.ok("job_status", {"job_id": job, "wait_seconds": 10}, "job_status")
            if st.get("state") not in ("queued", "running"):
                break
        check(st.get("state") == "succeeded", "the print succeeded (%s %s)" % (st.get("state"), json.dumps(st.get("error"))[:300]))
        s = st.get("summary") or {}
        tp = (s.get("deposition") or {}).get("toolpath") or {}
        check(tp.get("elements", 0) > 0 and tp.get("elements_reached") == tp.get("elements"),
              "the path reaches %s of %s elements" % (tp.get("elements_reached"), tp.get("elements")))
        hb = (s.get("results") or {}).get("worst_heat_balance_relative", 1)
        check(hb <= 1e-6, "worst heat balance %.2e" % hb)
        nm = (s.get("scope") or {}).get("not_modelled") or []
        check("toolpath within a layer" not in nm, "the scope no longer says the toolpath is not modelled")
        print("   shift %s mm, time scale %s, chunks %s" % (tp.get("shift_mm"), tp.get("time_scale"), tp.get("chunks_per_layer")))
        print("E6 struct_aster (Code_Aster on the Surface node)")
        sys.path.insert(0, str(ROOT / "tools"))
        import astertest
        col = astertest.a5()
        v = m.ok("struct_aster", dict(col, name="euler_column"))
        lam = sorted(abs(x) for x in v.get("buckling_load_factors", [0]))
        pe = math.pi ** 2 * 200000.0 * (10 * 10 ** 3 / 12) / 1000 ** 2
        check(abs(lam[0] / pe - 1) < 1e-3, "lowest buckling load %.3f N against %.3f" % (lam[0], pe))
        check(pathlib.Path(v.get("deck", ""), "case.comm").is_file(), "the deck is returned (%s)" % v.get("deck"))
        bad = astertest.a4()
        bad = {k: x for k, x in bad.items() if not k.startswith("_")}
        bad["materials"] = [{k: x for k, x in bad["materials"][0].items() if k != "yield_stress_mpa"}]
        r = m.call("struct_aster", dict(bad, name="no_yield"))
        e = r.get("error") or {}
        check(r.get("ok") is False and e.get("code") == "INVALID_ARGUMENT" and "yield" in e.get("message", ""), "no yield stress refused (%s)" % e.get("message"))
        print("E7 lab_moose (MOOSE on the Surface node)")
        import moosetest
        L, nx = 0.1, 10
        nid = lambda i, j, k: i + (nx + 1) * (j + 3 * k)
        nodes = [[L * i / nx, 0.01 * j, 0.01 * k] for k in range(3) for j in range(3) for i in range(nx + 1)]
        hexes = [[nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k), nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)]
                 for k in range(2) for j in range(2) for i in range(nx)]
        bq = [(f, 1 if moosetest.centre(nodes, f)[0] < 1e-12 else 2 if moosetest.centre(nodes, f)[0] > L - 1e-12 else 3) for f in moosetest.boundary_quads(hexes)]
        moosetest.write_msh(tmp / "slab.msh", nodes, hexes, bq)
        slab = {"domain": "kernel", "title": "a slab", "mesh": {"file": str(tmp / "slab.msh")}, "order": 2, "physics": ["heat"],
                "materials": {"steel": {"conductivity_w_mk": 45, "source": "a test value"}}, "reference_temperature_k": 293,
                "boundaries": [{"name": "hot", "where": {"attribute": 1}, "temperature_k": 520},
                               {"name": "cool", "where": {"attribute": 2}, "convection": {"h_w_m2k": 15, "ambient_k": 293}}],
                "outputs": {"probes": [{"name": "end", "point_m": [L, 0.01, 0.01]}]}}
        v = m.ok("lab_moose", {"name": "slab", "scenario": slab})
        Bi = 15 * L / 45
        want = (520 + Bi * 293) / (1 + Bi)
        got = (v.get("probes") or [{}])[0].get("temperature_k", 0)
        check(abs(got - want) < 1e-6, "the far end %.9f K against %.9f" % (got, want))
        r = m.call("lab_moose", {"name": "boxed", "scenario": dict(slab, mesh={"box": {"size_m": [1, 1, 1], "cells": [2, 2, 2]}})})
        e = r.get("error") or {}
        check(r.get("ok") is False and e.get("code") == "UNSUPPORTED", "a box mesh refused (%s: %s)" % (e.get("code"), e.get("message")))
        if "--foam" in sys.argv:
            print("E8 flow_foam (OpenFOAM on its node, tools/engines/engines.json)")
            import foamtest, time
            v = m.ok("flow_foam", dict(foamtest.CASES["f1"], name="st_2d1"))
            check(v.get("state") == "running" and v.get("job") and v.get("node_folder"), "started: job %s" % v.get("job"))
            done = {}
            for _ in range(240):
                r = m.call("flow_foam", {"name": "st_2d1_poll", "job": v.get("job"), "node_folder": v.get("node_folder"), "wait_s": 5})
                done = r.get("value") or {}
                if done.get("state") == "done" or r.get("ok") is False:
                    break
                time.sleep(20)
            cd = ((done.get("coefficients") or {}).get("Cd") or [0])[-1]
            check(done.get("state") == "done" and abs(cd / 5.5795 - 1) < 0.01, "drag coefficient %.4f against 5.5795" % cd)
            r = m.call("flow_foam", {"name": "nofluid", "geometry": {"benchmark": "schaefer_turek"}, "inlet": {"velocity_m_s": 0.2}, "model": "laminar", "time": {"steady": True}})
            e = r.get("error") or {}
            check(r.get("ok") is False and e.get("code") == "INVALID_ARGUMENT" and "fluid" in e.get("message", ""), "no fluid refused (%s)" % e.get("message"))
    finally:
        m.stop()
        if not failures:
            shutil.rmtree(tmp, ignore_errors=True)
        else:
            print("kept", tmp)
    print("enginesflow: %s" % ("PASS" if not failures else "FAIL (%d)" % len(failures)))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
