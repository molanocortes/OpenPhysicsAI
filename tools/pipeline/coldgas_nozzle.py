#!/usr/bin/env python3
"""coldgas_nozzle.py - the design pipeline of docs/agent-pipeline.md, driven the way an outside agent drives it: only
through the MCP tools of `openphysics-mcp --lab REPO --profile design`, with every call recorded in a campaign.

From a JSON brief (examples/pipeline/coldgas_brief.json, a demonstration requirement) to a printed, tested part:

  design     campaign_start; nozzle_design for every candidate; campaign_note with the comparison and the two carried on
  cad        cad_part (revolve_profile_shell with the wall and the flange) and cad_check for LPBF, for each design carried
  flow       nozzle_flow (the lab's gas solver) for each; lab_render of Mach and pressure; campaign_note with thrust,
             Cf and Cd against nozzle_design's prediction and the design that goes on
  structure  geometry_import of the CAD STL (its tags sidecar names the faces), in718_lpbf, TET10, the proof load
             (nozzle_wall_loads of the flow table, scale = the proof factor), the inlet face held, analysis_run,
             results_render; campaign_note with the margin on yield and the decision: when the brief's margin rule asks
             for another wall, the next `cad` and `structure` run on the new wall (a design change driven by the result)
  print      lpbf_supports_generate, lpbf_build_run (per-layer report, recoater check), distortion at the throat and the
             exit, principal stresses, lpbf_compensate; campaign_note with the numbers
  report     tools/campaign/report.py, dossier.py and check.py on the campaign folder

No model is involved: every decision is a rule of the brief applied to the tools' own numbers, and every number this
script writes into a note is a tool's number or a ratio of two of them, with its state.

Where things run. Open CASCADE (cad_part, cad_check) runs on the Mac; the flow, the FEM and the LPBF builds belong on a
compute node. One machine that has everything runs every stage (`--stages all`). With `--node NAME` this script runs
`design` and `cad` here and the other stages on the node in its lane (tools/remote.py): it copies the run folder there,
runs itself with `--stages STAGE` as a detached job, waits, and copies the folder back. The run folder must have the
same absolute path on both machines (the campaign records absolute paths, and tools/campaign/check.py hashes them where
they were recorded): use a path such as /tmp/opai-coldgas, a symbolic link on the Mac if the files should live
elsewhere.

Usage:
  python3 tools/pipeline/coldgas_nozzle.py --brief examples/pipeline/coldgas_brief.json --run /tmp/opai-coldgas
      [--stages all|design,cad,flow,structure,print,report] [--node surface [--lane LANE]] [--wait-seconds S]

--wait-seconds S (added 2026-11-04) asks for nozzle_flow to run in the background with wait_seconds S and follows it with
run_status, for a client whose tool timeout is shorter than the flow. --profile design does not serve run_status (its tools
are the owner's choice, src/bin/mcp_profile.h), so there the call says so in the log and waits for the end, as before.
With --node the option is passed on to the stages run there (2026-11-05). A flow still computing when the call's timeout
has passed raises TimeoutError, as a call that waits does (campaigntest B11).

State between stages: RUN/state.json. Every stage resumes the same campaign (campaign_start with resume).
"""
import argparse
import json
import math
import os
import shlex
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "python"))
from openphysicsai import Client, ProtocolError, ServerExited  # noqa: E402
STAGES = ["design", "cad", "flow", "structure", "print", "report"]
MAC_STAGES = {"design", "cad"}   # Open CASCADE; the report runs where the result files are


class ToolError(RuntimeError):
    pass


class Server:
    """openphysics-mcp over stdio through the repository's Python client (python/openphysicsai, docs/python.md; until
    2026-11-07 a client of this file's own): initialize, tools/call, and the answer's value"""

    def __init__(self, run, log, cmd=None):
        """cmd: the server's command line, by default this checkout's design-profile server on RUN (a test gives a stub
        lab's, tools/campaigntest.py B11)"""
        self.cmd = cmd or [str(ROOT / "openphysics-mcp"), "--embedded", "--workspace", str(run / "ws"), "--allow-read", str(run),
                           "--allow-write", str(run), "--lab", str(ROOT), "--lab-results", str(run / "lab"), "--campaigns",
                           str(run / "campaigns"), "--profile", "design"]
        self.log = log
        self.client = Client.command(self.cmd, stderr=open(run / "server.log", "a"), cwd=str(ROOT), timeout=1200,
                                     client_name="coldgas_nozzle.py", client_version="1")
        self.proc = self.client.proc

    def serves(self, tool):
        """the session lists that tool (asked once)"""
        return self.client.serves(tool)

    def call(self, tool, args, timeout=1200, allow_fail=False, wait_seconds=None):
        """a tool's value; with wait_seconds (where run_status is served) the run goes on in the background and run_status
        follows it until it ends, with the same answer as a call that waits (Client.call_long)"""
        t0 = time.time()
        if wait_seconds is not None and not self.serves("run_status"):
            self.log(f"  {tool}: this server does not serve run_status (--profile design), so the call waits for the end")
            wait_seconds = None
        try:
            if wait_seconds is None:
                r = self.client.call(tool, args, timeout=timeout, raise_error=False)
            else:   # past its timeout a run still computing raises CallTimeout, a TimeoutError naming its folder
                r = self.client.call_long(tool, args, wait_seconds=wait_seconds, timeout=timeout, raise_error=False)
        except ProtocolError as e:
            raise ToolError(f"{tool}: {json.dumps(e.error)[:1500]}")
        except ServerExited as e:
            raise EOFError(f"openphysics-mcp closed stdout (see server.log): {e}")
        self.log(f"  {tool}: {'ok' if r.ok else 'REFUSED'} in {time.time() - t0:.1f} s")
        if not r.ok:
            if allow_fail:
                return None
            raise ToolError(f"{tool}: {json.dumps(r.error or r.structured)[:2000]}")
        return r.value

    def close(self):
        try:
            self.client.close(timeout=60)
        except Exception:
            self.proc.kill()


# ---- helpers -------------------------------------------------------------------------------------------------------

def find(obj, *keys, default=None):
    """the first value under any of keys, searching the object depth first"""
    if isinstance(obj, dict):
        for k in keys:
            if k in obj and obj[k] is not None:
                return obj[k]
        for v in obj.values():
            got = find(v, *keys)
            if got is not None:
                return got
    elif isinstance(obj, list):
        for v in obj:
            got = find(v, *keys)
            if got is not None:
                return got
    return default


def num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def mm(x):
    """a wall in mm written without float noise (1.2000000000000002 is 1.2): the walls are multiples of the brief's steps"""
    return round(float(x), 6)


def job_wait(s, job, log, poll=20, limit_s=3600):
    t0 = time.time()
    while True:
        st = s.call("job_status", {"job_id": job, "wait_seconds": poll}, timeout=poll + 120)
        state = st.get("state")
        if state not in ("queued", "running"):
            if state != "succeeded":
                raise ToolError(f"job {job} ended {state}: {json.dumps(st.get('error'))[:1500]}")
            return st
        if time.time() - t0 > limit_s:
            raise ToolError(f"job {job} still {state} after {limit_s} s")
        log(f"    job {job}: {state} {st.get('progress', '')}")


class Pipeline:
    def __init__(self, brief_path, run):
        self.wait_seconds = None   # --wait-seconds: nozzle_flow in the background where run_status is served
        self.brief_path = Path(brief_path).resolve()
        self.b = json.loads(self.brief_path.read_text())
        self.run = Path(run)
        self.run.mkdir(parents=True, exist_ok=True)
        self.state_path = self.run / "state.json"
        self.st = json.loads(self.state_path.read_text()) if self.state_path.exists() else {"stages_done": []}
        self.logf = open(self.run / f"pipeline-{os.uname().nodename.split('.')[0]}.log", "a")

    def log(self, msg):
        line = time.strftime("%H:%M:%S ") + msg
        print(line, flush=True)
        self.logf.write(line + "\n")
        self.logf.flush()

    def save(self):
        tmp = self.state_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(self.st, indent=1))
        tmp.replace(self.state_path)

    def server(self):
        s = Server(self.run, self.log)
        b = self.b
        if self.st.get("campaign"):
            s.call("campaign_start", {"resume": self.st["campaign"], "root": str(self.run / "campaigns")})
        else:
            v = s.call("campaign_start", {"title": b["title"][:200], "root": str(self.run / "campaigns"),
                                          "brief": f"{b['status']}. {b['brief']} Brief file: {self.brief_path.name}."})
            self.st["campaign"] = v["id"]
            self.st["campaign_folder"] = v["folder"]
            self.save()
        return s

    def note(self, s, text, numbers=None, decision=None, stage=None, iteration=None):
        a = {"text": text}
        if numbers:
            # the state of a note's number: "demonstration", since every input of this campaign comes from a brief that is a
            # demonstration requirement (docs/campaign.md, AGENTS.md rule 3); what kind of number it is goes into the text
            a["numbers"] = {k: {"value": float(v[0]), "unit": v[1], "state": "demonstration"} for k, v in numbers.items()
                            if num(v[0])}
            kinds = sorted({v[2] for v in numbers.values() if num(v[0])})
            a["text"] += " Numbers (state demonstration, as the brief is): " + "; ".join(
                f"{kd}: " + ", ".join(k for k, v in numbers.items() if num(v[0]) and v[2] == kd) for kd in kinds) + "."
        if decision:
            a["decision"] = decision
        if stage:
            a["stage"] = stage
        if iteration is not None:
            a["iteration"] = int(iteration)
        return s.call("campaign_note", a)

    def picture_kept(self, tool, path):
        """the recorder's copy of a picture named by its path (files.preview_png) has that file's SHA-256"""
        import hashlib
        folder = Path(self.st["campaign_folder"])
        last = None
        for line in open(folder / "events.jsonl"):
            ev = json.loads(line)
            if ev.get("tool") == tool:
                last = ev
        if not (last and path and os.path.isfile(path)):
            return False
        want = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        ok = any(im.get("sha256") == want and (folder / im["path"]).is_file() for im in last.get("images") or [])
        self.log(f"  {tool} picture kept in the campaign with the file's SHA-256: {ok}")
        return ok

    # ---- design ----------------------------------------------------------------------------------------------------

    def stage_design(self, s):
        b = self.b
        self.note(s, "The brief, " + b["status"].lower() + ": " + b["brief"] + " Convergent: " + b["convergent"]["source"]
                  + ". Candidates: " + ", ".join(c["name"] for c in b["candidates"]) + ". Selection: "
                  + b["selection"]["rule"] + ".",
                  numbers={"p0": (b["p0_Pa"], "Pa", "demonstration requirement"),
                           "T0": (b["T0_K"], "K", "demonstration requirement"),
                           "pa": (b["pa_Pa"], "Pa", "demonstration requirement"),
                           "thrust_target": (b["thrust_N"], "N", "demonstration requirement"),
                           "proof_factor": (b["structure"]["proof_factor"], "1", "demonstration requirement")},
                  stage="cad", iteration=0)
        designs = {}
        for c in b["candidates"]:
            args = {"name": c["name"], "gas": b["gas"], "p0_Pa": b["p0_Pa"], "T0_K": b["T0_K"], "pa_Pa": b["pa_Pa"],
                    "thrust_N": b["thrust_N"], "expansion": b["expansion"], "contour": c["contour"],
                    "convergent": {k: v for k, v in b["convergent"].items() if k != "source"}}
            v = s.call("nozzle_design", args, timeout=900, allow_fail=True)
            if v is None:
                self.log(f"  {c['name']}: refused, left out")
                continue
            sep = find(v.get("checks", {}), "separation_expected")
            cond = find(v.get("checks", {}).get("condensation", {}), "condensation_possible")
            pts = v["contour"]["points_mm"]
            designs[c["name"]] = {
                "contour_mm": pts, "feature": v["revolve_profile_shell"], "throat_axial_mm": v["contour"].get("throat_axial_mm"),
                "throat_radius_mm": 1e3 * v["throat_radius_m"], "exit_radius_mm": 1e3 * v["exit_radius_m"],
                "area_ratio": v["area_ratio"], "length_mm": pts[-1][0] - pts[0][0],
                "isp_est_s": v["estimated"]["Isp_s"], "cf_est": v["estimated"]["Cf"], "thrust_est_N": v["estimated"]["thrust_N"],
                "mdot_est_kg_s": v["estimated"]["mdot_kg_s"], "cf_ideal": v["ideal"]["Cf"], "mdot_ideal_kg_s": v["ideal"]["mdot_kg_s"],
                "cd_est": find(v.get("losses", {}).get("discharge_coefficient", {}), "value", "cd"),
                "divergence": find(v.get("losses", {}).get("divergence_factor", {}), "value", "lambda"),
                "separation": bool(sep), "condensation": bool(cond), "contour_type": c["contour"]["type"]}
        ok = {k: d for k, d in designs.items() if not d["separation"] and not d["condensation"]}
        ranked = sorted(ok, key=lambda k: -ok[k]["isp_est_s"])
        chosen = ranked[:b["selection"]["carry_forward"]]
        nums = {}
        for k, d in designs.items():
            nums[f"{k}_Isp_estimated"] = (d["isp_est_s"], "s", "computed")
            nums[f"{k}_Cf_estimated"] = (d["cf_est"], "1", "computed")
            nums[f"{k}_throat_radius"] = (d["throat_radius_mm"], "mm", "computed")
            nums[f"{k}_length"] = (d["length_mm"], "mm", "computed")
        refused = [c["name"] for c in b["candidates"] if c["name"] not in designs]
        self.note(s, "nozzle_design compared " + ", ".join(
            f"{k} (Isp {d['isp_est_s']:.2f} s, Cf {d['cf_est']:.4f}, throat radius {d['throat_radius_mm']:.3f} mm, "
            f"{d['length_mm']:.2f} mm long, separation {'expected' if d['separation'] else 'not expected'}, condensation "
            f"{'possible' if d['condensation'] else 'not possible'})" for k, d in designs.items())
            + (f"; refused: {', '.join(refused)}" if refused else "") + ".",
            numbers=nums, decision=f"carry {' and '.join(chosen)} forward (highest estimated Isp, rule of the brief)",
            stage="cad")
        self.st.update(designs=designs, chosen=chosen, wall_mm=b["part"]["wall_mm_start"], iteration=0)
        self.save()

    # ---- cad -------------------------------------------------------------------------------------------------------

    def cad_one(self, s, name, wall):
        b, d = self.b, self.st["designs"][name]
        p = b["part"]
        feat = dict(d["feature"])
        feat.update(id="nozzle", op="revolve_profile_shell", wall_mm=wall, inlet_flange=p["inlet_flange"],
                    wall_measured=self.st.get("wall_measured", "normal"))
        tag = f"{name}-w{wall:g}".replace(".", "p")
        try:
            v = s.call("cad_part", {"name": tag, "model": {"features": [feat], "result": "nozzle"},
                                    "deflection_mm": p["deflection_mm"]}, timeout=900)
        except ToolError as e:
            if "folds" not in str(e) or feat["wall_measured"] == "radial":
                raise
            # the refusal names the cause: a wall measured square to the contour folds round the throat's arc when it is
            # thicker than the arc's radius; measured radially it cannot fold
            self.note(s, f"cad_part refused {tag}: {str(e)[10:400]}", decision="measure the wall radially (outer radius = "
                      "inner + wall at each axial place), as the refusal advises, and keep the thickness", stage="cad")
            self.st["wall_measured"] = feat["wall_measured"] = "radial"
            v = s.call("cad_part", {"name": tag, "model": {"features": [feat], "result": "nozzle"},
                                    "deflection_mm": p["deflection_mm"]}, timeout=900)
        files = v.get("files", {})
        stl = files.get("stl") or find(v, "stl")
        chk = s.call("cad_check", {"name": tag + "-lpbf", "part": stl, "process": "powder_bed_fusion",
                                   "overhang_deg": p["overhang_deg"], "min_wall_mm": p["min_wall_mm"],
                                   "build_direction": p["build_direction"]}, timeout=900)
        pic = self.picture_kept("cad_part", files.get("preview_png"))
        rec = {"tag": tag, "wall_mm": wall, "stl": stl, "step": files.get("step"), "tags": files.get("tags"),
               "picture_kept": pic,
               "preview": files.get("preview_png"), "volume_mm3": find(v, "volume_mm3"),
               "wall_min_mm": find(v, "wall_min_mm"), "check": chk}
        self.st.setdefault("cad", {})[tag] = rec
        self.save()
        return rec

    def stage_cad(self, s):
        names = [self.st["final"]] if self.st.get("final") else self.st["chosen"]
        wall = self.st["wall_mm"]
        it = self.st.get("iteration", 0)
        self.note(s, f"CAD of {', '.join(names)} with a {wall:g} mm wall (iteration {it}); the flange: "
                  + self.b["part"]["flange_source"] + "; printability against an overhang of "
                  f"{self.b['part']['overhang_deg']} degrees ({self.b['part']['overhang_source']}) and a least wall of "
                  f"{self.b['part']['min_wall_mm']} mm ({self.b['part']['min_wall_source']}), built along +z with the inlet "
                  "on the plate.", stage="cad", iteration=it)
        out = {}
        for n in names:
            rec = self.cad_one(s, n, wall)
            out[n] = rec
            c = rec["check"]
            self.log(f"  {n}: STL {rec['stl']}; check issues {json.dumps(c.get('issues'))[:600]}")
        nums = {}
        for n, rec in out.items():
            c = rec["check"]
            for k in ("wall_min_mm", "volume_mm3"):
                if num(rec.get(k)):
                    nums[f"{n}_{k}"] = (rec[k], k.rsplit("_", 1)[1], "computed")
            for k in ("overhang_area_mm2", "unsupported_area_mm2", "thinnest_wall_mm", "thin_area_mm2", "voids"):
                val = find(c, k)
                if num(val):
                    nums[f"{n}_check_{k}"] = (val, "mm2" if k.endswith("mm2") else ("mm" if k.endswith("mm") else "1"), "computed")
        self.note(s, "cad_check for LPBF: " + "; ".join(
            f"{n}: {' '.join(str(i) for i in (rec['check'].get('issues') or ['no issue']))[:500]}" for n, rec in out.items()),
            numbers=nums, stage="cad")
        self.st["cad_current"] = {n: rec["tag"] for n, rec in out.items()}
        # printability of the design that goes on: a wall that cad_check finds thinner than the least printable wall
        # raises the floor of the wall to wall x min_wall / thinnest, rounded up, and the part is drawn again
        final = self.st.get("final")
        if final in out:
            w = out[final]["check"].get("walls") or {}
            thinnest, minw = w.get("thinnest_mm"), self.b["part"]["min_wall_mm"]
            if num(thinnest) and thinnest < minw:
                step = self.b["part"]["wall_round_mm"]
                floor = mm(math.ceil(wall * minw / thinnest / step - 1e-9) * step)
                self.st["wall_floor_mm"] = floor
                self.st["next_wall_mm"] = floor
                self.note(s, f"cad_check finds the {wall:g} mm wall of {final} {thinnest:.4f} mm thin at its thinnest (the "
                          f"radial wall is thinner square to the 30 degree convergent), below the least printable wall of "
                          f"{minw:g} mm.", numbers={"thinnest_wall": (thinnest, "mm", "computed"),
                                                    "least_printable_wall": (minw, "mm", "published bureau rule"),
                                                    "wall_floor": (floor, "mm", "design")},
                          decision=f"raise the wall to {floor:g} mm (wall x {minw:g} / thinnest, rounded up to {step:g} mm) "
                                   "and keep it as the floor of every later change", stage="cad")
        self.save()

    # ---- flow ------------------------------------------------------------------------------------------------------

    def stage_flow(self, s):
        b = self.b
        flows = {}
        for n in self.st["chosen"]:
            d = self.st["designs"][n]
            v = s.call("nozzle_flow", {"name": n, "contour_mm": d["contour_mm"], "gas": b["flow_gas"], "p0_Pa": b["p0_Pa"],
                                       "T0_K": b["T0_K"], "pa_Pa": b["pa_Pa"], "level": b["flow"]["level"]}, timeout=900,
                       wait_seconds=self.wait_seconds)
            th = v.get("thrust_N") if isinstance(v.get("thrust_N"), dict) else {}
            planes = v.get("mdot_planes_kg_s") or {}
            rec = {"mdot_kg_s": v.get("mdot_kg_s"), "Cd": v.get("Cd"), "Cf": v.get("Cf"), "Cf_exit_plane": v.get("Cf_exit_plane"),
                   "thrust_wall_N": th.get("walls"), "thrust_exit_N": th.get("exit_plane"),
                   "exit_mach": (v.get("exit_plane") or {}).get("mach_stream_thrust_mean"),
                   "mdot_spread": (max(planes.values()) - min(planes.values())) / v["mdot_kg_s"] if len(planes) > 1 else None,
                   "lab": v.get("lab"), "table": v.get("wall_pressure_table")}
            if rec["lab"]:
                first = s.call("lab_render", {"result": rec["lab"], "field": "mach", "view": "flat", "width": 1000,
                                              "height": 420}, allow_fail=True) or {}
                fields = [f.get("name") if isinstance(f, dict) else f for f in (find(first, "fields") or [])]
                pf = next((x for x in fields if x in ("p", "pressure")), None)
                if pf:
                    s.call("lab_render", {"result": rec["lab"], "field": pf, "view": "flat", "width": 1000, "height": 420},
                           allow_fail=True)
            flows[n] = rec
            self.log(f"  {n}: " + json.dumps({k: rec[k] for k in rec if k != "table"})[:700])
        self.st["flow"] = flows
        nums = {}
        for n, f in flows.items():
            d = self.st["designs"][n]
            for k, unit in (("mdot_kg_s", "kg/s"), ("Cd", "1"), ("Cf", "1"), ("Cf_exit_plane", "1"), ("thrust_wall_N", "N"),
                            ("thrust_exit_N", "N"), ("mdot_spread", "1")):
                if num(f.get(k)):
                    nums[f"{n}_{k}_flow"] = (f[k], unit, "computed")
            if num(f.get("Cf")):
                nums[f"{n}_Cf_flow_over_design_estimate"] = (f["Cf"] / d["cf_est"], "1", "computed")
            if num(f.get("Cd")) and num(d.get("cd_est")):
                nums[f"{n}_Cd_flow_over_design_hall"] = (f["Cd"] / d["cd_est"], "1", "computed")
            if num(f.get("mdot_kg_s")):
                nums[f"{n}_mdot_flow_over_design_estimate"] = (f["mdot_kg_s"] / d["mdot_est_kg_s"], "1", "computed")
            if num(f.get("thrust_wall_N")):
                nums[f"{n}_thrust_walls_over_target"] = (f["thrust_wall_N"] / b["thrust_N"], "1", "computed")
        final = max(flows, key=lambda n: flows[n]["Cf"] if num(flows[n].get("Cf")) else -1)
        self.st["final"] = final
        tol = b["flow"]["thrust_tolerance_fraction"]
        off = [n for n, f in flows.items() if num(f.get("thrust_wall_N")) and abs(f["thrust_wall_N"] / b["thrust_N"] - 1) > tol]
        self.note(s, "nozzle_flow (inviscid axisymmetric Euler of the lab's gas solver, level %d; no boundary layer) against "
                  "nozzle_design's estimate (which includes a boundary-layer loss): " % b["flow"]["level"]
                  + "; ".join(f"{n}: thrust {f['thrust_wall_N']:.3f} N by the walls and {f['thrust_exit_N']:.3f} N by the exit "
                              f"plane, Cf {f['Cf']:.4f} (walls) and {f['Cf_exit_plane']:.4f} (exit plane), Cd {f['Cd']:.4f}, "
                              f"mdot {f['mdot_kg_s']:.6f} kg/s, mass-flow spread over the inlet, throat and exit planes "
                              f"{100 * f['mdot_spread']:.2f} %" for n, f in flows.items())
                  + ". The spread is the known F2 limit of nozzle_flow level 0 (docs/lab/nozzle-flow.md), which is why the "
                  "walls and the exit plane differ. " + ("Outside the thrust tolerance: " + ", ".join(off) + ". " if off else
                  f"Every thrust by the walls is within {100 * tol:g} % of the target. ") + b["flow"]["note"] + ".",
                  numbers=nums, decision=f"{final} goes on to structure and print ({b['selection']['final_rule']})",
                  stage="flow")
        self.save()

    # ---- structure -------------------------------------------------------------------------------------------------

    def stage_structure(self, s):
        b, n = self.b, self.st["final"]
        sb, wall = b["structure"], self.st["wall_mm"]
        tag = f"{n}-w{wall:g}".replace(".", "p")
        rec, flow = self.st["cad"][tag], self.st["flow"][n]
        it = self.st.get("iteration", 0)
        proj = f"proof-{tag}"
        self.note(s, f"Proof analysis of {tag} (iteration {it}): " + sb["load_note"], stage="structural", iteration=it,
                  numbers={"wall": (wall, "mm", "design"), "proof_factor": (sb["proof_factor"], "1", "demonstration requirement")})
        s.call("project_create", {"name": proj, "description": f"proof pressure of {tag}", "overwrite": True})
        imp = s.call("geometry_import", {"path": rec["stl"], "units": "mm", "units_source": "user", "name": "nozzle"})
        t = find(imp, "translation_mm") or [0, 0, 0]
        ma = s.call("material_assign", {"body": "nozzle", "material": b["material"]["id"], "source": "user"})
        s.call("selection_create", {"name": "inner_wall", "body": "nozzle", "query": {"tag": "inner_wall"},
                                    "description": "the gas side", "source": "user"})
        s.call("selection_create", {"name": "plenum_face", "body": "nozzle", "query": {"tag": "inlet_face"},
                                    "description": "the inlet face bolted to the stand's plenum", "source": "user"})
        s.call("boundary_apply", {"name": "bolted", "kind": "fixed", "selection": "plenum_face", "source": "user",
                                  "description": "the flange's face on the plenum, held"})
        # the proof factor scales the pressure above the room's (nozzle_wall_loads' scale), on the flow's own table
        loads = s.call("nozzle_wall_loads", {"wall_pressure_table": flow["table"], "selection": "inner_wall",
                                             "gauge": "relative_to_pa", "pa_Pa": b["pa_Pa"], "scale": sb["proof_factor"],
                                             "name_prefix": "proof"})
        for cond in loads["boundary_conditions"]:
            if cond.get("kind") == "pressure":
                s.call("boundary_apply", dict(cond, source="user"))
        s.call("mesh_generate", {"method": "tet", "surface_size": f"{sb['surface_size_mm']} mm", "order": 2})
        run = s.call("analysis_run", {"analysis": "static_structural", "allow_duplicate": True, "label": f"proof {tag}"})
        job = run["job_id"]
        st = job_wait(s, job, self.log)
        summ = st.get("summary", {})
        self.log("  summary: " + json.dumps(summ)[:1500])
        self.log("  material_assign: " + json.dumps(ma)[:800])
        vmb = summ.get("von_mises") or {}
        # the Gauss-point peak, which the held face's singularity inflates (PEAK_STRESS_AT_SUPPORT): conservative
        vm, vm_nodal, vm_p99 = vmb.get("gauss_point_max_mpa"), vmb.get("nodal_average_max_mpa"), vmb.get("nodal_p99_mpa")
        warn = [w.get("code") for w in summ.get("result_warnings") or []]
        yld = find(summ, "yield_strength_mpa")
        if not num(yld):
            y = find(ma, "yield_strength_pa")
            yld = y / 1e6 if num(y) else None
        s.call("results_render", {"job_id": job, "quantity": "von_mises", "width": 1000, "height": 640,
                                  "title": f"von Mises at {k:g} x p0, {tag}"}, allow_fail=True)
        s.call("results_render", {"job_id": job, "quantity": "displacement", "width": 1000, "height": 640,
                                  "title": f"displacement at {k:g} x p0, {tag}"}, allow_fail=True)
        if not (num(vm) and num(yld)):
            raise ToolError(f"no peak von Mises ({vm}) or yield strength ({yld}) in the answers: the margin cannot be made")
        margin = yld / vm
        req, thin = sb["required_yield_margin"], sb["thin_wall_when_margin_above"]
        minw, step = b["part"]["min_wall_mm"], sb["wall_step_mm"]
        nxt = None
        if margin < req:
            nxt, why = mm(wall + step), f"the margin {margin:.2f} is below the required {req:g}: thicken the wall to {wall + step:g} mm"
        elif margin > thin and wall > max(minw, self.st.get("wall_floor_mm", 0)):
            minw = max(minw, self.st.get("wall_floor_mm", 0))
            nxt = mm(max(minw, wall - step))
            why = (f"the margin {margin:.1f} is far above {thin:g} (the brief's threshold for an over-built wall) and the wall "
                   f"is thicker than the printable minimum {minw:g} mm: thin it to {nxt:g} mm and analyse again")
        else:
            why = f"accept the {wall:g} mm wall (margin {margin:.2f}, required {req:g})"
        if nxt is not None and it + 1 >= sb["max_iterations"]:
            why += "; the brief's iteration limit is reached, so the wall stays"
            nxt = None
        self.st.setdefault("structure", []).append({"tag": tag, "job": job, "project": proj, "vm_MPa": vm, "yield_MPa": yld,
                                                    "vm_nodal_MPa": vm_nodal, "vm_p99_MPa": vm_p99, "warnings": warn,
                                                    "margin": margin, "translation_mm": t, "iteration": it,
                                                    "umax_mm": (summ.get("displacement") or {}).get("max_magnitude_mm")})
        if nxt is not None:
            self.st["next_wall_mm"] = nxt
        else:
            self.st["accepted"] = tag
        self.note(s, f"Proof of {tag}: peak von Mises {vm:.2f} MPa at a Gauss point ({vm_nodal:.2f} MPa nodal average; the "
                  f"99th percentile of nodal values {vm_p99:.3f} MPa) against the yield strength {yld:.1f} MPa of in718_lpbf "
                  "(as built, the mean of the XY and Z values of its source; Z alone is lower). The peak sits where the "
                  f"held inlet face meets the wall{' (' + ', '.join(warn) + ')' if warn else ''}: an ideal support makes it "
                  f"grow with refinement, so the margin {margin:.2f} taken on it is conservative. Rule: {sb['margin_rule']}",
                  numbers={"peak_von_mises": (vm, "MPa", "computed"), "von_mises_p99": (vm_p99, "MPa", "computed"),
                           "yield_strength": (yld, "MPa", "published"),
                           "margin_on_yield": (margin, "1", "computed"), "required_margin": (req, "1", "demonstration requirement")},
                  decision=why, stage="structural")
        self.save()

    # ---- print -----------------------------------------------------------------------------------------------------

    def stage_print(self, s):
        b, pb = self.b, self.b["print"]
        tag = self.st["accepted"]
        n, rec = self.st["final"], self.st["cad"][tag]
        d = self.st["designs"][n]
        it = self.st.get("iteration", 0)
        proj = f"print-{tag}"
        lib = b["material"]["inherent_strain_library"]
        self.note(s, f"LPBF print of {tag}: in718_lpbf with the inherent strain of the engine's library entry {lib}, built "
                  f"along +z with the inlet flange down, standing {pb['height_above_plate_mm']} mm above the plate on "
                  f"{pb['supports']['type']} supports, cut off at {pb['cut']['height_mm']} mm. Settings: "
                  + pb["settings_source"] + ". Recoater clearance: " + pb["recoater_source"] + ".",
                  stage="print", iteration=it)
        s.call("project_create", {"name": proj, "description": f"LPBF build of {tag}", "overwrite": True})
        s.call("geometry_import", {"path": rec["stl"], "units": "mm", "units_source": "user", "name": "nozzle"})
        s.call("geometry_place", {"body": "nozzle", "z_offset": f"{pb['height_above_plate_mm']} mm", "position": [0, 0]})
        s.call("material_assign", {"body": "nozzle", "material": b["material"]["id"], "source": "user"})
        s.call("mesh_generate", {"method": "voxel", "element_size": f"{pb['voxel_mm']} mm"})
        sup = dict(pb["supports"], height_above_plate=f"{pb['height_above_plate_mm']} mm")
        common = {"body": "nozzle", "layer_thickness_sim": f"{pb['layer_thickness_sim_mm']} mm",
                  "inherent_strain": {"library": lib}, "supports": sup,
                  "cut": {"height": f"{pb['cut']['height_mm']} mm", "kerf": f"{pb['cut']['kerf_mm']} mm",
                          "provenance": pb["cut"]["provenance"]}}
        sg = s.call("lpbf_supports_generate", common)
        self.log("  supports: " + json.dumps(sg)[:1200])
        run = s.call("lpbf_build_run", dict(common, layer_report=True, label=f"build {tag}",
                                            recoater={"clearance": f"{pb['recoater_clearance_mm']} mm",
                                                      "source": pb["recoater_source"]}), timeout=600)
        job = run["job_id"]
        st = job_wait(s, job, self.log, limit_s=4 * 3600)
        summ = st.get("summary", {})
        self.log("  build summary: " + json.dumps(summ)[:3000])
        res = summ.get("results") or {}
        dist = {d.get("state"): d for d in res.get("distortion") or []}
        final_state = (res.get("distortion") or [{}])[-1].get("state")
        # the named places: the middle of the wall at the throat and a quarter element below the exit face, in the build
        # frame (geometry_place stood the part's lowest point at height_above_plate; x and y stay centred)
        h, wall = pb["height_above_plate_mm"], self.st["wall_mm"]
        zt, rt = d["throat_axial_mm"], d["throat_radius_mm"]
        ze, re_ = d["contour_mm"][-1][0], d["exit_radius_mm"]
        locs = [{"name": "throat", "point_mm": [rt + 0.5 * wall, 0.0, h + zt]},
                {"name": "exit", "point_mm": [re_ + 0.5 * wall, 0.0, h + ze - 0.25 * pb["voxel_mm"]]}]
        pr = s.call("results_probe", {"job_id": job, "points_mm": [l["point_mm"] for l in locs], "history": True},
                    allow_fail=True) or {}
        self.log("  probe: " + json.dumps(pr)[:1500])
        for q, comp, title in (("displacement", "magnitude", "distortion |u|"), ("displacement", "z", "distortion u_z"),
                               ("principal_stress", "max", "largest principal stress"),
                               ("principal_stress", "min", "smallest principal stress"),
                               ("von_mises", None, "von Mises")):
            a = {"job_id": job, "quantity": q, "groups": ["part"], "width": 1000, "height": 640,
                 "title": f"{title}, {final_state}, {tag}"}
            if comp:
                a["component"] = comp
            s.call("results_render", a, allow_fail=True)
        self.st["print"] = {"project": proj, "job": job, "final_state": final_state, "locations": locs,
                            "warnings": [w.get("code") for w in summ.get("warnings") or []],
                            "distortion": {k: (v.get("max_displacement") or {}) for k, v in dist.items()},
                            "recoater": res.get("recoater"), "supports": {k: (res.get("supports") or {}).get(k)
                                                                          for k in ("elements", "part_elements", "volume_mm3")},
                            "peak_vm": {k: res.get(k) for k in ("peak_von_mises_before_cut_mpa", "peak_von_mises_after_cut_mpa")},
                            "probe": pr}
        self.save()
        # lpbf_compensate does not take the assigned material or the library entry as lpbf_build_run does (its schema wants
        # the elastic constants and three strains): both are passed as the build itself reported them
        mat, isn = (summ.get("model") or {}).get("material") or {}, (summ.get("model") or {}).get("inherent_strain") or {}
        cargs = dict(common, label=f"compensate {tag}", locations=locs,
                     material={"youngs_modulus": f"{mat['youngs_modulus_mpa']} MPa", "poissons_ratio": mat["poissons_ratio"],
                               "provenance": "user"},
                     inherent_strain={"exx": isn["exx"], "eyy": isn["eyy"], "ezz": isn["ezz"], "provenance": "calibrated",
                                      "source": f"engine library entry {lib} (src/ctl/lpbf_strains.json), as lpbf_build_run used it"[:159]},
                     compensation={"iterations": pb["compensation"]["iterations"], "alpha": pb["compensation"]["alpha"],
                                   "tolerance": f"{pb['compensation']['tolerance_mm']} mm"})
        comp = s.call("lpbf_compensate", cargs, timeout=600)
        cst = job_wait(s, comp["job_id"], self.log, limit_s=6 * 3600)
        csum = cst.get("summary", {})
        self.log("  compensation summary: " + json.dumps(csum)[:2500])
        self.st["print"]["compensation"] = {"job": comp["job_id"], "summary_keys": sorted(csum.keys())}
        self.save()
        iters = csum.get("history") if isinstance(csum.get("history"), list) else []
        cstl = (csum.get("compensated_stl") or {}).get("path")
        plastic = None
        if pb.get("plastic_sensitivity"):
            pr2 = s.call("lpbf_build_run", dict(common, plasticity={}, layer_report=False, label=f"plastic {tag}"), timeout=600)
            pst = job_wait(s, pr2["job_id"], self.log, limit_s=4 * 3600)
            pres = (pst.get("summary") or {}).get("results") or {}
            plastic = {"job": pr2["job_id"], "distortion": {d2.get("state"): (d2.get("max_displacement") or {}).get("magnitude_mm")
                                                            for d2 in pres.get("distortion") or []},
                       "peak_vm": {k: pres.get(k) for k in ("peak_von_mises_before_cut_mpa", "peak_von_mises_after_cut_mpa")}}
            self.st["print"]["plastic"] = plastic
        self.st["print"]["compensated_stl"] = cstl
        self.save()
        if cstl:   # the compensated STL as the agent would use it: imported in place of the nominal one, and seen (a
                   # project of its own, so after every build of the print project)
            s.call("project_create", {"name": f"compensated-{tag}", "description": f"the compensated STL of {tag}",
                                      "overwrite": True})
            s.call("geometry_import", {"path": cstl, "units": "mm", "units_source": "user", "name": "compensated"},
                   allow_fail=True)
            s.call("view_render", {"width": 1000, "height": 640}, allow_fail=True)
        # the closing note: every number from the answers above
        P = self.st["print"]
        nums = {}
        for st_name, dd in P["distortion"].items():
            if num(dd.get("magnitude_mm")):
                nums[f"distortion_max_{st_name}"] = (dd["magnitude_mm"], "mm", "computed")
        for k, v in P["peak_vm"].items():
            if num(v):
                nums[k.replace("_mpa", "")] = (v, "MPa", "computed")
        rc = P.get("recoater") or {}
        for k in ("flagged_layers_count", "largest_uplift_mm"):
            if num(rc.get(k)):
                nums[f"recoater_{k}"] = (rc[k], "1" if k.endswith("count") else "mm", "computed")
        for prb, loc in zip((pr.get("probes") or []), locs):
            u = prb.get("displacement_mm") or {}
            for c in ("x", "z", "magnitude"):
                if num(u.get(c)):
                    nums[f"{loc['name']}_u{c if c != 'magnitude' else ''}_final"] = (u[c], "mm", "computed")
            if num(prb.get("von_mises_mpa")):
                nums[f"{loc['name']}_von_mises_final"] = (prb["von_mises_mpa"], "MPa", "computed")
        best = next((h for h in iters if h.get("iteration") == csum.get("best_iteration")), iters[-1] if iters else {})
        for lab_, it_ in (("nominal", iters[0] if iters else {}), ("compensated", best)):
            for k in ("max_deviation_mm", "rms_deviation_mm"):
                if num(it_.get(k)):
                    nums[f"{k.replace('_mm', '')}_{lab_}"] = (it_[k], "mm", "computed")
            for lo in it_.get("locations") or []:
                if num(lo.get("magnitude_mm")):
                    nums[f"{lo['name']}_deviation_{lab_}"] = (lo["magnitude_mm"], "mm", "computed")
        if num(csum.get("residual_fraction")):
            nums["compensation_residual_fraction"] = (csum["residual_fraction"], "1", "computed")
        if plastic:
            for k, v in plastic["distortion"].items():
                if num(v):
                    nums[f"plastic_distortion_max_{k}"] = (v, "mm", "computed")
            for k, v in plastic["peak_vm"].items():
                if num(v):
                    nums[f"plastic_{k.replace('_mpa', '')}"] = (v, "MPa", "computed")
        self.note(s, f"LPBF of {tag}: distortion (largest |u| over the part, each state), the named places (throat and exit, "
                  "middle of the wall), the recoater check, the residual stress (elastic build, as the library entry was "
                  f"fitted; warnings {', '.join(P['warnings']) or 'none'}: an elastic build does not cap the stress at "
                  "yield, so its peaks are not design values, and the peak is taken over the supports too; the named places show "
                  "the part's own level" + ("; the plastic build beside it is a sensitivity outside "
                  "the entry's fitted settings" if plastic else "") + "), and the compensation over "
                  f"{len(iters)} builds ({csum.get('stopped_by')}), which wrote the pre-deformed STL {cstl}. Not validated by measurement: the "
                  "strain was fitted on another part (AM-Bench 2022 bridge, NIST AMMT) and never tested blind.",
                  numbers=nums, decision="print the compensated STL; machine the plenum face after the cut (the cut "
                  "springback is the largest distortion)", stage="print")
        self.save()

    # ---- report ----------------------------------------------------------------------------------------------------

    def stage_report(self, s=None):
        folder = self.st["campaign_folder"]
        out = {}
        for tool in ("report.py", "dossier.py", "check.py"):
            r = subprocess.run([sys.executable, str(ROOT / "tools" / "campaign" / tool), folder], cwd=str(ROOT),
                               capture_output=True, text=True)
            out[tool] = {"exit": r.returncode, "tail": (r.stdout + r.stderr)[-1500:]}
            self.log(f"  {tool}: exit {r.returncode}\n{(r.stdout + r.stderr)[-800:]}")
        self.st["report"] = out
        self.save()


class Node:
    """a compute node of tools/remote.py: the run folder copied there and back at the same absolute path, and this
    script run there as a detached job in the node's copy of the repository (its lane)"""

    def __init__(self, name, lane, run, log):
        sys.path.insert(0, str(ROOT / "tools"))
        import remote  # noqa: E402  (tools/remote.py: nodes.json, the lane's places, ssh)
        self.r, self.name, self.lane, self.run, self.log = remote, name, lane, str(run).rstrip("/"), log
        self.n = remote.place(remote.load_nodes()[name], lane)
        # this checkout's files into the lane's copy (the lane is built once: remote.py build NODE openphysics-mcp ...)
        out = subprocess.run([sys.executable, str(ROOT / "tools" / "remote.py"), "--lane", lane, "sync", name, "--untracked"],
                             capture_output=True, text=True, cwd=str(ROOT))
        log("  " + (out.stdout.strip().splitlines() or ["sync: no answer " + out.stderr[-300:]])[-1])

    def rsync(self, src, dst, extra=()):
        rsh = " ".join(shlex.quote(a) for a in self.r.ssh_base(self.n)[:-1])
        cmd = ["rsync", "-az", "-e", rsh]
        if self.n["kind"] == "windows-wsl":
            cmd += ["--rsync-path=wsl -d %s rsync" % self.n["distro"]]
        r = subprocess.run(cmd + list(extra) + [src, dst], capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(f"rsync {src} -> {dst}: {r.stderr[-800:]}")

    def remote_path(self):
        return "%s@%s:%s/" % (self.n["user"], self.n["host"], self.run)

    def push(self):
        self.r.linux(self.n, "mkdir -p %s" % shlex.quote(self.run))
        for sub in ("campaigns", "lab/cad", "lab/nozzle"):   # what the Mac's stages write
            if os.path.isdir(os.path.join(self.run, sub)):
                self.r.linux(self.n, "mkdir -p %s" % shlex.quote(self.run + "/" + sub))
                self.rsync(self.run + "/" + sub + "/", self.remote_path() + sub + "/")
        self.rsync(self.run + "/state.json", self.remote_path())

    def pull(self):
        """what the next stage here needs: the campaign record (its pictures and report), the state and the logs; the
        projects (ws/, about 90 MB per structural run) and the flow and print results stay on the node, where the
        report hashes them"""
        self.rsync(self.remote_path() + "campaigns/", self.run + "/campaigns/")
        self.rsync(self.remote_path(), self.run + "/", ["--include=state.json", "--include=pipeline-*.log", "--exclude=*"])

    def command(self, brief_rel, stage, wait_seconds=None):
        """the command that starts one stage on the node (tools/remote.py run), --wait-seconds passed on when it is set"""
        return ([sys.executable, str(ROOT / "tools" / "remote.py"), "--lane", self.lane, "run", self.name, "--name",
                 f"coldgas-{stage}", "--", "python3", "tools/pipeline/coldgas_nozzle.py", "--brief", brief_rel, "--run",
                 self.run, "--stages", stage, "--single"] + ([] if wait_seconds is None else ["--wait-seconds", "%g" % wait_seconds]))

    def stage(self, brief_rel, stage, limit_s=3 * 3600, wait_seconds=None):
        """run one stage there, detached, and wait for it; returns the job id"""
        self.push()
        out = subprocess.run(self.command(brief_rel, stage, wait_seconds), capture_output=True, text=True, cwd=str(ROOT))
        job = next((w for line in out.stdout.splitlines() if "started" in line for w in line.split() if w[:8].isdigit()), None)
        if not job:
            raise RuntimeError(f"the node did not start the stage: {out.stdout[-500:]} {out.stderr[-500:]}")
        self.log(f"  {self.name}: job {job} (lane {self.lane})")
        jd = "%s/%s" % (self.n["jobs"], job)
        t0 = time.time()
        while True:
            time.sleep(20)
            st = self.r.linux(self.n, "cat %s/state; cat %s/exit 2>/dev/null; true" % (jd, jd), check=False).split()
            if st and st[0] == "done":
                break
            if time.time() - t0 > limit_s:
                raise RuntimeError(f"job {job} still running after {limit_s} s")
        self.pull()
        tail = self.r.linux(self.n, "tail -n 30 %s/log" % jd, check=False)
        self.log(f"  {self.name}: job {job} ended, exit {st[1] if len(st) > 1 else '?'}\n{tail}")
        if len(st) < 2 or st[1] != "0":
            raise RuntimeError(f"stage {stage} failed on {self.name} (job {job})")
        return job


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--brief", required=True)
    ap.add_argument("--run", required=True, help="the run folder (same absolute path on every machine)")
    ap.add_argument("--stages", default="all")
    ap.add_argument("--node", help="run flow, structure and print on this compute node (tools/remote.py)")
    ap.add_argument("--lane", default="coldgas", help="the node's lane (tools/remote.py), synced and built beforehand")
    ap.add_argument("--single", action="store_true", help="run only the stages given (a node's part of a split run)")
    ap.add_argument("--wait-seconds", type=float, help="nozzle_flow in the background, followed by run_status where it is served")
    a = ap.parse_args()
    stages = STAGES if a.stages == "all" else a.stages.split(",")
    p = Pipeline(a.brief, a.run)
    p.wait_seconds = a.wait_seconds
    node = Node(a.node, a.lane, a.run, p.log) if a.node else None
    brief_rel = os.path.relpath(p.brief_path, ROOT)
    queue = list(stages)
    while queue:
        stage = queue.pop(0)
        if stage not in STAGES:
            sys.exit(f"unknown stage {stage}")
        p.log(f"== {stage}" + (f" on {a.node}" if node and stage not in MAC_STAGES else ""))
        if node and stage not in MAC_STAGES:
            node.stage(brief_rel, stage, wait_seconds=a.wait_seconds)
            p.st = json.loads(p.state_path.read_text())
        elif stage == "report":
            p.stage_report()
        else:
            s = p.server()
            try:
                getattr(p, "stage_" + stage)(s)
                p.st.setdefault("stages_done", []).append(stage)
                p.save()
            finally:
                s.close()
        # a result that asks for another wall sends the part back to CAD: a structural margin (then structure again), or a
        # wall cad_check finds too thin to print (then CAD again, before the structure that follows anyway)
        if stage in ("structure", "cad") and p.st.get("next_wall_mm") and not a.single:
            p.st["wall_mm"] = mm(p.st.pop("next_wall_mm"))
            p.st["iteration"] = p.st.get("iteration", 0) + 1
            p.save()
            queue[:0] = ["cad"] if stage == "cad" else ["cad", "structure"]
            if stage == "cad" and "structure" not in queue:
                queue.insert(1, "structure")


if __name__ == "__main__":
    main()
