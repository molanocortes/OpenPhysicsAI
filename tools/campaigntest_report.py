#!/usr/bin/env python3
"""campaigntest_report.py - the campaign report tools (tools/campaign/, docs/campaign.md) on a real campaign.

The test drives the engine over MCP stdio as an agent would, through a two-iteration design campaign for a tension link
(a bar pulled along its length; demonstration inputs: a verification material, a demonstration load and allowable),
records every call in the campaign format of docs/campaign.md itself (it stands in for the MCP-side recorder), then
runs report.py, dossier.py and check.py and checks what they made against independent computations.

The campaign: iteration 1, a 60 x 10 x 10 mm bar; iteration 2, 60 x 8 x 8 mm. Per iteration: project_create,
geometry_import of the STL, view_render (cad); material, voxel mesh, three frictionless supports, 2000 N on the far end,
static analysis, results_query, results_render (structural), the second iteration at element sizes 2 mm and 1 mm; a
transient conduction to steady state on iteration 2 (thermal); a refused and an accepted lpbf_build_run with a test
inherent strain, a probe history over its layers and a render (print); notes with decisions.

CRITERIA (written before the first run, 2026-10-29; never amended silently):
 C1 the fixture is real physics: every intended call succeeds (the deliberately refused one fails with
    PRECONDITION_FAILED); the largest von Mises stress of each static run equals the closed form F / A within 1e-6
    relative and the end's x displacement equals F L / (E A) within 1e-6 relative (with frictionless supports on three
    orthogonal faces the exact solution is uniform uniaxial stress, which hex8 represents exactly); the coldest
    temperature after ten diffusion times equals the steady closed form of a bar held at one end and cooled by
    convection at the other, within 0.01 degC.
 C2 the format: load_campaign finds zero problems in the folder; on a copy broken in four ways (a stage not in the
    list, a number without a unit, a state not in the list, an image whose bytes changed) it names each of the four.
 C3 the pictures: every image decodes with tools/pngcheck.py's independent decoder, its SHA-256 equals the event's,
    and tools/campaign/raster.py's decoder gives the same pixels; raster.py's encoder round-trips a test image through
    the independent decoder bit for bit.
 C3b (written 2026-11-08 before its first run, with the package mcp-agent-tools's review, before raster.py's decoder
    reverses filters 1, 2 and 4 another way): on synthetic PNGs of colour types 2 and 6 (the two the independent decoder
    reads), 1, 2, 5 and 37 pixels wide and 10 rows tall, whose rows take the filters 0 to 4 in turn over pseudo-random
    bytes (seeded), raster.py's decoder gives the independent decoder's pixels byte for byte (RGBA composited over
    white, as raster.py documents).
 C4 report.md: the stages appear in the order of docs/campaign.md, each stage with events has a section, each of its
    iterations a subsection, every event's seq appears, every image is referenced, every note's decision is quoted,
    the absent flow stage is said to be absent, and the provenance table lists every image and file with the SHA-256
    recomputed from the file (all "matches").
 C5 check.py exits 0 on the campaign with zero untraced numbers and zero failures, and traces at least as many numbers
    by key as the events carry; on copies of the report with one number changed by one unit of its last digit, one
    key removed, one quote altered, and one plotted point moved by 5 px, it exits 1 and names the fault each time.
 C6 the plots: the trade-off SVG has exactly one panel per number whose value changes between iterations (counted
    independently from the events here); the convergence SVG plots the iteration-2 stress against the element size at
    both sizes; the history SVG has a per-layer panel with one point per stored time of the build; in every panel each
    point's position is the panel's linear map of its value, recomputed here from the panel's own attributes.
 C7 the dossier: dossier.png decodes with the independent decoder, is at most 1200 px wide, its SHA-256 is the one
    dossier.json records, and the mean colour of every thumbnail in it equals the mean colour of its source picture
    within 3 levels per channel (area averaging keeps the mean); every number of dossier.json is traced by check.py,
    and every stage with numbers has at least one there.
 C8 docs/map/states.json passes tools/states_check.py, and its self-test passes.
 C9 the whole test takes under 120 s on the development Mac.
 C10 (added 2026-10-29, written before the first run) relocatable campaigns: on a copy whose files are recorded relative
    to a root (root "workspace", campaign.json naming a folder that does not exist on this machine) check.py exits 1 and
    names the first file as missing; with --root workspace=DIR for the folder where the files really are it exits 0 with
    every file hashed; with campaign.json naming that folder it exits 0 without the flag; and report.py with the flag lists
    every file as matching in its provenance table. A copy with the same files recorded by absolute paths (the form of
    campaigns made before the rule) also exits 0. A file with a root that campaign.json does not name is a format problem.
 C11 (added 2026-10-29, written before the first run) numbers that name their source: a note with a number at state
    "validated" and no source makes check.py exit 1 with "claims validated" (over-claimed); with source_seq naming a call
    whose tool has a family that reaches verified in docs/map/states.json it exits 0 and the report says which tool made
    it; a "validated" number with source_tool naming a tool that reaches validated, 0, and naming a tool no family of
    which reaches validated, 1 (every tool the campaign called reaches verified, so validated tells them apart);
    a source_seq naming a call that failed, one naming no call and one whose source_tool disagrees with the call's tool
    are format problems.

 Q1 to Q6 (added 2026-11-07, package mcp-agent-tools; written before the first run in docs/campaign.md, "The report
    through MCP", where they are kept): campaign_report on this campaign answers the paths and check.py's own summary and
    failures (Q1), dossier.png as one image block with its SHA-256 (Q2); it is not recorded (Q3); it is refused with no
    campaign open, for an unknown or a malformed id, and under --profile design (Q4); on copies with a changed picture or
    an over-claimed number it answers ok with those failures, as check.py does (Q5); the test stays under 120 s (Q6).
 Q7 and Q8 (added 2026-11-08 after the package's review, written before their first run in the same section): with a
    dossier.py that fails, the answer is ok with no picture, passed false and a dossier_note naming the exit status and
    the script's message, and a report.py that fails is refused although an earlier report.md is there (Q7); the
    instructions name campaign_report only where tools/list lists it (Q8).

Run from the repository root (the engine binary: OPENPHYSICS_MCP, else ./openphysics-mcp, else ./navier-mcp):
    python3 tools/campaigntest_report.py [--keep DIR]
With --keep the campaign and its report stay in DIR; otherwise they go to a temporary folder deleted when every check
passes.
"""
import base64
import datetime
import hashlib
import json
import os
import random
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import threading
import time
import zlib
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(ROOT / "tools" / "campaign"))
import mcptest  # noqa: E402
import pngcheck  # noqa: E402
import raster  # noqa: E402
from common import STAGES, load_campaign, resolve  # noqa: E402

PASS = 0
FAIL = 0
T0 = time.time()

F_N = 2000.0                    # the demonstration load, N
L_MM = 60.0                     # the link's length, mm
E_MPA = 70000.0                 # the verification material's modulus
K, RHO, CP = 20.0, 2680.0, 500.0
H_CONV, T_HOT, T_AMB = 60.0, 100.0, 20.0
MATERIAL = {"id": "verification_metal", "name": "Verification metal (not data for any alloy)", "family": "metal",
            "status": "user_supplied", "processes": ["lpbf"],
            "provenance": "campaigntest_report.py: verification values with closed-form answers, not data for any material",
            "density_kg_m3": {"value": RHO}, "youngs_modulus_pa": {"value": E_MPA * 1e6}, "poisson_ratio": {"value": 0.33},
            "conductivity_w_per_mk": {"value": K}, "specific_heat_j_per_kgk": {"value": CP},
            "expansion_1_per_k": {"value": 1.2e-5}}
STRAIN = {"exx": -0.001, "eyy": -0.002, "ezz": -0.01, "provenance": "user",
          "source": "a test tensor for the report test, not a calibration"}
LPBF_MATERIAL = {"youngs_modulus": "70000 MPa", "poissons_ratio": 0.33, "provenance": "user"}
CUT = {"height": "2 mm", "kerf": "1 mm", "from_x": "4 mm", "provenance": "assumed"}


class BinClient(mcptest.Client):
    """mcptest's client on another copy of openphysics-mcp (Q8: the program alone in a folder)"""
    def __init__(self, exe, args):
        self.proc = subprocess.Popen([str(exe)] + args, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        self.next_id = 1
        self.buf = b""
        self.all_lines = []


def check(cond, what):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print(f"  FAIL: {what}")


def box_stl(path, sx, sy, sz, header):
    v = [(x, y, z) for z in (0, sz) for y in (0, sy) for x in (0, sx)]
    faces = [(0, 2, 3), (0, 3, 1), (4, 5, 7), (4, 7, 6), (0, 1, 5), (0, 5, 4), (2, 6, 7), (2, 7, 3), (0, 4, 6),
             (0, 6, 2), (1, 3, 7), (1, 7, 5)]
    with open(path, "wb") as f:
        f.write(header.encode().ljust(80, b" ")[:80])
        f.write(struct.pack("<I", len(faces)))
        for a, b, c in faces:
            f.write(struct.pack("<3f", 0, 0, 0))
            for i in (a, b, c):
                f.write(struct.pack("<3f", *v[i]))
            f.write(b"\0\0")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def cap(v, depth=0):
    """the recorder's size-capped subset: long strings and lists cut, images never kept inline"""
    if isinstance(v, dict):
        return {k: cap(x, depth + 1) for k, x in v.items() if k != "data"}
    if isinstance(v, list):
        return [cap(x, depth + 1) for x in v[:64]]
    if isinstance(v, str) and len(v) > 400:
        return v[:400] + "..."
    return v


class Recorder:
    """writes the campaign folder of docs/campaign.md while the client calls the engine"""

    def __init__(self, client, folder, meta):
        self.c, self.dir, self.seq = client, Path(folder), 0
        (self.dir / "images").mkdir(parents=True, exist_ok=True)
        (self.dir / "files").mkdir(exist_ok=True)
        (self.dir / "campaign.json").write_text(json.dumps(meta, indent=1) + "\n")
        self.log = open(self.dir / "events.jsonl", "w")

    @staticmethod
    def now():
        return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    def _write(self, ev):
        self.log.write(json.dumps(ev, separators=(",", ":")) + "\n")
        self.log.flush()

    def call(self, tool, args, stage, iteration, numbers=None, caption=None, files=None, expect_ok=True):
        self.seq += 1
        t = time.time()
        resp = self.c.call(tool, args)
        dur = time.time() - t
        res = resp.get("result", {})
        sc = res.get("structuredContent") or {}
        ok = sc.get("ok") is True
        images = []
        for k, item in enumerate(i for i in res.get("content", []) if i.get("type") == "image"):
            rel = f"images/{self.seq}_{tool}" + (f"_{k}" if k else "") + ".png"
            (self.dir / rel).write_bytes(base64.b64decode(item["data"]))
            images.append({"path": rel, "sha256": sha(self.dir / rel), "caption": caption or tool})
        result = cap(sc)
        nums = {}
        for name, spec in (numbers or {}).items():
            n = {"value": resolve(result, spec["path"]), "unit": spec["unit"], "state": spec["state"],
                 "source_path": spec["path"]}
            if "vs" in spec:
                n["vs"] = spec["vs"]
            nums[name] = n
        ev = {"seq": self.seq, "time_utc": self.now(), "kind": "call", "tool": tool, "stage": stage, "iteration": iteration,
              "args": cap(args), "ok": ok, "duration_s": round(dur, 6), "result": result, "images": images,
              "files": [{"path": f, "sha256": sha(self.dir / f)} for f in (files or [])], "numbers": nums}
        self._write(ev)
        check(ok == expect_ok, f"#{self.seq} {tool}: ok is {ok} ({json.dumps(sc.get('error'))[:300]})")
        return sc.get("value", {}) if ok else sc.get("error", {})

    def note(self, stage, iteration, text, decision=None):
        self.seq += 1
        ev = {"seq": self.seq, "time_utc": self.now(), "kind": "note", "stage": stage, "iteration": iteration, "text": text}
        if decision:
            ev["decision"] = decision
        self._write(ev)


def wait_job(rec, job, stage, it, numbers=None):
    st = {}
    for _ in range(60):
        st = rec.c.call("job_status", {"job_id": job, "wait_seconds": 10})["result"]["structuredContent"]["value"]
        if st.get("state") not in ("queued", "running"):
            break
    # the final status is recorded as one call, as an agent's last poll would be
    return rec.call("job_status", {"job_id": job}, stage, it, numbers=numbers)


def campaign(rec, tmp):
    """the two iterations; returns the values the closed forms are checked against"""
    got = {"static": [], "thermal": None, "build": None}
    for it, side in ((1, 10.0), (2, 8.0)):
        name = f"files/link_it{it}.stl"
        box_stl(rec.dir / name, L_MM, side, side, f"tension link, iteration {it}")
        rec.call("project_create", {"name": f"link_it{it}", "description": "tension link, demonstration campaign"}, "cad", it)
        rec.call("geometry_import", {"path": str(rec.dir / name), "units": "mm", "name": "link"}, "cad", it,
                 numbers={"volume_mm3": {"path": "value.body.volume_mm3", "unit": "mm^3", "state": "mcp"}}, files=[name])
        rec.call("view_render", {"width": 480, "height": 320}, "cad", it,
                 caption=f"Iteration {it}: the link, {L_MM:g} x {side:g} x {side:g} mm, as imported")
        rec.call("material_define", {"material": MATERIAL}, "structural", it)
        rec.call("material_assign", {"body": "link", "material": MATERIAL["id"], "source": "user"}, "structural", it)
        for nm, ax, at in (("sym_x", "x", "min"), ("sym_y", "y", "min"), ("base", "z", "min"), ("end", "x", "max")):
            rec.call("selection_create", {"name": nm, "query": {"plane": {"axis": ax, "at": at}}, "body": "link"}, "structural", it)
        for nm in ("sym_x", "sym_y", "base"):
            rec.call("boundary_apply", {"name": nm + "_bc", "kind": "frictionless_support", "selection": nm, "source": "user"},
                     "structural", it)
        rec.call("boundary_apply", {"name": "pull", "kind": "force", "selection": "end", "force": [F_N, 0, 0], "source": "user"},
                 "structural", it)
        for size in ((2.0,) if it == 1 else (2.0, 1.0)):
            rec.call("mesh_generate", {"element_size": f"{size:g} mm"}, "structural", it,
                     numbers={"elements": {"path": "value.mesh.elements", "unit": "1", "state": "mcp"}})
            job = rec.call("analysis_run", {"label": f"iteration {it}, {size:g} mm"}, "structural", it)["job_id"]
            st = wait_job(rec, job, "structural", it, numbers={
                "element_size_mm": {"path": "value.summary.model.element_size_mm[0]", "unit": "mm", "state": "mcp"},
                "max_von_mises_mpa": {"path": "value.summary.von_mises.nodal_average_max_mpa", "unit": "MPa", "state": "mcp",
                                      "vs": "element_size_mm"}})
            q = rec.call("results_query", {"job_id": job, "quantity": "displacement", "component": "x"}, "structural", it,
                         numbers={"end_ux_mm": {"path": "value.statistics.max", "unit": "mm", "state": "mcp"}})
            got["static"].append((side, (st.get("summary") or {}).get("von_mises", {}).get("nodal_average_max_mpa"),
                                  (q.get("statistics") or {}).get("max")))
        rec.call("results_render", {"job_id": job, "quantity": "von_mises", "width": 480, "height": 320}, "structural", it,
                 caption=f"Iteration {it}: von Mises stress under the demonstration load")
        area = side * side
        if it == 1:
            rec.note("structural", 1, f"The largest von Mises stress equals the closed form F / A = {F_N:g} N / {area:g} mm^2 = "
                     f"{F_N / area:g} MPa, far below the demonstration allowable of 100 MPa.",
                     decision="Shrink the section from 10 mm to 8 mm square to save mass; keep the length.")
    # thermal on iteration 2: one end held hot, the other cooled by convection, run to steady state
    rec.call("boundary_apply", {"name": "hot", "kind": "temperature", "selection": "sym_x", "temperature": f"{T_HOT:g} degC",
                                "source": "user"}, "thermal", 2)
    rec.call("boundary_apply", {"name": "cooled", "kind": "convection", "selection": "end",
                                "convection": {"coefficient": H_CONV, "ambient": f"{T_AMB:g} degC"}, "source": "user"}, "thermal", 2)
    job = rec.call("analysis_run", {"analysis": "transient_thermal", "end_time": "7200 s", "time_step": "60 s",
                                    "initial_temperature": f"{T_AMB:g} degC", "output_every": 10, "label": "iteration 2, heat"},
                   "thermal", 2)["job_id"]
    wait_job(rec, job, "thermal", 2)
    q = rec.call("results_query", {"job_id": job, "quantity": "temperature"}, "thermal", 2,
                 numbers={"coldest_c": {"path": "value.statistics.min", "unit": "degC", "state": "mcp"}})
    got["thermal"] = (q.get("statistics") or {}).get("min")
    rec.call("results_probe", {"job_id": job, "points_mm": [[0, 0, 4]], "history": True}, "thermal", 2)
    rec.call("results_render", {"job_id": job, "quantity": "temperature", "width": 480, "height": 320}, "thermal", 2,
             caption="Iteration 2: temperature at the end of the conduction run")
    rec.note("thermal", 2, "The coldest face reaches the steady closed form of a bar held at one end and cooled by "
             "convection at the other; the demonstration heat load does not limit the design.")
    # the print: a refused build (no provenance on the strain), then the build
    rec.call("lpbf_build_run", {"body": "link", "layer_thickness_sim": "1 mm",
                                "inherent_strain": {k: v for k, v in STRAIN.items() if k != "provenance"},
                                "material": LPBF_MATERIAL}, "print", 2, expect_ok=False)
    v = rec.call("lpbf_build_run", {"body": "link", "build_orientation": "X", "layer_thickness_sim": "1 mm",
                                    "inherent_strain": STRAIN, "material": LPBF_MATERIAL, "cut": CUT,
                                    "label": "iteration 2, build"}, "print", 2)
    st = wait_job(rec, v["job_id"], "print", 2, numbers={
        "layers": {"path": "value.summary.results.layers", "unit": "1", "state": "demonstration"},
        "tip_uz_after_cut_mm": {"path": "value.summary.results.tip_uz_after_cut_mm", "unit": "mm", "state": "demonstration"},
        "peak_von_mises_after_cut_mpa": {"path": "value.summary.results.peak_von_mises_after_cut_mpa", "unit": "MPa",
                                         "state": "demonstration"}})
    got["build"] = (st.get("summary") or {}).get("results") or {}
    rec.call("results_probe", {"job_id": v["job_id"], "points_mm": [[L_MM / 2 - 0.5, 0, 7.5]], "history": True}, "print", 2)
    rec.call("results_render", {"job_id": v["job_id"], "quantity": "displacement", "width": 480, "height": 320}, "print", 2,
             caption="Iteration 2: displacement after the build and the cut (test inherent strain, demonstration)")
    rec.note("print", 2, "The build with a test inherent strain shows the method end to end; its distortion is a "
             "demonstration until a calibrated strain for the alloy and machine is given.",
             decision="Keep iteration 2; calibrate the inherent strain before trusting the distortion.")
    return got


def run(tool, *args):
    p = subprocess.run([sys.executable, str(ROOT / "tools" / "campaign" / tool), *map(str, args)], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def svg_panels(path):
    ns = "{http://www.w3.org/2000/svg}"
    root = ET.parse(path).getroot()
    out = []
    for g in root.iter(ns + "g"):
        if g.get("class") != "panel":
            continue
        a = {k: float(g.get("data-" + k)) for k in ("x0", "x1", "px0", "px1", "y0", "y1", "py0", "py1")}
        title = next(iter(g.iter(ns + "text"))).text
        pts = [(float(c.get("data-x")), float(c.get("data-y")), float(c.get("cx")), float(c.get("cy")))
               for c in g.iter(ns + "circle") if c.get("class") == "pt"]
        out.append((title, a, pts))
    return out


def main():
    keep = Path(sys.argv[sys.argv.index("--keep") + 1]).resolve() if "--keep" in sys.argv else None
    env_bin = os.environ.get("OPENPHYSICS_MCP")
    mcp = Path(env_bin) if env_bin else next((p for p in (ROOT / "openphysics-mcp", ROOT / "navier-mcp") if p.exists()), None)
    if not mcp or not mcp.exists():
        print("no engine binary: build openphysics-mcp or set OPENPHYSICS_MCP")
        return 2
    mcptest.MCP = mcp
    tmp = Path(tempfile.mkdtemp(prefix="openphysics-campaignreport-"))
    root = keep or tmp
    if keep and keep.exists():
        shutil.rmtree(keep)
    folder = root / "link-demo"
    print(f"== the campaign, driven over MCP ({mcp})")
    c = mcptest.Client(["--embedded", "--workspace", str(tmp / "ws"), "--allow-read", str(root)])
    c.initialize()
    meta = {"id": "link-demo", "title": "A printed tension link: a demonstration campaign",
            "brief": "Size a metal tension link of 60 mm length for a 2000 N pull with a demonstration allowable of "
                     "100 MPa, check its heat path, and simulate its LPBF build. Demonstration inputs throughout: a "
                     "verification material and a test inherent strain, not data for any alloy or machine.",
            "created_utc": Recorder.now(), "tool_version": f"campaigntest_report.py driving {mcp.name}"}
    rec = Recorder(c, folder, meta)
    try:
        got = campaign(rec, tmp)
    finally:
        rec.log.close()
        c.close()

    print("== C1 the fixture against closed forms")
    for side, vm, ux in got["static"]:
        a = side * side
        check(vm is not None and abs(vm / (F_N / a) - 1) <= 1e-6, f"section {side:g} mm: von Mises {vm} against F/A {F_N / a}")
        want = F_N * L_MM / (E_MPA * a)
        check(ux is not None and abs(ux / want - 1) <= 1e-6, f"section {side:g} mm: end ux {ux} against FL/EA {want}")
    a_m2 = 64e-6
    q = (T_HOT - T_AMB) / (L_MM * 1e-3 / (K * a_m2) + 1 / (H_CONV * a_m2))
    t_cold = T_AMB + q / (H_CONV * a_m2)
    check(got["thermal"] is not None and abs(got["thermal"] - t_cold) <= 0.01,
          f"coldest {got['thermal']} degC against the steady closed form {t_cold:.4f} degC")
    print(f"   stresses {[round(s[1], 6) for s in got['static']]} MPa, coldest {got['thermal']:.4f} degC "
          f"(closed form {t_cold:.4f}), build tip {got['build'].get('tip_uz_after_cut_mm')} mm over {got['build'].get('layers')} layers")

    print("== C2 the format")
    meta2, events, problems = load_campaign(folder)
    check(problems == [], f"no format problems ({problems[:3]})")
    broken = tmp / "broken"
    shutil.copytree(folder, broken)
    evs = [json.loads(l) for l in (broken / "events.jsonl").read_text().splitlines()]
    evs[0]["stage"] = "aerodynamics"
    withnum = next(e for e in evs if e.get("numbers"))
    first = next(iter(withnum["numbers"]))
    withnum["numbers"][first]["unit"] = ""
    other = next(e for e in evs if e.get("numbers") and e is not withnum)
    other["numbers"][next(iter(other["numbers"]))]["state"] = "trusted"
    (broken / "events.jsonl").write_text("".join(json.dumps(e) + "\n" for e in evs))
    img = next(e for e in evs if e.get("images"))["images"][0]["path"]
    (broken / img).write_bytes((broken / img).read_bytes() + b"\0")
    _, _, bp = load_campaign(broken)
    check(any("aerodynamics" in p for p in bp), "a stage not in the list is named")
    check(any("no unit" in p for p in bp), "a number without a unit is named")
    check(any("trusted" in p for p in bp), "a state not in the list is named")
    code, outp = run("report.py", broken)
    code, outp = run("check.py", broken)
    check(code == 1 and "SHA-256 on disk differs" in outp, "an image whose bytes changed is named by check.py")

    print("== C3 the pictures")
    nimg = 0
    for e in events:
        for im in e.get("images") or []:
            data = (folder / im["path"]).read_bytes()
            w, h, ch, px = pngcheck.decode_png(data)
            rw, rh, rpx = raster.decode_png(data)
            if ch == 3:
                rgb = px
            else:  # RGBA composited over white, as raster.py documents
                rgb = bytes((px[i + c] * px[i + 3] + 255 * (255 - px[i + 3])) // 255 for i in range(0, len(px), 4) for c in range(3))
            check(hashlib.sha256(data).hexdigest() == im["sha256"], f"{im['path']}: SHA-256 as recorded")
            check((w, h) == (rw, rh) and bytes(rpx) == rgb, f"{im['path']}: the two decoders agree ({ch} channels)")
            nimg += 1
    renders = sum(1 for e in events if e.get("tool") in ("view_render", "results_render") and e.get("ok"))
    check(renders >= 6 and nimg == renders, f"one picture per render call ({nimg} pictures, {renders} renders)")
    tw, th = 37, 23
    test = bytearray((x * 7 + y * 13 + c * 51) % 256 for y in range(th) for x in range(tw) for c in range(3))
    w, h, ch, px = pngcheck.decode_png(raster.encode_png(tw, th, test))
    check((w, h, ch) == (tw, th, 3) and px == bytes(test), "raster.py's encoder round-trips through the independent decoder")
    # C3b: every filter, on seeded pseudo-random rows, both colour types the independent decoder reads
    rng = random.Random(20261108)

    def chunk(kind, body):
        return struct.pack(">I", len(body)) + kind + body + struct.pack(">I", zlib.crc32(kind + body) & 0xFFFFFFFF)
    for ctype, nch in ((2, 3), (6, 4)):
        for sw in (1, 2, 5, 37):
            sh = 10
            raw = b"".join(bytes([y % 5]) + bytes(rng.randrange(256) for _ in range(sw * nch)) for y in range(sh))
            data = (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", sw, sh, 8, ctype, 0, 0, 0))
                    + chunk(b"IDAT", zlib.compress(raw)) + chunk(b"IEND", b""))
            w, h, ch, px = pngcheck.decode_png(data)
            rw, rh, rpx = raster.decode_png(data)
            rgb = px if ch == 3 else bytes((px[i + c] * px[i + 3] + 255 * (255 - px[i + 3])) // 255 for i in range(0, len(px), 4) for c in range(3))
            check((w, h) == (rw, rh) == (sw, sh) and bytes(rpx) == rgb,
                  f"C3b: colour type {ctype}, {sw} px wide, filters 0 to 4: raster.py's pixels are the independent decoder's")

    print("== report.py, dossier.py, check.py")
    t = time.time()
    for tool in ("report.py", "dossier.py"):
        code, outp = run(tool, folder)
        check(code == 0, f"{tool} runs ({outp.strip()[-300:]})")
        print("   " + outp.strip().splitlines()[-1])
    code, outp = run("check.py", folder, "--json")
    try:
        res = json.loads(outp.strip().splitlines()[-1])
    except (ValueError, IndexError):
        res = {"summary": {}, "failures": [outp[-500:]]}
    s = res["summary"]
    print(f"   check: {s}")
    print(f"   the three tools took {time.time() - t:.1f} s")
    rep_dir = folder / "report"
    md = (rep_dir / "report.md").read_text()

    print("== C4 report.md")
    heads = [m.group(1) for m in re.finditer(r"^## (\w+)", md, re.M)]
    titles = {"cad": "CAD", "flow": "Flow", "thermal": "Thermal", "structural": "Structural", "modal": "Modal",
              "print": "Print", "report": "Report", "other": "Other"}
    order = [titles[st] for st in STAGES if titles[st] in heads]
    check([h for h in heads if h in titles.values()] == order, f"the stages in the order of the format ({heads})")
    for st in {e["stage"] for e in events}:
        check(f"## {titles[st]}" in md, f"a section for the {st} stage")
        for it in {e.get("iteration") for e in events if e["stage"] == st}:
            sec = md.split(f"## {titles[st]}\n", 1)[1].split("\n## ", 1)[0]
            check(f"### Iteration {it}" in sec, f"{st}: a subsection for iteration {it}")
    check("No events: this campaign recorded nothing in the flow stage." in md, "the absent flow stage is said to be absent")
    for e in events:
        check(f"`#{e['seq']}`" in md, f"event {e['seq']} appears")
        for im in e.get("images") or []:
            check(f"(../{im['path']})" in md, f"{im['path']} is shown")
        if e.get("decision"):
            check(f"<!--@q:e{e['seq']}:decision-->" in md, f"the decision of note {e['seq']} is quoted")
    prov = md.split("## Provenance", 1)[1]
    nfiles = sum(len(e.get("images") or []) + len(e.get("files") or []) for e in events)
    check(prov.count("| matches |") == nfiles and "differs" not in prov and "missing" not in prov,
          f"the provenance table lists all {nfiles} images and files, each matching on disk")

    print("== C5 check.py")
    n_numbers = sum(len(e.get("numbers") or {}) for e in events)
    check(code == 0 and s.get("failures") == 0 and s.get("untraced") == 0, f"check.py passes: {res['failures'][:5]}")
    check(s.get("traced", 0) >= n_numbers, f"at least the events' {n_numbers} numbers traced ({s.get('traced')})")

    def mutant(name, fn, expect):
        d = tmp / ("mut_" + name)
        if d.exists():
            shutil.rmtree(d)
        shutil.copytree(folder, d)
        fn(d / "report")
        code, outp = run("check.py", d)
        check(code == 1 and expect in outp, f"check.py catches {name} ({outp.strip()[-240:]})")

    def bump(rd):
        p = rd / "report.md"
        t = p.read_text()
        m = re.search(r"(\d+)\.(\d+)<!--@e\d+:numbers\.max_von_mises_mpa\.value-->", t)
        last = int(m.group(2)[-1])
        new = m.group(1) + "." + m.group(2)[:-1] + str((last + 1) % 10)
        p.write_text(t[:m.start()] + new + t[m.start() + len(m.group(1)) + 1 + len(m.group(2)):])
    mutant("a number changed in its last digit", bump, "does not match its source")

    def unkey(rd):
        p = rd / "report.md"
        t = p.read_text()
        p.write_text(re.sub(r"<!--@e\d+:numbers\.volume_mm3\.value-->", "", t, count=1))
    mutant("a number without its key", unkey, "untraced number")

    def requote(rd):
        p = rd / "report.md"
        t = p.read_text()
        p.write_text(t.replace("Shrink the section", "Grow the section", 1))
    mutant("an altered quote", requote, "quote is not its source")

    def move(rd):
        p = rd / "plots" / "tradeoffs.svg"
        t = p.read_text()
        m = re.search(r'cy="([0-9.]+)"', t)
        p.write_text(t[:m.start(1)] + "%.3f" % (float(m.group(1)) + 5) + t[m.end(1):])
    mutant("a moved point", move, "is not where")

    print("== C6 the plots")
    trade = {}
    for e in events:
        for name, n in (e.get("numbers") or {}).items():
            if e.get("iteration") is not None:
                trade.setdefault(name, {})[e["iteration"]] = n["value"]
    changing = sorted(n for n, by in trade.items() if len(by) >= 2 and len(set(by.values())) > 1)
    panels = svg_panels(rep_dir / "plots" / "tradeoffs.svg")
    check(sorted(p[0] for p in panels) == changing, f"one trade-off panel per changing number ({[p[0] for p in panels]} vs {changing})")
    conv = svg_panels(rep_dir / "plots" / "convergence.svg")
    vm = [p for p in conv if p[0].startswith("max_von_mises_mpa (structural, iteration 2)")]
    check(len(vm) == 1 and sorted(x for x, *_ in vm[0][2]) == [1.0, 2.0], f"the iteration-2 stress against both element sizes ({[p[0] for p in conv]})")
    hist = svg_panels(rep_dir / "plots" / "histories.svg")
    lay = [p for p in hist if "per-layer" in p[0]]
    nstored = got["build"].get("stored_times")
    check(len(lay) >= 1 and all(len(p[2]) == nstored for p in lay), f"a per-layer panel with {nstored} points ({[len(p[2]) for p in lay]})")
    worst = 0.0
    for title, a, pts in panels + conv + hist:
        for x, y, cx, cy in pts:
            ex = a["px0"] + (x - a["x0"]) / (a["x1"] - a["x0"]) * (a["px1"] - a["px0"])
            ey = a["py0"] + (y - a["y0"]) / (a["y1"] - a["y0"]) * (a["py1"] - a["py0"])
            worst = max(worst, abs(cx - ex), abs(cy - ey))
    check(worst <= 1e-3, f"every point where its value maps (worst {worst:.2e} px)")

    print("== C7 the dossier")
    dj = json.loads((rep_dir / "dossier.json").read_text())
    data = (rep_dir / "dossier.png").read_bytes()
    w, h, ch, px = pngcheck.decode_png(data)
    check(w <= 1200 and hashlib.sha256(data).hexdigest() == dj["png_sha256"], f"dossier.png {w} x {h}, SHA-256 as dossier.json says")
    worst = 0.0
    for tb in dj["thumbnails"]:
        sw, sh, sch, spx = pngcheck.decode_png((folder / tb["image"]).read_bytes())
        if sch == 4:
            spx = bytes(b for i in range(0, len(spx), 4) for b in spx[i:i + 3])
        ms = raster.mean_rgb(sw, sh, spx)
        x, y, tw_, th_ = tb["rect"]
        md_ = raster.mean_rgb(w, h, px if ch == 3 else bytes(b for i in range(0, len(px), 4) for b in px[i:i + 3]), x, y, tw_, th_)
        worst = max(worst, max(abs(p - q) for p, q in zip(ms, md_)))
    check(dj["thumbnails"] and worst <= 3.0, f"{len(dj['thumbnails'])} thumbnails keep their source's mean colour (worst {worst:.2f} levels)")
    check(s.get("dossier_numbers") == len(dj["numbers"]) and s.get("dossier") is True,
          f"every dossier number traced ({s.get('dossier_numbers')} of {len(dj['numbers'])})")
    srcs = {n["src"] for n in dj["numbers"]}
    for st in {e["stage"] for e in events if e.get("numbers")}:
        seqs = {f"e{e['seq']}:" for e in events if e["stage"] == st and e.get("numbers")}
        check(any(any(sr.startswith(q) for q in seqs) for sr in srcs), f"the dossier shows a number of the {st} stage")

    print("== C8 the verification-state registry")
    p = subprocess.run([sys.executable, str(ROOT / "tools" / "states_check.py")], capture_output=True, text=True)
    check(p.returncode == 0, f"states_check.py passes ({(p.stdout + p.stderr).strip()[-300:]})")
    p = subprocess.run([sys.executable, str(ROOT / "tools" / "states_check.py"), "--selftest"], capture_output=True, text=True)
    check(p.returncode == 0, f"states_check.py --selftest passes ({(p.stdout + p.stderr).strip()[-300:]})")

    print("== C10 relocatable campaigns, C11 numbers that name their source")
    reg = json.loads((ROOT / "docs" / "map" / "states.json").read_text())

    def variant(name, mutate):
        d = tmp / ("var_" + name)
        if d.exists():
            shutil.rmtree(d)
        shutil.copytree(folder, d, ignore=shutil.ignore_patterns("report"))
        evl = [json.loads(l) for l in (d / "events.jsonl").read_text().splitlines()]
        cjv = json.loads((d / "campaign.json").read_text())
        mutate(d, evl, cjv)
        (d / "events.jsonl").write_text("".join(json.dumps(e, separators=(",", ":")) + "\n" for e in evl))
        (d / "campaign.json").write_text(json.dumps(cjv, indent=1) + "\n")
        return d

    def rep_check(d, *flags):
        run("report.py", d, *flags)
        return run("check.py", d, *flags)

    # Q3 and Q5 (docs/campaign.md, "The report through MCP") need neither Q1 nor the checks below, so they start here,
    # each in its own server with its own workspace, and run beside C10 and C11 (each draws a dossier, about 6 s alone);
    # their checks are made in the Q section once both have ended. Q1 runs alone there, so that Q6 prints a call by itself.
    # Q3 and the copy of Q5 with a changed picture share one call: the copy's events.jsonl and campaign.json are the
    # campaign's own, byte for byte, so Q3 reads its record before and after campaign_report {} and Q5 that answer's
    # failures (one dossier fewer to draw; neither criterion changes).
    last = max(e["seq"] for e in events)

    def with_note(state, **src):
        def f(d_, evl, cjv):
            evl.append({"seq": last + 1, "time_utc": evl[-1]["time_utc"], "kind": "note", "tool": "campaign_note", "stage": "report",
                        "iteration": 2, "text": "A number the note takes from a call.",
                        "numbers": {"margin": dict({"value": 40.2, "unit": "1", "state": state}, **src)}})
        return f
    states_json = ROOT / "docs" / "map" / "states.json"

    def direct_check(d):
        p = subprocess.run([sys.executable, str(ROOT / "tools" / "campaign" / "check.py"), str(d), "--json", "--states", str(states_json)],
                           capture_output=True, text=True)
        lines = [ln for ln in p.stdout.splitlines() if ln.startswith("{")]
        return json.loads(lines[-1]) if lines else {}

    def server(campaigns, *extra, ws="q_ws", lab=ROOT):
        """a server on the campaigns folder; each server that runs beside another has its own workspace and lab results"""
        cl = mcptest.Client(["--embedded", "--workspace", str(tmp / ws), "--lab", str(lab), "--lab-results", str(tmp / (ws + "_lab")),
                             "--campaigns", str(campaigns), *extra])
        cl.instructions = (cl.initialize().get("result") or {}).get("instructions", "")
        return cl

    def report_call(cl, args):
        """campaign_report, with room for a dossier drawn beside others on a busy machine (C9 still bounds the test)"""
        rid = cl.next_id
        cl.next_id += 1
        cl.send({"jsonrpc": "2.0", "id": rid, "method": "tools/call", "params": {"name": "campaign_report", "arguments": args}})
        r = cl.recv(timeout=300)
        res = r.get("result") or {}
        return r, res.get("structuredContent") or {}, [base64.b64decode(it["data"]) for it in res.get("content", []) if it.get("type") == "image"]
    def bump_image(d_, evl, cjv):
        im = sorted((d_ / "images").glob("*.png"))[0]
        im.write_bytes(im.read_bytes() + b"\0")
    q3 = tmp / "q3"
    v_img = q3 / folder.name
    shutil.copytree(folder, v_img, ignore=shutil.ignore_patterns("report"))
    bump_image(v_img, None, None)
    v_claim = variant("q5_claim", with_note("validated"))

    def job_q3():
        qc = server(q3, ws="q3_ws")
        r = qc.call("campaign_start", {"resume": folder.name})
        out = {"ok_resume": (r["result"].get("structuredContent") or {}).get("ok") is True}
        evp, cjp = q3 / folder.name / "events.jsonl", q3 / folder.name / "campaign.json"
        before = (evp.read_bytes(), cjp.read_bytes())
        out["n_before"] = ((qc.call("campaign_status", {})["result"].get("structuredContent") or {}).get("value") or {}).get("events")
        _, out["sc"], _ = report_call(qc, {})
        out["same"] = before == (evp.read_bytes(), cjp.read_bytes())
        out["direct"] = direct_check(v_img)  # Q5, before the next call adds an event
        out["n_after"] = ((qc.call("campaign_status", {})["result"].get("structuredContent") or {}).get("value") or {}).get("events")
        qc.call("materials_list", {})
        qc.close()
        out["last_seq"] = json.loads(evp.read_text().splitlines()[-1])["seq"]
        return out

    def job_q5(d, ws):
        qc = server(tmp, ws=ws)
        _, sc, _ = report_call(qc, {"campaign": d.name})
        qc.close()
        return {"sc": sc, "direct": direct_check(d)}

    q_results, q_threads = {}, []

    def runner(key, fn, *a):
        t = time.time()
        try:
            q_results[key] = fn(*a)
        except Exception as ex:  # noqa: BLE001 - reported as a failed check in the Q section
            q_results[key] = {"exception": f"{type(ex).__name__}: {ex}"}
        q_results[key]["seconds"] = time.time() - t
    for key, fn, a in (("q3", job_q3, ()), ("q5_claim", job_q5, (v_claim, "q5c_ws"))):
        th = threading.Thread(target=runner, args=(key, fn, *a), daemon=True)
        th.start()
        q_threads.append(th)

    where = tmp / "elsewhere" / "ws"
    where.mkdir(parents=True)
    for fl in (folder / "files").iterdir():
        shutil.copy(fl, where / fl.name)

    def rooted(d, evl, cjv, named=True):
        for e in evl:
            for f in e.get("files") or []:
                f["path"] = Path(f["path"]).name
                f["root"] = "workspace"
        cjv["file_roots"] = {"workspace": str(tmp / "no-such-machine" / "ws")} if named else {}
        shutil.rmtree(d / "files")
    d = variant("rooted", rooted)
    code, outp = rep_check(d)
    check(code == 1 and "is missing" in outp, f"C10: files under a root this machine lacks are reported missing ({outp.strip()[-160:]})")
    code, outp = rep_check(d, "--root", f"workspace={where}")
    nf = sum(len(e.get("files") or []) for e in events)
    nh = nf + sum(len(e.get("images") or []) for e in events)
    check(code == 0 and nf >= 1 and re.search(rf"{nh} files hashed", outp),
          f"C10: --root workspace=DIR finds all {nf} files and {nh - nf} pictures ({outp.strip()[-200:]})")
    prov = (d / "report" / "report.md").read_text().split("## Provenance", 1)[1]
    check("workspace:link_it1.stl" in prov and "missing" not in prov and "differs" not in prov, "C10: the provenance table names root and path, all matching")
    d = variant("rooted_named", lambda d_, e_, c_: (rooted(d_, e_, c_), c_.update(file_roots={"workspace": str(where)}))[0])
    code, outp = rep_check(d)
    check(code == 0, f"C10: campaign.json naming the folder needs no flag ({outp.strip()[-160:]})")
    def absolute(d_, evl, cjv):
        for e in evl:
            for f in e.get("files") or []:
                f["path"] = str(folder / f["path"])
    d = variant("absolute", absolute)
    code, outp = rep_check(d)
    check(code == 0, f"C10: absolute paths, the form before the rule, still check ({outp.strip()[-160:]})")
    d = variant("unnamed_root", lambda d_, e_, c_: rooted(d_, e_, c_, named=False))
    _, _, pr = load_campaign(d)
    check(any("not named in campaign.json's file_roots" in q for q in pr), f"C10: a root campaign.json does not name is a format problem ({pr[:2]})")

    # C11: a number in a note that claims a state above demonstration
    def tool_with(state, want):
        out = []
        for t in dict.fromkeys(e.get("tool") for e in events if e.get("kind") == "call" and e.get("ok")):
            fams = [f for f in reg["families"] if t in ((f["states"].get("mcp") or {}).get("tools") or [])]
            if any((f["states"].get(state) or {}).get("value") is True for f in fams) == want:
                out.append(t)
        return out
    good_v, good_val, bad_val = tool_with("verified", True), tool_with("validated", True), tool_with("validated", False)
    check(bool(good_v) and bool(good_val) and bool(bad_val),
          f"C11: the campaign called tools that reach verified, that reach validated and that do not ({good_v[:2]} / {good_val[:2]} / {bad_val[:2]})")
    seq_of = lambda tools: next(e["seq"] for e in events if e.get("kind") == "call" and e.get("ok") and e["tool"] in tools)  # noqa: E731
    seq_failed = next(e["seq"] for e in events if e.get("kind") == "call" and not e.get("ok"))
    code, outp = rep_check(variant("n_plain", with_note("validated")))
    check(code == 1 and "claims validated" in outp, f"C11: a validated number in a note with no source is over-claimed ({outp.strip()[-160:]})")
    d = variant("n_seq_v", with_note("verified", source_seq=seq_of(good_v)))
    code, outp = rep_check(d)
    check(code == 0, f"C11: a verified number naming the call of a tool that reaches verified is accepted ({outp.strip()[-200:]})")
    mdt = (d / "report" / "report.md").read_text()
    made = next(e["tool"] for e in events if e["seq"] == seq_of(good_v))
    check(f"(made by `{made}` in event `#{seq_of(good_v)}`)" in mdt, "C11: the report says which tool made the number")
    code, outp = rep_check(variant("n_tool_val", with_note("validated", source_tool=good_val[0])))
    check(code == 0, f"C11: source_tool {good_val[0]} (reaches validated) is accepted for a validated number ({outp.strip()[-200:]})")
    code, outp = rep_check(variant("n_tool_bad", with_note("validated", source_tool=bad_val[0])))
    check(code == 1 and "claims validated" in outp and bad_val[0] in outp,
          f"C11: source_tool {bad_val[0]}, which does not reach validated, is not accepted ({outp.strip()[-200:]})")
    for name, src, what in (("failed", dict(source_seq=seq_failed), "failed"), ("nocall", dict(source_seq=last + 40), "names no earlier call"),
                            ("mismatch", dict(source_seq=seq_of(good_v), source_tool="no_such_tool"), "is not the tool of call")):
        _, _, pr = load_campaign(variant("n_" + name, with_note("verified", **src)))
        check(any(what in q for q in pr), f"C11: source_seq {what} is a format problem ({pr[:2]})")

    print("== Q1 to Q8 campaign_report through MCP (docs/campaign.md, \"The report through MCP\")")
    t_join = time.time()
    for th in q_threads:
        th.join()
    beside = ", ".join("%s %.1f s" % (k, q_results[k].get("seconds", 0)) for k in ("q3", "q5_claim") if k in q_results)
    print(f"   Q3 and Q5 ran beside C10 and C11 ({beside}), {time.time() - t_join:.1f} s more waited for here; "
          f"the test before Q1 took {time.time() - T0:.1f} s")
    qc = server(folder.parent)
    q1_names, q1_instructions = {tl["name"] for tl in mcptest.list_all(qc)}, qc.instructions
    t_q = time.time()
    r, sc, imgs = report_call(qc, {"campaign": folder.name})
    q_seconds = time.time() - t_q
    qc.close()
    v = sc.get("value") or {}
    rp, dp = folder / "report" / "report.md", folder / "report" / "dossier.png"
    check(sc.get("ok") is True and v.get("report_path") == str(rp) and v.get("dossier_path") == str(dp) and rp.exists() and dp.exists(),
          f"Q1: campaign_report answers ok with the report's and the dossier's paths ({sc.get('error')}, {v.get('report_path')})")
    direct = direct_check(folder)
    check(bool(direct) and (v.get("check") or {}).get("summary") == direct.get("summary"),
          f"Q1: its check summary equals check.py's own, key for key ({(v.get('check') or {}).get('summary')} / {direct.get('summary')})")
    check((v.get("check") or {}).get("failures") == direct.get("failures", [None])[:20] and v.get("passed") is (not direct.get("failures")),
          f"Q1: its failures are check.py's ({(v.get('check') or {}).get('failures')})")
    check(len(imgs) == 1 and [it.get("mimeType") for it in r["result"]["content"] if it.get("type") == "image"] == ["image/png"]
          and hashlib.sha256(imgs[0]).hexdigest() == sha(dp), f"Q2: one PNG block, the bytes of dossier.png ({len(imgs)} images)")
    print(f"   campaign_report took {q_seconds:.1f} s (report {v.get('seconds', {}).get('report')} s, dossier "
          f"{v.get('seconds', {}).get('dossier')} s, check {v.get('seconds', {}).get('check')} s), alone")

    # Q7, after Q1: the lab's report scripts in a folder of their own with a dossier.py that fails, on a copy that holds
    # the report, dossier.png and dossier.json of Q1's call (it draws no dossier)
    q7lab, q7 = tmp / "q7_lab", tmp / "q7"
    shutil.copytree(ROOT / "tools" / "campaign", q7lab / "tools" / "campaign", ignore=shutil.ignore_patterns("__pycache__"))
    (q7lab / "docs" / "map").mkdir(parents=True)
    shutil.copy(states_json, q7lab / "docs" / "map" / "states.json")
    (q7lab / "tools" / "campaign" / "dossier.py").write_text('raise RuntimeError("the dossier stand-in of Q7 fails on purpose")\n')
    shutil.copytree(folder, q7 / folder.name)
    q7d = q7 / folder.name

    def job_q7():
        qc = server(q7, ws="q7_ws", lab=q7lab)
        out = {"had": all((q7d / "report" / f).exists() for f in ("report.md", "dossier.png", "dossier.json"))}
        out["r"], out["sc"], out["imgs"] = report_call(qc, {"campaign": folder.name})
        out["direct"] = direct_check(q7d)
        (q7lab / "tools" / "campaign" / "report.py").write_text('import sys\nprint("the report stand-in of Q7 fails on purpose")\nsys.exit(1)\n')
        out["md_there"] = (q7d / "report" / "report.md").exists()
        _, out["sc_report"], _ = report_call(qc, {"campaign": folder.name})
        qc.close()
        return out

    t7 = time.time()
    runner("q7", job_q7)
    print(f"   Q7 took {time.time() - t7:.1f} s")
    results = q_results
    for key, res in results.items():
        check("exception" not in res, f"{key}: ran to its end ({res.get('exception')})")

    q = results.get("q3", {})
    check(q.get("ok_resume") and (q.get("sc") or {}).get("ok") is True and q.get("same") and q.get("n_before") == q.get("n_after")
          and q.get("last_seq") == (q.get("n_before") or 0) + 1,
          f"Q3: campaign_report on the open campaign is not recorded (events.jsonl and campaign.json unchanged: {q.get('same')}; "
          f"events {q.get('n_before')} -> {q.get('n_after')}; the next call's seq {q.get('last_seq')})")

    # Q4: refusals, and the design profile
    q4 = tmp / "q4"
    qc = server(q4)
    _, sc, _ = report_call(qc, {})
    e = sc.get("error") or {}
    check(sc.get("ok") is False and e.get("code") == "NOT_FOUND" and "campaign_status" in (e.get("hint") or ""),
          f"Q4: with no campaign open it is refused NOT_FOUND naming campaign_status ({e})")
    _, sc, _ = report_call(qc, {"campaign": "no-such-campaign"})
    check((sc.get("error") or {}).get("code") == "NOT_FOUND", f"Q4: an id of no campaign is refused NOT_FOUND ({sc.get('error')})")
    _, sc, _ = report_call(qc, {"campaign": "../link-demo"})
    check((sc.get("error") or {}).get("code") == "INVALID_ARGUMENT", f"Q4: a malformed id is refused INVALID_ARGUMENT ({sc.get('error')})")
    qc.close()
    check(not q4.exists() or not any(q4.iterdir()), f"Q4: the refusals make no folder ({sorted(x.name for x in q4.iterdir()) if q4.exists() else []})")
    qc = server(folder.parent, "--profile", "design")
    names, design_instructions = {tl["name"] for tl in mcptest.list_all(qc)}, qc.instructions
    r = qc.call("campaign_report", {"campaign": folder.name})
    qc.close()
    check("campaign_report" not in names and (r.get("error") or {}).get("code") == -32602 and "profile full" in (r.get("error") or {}).get("message", ""),
          f"Q4: under --profile design it is not listed and refused as served by the full profile ({r.get('error')})")

    # Q5: copies with a changed picture and with an over-claimed number
    for key, d, want in (("q3", v_img, "SHA-256 on disk differs"), ("q5_claim", v_claim, "claims validated")):
        q = results.get(key, {})
        sc, direct = q.get("sc") or {}, q.get("direct") or {}
        v = sc.get("value") or {}
        fails = (v.get("check") or {}).get("failures") or []
        check(sc.get("ok") is True and v.get("passed") is False and (v.get("check") or {}).get("summary", {}).get("failures", 0) >= 1
              and any(want in f for f in fails) and fails == direct.get("failures", [None])[:20],
              f"Q5: {d.parent.name}/{d.name}: answered ok with the failure \"{want}\", as check.py gives it ({fails[:2]})")

    # Q7: a script that fails is never answered as a made report
    q = results.get("q7", {})
    sc, direct = q.get("sc") or {}, q.get("direct") or {}
    v = sc.get("value") or {}
    note = v.get("dossier_note") or ""
    content = ((q.get("r") or {}).get("result") or {}).get("content") or []
    check(q.get("had") and sc.get("ok") is True and not q.get("imgs") and not [it for it in content if it.get("type") == "image"]
          and v.get("passed") is False and "exit status 1" in note and "the dossier stand-in of Q7 fails on purpose" in note,
          f"Q7: a dossier.py that fails gives ok, no picture, passed false and a note with its status and message "
          f"(earlier report there: {q.get('had')}; images {len(q.get('imgs') or [])}; passed {v.get('passed')}; note {note[:160]!r})")
    check(bool(direct) and (v.get("check") or {}).get("summary") == direct.get("summary"),
          f"Q7: its check summary equals check.py's own ({(v.get('check') or {}).get('summary')} / {direct.get('summary')})")
    sc = q.get("sc_report") or {}
    e = sc.get("error") or {}
    check(q.get("md_there") and sc.get("ok") is False and e.get("code") == "UNAVAILABLE" and "exit status 1" in (e.get("message") or "")
          and "the report stand-in of Q7 fails on purpose" in (e.get("message") or ""),
          f"Q7: a report.py that fails is refused UNAVAILABLE with its status and line, an earlier report.md in place "
          f"({q.get('md_there')}; {e.get('code')}: {(e.get('message') or '')[:200]!r})")

    # Q8: the instructions name campaign_report only where tools/list lists it
    q8 = tmp / "q8_bin"
    q8.mkdir()
    shutil.copy2(mcptest.MCP, q8 / "openphysics-mcp")
    alone = BinClient(q8 / "openphysics-mcp", ["--embedded", "--workspace", str(tmp / "q8_ws"), "--campaigns", str(tmp / "q8_campaigns")])
    alone_instructions = (alone.initialize().get("result") or {}).get("instructions", "")
    alone_names = {tl["name"] for tl in mcptest.list_all(alone)}
    alone.close()
    check("campaign_report" not in alone_names and "campaign_report" not in alone_instructions and "campaign_start" in alone_instructions
          and "campaign_start" in alone_names,
          f"Q8: the server alone, without --lab and without tools/campaign beside it, neither lists campaign_report nor names it "
          f"(listed {'campaign_report' in alone_names}, named {'campaign_report' in alone_instructions})")
    check("campaign_report" in q1_names and "campaign_report" in q1_instructions and "campaign_report" not in design_instructions,
          f"Q8: the server with --lab lists and names it, and under --profile design it is named nowhere "
          f"(Q1 listed {'campaign_report' in q1_names}, named {'campaign_report' in q1_instructions}; design named "
          f"{'campaign_report' in design_instructions})")

    took = time.time() - T0
    check(took < 120, f"the test takes under 120 s ({took:.1f} s)")
    print(f"\nCAMPAIGN REPORT: {PASS} passed, {FAIL} failed ({took:.1f} s); campaign in {folder}")
    if FAIL == 0:
        shutil.rmtree(tmp, ignore_errors=True)  # with --keep the campaign itself stays in DIR
    else:
        print(f"   scratch kept: {tmp}")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
