#!/usr/bin/env python3
"""campaigntest.py - the MCP server as a design workbench: the campaign record, lab_render and lab_probe, the design
profile, and openphysics-ctl call --images.

An MCP client over stdio (tools/mcptest.py's, written with the Python standard library) drives openphysics-mcp the way an
agent would. Every criterion below was written before the first run; a failure prints FAIL with what was expected.

  Campaign record (src/bin/mcp_campaign.h, the shared format of docs/campaign.md):
    C1  campaign_start answers an id and a folder; campaign.json holds exactly id, title, brief, created_utc,
        tool_version; campaign_start and campaign_status are not recorded, so the first call after it has seq 1.
    C2  every line of events.jsonl is one JSON object with exactly the contract's keys and types; seq runs 1, 2, 3...
        without a gap; time_utc is ISO 8601 UTC; stage is one of the eight.
    C3  each call is recorded with the stage its tool implies: geometry_* cad; view_render before any job cad;
        analysis_run transient_thermal thermal, without analysis structural; lpbf_build_run print; mech_modal_run
        modal; cad_* cad; nozzle_design cad (added 2026-10-29); lab_render and lab_probe on a gas result flow; a setup call after a note with a stage takes the
        note's stage; a call before any note other.
    C4  a failing call is recorded with ok false and its error code in text.
    C5  every PNG a result carries is written to images/<seq>_<tool>.png; its SHA-256 recorded in the event equals the
        SHA-256 of the file and of the bytes the client received; no base64 image data is left in events.jsonl.
    C6  every file an event lists exists and its SHA-256 matches the file; geometry_import's STL is listed.
    C7  campaign_note records kind note, its numbers (value, unit, state) and decision as given, sets the iteration that
        later calls inherit; a text over 2000 characters is cut in args and says how long it was; a number without a
        unit is refused.
    C8  campaign_start {resume: id} in a new server goes on with the next seq.
  Relocatable paths, numbers that name their source, pictures named by path (added 2026-10-29, written before the first run):
    C9  campaign.json carries file_roots naming the workspace and the lab results folder exactly as given; each file an
        event lists is recorded in the form its place implies: under the campaign folder relative with no root, under the
        results folder relative with root lab_results, under the workspace relative with root workspace, anywhere else
        absolute with no root (classified here by real paths, independently of the recorder); copying the workspace, the
        results and the campaign to other folders and naming those as the roots, every recorded file is found and its
        SHA-256 is the recorded one; campaign_start {resume} from the moved folders rewrites file_roots to them.
    C10 campaign_note takes numbers.NAME.source_tool and source_seq and records them as given; a source_seq of 0, or of a
        call not recorded yet, is refused, and so is an empty source_tool.
    C11 a result that names a picture by its path (key render or preview_png in its value: lpbf_compensate's history and
        compensated_stl, cad_part's files.preview_png), here from a stand-in control server that answers such a result, has
        every distinct PNG copied to images/<seq>_<tool>[_k].png with the SHA-256 of the source file and a caption naming
        the JSON path; a file that is not a PNG, a path that does not exist and a repeated path are not copied; a result
        that carries a picture of its own keeps only its own.
    C12 (added 2026-11-05 for TASKS.md T26, written before the first run of the fix) C9's classification holds when the
        names of the roots or of the files go through a symbolic link, so that it is tested on Linux as well as under
        macOS's /var -> /private/var: in a folder REAL and a symbolic link LINK -> REAL, (a) a server given its workspace,
        lab results folder and campaigns folder through LINK writes file_roots with the two roots exactly as given (the
        LINK strings), and its project_create and its geometry_import of an STL in the results folder and of an STL in the
        campaign folder, each given by its real path, list files of all three places: each file is recorded in the form
        its place implies, judged by real paths as in C9 (under the campaign folder relative with no root, under the
        results folder relative with root lab_results, under the workspace relative with root workspace), with at least
        one file of each of the three; (b) a server given the REAL folders, importing an STL of its results folder and an
        STL of its campaign folder each named through LINK, records both the same way, with at least one file of each of
        those two places; (c) after REAL's folders of (a) are copied elsewhere and named as the roots, every file (a)
        recorded relative, with a root or to the campaign folder, is found in the copies with its recorded SHA-256.
  Pictures a result names by path, attached to the answer (added 2026-11-07, package mcp-agent-tools; written before the
  first run in docs/mcp-clients.md, "Pictures a result names by path", where they are kept; I5 is in tools/mcplabtest.py):
    I1  a cad_part answer {files: {preview_png: P}} from a stand-in control server, P a PNG under the server's --allow-read
        folder: one image content block, image/png, with P's SHA-256; structuredContent.images [{name, mime_type}];
        structuredContent.value the canned value.
    I2  an answer naming five distinct PNGs under that folder (history[0..4].render) carries two image blocks, the bytes of
        history[0] and history[1] in that order.
    I3  none attached, the whole JSON-RPC answer byte for byte that of the same server with --no-inline-pictures, for a
        PNG outside the read roots, a file that is not a PNG, a missing path, a PNG over 1.5 MB and a relative path; an
        answer with a picture of its own keeps exactly that one.
    I4  with --no-inline-pictures, the answers of I1 to I3 are byte for byte those of the lane's base binary (build/base/
        openphysics-mcp, built from improve/mcp-compact-schemas before this change; skipped with a note when it is not
        there); C9 to C11 above pass unchanged.
  Lab pictures and probes (src/bin/mcp_labview.h) on a result written here by an independent writer of the .lab format
  (two frames; a coarse 20 x 10 block and a finer 8 x 8 block at level 1; p = 10 + 2x - 5y + 2t, plus 100 in the fine
  block):
    L1  lab_render answers a PNG of exactly the width and height asked for, the field's unit from the header, and a
        colour range equal to labfilm's rule (the 0.5 and 99.5 percentile of the frame's values); a given range is kept.
    L2  lab_probe at interior points equals the closed form within 2e-5 (the values are stored as float32), inside the
        fine block the fine block's value, outside the mesh null, mirror reads -y as y.
    L3  lab_probe's points, line and stats equal build/labprobe's own output within its printed 9 digits.
  Profile and onboarding:
    L1b lab_render with no view on an axisymmetric gas result (header geometry "axisymmetric", a nozzle flow's) draws the
        flat view: the answer's view is "flat" and its PNG is byte for byte the PNG of view "flat"; on a planar result
        the default stays "auto"; an explicit "auto" on the axisymmetric result is still honoured (answer "auto"). Written
        2026-10-29 before the first run.
    P1  --profile design lists only campaign_*, cad_*, lab_*, the core project/geometry/mesh/boundary/material/analysis/
        results/job operations and lpbf_* (and since 2026-10-29, by decision, the design chain nozzle_design, nozzle_flow,
        nozzle_wall_loads and design_sweep); a tool outside it is refused as unknown; its tools/list is smaller than the
        default's. The sizes (characters of tools/list) of default, --lean and design are printed.
        Amended 2026-11-04 (package mcp-profile-and-background-runs), written before the first run of the change: the
        membership is no longer a prefix rule in the server copied here as a regex and in docs/mcp-clients.md as prose. It
        is one explicit table of names, src/bin/mcp_profile.h, which `openphysics-mcp --print-profile design` prints. The
        membership itself is not changed: which tools belong is the owner's decision, and P1_BASELINE below is the list
        decided so far, to be amended here, with a date, together with the table.
        Baseline, measured on the Mac on 2026-11-04 before any change (app/integrated 7b7b111 built in the package's
        worktree; characters of tools/list with --lab): default 104 tools, 409 372; --lean 31, 51 120; design 60, 233 372;
        without --lab 79, 364 698. The 60 design names are P1_BASELINE.
        Amended 2026-11-07 (package mcp-compact-schemas, docs/mcp-clients.md "Compact schemas", K8), written before the
        first run of the change: P1 also prints, for default, lean and design, the characters a model is shown (each
        tool's name, description and inputSchema as compact JSON, as tools/mcpsizes.py counts them), and fails when the
        design profile's exceed DESIGN_MODEL_BUDGET, 190 000 (af54646 on the Mac on 2026-11-07: 218 080; expected about
        178 700 after the change). Raising the budget is an amendment here, with its date and reason.
    P1a the names `--print-profile design` prints equal P1_BASELINE exactly, and the design tools/list (with --lab) lists
        exactly those names; no regex copy of the membership is left here.
    P1c tools/call of mech_dynamics_run under --profile design is refused with JSON-RPC code -32602 and a message that
        contains "profile full".
    P1d tools/call of nozle_flow, under --profile design and under the default, is refused with -32602 and a message that
        contains "did you mean nozzle_flow"; a name near no tool (zz_no_such_tool) keeps the message "Unknown tool:
        zz_no_such_tool" and no suggestion.
    P1f (added 2026-11-07 in the resumed run of package mcp-compact-schemas, written before its first run) under the
        default and under --profile design, every tool with a key served "as in SIBLING" lists SIBLING beside it, so that
        a profile never points a model at a tool it does not list (the profile's membership is the owner's; this only
        reports when it and the compact schemas disagree).
    P1e under --profile design run_status is not listed (it is not in P1_BASELINE; adding it is the owner's decision), no
        schema there offers wait_seconds but lab_run's, lab_run_status's and lab_change's (as before), and nozzle_flow
        called there with wait_seconds is refused with INVALID_ARGUMENT and a message naming run_status, before it runs.
        Amended 2026-11-04 before P1e's first run: the engine operation job_status offers wait_seconds too (its own wait
        for a job) and was left out of that list by mistake. The criterion is that none of the long tools
        (BACKGROUND_TOOLS) offers wait_seconds there, and that job_status, lab_run, lab_run_status and lab_change still do.
    P2  the instructions name campaign_start, and with --lab cad_part, lab_render and the design pipeline.
  Background runs of the long local tools (added 2026-11-04, written before the first run). A stub lab folder (--lab
  TMP/stublab) whose tools/nozzle_flow.py and tools/engines/engine.py each sleep 8 s and print one fixed record line
  (compact JSON, {"ok": true, ...}, one record per tool); the default profile; a campaign open from the start.
    B0  the default profile lists run_status, and the schemas of nozzle_flow, design_sweep, flow_foam, struct_aster,
        lab_moose, print_slice, cad_freecad, nozzle_design, cad_part, cad_lattice and cad_check offer wait_seconds.
    B1  nozzle_flow with wait_seconds 1 answers within 3 s (wall clock from the request sent to the answer read) with ok
        true and a value holding running true, tool nozzle_flow, its name and folder <lab results>/nozzle_flow/<name>.
    B2  after that answer, a ping and a tools/list are each answered within 1 s.
    B3  run_status {tool, name, wait_seconds 15} answers the finished record: the last line of the run's record.log is
        byte for byte the line the stub printed; the answer's value equals that line read as JSON with ok taken out and
        folder added (what the call answers without wait_seconds, B7); and a second start of the same request and name
        with wait_seconds 30, which ends within its wait, answers the same structured content.
    B4  struct_aster started with wait_seconds 0 is still running when its server is killed (SIGKILL); a new server on the
        same lab results folder finds it: run_status with wait_seconds 15 answers its finished record (the stub's line, ok
        out, folder in).
    B5  while the nozzle_flow run of B1 is running, a second start under the same name is refused with code BUSY, and that
        run's record (B3) is unaffected.
    B6  the campaign, resumed in the new server, records each start and its follow-up as two call events: nozzle_flow and
        its run_status both with stage flow, struct_aster and its run_status both with stage structural; the run_status
        event's result carries the finished record. tools/campaign/common.py holds a number that names the run_status
        event by source_seq against the starting tool, and accepts source_tool naming the starting tool with that seq.
    B7  without wait_seconds nozzle_flow answers only when the stub ends (at least 8 s after the request), with the value
        of B3, and leaves no run.json, record.log or answer.json in its folder (the blocking path is unchanged).
    B8  run_status of a name never started is refused with NOT_FOUND; asked for flow_foam of the folder that struct_aster's
        run holds, it is refused with NOT_FOUND naming struct_aster.
    B9  (added 2026-11-04 before the first run of B0 to B8) the other long tools on stubs: build/propulsion,
        build/openphysics-cad and tools/design/sweep.py in the stub lab each print a fixed record after 2 s. nozzle_design,
        cad_part, cad_lattice, cad_check and design_sweep started with wait_seconds 0 answer running true, and run_status
        then answers the same structured content as the same call without wait_seconds; nozzle_design's design.json is
        written by the background run too. flow_foam, lab_moose, print_slice and cad_freecad (the engine stub, 8 s)
        started with wait_seconds 0 answer running true, and run_status answers the stub's line with ok out and folder in.
        Amended 2026-11-05 (the package's review, before the first run of its fixes): cad_lattice and cad_check of the
        part bgp start only after bgp's own run has ended (run_status has answered it), because B10 refuses them while it
        computes. What is asked of their answers is unchanged.
    B10 (added 2026-11-05 before the first run of the fix) a call that reads a background run's output while that run
        still computes is refused. cad_part slowp (a model whose feature id is "slow", for which the stub openphysics-cad
        sleeps 8 s instead of 2) is started with wait_seconds 0. While it runs, cad_lattice and cad_check with part slowp,
        each with and without wait_seconds, are refused with code BUSY and a message naming cad_part and slowp, and their
        own folders are not made; print_slice {part: <slowp's folder>/part.stl} and the engine operation geometry_import
        {path: <slowp's folder>/part.stl} are refused BUSY the same way. A design_sweep's folder is left out of that rule,
        since the sweep's own nested calls work in it while it runs: geometry_import of a path inside the folder of the
        sweep slows (the stub sweep sleeps 8 s when the request's name holds "slow"), running in the background, is not
        refused BUSY. After slowp's run has ended, cad_lattice {part: slowp} with wait_seconds 0 answers running true, and
        run_status then answers its record.
    B11 (added 2026-11-05 before its first run: the drivers' background helpers, checked until then by a scratch script
        outside the repository) on the stub lab, tools/nozzleflowtest.py call_long with wait_seconds 1 and
        tools/pipeline/coldgas_nozzle.py Server.call with wait_seconds 1, both on a server of the default profile, answer
        the nozzle_flow record of B3 (the stub's line, ok out, folder in; Server.call answers that value). Server.call on
        a server of --profile design writes "does not serve run_status" into its log and answers the same value by
        waiting. With a timeout of 3 s, shorter than the stub's 8 s, Server.call raises TimeoutError naming the run's
        folder, and call_long answers ok false with code TIMEOUT: neither ever answers a value with running true. The
        command coldgas_nozzle.py gives a compute node for a stage passes --wait-seconds S on when it is set, and adds
        nothing when it is not.
    B12 (added 2026-11-05 before its first run) a background run's time limit is counted on the wall clock: `openphysics-mcp
        --run-supervise struct_aster DIR 2 -- /bin/sh -c CMD`, where CMD records its own pid and that of a child `sleep
        30`, run at the test's own priority (background priority through heavy.sh), ends within 3 s with end.json saying
        timed_out true; neither the shell nor its child is left alive; and answer.json is TIMEOUT with a message that names
        2 s and does not name resolution_mm (that advice is cad_lattice's and cad_check's only). Corrected 2026-11-05
        before the first run: cad_check takes no resolution_mm, so the advice is cad_lattice's alone; what is checked
        (struct_aster's message) is unchanged.
    B13 (added 2026-11-05 before its first run) a file left in a finished run's background folder (answer.json.tmp99999,
        what a supervisor killed while writing its answer leaves) does not block the next start under that name: the second
        start of B3 answers as B3 asks, and the leftover is gone afterwards.
    The whole temporary folder (stub lab, results, campaigns) is deleted when the test passes, and no stub process is left.
  openphysics-ctl:
    T1  call view_render --images DIR (through a server) writes the PNG into DIR and lists it with its path and SHA-256
        in place of the base64 data.

Run from the repository root after building openphysics-mcp, openphysics-server, openphysics-ctl and build/labprobe:
    python3 tools/campaigntest.py
"""
import base64
import hashlib
import json
import math
import os
import re
import shutil
import signal
import socket
import struct
import subprocess
import sys
import tempfile
import threading
import time
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent / "campaign"))
import common as campaign_common  # noqa: E402
import mcptest  # noqa: E402
from mcptest import Client, box_stl, structured, ROOT, MCP, SERVER, CTL  # noqa: E402

LABPROBE = ROOT / "build" / "labprobe"
PASS = 0
FAIL = 0


def check(cond, what):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print(f"  FAIL: {what}", flush=True)


# the design profile's membership as decided (P1, amended 2026-11-04): a change of src/bin/mcp_profile.h amends P1 and this
# list together, with a date
P1_BASELINE = {
    "analysis_run", "boundary_apply", "boundary_list", "boundary_remove", "cad_cell", "cad_check", "cad_freecad",
    "cad_lattice", "cad_part", "campaign_note", "campaign_start", "campaign_status", "capabilities_get",
    "design_sweep", "geometry_diagnostics", "geometry_import", "geometry_pick", "geometry_place", "geometry_repair",
    "job_cancel", "job_list", "job_status", "lab_change", "lab_moose", "lab_probe", "lab_render", "lab_run",
    "lab_run_status", "lab_scenario_get", "lab_scenarios", "lpbf_build_run", "lpbf_calibrate", "lpbf_compensate",
    "lpbf_supports_generate", "material_assign", "material_define", "material_list", "materials_list",
    "mesh_generate", "mesh_inspect", "nozzle_design", "nozzle_flow", "nozzle_wall_loads", "project_create",
    "project_inspect", "project_open", "project_save", "results_export", "results_interface", "results_probe",
    "results_quantities", "results_query", "results_render", "selection_create", "selection_delete",
    "selection_list", "selection_preview", "setup_validate", "surfaces_list", "view_render"}
# the most characters a model may be shown by the design profile (each tool's name, description and inputSchema as compact
# JSON), set 2026-11-07 before the change that compacts shared schemas (docs/mcp-clients.md, K8); raise it only with a
# dated amendment of P1 above
DESIGN_MODEL_BUDGET = 190000
# the long local tools that run in the background with wait_seconds (B0)
BACKGROUND_TOOLS = {"nozzle_flow", "design_sweep", "flow_foam", "struct_aster", "lab_moose", "print_slice", "cad_freecad",
                    "nozzle_design", "cad_part", "cad_lattice", "cad_check"}

STAGES = {"cad", "flow", "thermal", "structural", "modal", "print", "report", "other"}
EVENT_KEYS = {"seq", "time_utc", "kind", "tool", "stage", "iteration", "args", "ok", "duration_s", "result", "images",
              "files", "text", "numbers", "decision"}

# ---- an independent writer of the lab result format (src/lab/labio.h) ----
COARSE = dict(n=(20, 10, 1), level=0, origin=(0.0, 0.0, 0.0), dx=(0.1, 0.1, 0.1))
FINE = dict(n=(8, 8, 1), level=1, origin=(0.6, 0.2, 0.0), dx=(0.05, 0.05, 0.05))


def f32(v):
    return struct.unpack("<f", struct.pack("<f", v))[0]


def p_exact(x, y, t, fine):
    return 10.0 + 2.0 * x - 5.0 * y + 2.0 * t + (100.0 if fine else 0.0)


def block_values(b, t, fine):
    nx, ny, _ = b["n"]
    out = []
    for j in range(ny):
        for i in range(nx):
            x = b["origin"][0] + (i + 0.5) * b["dx"][0]
            y = b["origin"][1] + (j + 0.5) * b["dx"][1]
            out.append(p_exact(x, y, t, fine))
    return out


def name48(s):
    return s.encode().ljust(48, b"\0")


def write_lab(path, times, geometry=None):
    head = {"domain": "gas", "title": "campaigntest probe field", "fields": {"p": "Pa", "g": "1"},
            "scenario": {"domain": "gas", "title": "campaigntest probe field"}}
    if geometry:
        head["geometry"] = geometry
    header = json.dumps(head).encode()
    frames = []
    with open(path, "wb") as f:
        f.write(b"OPLAB01\n" + struct.pack("<I", len(header)) + header)
        for t in times:
            fr = struct.pack("<d", t) + b"PART" + struct.pack("<i", 1) + name48("flow") + struct.pack("<i", 2)
            for b in (COARSE, FINE):
                fr += struct.pack("<3i", *b["n"]) + struct.pack("<ii", b["level"], 0)
                fr += struct.pack("<3d", *b["origin"]) + struct.pack("<3d", *b["dx"])
            values = block_values(COARSE, t, False) + block_values(FINE, t, True)
            fr += struct.pack("<i", 2)
            fr += b"FELD" + name48("p") + struct.pack("<i", 0) + struct.pack("<Q", len(values)) + struct.pack(f"<{len(values)}f", *values)
            ones = [1.0] * len(values)
            fr += b"FELD" + name48("g") + struct.pack("<i", 0) + struct.pack("<Q", len(ones)) + struct.pack(f"<{len(ones)}f", *ones)
            f.write(b"FRAM" + struct.pack("<Q", len(fr)) + fr)
            frames.append([f32(v) for v in values])
    return frames


def expected_probe(x, y, t):
    """the closed form where bilinear interpolation of the linear field is exact (away from a block's clamped rim), else None"""
    def inside(b, margin):
        lo = [b["origin"][k] + margin * b["dx"][k] for k in range(2)]
        hi = [b["origin"][k] + (b["n"][k] - margin) * b["dx"][k] for k in range(2)]
        return lo[0] <= x <= hi[0] and lo[1] <= y <= hi[1]
    if inside(FINE, 0.0):
        return p_exact(x, y, t, True) if inside(FINE, 0.5) else None
    if not inside(COARSE, 0.0):
        return "outside"
    return p_exact(x, y, t, False) if inside(COARSE, 0.5) else None


def png_size(data):
    if data[:8] != b"\x89PNG\r\n\x1a\n" or data[12:16] != b"IHDR":
        return None
    return struct.unpack(">II", data[16:24])


def sha(data):
    return hashlib.sha256(data).hexdigest()


def model_chars(tools):
    """the characters a model is shown: name, description and inputSchema of each tool, as tools/mcpsizes.py counts them"""
    return sum(len(json.dumps({"name": t["name"], "description": t.get("description", ""), "inputSchema": t.get("inputSchema", {})},
                              separators=(",", ":"), ensure_ascii=False)) for t in tools)


def list_tools(c):
    tools, chars, cursor = [], 0, None
    while True:
        r = c.request("tools/list", {"cursor": cursor} if cursor else None)
        chars += len(c.all_lines[-1])
        tools += r["result"]["tools"]
        cursor = r["result"].get("nextCursor")
        if not cursor:
            return tools, chars


def labprobe(args):
    out = subprocess.run([str(LABPROBE)] + args, capture_output=True, text=True, timeout=60)
    rows = [ln.split() for ln in out.stdout.splitlines() if ln and not ln.startswith("#")]
    return out.returncode, rows


def same9(v, text):
    """v printed as labprobe prints it (%.9g, nan for none) is the text labprobe printed"""
    return ("nan" if v is None else format(v, ".9g")) == text


def close_to(a, b, rel):
    if a is None or b is None:
        return a is None and b is None
    return abs(a - b) <= rel * max(1.0, abs(b))


# ---- background runs on a stub lab (B0 to B9) ----
# the fixed record line each stub prints (compact JSON, as the stub prints it)
STUB_LINES = {
    "nozzle_flow": '{"ok":true,"stub":"nozzle_flow","thrust_N":3.516,"mdot_kg_s":0.00123,"series":[1,2.5,-3e-07],"note":"fixed record"}',
    "struct_aster": '{"ok":true,"stub":"struct_aster","reactions_N":[-120.5,0,120.5],"frequencies_hz":[]}',
    "flow_foam": '{"ok":true,"stub":"flow_foam","cd":1.25e-1}',
    "lab_moose": '{"ok":true,"stub":"lab_moose","probes":{"T_K":[300,301.5]}}',
    "print_slice": '{"ok":true,"stub":"print_slice","layers":42,"time_s":1234.5}',
    "cad_freecad": '{"ok":true,"stub":"cad_freecad","volume_mm3":1000}',
    "propulsion": '{"ok":true,"stub":"propulsion","throat_diameter_m":0.002,"contour_mm":[[0,4],[3,1],[9,2]]}',
    "openphysics-cad": '{"ok":true,"stub":"openphysics-cad","part":{"volume_mm3":785.398},"faces":["inner_wall"]}',
    "sweep": '{"ok":true,"value":{"stub":"sweep","table":{"columns":["r_mm"],"rows":[[1],[2]]},"best":null}}',
}
STUB_PY = """import json, sys, time
LINES = %s
tool = sys.argv[1] if sys.argv[0].endswith("engine.py") else ("sweep" if sys.argv[0].endswith("sweep.py") else "nozzle_flow")
print("stub %%s: sleeping" %% tool, file=sys.stderr, flush=True)
slow = tool == "sweep" and "slow" in json.load(open(sys.argv[1])).get("name", "")   # B10's sweep
time.sleep(8 if slow else 2 if tool == "sweep" else 8)
print(LINES[tool], flush=True)
"""
STUB_SH = """#!/bin/sh
echo "stub $0: sleeping" >&2
grep -q '"slow"' "$2" 2>/dev/null && sleep 6
sleep 2
cat <<'LINE'
%s
LINE
"""


def without_ok(line, folder, **extra):
    v = {k: x for k, x in json.loads(line).items() if k != "ok"}
    v["folder"] = str(folder)
    v.update(extra)
    return v


def helper_checks(tmp, stub, res, camps, req):
    """B11: the drivers' long-call helpers (tools/nozzleflowtest.py call_long, tools/pipeline/coldgas_nozzle.py Server.call
    and Node.command) on the stub lab, each helper on a server of its own, all at once"""
    print("== B11 the drivers' background helpers on the stub lab")
    import importlib.util
    import nozzleflowtest
    spec = importlib.util.spec_from_file_location("coldgas_nozzle_b11", ROOT / "tools" / "pipeline" / "coldgas_nozzle.py")
    cg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cg)
    hrun = tmp / "helpers"
    hrun.mkdir(exist_ok=True)
    base = ["--embedded", "--workspace", str(tmp / "stubws"), "--lab", str(stub), "--lab-results", str(res), "--campaigns", str(camps)]
    out, logs = {}, {}

    def long_bg(key, timeout):
        c = Client(base)
        try:
            c.initialize()
            out[key] = nozzleflowtest.call_long(c, "nozzle_flow", dict(req, name=key), timeout=timeout, wait_seconds=1)
        except Exception as e:  # noqa: BLE001 (recorded and judged below)
            out[key] = e
        finally:
            c.close()

    def server_call(key, profile, timeout):
        s, logs[key] = None, []
        try:
            s = cg.Server(hrun, logs[key].append, cmd=[str(MCP)] + base + profile)
            out[key] = s.call("nozzle_flow", dict(req, name=key), timeout=timeout, wait_seconds=1)
        except Exception as e:  # noqa: BLE001
            out[key] = e
        finally:
            if s:
                s.close()
    jobs = [(long_bg, ("h1", 60)), (server_call, ("h2", [], 60)), (server_call, ("h3", ["--profile", "design"], 60)),
            (server_call, ("h4", [], 3)), (long_bg, ("h5", 3))]
    threads = [threading.Thread(target=f, args=a) for f, a in jobs]
    for t in threads:
        t.start()
    for t in threads:
        t.join(timeout=120)
    def want(n):
        return without_ok(STUB_LINES["nozzle_flow"], res / "nozzle_flow" / n)
    h1 = out.get("h1")
    check(isinstance(h1, dict) and h1.get("ok") is True and h1.get("value") == want("h1"),
          f"B11: nozzleflowtest call_long with wait_seconds 1 answers the record ({str(h1)[:300]})")
    check(out.get("h2") == want("h2"), f"B11: coldgas_nozzle Server.call with wait_seconds 1 answers the record ({str(out.get('h2'))[:300]})")
    check(out.get("h3") == want("h3") and any("does not serve run_status" in ln for ln in logs.get("h3", [])),
          f"B11: under --profile design Server.call says so in its log and answers the record by waiting ({logs.get('h3')}, {str(out.get('h3'))[:200]})")
    h4 = out.get("h4")
    check(isinstance(h4, TimeoutError) and str(res / "nozzle_flow" / "h4") in str(h4),
          f"B11: Server.call with a timeout of 3 s raises TimeoutError naming the folder ({type(h4).__name__}: {str(h4)[:300]})")
    h5 = out.get("h5")
    check(isinstance(h5, dict) and h5.get("ok") is False and (h5.get("error") or {}).get("code") == "TIMEOUT",
          f"B11: call_long with a timeout of 3 s answers TIMEOUT, not running true ({str(h5)[:300]})")
    node = object.__new__(cg.Node)
    node.lane, node.name, node.run = "lane", "node", "/tmp/run"
    with_s, without_s = node.command("brief.json", "flow", 30), node.command("brief.json", "flow")
    check(with_s[-2:] == ["--wait-seconds", "30"] and without_s[-1] == "--single" and with_s[:-2] == without_s,
          f"B11: the node's command passes --wait-seconds on only when it is set ({with_s[-4:]}, {without_s[-3:]})")
    c = Client(base)  # the two runs whose helpers gave up go on to their end, unaffected
    c.initialize()
    for key in ("h4", "h5"):
        sc = structured(c.call("run_status", {"tool": "nozzle_flow", "name": key, "wait_seconds": 15}))
        check(sc.get("ok") is True and sc.get("value") == want(key), f"B11: the run {key} still ends with its record ({json.dumps(sc)[:200]})")
    c.close()


def supervise_check(tmp):
    """B12: a background run's supervisor ends it on the wall clock, its whole process group, with the tool's own wording"""
    print("== B12 a background run's limit, on the wall clock")
    d = tmp / "b12"
    (d / "background").mkdir(parents=True, exist_ok=True)
    pids = d / "pids"
    t0 = time.time()
    subprocess.run([str(MCP), "--run-supervise", "struct_aster", str(d), "2", "--", "/bin/sh", "-c",
                    f"echo $$ > '{pids}'; sleep 30 & echo $! >> '{pids}'; wait"], timeout=60, capture_output=True)
    dt = time.time() - t0
    bg = d / "background"
    end = json.loads((bg / "end.json").read_text()) if (bg / "end.json").exists() else {}
    ans = json.loads((bg / "answer.json").read_text()) if (bg / "answer.json").exists() else {}
    alive = pids.read_text().split() if pids.exists() else ["no pids written"]
    for _ in range(40):  # an orphaned child is reaped by launchd a moment later
        still = []
        for p in alive:
            try:
                os.kill(int(p), 0)
                still.append(p)
            except (ProcessLookupError, ValueError):
                pass
            except PermissionError:
                still.append(p)
        alive = still
        if not alive:
            break
        time.sleep(0.05)
    msg = (ans.get("error") or {}).get("message", "")
    check(dt < 3 and end.get("timed_out") is True and end.get("seconds", 99) < 3,
          f"B12: a 2 s limit ends the run in {dt:.2f} s (end.json {end})")
    check(not alive, f"B12: neither the shell nor its child is left ({alive})")
    check(ans.get("ok") is False and (ans.get("error") or {}).get("code") == "TIMEOUT" and "2 s" in msg and "resolution_mm" not in msg,
          f"B12: the answer is TIMEOUT in struct_aster's own words ({ans.get('error')})")
    print(f"  B12 a 2 s limit ended the run in {dt:.2f} s (end.json {end.get('seconds')} s): {msg}")


def place_form(f, folder, roots):
    """C9's rule judged by real paths: (the place a recorded file lies in, whether it is recorded in that place's form);
    the place is "folder", "lab_results", "workspace" or None (anywhere else)"""
    real = os.path.realpath
    if "root" in f:
        absf = real(Path(roots.get(f["root"], "/nonexistent")) / f["path"])
    else:
        absf = real(f["path"]) if f["path"].startswith("/") else real(Path(folder) / f["path"])
    if absf.startswith(real(folder) + os.sep):
        return "folder", "root" not in f and not f["path"].startswith("/")
    under = [n for n in ("lab_results", "workspace") if absf.startswith(real(roots[n]) + os.sep)]
    if under:
        place = max(under, key=lambda n: len(real(roots[n])))  # the deeper root, as the recorder chooses
        return place, f.get("root") == place and not f["path"].startswith("/")
    return None, "root" not in f and f["path"].startswith("/")


def linked_roots_checks(tmp):
    """C12 (TASKS.md T26): the roots or the files named through a symbolic link"""
    print("== C12 roots and files named through a symbolic link")
    rr = os.path.realpath
    real_dir, link = Path(rr(tmp)) / "c12real", tmp / "c12link"  # REAL by its real path (on macOS tmp itself is under /var)
    for d in ("ws", "labres", "campaigns"):
        (real_dir / d).mkdir(parents=True)
    os.symlink(real_dir, link)

    def run(base, name, stl_paths):
        """a server whose roots are named under base; a campaign, project_create and one geometry_import per STL (made by
        stl_paths(folder) in the real folders and named as it answers); the events, the folder and campaign.json"""
        sargs = ["--embedded", "--workspace", str(base / "ws"), "--allow-read", str(tmp), "--lab", str(ROOT), "--lab-results",
                 str(base / "labres"), "--campaigns", str(base / "campaigns")]
        c = Client(sargs)
        c.initialize()
        v = structured(c.call("campaign_start", {"title": f"C12 {name}"})).get("value", {})
        folder = Path(v.get("folder", "/nonexistent"))
        c.call("project_create", {"name": f"c12{name}"})
        for i, given in enumerate(stl_paths(folder)):
            r = c.call("geometry_import", {"path": given, "units": "mm", "name": f"part{i}"})
            check(structured(r).get("ok") is True, f"C12 ({name}): geometry_import {given} ({structured(r).get('error')})")
        c.close()
        cj = json.loads((folder / "campaign.json").read_text()) if (folder / "campaign.json").exists() else {}
        evs = [json.loads(ln) for ln in (folder / "events.jsonl").read_text().splitlines()] if (folder / "events.jsonl").exists() else []
        return evs, folder, cj

    def judge(name, evs, folder, roots, places):
        seen = set()
        for ev in evs:
            for f in ev.get("files", []):
                place, ok = place_form(f, folder, roots)
                seen.add(place)
                check(ok, f"C12 ({name}): event {ev['seq']} ({ev['tool']}) file {f['path']} (root {f.get('root')}) is recorded in the "
                          f"form its place ({place}) implies")
        check(places <= seen, f"C12 ({name}): files of every place {sorted(places)} are listed ({sorted(p for p in seen if p)})")

    # (a) the roots through LINK, the STL files by their real paths
    def stls_a(folder):
        lab_stl, camp_stl = real_dir / "labres" / "c12_lab.stl", Path(rr(folder)) / "c12_camp.stl"
        box_stl(lab_stl, 10.0, 8.0, 6.0)
        box_stl(camp_stl, 12.0, 6.0, 4.0)
        return [str(lab_stl), str(camp_stl)]
    evs, folder, cj = run(link, "a", stls_a)
    fr = cj.get("file_roots") or {}
    check(fr == {"workspace": str(link / "ws"), "lab_results": str(link / "labres")},
          f"C12 (a): file_roots name the roots exactly as given through the link ({fr})")
    judge("a", evs, folder, {"workspace": link / "ws", "lab_results": link / "labres"}, {"folder", "lab_results", "workspace"})

    # (c) the folders of (a) copied elsewhere and named as the roots
    moved = tmp / "c12moved"
    shutil.copytree(real_dir, moved)
    mfolder = moved / "campaigns" / folder.name
    over = {"workspace": str(moved / "ws"), "lab_results": str(moved / "labres")}
    nrel = 0
    for ev in evs:
        for f in ev.get("files", []):
            if f["path"].startswith("/"):
                continue
            nrel += 1
            fp = campaign_common.resolve_file(mfolder, cj, f, over)
            check(fp is not None and fp.is_file() and str(fp).startswith(str(moved) + os.sep) and sha(fp.read_bytes()) == f["sha256"],
                  f"C12 (c): after the copy, event {ev['seq']} file {f.get('root', 'folder')}:{f['path']} is found with its SHA-256 ({fp})")
    check(nrel >= 3, f"C12 (c): at least three files of (a) are recorded relative ({nrel})")

    # (b) the REAL roots, the STL files named through LINK
    def stls_b(folder):
        lab_stl, camp_stl = real_dir / "labres" / "c12_lab_b.stl", Path(rr(folder)) / "c12_camp_b.stl"
        box_stl(lab_stl, 9.0, 7.0, 5.0)
        box_stl(camp_stl, 11.0, 5.0, 3.0)
        return [str(link / "labres" / lab_stl.name), str(link / Path(rr(folder)).relative_to(rr(real_dir)) / camp_stl.name)]
    evs, folder, cj = run(real_dir, "b", stls_b)
    judge("b", evs, folder, {"workspace": real_dir / "ws", "lab_results": real_dir / "labres"}, {"folder", "lab_results"})


def background_checks(tmp):
    print("== B0 to B13 background runs of the long tools (a stub lab)")
    stub, res, camps = tmp / "stublab", tmp / "stubres", tmp / "stubcamps"
    for d in ("tools/engines", "tools/design", "build"):
        (stub / d).mkdir(parents=True, exist_ok=True)
    py = STUB_PY % json.dumps(STUB_LINES)
    for f in ("tools/nozzle_flow.py", "tools/engines/engine.py", "tools/design/sweep.py"):
        (stub / f).write_text(py)
    for prog in ("propulsion", "openphysics-cad"):
        (stub / "build" / prog).write_text(STUB_SH % STUB_LINES[prog])
        (stub / "build" / prog).chmod(0o755)
    bargs = ["--embedded", "--workspace", str(tmp / "stubws"), "--lab", str(stub), "--lab-results", str(res), "--campaigns", str(camps)]
    c = Client(bargs)
    c.initialize()
    tools, _ = list_tools(c)
    by = {t["name"]: t for t in tools}
    no_wait = sorted(n for n in BACKGROUND_TOOLS if "wait_seconds" not in by.get(n, {}).get("inputSchema", {}).get("properties", {}))
    check("run_status" in by and not no_wait, f"B0: run_status is listed and every long tool offers wait_seconds (missing: {no_wait})")
    r = c.call("campaign_start", {"title": "background runs"})
    cid = structured(r)["value"]["id"]
    req = {"name": "bga", "contour_mm": [[0.0, 10.0], [5.0, 5.0], [12.0, 9.0]], "gas": "nitrogen", "p0_Pa": 500000, "T0_K": 293.15, "pa_Pa": 101325}
    fa = res / "nozzle_flow" / "bga"
    t0 = time.time()
    r = c.call("nozzle_flow", dict(req, wait_seconds=1))
    dt = b1 = time.time() - t0
    sc = structured(r)
    v = sc.get("value", {})
    check(dt < 3 and sc.get("ok") is True and v.get("running") is True and v.get("tool") == "nozzle_flow" and v.get("name") == "bga" and
          v.get("folder") == str(fa), f"B1: nozzle_flow with wait_seconds 1 answers running in {dt:.2f} s ({json.dumps(v)[:300]})")
    t0 = time.time()
    pong = c.request("ping")
    dp = time.time() - t0
    t0 = time.time()
    tl2, _ = list_tools(c)
    dl = time.time() - t0
    check(pong.get("result") == {} and dp < 1 and len(tl2) == len(tools) and dl < 1, f"B2: ping in {dp:.3f} s and tools/list in {dl:.3f} s while it runs")
    r = c.call("nozzle_flow", dict(req, wait_seconds=0))
    sc = structured(r)
    check(sc.get("ok") is False and sc.get("error", {}).get("code") == "BUSY", f"B5: a second start under the same name is refused BUSY ({sc.get('error')})")
    r = c.call("struct_aster", {"name": "bgs", "model": "3d", "mesh": {}, "materials": [], "analysis": {"kind": "static"}, "wait_seconds": 0})
    sc = structured(r)
    check(sc.get("ok") is True and sc.get("value", {}).get("running") is True, f"B4: struct_aster starts in the background ({json.dumps(sc)[:200]})")
    # B9 starts: the other long tools, all at once (cad_lattice and cad_check of bgp once bgp has ended, B9 amended)
    starts = {"nozzle_design": {"name": "bgd", "gas": "N2", "p0_Pa": 500000, "T0_K": 293.15, "pa_Pa": 101325, "thrust_N": 10,
                                "expansion": "optimal", "contour": {"type": "conical", "half_angle_deg": 15}},
              "cad_part": {"name": "bgp", "model": {"features": [{"id": "b", "op": "box", "size_mm": [10, 10, 10]}], "result": "b"}},
              "cad_lattice": {"name": "bgl", "part": "bgp", "skin_mm": 1, "core": {"kind": "gyroid", "cell_mm": 5, "wall_mm": 0.5}},
              "cad_check": {"name": "bgc", "part": "bgp", "process": "powder_bed_fusion", "overhang_deg": 45, "min_wall_mm": 0.4},
              "design_sweep": {"name": "bgw", "parameters": [{"name": "r_mm", "min": 1, "max": 2}], "template": [{"id": "c", "tool": "capabilities_get"}]},
              "flow_foam": {"name": "bgf"}, "lab_moose": {"name": "bgm", "scenario": {}}, "print_slice": {"name": "bgx", "part": "/nonexistent.stl"},
              "cad_freecad": {"name": "bgk", "model": {}}}
    after_part = ("cad_lattice", "cad_check")
    for tool, a in starts.items():
        if tool in after_part:
            continue
        sc = structured(c.call(tool, dict(a, wait_seconds=0)))
        check(sc.get("ok") is True and sc.get("value", {}).get("running") is True, f"B9: {tool} with wait_seconds 0 answers running ({json.dumps(sc)[:200]})")
    # B10: what reads a background run's folder while it computes is refused BUSY (a design_sweep's folder excepted)
    fp = res / "cad" / "slowp"
    sc = structured(c.call("cad_part", {"name": "slowp", "model": {"features": [{"id": "slow", "op": "box", "size_mm": [10, 10, 10]}], "result": "slow"},
                                        "wait_seconds": 0}))
    check(sc.get("ok") is True and sc.get("value", {}).get("running") is True, f"B10: cad_part slowp starts in the background ({json.dumps(sc)[:200]})")
    sc = structured(c.call("design_sweep", dict(starts["design_sweep"], name="slows", wait_seconds=0)))
    check(sc.get("ok") is True and sc.get("value", {}).get("running") is True, f"B10: design_sweep slows starts in the background ({json.dumps(sc)[:200]})")
    def busy_on_slowp(sc):
        e = sc.get("error") or {}
        return sc.get("ok") is False and e.get("code") == "BUSY" and "cad_part" in e.get("message", "") and "slowp" in e.get("message", "")
    readers = [("cad_lattice", dict(starts["cad_lattice"], name="lat10", part="slowp")),
               ("cad_check", dict(starts["cad_check"], name="chk10", part="slowp"))]
    for tool, a in readers:
        for w in (0, None):
            sc = structured(c.call(tool, a if w is None else dict(a, wait_seconds=w)))
            check(busy_on_slowp(sc), f"B10: {tool} of the part slowp {'with' if w is not None else 'without'} wait_seconds is refused BUSY ({sc.get('error')})")
        check(not (res / "cad" / a["name"]).exists(), f"B10: the refused {tool} made no folder of its own")
    sc = structured(c.call("print_slice", {"name": "ps10", "part": str(fp / "part.stl")}))
    check(busy_on_slowp(sc), f"B10: print_slice of a path in slowp's folder is refused BUSY ({sc.get('error')})")
    print(f"  B10 refused: {(sc.get('error') or {}).get('message')}")
    sc = structured(c.call("geometry_import", {"path": str(fp / "part.stl"), "units": "mm"}))
    check(busy_on_slowp(sc), f"B10: the engine operation geometry_import of a path in slowp's folder is refused BUSY ({sc.get('error')})")
    sc = structured(c.call("geometry_import", {"path": str(res / "design" / "slows" / "workspace" / "x.stl"), "units": "mm"}))
    check((sc.get("error") or {}).get("code") != "BUSY", f"B10: a path in a running sweep's folder is not refused BUSY ({sc.get('error')})")
    for tool, n in (("cad_part", "slowp"), ("design_sweep", "slows")):
        sc = structured(c.call("run_status", {"tool": tool, "name": n}))
        check(sc.get("value", {}).get("running") is True, f"B10: {tool} {n} was still running through those calls ({json.dumps(sc)[:200]})")
    c.proc.kill()  # B4: the server is killed while the runs go on
    c.proc.wait(timeout=30)

    c = Client(bargs)
    c.initialize()
    r = c.call("campaign_start", {"resume": cid})
    check(structured(r).get("ok") is True, "B6: the campaign resumes in the new server")
    rec_a = structured(c.call("run_status", {"tool": "nozzle_flow", "name": "bga", "wait_seconds": 15}))
    logp = fa / "background" / "record.log"
    lines = logp.read_text().splitlines() if logp.exists() else []
    check(lines and lines[-1] == STUB_LINES["nozzle_flow"], f"B3: record.log's last line is the stub's line byte for byte ({lines[-1:] })")
    want_a = without_ok(STUB_LINES["nozzle_flow"], fa)
    check(rec_a.get("ok") is True and rec_a.get("value") == want_a, f"B3, B5: run_status answers the finished record ({json.dumps(rec_a)[:300]})")
    fs = res / "engines" / "bgs"
    sc = structured(c.call("run_status", {"tool": "struct_aster", "name": "bgs", "wait_seconds": 15}))
    check(sc.get("ok") is True and sc.get("value") == without_ok(STUB_LINES["struct_aster"], fs),
          f"B4: a new server's run_status finds the record of the run its killed predecessor started ({json.dumps(sc)[:300]})")
    sc = structured(c.call("run_status", {"tool": "flow_foam", "name": "bgs"}))
    check(sc.get("ok") is False and sc.get("error", {}).get("code") == "NOT_FOUND" and "struct_aster" in sc["error"].get("message", ""),
          f"B8: run_status of another tool's folder names that tool ({sc.get('error')})")
    sc = structured(c.call("run_status", {"tool": "nozzle_flow", "name": "never"}))
    check(sc.get("ok") is False and sc.get("error", {}).get("code") == "NOT_FOUND", f"B8: run_status of a name never started is NOT_FOUND ({sc.get('error')})")
    evs_now = [json.loads(ln) for ln in (camps / cid / "events.jsonl").read_text().splitlines()]
    rs_seq = max((e["seq"] for e in evs_now if e["tool"] == "run_status" and e["args"].get("name") == "bga"), default=None)
    r = c.call("campaign_note", {"text": "thrust from the background run",
                                 "numbers": {"thrust": {"value": 3.516, "unit": "N", "state": "demonstration", "source_seq": rs_seq, "source_tool": "nozzle_flow"}}})
    check(structured(r).get("ok") is True, f"B6: a note naming the run_status call as the source is accepted ({structured(r).get('error')})")
    # B9 follow-ups, then the same calls waiting for the end
    for tool, a in starts.items():
        sub = {"nozzle_design": "nozzle", "design_sweep": "design"}.get(tool, "cad" if tool.startswith("cad_") and tool != "cad_freecad" else "engines")
        folder = res / sub / a["name"]
        if tool in after_part:  # bgp's own run (and its waiting call) ended above
            sc = structured(c.call(tool, dict(a, wait_seconds=0)))
            check(sc.get("ok") is True and sc.get("value", {}).get("running") is True,
                  f"B9: {tool} of bgp, once bgp has ended, with wait_seconds 0 answers running ({json.dumps(sc)[:200]})")
        sc = structured(c.call("run_status", {"tool": tool, "name": a["name"], "wait_seconds": 15}))
        if sub == "engines":
            check(sc.get("ok") is True and sc.get("value") == without_ok(STUB_LINES[tool], folder), f"B9: {tool}: run_status answers the record ({json.dumps(sc)[:300]})")
            continue
        if tool == "nozzle_design":
            check((folder / "design.json").exists(), "B9: nozzle_design's background run wrote design.json")
        blocking = structured(c.call(tool, a))
        check(sc.get("ok") is True and "running" not in sc.get("value", {}) and sc == blocking,
              f"B9: {tool}: run_status answers what the call answers without wait_seconds ({json.dumps(sc)[:200]} / {json.dumps(blocking)[:200]})")
    # B10 after slowp's run: cad_lattice of it starts, and the sweep slows ends
    sc = structured(c.call("run_status", {"tool": "cad_part", "name": "slowp", "wait_seconds": 15}))
    check(sc.get("ok") is True and "running" not in sc.get("value", {}), f"B10: slowp's run ends ({json.dumps(sc)[:200]})")
    sc = structured(c.call("cad_lattice", dict(starts["cad_lattice"], name="lat10b", part="slowp", wait_seconds=0)))
    check(sc.get("ok") is True and sc.get("value", {}).get("running") is True, f"B10: after it, cad_lattice of slowp starts ({json.dumps(sc)[:200]})")
    sc = structured(c.call("run_status", {"tool": "cad_lattice", "name": "lat10b", "wait_seconds": 15}))
    check(sc.get("ok") is True and sc.get("value", {}).get("stub") == "openphysics-cad", f"B10: and run_status answers its record ({json.dumps(sc)[:200]})")
    sc = structured(c.call("run_status", {"tool": "design_sweep", "name": "slows", "wait_seconds": 15}))
    check(sc.get("ok") is True and sc.get("value", {}).get("stub") == "sweep", f"B10: the sweep slows ends with its record ({json.dumps(sc)[:200]})")
    # B13: a temporary file a killed writer left does not block the next start under that name
    leftover = fa / "background" / "answer.json.tmp99999"
    leftover.write_text("{")
    t0 = time.time()
    again = structured(c.call("nozzle_flow", dict(req, wait_seconds=30)))
    check(again == rec_a, f"B3: the same request with wait_seconds 30 answers the same ({time.time() - t0:.1f} s, {json.dumps(again)[:200]})")
    check(not leftover.exists(), "B13: the leftover answer.json.tmp99999 did not block the start and is gone")
    t0 = time.time()
    blocking = structured(c.call("nozzle_flow", dict(req, name="bgb")))
    dt = time.time() - t0
    fb = res / "nozzle_flow" / "bgb"
    left = [f for f in ("run.json", "record.log", "answer.json") if (fb / f).exists() or (fb / "background" / f).exists()]
    check(dt >= 8 and blocking.get("ok") is True and blocking.get("value") == without_ok(STUB_LINES["nozzle_flow"], fb) and not left,
          f"B7: without wait_seconds the call waits {dt:.1f} s, answers the record and leaves no background files ({left})")
    c.close()
    print(f"  B1 answered running in {b1:.2f} s; B2 ping {dp:.3f} s, tools/list {dl:.3f} s; B7 waited {dt:.1f} s")

    evs = [json.loads(ln) for ln in (camps / cid / "events.jsonl").read_text().splitlines()]
    def ev_of(tool, name, follow):
        return [e for e in evs if e["tool"] == ("run_status" if follow else tool) and e["args"].get("name") == name and
                (not follow or e["args"].get("tool") == tool)]
    for tool, name, stage in (("nozzle_flow", "bga", "flow"), ("struct_aster", "bgs", "structural")):
        st, fo = ev_of(tool, name, False), ev_of(tool, name, True)
        ok = (st and fo and st[0]["stage"] == stage and st[0]["result"].get("value", {}).get("running") is True and fo[0]["stage"] == stage
              and fo[0]["result"].get("value", {}).get("stub") == tool and fo[0]["seq"] > st[0]["seq"])
        check(ok, f"B6: {tool}'s start and its run_status are recorded under {stage} "
                  f"({[(e['seq'], e['tool'], e['stage']) for e in st[:1] + fo[:1]]})")
    by_seq = {e["seq"]: e for e in evs}
    note = [e for e in evs if e["kind"] == "note" and "thrust" in e.get("numbers", {})]
    eff = campaign_common.effective_tool(note[0], note[0]["numbers"]["thrust"], by_seq) if note else None
    _, _, problems = campaign_common.load_campaign(camps / cid)
    check(eff == "nozzle_flow" and not any("source" in q for q in problems),
          f"B6: tools/campaign/common.py holds the number against nozzle_flow ({eff}) and accepts its source ({problems})")
    helper_checks(tmp, stub, res, camps, req)
    supervise_check(tmp)
    for d in (stub, res, camps, tmp / "stubws", tmp / "helpers", tmp / "b12"):
        shutil.rmtree(d, ignore_errors=True)
    left = subprocess.run(["pgrep", "-f", str(stub)], capture_output=True, text=True).stdout.split()
    check(not stub.exists() and not res.exists() and not camps.exists() and not left, f"B: the stub folders are deleted and no stub process is left ({left})")


def png_bytes(w, h, seed, level=9):
    """a grey PNG of w x h written here (an independent encoder: zlib and the chunk CRCs)"""
    raw = b"".join(b"\x00" + bytes((seed + 7 * x + 3 * y) % 256 for x in range(w)) for y in range(h))

    def chunk(t, d):
        return struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d) & 0xFFFFFFFF)
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 0, 0, 0, 0)) +
            chunk(b"IDAT", zlib.compress(raw, level)) + chunk(b"IEND", b""))


class ExeClient(Client):
    """mcptest's client on another openphysics-mcp binary (I4: the lane's base binary)"""
    def __init__(self, exe, args):
        self.proc = subprocess.Popen([str(exe)] + args, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        self.next_id = 1
        self.buf = b""
        self.all_lines = []


def inline_picture_checks(tmp):
    """I1 to I4 (docs/mcp-clients.md, "Pictures a result names by path"), on a stand-in control server"""
    print("== I1 to I4 pictures a result names by path, attached to the answer (stand-in control server)")
    root, other = tmp / "i_root", tmp / "i_other"
    root.mkdir()
    other.mkdir()
    prev = root / "preview.png"
    prev.write_bytes(png_bytes(6, 5, 1))
    renders = [root / f"compensate_0{k}.png" for k in range(5)]
    for k, q in enumerate(renders):
        q.write_bytes(png_bytes(4, 4, 20 * k + 3))
    outside = other / "outside.png"
    outside.write_bytes(png_bytes(4, 4, 77))
    notpng = root / "text.png"
    notpng.write_bytes(b"not a picture at all, only words that are long enough to pass the size check")
    big = root / "big.png"
    big.write_bytes(png_bytes(1700, 1000, 5, level=0))  # grey, one byte a pixel: 1.7 MB stored
    own = base64.b64encode(png_bytes(3, 3, 9)).decode()
    check(big.stat().st_size > 1572864, f"I3: the big PNG is over 1.5 MB ({big.stat().st_size} bytes)")
    # I3 (e): a relative path that does lead to a PNG under the read root from the servers' working directory (they
    # inherit this one), so that only the rule against relative paths can refuse it
    rel = os.path.relpath(prev)
    check(not os.path.isabs(rel) and os.path.realpath(rel) == os.path.realpath(prev),
          f"I3: the relative path leads to the preview PNG under the read root from the servers' directory ({rel})")
    canned = {
        "cad_part": {"ok": True, "value": {"files": {"preview_png": str(prev), "stl": str(root / "part.stl")}, "volume_mm3": 12.5}},
        "lpbf_compensate": {"ok": True, "value": {"history": [{"iteration": k, "render": str(q)} for k, q in enumerate(renders)]}},
        "outside_tool": {"ok": True, "value": {"render": str(outside)}},
        "notpng_tool": {"ok": True, "value": {"render": str(notpng)}},
        "missing_tool": {"ok": True, "value": {"render": str(root / "missing.png")}},
        "big_tool": {"ok": True, "value": {"render": str(big)}},
        "relative_tool": {"ok": True, "value": {"render": rel}},
        "view_render": {"ok": True, "value": {"files": {"preview_png": str(prev)}}, "images": [{"name": "own.png", "mime_type": "image/png", "data": own}]},
    }
    order = list(canned)
    sock = tmp / "i.sock"
    stop = threading.Event()
    srv = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
    srv.bind(str(sock))
    srv.listen(4)
    srv.settimeout(0.2)

    def serve():
        while not stop.is_set():
            try:
                conn, _ = srv.accept()
            except (socket.timeout, OSError):
                continue
            with conn:
                f = conn.makefile("rwb")
                for line in f:
                    req = json.loads(line)
                    if req["method"] == "ops.list":
                        res = {"operations": [{"name": n, "title": n, "description": "stand-in", "kind": "query", "idempotent": True,
                                               "destructive": False, "input_schema": {"type": "object", "additionalProperties": True}}
                                              for n in canned]}
                    else:
                        res = dict(canned[req["method"]], revision=1)
                    f.write((json.dumps({"jsonrpc": "2.0", "id": req["id"], "result": res}) + "\n").encode())
                    f.flush()
    th = threading.Thread(target=serve, daemon=True)
    th.start()
    base_args = ["--connect", str(sock), "--allow-read", str(root), "--campaigns", str(tmp / "i_campaigns")]

    def run(client):
        """every canned tool once, in order: {tool: (parsed answer, raw answer line)}"""
        client.initialize()
        got = {}
        for n in order:
            r = client.call(n, {})
            got[n] = (r, client.all_lines[-1])
        client.close()
        return got
    on = run(Client(base_args))
    off = run(Client(base_args + ["--no-inline-pictures"]))
    base_bin = ROOT / "build" / "base" / "openphysics-mcp"
    old = run(ExeClient(base_bin, base_args)) if base_bin.exists() else None
    stop.set()
    th.join(2)
    srv.close()

    def images(r):
        return [base64.b64decode(it["data"]) for it in r["result"]["content"] if it.get("type") == "image"]
    r = on["cad_part"][0]
    ims, sc = images(r), structured(r)
    check(len(ims) == 1 and [it["mimeType"] for it in r["result"]["content"] if it.get("type") == "image"] == ["image/png"]
          and sha(ims[0]) == sha(prev.read_bytes()), f"I1: one PNG block with the preview's SHA-256 ({len(ims)} images)")
    check(sc.get("images") == [{"name": "preview.png", "mime_type": "image/png"}], f"I1: structuredContent.images names it ({sc.get('images')})")
    check(sc.get("value") == canned["cad_part"]["value"], "I1: structuredContent.value is the canned value")
    ims = images(on["lpbf_compensate"][0])
    check(len(ims) == 2 and ims[0] == renders[0].read_bytes() and ims[1] == renders[1].read_bytes(),
          f"I2: five renders named, the first two attached in walk order ({len(ims)} images)")
    for n, what in (("outside_tool", "a PNG outside the read roots"), ("notpng_tool", "a file that is not a PNG"),
                    ("missing_tool", "a missing path"), ("big_tool", "a PNG over 1.5 MB"), ("relative_tool", "a relative path")):
        check(not images(on[n][0]) and on[n][1] == off[n][1], f"I3: {what}: nothing attached and the answer is byte for byte the switched-off one's")
    ims = images(on["view_render"][0])
    check(len(ims) == 1 and base64.b64encode(ims[0]).decode() == own, f"I3: an answer with its own picture keeps exactly that one ({len(ims)})")
    if old is None:
        print(f"  note: I4 not run, {base_bin} is not there (the lane's base binary)")
    else:
        same = [n for n in order if off[n][1] == old[n][1]]
        check(same == order, f"I4: with --no-inline-pictures every answer is byte for byte the base binary's (differ: {sorted(set(order) - set(same))})")


def main():
    for exe in (MCP, SERVER, CTL):
        if not exe.exists():
            print(f"{exe.name} is not built (make {exe.name})")
            return 2
    tmp = Path(tempfile.mkdtemp(prefix="nvcamp"))
    ws, labres, camps = tmp / "ws", tmp / "labres", tmp / "campaigns"
    labres.mkdir()
    stl = tmp / "block.stl"
    box_stl(stl, 30.0, 20.0, 10.0)
    lab = labres / "probe_demo.lab"
    frames = write_lab(lab, [0.0, 0.5])
    write_lab(labres / "probe_axi.lab", [0.0, 0.5], geometry="axisymmetric")
    args = ["--embedded", "--workspace", str(ws), "--allow-read", str(tmp), "--lab", str(ROOT), "--lab-results", str(labres),
            "--campaigns", str(camps)]

    print("== the workbench's tools and instructions")
    c = Client(args)
    init = c.initialize()
    instr = init["result"].get("instructions", "")
    check("campaign_start" in instr and "cad_part" in instr and "lab_render" in instr and "Design pipeline" in instr,
          "P2: the instructions name campaign_start, cad_part, lab_render and the design pipeline")
    tools, full_chars = list_tools(c)
    names = {t["name"] for t in tools}
    check({"campaign_start", "campaign_note", "campaign_status", "lab_render", "lab_probe", "cad_part", "lpbf_build_run"} <= names,
          "the workbench's tools are listed with --lab")
    for t in tools:
        if t["name"].startswith(("campaign_", "lab_render", "lab_probe")):
            check(t["inputSchema"].get("type") == "object" and t.get("outputSchema", {}).get("type") == "object",
                  f"{t['name']}: object schemas")

    print("== C1 campaign_start")
    r = c.call("campaign_status", {})
    check(structured(r)["value"]["open"] is False, "no campaign open at first")
    r = c.call("campaign_start", {"title": "Cold-gas nozzle, printed in metal", "brief": "Design a rocket nozzle to be printed in metal and tested using cold-gas thrusters."})
    v = structured(r)["value"]
    cid, folder = v["id"], Path(v["folder"])
    check(re.fullmatch(r"\d{8}-\d{6}-cold-gas-nozzle-printed-in-metal", cid) is not None, f"C1: id from the time and the title ({cid})")
    check(folder == camps / cid and folder.is_dir() and (folder / "images").is_dir(), "C1: the folder and images/ exist")
    cj = json.loads((folder / "campaign.json").read_text())
    check(set(cj) == {"id", "title", "brief", "created_utc", "tool_version", "file_roots"} and cj["id"] == cid and "openphysics-mcp" in cj["tool_version"],
          f"C1: campaign.json has exactly the contract's keys ({sorted(cj)})")
    fr = cj.get("file_roots") or {}
    check(set(fr) == {"workspace", "lab_results"} and os.path.realpath(fr.get("workspace", "")) == os.path.realpath(ws) and
          os.path.realpath(fr.get("lab_results", "")) == os.path.realpath(labres),
          f"C9: file_roots names the workspace and the results folder as given ({fr})")

    print("== calls recorded while the campaign is open")
    expect = []  # (tool, stage, ok or None, iteration)
    r = c.call("project_create", {"name": "nozzle"})
    expect.append(("project_create", "other", True, None))
    r = c.call("geometry_import", {"path": str(stl)})
    check(r["result"]["isError"] is True, "geometry_import without units fails")
    expect.append(("geometry_import", "cad", False, None))
    r = c.call("geometry_import", {"path": str(stl), "units": "mm"})
    expect.append(("geometry_import", "cad", True, None))
    r = c.call("view_render", {"width": 320, "height": 240})
    imgs = [it for it in r["result"]["content"] if it.get("type") == "image"]
    check(len(imgs) == 1 and imgs[0]["mimeType"] == "image/png", "view_render returns one PNG")
    view_bytes = base64.b64decode(imgs[0]["data"]) if imgs else b""
    expect.append(("view_render", "cad", True, None))
    long_text = "x" * 5000
    r = c.call("campaign_note", {"text": long_text, "stage": "structural", "iteration": 1, "decision": "keep the 1.2 mm wall",
                                 "numbers": {"wall_mm": {"value": 1.2, "unit": "mm", "state": "assumed"},
                                             "thrust_n": {"value": 4.5, "unit": "N", "state": "target"}}})
    check(structured(r)["ok"] is True and structured(r)["value"]["iteration"] == 1, "campaign_note accepted")
    expect.append(("campaign_note", "structural", True, 1))
    r = c.call("campaign_note", {"text": "a number without a unit", "numbers": {"m": {"value": 1, "unit": "", "state": "computed"}}})
    check(r["result"]["isError"] is True, "C7: a number without a unit is refused (and not recorded)")
    c.call("materials_list", {})
    expect.append(("materials_list", "structural", True, 1))
    c.call("analysis_run", {"analysis": "transient_thermal"})
    expect.append(("analysis_run", "thermal", None, 1))
    c.call("analysis_run", {})
    expect.append(("analysis_run", "structural", None, 1))
    c.call("lpbf_build_run", {})
    expect.append(("lpbf_build_run", "print", None, 1))
    c.call("mech_modal_run", {})
    expect.append(("mech_modal_run", "modal", None, 1))
    c.call("cad_check", {"name": "nozzle_check", "part": str(stl), "process": "powder_bed_fusion", "overhang_deg": 45, "min_wall_mm": 0.4})
    expect.append(("cad_check", "cad", None, 1))

    print("== L1 lab_render")
    r = c.call("lab_render", {"result": "probe_demo", "frame": 1, "field": "p", "width": 400, "height": 300})
    sc = structured(r)
    imgs = [it for it in r["result"]["content"] if it.get("type") == "image"]
    lab_png = base64.b64decode(imgs[0]["data"]) if imgs else b""
    check(sc["ok"] is True and png_size(lab_png) == (400, 300), f"L1: a PNG of 400 x 300 ({png_size(lab_png)})")
    vals = sorted(frames[1])
    n = len(vals)
    rule = [vals[int(0.005 * (n - 1))], vals[int(0.995 * (n - 1))]]
    check(sc["ok"] and sc["value"]["unit"] == "Pa" and sc["value"]["range"] == rule and sc["value"]["frame"] == 1 and
          abs(sc["value"]["time_s"] - 0.5) < 1e-12, f"L1: unit Pa and labfilm's range {rule} ({sc.get('value', {}).get('range')})")
    expect.append(("lab_render", "flow", True, 1))
    r = c.call("lab_render", {"result": "probe_demo", "field": "p", "range": [0, 200], "view": "flat", "width": 320, "height": 200})
    sc = structured(r)
    check(sc["ok"] and sc["value"]["range"] == [0, 200] and sc["value"]["frame"] == 1, "L1: a given range is kept; frame -1 is the last")
    expect.append(("lab_render", "flow", True, 1))
    def render_png(**kw):
        rr = c.call("lab_render", dict({"field": "p", "width": 400, "height": 300}, **kw))
        im = [it for it in rr["result"]["content"] if it.get("type") == "image"]
        return structured(rr), (base64.b64decode(im[0]["data"]) if im else b"")
    sa, pa_ = render_png(result="probe_axi")
    sf, pf_ = render_png(result="probe_axi", view="flat")
    sx, px_ = render_png(result="probe_axi", view="auto")
    sp, _ = render_png(result="probe_demo")
    check(sa["ok"] and sa["value"]["view"] == "flat" and pa_ == pf_ and len(pa_) > 0,
          f"L1b: an axisymmetric gas result with no view is drawn flat, byte for byte the flat PNG ({sa.get('value', {}).get('view')})")
    check(sx["ok"] and sx["value"]["view"] == "auto" and px_ != pf_,
          f"L1b: view auto asked for by name is still honoured and draws the room ({sx.get('value', {}).get('view')})")
    check(sp["ok"] and sp["value"]["view"] == "auto", f"L1b: a planar result keeps auto ({sp.get('value', {}).get('view')})")
    expect.extend([("lab_render", "flow", True, 1)] * 4)
    r = c.call("lab_render", {"result": "probe_demo", "field": "nope"})
    check(structured(r)["ok"] is False and any(f["name"] == "p" for f in structured(r)["error"]["details"]["fields"]),
          "L1: an unknown field is refused with the fields there are")
    expect.append(("lab_render", "flow", False, 1))

    print("== L2, L3 lab_probe")
    pts = [[0.33, 0.47], [1.52, 0.81], [0.77, 0.41], [0.12, 0.88], [2.5, 0.5], [1.2, 0.3]]
    r = c.call("lab_probe", {"result": "probe_demo", "field": "p", "frame": 1, "points_m": pts,
                             "line_m": {"from": [0.05, 0.05], "to": [1.95, 0.95], "samples": 7}, "stats": True})
    sc = structured(r)
    check(sc["ok"] and sc["value"]["unit"] == "Pa" and sc["value"]["part"] == "flow", "lab_probe answers with the unit and the part")
    got = [s["value"] for s in sc["value"]["points"]] if sc["ok"] else []
    for (x, y), g in zip(pts, got):
        e = expected_probe(x, y, 0.5)
        if e == "outside":
            check(g is None, f"L2: ({x}, {y}) outside the mesh is null ({g})")
        elif e is not None:
            check(g is not None and abs(g - e) <= 2e-5 * max(1, abs(e)), f"L2: p({x}, {y}) = {g}, closed form {e}")
    r = c.call("lab_probe", {"result": "probe_demo", "field": "p", "frame": 1, "points_m": [[0.33, -0.47]], "mirror": True})
    check(structured(r)["ok"] and close_to(structured(r)["value"]["points"][0]["value"], got[0] if got else None, 1e-12),
          "L2: mirror reads -y as y")
    expect.append(("lab_probe", "flow", True, 1))
    expect.append(("lab_probe", "flow", True, 1))
    if LABPROBE.exists():
        for (x, y), g in zip(pts, got):
            code, rows = labprobe([str(lab), "--field", "p", "--frame", "1", "--point", repr(x), repr(y)])
            check(code == 0 and same9(g, rows[0][2]), f"L3: point ({x}, {y}) {g} against labprobe {rows[0][2]}")
        code, rows = labprobe([str(lab), "--field", "p", "--frame", "1", "--line", "0.05", "0.05", "1.95", "0.95", "7"])
        line = sc["value"]["line"] if sc["ok"] else []
        check(code == 0 and len(rows) == 7 == len(line), "L3: seven samples along the line")
        for row, s in zip(rows, line):
            check(same9(s["x_m"], row[0]) and same9(s["y_m"], row[1]) and same9(s["value"], row[2]), f"L3: line sample {s} against labprobe {row}")
        code, rows = labprobe([str(lab), "--field", "p", "--frame", "1", "--stats"])
        st = sc["value"]["stats"] if sc["ok"] else {}
        ref = dict(zip(rows[0][0::2], rows[0][1::2])) if rows else {}
        check(code == 0 and all(same9(st.get(k), ref.get(k, "?")) for k in ("min", "max", "mean")) and
              st.get("count") == int(ref.get("count", -1)), f"L3: stats {st} against labprobe {ref}")
        mean = sum(frames[1]) / len(frames[1])
        check(close_to(st.get("min"), min(frames[1]), 1e-15) and close_to(st.get("max"), max(frames[1]), 1e-15) and
              close_to(st.get("mean"), mean, 1e-12), "L2: stats equal the values written")
    else:
        print("  build/labprobe is not built: L3 not run (make build/labprobe)")
        check(False, "L3 needs build/labprobe")

    # the nozzle sizing is filed under cad (C3, added 2026-10-29 with the nozzle tools); a conical design takes milliseconds
    if (ROOT / "build" / "propulsion").exists():
        r = c.call("nozzle_design", {"name": "camp", "gas": "N2", "p0_Pa": 500000, "T0_K": 293.15, "pa_Pa": 101325, "thrust_N": 10,
                                     "expansion": "optimal", "contour": {"type": "conical", "half_angle_deg": 15}})
        check(r["result"]["isError"] is False, "nozzle_design answers a conical cold-gas nozzle")
        expect.append(("nozzle_design", "cad", True, 1))
    else:  # a missing binary fails the check, as L3's does, instead of passing unchecked (docs/release/GATES.md (g))
        print("  build/propulsion is not built: the nozzle_design stage is not checked (make build/propulsion)")
        check(False, "the nozzle_design stage (C3) needs build/propulsion")
    r = c.call("campaign_note", {"text": "report drafted", "stage": "report", "iteration": 2})
    expect.append(("campaign_note", "report", True, 2))
    c.call("results_query", {"job_id": "no-such-job"})
    expect.append(("results_query", "report", None, 2))
    r = c.call("campaign_status", {})
    st = structured(r)["value"]
    check(st["open"] is True and st["id"] == cid and st["events"] == len(expect) and st["iteration"] == 2,
          f"campaign_status: {st.get('events')} events (expected {len(expect)}), iteration {st.get('iteration')}")
    code, err = c.close()
    check(code == 0, f"the server exits cleanly ({code})")

    print("== C2 to C7 events.jsonl")
    lines = (folder / "events.jsonl").read_text().splitlines()
    evs = []
    for i, ln in enumerate(lines):
        try:
            evs.append(json.loads(ln))
        except ValueError:
            check(False, f"C2: line {i + 1} is JSON")
    check(len(evs) == len(expect), f"C2: {len(evs)} events recorded, expected {len(expect)}")
    check("base64" not in "".join(lines) and all(len(ln) < 200000 for ln in lines) and lab_png and
          base64.b64encode(lab_png[:60]).decode()[:40] not in "".join(lines), "C5: no image data in events.jsonl")
    for k, ev in enumerate(evs):
        tag = f"event {k + 1} ({ev.get('tool')})"
        check(set(ev) == EVENT_KEYS, f"C2: {tag} has exactly the contract's keys ({sorted(set(ev) ^ EVENT_KEYS)})")
        check(ev.get("seq") == k + 1, f"C2: {tag} seq {ev.get('seq')}")
        check(re.fullmatch(r"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d\.\d{3}Z", ev.get("time_utc", "")) is not None, f"C2: {tag} time_utc")
        check(ev.get("kind") in ("call", "note") and ev.get("stage") in STAGES, f"C2: {tag} kind and stage")
        check(isinstance(ev.get("args"), dict) and isinstance(ev.get("result"), dict) and isinstance(ev.get("ok"), bool) and
              isinstance(ev.get("duration_s"), (int, float)) and isinstance(ev.get("images"), list) and isinstance(ev.get("files"), list)
              and isinstance(ev.get("text"), str) and isinstance(ev.get("numbers"), dict) and isinstance(ev.get("decision"), str)
              and (ev.get("iteration") is None or isinstance(ev.get("iteration"), int)), f"C2: {tag} types")
        if k < len(expect):
            tool, stage, ok, it = expect[k]
            check(ev.get("tool") == tool and ev.get("stage") == stage, f"C3: {tag} stage {ev.get('stage')}, expected {tool} {stage}")
            if ok is not None:
                check(ev.get("ok") is ok, f"C4: {tag} ok {ev.get('ok')}, expected {ok}")
            check(ev.get("iteration") == it, f"C7: {tag} iteration {ev.get('iteration')}, expected {it}")
            check(ev.get("kind") == ("note" if tool == "campaign_note" else "call"), f"{tag} kind")
        if not ev.get("ok") and ev.get("kind") == "call":
            check(re.match(r"[A-Z_]+: ", ev.get("text", "")) is not None, f"C4: {tag} failed with its code in text ({ev.get('text', '')[:60]})")
        for im in ev.get("images", []):
            p = folder / im["path"]
            check(re.fullmatch(rf"images/{ev['seq']}_{ev['tool']}(_\d+)?\.png", im["path"]) is not None and p.exists() and
                  sha(p.read_bytes()) == im["sha256"] and isinstance(im.get("caption"), str), f"C5: {tag} image {im['path']}")
        for f in ev.get("files", []):
            fp = campaign_common.resolve_file(folder, cj, f)
            check(fp is not None and fp.is_file() and sha(fp.read_bytes()) == f["sha256"], f"C6: {tag} file {f['path']}")
    by = {(e["seq"]): e for e in evs}
    if len(evs) >= 4:
        check(by[2]["text"].startswith("INVALID_PARAMS") or "units" in by[2]["text"], f"C4: the failed import says why ({by[2]['text'][:80]})")
        check(any(f["sha256"] == sha(stl.read_bytes()) for f in by[3]["files"]),
              f"C6: geometry_import's STL is listed ({by[3]['files']})")
        vimg = by[4]["images"]
        check(len(vimg) == 1 and vimg[0]["path"] == "images/4_view_render.png" and vimg[0]["sha256"] == sha(view_bytes),
              f"C5: view_render's PNG saved with the client's bytes' SHA-256 ({vimg})")
    if len(evs) >= 5:
        nt = by[5]
        check(nt["numbers"] == {"wall_mm": {"value": 1.2, "unit": "mm", "state": "assumed"}, "thrust_n": {"value": 4.5, "unit": "N", "state": "target"}}
              and nt["decision"] == "keep the 1.2 mm wall", "C7: the note's numbers and decision as given")
        check(len(nt["args"]["text"]) < 2100 and nt["args"]["text"].endswith("(5000 characters in all)"), "C7: a 5000-character text is cut in args")
    lr = [e for e in evs if e["tool"] == "lab_render" and e["ok"]]
    check(len(lr) == 6 and all(len(e["images"]) == 1 for e in lr) and lr[0]["images"][0]["sha256"] == sha(lab_png) and
          "Pa" in lr[0]["images"][0]["caption"], "C5: lab_render's PNGs saved, with a caption naming the unit")

    print("== C8 resume")
    c = Client(args)
    c.initialize()
    r = c.call("campaign_start", {"resume": cid})
    sv = structured(r)["value"] if structured(r)["ok"] else {}
    check(sv.get("resumed") is True and sv.get("events_so_far") == len(expect), f"C8: resumed with {sv.get('events_so_far')} events")
    c.call("capabilities_get", {})
    c.close()
    last = json.loads((folder / "events.jsonl").read_text().splitlines()[-1])
    check(last["seq"] == len(expect) + 1 and last["tool"] == "capabilities_get" and last["iteration"] == 2 and last["stage"] == "report",
          f"C8: the next call is seq {last['seq']} with the iteration and stage kept")

    print("== C9 files relative to a root, C10 numbers that name their source")
    real = os.path.realpath
    roots_real = {"lab_results": real(labres), "workspace": real(ws)}
    nrooted = 0
    for ev in evs:
        for f in ev.get("files", []):
            if "root" in f:
                nrooted += 1
                base = Path(roots_real.get(f["root"], "/nonexistent"))
                absf = real(base / f["path"])
                want = f["root"]
            else:
                absf = real(f["path"]) if f["path"].startswith("/") else real(folder / f["path"])
                want = None
            under_folder = absf.startswith(real(folder) + os.sep)
            under = [n for n in ("lab_results", "workspace") if absf.startswith(roots_real[n] + os.sep)]
            if under_folder:
                ok = "root" not in f and not f["path"].startswith("/")
            elif under:
                ok = f.get("root") in under and not f["path"].startswith("/")
            else:
                ok = "root" not in f and f["path"].startswith("/")
            check(ok, f"C9: event {ev['seq']} file {f['path']} (root {f.get('root')}) is recorded in the form its place implies")
    check(nrooted >= 1, f"C9: at least one file lies under a root and is recorded relative to it ({nrooted})")
    moved = tmp / "moved"
    for d in ("ws", "labres", "campaigns"):
        if (tmp / d).exists():
            shutil.copytree(tmp / d, moved / d)
    mfolder = moved / "campaigns" / cid
    over = {"workspace": str(moved / "ws"), "lab_results": str(moved / "labres")}
    nfound = 0
    for ev in evs:
        for f in ev.get("files", []):
            fp = campaign_common.resolve_file(mfolder, cj, f, over)
            if "root" in f:
                check(fp is not None and fp.is_file() and sha(fp.read_bytes()) == f["sha256"],
                      f"C9: after the move, event {ev['seq']} file {f['root']}:{f['path']} is found with its SHA-256")
                nfound += 1
    check(nfound == nrooted, f"C9: every one of the {nrooted} rooted files is found in the moved folders ({nfound})")
    margs = ["--embedded", "--workspace", str(moved / "ws"), "--allow-read", str(tmp), "--lab", str(ROOT), "--lab-results",
             str(moved / "labres"), "--campaigns", str(moved / "campaigns")]
    c = Client(margs)
    c.initialize()
    r = c.call("campaign_start", {"resume": cid})
    check(structured(r)["ok"], "C9: the moved campaign resumes")
    mcj = json.loads((mfolder / "campaign.json").read_text())
    check({k: real(v) for k, v in (mcj.get("file_roots") or {}).items()} == {"workspace": real(moved / "ws"), "lab_results": real(moved / "labres")},
          f"C9: resume rewrote file_roots to the moved folders ({mcj.get('file_roots')})")
    r = c.call("capabilities_get", {})
    n_before = len(expect) + 2  # the capabilities_get of C8, then this one
    for bad, why in ((0, "0"), (n_before + 50, "a call not recorded yet"), (-3, "negative")):
        r = c.call("campaign_note", {"text": "a number from nowhere", "numbers": {"x": {"value": 1, "unit": "1", "state": "verified", "source_seq": bad}}})
        check(r["result"]["isError"] is True, f"C10: a source_seq of {why} is refused")
    r = c.call("campaign_note", {"text": "empty tool", "numbers": {"x": {"value": 1, "unit": "1", "state": "verified", "source_tool": ""}}})
    check(r["result"]["isError"] is True, "C10: an empty source_tool is refused")
    r = c.call("campaign_note", {"text": "numbers that name their source",
                                 "numbers": {"cf": {"value": 1.375, "unit": "1", "state": "verified", "source_seq": n_before, "source_tool": "capabilities_get"},
                                             "thrust": {"value": 10.1, "unit": "N", "state": "demonstration", "source_tool": "nozzle_flow"},
                                             "plain": {"value": 2, "unit": "1", "state": "demonstration"}}})
    check(structured(r)["ok"] is True, f"C10: a note naming its sources is accepted ({structured(r).get('error')})")
    c.close()
    last = json.loads((mfolder / "events.jsonl").read_text().splitlines()[-1])
    check(last["kind"] == "note" and last["numbers"]["cf"] == {"value": 1.375, "unit": "1", "state": "verified", "source_seq": n_before,
                                                                  "source_tool": "capabilities_get"}
          and last["numbers"]["thrust"] == {"value": 10.1, "unit": "N", "state": "demonstration", "source_tool": "nozzle_flow"}
          and last["numbers"]["plain"] == {"value": 2, "unit": "1", "state": "demonstration"},
          f"C10: the sources are recorded as given ({last['numbers']})")
    _, _, mproblems = campaign_common.load_campaign(mfolder)
    check(not any("source" in q or "root" in q for q in mproblems), f"C10: the readers accept those references ({mproblems})")

    print("== C11 pictures a result names by their path (stand-in control server)")
    pngdir = tmp / "pics"
    pngdir.mkdir()

    def make_png(path, seed):
        raw = b"".join(b"\x00" + bytes((seed + x * 3 + y) % 256 for x in range(4)) for y in range(4))

        def chunk(t, d):
            return struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d) & 0xFFFFFFFF)
        path.write_bytes(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", 4, 4, 8, 0, 0, 0, 0)) +
                         chunk(b"IDAT", zlib.compress(raw)) + chunk(b"IEND", b""))
    pics = [pngdir / f"compensate_0{k}.png" for k in range(3)]
    for k, q in enumerate(pics):
        make_png(q, 10 * k)
    notpng = pngdir / "text.png"
    notpng.write_bytes(b"this is not a picture, only text that is long enough")
    prev = pngdir / "check.png"
    make_png(prev, 99)
    own_png = base64.b64encode(prev.read_bytes()).decode()
    canned = {
        "lpbf_compensate": {"ok": True, "value": {"history": [{"render": str(pics[0])}, {"render": str(pics[1])}, {"render": str(pics[0])},
                                                              {"render": str(notpng)}, {"render": str(pngdir / "missing.png")}],
                            "compensated_stl": {"render": str(pics[2])}}},
        "cad_part": {"ok": True, "value": {"files": {"preview_png": str(prev)}}},
        "view_render": {"ok": True, "value": {"files": {"preview_png": str(prev)}}, "images": [{"name": "own", "data": own_png, "caption": "its own"}]},
    }
    sock = tmp / "fake.sock"
    stop = threading.Event()
    srv = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
    srv.bind(str(sock))
    srv.listen(2)
    srv.settimeout(0.2)

    def serve():
        while not stop.is_set():
            try:
                conn, _ = srv.accept()
            except (socket.timeout, OSError):
                continue
            with conn:
                f = conn.makefile("rwb")
                for line in f:
                    req = json.loads(line)
                    if req["method"] == "ops.list":
                        res = {"operations": [{"name": n, "title": n, "description": "stand-in", "kind": "query", "idempotent": True,
                                               "destructive": False, "input_schema": {"type": "object", "additionalProperties": True}}
                                              for n in canned]}
                    else:
                        res = dict(canned[req["method"]], revision=1)
                    f.write((json.dumps({"jsonrpc": "2.0", "id": req["id"], "result": res}) + "\n").encode())
                    f.flush()
    th = threading.Thread(target=serve, daemon=True)
    th.start()
    c11 = tmp / "c11"
    c = Client(["--connect", str(sock), "--campaigns", str(c11)])
    c.initialize()
    r = c.call("campaign_start", {"title": "pictures by path"})
    cf = Path(structured(r)["value"]["folder"])
    c.call("lpbf_compensate", {})
    c.call("cad_part", {})
    c.call("view_render", {})
    c.close()
    stop.set()
    th.join(2)
    srv.close()
    evs11 = [json.loads(ln) for ln in (cf / "events.jsonl").read_text().splitlines()]
    by_tool = {e["tool"]: e for e in evs11}
    ims = by_tool["lpbf_compensate"]["images"] if "lpbf_compensate" in by_tool else []
    check([im["path"] for im in ims] == ["images/1_lpbf_compensate.png", "images/1_lpbf_compensate_2.png", "images/1_lpbf_compensate_3.png"],
          f"C11: lpbf_compensate's three distinct PNGs copied in order ({[im['path'] for im in ims]})")
    for im, src_png in zip(ims, pics):
        check((cf / im["path"]).read_bytes() == src_png.read_bytes() and im["sha256"] == sha(src_png.read_bytes()),
              f"C11: {im['path']} has the bytes and SHA-256 of {src_png.name}")
    check([im["caption"] for im in ims] == ["lpbf_compensate picture (history[0].render)", "lpbf_compensate picture (history[1].render)",
                                            "lpbf_compensate picture (compensated_stl.render)"], f"C11: captions name the JSON path ({[im['caption'] for im in ims]})")
    cp = by_tool.get("cad_part", {}).get("images", [])
    check(len(cp) == 1 and cp[0]["path"] == "images/2_cad_part.png" and cp[0]["sha256"] == sha(prev.read_bytes()) and
          cp[0]["caption"] == "cad_part picture (files.preview_png)", f"C11: cad_part's files.preview_png copied as before ({cp})")
    vr = by_tool.get("view_render", {}).get("images", [])
    check(len(vr) == 1 and vr[0]["caption"] == "its own", f"C11: a result with a picture of its own keeps only that ({vr})")

    inline_picture_checks(tmp)

    print("== P1 profiles and the size of the tool definitions")
    out = subprocess.run([str(MCP), "--print-profile", "design"], capture_output=True, text=True, timeout=60)
    printed = [ln for ln in out.stdout.splitlines() if ln]
    check(out.returncode == 0 and set(printed) == P1_BASELINE and len(printed) == len(P1_BASELINE),
          f"P1a: --print-profile design prints the decided membership ({len(printed)} names; differences {sorted(set(printed) ^ P1_BASELINE)})")
    sizes = {}
    for label, extra in (("default", []), ("lean", ["--lean"]), ("design", ["--profile", "design"])):
        c = Client(args + extra)
        c.initialize()
        tl, chars = list_tools(c)
        sizes[label] = (len(tl), chars, model_chars(tl))
        if label in ("default", "design"):
            names = {t["name"] for t in tl}
            pointed = {(t["name"], m.group(1)) for t in tl for v in t.get("inputSchema", {}).get("properties", {}).values()
                       if isinstance(v, dict) for m in [re.fullmatch(r"as in ([a-z0-9_]+)", str(v.get("description", "")))] if m}
            missing = sorted(p for p in pointed if p[1] not in names)
            check(pointed and not missing, f"P1f: {label}: every sibling named \"as in\" is listed ({len(pointed)} pairs; missing {missing})")
            r = c.call("nozle_flow", {})
            msg = r.get("error", {}).get("message", "")
            check(r.get("error", {}).get("code") == -32602 and "did you mean nozzle_flow" in msg, f"P1d: {label}: a misspelt name is answered with the nearest ({msg})")
            r = c.call("zz_no_such_tool", {})
            msg = r.get("error", {}).get("message", "")
            check(r.get("error", {}).get("code") == -32602 and msg == "Unknown tool: zz_no_such_tool", f"P1d: {label}: a name near no tool keeps the old message ({msg})")
        if label == "design":
            dn = {t["name"] for t in tl}
            check(dn == set(printed), f"P1a: design lists exactly the printed table (differences {sorted(dn ^ set(printed))})")
            check({"campaign_start", "cad_part", "lab_run", "lab_render", "lab_probe", "project_create", "geometry_import", "mesh_generate",
                   "boundary_apply", "analysis_run", "results_render", "lpbf_build_run", "material_assign"} <= dn, "P1: design has the pipeline's tools")
            r = c.call("mech_dynamics_run", {})
            msg = r.get("error", {}).get("message", "")
            check(r.get("error", {}).get("code") == -32602 and "profile full" in msg, f"P1c: a tool outside the profile is refused as unknown, saying where it is served ({msg})")
            waits = {t["name"] for t in tl if "wait_seconds" in t["inputSchema"].get("properties", {})}
            check("run_status" not in dn and not (waits & BACKGROUND_TOOLS) and {"job_status", "lab_run", "lab_run_status", "lab_change"} <= waits,
                  f"P1e: no run_status and no long tool's wait_seconds under design (wait_seconds offered by {sorted(waits)})")
            r = c.call("nozzle_flow", {"name": "p1e", "contour_mm": [[0, 10], [5, 5], [12, 9]], "gas": "nitrogen", "p0_Pa": 500000,
                                       "T0_K": 293.15, "pa_Pa": 101325, "wait_seconds": 1})
            sc = structured(r)
            check(sc.get("ok") is False and sc.get("error", {}).get("code") == "INVALID_ARGUMENT" and "run_status" in sc["error"].get("message", "")
                  and not (labres / "nozzle_flow" / "p1e").exists(), f"P1e: wait_seconds under design is refused before anything runs ({sc.get('error')})")
        c.close()
    for k, (nt, ch, mv) in sizes.items():
        print(f"  tools/list {k:8s} {nt:3d} tools, {ch:7d} characters, {mv:7d} shown to a model")
    check(sizes["design"][1] < sizes["default"][1], "P1: the design profile's definitions are smaller than the default's")
    check(sizes["design"][2] <= DESIGN_MODEL_BUDGET, f"P1 (K8): the design profile shows a model {sizes['design'][2]} characters, "
                                                    f"within the budget of {DESIGN_MODEL_BUDGET}")

    linked_roots_checks(tmp)
    background_checks(tmp)

    print("== T1 openphysics-ctl call --images")
    sock, ready, outdir = tmp / "run" / "ctl.sock", tmp / "ready", tmp / "shots"
    srv = subprocess.Popen([str(SERVER), "--socket", str(sock), "--ready-file", str(ready), "--workspace", str(ws), "--allow-read", str(tmp)],
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    for _ in range(200):
        if ready.exists():
            break
        time.sleep(0.05)
    ctl = lambda *a: subprocess.run([str(CTL), "--socket", str(sock), "call", *a], capture_output=True, text=True, timeout=120)
    ctl("project_create", '{"name": "shots"}')
    ctl("geometry_import", json.dumps({"path": str(stl), "units": "mm"}))
    out = ctl("view_render", '{"width": 200, "height": 150}', "--images", str(outdir))
    try:
        res = json.loads(out.stdout)
    except ValueError:
        res = {}
    ims = res.get("images", [])
    ok = out.returncode == 0 and len(ims) == 1 and "data" not in ims[0] and Path(ims[0].get("path", "/nonexistent")).is_file()
    check(ok and sha(Path(ims[0]["path"]).read_bytes()) == ims[0]["sha256"] and png_size(Path(ims[0]["path"]).read_bytes()) is not None and
          Path(ims[0]["path"]).parent == outdir, f"T1: the image kept as a file with its SHA-256 ({ims}, {out.stderr[-300:]})")
    srv.send_signal(signal.SIGTERM)
    try:
        srv.wait(timeout=10)
    except subprocess.TimeoutExpired:
        srv.kill()

    shutil.rmtree(tmp, ignore_errors=True)
    print(f"\n{'CAMPAIGN TESTS FAILED' if FAIL else 'ALL CAMPAIGN TESTS PASSED'}: {PASS} passed, {FAIL} failed")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
