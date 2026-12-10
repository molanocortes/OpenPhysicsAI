#!/usr/bin/env python3
"""pyclienttest.py - the checks of the Python client python/openphysicsai, against the criteria of docs/python.md
(P1 to P5), written before the first run.

  P1 the protocol mapping on a scripted server (tools/pyclient_fake.py): results, tool errors, text-only answers,
     pictures, JSON-RPC errors, a crash, a timeout, notifications, arguments, paged tool lists, jobs, background runs
  P3 the readers: read_npz with NumPy and with the standard library only, against numpy.load; read_nvr against the npz
  P4 a cantilever end to end through the built engine with the typed client only: Timoshenko, the engine's own
     results_query, a saved picture, the campaign record, and the same model through the HTTP adapter
  P5 (with --ports REV) the two ported scripts and labread's command line against their versions at REV

The scripted server and the engine checks take seconds. P5 runs agent_standin.py and coldgas_nozzle.py --stages design
twice each (about a minute; coldgas needs build/propulsion).

Usage: python3 tools/pyclienttest.py [--fake-only] [--ports REV] [--keep]
Exit 0 when every check passes. A criterion this machine cannot evaluate (P3a where NumPy cannot be imported) is
reported as SKIPPED, by name, and counted neither as passed nor as failed.
"""
import contextlib
import hashlib
import io
import json
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(ROOT / "tools"))
from openphysicsai import (CallTimeout, Client, JobFailed, ProtocolError, Result, ServerExited,  # noqa: E402
                           ToolError)
from openphysicsai.readers import Array, read_npz, read_nvr  # noqa: E402
import pyclient_fake as fake  # noqa: E402

PASS = 0
FAIL = 0
SKIPPED = []
RESULTS = {}


def check(cond, what):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print(f"  FAIL: {what}", flush=True)
    return cond


def skip(what):
    """a criterion this machine cannot evaluate: named, counted neither as passed nor as failed"""
    SKIPPED.append(what)
    print(f"  SKIPPED: {what}", flush=True)


def raises(fn, kind):
    """the exception fn raises, if it is of that kind; else None (and the other exception is printed)"""
    try:
        fn()
    except kind as e:
        return e
    except Exception as e:  # noqa: BLE001
        print(f"    (raised {type(e).__name__}: {e})")
        return None
    return None


def fake_client(tmp, *extra, **kw):
    log = tmp / f"fake-{time.time_ns()}.log"
    c = Client.command([sys.executable, str(ROOT / "tools" / "pyclient_fake.py"), "--log", str(log), *extra], **kw)
    return c, log


def sent(log, method="tools/call"):
    return [json.loads(x) for x in log.read_text().splitlines() if json.loads(x).get("method") == method]


# ---- P1 ---------------------------------------------------------------------------------------------------------------

def fake_checks(tmp):
    print("== P1 the protocol on a scripted server")
    t_start = time.time()
    c, log = fake_client(tmp, timeout=10)

    r = c.call("ok_tool")
    check(isinstance(r, Result) and r.ok is True and r.value == {"x": 1, "label": "a"} and r.revision == 3 and r.replayed is True
          and r["label"] == "a" and r.get("x") == 1, f"P1a success: ok, value, revision, replayed and r[key] ({r!r})")

    e = raises(lambda: c.call("fail_tool"), ToolError)
    check(e is not None and e.code == fake.FAIL_ERROR["code"] and e.message == fake.FAIL_ERROR["message"]
          and e.hint == fake.FAIL_ERROR["hint"] and e.details == fake.FAIL_ERROR["details"] and e.tool == "fail_tool",
          f"P1b tool error: ToolError with the server's code, message, hint, details and the tool's name ({e!r})")
    r = c.call("fail_tool", raise_error=False)
    check(r.ok is False and r.error == fake.FAIL_ERROR, f"P1b raise_error=False: the Result with ok false and the error object ({r!r})")

    r2 = c.call("text_ok")
    check(r2.ok is True and r2.value == {"x": 1, "label": "a"} and r2.revision == 3 and r2.replayed is True,
          f"P1c text only: the same Result as with structuredContent ({r2!r})")
    e2 = raises(lambda: c.call("text_fail"), ToolError)
    check(e2 is not None and (e2.code, e2.message, e2.hint, e2.details) == (e.code, e.message, e.hint, e.details)
          if e else False, f"P1c text only: the same ToolError ({e2!r})")

    pics = tmp / "pics"
    r = c.call("image_tool", images_dir=pics)
    want = [fake.picture(1), fake.picture(2)]
    names = [pics / "image_tool_1_front.png", pics / "image_tool_2_side_view"]
    check(len(r.images) == 2 and [im.path for im in r.images] == names and all(p.is_file() for p in names),
          f"P1d pictures kept as DIR/<tool>_<k>_<name> ({[str(im.path) for im in r.images]})")
    check(all(p.read_bytes() == w for p, w in zip(names, want)), "P1d the files hold the server's bytes")
    check([im.sha256 for im in r.images] == [hashlib.sha256(w).hexdigest() for w in want]
          and [im.sha256 for im in r.images] == [hashlib.sha256(p.read_bytes()).hexdigest() for p in names],
          "P1d Image.sha256 is the SHA-256 of those bytes")
    imgs = [it for it in r.raw["result"]["content"] if it.get("type") == "image"]
    check(len(imgs) == 2 and all("data" not in it and it.get("sha256") for it in imgs), "P1d no base64 left in Result.raw")
    r = c.call("image_tool")
    check([im.data for im in r.images] == want and [im.sha256 for im in r.images] == [hashlib.sha256(w).hexdigest() for w in want]
          and all(im.path is None for im in r.images), "P1d without images_dir: Image.data holds the bytes, same SHA-256")
    r = c.call("image_tool", images_dir=pics)
    check([im.path for im in r.images] == names, "P1d the same bytes again: the same files, none added "
          f"({sorted(p.name for p in pics.iterdir())})")

    e = raises(lambda: c.call("rpc_error"), ProtocolError)
    check(e is not None and e.code == -32602 and e.message == "Invalid params: unknown tool rpc_error",
          f"P1e JSON-RPC error: ProtocolError with its code and message ({e!r})")

    t0 = time.time()
    e = raises(lambda: c.call("slow_tool", timeout=0.5), CallTimeout)
    waited = time.time() - t0
    check(e is not None and isinstance(e, TimeoutError) and 0.5 <= waited <= 1.5,
          f"P1g CallTimeout, a TimeoutError, after 0.5 to 1.5 s ({waited:.2f} s, {e!r})")
    r = c.call("echo", {"after": "timeout"})
    check(r.ok and r.value == {"arguments": {"after": "timeout"}}, f"P1g the late answer skipped, the next call answers its own ({r!r})")

    r = c.call("notify_tool")
    check(r.ok and r.value == {"after_notification": True}, f"P1h a notification before the answer is skipped ({r!r})")

    c.call("run_status", tool="t", name="n")
    c.call("echo", {"a": 1}, b=2)
    calls = sent(log)
    check(calls[-2]["params"] == {"name": "run_status", "arguments": {"tool": "t", "name": "n"}},
          f"P1i keywords tool and name reach run_status's own arguments ({calls[-2]['params']})")
    check(calls[-1]["params"] == {"name": "echo", "arguments": {"a": 1, "b": 2}}, f"P1i a dict and keywords merged ({calls[-1]['params']})")

    names = [t["name"] for t in c.tools()]
    check(names == ["echo", "job_status", "long_tool", "run_status", "image_tool"] and c.serves("run_status")
          and not c.serves("nothing"), f"P1j tools() over two pages, 5 tools, and serves() ({names})")

    # the scripted job_status answers at once, so job_wait paces itself by poll_s (P1k2): a short poll keeps P1 quick
    seen = []
    st = c.job_wait("job-ok", poll_s=0.2, on_progress=seen.append)
    check(st.get("state") == "succeeded" and st.get("summary") == {"results": {"tip_mm": -0.2}}
          and [s.get("state") for s in seen] == ["queued", "running"], f"P1k job_wait: the last status, on_progress twice ({st}, {seen})")
    e = raises(lambda: c.job_wait("job-fail", poll_s=0.2), JobFailed)
    check(e is not None and e.state == "failed" and e.code == "SOLVER_FAILED" and isinstance(e, ToolError),
          f"P1k a failed job: JobFailed with state failed and the job's error code ({e!r})")

    def asked(job):
        return sum(1 for m in sent(log) if m["params"]["name"] == "job_status" and m["params"]["arguments"].get("job_id") == job)
    for state in ("interrupted", "unknown", "unreadable"):
        job = f"job-{state}"
        n0 = asked(job)
        e = raises(lambda: c.job_wait(job, poll_s=20, limit_s=5), JobFailed)
        n = asked(job) - n0
        check(e is not None and e.state == state and isinstance(e, ToolError) and e.status.get("source") == fake.DISK_EARLIER and n == 1,
              f"P1k2 a job found {state} in its run directory: JobFailed with state {state} after one job_status call ({n} calls, {e!r})")
    # P1k3: job_wait asks again only while the job is queued or running; any other state, or none, ends it
    for job, state, word in (("job-archived", "archived", "archived"), ("job-nostate", None, "no state")):
        n0 = asked(job)
        t0 = time.time()
        e = raises(lambda: c.job_wait(job, poll_s=20, limit_s=5), JobFailed)
        n, waited = asked(job) - n0, time.time() - t0
        RESULTS.setdefault("P1k3", {})[job] = {"state": state, "job_status_calls": n, "seconds": round(waited, 3),
                                               "code": getattr(e, "code", None)}
        check(e is not None and isinstance(e, ToolError) and e.state == state and word in str(e) and n == 1,
              f"P1k3 a job that answers {state if state else 'without a state'}: JobFailed with state {state!r} after one "
              f"job_status call ({n} calls, {waited:.2f} s, {e!r})")
    n0 = asked("job-elsewhere")
    t0 = time.time()
    e = raises(lambda: c.job_wait("job-elsewhere", poll_s=0.25, limit_s=1), CallTimeout)
    waited, n = time.time() - t0, asked("job-elsewhere") - n0
    RESULTS["P1k2_elsewhere"] = {"seconds": round(waited, 3), "job_status_calls": n}
    check(e is not None and 1.0 <= waited <= 2.5 and 3 <= n <= 6,
          f"P1k2 a job running in another process, answered at once: CallTimeout after 1.0 to 2.5 s, job_status asked 3 to 6 times "
          f"({waited:.2f} s, {n} calls, {e!r})")

    n0 = len(sent(log))
    r = c.call_long("long_tool", name="r1", wait_seconds=1, timeout=30)
    later = sent(log)[n0:]
    check(r.ok and r.value.get("done") is True and r.value.get("name") == "r1" and r.tool == "long_tool",
          f"P1l call_long returns the tool's own answer ({r!r})")
    check([m["params"]["name"] for m in later] == ["long_tool", "run_status", "run_status"]
          and all(m["params"]["arguments"].get("tool") == "long_tool" and m["params"]["arguments"].get("name") == "r1" for m in later[1:])
          and later[0]["params"]["arguments"].get("wait_seconds") == 1,
          f"P1l the run started with wait_seconds and followed by run_status with tool and name ({[m['params'] for m in later]})")
    t0 = time.time()
    e = raises(lambda: c.call_long("long_tool", name="forever", wait_seconds=1, timeout=2), CallTimeout)
    check(e is not None and "/tmp/pyclient-fake/long_tool/forever" in str(e) and e.folder == "/tmp/pyclient-fake/long_tool/forever"
          and time.time() - t0 < 6, f"P1l past its timeout: CallTimeout naming the folder ({e!r}, {time.time() - t0:.1f} s)")
    code, _ = c.close()
    check(code == 0, f"the scripted server ends cleanly on stdin's end (code {code})")

    c, log = fake_client(tmp, "--no-run-status", timeout=10)
    r = c.call_long("long_tool", name="r2", wait_seconds=1, timeout=30)
    calls = sent(log)
    check(r.ok and r.value.get("arguments") == {"name": "r2"} and len(calls) == 1 and "wait_seconds" not in calls[0]["params"]["arguments"],
          f"P1l without run_status: one call, without wait_seconds ({[m['params'] for m in calls]})")
    c.close()

    # P1m against a load said to be ten times the cores, whatever the machine's own load is
    from openphysicsai.session import StdioSession
    saved = StdioSession.__dict__["busy"]
    StdioSession.busy = staticmethod(lambda: 10.0)
    try:
        c, _ = fake_client(tmp, timeout=10)
        t0 = time.time()
        e = raises(lambda: c.call("slow_tool", timeout=0.5), CallTimeout)
        waited = time.time() - t0
        check(e is not None and 0.5 <= waited <= 1.5,
              f"P1m the busy stretch is off by default: at a load of ten times the cores, CallTimeout after 0.5 to 1.5 s ({waited:.2f} s, {e!r})")
        c.close()
        c, _ = fake_client(tmp, timeout=10, busy_stretch=True)
        said = io.StringIO()
        t0 = time.time()
        with contextlib.redirect_stderr(said):
            try:
                r = c.call("slow_tool", timeout=0.5)
            except Exception as x:  # noqa: BLE001
                r = x
        waited = time.time() - t0
        check(isinstance(r, Result) and r.ok and r.value == {"slow": True} and 2.5 <= waited <= 5.5 and "stretched 10.00 times" in said.getvalue(),
              f"P1m busy_stretch=True keeps mcptest's stretch: the 3 s answer accepted within the limit stretched to 5 s "
              f"({waited:.2f} s, {r!r}, {said.getvalue().strip()[:200]!r})")
        c.close()
    finally:
        StdioSession.busy = saved

    c, _ = fake_client(tmp, timeout=10)
    t0 = time.time()
    e = raises(lambda: c.call("crash_tool"), ServerExited)
    check(e is not None and e.returncode == 3 and "fatal: scripted crash in crash_tool" in e.stderr_tail,
          f"P1f a crash: ServerExited with exit code 3 and the server's last line ({e!r})")
    t1 = time.time()
    e2 = raises(lambda: c.call("echo"), ServerExited)
    check(e2 is not None and time.time() - t1 < 1.0, f"P1f the next call raises ServerExited at once ({time.time() - t1:.3f} s)")
    c.close()
    secs = time.time() - t_start
    RESULTS["P1_seconds"] = round(secs, 2)
    check(secs < 30, f"P1 runs in under 30 s ({secs:.1f} s)")
    print(f"  P1 in {secs:.1f} s")


# ---- P3 and P4 --------------------------------------------------------------------------------------------------------

def box_stl(path, lx, ly, lz):
    """binary STL of an axis-aligned box from the origin, outward faces"""
    p = [(0, 0, 0), (lx, 0, 0), (lx, ly, 0), (0, ly, 0), (0, 0, lz), (lx, 0, lz), (lx, ly, lz), (0, ly, lz)]
    quads = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
    tris = []
    for a, b, cc, d in quads:
        tris += [(p[a], p[b], p[cc]), (p[a], p[cc], p[d])]
    with open(path, "wb") as f:
        f.write(b"pyclienttest cantilever".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for t in tris:
            f.write(struct.pack("<3f", 0, 0, 0))
            for v in t:
                f.write(struct.pack("<3f", *v))
            f.write(b"\0\0")


MATERIAL = {"id": "pyclient_steel", "name": "steel, test values", "family": "metal", "status": "user_supplied",
            "provenance": "test values of the beam benchmark (pyclienttest.py), not a material of record",
            "youngs_modulus_pa": {"value": 200e9}, "poisson_ratio": {"value": 0.3}, "density_kg_m3": {"value": 7850}}
E, NU, F, L, B, H = 200e9, 0.3, 100.0, 0.1, 0.01, 0.01


def timoshenko_mm():
    G = E / (2 * (1 + NU))
    I = B * H ** 3 / 12
    return 1e3 * (F * L ** 3 / (3 * E * I) + F * L / (5.0 / 6.0 * G * B * H))


def cantilever(c, stl, tag):
    """the model of P4 through a typed client: the job id and results_query's mean z displacement on the tip"""
    c.call("project_create", name=f"pyclient_{tag}", overwrite=True)
    c.call("geometry_import", path=str(stl), units="mm", name="bar")
    c.call("material_define", material=MATERIAL)
    c.call("material_assign", body="bar", material="pyclient_steel", source="user")
    c.call("selection_create", name="root", body="bar", query={"plane": {"axis": "x", "at": "min"}})
    c.call("selection_create", name="tip", body="bar", query={"plane": {"axis": "x", "at": "max"}})
    c.call("boundary_apply", name="clamped", kind="fixed", selection="root", source="user")
    c.call("boundary_apply", name="load", kind="force", selection="tip", force=["0 N", "0 N", "-100 N"], source="user")
    m = c.call("mesh_generate", element_size="2.5 mm")
    job = c.call("analysis_run", analysis="static_structural", label=f"pyclienttest {tag}")["job_id"]
    st = c.job_wait(job, poll_s=10, limit_s=600)
    q = c.call("results_query", job_id=job, quantity="displacement", component="z", selection="tip")
    return job, st, q, m


def engine_checks(tmp, keep):
    print("== P3 and P4 the readers and a cantilever through the built engine")
    mcp = ROOT / "openphysics-mcp"
    if not check(mcp.is_file(), f"openphysics-mcp is built ({mcp}; make am)"):
        return
    try:
        import numpy as np
    except ImportError:
        np = None
    stl = tmp / "bar.stl"
    box_stl(stl, 100.0, 10.0, 10.0)
    ws, camp, pics = tmp / "ws", tmp / "campaigns", tmp / "pictures"
    t0 = time.time()
    with Client.spawn(workspace=ws, read_roots=[tmp], write_roots=[tmp], images_dir=pics, timeout=300) as c:
        cs = c.campaign_start("pyclienttest cantilever", brief="P4 of docs/python.md: a test, not a design", root=str(camp))
        cid, cfolder = cs.get("id"), cs.get("folder")
        job, st, q, mesh = cantilever(c, stl, "stdio")
        RESULTS["mesh"] = {k: (mesh.get("mesh") or {}).get(k) for k in ("method", "elements", "nodes")}
        mean_q = q["statistics"]["mean"]
        ex = c.call("results_export", job_id=job, formats=["npz"], directory=str(tmp / "export"))
        npz_path = Path(next(f["path"] for f in ex["files"] if f.get("format") == "npz"))
        ren = c.call("results_render", job_id=job, quantity="displacement", width=640, height=400)
        z = read_npz(npz_path)
        tip_nodes = [int(i) for i in (z["selection_nodes__tip"].tolist())]
        uz = z["displacement_m"]
        mean_npz = sum(float(uz[i][2]) * 1e3 for i in tip_nodes) / len(tip_nodes)
        ref = timoshenko_mm()
        err = -mean_npz / ref - 1
        RESULTS["P4"] = {"tip_mean_uz_npz_mm": mean_npz, "results_query_mean_mm": mean_q, "timoshenko_mm": ref,
                         "relative_error": err, "tip_nodes": len(tip_nodes), "job": job, "solve_seconds": round(time.time() - t0, 2)}
        check(mean_npz < 0 and abs(err) <= 0.02,
              f"P4a the tip's mean z displacement from the npz, {mean_npz:.6f} mm, within 2 % of Timoshenko {ref:.6f} mm ({100 * err:+.3f} %)")
        rel = abs(mean_npz - mean_q) / max(abs(mean_q), 1e-300)
        RESULTS["P4"]["npz_vs_query_relative"] = rel
        check(rel <= 1e-12, f"P4b equal to results_query's mean on tip, {mean_q!r} mm (relative difference {rel:.2e})")
        pngs = [im for im in ren.images if im.mime_type == "image/png"]
        ok_png = False
        if len(pngs) == 1 and pngs[0].path and pngs[0].path.is_file():
            data = pngs[0].path.read_bytes()
            w, h = struct.unpack(">II", data[16:24]) if data[:8] == b"\x89PNG\r\n\x1a\n" else (0, 0)
            ok_png = hashlib.sha256(data).hexdigest() == pngs[0].sha256 and (w, h) == (640, 400)
            RESULTS["P4"]["picture"] = {"path": str(pngs[0].path), "sha256": pngs[0].sha256, "size": [w, h]}
        check(ok_png, f"P4c results_render saved one PNG of 640 x 400 with its SHA-256 ({ren.images})")
        num = {"tip_deflection": Client.number(mean_npz, "mm", "computed", source_tool="results_query")}
        c.campaign_note("The cantilever's tip deflection read from results.npz through the Python client (a test).",
                        numbers=num, stage="structural")
        status = c.campaign_status()
        last = json.loads(Path(cfolder, "events.jsonl").read_text().splitlines()[-1]) if cfolder else {}
        RESULTS["P4"]["campaign"] = {"id": cid, "events": status.get("events")}
        check(status.get("open") is True and status.get("id") == cid,
              f"P4d campaign_status reports the campaign open ({json.dumps(status.value)[:300]})")
        got = (last.get("numbers") or (last.get("note") or {}).get("numbers") or {}).get("tip_deflection", {})
        check(last.get("tool") == "campaign_note" and got.get("value") == mean_npz and got.get("unit") == "mm" and got.get("state") == "computed",
              f"P4d events.jsonl's last line is the note with the number as given ({json.dumps(last)[:400]})")

        # P3 on the same job
        if np is None:
            # NumPy is optional for the package and for make test-quick: P3a cannot be evaluated here (docs/python.md,
            # amended 2026-11-07); the standard-library reader is still checked by P3b, P4a and P4b
            skip("P3a read_npz against NumPy's reader and numpy.load: NumPy cannot be imported by "
                 f"{sys.executable} ({sys.version.split()[0]})")
            RESULTS["P3"] = {"skipped": "NumPy cannot be imported"}
        else:
            zs = read_npz(npz_path, numpy=False)
            same = sorted(zs.names) == sorted(z.names)
            bad = []
            ref_np = np.load(npz_path, allow_pickle=False)
            for name in z.names:
                a, s, r0 = z[name], zs[name], ref_np[name]
                if not (isinstance(s, Array) and a.dtype.str == s.dtype and tuple(a.shape) == s.shape
                        and a.tobytes() == s.tobytes() and a.dtype == r0.dtype and a.shape == r0.shape and a.tobytes() == r0.tobytes()):
                    bad.append(name)
            RESULTS["P3"] = {"members": len(z.names), "differing": bad}
            check(same and not bad, f"P3a read_npz with and without NumPy, and numpy.load: {len(z.names)} members, same dtype, shape "
                                    f"and bytes (differing: {bad})")
            check(z.metadata == zs.metadata and "arrays" in json.dumps(z.metadata), "P3a the metadata member reads the same both ways")
        nvr_path = Path(st.get("run_dir") or "") / "results.nvr" if st.get("run_dir") else None
        if not (nvr_path and nvr_path.is_file()):
            hits = list(ws.rglob(f"runs/{job}/results.nvr"))
            nvr_path = hits[0] if hits else None
        ok_nvr = False
        if nvr_path:
            for use in (None, False):
                r = read_nvr(nvr_path, numpy=use)
                ok = (r.vectors("u").tobytes() == z["displacement_m"].tobytes()
                      and r.vectors("xyz").tobytes() == z["nodes_xyz_m"].tobytes()
                      and (r.vectors("u").shape if use is False else tuple(r.vectors("u").shape)) == tuple(z["displacement_m"].shape))
                ok_nvr = ok if use is None else ok_nvr and ok
        check(ok_nvr, f"P3b read_nvr's u and xyz as (N, 3) equal the npz's arrays bit for bit, with NumPy and without ({nvr_path})")

    print("== P4e the same model through the HTTP adapter")
    hws = tmp / "httpws"
    proc = subprocess.Popen([sys.executable, str(ROOT / "tools" / "mcp_http.py"), "--port", "0", "--max-sessions", "2", "--",
                             "--embedded", "--workspace", str(hws), "--allow-read", str(tmp), "--allow-write", str(tmp)],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, cwd=ROOT)
    try:
        line = proc.stdout.readline().strip()
        m = re.search(r"(http://127\.0\.0\.1:\d+/mcp)", line)
        if check(m is not None, f"the HTTP adapter starts ({line})"):
            h = Client.http(m.group(1), timeout=80)
            _, _, qh, _ = cantilever(h, stl, "http")
            mh = qh["statistics"]["mean"]
            RESULTS["P4"]["http_mean_mm"] = mh
            check(struct.pack("<d", mh) == struct.pack("<d", mean_q), f"P4e the HTTP session's mean is bitwise the stdio one's ({mh!r}, {mean_q!r})")
            h.close()
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=10)
        except subprocess.TimeoutExpired:
            proc.kill()
    print(f"  tip {RESULTS['P4']['tip_mean_uz_npz_mm']:.6f} mm against Timoshenko {RESULTS['P4']['timoshenko_mm']:.6f} mm "
          f"({100 * RESULTS['P4']['relative_error']:+.3f} %), engine and stdio in {RESULTS['P4']['solve_seconds']} s")


# ---- P5 and P2b -------------------------------------------------------------------------------------------------------

def at_rev(rev, path, dest):
    """the file at commit rev, written to dest (its directory made), or None"""
    r = subprocess.run(["git", "-C", str(ROOT), "show", f"{rev}:{path}"], capture_output=True)
    if r.returncode != 0:
        return None
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(r.stdout)
    return dest


def ports_checks(tmp, rev):
    print(f"== P5 the ported scripts against their versions at {rev}")
    old = tmp / "old"
    # P5a: agent_standin.py, both from a copy placed in a tools/ folder whose parent holds samples/ (ROOT of the copy)
    std_old = at_rev(rev, "tools/agent_standin.py", old / "tools" / "agent_standin.py")
    (old / "samples").mkdir(parents=True, exist_ok=True)
    shutil.copy(ROOT / "samples" / "cantilever.stl", old / "samples" / "cantilever.stl")
    outs = {}
    for label, script in (("before", std_old), ("after", ROOT / "tools" / "agent_standin.py")):
        if script is None:
            outs[label] = None
            continue
        ws = tmp / f"standin-{label}"
        cfg = tmp / f"standin-{label}.json"
        cfg.write_text(json.dumps({"mcpServers": {"openphysics": {"command": str(ROOT / "openphysics-mcp"), "args": [
            "--embedded", "--workspace", str(ws), "--allow-read", str(ROOT / "samples"), "--allow-read", str(old / "samples")]}}}))
        env = dict(os.environ, OPENPHYSICS_PROMPT="build the calibration cantilever and tell me the tip deflection",
                   OPENPHYSICS_MCP_CONFIG=str(cfg))
        p = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, env=env, timeout=600)
        outs[label] = (p.returncode, p.stdout.splitlines())
    RESULTS["P5a"] = outs
    check(outs.get("before") is not None and outs.get("before") == outs.get("after") and outs["after"][0] == 0,
          f"P5a agent_standin.py: every transcript line identical, exit 0 ({outs.get('after')})")

    # P5b: coldgas_nozzle.py --stages design
    cg_old = at_rev(rev, "tools/pipeline/coldgas_nozzle.py", ROOT / "build" / f"coldgas_nozzle_{rev}.py")
    runs = {}
    for label, script in (("before", cg_old), ("after", ROOT / "tools" / "pipeline" / "coldgas_nozzle.py")):
        run = tmp / f"coldgas-{label}"
        if script is None:
            continue
        # the old copy runs from build/, so its ROOT (parent.parent.parent of the file) would be wrong: it is placed
        # where it was, beside the new one, under another name
        dst = ROOT / "tools" / "pipeline" / f"coldgas_nozzle_{label}_check.py"
        shutil.copy(script, dst)
        try:
            p = subprocess.run([sys.executable, str(dst), "--brief", str(ROOT / "examples" / "pipeline" / "coldgas_brief.json"),
                                "--run", str(run), "--stages", "design"], capture_output=True, text=True, timeout=900)
        finally:
            dst.unlink()
        logs = sorted(run.glob("pipeline-*.log"))
        lines = [re.sub(r" in \d+\.\d s$", " in S s", ln[9:]) for ln in logs[0].read_text().splitlines()] if logs else []
        state = json.loads((run / "state.json").read_text()) if (run / "state.json").is_file() else {}
        folder = Path(state.get("campaign_folder", ""))
        events = [(json.loads(x).get("tool"), json.loads(x).get("ok")) for x in (folder / "events.jsonl").read_text().splitlines()] \
            if (folder / "events.jsonl").is_file() else []
        runs[label] = {"exit": p.returncode, "lines": lines, "state": {k: v for k, v in state.items() if k not in ("campaign", "campaign_folder")},
                       "keys": sorted(state), "events": events, "stderr": p.stderr[-800:]}
    if cg_old:
        cg_old.unlink()
    b, a = runs.get("before"), runs.get("after")
    RESULTS["P5b"] = {k: {"exit": v["exit"], "lines": len(v["lines"]), "events": len(v["events"])} for k, v in runs.items()}
    check(b and a and b["exit"] == 0 and a["exit"] == 0, f"P5b both design stages ran ({b and b['exit']}, {a and a['exit']}; "
                                                          f"{(a or {}).get('stderr', '')[-300:]})")
    if b and a:
        check(b["lines"] == a["lines"], "P5b the same log lines apart from the clock and the seconds"
              + "".join(f"\n      - {x}\n      + {y}" for x, y in zip(b["lines"], a["lines"]) if x != y)[:1500])
        check(b["keys"] == a["keys"] and b["state"] == a["state"], f"P5b the same state.json keys and values but the campaign's ({b['keys']})")
        check(b["events"] == a["events"] and b["events"], f"P5b the same (tool, ok) events ({a['events']})")

    # P2b: labread's command line on a .lab result
    lab = tmp / "orbit.lab"
    labrun = ROOT / "build" / "labrun"
    lr_old = at_rev(rev, "tools/labread.py", old / "tools" / "labread.py")
    if check(labrun.is_file() and lr_old is not None, "build/labrun and the old labread.py are there (P2b)"):
        subprocess.run([str(labrun), str(ROOT / "examples" / "lab" / "apophis_flyby.json"), str(lab), "--quiet"],
                       capture_output=True, timeout=300)
        o1 = subprocess.run([sys.executable, str(lr_old), str(lab)], capture_output=True, text=True).stdout
        o2 = subprocess.run([sys.executable, str(ROOT / "tools" / "labread.py"), str(lab)], capture_output=True, text=True).stdout
        import labread
        from openphysicsai import readers
        check(o1 == o2 and o1.strip() != "", f"P2b labread.py prints the same lines ({len(o1.splitlines())} lines)")
        check(labread.LabFile is readers.LabFile and labread.Part is readers.Part, "P2b labread.LabFile is openphysicsai.readers.LabFile")


def main():
    args = sys.argv[1:]
    keep = "--keep" in args
    rev = args[args.index("--ports") + 1] if "--ports" in args else None
    tmp = Path(tempfile.mkdtemp(prefix="openphysics-pyclient-"))
    t0 = time.time()
    try:
        fake_checks(tmp)
        if "--fake-only" not in args:
            engine_checks(tmp, keep)
        if rev:
            ports_checks(tmp, rev)
    finally:
        out = ROOT / "build" / "pyclienttest.json"
        if out.parent.is_dir():
            out.write_text(json.dumps(dict(RESULTS, passed=PASS, failed=FAIL, skipped=SKIPPED, python=sys.version.split()[0],
                                           seconds=round(time.time() - t0, 1)), indent=1, default=str))
        if keep:
            print(f"kept {tmp}")
        else:
            shutil.rmtree(tmp, ignore_errors=True)
    print(f"\n{'PYTHON CLIENT TESTS FAILED' if FAIL else 'ALL PYTHON CLIENT TESTS PASSED'}: {PASS} passed, {FAIL} failed"
          + (f", {len(SKIPPED)} skipped ({'; '.join(SKIPPED)})" if SKIPPED else "") + f" in {time.time() - t0:.1f} s")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
