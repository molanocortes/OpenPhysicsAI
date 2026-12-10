#!/usr/bin/env python3
"""pyclient_fake.py - a scripted MCP server over stdio for tools/pyclienttest.py (docs/python.md, criterion P1).

Every answer is written here, so the Python client's mapping of each kind of answer can be checked exactly: success,
a tool error, the envelope as text only, pictures, a JSON-RPC error, a crash, a late answer, a notification, jobs and
background runs. It lists five tools in two pages (four with --no-run-status); it answers the other scripted names too.
With --log PATH it appends every message it receives to PATH, one JSON line each.

Usage (by the test): python3 tools/pyclient_fake.py [--no-run-status] [--log PATH]
"""
import base64
import json
import os
import sys
import time

LISTED = [["echo", "job_status", "long_tool"], ["run_status", "image_tool"]]
FAIL_ERROR = {"code": "INVALID_PARAMS", "message": "geometry_import needs units", "hint": "pass units: mm",
              "details": {"key": "units", "allowed": ["mm", "m", "in"]}}
OK_ENVELOPE = {"ok": True, "revision": 3, "replayed": True, "value": {"x": 1, "label": "a"}}
IMAGE_NAMES = ["front.png", "side view"]
DISK_EARLIER = "run directory: the job ran in an earlier session or another process"     # src/ctl/runindex.c
DISK_ELSEWHERE = "run directory: the job is queued or running in another process"


def picture(k):
    """the bytes of scripted picture k (1, 2): a PNG signature and a run of bytes, different for each k"""
    return b"\x89PNG\r\n\x1a\n" + bytes((i * k + 7) % 256 for i in range(3000 + 500 * k))


def main():
    args = sys.argv[1:]
    listed = [[t for t in page if not ("--no-run-status" in args and t == "run_status")] for page in LISTED]
    log = args[args.index("--log") + 1] if "--log" in args else None
    counters = {}

    def out(obj):
        sys.stdout.write(json.dumps(obj, separators=(",", ":")) + "\n")
        sys.stdout.flush()

    def answer(rid, result):
        out({"jsonrpc": "2.0", "id": rid, "result": result})

    def tool(rid, sc, is_error=False, structured=True, extra=()):
        content = []
        if is_error:
            e = sc.get("error", {})
            content.append({"type": "text", "text": f"{e.get('code')}: {e.get('message')}\nHint: {e.get('hint')}"})
        content.append({"type": "text", "text": json.dumps(sc)})
        content += list(extra)
        r = {"content": content, "isError": is_error}
        if structured:
            r["structuredContent"] = sc
        answer(rid, r)

    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        msg = json.loads(line)
        if log:
            with open(log, "a") as f:
                f.write(json.dumps(msg) + "\n")
        rid, method, params = msg.get("id"), msg.get("method"), msg.get("params") or {}
        if rid is None:
            continue
        if method == "initialize":
            answer(rid, {"protocolVersion": params.get("protocolVersion", "2025-11-25"), "capabilities": {"tools": {}},
                         "serverInfo": {"name": "pyclient-fake", "version": "1"}})
        elif method == "tools/list":
            page = 1 if params.get("cursor") == "page-2" else 0
            r = {"tools": [{"name": n, "inputSchema": {"type": "object"}} for n in listed[page]]}
            if page == 0:
                r["nextCursor"] = "page-2"
            answer(rid, r)
        elif method == "tools/call":
            name, a = params.get("name"), params.get("arguments") or {}
            if name == "echo":
                tool(rid, {"ok": True, "revision": 7, "value": {"arguments": a}})
            elif name == "ok_tool":
                tool(rid, OK_ENVELOPE)
            elif name == "fail_tool":
                tool(rid, {"ok": False, "revision": 3, "error": FAIL_ERROR}, is_error=True)
            elif name == "text_ok":
                tool(rid, OK_ENVELOPE, structured=False)
            elif name == "text_fail":
                tool(rid, {"ok": False, "revision": 3, "error": FAIL_ERROR}, is_error=True, structured=False)
            elif name == "image_tool":
                items = [{"type": "image", "data": base64.b64encode(picture(k)).decode(), "mimeType": "image/png"} for k in (1, 2)]
                tool(rid, {"ok": True, "value": {"n": 2}, "images": [{"name": n, "mime_type": "image/png"} for n in IMAGE_NAMES]},
                     extra=items)
            elif name == "rpc_error":
                out({"jsonrpc": "2.0", "id": rid, "error": {"code": -32602, "message": "Invalid params: unknown tool rpc_error"}})
            elif name == "crash_tool":
                sys.stderr.write("fatal: scripted crash in crash_tool\n")
                sys.stderr.flush()
                os._exit(3)
            elif name == "slow_tool":
                time.sleep(3.0)
                tool(rid, {"ok": True, "value": {"slow": True}})
            elif name == "notify_tool":
                out({"jsonrpc": "2.0", "method": "notifications/message", "params": {"level": "info", "data": "working"}})
                tool(rid, {"ok": True, "value": {"after_notification": True}})
            elif name == "job_status":
                job = a.get("job_id")
                n = counters[job] = counters.get(job, 0) + 1
                script = {"job-ok": [{"state": "queued"}, {"state": "running", "progress": 0.5},
                                     {"state": "succeeded", "summary": {"results": {"tip_mm": -0.2}}}],
                          "job-fail": [{"state": "running", "progress": 0.1},
                                       {"state": "failed", "error": {"code": "SOLVER_FAILED", "message": "the matrix is singular"}}],
                          # jobs found in a run directory, answered at once as op_job_status answers them (P1k2)
                          "job-interrupted": [{"state": "interrupted", "source": DISK_EARLIER,
                                               "message": "the run did not finish: there are no results",
                                               "state_basis": "the record says running, but no live process holds the run directory"}],
                          "job-unknown": [{"state": "unknown", "source": DISK_EARLIER,
                                           "message": "the run did not finish: there are no results",
                                           "state_basis": "no job record and no summary.json"}],
                          "job-unreadable": [{"state": "unreadable", "source": DISK_EARLIER,
                                              "unreadable_reason": "job.json is damaged (not a JSON object)"}],
                          "job-elsewhere": [{"state": "running", "source": DISK_ELSEWHERE, "pid": 4242}],
                          # a state no engine reports today, and an answer without a state (P1k3)
                          "job-archived": [{"state": "archived", "message": "a state this client does not know"}],
                          "job-nostate": [{"progress": 1.0}]}
                if job not in script:
                    tool(rid, {"ok": False, "error": {"code": "NOT_FOUND", "message": f"no job {job}"}}, is_error=True)
                else:
                    st = dict(script[job][min(n, len(script[job])) - 1], job_id=job)
                    tool(rid, {"ok": True, "value": st})
            elif name == "long_tool":
                run = a.get("name", "")
                if "wait_seconds" in a:
                    tool(rid, {"ok": True, "value": {"running": True, "tool": "long_tool", "name": run,
                                                     "folder": f"/tmp/pyclient-fake/long_tool/{run}",
                                                     "log_path": f"/tmp/pyclient-fake/long_tool/{run}/background/record.log"}})
                else:
                    tool(rid, {"ok": True, "value": {"done": True, "name": run, "arguments": a}})
            elif name == "run_status":
                key = (a.get("tool"), a.get("name"))
                n = counters[key] = counters.get(key, 0) + 1
                time.sleep(min(float(a.get("wait_seconds", 0)), 0.3))
                if a.get("name") == "forever" or n < 2:
                    tool(rid, {"ok": True, "value": {"running": True, "tool": a.get("tool"), "name": a.get("name"),
                                                     "folder": f"/tmp/pyclient-fake/{a.get('tool')}/{a.get('name')}",
                                                     "log_path": "record.log"}})
                else:
                    tool(rid, {"ok": True, "value": {"done": True, "name": a.get("name"), "asked": a}})
            else:
                out({"jsonrpc": "2.0", "id": rid, "error": {"code": -32602, "message": f"Invalid params: unknown tool {name}"}})
        elif method == "ping":
            answer(rid, {})
        else:
            out({"jsonrpc": "2.0", "id": rid, "error": {"code": -32601, "message": f"Method not found: {method}"}})


if __name__ == "__main__":
    main()
