#!/usr/bin/env python3
"""mcptest.py - protocol-level tests of openphysics-mcp over stdio.

The client is written independently with the Python standard library (it does not reuse the C JSON code), so it
checks the server against the MCP 2025-11-25 specification from the outside. Since 2026-11-07 it lives in the Python
package python/openphysicsai (session.py, docs/python.md), unchanged, and Client below is its name here. It is a protocol test, NOT a
test with a real AI client; see docs/mcp-clients.md for the real-client integration check.

Run from the repository root after `make am`:
    python3 tools/mcptest.py
"""
import json
import os
import shutil
import signal
import struct
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# OPENPHYSICS_BIN (NAVIER_BIN before the rename of 2026-10-21) selects another folder of binaries (an installed release:
# <release>/bin); default: the repository root
_bin = os.environ.get("OPENPHYSICS_BIN") or os.environ.get("NAVIER_BIN")
BIN = Path(_bin) if _bin else ROOT
MCP = BIN / "openphysics-mcp"
SERVER = BIN / "openphysics-server"
CTL = BIN / "openphysics-ctl"

PASS = 0
FAIL = 0


def check(cond, what):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print(f"  FAIL: {what}")


def box_stl(path, sx, sy, sz):
    """binary STL of an axis-aligned box with outward counter-clockwise faces"""
    p = [(x, y, z) for z in (0, sz) for y in (0, sy) for x in (0, sx)]
    quads = [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)]
    tris = []
    for a, b, c, d in quads:
        tris.append((p[a], p[b], p[c]))
        tris.append((p[a], p[c], p[d]))
    with open(path, "wb") as f:
        f.write(b"box for mcptest".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for t in tris:
            f.write(struct.pack("<3f", 0, 0, 0))
            for v in t:
                f.write(struct.pack("<3f", *v))
            f.write(b"\0\0")


# The client, and the limit on each response that stretches on a busy machine (GOALS.md G16, 2026-10-08), live in the
# Python package since 2026-11-07 (python/openphysicsai/session.py, docs/python.md): this file's Client grew into it, with
# its behaviour unchanged, and keeps its name here for the scripts that import it.
sys.path.insert(0, str(ROOT / "python"))
from openphysicsai.session import BUSY_MAX, StdioSession, busy_factor  # noqa: E402


class Client(StdioSession):
    """openphysics-mcp ($OPENPHYSICS_BIN, else this checkout) with the arguments given, over stdio; request() returns
    the JSON-RPC answer as it came. The protocol checks below use it, and so do 53 scripts of the repository."""
    label = "mcptest"
    client_name, client_version = "mcptest", "1.0"

    def __init__(self, args, env=None):
        super().__init__([str(MCP)] + list(args), env=env)


def structured(resp):
    return resp["result"].get("structuredContent")


def list_all(c):
    """every page of tools/list"""
    tools, cursor = [], None
    while True:
        r = c.request("tools/list", {"cursor": cursor} if cursor else None)
        tools += r["result"]["tools"]
        cursor = r["result"].get("nextCursor")
        if not cursor:
            return tools


def declared_siblings():
    """the operations that declare "served": {"same_as": SIBLING} in the two schema files (docs/mcp-clients.md K2)"""
    out = {}
    for f in ("src/ctl/ops_schema.json", "src/mech/mech_ops_schema.json"):
        for o in json.loads((ROOT / f).read_text())["operations"]:
            if "served" in o:
                out[o["name"]] = o["served"]["same_as"]
    return out


def ctl_raw(sock, method, params=None):
    """one request on the control socket, the answer as parsed JSON"""
    import socket as _socket
    s = _socket.socket(_socket.AF_UNIX, _socket.SOCK_STREAM)
    s.connect(str(sock))
    msg = {"jsonrpc": "2.0", "id": 1, "method": method}
    if params is not None:
        msg["params"] = params
    s.sendall((json.dumps(msg) + "\n").encode())
    buf = b""
    while not buf.endswith(b"\n"):
        chunk = s.recv(1 << 20)
        if not chunk:
            break
        buf += chunk
    s.close()
    return json.loads(buf)


def close(a, b, tol=1e-9):
    return isinstance(a, list) and len(a) == len(b) and all(abs(x - y) <= tol for x, y in zip(a, b))


def main():
    if not MCP.exists():
        print("openphysics-mcp not built (run: make am)")
        return 2
    tmp = Path(tempfile.mkdtemp(prefix="nvmcp"))
    ws = tmp / "ws"
    stl = tmp / "block.stl"
    box_stl(stl, 30.0, 20.0, 10.0)
    common = ["--workspace", str(ws), "--allow-read", str(tmp)]

    print("== the client's limit on a busy machine")
    def late_server(delay):
        """a stand-in for the server that answers one line after delay seconds"""
        c = Client.__new__(Client)
        c.proc = subprocess.Popen([sys.executable, "-c", f"import sys, time; time.sleep({delay}); print('{{}}', flush=True); time.sleep(30)"],
                                  stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        c.next_id, c.buf, c.all_lines = 1, b"", []
        return c
    for busy, accepted in ((1.0, False), (10.0, True)):
        c = late_server(1.0)
        c.busy = lambda b=busy: b
        t0, got = time.time(), None
        try:
            got = c.recv(timeout=0.4)
        except TimeoutError:
            pass
        waited = time.time() - t0
        c.proc.kill(), c.proc.wait()
        if accepted:
            check(got == {} and waited >= 0.4, f"a response 1 s late is accepted against a 0.4 s limit on a machine ten times "
                                               f"oversubscribed ({got}, {waited:.2f} s)")
        else:
            check(got is None and waited >= 0.4, f"with a core to spare the same response times out at the 0.4 s limit ({waited:.2f} s)")
    check(1.0 <= busy_factor() <= BUSY_MAX, f"this machine's busy factor is between 1 and {BUSY_MAX:g} ({busy_factor():.2f})")

    print("== lifecycle and negotiation")
    c = Client(["--embedded"] + common)
    r = c.request("tools/list")
    check("error" in r, "tools/list before initialize is refused")
    r = c.request("ping")
    check(r.get("result") == {}, "ping is allowed before initialization")
    r = c.initialize("2025-11-25")
    res = r.get("result", {})
    check(res.get("protocolVersion") == "2025-11-25", "latest version echoed")
    check("tools" in res.get("capabilities", {}), "tools capability declared")
    check(res.get("serverInfo", {}).get("name") == "openphysics" and "title" in res["serverInfo"], "serverInfo with title")
    check(isinstance(res.get("instructions"), str) and "units" in res["instructions"], "instructions explain units")
    r = c.request("initialize", {"protocolVersion": "2025-11-25", "capabilities": {}, "clientInfo": {"name": "x", "version": "1"}})
    check("error" in r, "second initialize refused")

    print("== tool discovery")
    r = c.request("tools/list")
    tools = r["result"]["tools"]
    names = {t["name"] for t in tools}
    check({"capabilities_get", "project_create", "geometry_import", "geometry_place", "geometry_diagnostics"} <= names, "expected tools listed")
    for t in tools:
        schema = t.get("inputSchema", {})
        check(schema.get("type") == "object", f"{t['name']}: inputSchema is an object schema")
        check("$ref" not in json.dumps(schema), f"{t['name']}: schema self-contained")
        check(isinstance(t.get("annotations", {}).get("readOnlyHint"), bool), f"{t['name']}: readOnlyHint")
        # Acceptance declared before this change's first run: every advertised tool
        # has explicit impact hints and a schema for its structured result envelope.
        check(all(isinstance(t.get("annotations", {}).get(k), bool) for k in
                  ("destructiveHint", "idempotentHint", "openWorldHint")), f"{t['name']}: explicit impact hints")
        check(t.get("outputSchema", {}).get("type") == "object" and
              "ok" in t["outputSchema"].get("required", []), f"{t['name']}: result envelope schema")
        check(1 <= len(t["name"]) <= 128 and all(ch.isalnum() or ch in "_-." for ch in t["name"]), f"{t['name']}: valid tool name")
    gi = next(t for t in tools if t["name"] == "geometry_import")
    check("units" in gi["inputSchema"].get("required", []), "geometry_import requires units")
    check(gi["annotations"]["readOnlyHint"] is False, "geometry_import is not read-only")
    r = c.request("tools/list", {"cursor": "bogus"})
    check(r.get("error", {}).get("code") == -32602, "invalid cursor rejected")

    print("== protocol errors")
    c.send_raw(b"{not json\n")
    r = c.recv()
    check(r.get("error", {}).get("code") == -32700 and r.get("id") is None, "parse error -32700 with null id")
    r = c.request("no/such/method")
    check(r.get("error", {}).get("code") == -32601, "unknown method -32601")
    r = c.call("no_such_tool", {})
    check(r.get("error", {}).get("code") == -32602, "unknown tool is a protocol error")
    r = c.request("tools/call", {"name": "capabilities_get", "arguments": [1, 2]})
    check(r.get("error", {}).get("code") == -32602, "non-object arguments rejected")
    c.send([{"jsonrpc": "2.0", "id": 99, "method": "ping"}])
    r = c.recv()
    check(r.get("error", {}).get("code") == -32600, "batches refused for 2025-11-25")
    c.send_raw(b"\n")  # blank lines are ignored
    r = c.request("ping")
    check(r.get("result") == {}, "session usable after errors")

    print("== tool execution")
    r = c.call("capabilities_get", {})
    res = r["result"]
    check(res["isError"] is False and structured(r)["ok"] is True, "capabilities_get succeeds")
    check(json.loads(res["content"][0]["text"])["ok"] is True, "text content mirrors structured content")
    check(len(structured(r)["value"]["model_limitations"]) > 0, "limitations reported")
    analyses = {a["name"]: a for a in structured(r)["value"]["analyses"]}
    check(analyses["fff_print"]["status"] == "available" and analyses["fff_print"]["operation"] == "mech_print_run",
          "capabilities expose the implemented FDM operation")
    check(analyses["lpbf_build"]["status"] == "available" and "inherent strain" in analyses["lpbf_build"]["physics"],
          "capabilities expose LPBF with its actual model scope")
    r = c.call("geometry_import", {"path": str(stl)})
    res = r["result"]
    check(res["isError"] is True and "units" in res["content"][0]["text"], "input validation is a tool execution error mentioning units")
    r = c.call("project_create", {"name": "mcp_demo", "idempotency_key": "create-1"})
    check(r["result"]["isError"] is False, "project_create")
    rev = structured(r)["revision"]
    r = c.call("project_create", {"name": "mcp_demo", "idempotency_key": "create-1"})
    check(structured(r).get("replayed") is True and structured(r)["revision"] == rev, "idempotent retry replayed")
    r = c.call("geometry_import", {"path": str(stl), "units": "mm"})
    sc = structured(r)
    check(r["result"]["isError"] is False and sc["value"]["body"]["closed_solid"] is True, "geometry_import succeeds")
    check(sc["value"]["body"]["size_mm"] == [30, 20, 10], f"size {sc['value']['body']['size_mm']}")
    rev = sc["revision"]
    r = c.call("geometry_place", {"body": "block", "up_axis": "+X", "expected_revision": rev - 1})
    check(r["result"]["isError"] is True and structured(r)["error"]["code"] == "REVISION_CONFLICT", "stale revision conflict")
    r = c.call("geometry_place", {"body": "block", "up_axis": "+X", "rotate_z": "90 deg", "expected_revision": rev})
    sc = structured(r)
    check(r["result"]["isError"] is False and sc["value"]["body"]["size_mm"] == [20, 10, 30], f"placement size {sc['value']['body']['size_mm'] if sc.get('value') else sc}")
    r = c.call("geometry_diagnostics", {"body": "block"})
    wt = structured(r)["value"]["diagnostics"]["checks"]["wall_thickness"]
    check(abs(wt["min_mm"] - 10.0) < 1e-6, f"min wall thickness {wt['min_mm']}")
    r = c.call("project_save", {})
    check(r["result"]["isError"] is False, "project_save")
    project_dir = ws / "mcp_demo"
    check((project_dir / "project.json").exists(), "project.json on disk")

    # Compact schemas (docs/mcp-clients.md, "Compact schemas"), criteria K2, K4 and K5, written 2026-11-07 before the
    # first run of the change. K2: a declared operation keeps every top-level key, required and additionalProperties; each
    # key it serves differently is {type (the full one's), description "as in SIBLING"} where the sibling's full key is
    # byte for byte its own, and its description names the sibling; an undeclared operation is served as its full schema.
    # K4: the refusals of setup_validate and lpbf_compensate carry the sibling's issue text. K5: engine_op under --lean
    # gives the full schema, as --full-schemas serves it.
    print("== compact schemas: a key shared with a sibling is served once")
    declared = declared_siblings()
    check({"setup_validate": "analysis_run", "study_run": "study_check", "lpbf_compensate": "lpbf_build_run",
           "lpbf_supports_generate": "lpbf_build_run", "lpbf_calibrate": "lpbf_build_run"}.items() <= declared.items(),
          f"K2: the declared siblings ({declared})")
    served = {t["name"]: t for t in list_all(c)}
    cf = Client(["--embedded", "--full-schemas"] + common)
    cf.initialize()
    full = {t["name"]: t for t in list_all(cf)}
    cf.close()
    check(set(served) == set(full), f"K2: --full-schemas lists the same {len(full)} tools")
    same = [n for n in full if n not in declared and json.dumps(served[n]) == json.dumps(full[n])]
    check(len(same) == len(full) - len(declared), f"K2: every undeclared tool is served exactly as with --full-schemas ({len(same)} of {len(full) - len(declared)})")
    for n, sib in sorted(declared.items()):
        s, fs, ss = served[n]["inputSchema"], full[n]["inputSchema"], full[sib]["inputSchema"].get("properties", {})
        check(list(s["properties"]) == list(fs["properties"]) and s.get("required") == fs.get("required") and
              s.get("additionalProperties") == fs.get("additionalProperties"), f"K2: {n} keeps its {len(fs['properties'])} keys, required and additionalProperties")
        stubs = [k for k, v in s["properties"].items() if json.dumps(v) != json.dumps(fs["properties"][k])]
        bad = [k for k in stubs if set(s["properties"][k]) - {"type", "description"} or s["properties"][k]["description"] != f"as in {sib}" or
               s["properties"][k].get("type") != fs["properties"][k].get("type") or json.dumps(ss.get(k)) != json.dumps(fs["properties"][k])]
        check(stubs and not bad, f"K2: {n} serves {len(stubs)} keys as in {sib}, each the sibling's own byte for byte ({bad or 'all'})")
        check(served[n]["description"].startswith(full[n]["description"]) and f'"as in {sib}"' in served[n]["description"][len(full[n]["description"]):],
              f"K2: {n}'s description names {sib}")
    for name, sib, args, word in (("setup_validate", "analysis_run", {"analysys": "static_structural"}, "analysys"),
                                  ("lpbf_compensate", "lpbf_build_run", {"supports": {"rule": "no_such_rule"}}, "no_such_rule")):
        e1, e2 = structured(c.call(name, args))["error"], structured(c.call(sib, args))["error"]
        check(e1["code"] == e2["code"] == "INVALID_PARAMS" and word in e1["message"] and e1["message"] == e2["message"].replace(sib, name, 1),
              f"K4: {name} refuses {json.dumps(args)} with {sib}'s issue text ({e1['message']})")
    cl = Client(["--embedded", "--lean"] + common)
    cl.initialize()
    ops = structured(cl.call("engine_ops", {"match": "lpbf"}))["value"]["operations"]
    check({"lpbf_build_run", "lpbf_compensate"} <= {o["name"] for o in ops}, "K5: engine_ops finds the LPBF operations")
    for n in ("setup_validate", "lpbf_compensate", "study_run"):
        v = structured(cl.call("engine_op", {"name": n}))["value"]
        check(json.dumps(v["input_schema"]) == json.dumps(full[n]["inputSchema"]) and v["description"] == full[n]["description"],
              f"K5: engine_op {n} gives the full schema ({len(json.dumps(v['input_schema']))} characters)")
    e = structured(cl.call("engine_call", {"name": "setup_validate", "arguments": {"analysys": "static_structural"}}))["error"]
    check(e["code"] == "INVALID_PARAMS" and "analysys" in e["message"], f"K5: engine_call validates against the full grammar ({e['message']})")
    cl.close()

    print("== stdout purity and shutdown")
    for line in c.all_lines:
        obj = json.loads(line)
        check(obj.get("jsonrpc") == "2.0" and ("result" in obj or "error" in obj), "every stdout line is a JSON-RPC response")
    code, err = c.close()
    check(code == 0, f"clean exit on stdin EOF (code {code})")
    check("embedded engine" in err, "logs go to stderr")

    print("== older protocol revisions")
    c = Client(["--embedded"] + common)
    r = c.initialize("2024-11-05")
    check(r["result"]["protocolVersion"] == "2024-11-05", "2024-11-05 negotiated")
    r = c.request("tools/list")
    t0 = r["result"]["tools"][0]
    check("title" not in t0 and "annotations" not in t0, "no fields newer than 2024-11-05")
    r = c.call("capabilities_get", {})
    check("structuredContent" not in r["result"], "no structuredContent for 2024-11-05")
    c.send([{"jsonrpc": "2.0", "id": 50, "method": "ping"}, {"jsonrpc": "2.0", "id": 51, "method": "ping"}])
    r = c.recv()
    check(isinstance(r, list) and [m["id"] for m in r] == [50, 51], "batch answered for 2024-11-05")
    c.close()
    c = Client(["--embedded"] + common)
    r = c.initialize("1999-01-01")
    check(r["result"]["protocolVersion"] == "2025-11-25", "unsupported version answered with the latest supported")
    c.close()

    print("== bridge mode: jobs and projects outlive the MCP client")
    sock = tmp / "run" / "ctl.sock"
    ready = tmp / "ready"
    srv = subprocess.Popen([str(SERVER), "--socket", str(sock), "--ready-file", str(ready)] + common,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    for _ in range(100):
        if ready.exists():
            break
        time.sleep(0.05)
    check(ready.exists(), "openphysics-server ready")
    # K7 (docs/mcp-clients.md, "Compact schemas", written 2026-11-07 before the first run): through the server the bridge
    # lists the served schemas the embedded engine lists, and with --full-schemas the full ones; ops.list gives the full
    # schemas without parameters and the served ones with {"schemas": "served"}
    for extra, want, label in (([], served, "served"), (["--full-schemas"], full, "full")):
        cb = Client(["--connect", str(sock)] + extra)
        cb.initialize()
        got = {t["name"]: t for t in list_all(cb)}
        cb.close()
        check(got.keys() == want.keys() and all(json.dumps(got[n]) == json.dumps(want[n]) for n in want),
              f"K7: the bridge lists the {label} schemas, as the embedded engine does ({len(got)} tools)")
    for params, want, label in ((None, full, "full"), ({"schemas": "served"}, served, "served")):
        r = ctl_raw(sock, "ops.list", params)
        got = {o["name"]: o for o in r["result"]["operations"]}
        check(all(json.dumps(o["input_schema"]) == json.dumps(want[n]["inputSchema"]) and o["description"] == want[n]["description"]
                  for n, o in got.items()) and set(got) == {n for n in want if not n.startswith("campaign_")},
              f"K7: ops.list {params} gives the {label} schemas ({len(got)} operations)")
    for bad in ("some", 1, True, None, {}):
        r = ctl_raw(sock, "ops.list", {"schemas": bad})
        check(r.get("error", {}).get("code") == -32602,
              f"K7: ops.list refuses schemas {json.dumps(bad)}, which is neither \"full\" nor \"served\" ({r.get('error')})")
    c = Client(["--connect", str(sock)])
    c.initialize()
    r = c.call("project_create", {"name": "bridged"})
    check(r["result"]["isError"] is False, "project created through the bridge")
    r = c.call("geometry_import", {"path": str(stl), "units": "mm", "name": "part"})
    check(r["result"]["isError"] is False, "geometry imported through the bridge")
    r = c.call("geometry_import", {"path": str(stl)})
    check(r["result"]["isError"] is True and structured(r)["error"]["code"] == "INVALID_PARAMS", "errors cross the bridge with their codes")
    code, err = c.close()
    check(code == 0 and "bridging" in err, "bridge client exits cleanly")
    out = subprocess.run([str(CTL), "--socket", str(sock), "call", "project_inspect", '{"sections":["bodies"]}'],
                         capture_output=True, text=True, timeout=20)
    check(out.returncode == 0 and '"part"' in out.stdout, "server still holds the project after the MCP client left")
    srv.send_signal(signal.SIGTERM)
    try:
        code = srv.wait(timeout=10)
    except subprocess.TimeoutExpired:
        srv.kill()
        code = None
    check(code == 0, f"openphysics-server stops cleanly on SIGTERM (code {code})")
    check(not sock.exists(), "socket removed at shutdown")

    shutil.rmtree(tmp, ignore_errors=True)
    print(f"\n{'MCP PROTOCOL TESTS FAILED' if FAIL else 'ALL MCP PROTOCOL TESTS PASSED'}: {PASS} passed, {FAIL} failed")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
