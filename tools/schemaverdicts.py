#!/usr/bin/env python3
"""schemaverdicts.py - proof that compact schemas changed no validation (docs/mcp-clients.md, "Compact schemas", K3,
and with --base-bin K4, K6 and K7).

Written for that package. Its default base, af54646, is a commit of the private development history: a clone of the
public repository, whose history starts again from one commit, passes --base-rev with a commit it has. Step 1 fails by
design whenever the base's operations, $defs or other top-level keys differ in more than "served"; --grammar-may-differ
reports those differences without failing, so that steps 2 and 3 can show, after any later change of the schema files,
which recorded requests change verdict or message (each difference fails and is listed). The top-level $comment is
the one key step 1 compares without failing: it prints whether it is identical and, when it is not, what changed. It
is an annotation that validation ignores (src/core/jschema.c) and that no answer serves (step 3 compares tools/list
and ops.list byte for byte); compact schemas extended the one in src/ctl/ops_schema.json by a sentence on "served".

1. The grammar: for both schema files, every operation's input and the $defs, parsed, equal those of an earlier commit
   (--base-rev, default af54646), the operations differ in nothing but their "served" key, and the other top-level
   keys are identical (reported, not checked, with --grammar-may-differ); the top-level $comment is compared and
   printed, never checked.
2. The verdicts: a corpus of requests (the request logs given with --log, written with OPENPHYSICS_REQUEST_LOG while
   test suites ran; examples/*/study.json as the definition of study_check and of study_run; the recorded studies of
   release/evaluation/independent/navier_studies, their request.json and resolved study.json as definitions again and
   every line of their operations.jsonl; and, labelled derived, every one of those requests to a sibling addressed
   again to each operation declared "as" it, so that the stand-ins meet real values) is validated by
   build/schemaverdicts (this tree's schema files) and build/schemaverdicts_base (the earlier commit's files, linked
   with the same code). For each
   request: the server's verdict and message are identical; the stand-alone full schema's verdict is identical; for an
   undeclared operation the served schema's verdict is identical; for a declared operation every request the earlier
   served schema accepted is accepted by the new one. Requests the server accepts and a served schema refuses, before
   or after, are counted and listed.
3. With --base-bin DIR (the earlier commit's openphysics-mcp and openphysics-server): tools/list of this tree's server
   with --full-schemas is byte for byte the earlier one's (default, --lab, design); two refused calls answer byte for
   byte the same (K4); the control socket's ops.list without parameters answers byte for byte the same (K7).

    python3 tools/schemaverdicts.py [--base-rev REV] [--grammar-may-differ] [--log FILE ...] [--base-bin DIR] [--out DIR]

Builds what it needs with make (-j2). Writes OUT/requests.jsonl, OUT/verdicts_new.jsonl, OUT/verdicts_base.jsonl and
OUT/verdicts_summary.json (per operation: requests, accepted, refused, identical), default OUT build/schema. Exit 1
when a criterion fails.
"""
import argparse
import json
import os
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import mcptest  # noqa: E402

FILES = ("src/ctl/ops_schema.json", "src/mech/mech_ops_schema.json")
FAIL = 0
COMMENTS = {}  # file: how its top-level $comment compares with the base's (written to the summary)


def check(cond, what):
    global FAIL
    print(("  ok    " if cond else "  FAIL  ") + what)
    FAIL += 0 if cond else 1


def note(cond, what):
    """a grammar check under --grammar-may-differ: printed, never failed"""
    print(("  ok    " if cond else "  DIFF  ") + what)


def git_show(rev, path):
    return subprocess.run(["git", "-C", str(ROOT), "show", f"{rev}:{path}"], capture_output=True, text=True, check=True).stdout


def comment_difference(f, old, new):
    """the top-level $comment: printed, never failed (an annotation that validation ignores and no answer serves)"""
    COMMENTS[f] = "identical" if old == new else {"base_characters": len(old) if isinstance(old, str) else None,
                                                     "characters": len(new) if isinstance(new, str) else None}
    if old == new:
        print(f"  ok    {f}: the top-level $comment is identical")
    elif isinstance(old, str) and isinstance(new, str) and new.startswith(old):
        print(f"  NOTE  {f}: the top-level $comment differs, not checked (an annotation: validation ignores it, no answer "
              f"serves it): the base's {len(old)} characters are kept and {len(new) - len(old)} added: {new[len(old):].strip()!r}")
    else:
        size = lambda c: f"{len(c)} characters" if isinstance(c, str) else "absent" if c is None else "not a string"
        print(f"  NOTE  {f}: the top-level $comment differs, not checked (an annotation: validation ignores it, no answer "
              f"serves it): {size(old)} in the base, {size(new)} here")


def grammar_identity(rev, may_differ=False):
    print(f"== the grammar against {rev}" + (" (differences reported, not failed)" if may_differ else ""))
    chk = note if may_differ else check
    declared = {}
    for f in FILES:
        old, new = json.loads(git_show(rev, f)), json.loads((ROOT / f).read_text())
        chk(old["$defs"] == new["$defs"], f"{f}: the $defs are identical ({len(new['$defs'])} definitions)")
        oo = {o["name"]: o for o in old["operations"]}
        no = {o["name"]: o for o in new["operations"]}
        chk(set(oo) == set(no), f"{f}: the same {len(no)} operations")
        same_input = [n for n in no if n in oo and oo[n]["input"] == no[n]["input"]]
        chk(len(same_input) == len(no), f"{f}: every operation's input is identical ({len(same_input)} of {len(no)})")
        other = [n for n in no if n in oo and {k: v for k, v in no[n].items() if k != "served"} != oo[n]]
        chk(not other, f"{f}: the operations differ in nothing but \"served\" ({other or 'none'})")
        for n, o in no.items():
            if "served" in o:
                declared[n] = o["served"]["same_as"]
        rest = {k for k in set(old) | set(new) if k not in ("$defs", "operations", "$comment") and old.get(k) != new.get(k)}
        chk(not rest, f"{f}: the other top-level keys are identical ({sorted(rest) or 'all'})")
        comment_difference(f, old.get("$comment"), new.get("$comment"))
    print(f"  declared: {', '.join(f'{k} as {v}' for k, v in sorted(declared.items()))}")
    return declared


def corpus(logs, out, declared):
    """the requests, each once (canonical JSON), with the count and the sources it came from"""
    seen, rows, sources = {}, [], Counter()
    broken = 0

    def add(op, params, src, has_params=True):
        req = {"op": op}
        if has_params:
            req["params"] = params
        key = json.dumps(req, sort_keys=True, separators=(",", ":"))
        sources[src] += 1
        if key in seen:
            rows[seen[key]]["n"] += 1
            rows[seen[key]]["src"].add(src)
            return
        seen[key] = len(rows)
        rows.append({"req": req, "n": 1, "src": {src}})

    for lg in logs:
        for line in Path(lg).read_text(errors="replace").splitlines():
            if not line.strip():
                continue
            try:
                r = json.loads(line)
                add(r["op"], r.get("params"), f"log:{Path(lg).name}", "params" in r)
            except (ValueError, KeyError, TypeError):
                broken += 1
    for st in sorted(ROOT.glob("examples/*/study.json")):
        d = json.loads(st.read_text())
        for op in ("study_check", "study_run"):
            add(op, {"definition": d}, f"example:{st.parent.name}")
    for st in sorted(ROOT.glob("release/evaluation/independent/navier_studies/*/*.json")):
        if st.name in ("request.json", "study.json"):  # a recorded study's request and its resolved definition
            d = json.loads(st.read_text())
            for op in ("study_check", "study_run"):
                add(op, {"definition": d}, f"study:{st.parent.name}/{st.name}")
    for j in sorted(ROOT.glob("release/evaluation/independent/navier_studies/*/operations.jsonl")):
        for line in j.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                add(r["operation"], r.get("params", {}), f"journal:{j.parent.name}")
    for r in list(rows):  # derived: a sibling's requests addressed to the operations served "as" it
        for op, sib in sorted(declared.items()):
            if r["req"]["op"] == sib:
                add(op, r["req"].get("params"), f"derived:{sib}->{op}", "params" in r["req"])
    with open(out, "w") as f:
        for r in rows:
            f.write(json.dumps(r["req"], separators=(",", ":"), ensure_ascii=False) + "\n")
    return rows, sources, broken


def build(base_rev):
    gen = ROOT / "build" / "gen"
    gen.mkdir(parents=True, exist_ok=True)
    for f, name in zip(FILES, ("base_ops_schema.json", "base_mech_ops_schema.json")):
        text = git_show(base_rev, f)
        p = gen / name
        if not p.exists() or p.read_text() != text:
            p.write_text(text)
    r = subprocess.run(["make", "-j2", "build/schemaverdicts", "build/schemaverdicts_base"], cwd=ROOT, capture_output=True, text=True)
    if r.returncode:
        print(r.stdout[-3000:], r.stderr[-3000:])
        sys.exit(2)


def run_harness(binary, reqs, out):
    with open(out, "w") as f:
        r = subprocess.run([str(binary), str(reqs)], stdout=f, stderr=subprocess.PIPE, text=True, timeout=1800)
    print(f"  {binary.name}: {r.stderr.strip()}")
    return [json.loads(line) for line in Path(out).read_text().splitlines()]


def compare(rows, new, base, declared):
    print("== the verdicts")
    check(len(new) == len(base) == len(rows), f"both programs answered every request ({len(rows)} distinct, {sum(r['n'] for r in rows)} in all)")
    check(not any(v.get("broken") for v in new + base), "no request line was broken")
    per = defaultdict(lambda: Counter())
    diff_grammar, diff_full, diff_served_undeclared, narrowed, srv_refuse_old, srv_refuse_new = [], [], [], [], [], []
    for i, (n, b) in enumerate(zip(new, base)):
        op = n.get("op", "?")
        c = per[op]
        c["requests"] += 1
        c["sent"] += rows[i]["n"]
        c["accepted" if n.get("grammar") == "ok" else "refused"] += 1
        if n.get("grammar") != b.get("grammar"):
            diff_grammar.append((op, b.get("grammar"), n.get("grammar")))
        else:
            c["identical"] += 1
        if n.get("full") != b.get("full"):
            diff_full.append((op, b.get("full"), n.get("full")))
        if op not in declared:
            if n.get("served") != b.get("served"):
                diff_served_undeclared.append((op, b.get("served"), n.get("served")))
        else:
            if b.get("served") == "ok" and n.get("served") != "ok":
                narrowed.append((op, n.get("served")))
            if n.get("grammar") != "ok" and n.get("served") == "ok":
                c["widened"] += 1
        if n.get("grammar") == "ok" and b.get("served") not in ("ok", None):
            srv_refuse_old.append((op, b.get("served")))
        if n.get("grammar") == "ok" and n.get("served") not in ("ok", None):
            srv_refuse_new.append((op, n.get("served")))
    check(not diff_grammar, f"the server's verdict and message are identical for every request ({len(rows) - len(diff_grammar)} of {len(rows)})")
    for d in diff_grammar[:5]:
        print("        ", d)
    check(not diff_full, f"the full stand-alone schema's verdict is identical for every request ({len(rows) - len(diff_full)} of {len(rows)})")
    und = sum(1 for n in new if n.get("op") not in declared)
    check(not diff_served_undeclared, f"undeclared operations: the served schema's verdict is identical ({und - len(diff_served_undeclared)} of {und})")
    dec = len(rows) - und
    check(not narrowed, f"declared operations: every request the earlier served schema accepted is accepted now ({dec} requests, {len(narrowed)} narrowed)")
    for d in narrowed[:5]:
        print("        ", d)
    print(f"  requests the server accepts but a served schema refuses: before {len(srv_refuse_old)}, after {len(srv_refuse_new)}")
    for op, msg in sorted(set(srv_refuse_new))[:8]:
        print(f"        {op}: {msg[:160]}")
    widened = sum(c["widened"] for c in per.values())
    print(f"  declared operations: requests the server refuses that the served schema now lets through (the server still refuses them): {widened}")
    return per, {"grammar_differences": len(diff_grammar), "full_differences": len(diff_full),
                 "served_differences_undeclared": len(diff_served_undeclared), "narrowed_declared": len(narrowed),
                 "server_accepts_served_refuses_before": len(srv_refuse_old), "server_accepts_served_refuses_after": len(srv_refuse_new),
                 "widened_declared": widened}


def tools_list_lines(mcp, args):
    mcptest.MCP = mcp
    c = mcptest.Client(args)
    c.initialize()
    lines, cursor = [], None
    while True:
        r = c.request("tools/list", {"cursor": cursor} if cursor else None)
        lines.append(c.all_lines[-1])
        cursor = r["result"].get("nextCursor")
        if not cursor:
            break
    c.close()
    return lines


def call_line(mcp, args, name, arguments):
    mcptest.MCP = mcp
    c = mcptest.Client(args)
    c.initialize()
    c.call(name, arguments)
    line = c.all_lines[-1]
    c.close()
    return line


def ops_list_line(server, tmp, tag, params=None):
    sock, ready = Path(tmp) / f"{tag}.sock", Path(tmp) / f"{tag}.ready"
    srv = subprocess.Popen([str(server), "--socket", str(sock), "--ready-file", str(ready), "--workspace", str(Path(tmp) / f"ws_{tag}")],
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    try:
        for _ in range(400):
            if ready.exists():
                break
            time.sleep(0.05)
        s = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
        s.connect(str(sock))
        msg = {"jsonrpc": "2.0", "id": 1, "method": "ops.list"}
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
        return buf
    finally:
        srv.send_signal(signal.SIGTERM)
        try:
            srv.wait(timeout=10)
        except subprocess.TimeoutExpired:
            srv.kill()


def against_binaries(base_bin):
    print(f"== the binaries against {base_bin}")
    new_mcp, base_mcp = ROOT / "openphysics-mcp", Path(base_bin) / "openphysics-mcp"
    tmp = tempfile.mkdtemp(prefix="opai-schemaverdicts-")
    out = {}
    try:
        ws = ["--embedded", "--workspace", str(Path(tmp) / "ws"), "--lab-results", str(Path(tmp) / "labres"), "--campaigns", str(Path(tmp) / "camps")]
        for label, extra in (("default", []), ("lab", ["--lab", str(ROOT)]), ("design", ["--lab", str(ROOT), "--profile", "design"])):
            a = tools_list_lines(base_mcp, ws + extra)
            b = tools_list_lines(new_mcp, ws + extra + ["--full-schemas"])
            out[f"K6_{label}"] = a == b
            check(a == b, f"K6: tools/list {label} with --full-schemas is byte for byte the base binary's ({sum(map(len, b))} bytes)")
        for name, args, sib in (("setup_validate", {"analysys": "static_structural"}, "analysis_run"),
                                ("lpbf_compensate", {"supports": {"rule": "no_such_rule"}}, "lpbf_build_run")):
            a, b = call_line(base_mcp, ws, name, args), call_line(new_mcp, ws, name, args)
            msg = json.loads(b)["result"]["structuredContent"]["error"]["message"]
            out[f"K4_{name}"] = a == b
            check(a == b and "INVALID_PARAMS" in b.decode(), f"K4: {name} {json.dumps(args)} answers byte for byte as before: {msg}")
        a, b = ops_list_line(Path(base_bin) / "openphysics-server", tmp, "base"), ops_list_line(ROOT / "openphysics-server", tmp, "new")
        out["K7_ops_list"] = a == b
        check(a == b and len(b) > 100000, f"K7: ops.list without parameters is byte for byte the base binary's ({len(b)} bytes)")
        c = ops_list_line(ROOT / "openphysics-server", tmp, "served", {"schemas": "served"})
        out["K7_ops_list_served_bytes"] = len(c)
        check(len(c) < len(b), f"K7: ops.list with schemas served is shorter ({len(c)} bytes)")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--base-rev", default="af54646")
    ap.add_argument("--grammar-may-differ", action="store_true",
                    help="report the grammar's differences from the base without failing (for a later change of the schema files)")
    ap.add_argument("--log", nargs="*", default=[])
    ap.add_argument("--base-bin")
    ap.add_argument("--out", default=str(ROOT / "build" / "schema"))
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    declared = grammar_identity(a.base_rev, a.grammar_may_differ)
    print("== the corpus")
    rows, sources, broken = corpus(a.log, out / "requests.jsonl", declared)
    for s, n in sorted(sources.items()):
        print(f"  {s:40s} {n:6d} requests")
    check(broken == 0, f"every log line is a request ({broken} broken)")
    print(f"  {sum(sources.values())} requests, {len(rows)} distinct, {len({r['req']['op'] for r in rows})} operations")
    build(a.base_rev)
    new = run_harness(ROOT / "build" / "schemaverdicts", out / "requests.jsonl", out / "verdicts_new.jsonl")
    base = run_harness(ROOT / "build" / "schemaverdicts_base", out / "requests.jsonl", out / "verdicts_base.jsonl")
    per, totals = compare(rows, new, base, declared)
    summary = {"base_rev": a.base_rev, "grammar_may_differ": a.grammar_may_differ, "declared": declared, "top_level_comment": COMMENTS, "sources": dict(sources), "distinct": len(rows),
               "requests": sum(r["n"] for r in rows), "totals": totals,
               "per_operation": {op: dict(c) for op, c in sorted(per.items())}}
    if a.base_bin:
        summary["binaries"] = against_binaries(a.base_bin)
    (out / "verdicts_summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")
    print(f"\n{'SCHEMA VERDICTS FAILED' if FAIL else 'SCHEMA VERDICTS IDENTICAL'}: {FAIL} failed; summary in {out / 'verdicts_summary.json'}")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
