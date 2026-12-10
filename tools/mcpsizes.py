#!/usr/bin/env python3
"""mcpsizes.py - how large openphysics-mcp's tool definitions are, per profile (docs/mcp-clients.md, "Compact schemas").

For each profile it starts the server (embedded, a temporary workspace), lists every tool page and prints:
  tools        the number of tools listed
  list_chars   the characters of the tools/list response lines, as tools/campaigntest.py P1 counts them (every field:
               name, title, description, inputSchema, outputSchema, annotations, the JSON-RPC envelope)
  model_chars  the characters a model is shown: name, description and inputSchema of each tool, each serialised as compact
               JSON ({"name":...,"description":...,"inputSchema":...}); outputSchema, annotations and title are left out,
               since clients do not put them in the model's context
Profiles: default (no --lab), lab (--lab), lean (--lab --lean), design (--lab --profile design); with --full-schemas
appended when asked (--full).

    python3 tools/mcpsizes.py [--bin DIR] [--json OUT.json] [--per-tool] [--full]

--bin selects the folder holding openphysics-mcp (default: the repository root, or OPENPHYSICS_BIN). --json writes the
figures, with each tool's own model characters, for a picture or a before/after comparison. Takes a few seconds.
"""
import argparse
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mcptest  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent

PROFILES = (("default", []), ("lab", ["--lab", str(ROOT)]), ("lean", ["--lab", str(ROOT), "--lean"]),
            ("design", ["--lab", str(ROOT), "--profile", "design"]))


def model_text(t):
    return json.dumps({"name": t["name"], "description": t.get("description", ""), "inputSchema": t.get("inputSchema", {})},
                      separators=(",", ":"), ensure_ascii=False)


def measure(mcp, extra, tmp):
    mcptest.MCP = mcp
    ws = Path(tmp) / "ws"
    ws.mkdir(exist_ok=True)
    args = ["--embedded", "--workspace", str(ws), "--lab-results", str(Path(tmp) / "labres"), "--campaigns", str(Path(tmp) / "camps")]
    c = mcptest.Client(args + extra)
    c.initialize()
    tools, chars, cursor = [], 0, None
    while True:
        r = c.request("tools/list", {"cursor": cursor} if cursor else None)
        chars += len(c.all_lines[-1].decode("utf-8"))
        tools += r["result"]["tools"]
        cursor = r["result"].get("nextCursor")
        if not cursor:
            break
    c.close()
    per = {t["name"]: len(model_text(t)) for t in tools}
    return {"tools": len(tools), "list_chars": chars, "model_chars": sum(per.values()), "per_tool": per}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--bin", default=os.environ.get("OPENPHYSICS_BIN") or str(ROOT))
    ap.add_argument("--json")
    ap.add_argument("--per-tool", action="store_true")
    ap.add_argument("--full", action="store_true", help="also measure each profile with --full-schemas")
    a = ap.parse_args()
    mcp = Path(a.bin) / "openphysics-mcp"
    if not mcp.exists():
        print(f"{mcp} not built (make openphysics-mcp)")
        return 2
    out = {"bin": str(mcp), "profiles": {}}
    tmp = tempfile.mkdtemp(prefix="opai-mcpsizes-")
    try:
        runs = list(PROFILES)
        if a.full:
            runs += [(k + "+full", v + ["--full-schemas"]) for k, v in PROFILES if k != "lean"]
        for label, extra in runs:
            m = measure(mcp, extra, tmp)
            out["profiles"][label] = m
            print(f"{label:14s} {m['tools']:4d} tools  tools/list {m['list_chars']:8d} characters  model-visible {m['model_chars']:8d}")
            if a.per_tool:
                for n, v in sorted(m["per_tool"].items(), key=lambda x: -x[1])[:15]:
                    print(f"    {n:28s} {v:7d}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
