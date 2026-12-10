#!/usr/bin/env python3
"""report.py - the visual report of a design campaign (docs/campaign.md): report.md with every stage in order, every
iteration, every call with its pictures and its numbers (units and verification states), the trade-off, convergence and
per-layer plots as SVG, the decision log, the verification states of the tools called (docs/map/states.json) and a
provenance table of every image and file with its SHA-256 recomputed from disk. Every number it prints carries a key
that tools/campaign/check.py resolves against the campaign. Standard library only; nothing is computed but counts,
sums and differences of the campaign's own values.

Usage: python3 tools/campaign/report.py CAMPAIGN_DIR [--out DIR] [--states docs/map/states.json] [--root NAME=DIR ...]
(--root: where this machine keeps a root that campaign.json's file_roots names, for a campaign moved from the machine that
recorded it)
"""
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (STAGES, STAGE_TITLE, Sources, claim_supported, effective_tool, families_of_tool, iteration_key,  # noqa: E402
                    json_span, keyed, load_campaign, load_states, parse_root_overrides, path_name, quoted, resolve_file, series_of,
                    sha256_file, tradeoffs, unit_suffix)
from svgplot import Plot  # noqa: E402

STATE_ORDER = ["implemented", "verified", "integrated", "mcp", "validated"]
CALL, NOTE, DUR = "call", "note", "duration_s"


def cnt(expr, src):
    return keyed(src.value("=" + expr), "=" + expr)


def rel(target, out):
    return os.path.relpath(target, out).replace(os.sep, "/")


def it_label(it):
    return "no iteration" if it is None else f"iteration {it}"


def main(argv):
    if len(argv) < 2 or argv[1].startswith("-"):
        print(__doc__)
        return 2
    folder = Path(argv[1]).resolve()
    out = Path(argv[argv.index("--out") + 1]).resolve() if "--out" in argv else folder / "report"
    states_path = argv[argv.index("--states") + 1] if "--states" in argv else None
    meta, events, problems = load_campaign(folder)
    reg = load_states(states_path)
    src = Sources(meta, events, folder)
    roots = parse_root_overrides(argv)
    (out / "plots").mkdir(parents=True, exist_ok=True)
    md = []
    w = md.append

    # ---- the brief -------------------------------------------------------------------------------------------------
    w("# " + (quoted(meta.get("title", ""), "c:title") if meta.get("title") else "A campaign"))
    w("")
    w(f"Campaign `{meta.get('id', '')}`, created `{meta.get('created_utc', '')}`, recorded by `{meta.get('tool_version', '')}`. "
      f"Made by `tools/campaign/report.py` from `events.jsonl`; every number below carries its source, checked by "
      f"`tools/campaign/check.py` (docs/campaign.md).")
    w("")
    if meta.get("brief"):
        w("> " + quoted(meta["brief"], "c:brief"))
        w("")

    # ---- summary ---------------------------------------------------------------------------------------------------
    w("## Summary")
    w("")
    w(f"{cnt(f'count(kind={CALL!r})', src)} tool calls, of which {cnt(f'count(kind={CALL!r}, ok=False)', src)} failed; "
      f"{cnt(f'count(kind={NOTE!r})', src)} notes; {cnt('iterations()', src)} iterations; "
      f"{cnt('images()', src)} pictures and {cnt('files()', src)} files; "
      f"{cnt(f'total({DUR!r})', src)} s spent in tool calls.")
    w("")
    w("| Stage | Calls | Failed | Notes | Iterations | Pictures | Numbers |")
    w("|---|---|---|---|---|---|---|")
    for st in STAGES:
        q = f"stage={st!r}"
        w(f"| {STAGE_TITLE[st]} | {cnt(f'count({q}, kind={CALL!r})', src)} | {cnt(f'count({q}, kind={CALL!r}, ok=False)', src)} "
          f"| {cnt(f'count({q}, kind={NOTE!r})', src)} | {cnt(f'iterations({q})', src)} "
          f"| {cnt(f'images({q})', src)} | {cnt(f'numbers({q})', src)} |")
    w("")

    # ---- every stage, every iteration, every event -----------------------------------------------------------------
    for st in STAGES:
        evs = [e for e in events if e.get("stage") == st]
        if not evs:
            if st in ("cad", "flow", "thermal", "structural", "print"):
                w(f"## {STAGE_TITLE[st]}")
                w("")
                w(f"No events: this campaign recorded nothing in the {st} stage.")
                w("")
            continue
        w(f"## {STAGE_TITLE[st]}")
        w("")
        its = sorted({e.get("iteration") for e in evs}, key=iteration_key)
        for it in its:
            w(f"### {it_label(it).capitalize()}")
            w("")
            for ev in sorted((e for e in evs if e.get("iteration") == it), key=lambda e: e.get("seq", 0)):
                event_md(ev, w, folder, out, reg, src.by_seq)
    # ---- plots -----------------------------------------------------------------------------------------------------
    plots_md(events, src, w, out)

    # ---- decision log ----------------------------------------------------------------------------------------------
    w("## Decision log")
    w("")
    notes = [e for e in events if e.get("kind") == "note"]
    if not notes:
        w("No notes were recorded.")
    else:
        w("| Event | Stage | Iteration | Decision | Note |")
        w("|---|---|---|---|---|")
        for e in notes:
            s = e["seq"]
            itc = keyed(e["iteration"], f"e{s}:iteration") if e.get("iteration") is not None else "none"
            dec = quoted(e["decision"], f"e{s}:decision") if e.get("decision") else ""
            txt = quoted(e["text"], f"e{s}:text") if e.get("text") else ""
            w(f"| `#{s}` | {STAGE_TITLE.get(e.get('stage'), '?')} | {itc} | {dec} | {txt} |")
    w("")

    # ---- verification states ---------------------------------------------------------------------------------------
    states_md(events, src, reg, w)

    # ---- provenance ------------------------------------------------------------------------------------------------
    w("## Provenance")
    w("")
    w("Every picture and file the campaign names, with the SHA-256 the recorder wrote and the one recomputed now from "
      "the file on disk.")
    w("")
    w("| Event | Kind | Path | SHA-256 recorded | On disk |")
    w("|---|---|---|---|---|")
    for e in events:
        for kind in ("images", "files"):
            for f in e.get(kind) or []:
                p = resolve_file(folder, meta, f, roots)
                if p is None or not p.exists():
                    state = "missing"
                else:
                    state = "matches" if sha256_file(p) == f.get("sha256") else "**differs**"
                where = f.get("path") if not f.get("root") else f"{f['root']}:{f.get('path')}"
                w(f"| `#{e['seq']}` | {kind[:-1]} | `{where}` | `{f.get('sha256')}` | {state} |")
    w("")
    if problems:
        w("## Departures from the format")
        w("")
        w("```")
        md.extend(problems)
        w("```")
        w("")
    (out / "report.md").write_text("\n".join(md) + "\n")
    print(f"report: {out / 'report.md'} ({len(events)} events, {len(problems)} format problems)")
    return 0


def event_md(ev, w, folder, out, reg, by_seq):
    s = ev["seq"]
    if ev.get("kind") == "call":
        outcome = "ok" if ev.get("ok") else "**failed**"
        dur = keyed(ev["duration_s"], f"e{s}:duration_s") if "duration_s" in ev else "?"
        w(f"#### `#{s}` {ev.get('tool')}: {outcome}, {dur} s")
    else:
        w(f"#### `#{s}` note")
    w("")
    if ev.get("kind") == "call":
        w("Arguments: " + json_span(ev.get("args", {}), f"e{s}:args"))
        w("")
        err = (ev.get("result") or {}).get("error")
        if not ev.get("ok") and err is not None:
            w("Error: " + json_span(err, f"e{s}:result.error"))
            w("")
    if ev.get("text"):
        w("> " + quoted(ev["text"], f"e{s}:text"))
        w("")
    if ev.get("decision"):
        w("Decision: **" + quoted(ev["decision"], f"e{s}:decision") + "**")
        w("")
    nums = ev.get("numbers") or {}
    if nums:
        w("| Number | Value | Unit | State |")
        w("|---|---|---|---|")
        for name, n in nums.items():
            base = f"e{s}:numbers{path_name(name)}"
            state = n.get("state", "?")
            tool = effective_tool(ev, n, by_seq)
            flag = "" if claim_supported(reg, tool, state) else " (above what states.json records for this tool)"
            if tool != ev.get("tool"):
                at = f" in event `#{n['source_seq']}`" if isinstance(n.get("source_seq"), int) else ""
                flag = f" (made by `{tool}`{at})" + flag
            w(f"| `{name}` | {keyed(n.get('value'), base + '.value')} | {quoted(n.get('unit', ''), base + '.unit')} "
              f"| {state}{flag} |")
        w("")
    for k, im in enumerate(ev.get("images") or []):
        w(f"![{ev.get('tool') or 'note'} picture]({rel(folder / im['path'], out)})")
        w("")
        w("*" + quoted(im.get("caption", ""), f"e{s}:images[{k}].caption") + "*")
        w("")
    for f in ev.get("files") or []:
        w(f"File: `{f.get('path')}`" + (f" (relative to the root `{f['root']}`)" if f.get("root") else ""))
        w("")


def plots_md(events, src, w, out):
    trade = tradeoffs(events)
    changing = {n: rows for n, rows in trade.items() if len({r[1] for r in rows}) > 1}
    w("## Trade-offs between iterations")
    w("")
    if not trade:
        w("No number has values in two or more iterations.")
        w("")
    else:
        w("The last value of each number in each iteration; the change is the last iteration's value less the first's.")
        w("")
        its = sorted({r[0] for rows in trade.values() for r in rows})
        w("| Number | Unit | " + " | ".join(f"Iteration {i}" for i in its) + " | Change | Change (%) |")
        w("|---|---|" + "---|" * len(its) + "---|---|")
        for name, rows in trade.items():
            by = {r[0]: r for r in rows}
            cells = [keyed(by[i][1], by[i][4]) if i in by else "" for i in its]
            first, last = rows[0], rows[-1]
            dexpr = f"=v({last[4]!r}) - v({first[4]!r})"
            ch = keyed(src.value(dexpr), dexpr)
            if first[1] != 0:
                pexpr = f"=(v({last[4]!r}) / v({first[4]!r}) - 1) * 100"
                pc = keyed(src.value(pexpr), pexpr)
            else:
                pc = ""
            unit = quoted(first[2] or "", first[4].replace(".value", ".unit"))
            w(f"| `{name}` | {unit} | " + " | ".join(cells) + f" | {ch} | {pc} |")
        w("")
        if changing:
            p = Plot("Trade-offs: the numbers that change between iterations")
            for name, rows in changing.items():
                pts = [(r[0], r[1], r[4].split(":")[0] + ":iteration", r[4]) for r in rows]
                p.panel(name, "iteration", unit_suffix(rows[0][2]).strip(" ()"), [(name, pts)], integer_x=True)
            (out / "plots" / "tradeoffs.svg").write_text(p.svg())
            w("![trade-offs](plots/tradeoffs.svg)")
            w("")
    ser = series_of(events)
    conv = [s for s in ser if s["kind"] == "convergence"]
    hist = [s for s in ser if s["kind"] in ("history", "layers")]
    w("## Convergence")
    w("")
    if not conv:
        w("No number was computed more than once within one stage and iteration, and no event carries a convergence "
          "series.")
        w("")
    else:
        p = Plot("Convergence: one number computed again within a stage and iteration")
        for s in conv:
            w(f"`{s['name']}` in the {s['stage']} stage, {it_label(s['iteration'])}, against `{s['x_label']}`:")
            w("")
            series_table(s, w)
            p.panel(f"{s['name']} ({s['stage']}, {it_label(s['iteration'])})", s['x_label'] + unit_suffix(s['x_unit']),
                    unit_suffix(s["y_unit"]).strip(" ()"), [(s["name"], s["points"])])
        (out / "plots" / "convergence.svg").write_text(p.svg())
        w("![convergence](plots/convergence.svg)")
        w("")
    w("## Histories and per-layer build history")
    w("")
    if not hist:
        w("No event carries a history.")
        w("")
    else:
        p = Plot("Histories: probed values over the stored times (in a build, one per simulated layer)")
        for s in hist:
            where = ""
            if s.get("point"):
                where = " probed at " + ", ".join(keyed(v, k) for v, k in s["point"]) + " mm,"
            what = "per-layer history" if s["kind"] == "layers" else "history"
            w(f"`{s['name']}`,{where} {what} from event `#{s['seq']}` ({s['stage']} stage, {it_label(s['iteration'])}):")
            w("")
            series_table(s, w)
            p.panel(f"{s['name']}: {what} ({s['stage']}, {it_label(s['iteration'])})", s['x_label'] + unit_suffix(s['x_unit']),
                    unit_suffix(s["y_unit"]).strip(" ()"), [(s["name"], s["points"])])
        (out / "plots" / "histories.svg").write_text(p.svg())
        w("![histories](plots/histories.svg)")
        w("")


def series_table(s, w):
    pts = s["points"]
    rows = pts if len(pts) <= 40 else pts[:20] + pts[-20:]
    w(f"| {s['x_label']}{unit_suffix(s['x_unit'])} | {s['name']}{unit_suffix(s['y_unit'])} |")
    w("|---|---|")
    for x, y, sx, sy in rows:
        w(f"| {keyed(x, sx)} | {keyed(y, sy)} |")
    w("")


def states_md(events, src, reg, w):
    w("## Verification states")
    w("")
    w("The five states of AGENTS.md (implemented, verified, integrated, reachable through MCP, validated by "
      "measurement), and demonstration for numbers made from demonstration inputs. Numbers by the state their event claims:")
    w("")
    w("| State | Numbers |")
    w("|---|---|")
    for st in STATE_ORDER + ["demonstration"]:
        w(f"| {st} | {cnt(f'numbers(state={st!r})', src)} |")
    w("")
    if not reg:
        w("docs/map/states.json was not found, so the tools' states are not shown.")
        w("")
        return
    w("The tools this campaign called and the capability families that docs/map/states.json lists for them:")
    w("")
    w("| Tool | Calls | Families | Highest state | Verified by |")
    w("|---|---|---|---|---|")
    tools = []
    for e in events:
        if e.get("kind") == "call" and e.get("tool") not in tools:
            tools.append(e.get("tool"))
    for t in tools:
        fams = families_of_tool(reg, t)
        names = "; ".join(f.get("name", f.get("id", "")) for f in fams) or "none listed"
        best = "none listed"
        for st in ["validated", "mcp", "integrated", "verified", "implemented"]:
            if any((f["states"].get(st) or {}).get("value") for f in fams):
                best = st
                break
        tests = sorted({tt for f in fams for tt in ((f["states"].get("verified") or {}).get("tests") or [])})
        tcell = ", ".join(f"`{x}`" for x in tests[:6]) + (" and more" if len(tests) > 6 else "")
        w(f"| `{t}` | {cnt(f'count(tool={t!r})', src)} | {names} | {best} | {tcell} |")
    w("")
    over = []
    for e in events:
        for name, n in (e.get("numbers") or {}).items():
            if isinstance(n, dict) and not claim_supported(reg, effective_tool(e, n, src.by_seq), n.get("state")):
                over.append((e, name, n))
    if over:
        w("Numbers whose claimed state no family of their tool reaches in docs/map/states.json:")
        w("")
        for e, name, n in over:
            w(f"- `#{e['seq']}` `{effective_tool(e, n, src.by_seq)}` `{name}` claims {n.get('state')}")
        w("")
    else:
        w("No number claims a state above what docs/map/states.json records for the tool that made it.")
        w("")


if __name__ == "__main__":
    sys.exit(main(sys.argv))
