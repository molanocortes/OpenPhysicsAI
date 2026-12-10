#!/usr/bin/env python3
"""check.py - every number of a campaign's report traced back to an event (docs/campaign.md, "How every number is
traced"), generalising an earlier design study's paper check from one paper to any campaign folder.

It reads REPORT_DIR/report.md (default CAMPAIGN_DIR/report), every SVG plot it shows, and dossier.json beside
dossier.png when there is one, and fails on:
  - a number in report.md outside code spans, HTML comments, link targets and the label "iteration N" that carries no
    key and lies in no quote (untraced);
  - a key that does not resolve, or a number that is not its source rounded to the printed digits (mismatched);
  - a quote whose text is not its source string, a JSON code span that is not its source's canonical JSON;
  - a plotted point whose value is not its source's exactly or whose position is not the panel's map of it, a tick
    label not at its value, a number in a plot's text that is not a tick;
  - a dossier.json that does not describe the dossier.png beside it, or one of its numbers that is not its source;
  - an image or file whose SHA-256 on disk is not the recorded one, or that is missing;
  - a number of an event that the report never prints (unreported), and a number whose claimed verification state no
    family of its tool reaches in docs/map/states.json (over-claimed); the tool is the event's own, or for a number that
    names its source (source_seq, source_tool) the tool that made it;
  - any departure of the folder from the format.
Exit 0 when none of these occurs, 1 otherwise, 2 for a usage error.

Usage: python3 tools/campaign/check.py CAMPAIGN_DIR [--out REPORT_DIR] [--states docs/map/states.json] [--json] [--root NAME=DIR ...]
(--root: where this machine keeps a root that campaign.json's file_roots names, for a campaign moved from the machine that
recorded it; files recorded relative to the campaign folder or to a named root, and absolute ones, are all found)
"""
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (NUMBER, Sources, canonical, claim_supported, effective_tool, is_num, load_campaign, load_states,  # noqa: E402
                    matches, parse_root_overrides, path_name, quote_unescape, resolve_file, sha256_file)

QUOTE = re.compile(r"<!--q-->(.*?)<!--@q:(.*?)-->")
JSPAN = re.compile(r"(``?)\s?(.*?)\s?\1<!--@j:(.*?)-->")
KEYED = re.compile(r"(?<![\w.^])([-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)<!--@(?!q:|j:)(.*?)-->")
COMMENT = re.compile(r"<!--.*?-->")
CODE = re.compile(r"(``?)(.+?)\1")
LINK_TARGET = re.compile(r"\]\([^)]*\)")
LABEL = re.compile(r"(?i)\biteration\s+$")


class Result:
    def __init__(self):
        self.fail = []
        self.traced = self.quoted = self.points = self.ticks = self.dossier = self.files = 0
        self.used = set()

    def bad(self, where, what):
        self.fail.append(f"{where}: {what}")


def mask(line, m):
    return line[:m.start()] + " " * (m.end() - m.start()) + line[m.end():]


def check_text_numbers(text, where, r):
    """numbers left in a text once keys, quotes, code and comments are masked: only the label 'iteration N' passes"""
    for m in NUMBER.finditer(text):
        if LABEL.search(text[:m.start()]):
            continue
        r.bad(where, f"untraced number {m.group(0)!r} in {text.strip()[:100]!r}")


def check_report(path, src, r):
    lines = path.read_text().splitlines()
    fence = False
    for n, line in enumerate(lines, 1):
        where = f"{path.name}:{n}"
        if line.startswith("```"):
            fence = not fence
            continue
        if fence:
            continue
        for m in list(QUOTE.finditer(line)):
            text, s = m.group(1), m.group(2)
            try:
                v = src.value(s)
            except KeyError as e:
                r.bad(where, f"quote source {s}: {e}")
                continue
            if quote_unescape(text) != " ".join(str(v).split()):
                r.bad(where, f"quote is not its source {s}: {quote_unescape(text)[:80]!r} against {str(v)[:80]!r}")
            else:
                r.quoted += 1
                r.used.add(s)
        line = QUOTE.sub(lambda m: " " * (m.end() - m.start()), line)
        for m in list(JSPAN.finditer(line)):
            text, s = m.group(2), m.group(3)
            try:
                v = canonical(src.value(s))
            except KeyError as e:
                r.bad(where, f"JSON span source {s}: {e}")
                continue
            if not (text == v or (text.endswith("...") and v.startswith(text[:-3]))):
                r.bad(where, f"JSON span is not the canonical JSON of {s}")
        line = JSPAN.sub(lambda m: " " * (m.end() - m.start()), line)
        for m in list(KEYED.finditer(line)):
            printed, s = m.group(1), m.group(2)
            try:
                v = src.value(s)
            except (KeyError, TypeError, ZeroDivisionError) as e:
                r.bad(where, f"key {s} does not resolve: {e}")
                continue
            if not matches(printed, v):
                r.bad(where, f"{printed} does not match its source {s} = {v!r}")
            else:
                r.traced += 1
                r.used.add(s)
        line = KEYED.sub(lambda m: " " * (m.end() - m.start()), line)
        line = COMMENT.sub(lambda m: " " * (m.end() - m.start()), line)
        line = CODE.sub(lambda m: " " * (m.end() - m.start()), line)
        line = LINK_TARGET.sub(lambda m: " " * (m.end() - m.start()), line)
        check_text_numbers(line, where, r)
    return [m.group(1) for m in re.finditer(r"!\[[^\]]*\]\(([^)]+\.svg)\)", "\n".join(lines))]


def check_svg(path, src, r):
    try:
        root = ET.parse(path).getroot()
    except (OSError, ET.ParseError) as e:
        r.bad(path.name, f"not readable SVG: {e}")
        return
    ns = "{http://www.w3.org/2000/svg}"
    for el in root.iter(ns + "text"):
        if el.get("class") == "tick":
            continue
        check_text_numbers("".join(el.itertext()), path.name, r)
    for g in root.iter(ns + "g"):
        if g.get("class") != "panel":
            continue
        a = {k: float(g.get("data-" + k)) for k in ("x0", "x1", "px0", "px1", "y0", "y1", "py0", "py1")}

        def mx(v):
            return a["px0"] + (v - a["x0"]) / (a["x1"] - a["x0"]) * (a["px1"] - a["px0"])

        def my(v):
            return a["py0"] + (v - a["y0"]) / (a["y1"] - a["y0"]) * (a["py1"] - a["py0"])
        for c in g.iter(ns + "circle"):
            if c.get("class") != "pt":
                continue
            for axis, f, pos in (("x", mx, "cx"), ("y", my, "cy")):
                s = c.get("data-s" + axis)
                try:
                    v = src.value(s)
                except (KeyError, TypeError) as e:
                    r.bad(path.name, f"point source {s}: {e}")
                    continue
                if not is_num(v) or float(c.get("data-" + axis)) != float(v):
                    r.bad(path.name, f"point {axis} {c.get('data-' + axis)} is not its source {s} = {v!r}")
                elif abs(float(c.get(pos)) - f(float(v))) > 2e-3:
                    r.bad(path.name, f"point at {pos} {c.get(pos)} is not where {v!r} maps ({f(float(v)):.3f})")
                else:
                    r.used.add(s)
            r.points += 1
        for t in g.iter(ns + "text"):
            if t.get("class") != "tick":
                continue
            v, at = float(t.get("data-v")), float(t.get("data-at"))
            f = mx if t.get("data-axis") == "x" else my
            if not matches("".join(t.itertext()), v) or abs(at - f(v)) > 2e-3:
                r.bad(path.name, f"tick {''.join(t.itertext())!r} is not at its value {v!r}")
            r.ticks += 1


def check_dossier(folder, src, r):
    jp = folder / "dossier.json"
    if not jp.exists():
        return False
    d = json.loads(jp.read_text())
    png = folder / "dossier.png"
    if not png.exists() or sha256_file(png) != d.get("png_sha256"):
        r.bad("dossier.json", "does not describe the dossier.png beside it (SHA-256)")
    for k, e in enumerate(d.get("numbers", [])):
        try:
            v = src.value(e["src"])
        except (KeyError, TypeError) as ex:
            r.bad("dossier.json", f"number {k} source {e.get('src')}: {ex}")
            continue
        if not matches(e.get("text", ""), v):
            r.bad("dossier.json", f"{e.get('text')!r} does not match its source {e['src']} = {v!r}")
        else:
            r.dossier += 1
    return True


def main(argv):
    if len(argv) < 2 or argv[1].startswith("-"):
        print(__doc__)
        return 2
    folder = Path(argv[1]).resolve()
    out = Path(argv[argv.index("--out") + 1]).resolve() if "--out" in argv else folder / "report"
    reg = load_states(argv[argv.index("--states") + 1] if "--states" in argv else None)
    meta, events, problems = load_campaign(folder)
    src = Sources(meta, events, folder)
    roots = parse_root_overrides(argv)
    r = Result()
    for p in problems:
        r.bad("format", p)
    rep = out / "report.md"
    if not rep.exists():
        r.bad("report.md", "missing")
        svgs = []
    else:
        svgs = check_report(rep, src, r)
    for s in svgs:
        check_svg(out / s, src, r)
    has_dossier = check_dossier(out, src, r)
    for e in events:
        for kind in ("images", "files"):
            for f in e.get(kind) or []:
                p = resolve_file(folder, meta, f, roots)
                if p is None or not p.exists():
                    r.bad(f"event {e.get('seq')}", f"{kind[:-1]} {f.get('path')} is missing")
                elif sha256_file(p) != f.get("sha256"):
                    r.bad(f"event {e.get('seq')}", f"{kind[:-1]} {f.get('path')}: SHA-256 on disk differs from the record")
                else:
                    r.files += 1
        for name, n in (e.get("numbers") or {}).items():
            key = f"e{e.get('seq')}:numbers{path_name(name)}.value"
            if rep.exists() and key not in r.used:
                r.bad(f"event {e.get('seq')}", f"number {name} is not printed in report.md")
            tool = effective_tool(e, n, src.by_seq)
            if isinstance(n, dict) and not claim_supported(reg, tool, n.get("state")):
                r.bad(f"event {e.get('seq')}", f"number {name} claims {n.get('state')}, which no family of "
                                               f"{tool} reaches in docs/map/states.json")
    summary = {"traced": r.traced, "quoted": r.quoted, "plot_points": r.points, "ticks": r.ticks,
               "dossier_numbers": r.dossier, "dossier": has_dossier, "files_hashed": r.files,
               "failures": len(r.fail), "untraced": sum("untraced" in f for f in r.fail)}
    if "--json" in argv:
        print(json.dumps({"summary": summary, "failures": r.fail}))
    else:
        for f in r.fail:
            print("  FAIL " + f)
        print(f"check: {r.traced} numbers traced by key, {r.quoted} quotes, {r.points} plotted points, {r.ticks} ticks, "
              f"{r.dossier} dossier numbers, {r.files} files hashed; {len(r.fail)} failures "
              f"({summary['untraced']} untraced)")
    return 0 if not r.fail else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
