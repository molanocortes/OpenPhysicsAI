#!/usr/bin/env python3
"""dossier.py - a design campaign on one page (docs/campaign.md): the brief, each stage with the last picture of each
iteration and its numbers coloured by verification state, failed calls, and the latest decisions. It ports the idea of
a one-page dossier script of an earlier design study (rows of pictures, each with one line of what it shows and how far it is
verified) to any campaign folder, without PIL: the page is drawn by tools/campaign/raster.py in the studio look
(docs/app/DESIGN.md) with the engine's own 5x7 font. Nothing is computed here; every number drawn with a unit is
listed with its source key in dossier.json, which tools/campaign/check.py resolves.

Usage: python3 tools/campaign/dossier.py CAMPAIGN_DIR [--out DIR]   (default DIR: CAMPAIGN_DIR/report)
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (STAGES, STAGE_TITLE, Sources, fmt, iteration_key, load_campaign, path_name,  # noqa: E402
                    sha256_file)
from raster import Canvas, decode_png, hexrgb  # noqa: E402

W, M, GAP = 1200, 24, 16
PAGE, CARD, INK, DIM, HAIR = map(hexrgb, ("F2F1EE", "FFFFFF", "111111", "7A7A80", "E3E1DC"))
ACCENT, ACCENT2, GOOD, BAD = map(hexrgb, ("E8551C", "B0700A", "1E8E4E", "D23B3B"))
STATE_COLOUR = {"validated": GOOD, "mcp": INK, "integrated": INK, "verified": INK, "implemented": DIM,
                "demonstration": ACCENT2}
THUMBS = 3
MAX_LINES = 12


def wrap(text, n):
    rows, cur = [], ""
    for word in " ".join(str(text).split()).split(" "):
        t = (cur + " " + word).strip()
        if len(t) > n and cur:
            rows.append(cur)
            cur = word
        else:
            cur = t
    if cur:
        rows.append(cur)
    return rows


class Page:
    """a list of drawing operations laid out top to bottom, drawn once the height is known"""

    def __init__(self):
        self.ops, self.y = [], M
        self.numbers, self.thumbs = [], []

    def text(self, s, scale=2, rgb=INK, bold=False, x=M, dy=None):
        self.ops.append(("text", x, self.y, s, scale, rgb, bold))
        self.y += dy if dy is not None else 9 * scale + 4

    def runs(self, parts, scale=2, dy=None):
        """one line of (text, colour, source or None) pieces; the sourced ones are numbers, recorded in dossier.json"""
        x = M
        for s, rgb, src in parts:
            self.ops.append(("text", x, self.y, s, scale, rgb, False))
            if src:
                self.numbers.append({"text": s, "src": src, "at": [x, self.y]})
            x += Canvas.text_width(s, scale) + 6 * scale
        self.y += dy if dy is not None else 9 * scale + 4

    def rule(self):
        self.y += 6
        self.ops.append(("rect", M, self.y, W - 2 * M, 1, HAIR))
        self.y += 12


def main(argv):
    if len(argv) < 2 or argv[1].startswith("-"):
        print(__doc__)
        return 2
    folder = Path(argv[1]).resolve()
    out = Path(argv[argv.index("--out") + 1]).resolve() if "--out" in argv else folder / "report"
    out.mkdir(parents=True, exist_ok=True)
    meta, events, problems = load_campaign(folder)
    src = Sources(meta, events, folder)
    pg = Page()
    for line in wrap(meta.get("title", "A campaign"), (W - 2 * M) // 18):
        pg.text(line, 3, INK, bold=True)
    pg.text(f"campaign {meta.get('id', '')}  |  {meta.get('created_utc', '')}  |  {meta.get('tool_version', '')}", 2, DIM)
    pg.y += 4
    for line in wrap(meta.get("brief", ""), (W - 2 * M) // 12):
        pg.text(line, 2, INK)
    pg.y += 6

    def ex(expr):
        return (fmt(src.value("=" + expr)), INK, "=" + expr)
    pg.runs([ex("count(kind='call')"), ("tool calls,", DIM, None), ex("count(kind='call', ok=False)"), ("failed,", DIM, None),
             ex("count(kind='note')"), ("notes,", DIM, None), ex("iterations()"), ("iterations,", DIM, None),
             ex("images()"), ("pictures,", DIM, None), ex("total('duration_s')"), ("s in tool calls", DIM, None)])

    for st in STAGES:
        evs = [e for e in events if e.get("stage") == st]
        if not evs:
            continue
        pg.rule()
        q = f"stage={st!r}"
        pg.runs([(STAGE_TITLE[st].upper(), INK, None), ex(f"count({q}, kind='call')"), ("calls", DIM, None),
                 ex(f"iterations({q})"), ("iterations", DIM, None), ex(f"images({q})"), ("pictures", DIM, None)], dy=30)
        its = sorted({e.get("iteration") for e in evs}, key=iteration_key)
        # the last picture of each iteration, in rows of THUMBS
        picks = []
        for it in its:
            withimg = [e for e in evs if e.get("iteration") == it and e.get("images")]
            if withimg:
                e = withimg[-1]
                picks.append((it, e, e["images"][-1]))
        tw = (W - 2 * M - (THUMBS - 1) * GAP) // THUMBS
        for row in range(0, len(picks), THUMBS):
            chunk = picks[row:row + THUMBS]
            decoded = []
            for it, e, im in chunk:
                try:
                    data = (folder / im["path"]).read_bytes()
                    w, h, px = decode_png(data)
                    decoded.append((it, e, im, w, h, px))
                except (OSError, ValueError):
                    decoded.append((it, e, im, 0, 0, None))
            th = min(220, max((int(round(tw * h / w)) for *_, w, h, px in decoded if px), default=40))
            x = M
            for it, e, im, w, h, px in decoded:
                if px:
                    ih = min(th, int(round(tw * h / w)))
                    iw = int(round(ih * w / h))
                    ox = x + (tw - iw) // 2
                    pg.ops.append(("img", ox, pg.y, (w, h, px), iw, ih))
                    pg.thumbs.append({"image": im["path"], "sha256": im.get("sha256"), "rect": [ox, pg.y, iw, ih]})
                else:
                    pg.ops.append(("rect", x, pg.y, tw, th, BAD))
                lab = ("iteration %d" % it if it is not None else "no iteration") + f"  #{e['seq']}"
                pg.ops.append(("text", x, pg.y + th + 6, lab[: tw // 12], 2, DIM, False))
                x += tw + GAP
            pg.y += th + 30
        # the numbers: the last value of each name in each iteration
        rows = []
        for it in its:
            last = {}
            for e in evs:
                if e.get("iteration") != it:
                    continue
                for name, n in (e.get("numbers") or {}).items():
                    if isinstance(n, dict):
                        last[name] = (e, n)
            for name, (e, n) in last.items():
                rows.append((it, name, e, n))
        for it, name, e, n in rows[:MAX_LINES]:
            base = f"e{e['seq']}:numbers{path_name(name)}"
            col = STATE_COLOUR.get(n.get("state"), DIM)
            itl = ("it %d" % it) if it is not None else "it -"
            pg.runs([(itl, DIM, None), (name, INK, None), ("=", DIM, None), (fmt(n.get("value")), col, base + ".value"),
                     (n.get("unit", "") if n.get("unit") != "1" else "", col, None), ("[" + str(n.get("state")) + "]", col, None)])
        if len(rows) > MAX_LINES:
            pg.text(f"and {len(rows) - MAX_LINES} more numbers in report.md", 2, DIM)
        failed = [e for e in evs if e.get("kind") == "call" and not e.get("ok")]
        for e in failed[:4]:
            pg.text(f"failed: #{e['seq']} {e.get('tool')}", 2, BAD)
    decisions = [e for e in events if e.get("kind") == "note" and e.get("decision")]
    if decisions:
        pg.rule()
        pg.text("DECISIONS", 2, INK, bold=True)
        quotes = []
        for e in decisions[-6:]:
            lead = f"#{e['seq']} " + (("it %d: " % e["iteration"]) if e.get("iteration") is not None else "")
            lines = wrap(lead + e["decision"], (W - 2 * M) // 12)
            for k, line in enumerate(lines[:3]):
                pg.text(line, 2, INK if k == 0 else DIM)
            quotes.append({"src": f"e{e['seq']}:decision"})
    pg.rule()
    x = M
    for st, col in (("validated", GOOD), ("verified, integrated, mcp", INK), ("implemented", DIM),
                    ("demonstration", ACCENT2), ("failed call", BAD)):
        pg.ops.append(("rect", x, pg.y + 2, 12, 12, col))
        pg.ops.append(("text", x + 18, pg.y, st, 2, DIM, False))
        x += 18 + Canvas.text_width(st, 2) + 28
    pg.y += 26
    pg.text("Made by tools/campaign/dossier.py from events.jsonl. Every number on this page is listed with its source in",
            2, DIM)
    pg.text("dossier.json and checked by tools/campaign/check.py; report.md has every call, picture and number.", 2, DIM)
    H = pg.y + M
    cv = Canvas(W, H, PAGE)
    for op in pg.ops:
        if op[0] == "text":
            _, x, y, s, scale, rgb, bold = op
            cv.text(x, y, s, scale, rgb, bold)
        elif op[0] == "rect":
            _, x, y, w, h, rgb = op
            cv.rect(x, y, w, h, rgb)
        else:
            _, x, y, (w, h, px), iw, ih = op
            cv.blit(w, h, px, x, y, iw, ih)
    png = out / "dossier.png"
    png.write_bytes(cv.png())
    (out / "dossier.json").write_text(json.dumps({"png": "dossier.png", "png_sha256": sha256_file(png), "width": W,
                                                  "height": H, "numbers": pg.numbers, "thumbnails": pg.thumbs,
                                                  "quotes": quotes if decisions else [], "format_problems": len(problems)},
                                                 indent=1) + "\n")
    print(f"dossier: {png} ({W} x {H} px, {len(pg.numbers)} numbers, {len(pg.thumbs)} pictures)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
