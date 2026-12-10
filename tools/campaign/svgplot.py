"""svgplot.py - small SVG plots whose every point says where its value came from.

A panel is a <g class="panel"> with its linear maps written on it (data-x0, data-x1 map to data-px0, data-px1 and
data-y0, data-y1 to data-py0, data-py1). Each point is a <circle class="pt"> with data-x, data-y (the values, exactly,
as repr) and data-sx, data-sy (their source keys, docs/campaign.md); each tick label is a <text class="tick"> with
data-axis, data-v and data-at (the pixel it marks). tools/campaign/check.py reads all of it back. Colours are the studio
look's tokens (docs/app/DESIGN.md)."""
import math
from xml.sax.saxutils import escape

PAGE, CARD, INK, DIM, HAIR = "#F2F1EE", "#FFFFFF", "#111111", "#7A7A80", "#E3E1DC"
COLOURS = ["#111111", "#E8551C", "#B0700A", "#1E8E4E", "#7A7A80", "#D23B3B"]


def nice_ticks(lo, hi, n=5):
    span = hi - lo
    raw = span / max(1, n - 1)
    mag = 10 ** math.floor(math.log10(raw))
    step = min((m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw), default=10 * mag)
    first = math.ceil(lo / step - 1e-9) * step
    out = []
    k = 0
    while first + k * step <= hi + 1e-9 * step:
        out.append(round(first + k * step, 12))
        k += 1
    return out, step


def tick_label(v, step):
    """a tick's value with the decimals its step needs (a step of 2.5e-2 needs three, 2500 none)"""
    mag = int(math.floor(math.log10(step) + 1e-9))
    dec = max(0, -mag) + (1 if mag <= 0 and abs(step / 10 ** mag - 2.5) < 1e-9 else 0)
    if abs(v) >= 1e5 or (v != 0 and abs(v) < 1e-3):
        return "%.3g" % v
    return "%.*f" % (dec, v)


def span_of(vals):
    lo, hi = min(vals), max(vals)
    if hi == lo:
        pad = abs(lo) * 0.05 or 1.0
        return lo - pad, hi + pad
    pad = (hi - lo) * 0.08
    return lo - pad, hi + pad


class Plot:
    def __init__(self, title, ncols=2, pw=440, ph=270):
        self.title, self.ncols, self.pw, self.ph = title, ncols, pw, ph
        self.panels = []

    def panel(self, title, x_label, y_label, series, integer_x=False):
        """series: [(label, [(x, y, src_x, src_y), ...])]"""
        self.panels.append((title, x_label, y_label, series, integer_x))

    def svg(self):
        gap, top = 16, 40
        rows = math.ceil(len(self.panels) / self.ncols)
        W = self.ncols * self.pw + (self.ncols + 1) * gap
        H = top + rows * (self.ph + gap) + gap
        out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
               f'font-family="Helvetica, Arial, sans-serif">',
               f'<rect width="{W}" height="{H}" fill="{PAGE}"/>',
               f'<text x="{gap}" y="26" font-size="16" fill="{INK}">{escape(self.title)}</text>']
        for k, (title, xl, yl, series, integer_x) in enumerate(self.panels):
            ox = gap + (k % self.ncols) * (self.pw + gap)
            oy = top + (k // self.ncols) * (self.ph + gap)
            out += self._panel(ox, oy, title, xl, yl, series, integer_x)
        out.append("</svg>")
        return "\n".join(out) + "\n"

    def _panel(self, ox, oy, title, xl, yl, series, integer_x):
        pw, ph = self.pw, self.ph
        xs = [p[0] for _, pts in series for p in pts]
        ys = [p[1] for _, pts in series for p in pts]
        x0, x1 = span_of(xs)
        y0, y1 = span_of(ys)
        px0, px1 = ox + 70, ox + pw - 14
        py0, py1 = oy + ph - 44, oy + 34

        def mx(v):
            return px0 + (v - x0) / (x1 - x0) * (px1 - px0)

        def my(v):
            return py0 + (v - y0) / (y1 - y0) * (py1 - py0)
        o = [f'<g class="panel" data-x0="{x0!r}" data-x1="{x1!r}" data-px0="{px0!r}" data-px1="{px1!r}" '
             f'data-y0="{y0!r}" data-y1="{y1!r}" data-py0="{py0!r}" data-py1="{py1!r}">',
             f'<rect x="{ox}" y="{oy}" width="{pw}" height="{ph}" fill="{CARD}"/>',
             f'<text x="{ox + 12}" y="{oy + 20}" font-size="13" fill="{INK}">{escape(title)}</text>']
        yt, ys_ = nice_ticks(y0, y1)
        for v in yt:
            at = my(v)
            o.append(f'<line x1="{px0}" y1="{at:.3f}" x2="{px1}" y2="{at:.3f}" stroke="{HAIR}"/>')
            o.append(f'<text class="tick" data-axis="y" data-v="{v!r}" data-at="{at:.3f}" x="{px0 - 6}" y="{at + 4:.3f}" '
                     f'font-size="10" text-anchor="end" fill="{DIM}">{tick_label(v, ys_)}</text>')
        if integer_x:
            xt = list(range(math.ceil(x0), math.floor(x1) + 1))
            xs_ = 1
        else:
            xt, xs_ = nice_ticks(x0, x1)
        for v in xt:
            at = mx(v)
            o.append(f'<line x1="{at:.3f}" y1="{py0}" x2="{at:.3f}" y2="{py0 + 4}" stroke="{DIM}"/>')
            o.append(f'<text class="tick" data-axis="x" data-v="{v!r}" data-at="{at:.3f}" x="{at:.3f}" y="{py0 + 16}" '
                     f'font-size="10" text-anchor="middle" fill="{DIM}">{tick_label(v, xs_) if not integer_x else v}</text>')
        o.append(f'<line x1="{px0}" y1="{py0}" x2="{px1}" y2="{py0}" stroke="{DIM}"/>')
        o.append(f'<line x1="{px0}" y1="{py0}" x2="{px0}" y2="{py1}" stroke="{DIM}"/>')
        o.append(f'<text x="{(px0 + px1) / 2:.1f}" y="{oy + ph - 10}" font-size="11" text-anchor="middle" fill="{DIM}">{escape(xl)}</text>')
        o.append(f'<text x="{ox + 14}" y="{(py0 + py1) / 2:.1f}" font-size="11" text-anchor="middle" fill="{DIM}" '
                 f'transform="rotate(-90 {ox + 14} {(py0 + py1) / 2:.1f})">{escape(yl)}</text>')
        for k, (label, pts) in enumerate(series):
            col = COLOURS[k % len(COLOURS)]
            line = sorted(pts, key=lambda p: p[0])
            if len(line) > 1:
                d = " ".join(f"{mx(p[0]):.3f},{my(p[1]):.3f}" for p in line)
                o.append(f'<polyline points="{d}" fill="none" stroke="{col}" stroke-width="1.6"/>')
            for x, y, sx, sy in pts:
                o.append(f'<circle class="pt" cx="{mx(x):.3f}" cy="{my(y):.3f}" r="3.2" fill="{col}" data-x="{x!r}" '
                         f'data-y="{y!r}" data-sx="{escape(sx, {chr(34): "&quot;"})}" data-sy="{escape(sy, {chr(34): "&quot;"})}"/>')
            if len(series) > 1:
                o.append(f'<text x="{px1 - 4}" y="{py1 + 14 * k + 4}" font-size="10" text-anchor="end" fill="{col}">{escape(label)}</text>')
        o.append("</g>")
        return o
