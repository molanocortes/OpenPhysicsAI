#!/usr/bin/env python3
"""Digitise Fig. 5 of Fagherazzi et al. 2023 (Aerospace 10(5) 403, CC BY 4.0): the nozzle radius r and the channel
width b, height h and rib w against x, from the published PNG
(https://mdpi-res.com/aerospace/aerospace-10-00403/article_deploy/html/images/aerospace-10-00403-g005.png).
Axes calibrated on the grid lines of the 2394 x 1964 image (x: -30 mm at px 285, 10 mm at px 1829; left axis 0 at px
1792, 0.5 mm per 339 px; right axis r 0 at px 1792, 39.1 px per mm); each curve picked by its colour, column by
column, the legend box and the thin grid lines left out; medians in 0.35 mm windows at 1 mm steps.
Usage: python3 tools/propulsion/digitize_fig5.py FIG.png > digitised.json
"""
import json
import sys

import matplotlib.image as mpimg
import numpy as np

img = mpimg.imread(sys.argv[1])
if img.dtype not in (np.float32, np.float64):
    img = img / 255.0
rgb = img[..., :3]
s = 2394 / 2000.0  # the calibration was read on a 2000-px-wide rendering


def xmm(px): return -30 + (px / s - 238) / 322.5 * 10
def left(py): return (1497 - py / s) / 283.0 * 0.5
def right(py): return (1497 - py / s) / 32.667


R, G, B = rgb[..., 0], rgb[..., 1], rgb[..., 2]
masks = {"b": (R > 0.7) & (G < 0.25) & (B < 0.25), "h": (G > 0.6) & (R < 0.45) & (B < 0.45),
         "w": (B > 0.7) & (R < 0.45) & (G < 0.45), "r": (R < 0.2) & (G < 0.2) & (B < 0.2)}
x0p, x1p, y0p, y1p = int(195 * s), int(1795 * s), int(30 * s), int(1490 * s)
legend = (int(1140 * s), int(1740 * s), int(60 * s), int(590 * s))
out = {}
for name, m in masks.items():
    m = m.copy()
    m[:, :x0p] = m[:, x1p:] = False
    m[:y0p, :] = m[y1p:, :] = False
    m[legend[2]:legend[3], legend[0]:legend[1]] = False
    xs, vs = [], []
    for c in range(x0p, x1p):
        ys = np.where(m[:, c])[0]
        if len(ys) == 0:
            continue
        if name == "r":
            runs = [r for r in np.split(ys, np.where(np.diff(ys) > 1)[0] + 1) if 4 <= len(r) < 30]
            if not runs:
                continue
            ys = runs[0]
        xs.append(xmm(c))
        vs.append(right(ys.mean()) if name == "r" else left(ys.mean()))
    xs, vs = np.array(xs), np.array(vs)
    grid = np.arange(-31, 18.01, 1.0)
    out[name] = [float(np.median(vs[np.abs(xs - g) < 0.35])) if (np.abs(xs - g) < 0.35).any() else None for g in grid]
    out["x_mm"] = [float(g) for g in grid]
json.dump(out, sys.stdout, indent=1)
