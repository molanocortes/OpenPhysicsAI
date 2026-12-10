#!/usr/bin/env python3
"""exaca_grains.py - the grains ExaCA left in a laser track's cross-section (GOALS.md G26 step 6, G3), read from its
legacy VTK output: in the y-z plane through the middle of the box, among the cells that melted and solidified (the
solidification counter above zero), the number of grains, their mean area and their mean aspect (height over width of
each grain's extent in that plane). Writes one JSON record.

    python3 exaca_grains.py OUTPUT.vtk RECORD.json
"""
import json, sys
import numpy as np


def read_vtk(path):
    with open(path) as f:
        lines = f.read().split("\n")
    dims = spacing = origin = None
    fields, i = {}, 0
    while i < len(lines):
        p = lines[i].split()
        if not p:
            i += 1
            continue
        if p[0] == "DIMENSIONS":
            dims = [int(x) for x in p[1:4]]
        elif p[0] == "SPACING":
            spacing = [float(x) for x in p[1:4]]
        elif p[0] == "ORIGIN":
            origin = [float(x) for x in p[1:4]]
        elif p[0] == "SCALARS":
            name, n = p[1], dims[0] * dims[1] * dims[2]
            i += 2  # the LOOKUP_TABLE line
            vals = []
            while len(vals) < n and i < len(lines):
                vals += lines[i].split()
                i += 1
            fields[name] = np.array(vals[:n], dtype=float).reshape(dims[2], dims[1], dims[0])  # z, y, x
            continue
        i += 1
    return dims, spacing, origin, fields


def main():
    dims, sp, org, F = read_vtk(sys.argv[1])
    gid = F.get("GrainID")
    melted = F.get("SolidificationEventCounter")
    if melted is None and "LayerID" in F:  # ExaCA marks a cell that never melted with LayerID -1
        melted = F["LayerID"] + 1
    rec = {"file": sys.argv[1], "dims": dims, "spacing_m": sp, "fields": sorted(F)}
    if gid is None:
        rec["error"] = "no GrainID in the output"
    else:
        ix = dims[0] // 2
        g = gid[:, :, ix]
        m = (melted[:, :, ix] > 0) if melted is not None else np.ones_like(g, bool)
        ids = [int(v) for v in np.unique(g[m])]
        cell = sp[1] * sp[2]
        areas, aspects = [], []
        for v in ids:
            zz, yy = np.nonzero((g == v) & m)
            areas.append(len(zz) * cell)
            h, w = (zz.max() - zz.min() + 1) * sp[2], (yy.max() - yy.min() + 1) * sp[1]
            aspects.append(h / w)
        rec.update(plane_x_m=org[0] + ix * sp[0], fused_area_m2=float(m.sum() * cell), grains=len(ids),
                   mean_area_um2=float(np.mean(areas) * 1e12) if areas else None,
                   mean_aspect_height_over_width=float(np.mean(aspects)) if aspects else None,
                   nucleated_fraction=float(np.mean([v < 0 for v in ids])) if ids else None)
    json.dump(rec, open(sys.argv[2], "w"), indent=1)
    print(json.dumps(rec))


if __name__ == "__main__":
    main()
