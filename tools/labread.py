#!/usr/bin/env python3
"""Read a physics-lab result (src/lab/labio.h) into Python: the header, and any frame as parts with NumPy fields.

    from labread import LabFile
    f = LabFile('run.lab')
    print(f.header['title'], len(f), f.times)
    fr = f.frame(-1)                         # the last frame
    gas = fr['gas']                          # a part: fr[name]
    rho = gas.fields['rho']                  # one value per cell (blocks), point or node
    x, y = gas.cell_centres()                # for block parts
    i = rho.argmax(); print(x[i], y[i])

Command line: python3 tools/labread.py RUN.lab [FIELD]  prints parts, fields and where each field peaks.
NumPy is the only requirement (as for the other tools that use it).
"""
import sys
from pathlib import Path

import numpy as np

# LabFile and Part live in the repository's Python package since 2026-11-07 (python/openphysicsai/readers.py,
# docs/python.md), unchanged; this file keeps its names and its command line for the scripts that use them.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "python"))
from openphysicsai.readers import LabFile, Part  # noqa: E402,F401


if __name__ == '__main__':
    f = LabFile(sys.argv[1])
    fr = f.frame(-1)
    print('%s: %d frames, t = %.6g s at the last' % (f.header.get('title', ''), len(f), f.times[-1]))
    for name, p in fr.items():
        print('part %s (%s)' % (name, {1: 'blocks', 2: 'points', 3: 'cells'}[p.kind]))
        centres = p.cell_centres() if p.kind == 1 else None
        for fn, v in p.fields.items():
            if len(sys.argv) > 2 and fn != sys.argv[2]:
                continue
            i = int(np.argmax(v))
            where = (' at (%.4g, %.4g)' % (centres[0][i], centres[1][i])) if centres is not None else ''
            print('  %-10s %.6g to %.6g, largest%s' % (fn, v.min(), v.max(), where))
