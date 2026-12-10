#!/usr/bin/env python3
"""sweeptest.py - verification of design_sweep (docs/design-sweep.md).

    python3 tools/design/sweeptest.py [--no-cad] [--no-bo] [--wait-seconds S]       (make test-design runs it)

Criteria, written 2026-10-29 before the first run, amended only openly below them:
D1 Latin hypercube. For n = 24, d = 3 and seeds 1 to 5 (plain and maximin), in every axis exactly one point falls in
   each of the 24 strata [k/24, (k+1)/24); the same seed gives the same points and another seed other points; mapped
   onto a parameter range [2, 10] every value lies in it; on a log-scaled range [1, 1000] the strata are equal in the
   logarithm (one point per decade-third of 8 strata).
D2 Grid. Levels 4 x 3 give 12 points with both ends of each range exactly present and equal spacing within 1e-12; an
   integer parameter 1 to 3 asked for 5 levels gives exactly 1, 2, 3; a log range [1, 1000] with 4 levels gives
   1, 10, 100, 1000 within 1e-9 relative.
D3 Expressions. Arithmetic, comparisons, functions and paths a.b[1] agree with Python on eight chosen cases; an
   expression that imports, reaches an underscore attribute, calls open, makes a lambda or a comprehension is refused;
   constraint margins: x <= 3 at x = 5 is 2, x >= 3 at x = 1 is 2, both are <= 0 when they hold, a boolean is 0 or 1.
D4 Jacobi. A random symmetric 5 x 5 matrix is rebuilt from its eigenpairs within 1e-10 and V is orthonormal within 1e-12.
D5 CMA-ES (pure Python), seeds 1 to 5, all of them: (a) the shifted quadratic sum (x_i - c_i)^2 in 4 axes on [-5, 5],
   c = (1.5, -2, 0.5, 3): within 1500 evaluations f < 1e-6 and every |x_i - c_i| < 1e-3; (b) Branin on [-5, 10] x [0, 15]
   (three global minima, f* = 0.397887): within 300 evaluations |f - f*| < 1e-3; (c) seeds 1 to 3, minimise
   (x - 2)^2 + (y - 2)^2 on [0, 4]^2 subject to x + y <= 2 (optimum (1, 1), f = 2) by Deb's rule: within 2000
   evaluations a feasible point with f - 2 < 1e-3 and |x - 1|, |y - 1| < 0.03.
D6 Bayesian optimiser (numpy), seeds 1 to 3, all of them: Branin within 60 evaluations reaches f - f* < 0.05.
D7 A sweep through the nested stdio session (a stub server whose tool returns the volume pi r^2 h): (a) 20 LHS points
   over two parameters, a derived parameter and a string placeholder: every table volume equals pi r^2 h within 1e-12
   relative and the argument the tool saw carries the number as a number; (b) the constraint volume <= V0 marks exactly
   the points a direct check marks; (c) the CMA-ES sweep minimising (volume - 500)^2 reaches |volume - 500| < 1e-3 within
   600 evaluations; (d) a tool that fails for some points gives status failed with its message, the sweep goes on, and
   the failed points are not feasible; (e) an unknown tool is refused before any evaluation; three evaluations that
   fail with one message stop the sweep as template_error; (f) max_evaluations is honoured exactly and a time budget
   shorter than the work stops early with stopped time_budget; (g) workers 3 give the same table as workers 1 on a
   grid; (h) two objectives give a Pareto set equal to the direct non-dominated set; (i) a sweep inside a template is
   refused; (j) the Bayesian optimiser through the sweep (seed 1, 40 evaluations) minimising (volume - 500)^2 with the
   constraint r <= 2.5 (the stub's volume pi r^2 h reaches 500 inside it) ends with |volume - 500| < 5 and a feasible
   best point.
Amended openly after the first run (2026-10-29): the first run failed D5(b) and found a fault in the optimiser (samples
outside the unit cube were evaluated at their clipped copies without cost, so the search could walk out of the box and
stall: seed 4 stayed 0.96 above f*; the reference cmaes of bo.py reached 1e-7 on all five seeds); it was fixed in
optim.py (a sample outside is drawn again, then ranked after every sample inside), not in the criterion, and D5(a), (b)
and D6 passed after it. D5(c) and D7(c) failed on their budgets, not on a fault: at 600 evaluations the constrained
quadratic stood at f - 2 = 5.9e-7, 9.5e-4 and 3.1e-2 for seeds 1 to 3 (an optimum on an active constraint is approached
linearly and slowly: 1e-9 to 2e-4 at 1000, below 1e-11 at 2000 for seeds 1 to 5), and the flat-valley objective
(volume - 500)^2 stood at 1.4e-3 after 300 evaluations (the numpy cmaes of bo.py: 1.4e-3 on the same seed, 1.1e-2 on
another; both below 1e-6 at 600). The budgets are now 2000 evaluations for D5(c) and 600 for D7(c); the tolerances are
unchanged.
D7(j) failed at 107 on its first run because the criterion's premise was wrong: calc_req's h runs only from 5 to 20, so
with r <= 2.5 the volume cannot exceed pi 2.5^2 20 = 392.7 and the optimiser's 392.7 (107.3 from 500) was the true
constrained optimum. The test now gives h the range 10 to 30 (pi 2.5^2 30 = 589.0 reaches 500); the criterion is unchanged.
D8 CAD, on a machine with Open CASCADE and the built program (skipped and said so otherwise): a rectangle in the xz
   plane from radius r to r + w and height 30 mm revolved a full turn about z has the volume 2 pi (r + w / 2) w 30; a
   4 x 3 grid over r in [8, 20] and w in [1, 4] gives all 12 volumes within 1e-9 relative with a closed STL, through
   the nested session of openphysics-mcp; the straight revolve_profile_shell of inner radius r, wall w and length 40
   has pi 40 w (2 r + w) over 6 LHS points within 1e-9; the minimum of the volume over the grid (w has the levels 1, 2.5, 4)
   subject to w >= 2 is at r = 8, w = 2.5; and the same grid asked of the tool design_sweep of the built openphysics-mcp itself answers the
   same volumes.
D9 (written after an exploratory run of 2026-10-29 that gave 7.5e-5 for seed 1, so seed 1 is not independent of it;
   seeds 2 and 3 were not run before this was written) The tube of D8 with the length 30 mm, r in [8, 25], w in [0.5, 4]
   and the constraints pi r^2 >= 800 (a flow area, demonstration value), w >= 0.8 mm (a demonstration
   minimum wall) and no support needed by cad_check (powder_bed_fusion, 45 degrees, +z): minimising the volume by the
   Bayesian optimiser in 40 evaluations reaches the closed-form optimum 2 pi (r* + w*/2) w* 30 with r* = sqrt(800 / pi)
   and w* = 0.8, within 1e-3 relative, for seeds 1 to 3. (The CMA-ES sweep of the same problem, 120 evaluations, ended
   24 per cent above it: recorded in docs/design-sweep.md, not judged here.)
D10 (written 2026-11-04 before its first run) The tool design_sweep of the built openphysics-mcp in the background, with no
   CAD (so it runs on every machine): a grid of 3 levels of r_mm in [1, 2] over a template of capabilities_get, with the
   output pi r_mm^2 minimised. Started with wait_seconds 0 it answers running true; run_status with wait_seconds 300
   answers ok with the same table (columns and rows) and the same best point as the same request called without
   wait_seconds, and those three areas equal pi r^2 within 1e-12 relative. With --wait-seconds S, D8's call of the tool
   goes the same way (start with wait_seconds S, follow with run_status).
D11 (written 2026-11-08 before its first run, after the review of the package mcp-agent-tools) sweep.py's own command
   line with the stub server: --mcp naming an existing program whose path holds a space (a script, itself named with a
   space, in a folder named with a space) runs a two-point LHS sweep of calc through it, the path taken as one word;
   --mcp given as a command of several words that is not a path (the stub through python3, each word quoted) is still
   split into words and runs the same sweep; both answer ok with the same two rows, each volume pi r^2 h within 1e-12
   relative.
"""
import json
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE))
import optim  # noqa: E402
import sweep as sw  # noqa: E402

FAILS = []


def check(name, ok, detail=""):
    print("  %s %s%s" % ("PASS" if ok else "FAIL", name, (": " + detail) if detail else ""))
    if not ok:
        FAILS.append(name)


# ---------------------------------------------------------------------------------------------------------------------
# the stub MCP server (python3 sweeptest.py --stub): tools calc, slow, flaky

def stub():
    for line in sys.stdin:
        m = json.loads(line)
        if "id" not in m:
            continue
        meth, mid = m["method"], m["id"]
        if meth == "initialize":
            res = {"protocolVersion": "2025-06-18", "capabilities": {"tools": {}}, "serverInfo": {"name": "stub", "version": "1"}}
        elif meth == "tools/list":
            res = {"tools": [{"name": n, "inputSchema": {"type": "object"}} for n in ("calc", "slow", "flaky", "echo")]}
        else:
            name, a = m["params"]["name"], m["params"]["arguments"]
            if name == "slow":
                time.sleep(a.get("s", 0.05))
            if name in ("calc", "slow"):
                v = {"ok": True, "value": {"volume": math.pi * a["r"] ** 2 * a["h"], "seen": a, "files": {"stl": "/x/%s.stl" % a.get("tag", "t")}}}
            elif name == "echo":
                v = {"ok": True, "value": {"seen": a}}
            elif a["r"] > 5:
                v = {"ok": False, "error": {"code": "INVALID_ARGUMENT", "message": "radius above 5", "hint": "smaller"}}
            else:
                v = {"ok": True, "value": {"volume": a["r"]}}
            res = {"content": [{"type": "text", "text": json.dumps(v)}], "isError": not v["ok"], "structuredContent": v}
        sys.stdout.write(json.dumps({"jsonrpc": "2.0", "id": mid, "result": res}) + "\n")
        sys.stdout.flush()


def run_sweep(req, mcp, lab="", results=None, out=None):
    tmp = Path(tempfile.mkdtemp(prefix="design-test-"))
    s = sw.Sweep(req, mcp, lab, results or str(tmp), out or str(tmp / "out"), None)
    try:
        return s.run(), tmp
    finally:
        s.close()


STUB = [sys.executable, str(Path(__file__).resolve()), "--stub"]


def calc_req(**kw):
    req = {"name": "t", "parameters": [{"name": "r", "min": 1, "max": 4, "unit": "mm"}, {"name": "h", "min": 5, "max": 20, "unit": "mm"}],
           "template": [{"id": "c", "tool": "calc", "args": {"r": "${r}", "h": "${h}", "tag": "run-${_id}-${2*r}"}}],
           "outputs": {"volume": "c.volume"}, "sampler": {"kind": "lhs", "n": 20, "seed": 3}, "max_evaluations": 20}
    req.update(kw)
    return req


# ---------------------------------------------------------------------------------------------------------------------

def d1():
    print("D1 Latin hypercube")
    ok = True
    for seed in range(1, 6):
        for mm in (False, True):
            rng = random.Random(seed)
            X = optim.lhs_maximin(24, 3, rng, 20) if mm else optim.lhs_unit(24, 3, rng)
            for j in range(3):
                strata = sorted(int(x[j] * 24) for x in X)
                ok &= strata == list(range(24))
    check("one point per stratum in every axis, seeds 1-5, plain and maximin", ok)
    a, b, c = optim.lhs_unit(10, 2, random.Random(7)), optim.lhs_unit(10, 2, random.Random(7)), optim.lhs_unit(10, 2, random.Random(8))
    check("same seed same points, other seed other points", a == b and a != c)
    req = sw.Request(calc_req(parameters=[{"name": "a", "min": 2, "max": 10}, {"name": "b", "min": 1, "max": 1000, "log": True}]))
    X = optim.lhs_unit(8, 2, random.Random(2))
    vals = [req.point(u) for u in X]
    inr = all(2 <= v["a"] <= 10 and 1 <= v["b"] <= 1000 for v in vals)
    thirds = sorted(int(math.log(v["b"]) / math.log(1000) * 8) for v in vals)
    check("values in range; log axis strata equal in the logarithm", inr and thirds == list(range(8)), str(thirds))


def d2():
    print("D2 grid")
    req = sw.Request(calc_req(parameters=[{"name": "a", "min": 0, "max": 9}, {"name": "b", "min": 1, "max": 5}],
                              sampler={"kind": "grid", "levels": {"a": 4, "b": 3}}))
    pts = sw.Sweep.grid_points(type("S", (), {"r": req})())
    a = sorted({p["a"] for p in pts})
    b = sorted({p["b"] for p in pts})
    check("12 points, ends exact, equal spacing", len(pts) == 12 and a[0] == 0 and a[-1] == 9 and b[0] == 1 and b[-1] == 5
          and max(abs((a[i + 1] - a[i]) - 3) for i in range(3)) < 1e-12 and max(abs((b[i + 1] - b[i]) - 2) for i in range(2)) < 1e-12, "%s %s" % (a, b))
    check("integer range gives 1, 2, 3", optim.grid_levels(1, 3, 5, False, True) == [1, 2, 3])
    lv = optim.grid_levels(1, 1000, 4, True)
    check("log levels 1, 10, 100, 1000", all(abs(x / y - 1) < 1e-9 for x, y in zip(lv, [1, 10, 100, 1000])), str(lv))


def d3():
    print("D3 expressions")
    ns = {"x": 5.0, "a": {"b": [10, 20, 30]}, "n": 3}
    cases = ["x * 2 + 1", "x ** 2 - n", "max(x, 7) / 2", "sqrt(x * 5)", "a.b[1] + n", "x > 4 and n < 4", "abs(-x) if n == 3 else 0", "pi * x ** 2"]
    ok = all(abs(sw.evaluate_expr(c, ns) - eval(c, {"__builtins__": {}}, {"pi": math.pi, "sqrt": math.sqrt, "max": max, "abs": abs, **ns, "a": type("A", (), {"b": ns["a"]["b"]})})) < 1e-12 for c in cases)
    check("eight cases agree with Python", ok)
    bad = ["__import__('os').system('true')", "a.__class__", "open('f')", "(lambda: 1)()", "[i for i in range(3)]", "x.real", "a['b'][5]", "unknown + 1"]
    refused = 0
    for b in bad:
        try:
            sw.evaluate_expr(b, ns)
        except sw.ExprError:
            refused += 1
    check("eight unsafe or wrong expressions refused", refused == len(bad), "%d of %d" % (refused, len(bad)))
    m = [sw.margin("x <= 3", {"x": 5}), sw.margin("x >= 3", {"x": 1}), sw.margin("x <= 3", {"x": 2}), sw.margin("x >= 3", {"x": 4}),
         sw.margin("x == 1", {"x": 1}), sw.margin("x == 1", {"x": 2})]
    check("constraint margins", m[:2] == [2, 2] and m[2] <= 0 and m[3] <= 0 and m[4:] == [0.0, 1.0], str(m))


def d4():
    print("D4 Jacobi eigen")
    rng = random.Random(4)
    n = 5
    A = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            A[i][j] = A[j][i] = rng.uniform(-2, 2)
    w, V = optim.jacobi_eigh(A)
    rec = max(abs(sum(V[i][k] * w[k] * V[j][k] for k in range(n)) - A[i][j]) for i in range(n) for j in range(n))
    orth = max(abs(sum(V[k][i] * V[k][j] for k in range(n)) - (1.0 if i == j else 0.0)) for i in range(n) for j in range(n))
    check("A = V diag(w) V^T within 1e-10, V orthonormal within 1e-12", rec < 1e-10 and orth < 1e-12, "%.1e %.1e" % (rec, orth))


def branin(x1, x2):
    a, b, c, r, s, t = 1.0, 5.1 / (4 * math.pi ** 2), 5 / math.pi, 6.0, 10.0, 1 / (8 * math.pi)
    return a * (x2 - b * x1 ** 2 + c * x1 - r) ** 2 + s * (1 - t) * math.cos(x1) + s


BRANIN_MIN = 0.397887357729738


def d5():
    print("D5 CMA-ES")
    c = [1.5, -2.0, 0.5, 3.0]
    ok, worst = True, 0.0
    for seed in range(1, 6):
        best = [1e9, None]

        def ev(X):
            out = []
            for u in X:
                x = [-5 + 10 * v for v in u]
                f = sum((xi - ci) ** 2 for xi, ci in zip(x, c))
                if f < best[0]:
                    best[:] = [f, x]
                out.append((0, f))
            return out
        n = optim.cmaes(ev, 4, random.Random(seed), 1500)
        dx = max(abs(a - b) for a, b in zip(best[1], c))
        ok &= best[0] < 1e-6 and dx < 1e-3 and n <= 1500
        worst = max(worst, best[0])
    check("(a) shifted quadratic, 4-D, 1500 evaluations, 5 seeds", ok, "worst f %.1e" % worst)
    ok, worst = True, 0.0
    for seed in range(1, 6):
        best = [1e9]

        def ev(X):
            out = []
            for u in X:
                f = branin(-5 + 15 * u[0], 15 * u[1])
                best[0] = min(best[0], f)
                out.append((0, f))
            return out
        optim.cmaes(ev, 2, random.Random(seed), 300)
        ok &= abs(best[0] - BRANIN_MIN) < 1e-3
        worst = max(worst, abs(best[0] - BRANIN_MIN))
    check("(b) Branin, 300 evaluations, 5 seeds", ok, "worst error %.1e" % worst)
    ok, info = True, []
    for seed in range(1, 4):
        best = [None]

        def ev(X):
            out = []
            for u in X:
                x, y = 4 * u[0], 4 * u[1]
                f, g = (x - 2) ** 2 + (y - 2) ** 2, x + y - 2
                out.append((0, f) if g <= 0 else (1, g))
                if g <= 0 and (best[0] is None or f < best[0][0]):
                    best[0] = (f, x, y)
            return out
        optim.cmaes(ev, 2, random.Random(seed), 2000)
        b = best[0]
        ok &= b is not None and b[0] - 2 < 1e-3 and abs(b[1] - 1) < 0.03 and abs(b[2] - 1) < 0.03
        info.append("%.2e" % (b[0] - 2) if b else "none")
    check("(c) constrained quadratic by Deb's rule, 2000 evaluations, 3 seeds", ok, " ".join(info))


def d6():
    print("D6 Bayesian optimiser")
    try:
        import numpy as np
        import bo
    except ImportError:
        print("  NOT RUN: numpy is not installed")
        return
    errs = []
    for seed in (1, 2, 3):
        best = [1e9]

        def f(x):
            v = branin(-5 + 15 * x[0], 15 * x[1])
            best[0] = min(best[0], v)
            return v, None
        o = bo.BO(f, 2, np.random.default_rng(seed), n_init=6)
        while len(o.X) < 60:
            o.step()
        errs.append(best[0] - BRANIN_MIN)
    check("Branin within 60 evaluations, f - f* < 0.05, 3 seeds", all(e < 0.05 for e in errs), " ".join("%.1e" % e for e in errs))


def d7():
    print("D7 sweeps through the nested session (stub server)")
    res, tmp = run_sweep(calc_req(derived={"d": "2 * r"}), STUB)
    rows = res["table"]["rows"]
    cols = res["table"]["columns"]
    ir, ih, iv = cols.index("r"), cols.index("h"), cols.index("volume")
    ok = len(rows) == 20 and all(abs(r[iv] / (math.pi * r[ir] ** 2 * r[ih]) - 1) < 1e-12 for r in rows)
    ev = json.load(open(res["files"]["evaluations_json"]))["evaluations"]
    seen_ok = all(isinstance(e["files"]["c"]["stl"], str) and e["files"]["c"]["stl"].startswith("/x/run-t-") for e in ev)
    check("(a) 20 LHS points, volumes equal pi r^2 h", ok and seen_ok and res["succeeded"] == 20 and res["stopped"] == "completed")
    echo = calc_req(template=[{"id": "c", "tool": "echo", "args": {"r": "${r}", "s": "a${r}b", "nested": {"l": ["${h}", 7]}}}], outputs={"r2": "c.seen.r"},
                    sampler={"kind": "lhs", "n": 3, "seed": 1}, max_evaluations=3)
    r2, _ = run_sweep(echo, STUB)
    seen = json.load(open(r2["files"]["evaluations_json"]))["evaluations"]
    # the nested session answers with what it saw; read it back through a second echo output
    check("(a2) a whole-string placeholder stays a number", r2["succeeded"] == 3 and all(isinstance(e["outputs"]["r2"], float) for e in seen))
    v0 = 150.0
    res, _ = run_sweep(calc_req(constraints=["volume <= %g" % v0], objective={"expr": "volume", "sense": "max"}), STUB)
    ev = json.load(open(res["files"]["evaluations_json"]))["evaluations"]
    direct = all(e["feasible"] == (math.pi * e["parameters"]["r"] ** 2 * e["parameters"]["h"] <= v0) for e in ev)
    best = max((e for e in ev if e["feasible"]), key=lambda e: e["outputs"]["volume"])
    check("(b) constraint flags equal the direct check; best is the largest feasible", direct and res["best"]["i"] == best["i"] and 0 < res["feasible"] < 20,
          "%d feasible" % res["feasible"])
    req = calc_req(parameters=[{"name": "r", "min": 1, "max": 4}, {"name": "h", "min": 10, "max": 30}], objective={"expr": "(volume - 500) ** 2"},
                   outputs={"volume": "c.volume"}, sampler={"kind": "cmaes", "seed": 2}, max_evaluations=600)
    res, _ = run_sweep(req, STUB)
    vol = res["best"]["outputs"]["volume"]
    check("(c) CMA-ES sweep reaches |volume - 500| < 1e-3 within 600 evaluations", abs(vol - 500) < 1e-3 and res["evaluations"] <= 600, "%.2e after %d" % (abs(vol - 500), res["evaluations"]))
    fl = calc_req(parameters=[{"name": "r", "min": 1, "max": 10}], template=[{"id": "c", "tool": "flaky", "args": {"r": "${r}"}}], outputs={"volume": "c.volume"},
                  constraints=["volume >= 0"], sampler={"kind": "lhs", "n": 20, "seed": 1})
    res, _ = run_sweep(fl, STUB)
    ev = json.load(open(res["files"]["evaluations_json"]))["evaluations"]
    failed = [e for e in ev if e["status"] == "failed"]
    check("(d) failing points are recorded, not feasible, the sweep goes on",
          len(ev) == 20 and failed and all(not e["feasible"] and "radius above 5" in e["error"] for e in failed)
          and all(e["parameters"]["r"] > 5 for e in failed) and all(e["parameters"]["r"] <= 5 for e in ev if e["status"] == "ok"), "%d failed" % len(failed))
    try:
        run_sweep(calc_req(template=[{"id": "c", "tool": "nosuch", "args": {}}]), STUB)
        check("(e) unknown tool refused", False)
    except sw.SweepError as e:
        check("(e) unknown tool refused before any evaluation", "nosuch" in str(e))
    allbad = calc_req(template=[{"id": "c", "tool": "flaky", "args": {"r": 9}}], outputs={"volume": "c.volume"}, max_evaluations=50,
                      sampler={"kind": "lhs", "n": 50, "seed": 1})
    res, _ = run_sweep(allbad, STUB)
    check("(e2) three identical failures stop the sweep as template_error", res["stopped"] == "template_error" and res["evaluations"] < 10 and "radius above 5" in res["error_sample"], str(res["evaluations"]))
    res, _ = run_sweep(calc_req(sampler={"kind": "lhs", "n": 7, "seed": 1}, max_evaluations=7), STUB)
    check("(f) max_evaluations honoured exactly", res["evaluations"] == 7)
    slow = calc_req(template=[{"id": "c", "tool": "slow", "args": {"r": "${r}", "h": "${h}", "s": 0.1}}], time_budget_s=1, max_evaluations=100,
                    sampler={"kind": "lhs", "n": 100, "seed": 1})
    res, _ = run_sweep(slow, STUB)
    check("(f2) a time budget shorter than the work stops early", res["stopped"] == "time_budget" and 3 <= res["evaluations"] < 100, "%d in %.1f s" % (res["evaluations"], res["seconds"]))
    g = calc_req(sampler={"kind": "grid", "levels": 4}, max_evaluations=16)
    a, _ = run_sweep(g, STUB)
    b, _ = run_sweep(dict(g, workers=3), STUB)
    same = a["table"]["rows"] == b["table"]["rows"]
    check("(g) workers 3 give the same table as workers 1", same and a["evaluations"] == 16, "16 points")
    mo = calc_req(objectives=[{"expr": "volume", "sense": "min"}, {"expr": "r", "sense": "max"}], sampler={"kind": "lhs", "n": 30, "seed": 5}, max_evaluations=30)
    res, _ = run_sweep(mo, STUB)
    ev = [e for e in json.load(open(res["files"]["evaluations_json"]))["evaluations"]]
    dom = lambda a, b: a[0] <= b[0] and a[1] >= b[1] and (a[0] < b[0] or a[1] > b[1])
    pts = [(e["i"], e["objective"]) for e in ev]
    direct = {i for i, o in pts if not any(dom(p, o) for j, p in pts if j != i)}
    check("(h) Pareto set equals the direct non-dominated set", {p["i"] for p in res["pareto"]} == direct and 1 < len(direct) < 30, "%d of 30" % len(direct))
    bq = calc_req(parameters=[{"name": "r", "min": 1, "max": 4}, {"name": "h", "min": 10, "max": 30}], objective={"expr": "(volume - 500) ** 2"}, constraints=["r <= 2.5"], sampler={"kind": "bo", "seed": 1}, max_evaluations=40)
    try:
        res, _ = run_sweep(bq, STUB)
        b = res["best"]
        check("(j) Bayesian optimiser through the sweep: |volume - 500| < 5, feasible", b is not None and abs(b["outputs"]["volume"] - 500) < 5 and b["feasible"] and res["evaluations"] == 40,
              "%.2e" % abs(b["outputs"]["volume"] - 500) if b else "no feasible point")
    except ImportError:
        print("  NOT RUN: (j) needs numpy")
    try:
        run_sweep(calc_req(template=[{"id": "c", "tool": "design_sweep", "args": {}}]), STUB)
        check("(i) nested sweep refused", False)
    except sw.SweepError:
        check("(i) a sweep inside a template is refused", True)


# ---------------------------------------------------------------------------------------------------------------------

def d8():
    print("D8 CAD sweeps")
    lab = os.environ.get("DESIGN_LAB", str(ROOT))
    mcp_path = os.environ.get("DESIGN_MCP", str(Path(lab) / "openphysics-mcp"))
    if not (Path(lab) / "build" / "openphysics-cad").exists() or not Path(mcp_path).exists():
        print("  NOT RUN: %s/build/openphysics-cad or %s is not built (make cad && make build/openphysics-cad openphysics-mcp)" % (lab, mcp_path))
        return
    tmp = Path(tempfile.mkdtemp(prefix="design-cad-"))
    L = 30.0
    rect = {"id": "s", "op": "sketch", "plane": "xz"}
    rect["points_mm"] = [["${r_mm}", 0], ["${r_mm + w_mm}", 0], ["${r_mm + w_mm}", L], ["${r_mm}", L]]
    req = {"name": "rev", "parameters": [{"name": "r_mm", "min": 8, "max": 20, "unit": "mm"}, {"name": "w_mm", "min": 1, "max": 4, "unit": "mm"}],
           "template": [{"id": "part", "tool": "cad_part", "args": {"name": "${_id}", "model": {"features": [
               rect, {"id": "body", "op": "revolve", "sketch": "s", "axis": "z"}], "result": "body"}}}],
           "outputs": {"volume_mm3": "part.part.volume_mm3", "closed": "part.stl.closed_manifold",
                       "exact_mm3": "2 * pi * (r_mm + w_mm / 2) * w_mm * %g" % L},
           "objective": {"expr": "volume_mm3", "sense": "min"}, "constraints": ["w_mm >= 2"],
           "sampler": {"kind": "grid", "levels": {"r_mm": 4, "w_mm": 3}}, "max_evaluations": 12}
    t = time.time()
    res, _ = run_sweep(req, [mcp_path], lab, str(tmp / "res"), str(tmp / "out"))
    cols = res["table"]["columns"]
    iv, ie, ic = cols.index("volume_mm3"), cols.index("exact_mm3"), cols.index("closed")
    rows = res["table"]["rows"]
    worst = max(abs(r[iv] / r[ie] - 1) for r in rows) if rows else 1
    check("12 revolved volumes equal 2 pi (r + w/2) w L within 1e-9, STL closed", len(rows) == 12 and res["succeeded"] == 12 and worst < 1e-9 and all(r[ic] == 1 for r in rows),
          "worst %.1e, %.0f s" % (worst, time.time() - t))
    b = res["best"]
    check("minimum of the volume subject to w >= 2 is r = 8, w = 2.5", b is not None and abs(b["parameters"]["r_mm"] - 8) < 1e-12 and abs(b["parameters"]["w_mm"] - 2.5) < 1e-12,
          "best %s" % (b and b["parameters"]))
    shell = {"name": "shell", "parameters": [{"name": "r_mm", "min": 8, "max": 20}, {"name": "w_mm", "min": 1, "max": 4}],
             "template": [{"id": "part", "tool": "cad_part", "args": {"name": "${_id}", "model": {"features": [
                 {"id": "sh", "op": "revolve_profile_shell", "contour_mm": [[0, "${r_mm}"], [40, "${r_mm}"]], "contour_curve": "polyline", "wall_mm": "${w_mm}"}], "result": "sh"}}}],
             "outputs": {"volume_mm3": "part.part.volume_mm3", "exact_mm3": "pi * 40 * w_mm * (2 * r_mm + w_mm)"},
             "sampler": {"kind": "lhs", "n": 6, "seed": 1}, "max_evaluations": 6}
    res, _ = run_sweep(shell, [mcp_path], lab, str(tmp / "res"), str(tmp / "out2"))
    cols = res["table"]["columns"]
    iv, ie = cols.index("volume_mm3"), cols.index("exact_mm3")
    worst = max(abs(r[iv] / r[ie] - 1) for r in res["table"]["rows"]) if res["table"]["rows"] else 1
    check("6 straight profile shells equal pi 40 w (2 r + w) within 1e-9", res["succeeded"] == 6 and worst < 1e-9, "worst %.1e%s" % (worst, "" if res["succeeded"] == 6 else " " + str(res.get("error_sample"))))
    tube = {"name": "tubemin", "parameters": [{"name": "r_mm", "min": 8, "max": 25, "unit": "mm"}, {"name": "w_mm", "min": 0.5, "max": 4, "unit": "mm"}],
            "template": [{"id": "part", "tool": "cad_part", "args": {"name": "${_id}", "model": {"features": [
                dict(rect), {"id": "body", "op": "revolve", "sketch": "s", "axis": "z"}], "result": "body"}}},
                {"id": "chk", "tool": "cad_check", "args": {"name": "${_id}-chk", "part": "${_id}", "process": "powder_bed_fusion", "overhang_deg": 45, "min_wall_mm": 0.8}}],
            "outputs": {"volume_mm3": "part.part.volume_mm3", "flow_area_mm2": "pi * r_mm ** 2"},
            "objective": {"expr": "volume_mm3", "sense": "min"}, "constraints": ["flow_area_mm2 >= 800", "w_mm >= 0.8", "not chk.needs_support"],
            "sampler": {"kind": "bo", "seed": 1}, "max_evaluations": 40}
    opt = 2 * math.pi * (math.sqrt(800 / math.pi) + 0.4) * 0.8 * L
    errs = []
    for seed in (1, 2, 3):
        tube["sampler"]["seed"] = seed
        tube["name"] = "tubemin%d" % seed
        res, _ = run_sweep(tube, [mcp_path], lab, str(tmp / "res"), str(tmp / ("out-bo%d" % seed)))
        errs.append(res["best"]["objective"] / opt - 1 if res["best"] else 9.9)
    check("D9 constrained tube by the Bayesian optimiser: within 1e-3 of the closed-form optimum, 40 evaluations, 3 seeds", all(abs(e) < 1e-3 for e in errs), " ".join("%.1e" % e for e in errs))
    # the tool design_sweep of the built server itself (with --wait-seconds S, in the background and followed by run_status)
    small = dict(req, name="viatool", sampler={"kind": "grid", "levels": {"r_mm": 2, "w_mm": 2}}, max_evaluations=4)
    _, sc = tool_sweep(mcp_path, lab, tmp, small, WAIT_SECONDS)
    val = sc.get("value", {})
    rows = val.get("table", {}).get("rows", [])
    cols = val.get("table", {}).get("columns", [])
    worst = max((abs(r[cols.index("volume_mm3")] / r[cols.index("exact_mm3")] - 1) for r in rows), default=1)
    check("the tool design_sweep of openphysics-mcp answers the same volumes", sc.get("ok") is True and len(rows) == 4 and worst < 1e-9,
          "worst %.1e %s" % (worst, "" if sc.get("ok") else json.dumps(sc)[:300]))
    shutil.rmtree(tmp, ignore_errors=True)


def tool_sweep(mcp_path, lab, tmp, request, wait_seconds=None, timeout=600):
    """(the call's first answer, the final answer) of the tool design_sweep of the built server; with wait_seconds the sweep
    runs in the background (the call answers running true after at most that long) and run_status follows it until it
    ends (docs/design-sweep.md); a sweep still computing after timeout is answered as a failure with code TIMEOUT"""
    p = subprocess.Popen([mcp_path, "--embedded", "--workspace", str(tmp / "ws"), "--lab", lab, "--lab-results", str(tmp / "res2")], stdin=subprocess.PIPE,
                         stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    def ask(rid, method, params):
        p.stdin.write(json.dumps({"jsonrpc": "2.0", "id": rid, "method": method, "params": params}) + "\n")
        p.stdin.flush()
        while True:
            line = p.stdout.readline()
            if not line:
                raise EOFError("openphysics-mcp closed stdout")
            msg = json.loads(line)
            if msg.get("id") == rid:
                return msg.get("result", {}).get("structuredContent", {})
    try:
        ask(1, "initialize", {"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "t", "version": "1"}})
        p.stdin.write(json.dumps({"jsonrpc": "2.0", "method": "notifications/initialized"}) + "\n")
        args = dict(request) if wait_seconds is None else dict(request, wait_seconds=wait_seconds)
        first = sc = ask(2, "tools/call", {"name": "design_sweep", "arguments": args})
        rid, end = 3, time.time() + timeout
        while sc.get("ok") is True and sc.get("value", {}).get("running") is True and time.time() < end:
            sc = ask(rid, "tools/call", {"name": "run_status", "arguments": {"tool": "design_sweep", "name": request["name"],
                                                                             "wait_seconds": max(1, min(300, end - time.time()))}})
            rid += 1
        v = sc.get("value") or {}
        if sc.get("ok") is True and v.get("running") is True:   # still computing at the timeout: a failure, never its state
            sc = {"ok": False, "error": {"code": "TIMEOUT", "message": "design_sweep %s still computing after %g s in the background (%s; log %s)"
                                         % (request["name"], timeout, v.get("folder"), v.get("log_path"))}}
        return first, sc
    finally:
        p.stdin.close()
        p.wait(timeout=60)


def d10():
    print("D10 design_sweep in the background through the built server")
    lab = os.environ.get("DESIGN_LAB", str(ROOT))
    mcp_path = os.environ.get("DESIGN_MCP", str(Path(lab) / "openphysics-mcp"))
    if not Path(mcp_path).exists():
        print("  NOT RUN: %s is not built (make openphysics-mcp)" % mcp_path)
        return
    tmp = Path(tempfile.mkdtemp(prefix="design-bg-"))
    req = {"name": "bgsweep", "parameters": [{"name": "r_mm", "min": 1, "max": 2, "unit": "mm"}],
           "template": [{"id": "c", "tool": "capabilities_get", "args": {}}], "outputs": {"area_mm2": "pi * r_mm ** 2"},
           "objective": {"expr": "area_mm2", "sense": "min"}, "sampler": {"kind": "grid", "levels": {"r_mm": 3}}, "max_evaluations": 3}
    _, waited = tool_sweep(mcp_path, lab, tmp, req)
    first, bg = tool_sweep(mcp_path, lab, tmp, req, wait_seconds=0, timeout=300)
    tw, tb = waited.get("value", {}).get("table", {}), bg.get("value", {}).get("table", {})
    rows, cols = tb.get("rows", []), tb.get("columns", [])
    worst = max((abs(r[cols.index("area_mm2")] / (math.pi * r[cols.index("r_mm")] ** 2) - 1) for r in rows), default=1) if "area_mm2" in cols else 1
    check("D10 started with wait_seconds 0 the sweep answers running", first.get("ok") is True and first.get("value", {}).get("running") is True,
          json.dumps(first)[:200])
    check("D10 run_status answers the table and best point of the call that waits", bg.get("ok") is True and waited.get("ok") is True and
          tb.get("columns") == tw.get("columns") and tb.get("rows") == tw.get("rows") and len(rows) == 3 and
          bg["value"].get("best") == waited["value"].get("best"), "%s / %s" % (json.dumps(tb)[:200], json.dumps(tw)[:200]))
    check("D10 the three areas equal pi r^2 within 1e-12", worst < 1e-12, "worst %.1e" % worst)
    shutil.rmtree(tmp, ignore_errors=True)


def d11():
    print("D11 sweep.py's --mcp: a path that holds a space, and a command of several words")
    import shlex
    tmp = Path(tempfile.mkdtemp(prefix="design-d11-"))
    try:
        folder = tmp / "a folder with space"
        folder.mkdir()
        prog = folder / "stub server"
        prog.write_text("#!/bin/sh\nexec %s %s --stub \"$@\"\n" % (shlex.quote(sys.executable), shlex.quote(str(Path(__file__).resolve()))))
        prog.chmod(0o755)
        req = tmp / "request.json"
        req.write_text(json.dumps(calc_req(sampler={"kind": "lhs", "n": 2, "seed": 1}, max_evaluations=2)))
        answers = {}
        for key, mcp in (("path", str(prog)), ("words", " ".join(shlex.quote(w) for w in STUB))):
            p = subprocess.run([sys.executable, str(HERE / "sweep.py"), str(req), "--mcp", mcp, "--out", str(tmp / ("out_" + key)),
                                "--results", str(tmp)], capture_output=True, text=True, timeout=120)
            lines = [ln for ln in p.stdout.splitlines() if ln.startswith("{")]
            answers[key] = json.loads(lines[-1]) if lines else {"ok": False, "error": (p.stdout + p.stderr)[-300:]}
        tables = {k: (a.get("value") or {}).get("table") or {} for k, a in answers.items()}

        def worst(tb):
            cols, rows = tb.get("columns", []), tb.get("rows", [])
            if not rows or not {"r", "h", "volume"} <= set(cols):
                return 1.0
            return max(abs(r[cols.index("volume")] / (math.pi * r[cols.index("r")] ** 2 * r[cols.index("h")]) - 1) for r in rows)
        check("D11 a program whose path holds a space is run as one word", answers["path"].get("ok") is True and
              len(tables["path"].get("rows", [])) == 2 and worst(tables["path"]) < 1e-12, json.dumps(answers["path"])[:200])
        check("D11 a command of several words that is not a path is still split", answers["words"].get("ok") is True and
              len(tables["words"].get("rows", [])) == 2 and worst(tables["words"]) < 1e-12, json.dumps(answers["words"])[:200])
        check("D11 both give the same two rows", tables["path"].get("columns") == tables["words"].get("columns") and
              tables["path"].get("rows") == tables["words"].get("rows"), "%s / %s" % (tables["path"].get("rows"), tables["words"].get("rows")))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


# --wait-seconds S: D8's call of the tool design_sweep runs in the background, followed by run_status
WAIT_SECONDS = float(sys.argv[sys.argv.index("--wait-seconds") + 1]) if "--wait-seconds" in sys.argv[:-1] else None


def main():
    if "--stub" in sys.argv:
        return stub()
    for f in (d1, d2, d3, d4, d5):
        f()
    if "--no-bo" not in sys.argv:
        d6()
    d7()
    if "--no-cad" not in sys.argv:
        d8()
    d10()
    d11()
    print("\n%s" % ("ALL PASSED" if not FAILS else "FAILED: " + ", ".join(FAILS)))
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
