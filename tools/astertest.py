#!/usr/bin/env python3
"""astertest.py - GOALS.md G26 step 4: Code_Aster through tools/engines/aster.py, cases A1 to A7 against closed forms
and CalculiX. The criteria are GOALS.md's, fixed before the first run; this file only computes them.

    python3 tools/astertest.py [--node surface] [--keep]

Code_Aster runs on the compute node (tools/remote.py); CalculiX 2.23 for A3 runs on this Mac
(~/.navier-eval-tools/ccx-env/bin/ccx, or $CCX). Units: mm, N, MPa, t/mm^3.
"""
import json, math, os, re, shutil, subprocess, sys, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools" / "engines"))
import aster  # noqa: E402

PI = math.pi
E, NU = 200000.0, 0.3
failures = []


def check(ok, what):
    print(("  ok    " if ok else "  FAIL  ") + what, flush=True)
    if not ok:
        failures.append(what)
    return ok


# ---- meshes -------------------------------------------------------------------------------------------------------

def annulus_quad8(a, b, th0, th1, nr, nt, rgrade=1.0):
    """QUAD8 mesh of the annular sector a<r<b, th0<th<th1: nodes, elements, and the (i, j) grid index of each node
    (i radial in 0..2nr, j angular in 0..2nt). rgrade: ratio of the outermost to the innermost element's radial size"""
    q = rgrade ** (1.0 / max(nr - 1, 1))
    w = [q ** k for k in range(nr)]
    rs = [a]
    for k in range(nr):
        rs.append(rs[-1] + (b - a) * w[k] / sum(w))
    rs[-1] = b
    R = []
    for k in range(nr):
        R += [rs[k], 0.5 * (rs[k] + rs[k + 1])]
    R.append(b)
    T = [th0 + (th1 - th0) * j / (2 * nt) for j in range(2 * nt + 1)]
    idx, nodes = {}, []

    def node(i, j):
        if (i, j) not in idx:
            idx[(i, j)] = len(nodes)
            nodes.append([R[i] * math.cos(T[j]), R[i] * math.sin(T[j])])
        return idx[(i, j)]

    els = []
    for i in range(nr):
        for j in range(nt):
            I, J = 2 * i, 2 * j
            els.append(["QUAD8", [node(I, J), node(I + 2, J), node(I + 2, J + 2), node(I, J + 2),
                                  node(I + 1, J), node(I + 2, J + 1), node(I + 1, J + 2), node(I, J + 1)]])
    return nodes, els, idx, R, T


def rect_quad8(x0, x1, y0, y1, nx, ny):
    idx, nodes = {}, []

    def node(i, j):
        if (i, j) not in idx:
            idx[(i, j)] = len(nodes)
            nodes.append([x0 + (x1 - x0) * i / (2 * nx), y0 + (y1 - y0) * j / (2 * ny)])
        return idx[(i, j)]

    els = []
    for i in range(nx):
        for j in range(ny):
            I, J = 2 * i, 2 * j
            els.append(["QUAD8", [node(I, J), node(I + 2, J), node(I + 2, J + 2), node(I, J + 2),
                                  node(I + 1, J), node(I + 2, J + 1), node(I + 1, J + 2), node(I, J + 1)]])
    return nodes, els, idx


# ---- the cases ----------------------------------------------------------------------------------------------------

def a1():
    L, h, b, nx, ny, nz = 100.0, 10.0, 10.0, 40, 4, 4
    nid = lambda i, j, k: i + (nx + 1) * (j + (ny + 1) * k)
    nodes = [[L * i / nx, -b / 2 + b * j / ny, -h / 2 + h * k / nz] for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)]
    els, root, tip = [], [], []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                els.append(["HEXA8", [nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                                      nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)]])
    for k in range(nz):
        for j in range(ny):
            root.append(len(els))
            els.append(["QUAD4", [nid(0, j, k), nid(0, j, k + 1), nid(0, j + 1, k + 1), nid(0, j + 1, k)]])
    for k in range(nz):
        for j in range(ny):
            tip.append(len(els))
            els.append(["QUAD4", [nid(nx, j, k), nid(nx, j + 1, k), nid(nx, j + 1, k + 1), nid(nx, j, k + 1)]])
    vol = [i for i, e in enumerate(els) if e[0] == "HEXA8"]
    # the load is shear along -z, the beam's height h along z: I = b h^3 / 12
    return {"model": "3d", "mesh": {"nodes_mm": nodes, "elements": els, "element_groups": {"solid": vol, "root": root, "tip": tip}, "quadratic": True},
            "materials": [{"elements": "all", "youngs_modulus_mpa": E, "poisson_ratio": NU}],
            "supports": [{"nodes": "root", "dx_mm": 0, "dy_mm": 0, "dz_mm": 0}],
            "loads": [{"faces": "tip", "traction_mpa": [0, 0, -100.0 / (b * h)]}],
            "analysis": {"kind": "static"}, "output": {"node_groups": ["tip"]}}


def kirsch_exprs(S, a):
    """Kirsch's exact traction on a circle of the outer boundary, as Code_Aster formulas of X and Y"""
    r2 = "(X*X+Y*Y)"
    c, s = "(X/sqrt%s)" % r2, "(Y/sqrt%s)" % r2
    c2, s2 = "((X*X-Y*Y)/%s)" % r2, "(2*X*Y/%s)" % r2
    A2, A4 = "(%r/%s)" % (a * a, r2), "(%r/(%s*%s))" % (a ** 4, r2, r2)
    srr = "(%r/2*(1-%s)+%r/2*(1-4*%s+3*%s)*%s)" % (S, A2, S, A2, A4, c2)
    stt = "(%r/2*(1+%s)-%r/2*(1+3*%s)*%s)" % (S, A2, S, A4, c2)
    srt = "(-%r/2*(1+2*%s-3*%s)*%s)" % (S, A2, A4, s2)
    sxx = "(%s*%s*%s+%s*%s*%s-2*%s*%s*%s)" % (srr, c, c, stt, s, s, srt, s, c)
    syy = "(%s*%s*%s+%s*%s*%s+2*%s*%s*%s)" % (srr, s, s, stt, c, c, srt, s, c)
    sxy = "((%s-%s)*%s*%s+%s*(%s*%s-%s*%s))" % (srr, stt, s, c, srt, c, c, s, s)
    return ["%s*%s+%s*%s" % (sxx, c, sxy, s), "%s*%s+%s*%s" % (sxy, c, syy, s)]


def a2():
    a, b, S = 10.0, 50.0, 100.0
    nr, nt = 24, 48
    nodes, els, idx, R, T = annulus_quad8(a, b, 0.0, PI / 2, nr, nt, rgrade=6.0)
    outer = []
    for j in range(nt):
        outer.append(len(els))
        els.append(["SEG3", [idx[(2 * nr, 2 * j)], idx[(2 * nr, 2 * j + 2)], idx[(2 * nr, 2 * j + 1)]]])
    ysym = [n for (i, j), n in idx.items() if j == 0]
    xsym = [n for (i, j), n in idx.items() if j == 2 * nt]
    return {"model": "plane_stress",
            "mesh": {"nodes_mm": nodes, "elements": els, "element_groups": {"outer": outer},
                     "node_groups": {"ysym": ysym, "xsym": xsym, "p_top": [idx[(0, 2 * nt)]], "p_side": [idx[(0, 0)]], "p_out": [idx[(2 * nr, 0)]]}},
            "materials": [{"elements": "all", "youngs_modulus_mpa": E, "poisson_ratio": NU}],
            "supports": [{"nodes": "ysym", "dy_mm": 0}, {"nodes": "xsym", "dx_mm": 0}],
            "loads": [{"faces": "outer", "traction_formula_mpa": kirsch_exprs(S, a)}],
            "analysis": {"kind": "static"}, "output": {"node_groups": ["p_top", "p_side", "p_out"]}}


def cring_mesh():
    nodes, els, idx, R, T = annulus_quad8(10.0, 20.0, 0.0, PI, 6, 60)
    # coordinates rounded to 1e-12 mm, the same for both codes: CalculiX reads at most 20 characters a field
    nodes = [[round(x, 12) + 0.0, round(y, 12) + 0.0] for x, y in nodes]
    mid_r = 6  # grid index of r = 15 (2 nr / 2)
    groups = {"end0": [idx[(mid_r, 0)]], "end1": [idx[(mid_r, 120)]], "apex": [idx[(mid_r, 60)]], "apex_in": [idx[(0, 60)]], "all": list(range(len(nodes)))}
    return nodes, els, groups


def a3():
    nodes, els, groups = cring_mesh()
    return {"model": "plane_strain", "mesh": {"nodes_mm": nodes, "elements": els, "node_groups": groups},
            "materials": [{"elements": "all", "youngs_modulus_mpa": E, "poisson_ratio": NU}],
            "supports": [{"nodes": "apex", "dx_mm": 0, "dy_mm": 0}, {"nodes": "apex_in", "dx_mm": 0}],
            "loads": [{"nodes": "end0", "force_n": [100.0, 0]}, {"nodes": "end1", "force_n": [-100.0, 0]}],
            "analysis": {"kind": "static"}, "output": {"node_groups": ["all"]}}


def lame_bore(p, a, b):
    """plane-strain Lame: the bore's radial displacement under internal pressure p"""
    return (1 + NU) * p * a / (E * (b * b - a * a)) * ((1 - 2 * NU) * a * a + b * b)


def first_yield_pressure(a, b, sy):
    k = a * a / (b * b - a * a)
    sr, st = -1.0, k * (1 + b * b / (a * a))
    sz = NU * (sr + st)
    vm = math.sqrt(0.5 * ((sr - st) ** 2 + (st - sz) ** 2 + (sz - sr) ** 2))
    return sy / vm


A4 = {"a": 10.0, "b": 20.0, "h": 2.0, "sy": 250.0, "steps": 40}


def a4():
    a, b, h = A4["a"], A4["b"], A4["h"]
    nodes, els, idx = rect_quad8(a, b, 0.0, h, 40, 2)
    py = first_yield_pressure(a, b, A4["sy"])
    u_end = 10 * lame_bore(py, a, b)
    g = lambda f: [n for (i, j), n in idx.items() if f(i, j)]
    return {"model": "axisymmetric",
            "mesh": {"nodes_mm": nodes, "elements": els,
                     "node_groups": {"bore": g(lambda i, j: i == 0), "outer": g(lambda i, j: i == 80), "bot": g(lambda i, j: j == 0), "top": g(lambda i, j: j == 4)}},
            "materials": [{"elements": "all", "youngs_modulus_mpa": E, "poisson_ratio": NU, "yield_stress_mpa": A4["sy"], "hardening_modulus_mpa": 0.0}],
            "supports": [{"nodes": "bot", "dy_mm": 0}, {"nodes": "top", "dy_mm": 0}, {"nodes": "bore", "dx_mm": u_end}],
            "analysis": {"kind": "plastic", "steps": A4["steps"]}, "output": {"node_groups": ["bore", "outer"]}, "_u_end": u_end, "_p_yield": py}


def beam(n=20, L=1000.0):
    nodes = [[L * i / n, 0.0, 0.0] for i in range(n + 1)]
    els = [["SEG2", [i, i + 1]] for i in range(n)]
    return {"nodes_mm": nodes, "elements": els, "node_groups": {"a": [0], "b": [n]}}


def a5():
    return {"model": "beam", "mesh": beam(), "section": {"rectangle_mm": [10.0, 10.0]},
            "materials": [{"elements": "all", "youngs_modulus_mpa": E, "poisson_ratio": NU}],
            "supports": [{"nodes": "a", "dx_mm": 0, "dy_mm": 0, "dz_mm": 0, "drx_rad": 0}, {"nodes": "b", "dy_mm": 0, "dz_mm": 0}],
            "loads": [{"nodes": "b", "force_n": [-1.0, 0, 0]}], "analysis": {"kind": "buckling", "modes": 4}}


def a6():
    return {"model": "beam", "mesh": beam(), "section": {"rectangle_mm": [10.0, 10.0]},
            "materials": [{"elements": "all", "youngs_modulus_mpa": E, "poisson_ratio": NU, "density_t_per_mm3": 7.85e-9}],
            "supports": [{"nodes": "a", "dx_mm": 0, "dy_mm": 0, "dz_mm": 0, "drx_rad": 0, "dry_rad": 0, "drz_rad": 0}],
            "analysis": {"kind": "modal", "modes": 4}}


def a7():
    a, n = 1000.0, 20
    nid = lambda i, j: i + (n + 1) * j
    nodes = [[a * i / n, a * j / n, 0.0] for j in range(n + 1) for i in range(n + 1)]
    els = [["QUAD4", [nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)]] for j in range(n) for i in range(n)]
    edge = [nid(i, j) for j in range(n + 1) for i in range(n + 1) if i in (0, n) or j in (0, n)]
    return {"model": "shell", "section": {"thickness_mm": 10.0},
            "mesh": {"nodes_mm": nodes, "elements": els, "element_groups": {"plate": list(range(len(els)))},
                     "node_groups": {"edge": edge, "c0": [nid(0, 0)], "c1": [nid(n, 0)], "centre": [nid(n // 2, n // 2)]}},
            "materials": [{"elements": "all", "youngs_modulus_mpa": E, "poisson_ratio": NU}],
            "supports": [{"nodes": "edge", "dz_mm": 0}, {"nodes": "c0", "dx_mm": 0, "dy_mm": 0}, {"nodes": "c1", "dy_mm": 0}],
            "loads": [{"faces": "plate", "pressure_mpa": 0.01}], "analysis": {"kind": "static"}, "output": {"node_groups": ["centre"]}}


# ---- CalculiX for A3 ----------------------------------------------------------------------------------------------

def ccx_cring(work):
    exe = os.environ.get("CCX") or str(Path.home() / ".navier-eval-tools/ccx-env/bin/ccx")
    if not Path(exe).exists():
        return None, "CalculiX not found (%s)" % exe
    nodes, els, groups = cring_mesh()
    L = ["*NODE, NSET=NALL"] + ["%d, %r, %r, 0" % (i + 1, p[0], p[1]) for i, p in enumerate(nodes)]
    L += ["*ELEMENT, TYPE=CPE8, ELSET=EALL"] + ["%d, %s" % (k + 1, ", ".join(str(n + 1) for n in e[1])) for k, e in enumerate(els)]
    L += ["*MATERIAL, NAME=STEEL", "*ELASTIC", "%.17g, %.17g" % (E, NU), "*SOLID SECTION, ELSET=EALL, MATERIAL=STEEL", "1.",
          "*BOUNDARY", "%d, 1, 2" % (groups["apex"][0] + 1), "%d, 1, 1" % (groups["apex_in"][0] + 1),
          "*STEP", "*STATIC", "*CLOAD", "%d, 1, 100." % (groups["end0"][0] + 1), "%d, 1, -100." % (groups["end1"][0] + 1),
          "*NODE PRINT, NSET=NALL", "U", "*END STEP"]
    (work / "cring.inp").write_text("\n".join(L) + "\n")
    r = subprocess.run([exe, "-i", "cring"], cwd=work, capture_output=True, text=True, timeout=600)
    dat = work / "cring.dat"
    if not dat.exists():
        return None, "CalculiX wrote no .dat: " + (r.stdout + r.stderr)[-500:]
    u = {}
    for line in dat.read_text().splitlines():
        m = re.match(r"\s*(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$", line)
        if m:
            u[int(m.group(1)) - 1] = (float(m.group(2)), float(m.group(3)))
    return u, None


# ---- the checks ---------------------------------------------------------------------------------------------------

def main():
    node = sys.argv[sys.argv.index("--node") + 1] if "--node" in sys.argv else "surface"
    work = Path(tempfile.mkdtemp(prefix="openphysics-astertest-"))
    batch = work / "batch"
    batch.mkdir()
    cases = {"a1": a1(), "a2": a2(), "a3": a3(), "a4": a4(), "a5": a5(), "a6": a6(), "a7": a7()}
    for k, v in cases.items():
        (batch / (k + ".json")).write_text(json.dumps({kk: vv for kk, vv in v.items() if not kk.startswith("_")}))
    print("Code_Aster on %s, %d cases" % (node, len(cases)), flush=True)
    out = aster.remote(batch, node)
    if not check(out.get("ok"), "the batch ran (%s)" % json.dumps(out.get("error"))[:1500]):
        print("kept", work)
        return 1
    R = out["records"]
    for k, r in R.items():
        if not r.get("ok"):
            check(False, "%s ran: %s %s" % (k, r["error"]["message"], r["error"].get("hint", "")[-1500:]))
    print("Code_Aster %s, job %s" % (next((r.get("version") for r in R.values() if r.get("version")), "?"), out["job"]))

    if R["a1"].get("ok"):
        print("A1 Timoshenko's cantilever")
        I, A, G = 10 * 10 ** 3 / 12, 100.0, E / (2 * (1 + NU))
        k = 10 * (1 + NU) / (12 + 11 * NU)
        want = 100 * 100 ** 3 / (3 * E * I) + 100 * 100 / (k * G * A)
        dz = R["a1"]["nodes"]["tip"]["displacement_mm"]["DZ"]
        got = -sum(dz) / len(dz)
        check(abs(got / want - 1) < 0.02, "tip deflection %.6f mm against %.6f (%.3f %%), %d nodes" % (got, want, 100 * (got / want - 1), len(dz)))

    if R["a2"].get("ok"):
        print("A2 Kirsch's plate")
        n = R["a2"]["nodes"]
        sxx = n["p_top"]["stress_mpa"]["SIXX"][0]
        syy = n["p_side"]["stress_mpa"]["SIYY"][0]
        ur = n["p_out"]["displacement_mm"]["DX"][0]
        a, b, S = 10.0, 50.0, 100.0
        G = E / (2 * (1 + NU))
        kap = (3 - NU) / (1 + NU)
        ur_x = S / (4 * G) * (b * ((kap - 1) / 2 + 1) + a * a / b * (1 + (1 + kap)) - a ** 4 / b ** 3)
        check(abs(sxx / 300 - 1) < 0.01, "sigma_xx at (0, a) %.3f MPa against 300 (%.3f %%)" % (sxx, 100 * (sxx / 300 - 1)))
        check(abs(syy + 100) < 2, "sigma_yy at (a, 0) %.3f MPa against -100" % syy)
        check(abs(ur / ur_x - 1) < 0.005, "u_r at (b, 0) %.7f mm against %.7f (%.4f %%)" % (ur, ur_x, 100 * (ur / ur_x - 1)))

    if R["a3"].get("ok"):
        print("A3 the C-ring against CalculiX")
        u, why = ccx_cring(work)
        if check(u is not None, "CalculiX ran %s" % (why or "")):
            d = R["a3"]["nodes"]["all"]
            nodes, _, _ = cring_mesh()
            at = {(round(x, 9), round(y, 9)): i for i, (x, y) in enumerate(nodes)}  # Code_Aster numbers its nodes itself: match by place
            ua = {at[(round(c[0], 9), round(c[1], 9))]: (dx, dy) for c, dx, dy in zip(d["coord_mm"], d["displacement_mm"]["DX"], d["displacement_mm"]["DY"])}
            big = max(math.hypot(*v) for v in u.values())
            worst = max(math.hypot(ua[i][0] - u[i][0], ua[i][1] - u[i][1]) for i in u)
            check(len(ua) == len(u) and worst / big < 1e-6, "%d nodes, largest %.6f mm, worst difference %.2e relative" % (len(u), big, worst / big))

    if R["a4"].get("ok"):
        print("A4 the thick cylinder past yield")
        c = cases["a4"]
        a, b, h, sy = A4["a"], A4["b"], A4["h"], A4["sy"]
        re_ = R["a4"]["reactions_n"]["bore"]
        fx = re_["sum"]["DX"]
        t = re_["time"]
        p = [abs(f) / (a * h) for f in fx]
        k1 = 1 if t[0] == 0 else 0
        u1 = t[k1] * c["_u_end"]
        p1_want = u1 / lame_bore(1.0, a, b)
        check(abs(p[k1] / p1_want - 1) < 0.005, "first step (u %.5f mm, elastic): bore pressure %.4f MPa against Lame's %.4f (%.3f %%)"
              % (u1, p[k1], p1_want, 100 * (p[k1] / p1_want - 1)))
        pl = 2 / math.sqrt(3) * sy * math.log(b / a)
        check(abs(t[-1] - 1) < 1e-9 and abs(p[-1] / pl - 1) < 0.01, "at 10 times the first-yield displacement: %.3f MPa against the collapse pressure %.3f (%.3f %%)"
              % (p[-1], pl, 100 * (p[-1] / pl - 1)))
        ep = R["a4"]["nodes"]["outer"].get("cumulated_plastic_strain") or []
        steps = R["a4"]["nodes"]["outer"]["step"]
        last = [v for v, s in zip(ep, steps) if s == max(steps)]
        check(bool(last) and min(last) > 0, "the wall plastic through to its outer radius (cumulated plastic strain there %s)" % (["%.2e" % v for v in last[:3]]))
        print("   pressure against bore displacement: " + ", ".join("%.0f%%:%.1f" % (100 * ti, pi) for ti, pi in list(zip(t, p))[::8]))

    if R["a5"].get("ok"):
        print("A5 Euler's column")
        I = 10 * 10 ** 3 / 12
        pe = PI ** 2 * E * I / 1000 ** 2
        lam = sorted(abs(x) for x in R["a5"]["buckling_load_factors"])[:4]
        want = [pe, pe, 4 * pe, 4 * pe]
        check(len(lam) == 4 and all(abs(l / w - 1) < 0.005 for l, w in zip(lam, want)) and abs(lam[0] / pe - 1) < 0.001,
              "buckling loads %s N against %s" % (["%.3f" % x for x in lam], ["%.3f" % x for x in want]))

    if R["a6"].get("ok"):
        print("A6 modal")
        I, A, rho = 10 * 10 ** 3 / 12, 100.0, 7.85e-9
        base = math.sqrt(E * I / (rho * A * 1000 ** 4)) / (2 * PI)
        f1, f2 = 1.87510407 ** 2 * base, 4.69409113 ** 2 * base
        f = sorted(R["a6"]["frequencies_hz"])[:4]
        check(len(f) == 4 and all(abs(x / f1 - 1) < 0.002 for x in f[:2]) and all(abs(x / f2 - 1) < 0.005 for x in f[2:]),
              "frequencies %s Hz against %.4f, %.4f, %.4f, %.4f" % (["%.4f" % x for x in f], f1, f1, f2, f2))

    if R["a7"].get("ok"):
        print("A7 the simply supported plate")
        D = E * 10 ** 3 / (12 * (1 - NU * NU))
        want = 0.00406235 * 0.01 * 1000 ** 4 / D
        got = abs(R["a7"]["nodes"]["centre"]["displacement_mm"]["DZ"][0])
        check(abs(got / want - 1) < 0.01, "centre deflection %.5f mm against Navier's %.5f (%.3f %%)" % (got, want, 100 * (got / want - 1)))

    (ROOT / "build").mkdir(exist_ok=True)
    (ROOT / "build" / "astertest-records.json").write_text(json.dumps(R))
    if failures or "--keep" in sys.argv:
        print("kept", work)
    else:
        shutil.rmtree(work, ignore_errors=True)
    print("astertest: %s" % ("PASS" if not failures else "FAIL (%d)" % len(failures)))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
