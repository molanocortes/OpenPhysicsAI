#!/usr/bin/env python3
"""moosetest.py - GOALS.md G26 step 5: the physics kernel and MOOSE on the same meshes, cases M1 (the heated ring) and
M2 (the glass quench). The criteria are GOALS.md's, fixed before the first run; this file computes them.

    make build/labrun && python3 tools/moosetest.py [--node surface] [--keep]

The kernel (build/labrun) runs on this Mac, MOOSE on the compute node (tools/engines/moose.py through tools/remote.py).
Both read one Gmsh 2.2 file of linear hexahedra with its boundaries tagged, and solve with second-order elements.
"""
import json, math, shutil, subprocess, sys, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools" / "engines"))
import moose  # noqa: E402

failures = []


def check(ok, what):
    print(("  ok    " if ok else "  FAIL  ") + what, flush=True)
    if not ok:
        failures.append(what)
    return ok


def write_msh(path, nodes, hexes, quads):
    """Gmsh 2.2: hexahedra (physical 1) and boundary quadrilaterals, each (nodes, physical tag)"""
    L = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes", str(len(nodes))]
    L += ["%d %.17g %.17g %.17g" % (i + 1, *p) for i, p in enumerate(nodes)]
    L += ["$EndNodes", "$Elements", str(len(hexes) + len(quads))]
    k = 0
    for q, tag in quads:
        k += 1
        L.append("%d 3 2 %d %d %s" % (k, tag, tag, " ".join(str(n + 1) for n in q)))
    for h in hexes:
        k += 1
        L.append("%d 5 2 1 1 %s" % (k, " ".join(str(n + 1) for n in h)))
    L.append("$EndElements")
    Path(path).write_text("\n".join(L) + "\n")


def jac_sign(nodes, h):
    """the sign of a hexahedron's volume at its first corner"""
    p = [nodes[i] for i in h]
    a = [p[1][k] - p[0][k] for k in range(3)]
    b = [p[3][k] - p[0][k] for k in range(3)]
    c = [p[4][k] - p[0][k] for k in range(3)]
    return a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])


def hex_faces(h):
    return [(h[0], h[3], h[2], h[1]), (h[4], h[5], h[6], h[7]), (h[0], h[1], h[5], h[4]), (h[1], h[2], h[6], h[5]), (h[2], h[3], h[7], h[6]), (h[3], h[0], h[4], h[7])]


def boundary_quads(hexes):
    seen = {}
    for h in hexes:
        for f in hex_faces(h):
            key = tuple(sorted(f))
            seen[key] = None if key in seen else f
    return [f for f in seen.values() if f is not None]


def centre(nodes, f):
    return [sum(nodes[i][k] for i in f) / len(f) for k in range(3)]


def temp(p):
    """a probe's temperature: the library's heat names it temperature_k, a field its own name"""
    return p["temperature_k"] if "temperature_k" in p else p["T"]


def in_box(c, box):
    return all(box[0][k] <= c[k] <= box[1][k] for k in range(3))


# ---- M1: the torus --------------------------------------------------------------------------------------------------

R_MAJ, R_MIN = 0.05, 0.02


def disk_quads(n_in=4, n_rad=4):
    """an O-grid of the unit disk: an inner square of n_in x n_in cells, four patches of n_in x n_rad out to the circle"""
    s = 0.45
    pts, idx = [], {}

    def P(key, xy):
        if key not in idx:
            idx[key] = len(pts)
            pts.append(xy)
        return idx[key]

    sq = lambda i, j: P(("s", i, j), (-s + 2 * s * i / n_in, -s + 2 * s * j / n_in))
    quads = [[sq(i, j), sq(i + 1, j), sq(i + 1, j + 1), sq(i, j + 1)] for i in range(n_in) for j in range(n_in)]
    # the square's boundary, counter-clockwise, n_in points a side: each joined to the circle by n_rad cells
    ring = [(i, 0) for i in range(n_in)] + [(n_in, j) for j in range(n_in)] + [(n_in - i, n_in) for i in range(n_in)] + [(0, n_in - j) for j in range(n_in)]
    m = len(ring)

    def node(k, r):
        i, j = ring[k % m]
        if r == 0:
            return sq(i, j)
        x, y = -s + 2 * s * i / n_in, -s + 2 * s * j / n_in
        th = math.atan2(y, x)
        t = r / n_rad
        return P(("r", k % m, r), ((1 - t) * x + t * math.cos(th), (1 - t) * y + t * math.sin(th)))

    for k in range(m):
        for r in range(n_rad):
            quads.append([node(k, r), node(k + 1, r), node(k + 1, r + 1), node(k, r + 1)])
    outer = [(node(k, n_rad), node(k + 1, n_rad)) for k in range(m)]
    return pts, quads, outer


def torus_mesh(path, nseg=48):
    pts, quads, _ = disk_quads()
    nodes = []
    for k in range(nseg):
        ph = 2 * math.pi * k / nseg
        for (u, v) in pts:
            rho = R_MAJ + R_MIN * u
            nodes.append([rho * math.cos(ph), rho * math.sin(ph), R_MIN * v])
    np_ = len(pts)
    hexes = []
    for k in range(nseg):
        k1 = (k + 1) % nseg
        for q in quads:
            h = [k * np_ + q[0], k * np_ + q[1], k * np_ + q[2], k * np_ + q[3], k1 * np_ + q[0], k1 * np_ + q[1], k1 * np_ + q[2], k1 * np_ + q[3]]
            if jac_sign(nodes, h) < 0:
                h = [h[0], h[3], h[2], h[1], h[4], h[7], h[6], h[5]]
            hexes.append(h)
    flame = [[-0.08, -0.08, -0.03], [-0.058, 0.08, 0.03]]
    mount = [[0.052, -0.08, -0.03], [0.08, 0.08, 0.03]]
    bq = []
    for f in boundary_quads(hexes):
        c = centre(nodes, f)
        bq.append((f, 2 if in_box(c, flame) else 3 if in_box(c, mount) else 1))
    write_msh(path, nodes, hexes, bq)
    return len(hexes), sum(1 for _, t in bq if t == 2), sum(1 for _, t in bq if t == 3)


RING_PROBES = [{"name": "phi %d" % (45 * k), "point_m": [R_MAJ * math.cos(math.radians(45 * k)), R_MAJ * math.sin(math.radians(45 * k)), 0.0]} for k in range(8)]
FAR = 2  # phi 90: the example's far side, (0, 0.05, 0)


def ring_scenario(msh):
    sc = json.loads((ROOT / "examples/lab/kernel_heated_ring.json").read_text())
    sc["mesh"] = {"file": str(msh)}
    sc["boundaries"] = [dict(b, where="all" if b["name"] == "air" else {"attribute": 2 if b["name"] == "flame" else 3}) for b in sc["boundaries"]]
    sc["outputs"] = {"probes": RING_PROBES}
    sc.pop("picture", None)
    return sc


# ---- M2: the glass plate --------------------------------------------------------------------------------------------

def glass_mesh(path, n=(12, 12, 6)):
    g = lambda t: 0.3 * t + 0.7 * (1 - (1 - t) ** 2)
    nx, ny, nz = n
    nid = lambda i, j, k: i + (nx + 1) * (j + (ny + 1) * k)
    nodes = [[0.02 * g(i / nx), 0.02 * g(j / ny), 0.002 * g(k / nz)] for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)]
    hexes = [[nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k), nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)]
             for k in range(nz) for j in range(ny) for i in range(nx)]
    bq = []
    eps = 1e-12
    for f in boundary_quads(hexes):
        c = centre(nodes, f)
        tag = 1 if c[0] < eps else 2 if c[1] < eps else 3 if c[2] < eps else 4 if c[2] > 0.002 - eps else 5 if c[0] > 0.02 - eps else 6
        bq.append((f, tag))
    write_msh(path, nodes, hexes, bq)
    return len(hexes)


def glass_scenario(msh):
    sc = json.loads((ROOT / "examples/lab/kernel_glass_quench.json").read_text())
    sc["mesh"] = {"file": str(msh)}
    tag = {"symmetry x": 1, "symmetry y": 2, "mid-plane": 3, "face": 4, "edge x": 5, "edge y": 6}
    sc["boundaries"] = [dict(b, where={"attribute": tag[b["name"]]}) for b in sc["boundaries"]]
    sc.pop("picture", None)
    return sc


# ---- running both ---------------------------------------------------------------------------------------------------

def kernel(sc, work, name):
    f = work / (name + ".json")
    f.write_text(json.dumps(sc))
    r = subprocess.run([str(ROOT / "build" / "labrun"), str(f), str(work / (name + ".lab"))], capture_output=True, text=True, timeout=600)
    rec = None
    for line in reversed(r.stdout.splitlines()):
        if line.startswith("{"):
            rec = json.loads(line)
            break
    if not rec or "diagnostics" not in rec:
        print(r.stdout[-1500:], r.stderr[-1500:])
        return None
    whole = work / (name + ".lab.kernel.json")  # a long record is written beside the result
    return json.loads(whole.read_text()) if whole.exists() else rec["diagnostics"]


def main():
    node = sys.argv[sys.argv.index("--node") + 1] if "--node" in sys.argv else "surface"
    if not (ROOT / "build" / "labrun").exists():
        print("moosetest: build/labrun is not built (make build/labrun)")
        return 2
    work = Path(tempfile.mkdtemp(prefix="openphysics-moosetest-"))
    out = {}
    print("M1 the heated ring")
    ne, nf, nm = torus_mesh(work / "ring.msh")
    print("   torus: %d hexahedra, %d faces on the flame, %d at the mount" % (ne, nf, nm))
    sc = ring_scenario(work / "ring.msh")
    kr = kernel(sc, work, "ring")
    mr = moose.remote(sc, work / "ring_moose", node)
    out["m1"] = {"kernel": kr, "moose": mr}
    if check(kr is not None, "the kernel solved the ring") and check(mr.get("ok"), "MOOSE solved the ring (%s)" % json.dumps(mr.get("error"))[:2000]):
        kp, mp = kr["probes"], mr["probes"]
        dT = max(abs(temp(a) - temp(b)) for a, b in zip(kp, mp))
        big = max(math.sqrt(sum(x * x for x in a["displacement_m"])) for a in kp)
        du = max(math.sqrt(sum((x - y) ** 2 for x, y in zip(a["displacement_m"], b["displacement_m"]))) for a, b in zip(kp, mp))
        check(dT < 0.01, "8 probes: temperature within %.2e K (kernel far side %.4f K, MOOSE %.4f K)" % (dT, temp(kp[FAR]), temp(mp[FAR])))
        check(du / big < 1e-3, "displacement within %.2e of the largest probe displacement %.4e m" % (du / big, big))
        vk, vm = kp[FAR]["von_mises_pa"], mp[FAR]["von_mises_pa"]
        check(abs(vm / vk - 1) < 0.02, "far side von Mises: kernel %.4f MPa, MOOSE %.4f MPa (%.3f %%)" % (vk / 1e6, vm / 1e6, 100 * (vm / vk - 1)))
        print("   MOOSE %s on %s in %.1f s; kernel in %.1f s" % (mr.get("version"), node, mr.get("wall_s", 0), kr["results"].get("wall_s", 0)))

    print("M2 the glass quench")
    ne = glass_mesh(work / "glass.msh")
    sc = glass_scenario(work / "glass.msh")
    kg = kernel(sc, work, "glass")
    mg = moose.remote(sc, work / "glass_moose", node)
    out["m2"] = {"kernel": kg, "moose": mg}
    if check(kg is not None, "the kernel solved the quench") and check(mg.get("ok"), "MOOSE solved the quench (%s)" % json.dumps(mg.get("error"))[:2000]):
        ks = [s for s in kg["series"] if s.get("t_s", s.get("time_s", 0)) > 0]
        ms = mg["series"]
        tk = [s.get("t_s", s.get("time_s")) for s in ks]
        tm = [s["t_s"] for s in ms]
        check(len(ks) == len(ms) == 50 and max(abs(a - b) for a, b in zip(tk, tm)) < 1e-9, "50 output times on both (%d, %d)" % (len(ks), len(ms)))
        dT, du, umax, pk, pm = 0.0, 0.0, 0.0, 0.0, 0.0
        for a, b in zip(ks, ms):
            for x, y in zip(a["probes"], b["probes"]):
                dT = max(dT, abs(temp(x) - temp(y)))
            fa, fb = a["probes"][0], b["probes"][0]  # the face centre
            du = max(du, abs(fa["displacement_m"][2] - fb["displacement_m"][2]))
            umax = max(umax, abs(fa["displacement_m"][2]))
            pk, pm = max(pk, fa["principal_pa"][0]), max(pm, fb["principal_pa"][0])
        check(dT < 0.01, "4 probes, 50 times: temperature within %.2e K" % dT)
        check(du / umax < 1e-3, "the face centre's normal displacement within %.2e of its largest %.4e m" % (du / umax, umax))
        check(abs(pm / pk - 1) < 0.02, "the face centre's peak largest principal stress: kernel %.4f MPa, MOOSE %.4f MPa (%.3f %%)" % (pk / 1e6, pm / 1e6, 100 * (pm / pk - 1)))
        print("   %d hexahedra; MOOSE in %.1f s, kernel in %.1f s" % (ne, mg.get("wall_s", 0), kg["results"].get("wall_s", 0)))

    (ROOT / "build").mkdir(exist_ok=True)
    (ROOT / "build" / "moosetest-records.json").write_text(json.dumps(out))
    if failures or "--keep" in sys.argv:
        print("kept", work)
    else:
        shutil.rmtree(work, ignore_errors=True)
    print("moosetest: %s" % ("PASS" if not failures else "FAIL (%d)" % len(failures)))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
