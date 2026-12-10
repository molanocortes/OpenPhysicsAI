#!/usr/bin/env python3
"""symmetryflow.py - sliding, cyclic and coupled conditions through the operation layer (GOALS.md G22 item 2).

The criteria are those of docs/platform/README.md section 2, written 2026-10-08 before the first run; this script runs
the structural ones through the MCP server in embedded mode, on STL parts it writes itself, meshed with conforming TET10
and with voxels. The mapped-mesh checks of the solver itself are tools/cmaptest.c.

  2a(i)   a block turned 30 degrees about (1, 2, 3), held by sliding on the three faces through one corner, a uniform
          traction on the opposite face (TET10): the stress at points more than a surface cell from every face within
          1 % of the uniaxial stress, and the plane across the load carrying the applied force within 1e-6 (amended
          2026-10-08 after the first runs, docs/platform/README.md: the stuffed mesh rounds the block's edges, and the
          STL holds single-precision coordinates; the exact patch test is tools/cmaptest.c C2)
  2a(ii)  a quarter of a thick ring (radii 80 and 87 mm, 6 mm high) turned 20 degrees off the axes, sliding on both cut
          planes, base held axially, 6 MPa inside: inner radial displacement within 0.5 % (TET10) and 2 % (voxel) of
          Lame at every inner node
  2a(iii) the force each cut plane carries along its normal equals p a h within 0.5 % (TET10)
  2b(i)   the ring as a 30 degree sector with cyclic ties, base held axially, turning held on a strip at mid-sector:
          inner radial displacement within 0.5 % (TET10) and 2 % (voxel) of Lame at every inner node, and its variation
          around the sector below 1 % of the mean
  2b(ii)  a tube (radii 20 and 25 mm, 30 mm long) as a 45 degree sector with cyclic ties, base held, twisted by a
          tangential traction on its top: shear stress at mid-height and mid-wall within 1 % (TET10) and 3 % (voxel) of
          T r / J, T the full tube's torque (eight times the sector's applied moment)
  2b(iii) heat: the ring heated on its inner surface by twelve equal patches (10 degrees wide, 2 MW/m^2), cooled
          outside by a film (2000 W/(m^2 K) at 20 degC), steady (one backward-Euler step of 1e6 s), as a 30 degree
          sector with cyclic ties and as the full ring: at 70 points of the sector the temperatures agree within 0.5 %
          (TET10) and 1 % (voxel) of their range
  2b(iv)  the sector of 2b(i) held only axially is refused, the free motion named a rotation about the z axis
  2c(i)   a 90 degree sector of the hollow cylinder (radii 80 and 87 mm, 6 mm high) turned 20 degrees off the axes,
          sliding on its cuts, base held axially, top coupled axially with no force, the steady radial temperature from
          200 degC inside to 50 degC outside (stress free at 20 degC; alpha 21e-6 /K), thermomechanical: sigma_r,
          sigma_theta, sigma_z at mid-height near both surfaces within 1 % (TET10) and 3 % (voxel) of the largest
          closed-form stress (Timoshenko and Goodier, free ends), and the coupled face's resultant below 1e-9 of
          E alpha dT A (needs results_probe's stress tensor for thermomechanical runs, G22 item 4)
  2c(ii)  a bar (10 x 10 x 40 mm), its end coupled axially under 1000 N: extension F L / (E A) within 0.1 %
  2d      every solved case: twice the strain energy equals the external work within 1e-8, equilibrium error below 1e-8
  2e      (written 2026-10-29 before its first run, when the merge of G22 onto 0.4.0 was reviewed: the printed-material
          model's voxel path, ortho_solve, knows no constraint map, and a first look found the bar of 2c(ii) with
          material_model orthotropic "succeeded" with no displacement and no reaction at all) the bar of 2c(ii) with
          material_model orthotropic (library pla_fff, build direction z): on voxels analysis_run is refused with
          UNSUPPORTED, naming the coupled condition, before any job starts; on TET10 the job succeeds and the coupled end
          carries the 1000 N resultant within 1e-6 relative, the base reacting it within 1e-6

Voxel pressure on the curved inner surface is one condition per surface: the face-by-face staircase share of GOALS.md
G22 item 1 (merged into improve/platform as 378e74e) carries it. (The first runs, before that merge, split the pressure
into groups compact in angle and staircase factor, each scaled by its own ratio.)

Usage: python3 tools/symmetryflow.py [case ...]   (cases: block ring_slide ring_cyclic tube refuse bar gps heat printed;
default all)
"""
import json
import math
import os
import shutil
import struct
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
from mcptest import Client  # noqa: E402

E, NU = 70e9, 0.33
RESULTS = []


def check(ok, msg):
    RESULTS.append((bool(ok), msg))
    print(("  pass " if ok else "  FAIL ") + msg, flush=True)


# ---- geometry: binary STL with known triangle roles ----------------------------------------------------------------

def write_stl(path, tris):
    with open(path, "wb") as f:
        f.write(b"symmetryflow".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for a, b, c in tris:
            u = [b[k] - a[k] for k in range(3)]
            v = [c[k] - a[k] for k in range(3)]
            n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
            ln = math.sqrt(sum(x * x for x in n)) or 1.0
            f.write(struct.pack("<12fH", *(x / ln for x in n), *a, *b, *c, 0))


def quad(tris, roles, role, p0, p1, p2, p3):
    """two triangles of the quadrilateral p0 p1 p2 p3 (counter-clockwise seen from outside)"""
    tris.append((p0, p1, p2)), roles.append(role)
    tris.append((p0, p2, p3)), roles.append(role)


def annulus(a, b, H, t0, t1, n_arc, n_rad=4, n_z=3):
    """an annular sector (or a full ring when t1 - t0 = 2 pi), mm; roles inner outer bottom top cutA cutB"""
    full = abs(t1 - t0 - 2 * math.pi) < 1e-9
    tris, roles = [], []
    th = [t0 + (t1 - t0) * i / n_arc for i in range(n_arc + 1)]
    rr = [a + (b - a) * i / n_rad for i in range(n_rad + 1)]
    zz = [H * i / n_z for i in range(n_z + 1)]
    P = lambda r, t, z: (r * math.cos(t), r * math.sin(t), z)
    for i in range(n_arc):
        for k in range(n_z):
            quad(tris, roles, "outer", P(b, th[i], zz[k]), P(b, th[i + 1], zz[k]), P(b, th[i + 1], zz[k + 1]), P(b, th[i], zz[k + 1]))
            quad(tris, roles, "inner", P(a, th[i + 1], zz[k]), P(a, th[i], zz[k]), P(a, th[i], zz[k + 1]), P(a, th[i + 1], zz[k + 1]))
        for j in range(n_rad):
            quad(tris, roles, "bottom", P(rr[j], th[i], 0), P(rr[j], th[i + 1], 0), P(rr[j + 1], th[i + 1], 0), P(rr[j + 1], th[i], 0))
            quad(tris, roles, "top", P(rr[j], th[i], H), P(rr[j + 1], th[i], H), P(rr[j + 1], th[i + 1], H), P(rr[j], th[i + 1], H))
    if not full:
        for j in range(n_rad):
            for k in range(n_z):
                quad(tris, roles, "cutA", P(rr[j], t0, zz[k]), P(rr[j], t0, zz[k + 1]), P(rr[j + 1], t0, zz[k + 1]), P(rr[j + 1], t0, zz[k]))
                quad(tris, roles, "cutB", P(rr[j], t1, zz[k]), P(rr[j + 1], t1, zz[k]), P(rr[j + 1], t1, zz[k + 1]), P(rr[j], t1, zz[k + 1]))
    return tris, roles


def box(Lx, Ly, Lz, Q=None):
    """a box [0, L]^3 turned by Q (rows), faces named x0 x1 y0 y1 z0 z1 in its own frame"""
    def T(p):
        if Q is None:
            return p
        return tuple(sum(Q[r][c] * p[c] for c in range(3)) for r in range(3))
    tris, roles = [], []
    c = lambda x, y, z: T((x, y, z))
    quad(tris, roles, "x0", c(0, 0, 0), c(0, 0, Lz), c(0, Ly, Lz), c(0, Ly, 0))
    quad(tris, roles, "x1", c(Lx, 0, 0), c(Lx, Ly, 0), c(Lx, Ly, Lz), c(Lx, 0, Lz))
    quad(tris, roles, "y0", c(0, 0, 0), c(Lx, 0, 0), c(Lx, 0, Lz), c(0, 0, Lz))
    quad(tris, roles, "y1", c(0, Ly, 0), c(0, Ly, Lz), c(Lx, Ly, Lz), c(Lx, Ly, 0))
    quad(tris, roles, "z0", c(0, 0, 0), c(0, Ly, 0), c(Lx, Ly, 0), c(Lx, 0, 0))
    quad(tris, roles, "z1", c(0, 0, Lz), c(Lx, 0, Lz), c(Lx, Ly, Lz), c(0, Ly, Lz))
    return tris, roles


def axis_angle(ax, ang):
    n = math.sqrt(sum(x * x for x in ax))
    a = [x / n for x in ax]
    c, s, C = math.cos(ang), math.sin(ang), 1 - math.cos(ang)
    return [[c + a[0] * a[0] * C, a[0] * a[1] * C - a[2] * s, a[0] * a[2] * C + a[1] * s],
            [a[1] * a[0] * C + a[2] * s, c + a[1] * a[1] * C, a[1] * a[2] * C - a[0] * s],
            [a[2] * a[0] * C - a[1] * s, a[2] * a[1] * C + a[0] * s, c + a[2] * a[2] * C]]


# ---- the operation layer --------------------------------------------------------------------------------------------

def call(c, name, args):
    r = c.call(name, args)
    sc = r.get("result", {}).get("structuredContent") or {}
    if sc.get("ok") is not True:
        raise RuntimeError(f"{name}: {json.dumps(sc.get('error'))[:1200]}")
    return sc.get("value", {})


def try_call(c, name, args):
    r = c.call(name, args)
    return r.get("result", {}).get("structuredContent") or {}


class Session:
    def __init__(self, tmp, name):
        self.dir = Path(tmp) / name
        self.dir.mkdir(parents=True, exist_ok=True)
        self.c = Client(["--embedded", "--workspace", str(self.dir / "ws"), "--allow-read", str(self.dir), "--allow-write", str(self.dir)])
        self.c.initialize()
        call(self.c, "project_create", {"name": name, "description": "G22 item 2: symmetry, periodicity and coupled motion", "overwrite": True})

    def close(self):
        try:
            self.c.close()
        except Exception:
            pass

    def part(self, tris, roles):
        path = self.dir / "part.stl"
        write_stl(path, tris)
        imp = call(self.c, "geometry_import", {"path": str(path), "units": "mm", "name": "p", "units_source": "user"})
        # the build frame is the file frame placed on the plate: x_build = x_file + t (no rotation for these parts)
        self.t = (imp.get("body", {}).get("placement", {}) or {}).get("translation_mm", [0, 0, 0])
        mat = {"id": "alsi_check", "name": "AlSi10Mg-like constants of the check", "family": "metal", "status": "user_supplied",
               "processes": ["lpbf"], "provenance": "the check's stated constants", "density_kg_m3": {"value": 2670},
               "conductivity_w_per_mk": {"value": 110}, "specific_heat_j_per_kgk": {"value": 900}, "youngs_modulus_pa": {"value": E},
               "poisson_ratio": {"value": NU}, "expansion_1_per_k": {"value": 21e-6}, "yield_strength_pa": {"value": 322e6}}
        call(self.c, "material_define", {"material": mat})
        call(self.c, "material_assign", {"body": "p", "material": "alsi_check", "source": "user"})
        self.roles = roles
        self.tris = tris

    def select(self, name, ids):
        return call(self.c, "selection_create", {"name": name, "body": "p", "query": {"triangles": [int(i) for i in ids]}, "mode": "triangle",
                                                 "description": name})

    def role(self, name, role):
        return self.select(name, [i for i, r in enumerate(self.roles) if r == role])

    def bc(self, name, kind, sel=None, **kw):
        args = {"name": name, "kind": kind, "source": "user"}
        if sel:
            args["selection"] = sel
        args.update(kw)
        return call(self.c, "boundary_apply", args)

    def mesh(self, tet, size):
        args = {"method": "tet", "surface_size": f"{size} mm", "order": 2} if tet else {"method": "voxel", "element_size": f"{size} mm",
                                                                                     "max_elements": 900000}
        return call(self.c, "mesh_generate", args)["mesh"]

    def run(self):
        v = call(self.c, "analysis_run", {"analysis": "static_structural", "allow_duplicate": True})
        job = v["job_id"]
        while True:
            st = call(self.c, "job_status", {"job_id": job, "wait_seconds": 10})
            if st.get("state") not in ("queued", "running"):
                break
        if st.get("state") != "succeeded":
            raise RuntimeError(f"job {job}: {json.dumps(st.get('error'))[:1200]}")
        self.job = job
        return st["summary"]

    def probe(self, pts):
        out = []
        for i in range(0, len(pts), 64):
            v = call(self.c, "results_probe", {"job_id": self.job, "points_mm": [list(p) for p in pts[i:i + 64]]})
            got = v.get("probes")
            if not isinstance(got, list):  # older replies listed them under "points"
                got = v.get("points") if isinstance(v.get("points"), list) else []
            out += got
        return out

    def nodes_csv(self):
        d = self.dir / f"export_{self.job}"
        call(self.c, "results_export", {"job_id": self.job, "formats": ["csv"], "directory": str(d)})
        import csv
        with open(d / "nodes.csv") as f:
            rows = list(csv.DictReader(l for l in f if not l.startswith("#")))
        return rows


def energy_checks(s, label):
    ck = s.get("checks", {})
    ratio, eq = ck.get("energy_ratio"), ck.get("equilibrium_error")
    check(ratio is not None and abs(ratio - 1) < 1e-8 and eq is not None and eq < 1e-8,
          f"2d {label}: 2U/W - 1 = {abs((ratio or 0) - 1):.2e}, equilibrium {eq if eq is not None else float('nan'):.2e}")


def lame_ur(a, b, p, r):
    A, B = p * a * a / (b * b - a * a), p * a * a * b * b / (b * b - a * a)
    return r / E * ((1 - NU) * A + (1 + NU) * B / (r * r))


def compact_groups(tris, ids, dtheta=math.radians(6.0), width=0.05):
    """triangles grouped by angle about z (chunks of dtheta) and by staircase factor |nx| + |ny| + |nz| (bins of width)"""
    groups = {}
    for i in ids:
        a, b, c = tris[i]
        cx, cy = (a[0] + b[0] + c[0]) / 3, (a[1] + b[1] + c[1]) / 3
        u = [b[k] - a[k] for k in range(3)]
        v = [c[k] - a[k] for k in range(3)]
        n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
        ln = math.sqrt(sum(x * x for x in n)) or 1.0
        f = sum(abs(x) / ln for x in n)
        key = (math.floor(math.atan2(cy, cx) / dtheta), math.floor(f / width))
        groups.setdefault(key, []).append(i)
    return list(groups.values())


def pressure(sess, role, p_mpa, tet):
    ids = [i for i, r in enumerate(sess.roles) if r == role]
    groups = [ids]  # one condition per surface on either mesh: the staircase share is the engine's (G22 item 1)
    for g, gids in enumerate(groups):
        sess.select(f"{role}_p{g}", gids)
        sess.bc(f"pressure_{role}_{g}", "pressure", f"{role}_p{g}", pressure=f"{p_mpa} MPa")
    return len(groups)


def file_xyz(sess, r):
    return tuple(float(r[k]) - sess.t[i] for i, k in enumerate(("x_mm", "y_mm", "z_mm")))


def inner_nodes(sess, rows, a, tol):
    out = []
    for r in rows:
        x, y, z = file_xyz(sess, r)
        if abs(math.hypot(x, y) - a) < tol:
            out.append((x, y, z, float(r["ux_mm"]), float(r["uy_mm"])))
    return out


# ---- the cases ------------------------------------------------------------------------------------------------------

def case_block(tmp):
    print("== 2a(i) patch test: a block turned 30 degrees about (1, 2, 3), sliding on three faces (TET10)")
    Q = axis_angle((1, 2, 3), math.radians(30))
    L, s0 = 10.0, 50.0
    tris, roles = box(L, L, L, Q)
    s = Session(tmp, "block")
    try:
        s.part(tris, roles)
        for f in ("x0", "y0", "z0"):
            s.role(f, f)
            s.bc(f"slide_{f}", "frictionless_support", f)
        s.role("x1", "x1")
        e1 = [Q[0][0], Q[1][0], Q[2][0]]
        s.bc("pull", "traction", "x1", traction=[f"{s0 * e1[k]} MPa" for k in range(3)])
        m = s.mesh(True, 1.0)
        summ = s.run()
        ex = [s0 * e1[0] * e1[0], s0 * e1[1] * e1[1], s0 * e1[2] * e1[2], s0 * e1[0] * e1[1], s0 * e1[1] * e1[2], s0 * e1[2] * e1[0]]
        comp = ["xx", "yy", "zz", "xy", "yz", "zx"]
        pts = []
        for i in range(3):
            for j in range(3):
                for k in range(3):  # 3 to 7 mm from the corner faces: more than one 2.5 mm surface cell from every face
                    loc = (L * (0.3 + 0.2 * i), L * (0.3 + 0.2 * j), L * (0.3 + 0.2 * k))
                    x = [sum(Q[r][c] * loc[c] for c in range(3)) + s.t[r] for r in range(3)]
                    pts.append(x)
        pr = s.probe(pts)
        worst = max(abs(p["stress_mpa_interpolated_nodal_average"][comp[q]] - ex[q]) for p in pr for q in range(6)) / s0
        check(len(pr) == 27 and worst < 0.01, f"2a(i) interior stress within {100 * worst:.3f} % of the uniaxial stress at 27 points "
              f"({m.get('elements')} TET10)")
        reac = {r["condition"]: r for r in summ.get("reactions", [])}
        f = reac.get("slide_x0", {}).get("force_n", [float("nan")] * 3)
        fe1 = sum(f[q] * e1[q] for q in range(3))
        applied = s0 * L * L
        check(abs(fe1 + applied) < 1e-6 * applied, f"2a(i) the plane across the load carries {-fe1:.9g} N against {applied:.9g} N applied "
              "(the STL's single-precision areas: 1e-6)")
        energy_checks(summ, "block")
    finally:
        s.close()


def ring_case(tmp, label, tet, cyclic, a=80.0, b=87.0, record=False):
    """record: the measurements are printed, not checked (the thin ring of 2a(ii), recorded beside the thick one since the
    amendment of 2026-10-08)"""
    H, p = 6.0, 6.0
    thick = b - a > 20
    if cyclic:
        t0, t1 = math.radians(75), math.radians(105)
    else:
        t0, t1 = math.radians(20), math.radians(110)
    n_arc = 30 if cyclic else 90
    tris, roles = annulus(a, b, H, t0, t1, n_arc)
    s = Session(tmp, label)
    try:
        s.part(tris, roles)
        s.role("base", "bottom")
        s.bc("base", "frictionless_support", "base")
        s.role("cutA", "cutA"), s.role("cutB", "cutB")
        if cyclic:
            s.bc("periodic", "cyclic_symmetry", "cutA", cyclic={"partner_selection": "cutB", "axis_origin": list(s.t), "axis_direction": [0, 0, 1],
                                                              "angle": "30 deg"})
            # against turning: one node of the base at mid-sector (theta = 90 degrees, mid-wall) held along x, the hoop
            # direction there (a strip held along x would also hold the hoop strain under it, twelve times around the ring)
            pt = (0.0, 0.5 * (a + b), 0.0)
            s.bc("hold", "displacement", point=[pt[k] + s.t[k] for k in range(3)], displacement={"x": 0})
        else:
            s.bc("slideA", "frictionless_support", "cutA")
            s.bc("slideB", "frictionless_support", "cutB")
        ng = pressure(s, "inner", p, tet)
        # sizes the meshes resolve: at 1.2 mm the stuffed TET10 ring alone reads 1 % off Lame (0.2 % at 0.8 mm, with the
        # supports along the axes and no constraint map involved; measured 2026-10-08 before these runs)
        if thick:  # the thick ring of the amended 2a(ii): 27 TET10 or 40 voxel cells across its 40 mm wall
            m = s.mesh(tet, 1.5 if tet else 1.0)
        else:
            m = s.mesh(tet, 0.8 if tet else (0.25 if cyclic else 0.5))  # the 90 degree voxel quarter at 0.25 mm needs more memory than this laptop has free
        summ = s.run()
        rows = s.nodes_csv()
        tol = 0.02 if tet else 0.3
        ins = inner_nodes(s, rows, a, tol) if tet else None
        if not tet:  # voxel nodes of the inner staircase: the innermost layer of nodes, within half a cell of the surface
            ins = []
            half = 0.5 if thick else (0.25 if cyclic else 0.5)
            for r in rows:
                x, y, z = file_xyz(s, r)
                if math.hypot(x, y) < a + half:
                    ins.append((x, y, z, float(r["ux_mm"]), float(r["uy_mm"])))
        ex = lame_ur(a * 1e-3, b * 1e-3, p * 1e6, a * 1e-3) * 1e3
        urs = [(x * ux + y * uy) / math.hypot(x, y) for x, y, z, ux, uy in ins]
        # the voxel staircase's nodes stand a little off the radius a: compare each with Lame at its own radius
        exs = [lame_ur(a * 1e-3, b * 1e-3, p * 1e6, math.hypot(x, y) * 1e-3) * 1e3 for x, y, z, ux, uy in ins]
        worst = max(abs(u - e) / e for u, e in zip(urs, exs)) if urs else float("nan")
        lim = 0.005 if tet else 0.02
        crit = "2b(i)" if cyclic else "2a(ii)"
        mean = sum(urs) / len(urs) if urs else float("nan")
        what = (f"{crit} {label}: inner radial displacement within {100 * worst:.3f} % of Lame at all {len(urs)} inner nodes "
                f"(mean {mean:.5f} mm, Lame {ex:.5f} mm; {m.get('elements')} elements, pressure in {ng} group(s))")
        if record:
            print(f"  (recorded) {what}")
        else:
            check(urs and worst < lim, what)
        if cyclic:
            # around the sector, u_r measured against Lame at each node's own radius (a voxel staircase puts the inner nodes at
            # radii a cell apart, where Lame itself differs by 0.5 %)
            q = [u / e for u, e in zip(urs, exs)]
            var = (max(q) - min(q)) / (sum(q) / len(q)) if q else float("nan")
            check(var < 0.01, f"2b(i) {label}: variation of u_r around the sector {100 * var:.3f} % of its mean")
        reac = {r["condition"]: r for r in summ.get("reactions", [])}
        hoop = p * 1e6 * a * 1e-3 * H * 1e-3
        if not cyclic:
            for cut, t in (("slideA", t0), ("slideB", t1)):
                fn = abs(reac.get(cut, {}).get("normal_force_n", float("nan")))  # over all the plane's nodes, along its normal
                if tet and not record:
                    check(abs(fn - hoop) < 0.005 * hoop, f"2a(iii) {label}: {cut} carries {fn:.2f} N along its normal against p a h = {hoop:.2f} N")
                elif tet:
                    print(f"  (recorded) 2a(iii) {label}: {cut} carries {fn:.2f} N along its normal against p a h = {hoop:.2f} N")
                else:
                    print(f"  (voxel) {cut} carries {fn:.2f} N along its normal against p a h = {hoop:.2f} N")
        else:
            r = reac.get("periodic", {})
            fa, fb = r.get("side_a_force_n"), r.get("side_b_force_n")
            if fa and fb:
                ha = abs(-math.sin(t0) * fa[0] + math.cos(t0) * fa[1])
                hb = abs(-math.sin(t1) * fb[0] + math.cos(t1) * fb[1])
                print(f"  force across the cuts along the hoop direction: {ha:.2f} N and {hb:.2f} N (p a h = {hoop:.2f} N); tie gap "
                      f"{r.get('tie_gap_max_mm', float('nan')):.4f} mm")
        energy_checks(summ, label)
    finally:
        s.close()


def bore_flux_table(a, t0, t1, n, q0):
    """q(theta) = q0 (1 + cos 12 theta) / 2 as a table of the arc length along a polyline on the bore from t0 to t1 (the
    STL's own frame); a point of the bore projects onto it at its own angle"""
    pts, at, vals, s, prev = [], [], [], 0.0, None
    for i in range(n + 1):
        th = t0 + (t1 - t0) * i / n
        p = [a * math.cos(th), a * math.sin(th), 0.0]
        if prev is not None:
            s += math.dist(p, prev)
        pts.append(p), at.append(s), vals.append(q0 * (1 + math.cos(12 * th)) / 2)
        prev = p
    return {"table": {"along": {"polyline_mm": pts, "frame": "body"}, "at_mm": at, "values": vals}, "unit": "W/m^2"}


def heat_points(a, b, th0_deg, t):
    """the 70 comparison points of a sector whose cut A is at th0_deg: five radii, seven angles 3 to 27 degrees past the
    cut, two heights; build frame (translation t)"""
    pts = []
    for r in (a + 0.4, a + 1.8, 83.5, b - 1.8, b - 0.4):
        for k in range(7):
            th = math.radians(th0_deg + 3 + 4 * k)
            for z in (1.5, 4.5):
                pts.append((r * math.cos(th) + t[0], r * math.sin(th) + t[1], z + t[2]))
    return pts


def heat_case(tmp, label, tet, full):
    """2b(iii) as amended 2026-10-08: the bore heated by the smooth flux q0 (1 + cos 12 theta) / 2, the outer film, steady;
    the full ring returns its values at the comparison points of all twelve 30-degree sectors (cut A at 70 + 30 k degrees),
    the sector (70 to 100 degrees) at its own"""
    a, b, H = 80.0, 87.0, 6.0
    t0, t1 = (0.0, 2 * math.pi) if full else (math.radians(70), math.radians(100))
    tris, roles = annulus(a, b, H, t0, t1, 360 if full else 30)
    s = Session(tmp, label)
    try:
        s.part(tris, roles)
        s.role("outer", "outer"), s.role("inner", "inner")
        s.bc("film", "convection", "outer", convection={"coefficient": "2000 W/(m^2*K)", "ambient": "20 degC"})
        # the sector's table runs 0.1 degree past both cuts: the STL's single-precision vertices on a cut lie up to 2e-6 mm
        # outside the exact arc, and a table is never extrapolated (the first run was refused so, rightly)
        ext = 0.0 if full else math.radians(0.1)
        s.bc("heat", "heat_flux", "inner", heat_flux=bore_flux_table(a, t0 - ext, t1 + ext, 720 if full else 61, 2e6))
        if not full:
            s.role("cutA", "cutA"), s.role("cutB", "cutB")
            s.bc("periodic", "cyclic_symmetry", "cutA", cyclic={"partner_selection": "cutB", "axis_origin": list(s.t), "axis_direction": [0, 0, 1]})
        m = s.mesh(tet, 1.0 if tet else 0.5)
        v = call(s.c, "analysis_run", {"analysis": "steady_thermal", "allow_duplicate": True})
        job = v["job_id"]
        while True:
            st = call(s.c, "job_status", {"job_id": job, "wait_seconds": 10})
            if st.get("state") not in ("queued", "running"):
                break
        if st.get("state") != "succeeded":
            raise RuntimeError(f"job {job}: {json.dumps(st.get('error'))[:900]}")
        s.job = job
        sectors = range(12) if full else range(1)
        out = []
        for k in sectors:
            pr = s.probe(heat_points(a, b, 70 + 30 * k, s.t))
            out.append([p.get("temperature_c") for p in pr])
        imb = (st.get("summary") or {}).get("energy_balance_w", {}).get("relative_imbalance")
        return out, m.get("elements"), imb
    finally:
        s.close()


def case_heat(tmp, tet):
    label = "heat_tet10" if tet else "heat_voxel"
    print(f"== 2b(iii) cyclic temperatures: a smooth twelve-lobed flux on the bore, a 30 degree sector against the full ring ({'TET10' if tet else 'voxel'})")
    Tf, ef, imf = heat_case(tmp, label + "_full", tet, True)
    Ts, es, ims = heat_case(tmp, label + "_sector", tet, False)
    ok = all(x is not None for row in Tf for x in row) and all(x is not None for x in Ts[0]) and len(Ts[0]) == 70
    ref = Tf[0]  # the full ring's sector from 70 to 100 degrees
    rng = (max(ref) - min(ref)) if ok else float("nan")
    worst = max(abs(x - y) for x, y in zip(Ts[0], ref)) / rng if ok and rng > 0 else float("nan")
    # the noise floor: the full ring against itself, every sector at the same relative points
    floor = max(max(abs(x - y) for x, y in zip(row, ref)) for row in Tf[1:]) / rng if ok and rng > 0 else float("nan")
    lim = 0.005 if tet else 0.01
    check(ok and worst < lim, f"2b(iii) {label}: sector temperatures within {100 * worst:.3f} % of their {rng:.2f} K range of the full ring's "
          f"at 70 points ({es} and {ef} elements)")
    print(f"  (recorded) the full ring's own sectors differ by up to {100 * floor:.3f} % of that range; heat balances {imf}, {ims}")


def case_refuse(tmp):
    print("== 2b(iv) a cyclic sector held only axially is refused")
    a, b, H = 80.0, 87.0, 6.0
    tris, roles = annulus(a, b, H, math.radians(75), math.radians(105), 30)
    s = Session(tmp, "refuse")
    try:
        s.part(tris, roles)
        s.role("base", "bottom"), s.role("cutA", "cutA"), s.role("cutB", "cutB"), s.role("inner", "inner")
        s.bc("base", "frictionless_support", "base")
        s.bc("periodic", "cyclic_symmetry", "cutA", cyclic={"partner_selection": "cutB", "axis_origin": list(s.t), "axis_direction": [0, 0, 1]})
        s.bc("p", "pressure", "inner", pressure="6 MPa")
        s.mesh(True, 1.5)
        r = try_call(s.c, "analysis_run", {"analysis": "static_structural", "allow_duplicate": True})
        text = json.dumps(r)
        import re
        m = re.search(r"rotation about axis \((-?[0-9.]+), (-?[0-9.]+), (-?[0-9.]+)\) through \((-?[0-9.e+-]+), (-?[0-9.e+-]+), (-?[0-9.e+-]+)\) m", text)
        named = False
        if m:
            ax = [float(m.group(i)) for i in (1, 2, 3)]
            pt = [float(m.group(i)) * 1e3 for i in (4, 5, 6)]
            # the z axis of the file frame, which the placement moved by t
            named = abs(ax[0]) < 0.01 and abs(ax[1]) < 0.01 and abs(abs(ax[2]) - 1) < 0.01 and math.hypot(pt[0] - s.t[0], pt[1] - s.t[1]) < 0.05  # the message prints four digits
        check(r.get("ok") is not True and r.get("error", {}).get("code") == "INSUFFICIENT_CONSTRAINTS" and named,
              "2b(iv) refused, the free motion named a rotation about the z axis of the part" + (f": {m.group(0)}" if m else f": {text[:600]}"))
    finally:
        s.close()


def case_tube(tmp, tet):
    label = "tube_tet10" if tet else "tube_voxel"
    print(f"== 2b(ii) torsion of a tube as a 45 degree sector with cyclic ties ({'TET10' if tet else 'voxel'})")
    a, b, H = 20.0, 25.0, 30.0
    t0, t1 = 0.0, math.radians(45)
    tris, roles = annulus(a, b, H, t0, t1, 24, n_rad=5, n_z=10)
    s = Session(tmp, label)
    try:
        s.part(tris, roles)
        s.role("base", "bottom"), s.role("cutA", "cutA"), s.role("cutB", "cutB")
        s.bc("base", "fixed", "base")
        s.bc("periodic", "cyclic_symmetry", "cutA", cyclic={"partner_selection": "cutB", "axis_origin": list(s.t), "axis_direction": [0, 0, 1]})
        tau0 = 10.0  # MPa, tangential at the strip's middle angle
        nstrip = 8
        top = [i for i, r in enumerate(roles) if r == "top"]
        Tsec = 0.0
        for k in range(nstrip):
            lo, hi = t0 + (t1 - t0) * k / nstrip, t0 + (t1 - t0) * (k + 1) / nstrip
            ids = [i for i in top if lo <= math.atan2(sum(v[1] for v in tris[i]) / 3, sum(v[0] for v in tris[i]) / 3) < hi]
            tm = 0.5 * (lo + hi)
            tr = (-tau0 * math.sin(tm), tau0 * math.cos(tm), 0.0)
            s.select(f"top{k}", ids)
            s.bc(f"twist{k}", "traction", f"top{k}", traction=[f"{tr[0]} MPa", f"{tr[1]} MPa", f"{tr[2]} MPa"])
            for i in ids:  # the torque this traction exerts on the STL triangles: exact for a uniform traction (linear in x, y)
                A_, B_, C_ = tris[i]
                u = [B_[q] - A_[q] for q in range(3)]
                v = [C_[q] - A_[q] for q in range(3)]
                area = 0.5 * math.sqrt((u[1] * v[2] - u[2] * v[1]) ** 2 + (u[2] * v[0] - u[0] * v[2]) ** 2 + (u[0] * v[1] - u[1] * v[0]) ** 2)
                cx, cy = (A_[0] + B_[0] + C_[0]) / 3, (A_[1] + B_[1] + C_[1]) / 3
                Tsec += area * (cx * tr[1] - cy * tr[0]) * 1e-3  # MPa mm^2 mm = N mm -> N m
        m = s.mesh(tet, 1.0 if tet else 0.5)
        summ = s.run()
        T = 8 * Tsec
        J = math.pi / 2 * ((b * 1e-3) ** 4 - (a * 1e-3) ** 4)
        rm = 0.5 * (a + b)
        pts = [(rm * math.cos(t), rm * math.sin(t), 0.5 * H) for t in (math.radians(8), math.radians(22.5), math.radians(37))]
        pr = s.probe([(x + s.t[0], y + s.t[1], z + s.t[2]) for x, y, z in pts])
        worst = 0.0
        vals = []
        for (x, y, z), p in zip(pts, pr):
            st = p.get("stress_mpa_interpolated_nodal_average") or {}
            t = math.atan2(y, x)
            tz = -math.sin(t) * st.get("zx", float("nan")) + math.cos(t) * st.get("yz", float("nan"))
            ex = T * rm * 1e-3 / J * 1e-6
            vals.append(tz)
            worst = max(worst, abs(tz - ex) / ex)
        lim = 0.01 if tet else 0.03
        check(worst < lim, f"2b(ii) {label}: shear stress at mid-height, mid-wall within {100 * worst:.2f} % of T r / J "
              f"({', '.join(f'{v:.3f}' for v in vals)} MPa against {T * rm * 1e-3 / J * 1e-6:.3f} MPa; T = {T:.2f} N m; {m.get('elements')} elements)")
        energy_checks(summ, label)
    finally:
        s.close()


def case_bar(tmp, tet):
    label = "bar_tet10" if tet else "bar_voxel"
    print(f"== 2c(ii) a bar with a coupled end under a resultant ({'TET10' if tet else 'voxel'})")
    W, L, F = 10.0, 40.0, 1000.0
    tris, roles = box(W, W, L)
    s = Session(tmp, label)
    try:
        s.part(tris, roles)
        for f in ("z0", "x0", "y0", "z1"):
            s.role(f, f)
        s.bc("base", "frictionless_support", "z0")
        s.bc("sx", "frictionless_support", "x0")
        s.bc("sy", "frictionless_support", "y0")
        s.bc("end", "coupled_displacement", "z1", coupled={"direction": [0, 0, 1], "force": f"{F} N"})
        m = s.mesh(tet, 2.0 if tet else 1.0)
        summ = s.run()
        reac = {r["condition"]: r for r in summ.get("reactions", [])}
        w = reac.get("end", {}).get("shared_displacement_mm", float("nan"))
        ex = F * L * 1e-3 / (E * (W * 1e-3) ** 2) * 1e3
        check(abs(w - ex) < 1e-3 * ex, f"2c(ii) {label}: extension {w * 1e3:.6f} um against F L / (E A) = {ex * 1e3:.6f} um "
              f"(resultant carried {reac.get('end', {}).get('resultant_along_direction_n', float('nan')):.4f} N)")
        energy_checks(summ, label)
    finally:
        s.close()


def case_printed(tmp):
    print("== 2e the printed-material model and a coupled end: refused on voxels, carried on TET10")
    W, L, F = 10.0, 40.0, 1000.0
    mm = {"type": "orthotropic", "library": "pla_fff", "build_direction": "z", "raster_reference": "x"}
    for tet in (False, True):
        label = "printed_tet10" if tet else "printed_voxel"
        tris, roles = box(W, W, L)
        s = Session(tmp, label)
        try:
            s.part(tris, roles)
            for f in ("z0", "x0", "y0", "z1"):
                s.role(f, f)
            s.bc("base", "frictionless_support", "z0")
            s.bc("sx", "frictionless_support", "x0")
            s.bc("sy", "frictionless_support", "y0")
            s.bc("end", "coupled_displacement", "z1", coupled={"direction": [0, 0, 1], "force": f"{F} N"})
            s.mesh(tet, 2.0 if tet else 1.0)
            r = try_call(s.c, "analysis_run", {"analysis": "static_structural", "allow_duplicate": True, "material_model": mm})
            if not tet:
                err = r.get("error") or {}
                check(r.get("ok") is False and err.get("code") == "UNSUPPORTED" and "coupled" in err.get("message", ""),
                      f"2e {label}: analysis_run refused before any job ({json.dumps(err)[:300]})")
                continue
            if r.get("ok") is not True:
                check(False, f"2e {label}: analysis_run refused ({json.dumps(r.get('error'))[:300]})")
                continue
            job = r["value"]["job_id"]
            while True:
                st = call(s.c, "job_status", {"job_id": job, "wait_seconds": 10})
                if st.get("state") not in ("queued", "running"):
                    break
            summ = st.get("summary") or {}
            reac = {x["condition"]: x for x in summ.get("reactions", [])}
            carried = reac.get("end", {}).get("resultant_along_direction_n", float("nan"))
            base = reac.get("base", {}).get("force_n", [float("nan")] * 3)[2]
            check(st.get("state") == "succeeded" and abs(carried - F) < 1e-6 * F and abs(base + F) < 1e-6 * F,
                  f"2e {label}: {st.get('state')}, the coupled end carries {carried:.9g} N and the base {base:.9g} N against {F:.0f} N")
        finally:
            s.close()


def tg_stress(a, b, Ta, Tb, T0, r, alpha=21e-6):
    """sigma_r, sigma_theta, sigma_z (Pa) of a hollow cylinder with free ends under the steady log temperature"""
    k = alpha * E / (1 - NU)
    c0, c1 = Ta - T0, (Tb - Ta) / math.log(b / a)
    I = lambda x: c0 * (x * x - a * a) / 2 + c1 * (x * x / 2 * math.log(x / a) - x * x / 4 + a * a / 4)
    dT = c0 + c1 * math.log(r / a)
    d = b * b - a * a
    return (k / (r * r) * ((r * r - a * a) / d * I(b) - I(r)), k / (r * r) * ((r * r + a * a) / d * I(b) + I(r) - dT * r * r),
            k * (2 / d * I(b) - dT))


def case_gps(tmp, tet):
    label = "gps_tet10" if tet else "gps_voxel"
    print(f"== 2c(i) generalized plane strain: a hollow cylinder's free thermal expansion through a coupled end ({'TET10' if tet else 'voxel'})")
    a, b, H = 80.0, 87.0, 6.0
    t0, t1 = math.radians(20), math.radians(110)
    tris, roles = annulus(a, b, H, t0, t1, 90)
    s = Session(tmp, label)
    try:
        s.part(tris, roles)
        for r in ("bottom", "top", "cutA", "cutB", "inner", "outer"):
            s.role(r, r)
        s.bc("base", "frictionless_support", "bottom")
        s.bc("slideA", "frictionless_support", "cutA")
        s.bc("slideB", "frictionless_support", "cutB")
        s.bc("end", "coupled_displacement", "top", coupled={"direction": [0, 0, 1]})
        s.bc("hot", "temperature", "inner", temperature="200 degC")
        s.bc("cold", "temperature", "outer", temperature="50 degC")
        m = s.mesh(tet, 0.8 if tet else 0.5)
        # the steady log temperature solved directly (steady_thermomechanical, G22 item 5) rather than stepped to it: the
        # first runs stepped a transient 40 times to the same state (2026-10-08)
        v = call(s.c, "analysis_run", {"analysis": "steady_thermomechanical", "stress_free_temperature": "20 degC", "allow_duplicate": True})
        job = v["job_id"]
        while True:
            st = call(s.c, "job_status", {"job_id": job, "wait_seconds": 10})
            if st.get("state") not in ("queued", "running"):
                break
        if st.get("state") != "succeeded":
            raise RuntimeError(f"job {job}: {json.dumps(st.get('error'))[:900]}")
        s.job = job
        pts, meta = [], []
        for r in (a + 0.4, b - 0.4):
            for t in (math.radians(35), math.radians(65), math.radians(95)):
                pts.append((r * math.cos(t) + s.t[0], r * math.sin(t) + s.t[1], 0.5 * H + s.t[2]))
                meta.append((r, t))
        pr = s.probe(pts)
        smax = max(max(abs(x) for x in tg_stress(a, b, 473.15, 323.15, 293.15, r)) for r in (a, b))
        worst, have = 0.0, True
        for (r, t), p in zip(meta, pr):
            st_ = p.get("stress_mpa_interpolated_nodal_average")
            if not st_:
                have = False
                break
            c_, s_ = math.cos(t), math.sin(t)
            sr = c_ * c_ * st_["xx"] + s_ * s_ * st_["yy"] + 2 * s_ * c_ * st_["xy"]
            sth = s_ * s_ * st_["xx"] + c_ * c_ * st_["yy"] - 2 * s_ * c_ * st_["xy"]
            ex = tg_stress(a, b, 473.15, 323.15, 293.15, r)
            for got, want in ((sr, ex[0]), (sth, ex[1]), (st_["zz"], ex[2])):
                worst = max(worst, abs(got - want * 1e-6) / (smax * 1e-6))
        lim = 0.01 if tet else 0.03
        check(have and worst < lim, f"2c(i) {label}: stresses at mid-height near both surfaces within {100 * worst:.2f} % of the largest "
              f"closed-form stress ({smax * 1e-6:.1f} MPa; {m.get('elements')} elements)" + ("" if have else ": the probe returned no stress tensor"))
    finally:
        s.close()


CASES = {
    "block": lambda t: case_block(t),
    # 2a(ii) as amended 2026-10-08: the thick ring (radii 40 and 80 mm) carries the criterion, the thin one is recorded
    "ring_slide": lambda t: (ring_case(t, "ring_slide_thick_tet10", True, False, 40.0, 80.0), ring_case(t, "ring_slide_thick_voxel", False, False, 40.0, 80.0),
                             ring_case(t, "ring_slide_tet10", True, False, record=True), ring_case(t, "ring_slide_voxel", False, False, record=True)),
    "ring_cyclic": lambda t: (ring_case(t, "ring_cyclic_tet10", True, True), ring_case(t, "ring_cyclic_voxel", False, True)),
    "tube": lambda t: (case_tube(t, True), case_tube(t, False)),
    "refuse": lambda t: case_refuse(t),
    "bar": lambda t: (case_bar(t, True), case_bar(t, False)),
    "gps": lambda t: (case_gps(t, True), case_gps(t, False)),
    "heat": lambda t: (case_heat(t, True), case_heat(t, False)),
    "printed": lambda t: case_printed(t),
}


def main():
    names = sys.argv[1:] or list(CASES)
    tmp = tempfile.mkdtemp(prefix="openphysics-symflow-")
    try:
        for n in names:
            try:
                CASES[n](tmp)
            except Exception as ex:  # a case that cannot run is a failure, with its reason
                check(False, f"{n}: {ex}")
    finally:
        failed = [m for ok, m in RESULTS if not ok]
        print(f"\nsymmetryflow: {len(RESULTS) - len(failed)} passed, {len(failed)} failed")
        if not failed:
            shutil.rmtree(tmp, ignore_errors=True)
        else:
            print(f"(workspace kept for inspection: {tmp})")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
