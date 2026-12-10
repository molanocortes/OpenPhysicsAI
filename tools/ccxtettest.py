#!/usr/bin/env python3
"""ccxtettest.py - CalculiX element for element on the engine's TET4, TET10 and hex8 runs (make test-crosscheck)

The criteria are X1 to X8 of docs/release/REFERENCE_CASES.md ("Structural verification", part C), written 2026-11-04
before the first run. Each case is built through openphysics-mcp in embedded mode from an STL file this script writes,
solved by the engine with linear_solver direct, exported by tools/ccx_crosscheck.py (the identical discrete problem as
a CalculiX deck), solved by CalculiX 2.23 as a separate program, and compared:

  X1  TET10 cantilever 100 x 10 x 10 mm, steel (E 200 GPa, nu 0.3, 7850 kg/m^3: the check's stated constants), root
      fixed, 100 N along -z on the tip face, surface size 2.5 mm (2 mm before the amendment of 2026-11-04): strain energy, load-set mean displacement and support
      reaction totals within 1e-6 relative; every integration point matched one to one by coordinates (within 1e-5 of
      the model's diagonal) and every stress component within 1e-5 of the largest von Mises stress; no singular
      system, zero pivot or error in CalculiX's log
  X2  the same with TET4 (C3D4)
  X3  tettest T4's quarter plate with a hole in mm (a 10, W 40, t 5), TET10 at 2.5 mm, frictionless supports on x = 0,
      y = 0, z = 0, 10 MPa along x on x = W: strain energy within 1e-6 (the rest reported)
  X4  X1 with gravity 9.81 m/s^2 along -z added: X1's quantities and tolerances
  X5  X1's run exported with E x 1.01: the comparison fails
  X6  hex8 as before (a voxel cantilever of X1's size at 2 mm): full_integration against C3D8 within 1e-6 (load-set
      displacement, energy, probe stress, reaction balance) and every point within 1e-5; incompatible_modes against
      C3D8I within 2 % (displacement, energy) and 5 % (probe stress)
  X7  refused by name: a coupled_displacement condition, frictionless supports in rotated frames (a turned block), the
      orthotropic printed-material model, an element type that is not hex8, tet4 or tet10 (a rewritten header)
  X8  all of it in under a minute

CalculiX is found through $CCX, ~/.navier-eval-tools/ccx-env/bin/ccx or ~/.openphysicsai/eval-tools/ccx-env/bin/ccx.
Where it (or NumPy) is absent the script prints UNAVAILABLE and exits 0: nothing was compared then. CalculiX is GPL-2.0
and runs only as a separate program; nothing of it is copied or linked.

Usage: python3 tools/ccxtettest.py [--keep DIR] [case ...]   (cases: x1 x2 x3 x4 x5 x6 x7; default all)
Without --keep the work goes to a temporary folder, removed at the end unless a comparison or refusal check failed (a
failed X8 alone, the timing, removes it too); with --keep DIR it stays in DIR.
"""
import json
import math
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

RESULTS = []
# surface size of the tetrahedral cases: 2.5 mm since the amendment of 2026-11-04 (at 2 mm the engine's direct-solver guard
# refused X1, 63.5 million factor entries against 60 million)
TET_SIZE = 2.5
STEEL = {"id": "steel_check", "name": "steel constants stated by the check", "family": "metal", "status": "user_supplied",
         "provenance": "the stated constants of tools/ccxtettest.py (docs/release/REFERENCE_CASES.md, part C): E 200 GPa, nu 0.3, 7850 kg/m^3",
         "density_kg_m3": {"value": 7850}, "youngs_modulus_pa": {"value": 200e9}, "poisson_ratio": {"value": 0.3}}


def find_ccx():
    for p in (os.environ.get("CCX"), str(Path.home() / ".navier-eval-tools/ccx-env/bin/ccx"), str(Path.home() / ".openphysicsai/eval-tools/ccx-env/bin/ccx")):
        if p and Path(p).is_file() and os.access(p, os.X_OK):
            return p
    return None


def check(ok, msg):
    RESULTS.append((bool(ok), msg))
    print(("  pass " if ok else "  FAIL ") + msg, flush=True)


# ---- geometry: binary STL with named triangle roles -------------------------------------------------------------------

def write_stl(path, tris):
    with open(path, "wb") as f:
        f.write(b"ccxtettest".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for a, b, c in tris:
            u = [b[k] - a[k] for k in range(3)]
            v = [c[k] - a[k] for k in range(3)]
            n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
            ln = math.sqrt(sum(x * x for x in n)) or 1.0
            f.write(struct.pack("<12fH", *(x / ln for x in n), *a, *b, *c, 0))


def signed_volume(tris):
    return sum(a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]) for a, b, c in tris) / 6


def quad(tris, roles, role, p0, p1, p2, p3):
    """two triangles of the quadrilateral p0 p1 p2 p3 (counter-clockwise seen from outside)"""
    tris.append((p0, p1, p2)), roles.append(role)
    tris.append((p0, p2, p3)), roles.append(role)


def box(Lx, Ly, Lz, Q=None):
    """a box [0, L]^3 turned by Q (rows), faces named x0 x1 y0 y1 z0 z1 in its own frame"""
    def c(x, y, z):
        return (x, y, z) if Q is None else tuple(sum(Q[r][k] * (x, y, z)[k] for k in range(3)) for r in range(3))
    tris, roles = [], []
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


def holed_plate(a, W, t, n_arc=48, n_rad=6):
    """tettest T4's quarter plate [0, W] x [0, W] x [0, t] less the hole of radius a about the z axis; roles x0 y0 x1 y1
    z0 z1 hole. Rays from the origin join each hole point to the square's edge at the same angle (n_arc even, so that
    the corner (W, W) at 45 degrees is a vertex)."""
    th = [0.5 * math.pi * i / n_arc for i in range(n_arc + 1)]
    inner = [(a * math.cos(x), a * math.sin(x)) for x in th]
    inner[0], inner[-1] = (a, 0.0), (0.0, a)

    def outer(x):
        if x <= math.pi / 4 + 1e-12:
            return (W, W * math.tan(x)) if x < math.pi / 4 - 1e-12 else (W, W)
        return (W / math.tan(x), W) if x < math.pi / 2 - 1e-12 else (0.0, W)
    outr = [outer(x) for x in th]
    # the end points are the very tuples of the hole and the outer edge, so that every face shares its vertices exactly
    ring = [[p if j == 0 else q if j == n_rad else (p[0] + (q[0] - p[0]) * j / n_rad, p[1] + (q[1] - p[1]) * j / n_rad) for j in range(n_rad + 1)]
            for p, q in zip(inner, outr)]
    tris, roles = [], []
    for i in range(n_arc):
        for j in range(n_rad):
            p00, p01, p10, p11 = ring[i][j], ring[i][j + 1], ring[i + 1][j], ring[i + 1][j + 1]
            # bottom (outward -z) and top (outward +z); angle grows counter-clockwise about +z
            quad(tris, roles, "z0", (*p00, 0.0), (*p10, 0.0), (*p11, 0.0), (*p01, 0.0))
            quad(tris, roles, "z1", (*p00, t), (*p01, t), (*p11, t), (*p10, t))
        p, q = inner[i], inner[i + 1]
        quad(tris, roles, "hole", (*p, 0.0), (*p, t), (*q, t), (*q, 0.0))  # outward: towards the axis
        p, q = outr[i], outr[i + 1]
        quad(tris, roles, "x1" if p[0] == W and q[0] == W else "y1", (*p, 0.0), (*q, 0.0), (*q, t), (*p, t))
    for j in range(n_rad):  # the cut planes y = 0 (angle 0) and x = 0 (angle 90 degrees)
        p, q = ring[0][j], ring[0][j + 1]
        quad(tris, roles, "y0", (*p, 0.0), (*q, 0.0), (*q, t), (*p, t))
        p, q = ring[n_arc][j], ring[n_arc][j + 1]
        quad(tris, roles, "x0", (*p, 0.0), (*p, t), (*q, t), (*q, 0.0))
    return tris, roles


# ---- the operation layer ------------------------------------------------------------------------------------------------

def call(c, name, args):
    r = c.call(name, args)
    sc = r.get("result", {}).get("structuredContent") or {}
    if sc.get("ok") is not True:
        raise RuntimeError(f"{name}: {json.dumps(sc.get('error'))[:1200]}")
    return sc.get("value", {})


class Session:
    def __init__(self, tmp, name):
        from mcptest import Client
        self.dir = Path(tmp) / name
        self.dir.mkdir(parents=True, exist_ok=True)
        self.c = Client(["--embedded", "--workspace", str(self.dir / "ws"), "--allow-read", str(self.dir), "--allow-write", str(self.dir)])
        self.c.initialize()
        call(self.c, "project_create", {"name": name, "description": "CalculiX element-for-element check", "overwrite": True})

    def close(self):
        try:
            self.c.close()
        except Exception:
            pass

    def part(self, tris, roles):
        path = self.dir / "part.stl"
        write_stl(path, tris)
        imp = call(self.c, "geometry_import", {"path": str(path), "units": "mm", "name": "p", "units_source": "user"})
        self.t = (imp.get("body", {}).get("placement", {}) or {}).get("translation_mm", [0, 0, 0])
        call(self.c, "material_define", {"material": STEEL})
        call(self.c, "material_assign", {"body": "p", "material": STEEL["id"], "source": "user"})
        self.roles = roles

    def role(self, name):
        ids = [i for i, r in enumerate(self.roles) if r == name]
        return call(self.c, "selection_create", {"name": name, "body": "p", "query": {"triangles": ids}, "mode": "triangle", "description": name})

    def bc(self, name, kind, sel=None, **kw):
        args = {"name": name, "kind": kind, "source": "user"}
        if sel:
            args["selection"] = sel
        args.update(kw)
        return call(self.c, "boundary_apply", args)

    def mesh(self, method, size, order=2):
        args = {"method": "tet", "surface_size": f"{size} mm", "order": order} if method == "tet" else {"method": "voxel", "element_size": f"{size} mm"}
        return call(self.c, "mesh_generate", args)["mesh"]

    def run(self, **extra):
        args = {"analysis": "static_structural", "allow_duplicate": True, "linear_solver": "direct"}
        args.update(extra)
        v = call(self.c, "analysis_run", args)
        job = v["job_id"]
        while True:
            st = call(self.c, "job_status", {"job_id": job, "wait_seconds": 10})
            if st.get("state") not in ("queued", "running"):
                break
        if st.get("state") != "succeeded":
            raise RuntimeError(f"job {job}: {json.dumps(st.get('error'))[:1200]}")
        run_dir = st.get("run_directory") or v.get("run_directory")
        if not run_dir or not (Path(run_dir) / "results.nvr").exists():
            raise RuntimeError(f"job {job}: no results.nvr in {run_dir}")
        return Path(run_dir)


def cantilever(s, gravity=False):
    s.part(*box(100.0, 10.0, 10.0))
    s.role("x0"), s.role("x1")
    s.bc("root", "fixed", "x0")
    s.bc("tip", "force", "x1", force=["0 N", "0 N", "-100 N"])
    if gravity:
        s.bc("weight", "gravity", acceleration=["0 m/s^2", "0 m/s^2", "-9.81 m/s^2"])


# ---- CalculiX ---------------------------------------------------------------------------------------------------------------

def run_ccx(ccx, d):
    env = dict(os.environ, OMP_NUM_THREADS="1", CCX_NPROC_STIFFNESS="1", CCX_NPROC_EQUATION_SOLVER="1")
    t0 = time.time()
    with open(d / "ccx.log", "w") as log:
        rc = subprocess.run([ccx, "-i", "model"], cwd=d, stdout=log, stderr=subprocess.STDOUT, env=env).returncode
    text = (d / "ccx.log").read_text(errors="replace")
    solver = next((l.strip() for l in text.splitlines() if "solver" in l.lower()), "solver not named in the log")
    return rc, time.time() - t0, solver


def same_problem(cc, ccx, run, d, label, element=None, probe=None, modulus_scale=1.0):
    cc.export(run, d, element, probe, False, True, modulus_scale)
    rc, secs, solver = run_ccx(ccx, d)
    if rc != 0 or not (d / "model.dat").exists():
        check(False, f"{label}: CalculiX exited with {rc} ({secs:.1f} s)")
        return None
    res = cc.compare(run, d)
    res["ccx_seconds"], res["ccx_solver"] = secs, solver
    (d / "comparison.json").write_text(json.dumps(res, indent=1))
    print(f"  {label}: {res['case']['nodes']} nodes, {res['case']['elements']} {res['case']['ccx_element']}; engine {res['case']['openphysics_solver']}; "
          f"CalculiX: {solver} ({secs:.1f} s)", flush=True)
    return res


def bad_messages(res):
    return [m for m in res["ccx_messages"] if any(w in m.lower() for w in ("singular", "zero pivot", "error", "nonpositive", "negative jacobian"))]


def report(res, label, energy_only=False):
    e = res["strain_energy_nmm"]["relative_difference"]
    msg = [f"energy {e:+.2e}"]
    if "load_region_nodal_mean_mm" in res:
        msg.append(f"load-set displacement {res['load_region_nodal_mean_mm']['relative_difference']:+.2e}")
    msg.append("reactions " + ", ".join(f"{k} {v['reaction_force_n']['relative_difference']:.2e}" for k, v in res["supports"].items()))
    ip = res.get("integration_point_stress", {})
    if ip:
        msg.append(f"stress {ip['relative_to_largest_von_mises']:.2e} of {ip['largest_von_mises_openphysics_mpa']:.4g} MPa over {ip['points']} points "
                   f"(matched within {ip['largest_matching_distance_mm']:.1e} mm)")
    print(f"  {label}: " + "; ".join(msg), flush=True)


def x1_like(res, label):
    report(res, label)
    v = res["verdict"]
    check(v["agrees"], f"{label}: energy, load-set displacement, reaction totals within 1e-6 and every integration-point stress within 1e-5 of the "
          f"largest von Mises stress{'' if v['agrees'] else ': ' + '; '.join(v['failed'])}")
    bad = bad_messages(res)
    check(not bad, f"{label}: CalculiX's log names no singular system, zero pivot or error{'' if not bad else ': ' + '; '.join(bad[:3])}")


# ---- the cases ----------------------------------------------------------------------------------------------------------------

def case_tet(cc, ccx, tmp, order, gravity=False, label="X1"):
    s = Session(tmp, label.lower())
    try:
        cantilever(s, gravity)
        m = s.mesh("tet", TET_SIZE, order)
        run = s.run()
    finally:
        s.close()
    print(f"  {label}: TET{4 if order == 1 else 10} mesh {m.get('elements')} elements, {m.get('nodes')} nodes", flush=True)
    res = same_problem(cc, ccx, run, Path(tmp) / f"{label.lower()}_ccx", label)
    if res:
        x1_like(res, label)
    return run


def case_x3(cc, ccx, tmp):
    s = Session(tmp, "x3")
    try:
        a, W, t = 10.0, 40.0, 5.0
        tris, roles = holed_plate(a, W, t)
        vol = signed_volume(tris)
        exact = (W * W - math.pi * a * a / 4) * t
        if abs(vol - exact) > 0.01 * exact:
            raise RuntimeError(f"the plate STL encloses {vol:.2f} mm^3 against {exact:.2f} (orientation or closure)")
        s.part(tris, roles)
        for r in ("x0", "y0", "z0", "x1"):
            s.role(r)
        for r in ("x0", "y0", "z0"):
            s.bc(f"sym_{r}", "frictionless_support", r)
        s.bc("pull", "traction", "x1", traction=["10 MPa", "0 MPa", "0 MPa"])
        m = s.mesh("tet", TET_SIZE, 2)
        run = s.run()
    finally:
        s.close()
    print(f"  X3: TET10 mesh {m.get('elements')} elements, {m.get('nodes')} nodes", flush=True)
    res = same_problem(cc, ccx, run, Path(tmp) / "x3_ccx", "X3")
    if res:
        report(res, "X3")
        e = res["strain_energy_nmm"]["relative_difference"]
        check(abs(e) <= 1e-6, f"X3: strain energy within 1e-6 ({e:+.2e}: {res['strain_energy_nmm']['openphysics']:.7g} against {res['strain_energy_nmm']['ccx']:.7g} N mm)")
        print(f"  X3 (reported): verdict of all quantities {'agrees' if res['verdict']['agrees'] else 'differs: ' + '; '.join(res['verdict']['failed'])}", flush=True)


def case_x5(cc, ccx, tmp, run):
    res = same_problem(cc, ccx, run, Path(tmp) / "x5_ccx", "X5", modulus_scale=1.01)
    if res:
        e = res["strain_energy_nmm"]["relative_difference"]
        check(not res["verdict"]["agrees"] and abs(e) > 1e-6, f"X5: the deck with E x 1.01 fails the comparison (energy {e:+.3e}; "
              f"{len(res['verdict']['failed'])} quantities outside their tolerance)")


def case_x6(cc, ccx, tmp):
    s = Session(tmp, "x6")
    runs = {}
    try:
        cantilever(s)
        m = s.mesh("voxel", 2.0)
        for f in ("full_integration", "incompatible_modes"):
            runs[f] = s.run(formulation=f)
        probe = [s.t[0] + 51.0, s.t[1] + 5.0, s.t[2] + 9.0]  # mid-span, the top layer of voxels (build frame)
    finally:
        s.close()
    print(f"  X6: voxel mesh {m.get('elements')} elements, {m.get('nodes')} nodes; probe at {probe} mm", flush=True)
    res = same_problem(cc, ccx, runs["full_integration"], Path(tmp) / "x6_c3d8", "X6 C3D8", "C3D8", probe)
    if res:
        report(res, "X6 C3D8")
        rf = res["reaction_force_n"]
        sx = res["probe_stress_mean_mpa"].get("xx", {}).get("relative_difference")
        check(res["verdict"]["agrees"] and sx is not None and abs(sx) <= 1e-6 and rf["openphysics_balance"] <= 1e-6 and rf["ccx_balance"] <= 1e-6,
              f"X6 C3D8 against full_integration: within 1e-6 (probe sigma_xx {sx:+.2e}, balance {rf['openphysics_balance']:.1e} and {rf['ccx_balance']:.1e}) "
              f"and every point within 1e-5{'' if res['verdict']['agrees'] else ': ' + '; '.join(res['verdict']['failed'])}")
    res = same_problem(cc, ccx, runs["incompatible_modes"], Path(tmp) / "x6_c3d8i", "X6 C3D8I", "C3D8I", probe)
    if res:
        report(res, "X6 C3D8I")
        dd = res["load_region_nodal_mean_mm"]["relative_difference"]
        de = res["strain_energy_nmm"]["relative_difference"]
        sx = res["probe_stress_mean_mpa"].get("xx", {}).get("relative_difference")
        check(abs(dd) <= 0.02 and abs(de) <= 0.02 and sx is not None and abs(sx) <= 0.05,
              f"X6 C3D8I against incompatible_modes (X1c): displacement {dd:+.3e} and energy {de:+.3e} within 2 %, probe sigma_xx {sx:+.3e} within 5 %")


def expect_refusal(cc, run, d, words, label):
    try:
        cc.export(run, d)
        check(False, f"{label}: exported, not refused")
    except cc.Refused as r:
        msg = str(r.code)
        check(all(w in msg for w in words), f"{label}: refused by name: {msg[:220]}")
    except Exception as e:  # anything else is a crash
        check(False, f"{label}: crashed with {type(e).__name__}: {e}")


def case_x7(cc, tmp, x1_run):
    s = Session(tmp, "x7_coupled")
    try:
        s.part(*box(100.0, 10.0, 10.0))
        s.role("x0"), s.role("x1")
        s.bc("root", "fixed", "x0")
        s.bc("end", "coupled_displacement", "x1", coupled={"direction": [0, 0, 1], "force": "-100 N"})
        s.mesh("tet", 5.0, 2)
        run = s.run()
    finally:
        s.close()
    expect_refusal(cc, run, Path(tmp) / "x7_coupled_ccx", ["coupled_displacement", "'end'"], "X7 coupled_displacement")
    s = Session(tmp, "x7_sliding")
    try:
        Q = axis_angle((1, 2, 3), math.radians(30))
        tris, roles = box(10.0, 10.0, 10.0, Q)
        s.part(tris, roles)
        for f in ("x0", "y0", "z0", "x1"):
            s.role(f)
        for f in ("x0", "y0", "z0"):
            s.bc(f"slide_{f}", "frictionless_support", f)
        e1 = [Q[0][0], Q[1][0], Q[2][0]]
        s.bc("pull", "traction", "x1", traction=[f"{50.0 * e1[k]} MPa" for k in range(3)])
        s.mesh("tet", 2.5, 2)
        run = s.run()
    finally:
        s.close()
    expect_refusal(cc, run, Path(tmp) / "x7_sliding_ccx", ["frictionless_support", "rotated frames"], "X7 frictionless supports on a turned block")
    s = Session(tmp, "x7_printed")
    try:
        cantilever(s)
        s.mesh("tet", 5.0, 2)
        run = s.run(material_model={"type": "orthotropic", "library": "pla_fff", "build_direction": "z", "raster_reference": "x"})
    finally:
        s.close()
    expect_refusal(cc, run, Path(tmp) / "x7_printed_ccx", ["orthotropic"], "X7 printed orthotropic material")
    # a synthetic file: X1's results with element_type rewritten to hex20
    if x1_run is None:
        check(False, "X7 element type hex20 NOT RUN: X1's run is missing")
        return
    d = Path(tmp) / "x7_hex20"
    d.mkdir(parents=True, exist_ok=True)
    raw = (x1_run / "results.nvr").read_bytes()
    (hlen,) = struct.unpack("<Q", raw[8:16])
    header = json.loads(raw[16:16 + hlen])
    header["element_type"] = "hex20"
    hb = json.dumps(header).encode()
    (d / "results.nvr").write_bytes(raw[:8] + struct.pack("<Q", len(hb)) + hb + raw[16 + hlen:])
    expect_refusal(cc, d, Path(tmp) / "x7_hex20_ccx", ["hex20"], "X7 element type hex20 (synthetic header)")
    p = subprocess.run([sys.executable, str(ROOT / "tools/ccx_crosscheck.py"), "export", str(d), str(Path(tmp) / "x7_hex20_cli")], capture_output=True, text=True)
    check(p.returncode == 3 and "hex20" in p.stderr and "Traceback" not in p.stderr,
          f"X7 the command line refuses it with exit status {p.returncode}: {p.stderr.strip()[:160]}")


def main():
    args = [a for a in sys.argv[1:]]
    keep = None
    if "--keep" in args:
        i = args.index("--keep")
        keep = Path(args[i + 1]).resolve()
        del args[i:i + 2]
    cases = set(args) or {"x1", "x2", "x3", "x4", "x5", "x6", "x7"}
    ccx = find_ccx()
    if not ccx:
        print("ccxtettest: UNAVAILABLE: CalculiX (ccx) not found ($CCX, ~/.navier-eval-tools/ccx-env/bin/ccx, ~/.openphysicsai/eval-tools/ccx-env/bin/ccx); "
              "nothing was compared")
        return 0
    try:
        import numpy  # noqa: F401
    except ImportError:
        print("ccxtettest: UNAVAILABLE: NumPy is not installed (tools/ccx_crosscheck.py needs it); nothing was compared")
        return 0
    import ccx_crosscheck as cc
    version = subprocess.run([ccx, "-v"], capture_output=True, text=True).stdout.strip()
    print(f"ccxtettest: {version} at {ccx}", flush=True)
    tmp = Path(tempfile.mkdtemp(prefix="openphysics-ccxtet-")) if keep is None else keep
    tmp.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    state = {"x1": None}

    def guarded(label, fn):
        t1 = time.time()
        try:
            return fn()
        except Exception as e:
            text = str(e)
            if "RESOURCE_LIMIT" in text:
                check(False, f"{label} NOT RUN: the engine refused the direct solve: {text[:300]}")
            else:
                check(False, f"{label} stopped by {type(e).__name__}: {text[:600]}")
            return None
        finally:
            print(f"  ({label}: {time.time() - t1:.1f} s)", flush=True)

    if cases & {"x1", "x5", "x7"}:
        print("== X1 TET10 cantilever against C3D10", flush=True)
        state["x1"] = guarded("X1", lambda: case_tet(cc, ccx, tmp, 2, label="X1"))
    if "x2" in cases:
        print("== X2 TET4 cantilever against C3D4", flush=True)
        guarded("X2", lambda: case_tet(cc, ccx, tmp, 1, label="X2"))
    if "x3" in cases:
        print("== X3 quarter plate with a hole, TET10, frictionless symmetry planes", flush=True)
        guarded("X3", lambda: case_x3(cc, ccx, tmp))
    if "x4" in cases:
        print("== X4 X1 with gravity", flush=True)
        guarded("X4", lambda: case_tet(cc, ccx, tmp, 2, gravity=True, label="X4"))
    if "x5" in cases:
        print("== X5 X1 exported with E x 1.01", flush=True)
        if state["x1"] is None:
            check(False, "X5 NOT RUN: X1's run is missing")
        else:
            guarded("X5", lambda: case_x5(cc, ccx, tmp, state["x1"]))
    if "x6" in cases:
        print("== X6 hex8 voxels against C3D8 and C3D8I", flush=True)
        guarded("X6", lambda: case_x6(cc, ccx, tmp))
    if "x7" in cases:
        print("== X7 refusals", flush=True)
        guarded("X7", lambda: case_x7(cc, tmp, state["x1"]))
    secs = time.time() - t0
    stopped = any(" stopped by " in m or " NOT RUN" in m for ok, m in RESULTS if not ok)
    if cases == {"x1", "x2", "x3", "x4", "x5", "x6", "x7"} and not stopped:
        check(secs < 60, f"X8: every case in {secs:.1f} s (under a minute)")
    elif stopped:
        print("  X8 not evaluated: a case stopped before the end", flush=True)
    failed = [m for ok, m in RESULTS if not ok]
    print(f"\nccxtettest: {len(RESULTS) - len(failed)} passed, {len(failed)} failed ({secs:.1f} s)")
    # the work folder (MCP workspaces, results files, decks, CalculiX output: 30 to 70 MB) is kept only when --keep names
    # one or a comparison or refusal check failed, where it is what explains the failure; X8 is a timing and its failure
    # leaves nothing to inspect, so it alone does not keep the folder (the disk of the development Mac runs near full)
    kept_for = [m for m in failed if not m.startswith("X8")]
    if keep is None and not kept_for:
        shutil.rmtree(tmp, ignore_errors=True)
        if failed:
            print(f"  the work folder {tmp} was removed: only the timing check X8 failed (--keep DIR keeps it)")
    elif keep is None:
        print(f"  the work is kept in {tmp} because a comparison or refusal check failed; remove it when done")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
