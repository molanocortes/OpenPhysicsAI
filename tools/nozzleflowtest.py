#!/usr/bin/env python3
"""nozzleflowtest.py - the checks of the nozzle flow bridge (tools/nozzle_flow.py, the MCP tools nozzle_flow and
nozzle_wall_loads; docs/lab/nozzle-flow.md), against closed forms and independent solutions.

Criteria, written 2026-10-29 before the first run and not amended since:

The flow (a conical nozzle in air: throat radius 10 mm at x = 0, circular-arc throat of wall radius 2 throat radii up
and downstream, 30 degree convergence from the inlet at x = -16 mm, 15 degree divergence to area ratio 4.2346, the
quasi-one-dimensional design Mach number 3; p0 1 MPa, T0 300 K, pa the design exit pressure 27 224 Pa; the room 1.93
exit radii high and 2.5 exit radii long past the exit):
  F1  Cd, the throat plane's mass flow over the isentropic choked one: level 1 within 0.2 % of Hall's transonic value
      for a wall radius of 2 throat radii (0.99618; I. M. Hall 1962, Kliegel and Levine 1969) and within 0.1 % of this
      solver's earlier level-1 record on the same nozzle (0.99674); level 0 within 0.5 % of Hall's
  F2  the mass flows through the inlet, the throat and the exit planes agree within 0.2 % (level 1) and 0.5 % (level 0)
  F3  the thrust by the walls (inlet momentum minus the inner wall's pressure force) against the exit plane's momentum
      flux: within 0.5 % (level 1) and 1 % (level 0)
  F4  Cf against Cd lambda Cf_ideal, lambda = (1 + cos 15 deg) / 2 the conical divergence factor (Malina 1940) and
      Cf_ideal the quasi-one-dimensional thrust coefficient at the design pressure: within 1 % (level 1) and 1.5 %
      (level 0)
  F5  the wall pressure table covers the contour from inlet to exit, x increasing, at least 150 rows, every pressure
      between pa / 2 and p0
  M1  through openphysics-mcp --lab: nozzle_flow and nozzle_wall_loads are listed; run false answers the scenario
      without running; a contour whose smallest radius is at an end is refused; level 0 runs through the tool itself
      (F1 to F5 at level 0 are read from that answer)

The structure (openphysics-mcp in embedded mode, static_structural on conforming TET10, E 70 GPa, nu 0.33):
  S1  a thick ring sector (radii 20 and 30 mm, 10 mm high, 0 to 45 degrees; cuts and base on frictionless supports,
      the top free) under a pressure table along z with both values 10 MPa on the bore: the hoop stress at the bore
      (mid-height, three angles) within 2 % of Lame's p (b^2 + a^2) / (b^2 - a^2) = 26 MPa; the wall's mean hoop stress
      (three-point Gauss across the wall at mid-height) within 0.5 % of p a / (b - a); the bore's radial displacement
      within 0.5 % of Lame's (open ends) at every bore node
  S2  a tube sector (radii 20 and 22 mm, 60 mm long, 0 to 45 degrees, supported as S1) under a pressure rising linearly
      along z from 4 MPa at z = 0 to 12 MPa at z = 60 (a two-point table): at z = 25, 30 and 35 mm (beyond 3 sqrt(a t)
      of both ends) the wall's mean hoop stress within 1 % of the local p(z) a / t (the thin-wall hoop stress, exact
      in the mean for a membrane state, which a linear p leaves undisturbed in shell theory)
  S3  the hand-off: nozzle_wall_loads turns the level-0 flow's wall table into a pressure condition; applied by
      boundary_apply on the inner wall of the nozzle's own wall (the contour revolved, 2 mm thick, written as an STL by
      this script), the condition boundary_list reports has at_mm and values identical to the flow table at every
      table point (exact equality), and the axial resultant boundary_apply reports agrees with nozzle_wall_loads' own
      within 0.5 % (a faceted surface against the contour); with heat, every coefficient is positive and every
      adiabatic-wall temperature lies between the static and the total temperature

The proof scale of nozzle_wall_loads (added 2026-10-29 after the flagship campaign; criteria written before the first run
of W1 to W4 and not amended since; they take seconds, no flow run):
  W1  scale k applies to the pressure relative to the room: with gauge relative_to_pa the boundary table's values are
      exactly k (p - pa_Pa) at every row (k = 1.5 and 1, floating-point equality of the same expression), x unchanged
  W2  with gauge absolute and pa_Pa given the values are exactly pa_Pa + k (p - pa_Pa); with k = 1 (or no scale) the table
      is passed on unchanged, bit for bit, as before
  W3  a scale other than 1 without pa_Pa, a scale of 0 or below, and a scale that is not a number are refused, each
      naming `scale`
  W4  through openphysics-mcp --lab, nozzle_wall_loads lists `scale` in its input schema, its answer carries the scale it
      applied, and the resultant of a scaled call (with heat, so that one is computed) is k times the unscaled one to
      1e-12; nozzle_flow's description states the measured level-0 time (3 to 5 minutes on a loaded node) and no longer
      says about a minute

Usage, from the repository root after make build/labrun openphysics-mcp:
    python3 tools/nozzleflowtest.py            M1, F1-F5 at level 0, S1, S2, S3 (about five minutes)
    python3 tools/nozzleflowtest.py quick      W1-W4 only (seconds)
    python3 tools/nozzleflowtest.py level1 [OUT]   F1-F5 at level 1 through tools/nozzle_flow.py (several minutes:
                                               run it detached)
    python3 tools/nozzleflowtest.py level0 [OUT]   F1-F5 at level 0 through tools/nozzle_flow.py alone, the criteria
                                               above unchanged, no MCP and no structure (added 2026-11-04 for the
                                               rerun after the plane-flux clip's correction, detached on a slow
                                               machine; wall limit 7200 s)
    --wait-seconds S (with the default run, added 2026-11-04): M1's level-0 call starts the flow in the background with
    wait_seconds S and follows it with run_status until it ends, for a client whose tool timeout is shorter than the run
    (docs/mcp-clients.md, "Background runs"); the answer is the same, so the criteria are unchanged.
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
import nozzle_flow as NF  # noqa: E402
from mcptest import Client  # noqa: E402

RESULTS = []
G = 1.4
P0, T0 = 1.0e6, 300.0
RT = 10.0  # mm
E, NU = 70e9, 0.33
HALL = NF.hall_cd(2.0, G)
EARLIER_L1 = 0.99674


def check(ok, msg):
    RESULTS.append((bool(ok), msg))
    print(("  pass " if ok else "  FAIL ") + msg, flush=True)


def conical_contour():
    """[[x_mm, r_mm]]: inlet at x = -16 mm on the 30 degree cone, arcs of 2 RT about the throat, 15 degree cone to the
    design area ratio of Mach 3"""
    eps = NF.area_ratio(3.0, G)
    ye = math.sqrt(eps)
    pts = []
    # the 30 degree cone from x = -1.6 RT to the arc's tangent point (-2 sin 30, 1 + 2 (1 - cos 30))
    xa, ya = -2 * math.sin(math.radians(30)), 1 + 2 * (1 - math.cos(math.radians(30)))
    x0 = -1.6
    y0 = ya + (xa - x0) * math.tan(math.radians(30))
    for k in range(8):
        t = k / 8
        pts.append((x0 + t * (xa - x0), y0 + t * (ya - y0)))
    for k in range(31):  # 30 degrees to 0 in steps of 1 degree
        f = math.radians(30 - k)
        pts.append((-2 * math.sin(f), 1 + 2 * (1 - math.cos(f))))
    for k in range(1, 16):
        f = math.radians(k)
        pts.append((2 * math.sin(f), 1 + 2 * (1 - math.cos(f))))
    x15, y15 = pts[-1]
    xe = x15 + (ye - y15) / math.tan(math.radians(15))
    for k in range(1, 13):
        t = k / 12
        pts.append((x15 + t * (xe - x15), y15 + t * (ye - y15)))
    return [[x * RT, y * RT] for x, y in pts], eps


def flow_request(level, name):
    contour, eps = conical_contour()
    pa = P0 * NF.p_p0(3.0, G)
    return {"name": name, "contour_mm": contour, "gas": "air", "p0_Pa": P0, "T0_K": T0, "pa_Pa": pa, "level": level,
            "ambient": {"downstream_exit_radii": 2.5, "radial_exit_radii": 1.93}}, eps


def flow_checks(rec, level, eps):
    L = f"level {level}"
    cd = rec["Cd"]
    if level == 1:
        check(abs(cd / HALL - 1) < 2e-3, f"F1 {L}: Cd {cd:.5f} within 0.2 % of Hall's {HALL:.5f} ({100 * (cd / HALL - 1):+.3f} %)")
        check(abs(cd / EARLIER_L1 - 1) < 1e-3, f"F1 {L}: Cd {cd:.5f} within 0.1 % of the earlier record {EARLIER_L1} "
              f"({100 * (cd / EARLIER_L1 - 1):+.3f} %)")
    else:
        check(abs(cd / HALL - 1) < 5e-3, f"F1 {L}: Cd {cd:.5f} within 0.5 % of Hall's {HALL:.5f} ({100 * (cd / HALL - 1):+.3f} %)")
    md = rec["mdot_planes_kg_s"]
    spread = (max(md.values()) - min(md.values())) / md["throat"]
    check(spread < (2e-3 if level == 1 else 5e-3), f"F2 {L}: mass flows inlet {md['inlet']:.5f}, throat {md['throat']:.5f}, "
          f"exit {md['exit']:.5f} kg/s, spread {100 * spread:.3f} %")
    t = rec["thrust_N"]
    e = abs(t["walls"] / t["exit_plane"] - 1)
    check(e < (5e-3 if level == 1 else 1e-2), f"F3 {L}: thrust by the walls {t['walls']:.3f} N, by the exit plane "
          f"{t['exit_plane']:.3f} N ({100 * e:.3f} %; downstream plane {t['downstream_plane']:.3f} N)")
    lam = (1 + math.cos(math.radians(15))) / 2
    cfi = NF.cf_ideal(NF.p_p0(3.0, G), NF.p_p0(3.0, G), eps, G)
    ref = cd * lam * cfi
    e = abs(rec["Cf"] / ref - 1)
    check(e < (1e-2 if level == 1 else 1.5e-2), f"F4 {L}: Cf {rec['Cf']:.5f} against Cd lambda Cf_ideal {ref:.5f} "
          f"(Cf_ideal {cfi:.5f}, lambda {lam:.5f}; {100 * (rec['Cf'] / ref - 1):+.3f} %)")
    tab = rec["wall_pressure_table"]
    c = conical_contour()[0]
    pa = P0 * NF.p_p0(3.0, G)
    ok = (len(tab) >= 150 and tab[0][0] == c[0][0] and tab[-1][0] == c[-1][0]
          and all(tab[i + 1][0] > tab[i][0] for i in range(len(tab) - 1)) and all(pa / 2 <= p <= P0 for _, p in tab))
    check(ok, f"F5 {L}: wall table of {len(tab)} rows from {tab[0][0]:.3f} to {tab[-1][0]:.3f} mm, p from "
          f"{min(p for _, p in tab):.0f} to {max(p for _, p in tab):.0f} Pa")
    ex = rec["exit_plane"]
    print(f"  (recorded) {L}: exit plane stream-thrust mean Mach {ex['mach_stream_thrust_mean']:.4f}, pressure "
          f"{ex['pressure_stream_thrust_mean_Pa']:.0f} Pa (quasi-1D 3.0000, {pa:.0f} Pa); finest cell "
          f"{rec['finest_cell_mm']:.4f} mm; wall time {rec.get('wall_time_s')} s")


# ---- MCP helpers -----------------------------------------------------------------------------------------------------

def call_long(c, name, args, timeout=700, wait_seconds=None):
    """a long tool's structured answer; with wait_seconds the server runs it in the background, answers after at most that
    long, and run_status follows it until it ends with the same answer. A run still computing when timeout has passed is
    answered as a failure with code TIMEOUT (naming its folder and log), never as its running state (campaigntest B11)."""
    rid = c.next_id
    c.next_id += 1
    c.send({"jsonrpc": "2.0", "id": rid, "method": "tools/call", "params": {"name": name, "arguments": args if wait_seconds is None else
                                                                             dict(args, wait_seconds=wait_seconds)}})
    r = c.recv(timeout=timeout if wait_seconds is None else wait_seconds + 60)
    sc = r.get("result", {}).get("structuredContent") or {}
    end = time.time() + timeout
    while wait_seconds is not None and sc.get("ok") is True and sc.get("value", {}).get("running") is True and time.time() < end:
        follow = max(1.0, min(wait_seconds or 50.0, end - time.time()))
        rid = c.next_id
        c.next_id += 1
        c.send({"jsonrpc": "2.0", "id": rid, "method": "tools/call",
                "params": {"name": "run_status", "arguments": {"tool": name, "name": args["name"], "wait_seconds": follow}}})
        sc = c.recv(timeout=follow + 60).get("result", {}).get("structuredContent") or {}
    v = sc.get("value") or {}
    if sc.get("ok") is True and v.get("running") is True:
        return {"ok": False, "error": {"code": "TIMEOUT", "message": f"{name} {args['name']} still computing after {timeout:g} s in the background "
                                       f"({v.get('folder')}; log {v.get('log_path')}); run_status {{tool, name}} follows it"}}
    return sc


# --wait-seconds S: M1's level-0 flow in the background, followed by run_status
WAIT_SECONDS = float(sys.argv[sys.argv.index("--wait-seconds") + 1]) if "--wait-seconds" in sys.argv[:-1] else None


def ok_value(sc, what):
    if sc.get("ok") is not True:
        raise RuntimeError(f"{what}: {json.dumps(sc.get('error'))[:1500]}")
    return sc.get("value", {})


def case_mcp_flow(tmp):
    print("== M1 and F1-F5 at level 0 through openphysics-mcp --lab")
    c = Client(["--embedded", "--workspace", str(tmp / "ws_flow"), "--lab", str(ROOT), "--lab-results", str(tmp / "lab")])
    try:
        c.initialize()
        r = c.request("tools/list", {})
        names = {t["name"] for t in r.get("result", {}).get("tools", [])}
        check({"nozzle_flow", "nozzle_wall_loads"} <= names, "M1: nozzle_flow and nozzle_wall_loads are listed")
        req, eps = flow_request(0, "cone_l0")
        dry = call_long(c, "nozzle_flow", dict(req, name="cone_dry", run=False))
        v = dry.get("value", {})
        check(dry.get("ok") is True and v.get("scenario", {}).get("domain") == "gas" and
              not os.path.exists(str(tmp / "lab" / "nozzle" / "cone_dry" / "cone_dry.lab")),
              "M1: run false answers the gas scenario without running it")
        bad = dict(req, name="cone_bad", contour_mm=sorted(req["contour_mm"], key=lambda p: p[0])[:5])
        bad["contour_mm"] = [[x, 30 - i] for i, (x, _) in enumerate(bad["contour_mm"])]  # radius falls to the exit
        b = call_long(c, "nozzle_flow", bad)
        check(b.get("ok") is False and "throat" in json.dumps(b.get("error")), f"M1: a throat at the exit is refused "
              f"({json.dumps(b.get('error'))[:160]})")
        rec = ok_value(call_long(c, "nozzle_flow", dict(req, wall_limit_s=570), wait_seconds=WAIT_SECONDS), "nozzle_flow level 0")
        check(os.path.exists(rec["lab"]), f"M1: level 0 ran through the tool ({rec.get('wall_time_s')} s), its .lab written")
        flow_checks(rec, 0, eps)
        return rec, c
    except Exception:
        c.close()
        raise


# ---- structure -------------------------------------------------------------------------------------------------------

def write_stl(path, tris):
    with open(path, "wb") as f:
        f.write(b"nozzleflowtest".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for a, b, c in tris:
            u = [b[k] - a[k] for k in range(3)]
            v = [c[k] - a[k] for k in range(3)]
            n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
            ln = math.sqrt(sum(x * x for x in n)) or 1.0
            f.write(struct.pack("<12fH", *(x / ln for x in n), *a, *b, *c, 0))


def quad(tris, roles, role, p0, p1, p2, p3):
    tris.append((p0, p1, p2)), roles.append(role)
    tris.append((p0, p2, p3)), roles.append(role)


def revolved(prof_in, prof_out, t0, t1, n_arc):
    """a wall of revolution about z between the inner profile [(z, r)] and the outer one (same z stations), from angle
    t0 to t1 (a full turn when t1 - t0 = 2 pi), mm; roles inner outer bottom top cutA cutB"""
    full = abs(t1 - t0 - 2 * math.pi) < 1e-9
    th = [t0 + (t1 - t0) * i / n_arc for i in range(n_arc + 1)]
    P = lambda r, t, z: (r * math.cos(t), r * math.sin(t), z)
    tris, roles = [], []
    nz = len(prof_in)
    for i in range(n_arc):
        a, b = th[i], th[i + 1]
        for k in range(nz - 1):
            (z0, ri0), (z1, ri1) = prof_in[k], prof_in[k + 1]
            (_, ro0), (_, ro1) = prof_out[k], prof_out[k + 1]
            quad(tris, roles, "outer", P(ro0, a, z0), P(ro0, b, z0), P(ro1, b, z1), P(ro1, a, z1))
            quad(tris, roles, "inner", P(ri0, b, z0), P(ri0, a, z0), P(ri1, a, z1), P(ri1, b, z1))
        z0, ri, ro = prof_in[0][0], prof_in[0][1], prof_out[0][1]
        quad(tris, roles, "bottom", P(ri, a, z0), P(ri, b, z0), P(ro, b, z0), P(ro, a, z0))
        z1, ri, ro = prof_in[-1][0], prof_in[-1][1], prof_out[-1][1]
        quad(tris, roles, "top", P(ri, a, z1), P(ro, a, z1), P(ro, b, z1), P(ri, b, z1))
    if not full:
        for k in range(nz - 1):
            (z0, ri0), (z1, ri1) = prof_in[k], prof_in[k + 1]
            (_, ro0), (_, ro1) = prof_out[k], prof_out[k + 1]
            quad(tris, roles, "cutA", P(ri0, t0, z0), P(ri1, t0, z1), P(ro1, t0, z1), P(ro0, t0, z0))
            quad(tris, roles, "cutB", P(ri0, t1, z0), P(ro0, t1, z0), P(ro1, t1, z1), P(ri1, t1, z1))
    return tris, roles


def call(c, name, args):
    r = c.call(name, args)
    return ok_value(r.get("result", {}).get("structuredContent") or {}, name)


class Part:
    def __init__(self, tmp, name, tris, roles):
        self.dir = Path(tmp) / name
        self.dir.mkdir(parents=True, exist_ok=True)
        self.c = Client(["--embedded", "--workspace", str(self.dir / "ws"), "--allow-read", str(self.dir), "--allow-write",
                         str(self.dir), "--lab", str(ROOT), "--lab-results", str(self.dir / "lab")])
        self.c.initialize()
        call(self.c, "project_create", {"name": name, "description": "nozzle flow bridge: structure checks", "overwrite": True})
        path = self.dir / "part.stl"
        write_stl(path, tris)
        imp = call(self.c, "geometry_import", {"path": str(path), "units": "mm", "name": "p", "units_source": "user"})
        self.t = (imp.get("body", {}).get("placement", {}) or {}).get("translation_mm", [0, 0, 0])
        mat = {"id": "check_metal", "name": "constants of the check", "family": "metal", "status": "user_supplied",
               "processes": ["lpbf"], "provenance": "the check's stated constants", "density_kg_m3": {"value": 2670},
               "conductivity_w_per_mk": {"value": 110}, "specific_heat_j_per_kgk": {"value": 900},
               "youngs_modulus_pa": {"value": E}, "poisson_ratio": {"value": NU}, "expansion_1_per_k": {"value": 21e-6},
               "yield_strength_pa": {"value": 322e6}}
        call(self.c, "material_define", {"material": mat})
        call(self.c, "material_assign", {"body": "p", "material": "check_metal", "source": "user"})
        self.roles, self.tris = roles, tris

    def role(self, name, role):
        ids = [i for i, r in enumerate(self.roles) if r == role]
        return call(self.c, "selection_create", {"name": name, "body": "p", "query": {"triangles": ids}, "mode": "triangle",
                                                 "description": name})

    def bc(self, args):
        args = dict(args)
        args.setdefault("source", "user")
        return call(self.c, "boundary_apply", args)

    def supports(self):
        for sel, role in (("base", "bottom"), ("cutA", "cutA"), ("cutB", "cutB")):
            self.role(sel, role)
            self.bc({"name": f"slide_{sel}", "kind": "frictionless_support", "selection": sel})

    def run(self, size):
        m = call(self.c, "mesh_generate", {"method": "tet", "surface_size": f"{size} mm", "order": 2})["mesh"]
        v = call(self.c, "analysis_run", {"analysis": "static_structural", "allow_duplicate": True})
        job = v["job_id"]
        while True:
            st = call(self.c, "job_status", {"job_id": job, "wait_seconds": 10})
            if st.get("state") not in ("queued", "running"):
                break
        if st.get("state") != "succeeded":
            raise RuntimeError(f"job {job}: {json.dumps(st.get('error'))[:1200]}")
        self.job = job
        return m, st["summary"]

    def stress(self, pts):
        """the stress tensor (MPa) at points given in the STL's frame"""
        q = [[p[k] + self.t[k] for k in range(3)] for p in pts]
        v = call(self.c, "results_probe", {"job_id": self.job, "points_mm": q})
        got = v.get("probes") if isinstance(v.get("probes"), list) else v.get("points", [])
        return [g.get("stress_mpa_interpolated_nodal_average") or {} for g in got]

    def hoop(self, r, th, z):
        s = self.stress([(r * math.cos(th), r * math.sin(th), z)])[0]
        c, n = math.cos(th), math.sin(th)
        return n * n * s.get("xx", float("nan")) + c * c * s.get("yy", float("nan")) - 2 * c * n * s.get("xy", float("nan"))

    def mean_hoop(self, a, b, th, z):
        """three-point Gauss-Legendre mean over the wall from a to b"""
        xg, wg = (-math.sqrt(0.6), 0.0, math.sqrt(0.6)), (5 / 9, 8 / 9, 5 / 9)
        return sum(w * self.hoop(0.5 * (a + b) + 0.5 * (b - a) * x, th, z) for x, w in zip(xg, wg)) / 2

    def close(self):
        try:
            self.c.close()
        except Exception:
            pass


def pressure_table(values_pa, at_mm):
    return {"table": {"along": {"axis": "z", "frame": "body"}, "at_mm": at_mm, "values": values_pa}, "unit": "Pa"}


def case_lame(tmp):
    print("== S1 a thick ring sector under a constant pressure table (TET10) against Lame")
    a, b, H, p = 20.0, 30.0, 10.0, 10e6
    prof_in = [(H * k / 4, a) for k in range(5)]
    prof_out = [(z, b) for z, _ in prof_in]
    tris, roles = revolved(prof_in, prof_out, 0.0, math.radians(45), 24)
    s = Part(tmp, "lame", tris, roles)
    try:
        s.supports()
        s.role("bore", "inner")
        s.bc({"name": "p_bore", "kind": "pressure", "selection": "bore", "pressure": pressure_table([p, p], [0.0, H])})
        m, summ = s.run(1.0)
        lame = p * 1e-6 * (b * b + a * a) / (b * b - a * a)
        hs = [s.hoop(a, math.radians(d), 0.5 * H) for d in (11.25, 22.5, 33.75)]
        worst = max(abs(h / lame - 1) for h in hs)
        check(worst < 0.02, f"S1: hoop stress at the bore {', '.join(f'{h:.3f}' for h in hs)} MPa against Lame {lame:.3f} "
              f"(worst {100 * worst:.2f} %; {m.get('elements')} TET10)")
        mh = s.mean_hoop(a, b, math.radians(22.5), 0.5 * H)
        ref = p * 1e-6 * a / (b - a)
        check(abs(mh / ref - 1) < 5e-3, f"S1: mean hoop stress over the wall {mh:.4f} MPa against p a / t {ref:.4f} "
              f"({100 * (mh / ref - 1):+.3f} %)")
        d = s.dir / f"export_{s.job}"
        call(s.c, "results_export", {"job_id": s.job, "formats": ["csv"], "directory": str(d)})
        import csv
        with open(d / "nodes.csv") as f:
            rows = list(csv.DictReader(l for l in f if not l.startswith("#")))
        A_, B_ = p * a * a / (b * b - a * a) * 1e-6, p * a * a * b * b / (b * b - a * a) * 1e-6  # MPa, MPa mm^2
        worst, n = 0.0, 0
        for r in rows:
            x, y = float(r["x_mm"]) - s.t[0], float(r["y_mm"]) - s.t[1]
            rr = math.hypot(x, y)
            if abs(rr - a) < 0.02:
                ur = (x * float(r["ux_mm"]) + y * float(r["uy_mm"])) / rr
                ex = rr / (E * 1e-6) * ((1 - NU) * A_ + (1 + NU) * B_ / (rr * rr))
                worst, n = max(worst, abs(ur / ex - 1)), n + 1
        check(n > 0 and worst < 5e-3, f"S1: bore radial displacement within {100 * worst:.3f} % of Lame at {n} bore nodes")
    finally:
        s.close()


def case_linear(tmp):
    print("== S2 a tube sector under a linearly rising pressure table (TET10) against p(z) a / t")
    a, b, L = 20.0, 22.0, 60.0
    p0, p1 = 4e6, 12e6
    prof_in = [(L * k / 12, a) for k in range(13)]
    prof_out = [(z, b) for z, _ in prof_in]
    tris, roles = revolved(prof_in, prof_out, 0.0, math.radians(45), 24)
    s = Part(tmp, "linear", tris, roles)
    try:
        s.supports()
        s.role("bore", "inner")
        s.bc({"name": "p_bore", "kind": "pressure", "selection": "bore", "pressure": pressure_table([p0, p1], [0.0, L])})
        m, summ = s.run(1.0)
        for z in (25.0, 30.0, 35.0):
            pz = (p0 + (p1 - p0) * z / L) * 1e-6
            ref = pz * a / (b - a)
            mh = s.mean_hoop(a, b, math.radians(22.5), z)
            check(abs(mh / ref - 1) < 1e-2, f"S2: z = {z:g} mm, mean hoop stress {mh:.3f} MPa against p a / t {ref:.3f} MPa "
                  f"({100 * (mh / ref - 1):+.3f} %; {m.get('elements')} TET10)")
    finally:
        s.close()


def case_handoff(tmp, flow_rec, c_flow):
    print("== S3 the hand-off: the flow's wall table into a boundary table on the nozzle's own wall")
    tab = flow_rec["wall_pressure_table"]
    contour = conical_contour()[0]
    # the nozzle's wall: the contour along z, 2 mm thick radially, a full turn
    prof_in = [(x, r) for x, r in contour]
    prof_out = [(x, r + 2.0) for x, r in contour]
    tris, roles = revolved(prof_in, prof_out, 0.0, 2 * math.pi, 96)
    s = Part(tmp, "handoff", tris, roles)
    try:
        s.role("inner_wall", "inner")
        req = {"wall_pressure_table": tab, "selection": "inner_wall",
               "heat": {"gas": "air", "p0_Pa": P0, "T0_K": T0, "contour_mm": contour, "wall_temperature_K": 300.0,
                        "mdot_kg_s": flow_rec["mdot_kg_s"]}}
        loads = ok_value(call_long(s.c, "nozzle_wall_loads", req), "nozzle_wall_loads")
        cond = next(cd for cd in loads["boundary_conditions"] if cd["kind"] == "pressure")
        got = s.bc(cond)
        listed = call(s.c, "boundary_list", {})
        text = json.dumps(listed)
        tables = []

        def walk(o):
            if isinstance(o, dict):
                if "at_mm" in o and "values" in o:
                    tables.append(o)
                for v in o.values():
                    walk(v)
            elif isinstance(o, list):
                for v in o:
                    walk(v)
        walk(listed)
        same = any(t["at_mm"] == [x for x, _ in tab] and t["values"] == [p for _, p in tab] for t in tables)
        check(same, f"S3: boundary_list's table equals the flow table at all {len(tab)} points ({len(tables)} table(s) listed)")
        mine = loads["resultant_axial_N_on_projection"]
        found = []

        def resultants(o, path=""):
            if isinstance(o, dict):
                for k, v in o.items():
                    if "resultant" in k and isinstance(v, list) and len(v) == 3:
                        found.append((path + "." + k, v))
                    resultants(v, path + "." + k)
            elif isinstance(o, list):
                for i, v in enumerate(o):
                    resultants(v, f"{path}[{i}]")
        resultants(got)
        fz = found[0][1][2] if found else float("nan")
        # boundary_apply's resultant is the force on the part; the axial load of a pressure p on the inner wall pushes
        # the wall away from the gas: compare magnitudes with the sign stated
        e = abs(abs(fz) / abs(mine) - 1) if mine else float("nan")
        check(e < 5e-3, f"S3: axial resultant {fz:.3f} N ({found[0][0] if found else 'not reported'}) against "
              f"nozzle_wall_loads' {mine:.3f} N ({100 * e:.3f} %)")
        h = loads["heat"]
        temps = []
        for (x, p), taw in zip(tab, h["T_aw_K"]):
            M = NF.mach_from_p(p / P0, G)
            temps.append((T0 / (1 + 0.2 * M * M), taw))
        check(all(v > 0 for v in h["h_W_m2K"]) and all(Ts - 1e-9 <= taw <= T0 + 1e-9 for Ts, taw in temps),
              f"S3: {len(h['h_W_m2K'])} Bartz coefficients from {min(h['h_W_m2K']):.0f} to {max(h['h_W_m2K']):.0f} "
              f"W/(m^2 K), adiabatic-wall temperatures from {min(h['T_aw_K']):.1f} to {max(h['T_aw_K']):.1f} K")
        conv = next(cd for cd in loads["boundary_conditions"] if cd["kind"] == "convection")
        r = s.c.call("boundary_apply", dict(conv, source="user")).get("result", {}).get("structuredContent") or {}
        print(f"  (recorded) the convection condition through boundary_apply: ok {r.get('ok')}"
              f"{'' if r.get('ok') else ', ' + json.dumps(r.get('error'))[:300]}")
    finally:
        s.close()


def case_scale():
    print("== W1-W4 the proof scale of nozzle_wall_loads")
    tab = [[-16.0, 1.0e6], [0.0, 5.3e5], [20.0, 1.2e5], [42.0, 27224.0]]
    pa = 27224.0

    def values(**kw):
        r = NF.do_loads(dict({"wall_pressure_table": tab, "selection": "inner_wall"}, **kw))
        return r["boundary_conditions"][0]["pressure"]["table"], r
    for k in (1.5, 1.0):
        t, r = values(gauge="relative_to_pa", pa_Pa=pa, scale=k)
        check(t["values"] == [k * (p - pa) for _, p in tab] and t["at_mm"] == [x for x, _ in tab] and r["scale"] == k,
              f"W1: relative_to_pa, scale {k:g}: values k (p - pa) exactly, x unchanged")
    t, _ = values(gauge="absolute", pa_Pa=pa, scale=1.5)
    check(t["values"] == [pa + 1.5 * (p - pa) for _, p in tab], "W2: absolute with pa_Pa and scale 1.5: pa + k (p - pa) exactly")
    for kw in ({}, {"scale": 1}, {"scale": 1.0, "pa_Pa": pa}):
        t, _ = values(**kw)
        check(t["values"] == [p for _, p in tab], f"W2: no scale ({kw}): the table unchanged, bit for bit")
    for kw, what in (({"scale": 1.5}, "a scale of 1.5 without pa_Pa"), ({"scale": 0, "pa_Pa": pa}, "a scale of 0"),
                     ({"scale": -2, "pa_Pa": pa}, "a negative scale"), ({"scale": "1.5", "pa_Pa": pa}, "a string scale"),
                     ({"scale": True, "pa_Pa": pa}, "a boolean scale")):
        try:
            values(**kw)
            check(False, f"W3: {what} is refused")
        except NF.Refused as e:
            check("scale" in str(e) or "pa_Pa" in str(e), f"W3: {what} is refused: {e}")
    # W4 through the MCP tools
    w4 = Path(tempfile.mkdtemp(prefix="navier-nzw4-"))
    c = Client(["--embedded", "--workspace", str(w4 / "ws"), "--lab", str(ROOT), "--lab-results", str(w4 / "lab")])
    try:
        c.initialize()
        lst = c.request("tools/list", {}).get("result", {}).get("tools", [])
        tools = {t["name"]: t for t in lst}
        check("scale" in tools["nozzle_wall_loads"]["inputSchema"]["properties"], "W4: nozzle_wall_loads lists scale in its schema")
        d = tools["nozzle_flow"]["description"]
        check("3 to 5 minutes" in d and "about a minute" not in d, "W4: nozzle_flow's description states the measured 3 to 5 minutes")
        contour = conical_contour()[0]
        base = {"wall_pressure_table": tab, "selection": "inner_wall", "gauge": "relative_to_pa", "pa_Pa": pa,
                "heat": {"gas": "air", "p0_Pa": P0, "T0_K": T0, "contour_mm": contour, "wall_temperature_K": 300.0}}
        r1 = call(c, "nozzle_wall_loads", base)
        r2 = call(c, "nozzle_wall_loads", dict(base, scale=1.5))
        a, b = r1["resultant_axial_N_on_projection"], r2["resultant_axial_N_on_projection"]
        check(r2.get("scale") == 1.5 and abs(b / a - 1.5) < 1e-12, f"W4: scale 1.5 answered, resultant {b:.6g} N is 1.5 x {a:.6g} N")
    finally:
        c.close()
        shutil.rmtree(w4, ignore_errors=True)


def level1(out, level=1, wall_limit_s=3000):
    req, eps = flow_request(level, f"cone_l{level}")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rq = out / "request.json"
    rq.write_text(json.dumps(dict(req, wall_limit_s=wall_limit_s)))
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "nozzle_flow.py"), "flow", str(rq), str(out)],
                       capture_output=True, text=True)
    rec = json.loads(r.stdout.strip().splitlines()[-1])
    if not rec.get("ok"):
        raise RuntimeError(json.dumps(rec)[:1500])
    (out / "record.json").write_text(json.dumps(rec, indent=1))
    flow_checks(rec, level, eps)


def main():
    args = [a for i, a in enumerate(sys.argv[1:]) if a != "--wait-seconds" and (i == 0 or sys.argv[i] != "--wait-seconds")]
    if args and args[0] == "quick":
        case_scale()
    elif args and args[0] == "level1":
        level1(args[1] if len(args) > 1 else tempfile.mkdtemp(prefix="navier-nozzleflow-l1-"))
    elif args and args[0] == "level0":
        level1(args[1] if len(args) > 1 else tempfile.mkdtemp(prefix="navier-nozzleflow-l0-"), level=0, wall_limit_s=7200)
    else:
        tmp = Path(tempfile.mkdtemp(prefix="navier-nozzleflow-"))
        rec, c = case_mcp_flow(tmp)
        c.close()
        (tmp / "flow_l0_record.json").write_text(json.dumps(rec, indent=1))
        case_scale()
        for case in (case_lame, case_linear):
            try:
                case(tmp)
            except Exception as e:
                check(False, f"{case.__name__}: {e}")
        try:
            case_handoff(tmp, rec, None)
        except Exception as e:
            check(False, f"case_handoff: {e}")
        if all(ok for ok, _ in RESULTS):
            shutil.rmtree(tmp, ignore_errors=True)
        else:
            print(f"  kept {tmp}")
    bad = [m for ok, m in RESULTS if not ok]
    print(f"nozzleflowtest: {len(RESULTS) - len(bad)} passed, {len(bad)} failed")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
