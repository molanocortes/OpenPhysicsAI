#!/usr/bin/env python3
"""nozzle_flow.py - from a nozzle's contour to its thrust numbers, and from the flow to the wall loads of its structure.

Two steps an agent (or the MCP tools nozzle_flow and nozzle_wall_loads of openphysics-mcp) takes between the exact CAD
part of a nozzle and its structural analysis. Documentation and verification: docs/lab/nozzle-flow.md.

  flow REQUEST.json OUTDIR      writes OUTDIR/scenario.json, an axisymmetric scenario of the lab's gas solver
                                (src/lab/gas: Euler, block AMR, cut cells) with a reservoir side at the contour's first
                                point, a room at rest round the jet, measurement planes and wall probes; with "run" true
                                (the default) runs it with build/labrun and prints the record (last line, JSON): mass
                                flow, Cd, thrust by the walls and by the exit plane, Cf, the exit plane's mean Mach number
                                and pressure, the .lab path and the wall pressure table [[x_mm, p_Pa]] along the inner wall
  loads REQUEST.json OUTDIR     turns a wall pressure table (and for heat, the flow's gas and total state) into
                                boundary conditions analysis_run takes: a pressure table on the inner wall's selection,
                                and a convection coefficient (Bartz, 1957) and adiabatic-wall temperature table

REQUEST of flow (units in every key):
  contour_mm      [[axial, radius], ...] of the inner wall, axial strictly increasing, radius above 0, the first point
                  the inlet (where the reservoir's gas enters), the last the exit; the form cad_part's
                  revolve_profile_shell takes, so the same list makes the part and its flow
  gas             "air" or "nitrogen" (calorically perfect, gamma 1.4; transport in GASES below, with sources)
  p0_Pa, T0_K     the reservoir's total pressure and temperature; pa_Pa the room's pressure
  Ta_K            the room's temperature (optional; the reservoir's T0 when not given, stated in the record)
  level           0 (fast, 24 cells per throat radius) or 1 (48 at the walls and the jet's gradients)
  cells_per_throat_radius   at level 0 (optional, default 24)
  ambient         {"downstream_exit_radii": 4, "radial_exit_radii": 3}: the room's box past the exit and round the axis
  lip_mm          thickness of the exit's lip face (optional; default 0.3 throat radii, at least 3 finest cells)
  end_time_s, average_from_s   optional; by default 2.6 and 1.6 times the box's length over the reservoir's sound speed
  wall_points     probes along the inner wall (default 200)
  hlle_switch     optional, "jumps" (the solver's default) or "compressions" (src/lab/gas/README.md)
  name            the run's name (lowercase, digits, _ and -); run false writes the scenario only (for lab_run)

The record's thrusts are the full revolution's, in N, positive against the exhaust; Cd is the throat plane's mass flow
over the isentropic choked one at the contour's smallest radius; Cf is the thrust by the walls over p0 At; the exit
plane's mean Mach number and static pressure are its stream-thrust average (the uniform stream with the plane's mass
flow, axial momentum flux and total enthalpy; Heiser and Pratt, Hypersonic Airbreathing Propulsion, AIAA 1994,
section 4.3), not an area average.

REQUEST of loads:
  wall_pressure_table   [[x_mm, p_Pa], ...] (nozzle_flow's record, or any table along the axis)
  selection             the inner wall's selection in the analysis project (for a cad_part revolve_profile_shell part
                        imported with its tag sidecar: a selection by {"tag": "inner_wall"})
  along                 how the table's x maps onto the part (default {"axis": "z", "frame": "body"}: the CAD part's
                        own axis, axial 0 at its axis_point_mm, as revolve_profile_shell builds it)
  gauge                 "absolute" (default: the table's pressure) or "relative_to_pa" (p minus pa_Pa, when the
                        outside of the part sits in the room at pa)
  scale                 optional factor k above 0 (default 1), e.g. the proof factor: the load is applied to the pressure
                        relative to the room, so the table's values become pa_Pa + k (p - pa_Pa) (gauge relative_to_pa:
                        k (p - pa_Pa)). pa_Pa is required when k is not 1. The heat model keeps the unscaled flow.
  heat                  optional {gas, p0_Pa, T0_K, contour_mm, wall_temperature_K, mdot_kg_s (optional, the measured
                        mass flow for c*), throat_curvature_radius_mm (optional)}: the convection on the inner wall,
                        Bartz's coefficient and the adiabatic-wall temperature T + Pr^(1/3) (T0 - T), the local Mach
                        number from the wall pressure by the isentrope (the same rule as src/lab/propulsion/regen.c)
"""
import json
import math
import os
import re
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Calorically perfect gases. R from the molar mass (CODATA 2018 R = 8.314462618 J/(mol K)); viscosity by Sutherland's
# law with White's constants (F. M. White, Viscous Fluid Flow, 3rd ed., 2006, Table 1-2: mu_ref at T_ref, S); Prandtl
# number at 300 K (Incropera, DeWitt, Bergman and Lavine, Fundamentals of Heat and Mass Transfer, 6th ed., Table A.4),
# held constant (it moves by under 2 % between 250 and 400 K in the same table).
GASES = {
    "air": {"R": 287.05, "gamma": 1.4, "mu_ref": 1.716e-5, "T_ref": 273.0, "S": 111.0, "Pr": 0.707},
    "nitrogen": {"R": 8.314462618 / 0.0280134, "gamma": 1.4, "mu_ref": 1.663e-5, "T_ref": 273.0, "S": 107.0, "Pr": 0.716},
}


class Refused(Exception):
    pass


# ---- one-dimensional gas dynamics ----------------------------------------------------------------------------------

def area_ratio(M, g):
    return (2 / (g + 1) * (1 + 0.5 * (g - 1) * M * M)) ** (0.5 * (g + 1) / (g - 1)) / M


def p_p0(M, g):
    return (1 + 0.5 * (g - 1) * M * M) ** (-g / (g - 1))


def mach_from_area(eps, supersonic, g):
    if eps <= 1.0:
        return 1.0
    lo, hi = (1.0, 50.0) if supersonic else (1e-9, 1.0)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if (area_ratio(mid, g) - eps > 0) == supersonic:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def mach_from_p(p_over_p0, g):
    """the isentrope's Mach number at a static over total pressure (0 at or above the total)"""
    if p_over_p0 >= 1.0:
        return 0.0
    return math.sqrt(max(0.0, 2 / (g - 1) * (p_over_p0 ** (-(g - 1) / g) - 1)))


def mdot_ideal(At, p0, T0, R, g):
    return At * p0 * math.sqrt(g / (R * T0)) * (2 / (g + 1)) ** ((g + 1) / (2 * (g - 1)))


def cf_ideal(pe_p0, pa_p0, eps, g):
    """the quasi-one-dimensional thrust coefficient of a nozzle of area ratio eps with exit pressure pe"""
    a = 2 * g * g / (g - 1) * (2 / (g + 1)) ** ((g + 1) / (g - 1))
    return math.sqrt(a * (1 - pe_p0 ** ((g - 1) / g))) + (pe_p0 - pa_p0) * eps


def hall_cd(Rc, g):
    """discharge coefficient of an axisymmetric throat whose wall radius of curvature is Rc throat radii: Hall's
    transonic expansion (I. M. Hall, Q. J. Mech. Appl. Math. 15, 1962, 487-508) in the form of Kliegel and Levine
    (AIAA J. 7, 1969, 1375-1378), the series in 1 / (Rc + 1)"""
    r1 = Rc + 1.0
    return 1 - (g + 1) / r1 ** 2 * (1 / 96 - (8 * g - 27) / (2304 * r1) + (754 * g * g - 757 * g + 3633) / (276480 * r1 ** 2))


def stream_thrust_state(mdot, F, A, T0, R, g):
    """the uniform stream through area A with mass flow mdot, axial momentum flux F = integral (rho u^2 + p) dA and total
    temperature T0: (Mach, static pressure). Of the two roots, the supersonic one when it exists with M > 1."""
    cp = g * R / (g - 1)
    a, b, c = 0.5 - cp / R, cp * F / (mdot * R), -cp * T0
    disc = b * b - 4 * a * c
    if disc < 0 or mdot <= 0:
        return None, None
    roots = sorted(r for r in ((-b + math.sqrt(disc)) / (2 * a), (-b - math.sqrt(disc)) / (2 * a)) if r > 0)
    if not roots:
        return None, None
    u = roots[-1]
    T = T0 - u * u / (2 * cp)
    if T <= 0:
        return None, None
    p = (F - mdot * u) / A
    return u / math.sqrt(g * R * T), p


# ---- the request -----------------------------------------------------------------------------------------------------

def num(req, key, lo=None, required=True, default=None):
    v = req.get(key, default)
    if v is None:
        if required:
            raise Refused(f"{key} is required")
        return None
    if not isinstance(v, (int, float)) or isinstance(v, bool) or not math.isfinite(v):
        raise Refused(f"{key} must be a number")
    if lo is not None and not v > lo:
        raise Refused(f"{key} must be above {lo}")
    return float(v)


def contour_of(req, key="contour_mm"):
    c = req.get(key)
    if not isinstance(c, list) or len(c) < 3:
        raise Refused(f"{key}: [[axial, radius], ...] with at least three points, mm")
    out = []
    for i, p in enumerate(c):
        if not (isinstance(p, list) and len(p) == 2 and all(isinstance(v, (int, float)) and math.isfinite(v) for v in p)):
            raise Refused(f"{key}[{i}] is not [axial, radius]")
        if p[1] <= 0:
            raise Refused(f"{key}[{i}]: the radius must be above 0")
        if out and p[0] <= out[-1][0]:
            raise Refused(f"{key}[{i}]: axial must increase strictly")
        out.append((float(p[0]), float(p[1])))
    return out


def gas_of(req):
    g = req.get("gas")
    if g not in GASES:
        raise Refused(f"gas: one of {sorted(GASES)} (not guessed)")
    return g, GASES[g]


def throat_of(contour):
    k = min(range(len(contour)), key=lambda i: contour[i][1])
    return k, contour[k][0], contour[k][1]


def interp(xs, ys, x):
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xs[mid] <= x:
            lo = mid
        else:
            hi = mid
    t = (x - xs[lo]) / (xs[hi] - xs[lo])
    return ys[lo] + t * (ys[hi] - ys[lo])


def throat_curvature(contour, k):
    """the wall's radius of curvature at the throat point, mm: the circle through the throat point and its two
    neighbours (None at an end of the contour or where the three are in line)"""
    if k == 0 or k == len(contour) - 1:
        return None
    (x1, y1), (x2, y2), (x3, y3) = contour[k - 1], contour[k], contour[k + 1]
    d = 2 * (x1 * (y2 - y3) + x2 * (y3 - y1) + x3 * (y1 - y2))
    if abs(d) < 1e-15:
        return None
    ux = ((x1 * x1 + y1 * y1) * (y2 - y3) + (x2 * x2 + y2 * y2) * (y3 - y1) + (x3 * x3 + y3 * y3) * (y1 - y2)) / d
    uy = ((x1 * x1 + y1 * y1) * (x3 - x2) + (x2 * x2 + y2 * y2) * (x1 - x3) + (x3 * x3 + y3 * y3) * (x2 - x1)) / d
    return math.hypot(x2 - ux, y2 - uy)


# ---- the flow scenario -----------------------------------------------------------------------------------------------

def flow_scenario(req):
    contour = contour_of(req)
    gname, G = gas_of(req)
    g, R = G["gamma"], G["R"]
    p0, T0, pa = num(req, "p0_Pa", 0), num(req, "T0_K", 0), num(req, "pa_Pa", 0)
    if not pa < p0:
        raise Refused("pa_Pa must be below p0_Pa")
    Ta = num(req, "Ta_K", 0, required=False)
    notes = []
    if Ta is None:
        Ta = T0
        notes.append(f"the room's temperature Ta_K was not given: taken as the reservoir's T0 ({T0:g} K)")
    level = req.get("level", 0)
    if level not in (0, 1):
        raise Refused("level: 0 or 1")
    cpr = num(req, "cells_per_throat_radius", 4, required=False, default=24.0)
    amb = req.get("ambient") or {}
    if not isinstance(amb, dict):
        raise Refused("ambient: {downstream_exit_radii, radial_exit_radii}")
    down = num(amb, "downstream_exit_radii", 0.5, required=False, default=4.0)
    rad = num(amb, "radial_exit_radii", 1.2, required=False, default=3.0)
    wall_points = int(num(req, "wall_points", 9, required=False, default=200.0))

    kt, xt, rt = throat_of(contour)
    if kt == 0 or kt == len(contour) - 1:
        raise Refused("contour_mm: its smallest radius (the throat) must lie between the inlet and the exit")
    x_in, r_in = contour[0]
    x_e, r_e = contour[-1]
    mm = 1e-3
    dx0 = rt / cpr  # mm, the root cells
    dxf = dx0 / (1 << level)
    lip = num(req, "lip_mm", 0, required=False)
    if lip is None:
        lip = max(0.3 * rt, 3 * dxf)
    r_max = max(r for _, r in contour)
    r_liptop = max(r_e, r_max) + lip
    delta = 2 * dx0
    x1 = x_e + down * r_e
    ytop = max(rad * r_e, r_liptop + 16 * dx0)
    blk = 16 * dx0  # GAS_NB = 16 cells per block side
    nbx, nby = math.ceil((x1 - x_in) / blk), math.ceil(ytop / blk)
    length = nbx * blk
    ytop = nby * blk

    # the solid, counter-clockwise: along the inner wall from the inlet (extended upstream out of the box), up the
    # lip face at the exit, back along a cylinder at the lip's top to a plate square to the axis near the inlet, and up
    # that plate beyond the box's top, which closes the reservoir side above the inlet. The room is the gas round the
    # cylinder and past the exit. (A straight line from the lip to the box's top-left corner met the room's side at a
    # shallow angle, and the cut cells there made the ambient side unstable: tried 2026-10-29 at 12 cells per throat
    # radius, density at its floor within 3e-5 s, while the same with that side an outflow ran.)
    w = min(4 * dx0, 0.25 * (x_e - x_in))
    poly = [(x_in - delta, r_in)] + contour + [(x_e, r_liptop), (x_in + w, r_liptop), (x_in + w, ytop + delta),
                                               (x_in - delta, ytop + delta)]
    # the probes run evenly along the whole outline: enough of them for wall_points on the inner wall
    seg = [math.dist(poly[i], poly[(i + 1) % len(poly)]) for i in range(len(poly))]
    s_in0 = seg[0]
    s_in1 = s_in0 + sum(seg[1:len(contour)])
    per = sum(seg)
    nprobe = min(4000, max(16, math.ceil(wall_points * per / (s_in1 - s_in0))))

    # quasi-one-dimensional start inside the nozzle (at most 256 points)
    step = max(1, math.ceil(len(contour) / 250))
    sub = contour[::step]
    if sub[-1] != contour[-1]:
        sub.append(contour[-1])
    if all(p != contour[kt] for p in sub):
        sub = sorted(sub + [contour[kt]])
    prof_x, prof_y, prof_m = [], [], []
    for x, r in sub:
        prof_x.append(x * mm), prof_y.append(r * mm + 1e-6)
        prof_m.append(mach_from_area((r / rt) ** 2, x > xt, g))

    a0 = math.sqrt(g * R * T0)
    Lm = (x1 - x_in) * mm
    end = num(req, "end_time_s", 0, required=False, default=2.6 * Lm / a0)
    avg = num(req, "average_from_s", 0, required=False, default=1.6 * Lm / a0)
    if not avg < end:
        raise Refused("average_from_s must be below end_time_s")
    rho_a = pa / (R * Ta)
    x_down = x_e + min(2.0 * r_e, 0.5 * down * r_e)
    run = {"end_time_s": end, "frames": 16, "fields": "rho,p,mach,solid", "cfl": 0.4}
    if req.get("hlle_switch") is not None:
        if req["hlle_switch"] not in ("jumps", "compressions"):
            raise Refused("hlle_switch: jumps or compressions")
        run["hlle_switch"] = req["hlle_switch"]
    scen = {
        "domain": "gas",
        "title": f"nozzle flow: {gname}, p0 {p0:g} Pa, T0 {T0:g} K into {pa:g} Pa, level {level}",
        "provenance": {"shape": f"the inner wall of a given contour of {len(contour)} points (tools/nozzle_flow.py), "
                                f"throat radius {rt:g} mm at {xt:g} mm, exit radius {r_e:g} mm",
                       "made_by": "tools/nozzle_flow.py (docs/lab/nozzle-flow.md)"},
        "geometry": "axisymmetric",
        "gas_constant_j_kgk": R,
        "grid": {"x0_m": x_in * mm, "y0_m": 0.0, "length_m": length * mm, "root_blocks": [nbx, nby], "max_level": level},
        "boundaries": {"x_low": "reservoir", "x_high": "ambient", "y_low": "axis", "y_high": "ambient"},
        "reservoir": {"pressure_pa": p0, "temperature_k": T0, "gamma": g},
        "ambient": {"pressure_pa": pa, "temperature_k": Ta, "gamma": g},
        "initial": {"density_kg_m3": rho_a, "velocity_m_s": [0, 0], "pressure_pa": pa, "gamma": g},
        "initial_profile": {"x_m": prof_x, "y_max_m": prof_y, "mach": prof_m},
        "bodies": [{"polygon_m": [[x * mm, y * mm] for x, y in poly]}],
        "measure": {"ambient_pressure_pa": pa,
                    "planes_x_m": [xt * mm, x_e * mm, x_down * mm],
                    "planes_y_max_m": [(rt + 0.5 * lip) * mm, r_e * mm, 0.0],
                    "thrust_box_m": [(x_in - 2 * delta) * mm, 0.0, x_e * mm, (r_max + 0.5 * lip) * mm],
                    "average_from_s": avg,
                    "wall_probes": [{"body": 0, "points": nprobe}]},
        "run": run,
    }
    At = math.pi * (rt * mm) ** 2
    meta = {"gas": gname, "gamma": g, "R": R, "p0": p0, "T0": T0, "pa": pa, "Ta": Ta, "level": level,
            "contour": contour, "x_throat_mm": xt, "r_throat_mm": rt, "x_exit_mm": x_e, "r_exit_mm": r_e,
            "At_m2": At, "Ae_m2": math.pi * (r_e * mm) ** 2, "poly_mm": poly, "s_inner_mm": [s_in0, s_in1],
            "finest_cell_mm": dxf, "lip_mm": lip, "x_down_mm": x_down, "notes": notes,
            "throat_curvature_mm": throat_curvature(contour, kt)}
    return scen, meta


def point_at(poly, s):
    """the point at arc length s along the closed outline poly (mm)"""
    acc = 0.0
    for i in range(len(poly)):
        a, b = poly[i], poly[(i + 1) % len(poly)]
        L = math.dist(a, b)
        if acc + L >= s and L > 0:
            t = (s - acc) / L
            return a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])
        acc += L
    return poly[0]


def wall_table(meta, probes):
    """[[x_mm, p_Pa]] along the inner wall from the probes on body 0 (each at its own arc length; the wall point, not
    the probe's offset point, gives x), with the contour's two ends held at the nearest probe's pressure so that the
    table covers the whole inner wall (boundary tables are never extrapolated); also the held ends, for the record"""
    s0, s1 = meta["s_inner_mm"]
    rows = []
    for s, p in zip(probes["s_m"], probes["p_pa"]):
        s *= 1e3
        if p is None or not (s0 < s < s1):
            continue
        x, _ = point_at(meta["poly_mm"], s)
        if rows and x <= rows[-1][0]:
            continue
        rows.append([x, p])
    if len(rows) < 2:
        raise Refused("the run gave fewer than two wall pressures on the inner wall")
    xi, xe = meta["contour"][0][0], meta["contour"][-1][0]
    held = []
    if rows[0][0] > xi:
        held.append([xi, rows[0][0]])
        rows.insert(0, [xi, rows[0][1]])
    if rows[-1][0] < xe:
        held.append([rows[-1][0], xe])
        rows.append([xe, rows[-1][1]])
    return rows, held


def flow_record(meta, m, lab_path):
    g, R, p0, T0, pa = meta["gamma"], meta["R"], meta["p0"], meta["T0"], meta["pa"]
    planes = m["planes"]
    md0 = mdot_ideal(meta["At_m2"], p0, T0, R, g)
    mdot_in, mdot_t, mdot_e = (planes[k]["mass_flow_kg_s"] for k in range(3))
    tw = m["thrust_wall_n"]
    tp = m["thrust_planes_n"]  # the scenario's planes: throat, exit, downstream
    t_exit, t_down = tp[1], tp[2]
    Ae = meta["Ae_m2"]
    Me, pe = stream_thrust_state(mdot_e, t_exit + pa * Ae, Ae, T0, R, g)
    eps = Ae / meta["At_m2"]
    probes = next((p for p in m.get("probes", []) if p.get("body") == 0), None)
    if probes is None:
        raise Refused("the run wrote no wall probes")
    table, held = wall_table(meta, probes)
    rec = {
        "ok": True,
        "gas": meta["gas"], "p0_Pa": p0, "T0_K": T0, "pa_Pa": pa, "Ta_K": meta["Ta"], "level": meta["level"],
        "throat": {"x_mm": meta["x_throat_mm"], "radius_mm": meta["r_throat_mm"], "area_m2": meta["At_m2"],
                   "wall_curvature_radius_mm": meta["throat_curvature_mm"]},
        "exit": {"x_mm": meta["x_exit_mm"], "radius_mm": meta["r_exit_mm"], "area_ratio": eps},
        "mdot_kg_s": mdot_t,
        "mdot_planes_kg_s": {"inlet": mdot_in, "throat": mdot_t, "exit": mdot_e},
        "mdot_ideal_kg_s": md0,
        "Cd": mdot_t / md0,
        "thrust_N": {"walls": tw, "exit_plane": t_exit, "downstream_plane": t_down,
                     "walls_vs_exit_plane": tw / t_exit - 1 if t_exit else None},
        "Cf": tw / (p0 * meta["At_m2"]),
        "Cf_exit_plane": t_exit / (p0 * meta["At_m2"]),
        "exit_plane": {"mach_stream_thrust_mean": Me, "pressure_stream_thrust_mean_Pa": pe,
                       "note": "the uniform stream with the plane's mass flow, momentum flux and total enthalpy"},
        "quasi_1d": {"exit_mach": mach_from_area(eps, True, g), "exit_pressure_Pa": p0 * p_p0(mach_from_area(eps, True, g), g),
                     "Cf_ideal": cf_ideal(p_p0(mach_from_area(eps, True, g), g), pa / p0, eps, g)},
        "averaged_over_s": m.get("averaged_over_s"),
        "finest_cell_mm": meta["finest_cell_mm"],
        "lab": lab_path, "measure": lab_path + ".measure.json",
        "wall_pressure_table": table,
        "wall_table_ends_held_mm": held,
        "notes": meta["notes"],
        "next": "nozzle_wall_loads turns wall_pressure_table into analysis_run boundary tables; lab_render draws the .lab",
    }
    if meta["throat_curvature_mm"]:
        rec["throat"]["hall_cd"] = hall_cd(meta["throat_curvature_mm"] / meta["r_throat_mm"], g)
    return rec


def labrun_path():
    return os.environ.get("NOZZLE_FLOW_LABRUN") or os.path.join(ROOT, "build", "labrun")


def do_flow(req, outdir):
    scen, meta = flow_scenario(req)
    name = req.get("name", "nozzle")
    if not isinstance(name, str) or not re.fullmatch(r"[a-z0-9][a-z0-9_-]{0,63}", name):
        raise Refused("name: lowercase letters, digits, _ and - (up to 64)")
    os.makedirs(outdir, exist_ok=True)
    sp = os.path.join(outdir, f"{name}.json")
    with open(sp, "w") as f:
        json.dump(scen, f, indent=1)
    with open(os.path.join(outdir, f"{name}.meta.json"), "w") as f:
        json.dump(meta, f, indent=1)
    if req.get("run", True) is False:
        return {"ok": True, "scenario": scen, "scenario_path": sp, "notes": meta["notes"],
                "next": "lab_run with this scenario computes it; nozzle_flow with run true reads its numbers"}
    labrun = labrun_path()
    if not os.access(labrun, os.X_OK):
        raise Refused(f"{labrun} is not built (make build/labrun)")
    lab = os.path.join(outdir, f"{name}.lab")
    limit = num(req, "wall_limit_s", 0, required=False, default=540.0)
    t0 = time.time()
    with open(os.path.join(outdir, f"{name}.log"), "w") as log:
        proc = subprocess.Popen([labrun, sp, lab], stdout=log, stderr=subprocess.STDOUT)
        try:
            code = proc.wait(timeout=limit)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait()
            raise Refused(f"the run took longer than {limit:g} s: level 0, a smaller ambient box, or lab_run with "
                          f"run false's scenario (it runs in the background)")
    if code != 0:
        tail = open(os.path.join(outdir, f"{name}.log")).read()[-600:]
        raise Refused(f"labrun failed ({code}): {tail}")
    with open(lab + ".measure.json") as f:
        m = json.load(f)
    rec = flow_record(meta, m, lab)
    rec["wall_time_s"] = round(time.time() - t0, 1)
    rec["scenario_path"] = sp
    return rec


# ---- wall loads for the structure ------------------------------------------------------------------------------------

def sutherland(G, T):
    return G["mu_ref"] * (T / G["T_ref"]) ** 1.5 * (G["T_ref"] + G["S"]) / (T + G["S"])


def bartz_h(G, p0, T0, cstar, Dt, rc, area_ratio_local, M, Twg):
    """D. R. Bartz, Jet Propulsion 27 (1957) 49-51: h = 0.026 / Dt^0.2 (mu^0.2 cp / Pr^0.6)_0 (p0 / c*)^0.8 (Dt / rc)^0.1
    (At / A)^0.9 sigma, with the transport at the total temperature and his correction sigma for the wall temperature
    (the same form as rg_h_bartz in src/lab/propulsion/regen.c). SI units; W/(m^2 K)."""
    g, R = G["gamma"], G["R"]
    cp = g * R / (g - 1)
    mu0 = sutherland(G, T0)
    w = 1 + 0.5 * (g - 1) * M * M
    sigma = (0.5 * (Twg / T0) * w + 0.5) ** -0.68 * w ** -0.12
    return (0.026 / Dt ** 0.2 * mu0 ** 0.2 * cp / G["Pr"] ** 0.6 * (p0 / cstar) ** 0.8 * (Dt / rc) ** 0.1
            * (1 / area_ratio_local) ** 0.9 * sigma)


def table_of(req):
    t = req.get("wall_pressure_table")
    if not isinstance(t, list) or len(t) < 2:
        raise Refused("wall_pressure_table: [[x_mm, p_Pa], ...] with at least two rows")
    xs, ps = [], []
    for i, row in enumerate(t):
        if not (isinstance(row, list) and len(row) == 2 and all(isinstance(v, (int, float)) and math.isfinite(v) for v in row)):
            raise Refused(f"wall_pressure_table[{i}] is not [x_mm, p_Pa]")
        if xs and row[0] <= xs[-1]:
            raise Refused(f"wall_pressure_table[{i}]: x_mm must increase strictly")
        xs.append(float(row[0])), ps.append(float(row[1]))
    return xs, ps


def do_loads(req):
    xs, ps = table_of(req)
    sel = req.get("selection")
    if not isinstance(sel, str) or not sel:
        raise Refused("selection: the inner wall's selection name in the analysis project")
    along = req.get("along", {"axis": "z", "frame": "body"})
    if not isinstance(along, dict):
        raise Refused("along: {\"axis\": \"z\", \"frame\": \"body\"} or a direction with origin_mm")
    gauge = req.get("gauge", "absolute")
    if gauge not in ("absolute", "relative_to_pa"):
        raise Refused("gauge: absolute or relative_to_pa")
    pv = list(ps)
    notes = []
    k = num(req, "scale", 0, required=False, default=1.0)
    k = 1.0 if k is None else k
    pa = num(req, "pa_Pa", 0, required=(gauge == "relative_to_pa" or k != 1.0))
    if k != 1.0 and pa is None:
        raise Refused("pa_Pa: required with a scale other than 1 (the scale applies to the pressure above the room's)")
    if gauge == "relative_to_pa":
        pv = [k * (p - pa) for p in ps]
        notes.append(f"pressure relative to the room's {pa:g} Pa (the outside of the part at pa)")
    elif k != 1.0:
        pv = [pa + k * (p - pa) for p in ps]
    if k != 1.0:
        notes.append(f"scale {k:g} applied to the pressure above the room's {pa:g} Pa")
    conds = [{"name": req.get("name_prefix", "flow") + "_pressure", "kind": "pressure", "selection": sel, "source": "user",
              "pressure": {"table": {"along": along, "at_mm": xs, "values": pv}, "unit": "Pa"}}]
    rec = {"ok": True, "boundary_conditions": conds, "table_points": len(xs), "range_mm": [xs[0], xs[-1]],
           "resultant_axial_N_on_projection": None, "scale": k, "notes": notes,
           "next": "boundary_apply each condition of boundary_conditions (its keys are boundary_apply's); "
                   "the table is never extrapolated, so the selection must lie within range_mm along `along`"}
    heat = req.get("heat")
    if heat is not None:
        if not isinstance(heat, dict):
            raise Refused("heat: {gas, p0_Pa, T0_K, contour_mm, wall_temperature_K, ...}")
        gname, G = gas_of(heat)
        g, R = G["gamma"], G["R"]
        p0, T0 = num(heat, "p0_Pa", 0), num(heat, "T0_K", 0)
        Twg = num(heat, "wall_temperature_K", 0)
        contour = contour_of(heat)
        kt, xt, rt = throat_of(contour)
        rc = num(heat, "throat_curvature_radius_mm", 0, required=False)
        if rc is None:
            rc = throat_curvature(contour, kt)
            if rc is None:
                raise Refused("heat.throat_curvature_radius_mm: the contour's throat has no curvature to measure")
            notes.append(f"throat curvature radius {rc:.4g} mm: the circle through the contour's throat point and its "
                         "neighbours")
        At = math.pi * (rt * 1e-3) ** 2
        md = num(heat, "mdot_kg_s", 0, required=False)
        if md is None:
            md = mdot_ideal(At, p0, T0, R, g)
            notes.append("c* from the ideal choked mass flow (give heat.mdot_kg_s, the flow's measured one, to use it)")
        cstar = p0 * At / md
        cx = [p[0] for p in contour]
        cr = [p[1] for p in contour]
        hs, taws, machs = [], [], []
        for x, p in zip(xs, ps):
            r = interp(cx, cr, x)
            M = mach_from_p(p / p0, g)
            T = T0 / (1 + 0.5 * (g - 1) * M * M)
            hs.append(bartz_h(G, p0, T0, cstar, 2 * rt * 1e-3, rc * 1e-3, (r / rt) ** 2, M, Twg))
            taws.append(T + G["Pr"] ** (1 / 3) * (T0 - T))
            machs.append(M)
        conds.append({"name": req.get("name_prefix", "flow") + "_convection", "kind": "convection", "selection": sel,
                      "source": "user",
                      "convection": {"coefficient": {"table": {"along": along, "at_mm": xs, "values": hs}, "unit": "W/(m^2*K)"},
                                     "ambient": {"table": {"along": along, "at_mm": xs, "values": taws}, "unit": "K"}}})
        rec["heat"] = {"model": "Bartz (1957) with sigma; adiabatic wall T + Pr^(1/3) (T0 - T); Mach from the wall "
                                "pressure by the isentrope", "gas": gname, "cstar_m_s": cstar,
                       "throat_curvature_radius_mm": rc, "wall_temperature_K": Twg,
                       "mach": machs, "h_W_m2K": hs, "T_aw_K": taws}
    # the axial resultant of the (gauge) pressure on the wall's projection, a check an analysis can compare with its
    # boundary_list integral when the table runs along the axis of a contour given in heat
    if heat is not None:
        F = 0.0
        for i in range(len(xs) - 1):
            r0, r1 = interp(cx, cr, xs[i]), interp(cx, cr, xs[i + 1])
            F += 0.5 * (pv[i] + pv[i + 1]) * math.pi * ((r0 * 1e-3) ** 2 - (r1 * 1e-3) ** 2)
        rec["resultant_axial_N_on_projection"] = F
    return rec


def main(argv):
    if len(argv) != 4 or argv[1] not in ("flow", "loads"):
        print(__doc__)
        return 2
    try:
        with open(argv[2]) as f:
            req = json.load(f)
        if not isinstance(req, dict):
            raise Refused("the request must be a JSON object")
        rec = do_flow(req, argv[3]) if argv[1] == "flow" else do_loads(req)
    except Refused as e:
        rec = {"ok": False, "error": {"message": str(e)}}
    except (OSError, ValueError, KeyError, IndexError, TypeError) as e:
        rec = {"ok": False, "error": {"message": f"{type(e).__name__}: {e}"}}
    print(json.dumps(rec, separators=(",", ":")))
    return 0 if rec.get("ok") else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
