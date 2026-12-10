#!/usr/bin/env python3
"""g20_fff_thermal.py - GOALS.md G20 step 12: the FFF print's thermal history against the infrared temperatures Trofimov
et al. 2022 recorded while printing their thermography plate (calibration data of G20 step 1).

The criteria are in GOALS.md G20 step 12, written before any run. The measured records are read from the curator's file
outside the repository (~/.openphysicsai/g20/fff-process/trofimov2022-calibration.json) and stay there: the results,
with the model's histories beside the measured ones, are written to ~/.openphysicsai/g20/fff-process/thermal-ir/.
The model is fff_print's engine (fff_simulate) driven by build/g20fffthermal on a structured mesh of the plate: one cell
per road (0.4 mm) across the lines, one per printed layer (0.2 mm), 2 mm along the lines, the curator's path written
as G-code, one chunk per road.

    make build/g20fffthermal
    python3 tools/g20_fff_thermal.py selftest           # S1 the scorer, S2 the driver against a slab's series, S3 one-way coupling,
                                                        # S4 the column fill of a diagnostic with several cells through a layer,
                                                        # S5 the diagnostic clock of score --clock first-value,
                                                        # S6 the fill across a road of a diagnostic with several cells across it,
                                                        # S7 the time step: the slab cooled for one chunk in 16, 64 and 256 substeps
    python3 tools/g20_fff_thermal.py run 1               # round one's stated inputs: the step's test
    python3 tools/g20_fff_thermal.py run 2               # the authors' own boundary parameters: calibration use
    python3 tools/g20_fff_thermal.py score RESULT.json   # score a stored run again (--clock first-value: a diagnostic reading, S5)
    options of run (diagnostics only, recorded as such, never the criterion run): --layers N --cells NX,NY,NZPL --substeps S
    --material 1|2 (the other run's material) --set KEY=VALUE (one process value, e.g. T_bed_k=325.15)
    --cells refines the mesh only: NX cells along the lines, NY a whole multiple of the 25 roads across them, NZPL cells
    through each printed layer; the print stays the plate's 25 roads of 0.4 mm and one chunk per road (S4, S6)
"""
import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
DRIVER = Path(os.environ.get("G20_FFF_THERMAL_DRIVER") or ROOT / "build" / "g20fffthermal")  # the variable names another build of it
G20 = Path.home() / ".openphysicsai" / "g20" / "fff-process"
CALIB = G20 / "trofimov2022-calibration.json"
OUTDIR = G20 / "thermal-ir"
K0 = 273.15

# the plate (GOALS.md G20 step 12): 60 mm along the lines (model x = the source's x2), 10 mm across them (y = x1), 20 layers
PLATE_MM = (60.0, 10.0, 4.0)
LAYER_MM, ROAD_MM = 0.2, 0.4
ROADS = 25                      # the plate's roads across its width, 0.4 mm each, one chunk each
CELLS = (30, ROADS, 20)         # 2 mm along the lines, one per road, one per printed layer
SUBSTEPS = 16
CAP_C, TOL_K, FRACTION, TG_C, TIME_TOL = 150.0, 10.0, 0.6, 65.0, 0.25
FIELD_TOL_K = 10.0
TG_POINTS = (1, 4, 7)
X1_SHIFT_MM = 0.2               # the figures' first line, x1 = 0.4 mm, is the model's first road, centred at 0.2 mm

PASS = FAIL = 0


def check(cond, what):
    global PASS, FAIL
    if cond:
        PASS += 1
        print("  ok   " + what)
    else:
        FAIL += 1
        print("  FAIL " + what)
    return cond


# ------------------------------------------------------------------------------------------------ scoring (S1 checks it)

def interp(t, ts, vs):
    """linear in t between the samples (ts increasing); held at the ends"""
    if t <= ts[0]:
        return vs[0]
    if t >= ts[-1]:
        return vs[-1]
    lo, hi = 0, len(ts) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ts[mid] <= t:
            lo = mid
        else:
            hi = mid
    w = (t - ts[lo]) / (ts[hi] - ts[lo])
    return vs[lo] + w * (vs[hi] - vs[lo])


def local_record(samples):
    """a measured point's samples in its local time: from its first plotted sample"""
    t0 = samples[0][0]
    return [(t - t0, T) for t, T in samples]


def scored(rec):
    """the samples P1 scores: after the first (local time above 0) and below the 150 C cap"""
    return [(t, T) for t, T in rec if t > 0 and T < CAP_C]


def first_crossing(rec, level):
    """the local time at which a history first falls below level, linear between samples; None if it never does.
    A history that starts below the level crosses at its first sample."""
    if not rec:
        return None
    if rec[0][1] < level:
        return rec[0][0]
    for (ta, Ta), (tb, Tb) in zip(rec, rec[1:]):
        if Ta >= level > Tb:
            return ta + (Ta - level) / (Ta - Tb) * (tb - ta)
    return None


def score_point(meas, model, uncertainty_c):
    """meas: the point's local record [(t, T)]; model: its local history [(t, T)] from the deposition of its element.
    Returns the counts of P1 and the crossing times of P2."""
    sc = scored(meas)
    mt, mv = [t for t, _ in model], [T for _, T in model]
    tol = max(TOL_K, uncertainty_c)
    agree = 0
    resid = []
    for t, T in sc:
        Tm = interp(t, mt, mv)
        resid.append(Tm - T)
        agree += abs(Tm - T) <= tol
    n = len(sc)
    return {"samples": n, "agree": agree, "fraction": agree / n if n else 0.0, "pass": n > 0 and agree / n >= FRACTION,
            "mean_residual_k": sum(resid) / n if n else None, "max_abs_residual_k": max(abs(r) for r in resid) if resid else None,
            "tg_measured_s": first_crossing(meas, TG_C), "tg_model_s": first_crossing(model, TG_C)}


def clock_first_value(meas, hist):
    """a diagnostic clock, never the step's (GOALS.md G20 step 12, S5): the model's history from the instant it first falls
    to the record's first plotted value, which becomes its time 0. Returns (shift_s or None, history); a history that
    never falls to that value keeps its own clock."""
    if not meas or not hist:
        return None, hist
    T0 = meas[0][1]
    tc = first_crossing(hist, T0)
    if tc is None:
        return None, hist
    return tc, [(0.0, T0 if hist[0][1] >= T0 else hist[0][1])] + [(t - tc, T) for t, T in hist if t > tc]


def tg_pass(s):
    a, b = s["tg_measured_s"], s["tg_model_s"]
    return a is not None and b is not None and abs(b - a) <= TIME_TOL * a


# ------------------------------------------------------------------------------------------------ inputs

def load_calib():
    if not CALIB.exists():
        raise SystemExit("the calibration file %s is not on this machine: it lives outside the repository (GOALS.md G20 step 1); "
                         "the self-checks run without it" % CALIB)
    return json.loads(CALIB.read_text())


def table_k(t_c, v):
    return {"t_k": [x + K0 for x in t_c], "v": list(v)}


def record_to_driver(rec):
    """a material record (as material_define takes it) into the driver's tables, K and SI"""
    def prop(key, scale=1.0):
        p = rec[key]
        if "t_c" in p:
            return table_k(p["t_c"], [scale * x for x in p["value"]])
        return {"v": scale * p["value"]}
    tg = rec["glass_transition_c"]["value"]
    return {"rho": prop("density_kg_m3"), "cp": prop("specific_heat_j_per_kgk"), "k": prop("conductivity_w_per_mk"),
            "E": prop("youngs_modulus_pa"), "alpha": prop("expansion_1_per_k"), "emissivity": prop("emissivity"),
            "nu": rec["poisson_ratio"]["value"], "T_g_k": tg + K0, "T_relax_k": tg + 10 + K0, "E_floor_pa": 1e6}


def material_run1():
    """round one's PLA for TRO22, exactly as tools/g20_warp.py builds it (FAR25's table, glass transition 65 C)"""
    import g20_warp
    setups, calib = g20_warp.load()
    rec = g20_warp.pla_record({"source_id": "TRO22", "case_id": "TRO22-BRIDGE"}, setups, calib)
    return record_to_driver(rec), rec["provenance"]


def ranges_table(entry):
    """a property printed for temperature ranges (Trofimov's Table 1) as a table: each range's two ends, joined linearly
    between ranges"""
    t, v = [], []
    for r in entry["value_by_temperature_range"]:
        lo, hi = r["temperature_range_C"]
        t += [lo, hi]
        v += [r["value"], r["value"]]
    return table_k(t, v)


def material_run2(cal):
    """the PLA of Trofimov et al.'s Table 1 (the curator's file)"""
    props = {p["property"]: p for p in cal["material_properties"]["PLA_Raise3D_Premium_TRO22"]}
    E = props["youngs_modulus_MPa_vs_T"]["rows"]
    out = {"rho": {"v": props["density_kg_per_m3"]["value"]}, "cp": ranges_table(props["specific_heat_J_per_kgK"]),
           "k": ranges_table(props["thermal_conductivity_W_per_mK"]), "alpha": ranges_table(props["cte_per_C"]),
           "E": table_k([r[0] for r in E], [1e6 * r[1] for r in E]), "nu": props["poisson_ratio"]["value"],
           "T_g_k": 65.0 + K0, "T_relax_k": 75.0 + K0, "E_floor_pa": 1e6}
    return out, "Trofimov et al. 2022 Table 1 as the curator read it: conductivity, specific heat, density, modulus, expansion, Poisson's ratio"


def process(run, cal):
    rate = 47e-3 * LAYER_MM * 1e-3 * ROAD_MM * 1e-3  # 47 mm/s x 0.2 mm x 0.4 mm, round one's (G20 step 4)
    p = {"layer_height_m": LAYER_MM * 1e-3, "T_nozzle_k": 210 + K0, "T_ambient_k": 60 + K0, "deposition_rate_m3_s": rate,
         "min_layer_time_s": 10.0, "cooldown_bed_on_s": 1.0, "cooldown_bed_off_s": 1.0, "thermal_substeps": SUBSTEPS,
         "path_chunks": CELLS[1], "solver": "auto", "skip_dt_k": 1e9}
    if run == 1:
        p.update({"T_bed_k": 60 + K0, "h_conv_w_m2k": 15.0, "radiation": True})
        why = "round one's stated inputs (G20 step 4, TRO22's bridge): bed 60 C as programmed, air 60 C, 15 W/(m2 K), radiation with emissivity 0.9"
    else:
        bc = cal["boundary_condition_parameters_used_by_authors"]
        temps = {v["quantity"][:40]: v for v in next(r for r in cal["temperature_histories"] if r["id"] == "TRO22-PROCESS-TEMPERATURES")["values"]}
        bed = next(v["value_C"] for k, v in temps.items() if k.startswith("bed surface temperature"))
        air = next(v["value_C"] for k, v in temps.items() if k.startswith("air temperature around the nozzle"))
        p.update({"T_bed_k": bed + K0, "T_ambient_k": air + K0, "h_conv_w_m2k": float(bc["h_filament_W_per_m2K"]["deposition"]), "radiation": False})
        why = ("the authors' own parameters: bed surface %g C and air %g C measured, film coefficient %g W/(m2 K) during deposition, radiation off "
               "(their radiation term is the extruder's)" % (bed, air, p["h_conv_w_m2k"]))
    return p, why


def write_gcode(path, layers, ny, length_mm, road_mm, layer_mm, speed_mm_s=47.0):
    """the curator's path: lines along x at the roads' centres, alternating in direction, stepping in +y, the first in +x
    from the x = 0 edge, travel between lines, the same in every layer"""
    x0, x1 = 0.5 * road_mm, length_mm - 0.5 * road_mm
    L = ["; G20 step 12: the thermography plate's path as the curator read it (Trofimov et al. 2022, Figures 4(c) and 10)",
         "; layer_height = %g" % layer_mm, "G90", "M83"]
    for n in range(1, layers + 1):
        z = n * layer_mm
        L.append("G0 Z%.4f F3000" % z)
        for j in range(ny):
            y = (j + 0.5) * road_mm
            a, b = (x0, x1) if j % 2 == 0 else (x1, x0)
            L.append("G0 X%.4f Y%.4f F9000" % (a, y))
            L.append(";TYPE:Solid infill")
            L.append("G1 X%.4f Y%.4f E%.5f F%.1f" % (b, y, 0.03 * abs(b - a), 60 * speed_mm_s))
    Path(path).write_text("\n".join(L) + "\n")


def plate_layout(cells=None, layers=CELLS[2]):
    """the plate's mesh and path keys for a run. cells "NX,NY,NZPL" (a diagnostic) refines the mesh only: NY must be a
    whole multiple of the 25 roads, and the print stays the plate's 25 roads of 0.4 mm with one chunk per road, the
    path's time filled across a road (S6) and through a printed layer (S4) where the cells are finer than the road"""
    try:
        nx, ny, npl = (int(v) for v in cells.split(",")) if cells else (CELLS[0], CELLS[1], 1)
    except ValueError:
        raise SystemExit("--cells %s: three whole numbers NX,NY,NZPL are needed" % cells)
    if nx < 1 or npl < 1 or ny < ROADS or ny % ROADS:
        raise SystemExit("--cells %s: NX and NZPL must be positive and NY a whole multiple of the plate's %d roads (25, 50, 75, 100, ...), "
                         "so that the mesh is refined and the print, %d roads of %g mm, is not changed" % (cells, ROADS, ROADS, ROAD_MM))
    out = {"cells": [nx, ny, layers * npl], "roads": ROADS, "path_chunks": ROADS, "per_road": ny // ROADS, "per_layer": npl}
    if npl > 1:  # several cells through a printed layer: the path reaches one cell plane of each, the road's time goes to all
        out["path_fill_columns"] = True
    if ny > ROADS:  # several cells across a road: the path, a line at the road's centre, reaches one of them
        out["path_fill_road_m"] = ROAD_MM * 1e-3
    return out


def write_plate_gcode(path, layers):
    """the plate's path: its 25 roads of 0.4 mm whatever the mesh"""
    write_gcode(path, layers, ROADS, PLATE_MM[0], ROAD_MM, LAYER_MM)


def probes_and_fields(cal, layers):
    pts = next(r for r in cal["temperature_histories"] if r["id"] == "TRO22-IR-POINTS")
    probes = []
    for q in pts["points"]:
        if q["layer"] > layers:
            continue
        j = round((q["x1_mm"] - 0.4) / ROAD_MM)
        probes.append({"label": "point %d" % q["point"], "at_m": [q["x2_mm"] * 1e-3, (0.5 + j) * ROAD_MM * 1e-3, q["layer"] * LAYER_MM * 1e-3]})
    fld = next(r for r in cal["temperature_histories"] if r["id"] == "TRO22-IR-FIELDS")
    fields = []
    for layer in (1, 10, 20):
        if layer > layers:
            continue
        P = [[x2 * 1e-3, (x1 - X1_SHIFT_MM) * 1e-3, layer * LAYER_MM * 1e-3] for x2 in fld["sample_x2_mm"] for x1 in fld["sample_x1_mm"]]
        fields.append({"label": "layer %d" % layer, "layer": layer, "points_m": P})
    return probes, fields


def run_driver(case, workdir, progress=False):
    if not DRIVER.exists():
        raise SystemExit("build the driver first: make build/g20fffthermal")
    cp, op = Path(workdir) / "case.json", Path(workdir) / "out.json"
    cp.write_text(json.dumps(case))
    t0 = time.time()
    r = subprocess.run([str(DRIVER), str(cp), str(op)], stdout=subprocess.PIPE, stderr=None if progress else subprocess.PIPE, text=True)
    if r.returncode != 0:
        raise SystemExit("g20fffthermal failed (exit %d)%s" % (r.returncode, ": " + r.stderr.strip() if r.stderr else ""))
    out = json.loads(op.read_text())
    out["wall_s"] = time.time() - t0
    return out


# ------------------------------------------------------------------------------------------------ the run and its score

def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def cmd_run(args):
    cal = load_calib()
    run = int(args.run)
    layers = args.layers or CELLS[2]
    lay = plate_layout(args.cells, layers)  # refuses an NY that would change the print, before anything runs
    nx, ny, nz = lay["cells"]
    substeps = args.substeps or SUBSTEPS
    diagnostic = bool(args.layers or args.cells or args.substeps or args.material or args.set)
    mrun = int(args.material) if args.material else run
    mat, mat_src = material_run1() if mrun == 1 else material_run2(cal)
    proc, why = process(run, cal)
    proc["thermal_substeps"] = substeps
    for kv in args.set or []:  # a diagnostic's change of one process value, recorded with the run
        k, v = kv.split("=", 1)
        if k not in proc:
            raise SystemExit("--set %s: not a process key (%s)" % (k, ", ".join(sorted(proc))))
        proc[k] = (v.lower() == "true") if isinstance(proc[k], bool) else type(proc[k])(float(v)) if not isinstance(proc[k], str) else v
        why += "; diagnostic: %s = %s" % (k, proc[k])
    if args.material:
        why += "; diagnostic: the material of run %s" % args.material
    proc["path_chunks"] = lay["path_chunks"]  # one chunk per road, whatever the mesh
    probes, fields = probes_and_fields(cal, layers)
    stamp = time.strftime("%Y%m%d-%H%M%S")
    tag = "run%d%s" % (run, "-diag" if diagnostic else "")
    out_dir = Path(args.out) if args.out else OUTDIR / ("%s-%s" % (stamp, tag))
    out_dir.mkdir(parents=True, exist_ok=True)
    gcode = out_dir / "plate.gcode"
    write_plate_gcode(gcode, layers)
    case = {"box_m": [PLATE_MM[0] * 1e-3, PLATE_MM[1] * 1e-3, layers * LAYER_MM * 1e-3], "cells": lay["cells"],
            "material": mat, "process": proc, "gcode": str(gcode), "printed_layer_height_m": LAYER_MM * 1e-3,
            "probes": probes, "fields": fields}
    for k in ("path_fill_columns", "path_fill_road_m"):
        if k in lay:
            case[k] = lay[k]
    print("G20 step 12, run %d%s: %d x %d x %d cells, %d layers, %d thermal substeps per chunk, %d chunks per layer" %
          (run, " (a diagnostic, not the criterion run)" if diagnostic else "", nx, ny, nz, layers, substeps, proc["path_chunks"]))
    print("  %s" % why)
    # the files' hashes as the run starts (the records of runs 1 and 2 of 2026-11-07 hashed the harness when they ended)
    hashes = {"driver_sha256": sha256(DRIVER), "harness_sha256": sha256(__file__), "engine_sha256": sha256(ROOT / "src/mech/fffprint.c")}
    with tempfile.TemporaryDirectory(prefix="g20fffthermal-") as wd:
        model = run_driver(case, wd, progress=True)
        (out_dir / "case.json").write_text(json.dumps(case, indent=1))
    rec = {"made": stamp, "goal": "GOALS.md G20 step 12", "run": run, "diagnostic": diagnostic, "inputs": why, "material_source": mat_src}
    rec.update(hashes)
    rec["model"] = model
    rec["score"] = score(rec, cal)
    path = out_dir / "result.json"
    path.write_text(json.dumps(rec))
    report(rec["score"])
    print("  wrote %s (%.0f s)" % (path, model["wall_s"]))
    return 0


def score(rec, cal, clock="deposition"):
    """clock "deposition" is the step's (GOALS.md G20 step 12); "first-value" is a diagnostic reading (S5)"""
    model = rec["model"]
    pts = next(r for r in cal["temperature_histories"] if r["id"] == "TRO22-IR-POINTS")
    unc = float(pts.get("reading_uncertainty_C") or 0)
    byname = {p["label"]: p for p in model["probes"]}
    out = {"clock": clock, "points": [], "by_layer": {}, "p2": [], "fields": []}
    for q in pts["points"]:
        mp = byname.get("point %d" % q["point"])
        if not mp:
            continue
        b = mp["birth_s"]
        hist = [(t - b, T) for t, T in zip(mp["time_s"], mp["temperature_c"]) if T is not None]
        meas = local_record(q["samples_t_s_T_C"])
        shift = None
        if clock == "first-value":
            shift, hist = clock_first_value(meas, hist)
        s = score_point(meas, hist, unc)
        s.update({"point": q["point"], "layer": q["layer"], "birth_s": b, "clock_shift_s": shift})
        out["points"].append(s)
        L = out["by_layer"].setdefault(str(q["layer"]), {"points": 0, "passed": 0, "samples": 0, "agree": 0})
        L["points"] += 1
        L["passed"] += s["pass"]
        L["samples"] += s["samples"]
        L["agree"] += s["agree"]
        if q["point"] in TG_POINTS:
            out["p2"].append({"point": q["point"], "measured_s": s["tg_measured_s"], "model_s": s["tg_model_s"], "pass": tg_pass(s)})
    sm = model["summary"]
    p3 = {"deposition_balance": sm["deposition_balance"], "worst_energy_balance": sm["worst_energy_balance"],
          "global_heat_balance": sm["global_heat_balance"]}
    p3["pass"] = p3["deposition_balance"] <= 1e-9 and p3["worst_energy_balance"] < 1e-6 and p3["global_heat_balance"] < 1e-6
    fld = next(r for r in cal["temperature_histories"] if r["id"] == "TRO22-IR-FIELDS")
    for f in model["fields"]:
        band = [v for row in fld["layer%d_band_C" % f["layer"]] for v in row]
        vals = f["temperature_c"]
        agree = sum(1 for m, b in zip(vals, band) if m is not None and abs(m - b) <= FIELD_TOL_K)
        resid = [m - b for m, b in zip(vals, band) if m is not None]
        out["fields"].append({"layer": f["layer"], "time_s": f["time_s"], "points": len(band), "agree": agree,
                              "pass": agree >= FRACTION * len(band), "mean_residual_k": sum(resid) / len(resid) if resid else None})
    n = len(out["points"])
    out["p1"] = {"points": n, "passed": sum(s["pass"] for s in out["points"]), "samples": sum(s["samples"] for s in out["points"]),
                 "agree": sum(s["agree"] for s in out["points"])}
    out["p1"]["pass"] = n == 27 and out["p1"]["passed"] == 27
    out["p2_pass"] = len(out["p2"]) == 3 and all(x["pass"] for x in out["p2"])
    out["p3"] = p3
    out["p4_pass"] = len(out["fields"]) == 3 and all(f["pass"] for f in out["fields"])
    out["step_pass"] = out["p1"]["pass"] and out["p2_pass"] and p3["pass"] and clock == "deposition"
    return out


def report(s):
    diag = s.get("clock", "deposition") != "deposition"
    if diag:
        print("  DIAGNOSTIC clock %s: each point's model clock starts where the model first falls to the record's first value; "
              "not the step's score (GOALS.md G20 step 12, S5)" % s["clock"])
    print("  P1, the 27 points within %g K at %d %% of their samples below %g C:" % (TOL_K, 100 * FRACTION, CAP_C))
    for p in s["points"]:
        sh = p.get("clock_shift_s")
        print("    point %2d (layer %2d): %3d of %3d samples agree (%5.1f %%), mean residual %+6.1f K, largest %5.1f K  %s%s" %
              (p["point"], p["layer"], p["agree"], p["samples"], 100 * p["fraction"], p["mean_residual_k"], p["max_abs_residual_k"],
               "pass" if p["pass"] else "fail", "" if not diag else "  (clock from %s)" % ("%.3f s after laid" % sh if sh is not None else "deposition: never falls to it")))
    for k, L in sorted(s["by_layer"].items(), key=lambda kv: int(kv[0])):
        print("    layer %s: %d of %d points pass, %d of %d samples agree" % (k, L["passed"], L["points"], L["agree"], L["samples"]))
    print("  P1: %d of %d points pass, %d of %d samples agree: %s" % (s["p1"]["passed"], s["p1"]["points"], s["p1"]["agree"], s["p1"]["samples"],
                                                                       "pass" if s["p1"]["pass"] else "fail"))
    for x in s["p2"]:
        f = (lambda v: "none" if v is None else "%.3f s" % v)
        print("  P2 point %d: below %g C after %s measured, %s in the model  %s" % (x["point"], TG_C, f(x["measured_s"]), f(x["model_s"]),
                                                                                  "pass" if x["pass"] else "fail"))
    p3 = s["p3"]
    print("  P3: deposition identity %.2e, worst step balance %.2e, whole-print balance %.2e: %s" %
          (p3["deposition_balance"], p3["worst_energy_balance"], p3["global_heat_balance"], "pass" if p3["pass"] else "fail"))
    for f in s["fields"]:
        print("  P4 layer %2d at %.1f s: %d of %d field points within %g K of the band, mean residual %+.1f K  %s" %
              (f["layer"], f["time_s"] or float("nan"), f["agree"], f["points"], FIELD_TOL_K, f["mean_residual_k"] or float("nan"),
               "pass" if f["pass"] else "fail"))
    if diag:
        print("  diagnostic clock: P1 %d of %d points, P2 %d of %d; not the step's score; P4 does not depend on the clock" %
              (s["p1"]["passed"], s["p1"]["points"], sum(x["pass"] for x in s["p2"]), len(s["p2"])))
    else:
        print("  the step (run 1's P1, P2, P3): %s; P4: %s" % ("pass" if s["step_pass"] else "fail", "pass" if s["p4_pass"] else "fail"))


def cmd_score(args):
    rec = json.loads(Path(args.result).read_text())
    report(score(rec, load_calib(), args.clock))  # printed only: the stored record keeps the step's score
    return 0


# ------------------------------------------------------------------------------------------------ self-checks

def series_top(t, T0, Tb, L, alpha, terms=400):
    """the insulated face of a slab of thickness L held at Tb on its other face, from a uniform T0"""
    s = 0.0
    for m in range(terms):
        lam = (2 * m + 1) * math.pi / (2 * L)
        s += 4 / ((2 * m + 1) * math.pi) * (-1) ** m * math.exp(-lam * lam * alpha * t)
    return Tb + (T0 - Tb) * s


def s1():
    print("S1 the scorer")
    model = [(0.02 * i, 140 - 100 * (1 - math.exp(-0.02 * i / 0.4))) for i in range(1, 200)]  # from 140 C towards 40 C, below 65 C at 0.48 s
    meas = [(0.0, 150.0)] + [(0.0345 * i, interp(0.0345 * i, [t for t, _ in model], [T for _, T in model])) for i in range(1, 40)]
    s = score_point(meas, model, 0.1)
    check(s["agree"] == s["samples"] == 39 and s["pass"], "a record sampled from the model agrees at every scored sample (%d of %d)" % (s["agree"], s["samples"]))
    warm = [(t, T + 11) for t, T in meas]
    w = score_point(warm, model, 0.1)
    check(w["agree"] == 0 and not w["pass"], "the same record 11 K warmer agrees at none (%d)" % w["agree"])
    capped = [(0.0, 150.0), (0.0345, 150.0), (0.069, 149.0), (0.1035, 151.0)]
    check([t for t, _ in scored(capped)] == [0.069], "the first sample and samples at or above 150 C are left out")
    rec = [(0.0, 100.0), (0.5, 70.0), (1.0, 60.0)]
    exact = 0.5 + (70 - 65) / (70 - 60) * 0.5
    check(abs(first_crossing(rec, 65.0) - exact) <= 1e-9, "a record crossing 65 C at %.3f s gives %.12f s" % (exact, first_crossing(rec, 65.0)))
    tgm = first_crossing(meas, TG_C)
    tgx = first_crossing(model, TG_C)
    check(tgm is not None and tgx is not None and abs(tgm - tgx) <= 0.0345, "the crossing of the sampled record lies within one sample of the model's")
    same = score_point(model, model, 0.1)
    check(same["tg_model_s"] is not None and abs(same["tg_model_s"] - same["tg_measured_s"]) <= 1e-12,
          "a record equal to the model gives a crossing error of %.1e s" % abs((same["tg_model_s"] or 0) - (same["tg_measured_s"] or 0)))


SLAB = {"k": 0.15, "rho": 1250.0, "cp": 1800.0, "H": 0.2e-3, "T0": 210.0, "Tb": 60.0}  # verification data, not a material


def slab_top(ncz, substeps, duration_s):
    """S2's and S7's slab: one printed layer, 2 x 2 mm, ncz cells through its height, laid at once on the bed and cooled
    for duration_s in the given substeps of the engine's schedule; the top's birth and local history [(t, T)]"""
    k, rho, cp, H, T0, Tb = (SLAB[x] for x in ("k", "rho", "cp", "H", "T0", "Tb"))
    case = {"box_m": [2e-3, 2e-3, H], "cells": [1, 1, ncz],
            "material": {"rho": {"v": rho}, "cp": {"v": cp}, "k": {"v": k}, "E": {"v": 2e9}, "alpha": {"v": 7e-5}, "nu": 0.35,
                         "T_g_k": 338.15, "T_relax_k": 348.15},
            "process": {"layer_height_m": H, "T_nozzle_k": T0 + K0, "T_bed_k": Tb + K0, "T_ambient_k": Tb + K0, "h_conv_w_m2k": 0.0,
                        "radiation": False, "deposition_rate_m3_s": 1e-3, "min_layer_time_s": duration_s, "cooldown_bed_on_s": 0.0,
                        "cooldown_bed_off_s": 0.0, "thermal_substeps": substeps, "solver": "direct"},
            "probes": [{"label": "top", "at_m": [1e-3, 1e-3, H]}]}
    with tempfile.TemporaryDirectory(prefix="g20fffthermal-slab-") as wd:
        out = run_driver(case, wd)
    p = out["probes"][0]
    b = p["birth_s"]
    return b, [(t - b, T) for t, T in zip(p["time_s"], p["temperature_c"])]


def slab_error(hist, t_lo, t_hi):
    """the largest error of a slab's local history against the series solution from t_lo to t_hi, as a fraction of T0 - Tb"""
    alpha = SLAB["k"] / (SLAB["rho"] * SLAB["cp"])
    err = [abs(T - series_top(t, SLAB["T0"], SLAB["Tb"], SLAB["H"], alpha)) / (SLAB["T0"] - SLAB["Tb"])
           for t, T in hist if t_lo <= t <= t_hi + 1e-12]
    return max(err), len(err)


def s2():
    print("S2 the driver against the series solution of a slab (one printed layer laid at once on the bed)")
    res = {}
    for ncz in (8, 1):
        b, hist = slab_top(ncz, 64, 1.0)
        e, n = slab_error(hist, 0.05, 1.0)
        res[ncz] = (e, n, b, hist[0][0])
    e8, n8, b8, dt8 = res[8]
    check(n8 == 61 and b8 == 0.0 and abs(dt8 - 1 / 64) < 1e-12,
          "the probe's history starts at its deposition (t = %.3g s) with the first step 1/64 s later (%.6f s), %d steps from 0.05 to 1 s" % (b8, dt8, n8))
    check(e8 <= 0.025, "8 cells through the layer: within %.2f %% of the 150 K difference of the series solution (criterion 2.5 %%)" % (100 * e8))
    print("  report 1 cell through the layer, as the plate is run: within %.1f %% of the 150 K difference (%.1f K), no criterion" % (100 * res[1][0], 150 * res[1][0]))
    return res


def strip_case(gcode, cells_per_layer=1, cells_per_road=1):
    """S3's, S4's and S6's three-layer strip: 10 x 2 mm, five roads of 0.4 mm, layers of 0.2 mm, printed by a path in
    chunks, one per road"""
    return {"box_m": [10e-3, 2e-3, 0.6e-3], "cells": [5, 5 * cells_per_road, 3 * cells_per_layer],
            "material": {"rho": {"v": 1250.0}, "cp": {"t_k": [298.15, 373.15], "v": [1590.0, 1950.0]}, "k": {"t_k": [298.15, 373.15], "v": [0.11, 0.19]},
                         "E": {"t_k": [298.15, 333.15, 373.15], "v": [1.86e9, 1.0e9, 1e6]}, "alpha": {"v": 7.9e-5}, "emissivity": {"v": 0.9},
                         "nu": 0.36, "T_g_k": 338.15, "T_relax_k": 348.15},
            "process": {"layer_height_m": 0.2e-3, "T_nozzle_k": 483.15, "T_bed_k": 333.15, "T_ambient_k": 333.15, "h_conv_w_m2k": 15.0,
                        "radiation": True, "deposition_rate_m3_s": 3.76e-9, "min_layer_time_s": 1.0, "cooldown_bed_on_s": 1.0,
                        "cooldown_bed_off_s": 1.0, "thermal_substeps": 4, "path_chunks": 5},
            "gcode": str(gcode), "printed_layer_height_m": 0.2e-3,
            "probes": [{"label": "a", "at_m": [1e-3, 0.2e-3, 0.2e-3]}, {"label": "b", "at_m": [5e-3, 1.0e-3, 0.4e-3]},
                       {"label": "c", "at_m": [9e-3, 1.8e-3, 0.6e-3]}]}


def s3():
    print("S3 one-way coupling: the heat solve never reads the stress")
    with tempfile.TemporaryDirectory(prefix="g20fffthermal-s3-") as wd:
        g = Path(wd) / "strip.gcode"
        write_gcode(g, 3, 5, 10.0, 0.4, 0.2)
        base = strip_case(g)
        exact = json.loads(json.dumps(base))
        exact["process"].update({"solver": "direct", "skip_dt_k": 0.0})
        loose = json.loads(json.dumps(base))
        loose["process"].update({"solver": "iterative", "pcg_tol": 1e-4, "skip_dt_k": 1e9})
        a = run_driver(exact, wd)
        b = run_driver(loose, wd)
    same = all(pa["time_s"] == pb["time_s"] and pa["temperature_c"] == pb["temperature_c"] and pa["birth_s"] == pb["birth_s"]
               for pa, pb in zip(a["probes"], b["probes"]))
    n = sum(len(p["time_s"]) for p in a["probes"])
    check(same and n > 0, "three probes, %d values: the same number for number with the direct solver (%d solves) and the iterative one at "
          "1e-4 skipping (%d solves, %d skipped)" % (n, a["summary"]["mech_solves"], b["summary"]["mech_solves"], b["summary"]["skipped_increments"]))
    check(b["summary"]["skipped_increments"] > 0, "the loose run skipped increments that deposit nothing")


def s4():
    print("S4 the column fill: cells thinner than the printed layer take the time of the cell the path reached")
    with tempfile.TemporaryDirectory(prefix="g20fffthermal-s4-") as wd:
        g = Path(wd) / "strip.gcode"
        write_gcode(g, 3, 5, 10.0, 0.4, 0.2)
        runs = {}
        for name, per, fill in (("one", 1, False), ("two", 2, False), ("two filled", 2, True)):
            case = strip_case(g, per)
            case["process"].update({"solver": "direct", "skip_dt_k": 1e9})
            if fill:
                case["path_fill_columns"] = True
            runs[name] = run_driver(case, wd)
    t0, t1 = runs["two"]["toolpath"], runs["two filled"]["toolpath"]
    check(t0["elements_reached"] < t0["elements"], "2 cells through each printed layer, no fill: the path reaches %d of %d elements"
          % (t0["elements_reached"], t0["elements"]))
    check(t1["elements_reached"] + t1["elements_filled_by_column"] == t1["elements"] and t1["elements_filled_by_column"] > 0,
          "with the fill: %d reached and %d filled of %d elements" % (t1["elements_reached"], t1["elements_filled_by_column"], t1["elements"]))
    a, b = runs["one"]["probes"], runs["two filled"]["probes"]
    d = [abs(pa["birth_s"] - pb["birth_s"]) for pa, pb in zip(a, b) if pa["birth_s"] is not None and pb["birth_s"] is not None]
    check(len(d) == 3 and max(d) <= 1e-9, "the three probes laid at the same instant as with one cell per printed layer (%s s; largest "
          "difference %.1e s)" % (", ".join("%.4f" % p["birth_s"] for p in a), max(d) if d else float("nan")))


def s5():
    print("S5 the diagnostic clock: the model's time 0 where it first falls to the record's first value")
    grid = [0.01 * i for i in range(301)]
    hist = [(t, 210 - 400 * t if t <= 0.15 + 1e-12 else 150 - 100 * (1 - math.exp(-(t - 0.15) / 0.5))) for t in grid]
    gt, gv = [t for t, _ in hist], [T for _, T in hist]
    meas = local_record([(0.155 + 0.0345 * j, interp(0.155 + 0.0345 * j, gt, gv)) for j in range(41)])
    shift, shifted = clock_first_value(meas, hist)
    check(shift is not None and abs(shift - 0.155) <= 1e-9, "the shift found is %.12f s (0.155 s)" % (shift if shift is not None else float("nan")))
    sc = scored(meas)
    st, sv = [t for t, _ in shifted], [T for _, T in shifted]
    worst = max(abs(interp(t, st, sv) - T) for t, T in sc)
    a = score_point(meas, shifted, 0.1)
    check(a["agree"] == a["samples"] == len(sc) > 0 and worst < 1e-6,
          "with it every scored sample agrees (%d of %d), the largest residual %.1e K" % (a["agree"], a["samples"], worst))
    b = score_point(meas, hist, 0.1)
    check(b["agree"] < a["agree"], "with the criterion's clock the same pair agrees at %d of %d" % (b["agree"], b["samples"]))


def s6():
    print("S6 the fill across a road: cells narrower than the road take the time of the cell the path reached")
    with tempfile.TemporaryDirectory(prefix="g20fffthermal-s6-") as wd:
        g = Path(wd) / "strip.gcode"
        write_gcode(g, 3, 5, 10.0, 0.4, 0.2)  # five roads of 0.4 mm whatever the mesh
        runs = {}
        for name, per, fill in (("one", 1, False), ("two", 2, False), ("two filled", 2, True)):
            case = strip_case(g, 1, per)
            case["process"].update({"solver": "direct", "skip_dt_k": 1e9})
            if fill:
                case["path_fill_road_m"] = 0.4e-3
            runs[name] = run_driver(case, wd)
    t0, t1 = runs["two"]["toolpath"], runs["two filled"]["toolpath"]
    check(t0["elements_reached"] < t0["elements"], "2 cells across each road, no fill: the path reaches %d of %d elements"
          % (t0["elements_reached"], t0["elements"]))
    filled = t1["elements_filled_by_road"] + t1["elements_filled_by_column"]
    check(t1["elements_reached"] + filled == t1["elements"] and t1["elements_filled_by_road"] > 0,
          "with the fill: %d reached and %d filled across the roads of %d elements" % (t1["elements_reached"], t1["elements_filled_by_road"], t1["elements"]))
    a, b = runs["one"]["probes"], runs["two filled"]["probes"]
    d = [abs(pa["birth_s"] - pb["birth_s"]) for pa, pb in zip(a, b) if pa["birth_s"] is not None and pb["birth_s"] is not None]
    check(len(d) == 3 and max(d) <= 1e-9, "the three probes laid at the same instant as with one cell per road (%s s; largest "
          "difference %.1e s)" % (", ".join("%.4f" % p["birth_s"] for p in a), max(d) if d else float("nan")))
    refused = []
    for spec in ("30,40,1", "30,10,1", "30,26,2"):
        try:
            plate_layout(spec)
        except SystemExit:
            refused.append(spec)
    lay = plate_layout("30,50,1")
    with tempfile.TemporaryDirectory(prefix="g20fffthermal-s6-") as wd:
        g = Path(wd) / "plate.gcode"
        write_plate_gcode(g, 2)
        lines, layer = {}, 0
        for ln in g.read_text().splitlines():
            if ln.startswith("G0 Z"):
                layer += 1
            elif ln.startswith("G1 ") and " E" in ln:
                lines[layer] = lines.get(layer, 0) + 1
    check(refused == ["30,40,1", "30,10,1", "30,26,2"] and lay["path_chunks"] == ROADS and lay.get("path_fill_road_m") == ROAD_MM * 1e-3
          and lines == {1: ROADS, 2: ROADS},
          "the harness refuses NY of 40, 10 and 26, and for 50 keeps %d chunks and writes %s extruding lines per layer"
          % (lay["path_chunks"], " and ".join(str(lines[k]) for k in sorted(lines))))
    pb1, pb2 = runs["one"]["probes"][1], runs["two filled"]["probes"][1]
    print("  report probe b (road 2, laid after road 1) at its first stored step, %.4f s after it is laid: %.1f C with 1 cell across a road, "
          "%.1f C with 2; no criterion" % (pb1["time_s"][0] - pb1["birth_s"], pb1["temperature_c"][0], pb2["temperature_c"][0]))


CHUNK_S = PLATE_MM[0] * ROAD_MM * LAYER_MM * 1e-9 / 3.76e-9  # a road of the plate over both runs' deposition rate (1.2766 s)


def s7():
    print("S7 the time step: S2's slab cooled for one chunk of the plate (%.4f s) in 16, 64 and 256 substeps of the engine's schedule"
          % CHUNK_S)
    err, hists = {}, {}
    for ncz in (8, 1):
        for S in (16, 64, 256):
            _, hists[(ncz, S)] = slab_top(ncz, S, CHUNK_S)
            err[(ncz, S)] = slab_error(hists[(ncz, S)], 0.05, CHUNK_S)[0]
    h16 = hists[(8, 16)]
    print("  the steps: 16 substeps from %.4f s growing to %.4f s; 64 of %.5f s; 256 of %.5f s"
          % (h16[0][0], h16[-1][0] - h16[-2][0], hists[(8, 64)][0][0], hists[(8, 256)][0][0]))
    e = [err[(8, S)] for S in (16, 64, 256)]
    check(e[0] > e[1] > e[2], "8 cells through the layer: the largest error against the series from 0.05 s falls with the substeps, "
          "%.2f, %.2f and %.2f %% of the 150 K difference (independent estimate 3.91, 2.02 and 0.94 %%)" % tuple(100 * x for x in e))
    check(e[2] <= 0.015, "8 cells, 256 substeps: within %.2f %% of the 150 K difference of the series solution (criterion 1.5 %%)" % (100 * e[2]))
    ref = hists[(1, 256)]
    rt, rv = [t for t, _ in ref], [T for _, T in ref]
    d = {S: max(abs(T - interp(t, rt, rv)) for t, T in hists[(1, S)] if t >= 0.05 - 1e-12) for S in (16, 64)}
    print("  report 1 cell through the layer, as the plate is run: the largest difference from 256 substeps %.2f K with 16 and %.2f K "
          "with 64 (estimate 3.8 and 1.3 K); against the series %.1f, %.1f and %.1f %%; no criterion"
          % (d[16], d[64], 100 * err[(1, 16)], 100 * err[(1, 64)], 100 * err[(1, 256)]))
    return err, d


def cmd_selftest(args):
    s1()
    s2()
    s3()
    s4()
    s5()
    s6()
    s7()
    print("g20_fff_thermal selftest: %d passed, %d failed" % (PASS, FAIL))
    return 1 if FAIL else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("selftest")
    r = sub.add_parser("run")
    r.add_argument("run", choices=["1", "2"])
    r.add_argument("--layers", type=int)
    r.add_argument("--cells", help="NX,NY,NZ_PER_LAYER (diagnostic)")
    r.add_argument("--substeps", type=int)
    r.add_argument("--material", choices=["1", "2"], help="the material of the other run (diagnostic)")
    r.add_argument("--set", action="append", metavar="KEY=VALUE", help="change one process value, SI and K as in case.json (diagnostic)")
    r.add_argument("--out")
    s = sub.add_parser("score")
    s.add_argument("result")
    s.add_argument("--clock", choices=["deposition", "first-value"], default="deposition",
                   help="deposition: the step's clock; first-value: a diagnostic reading (S5), never the step's score")
    a = ap.parse_args()
    return {"selftest": cmd_selftest, "run": cmd_run, "score": cmd_score}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
