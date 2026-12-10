#!/usr/bin/env python3
"""foamtest.py - GOALS.md G26 step 3: OpenFOAM-14 through tools/engines/foam.py, cases F1 to F3 (F4, Ahmed's body, by
tools/foamtest.py ahmed, detached). The criteria are GOALS.md's, fixed before the first run; this file computes them.

    python3 tools/foamtest.py launch [--node surface]    start F1, F2 and F3 on the node, detached; their jobs in build/foamtest/jobs.json
    python3 tools/foamtest.py nozzle [f5|f5b] [--node surface]   start F5, the cold-gas nozzle (f5b: the nozzle starts full), detached
    python3 tools/foamtest.py nozzle-selftest            F5's case writer and reader on a made-up exact state, no OpenFOAM
    python3 tools/foamtest.py check                      fetch what has finished and check it
OpenFOAM runs on the compute node; nothing here runs long on the Mac.
"""
import json, math, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools" / "engines"))
import foam  # noqa: E402

OUT = ROOT / "build" / "foamtest"
failures = []


def check(ok, what):
    print(("  ok    " if ok else "  FAIL  ") + what, flush=True)
    if not ok:
        failures.append(what)
    return ok


CASES = {
    "f1": {"geometry": {"benchmark": "schaefer_turek"}, "fluid": {"density_kg_m3": 1.0, "kinematic_viscosity_m2_s": 1e-3},
           "inlet": {"velocity_m_s": 0.2}, "model": "laminar", "time": {"steady": True, "iterations": 4000}},
    "f2": {"geometry": {"benchmark": "schaefer_turek"}, "fluid": {"density_kg_m3": 1.0, "kinematic_viscosity_m2_s": 1e-3},
           "inlet": {"velocity_m_s": 1.0}, "model": "laminar", "time": {"end_s": 8.0, "step_s": 5e-4, "write_s": 8.0}},
    "f3": {"geometry": {"benchmark": "backward_step"}, "fluid": {"density_kg_m3": 1.0, "kinematic_viscosity_m2_s": 44.2 * 0.0127 / 36000},
           "inlet": {"velocity_m_s": 44.2, "turbulence_intensity": 0.001, "length_scale_m": 0.0127}, "model": "k_omega_sst",
           "time": {"steady": True, "iterations": 8000}},
}


# F4: Ahmed's body, 25 degree slant: 1044 x 389 x 288 mm, nose rounded at 100 mm, slant 222 mm long, 50 mm above the
# floor (Ahmed, Ramm and Faltin 1984; ERCOFTAC AC1-05), made by openphysics-cad from tools/engines/ahmed/*.json. The four
# stilts (30 mm across, at x 163 and 633 mm, y -101.5 and 101.5 mm) are assumed: no source here gives their places;
# the drag is taken on the body alone, on its frontal area 0.389 x 0.288 m.
def ahmed_request():
    cad = ROOT / "build" / "openphysics-cad"
    if not cad.exists():
        cad = Path.home() / "Downloads" / "Fluid Sim" / "build" / "openphysics-cad"
    import subprocess
    out = {}
    for part in ("body", "stilts"):
        d = OUT / "ahmed" / part
        d.mkdir(parents=True, exist_ok=True)
        r = subprocess.run([str(cad), "part", str(ROOT / "tools/engines/ahmed" / (part + ".json")), str(d)], capture_output=True, text=True)
        if not (d / "part.stl").exists():
            raise RuntimeError("openphysics-cad: " + r.stdout[-400:])
        out[part] = str(d / "part.stl")
    return {"geometry": {"parts": [{"name": "body", "stl": out["body"]}, {"name": "stilts", "stl": out["stilts"]}], "force_on": ["body"],
                         "units": "mm", "tunnel_m": [[-2.1, -0.935, 0.0], [5.2, 0.935, 1.4]], "floor": "wall", "cell_m": 0.04,
                         "surface_levels": [3, 4], "reference_area_m2": 0.389 * 0.288, "reference_length_m": 1.044},
            "fluid": {"density_kg_m3": 1.2, "kinematic_viscosity_m2_s": 1.5e-5},
            "inlet": {"velocity_m_s": 40.0, "turbulence_intensity": 0.0025, "length_scale_m": 0.1}, "model": "k_omega_sst",
            "time": {"steady": True, "iterations": 3000}, "processors": 8}


def launch_ahmed(node):
    OUT.mkdir(parents=True, exist_ok=True)
    r = foam.remote(ahmed_request(), OUT / "f4", node, wait=False)
    print("f4", r.get("job") or r.get("error"))
    jobs = json.loads((OUT / "jobs.json").read_text()) if (OUT / "jobs.json").exists() else {}
    if r.get("ok"):
        jobs["f4"] = {"node": node, "job": r["job"], "folder": r["folder"]}
    (OUT / "jobs.json").write_text(json.dumps(jobs, indent=1))


# F5: the cold-gas nozzle, written 2026-10-29, run twice that day on the surface node (docs/engines.md). DEMONSTRATION
# geometry and state, chosen to be a small cold-gas thruster, not any real part: nitrogen (gamma 1.4 is the value for a
# diatomic ideal gas at these temperatures, 28.0134 kg/kmol) from a 10 bar, 300 K reservoir through a 2 mm throat with
# area ratio 4 into 1 atm. The pass criteria are foam.NOZZLE_CRITERIA, fixed before the first run.
# Resolution, not criteria, was changed after the first start (2026-10-29, surface): the first mesh (40 cells across the throat radius,
# 50 um axial, 4e-4 s) ran at a time step of 1.16e-9 s, held there by the thin cells at the axis of the 5 degree wedge, which would
# have taken about 3.8 hours; the mesh below (20 cells, 100 um, 2.5e-4 s, about 12 flow-throughs of the jet) is the one that was run.
NOZZLE = {"geometry": {"benchmark": "cold_gas_nozzle", "throat_diameter_m": 0.002, "area_ratio": 4.0, "convergent_half_angle_deg": 30.0,
                       "divergent_half_angle_deg": 15.0, "throat_curvature_ratio": 1.0, "chamber_diameter_m": 0.006, "chamber_length_m": 0.004,
                       "ambient_length_exit_radii": 10.0, "ambient_radius_exit_radii": 5.0, "wedge_angle_deg": 5.0,
                       "mesh": {"radial_cells": 20, "axial_cell_m": 1e-4, "ambient_axial_cells": 100, "ambient_radial_cells": 25, "ambient_radial_grading": 6.0}},
          "gas": {"molecular_weight_kg_kmol": 28.0134, "gamma": 1.4}, "reservoir": {"total_pressure_Pa": 1.0e6, "total_temperature_K": 300.0},
          "ambient": {"pressure_Pa": 101325.0, "temperature_K": 300.0}, "time": {"end_s": 2.5e-4, "write_s": 1e-5}, "viscous": False, "processors": 3}


def launch_nozzle(node, variant="f5"):
    """variant f5: the reservoir switched on in a domain at the ambient state; f5b: the nozzle starts full of reservoir gas"""
    OUT.mkdir(parents=True, exist_ok=True)
    req = dict(NOZZLE, initial="reservoir_in_nozzle") if variant == "f5b" else NOZZLE
    r = foam.remote(req, OUT / variant, node, wait=False)
    print(variant, r.get("job") or r.get("error"))
    jobs = json.loads((OUT / "jobs.json").read_text()) if (OUT / "jobs.json").exists() else {}
    if r.get("ok"):
        jobs[variant] = {"node": node, "job": r["job"], "folder": r["folder"]}
    (OUT / "jobs.json").write_text(json.dumps(jobs, indent=1))


def nozzle_selftest():
    """no OpenFOAM: write the case, and feed the reader the exactly isentropic exit state of a case that never ran;
    the reader's N1 to N6 must then fall inside their limits (it reads the files the way a finished case's are laid out)"""
    import tempfile, shutil
    d = Path(tempfile.mkdtemp(prefix="foam-nozzle-"))
    try:
        foam.write_case(NOZZLE, d / "c")
        c = d / "c"
        ref = json.loads((c / "reference.json").read_text())
        for f in ("system/blockMeshDict", "system/controlDict", "constant/physicalProperties", "0/U", "0/p", "0/T", "Allrun"):
            check((c / f).exists(), "case file " + f)
        bm = (c / "system/blockMeshDict").read_text()
        check(bm.count("hex (") == 6 and bm.count("arc ") == 2, "blockMeshDict: six blocks, two throat arcs")
        gam, R, Re, N = ref["gamma"], ref["R_J_kgK"], ref["exit_radius_m"], ref["exit_radial_cells"]
        Me, Te, pe = ref["exit_mach"], ref["exit_temperature_K"], ref["exit_pressure_Pa"]
        ue = Me * math.sqrt(gam * R * Te)
        t_end = NOZZLE["time"]["end_s"]
        t = c / ("%g" % t_end)
        t.mkdir()
        dr, cosh = Re / N, math.cos(math.radians(ref["wedge_deg"] / 2))
        xc = ref["exit_x_m"] - ref["axial_cell_nozzle_exit_m"] / 2
        Cs = [(xc, (j + 0.5) * dr * cosh, 0.0) for j in range(N)]
        def put(name, vals):
            vec = isinstance(vals[0], tuple)
            body = "\n".join(("(%r %r %r)" % v) if vec else repr(v) for v in vals)
            (t / name).write_text("FoamFile {}\ninternalField   nonuniform List<%s>\n%d\n(\n%s\n)\n;\n" % ("vector" if vec else "scalar", len(vals), body))
        put("C", Cs); put("U", [(ue, 0.0, 0.0)] * N); put("T", [Te] * N); put("p", [pe] * N)
        pf = c / "postProcessing" / "patchFlowRate(patch=inlet)" / "0"
        pf.mkdir(parents=True)
        mdot_w = ref["mass_flow_kg_s"] / ref["revolution_factor"]
        (pf / "surfaceFieldValue.dat").write_text("# Time sum(inlet,phi)\n" + "".join("%g %r\n" % (k * 1e-5, -mdot_w * 0.99) for k in range(1, int(round(t_end / 1e-5)) + 1)))
        rec = foam.read_case(c)
        for r in rec["nozzle"]["criteria"]:
            check(r["pass"], "selftest %s = %s in [%g, %g]" % (r["key"], r["value"], r["min"], r["max"]))
    finally:
        shutil.rmtree(d, ignore_errors=True)
    print("nozzle-selftest: %s" % ("PASS" if not failures else "FAIL (%d)" % len(failures)))
    return 1 if failures else 0


def launch(node, only=None):
    OUT.mkdir(parents=True, exist_ok=True)
    jobs = json.loads((OUT / "jobs.json").read_text()) if (OUT / "jobs.json").exists() else {}
    for k, req in CASES.items():
        if only and k not in only:
            continue
        r = foam.remote(req, OUT / k, node, wait=False)
        print(k, r.get("job") or r.get("error"))
        if r.get("ok"):
            jobs[k] = {"node": node, "job": r["job"], "folder": r["folder"]}
    (OUT / "jobs.json").write_text(json.dumps(jobs, indent=1))


def strouhal(t, cl, t_from):
    """the frequency of the lift, from its upward zero crossings after t_from"""
    xs = []
    for i in range(1, len(t)):
        if t[i] >= t_from and cl[i - 1] < 0 <= cl[i]:
            xs.append(t[i - 1] + (t[i] - t[i - 1]) * (-cl[i - 1]) / (cl[i] - cl[i - 1]))
    if len(xs) < 3:
        return None, xs
    return (len(xs) - 1) / (xs[-1] - xs[0]), xs


def surface_p_at(rec, angle_deg):
    """the pressure on the cylinder at an angle around (0.2, 0.2), from OpenFOAM's point values, nearest on each side"""
    pts = [(math.degrees(math.atan2(y - 0.2, x - 0.2)) % 360, p) for x, y, p in rec["cylinder_surface_p"]]
    d = [(((a - angle_deg + 180) % 360) - 180, p) for a, p in pts]
    lo = max((t for t in d if t[0] <= 0), key=lambda t: t[0])
    hi = min((t for t in d if t[0] > 0), key=lambda t: t[0])
    w = -lo[0] / (hi[0] - lo[0]) if hi[0] != lo[0] else 0.0
    return (1 - w) * lo[1] + w * hi[1]


def patch_at_angle(rec_dir, field, angle_deg):
    """a cylinder patch value at an angle around (0.2, 0.2), from the two faces either side"""
    last = sorted([p for p in Path(rec_dir).iterdir() if p.name.replace(".", "").isdigit() and p.name != "0"], key=lambda p: float(p.name))[-1]
    v = foam.read_patch_field(last, field, "cylinder")
    C = foam.read_patch_field(last, "C", "cylinder")
    ang = [math.degrees(math.atan2(c[1] - 0.2, c[0] - 0.2)) % 360 for c in C]
    d = [((a - angle_deg + 180) % 360) - 180 for a in ang]
    lo = max((i for i in range(len(d)) if d[i] <= 0), key=lambda i: d[i])
    hi = min((i for i in range(len(d)) if d[i] > 0), key=lambda i: d[i])
    w = -d[lo] / (d[hi] - d[lo])
    return (1 - w) * v[lo] + w * v[hi]


def main_check():
    jobs = json.loads((OUT / "jobs.json").read_text())
    for k, j in jobs.items():
        d = OUT / k
        if not (d / "done.json").exists():
            rec = foam.collect(j["node"], j["job"], j["folder"], d, poll=5, timeout=10)
            if rec.get("exit") is None:
                print(k, "still running on", j["node"])
                continue
            (d / "done.json").write_text(json.dumps(rec))
        rec = dict(json.loads((d / "done.json").read_text()), **foam.read_case(d))
        bad = {n: t for n, t in rec["logs"].items() if t != "ok"}
        if not check(rec.get("exit") == "0" and not bad, "%s ran (exit %s) %s" % (k, rec.get("exit"), json.dumps(bad)[:1500])):
            continue
        if k in ("f5", "f5b"):
            print(k.upper() + " cold-gas nozzle against the isentropic closed form")
            for r in rec["nozzle"]["criteria"]:
                check(r["pass"], "%s: %s = %s, limits [%g, %g]" % (r["key"], r["what"], r["value"], r["min"], r["max"]))
            continue
        c = rec["coefficients"]
        if k == "f1":
            print("F1 Schaefer and Turek 2D-1")
            cd = c["Cd"][-1]
            dp = surface_p_at(rec, 180) - surface_p_at(rec, 0)
            check(abs(cd / 5.5795 - 1) < 0.01, "drag coefficient %.4f against 5.5795 (%.3f %%; the lattice Boltzmann +2.0 %%)" % (cd, 100 * (cd / 5.5795 - 1)))
            check(abs(dp / 0.11752 - 1) < 0.02, "pressure difference %.5f Pa against 0.11752 (%.3f %%)" % (dp, 100 * (dp / 0.11752 - 1)))
            print("   lift coefficient %.5f (reference 0.0106), %d iterations" % (c["Cl"][-1], len(c["Cd"])))
        if k == "f2":
            print("F2 Schaefer and Turek 2D-2")
            t, cd, cl = c["time"], c["Cd"], c["Cl"]
            st_f, xs = strouhal(t, cl, 5.0)
            if check(st_f is not None, "shedding found after 5 s (%d crossings)" % len(xs)):
                st = st_f * 0.1 / 1.0
                late = [i for i in range(len(t)) if t[i] >= xs[0]]
                cdm, clm = max(cd[i] for i in late), max(cl[i] for i in late)
                check(abs(st / 0.300 - 1) < 0.02, "Strouhal %.4f against 0.300 (%.2f %%; the lattice Boltzmann +0.2 %%)" % (st, 100 * (st / 0.3 - 1)))
                check(abs(cdm / 3.23 - 1) < 0.02, "largest drag coefficient %.4f against 3.23 (%.2f %%)" % (cdm, 100 * (cdm / 3.23 - 1)))
                check(abs(clm / 1.00 - 1) < 0.05, "largest lift coefficient %.4f against 1.00 (%.2f %%)" % (clm, 100 * (clm - 1)))
        if k == "f4":
            print("F4 Ahmed's body, 25 degrees")
            n = max(1, len(c["Cd"]) // 5)
            cd = sum(c["Cd"][-n:]) / n  # the mean of the last fifth of the iterations
            check(abs(cd / 0.285 - 1) < 0.15, "drag coefficient %.4f against the measured 0.285 (%.2f %%), the mean of the last %d iterations" % (cd, 100 * (cd / 0.285 - 1), n))
        if k == "f3":
            print("F3 Driver and Seegmiller's step")
            lw = rec.get("lower_wall")
            if check(bool(lw), "the lower wall's shear read"):
                H = rec["reference"]["H"]
                pts = sorted(zip(lw["x_m"], lw["tau_x"]))
                far = [t for x, t in pts if x > 30 * H]
                s = 1 if sum(far) > 0 else -1  # the attached flow's sign far downstream
                xr = None
                for (x0, t0), (x1, t1) in zip(reversed(pts[:-1]), reversed(pts[1:])):
                    if s * t0 < 0 <= s * t1:  # going upstream: the first point where the flow runs back
                        xr = x0 + (x1 - x0) * (-t0) / (t1 - t0)
                        break
                if check(xr is not None, "reattachment found"):
                    check(abs(xr / H / 6.26 - 1) < 0.05, "reattachment %.3f step heights against the measured 6.26 (%.2f %%)" % (xr / H, 100 * (xr / H / 6.26 - 1)))
    print("foamtest: %s" % ("PASS" if not failures else "FAIL (%d)" % len(failures)))
    return 1 if failures else 0


if __name__ == "__main__":
    a = sys.argv[1:]
    node = a[a.index("--node") + 1] if "--node" in a else "surface"
    if a[:1] == ["launch"]:
        launch(node, [x for x in a[1:] if x.startswith("f")] or None)
    elif a[:1] == ["nozzle"]:
        launch_nozzle(node, a[1] if len(a) > 1 and a[1].startswith("f5") else "f5")
    elif a[:1] == ["nozzle-selftest"]:
        sys.exit(nozzle_selftest())
    elif a[:1] == ["ahmed"]:
        launch_ahmed(node)
    elif a[:1] == ["check"]:
        sys.exit(main_check())
    else:
        sys.exit(__doc__)
