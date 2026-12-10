#!/usr/bin/env python3
"""additivetest.py - GOALS.md G26 step 6, G1: AdditiveFOAM against Rosenthal's moving point source. The criterion is
GOALS.md's, fixed before the first run; this file computes it.

    python3 tools/additivetest.py launch [--node surface]     start G1 on the node, detached
    python3 tools/additivetest.py check                       fetch it when done and check it
"""
import json, math, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools" / "engines"))
import additivefoam as af  # noqa: E402

OUT = ROOT / "build" / "additivetest"
K, RHO, CP, T0, TM = 20.0, 8000.0, 500.0, 300.0, 1700.0
Q, V = 150.0, 0.2
failures = []


def check(ok, what):
    print(("  ok    " if ok else "  FAIL  ") + what, flush=True)
    if not ok:
        failures.append(what)
    return ok


def rosenthal_width(q=Q, v=V, k=K, alpha=K / (RHO * CP), dT=TM - T0):
    """the widest transverse extent of the isotherm T0 + dT around a point source q moving at v on a semi-infinite body"""
    best = 0.0
    for i in range(1, 20001):
        xi = -0.003 + i * 0.0035 / 20000
        f = lambda r: q / (2 * math.pi * k * math.hypot(xi, r)) * math.exp(-v * (xi + math.hypot(xi, r)) / (2 * alpha)) - dT
        if f(1e-12) <= 0:
            continue
        lo, hi = 0.0, 0.01
        for _ in range(80):
            m = 0.5 * (lo + hi)
            lo, hi = (m, hi) if f(m) > 0 else (lo, m)
        best = max(best, lo)
    return 2 * best


def g1_request():
    W = rosenthal_width()
    # the freezing range is 200 K: with no latent heat and no flow it changes nothing of Rosenthal's solution, and
    # AdditiveFOAM limits a step's temperature change against it (1 K made its steps 2e-10 s on the first try)
    return {"alloy": {"name": "Rosenthal's constant-property metal", "density_kg_m3": RHO, "solidus_k": TM - 200.0, "liquidus_k": TM,
                      "latent_heat_j_kg": 1.0, "conductivity_solid_w_mk": [K], "specific_heat_solid_j_kgk": [CP],
                      "conductivity_liquid_w_mk": [K], "specific_heat_liquid_j_kgk": [CP], "viscosity_pa_s": 0.005, "expansion_per_k": 0.0,
                      "dendrite_arm_spacing_m": 1e-5, "emissivity": 0.0, "surface_tension_slope_n_mk": 0.0,
                      "source": "a verification case: constant properties, no latent heat, no driving force for flow"},
            "laser": {"power_w": Q, "speed_m_s": V, "d4sigma_m": W / 10, "absorption": 1.0, "depth_m": 5e-6, "shape_exponent": 2.0},
            "plate": {"temperature_k": T0, "top_h_w_m2k": 0.0},
            "track_m": 2.5e-3, "domain_m": [[-0.3e-3, -0.55e-3, -0.55e-3], [2.8e-3, 0.55e-3, 0.0]], "cell_m": 10e-6, "processors": 8,
            "max_thermo_number": 1e6}  # no latent heat to resolve: the step is the diffusion's, not the freezing range's


def g3_request():
    """G3: the practice track AMB2018-02 B on the AMMT, as G2 runs it, with AdditiveFOAM's ExaCA output over a slice of
    the track's middle (200 um long) at 2.5 um, then ExaCA and the grains of the cross-section"""
    sys.path.insert(0, str(ROOT / "tools"))
    import additive_flag
    case = next(c for c in additive_flag.FLAG["practice"] if c["case"] == "amb2018-ammt-b")
    r = additive_flag.request(case)
    r["exaca"] = {"box_m": [[0.9e-3, -0.12e-3, -0.1e-3], [1.1e-3, 0.12e-3, 0.0]], "dx_m": 2.5e-6}
    return r


def launch_g3(node):
    OUT.mkdir(parents=True, exist_ok=True)
    print(json.dumps(af.remote(g3_request(), OUT / "g3", node)))


def launch(node):
    OUT.mkdir(parents=True, exist_ok=True)
    r = af.remote(g1_request(), OUT / "g1", node)
    print(json.dumps(r))


def main_check():
    W = rosenthal_width()
    rec = af.collect(OUT / "g1")
    if rec.get("state") == "running":
        print("G1 still running on", rec.get("node"), rec.get("job"))
        return 0
    (OUT / "g1" / "record.json").write_text(json.dumps(rec))
    print("G1 Rosenthal: point source %.0f W at %.2f m/s, width %.1f um" % (Q, V, W * 1e6))
    if check(rec.get("ok"), "AdditiveFOAM ran and measured the pool (%s)" % (rec.get("error") or rec.get("log_tail"))):
        w, d = rec["width_m"], rec["depth_m"]
        check(abs(w / W - 1) < 0.05, "width %.1f um against Rosenthal's %.1f (%.2f %%), spread %.1f um" % (w * 1e6, W * 1e6, 100 * (w / W - 1), rec["width_spread_m"] * 1e6))
        check(abs(d / (W / 2) - 1) < 0.05, "depth %.1f um against half the width, %.1f (%.2f %%)" % (d * 1e6, W * 5e5, 100 * (d / (W / 2) - 1)))
    print("additivetest: %s" % ("PASS" if not failures else "FAIL (%d)" % len(failures)))
    return 1 if failures else 0


if __name__ == "__main__":
    a = sys.argv[1:]
    node = a[a.index("--node") + 1] if "--node" in a else "surface"
    if a[:1] == ["launch"]:
        launch(node)
    elif a[:1] == ["g3"]:
        launch_g3(node)
    elif a[:1] == ["check"]:
        sys.exit(main_check())
    else:
        sys.exit(__doc__)
