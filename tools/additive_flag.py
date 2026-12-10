#!/usr/bin/env python3
"""additive_flag.py - GOALS.md G26 step 6, G2: AdditiveFOAM's blind entry on flag 05 (flags/metal-printing): one
AdditiveFOAM run per track, public cases and practice cases alike, the width and depth frozen with their SHA-256
before tools/flags.py scores them against the sealed answers. Nothing here reads a sealed file.

    python3 tools/additive_flag.py launch [--node surface]   start every track on the node, one after another, detached
    python3 tools/additive_flag.py collect                    fetch the finished tracks
    python3 tools/additive_flag.py freeze                     write build/additive_flag/predictions.json and print its SHA-256

The coefficients (GOALS.md G26 step 6, written before the first run):
  IN625: AdditiveFOAM 2.0.0's own etc/materials/IN625.cfg and the absorption 0.33 and source depth 30 um its tutorial
  AMB2018-02-B was calibrated with on AMB2018-02 case B on the AMMT (Knapp et al. 2023), case B being one of the flag's
  two public practice cases.
  IN718: the flag's sourced properties (reference_materials.json): conductivity and specific heat of the solid fitted as
  quadratics in T to its table, the liquid's as constants, density, solidus, liquidus and latent heat as given; and,
  labelled assumed, everything no source here gives, carried over from IN625: absorption 0.33, source depth 30 um,
  viscosity, the surface tension's slope, the expansion for buoyancy, the dendrite spacing.
"""
import hashlib, json, sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools" / "engines"))
import additivefoam as af  # noqa: E402

OUT = ROOT / "build" / "additive_flag"
FLAG = json.loads((ROOT / "flags/metal-printing/flag.json").read_text())

IN625 = {"name": "IN625, AdditiveFOAM 2.0.0 etc/materials/IN625.cfg", "density_kg_m3": 7569.92, "solidus_k": 1410.0, "liquidus_k": 1620.0,
         "latent_heat_j_kg": 2.1754e5, "conductivity_solid_w_mk": [8.275, 0.01472, 0.0], "specific_heat_solid_j_kgk": [579.28],
         "conductivity_liquid_w_mk": [4.889, 0.014743, 0.0], "specific_heat_liquid_j_kgk": [750.65],
         "conductivity_powder_w_mk": [0.21767, 0.00102, 0.0], "specific_heat_powder_j_kgk": [317.53],
         "viscosity_pa_s": 0.003032, "expansion_per_k": 1.2e-4, "dendrite_arm_spacing_m": 10e-6, "emissivity": 0.4,
         "surface_tension_slope_n_mk": -0.11e-3, "source": "AdditiveFOAM 2.0.0, etc/materials/IN625.cfg, as its AMB2018-02-B tutorial uses it"}


def in718():
    m = json.loads((ROOT / "flags/metal-printing/reference_materials.json").read_text())["materials"]["IN718"]
    t = np.array([r["temperature_k"] for r in m["solid_table"]])
    k = np.polyfit(t, [r["conductivity_w_mk"] for r in m["solid_table"]], 2)[::-1]
    c = np.polyfit(t, [r["specific_heat_j_kgk"] for r in m["solid_table"]], 2)[::-1]
    return {"name": "IN718, the flag's sourced set fitted to AdditiveFOAM's form", "density_kg_m3": m["density_kg_m3"], "solidus_k": m["solidus_k"],
            "liquidus_k": m["liquidus_k"], "latent_heat_j_kg": m["latent_heat_j_kg"], "conductivity_solid_w_mk": list(k), "specific_heat_solid_j_kgk": list(c),
            "conductivity_liquid_w_mk": [m["conductivity_liquid_w_mk"]], "specific_heat_liquid_j_kgk": [m["specific_heat_liquid_j_kgk"]],
            "viscosity_pa_s": IN625["viscosity_pa_s"], "expansion_per_k": IN625["expansion_per_k"], "dendrite_arm_spacing_m": IN625["dendrite_arm_spacing_m"],
            "emissivity": m["emissivity"], "surface_tension_slope_n_mk": IN625["surface_tension_slope_n_mk"],
            "source": m["source"] + "; fitted as quadratics in T by tools/additive_flag.py",
            "assumed": ["viscosity_pa_s", "surface_tension_slope_n_mk", "expansion_per_k", "dendrite_arm_spacing_m", "absorption", "depth_m"]}


def request(case):
    i = case["inputs"]
    alloy = IN625 if i["alloy"] == "IN625" else in718()
    T0 = 273.15 + float(i.get("plate_temperature_c", 25.0))
    return {"alloy": alloy,
            "laser": {"power_w": float(i["laser_power_w"]), "speed_m_s": float(i["scan_speed_mm_per_s"]) / 1000, "d4sigma_m": float(i["spot_d4sigma_diameter_um"]) * 1e-6,
                      "absorption": 0.33, "depth_m": 30e-6, "shape_exponent": 2.0},
            "plate": {"temperature_k": T0, "top_h_w_m2k": 10.0},
            "track_m": 2.0e-3, "domain_m": [[-0.5e-3, -0.25e-3, -0.3e-3], [2.5e-3, 0.25e-3, 0.0]], "cell_m": 10e-6, "processors": 8,
            "case": case["case"]}


def cases():
    return [(c, "case") for c in FLAG["cases"]] + [(c, "practice") for c in FLAG["practice"]]


def launch(node):
    """every track written here, sent together, run on the node one after another in a single detached job"""
    import time
    OUT.mkdir(parents=True, exist_ok=True)
    cs = OUT / "cases"
    for c, kind in cases():
        af.write_case(request(c), cs / c["case"])
    dest = "/home/node/.openphysicsai/g26/additive_flag-%d" % int(time.time())
    r = af.sh("put", node, str(cs), "--to", dest)
    if r.returncode:
        sys.exit(r.stderr or r.stdout)
    cmd = af.ENV + "cd %s/cases && for d in */; do (cd $d && nice -n 10 bash Allrun > run.log 2>&1; echo \"$d $?\"); done" % dest
    r = af.sh("run", node, "--name", "g26-additive-flag", "--", cmd)
    job = next((l.split("started ")[1].strip() for l in r.stdout.splitlines() if "started " in l), None)
    (OUT / "job.json").write_text(json.dumps({"node": node, "job": job, "folder": dest + "/cases"}))
    print(node, job, dest)


def collect():
    j = json.loads((OUT / "job.json").read_text())
    done = 0
    for c, kind in cases():
        d = OUT / "cases" / c["case"]
        if (d / "record.json").exists():
            done += 1
            continue
        st = af.sh("sh", j["node"], "--", "ls %s/%s/postProcessing/meltPoolDimensions/*/*.csv 2>/dev/null; tail -c 300 %s/%s/log.additiveFoam 2>/dev/null"
                   % (j["folder"], c["case"], j["folder"], c["case"])).stdout
        if "End" not in st.split("\n")[-3:] and "End\n" not in st:
            print(c["case"], "not finished")
            continue
        af.sh("fetch", j["node"], j["job"], "%s/%s/postProcessing" % (j["folder"], c["case"]), "%s/%s/log.additiveFoam" % (j["folder"], c["case"]))
        sys.path.insert(0, str(ROOT / "tools"))
        import remote
        got = remote.fetch_dir(j["node"], j["job"])  # in this checkout's lane, if it has one
        import shutil
        for p in got.iterdir():
            dst = d / p.name
            if dst.exists():
                shutil.rmtree(dst) if dst.is_dir() else dst.unlink()
            shutil.move(str(p), str(dst))
        rec = af.read(d)
        (d / "record.json").write_text(json.dumps(rec))
        done += 1
        print(c["case"], "width %.1f um, depth %.1f um" % (rec["width_m"] * 1e6, rec["depth_m"] * 1e6) if rec.get("ok") else rec.get("error"))
    print("%d of %d done" % (done, len(cases())))


def freeze():
    pred = {"entry": "AdditiveFOAM 2.0.0 on OpenFOAM-14, through OpenPhysicsAI (GOALS.md G26 step 6, G2)", "cases": {}}
    for c, kind in cases():
        rec = json.loads((OUT / "cases" / c["case"] / "record.json").read_text())
        pred["cases"][c["case"]] = {"width": rec["width_m"] * 1e6, "depth": rec["depth_m"] * 1e6, "kind": kind}
    b = json.dumps(pred, indent=1, sort_keys=True).encode()
    (OUT / "predictions.json").write_bytes(b)
    print("predictions.json SHA-256", hashlib.sha256(b).hexdigest())


if __name__ == "__main__":
    a = sys.argv[1:]
    node = a[a.index("--node") + 1] if "--node" in a else "surface"
    {"launch": lambda: launch(node), "collect": collect, "freeze": freeze}.get(a[0] if a else "", lambda: sys.exit(__doc__))()
