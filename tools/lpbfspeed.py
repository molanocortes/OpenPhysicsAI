#!/usr/bin/env python3
"""lpbfspeed.py - wall time of the inherent-strain LPBF build on a revolved nozzle, and the numbers it gives

The case is the one an outside agent built on 2026-10-29 when it asked the lab for a metal-printed cold-gas nozzle:
a converging-diverging nozzle standing on its flange, 0.8 mm voxels, 2.4 mm simulation layers, an isotropic inherent
strain of -0.003 (the agent assumed -0.002; -0.003 makes the plastic build yield) and a partial cut (docs/contracts/lpbf-build.md section 18). It is a timing case, not a validation:
the strain and the cut are assumed demonstration inputs, the elastic constants and the yield strength are the material
library's in718_lpbf values (Renishaw RenAM 500 data sheet, as built). Everything goes through openphysics-mcp exactly as
a host drives it.

    python3 tools/lpbfspeed.py                        both builds (elastic, then J2 plastic), the times and the numbers
    python3 tools/lpbfspeed.py --fine                 the 0.6 mm voxel, 1.2 mm layer version (about 56k unknowns)
    python3 tools/lpbfspeed.py --only elastic         one build only (elastic or plastic)
    python3 tools/lpbfspeed.py --json OUT.json        write the numbers
    python3 tools/lpbfspeed.py --compare REF.json     the same numbers as a reference run within 1e-6 relative, or FAIL
    python3 tools/lpbfspeed.py --mcp OTHER/openphysics-mcp   time another build of the server (a reference)

The comparison is the criterion of docs/contracts/lpbf-build.md section 18 (written before the faster solve path was
run): every reported number of the build agrees with the reference within 1e-6 relative (absolute floor 1e-12 times
the largest number of the same kind, for values that are zero up to round-off). Seconds, solve counts and the solver's
own method names are timing, not results, and are not compared.
"""
import argparse
import json
import math
import os
import resource
import shutil
import struct
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mcptest  # noqa: E402
from mcptest import Client  # noqa: E402

# millimetres; the inner contour of a small cold-gas nozzle: inlet, throat, exit, along z from the plate up
R_IN, R_THROAT, R_EXIT = 6.0, 2.5, 7.0
Z_THROAT, HEIGHT, WALL = 12.0, 28.8, 2.0
FLANGE_R, FLANGE_H = 12.0, 2.4

STRAIN = {"exx": -0.003, "eyy": -0.003, "ezz": -0.003, "provenance": "assumed",
          "source": "an isotropic demonstration strain, not a calibration, large enough that the plastic build yields"}
MATERIAL = {"youngs_modulus": "185500 MPa", "poissons_ratio": 0.294, "provenance": "user"}
PLASTIC = {"yield_strength": "683.5 MPa", "hardening_modulus": 0, "provenance": "published",
           "source": "materials library in718_lpbf: Renishaw RenAM 500 Inconel 718 data sheet H-5800-6794-03-A, as built, "
                     "mean of XY and Z; perfectly plastic is assumed"}
CUT = {"height": "1.2 mm", "kerf": "0.4 mm", "from_x": "6 mm", "provenance": "assumed"}

TIMING_KEYS = {"seconds", "solves", "newton_iterations", "last_newton_residual_n", "equilibrium_error_last_solve"}


def inner_radius(z):
    if z <= Z_THROAT:  # a cosine contraction from the inlet to the throat
        t = z / Z_THROAT
        return R_THROAT + (R_IN - R_THROAT) * 0.5 * (1 + math.cos(math.pi * t))
    t = (z - Z_THROAT) / (HEIGHT - Z_THROAT)  # a straight cone to the exit
    return R_THROAT + (R_EXIT - R_THROAT) * t


def outer_radius(z):
    return FLANGE_R if z < FLANGE_H else inner_radius(z) + WALL


def nozzle_stl(path, nseg=96, nz=96):
    """a closed surface of revolution, normals outward: the flange side and the nozzle's outer wall, the flange's top,
    the inner wall, and the bottom and top annuli"""
    zs = sorted(set([HEIGHT * i / nz for i in range(nz + 1)]) | {FLANGE_H})
    ang = [2 * math.pi * k / nseg for k in range(nseg)]
    tris = []

    def ring(r, z):
        return [(r * math.cos(a), r * math.sin(a), z) for a in ang]

    def band(lo, hi, flip):  # lo, hi counterclockwise seen from +z; unflipped faces (lo tangent) x (lo to hi)
        for k in range(nseg):
            a, b = lo[k], lo[(k + 1) % nseg]
            c, d = hi[k], hi[(k + 1) % nseg]
            tris.extend([(a, c, b), (b, c, d)] if flip else [(a, b, c), (b, d, c)])

    for z0, z1 in zip(zs, zs[1:]):
        r0, r1 = (FLANGE_R, FLANGE_R) if z1 <= FLANGE_H else (outer_radius(z0), outer_radius(z1))
        band(ring(r0, z0), ring(r1, z1), False)                                  # outer wall, facing out
        band(ring(inner_radius(z0), z0), ring(inner_radius(z1), z1), True)       # inner wall, facing the axis
    band(ring(inner_radius(FLANGE_H) + WALL, FLANGE_H), ring(FLANGE_R, FLANGE_H), True)  # flange top, facing up
    band(ring(inner_radius(0), 0), ring(FLANGE_R, 0), False)                     # bottom, facing down
    band(ring(inner_radius(HEIGHT), HEIGHT), ring(outer_radius(HEIGHT), HEIGHT), True)  # top, facing up
    with open(path, "wb") as f:
        f.write(b"lpbfspeed nozzle".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for t in tris:
            f.write(struct.pack("<3f", 0, 0, 0))
            for p in t:
                f.write(struct.pack("<3f", *p))
            f.write(b"\0\0")
    return len(tris)


def call(c, name, args):
    sc = (c.call(name, args).get("result", {}).get("structuredContent")) or {}
    if sc.get("ok") is not True:
        raise RuntimeError(f"{name}: {json.dumps(sc.get('error'))[:800]}")
    return sc.get("value", {})


def wait_job(c, job, limit_s=3600):
    t0 = time.time()
    while time.time() - t0 < limit_s:
        st = call(c, "job_status", {"job_id": job, "wait_seconds": 10})
        if st.get("state") not in ("queued", "running"):
            return st
    raise RuntimeError("the build did not finish in time")


def flatten(prefix, v, out):
    if isinstance(v, dict):
        for k, x in v.items():
            flatten(f"{prefix}.{k}" if prefix else k, x, out)
    elif isinstance(v, (int, float)) and not isinstance(v, bool):
        out[prefix] = float(v)


def build(c, fine, plastic):
    h, layer = ("0.6 mm", "1.2 mm") if fine else ("0.8 mm", "2.4 mm")
    m = call(c, "mesh_generate", {"element_size": h})
    print(f"mesh: {json.dumps(m)[:400]}", flush=True)
    args = {"body": "nozzle", "layer_thickness_sim": layer, "inherent_strain": STRAIN, "material": MATERIAL, "cut": CUT,
            "label": f"nozzle {'plastic' if plastic else 'elastic'}", "allow_duplicate": True}
    if plastic:
        args["plasticity"] = PLASTIC
    t0 = time.time()
    v = call(c, "lpbf_build_run", args)
    st = wait_job(c, v["job_id"])
    wall = time.time() - t0
    if st.get("state") != "succeeded":
        raise RuntimeError(f"the build failed: {json.dumps(st.get('error'))[:800]}")
    s = st.get("summary") or {}
    res = s.get("results") or {}
    nums = {}
    flatten("", res, nums)
    return wall, res, nums


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fine", action="store_true")
    ap.add_argument("--only", choices=["elastic", "plastic"])
    ap.add_argument("--json")
    ap.add_argument("--compare")
    ap.add_argument("--mcp", help="another openphysics-mcp binary (a reference build), instead of the repository's")
    a = ap.parse_args()
    if a.mcp:
        mcptest.MCP = Path(a.mcp).resolve()
    if not mcptest.MCP.exists():
        print("openphysics-mcp not built (run: make openphysics-mcp)")
        return 2
    tmp = Path(tempfile.mkdtemp(prefix="nvlpbfspeed"))
    out = {"case": "nozzle fine" if a.fine else "nozzle", "runs": {}}
    c = Client(["--embedded", "--workspace", str(tmp / "ws"), "--allow-read", str(tmp)])
    try:
        c.initialize()
        stl = tmp / "nozzle.stl"
        ntri = nozzle_stl(stl)
        call(c, "project_create", {"name": "lpbf_speed_nozzle", "description": "a revolved cold-gas nozzle on its flange"})
        call(c, "geometry_import", {"path": str(stl), "units": "mm", "name": "nozzle"})
        call(c, "material_assign", {"body": "nozzle", "material": "in718_lpbf", "source": "user"})
        print(f"nozzle: {ntri} triangles, {'0.6 mm voxels, 1.2 mm layers' if a.fine else '0.8 mm voxels, 2.4 mm layers'}")
        for mode in ("elastic", "plastic"):
            if a.only and a.only != mode:
                continue
            wall, res, nums = build(c, a.fine, mode == "plastic")
            out["runs"][mode] = {"wall_s": wall, "numbers": nums}
            pl = res.get("plasticity") or {}
            so = res.get("solver") or {}
            if so:
                print(f"{mode} solver: {so.get('factorisations')} factorisations ({so.get('factor_seconds', 0):.2f} s), "
                      f"{so.get('reuses')} reuses, {so.get('solid_solve_calls')} solid_solve calls; setup {so.get('setup_seconds', 0):.2f} s, "
                      f"solves {so.get('solve_seconds', 0):.2f} s, recovery {so.get('recovery_seconds', 0):.2f} s; last: "
                      f"{so.get('equations_last')} equations, {so.get('factor_gflop_last', 0):.2f} Gflop, largest front "
                      f"{so.get('largest_front_last')}", flush=True)
            print(f"{mode}: {wall:.2f} s wall, {res.get('seconds', 0):.2f} s in the build, {res.get('layers')} layers, "
                  f"{res.get('solves')} solves" + (f", {pl.get('newton_iterations')} Newton iterations" if pl else "")
                  + f"; max displacement {res.get('max_displacement_before_cut_mm'):.6g} mm before the cut, "
                  f"{res.get('max_displacement_after_cut_mm'):.6g} mm after; peak von Mises "
                  f"{res.get('peak_von_mises_before_cut_mpa'):.6g} MPa before, {res.get('peak_von_mises_after_cut_mpa'):.6g} after"
                  + (f"; peak plastic strain {pl.get('peak_equivalent_plastic_strain'):.6g}" if pl else ""), flush=True)
    finally:
        c.close()
        shutil.rmtree(tmp, ignore_errors=True)
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)  # the server's processor time, all its threads, both builds
    out["server_cpu_s"] = ru.ru_utime + ru.ru_stime
    out["load_average"] = os.getloadavg()
    print(f"server processor time {out['server_cpu_s']:.1f} s (user and system, all threads); load average "
          f"{out['load_average'][0]:.1f} on {os.cpu_count()} logical processors")
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=1))
    if a.compare:
        ref = json.loads(Path(a.compare).read_text())
        fails = compared = 0
        worst, worst_key = 0.0, ""
        for mode, run in out["runs"].items():
            rn = (ref.get("runs", {}).get(mode) or {}).get("numbers") or {}
            for k, v in run["numbers"].items():
                if k.split(".")[-1] in TIMING_KEYS or k.startswith("solver.") or k not in rn:
                    continue
                r = rn[k]
                scale = max(abs(x) for kk, x in rn.items() if kk.split(".")[-1] == k.split(".")[-1]) or 1.0
                compared += 1
                if abs(v - r) > 1e-12 * scale and abs(v - r) / max(abs(r), 1e-300) > worst:
                    worst, worst_key = abs(v - r) / max(abs(r), 1e-300), f"{mode} {k}"
                if abs(v - r) > max(1e-6 * abs(r), 1e-12 * scale):
                    fails += 1
                    print(f"  FAIL: {mode} {k}: {v!r} against {r!r} (relative {abs(v - r) / max(abs(r), 1e-300):.2e})")
            if mode in ref.get("runs", {}):
                print(f"{mode}: {ref['runs'][mode]['wall_s']:.2f} s wall in the reference, {run['wall_s']:.2f} s now "
                      f"({ref['runs'][mode]['wall_s'] / max(run['wall_s'], 1e-9):.2f} times faster)")
        print(f"{'ALL NUMBERS AGREE' if not fails else 'NUMBERS DIFFER'}: {compared} compared within 1e-6 relative, {fails} differ; "
              f"the largest relative difference {worst:.2e}" + (f" ({worst_key})" if worst_key else ""))
        return 1 if fails else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
