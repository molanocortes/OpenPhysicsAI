#!/usr/bin/env python3
"""tetthermflow.py - transient thermal and thermomechanical analyses on the tetrahedral mesh, driven over MCP stdio.

GOALS.md G22 item 4 (docs/platform/README.md section 4): the curved hollow cylinder of tools/tetthermtest.c (criteria (a)
and (d)) through the operations an AI host uses: geometry_import of a faceted quarter tube (radii 80 and 87 mm, 6 mm,
1 degree facets), mesh_generate method tet order 2, selections on the curved surfaces, then
  * transient_thermal with convection inside (2400 W/(m^2 K), 2348 K) and outside (50 000 W/(m^2 K), 310 K), run in two
    steps of 1e5 s to the steady state: every inner-surface node within 0.5 K of the closed form 636.19 K (the C test's
    criterion (a), here on the mesher's mesh of the STL), a probe in the wall within 0.5 K of the radial profile there, the
    energy budget closed; the convection conditions report the curved faces' own area, within 0.5 % of the cylinder's;
  * thermomechanical with 200 degC inside, 50 degC outside, stress free at 20 degC, the cut planes and the bottom on
    frictionless supports and the top at the closed form's axial displacement: von Mises at every inner and outer surface
    node within 2 % of the closed form (Timoshenko and Goodier, generalized plane strain; there sigma_r = 0 and
    sigma_theta = sigma_z, so von Mises is |sigma_theta|). The 1 % criterion (d) itself is verified in tetthermtest on a
    structured mesh; this checks that the operations deliver it on the mesher's mesh;
  * results_probe and results_export (VTU of 10-node tetrahedra) accept the tetrahedral thermal results (and, added after
    the first run, results_render draws them);
  * conjugate heat transfer is refused on the tetrahedral mesh by name (it needs the voxel cells).
Criteria written 2026-10-08 before the first run. Added 2026-10-08 after tools/symmetryflow.py found two gaps where the
TET10 thermal path met the later branches (criteria written before these checks first ran):
  * steady_thermal on the same convection case: every inner-surface node within 0.5 K of the closed form (the steady
    job built its thermal model without the element type and failed on any tetrahedral mesh);
  * the probe's full stress tensor in the wall, turned to cylindrical components, within 2 % of the largest closed-form
    stress for sigma_r, sigma_theta and sigma_z (a thermomechanical run on TET10 stored von Mises but left the tensor zero).
  * docs/platform/README.md section 3 (f) (iii), a table on tetrahedral thermal faces: a heat flux tabulated along z on the
    bore (1e5 to 3e5 W/m^2 over the 6 mm), the outer film as before, steady: the applied integral of q dA equals the STL
    closed form within 0.5 %, and the energy budget closes.

Run from the repository root after `make am`:
    python3 tools/tetthermflow.py
"""
import json
import math
import shutil
import struct
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mcptest import Client  # noqa: E402

PASS = 0
FAIL = 0
A, B, L = 80.0, 87.0, 6.0  # mm


def check(cond, what):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print(f"  FAIL: {what}")


def call_ok(c, name, args, what=None):
    r = c.call(name, args)
    res = r.get("result", {})
    sc = res.get("structuredContent") or {}
    ok = res.get("isError") is False and sc.get("ok") is True
    check(ok, f"{what or name}: {json.dumps(sc.get('error'))[:600] if not ok else ''}")
    return sc.get("value", {}), r


def call_err(c, name, args):
    r = c.call(name, args)
    sc = (r.get("result", {}) or {}).get("structuredContent") or {}
    return sc.get("error") or {}


def quarter_tube_stl(path, n=90):
    """binary STL of a quarter tube a < r < b, 0 < theta < 90 degrees, 0 < z < L (mm), outward triangles"""
    def pt(r, i, z):
        th = 0.5 * math.pi * i / n
        c, s = (0.0, 1.0) if i == n else (math.cos(th), math.sin(th))
        if i == 0:
            c, s = 1.0, 0.0
        return (r * c, r * s, z)

    tris = []

    def tri(p0, p1, p2, out):
        u = [p1[k] - p0[k] for k in range(3)]
        v = [p2[k] - p0[k] for k in range(3)]
        nrm = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
        if sum(nrm[k] * out[k] for k in range(3)) < 0:
            p1, p2 = p2, p1
        tris.append((p0, p1, p2))

    def quad(p0, p1, p2, p3, out):
        tri(p0, p1, p2, out)
        tri(p0, p2, p3, out)

    for i in range(n):
        th = 0.5 * math.pi * (i + 0.5) / n
        radial = (math.cos(th), math.sin(th), 0.0)
        quad(pt(A, i, 0), pt(A, i + 1, 0), pt(A, i + 1, L), pt(A, i, L), (-radial[0], -radial[1], 0.0))
        quad(pt(B, i, 0), pt(B, i + 1, 0), pt(B, i + 1, L), pt(B, i, L), radial)
        quad(pt(A, i, 0), pt(B, i, 0), pt(B, i + 1, 0), pt(A, i + 1, 0), (0.0, 0.0, -1.0))
        quad(pt(A, i, L), pt(B, i, L), pt(B, i + 1, L), pt(A, i + 1, L), (0.0, 0.0, 1.0))
    quad(pt(A, 0, 0), pt(B, 0, 0), pt(B, 0, L), pt(A, 0, L), (0.0, -1.0, 0.0))
    quad(pt(A, n, 0), pt(B, n, 0), pt(B, n, L), pt(A, n, L), (-1.0, 0.0, 0.0))
    with open(path, "wb") as f:
        f.write(b"tetthermflow quarter tube".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for t in tris:
            f.write(struct.pack("<3f", 0, 0, 0))
            for p in t:
                f.write(struct.pack("<3f", *p))
            f.write(b"\0\0")


def wait_job(c, job_id, limit=6000):
    for _ in range(limit):
        v, _ = call_ok(c, "job_status", {"job_id": job_id}, "job_status")
        if v.get("state") in ("succeeded", "failed", "cancelled"):
            return v
        time.sleep(0.1)
    check(False, f"job {job_id} did not finish")
    return {}


def run(c, args, what):
    v, _ = call_ok(c, "analysis_run", args, what)
    if not v.get("job_id"):
        return {}, {}
    st = wait_job(c, v["job_id"])
    check(st.get("state") == "succeeded", f"{what}: state {st.get('state')} {json.dumps(st.get('error'))[:500]}")
    return v, st


def main():
    tmp = Path(tempfile.mkdtemp(prefix="openphysics-tet-flow"))
    try:
        return flow(tmp)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def flow(tmp):
    ws = tmp / "ws"
    stl = tmp / "tube.stl"
    quarter_tube_stl(stl)
    c = Client(["--embedded", "--workspace", str(ws), "--allow-read", str(tmp)])
    c.initialize()

    print("== a faceted quarter tube on a TET10 mesh")
    call_ok(c, "project_create", {"name": "tet_tube", "description": "quarter of a hollow cylinder, heat conduction and thermal stress on TET10"})
    call_ok(c, "geometry_import", {"path": str(stl), "units": "mm", "name": "tube"})
    # the footprint centre at (b/2, b/2) keeps the file's frame: the tube's axis on the build z axis
    call_ok(c, "geometry_place", {"body": "tube", "position": [B / 2, B / 2]})
    call_ok(c, "material_define", {"material": {
        "id": "tube_alloy", "name": "Verification alloy", "family": "metal", "status": "user_supplied",
        "provenance": "the constants of docs/platform/README.md section 2c and 4 (AlSi10Mg-like), for verification",
        "density_kg_m3": {"value": 2700}, "conductivity_w_per_mk": {"value": 110}, "specific_heat_j_per_kgk": {"value": 900},
        "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}, "expansion_1_per_k": {"value": 21e-6}}})
    call_ok(c, "material_assign", {"body": "tube", "material": "tube_alloy", "source": "user"})
    v, _ = call_ok(c, "mesh_generate", {"method": "tet", "surface_size": "2 mm", "order": 2})
    mesh = v.get("mesh", {})
    print(f"  mesh: {mesh.get('method')}, {mesh.get('elements')} elements, {mesh.get('nodes')} nodes")
    check(mesh.get("method") == "tet10", f"a TET10 mesh ({mesh.get('method')})")
    # the curved walls by the distance of their triangles' centroids from the axis at mid-height: the inner wall's lie at
    # 80.006 mm, the outer wall's at 87.006 mm, every other triangle's between 82.3 and 84.8 mm
    centre = [0.0, 0.0, L / 2]
    sel = {
        "inner": {"sphere": {"center": centre, "radius": 80.5}},
        "outer": {"not": {"sphere": {"center": centre, "radius": 86.5}}},
        "cut_x": {"plane": {"axis": "x", "at": "min"}},
        "cut_y": {"plane": {"axis": "y", "at": "min"}},
        "bottom": {"plane": {"axis": "z", "at": "min"}},
        "top": {"plane": {"axis": "z", "at": "max"}},
    }
    for name, q in sel.items():
        v, _ = call_ok(c, "selection_create", {"name": name, "query": q, "body": "tube", "mode": "triangle", "source": "user"}, f"selection {name}")
        print(f"  selection {name}: {v.get('triangles', v.get('selection', {}).get('triangles'))} triangles, {v.get('area_mm2', v.get('selection', {}).get('area_mm2'))} mm2")

    print("== convection inside and outside, run to the steady state")
    T1, H1, T2, H2, K = 2348.0, 2400.0, 310.0, 50000.0, 110.0
    call_ok(c, "boundary_apply", {"name": "hot_gas", "kind": "convection", "selection": "inner",
                                  "convection": {"coefficient": H1, "ambient": f"{T1 - 273.15} degC"}, "source": "user"})
    call_ok(c, "boundary_apply", {"name": "coolant", "kind": "convection", "selection": "outer",
                                  "convection": {"coefficient": H2, "ambient": f"{T2 - 273.15} degC"}, "source": "user"})
    a, b = A * 1e-3, B * 1e-3
    qp = (T1 - T2) / (1 / (H1 * 2 * math.pi * a) + math.log(b / a) / (2 * math.pi * K) + 1 / (H2 * 2 * math.pi * b))
    t_inner = T1 - qp / (H1 * 2 * math.pi * a)
    args = {"analysis": "transient_thermal", "end_time": "200000 s", "time_step": "100000 s", "initial_temperature": "300 degC"}
    v, _ = call_ok(c, "setup_validate", args)
    model = v.get("model", {})
    check(v.get("ready") is True and model.get("element") == "tet10", f"the thermal setup validates on TET10 ({model.get('element')}, {v.get('errors')})")
    areas = {cnd.get("name"): cnd.get("mesh_area_mm2") for cnd in model.get("thermal_conditions", [])}
    exact_in, exact_out = 0.5 * math.pi * A * L, 0.5 * math.pi * B * L
    ein = abs(areas.get("hot_gas", 0) - exact_in) / exact_in
    eout = abs(areas.get("coolant", 0) - exact_out) / exact_out
    print(f"  convection areas on the curved faces: {areas.get('hot_gas')} mm2 ({ein:.1e}), {areas.get('coolant')} mm2 ({eout:.1e})")
    check(ein <= 5e-3 and eout <= 5e-3, f"the conditions carry the curved faces' area ({ein:.2e}, {eout:.2e})")
    r1, s1 = run(c, args, "transient_thermal on TET10")
    sm = s1.get("summary", {})
    check(sm.get("assessment", {}).get("conservation", {}).get("passed") is True, f"the energy budget closes ({sm.get('energy', {}).get('closure_error')})")
    q, _ = call_ok(c, "results_query", {"job_id": r1.get("job_id", ""), "quantity": "temperature", "selection": "inner"})
    st = q.get("statistics", {})
    lo, hi = st.get("min", 0) + 273.15, st.get("max", 0) + 273.15
    print(f"  inner surface {q.get('count')} nodes: {lo:.4f} .. {hi:.4f} K against {t_inner:.4f} K")
    check(abs(lo - t_inner) <= 0.5 and abs(hi - t_inner) <= 0.5, f"every inner-surface node within 0.5 K of {t_inner:.2f} K ({lo:.3f}, {hi:.3f})")
    rp = 83.5
    th = math.radians(45)
    p, _ = call_ok(c, "results_probe", {"job_id": r1.get("job_id", ""), "points_mm": [[rp * math.cos(th), rp * math.sin(th), 3.0]]})
    pr = (p.get("probes") or [{}])[0]
    t_exact = t_inner - qp * math.log(rp * 1e-3 / a) / (2 * math.pi * K)
    tp = pr.get("temperature_c", -1e9) + 273.15
    print(f"  probe at r = {rp} mm: {tp:.4f} K against {t_exact:.4f} K (element {pr.get('element')})")
    check(pr.get("inside") is True and abs(tp - t_exact) <= 0.5, f"probe in the wall within 0.5 K ({tp:.3f} K, {t_exact:.3f} K)")
    rs, ss = run(c, {"analysis": "steady_thermal"}, "steady_thermal on TET10")
    q, _ = call_ok(c, "results_query", {"job_id": rs.get("job_id", ""), "quantity": "temperature", "selection": "inner"})
    st = q.get("statistics", {})
    lo, hi = st.get("min", 0) + 273.15, st.get("max", 0) + 273.15
    print(f"  steady_thermal: inner surface {lo:.4f} .. {hi:.4f} K against {t_inner:.4f} K")
    check(abs(lo - t_inner) <= 0.5 and abs(hi - t_inner) <= 0.5, f"steady_thermal on TET10: every inner-surface node within 0.5 K ({lo:.3f}, {hi:.3f})")
    call_ok(c, "boundary_remove", {"name": "hot_gas"})
    ftab = {"table": {"along": {"axis": "z", "frame": "body"}, "at_mm": [0, L], "values": [1e5, 3e5]}, "unit": "W/m^2"}
    call_ok(c, "boundary_apply", {"name": "bore_flux", "kind": "heat_flux", "selection": "inner", "heat_flux": ftab, "source": "user"},
            "a heat flux tabulated along z on TET10")
    rf, sf = run(c, {"analysis": "steady_thermal"}, "steady_thermal with a tabulated flux on TET10")
    cond = next((x for x in sf.get("summary", {}).get("model", {}).get("thermal_conditions", []) if x.get("name") == "bore_flux"), {})
    tb = cond.get("tabulated", {}).get("integral_q_dA_w", {})
    ap, cf = tb.get("applied", float("nan")), tb.get("stl_closed_form", float("nan"))
    print(f"  tabulated flux on the bore: applied {ap:.6f} W, STL closed form {cf:.6f} W ({tb.get('relative_difference', float('nan')):.2e})")
    check(abs(ap - cf) <= 5e-3 * abs(cf), f"the tabulated flux applies the STL integral within 0.5 % ({ap}, {cf})")
    bal = sf.get("summary", {}).get("energy_balance_w", {})
    imb = bal.get("relative_imbalance", float("nan"))
    check(abs(imb) <= 1e-8, f"the steady energy budget closes with the tabulated flux ({imb})")
    call_ok(c, "boundary_remove", {"name": "bore_flux"})
    call_ok(c, "boundary_apply", {"name": "hot_gas", "kind": "convection", "selection": "inner",
                                  "convection": {"coefficient": H1, "ambient": f"{T1 - 273.15} degC"}, "source": "user"})
    v, _ = call_ok(c, "results_render", {"job_id": r1.get("job_id", ""), "quantity": "temperature"}, "results_render on TET10")
    check(abs(v.get("max_value", 0) - (t_inner - 273.15)) <= 0.5, f"the drawn maximum is the inner wall's temperature ({v.get('max_value')})")
    v, _ = call_ok(c, "results_export", {"job_id": r1.get("job_id", ""), "formats": ["vtu"]})
    files = v.get("files", [])
    vtu = Path(files[0]["path"]).parent / "time_0000.vtu" if files else None
    head = vtu.read_bytes()[:4000].decode("latin-1") if vtu and vtu.exists() else ""
    check(bool(files) and files[0].get("files_written", 0) >= 2 and "NumberOfCells" in head, f"the VTU series exports ({files[:1]})")

    print("== thermal stress: 200 degC inside, 50 degC outside, free ends")
    for name in ("hot_gas", "coolant"):
        call_ok(c, "boundary_remove", {"name": name})
    call_ok(c, "boundary_apply", {"name": "hot_wall", "kind": "temperature", "selection": "inner", "temperature": "200 degC", "source": "user"})
    call_ok(c, "boundary_apply", {"name": "cold_wall", "kind": "temperature", "selection": "outer", "temperature": "50 degC", "source": "user"})
    for name in ("cut_x", "cut_y", "bottom"):
        call_ok(c, "boundary_apply", {"name": f"{name}_slide", "kind": "frictionless_support", "selection": name, "source": "user"})
    Ta, Tb, Tref, E, nu, alpha = 473.15, 323.15, 293.15, 70e9, 0.33, 21e-6
    Bc = (Tb - Ta) / math.log(b / a)

    def I(r):
        return (Ta - Tref) * (r * r - a * a) / 2 + Bc * (r * r * math.log(r / a) / 2 - (r * r - a * a) / 4)

    eps_z = 2 * alpha * I(b) / (b * b - a * a)
    Ep = E * alpha / (1 - nu)

    def sigma_theta(r):
        dT = Ta + (Tb - Ta) * math.log(r / a) / math.log(b / a) - Tref
        return Ep / (r * r) * ((r * r + a * a) / (b * b - a * a) * I(b) + I(r)) - Ep * dT

    call_ok(c, "boundary_apply", {"name": "top_axial", "kind": "displacement", "selection": "top", "displacement": {"z": f"{eps_z * L} mm"},
                                  "source": "user"})
    r2, s2 = run(c, {"analysis": "thermomechanical", "end_time": "200000 s", "time_step": "100000 s", "initial_temperature": "125 degC",
                     "stress_free_temperature": "20 degC", "solver": "iterative"}, "thermomechanical on TET10")
    # the iterative (two-level) structural solver: on the shared laptop the job took 166 s with the direct factor (three
    # stored frames, three factorisations of this 51 000-equation TET10 model) and 11 s with it, for the same stresses
    for side, r in (("inner", a), ("outer", b)):
        q, _ = call_ok(c, "results_query", {"job_id": r2.get("job_id", ""), "quantity": "von_mises", "selection": side})
        st = q.get("statistics", {})
        ref = abs(sigma_theta(r)) * 1e-6
        e1, e2 = abs(st.get("min", 0) - ref) / ref, abs(st.get("max", 0) - ref) / ref
        print(f"  {side} surface {q.get('count')} nodes: von Mises {st.get('min', 0):.3f} .. {st.get('max', 0):.3f} MPa against {ref:.3f} MPa "
              f"({100 * max(e1, e2):.2f} %)")
        check(max(e1, e2) <= 0.02, f"{side} surface von Mises within 2 % of the closed form ({100 * max(e1, e2):.2f} %)")
    p, _ = call_ok(c, "results_probe", {"job_id": r2.get("job_id", ""), "points_mm": [[rp * math.cos(th), rp * math.sin(th), 3.0]]})
    pr = (p.get("probes") or [{}])[0]
    check(pr.get("inside") is True and "displacement_mm" in pr and "von_mises_mpa" in pr, f"the probe reads displacement and stress ({json.dumps(pr)[:300]})")
    sg = pr.get("stress_mpa_interpolated_nodal_average") or {}
    cs, sn = math.cos(th), math.sin(th)
    srr = cs * cs * sg.get("xx", 0) + sn * sn * sg.get("yy", 0) + 2 * sn * cs * sg.get("xy", 0)
    stt = sn * sn * sg.get("xx", 0) + cs * cs * sg.get("yy", 0) - 2 * sn * cs * sg.get("xy", 0)
    rr = rp * 1e-3
    dTp = Ta + (Tb - Ta) * math.log(rr / a) / math.log(b / a) - Tref
    s_r = Ep / (rr * rr) * ((rr * rr - a * a) / (b * b - a * a) * I(b) - I(rr)) * 1e-6
    s_t = sigma_theta(rr) * 1e-6
    ex = (s_r, s_t, E * (eps_z - alpha * dTp) * 1e-6 + nu * (s_r + s_t))  # sigma_z with the axial strain held at eps_z
    smax = max(abs(sigma_theta(a)), abs(sigma_theta(b))) * 1e-6
    errs = [abs(g - w) / smax for g, w in ((srr, ex[0]), (stt, ex[1]), (sg.get("zz", 0), ex[2]))]
    print(f"  probe tensor at r = {rp} mm: sigma_r {srr:.3f} ({ex[0]:.3f}), sigma_theta {stt:.3f} ({ex[1]:.3f}), sigma_z {sg.get('zz', 0):.3f} "
          f"({ex[2]:.3f}) MPa")
    check(bool(sg) and max(errs) <= 0.02, f"the probe's stress tensor matches the closed form within {100 * max(errs):.2f} % of the largest stress")
    notes = " ".join(s2.get("summary", {}).get("interpretation", []))
    check("every quadrature point" in notes, "the summary says where the thermal strain is taken")

    print("== what stays on the voxel mesh is refused by name")
    e = call_err(c, "analysis_run", {"analysis": "conjugate_heat_transfer", "end_time": "1 s", "time_step": "0.1 s",
                                     "flow": {"fluid_body": "tube", "inlet_velocity": "0.1 m/s"}})
    check("voxel" in e.get("message", ""), f"conjugate heat transfer is refused on the tetrahedral mesh ({e.get('message', '')[:200]})")
    c.close()
    print(f"\n{'TETRAHEDRAL THERMAL FLOW TESTS FAILED' if FAIL else 'ALL TETRAHEDRAL THERMAL FLOW TESTS PASSED'}: {PASS} passed, {FAIL} failed")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
