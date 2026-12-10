#!/usr/bin/env python3
"""resultsflow.py - results that last, selections made after a run, full stress tensors from probes, many points and
NumPy exports (GOALS.md G22 item 4), driven over MCP stdio by a scripted client exactly as an AI host would drive it.

The criteria, from docs/platform/README.md section 4, were written before the first run:

  1 Jobs survive sessions. One openphysics-mcp --embedded process runs a small static_structural, a transient_thermal and a
    thermomechanical job, records job_list, results_query, results_probe and results_export and exits; a second process
    on the same workspace lists the same job ids with the same states and spec hashes and returns identical values
    (exact equality) from all three operations (the exports as files with the same SHA-256). Damaged and partial run
    directories are listed as unreadable with the reason, a query of one fails cleanly and the server answers the next
    call; a job running in another process is listed as running, never as finished, and its results are refused until
    it ends.
  2 Selections made after a run. A selection created after the run, identical to one recorded with the run, gives
    identical statistics (exact) in results_query (static and transient) and in results_quantities. When the project's
    mesh is another one it is refused as STALE_REFERENCE; in a session that has not generated the mesh, as
    PRECONDITION_FAILED; with no project open, as NOT_FOUND.
  3 Full tensors. A fully held block under a uniform temperature rise dT in a thermomechanical run (E 200 GPa, nu 0.3,
    alpha 1.2e-5 /K, dT = 100 K, a material defined here) gives sigma_xx = sigma_yy = sigma_zz = -E alpha dT / (1 - 2 nu)
    = -600 MPa and zero shear (below 1e-6 of 600 MPa) within 1e-6 relative at interior probe points, at the stored time
    and in the history, with von Mises and Tresca zero to the same tolerance.
  4 Many points. 10 000 random points (some outside the part) give values identical to the same points probed 64 at a
    time: the inline values exactly equal, and the files written per call bitwise identical to the one file but for the
    row index; the same for a thermomechanical run with its history. 100 001 points are refused.
    (100 000 points on about 200 000 elements in under 10 s is checked by tools/resultstest.c, R5.)
  5 Arrays out. results_export npz: numpy.load(path, allow_pickle=False) reads it, zipfile.testzip() returns None, and
    the peak von Mises, the peak displacement and results_probe values at nodes recomputed from the arrays equal the job's
    own within 1e-12 relative (static and thermomechanical, at every stored time).

This is a protocol-level test with a scripted client, NOT a test with a real AI model; see docs/mcp-clients.md.
Run from the repository root after `make openphysics-mcp`:
    python3 tools/resultsflow.py
"""
import json
import math
import shutil
import sys
import tempfile
import time
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mcptest import MCP, Client, box_stl  # noqa: E402

try:
    import numpy as np
except ImportError:  # the NumPy checks need NumPy; nothing else does
    np = None

PASS = 0
FAIL = 0


def check(cond, what):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print(f"  FAIL: {what}")


def call(c, name, args):
    r = c.call(name, args)
    sc = (r.get("result", {}) or {}).get("structuredContent") or {}
    return sc


def call_ok(c, name, args, what=None):
    sc = call(c, name, args)
    ok = sc.get("ok") is True
    check(ok, f"{what or name}: {json.dumps(sc.get('error'))[:500] if not ok else ''}")
    return sc.get("value", {}) if ok else {}


def call_err(c, name, args):
    sc = call(c, name, args)
    return sc.get("error") or {}


def wait_job(c, job_id, limit=600):
    for _ in range(limit):
        v = call_ok(c, "job_status", {"job_id": job_id, "wait_seconds": 10}, "job_status")
        if v.get("state") in ("succeeded", "failed", "cancelled", "paused"):
            return v
    check(False, f"job {job_id} did not finish")
    return {}


def run_job(c, args, what):
    v = call_ok(c, "analysis_run", args, what)
    st = wait_job(c, v.get("job_id", "")) if v.get("job_id") else {}
    check(st.get("state") == "succeeded", f"{what} succeeded: {json.dumps(st.get('error'))[:300]}")
    return v.get("job_id", "")


MATERIAL = {"id": "rf_steel", "name": "Results-flow steel", "family": "metal", "status": "user_supplied",
            "provenance": "constants chosen for this test so that closed forms apply (resultsflow.py)",
            "density_kg_m3": {"value": 7800.0}, "conductivity_w_per_mk": {"value": 20.0},
            "specific_heat_j_per_kgk": {"value": 500.0}, "youngs_modulus_pa": {"value": 200e9},
            "poisson_ratio": {"value": 0.3}, "expansion_1_per_k": {"value": 1.2e-5}}
E, NU, ALPHA, DT = 200e9, 0.3, 1.2e-5, 100.0
SIGMA_H = -E * ALPHA * DT / (1 - 2 * NU) * 1e-6  # MPa: -600

FACES = [{"plane": {"axis": a, "at": w}} for a in ("x", "y", "z") for w in ("min", "max")]


def strip_paths(export):
    """an export reply without what depends on the directory it was written to"""
    return sorted((f.get("format"), f.get("bytes"), f.get("sha256"), Path(f.get("path", "")).name) for f in export.get("files", []))


def vm_of(s):
    return np.sqrt(0.5 * ((s[..., 0] - s[..., 1]) ** 2 + (s[..., 1] - s[..., 2]) ** 2 + (s[..., 2] - s[..., 0]) ** 2)
                   + 3 * (s[..., 3] ** 2 + s[..., 4] ** 2 + s[..., 5] ** 2))


def rel(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def probe_rows_equal(rows_a, rows_b):
    """bitwise equality of two float64 row blocks, column 0 (the row's point index within its call) aside"""
    return rows_a.shape == rows_b.shape and rows_a[:, 1:].tobytes() == rows_b[:, 1:].tobytes()


def main():
    if not MCP.exists():
        print("openphysics-mcp not built (run: make openphysics-mcp)")
        return 2
    t_start = time.time()
    tmp = Path(tempfile.mkdtemp(prefix="openphysics-results-flow-", dir="/tmp"))
    ws = tmp / "ws"
    part = tmp / "block.stl"
    cube = tmp / "cube.stl"
    box_stl(part, 20.0, 10.0, 10.0)
    box_stl(cube, 10.0, 10.0, 10.0)
    common = ["--embedded", "--workspace", str(ws), "--allow-read", str(tmp), "--allow-write", str(tmp)]

    print("== session 1: a static, a transient thermal and a thermomechanical job")
    c1 = Client(common)
    c1.initialize()
    call_ok(c1, "project_create", {"name": "rf_block"})
    call_ok(c1, "geometry_import", {"path": str(part), "units": "mm", "name": "block"})
    call_ok(c1, "material_define", {"material": MATERIAL})
    call_ok(c1, "material_assign", {"body": "block", "material": "rf_steel", "source": "user"})
    call_ok(c1, "mesh_generate", {"element_size": "2.5 mm"})
    call_ok(c1, "selection_create", {"name": "left", "query": {"plane": {"axis": "x", "at": "min"}}, "body": "block"})
    call_ok(c1, "selection_create", {"name": "right", "query": {"plane": {"axis": "x", "at": "max"}}, "body": "block"})
    call_ok(c1, "boundary_apply", {"name": "held", "kind": "fixed", "selection": "left", "source": "user"})
    call_ok(c1, "boundary_apply", {"name": "pull", "kind": "force", "selection": "right", "force": ["100 N", "20 N", "-30 N"], "source": "user"})
    call_ok(c1, "boundary_apply", {"name": "hot", "kind": "temperature", "selection": "left", "temperature": "100 degC", "source": "user"})
    call_ok(c1, "boundary_apply", {"name": "cooled", "kind": "convection", "selection": "right",
                                   "convection": {"coefficient": 50, "ambient": "20 degC"}, "source": "user"})
    S = run_job(c1, {"analysis": "static_structural"}, "static job")
    T = run_job(c1, {"analysis": "transient_thermal", "end_time": "200 s", "time_step": "20 s", "initial_temperature": "20 degC",
                     "output_every": 2}, "transient thermal job")
    M = run_job(c1, {"analysis": "thermomechanical", "end_time": "200 s", "time_step": "20 s", "initial_temperature": "20 degC",
                     "stress_free_temperature": "20 degC", "output_every": 2}, "thermomechanical job")

    print("== 2 selections made after the run")
    call_ok(c1, "selection_create", {"name": "right_late", "query": {"plane": {"axis": "x", "at": "max"}}, "body": "block"})
    call_ok(c1, "project_save", {})  # session 2 reopens the project with its later selection
    for job, q in ((S, {"quantity": "von_mises"}), (S, {"quantity": "displacement", "component": "x"}),
                   (S, {"quantity": "stress", "component": "xy", "value_kind": "gauss_point"}),
                   (T, {"quantity": "temperature", "history": True}), (M, {"quantity": "von_mises", "time_index": 2})):
        a = call_ok(c1, "results_query", dict(q, job_id=job, selection="right"), f"query {job} on the recorded selection")
        b = call_ok(c1, "results_query", dict(q, job_id=job, selection="right_late"), f"query {job} on the selection made after the run")
        check(a.get("statistics") is not None and a.get("statistics") == b.get("statistics") and a.get("count") == b.get("count")
              and a.get("history") == b.get("history"),
              f"{q.get('quantity')} of {job}: identical statistics for the recorded and the later selection")
        check("after the run" in json.dumps(b), f"the later selection says it was mapped after the run ({b.get('scope') or b.get('selection_source')})")
    qa = call_ok(c1, "results_quantities", {"job_id": S, "regions": [{"selection": "right", "direction": "+x"},
                                                                     {"selection": "right_late", "direction": "+x"}]}, "results_quantities")
    ra, rb = (qa.get("regions") or [{}, {}])[:2]
    keys = ("mesh_faces", "area_mm2", "centroid_mm", "mean_displacement_mm", "mean_along_direction_mm", "min_along_direction_mm",
            "max_along_direction_mm")
    check(all(k in ra and ra.get(k) == rb.get(k) for k in keys), f"results_quantities: identical region values ({json.dumps(rb)[:200]})")

    print("== 4 many points: 10 000 at once and 64 at a time")
    rng = np.random.default_rng(20261008) if np else None
    if np:
        pts = np.column_stack([rng.uniform(-11.5, 11.5, 10000), rng.uniform(-6, 6, 10000), rng.uniform(-1, 11, 10000)])
        np.save(tmp / "pts.npy", pts)
        one = call_ok(c1, "results_probe", {"job_id": S, "points_file": str(tmp / "pts.npy"), "output_file": str(tmp / "static_all.npy")},
                      "10 000 points from a .npy file")
        check(one.get("points") == 10000 and 0 < one.get("inside", 0) < 10000, f"10 000 points, some outside ({one.get('inside')} inside)")
        cols = [cc["name"] for cc in one.get("output", {}).get("columns", [])]
        allrows = np.load(tmp / "static_all.npy", allow_pickle=False)
        check(allrows.shape == (10000, len(cols)), f"the output holds one row per point ({allrows.shape})")
        inline_equal, file_equal, compared, files_compared = True, True, 0, 0
        for b0 in range(0, 10000, 64):
            chunk = pts[b0:b0 + 64].tolist()
            v = call(c1, "results_probe", {"job_id": S, "points_mm": chunk}).get("value", {})
            for k, pr in enumerate(v.get("probes", [])):
                compared += 1
                row = allrows[b0 + k]
                col = {n: row[i] for i, n in enumerate(cols)}
                same = pr.get("inside") == (col["inside"] == 1) and pr.get("point_mm") == [col["x_mm"], col["y_mm"], col["z_mm"]]
                if pr.get("inside"):
                    d, s = pr["displacement_mm"], pr["stress_mpa_interpolated_nodal_average"]
                    same = same and pr["element"] == col["element"] and [d["x"], d["y"], d["z"], d["magnitude"]] == [
                        col["ux_mm"], col["uy_mm"], col["uz_mm"], col["u_mm"]]
                    same = same and [s[c] for c in ("xx", "yy", "zz", "xy", "yz", "zx")] == [col[c] for c in (
                        "sxx_mpa", "syy_mpa", "szz_mpa", "sxy_mpa", "syz_mpa", "szx_mpa")]
                    same = same and pr["principal_stress_mpa"] == [col["s1_mpa"], col["s2_mpa"], col["s3_mpa"]]
                    same = same and sum(pr["principal_directions"], []) == [col[f"d{i}_{a}"] for i in (1, 2, 3) for a in "xyz"]
                    same = same and pr["von_mises_mpa"] == col["von_mises_mpa"] and pr["tresca_mpa"] == col["tresca_mpa"]
                    gp = pr["element_gauss_point_von_mises_mpa"]
                    same = same and [gp["min"], gp["max"]] == [col["element_gp_von_mises_min_mpa"], col["element_gp_von_mises_max_mpa"]]
                else:
                    same = same and pr.get("nearest_node") == col["nearest_node"] and pr.get("distance_mm") == col["distance_mm"]
                inline_equal = inline_equal and same
            if b0 % 1280 == 0:  # every 20th batch also as a file
                fv = call_ok(c1, "results_probe", {"job_id": S, "points_mm": chunk, "output_file": str(tmp / "chunk.npy")}, "a batch to a file")
                part_rows = np.load(tmp / "chunk.npy", allow_pickle=False)
                file_equal = file_equal and fv.get("points") == len(chunk) and probe_rows_equal(part_rows, allrows[b0:b0 + len(chunk)])
                files_compared += 1
        check(inline_equal and compared == 10000, f"every value of the 157 inline batches of 64 equals the one 10 000-point file exactly ({compared} points)")
        check(file_equal and files_compared == 8, f"the batches written as files are bitwise identical to the rows of the one file ({files_compared} files)")
        print(f"  10 000 points ({one.get('inside')} inside) in one call and in 157 calls of 64: identical")
        # a thermomechanical run with its history: 2000 points to a file against 64 at a time inline
        pts2 = pts[:2000]
        np.savetxt(tmp / "pts.csv", pts2, delimiter=",", header="x_mm,y_mm,z_mm", comments="", fmt="%.17g")
        hv = call_ok(c1, "results_probe", {"job_id": M, "points_file": str(tmp / "pts.csv"), "history": True}, "2000 points with history from a CSV")
        out = hv.get("output", {})
        check(out.get("path", "").endswith(".npy") and "probes" in out.get("path", ""), f"an output too large for inline goes next to the run ({out.get('path')})")
        hcols = [cc["name"] for cc in out.get("columns", [])]
        hrows = np.load(out["path"], allow_pickle=False) if out.get("path") else np.zeros((0, 0))
        hist_equal, hist_rows = hrows.shape[0] > 0, 0
        for b0 in range(0, 2000, 64):
            v = call(c1, "results_probe", {"job_id": M, "points_mm": pts2[b0:b0 + 64].tolist(), "history": True}).get("value", {})
            for k, pr in enumerate(v.get("probes", [])):
                if not pr.get("inside"):
                    continue
                hist = pr.get("history", [])
                block = hrows[hrows[:, 0] == b0 + k]
                col = {n: i for i, n in enumerate(hcols)}
                hist_equal = hist_equal and len(hist) == len(block) > 1
                for t, hr in enumerate(hist):
                    hist_rows += 1
                    r = block[t]
                    s = hr["stress_mpa_interpolated_nodal_average"]
                    hist_equal = hist_equal and hr["time_s"] == r[col["time_s"]] and hr["temperature_c"] == r[col["temperature_c"]]
                    hist_equal = hist_equal and [s[c] for c in ("xx", "yy", "zz", "xy", "yz", "zx")] == [r[col[c]] for c in (
                        "sxx_mpa", "syy_mpa", "szz_mpa", "sxy_mpa", "syz_mpa", "szx_mpa")]
                    hist_equal = hist_equal and hr["von_mises_mpa"] == r[col["von_mises_mpa"]] and hr["displacement_mm"]["z"] == r[col["uz_mm"]]
        check(hist_equal and hist_rows > 1000, f"thermomechanical history: the file equals 64-point inline calls exactly ({hist_rows} point-times compared)")
        e = call_err(c1, "results_probe", {"job_id": S, "points_mm": [[0, 0, 5]] * 100001})
        check(e.get("code") in ("INVALID_PARAMS", "RESOURCE_LIMIT"), f"100 001 points are refused ({e.get('code')})")
    else:
        print("  NOT RUN: numpy is not installed (criteria 4 and 5 need it)")

    print("== 5 arrays out: results_export npz")
    for job, kind in ((S, "static"), (M, "thermomechanical")):
        ex = call_ok(c1, "results_export", {"job_id": job, "formats": ["npz"], "directory": str(tmp / f"npz_{kind}")}, f"npz export of the {kind} job")
        path = (ex.get("files") or [{}])[0].get("path")
        if not np or not path:
            continue
        check(zipfile.ZipFile(path).testzip() is None, f"{kind}: zipfile.testzip() finds no error")
        z = np.load(path, allow_pickle=False)
        meta = json.loads(z["metadata"].tobytes())
        check(set(a["name"] for a in meta["arrays"]) == set(z.files) - {"metadata"}, f"{kind}: the metadata names every array ({len(z.files)})")
        xyz = z["nodes_xyz_m"]
        if kind == "static":
            s = z["stress_nodal_average_pa"]
            q = call_ok(c1, "results_query", {"job_id": S, "quantity": "von_mises"})
            check(rel(vm_of(s).max() * 1e-6, q["statistics"]["max"]) <= 1e-12, f"static: peak nodal von Mises from the arrays {vm_of(s).max() * 1e-6} MPa")
            q = call_ok(c1, "results_query", {"job_id": S, "quantity": "von_mises", "value_kind": "gauss_point"})
            check(rel(vm_of(z["stress_gauss_point_pa"]).max() * 1e-6, q["statistics"]["max"]) <= 1e-12, "static: peak Gauss-point von Mises from the arrays")
            q = call_ok(c1, "results_query", {"job_id": S, "quantity": "displacement"})
            umag = np.sqrt((z["displacement_m"] ** 2).sum(axis=1))
            check(rel(umag.max() * 1e3, q["statistics"]["max"]) <= 1e-12, f"static: peak displacement from the arrays {umag.max() * 1e3} mm")
            nodes = [0, len(xyz) // 3, len(xyz) // 2, len(xyz) - 1]
            pv = call_ok(c1, "results_probe", {"job_id": S, "points_mm": (xyz[nodes] * 1e3).tolist()}, "probe at nodes")
            worst = 0
            for k, nd in enumerate(nodes):
                pr = pv["probes"][k]
                d, st = pr["displacement_mm"], pr["stress_mpa_interpolated_nodal_average"]
                u = z["displacement_m"][nd] * 1e3
                sg = z["stress_nodal_average_pa"][nd] * 1e-6
                scale_u, scale_s = np.abs(z["displacement_m"]).max() * 1e3, np.abs(z["stress_nodal_average_pa"]).max() * 1e-6
                worst = max(worst, max(abs(d[a] - u[i]) / scale_u for i, a in enumerate("xyz")),
                            max(abs(st[c] - sg[i]) / scale_s for i, c in enumerate(("xx", "yy", "zz", "xy", "yz", "zx"))))
            check(worst <= 1e-12, f"static: probe values at nodes equal the arrays ({worst:.2e} of the largest value)")
            check(len(z["boundary_face_element"]) == len(z["boundary_face_stl_triangle"]) and (z["boundary_face_stl_triangle"] >= 0).all(),
                  "static: every boundary face of the block names its STL triangle")
            check("selection_faces__right" in z.files and len(z["selection_faces__right"]) == 16, "static: the recorded selections are exported with their faces")
        else:
            times = z["times_s"]
            ok_vm, ok_u, worst = True, True, 0
            for t in range(len(times)):
                q = call_ok(c1, "results_query", {"job_id": M, "quantity": "von_mises", "time_index": t})
                ok_vm = ok_vm and rel(vm_of(z["stress_nodal_average_pa"][t]).max() * 1e-6, q["statistics"]["max"]) <= 1e-12
                q = call_ok(c1, "results_query", {"job_id": M, "quantity": "displacement", "time_index": t})
                ok_u = ok_u and rel(np.sqrt((z["displacement_m"][t] ** 2).sum(axis=1)).max() * 1e3, q["statistics"]["max"]) <= 1e-12
            check(ok_vm and ok_u, f"thermomechanical: peak von Mises and displacement at all {len(times)} stored times from the arrays")
            nodes = [1, len(xyz) // 2, len(xyz) - 2]
            pv = call_ok(c1, "results_probe", {"job_id": M, "points_mm": (xyz[nodes] * 1e3).tolist(), "history": True}, "probe at nodes with history")
            for k, nd in enumerate(nodes):
                for t, hr in enumerate(pv["probes"][k].get("history", [])):
                    worst = max(worst, abs(hr["temperature_c"] - (z["temperature_k"][t][nd] - 273.15)) / max(1, abs(z["temperature_k"][t]).max()))
                    sg = z["stress_nodal_average_pa"][t][nd] * 1e-6
                    scale = max(np.abs(z["stress_nodal_average_pa"][t]).max() * 1e-6, 1e-300)
                    worst = max(worst, max(abs(hr["stress_mpa_interpolated_nodal_average"][c] - sg[i]) / scale
                                           for i, c in enumerate(("xx", "yy", "zz", "xy", "yz", "zx"))))
            check(worst <= 1e-12, f"thermomechanical: probe histories at nodes equal the arrays ({worst:.2e})")

    print("== 1 record what session 1 answers")
    rec = {}
    jl = call_ok(c1, "job_list", {"limit": 100})
    rec["list"] = {j["job_id"]: (j.get("state"), j.get("spec_hash"), j.get("kind")) for j in jl.get("jobs", [])}
    check(all(rec["list"].get(j, (None,))[0] == "succeeded" and rec["list"][j][1] for j in (S, T, M)), "session 1 lists the three jobs with spec hashes")
    queries = [(S, {"quantity": "von_mises"}), (S, {"quantity": "von_mises", "selection": "right"}),
               (S, {"quantity": "principal_stress", "value_kind": "gauss_point", "top": 3}),
               (T, {"quantity": "temperature", "history": True}), (T, {"quantity": "temperature", "selection": "left", "time_index": 1}),
               (M, {"quantity": "von_mises", "history": True}), (M, {"quantity": "displacement", "component": "z", "time_s": 100})]
    probes = [(S, {"points_mm": [[0, 0, 5], [5.1, -2.2, 7.7], [9.9, 4.9, 0.1], [50, 50, 50]]}),
              (T, {"points_mm": [[-3, 1, 2], [7, -4, 9]], "history": True}),
              (M, {"points_mm": [[-3, 1, 2], [7, -4, 9], [40, 0, 0]], "history": True, "time_index": 3})]
    rec["queries"] = [call_ok(c1, "results_query", dict(q, job_id=j), f"session 1 query of {j}") for j, q in queries]
    rec["probes"] = [call_ok(c1, "results_probe", dict(q, job_id=j), f"session 1 probe of {j}") for j, q in probes]
    exports = [(S, ["vtu", "csv", "summary", "npz"]), (T, ["vtu", "csv", "summary", "npz"]), (M, ["npz", "summary"])]
    rec["exports"] = [strip_paths(call_ok(c1, "results_export", {"job_id": j, "formats": f, "directory": str(tmp / "exp1" / j)})) for j, f in exports]
    rec["status"] = {j: call_ok(c1, "job_status", {"job_id": j}).get("summary") for j in (S, T, M)}
    quantities = {"job_id": S, "regions": [{"selection": "right", "direction": "+x"}], "about": [0, 0, 5]}
    rec["quantities"] = call_ok(c1, "results_quantities", quantities, "session 1 results_quantities")

    print("== 3 the fully held block under a uniform temperature rise")
    call_ok(c1, "project_create", {"name": "rf_hydro"})
    call_ok(c1, "geometry_import", {"path": str(cube), "units": "mm", "name": "cube"})
    call_ok(c1, "material_define", {"material": MATERIAL})
    call_ok(c1, "material_assign", {"body": "cube", "material": "rf_steel", "source": "user"})
    call_ok(c1, "mesh_generate", {"element_size": "2.5 mm"})
    call_ok(c1, "selection_create", {"name": "all_faces", "query": {"any": FACES}, "body": "cube"})
    call_ok(c1, "boundary_apply", {"name": "held", "kind": "fixed", "selection": "all_faces", "source": "user"})
    H = run_job(c1, {"analysis": "thermomechanical", "end_time": "10 s", "time_step": "5 s", "initial_temperature": "120 degC",
                     "stress_free_temperature": "20 degC"}, "thermomechanical run of the held block")
    interior = [[0.3, -1.7, 4.1], [-3.9, 3.3, 6.6], [2.2, 2.4, 2.6], [0, 0, 5]]
    hp = call_ok(c1, "results_probe", {"job_id": H, "points_mm": interior, "history": True}, "probe the held block")
    worst, rows = 0.0, 0
    for pr in hp.get("probes", []):
        states = [pr] + pr.get("history", [])
        for st in states:
            s = st.get("stress_mpa_interpolated_nodal_average", {})
            if not s:
                worst = math.inf
                continue
            rows += 1
            for c in ("xx", "yy", "zz"):
                worst = max(worst, abs(s[c] - SIGMA_H) / abs(SIGMA_H))
            for c in ("xy", "yz", "zx"):
                worst = max(worst, abs(s[c]) / abs(SIGMA_H))
            worst = max(worst, abs(st["von_mises_mpa"]) / abs(SIGMA_H), abs(st["tresca_mpa"]) / abs(SIGMA_H))
            worst = max(worst, max(abs(p - SIGMA_H) / abs(SIGMA_H) for p in st["principal_stress_mpa"]))
    check(rows >= 4 * 3 and worst <= 1e-6, f"hydrostatic {SIGMA_H:.6g} MPa in every component at {rows} point-times, largest deviation {worst:.2e} of it")
    check(all(pr.get("principal_directions_unique") is False for pr in hp.get("probes", [])), "coinciding principal stresses are flagged as having no unique directions")
    conv = hp.get("conventions", {})
    check("xx, yy, zz, xy, yz, zx" in conv.get("stress_components", "") and "engineering shear" in conv.get("stress_components", ""),
          "the reply states the Voigt order and the shear convention")
    print(f"  held block: sigma = -E alpha dT / (1 - 2 nu) = {SIGMA_H:.6g} MPa; largest deviation {worst:.2e} of it over {rows} point-times")
    rec["list"][H] = None
    c1.close()

    print("== damaged and partial run directories, and many of them")
    runs = ws / "rf_block" / "runs"
    bad_empty, bad_record, bad_trunc = "job-20200101-000001-0001-1", "job-20200101-000001-0001-2", "job-20200101-000001-0001-3"
    (runs / bad_empty).mkdir()
    (runs / bad_record).mkdir()
    (runs / bad_record / "job.json").write_text('{"job_id": "' + bad_record + '", "state": "succ')
    shutil.copytree(runs / S, runs / bad_trunc)
    r = json.loads((runs / bad_trunc / "job.json").read_text())
    r["job_id"] = bad_trunc
    (runs / bad_trunc / "job.json").write_text(json.dumps(r))
    data = (runs / bad_trunc / "results.nvr").read_bytes()
    (runs / bad_trunc / "results.nvr").write_bytes(data[:len(data) // 2])
    many = ws / "rf_many" / "runs"
    many.mkdir(parents=True)
    for i in range(400):
        d = many / f"job-20250101-000000-00aa-{i + 1}"
        d.mkdir()
        (d / "job.json").write_text(json.dumps({"job_id": d.name, "kind": "static_structural", "state": "failed", "spec_hash": f"{i:064x}",
                                                "error": {"code": "SOLVER_FAILED", "message": "synthetic"}}))

    print("== 1 session 2 on the same workspace")
    c2 = Client(common)
    c2.initialize()
    t0 = time.time()
    jl = call_ok(c2, "job_list", {"limit": 1000})
    t_list = time.time() - t0
    listed = {j["job_id"]: j for j in jl.get("jobs", [])}
    same = all((listed.get(j, {}).get("state"), listed.get(j, {}).get("spec_hash"), listed.get(j, {}).get("kind")) == rec["list"][j] for j in (S, T, M))
    check(same, "session 2 lists the same job ids with the same states, spec hashes and kinds")
    check(listed.get(H, {}).get("state") == "succeeded", "and the held block's job of the other project")
    check(jl.get("total", 0) >= 4 + 3 + 400 and len(listed) == jl.get("total"), f"every run directory is listed once ({jl.get('total')} in {t_list:.2f} s)")
    check(t_list < 5, f"listing {jl.get('total')} run directories takes {t_list:.2f} s")
    print(f"  {jl.get('total')} run directories listed in {t_list:.2f} s, {sum(1 for j in listed.values() if j.get('state') == 'unreadable')} unreadable")
    for bad, why in ((bad_empty, "empty"), (bad_record, "job.json is damaged"), (bad_trunc, "truncated")):
        ent = listed.get(bad, {})
        check(ent.get("state") == "unreadable" and why in ent.get("unreadable_reason", ""), f"{bad} is unreadable: {ent.get('unreadable_reason')}")
    e = call_err(c2, "results_query", {"job_id": bad_trunc})
    check(e.get("code") == "IO_ERROR" and "truncated" in e.get("message", ""), f"a query of the truncated run fails cleanly ({e.get('code')}: {e.get('message', '')[:120]})")
    st = call_ok(c2, "job_status", {"job_id": bad_record}, "job_status of a damaged run")
    check(st.get("state") == "unreadable", "job_status reports the damaged run as unreadable")
    again = [call_ok(c2, "results_query", dict(q, job_id=j), f"session 2 query of {j}") for j, q in queries]
    check(again == rec["queries"], "results_query: identical values in session 2 (exact)")
    againp = [call_ok(c2, "results_probe", dict(q, job_id=j), f"session 2 probe of {j}") for j, q in probes]
    check(againp == rec["probes"], "results_probe: identical values in session 2 (exact)")
    againe = [strip_paths(call_ok(c2, "results_export", {"job_id": j, "formats": f, "directory": str(tmp / "exp2" / j)})) for j, f in exports]
    check(againe == rec["exports"], "results_export: files with identical SHA-256 in session 2")
    stat2 = {j: call_ok(c2, "job_status", {"job_id": j}).get("summary") for j in (S, T, M)}
    check(stat2 == rec["status"], "job_status: the same summaries in session 2")
    check(call_ok(c2, "results_quantities", quantities, "session 2 results_quantities") == rec["quantities"],
          "results_quantities: identical values in session 2")
    for j, q in ((S, {"quantity": "von_mises"}), (T, {"quantity": "temperature", "time_index": 2}), (M, {"quantity": "displacement"})):
        r = c2.call("results_render", dict(q, job_id=j, width=320, height=240))
        imgs = [m for m in r.get("result", {}).get("content", []) if m.get("type") == "image"]
        check(len(imgs) == 1, f"results_render of {j} in session 2 returns an image")
    e = call_err(c2, "results_interface", {"job_id": T})
    check(e.get("code") == "PRECONDITION_FAILED" and "no thermal interfaces" in e.get("message", ""),
          f"results_interface finds the job of session 1 (it has no interfaces: {e.get('code')})")

    print("== 2 a selection made after the run, in a new session")
    e = call_err(c2, "results_query", {"job_id": S, "selection": "right_late"})
    check(e.get("code") == "NOT_FOUND", f"with no project open it is not found ({e.get('code')})")
    call_ok(c2, "project_open", {"path": str(ws / "rf_block")})
    e = call_err(c2, "results_query", {"job_id": S, "selection": "right_late"})
    check(e.get("code") == "PRECONDITION_FAILED" and "mesh_generate" in e.get("hint", ""), f"before the mesh is generated it is refused ({e.get('code')})")
    call_ok(c2, "mesh_generate", {})
    b = call_ok(c2, "results_query", {"job_id": S, "selection": "right_late", "quantity": "von_mises"}, "query with the regenerated mesh")
    a = rec["queries"][1]
    check(b.get("statistics") == a.get("statistics"), "the later selection on the regenerated mesh gives the recorded selection's statistics")
    call_ok(c2, "mesh_generate", {"element_size": "2 mm"})
    e = call_err(c2, "results_query", {"job_id": S, "selection": "right_late"})
    check(e.get("code") == "STALE_REFERENCE", f"on another mesh it is refused as stale ({e.get('code')}: {e.get('message', '')[:100]})")
    e = call_err(c2, "results_query", {"job_id": T, "selection": "right_late"})
    check(e.get("code") == "STALE_REFERENCE", f"the transient job too ({e.get('code')})")
    call_ok(c2, "mesh_generate", {"element_size": "2.5 mm"})

    print("== 1 a job running in another process")
    c3 = Client(common)
    c3.initialize()
    call_ok(c3, "project_open", {"path": str(ws / "rf_block")})
    call_ok(c3, "mesh_generate", {})
    v = call_ok(c3, "analysis_run", {"analysis": "transient_thermal", "end_time": "2000000 s", "time_step": "1 s", "initial_temperature": "20 degC",
                                     "output_every": 1000000}, "a long run in session 3")
    L = v.get("job_id", "")
    if not L:
        c3.close()
        c2.close()
        print(f"\nRESULTS FLOW TESTS FAILED: {PASS} passed, {FAIL} failed (the long run did not start)")
        return 1
    for _ in range(200):
        if call_ok(c3, "job_status", {"job_id": L}).get("state") == "running":
            break
        time.sleep(0.02)
    ent = {j["job_id"]: j for j in call_ok(c2, "job_list", {"limit": 1000}).get("jobs", [])}.get(L, {})
    check(ent.get("state") in ("queued", "running") and "another process" in ent.get("source", ""),
          f"session 2 lists the job of session 3 as {ent.get('state')} ({ent.get('source')})")
    st = call_ok(c2, "job_status", {"job_id": L})
    check(st.get("state") in ("queued", "running") and "summary" not in st, f"job_status in session 2: {st.get('state')}, no summary")
    e = call_err(c2, "results_query", {"job_id": L})
    check(e.get("code") == "PRECONDITION_FAILED" and "another live process" in e.get("message", ""), f"its results are refused ({e.get('message', '')[:120]})")
    e = call_err(c2, "job_resume", {"job_id": L})
    check(bool(e), f"session 2 cannot take the running job over ({e.get('code')})")
    call_ok(c3, "job_cancel", {"job_id": L})
    end = wait_job(c3, L)
    st = call_ok(c2, "job_status", {"job_id": L})
    check(end.get("state") == "cancelled" and st.get("state") == "cancelled", f"once cancelled there, session 2 reads cancelled ({st.get('state')})")
    c3.close()
    c2.close()

    elapsed = time.time() - t_start
    print(f"\n{'RESULTS FLOW TESTS FAILED' if FAIL else 'ALL RESULTS FLOW TESTS PASSED'}: {PASS} passed, {FAIL} failed ({elapsed:.1f} s)")
    if not FAIL:
        shutil.rmtree(tmp, ignore_errors=True)
    else:
        print(f"  kept {tmp} for inspection")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
