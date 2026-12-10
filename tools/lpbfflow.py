#!/usr/bin/env python3
"""lpbfflow.py - the inherent-strain LPBF build driven over MCP stdio exactly as an AI host would drive it:

  block on the plate (STL) -> material -> voxel mesh -> lpbf_build_run (job kind lpbf_build) -> job_status ->
  the stored times through the ordinary result operations -> the cut, and what elem_birth and elem_death say about it

plus the refusals that keep the answer honest: an inherent strain without provenance, elastic constants without
provenance, a cut without provenance, a cut that crosses no element, a part lifted off the plate, a stale mesh; the
duplicate detection of an identical build; a second engine session that reopens the run directory and reads the same
numbers; and the result file's element birth and death, read back through the file itself.

This is a protocol-level test with a scripted client, NOT a test with a real AI model.
Run from the repository root after `make`:
    python3 tools/lpbfflow.py
    python3 tools/lpbfflow.py --process    # only the process checks (docs/contracts/lpbf-build.md section 16)
    python3 tools/lpbfflow.py --service    # only the service stage (section 19)
    python3 tools/lpbfflow.py --scan       # only the scan strategy (section 21)
    python3 tools/lpbfflow.py --compare A B  # two LPBFFLOW_RECORD files, job for job (section 19, V19g)
    python3 tools/lpbfflow.py --compare A B --allow-new PATH ... --allow-new-warning CODE ... --allow-gone TEXT ... --allow-changed PATH ...
                                           # the same, a key B adds (PATH, fnmatch on summary.results.supports.failure
                                           # style paths, [*] for list items), a warning B adds and a request of A whose
                                           # text holds TEXT that B no longer makes allowed (section 22, V22d)
    python3 tools/lpbfflow.py --thermal    # only the layer-lumped thermal history (section 23, V23f)
    python3 tools/lpbfflow.py --supports   # only the supports' wall-stress index (docs/contracts/supports.md section 6, F4)
    python3 tools/lpbfflow.py --supports-voxels  # that index at three voxel sizes: an observation, no criterion (section 6)
"""
import json
import math
import os
import shutil
import struct
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mcptest import MCP, Client, busy_factor  # noqa: E402

# LPBFFLOW_SLOW=F: a floor F on how far each response's limit stretches (mcptest.busy_factor), for a run that background
# priority confines to a laptop's efficiency cores, where the load average does not show how much slower it is
if os.environ.get("LPBFFLOW_SLOW"):
    Client.busy = staticmethod(lambda: max(busy_factor(), float(os.environ["LPBFFLOW_SLOW"])))

PASS = 0
FAIL = 0


def check(cond, what):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print(f"  FAIL: {what}")


def box_stl(path, lo, hi):
    x0, y0, z0 = lo
    x1, y1, z1 = hi
    v = [(x0, y0, z0), (x1, y0, z0), (x0, y1, z0), (x1, y1, z0), (x0, y0, z1), (x1, y0, z1), (x0, y1, z1), (x1, y1, z1)]
    faces = [(0, 2, 3), (0, 3, 1), (4, 5, 7), (4, 7, 6), (0, 1, 5), (0, 5, 4), (2, 6, 7), (2, 7, 3), (0, 4, 6), (0, 6, 2), (1, 3, 7), (1, 7, 5)]
    with open(path, "wb") as f:
        f.write(b"lpbfflow block".ljust(80, b" "))
        f.write(struct.pack("<I", len(faces)))
        for a, b, c in faces:
            f.write(struct.pack("<3f", 0, 0, 0))
            for i in (a, b, c):
                f.write(struct.pack("<3f", *v[i]))
            f.write(b"\0\0")


# LPBFFLOW_RECORD=FILE: every lpbf_build_run, lpbf_compensate and lpbf_calibrate job is appended to FILE as one JSON line
# with its operation, request and final summary, the run's temporary directory written as <tmp> and the job's own id as
# <job>, so that two servers can be compared with --compare (docs/contracts/lpbf-build.md section 19, V19g)
RECORD = os.environ.get("LPBFFLOW_RECORD")
RECORDED_OPS = ("lpbf_build_run", "lpbf_compensate", "lpbf_calibrate")
JOBS = {}
TMP_ROOTS = []


def _normalise(text, job):
    for root in sorted(TMP_ROOTS, key=len, reverse=True):
        text = text.replace(root, "<tmp>")
    return text.replace(job, "<job>") if job else text


def call(c, name, args):
    sc = (c.call(name, args).get("result", {}).get("structuredContent")) or {}
    if RECORD and name in RECORDED_OPS and sc.get("ok") is True and (sc.get("value") or {}).get("job_id"):
        JOBS[sc["value"]["job_id"]] = (name, args)
    return sc


def call_ok(c, name, args, what=None):
    sc = call(c, name, args)
    ok = sc.get("ok") is True
    check(ok, f"{what or name}: {json.dumps(sc.get('error'))[:600] if not ok else ''}")
    return sc.get("value", {})


def call_err(c, name, args, code, what):
    sc = call(c, name, args)
    err = sc.get("error") or {}
    check(sc.get("ok") is False and err.get("code") == code, f"{what}: expected {code}, got {json.dumps(err)[:400]}")
    return err


def wait_job(c, job, tries=120):
    st = {}
    for _ in range(tries):
        st = call_ok(c, "job_status", {"job_id": job, "wait_seconds": 10}, "job_status")
        if st.get("state") not in ("queued", "running"):
            break
    if RECORD and job in JOBS and st.get("state") not in ("queued", "running"):
        op, args = JOBS.pop(job)
        line = json.dumps({"op": op, "args": args, "state": st.get("state"), "summary": st.get("summary")}, sort_keys=True)
        with open(RECORD, "a", encoding="utf-8") as f:
            f.write(_normalise(line, job) + "\n")
    return st


def _timing(key):
    return key == "seconds" or key.endswith("_seconds") or key == "seconds_per_layer"


def _diff(a, b, path, out):
    """the differences between two summaries, wall-clock timings left out"""
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if _timing(k):
                continue
            if k not in a or k not in b:
                out.append(f"{path}.{k}: only in {'the second' if k not in a else 'the first'}")
            else:
                _diff(a[k], b[k], f"{path}.{k}", out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(f"{path}: {len(a)} against {len(b)} entries")
        for i, (x, y) in enumerate(zip(a, b)):
            _diff(x, y, f"{path}[{i}]", out)
    elif a != b:
        out.append(f"{path}: {json.dumps(a)[:160]} against {json.dumps(b)[:160]}")


CHANGED = []  # --allow-changed: paths whose value a change of the code is allowed to change (listed, not compared)


def _strip_new(a, b, path, allow, codes):
    """removes from b what the options allow it to add to a: keys at an allowed path that a lacks, warnings of an allowed code
    that a lacks; and takes a's value where an --allow-changed path differs (section 22, V22d)"""
    import fnmatch

    def match(p, pats):  # "[*]" in a pattern stands for the list items of the path, literally
        return any(fnmatch.fnmatchcase(p, pat.replace("[*]", "[[][*][]]")) for pat in pats)
    if isinstance(a, dict) and isinstance(b, dict):
        for k in list(b):
            p = f"{path}.{k}"
            if k not in a and match(p, allow):
                del b[k]
            elif k in a and b[k] != a[k] and match(p, CHANGED):
                b[k] = a[k]
            elif k in a:
                _strip_new(a[k], b[k], p, allow, codes)
    elif isinstance(a, list) and isinstance(b, list):
        if path.endswith(".warnings") and codes:
            b[:] = [w for w in b if not (isinstance(w, dict) and w.get("code") in codes and w not in a)]
        for x, y in zip(a, b):
            _strip_new(x, y, f"{path}[*]", allow, codes)


def main_compare(first, second, allow=(), codes=(), gone=()):
    """python3 tools/lpbfflow.py --compare A B: every job of the record A (the reference) against the job of B with the same
    operation and request, in order, key for key apart from the wall-clock timings; requests with `service`, and requests
    only B made, are left out (V19g). allow, codes and gone: the keys, warnings and requests a change of the code is allowed
    to add or to retire, each listed (section 22, V22d)"""
    def load(path):
        rows = [json.loads(x) for x in Path(path).read_text(encoding="utf-8").splitlines() if x.strip()]
        keyed = {}
        for r in rows:
            if "service" in (r.get("args") or {}):
                continue
            keyed.setdefault(json.dumps([r["op"], r["args"]], sort_keys=True), []).append(r)
        return keyed
    a, b = load(first), load(second)
    jobs = same = 0
    for key in sorted(set(b) - set(a)):  # requests the second run added (new checks): listed, not compared
        print(f"  only in the second record ({len(b[key])} jobs): {key[:200]}")
    retired = []
    for key in sorted(a):
        ra, rb = a.get(key, []), b.get(key, [])
        if not rb and any(g in key for g in gone):
            retired.append(key)
            print(f"  retired by the change ({len(ra)} jobs, allowed): {key[:200]}")
            continue
        if len(ra) != len(rb):
            print(f"  DIFFERENT COUNT: {len(ra)} against {len(rb)} jobs of {key[:200]}")
        for x, y in zip(ra, rb):
            jobs += 1
            out = []
            if x.get("state") != y.get("state"):
                out.append(f"state: {x.get('state')} against {y.get('state')}")
            sb = json.loads(json.dumps(y.get("summary")))
            _strip_new(x.get("summary"), sb, "summary", allow, codes)
            _diff(x.get("summary"), sb, "summary", out)
            if out:
                print(f"  DIFFERENT ({x['op']} {(x['args'] or {}).get('label', '')}):")
                for o in out[:20]:
                    print(f"     {o}")
            else:
                same += 1
    extra = f" and the keys, warnings and retired requests the options allow ({len(retired)} requests retired)" if allow or codes or gone else ""
    print(f"{same} of {jobs} jobs of the first record identical in the second apart from wall-clock timings{extra}")
    return 0 if same == jobs and jobs > 0 and all(len(a[k]) == len(b.get(k, [])) for k in a if k not in retired) else 1


def balance(results, what):
    """supports.md S9 and lpbf-build.md V12: what the removed supports exert on a part that stood on them alone sums to
    zero, and once they are gone the part's 3-2-1 holds carry nothing"""
    to = (results.get("supports") or {}).get("tear_off") or {}
    largest = to.get("largest_nodal_force_n") or 0
    res = sum(x * x for x in to.get("resultant_n", [1, 1, 1])) ** 0.5
    holds = results.get("largest_plate_reaction_n")
    check(largest > 0 and res <= 1e-6 * largest, f"{what}: the released forces balance (resultant {res:.2e} N of largest {largest:.4g} N)")
    check(holds is not None and holds <= 1e-6 * largest, f"{what}: the holds carry nothing ({holds} N of {largest:.4g} N)")
    print(f"   {what}: tear-off largest {largest:.6g} N, resultant {res:.2e} N, holds {holds} N")


STRAIN = {"exx": -0.001, "eyy": -0.002, "ezz": -0.01, "provenance": "user", "source": "a test tensor, not a calibration"}
MATERIAL = {"youngs_modulus": "70000 MPa", "poissons_ratio": 0.33, "provenance": "user"}
CUT = {"height": "2 mm", "kerf": "1 mm", "from_x": "4 mm", "provenance": "assumed"}


def read_results_header(path):
    """the JSON header of results.nvt: magic, 8-byte length, header"""
    with open(path, "rb") as f:
        magic = f.read(8)
        if magic != b"NVTHR001":
            return None
        n = struct.unpack("<Q", f.read(8))[0]
        return json.loads(f.read(n))


def read_results_array(path, name):
    """one array of results.nvt, read by walking the arrays in the order the header lists them (no padding)"""
    size = {"d": 8, "i": 4, "b": 1, "c": 1}
    fmt = {"d": "d", "i": "i", "b": "B", "c": "b"}
    with open(path, "rb") as f:
        if f.read(8) != b"NVTHR001":
            return None
        n = struct.unpack("<Q", f.read(8))[0]
        header = json.loads(f.read(n))
        for a in header.get("arrays", []):
            nbytes = size[a["type"]] * a["count"]
            if a["name"] == name:
                return list(struct.unpack(f"<{a['count']}{fmt[a['type']]}", f.read(nbytes)))
            f.seek(nbytes, 1)
    return None


def voxel_stl(path, cells, h=1.0):
    """the closed boundary of a set of unit cells (i, j, k), as a binary STL in mm"""
    faces = {(-1, 0, 0): ((0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0)), (1, 0, 0): ((1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)),
             (0, -1, 0): ((0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)), (0, 1, 0): ((0, 1, 0), (0, 1, 1), (1, 1, 1), (1, 1, 0)),
             (0, 0, -1): ((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)), (0, 0, 1): ((0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))}
    tris = []
    for (i, j, k) in sorted(cells):
        for d, cs in faces.items():
            if (i + d[0], j + d[1], k + d[2]) in cells:
                continue
            p = [((i + c[0]) * h, (j + c[1]) * h, (k + c[2]) * h) for c in cs]
            tris += [(d, p[0], p[1], p[2]), (d, p[0], p[2], p[3])]
    with open(path, "wb") as f:
        f.write(b"voxel test part".ljust(80, b" ") + struct.pack("<I", len(tris)))
        for n, a, b, c in tris:
            f.write(struct.pack("<3f", *map(float, n)))
            for v in (a, b, c):
                f.write(struct.pack("<3f", *v))
            f.write(b"\0\0")


def stl_vertices(path):
    """every corner of a binary STL, in the file's own frame and units"""
    data = Path(path).read_bytes()
    n = struct.unpack_from("<I", data, 80)[0]
    return [struct.unpack_from("<3f", data, 84 + 50 * i + 12 + 12 * j) for i in range(n) for j in range(3)]


def prism_stl(path, lean_deg, h=10.0, w=10.0):
    """a block of w x w footprint and height h whose top is shifted in x by h tan(lean): one side face overhangs, at
    90 - lean degrees from the horizontal"""
    import math
    d = h * math.tan(math.radians(lean_deg))
    v = [(0, 0, 0), (w, 0, 0), (w, w, 0), (0, w, 0), (d, 0, h), (w + d, 0, h), (w + d, w, h), (d, w, h)]
    quads = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
    tris = []
    for a, b, c, e in quads:
        tris += [(v[a], v[b], v[c]), (v[a], v[c], v[e])]
    with open(path, "wb") as f:
        f.write(b"leaning prism".ljust(80, b" ") + struct.pack("<I", len(tris)))
        for A, B, C in tris:
            u = [B[k] - A[k] for k in range(3)]; t = [C[k] - A[k] for k in range(3)]
            n = [u[1] * t[2] - u[2] * t[1], u[2] * t[0] - u[0] * t[2], u[0] * t[1] - u[1] * t[0]]
            ln = math.sqrt(sum(x * x for x in n)) or 1
            f.write(struct.pack("<3f", *[x / ln for x in n]))
            for P in (A, B, C):
                f.write(struct.pack("<3f", *map(float, P)))
            f.write(b"\0\0")


def invariants(s):
    """the three invariants of a symmetric tensor given by its principal values or by xx yy zz xy yz zx"""
    if len(s) == 3:
        a, b, c = s
        return a + b + c, a * b + b * c + c * a, a * b * c
    xx, yy, zz, xy, yz, zx = s
    return (xx + yy + zz, xx * yy + yy * zz + zz * xx - xy * xy - yz * yz - zx * zx,
            xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * zx) + zx * (xy * yz - yy * zx))


def nozzle_cells():
    """a voxel nozzle: a tube of radius 3 to 5 mm, 8 mm tall, flaring to 6 mm over its top 3 mm (an outward overhang the
    powder carries), 1 mm cells"""
    import math
    cells = set()
    for k in range(8):
        ro = 5.0 if k < 5 else 6.0
        for i in range(12):
            for j in range(12):
                r = math.hypot(i + 0.5 - 6, j + 0.5 - 6)
                if 3.0 <= r < ro:
                    cells.add((i, j, k))
    return cells


def truth_section(c, tmp, block_run_dir, block_res):
    """lpbf-build.md section 15, T6 to T10 over MCP, and T8's nvt2ply"""
    print("== section 15: the cantilever keeps its tip and gains the distortion states")
    ds = {d.get("state"): d for d in block_res.get("distortion") or []}
    check("after_build" in ds and "after_cut" in ds, f"the cantilever reports its states after the build and the cut ({list(ds)})")
    mb = (ds.get("after_build") or {}).get("max_displacement", {}).get("magnitude_mm")
    mc = (ds.get("after_cut") or {}).get("max_displacement", {}).get("magnitude_mm")
    check(mb is not None and abs(mb - block_res.get("max_displacement_before_cut_mm", -1)) <= 1e-12 * max(1, mb) and
          mc is not None and abs(mc - block_res.get("max_displacement_after_cut_mm", -1)) <= 1e-12 * max(1, mc),
          f"the states' largest |u| equal max_displacement_before/after_cut_mm ({mb}, {mc})")
    check("tip_uz_after_cut_mm" in block_res, "a cantilever cut (from_x > 0) still reports tip_uz")
    header = read_results_header(Path(block_run_dir) / "results.nvt")
    counts = {a["name"]: a["count"] for a in header.get("arrays", [])}
    ne, no = header.get("nelems", 0), header.get("noutputs", 0)
    check(header.get("has_mech_stress_element") is True and counts.get("mech_stress_element") == 6 * ne * no and "mech_peeq" not in counts,
          f"T8: the file holds the element tensor (6 x {ne} x {no}) and, elastic, no plastic strain ({counts.get('mech_stress_element')})")
    nvt2ply = Path(__file__).resolve().parent.parent / "build" / "nvt2ply"
    if nvt2ply.exists():
        import subprocess
        out = tmp / "ply"
        pr = subprocess.run([str(nvt2ply), str(Path(block_run_dir) / "results.nvt"), str(out)], capture_output=True, text=True)
        check(pr.returncode == 0 and (out / "manifest.json").exists(), f"T8: tools/render/nvt2ply still reads the file ({pr.stderr[-300:]})")
    else:
        print("   (build/nvt2ply not built: its check is not run; cc -O2 -std=c11 -D_GNU_SOURCE -o build/nvt2ply tools/render/nvt2ply.c src/core/json.c src/core/sbuf.c -lm)")

    print("== section 15: a nozzle in IN718, the assigned material and the library strain")
    stl = tmp / "nozzle.stl"
    voxel_stl(stl, nozzle_cells())
    call_ok(c, "project_create", {"name": "lpbf_nozzle", "description": "a flared tube, in IN718"})
    call_ok(c, "geometry_import", {"path": str(stl), "units": "mm", "name": "nozzle"})
    call_ok(c, "material_assign", {"body": "nozzle", "material": "in718_lpbf", "source": "user"})
    call_ok(c, "mesh_generate", {"element_size": "1 mm"})
    lib = "in718_ammt_amb2022_bridge"
    base = {"body": "nozzle", "layer_thickness_sim": "1 mm"}
    err = call_err(c, "lpbf_build_run", base, "PRECONDITION_FAILED", "T6: no inherent strain at all is refused")
    check("library" in json.dumps(err) and lib in json.dumps(err), "T6: the refusal names the library and its ids")
    err = call_err(c, "lpbf_build_run", dict(base, inherent_strain={"library": "no_such_strain"}), "INVALID_PARAMS",
                   "T6: an unknown library id is refused")
    check(lib in json.dumps(err), "T6: the refusal lists the ids")
    call_err(c, "lpbf_build_run", dict(base, inherent_strain={"library": lib, "exx": -1e-3}), "INVALID_PARAMS",
             "T6: a library id with typed values beside it is refused")
    err = call_err(c, "lpbf_build_run", dict(base, inherent_strain={"library": lib},
                                             material={"youngs_modulus": "70000 MPa", "provenance": "user"}),
                   "PRECONDITION_FAILED", "T7: an inline modulus that conflicts with the assigned material is refused")
    check("conflicts" in json.dumps(err) and "in718_lpbf" in json.dumps(err) and "70000" in json.dumps(err) and "185500" in json.dumps(err),
          f"T7: the refusal names both values ({err.get('message', '')[:200]})")
    v = call_ok(c, "lpbf_build_run", dict(base, inherent_strain={"library": lib}, material={"youngs_modulus": "185500 MPa", "provenance": "user"},
                                          label="nozzle, agreeing inline modulus"), "T7: an inline modulus equal to the assigned one")
    check("partly" in ((v.get("model") or {}).get("material") or {}).get("elastic_constants_from", ""),
          "T7: the result says which constants came from where")
    stA = wait_job(c, v.get("job_id", ""))
    v = call_ok(c, "lpbf_build_run", dict(base, inherent_strain={"library": lib}, label="nozzle, library strain"), "the nozzle build")
    wcodes = {w.get("code") for w in v.get("warnings") or []}
    check({"LIBRARY_STRAIN_OTHER_LAYER", "LIBRARY_STRAIN_OTHER_MESH"} <= wcodes,
          f"T6: a library strain used on another layer and mesh than its fit is warned ({sorted(wcodes)})")
    job, run_dir = v.get("job_id", ""), v.get("run_directory", "")
    st = wait_job(c, job)
    check(st.get("state") == "succeeded", f"the nozzle build succeeded ({st.get('state')}: {json.dumps(st.get('error'))[:300]})")
    s = st.get("summary") or {}
    model, res, scope = s.get("model") or {}, s.get("results") or {}, s.get("scope") or {}
    mt, isx = model.get("material") or {}, model.get("inherent_strain") or {}
    check(mt.get("id") == "in718_lpbf" and abs(mt.get("youngs_modulus_mpa", 0) - 185500) < 1e-6 and "assigned" in mt.get("elastic_constants_from", ""),
          f"T7: without material the build takes the assigned in718_lpbf ({mt.get('id')}, {mt.get('youngs_modulus_mpa')} MPa)")
    check(isx.get("library") == lib and isx.get("exx") == -5.327e-3 and isx.get("provenance") == "calibrated" and
          "GOALS.md" in (isx.get("library_entry") or {}).get("record", ""),
          f"T6: the library entry's values, provenance and record are in the result ({isx.get('library')}, {isx.get('exx')})")
    check(abs(((stA.get("summary") or {}).get("results") or {}).get("max_displacement_before_cut_mm", -1) - res.get("max_displacement_before_cut_mm", -2)) <= 1e-12,
          "T7: the agreeing inline modulus builds exactly what the assigned material builds")
    check("tip_uz_before_cut_mm" not in res and "tip_uz_after_cut_mm" not in res and "springback_mm" not in res and "cantilever" in res.get("tip", ""),
          "T9: a part without a cantilever cut reports no tip_uz and says why")
    dd = {d.get("state"): d for d in res.get("distortion") or []}
    nb = dd.get("after_build") or {}
    m = (nb.get("max_displacement") or {}).get("magnitude_mm", 0)
    box = nb.get("bounding_box") or {}
    check(m > 0 and abs(m - res.get("max_displacement_before_cut_mm", -1)) <= 1e-12 * m and len(box.get("extent_change_mm") or []) == 3 and
          all(k in (nb.get("per_axis") or {}) for k in "xyz"),
          f"T9: the nozzle's distortion after the build: largest |u| {m:.5f} mm at {(nb.get('max_displacement') or {}).get('at_mm')}, "
          f"box change {box.get('extent_change_mm')} mm")
    check(scope.get("plasticity") is False and scope.get("supports_modelled") is False and
          any("plasticity" in x for x in scope.get("not_modelled") or []) and any("library entry" in x for x in scope.get("modelled") or []),
          "T9: the scope says elastic, no supports, and lists what was modelled")
    yc = ((res.get("checks") or {}).get("yield")) or {}
    warn_codes = [w.get("code") for w in s.get("warnings") or []]
    peak = (res.get("peak_von_mises_gauss_point") or {}).get("value_mpa", 0)
    check(peak > 683.5, f"T10: the nozzle's elastic Gauss-point peak ({peak:.1f} MPa) exceeds in718_lpbf's 683.5 MPa, so the positive case is tested")
    check(yc.get("yield_strength_mpa") == 683.5 and (yc.get("result") == "exceeded") == (peak > 683.5) and
          ("YIELD_EXCEEDED" in warn_codes) == (peak > 683.5),
          f"T10: the yield check compares the Gauss-point peak {peak:.1f} MPa with in718_lpbf's 683.5 MPa ({yc.get('result')}, {warn_codes})")
    # P1/P2 (written before the first run): the build's peaks are split into the part's and the supports'. P1: the old key keeps
    # its meaning (every element); a build with no supports has the same value for the part, none for the supports, and the
    # nodal-mean peaks of the part equal those of every element to the last bit. P2: the yield check says its scope (part).
    pp = res.get("peak_von_mises_gauss_point_part") or {}
    psu = res.get("peak_von_mises_gauss_point_supports") or {}
    check(pp.get("value_mpa") == peak and pp.get("element_centre_mm") == (res.get("peak_von_mises_gauss_point") or {}).get("element_centre_mm") and
          psu.get("value_mpa") == 0 and "note" in psu,
          f"P1: with no supports the part's Gauss-point peak is the old key's ({pp.get('value_mpa')} against {peak}), the supports' is 0 and says so")
    check(res.get("peak_von_mises_part_before_cut_mpa") == res.get("peak_von_mises_before_cut_mpa") and
          res.get("peak_von_mises_part_after_cut_mpa") == res.get("peak_von_mises_after_cut_mpa") and "supports" in res.get("peak_von_mises_definition", ""),
          f"P1: with no supports the part's nodal peaks equal the old keys' ({res.get('peak_von_mises_part_after_cut_mpa')} against {res.get('peak_von_mises_after_cut_mpa')} MPa)")
    check(yc.get("scope") == "part" and yc.get("peak_von_mises_gauss_point_mpa") == peak,
          f"P2: the yield check says it is on the part ({yc.get('scope')}, {yc.get('peak_von_mises_gauss_point_mpa')} MPa)")
    call_err(c, "lpbf_build_run", dict(base, inherent_strain={"library": lib}, yield_check={"scope": "everything"}), "INVALID_PARAMS",
             "P2: an unknown yield check scope is refused")
    print(f"   nozzle: largest |u| {m:.5f} mm, Gauss-point peak von Mises {peak:.1f} MPa ({yc.get('result')}), warnings {warn_codes}")

    print("== section 15: the stress tensor through the result operations")
    q = call_ok(c, "results_query", {"job_id": job, "quantity": "principal_stress", "component": "max"}, "results_query principal_stress")
    es = q.get("element_statistics") or {}
    dmax = es.get("direction_at_max") or [0, 0, 0]
    check(abs(sum(x * x for x in dmax) - 1) <= 1e-9 and es.get("max") is not None, f"the largest principal stress comes with its direction ({es.get('max')}, {dmax})")
    notes = " ".join(q.get("notes") or [])
    check("no element activation" not in notes and "conduction solution" not in notes and "inherent-strain" in notes,
          "T9: the notes describe an inherent-strain build, not a conduction solution without element activation")
    call_ok(c, "results_query", {"job_id": job, "quantity": "stress", "component": "zz"}, "results_query stress zz")
    call_err(c, "results_query", {"job_id": job, "quantity": "equivalent_plastic_strain"}, "UNSUPPORTED", "an elastic build has no plastic strain to query")
    call_ok(c, "results_render", {"job_id": job, "quantity": "principal_stress", "component": "min", "width": 320, "height": 240},
            "results_render principal_stress")
    pr = call_ok(c, "results_probe", {"job_id": job, "points_mm": [[4.0, 0.0, 2.5]]}, "results_probe inside the wall")
    p0 = (pr.get("probes") or [{}])[0]
    t, ps = p0.get("stress_mpa") or {}, p0.get("principal_stress_mpa") or []
    if t and len(ps) == 3:
        ti = invariants([t[k] for k in ("xx", "yy", "zz", "xy", "yz", "zx")])
        pi = invariants(ps)
        sc = max(abs(x) for x in ps) or 1
        worst = max(abs(ti[0] - pi[0]) / sc, abs(ti[1] - pi[1]) / sc ** 2, abs(ti[2] - pi[2]) / sc ** 3)
        check(worst <= 1e-9 and ps[0] >= ps[1] >= ps[2], f"T8: the probe's principal stresses are the eigenvalues of its tensor (invariants {worst:.1e})")
    else:
        check(False, f"T8: the probe returns the tensor and its principal stresses ({json.dumps(p0)[:300]})")

    print("== section 15: the yield check scales with the strain, and plasticity takes the material's yield")
    small = {"exx": -5.327e-4, "eyy": -5.327e-4, "ezz": -5.327e-4, "provenance": "user", "source": "a tenth of the library entry, a test"}
    v = call_ok(c, "lpbf_build_run", dict(base, inherent_strain=small, label="nozzle, a tenth of the strain"), "the nozzle at a tenth")
    s10 = wait_job(c, v.get("job_id", "")).get("summary") or {}
    r10 = s10.get("results") or {}
    p10 = (r10.get("peak_von_mises_gauss_point") or {}).get("value_mpa", 0)
    check(abs(p10 * 10 - peak) <= 1e-9 * peak, f"T10: the elastic peak scales with the strain ({p10:.4f} x 10 against {peak:.4f} MPa)")
    check(p10 < 683.5 and "YIELD_EXCEEDED" not in [w.get("code") for w in s10.get("warnings") or []] and
          ((r10.get("checks") or {}).get("yield") or {}).get("result") == "below",
          "T10: a tenth of the strain stays below yield and carries no YIELD_EXCEEDED")
    v = call_ok(c, "lpbf_build_run", dict(base, inherent_strain={"library": lib}, plasticity={}, label="nozzle, plastic"),
                "T7: plasticity {} takes the material's yield strength")
    sp = wait_job(c, v.get("job_id", ""), tries=300)
    check(sp.get("state") == "succeeded", f"the plastic nozzle build succeeded ({sp.get('state')}: {json.dumps(sp.get('error'))[:300]})")
    ssp = sp.get("summary") or {}
    pl = (ssp.get("results") or {}).get("plasticity") or {}
    check(pl.get("yield_strength_mpa") == 683.5 and abs(pl.get("hardening_modulus_mpa", 0) - 1011) < 1e-9 and "in718_lpbf" in pl.get("source", "") and
          "Renishaw" in pl.get("yield_document", ""),
          f"T7: the yield strength, hardening and their source come from in718_lpbf ({pl.get('yield_strength_mpa')}, {pl.get('hardening_modulus_mpa')})")
    check((ssp.get("scope") or {}).get("plasticity") is True and not any(x.startswith("plasticity") for x in (ssp.get("scope") or {}).get("not_modelled") or []),
          "T9: the scope of a plastic build says plasticity is on")
    hp = read_results_header(Path(v.get("run_directory", "")) / "results.nvt") or {}
    cp = {a["name"]: a["count"] for a in hp.get("arrays", [])}
    check(hp.get("has_mech_peeq") is True and cp.get("mech_peeq") == hp.get("nelems", 0) * hp.get("noutputs", 0),
          "T8: a plastic build's file holds the element plastic strain")
    qp = call_ok(c, "results_query", {"job_id": v.get("job_id", ""), "quantity": "equivalent_plastic_strain"}, "results_query equivalent_plastic_strain")
    emax = (qp.get("element_statistics") or {}).get("max", -1)
    check(0 <= emax <= pl.get("peak_equivalent_plastic_strain", -1) * (1 + 1e-9) + 1e-300 and (emax > 0) == bool(pl.get("yielded")),
          f"the element plastic strain is at most the Gauss-point peak ({emax} against {pl.get('peak_equivalent_plastic_strain')})")
    print(f"   plastic nozzle: peak plastic strain {pl.get('peak_equivalent_plastic_strain')}, element max {emax}")
class _ProcessOnly(Exception):
    """raised after the process checks when only they were asked for (--process)"""


def process_checks(c, tmp):
    """docs/contracts/lpbf-build.md section 16 through the operation: the per-layer report, the recoater check, the
    overheating indicator and the stress relief, with their refusals"""
    print("== process checks: per-layer report, recoater, overheating, stress relief (section 16)")
    mat = {"id": "alsi10mg_test", "name": "AlSi10Mg, test values", "family": "metal", "status": "user_supplied",
           "processes": ["lpbf"], "provenance": "test values, only to exercise the operation",
           "density_kg_m3": {"value": 2680}, "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}
    # the bridge of the supports section: legs x 0-3 and 9-12, span x 0-12 at z 4-6, 4 wide (centred by the mesher)
    cells = {(i, j, k) for i in range(12) for j in range(4) for k in range(6) if k >= 4 or i < 3 or i >= 9}
    bridge = tmp / "process_bridge.stl"
    voxel_stl(bridge, cells)
    call_ok(c, "project_create", {"name": "lpbf_process_bridge", "description": "the process checks on a bridge"})
    call_ok(c, "geometry_import", {"path": str(bridge), "units": "mm", "name": "bridge"})
    call_ok(c, "material_define", {"material": mat})
    call_ok(c, "material_assign", {"body": "bridge", "material": "alsi10mg_test", "source": "user"})
    call_ok(c, "mesh_generate", {"element_size": "1 mm"})
    bargs = {"body": "bridge", "build_orientation": "X", "layer_thickness_sim": "1 mm", "inherent_strain": STRAIN,
             "material": MATERIAL}
    HT = {"temperature": "300 degC", "yield_strength_at_temperature": "100 GPa", "provenance": "assumed",
          "source": "a test value to exercise the operation, not a property of any alloy"}

    print("   refusals")
    call_err(c, "lpbf_build_run", dict(bargs, heat_treatment={k: v for k, v in HT.items() if k != "source"}),
             "INVALID_PARAMS", "a heat treatment without a source is refused")
    call_err(c, "lpbf_build_run", dict(bargs, heat_treatment={k: v for k, v in HT.items() if k != "yield_strength_at_temperature"}),
             "INVALID_PARAMS", "a heat treatment without the yield stress at temperature is refused")
    call_err(c, "lpbf_build_run", dict(bargs, heat_treatment={k: v for k, v in HT.items() if k != "temperature"}),
             "INVALID_PARAMS", "a heat treatment without its temperature is refused")
    err = call_err(c, "lpbf_build_run", dict(bargs, overheating=True, adaptive_mesh={"max_element_size": "4 mm"}),
                   "UNSUPPORTED", "the overheating check on an adaptive mesh is refused")
    check("hanging" in json.dumps(err), "the refusal says why (the heat solver has no hanging-node constraints)")
    call_err(c, "lpbf_build_run", dict(bargs, recoater={"clearance": "0 mm"}), "INVALID_PARAMS", "a clearance of zero is refused")

    print("   the bridge's report, with the overheating indicator")
    v = call_ok(c, "lpbf_build_run", dict(bargs, overheating=True, label="bridge, process checks"), "bridge with the process checks")
    st = wait_job(c, v.get("job_id", ""))
    check(st.get("state") == "succeeded", f"the bridge builds with the process checks ({st.get('state')}: {json.dumps(st.get('error'))[:300]})")
    model = (v.get("model") or {}).get("process_checks") or {}
    check(model.get("recoater", {}).get("clearance_mm") == 1.0 and "default" in model.get("recoater", {}).get("clearance_source", ""),
          f"the default clearance is the simulation layer and says so ({model.get('recoater')})")
    r = (st.get("summary") or {}).get("results") or {}
    rows = (r.get("layer_report") or {}).get("rows") or []
    areas = [round(w.get("cross_section_area_mm2", -1), 9) for w in rows]
    overs = [round(w.get("overhang_area_mm2", -1), 9) for w in rows]
    check(areas == [24, 24, 24, 24, 48, 48], f"the cross-sections are the bridge's own ({areas})")
    check(overs == [0, 0, 0, 0, 24, 0], f"the only overhang is the span's underside, 24 mm^2 in layer 5 ({overs})")
    csv = Path(v.get("run_directory", "")) / "layers.csv"
    lines = csv.read_text().strip().splitlines() if csv.exists() else []
    check(len(lines) == 7 and lines[0].startswith("layer,z_bottom_mm,z_top_mm"), f"layers.csv has a header and one row per layer ({len(lines)} lines)")
    check((Path(v.get("run_directory", "")) / "layers.json").exists(), "layers.json is written beside it")
    oh = r.get("overheating") or {}
    worst = (oh.get("worst_layers") or [{}])[0]
    hx = (worst.get("hot_spot_xyz_mm") or [99])[0]
    check(oh.get("layers_solved") == 6 and worst.get("layer") == 5 and abs(hx) <= 0.5 + 1e-9,
          f"the span is the worst layer and heats most midway between the legs (layer {worst.get('layer')}, x {hx} mm)")
    legs = [w.get("conduction_length_mean_mm") for w in rows[:4]]
    check(all(abs(a - (k + 1)) <= 1e-6 for k, a in enumerate(legs)), f"the legs' conduction length is their height ({legs})")
    rc = r.get("recoater") or {}
    print(f"   bridge: areas {areas}, overhang {overs}, span hot-spot index {worst.get('hot_spot_index')}, largest uplift "
          f"{rc.get('largest_uplift_mm')} mm in layer {rc.get('largest_uplift_layer')}, {rc.get('flagged_layers_count')} layers flagged")
    # a T: a column x 4-8 to z = 4, a cap x 0-12 at z 4-6 whose wings curl up as its second layer contracts on the first;
    # no strain in z, so that the rise is not hidden by the layers' own shrinkage
    flat = {"exx": -0.002, "eyy": -0.002, "ezz": 0.0, "provenance": "user", "source": "a test tensor, not a calibration"}
    tcells = {(i, j, k) for i in range(12) for j in range(4) for k in range(6) if k >= 4 or 4 <= i < 8}
    tee = tmp / "process_tee.stl"
    voxel_stl(tee, tcells)
    call_ok(c, "project_create", {"name": "lpbf_process_tee", "description": "the recoater check on a T"})
    call_ok(c, "geometry_import", {"path": str(tee), "units": "mm", "name": "tee"})
    call_ok(c, "material_define", {"material": mat})
    call_ok(c, "material_assign", {"body": "tee", "material": "alsi10mg_test", "source": "user"})
    call_ok(c, "mesh_generate", {"element_size": "1 mm"})
    v = call_ok(c, "lpbf_build_run", dict(bargs, body="tee", inherent_strain=flat, recoater={"clearance": "1e-6 mm", "source": "a test clearance"},
                                          label="tight clearance"), "T with a tight clearance")
    st = wait_job(c, v.get("job_id", ""))
    rc = ((st.get("summary") or {}).get("results") or {}).get("recoater") or {}
    pts = ((rc.get("flagged") or [{}])[0].get("highest_points") or [{}])[0]
    check(rc.get("largest_uplift_mm", 0) > 0 and rc.get("flagged_layers_count", 0) >= 1 and len(pts.get("xy_mm", [])) == 2
          and rc.get("clearance_source") == "a test clearance",
          f"a tight clearance flags the layers whose top rose and lists where ({rc.get('flagged_layers_count')} flagged, "
          f"largest {rc.get('largest_uplift_mm')} mm in layer {rc.get('largest_uplift_layer')}, {pts})")
    print(f"   T: largest uplift {rc.get('largest_uplift_mm')} mm in layer {rc.get('largest_uplift_layer')} at "
          f"{rc.get('largest_uplift_xy_mm')} mm; {rc.get('flagged_layers_count')} layers above 1e-6 mm")

    print("   stress relief on a cut block")
    blk = tmp / "process_block.stl"
    box_stl(blk, (0, 0, 0), (12, 4, 4))
    call_ok(c, "project_create", {"name": "lpbf_process_block", "description": "stress relief before the cut"})
    call_ok(c, "geometry_import", {"path": str(blk), "units": "mm", "name": "block"})
    call_ok(c, "material_define", {"material": mat})
    call_ok(c, "material_assign", {"body": "block", "material": "alsi10mg_test", "source": "user"})
    call_ok(c, "mesh_generate", {"element_size": "1 mm"})
    # no strain in z: the main flow's tensor shrinks the block so much in z that its free end ends below the plate's
    # nodes, which the tip (the largest u_z over the free end) then reads as zero (section 16.4)
    args = {"body": "block", "build_orientation": "X", "layer_thickness_sim": "1 mm", "inherent_strain": flat,
            "material": MATERIAL, "cut": CUT}
    runs = {}
    for name, extra in (("as built", {}), ("cap above", {"heat_treatment": HT})):
        v = call_ok(c, "lpbf_build_run", dict(args, label=f"block {name}", **extra), f"block {name}")
        runs[name] = wait_job(c, v.get("job_id", ""))
    r0 = (runs["as built"].get("summary") or {}).get("results") or {}
    r1 = (runs["cap above"].get("summary") or {}).get("results") or {}
    peak = (r1.get("heat_treatment") or {}).get("peak_von_mises_before_mpa", 0)  # the largest Gauss-point value
    low = dict(HT, yield_strength_at_temperature=f"{0.5 * peak:.3f} MPa")
    v = call_ok(c, "lpbf_build_run", dict(args, heat_treatment=low, label="block relieved at half the peak"), "block relieved")
    st2 = wait_job(c, v.get("job_id", ""))
    check(st2.get("state") == "succeeded", f"the relieved build succeeded ({st2.get('state')}: {json.dumps(st2.get('error'))[:300]})")
    r2 = (st2.get("summary") or {}).get("results") or {}
    s0, s1, s2 = r0.get("springback_mm", 0), r1.get("springback_mm", 9), r2.get("springback_mm", 9)
    check(abs(s1 - s0) <= 1e-9, f"a cap above every stress leaves the springback as it was ({s1} against {s0} mm)")
    check(s0 != 0 and s2 * s0 > 0 and abs(s2) < abs(s0), f"a cap at half the peak reduces the springback, same sign ({s2} against {s0} mm)")
    check(r2.get("stored_times") == r0.get("stored_times", 0) + 1, "the treatment adds one stored time")
    ht = r2.get("heat_treatment") or {}
    check(abs(ht.get("cap_mpa", 0) - 0.5 * peak) <= 1e-3 and ht.get("peak_von_mises_after_mpa", 1e9) <= ht.get("cap_mpa", 0) * (1 + 1e-9),
          f"the report gives the cap and no Gauss point above it ({ht.get('cap_mpa')} MPa, after {ht.get('peak_von_mises_after_mpa')} MPa)")
    check(ht.get("source") == HT["source"] and ht.get("provenance") == "assumed", "the treatment's source and provenance are recorded")
    print(f"   block: springback {s0:+.6f} mm as built, {s1:+.6f} mm capped above every stress, {s2:+.6f} mm relieved at "
          f"{0.5 * peak:.1f} MPa ({ht.get('newton_iterations')} iterations, {ht.get('relaxed_volume_fraction')} of the volume flowed)")

class _ThermalOnly(Exception):
    """raised after the thermal history checks when only they were asked for (--thermal)"""


def thermal_checks(c, tmp):
    """docs/contracts/lpbf-build.md section 23 through the operation (V23f): the refusals of thermal_history and what the
    build reports with it, on the bridge of the process checks assigned the library's in718_lpbf. Criteria written before
    the first run."""
    print("== the layer-lumped thermal history (section 23, V23f)")
    cells = {(i, j, k) for i in range(12) for j in range(4) for k in range(6) if k >= 4 or i < 3 or i >= 9}
    stl = tmp / "thermal_bridge.stl"
    voxel_stl(stl, cells)
    v = call_ok(c, "project_create", {"name": "lpbf_thermal_bridge", "description": "the thermal history on a bridge"})
    pdir = Path((v.get("project") or {}).get("directory", ""))
    call_ok(c, "geometry_import", {"path": str(stl), "units": "mm", "name": "bridge"})
    call_ok(c, "material_assign", {"body": "bridge", "material": "in718_lpbf", "source": "user"})
    call_ok(c, "mesh_generate", {"element_size": "1 mm"})
    base = {"body": "bridge", "build_orientation": "X", "layer_thickness_sim": "1 mm", "inherent_strain": STRAIN}
    # test process values, not a machine's: a printed layer of 0.04 mm (n = 25) and 0.2 s per printed layer, short enough
    # that the bridge (about 12 s to cool through its 6 mm in IN718) keeps heat from layer to layer
    TH = {"deposition_temperature": "solidus", "plate_temperature": "80 degC", "layer_time": "0.2 s", "printed_layer_thickness": "0.04 mm",
          "provenance": "user", "source": "test process values of lpbf-build.md V23f, not a machine's"}

    def runs():
        d = pdir / "runs"
        return sorted(p.name for p in d.iterdir()) if d.exists() else []

    def refused(args, code, what, words, op="lpbf_build_run"):
        before = runs()
        err = call_err(c, op, args, code, what)
        msg = json.dumps(err)
        check(all(w in msg for w in words), f"{what}: the refusal names {words} ({err.get('message', '')[:300]})")
        check(runs() == before, f"{what}: nothing is written ({len(runs()) - len(before)} new run directories)")
        print(f"   {what}: {err.get('code')}, {err.get('message', '')[:200]}")

    def without(*keys, **extra):
        return dict({k: v for k, v in TH.items() if k not in keys}, **extra)

    print("   refusals")
    refused(dict(base, thermal_history=without("deposition_temperature")), "INVALID_PARAMS", "no deposition temperature", ["deposition_temperature"])
    refused(dict(base, thermal_history=without("plate_temperature")), "INVALID_PARAMS", "no plate temperature", ["plate_temperature"])
    refused(dict(base, thermal_history=without("layer_time")), "PRECONDITION_FAILED", "no layer time", ["layer_time"])
    refused(dict(base, thermal_history=without(recoat_time="8 s", scan={"speed": "960 mm/s", "hatch_spacing": "0.11 mm"})),
            "INVALID_PARAMS", "both a layer time and a scan", ["layer_time", "recoat_time"])
    refused(dict(base, thermal_history=without("provenance")), "INVALID_PARAMS", "no provenance", ["provenance"])
    refused(dict(base, thermal_history=without("source")), "INVALID_PARAMS", "no source", ["source"])
    refused(dict(base, thermal_history=without("printed_layer_thickness")), "INVALID_PARAMS", "no printed layer", ["printed_layer_thickness"])
    refused(dict(base, thermal_history=without(deposition_temperature="1260 degC", plate_temperature="1300 degC")), "INVALID_PARAMS",
            "a deposition not hotter than the plate", ["deposition_temperature", "plate"])
    refused(dict(base, thermal_history=without(film_coefficient="20 W/(m^2 K)")), "PRECONDITION_FAILED", "a film without a gas temperature",
            ["gas_temperature"])
    refused(dict(base, thermal_history=without(film_coefficient=-1, gas_temperature="40 degC")), "INVALID_PARAMS", "a negative film",
            ["film_coefficient"])
    refused(dict(base, thermal_history=without(substeps=1)), "INVALID_PARAMS", "one substep", ["substeps"])
    # V23f (x), section 23.8 (R3): a temperature needs its unit; a bare number is refused by the schema, naming the key
    refused(dict(base, thermal_history=without(plate_temperature=80)), "INVALID_PARAMS", "V23f (x) a bare plate temperature",
            ["plate_temperature"])
    refused(dict(base, thermal_history=without(deposition_temperature=1533.15)), "INVALID_PARAMS", "V23f (x) a bare deposition temperature",
            ["deposition_temperature"])
    refused(dict(base, thermal_history=without(printed_layer_thickness="2 mm")), "INVALID_PARAMS", "a printed layer thicker than the simulation layer",
            ["printed_layer_thickness"])
    refused(dict(base, thermal_history=TH, adaptive_mesh={"max_element_size": "4 mm"}), "UNSUPPORTED", "an adaptive mesh",
            ["thermal_history", "hanging"])
    refused(dict(base, thermal_history=TH, mode="whole_part"), "INVALID_PARAMS", "a whole-part build", ["thermal_history", "whole"])
    for op, extra in (("lpbf_calibrate", {"strategy": "t", "measured": {"tip_uz_after_cut_x_mm": 0.1, "provenance": "user", "source": "t"}}),
                      ("lpbf_compensate", {}), ("lpbf_supports_generate", {"supports": {"type": "block"}})):
        b = {k: v for k, v in base.items() if not (op == "lpbf_calibrate" and k == "build_orientation")}
        refused(dict(b, thermal_history=TH, **extra), "INVALID_PARAMS", f"{op} with thermal_history", ["thermal_history"], op)
    for mid, words in (("alsi10mg_lpbf", ["conductivity", "specific heat", "alsi10mg_lpbf"]), ("maraging300_lpbf", ["solidus", "maraging300_lpbf"])):
        call_ok(c, "material_assign", {"body": "bridge", "material": mid, "source": "user"})
        refused(dict(base, thermal_history=TH), "PRECONDITION_FAILED", f"{mid}", words)
    call_ok(c, "material_assign", {"body": "bridge", "material": "in718_lpbf", "source": "user"})
    call_ok(c, "mesh_generate", {"element_size": "1 mm"})

    def build(args, what):
        v = call_ok(c, "lpbf_build_run", dict(args, label=what), what)
        st = wait_job(c, v.get("job_id", ""))
        check(st.get("state") == "succeeded", f"{what} succeeded ({st.get('state')}: {json.dumps(st.get('error'))[:300]})")
        return st.get("summary") or {}, v

    print("   the bridge with and without the history")
    s0, v0 = build(base, "V23f bridge without the thermal history")
    s1, v1 = build(dict(base, thermal_history=TH), "V23f bridge with the thermal history")
    r0, r1 = dict(s0.get("results") or {}), dict(s1.get("results") or {})
    th = r1.pop("thermal_history", None) or {}
    out = []
    _diff(r0, r1, "results", out)
    _diff(s0.get("warnings"), s1.get("warnings"), "warnings", out)
    m0, m1 = dict(s0.get("model") or {}), dict(s1.get("model") or {})
    mth = m1.pop("thermal_history", None)
    _diff(m0, m1, "model", out)
    check(not out and r0 and mth, f"V23f (i): every number of the results and the warnings identical without and with the history, and the model "
          f"different only by thermal_history ({out[:6]})")
    rows = th.get("rows") or []
    check(th.get("model_only") is True and th.get("coupled_to_strain") is False and th.get("ran") is True and len(rows) == 6
          and th.get("layers") == 6, f"V23f (ii): model only, not coupled, one row per layer ({th.get('model_only')}, {th.get('coupled_to_strain')}, "
          f"{len(rows)} rows)")
    inp = th.get("inputs") or {}
    check(inp.get("deposition_temperature_c") == 1260 and inp.get("deposition_temperature_from") == "material solidus"
          and "SMC-045" in inp.get("deposition_temperature_source", "") and "solidus_c" in inp.get("deposition_temperature_source", ""),
          f"V23f (iii): \"solidus\" takes the record's 1260 degC and its source ({inp.get('deposition_temperature_c')}, "
          f"{inp.get('deposition_temperature_source', '')[:120]})")
    T0, Tref = 1260 + 273.15, 80 + 273.15
    q0 = 8193 * 435 * 192e-9 * (T0 - Tref)
    L = th.get("ledger") or {}
    check(abs(L.get("deposited_j", 0) - q0) <= 1e-9 * q0, f"V23f (iv): the deposited heat is rho cp V (T0 - Tref) = {q0:.9g} J "
          f"({L.get('deposited_j')})")
    durs = [w.get("duration_s") for w in rows]
    check(len(durs) == 6 and all(isinstance(d, (int, float)) and abs(d - 25 * 0.2) <= 1e-12 * 5 for d in durs),
          f"V23f (v): each layer lasts n x layer_time = 5 s ({durs})")
    check(L.get("global_heat_balance", 1) <= 1e-9, f"V23f (vi): the ledger closes ({L.get('global_heat_balance')})")
    csv = Path(v1.get("run_directory", "")) / "thermal_history.csv"
    lines = csv.read_text().strip().splitlines() if csv.exists() else []
    same = len(lines) == 7 and lines[0].startswith("layer,time_s,duration_s")
    for w, ln in zip(rows, lines[1:]):
        f = ln.split(",")
        same &= int(f[0]) == w["layer"] and abs(float(f[1]) - w["time_s"]) <= 1e-8 * max(1, w["time_s"])
        same &= abs(float(f[5]) - w["top_max_c"]) <= 1e-8 * max(1, abs(w["top_max_c"])) and abs(float(f[18]) - w["stored_j"]) <= 1e-8 * max(1, w["stored_j"])
    check(same and (Path(v1.get("run_directory", "")) / "thermal_history.json").exists(),
          f"V23f (vii): thermal_history.csv has one row per layer with the summary's numbers, and thermal_history.json is written ({len(lines)} lines)")
    w5 = rows[4] if len(rows) > 4 else {}
    hx = (w5.get("top_max_xyz_mm") or [99])[0]
    # the mesher centres the bridge: its 12 mm run from x = -6 to 6, so midway between the legs is x = 0
    check(abs(hx) <= 1e-9 and w5.get("top_max_c", 0) > w5.get("top_mean_c", 1e9),
          f"V23f (viii): layer 5's top is hottest midway between the legs when layer 6 arrives (x {hx} mm, {w5.get('top_max_c')} against mean "
          f"{w5.get('top_mean_c')} degC)")
    warns = [w.get("code") for w in th.get("warnings") or []]
    check("THERMAL_TABLE_EXTRAPOLATED" in warns and all(w.get("code") != "THERMAL_TABLE_EXTRAPOLATED" for w in s1.get("warnings") or []),
          f"the conductivity table of in718_lpbf ends at 1093.33 degC below the solidus: warned in results.thermal_history, not in the build's warnings ({warns})")
    print(f"   bridge: tops on arrival {[round(w.get('top_mean_c', 0), 2) for w in rows]} degC (mean), layer 5's hottest "
          f"{w5.get('top_max_c')} degC at x {hx} mm; ledger deposited {L.get('deposited_j')} J, plate {L.get('plate_j')} J, "
          f"stored {L.get('stored_j')} J, balance {L.get('global_heat_balance')}; {th.get('thermal_steps')} thermal steps, {th.get('seconds')} s")

    print("   the layer time from the scan")
    TS = without("layer_time", recoat_time="0.1 s", scan={"speed": "960 mm/s", "hatch_spacing": "0.11 mm"})
    s2, _ = build(dict(base, thermal_history=TS), "V23f bridge, the layer time from the scan")
    rows2 = ((s2.get("results") or {}).get("thermal_history") or {}).get("rows") or []
    rate = 0.11e-3 * 0.96 * 0.04e-3  # hatch x speed x printed layer, m^3/s (0.11 mm, 960 mm/s, 0.04 mm)
    want = [25 * 0.1 + (24e-9 if k < 4 else 48e-9) / rate for k in range(6)]
    got = [w.get("duration_s") for w in rows2]
    check(len(got) == 6 and all(isinstance(g, (int, float)) and abs(g - x) <= 1e-12 * x for g, x in zip(got, want)),
          f"V23f (v): each layer lasts n x recoat + V_k / (hatch x speed x t_p) within 1e-12 ({got} against {want})")

    print("   the T on supports")
    tcells = {(i, j, k) for i in range(12) for j in range(4) for k in range(6) if k >= 4 or 4 <= i < 8}
    tee = tmp / "thermal_tee.stl"
    voxel_stl(tee, tcells)
    call_ok(c, "project_create", {"name": "lpbf_thermal_tee", "description": "the thermal history on supports"})
    call_ok(c, "geometry_import", {"path": str(tee), "units": "mm", "name": "tee"})
    call_ok(c, "material_assign", {"body": "tee", "material": "in718_lpbf", "source": "user"})
    call_ok(c, "mesh_generate", {"element_size": "1 mm"})
    s3, _ = build(dict(base, body="tee", supports={"type": "block"}, thermal_history=TH), "V23f the T on block supports with the history")
    r3 = s3.get("results") or {}
    th3 = r3.get("thermal_history") or {}
    L3 = th3.get("ledger") or {}
    sv = (r3.get("supports") or {}).get("volume_mm3") or 0
    q3 = 8193 * 435 * (160 + sv) * 1e-9 * (T0 - Tref)
    check(th3.get("ran") is True and sv > 0 and abs(L3.get("deposited_j", 0) - q3) <= 1e-9 * q3 and L3.get("global_heat_balance", 1) <= 1e-9,
          f"V23f (ix): on supports the deposited heat counts them at their capacity fraction ({L3.get('deposited_j')} J against "
          f"rho cp (160 + {sv}) mm^3 (T0 - Tref) = {q3:.9g} J) and the ledger closes ({L3.get('global_heat_balance')})")
    print(f"   T on supports: support volume {sv} mm^3, deposited {L3.get('deposited_j')} J, {th3.get('elements_deposited')} elements, "
          f"late {th3.get('elements_late')}, never {th3.get('elements_never')}, hottest top {(th3.get('hottest_top_on_arrival') or {}).get('temperature_c')} degC")


class _ServiceOnly(Exception):
    """raised after the service checks when only they were asked for (--service)"""


def service_checks(c, tmp):
    """docs/contracts/lpbf-build.md section 19 through the operation: V19a against analysis_run, the refusals of V19d and
    the record of V19f. Criteria written before the first run."""
    print("== the service stage: the as-built part under its service loads (section 19)")
    # the library's AlSi10Mg as built: a yield strength with its published source (273 MPa) and an inferred hardening
    mat_id = "alsi10mg_lpbf"
    zero = {"exx": 0.0, "eyy": 0.0, "ezz": 0.0, "provenance": "user", "source": "zero: the build leaves no residual stress (V19a)"}
    mild = {"exx": -1e-4, "eyy": -1e-4, "ezz": -2e-4, "provenance": "user", "source": "a test tensor, not a calibration"}

    def project(name, lo, hi):
        stl = tmp / f"{name}.stl"
        box_stl(stl, lo, hi)
        v = call_ok(c, "project_create", {"name": name, "description": "the service stage"})
        call_ok(c, "geometry_import", {"path": str(stl), "units": "mm", "name": "block"})
        call_ok(c, "material_assign", {"body": "block", "material": mat_id, "source": "user"})
        call_ok(c, "mesh_generate", {"element_size": "1 mm"})
        for sel, q in (("root", {"plane": {"axis": "x", "at": "min"}}), ("tip", {"plane": {"axis": "x", "at": "max"}}),
                       ("top", {"plane": {"axis": "z", "at": "max"}}), ("bottom", {"plane": {"axis": "z", "at": "min"}})):
            call_ok(c, "selection_create", {"name": sel, "query": q, "body": "block", "source": "user"})
        return Path((v.get("project") or {}).get("directory", ""))

    def runs(pdir):
        d = pdir / "runs"
        return sorted(p.name for p in d.iterdir()) if d.exists() else []

    def refused(pdir, args, code, what, words):
        before = runs(pdir)
        err = call_err(c, "lpbf_build_run", args, code, what)
        msg = json.dumps(err)
        check(all(w in msg for w in words), f"{what}: the refusal names {words} ({err.get('message', '')[:300]})")
        check(runs(pdir) == before, f"{what}: nothing is written ({len(runs(pdir)) - len(before)} new run directories)")
        print(f"   {what}: {err.get('code')}, {err.get('message', '')[:260]}")
        return err

    def build(args, what):
        v = call_ok(c, "lpbf_build_run", dict(args, label=what), what)
        st = wait_job(c, v.get("job_id", ""))
        check(st.get("state") == "succeeded", f"{what} succeeded ({st.get('state')}: {json.dumps(st.get('error'))[:300]})")
        return st.get("summary") or {}, v

    base = {"body": "block", "build_orientation": "X", "layer_thickness_sim": "1 mm"}
    pdir = project("lpbf_service_block", (0, 0, 0), (10, 3, 4))
    print("   V19d: refusals")
    refused(pdir, dict(base, inherent_strain=zero, service={}), "INSUFFICIENT_CONSTRAINTS", "V19d service with no supports", ["service stage"])
    call_ok(c, "boundary_apply", {"name": "clamp", "kind": "fixed", "selection": "root", "source": "user", "description": "clamped in service"})
    refused(pdir, dict(base, inherent_strain=zero, service={}), "PRECONDITION_FAILED", "V19d service with no load", ["needs a load"])
    call_ok(c, "boundary_apply", {"name": "push", "kind": "force", "selection": "tip", "force": [0, 0, "-100 N"], "source": "user"})
    refused(pdir, dict(base, inherent_strain=zero, service={}, adaptive_mesh={"max_element_size": "2 mm"}), "UNSUPPORTED",
            "V19d service with adaptive_mesh", ["adaptive_mesh"])
    before = runs(pdir)
    call_err(c, "lpbf_compensate", dict(base, inherent_strain=mild, service={}), "INVALID_PARAMS", "V19d service given to lpbf_compensate")
    check(runs(pdir) == before, "V19d lpbf_compensate with service: nothing is written")

    print("   V19a through the operation: analysis_run against the service stage with a zero inherent strain")
    for grav in (False, True):
        if grav:
            call_ok(c, "boundary_apply", {"name": "weight", "kind": "gravity", "acceleration": [0, 0, -9.81], "source": "user"})
        v = call_ok(c, "analysis_run", {"label": f"static, gravity {grav}"}, "analysis_run static")
        st = wait_job(c, v.get("job_id", ""))
        check(st.get("state") == "succeeded", f"the static analysis succeeded ({st.get('state')})")
        ss = st.get("summary") or {}
        sm, _ = build(dict(base, inherent_strain=zero, service={}), f"service with zero strain, gravity {grav}")
        sv = (sm.get("results") or {}).get("service") or {}
        ua, ub = (ss.get("displacement") or {}).get("max_magnitude_mm"), sv.get("max_displacement_service_only_mm")
        pa, pb = (ss.get("von_mises") or {}).get("gauss_point_max_mpa"), (sv.get("peak_von_mises_service_only") or {}).get("value_mpa")
        ok = None not in (ua, ub, pa, pb) and abs(ua - ub) <= 1e-8 * abs(ua) and abs(pa - pb) <= 1e-8 * abs(pa)
        check(ok, f"V19a through the operation, gravity {'on' if grav else 'off'}: largest displacement {ub} against {ua} mm, "
                  f"Gauss-point peak {pb} against {pa} MPa (1e-8)")
        print(f"   gravity {'on' if grav else 'off'}: displacement {ub!r} mm (static {ua!r}), peak {pb!r} MPa (static {pa!r}), "
              f"weight {(sv.get('loads') or {}).get('weight_n')}")

    print("   V19f: the record, with and without service")
    sw, _ = build(dict(base, inherent_strain=STRAIN), "the block without service")
    sm, vm = build(dict(base, inherent_strain=STRAIN, service={}), "the block with service")
    r0, r1 = sw.get("results") or {}, sm.get("results") or {}
    sv = r1.get("service") or {}
    need = ["stage", "stage_index", "stored_time_index", "label", "label_reason", "release", "fixture", "loads", "applied_resultant_n",
            "reaction_resultant_n", "balance_relative", "peak_von_mises", "peak_von_mises_service_only", "peak_von_mises_residual_only",
            "yield", "plastic_strain", "max_displacement_mm", "max_displacement_service_only_mm", "nominal_static", "solves",
            "equilibrium_error_last_solve"]
    missing = [k for k in need if k not in sv]
    pk = sv.get("peak_von_mises") or {}
    check(not missing and all(k in pk for k in ("total_mpa", "service_only_mpa", "residual_only_mpa", "element_centre_mm", "gauss_point_mm")),
          f"V19f: results.service carries every field (missing {missing}, peak {sorted(pk)})")
    y = sv.get("yield") or {}
    # amended 2026-11-07 by section 22.2 (V22b): alsi10mg_lpbf states its yield along (283 MPa) and across (263 MPa) the
    # layers, and the check takes the lower; the record's single value (273 MPa) and its note stay in yield.isotropic
    yi = y.get("isotropic") or {}
    check(sv.get("label") == "model_only" and "distortion" in sv.get("label_reason", "") and y.get("source", "").startswith("Renishaw")
          and y.get("material") == mat_id and abs(y.get("yield_strength_mpa", 0) - 263) <= 1e-9
          and abs(y.get("margin_mpa", 0) - (263 - pk.get("total_mpa", 0))) <= 1e-9 and "(Z" in y.get("governing_direction", "")
          and abs(yi.get("yield_strength_mpa", 0) - 273) <= 1e-9,
          f"V19f (amended 2026-11-07): labelled model_only with its reason, the yield across the layers with its source and the margin "
          f"({sv.get('label')}, {y})")
    # amended 2026-11-05 after the review (section 19): converged, the as-built stored time and the yield's note (in isotropic
    # since 2026-11-07)
    check(sv.get("converged") is True and sv.get("as_built_time_index") == sv.get("stored_time_index", -9) - 1
          and yi.get("note") == "Mean of XY and Z.",
          f"V19f: converged, the as-built stored time just before the service one, the yield's note ({sv.get('converged')}, "
          f"{sv.get('as_built_time_index')} and {sv.get('stored_time_index')}, {yi.get('note')!r})")
    check(r1.get("stored_times") == r0.get("stored_times", 0) + 1 and sv.get("stored_time_index") == r1.get("stored_times", 0) - 1
          and sv.get("stage") == "service" and sv.get("stage_index") == 3,
          f"V19f: one more stored time, the last, stage 3 named service ({r0.get('stored_times')} then {r1.get('stored_times')}, index "
          f"{sv.get('stored_time_index')})")
    out = []
    _diff({k: v for k, v in r0.items() if k not in ("service", "stored_times")}, {k: v for k, v in r1.items() if k not in ("service", "stored_times")},
          "results", out)
    check(not out, f"V19f: every other key of the results equals the build without service ({out[:4]})")
    ap, re_ = sv.get("applied_resultant_n") or [0, 0, 0], sv.get("reaction_resultant_n") or [9, 9, 9]
    bal = sum((a + b) ** 2 for a, b in zip(ap, re_)) ** 0.5
    check(bal <= 1e-9 * sum(a * a for a in ap) ** 0.5, f"V19f: the reactions balance the applied loads ({re_} against {ap} N)")
    rl = sv.get("release") or {}
    check(rl.get("released_from_plate") is True and (rl.get("hold_reaction_after_release_n") or 1) <= 1e-9 * (rl.get("largest_released_nodal_force_n") or 0),
          f"the block is taken off the plate and the hold carries nothing after it ({rl})")
    nvt = Path(vm.get("run_directory", "")) / "results.nvt"
    hdr = read_results_header(nvt) if nvt.exists() else None
    check(hdr is not None and hdr.get("noutputs") == r1.get("stored_times"), f"results.nvt holds the service stored time "
          f"({(hdr or {}).get('noutputs')} stored times)")
    print(f"   block with service: peak {pk.get('total_mpa')} MPa total ({pk.get('residual_only_mpa')} residual, {pk.get('service_only_mpa')} load) "
          f"at {pk.get('gauss_point_mm')} mm, yield margin {y.get('margin_mpa')} MPa, reserve {y.get('reserve_factor')}, released "
          f"{rl.get('largest_released_nodal_force_n')} N, nominal peak {(sv.get('nominal_static') or {}).get('peak_von_mises_gauss_point_mpa')} MPa")

    print("   V19f: plasticity under the load")
    plastic, plastic_warn = {}, {}
    for name, f in (("below yield", "-100 N"), ("above yield", "-400 N")):
        call_ok(c, "boundary_apply", {"name": "push", "kind": "force", "selection": "tip", "force": [0, 0, f], "source": "user", "replace": True})
        # the modified Newton loop of section 9 on a load that yields needs about 100 iterations here, more than the default 80
        sp, _ = build(dict(base, inherent_strain=mild, plasticity={"max_iterations": 200}, service={}), f"plastic service {name}")
        plastic[name] = ((sp.get("results") or {}).get("service") or {})
        plastic_warn[name] = [w for w in sp.get("warnings") or [] if w.get("code") == "SERVICE_YIELD_EXCEEDED"]
        # V19f as amended on 2026-11-05: a plastic build balances within sqrt(N) times the stage's last Newton residual
        # (the sum of the accepted residual over N nodes), plus 1e-9 of the applied resultant, when the build added no
        # plastic strain of its own
        q = plastic[name]
        ap, re_ = q.get("applied_resultant_n") or [0, 0, 0], q.get("reaction_resultant_n") or [9, 9, 9]
        imb = sum((x + z) ** 2 for x, z in zip(ap, re_)) ** 0.5
        nodes = (sp.get("model") or {}).get("nodes") or 0
        r_last = q.get("last_newton_residual_n")
        build_plastic = ((sp.get("results") or {}).get("plasticity") or {}).get("peak_equivalent_plastic_strain")
        bound = (nodes ** 0.5) * (r_last if r_last is not None else float("inf")) + 1e-9 * sum(x * x for x in ap) ** 0.5
        check(build_plastic == 0 and nodes > 0 and imb <= bound,
              f"V19f (amended): the plastic service {name} balances within sqrt(N) r ({imb:.3e} N against {bound:.3e} N, N {nodes}, "
              f"r {r_last}, the build's own plastic strain {build_plastic})")
        print(f"   plastic service {name}: imbalance {imb:.3e} N ({q.get('balance_relative')} relative), bound sqrt({nodes}) x {r_last} "
              f"= {bound:.3e} N, {q.get('newton_iterations')} iterations")
    pb, pa = (plastic["below yield"].get("plastic_strain") or {}), (plastic["above yield"].get("plastic_strain") or {})
    check(pb.get("added_peak") == 0 and (pa.get("added_peak") or 0) > 0 and pa.get("load_yielded_the_part") is True,
          f"V19f: a load below the yield adds no plastic strain and one above it adds some ({pb.get('added_peak')}, {pa.get('added_peak')})")
    print(f"   plastic: 100 N adds {pb.get('added_peak')}, 400 N adds {pa.get('added_peak')} (peak "
          f"{(plastic['above yield'].get('peak_von_mises') or {}).get('total_mpa')} MPa, {plastic['above yield'].get('newton_iterations')} iterations)")
    # V22b (vi) as amended after its first run (lpbf-build.md section 22.5): the load that yields the part, read on V19f's block
    wa = plastic_warn.get("above yield") or []
    msg = wa[0].get("message", "") if len(wa) == 1 else ""
    print(f"   V22b (vi): 400 N on V19f's block, {len(wa)} SERVICE_YIELD_EXCEEDED: {msg[-240:]}")
    check(len(wa) == 1 and (pa.get("added_peak") or 0) > 0 and pa.get("load_yielded_the_part") is True
          and "the load yielded the part" in msg and "273" in msg,
          f"V22b (vi), amended: the load that yields V19f's block, and its warning says the load yielded the part and names J2's 273 MPa "
          f"({json.dumps(pa)[:200]}, {msg})")

    print("   V19h: a service step that does not converge keeps the build")
    few = dict(base, inherent_strain=mild, plasticity={"max_iterations": 20})
    sn, _ = build(few, "plastic build, 20 iterations, without service")
    sf, vf = build(dict(few, service={}), "plastic service above yield, 20 iterations")
    rn, rf = sn.get("results") or {}, sf.get("results") or {}
    q = rf.get("service") or {}
    check(q.get("converged") is False and q.get("stopped_in") == "load" and q.get("max_iterations") == 20
          and (q.get("newton_iterations") or 0) >= 20 and (q.get("last_newton_residual_n") or 0) > 0
          and "did not converge" in (q.get("error") or ""),
          f"V19h: converged false, stopped in the load after its iterations, with the residual and the message ({json.dumps(q)[:500]})")
    absent = [k for k in ("peak_von_mises", "yield", "plastic_strain", "max_displacement_mm", "reaction_resultant_n", "nominal_static") if k in q]
    check(not absent, f"V19h: nothing measured on the unconverged state ({absent})")
    wn = [w for w in sf.get("warnings") or [] if w.get("code") == "SERVICE_NOT_CONVERGED"]
    check(len(wn) == 1 and "plasticity.max_iterations" in wn[0].get("message", ""),
          f"V19h: a SERVICE_NOT_CONVERGED warning naming plasticity.max_iterations ({wn})")
    nvt = Path(vf.get("run_directory", "")) / "results.nvt"
    hdr = read_results_header(nvt) if nvt.exists() else None
    check(rf.get("stored_times") == rn.get("stored_times") and hdr is not None and hdr.get("noutputs") == rn.get("stored_times")
          and "stored_time_index" not in q and q.get("as_built_time_index") == (rn.get("stored_times") or 0) - 1,
          f"V19h: the build's stored times only ({rn.get('stored_times')} without service, {rf.get('stored_times')} with, results.nvt "
          f"{(hdr or {}).get('noutputs')})")
    out = []
    _diff({k: v for k, v in rn.items() if k != "service"}, {k: v for k, v in rf.items() if k != "service"}, "results", out)
    check(not out, f"V19h: every other key of the results equals the build without service ({out[:4]})")
    print(f"   20 iterations: {q.get('stopped_in')} step, {q.get('newton_iterations')} iterations, residual {q.get('last_newton_residual_n')} N; "
          f"{(wn[0].get('message') if wn else '')[:200]}")

    print("   V22b: a column loaded along the build direction against the lower directional yield (section 22.2)")
    for mat in (mat_id, "ti_cp_lpbf"):
        stl = tmp / f"column_{mat}.stl"
        box_stl(stl, (0, 0, 0), (2, 2, 10))
        call_ok(c, "project_create", {"name": f"lpbf_service_column_{mat}", "description": "a column pulled along the build direction"})
        call_ok(c, "geometry_import", {"path": str(stl), "units": "mm", "name": "block"})
        call_ok(c, "material_assign", {"body": "block", "material": mat, "source": "user"})
        call_ok(c, "mesh_generate", {"element_size": "1 mm"})
        for sel, q in (("xmin", {"plane": {"axis": "x", "at": "min"}}), ("ymin", {"plane": {"axis": "y", "at": "min"}}),
                       ("zmin", {"plane": {"axis": "z", "at": "min"}}), ("top", {"plane": {"axis": "z", "at": "max"}})):
            call_ok(c, "selection_create", {"name": sel, "query": q, "body": "block", "source": "user"})
        for sel in ("xmin", "ymin", "zmin"):  # each face held in its normal only: the uniaxial state
            call_ok(c, "boundary_apply", {"name": f"sym_{sel}", "kind": "frictionless_support", "selection": sel, "source": "user"})
        loads = (1072.0, 1000.0) if mat == mat_id else (1072.0,)
        for F in loads:
            call_ok(c, "boundary_apply", {"name": "pull", "kind": "force", "selection": "top", "force": [0, 0, f"{F} N"], "source": "user",
                                          "replace": True})
            sc_, _ = build(dict(base, inherent_strain=zero, service={}), f"V22b column in {mat}, {F} N along z")
            q = (sc_.get("results") or {}).get("service") or {}
            yv, pv = q.get("yield") or {}, (q.get("peak_von_mises") or {}).get("total_mpa")
            sig = F / 4.0  # MPa: N over 4 mm^2
            warn_y = [w for w in sc_.get("warnings") or [] if w.get("code") == "SERVICE_YIELD_EXCEEDED"]
            print(f"   {mat}, {F} N: peak {pv!r} MPa against F/A {sig}; yield {yv.get('yield_strength_mpa')} MPa "
                  f"({yv.get('governing_direction')}), margin {yv.get('margin_mpa')!r}, reserve {yv.get('reserve_factor')!r}, result "
                  f"{yv.get('result')}, isotropic {(yv.get('isotropic') or {}).get('margin_mpa')!r}; {len(warn_y)} warning(s)")
            ok_peak = isinstance(pv, (int, float)) and abs(pv - sig) <= 1e-9 * sig
            if mat == mat_id:
                Yz, Yi = 263.0, 273.0
                iso = yv.get("isotropic") or {}
                dj = yv.get("directional") or {}
                common = (ok_peak and "(Z" in yv.get("governing_direction", "") and abs(yv.get("yield_strength_mpa", 0) - Yz) <= 1e-9
                          and abs(yv.get("margin_mpa", 1e9) - (Yz - sig)) <= 1e-9 * Yz
                          and abs(yv.get("reserve_factor", 0) / (Yz / sig) - 1) <= 1e-12
                          and dj.get("along_layers_xy_mpa") == 283 and dj.get("across_layers_z_mpa") == 263
                          and abs(iso.get("yield_strength_mpa", 0) - Yi) <= 1e-9 and abs(iso.get("margin_mpa", 1e9) - (Yi - sig)) <= 1e-9 * Yi)
                if F > 1050:
                    check(common and yv.get("result") == "exceeded" and iso.get("result") == "below" and len(warn_y) == 1
                          and "263" in warn_y[0].get("message", "") and "(Z" in warn_y[0].get("message", ""),
                          f"V22b (i): 268 MPa along z exceeds the 263 MPa across the layers, margin -5, the isotropic 273 MPa below "
                          f"({json.dumps(yv)[:600]}, {warn_y})")
                else:
                    check(common and yv.get("result") == "below" and not warn_y,
                          f"V22b (ii): 250 MPa along z is below the 263 MPa, margin 13, no warning ({json.dumps(yv)[:400]}, {warn_y})")
            else:
                check(ok_peak and abs(yv.get("yield_strength_mpa", 0) - 560) <= 1e-9 and "directional" not in yv and "governing_direction" not in yv
                      and "isotropic" not in yv and abs(yv.get("margin_mpa", 1e9) - (560 - sig)) <= 1e-9 * 560,
                      f"V22b (iii): ti_cp_lpbf states one value, the check is as before ({json.dumps(yv)[:400]})")
        if mat != mat_id:
            continue
        # V22b (v), section 22.5: with plasticity on, SERVICE_YIELD_EXCEEDED says what J2, at the record's 273 MPa, did ((vi), as
        # amended after its first run, reads V19f's plastic block above)
        for F, pl, rel in ((1072.0, {}, 1e-9),):
            call_ok(c, "boundary_apply", {"name": "pull", "kind": "force", "selection": "top", "force": [0, 0, f"{F} N"], "source": "user",
                                          "replace": True})
            sp_, _ = build(dict(base, inherent_strain=zero, plasticity=pl, service={}), f"V22b column in {mat}, {F} N along z, plastic")
            q = (sp_.get("results") or {}).get("service") or {}
            yv, pv = q.get("yield") or {}, (q.get("peak_von_mises") or {}).get("total_mpa")
            ps, plr = q.get("plastic_strain") or {}, (sp_.get("results") or {}).get("plasticity") or {}
            warn_y = [w for w in sp_.get("warnings") or [] if w.get("code") == "SERVICE_YIELD_EXCEEDED"]
            msg = warn_y[0].get("message", "") if len(warn_y) == 1 else ""
            sig = F / 4.0
            print(f"   {mat}, {F} N, plasticity {pl}: peak {pv!r} MPa against F/A {sig}; J2 at {plr.get('yield_strength_mpa')} MPa, yielded "
                  f"{plr.get('yielded')}; added plastic strain {ps.get('added_peak')!r}; {len(warn_y)} warning(s): {msg[-260:]}")
            ok_peak = isinstance(pv, (int, float)) and abs(pv - sig) <= rel * sig
            check(ok_peak and plr.get("yielded") is False and plr.get("yield_strength_mpa") == 273 and ps.get("added_peak") == 0
                  and ps.get("load_yielded_the_part") is False and yv.get("result") == "exceeded" and yv.get("yield_strength_mpa") == 263
                  and "263" in msg and "(Z" in msg and "273" in msg and "added no plastic strain" in msg
                  and "the part yielded" not in msg and "the load yielded" not in msg,
                  f"V22b (v): 268 MPa with J2 at 273 MPa: J2 does not yield, and the warning names 263 MPa (Z) and J2's 273 MPa and "
                  f"says the load added no plastic strain ({pv!r}, {json.dumps(ps)[:200]}, {msg})")

    print("   V19d: conditions on what the cut and the support removal take away")
    pdir = project("lpbf_service_cut", (0, 0, 0), (12, 4, 4))
    call_ok(c, "boundary_apply", {"name": "clamp", "kind": "fixed", "selection": "root", "source": "user"})
    call_ok(c, "boundary_apply", {"name": "end_load", "kind": "force", "selection": "tip", "force": [0, 0, "-50 N"], "source": "user"})
    refused(pdir, dict(base, inherent_strain=mild, cut=CUT, service={}), "PRECONDITION_FAILED", "V19d a load partly on the kerf",
            ["end_load", "the cut"])
    call_ok(c, "boundary_remove", {"name": "end_load"})
    call_ok(c, "boundary_apply", {"name": "top_load", "kind": "force", "selection": "top", "force": [0, 0, "-50 N"], "source": "user"})
    sc, _ = build(dict(base, inherent_strain=mild, cut=CUT, service={}), "the cut cantilever in service")
    scv = (sc.get("results") or {}).get("service") or {}
    check((scv.get("release") or {}).get("released_from_plate") is True, f"the cut cantilever is taken off the plate ({scv.get('release')})")
    pdir = project("lpbf_service_explicit", (0, 0, 0), (10, 3, 5))
    sup = {"type": "explicit", "region_mm": [-100, -100, -1, 100, 100, 1.0], "provenance": "user", "source": "the lowest millimetre, a test region"}
    call_ok(c, "boundary_apply", {"name": "bolted", "kind": "fixed", "selection": "bottom", "source": "user"})
    call_ok(c, "boundary_apply", {"name": "push", "kind": "force", "selection": "top", "force": [0, 0, "-50 N"], "source": "user"})
    refused(pdir, dict(base, inherent_strain=mild, supports=dict(sup, remove=False), service={}), "PRECONDITION_FAILED",
            "V19d supports that stay on", ["supports.remove"])
    refused(pdir, dict(base, inherent_strain=mild, supports=dict(sup, remove=True), service={}), "PRECONDITION_FAILED",
            "V19d a fixed selection wholly on an explicit support region", ["bolted", "all ", "support removal"])


class _SupportsOnly(Exception):
    """raised after the supports' index checks when only they were asked for (--supports)"""


def support_failure_checks(c, tmp):
    """docs/contracts/supports.md section 6, F4 through the operation: the index against the strength, its recomputation from
    results.nvt, the warning, and the cases it is not computed for. Criteria written before the first run."""
    print("== will the supports fail: the wall-stress index through the operation (supports.md section 6, F4)")
    slab = {(i, j, k) for i in range(12) for j in range(4) for k in range(2)}
    stl = tmp / "f4_slab.stl"
    voxel_stl(stl, slab)
    call_ok(c, "project_create", {"name": "lpbf_support_index", "description": "a slab on block supports alone"})
    call_ok(c, "geometry_import", {"path": str(stl), "units": "mm", "name": "slab"})
    call_ok(c, "geometry_place", {"body": "slab", "z_offset": "4 mm"})
    for mid, y in (("f4_yield200", 200e6), ("f4_yield400", 400e6), ("f4_yield100", 100e6), ("f4_noyield", None)):
        rec = {"id": mid, "name": f"F4 test material {mid}", "family": "metal", "status": "user_supplied", "processes": ["lpbf"],
               "provenance": "test values of supports.md F4, not a material", "density_kg_m3": {"value": 2680},
               "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}
        if y:
            rec["yield_strength_pa"] = {"value": y}
        call_ok(c, "material_define", {"material": rec})
    block = {"type": "block", "remove": True, "height_above_plate": "4 mm", "wall_thickness": "0.5 mm", "spacing": "2 mm",
             "provenance": "user", "source": "the block walls of supports.md S5b, a test geometry"}
    req = {"body": "slab", "build_orientation": "X", "layer_thickness_sim": "1 mm", "inherent_strain": STRAIN}

    def build(mat, sup, what):
        call_ok(c, "material_assign", {"body": "slab", "material": mat, "source": "user"})
        call_ok(c, "mesh_generate", {"element_size": "1 mm"})
        v = call_ok(c, "lpbf_build_run", dict(req, supports=sup, label=what), what)
        st = wait_job(c, v.get("job_id", ""))
        check(st.get("state") == "succeeded", f"{what} succeeded ({st.get('state')}: {json.dumps(st.get('error'))[:300]})")
        return st.get("summary") or {}, v

    s2, v2 = build("f4_yield200", block, "F4 the slab on block supports, yield 200 MPa")
    s4, _ = build("f4_yield400", block, "F4 the slab on block supports, yield 400 MPa")
    f2 = ((s2.get("results") or {}).get("supports") or {}).get("failure") or {}
    f4 = ((s4.get("results") or {}).get("supports") or {}).get("failure") or {}
    pairs = [("largest_index", f2.get("largest_index"), f4.get("largest_index")),
             ("tension.index", (f2.get("tension") or {}).get("index"), (f4.get("tension") or {}).get("index")),
             ("compression.index", (f2.get("compression") or {}).get("index"), (f4.get("compression") or {}).get("index")),
             ("at_removal.tear_off_index", (f2.get("at_removal") or {}).get("tear_off_index"), (f4.get("at_removal") or {}).get("tear_off_index"))]
    pairs += [(f"bands[{i}].largest_index", a.get("largest_index"), b.get("largest_index"))
              for i, (a, b) in enumerate(zip(f2.get("bands") or [], f4.get("bands") or []))]
    bad = [n for n, a, b in pairs if not (isinstance(a, float) and isinstance(b, float) and abs(b - a / 2) <= 1e-12 * abs(a / 2))]
    check(f2.get("computed") is True and f4.get("computed") is True and not bad,
          f"F4: every index at 400 MPa is half the index at 200 MPa within 1e-12 ({bad}, {pairs[:4]})")
    # F4 as tightened after the review (supports.md section 6, 2026-11-07): every number of results.checks and of
    # supports.failure is compared too, but each material's own yield and the indices (compared as halves above)
    def _f4_strip(summary):
        r = json.loads(json.dumps(summary.get("results") or {}))
        y = (r.get("checks") or {}).get("yield")
        if isinstance(y, dict):
            y.pop("yield_strength_mpa", None)
        f = (r.get("supports") or {}).get("failure")
        if isinstance(f, dict):
            f.pop("largest_index", None)
            if isinstance(f.get("strength"), dict):
                f["strength"].pop("value_mpa", None)
            for k in ("tension", "compression", "first_exceeded"):
                if isinstance(f.get(k), dict):
                    f[k].pop("index", None)
            if isinstance(f.get("at_removal"), dict):
                f["at_removal"].pop("tear_off_index", None)
            for b in f.get("bands") or []:
                b.pop("largest_index", None)
        return r
    r2, r4 = _f4_strip(s2), _f4_strip(s4)
    out = []
    _diff(r2, r4, "results", out)
    check(not out and "checks" in r2 and "failure" in (r2.get("supports") or {}),
          f"F4 (tightened): every other number of results is identical, results.checks and supports.failure included, but each "
          f"material's own yield and the indices ({out[:4]})")
    # the recomputation from results.nvt: the element stresses at the stored times before the removal
    nvt = Path(v2.get("run_directory", "")) / "results.nvt"
    hdr = read_results_header(nvt) if nvt.exists() else {}
    ne, no = (hdr or {}).get("nelems", 0), (hdr or {}).get("noutputs", 0)
    grp = read_results_array(nvt, "elem_group") or []
    es = read_results_array(nvt, "mech_stress_element") or []
    bands = (((s2.get("results") or {}).get("supports") or {}).get("homogenised") or {}).get("bands") or []
    az = bands[0].get("area_fraction_z") if len(bands) == 1 else None
    S = (f2.get("strength") or {}).get("value_mpa")
    worst = 0.0
    if az and S and ne and no and len(es) == 6 * no * ne:
        for i in range(no - 1):  # the last stored time is the support removal
            for e in range(ne):
                if grp[e] in (1, 5):
                    worst = max(worst, abs(es[6 * (i * ne + e) + 2]) / az / (S * 1e6))
    li = f2.get("largest_index") or 0
    print(f"   F4: recomputed from results.nvt over {no - 1} stored times before the removal: {worst!r} against {li!r}")
    check(worst > 0 and abs(worst - li) <= 1e-12 * li,
          f"F4: the largest index {li!r} equals its recomputation from results.nvt {worst!r} (1e-12; a_z {az}, {len(bands)} band, {no} stored times)")
    # F4f (supports.md section 6, after the review): the side with the larger index names its band and the transverse shear
    # it leaves out, read back from results.nvt at that element and the stored time where its index stands
    t2, c2 = f2.get("tension") or {}, f2.get("compression") or {}
    side = "tension" if (t2.get("index") or 0) >= (c2.get("index") or 0) else "compression"
    q, other = (t2, c2) if side == "tension" else (c2, t2)
    ar = f2.get("at_removal") or {}
    e, qi, at_time, shear = q.get("element"), q.get("index") or 0, None, None
    if isinstance(e, int) and 0 <= e < ne and az and S and len(es) == 6 * no * ne:
        for i in range(no - 1):
            v = es[6 * (i * ne + e) + 2] / az / (S * 1e6)
            if abs(abs(v) - qi) <= 1e-12 * qi and (v > 0) == (side == "tension"):
                at_time = i
                break
    if at_time is not None:
        shear = math.hypot(es[6 * (at_time * ne + e) + 4], es[6 * (at_time * ne + e) + 5]) / 1e6
    ts = q.get("transverse_shear_mpa")
    b0 = (f2.get("bands") or [{}])[0]
    print(f"   F4f: the {side} element {e} at stored time {at_time}: transverse shear {ts!r} MPa against {shear!r} from results.nvt; "
          f"band {q.get('band')!r} ({q.get('band_depth') or q.get('band_depth_below_part_mm')}), a_z {q.get('area_fraction_z')!r}; "
          f"its wall stress {q.get('wall_stress_mpa')!r} MPa")
    check(shear is not None and isinstance(ts, (int, float)) and abs(ts - shear) <= 1e-12 * abs(shear) + 1e-9
          and q.get("area_fraction_z") == b0.get("area_fraction_z") and abs((b0.get("area_fraction_z") or 0) - 0.4375) <= 1e-12
          and q.get("band") == 0 and "whole column" in (q.get("band_depth") or "")
          and "band" in other and "area_fraction_z" in other and "band" in ar and "area_fraction_z" in ar,
          f"F4f: the {side} part's transverse shear equals results.nvt's at its element and stored time, and it, the other part "
          f"and at_removal name their band and a_z ({json.dumps(q)[:300]}; {json.dumps(other)[:160]}; {json.dumps(ar)[:160]})")
    w2 = [w for w in s2.get("warnings") or [] if w.get("code") == "SUPPORT_MAY_FAIL"]
    w4 = [w for w in s4.get("warnings") or [] if w.get("code") == "SUPPORT_MAY_FAIL"]
    check(len(w2) == (1 if li > 1 else 0) and len(w4) == (1 if (f4.get("largest_index") or 0) > 1 else 0),
          f"F4: SUPPORT_MAY_FAIL exactly when the largest index is above 1 ({li}, {len(w2)}; {f4.get('largest_index')}, {len(w4)})")
    # added on 2026-11-07 after F4's first run, which found both builds below 1 and so never raised the warning: the same
    # slab at 100 MPa, its index twice the 200 MPa build's, raises SUPPORT_MAY_FAIL once and names where it first passed 1
    s1, _ = build("f4_yield100", block, "F4 the slab on block supports, yield 100 MPa")
    f1 = ((s1.get("results") or {}).get("supports") or {}).get("failure") or {}
    l1 = f1.get("largest_index") or 0
    w1 = [w for w in s1.get("warnings") or [] if w.get("code") == "SUPPORT_MAY_FAIL"]
    fe1 = f1.get("first_exceeded")
    check(abs(l1 - 2 * li) <= 1e-12 * 2 * li and (l1 > 1) == (len(w1) == 1) and len(w1) <= 1
          and (l1 <= 1 or (isinstance(fe1, dict) and fe1.get("index", 0) > 1 and "when" in fe1)),
          f"F4 (added after its first run): at 100 MPa the index is {l1!r}, twice {li!r}; SUPPORT_MAY_FAIL {len(w1)} time(s); "
          f"first exceeded {json.dumps(fe1)[:200]}")
    print(f"   F4 at 100 MPa: largest index {l1!r}, first exceeded {json.dumps(fe1)[:240]}; "
          f"{(w1[0].get('message') if w1 else 'no warning')[:300]}")
    # F5 was not met (supports.md section 6, 2026-11-07), and its label was amended after the review of the same day: every
    # computed build labels the index an elastic estimate of sigma_zz alone, not a bound
    lab = "elastic_sigma_zz_estimate"
    badl = [f.get("label") for f in (f1, f2, f4) if not (f.get("label") == lab and "F5" in f.get("label_reason", "")
            and "transverse shear" in f.get("label_reason", "") and "not a bound" in f.get("label_reason", "")
            and "transverse shear" in f.get("not_covered", ""))]
    check(not badl, f"F4 (the label as amended): {lab} in every computed build, its reason naming F5, the transverse shear and "
                    f"that it is not a bound, not_covered naming the transverse shear ({badl}; {f2.get('label_reason', '')[:200]})")
    print(f"   F4: largest index {li:.6g} at 200 MPa ({(f2.get('tension') or {}).get('wall_stress_mpa')} MPa in tension, "
          f"{(f2.get('compression') or {}).get('wall_stress_mpa')} MPa in compression), {f4.get('largest_index')!r} at 400 MPa; tear-off "
          f"index {(f2.get('at_removal') or {}).get('tear_off_index')!r} over {(f2.get('at_removal') or {}).get('interface_elements')} "
          f"interface elements; a_z {az}; first exceeded {json.dumps(f2.get('first_exceeded'))[:200]}")
    for mat, sup, words, what in (
            ("f4_yield200", {"stiffness_fraction": 0.3, "provenance": "assumed", "remove": True, "height_above_plate": "4 mm",
                             "source": "a test value; no published default lattice stiffness is known to this project"},
             "homogeneous", "the homogeneous type"),
            ("f4_yield200", dict(block, relative_density=0.8), "relative_density", "relative_density 0.8"),
            ("f4_noyield", block, "yield", "a material with no yield and no plasticity")):
        sx, _ = build(mat, sup, f"F4 not computed: {what}")
        fx = ((sx.get("results") or {}).get("supports") or {}).get("failure") or {}
        check(fx.get("computed") is False and words in fx.get("why", ""),
              f"F4: not computed for {what}, the reason named ({fx})")
        print(f"   F4 {what}: {fx.get('why')}")
    # F4g (supports.md section 6, after the review): explicit supports through the operation, a_z 1
    posts = {(i, j, k) for i in range(12) for j in range(4) for k in (4, 5)} | {(i, j, k) for i in (0, 5, 11) for j in range(4) for k in range(4)}
    stl = tmp / "f4g_posts.stl"
    voxel_stl(stl, posts)
    call_ok(c, "project_create", {"name": "lpbf_support_index_explicit", "description": "the slab of F4 on explicit posts"})
    call_ok(c, "geometry_import", {"path": str(stl), "units": "mm", "name": "slab"})
    call_ok(c, "material_define", {"material": {
        "id": "f4_yield200", "name": "F4 test material f4_yield200", "family": "metal", "status": "user_supplied", "processes": ["lpbf"],
        "provenance": "test values of supports.md F4, not a material", "density_kg_m3": {"value": 2680},
        "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}, "yield_strength_pa": {"value": 200e6}}})
    explicit = {"type": "explicit", "region_mm": [-100, -100, -1, 100, 100, 4.0], "remove": True, "provenance": "user",
                "source": "the three posts below z 4 mm, a test region"}
    sg, vg = build("f4_yield200", explicit, "F4g the slab on explicit posts, yield 200 MPa")
    fg = ((sg.get("results") or {}).get("supports") or {}).get("failure") or {}
    nvt = Path(vg.get("run_directory", "")) / "results.nvt"
    hdr = read_results_header(nvt) if nvt.exists() else {}
    neg, nog = (hdr or {}).get("nelems", 0), (hdr or {}).get("noutputs", 0)
    grpg = read_results_array(nvt, "elem_group") or []
    esg = read_results_array(nvt, "mech_stress_element") or []
    worstg = 0.0
    if neg and nog and len(esg) == 6 * nog * neg:
        for i in range(nog - 1):  # the last stored time is the support removal
            for e in range(neg):
                if grpg[e] in (1, 5):
                    worstg = max(worstg, abs(esg[6 * (i * neg + e) + 2]) / 1.0 / 200e6)
    lg, bg = fg.get("largest_index") or 0, fg.get("bands") or []
    arg = fg.get("at_removal") or {}
    print(f"   F4g: explicit posts, largest index {lg!r} against {worstg!r} recomputed over {nog - 1} stored times; bands "
          f"{[b.get('area_fraction_z') for b in bg]}; tear-off {arg.get('tear_off_index')!r} over {arg.get('interface_elements')} "
          f"interface elements; strength {(fg.get('strength') or {}).get('value_mpa')} MPa")
    check(fg.get("computed") is True and bg and all(b.get("area_fraction_z") == 1 for b in bg) and worstg > 0
          and abs(worstg - lg) <= 1e-12 * lg and arg.get("interface_elements") == 12 and (fg.get("strength") or {}).get("value_mpa") == 200,
          f"F4g: explicit supports, computed with a_z 1, the largest index equal to its recomputation from results.nvt, 12 interface "
          f"elements ({json.dumps({k: fg.get(k) for k in ('computed', 'why', 'largest_index', 'bands', 'at_removal')})[:400]})")


def support_voxel_sweep(c, tmp):
    """supports.md section 6, after the review: F4's 200 MPa slab at 1, 0.5 and 0.25 mm voxels and layers. An observation of how
    the element maximum depends on the voxel size; no criterion, not part of --supports or of the full flow."""
    print("== the supports' index at three voxel sizes (supports.md section 6, an observation)")
    slab = {(i, j, k) for i in range(12) for j in range(4) for k in range(2)}
    stl = tmp / "f4_slab.stl"
    voxel_stl(stl, slab)
    call_ok(c, "project_create", {"name": "lpbf_support_voxels", "description": "the slab of F4 at three voxel sizes"})
    call_ok(c, "geometry_import", {"path": str(stl), "units": "mm", "name": "slab"})
    call_ok(c, "geometry_place", {"body": "slab", "z_offset": "4 mm"})
    call_ok(c, "material_define", {"material": {
        "id": "f4_yield200", "name": "F4 test material f4_yield200", "family": "metal", "status": "user_supplied", "processes": ["lpbf"],
        "provenance": "test values of supports.md F4, not a material", "density_kg_m3": {"value": 2680},
        "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}, "yield_strength_pa": {"value": 200e6}}})
    call_ok(c, "material_assign", {"body": "slab", "material": "f4_yield200", "source": "user"})
    block = {"type": "block", "remove": True, "height_above_plate": "4 mm", "wall_thickness": "0.5 mm", "spacing": "2 mm",
             "provenance": "user", "source": "the block walls of supports.md S5b, a test geometry"}
    for h in ("1 mm", "0.5 mm", "0.25 mm"):
        call_ok(c, "mesh_generate", {"element_size": h})
        t0 = time.time()
        v = call_ok(c, "lpbf_build_run", {"body": "slab", "build_orientation": "X", "layer_thickness_sim": h, "inherent_strain": STRAIN,
                                          "supports": block, "label": f"the supports' index at {h}"}, h)
        st = wait_job(c, v.get("job_id", ""), tries=400)
        f = (((st.get("summary") or {}).get("results") or {}).get("supports") or {}).get("failure") or {}
        t, ar = f.get("tension") or {}, f.get("at_removal") or {}
        print(f"   {h}: {st.get('state')}, largest index {f.get('largest_index')!r}; tension {t.get('wall_stress_mpa')!r} MPa at "
              f"{t.get('element_centre_mm')} mm ({t.get('when')}), transverse shear {t.get('transverse_shear_mpa')!r} MPa; compression "
              f"{(f.get('compression') or {}).get('wall_stress_mpa')!r} MPa; tear-off {ar.get('tear_off_index')!r} over "
              f"{ar.get('interface_elements')} interface elements; {time.time() - t0:.0f} s", flush=True)


class _ScanOnly(Exception):
    """raised after the scan-strategy checks when only they were asked for (--scan)"""


def _numbers(a, b, path, out, rel):
    """every numeric value of two results within rel of the larger of the two, wall-clock timings left out"""
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if _timing(k):
                continue
            if k not in a or k not in b:
                out.append(f"{path}.{k}: only in {'the second' if k not in a else 'the first'}")
            else:
                _numbers(a[k], b[k], f"{path}.{k}", out, rel)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(f"{path}: {len(a)} against {len(b)} entries")
        for i, (x, y) in enumerate(zip(a, b)):
            _numbers(x, y, f"{path}[{i}]", out, rel)
    elif isinstance(a, bool) or isinstance(b, bool):
        if a != b:
            out.append(f"{path}: {a} against {b}")
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if abs(a - b) > rel * max(abs(a), abs(b)):
            out.append(f"{path}: {a!r} against {b!r}")


def scan_closed_form(p, q, zz, thetas, phi):
    """section 21, item 5, summed directly in Python: the mean over the printed layers of R(theta - phi) diag(p, q) R^T"""
    m, d = (p + q) / 2, (p - q) / 2
    C = sum(math.cos(math.radians(2 * (th - phi) % 360)) for th in thetas) / len(thetas)
    S = sum(math.sin(math.radians(2 * (th - phi) % 360)) for th in thetas) / len(thetas)
    return [m + d * C, m - d * C, zz, d * S, 0.0, 0.0]


def scan_checks(c, tmp):
    """docs/contracts/lpbf-build.md section 21 through the operation: V18b (iii), V18d, V18e and V18f. Criteria written
    before the first run."""
    print("== the scan strategy: the hatch angle of every printed layer, shear, any angle on the plate (section 21)")
    stl = tmp / "scan_block.stl"
    box_stl(stl, (0, 0, 0), (12, 4, 4))
    v = call_ok(c, "project_create", {"name": "lpbf_scan_block", "description": "the scan strategy"})
    pdir = Path((v.get("project") or {}).get("directory", ""))
    call_ok(c, "geometry_import", {"path": str(stl), "units": "mm", "name": "block"})
    call_ok(c, "material_assign", {"body": "block", "material": "alsi10mg_lpbf", "source": "user"})
    call_ok(c, "mesh_generate", {"element_size": "1 mm"})

    def runs():
        d = pdir / "runs"
        return sorted(x.name for x in d.iterdir()) if d.exists() else []

    def build(args, what):
        v = call_ok(c, "lpbf_build_run", dict(args, label=what), what)
        st = wait_job(c, v.get("job_id", ""))
        check(st.get("state") == "succeeded", f"{what} succeeded ({st.get('state')}: {json.dumps(st.get('error'))[:300]})")
        return st.get("summary") or {}, v

    def agree(a, b, what, rel=1e-12):
        out, exact = [], []
        ra, rb = a.get("results") or {}, b.get("results") or {}
        _numbers(ra, rb, "results", out, rel)
        _numbers(ra, rb, "results", exact, 0.0)
        check(bool(ra) and not out, f"{what}: every number of results within {rel:g} ({out[:3]})")
        print(f"   {what}: tip after the cut {ra.get('tip_uz_after_cut_mm')!r} against {rb.get('tip_uz_after_cut_mm')!r} mm; "
              f"{'every number identical' if not exact else str(len(exact)) + ' numbers differ, the largest within ' + format(rel, 'g')}")

    def refused(args, code, what, words, op="lpbf_build_run"):
        before = runs()
        err = call_err(c, op, args, code, what)
        msg = json.dumps(err)
        check(all(w in msg for w in words), f"{what}: the refusal names {words} ({err.get('message', '')[:300]})")
        check(runs() == before, f"{what}: nothing is written ({len(runs()) - len(before)} new run directories)")
        print(f"   {what}: {err.get('code')}, {err.get('message', '')[:240]}")

    def scan_strain(p, q, zz):
        return {"frame": "scan", "e_parallel": p, "e_perpendicular": q, "e_zz": zz, "provenance": "user",
                "source": "a test tensor, not a calibration"}

    def schedule(start=None, rotation=None, angles=None, printed="0.03 mm"):
        s = {"printed_layer": {"thickness": printed, "source": "the test's own value, not a machine's"}, "provenance": "user",
             "source": "a test schedule"}
        if angles is not None:
            s["angles_deg"] = angles
        else:
            s["start_angle_deg"], s["rotation_per_layer_deg"] = start, rotation
        return s

    base = {"body": "block", "layer_thickness_sim": "1 mm", "cut": CUT}
    machine = dict(base, inherent_strain=STRAIN)
    scan0 = dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy=schedule(0, 0))

    print("   V18b (iii): what nothing asks for changes nothing")
    mX, vX = build(dict(machine, build_orientation="X"), "machine frame X")
    mY, _ = build(dict(machine, build_orientation="Y"), "machine frame Y")
    sX, _ = build(dict(scan0, build_orientation="X"), "scan frame, schedule 0, plate angle 0")
    agree(sX, mX, "V18b the scan frame with the schedule 0 at plate angle 0 against the machine frame at X")
    m90, _ = build(dict(machine, build_orientation=90), "machine frame at plate angle 90")
    agree(m90, mY, "V18b build_orientation 90 against Y")
    m0d, _ = build(dict(machine, build_orientation="0 deg"), "machine frame at \"0 deg\"")
    agree(m0d, mX, "V18b build_orientation \"0 deg\" against X")
    sY, _ = build(dict(scan0, build_orientation=90), "scan frame, schedule 0, plate angle 90")
    agree(sY, mY, "V18b the scan frame at plate angle 90 against the machine frame at Y")

    print("   V18d: a cantilever in 0/90 lumps against the isotropic mean")
    iso = dict(base, inherent_strain={"exx": -1.5e-3, "eyy": -1.5e-3, "ezz": -1e-2, "provenance": "user",
                                      "source": "the in-plane mean of the scan-frame test tensor"}, build_orientation="X")
    mi, _ = build(iso, "machine frame, the isotropic mean")
    s2, _ = build(dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy=schedule(0, 90, printed="0.5 mm"),
                       build_orientation="X"), "scan frame 0/90, printed 0.5 mm")
    agree(s2, mi, "V18d 0/90 with two printed layers per simulation layer against the isotropic mean")
    s1, _ = build(dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy=schedule(0, 90, printed="1 mm"),
                       build_orientation="X"), "scan frame 0/90, printed 1 mm")
    t1, ti = (s1.get("results") or {}).get("tip_uz_after_cut_mm"), (mi.get("results") or {}).get("tip_uz_after_cut_mm")
    print(f"   V18d lumping error, one printed layer per simulation layer: tip after the cut {t1!r} mm against {ti!r} mm "
          f"({100 * (t1 / ti - 1):+.3f} %), reported, not judged")

    print("   V18f: the record of a 67 degree schedule")
    s67, v67 = build(dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy=schedule(0, 67), build_orientation="X"),
                     "scan frame 67 degrees, printed 0.03 mm")
    model = s67.get("model") or {}
    ss, ls = model.get("scan_strategy") or {}, model.get("layer_strains") or {}
    check(ss.get("start_angle_deg") == 0 and ss.get("rotation_per_layer_deg") == 67 and abs(ss.get("printed_layer_mm", 0) - 0.03) < 1e-12
          and ss.get("provenance") == "user" and ss.get("source") == "a test schedule"
          and ss.get("printed_layer_source") == "the test's own value, not a machine's", f"V18f the model records the schedule as given ({ss})")
    layers = (s67.get("results") or {}).get("layers")
    rows = ls.get("rows") or []
    check(ls.get("count") == layers and len(rows) == layers and len(ls.get("sha256", "")) == 64,
          f"V18f layer_strains has one row per simulation layer and a hash ({ls.get('count')}, {len(rows)} rows, {layers} layers)")
    worst, counts, ok_layers = 0.0, [], True
    for k, r in enumerate(rows):
        # the printed layers whose mid-height (j + 1/2) 0.03 mm lies in [k, k + 1) mm, in units of 0.005 mm
        j0 = next(j for j in range(10 ** 6) if (2 * j + 1) * 3 >= 200 * k)
        j1 = next(j for j in range(j0, 10 ** 6) if (2 * j + 1) * 3 >= 200 * (k + 1))
        ok_layers = ok_layers and r.get("printed_layers") == [j0, j1 - 1] and r.get("printed_layer_count") == j1 - j0
        want = scan_closed_form(-1e-3, -2e-3, -1e-2, [(67 * j) % 360 for j in range(j0, j1)], 0.0)
        worst = max(worst, max(abs(a - b) for a, b in zip(r.get("eps_model_axes") or [9] * 6, want)) / 2e-3)
        counts.append(r.get("printed_layer_count"))
    check(ok_layers and worst <= 1e-15, f"V18f every layer lumps the printed layers of item 4 and takes their closed form ({worst:.2e})")
    print(f"   V18f 67 degrees: printed layers per simulation layer {counts}, closed form within {worst:.2e}")
    csv = Path(v67.get("run_directory", "")) / "layers.csv"
    head = csv.read_text(encoding="utf-8").splitlines()[0] if csv.exists() else ""
    check(head.endswith(",printed_layer_first,printed_layers,eps_xx,eps_yy,eps_zz,eps_xy,eps_yz,eps_zx"),
          f"V18f layers.csv carries the printed layers and the six components ({head[-90:]})")
    check(v67.get("spec_hash") and v67.get("spec_hash") != vX.get("spec_hash"), "V18f its spec hash differs from the machine-frame build's")
    m45, _ = build(dict(machine, build_orientation=45), "machine frame at plate angle 45")
    app = (m45.get("model") or {}).get("inherent_strain", {}).get("applied_to_model_axes") or [0] * 6
    want_xy = (STRAIN["eyy"] - STRAIN["exx"]) / 2
    check(len(app) == 6 and abs(app[3] - want_xy) <= 1e-12 * abs(want_xy),
          f"V18f at plate angle 45 the model-axes tensor carries exy = (eyy - exx) / 2 ({app[3] if len(app) == 6 else None} against {want_xy})")
    print(f"   V18f plate angle 45: model-axes tensor {app}, tip after the cut {(m45.get('results') or {}).get('tip_uz_after_cut_mm')!r} mm")

    print("   V18f: refusals")
    sch = schedule(0, 67)
    refused(dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy={k: x for k, x in sch.items() if k != "printed_layer"}),
            "PRECONDITION_FAILED", "V18f a schedule without printed_layer", ["scan_strategy.printed_layer"])
    refused(dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy=dict(sch, printed_layer={"thickness": "0.03 mm"})),
            "PRECONDITION_FAILED", "V18f a printed layer without its source", ["printed_layer.source"])
    refused(dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy={k: x for k, x in sch.items() if k != "provenance"}),
            "PRECONDITION_FAILED", "V18f a schedule without provenance", ["scan_strategy.provenance"])
    refused(dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2)), "PRECONDITION_FAILED", "V18f a scan-frame strain without a schedule",
            ["scan_strategy"])
    refused(dict(base, inherent_strain=STRAIN, scan_strategy=sch), "INVALID_PARAMS", "V18f a schedule with a machine-frame strain",
            ["inherent_strain.frame"])
    refused(dict(base, inherent_strain={"library": "in625_eos_m270_amb2018_bridge"}, scan_strategy=sch), "INVALID_PARAMS",
            "V18f a schedule with a library strain", ["inherent_strain.frame", "library"])
    refused(dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy=dict(sch, angles_deg=[0, 90])), "INVALID_PARAMS",
            "V18f both a rotation and a list", ["rotation_per_layer_deg", "angles_deg"])
    refused(dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2),
                 scan_strategy={k: x for k, x in sch.items() if k not in ("start_angle_deg", "rotation_per_layer_deg")}),
            "INVALID_PARAMS", "V18f neither a rotation nor a list", ["rotation_per_layer_deg", "angles_deg"])
    refused(dict(base, inherent_strain=dict(scan_strain(-1e-3, -2e-3, -1e-2), exx=-1e-3), scan_strategy=sch), "INVALID_PARAMS",
            "V18f a scan-frame strain with exx beside it", ["e_parallel", "exx"])
    refused(dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy=schedule(0, 67, printed="2 mm")), "PRECONDITION_FAILED",
            "V18f a printed layer thicker than the elements", ["2 mm", "1 mm", "thicker than the elements"])
    refused(dict(machine, build_orientation="Z"), "INVALID_PARAMS", "V18f build_orientation Z", ["build_orientation"])
    refused(dict(base, inherent_strain=dict(STRAIN, exy=1e-4), strategy="shear", measured={
        "tip_uz_after_cut_x": 0.02, "tip_uz_after_cut_y": 0.03, "provenance": "inferred", "source": "not used"}), "INVALID_PARAMS",
        "V18f lpbf_calibrate with a machine-frame shear", ["exy"], op="lpbf_calibrate")

    print("   V18f (review, items (d) and (e)): the engine's own frame strings read back, and the new refusals")
    given = (mX.get("model") or {}).get("inherent_strain") or {}
    check(given.get("frame") == "machine frame, as given", f"V18f the X build's model carries its frame text ({given.get('frame')!r})")
    back, vback = build(dict(base, inherent_strain=given, build_orientation="X"), "the X build's model.inherent_strain given back verbatim")
    agree(back, mX, "V18f the X build's own inherent_strain given back against the build at X", rel=0.0)
    check(vback.get("spec_hash") and vback.get("spec_hash") == vX.get("spec_hash"),
          f"V18f the copied strain gives the same spec hash ({vback.get('spec_hash', '')[:12]} against {vX.get('spec_hash', '')[:12]})")
    fitstr, vfit = build(dict(machine, inherent_strain=dict(STRAIN, frame="machine frame: a Y build takes eyy along the part's axis"),
                              build_orientation="X"), "the flow's strain with the fit's machine frame text")
    agree(fitstr, mX, "V18f the fit's machine frame text against the build at X", rel=0.0)
    check(vfit.get("spec_hash") and vfit.get("spec_hash") == vX.get("spec_hash"), "V18f the fit's frame text gives the same spec hash")
    for word in ("part", "machinery"):
        refused(dict(machine, inherent_strain=dict(STRAIN, frame=word)), "INVALID_PARAMS", f"V18f a frame {word!r}",
                ["inherent_strain.frame", word])
    refused(dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy=schedule(0, 67, printed="0.5 um")), "INVALID_PARAMS",
            "V18f a printed layer of 0.5 um", ["scan_strategy.printed_layer.thickness", "1 um"])

    print("   V18e: the fit of e_parallel and e_perpendicular in the scan frame")
    sch30 = schedule(30, 0)
    known = scan_strain(-1.5e-3, -3.5e-3, -1e-2)
    kX, _ = build(dict(base, inherent_strain=known, scan_strategy=sch30, build_orientation="X"), "the synthetic build, plate angle 0")
    kY, _ = build(dict(base, inherent_strain=known, scan_strategy=sch30, build_orientation="Y"), "the synthetic build, plate angle 90")
    tX, tY = (kX.get("results") or {}).get("tip_uz_after_cut_mm"), (kY.get("results") or {}).get("tip_uz_after_cut_mm")
    v = call_ok(c, "lpbf_calibrate", dict(base, strategy="synthetic, hatch at 30 degrees", inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2),
                                          scan_strategy=sch30, label="V18e fit", measured={
                                              "tip_uz_after_cut_x": tX, "tip_uz_after_cut_y": tY, "provenance": "inferred",
                                              "source": "synthetic: the scan-frame builds of this test at e_parallel -1.5e-3, "
                                                        "e_perpendicular -3.5e-3, not a measurement"},
                                          fit={"ezz": -1e-2, "tolerance_pct": 1e-7, "max_builds": 20}), "lpbf_calibrate in the scan frame")
    st = wait_job(c, v.get("job_id", ""))
    cs = st.get("summary") or {}
    fe = cs.get("inherent_strain") or {}
    ep, eq = fe.get("e_parallel"), fe.get("e_perpendicular")
    ok = isinstance(ep, float) and isinstance(eq, float)
    check(st.get("state") == "succeeded" and cs.get("converged") is True and ok and abs(ep / -1.5e-3 - 1) <= 1e-6 and abs(eq / -3.5e-3 - 1) <= 1e-6,
          f"V18e the fit recovers e_parallel and e_perpendicular within 1e-6 ({ep!r}, {eq!r}, {st.get('state')}, converged {cs.get('converged')})")
    check("scan frame" in fe.get("frame", "") and (fe.get("scan_strategy") or {}).get("start_angle_deg") == 30,
          "V18e the fit's summary names the scan frame and the schedule")
    print(f"   V18e targets {tX!r} and {tY!r} mm; fitted e_parallel {ep!r}, e_perpendicular {eq!r} "
          f"({abs(ep / -1.5e-3 - 1) if ok else 'n/a'}, {abs(eq / -3.5e-3 - 1) if ok else 'n/a'} relative) in "
          f"{(cs.get('fit') or {}).get('builds')} builds")

    print("   V18f (review, item (d)) and V22a (section 22.1): the fit's inherent_strain given back")
    # V18f's check that the verbatim object is refused (its source was 193 characters) is withdrawn by section 22.1: the
    # fit now writes a short source and the rest of its provenance in inherent_strain.fitted
    fd = fe.get("fitted") or {}
    src = fe.get("source", "")
    print(f"   V22a the fit's source is {len(src)} characters ({src!r}); fitted: {json.dumps(fd)[:400]}")
    measured_src = "synthetic: the scan-frame builds of this test at e_parallel -1.5e-3, e_perpendicular -3.5e-3, not a measurement"
    check(len(src) <= 159 and src.startswith("fitted by OpenPhysicsAI lpbf_calibrate on ") and fd.get("operation") == "lpbf_calibrate"
          and fd.get("strategy") == "synthetic, hatch at 30 degrees" and fd.get("target_source") == measured_src
          and fd.get("target_provenance") == "inferred" and fd.get("frame") == "scan"
          and fd.get("tip_uz_after_cut_x_mm") == (cs.get("target") or {}).get("tip_uz_after_cut_x_mm")
          and fd.get("tip_uz_after_cut_y_mm") == (cs.get("target") or {}).get("tip_uz_after_cut_y_mm"),
          f"V22a (i): the fit's source within 159 characters, its provenance in fitted ({src!r}, {fd})")
    fb, vb = build(dict(base, inherent_strain=fe, scan_strategy=sch30, build_orientation="X"), "V22a (ii) the fit's inherent_strain verbatim")
    fs, _ = build(dict(base, inherent_strain=scan_strain(ep, eq, -1e-2) if ok else known, scan_strategy=sch30, build_orientation="X"),
                  "the scan-frame build of the fitted pair")
    agree(fb, fs, "V22a (ii) the fit's inherent_strain given back verbatim against the build of its fitted pair", rel=0.0)
    check(((fb.get("model") or {}).get("inherent_strain") or {}).get("fitted") == fd,
          f"V22a (ii): the build records the fit's fitted object in model.inherent_strain.fitted "
          f"({((fb.get('model') or {}).get('inherent_strain') or {}).get('fitted')})")
    print("   V22a (iv): the longest strategy and target source the schemas take")
    long_strategy = ("a strategy name as long as the schema takes, sixty-three characters long")[:63]
    long_source = ("synthetic targets of this test, written as long as measured.source may be, to show that the fit's own record "
                   "stays within the 159 characters of inherent_strain.source and keeps every word: ")
    long_source = (long_source + "x" * 191)[:191]
    v = call_ok(c, "lpbf_calibrate", dict(base, strategy=long_strategy, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy=sch30,
                                          label="V22a long texts", measured={
                                              "tip_uz_after_cut_x": tX, "tip_uz_after_cut_y": tY, "provenance": "inferred", "source": long_source},
                                          fit={"ezz": -1e-2, "tolerance_pct": 1e-7, "max_builds": 20}), "lpbf_calibrate with the longest texts")
    stl_ = wait_job(c, v.get("job_id", ""))
    fl = (stl_.get("summary") or {}).get("inherent_strain") or {}
    fld = fl.get("fitted") or {}
    check(stl_.get("state") == "succeeded" and len(long_strategy) == 63 and len(long_source) == 191 and len(fl.get("source", "")) <= 159
          and fld.get("strategy") == long_strategy and fld.get("target_source") == long_source,
          f"V22a (iv): a 63-character strategy and a 191-character target source give a source of {len(fl.get('source', ''))} characters "
          f"and both texts verbatim in fitted")
    print(f"   V22a (iv): strategy {len(long_strategy)} and target source {len(long_source)} characters give a source of "
          f"{len(fl.get('source', ''))} characters: {fl.get('source', '')!r}")
    fl_b, _ = build(dict(base, inherent_strain=fl, scan_strategy=sch30, build_orientation="X"), "V22a (iv) the long fit given back verbatim")
    check(bool(fl_b.get("results")), "V22a (iv): the long fit's object is accepted by lpbf_build_run")
    print("   V22a (v): a fitted object outside its schema")
    refused(dict(base, inherent_strain=dict(fe, fitted=dict(fd, extra="a key the schema does not know")), scan_strategy=sch30,
                 build_orientation="X"), "INVALID_PARAMS", "V22a (v) fitted with an unknown key", ["/inherent_strain/fitted"])
    refused(dict(base, inherent_strain=dict(fe, fitted=dict(fd, target_source="y" * 192)), scan_strategy=sch30, build_orientation="X"),
            "INVALID_PARAMS", "V22a (v) fitted with a target source of 192 characters", ["/inherent_strain/fitted/target_source"])

    # LPBFFLOW_SCAN_OUT=DIR: the summaries of the 67 degree build and of a sweep over the plate angle, for a picture (not a check)
    out = os.environ.get("LPBFFLOW_SCAN_OUT")
    if out:
        d = Path(out)
        d.mkdir(parents=True, exist_ok=True)
        (d / "scan67_summary.json").write_text(json.dumps(s67, indent=1, sort_keys=True), encoding="utf-8")
        if csv.exists():
            shutil.copy(csv, d / "scan67_layers.csv")
        sweep = {"block": "12 x 4 x 4 mm, 1 mm voxels and layers, cut 2 mm above the plate beyond x = 4 mm", "rows": []}
        cases = {"machine (-1e-3, -2e-3, -1e-2)": dict(machine),
                 "scan 0/90, printed 0.5 mm": dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy=schedule(0, 90, printed="0.5 mm")),
                 "scan 0/90, printed 1 mm": dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy=schedule(0, 90, printed="1 mm")),
                 "scan 67, printed 0.03 mm": dict(base, inherent_strain=scan_strain(-1e-3, -2e-3, -1e-2), scan_strategy=schedule(0, 67))}
        for name, args in cases.items():
            for ang in range(0, 181, 15):
                sm, _ = build(dict(args, build_orientation=ang), f"sweep {name} at {ang}")
                r = sm.get("results") or {}
                sweep["rows"].append({"case": name, "plate_angle_deg": ang, "tip_uz_after_cut_mm": r.get("tip_uz_after_cut_mm"),
                                      "tip_uz_before_cut_mm": r.get("tip_uz_before_cut_mm")})
        (d / "plate_angle_sweep.json").write_text(json.dumps(sweep, indent=1), encoding="utf-8")
        print(f"   wrote the 67 degree build and the plate angle sweep ({len(sweep['rows'])} builds) to {d}")

    print("   V18f (review, item (e)): a part more than 1 000 000 printed layers tall")
    col = tmp / "scan_column.stl"
    box_stl(col, (0, 0, 0), (1, 1, 1001))
    v = call_ok(c, "project_create", {"name": "lpbf_scan_column", "description": "the bound on the printed layers of a part"})
    cdir = Path((v.get("project") or {}).get("directory", "")) / "runs"
    call_ok(c, "geometry_import", {"path": str(col), "units": "mm", "name": "column"})
    call_ok(c, "material_assign", {"body": "column", "material": "alsi10mg_lpbf", "source": "user"})
    call_ok(c, "mesh_generate", {"element_size": "1 mm"})
    crun = lambda: sorted(x.name for x in cdir.iterdir()) if cdir.exists() else []
    before = crun()
    err = call_err(c, "lpbf_build_run", {"body": "column", "layer_thickness_sim": "1 mm", "inherent_strain": scan_strain(-1e-3, -2e-3, -1e-2),
                                         "scan_strategy": schedule(0, 67, printed="1 um")}, "INVALID_PARAMS",
                   "V18f a column 1001 mm tall in printed layers of 1 um")
    msg = json.dumps(err)
    check("scan_strategy.printed_layer.thickness" in msg and "1000000" in msg and "1.001e+06" in msg,
          f"V18f the refusal names the key, the count and the bound ({err.get('message', '')[:300]})")
    check(crun() == before, f"V18f the column's refusal writes nothing ({len(crun()) - len(before)} new run directories)")
    print(f"   V18f the column: {err.get('code')}, {err.get('message', '')[:240]}")


def compensation(c, tmp, keep=None):
    """lpbf_compensate, distortion compensation (docs/contracts/lpbf-build.md section 17). Criteria written before the
    first run:
      A  a block on the plate at a small strain (|grad u| about 1e-3), where the distortion barely depends on the geometry:
         A1 one update with alpha = 1 leaves at most 1 % of the nominal build's largest deviation;
         A2 one update with alpha = 0.5 leaves 0.5 of it within 0.01 (the first-order closed form 1 - alpha);
         A3 the first update moves the surface by exactly alpha times the nominal distortion: the largest pre-deformation
            of iteration 1 equals alpha times the largest deviation of iteration 0 (1e-9 relative)
      B  a 24 mm cantilever cut off its plinth beyond 4 mm, alpha = 1, at most 3 updates: the best build's largest
         deviation over the surface is at most 10 % of the nominal build's, and the deviation at the free end's top edge
         also at most 10 % of its nominal value
      C  a bridge on two legs built on block supports under its span, which are removed (the pre-deformation then also
         moves the support nodes, by the column rule): the best of at most 3 updates leaves at most 10 % of the nominal
         build's largest deviation
    plus the refusals (whole-part mode, iterations, alpha) and the files (compensated STL, one picture per build).
    Section 20 (the form deviation after a best-fit alignment), written before the first run: F1 an unknown alignment is
    refused; F3 the aligned RMS is at most the raw RMS at every build; F4 case B with best_fit falls to at most 10 % of its
    nominal form deviation, choosing the best build by it; F5 what best_fit leaves in the build frame is rigid; F6 the
    tolerance stops on the form deviation; F7 the compensated STL is in the file's frame; F8 the build summary's states
    carry the best fit beside the raw numbers."""
    import os
    runs = []
    cells = lambda nx, ny, nz: {(i, j, k) for i in range(nx) for j in range(ny) for k in range(nz)}
    mat = {"id": "alsi10mg_test", "name": "AlSi10Mg, test values", "family": "metal", "status": "user_supplied",
           "processes": ["lpbf"], "provenance": "the elastic constants of the validation data, used here only to exercise the operation",
           "density_kg_m3": {"value": 2680}, "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}

    def project(name, stl):
        call_ok(c, "project_create", {"name": name, "description": "a compensation test part"})
        call_ok(c, "geometry_import", {"path": str(stl), "units": "mm", "name": "part"})
        call_ok(c, "material_define", {"material": mat})
        call_ok(c, "material_assign", {"body": "part", "material": "alsi10mg_test", "source": "user"})
        call_ok(c, "mesh_generate", {"element_size": "0.5 mm"})

    def run(args, what):
        v = call_ok(c, "lpbf_compensate", args, what)
        st = wait_job(c, v.get("job_id", ""))
        check(st.get("state") == "succeeded", f"{what} succeeded ({st.get('state')}, {json.dumps(st.get('error'))[:300]})")
        s = st.get("summary") or {}
        runs.append((what, s))
        for h in s.get("history") or []:
            loc = "".join(f", {l['name']} {l.get('magnitude_mm', float('nan')):.5f} mm" for l in h.get("locations") or [])
            print(f"   {what}: iteration {h['iteration']}: largest {h['max_deviation_mm']:.6f} mm, RMS {h['rms_deviation_mm']:.6f} mm, "
                  f"moved {h['largest_predeformation_mm']:.6f} mm, jacobian {h['smallest_jacobian_ratio']:.4f}, "
                  f"{h['build_seconds']:.2f} s{loc}")
            bf = h.get("best_fit") or {}
            print(f"   {what}: iteration {h['iteration']} after the best fit: largest {h.get('aligned_max_deviation_mm', float('nan')):.6f} mm, "
                  f"RMS {h.get('aligned_rms_deviation_mm', float('nan')):.6f} mm, rotation {bf.get('rotation_angle_rad', float('nan')):.4e} rad "
                  f"about {bf.get('rotation_axis')}, gap {bf.get('eigenvalue_gap_relative', float('nan')):.4f}")
        if keep:
            os.makedirs(keep, exist_ok=True)
            tag = what.split(":")[0].replace(" ", "_")
            for h in s.get("history") or []:
                if h.get("render") and os.path.exists(h["render"]):
                    shutil.copy(h["render"], os.path.join(keep, f"{tag}_{os.path.basename(h['render'])}"))
            cs = s.get("compensated_stl") or {}
            for k in ("render", "path"):
                if cs.get(k) and os.path.exists(cs[k]):
                    shutil.copy(cs[k], os.path.join(keep, f"{tag}_{os.path.basename(cs[k])}"))
            (Path(keep) / f"{tag}_summary.json").write_text(json.dumps(s, indent=1))
        return s

    print("== distortion compensation: refusals")
    stl = tmp / "comp_block.stl"
    voxel_stl(stl, cells(12, 4, 4))
    project("lpbf_comp_block", stl)
    small = {"exx": -1e-4, "eyy": -2e-4, "ezz": -1e-3, "provenance": "user", "source": "a test tensor, not a calibration"}
    base = {"body": "part", "layer_thickness_sim": "1 mm", "inherent_strain": small, "material": MATERIAL}
    tools = {t["name"] for t in c.request("tools/list")["result"]["tools"]}
    check("lpbf_compensate" in tools, "lpbf_compensate is listed as a tool")
    call_err(c, "lpbf_compensate", dict(base, mode="whole_part"), "INVALID_PARAMS", "the whole-part mode is refused")
    call_err(c, "lpbf_compensate", dict(base, compensation={"iterations": 0}), "INVALID_PARAMS", "zero iterations are refused")
    call_err(c, "lpbf_compensate", dict(base, compensation={"alpha": 2}), "INVALID_PARAMS", "alpha above 1.5 is refused")
    err = call_err(c, "lpbf_compensate", dict(base, compensation={"alignment": "datum"}), "INVALID_PARAMS", "F1: an unknown alignment is refused")
    check("build_frame" in json.dumps(err) and "best_fit" in json.dumps(err), f"F1: the refusal names both alignments ({json.dumps(err)[:300]})")
    # the settings are the build's: no strain at all is refused as the build refuses it, naming the library
    err = call_err(c, "lpbf_compensate", {k: v for k, v in base.items() if k != "inherent_strain"}, "PRECONDITION_FAILED",
                   "K3: a compensation without an inherent strain is refused as lpbf_build_run refuses it")
    check("library" in json.dumps(err) and "in718_ammt_amb2022_bridge" in json.dumps(err), "K3: the refusal names the library and its ids")
    call_err(c, "lpbf_compensate", dict(base, inherent_strain={"library": "in718_ammt_amb2022_bridge", "exx": -1e-3}), "INVALID_PARAMS",
             "K3: a library id with typed values beside it is refused")
    call_err(c, "lpbf_compensate", dict(base, inherent_strain={"library": "no_such_strain"}), "INVALID_PARAMS", "K3: an unknown library id is refused")
    err = call_err(c, "lpbf_compensate", dict(base, material={"youngs_modulus": "60000 MPa", "provenance": "user"}), "PRECONDITION_FAILED",
                   "K3: an inline modulus that conflicts with the assigned material is refused")
    check("conflicts" in json.dumps(err) and "60000" in json.dumps(err) and "70000" in json.dumps(err), "K3: the refusal names both values")

    print("== A: a block at a small strain, where the distortion map is nearly linear")
    top = {"name": "top corner", "point_mm": [6, 2, 4]}
    sA = run(dict(base, compensation={"iterations": 1, "alpha": 1}, locations=[top]), "A alpha 1")
    hA = sA.get("history") or [{}, {}]
    r1 = hA[-1].get("max_deviation_mm", 1) / max(hA[0].get("max_deviation_mm", 0), 1e-30)
    check(len(hA) == 2 and r1 <= 0.01, f"A1 one full update leaves {100 * r1:.4f} % of the largest deviation (at most 1 %)")
    check(abs(hA[-1].get("largest_predeformation_mm", 0) - hA[0].get("max_deviation_mm", 1)) <= 1e-9 * hA[0].get("max_deviation_mm", 1),
          f"A3 the first update moves the surface by the nominal distortion ({hA[-1].get('largest_predeformation_mm')} against {hA[0].get('max_deviation_mm')} mm)")
    cs = sA.get("compensated_stl") or {}
    check(cs.get("path") and Path(cs["path"]).exists() and cs.get("units") == "mm" and cs.get("from_iteration") == 1,
          f"the compensated STL is written in the file's units ({json.dumps(cs)[:200]})")
    check(all(Path(h.get("render", "")).exists() for h in hA) and Path(cs.get("render", "")).exists(),
          "one picture per build and one of the compensated geometry")
    sf = sA.get("surface") or {}
    check(sf.get("triangles", 0) > sf.get("triangles_imported", 0) and sf.get("vertices_on_the_part", 0) > 0,
          f"the STL was refined to the element size before the morph ({sf.get('triangles_imported')} -> {sf.get('triangles')} triangles)")
    # K1/K2 (written before the first run): lpbf_compensate takes the body's assigned material and the library strain through the
    # code lpbf_build_run uses. K1: without `material` the same typed strain gives the same first build (iteration 0's largest
    # deviation equal to 1e-12 relative to the call with the agreeing inline material) and the model names the assigned
    # material; K2: {"library": id} runs, the model records the entry, and the first update still shrinks the deviation.
    no_mat = {k: v for k, v in base.items() if k != "material"}
    sK1 = run(dict(no_mat, compensation={"iterations": 1, "alpha": 1, "renders": False}), "K1 assigned material")
    hK = sK1.get("history") or [{}, {}]
    mK = (sK1.get("model") or {}).get("material") or {}
    check(abs(hK[0].get("max_deviation_mm", -1) - hA[0].get("max_deviation_mm", -2)) <= 1e-12 * max(hA[0].get("max_deviation_mm", 1), 1e-30),
          f"K1: without `material` the first build equals the one with the agreeing inline material ({hK[0].get('max_deviation_mm')} against {hA[0].get('max_deviation_mm')} mm)")
    check(mK.get("id") == "alsi10mg_test" and "assigned" in mK.get("elastic_constants_from", ""),
          f"K1: the model names the assigned material ({mK.get('id')}: {mK.get('elastic_constants_from')})")
    lib = "in718_ammt_amb2022_bridge"
    sK2 = run(dict(no_mat, inherent_strain={"library": lib}, compensation={"iterations": 1, "alpha": 1, "renders": False}), "K2 library strain")
    hL = sK2.get("history") or [{}, {}]
    iL = (sK2.get("model") or {}).get("inherent_strain") or {}
    check(iL.get("library") == lib and iL.get("exx") == -5.327e-3 and iL.get("provenance") == "calibrated" and "library_entry" in iL,
          f"K2: the library entry's values, provenance and record are in the model ({iL.get('library')}, {iL.get('exx')})")
    check(len(hL) == 2 and hL[0].get("max_deviation_mm", 0) > 0 and hL[-1].get("max_deviation_mm", 9) < hL[0].get("max_deviation_mm", 0),
          f"K2: the first update shrinks the deviation with the library strain ({hL[0].get('max_deviation_mm')} to {hL[-1].get('max_deviation_mm')} mm)")
    sB = run(dict(base, compensation={"iterations": 1, "alpha": 0.5, "renders": False}), "A alpha 0.5")
    hB = sB.get("history") or [{}, {}]
    r2 = hB[-1].get("max_deviation_mm", 1) / max(hB[0].get("max_deviation_mm", 0), 1e-30)
    check(len(hB) == 2 and abs(r2 - 0.5) <= 0.01, f"A2 one half update leaves {r2:.5f} of the largest deviation (0.5 within 0.01)")
    check(abs(hB[-1].get("largest_predeformation_mm", 0) - 0.5 * hB[0].get("max_deviation_mm", 1)) <= 1e-9 * hB[0].get("max_deviation_mm", 1),
          "A3 with alpha 0.5 the first update moves the surface by half the nominal distortion")
    if cs.get("path"):
        call_ok(c, "geometry_import", {"path": cs["path"], "units": "mm", "name": "compensated"}, "the compensated STL imports as a body")

    print("== B: a cantilever cut off its plinth")
    stl = tmp / "comp_cantilever.stl"
    voxel_stl(stl, cells(24, 4, 5))
    project("lpbf_comp_cantilever", stl)
    tip = {"name": "free end, top edge", "point_mm": [12, 0, 5]}
    sC = run({"body": "part", "layer_thickness_sim": "0.5 mm", "inherent_strain": STRAIN, "material": MATERIAL, "cut": CUT,
              "compensation": {"iterations": 3, "alpha": 1}, "locations": [tip]}, "B cantilever")
    hC = sC.get("history") or []
    n0 = hC[0].get("max_deviation_mm", 0) if hC else 0
    best = min((h.get("max_deviation_mm", 9e9) for h in hC[1:4]), default=9e9)
    check(len(hC) >= 2 and best <= 0.10 * n0, f"B the best of at most 3 updates leaves {100 * best / max(n0, 1e-30):.3f} % of the largest deviation (at most 10 %)")
    t0 = ((hC[0].get("locations") or [{}])[0].get("magnitude_mm", 0)) if hC else 0
    tb = min((((h.get("locations") or [{}])[0].get("magnitude_mm", 9e9)) for h in hC[1:4]), default=9e9)
    check(t0 > 0 and tb <= 0.10 * t0, f"B the free end's deviation falls to {100 * tb / max(t0, 1e-30):.3f} % of its nominal {t0:.5f} mm (at most 10 %)")
    print(f"   B: nominal largest deviation {n0:.5f} mm, best {best:.5f} mm ({100 * best / max(n0, 1e-30):.2f} %), stopped by {sC.get('stopped_by')}")

    def file_frame(s, what):
        """F7: the compensated STL is in the input's own frame and units: inside its box widened by the move"""
        cs = s.get("compensated_stl") or {}
        hb = (s.get("history") or [{}])[s.get("best_iteration", 0)]
        if not (cs.get("path") and Path(cs["path"]).exists()):
            check(False, f"F7 {what}: a compensated STL ({json.dumps(cs)[:200]})")
            return
        vin, vout = stl_vertices(stl), stl_vertices(cs["path"])
        tol = 1.5 * hb.get("largest_predeformation_mm", 0) + 1e-5
        lo = [min(v[k] for v in vin) for k in range(3)]
        hi = [max(v[k] for v in vin) for k in range(3)]
        olo = [min(v[k] for v in vout) for k in range(3)]
        ohi = [max(v[k] for v in vout) for k in range(3)]
        inside = all(lo[k] - tol <= v[k] <= hi[k] + tol for v in vout for k in range(3))
        faces = all(abs(olo[k] - lo[k]) <= tol and abs(ohi[k] - hi[k]) <= tol for k in range(3))
        check(cs.get("units") == "mm" and inside and faces,
              f"F7 {what}: the compensated STL ({len(vout) // 3} triangles) lies in the input's box {lo} to {hi} mm within {tol:.5f} mm "
              f"(its box {[round(x, 5) for x in olo]} to {[round(x, 5) for x in ohi]})")

    file_frame(sC, "B build frame")
    check(sC.get("alignment") == "build_frame" and "max_deviation_mm" in sC.get("selected_by", ""),
          f"F2: the default alignment is the build frame and chooses by the raw deviation ({sC.get('alignment')})")

    print("== section 20: the cantilever's build summary carries the best fit (F8)")
    v = call_ok(c, "lpbf_build_run", {"body": "part", "layer_thickness_sim": "0.5 mm", "inherent_strain": STRAIN, "material": MATERIAL,
                                      "cut": CUT, "label": "F8 cantilever"}, "F8: the cantilever build")
    st8 = wait_job(c, v.get("job_id", ""))
    r8 = (st8.get("summary") or {}).get("results") or {}
    states = r8.get("distortion") or []
    good = len(states) >= 2
    for dd in states:
        bf = dd.get("best_fit") or {}
        raw = (dd.get("max_displacement") or {}).get("magnitude_mm")
        good &= (bf.get("conditioned") is True and bf.get("nodes") == dd.get("nodes") and raw is not None and "per_axis" in dd and
                 bf.get("rms_deviation_mm", 9e9) <= bf.get("rms_before_alignment_mm", -1) * (1 + 1e-12))
        print(f"   F8 {dd.get('state')}: raw largest {raw} mm; after the best fit largest {bf.get('max_deviation_mm')} mm, RMS "
              f"{bf.get('rms_deviation_mm')} mm against {bf.get('rms_before_alignment_mm')} mm before, rotation {bf.get('rotation_angle_rad')} rad "
              f"about {bf.get('rotation_axis')}, centroid moved {bf.get('centroid_translation_mm')} mm, gap {bf.get('eigenvalue_gap_relative')}")
    check(st8.get("state") == "succeeded" and good, f"F8: every state carries a conditioned best fit beside its raw keys, RMS not above the raw RMS "
          f"({[d.get('state') for d in states]})")
    if keep:
        (Path(keep) / "F8_build_summary.json").write_text(json.dumps(st8.get("summary") or {}, indent=1))

    print("== section 20: case B with alignment best_fit (F4 to F7)")
    sF = run({"body": "part", "layer_thickness_sim": "0.5 mm", "inherent_strain": STRAIN, "material": MATERIAL, "cut": CUT,
              "compensation": {"iterations": 3, "alpha": 1, "alignment": "best_fit"}, "locations": [tip]}, "B best_fit")
    hF = sF.get("history") or []
    a = [h.get("aligned_max_deviation_mm", 9e9) for h in hF]
    a0 = a[0] if a else 0
    abest = min(a[1:4], default=9e9)
    check(len(hF) >= 2 and a0 > 0 and abest <= 0.10 * a0,
          f"F4: with best_fit the best of at most 3 updates leaves {100 * abest / max(a0, 1e-30):.4f} % of the largest form deviation (at most 10 %)")
    ib = sF.get("best_iteration", -1)
    check(sF.get("alignment") == "best_fit" and 0 <= ib < len(a) and a[ib] == min(a) and "aligned_max_deviation_mm" in sF.get("selected_by", ""),
          f"F4: the best build is the one with the smallest form deviation (iteration {ib} of {a}), and the summary says best_fit")
    raw_b = hF[ib].get("max_deviation_mm", 0) if 0 <= ib < len(hF) else 0
    check(raw_b > 0 and a[ib] <= 0.10 * raw_b,
          f"F5: what best_fit leaves in the build frame is rigid: the best build's form deviation {a[ib] if 0 <= ib < len(a) else None} mm is at most 10 % "
          f"of its raw {raw_b} mm")
    print(f"   B best_fit: nominal largest {hF[0].get('max_deviation_mm') if hF else None} mm raw and {a0:.6f} mm after the fit; best iteration {ib}, "
          f"raw {raw_b:.6f} mm, form {a[ib] if 0 <= ib < len(a) else float('nan'):.3e} mm; stopped by {sF.get('stopped_by')}")
    file_frame(sF, "B best_fit")
    r0 = hF[0].get("max_deviation_mm", 0) if hF else 0
    tol = 0.5 * (a0 + r0)
    sT = run({"body": "part", "layer_thickness_sim": "0.5 mm", "inherent_strain": STRAIN, "material": MATERIAL, "cut": CUT,
              "compensation": {"iterations": 1, "alpha": 1, "alignment": "best_fit", "tolerance": f"{tol} mm", "renders": False}},
             "F6 tolerance on the form")
    hT = sT.get("history") or []
    check(r0 > tol > a0 and sT.get("converged") is True and len(hT) == 1 and sT.get("best_iteration") == 0 and
          "path" not in (sT.get("compensated_stl") or {}) and "form deviation" in sT.get("stopped_by", ""),
          f"F6: a tolerance of {tol:.6f} mm between the form ({a0:.6f}) and the raw ({r0:.6f} mm) deviation stops after one build "
          f"({sT.get('converged')}, {len(hT)} builds, {sT.get('stopped_by')})")

    print("== C: a bridge on block supports that are removed")
    stl = tmp / "comp_bridge.stl"
    voxel_stl(stl, {(i, j, k) for i in range(12) for j in range(4) for k in range(6) if k >= 4 or i < 3 or i >= 9})
    project("lpbf_comp_bridge", stl)
    sup = {"stiffness_fraction": 0.3, "provenance": "assumed", "remove": True,
           "source": "a test value; no published default lattice stiffness is known to this project"}
    sD = run({"body": "part", "layer_thickness_sim": "0.5 mm", "inherent_strain": STRAIN, "material": MATERIAL, "supports": sup,
              "compensation": {"iterations": 3, "alpha": 1}, "locations": [{"name": "mid-span top", "point_mm": [0, 0, 6]}]},
             "C bridge")
    hD = sD.get("history") or []
    n0 = hD[0].get("max_deviation_mm", 0) if hD else 0
    best = min((h.get("max_deviation_mm", 9e9) for h in hD[1:4]), default=9e9)
    check(len(hD) >= 2 and n0 > 0 and best <= 0.10 * n0,
          f"C the best of at most 3 updates leaves {100 * best / max(n0, 1e-30):.3f} % of the bridge's largest deviation (at most 10 %)")
    print(f"   C: nominal largest deviation {n0:.5f} mm, best {best:.5f} mm, stopped by {sD.get('stopped_by')}")

    print("== section 20: the aligned RMS never exceeds the raw RMS (F3)")
    worst, count = 0.0, 0
    for what, s in runs:
        for h in s.get("history") or []:
            ar, rr = h.get("aligned_rms_deviation_mm"), h.get("rms_deviation_mm", 0)
            if ar is None:
                worst = float("inf")
                continue
            count += 1
            worst = max(worst, ar / rr if rr > 0 else (0 if ar == 0 else float("inf")))
    check(count > 0 and worst <= 1 + 1e-12, f"F3: over {count} builds the aligned RMS is at most the raw RMS (largest ratio {worst:.6f})")
    print(f"   F3: {count} builds of {len(runs)} compensations, the largest aligned RMS over raw RMS {worst:.6f}")


def main():
    if not MCP.exists():
        print("openphysics-mcp not built (run: make)")
        return 2
    tmp = Path(tempfile.mkdtemp(prefix="nvlpbfflow"))
    TMP_ROOTS.extend({str(tmp), str(tmp.resolve())})
    ws = tmp / "ws"
    common = ["--workspace", str(ws), "--allow-read", str(tmp)]
    c = Client(["--embedded"] + common)
    completed = False
    try:
        c.initialize()
        tools = {t["name"] for t in c.request("tools/list")["result"]["tools"]}
        check("lpbf_build_run" in tools, "lpbf_build_run is listed as a tool")
        if "--process" in sys.argv:
            process_checks(c, tmp)
            raise _ProcessOnly()
        if "--service" in sys.argv:
            service_checks(c, tmp)
            raise _ServiceOnly()
        if "--scan" in sys.argv:
            scan_checks(c, tmp)
            raise _ScanOnly()
        if "--thermal" in sys.argv:
            thermal_checks(c, tmp)
            raise _ThermalOnly()
        if "--supports-voxels" in sys.argv:
            support_voxel_sweep(c, tmp)
            raise _SupportsOnly()
        if "--supports" in sys.argv:
            support_failure_checks(c, tmp)
            raise _SupportsOnly()

        stl = tmp / "block.stl"
        box_stl(stl, (0, 0, 0), (12, 4, 4))  # a small bar on the plate
        v = call_ok(c, "project_create", {"name": "lpbf_block", "description": "a small powder-bed block"})
        project_dir = (v.get("project") or {}).get("directory", "")
        call_ok(c, "geometry_import", {"path": str(stl), "units": "mm", "name": "block"})
        call_ok(c, "material_define", {"material": {
            "id": "alsi10mg_test", "name": "AlSi10Mg, test values", "family": "metal", "status": "user_supplied", "processes": ["lpbf"],
            "provenance": "the elastic constants of the validation data, used here only to exercise the operation",
            "density_kg_m3": {"value": 2680}, "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}})
        call_ok(c, "material_assign", {"body": "block", "material": "alsi10mg_test", "source": "user"})
        call_ok(c, "mesh_generate", {"element_size": "1 mm"})

        print("== refusals before any solve")
        err = call_err(c, "lpbf_build_run", {"layer_thickness_sim": "1 mm", "material": MATERIAL, "cut": CUT,
                                             "inherent_strain": {k: v for k, v in STRAIN.items() if k != "provenance"}},
                       "PRECONDITION_FAILED", "an inherent strain without provenance is refused")
        check("provenance" in json.dumps(err).lower(), "the refusal names the provenance of the strain")
        call_err(c, "lpbf_build_run", {"layer_thickness_sim": "1 mm", "inherent_strain": STRAIN, "cut": CUT,
                                       "material": {k: v for k, v in MATERIAL.items() if k != "provenance"}},
                 "INVALID_PARAMS", "elastic constants without provenance are refused by the schema")
        call_err(c, "lpbf_build_run", {"layer_thickness_sim": "1 mm", "inherent_strain": STRAIN, "material": MATERIAL,
                                       "cut": {k: v for k, v in CUT.items() if k != "provenance"}},
                 "INVALID_PARAMS", "a cut without provenance is refused by the schema")
        err = call_err(c, "lpbf_build_run", {"layer_thickness_sim": "1 mm", "inherent_strain": STRAIN, "material": MATERIAL,
                                             "cut": dict(CUT, height="20 mm")}, "PRECONDITION_FAILED", "a cut outside the part is refused")
        check("crosses no element" in json.dumps(err), "the refusal says the cut crosses nothing")
        err = call_err(c, "lpbf_build_run", {"layer_thickness_sim": "1 mm", "inherent_strain": {"strain_set": "P17"},
                                             "material": MATERIAL}, "INVALID_PARAMS",
                       "a named strain set is refused: none ships with the engine")
        check("exx" in json.dumps(err), "the refusal asks for the three typed components")

        print("== a part that does not rest on the plate, and a stale mesh")
        call_ok(c, "geometry_place", {"body": "block", "z_offset": "3 mm"})
        call_ok(c, "mesh_generate", {"element_size": "1 mm"})
        err = call_err(c, "lpbf_build_run", {"layer_thickness_sim": "1 mm", "inherent_strain": STRAIN, "material": MATERIAL},
                       "PRECONDITION_FAILED", "a lifted part is refused")
        check("plate" in json.dumps(err).lower(), "the refusal says the part is not on the plate")
        call_ok(c, "geometry_place", {"body": "block", "z_offset": "0 mm"})
        call_ok(c, "mesh_generate", {"element_size": "1 mm"})
        call_ok(c, "geometry_place", {"body": "block", "rotate_z": 90})
        err = call_err(c, "lpbf_build_run", {"layer_thickness_sim": "1 mm", "inherent_strain": STRAIN, "material": MATERIAL},
                       "PRECONDITION_FAILED", "a stale mesh is refused")
        check("stale" in json.dumps(err).lower(), "the refusal says the mesh is stale")
        call_ok(c, "geometry_place", {"body": "block", "rotate_z": 0})
        call_ok(c, "mesh_generate", {"element_size": "1 mm"})

        print("== the build")
        args = {"body": "block", "build_orientation": "X", "layer_thickness_sim": "1 mm", "inherent_strain": STRAIN,
                "material": MATERIAL, "cut": CUT, "label": "block build"}
        v = call_ok(c, "lpbf_build_run", args, "lpbf_build_run")
        job, run_dir = v.get("job_id", ""), v.get("run_directory", "")
        check(v.get("analysis") == "lpbf_build", "the job is an lpbf_build analysis")
        check("declared process input" in v.get("scope", ""), "the operation does not assert that every supplied strain is calibrated")
        # Inherent strains can create stress without external mechanical loads.
        load_warnings = [w.get("message", "").lower() for w in v.get("warnings", []) if w.get("code") == "NO_LOADS"]
        check(bool(load_warnings) and all("without additional thermal or eigenstrain loading" in w for w in load_warnings),
              "the absent-mechanical-load warning qualifies its zero-state claim for process loading")
        dup = call_ok(c, "lpbf_build_run", args, "an identical build")
        check(dup.get("deduplicated") is True and dup.get("job_id") == job, "an identical build returns the running job")
        st = wait_job(c, job)
        check(st.get("state") == "succeeded", f"the build succeeded ({st.get('state')}, {json.dumps(st.get('error'))[:200]})")
        s = st.get("summary") or {}
        res, model = s.get("results") or {}, s.get("model") or {}
        print(f"   {res.get('layers')} layers, before {res.get('tip_uz_before_cut_mm'):+.4f} mm, after {res.get('tip_uz_after_cut_mm'):+.4f} mm, "
              f"springback {res.get('springback_mm'):+.4f} mm, {model.get('cut', {}).get('elements_removed')} elements cut")
        check(res.get("layers") == 4, f"one simulation layer per millimetre of height ({res.get('layers')})")
        check(res.get("stored_times") == res.get("layers", 0) + 1, "one stored time per layer, plus the state after the cut")
        check(s.get("temperature") == "not modelled", "the summary says there is no temperature field")
        check((s.get("scope") or {}).get("is_forecast") is False and (s.get("scope") or {}).get("plasticity") is False,
              "the summary's scope says what the build is not")
        ma = (s.get("scope") or {}).get("measured_accuracy") or {}
        check(ma.get("record") == "GOALS.md G20 step 3" and ma.get("criteria_met") is False and len(ma.get("datasets") or []) == 2
              and "29 %" in ma.get("short", ""),
              "the scope states the method's blind record against the AM-Bench bridges and its datasets, criterion not met")
        check((s.get("scope") or {}).get("compared_with_measurement") is False, "and that this run itself was not compared with a measurement")
        check(model.get("inherent_strain", {}).get("provenance") == "user", "the strain's provenance is recorded")
        check(model.get("cut", {}).get("provenance") == "assumed", "the cut's provenance is recorded literally")
        check(abs(res.get("largest_plate_reaction_n", 1e9)) < 1e9, "the plate reactions are reported")
        check("eight Gauss-point von Mises" in res.get("stress_field_definition", ""),
              "the build summary states the actual stress scalar definition")
        eqdef = res.get("equilibrium_error_definition", "")
        check("recovered linear free residual" in eqdef and "eigenstrain" in eqdef and
              "absolute residual in N if scale is zero" in eqdef,
              "the elastic summary defines its linear equilibrium diagnostic and zero-scale units")

        print("== the build through the ordinary result operations")
        err = call_err(c, "results_query", {"job_id": job, "quantity": "temperature"}, "UNSUPPORTED", "a temperature query on a build is refused")
        check("no temperature" in json.dumps(err).lower(), "the refusal says the analysis stores no temperature field")
        last = call_ok(c, "results_query", {"job_id": job, "quantity": "displacement", "component": "z"}, "results_query at the last stored time")
        check((last.get("statistics") or {}).get("max") is not None, f"the query returns statistics ({json.dumps(last)[:160]})")
        first = call_ok(c, "results_query", {"job_id": job, "quantity": "von_mises", "time_index": 0}, "results_query at the first stored time")
        check(first.get("time_index") == 0, "the first stored time can be queried")
        # the mesher centres the part in x and y, so the bar spans x -6..+6, y -2..+2, z 0..4: probe inside that
        pr = call_ok(c, "results_probe", {"job_id": job, "points_mm": [[5, 0, 3.5]], "history": True}, "results_probe with a history")
        check(json.dumps(pr).find('"inside": true') >= 0, "the probe point is inside the meshed volume")
        check("uz_mm" in json.dumps(pr), "the probe history carries the vertical displacement")

        print("== the result file's element birth and death")
        header = read_results_header(Path(run_dir) / "results.nvt")
        check(header is not None and header.get("version") == 4, f"the file is format version 4 ({header and header.get('version')})")
        check(header.get("has_elem_birth") and header.get("has_elem_death") and header.get("has_elem_group"),
              "the header declares element birth, death and group")
        check(header.get("has_temperature") is False, "the header says there is no temperature field")
        names = [a["name"] for a in header.get("arrays", [])]
        check("T" not in names and "elem_birth" in names and "elem_death" in names, f"the arrays are the ones the header declares ({names[:6]}...)")

        print("== a second session reads the same build")
        c2 = Client(["--embedded"] + common)
        c2.initialize()
        try:
            call_ok(c2, "project_open", {"path": project_dir}, "project_open in a second session")
            again = call_ok(c2, "results_query", {"job_id": job, "quantity": "displacement", "component": "z"}, "results_query in the second session")
            a = (again.get("statistics") or {}).get("max")
            b = (last.get("statistics") or {}).get("max")
            check(a is not None and b is not None and abs(a - b) <= 1e-9 * max(1.0, abs(b)), f"the reopened run gives the same displacement ({a} vs {b})")
        finally:
            c2.close()

        print("== the whole-part cross-check mode")
        v = call_ok(c, "lpbf_build_run", dict(args, mode="whole_part", label="whole part"), "whole_part build")
        st2 = wait_job(c, v.get("job_id", ""))
        check(st2.get("state") == "succeeded", f"the whole-part build succeeded ({st2.get('state')})")
        r2 = (st2.get("summary") or {}).get("results") or {}
        check(r2.get("layers") == 1, "the whole part is one layer")
        check(abs(r2.get("tip_uz_after_cut_mm", 0) - res.get("tip_uz_after_cut_mm", 0)) > 1e-6,
              "the whole part and the layer-by-layer build do not give the same answer, which is the point of the method")
        print(f"   layer by layer {res.get('tip_uz_after_cut_mm'):+.4f} mm against whole part {r2.get('tip_uz_after_cut_mm'):+.4f} mm")

        print("== plasticity")
        yield_ok = {"yield_strength": "292 MPa", "hardening_modulus": "1.95 GPa", "provenance": "published",
                    "source": "a test value, standing in for the library record"}
        call_err(c, "lpbf_build_run", dict(args, plasticity={k: v for k, v in yield_ok.items() if k != "source"}),
                 "INVALID_PARAMS", "a yield strength without a source is refused by the schema")
        # amended 2026-10-29 (lpbf-build.md section 15.1 item 1, before this check's first run on the change): plasticity
        # without a yield strength now takes the assigned material's; this material states none, so it is refused
        err = call_err(c, "lpbf_build_run", dict(args, plasticity={"hardening_modulus": "1 GPa", "provenance": "user",
                                                                   "source": "x"}),
                       "PRECONDITION_FAILED", "plasticity without a yield strength, on a material that states none, is refused")
        check("states none" in json.dumps(err), "the refusal says the material states no yield strength")
        v = call_ok(c, "lpbf_build_run", dict(args, plasticity=dict(yield_ok, yield_strength="100 GPa"),
                                              label="yield far above any stress"), "plastic build that never yields")
        st5 = wait_job(c, v.get("job_id", ""))
        r5 = (st5.get("summary") or {}).get("results") or {}
        check(abs(r5.get("tip_uz_after_cut_mm", 9) - res.get("tip_uz_after_cut_mm", 0)) <= 1e-12,
              f"a yield stress nothing reaches gives the elastic answer to the last digit "
              f"({r5.get('tip_uz_after_cut_mm')} against {res.get('tip_uz_after_cut_mm')})")
        check((r5.get("plasticity") or {}).get("yielded") is False, "and reports that nothing yielded")
        eqdef = r5.get("equilibrium_error_definition", "")
        check("accepted nonlinear free residual" in eqdef and "incremental reaction" in eqdef and
              "initial nonlinear predictor" in eqdef and "absolute residual in N if scale is zero" in eqdef,
              "the J2 summary defines accepted nonlinear balance rather than the last linear correction")
        v = call_ok(c, "lpbf_build_run", dict(args, plasticity=dict(yield_ok, yield_strength="60 MPa",
                                                                    hardening_modulus="2 GPa"),
                                              label="low yield, hardening"), "plastic build that yields")
        st6 = wait_job(c, v.get("job_id", ""))
        check(st6.get("state") == "succeeded", f"the plastic build succeeded ({st6.get('state')}: "
                                               f"{json.dumps(st6.get('error'))[:300]})")
        r6 = (st6.get("summary") or {}).get("results") or {}
        p6 = r6.get("plasticity") or {}
        check(p6.get("yielded") is True and p6.get("peak_equivalent_plastic_strain", 0) > 0,
              f"a low yield stress yields ({p6.get('peak_equivalent_plastic_strain')})")
        cap = 60.0 + 2000.0 * (p6.get("peak_equivalent_plastic_strain") or 0)
        check(r6.get("peak_von_mises_before_cut_mpa", 1e9) <= cap * (1 + 1e-6),
              f"the peak von Mises stays under the hardened yield stress sigma_y + H alpha "
              f"({r6.get('peak_von_mises_before_cut_mpa')} MPa against {cap:.2f})")
        check(p6.get("newton_iterations", 0) > 0, "the plastic build reports what the Newton loop cost")
        print(f"   elastic {res.get('tip_uz_after_cut_mm'):+.4f} mm, yielding {r6.get('tip_uz_after_cut_mm'):+.4f} mm, "
              f"peak plastic strain {p6.get('peak_equivalent_plastic_strain'):.5f}")

        print("== supports")
        SUP = {"stiffness_fraction": 0.3, "provenance": "assumed",
               "source": "a test value; no published default lattice stiffness is known to this project"}
        # a box standing on the plate has no downward-facing surface over empty space: no supports
        v = call_ok(c, "lpbf_build_run", dict(args, supports=SUP, label="box with supports"), "box with supports")
        stb = wait_job(c, v.get("job_id", ""))
        rb = (stb.get("summary") or {}).get("results") or {}
        check(stb.get("state") == "succeeded" and "supports" not in rb,
              "a part with no overhang gets no support")
        check(abs(rb.get("tip_uz_after_cut_mm", 9) - res.get("tip_uz_after_cut_mm", 0)) <= 1e-12,
              "and builds exactly as it does without the supports option")
        # a bridge on two legs: legs x 0-3 and 9-12, span x 0-12 at z 4-6, 4 wide; the gap under the span is
        # 6 x 4 x 4 cells, so exactly 96 support elements at 1 mm
        cells = {(i, j, k) for i in range(12) for j in range(4) for k in range(6)
                 if k >= 4 or i < 3 or i >= 9}
        bridge = tmp / "bridge.stl"
        voxel_stl(bridge, cells)
        call_ok(c, "project_create", {"name": "lpbf_bridge", "description": "a bridge on two legs"})
        call_ok(c, "geometry_import", {"path": str(bridge), "units": "mm", "name": "bridge"})
        call_ok(c, "material_define", {"material": {
            "id": "alsi10mg_test", "name": "AlSi10Mg, test values", "family": "metal", "status": "user_supplied",
            "processes": ["lpbf"], "provenance": "test values, only to exercise the operation",
            "density_kg_m3": {"value": 2680}, "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}})
        call_ok(c, "material_assign", {"body": "bridge", "material": "alsi10mg_test", "source": "user"})
        call_ok(c, "mesh_generate", {"element_size": "1 mm"})
        bargs = {"body": "bridge", "build_orientation": "X", "layer_thickness_sim": "1 mm", "inherent_strain": STRAIN,
                 "material": MATERIAL}
        v = call_ok(c, "lpbf_build_run", dict(bargs, label="bridge without supports"), "bridge without supports")
        s_no = wait_job(c, v.get("job_id", ""))
        r_no = (s_no.get("summary") or {}).get("results") or {}
        v = call_ok(c, "lpbf_build_run", dict(bargs, supports=dict(SUP, remove=True), label="bridge with supports"),
                    "bridge with supports")
        s_yes = wait_job(c, v.get("job_id", ""))
        check(s_yes.get("state") == "succeeded", f"the bridge builds on its supports ({s_yes.get('state')}: "
                                                 f"{json.dumps(s_yes.get('error'))[:200]})")
        r_yes = (s_yes.get("summary") or {}).get("results") or {}
        sp = r_yes.get("supports") or {}
        check(sp.get("elements") == 96, f"exactly the 96 cells under the span become support ({sp.get('elements')})")
        check(sp.get("part_elements") == len(cells), f"the part keeps its {len(cells)} elements ({sp.get('part_elements')})")
        d_no, d_yes = r_no.get("max_displacement_before_cut_mm", 0), r_yes.get("max_displacement_before_cut_mm", 0)
        check(abs(d_no - d_yes) > 1e-6 * max(d_no, 1e-9),
              f"the supports change how the bridge builds ({d_no:.5f} mm without, {d_yes:.5f} mm with)")
        nvt = Path(v.get("run_directory", "")) / "results.nvt"
        group = read_results_array(nvt, "elem_group") or []
        death = read_results_array(nvt, "elem_death") or []
        birth = read_results_array(nvt, "elem_birth") or []
        sup_idx = [i for i, g in enumerate(group) if g == 1]
        check(len(sup_idx) == 96, f"the result file marks the 96 supports as group 1 ({len(sup_idx)})")
        check(sup_idx and all(death[i] >= 0 for i in sup_idx) and all(death[i] > birth[i] for i in sup_idx),
              "every support is born with its layer and dies when it is removed")
        check(all(death[i] < 0 for i, g in enumerate(group) if g == 0), "no part element dies (there is no cut)")
        job_yes = (v or {}).get("job_id", "")
        q = call_ok(c, "results_query", {"job_id": job_yes, "quantity": "displacement"}, "results of the supported bridge")
        check(len(json.dumps(q)) > 50, "the supported build is readable through the ordinary result operations")
        # P3/P4 (written before the first run). P3: on the supported bridge the all-element peak is the larger of the part's and
        # the supports' (no island here), the part's sits outside the supports' box (|x| < 3, z < 4 mm in the build frame), the supports' inside
        # it, and after the removal the part's nodal peak is the all-element one. P4: with a yield strength between the part's
        # and the supports' peaks the default check is on the part (below, no YIELD_EXCEEDED, the all-element peak named in a
        # note), scope all_elements finds the supports (exceeded, YIELD_EXCEEDED), and a yield strength below the part's peak
        # warns on the part in the default scope, naming the part. The bridge's supports are softer than its part (peaks 64.7 and 352.1
        # MPa on 2026-10-29), so P4 runs on a plate on a column whose full-stiffness supports carry more.
        gall = (r_yes.get("peak_von_mises_gauss_point") or {})
        gpt, gsu = (r_yes.get("peak_von_mises_gauss_point_part") or {}), (r_yes.get("peak_von_mises_gauss_point_supports") or {})
        check(abs(gall.get("value_mpa", -1) - max(gpt.get("value_mpa", 0), gsu.get("value_mpa", 0))) <= 1e-12 * max(gall.get("value_mpa", 1), 1e-30) and
              sp.get("island_elements_removed_with_them", 0) == 0,
              f"P3: the all-element peak is the larger of the part's {gpt.get('value_mpa')} and the supports' {gsu.get('value_mpa')} MPa ({gall.get('value_mpa')})")
        cp_, cs_ = gpt.get("element_centre_mm") or [0, 0, 0], gsu.get("element_centre_mm") or [0, 0, 0]
        in_sup = lambda q: abs(q[0]) < 3 and q[2] < 4  # the build frame is centred on the part: the span runs x -6 to 6
        check(not in_sup(cp_) and in_sup(cs_), f"P3: the part's peak lies outside the supports' box ({cp_}) and the supports' inside it ({cs_})")
        check(r_yes.get("peak_von_mises_part_after_cut_mpa") == r_yes.get("peak_von_mises_after_cut_mpa"),
              f"P3: after the support removal the part's nodal peak is the all-element one ({r_yes.get('peak_von_mises_part_after_cut_mpa')} MPa)")
        # P4 needs a build whose supports carry more than the part: a 12 x 12 x 2 mm plate on a 2 x 2 mm column, 8 mm high, with
        # supports at their full stiffness under the plate (exploratory run, 2026-10-29: part 246.3 MPa, supports 698.7 MPa)
        plate = {(i, j, k) for i in range(12) for j in range(12) for k in range(10) if k >= 8 or (5 <= i < 7 and 5 <= j < 7)}
        plate_stl = tmp / "plate_on_column.stl"
        voxel_stl(plate_stl, plate)
        call_ok(c, "project_create", {"name": "lpbf_plate", "description": "a plate on a column, on stiff supports"})
        call_ok(c, "geometry_import", {"path": str(plate_stl), "units": "mm", "name": "bridge"})

        def yield_mat(mid, y_mpa):
            m = {"id": mid, "name": "AlSi10Mg, test values" + (" with a yield" if y_mpa else ""), "family": "metal", "status": "user_supplied",
                 "processes": ["lpbf"], "provenance": "test values, only to exercise the yield check",
                 "density_kg_m3": {"value": 2680}, "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}
            if y_mpa:
                m["yield_strength_pa"] = {"value": y_mpa * 1e6, "note": "a test value"}
            call_ok(c, "material_define", {"material": m})
            call_ok(c, "material_assign", {"body": "bridge", "material": mid, "source": "user"})
            call_ok(c, "mesh_generate", {"element_size": "1 mm"})

        def yrun(extra, what):
            vv = call_ok(c, "lpbf_build_run", dict(bargs, supports=dict(SUP, stiffness_fraction=1.0, remove=True), label=what, **extra), what)
            ss = wait_job(c, vv.get("job_id", ""))
            check(ss.get("state") == "succeeded", f"{what} succeeded ({ss.get('state')})")
            rr = (ss.get("summary") or {}).get("results") or {}
            return rr, [w for w in (ss.get("summary") or {}).get("warnings") or [] if w.get("code") == "YIELD_EXCEEDED"]
        yield_mat("alsi10mg_plain", 0)
        r0, w0 = yrun({}, "plate on stiff supports, no yield strength known")
        pmax = (r0.get("peak_von_mises_gauss_point_part") or {}).get("value_mpa", 0)
        smax = (r0.get("peak_von_mises_gauss_point_supports") or {}).get("value_mpa", 0)
        check(smax > pmax > 0, f"P4: the setting for the yield test: the supports' peak {smax:.3f} MPa is above the part's {pmax:.3f} MPa")
        check(abs((r0.get("peak_von_mises_gauss_point") or {}).get("value_mpa", -1) - smax) <= 1e-12 * smax,
              "P3: the all-element peak is the supports' where theirs is the larger")
        if smax > pmax > 0:
            ymid = (pmax * smax) ** 0.5
            yield_mat("alsi10mg_ybetween", ymid)
            rd, wd = yrun({}, "plate, yield between the peaks, default scope")
            yd = (rd.get("checks") or {}).get("yield") or {}
            check(yd.get("result") == "below" and yd.get("scope") == "part" and not wd and "note" in yd and
                  abs(yd.get("peak_von_mises_gauss_point_mpa", 0) - pmax) <= 1e-9 * pmax and
                  abs(yd.get("peak_von_mises_gauss_point_all_elements_mpa", 0) - smax) <= 1e-9 * smax,
                  f"P4: a yield strength of {ymid:.3f} MPa is not exceeded by the part ({yd.get('result')}, {yd.get('peak_von_mises_gauss_point_mpa')} MPa), no warning")
            ra, wa = yrun({"yield_check": {"scope": "all_elements"}}, "plate, yield between the peaks, all elements")
            ya = (ra.get("checks") or {}).get("yield") or {}
            check(ya.get("result") == "exceeded" and ya.get("scope") == "all_elements" and len(wa) == 1 and "any element" in wa[0].get("message", ""),
                  f"P4: scope all_elements finds the supports' peak ({ya.get('result')}, {len(wa)} warning)")
            yield_mat("alsi10mg_ylow", 0.5 * pmax)
            rl, wl = yrun({}, "plate, yield below the part's peak, default scope")
            yl = (rl.get("checks") or {}).get("yield") or {}
            check(yl.get("result") == "exceeded" and len(wl) == 1 and "the part's" in wl[0].get("message", ""),
                  f"P4: a yield strength below the part's peak warns on the part ({yl.get('result')}: {wl[0].get('message', '')[:90] if wl else 'no warning'})")
        print(f"   bridge: {sp.get('elements')} support elements; largest displacement {d_no:.5f} mm without, "
              f"{d_yes:.5f} mm with, {sp.get('max_displacement_after_support_removal_mm'):.5f} mm after removing them")

        print("== the support rule")
        def supports_of(stl_path, name, rule="overhang"):
            call_ok(c, "project_create", {"name": f"lpbf_{name}", "description": f"supports on {name}"})
            call_ok(c, "geometry_import", {"path": str(stl_path), "units": "mm", "name": name})
            call_ok(c, "material_define", {"material": {
                "id": "alsi10mg_test", "name": "AlSi10Mg, test values", "family": "metal", "status": "user_supplied",
                "processes": ["lpbf"], "provenance": "test values, only to exercise the operation",
                "density_kg_m3": {"value": 2680}, "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}})
            call_ok(c, "material_assign", {"body": name, "material": "alsi10mg_test", "source": "user"})
            call_ok(c, "mesh_generate", {"element_size": "1 mm"})
            vv = call_ok(c, "lpbf_build_run", {"body": name, "build_orientation": "X", "layer_thickness_sim": "1 mm",
                                               "inherent_strain": STRAIN, "material": MATERIAL,
                                               "supports": dict(SUP, rule=rule), "label": f"{name} {rule}"},
                         f"{name} with {rule} supports")
            ss = wait_job(c, vv.get("job_id", ""))
            return ((ss.get("summary") or {}).get("results") or {}).get("supports") or {}, ss.get("state")
        # a block with a channel through it along x, 4 x 4 mm, 3 mm above the plate: the channel's ceiling faces down,
        # and the column under it lands on the channel's floor, which is part
        chan = {(i, j, k) for i in range(16) for j in range(10) for k in range(10) if not (3 <= j < 7 and 3 <= k < 7)}
        chan_stl = tmp / "channel.stl"
        voxel_stl(chan_stl, chan)
        sp_ch, st_ch = supports_of(chan_stl, "channel")
        check(st_ch == "succeeded" and not sp_ch.get("elements"),
              f"a closed channel gets no support inside (overhang rule: {sp_ch.get('elements', 0)} elements)")
        sp_ch_old, _ = supports_of(chan_stl, "channel_old", "every_column")
        check(sp_ch_old.get("elements", 0) == 16 * 4 * 4,
              f"the wave-4 rule filled the channel (every_column: {sp_ch_old.get('elements')} elements, 256 expected)")
        sp_ch_all, _ = supports_of(chan_stl, "channel_all", "overhang_all")
        check(sp_ch_all.get("elements", 0) == 16 * 4 * 4 and sp_ch_all.get("rule") == "overhang_all",
              f"the overhang_all sensitivity supports the channel ceiling down to its floor ({sp_ch_all.get('elements')} "
              f"elements, 256 expected)")
        lean60 = tmp / "lean60.stl"
        prism_stl(lean60, 60)
        sp60, st60 = supports_of(lean60, "lean60")
        check(st60 == "succeeded" and sp60.get("elements", 0) > 0,
              f"a face 30 degrees from the horizontal gets support ({sp60.get('elements')} elements, "
              f"{sp60.get('supported_faces')} faces)")
        check(str(sp60.get("critical_angle_source", "")).startswith("assumed"),
              f"an angle not given is reported as assumed, not as given ({sp60.get('critical_angle_source', '')[:60]})")
        lean30 = tmp / "lean30.stl"
        prism_stl(lean30, 30)
        sp30, st30 = supports_of(lean30, "lean30")
        check(st30 == "succeeded" and not sp30.get("elements"),
              f"a face 60 degrees from the horizontal gets none (steeper than 45; "
              f"{sp30.get('downward_faces_steeper_than_the_angle', 0)} downward voxel faces judged steep)")
        print(f"   channel: {sp_ch.get('elements', 0)} support elements (wave-4 rule: {sp_ch_old.get('elements')}, "
              f"overhang_all: {sp_ch_all.get('elements')}); "
              f"lean 60: {sp60.get('elements')}; lean 30: {sp30.get('elements', 0)}")

        print("== typed supports (docs/contracts/supports.md S7 to S9)")
        # the bridge again: legs x 0-3 and 9-12, deck z 4-6; block supports with their assumed defaults
        call_ok(c, "project_create", {"name": "lpbf_bridge_typed", "description": "typed supports on the bridge"})
        call_ok(c, "geometry_import", {"path": str(bridge), "units": "mm", "name": "bridge"})
        call_ok(c, "material_define", {"material": {
            "id": "alsi10mg_test", "name": "AlSi10Mg, test values", "family": "metal", "status": "user_supplied",
            "processes": ["lpbf"], "provenance": "test values, only to exercise the operation",
            "density_kg_m3": {"value": 2680}, "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}})
        call_ok(c, "material_assign", {"body": "bridge", "material": "alsi10mg_test", "source": "user"})
        call_ok(c, "mesh_generate", {"element_size": "1 mm"})
        gen = {"body": "bridge", "layer_thickness_sim": "1 mm", "material": MATERIAL}
        g = call_ok(c, "lpbf_supports_generate", dict(gen, supports={"type": "block"}), "block supports generated")
        sp = g.get("supports") or {}
        check(g.get("support_elements") == 96, f"S7: block supports fill the bridge's span only ({g.get('support_elements')} of 96)")
        band = (sp.get("homogenised") or {}).get("bands") or [{}]
        check(abs(sp.get("volume_mm3", 0) - 96 * band[0].get("solid_fraction", -1)) < 1e-9,
              f"S7: the support volume is the counted voxels times their solid fraction ({sp.get('volume_mm3')} mm3)")
        check(set(sp.get("assumed") or []) >= {"wall_thickness", "spacing", "relative_density"},
              f"S8: every default used is listed as assumed ({sp.get('assumed')})")
        check(all(q.get("source") for q in sp.get("parameters") or []), "S8: every parameter carries its source")
        g2 = call_ok(c, "lpbf_supports_generate", dict(gen, supports={"type": "block", "offset_from_part": {
            "value": "1 mm", "provenance": "user", "source": "flow test"}}), "block supports with an offset")
        check(g2.get("support_elements") == 64 and (g2.get("supports") or {}).get("columns_dropped_for_offset") == 8,
              f"S7: an offset of 1 mm keeps the columns next to the legs free ({g2.get('support_elements')} of 64, "
              f"{(g2.get('supports') or {}).get('columns_dropped_for_offset')} columns dropped)")
        call_err(c, "lpbf_supports_generate", dict(gen, supports={"type": "block", "wall_thickness": "0.3 mm"}),
                 "PRECONDITION_FAILED", "S8: a parameter without a source is refused")
        call_err(c, "lpbf_supports_generate", dict(gen, supports={"type": "scaffold"}), "INVALID_PARAMS",
                 "S8: an unknown support type is refused")
        call_err(c, "lpbf_supports_generate", dict(gen, supports={"type": "block", "wall_thickness": "3 mm", "provenance": "user",
                 "source": "flow test"}), "PRECONDITION_FAILED", "S8: a wall thicker than its pitch is refused")
        for t in ("thin_wall", "cone", "tree", "lattice"):
            print(f"   generating {t} supports", flush=True)
            started = time.monotonic()
            try:
                gt = call_ok(c, "lpbf_supports_generate", dict(gen, supports={"type": t}), f"{t} supports generated")
            finally:
                print(f"   {t} supports request elapsed {time.monotonic() - started:.3f} s", flush=True)
            bt = ((gt.get("supports") or {}).get("homogenised") or {}).get("bands") or [{}]
            check(gt.get("support_elements") == 96 and 0 < bt[0].get("stiffness_vertical", 0) < 1,
                  f"S7: {t} supports on the span, homogenised stiffness {bt[0].get('stiffness_vertical')}")
        v = call_ok(c, "lpbf_build_run", dict(bargs, supports={"type": "block", "remove": True}), "the bridge on block supports")
        stt = wait_job(c, v.get("job_id", ""))
        rt = ((stt.get("summary") or {}).get("results") or {}).get("supports") or {}
        check(stt.get("state") == "succeeded" and rt.get("elements") == 96,
              f"the build uses exactly the generated supports ({rt.get('elements')})")
        nvt = Path(v.get("run_directory", "")) / "results.nvt"
        grp, dth = read_results_array(nvt, "elem_group") or [], read_results_array(nvt, "elem_death") or []
        check(grp and all(dth[i] >= 0 for i, gg in enumerate(grp) if gg == 1), "S9: after removal no support element is active")
        # a slab standing on its supports alone: the forces they exert on it balance
        slab = {(i, j, k) for i in range(6) for j in range(4) for k in range(2)}
        slab_stl = tmp / "slab.stl"
        voxel_stl(slab_stl, slab)
        call_ok(c, "project_create", {"name": "lpbf_slab", "description": "a slab on supports alone"})
        call_ok(c, "geometry_import", {"path": str(slab_stl), "units": "mm", "name": "slab"})
        call_ok(c, "geometry_place", {"body": "slab", "z_offset": "3 mm"})
        call_ok(c, "material_define", {"material": {
            "id": "alsi10mg_test", "name": "AlSi10Mg, test values", "family": "metal", "status": "user_supplied",
            "processes": ["lpbf"], "provenance": "test values, only to exercise the operation",
            "density_kg_m3": {"value": 2680}, "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}})
        call_ok(c, "material_assign", {"body": "slab", "material": "alsi10mg_test", "source": "user"})
        call_ok(c, "mesh_generate", {"element_size": "1 mm"})
        v = call_ok(c, "lpbf_build_run", {"body": "slab", "build_orientation": "X", "layer_thickness_sim": "1 mm",
                                          "inherent_strain": STRAIN, "material": MATERIAL,
                                          "supports": {"type": "block", "remove": True,
                                                       "height_above_plate": "3 mm"}}, "the slab on block supports")
        sts = wait_job(c, v.get("job_id", ""))
        rs = ((sts.get("summary") or {}).get("results") or {}).get("supports") or {}
        to = rs.get("tear_off") or {}
        res_n = sum(x * x for x in to.get("resultant_n", [1, 1, 1])) ** 0.5
        check(sts.get("state") == "succeeded" and rs.get("held_3_2_1_after_removal") and to.get("largest_nodal_force_n", 0) > 0
              and res_n < 1e-6 * to.get("largest_nodal_force_n", 1),
              f"S9: a slab on its supports alone: tear-off largest {to.get('largest_nodal_force_n')} N, resultant {res_n:.2e} N")
        call_err(c, "lpbf_build_run", {"body": "slab", "build_orientation": "X", "layer_thickness_sim": "1 mm",
                                       "inherent_strain": STRAIN, "material": MATERIAL,
                                       "supports": {"type": "block", "height_above_plate": "5 mm"}},
                 "PRECONDITION_FAILED", "a support height that does not match the placement is refused")
        print(f"   block on the bridge: {g.get('support_elements')} elements, {sp.get('volume_mm3'):.2f} mm3, contact "
              f"{sp.get('contact_area_mm2'):.2f} mm2; with a 1 mm offset {g2.get('support_elements')}; slab tear-off "
              f"{to.get('largest_nodal_force_n'):.3f} N largest, resultant {res_n:.1e} N")

        print("== the 3-2-1 hold on an adaptive mesh")
        # a slab on supports alone, 24 x 24 x 5 mm at 1 mm: its underside rests on supports, so the adaptive mesh coarsens
        # it; the force the supports release there sits on hanging nodes no element uses any more and must reach their
        # masters (without that the separated slab moved 15.9 times too far), and the hold after removal must not take a
        # hanging node
        wide = {(i, j, k) for i in range(24) for j in range(24) for k in range(5)}
        wide_stl = tmp / "wide.stl"
        voxel_stl(wide_stl, wide)
        res321 = {}
        for mode in ("uniform", "adaptive"):
            call_ok(c, "project_create", {"name": f"lpbf_wide_{mode}", "description": "a wide slab on supports"})
            call_ok(c, "geometry_import", {"path": str(wide_stl), "units": "mm", "name": "slab"})
            call_ok(c, "geometry_place", {"body": "slab", "z_offset": "3 mm"})
            call_ok(c, "material_define", {"material": {
                "id": "alsi10mg_test", "name": "AlSi10Mg, test values", "family": "metal", "status": "user_supplied",
                "processes": ["lpbf"], "provenance": "test values, only to exercise the operation",
                "density_kg_m3": {"value": 2680}, "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}})
            call_ok(c, "material_assign", {"body": "slab", "material": "alsi10mg_test", "source": "user"})
            call_ok(c, "mesh_generate", {"element_size": "1 mm"})
            req = {"body": "slab", "build_orientation": "X", "layer_thickness_sim": "1 mm", "inherent_strain": STRAIN,
                   "material": MATERIAL, "supports": {"type": "block", "remove": True}}
            if mode == "adaptive":
                req["adaptive_mesh"] = {"max_element_size": "8 mm"}
            v = call_ok(c, "lpbf_build_run", req, f"the wide slab, {mode}")
            stw = wait_job(c, v.get("job_id", ""), tries=300)
            rw = (stw.get("summary") or {}).get("results") or {}
            res321[mode] = (stw.get("state"), rw.get("max_displacement_before_cut_mm"),
                            (rw.get("supports") or {}).get("max_displacement_after_support_removal_mm"),
                            (rw.get("adaptive_mesh") or {}).get("hanging_nodes"))
            balance(rw, f"the wide slab, {mode}")
        (su, pu, au, _), (sa, pa, aa, ha) = res321["uniform"], res321["adaptive"]
        check(su == sa == "succeeded" and (ha or 0) > 0, f"the adaptive slab has hanging nodes ({ha}) and both builds run")
        check(pu and pa and abs(pa / pu - 1) < 0.03 and au and aa and abs(aa / au - 1) < 0.03,
              f"released forces reach the masters of unused hanging nodes: the adaptive slab separates like the uniform one "
              f"(on the plate {pu:.5f} / "
              f"{pa:.5f} mm, separated {au:.5f} / {aa:.5f} mm)")

        print("== the release on an adaptive mesh (V12 through the operation, docs/contracts/lpbf-build.md section 14)")
        # the stepped part of mechtest's V12: a base 12 x 12 x 4 mm, a wing 7 mm wide at its side 2 mm higher and a raised
        # wing 9 mm wide beyond it 1 mm higher still, all 12 mm wide, standing 2 mm above the plate on block supports, cut at
        # 1.5 mm and freed with them. Thin wings over wide supports make coarse supports under fine part elements, the
        # constraints whose release was lost (a nozzle spike of a private design study, GOALS.md G19 step 9)
        stepped = ({(i, j, k) for i in range(12) for j in range(12) for k in range(4)} |
                   {(i, j, k) for i in range(12, 19) for j in range(12) for k in range(2, 4)} |
                   {(i, j, k) for i in range(19, 28) for j in range(12) for k in range(3, 5)})
        stepped_stl = tmp / "stepped.stl"
        voxel_stl(stepped_stl, stepped)
        res12 = {}
        for mode in ("uniform", "adaptive"):
            call_ok(c, "project_create", {"name": f"lpbf_stepped_{mode}", "description": "a stepped part on supports, cut through them"})
            call_ok(c, "geometry_import", {"path": str(stepped_stl), "units": "mm", "name": "stepped"})
            call_ok(c, "geometry_place", {"body": "stepped", "z_offset": "2 mm"})
            call_ok(c, "material_define", {"material": {
                "id": "alsi10mg_test", "name": "AlSi10Mg, test values", "family": "metal", "status": "user_supplied",
                "processes": ["lpbf"], "provenance": "test values, only to exercise the operation",
                "density_kg_m3": {"value": 2680}, "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}})
            call_ok(c, "material_assign", {"body": "stepped", "material": "alsi10mg_test", "source": "user"})
            call_ok(c, "mesh_generate", {"element_size": "1 mm"})
            req = {"body": "stepped", "build_orientation": "X", "layer_thickness_sim": "1 mm",
                   "inherent_strain": {"exx": -0.0025, "eyy": -0.0025, "ezz": 0, "provenance": "user",
                                       "source": "a test tensor, not a calibration"},
                   "material": MATERIAL, "numerics": {"solver": "direct"},
                   "supports": {"type": "block", "remove": True, "height_above_plate": "2 mm"},
                   "cut": {"height": "1.5 mm", "kerf": "0.3 mm", "from_x": "0 mm", "provenance": "assumed"}}
            if mode == "adaptive":
                req["adaptive_mesh"] = {"max_element_size": "2 mm"}
            v = call_ok(c, "lpbf_build_run", req, f"the stepped part, {mode}")
            st12 = wait_job(c, v.get("job_id", ""), tries=300)
            r12 = (st12.get("summary") or {}).get("results") or {}
            res12[mode] = (st12.get("state"), (r12.get("supports") or {}).get("max_displacement_after_support_removal_mm"),
                           (r12.get("adaptive_mesh") or {}).get("hanging_nodes"))
            balance(r12, f"V12 the stepped part, {mode}")
        (su, au, _), (sa, aa, ha) = res12["uniform"], res12["adaptive"]
        check(su == sa == "succeeded" and (ha or 0) > 0, f"V12: the stepped part's adaptive mesh has hanging nodes ({ha}) and both builds run")
        check(au and aa and abs(aa / au - 1) <= 0.05,
              f"V12: the freed stepped part moves alike on both meshes (largest displacement after removal {au} / {aa} mm)")
        print(f"   V12 the stepped part: {ha} hanging nodes; largest displacement after removal {au} mm uniform, {aa} mm adaptive")

        print("== supports in the FFF print (heat model and stress history)")
        call_ok(c, "project_create", {"name": "fff_bridge_supports", "description": "the bridge printed in PLA on block supports"})
        call_ok(c, "geometry_import", {"path": str(bridge), "units": "mm", "name": "bridge"})
        call_ok(c, "material_assign", {"body": "bridge", "material": "pla_generic_demo", "source": "user"})
        call_ok(c, "mesh_generate", {"element_size": "1 mm"})
        proc = {"layer_height": "1 mm", "nozzle_temperature": "210 degC", "bed_temperature": "60 degC", "ambient_temperature": "30 degC",
                "deposition_rate": "8 mm^3/s", "min_layer_time": "8 s", "cooldown_bed_on": "30 s", "cooldown_bed_off": "30 s",
                "thermal_substeps": 2, "provenance": "user"}
        v = call_ok(c, "mech_print_run", {"process": proc, "supports": {"type": "block"}}, "the bridge printed on block supports")
        stf = wait_job(c, v.get("job_id", ""), tries=600)
        rf = (stf.get("summary") or {}).get("results") or {}
        spf = rf.get("supports") or {}
        check(stf.get("state") == "succeeded" and spf.get("elements") == 96 and spf.get("removed_after_release") == 96,
              f"the print deposits the 96 support elements and removes them after the release ({spf.get('elements')}, "
              f"{spf.get('removed_after_release')})")
        check(rf.get("heat_into_bed_during_print_j", 0) > 0 and (spf.get("tear_off") or {}).get("largest_nodal_force_n", -1) >= 0,
              f"the print reports the heat into the bed ({rf.get('heat_into_bed_during_print_j')} J) and the tear-off")
        bf = ((spf.get("homogenised") or {}).get("bands") or [{}])[0]
        check(bf.get("surface_per_volume_per_mm", 0) > 0, f"the band carries its surface per volume ({bf.get('surface_per_volume_per_mm')} per mm)")

        print("== an adaptive mesh")
        # a block thick enough to have an inside: 20 x 12 x 6 mm at 1 mm, coarse up to 2 mm with a one-voxel band
        blk = tmp / "slab.stl"
        box_stl(blk, (0, 0, 0), (20, 12, 6))
        call_ok(c, "project_create", {"name": "lpbf_adaptive", "description": "a slab on an adaptive mesh"})
        call_ok(c, "geometry_import", {"path": str(blk), "units": "mm", "name": "slab"})
        call_ok(c, "material_define", {"material": {
            "id": "alsi10mg_test", "name": "AlSi10Mg, test values", "family": "metal", "status": "user_supplied",
            "processes": ["lpbf"], "provenance": "test values, only to exercise the operation",
            "density_kg_m3": {"value": 2680}, "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}})
        call_ok(c, "material_assign", {"body": "slab", "material": "alsi10mg_test", "source": "user"})
        call_ok(c, "mesh_generate", {"element_size": "1 mm"})
        sargs = {"body": "slab", "build_orientation": "X", "layer_thickness_sim": "1 mm", "inherent_strain": STRAIN,
                 "material": MATERIAL}
        v = call_ok(c, "lpbf_build_run", dict(sargs, adaptive_mesh={"max_element_size": "2 mm", "fine_band_voxels": 1},
                                              label="adaptive slab"), "adaptive build")
        model = v.get("model") or {}
        check(model.get("hanging_nodes", 0) > 0 and model.get("elements", 0) < model.get("uniform_elements", 0),
              f"the adaptive mesh has fewer elements than the uniform one and hanging nodes between them "
              f"({model.get('elements')} against {model.get('uniform_elements')}, {model.get('hanging_nodes')} hanging)")
        sta = wait_job(c, v.get("job_id", ""))
        check(sta.get("state") == "succeeded", f"the adaptive build succeeded ({sta.get('state')}: {json.dumps(sta.get('error'))[:200]})")
        nvt = Path(v.get("run_directory", "")) / "results.nvt"
        hdr = read_results_header(nvt) or {}
        counts = {a["name"]: a["count"] for a in hdr.get("arrays", [])}
        ne, nn = hdr.get("nelems") or counts.get("elem_group"), hdr.get("nnodes") or counts.get("fixed")
        check(counts.get("conn") == 8 * ne, f"the result file holds hex8 elements only ({counts.get('conn')} = 8 x {ne})")
        xyz = read_results_array(nvt, "xyz")
        conn = read_results_array(nvt, "conn")
        mu = read_results_array(nvt, "mech_u")
        last = len(mu) // (3 * nn) - 1
        u = mu[3 * nn * last:3 * nn * (last + 1)]
        # a node at the middle of a coarse element's top edge is governed by the constraint from its first use (it is laid
        # on that face), so it must carry the mean of the edge ends; a bottom-edge node belongs to the layer below and
        # moved on its own before the coarse element was laid on it, so it is not checked
        pos = {tuple(round(x * 1e6) for x in xyz[3 * n:3 * n + 3]): n for n in range(nn)}
        worst, checked = 0.0, 0
        for e in range(ne):
            nds = conn[8 * e:8 * e + 8]
            pts = [xyz[3 * n:3 * n + 3] for n in nds]
            if max(p[0] for p in pts) - min(p[0] for p in pts) < 1.5e-3:
                continue  # a voxel: no hanging node on it
            ztop = max(p[2] for p in pts)
            for a in range(8):
                for b in range(a + 1, 8):
                    if abs(pts[a][2] - ztop) > 1e-9 or abs(pts[b][2] - ztop) > 1e-9:
                        continue
                    if abs(pts[a][0] - pts[b][0]) > 1e-9 and abs(pts[a][1] - pts[b][1]) > 1e-9:
                        continue  # a diagonal, not an edge
                    mid = tuple(round((pts[a][k] + pts[b][k]) / 2 * 1e6) for k in range(3))
                    m = pos.get(mid)
                    if m is None:
                        continue
                    for k in range(3):
                        ref = 0.5 * (u[3 * nds[a] + k] + u[3 * nds[b] + k])
                        worst = max(worst, abs(u[3 * m + k] - ref))
                    checked += 1
        umax = max(abs(x) for x in u) or 1.0
        check(checked > 0 and worst <= 1e-12 * umax,
              f"the {checked} hanging nodes on coarse top edges carry the mean of their edge ends in the file (worst {worst / umax:.1e} of the largest displacement)")
        print(f"   adaptive slab: {model.get('elements')} elements against {model.get('uniform_elements')} uniform, "
              f"{model.get('hanging_nodes')} hanging nodes; {checked} top-edge hanging nodes checked in the file, worst "
              f"{worst / umax:.1e} of the largest displacement")
        q = call_ok(c, "results_query", {"job_id": v.get("job_id"), "quantity": "displacement"}, "results of the adaptive build")
        check(len(json.dumps(q)) > 50, "the adaptive build is readable through the ordinary result operations")

        print("== fitting an inherent strain of our own")
        # a bar long enough to bow: the 12 mm block's free-end face reaches the plate, where u_z is held at zero
        bar = tmp / "bar.stl"
        box_stl(bar, (0, 0, 0), (24, 4, 4))
        call_ok(c, "project_create", {"name": "lpbf_fit", "description": "a bar to fit an inherent strain on"})
        call_ok(c, "geometry_import", {"path": str(bar), "units": "mm", "name": "bar"})
        call_ok(c, "material_define", {"material": {
            "id": "alsi10mg_test", "name": "AlSi10Mg, test values", "family": "metal", "status": "user_supplied",
            "processes": ["lpbf"], "provenance": "the elastic constants of the validation data, used here only to "
                                                 "exercise the operation",
            "density_kg_m3": {"value": 2680}, "youngs_modulus_pa": {"value": 70e9}, "poisson_ratio": {"value": 0.33}}})
        call_ok(c, "material_assign", {"body": "bar", "material": "alsi10mg_test", "source": "user"})
        call_ok(c, "mesh_generate", {"element_size": "1 mm"})
        fit_cut = {"height": "1 mm", "kerf": "0.5 mm", "from_x": "6 mm", "provenance": "assumed"}
        cal = {"body": "bar", "strategy": "smoke", "layer_thickness_sim": "1 mm", "material": MATERIAL, "cut": fit_cut,
               "measured": {"tip_uz_after_cut_x": "0.02 mm", "tip_uz_after_cut_y": "0.05 mm",
                            "source": "invented for this test, not a measurement", "provenance": "assumed"},
               "fit": {"tolerance_pct": 1.0, "max_builds": 12}}
        err = call_err(c, "lpbf_calibrate", {k: v for k, v in cal.items() if k != "measured"},
                       "INVALID_PARAMS", "a fit without the measured deflections is refused by the schema")
        check("measured" in json.dumps(err).lower(), "the refusal says which measurement is missing")
        call_err(c, "lpbf_calibrate", dict(cal, measured=dict(cal["measured"], provenance="")), "PRECONDITION_FAILED",
                 "a measurement without a provenance is refused by the operation")
        call_err(c, "lpbf_calibrate", dict(cal, measured={k: v for k, v in cal["measured"].items() if k != "source"}),
                 "INVALID_PARAMS", "a measurement without a source is refused by the schema")
        call_err(c, "lpbf_calibrate", dict(cal, mode="whole_part"), "INVALID_PARAMS",
                 "fitting with the whole-part model is refused: it has no build history")
        call_err(c, "lpbf_calibrate", dict(cal, fit=dict(cal["fit"], max_builds=2)), "INVALID_PARAMS",
                 "a fit that is given too few builds is refused")
        v = call_ok(c, "lpbf_calibrate", cal, "lpbf_calibrate")
        st3 = wait_job(c, v.get("job_id", ""))
        check(st3.get("state") == "succeeded", f"the fit succeeded ({st3.get('state')})")
        s3 = st3.get("summary") or {}
        check(s3.get("converged") is True, "the fit converged")
        got, eps = s3.get("achieved") or {}, s3.get("inherent_strain") or {}
        check(abs(got.get("error_x_pct", 99)) < 1.0 and abs(got.get("error_y_pct", 99)) < 1.0,
              f"both deflections are within the tolerance ({got.get('error_x_pct'):+.2g} %, {got.get('error_y_pct'):+.2g} %)")
        check(eps.get("ezz") == -0.03, "ezz was held, not fitted")
        check("fitted by OpenPhysicsAI lpbf_calibrate" in eps.get("source", "") and len(eps.get("source", "")) <= 159
              and (eps.get("fitted") or {}).get("target_source") == cal["measured"]["source"]
              and (eps.get("fitted") or {}).get("strategy") == "smoke" and (eps.get("fitted") or {}).get("frame") == "machine",
              f"the fitted tensor's source names the fit, within 159 characters, and fitted the case it was fitted on (V22a (i)) ({eps})")
        check(len(s3.get("history") or []) >= 3, "the iteration history is in the summary")
        check((s3.get("fit") or {}).get("builds", 99) <= 12, "the fit stayed inside its build budget")
        print(f"   fitted exx {eps.get('exx'):+.6f}, eyy {eps.get('eyy'):+.6f} in {(s3.get('fit') or {}).get('builds')} builds")
        print("== the fitted strain reproduces the deflection it was fitted to")
        v = call_ok(c, "lpbf_build_run", dict(args, body="bar", cut=fit_cut, inherent_strain={
            "exx": eps["exx"], "eyy": eps["eyy"], "ezz": eps["ezz"], "provenance": "calibrated",
            "source": eps["source"]}, build_orientation="X", label="rebuild at the fitted strain"), "rebuild")
        st4 = wait_job(c, v.get("job_id", ""))
        r4 = (st4.get("summary") or {}).get("results") or {}
        check(abs(r4.get("tip_uz_after_cut_mm", 0) - 0.02) < 2e-4,
              f"the rebuild at the fitted strain gives the target deflection ({r4.get('tip_uz_after_cut_mm'):.5f} mm against 0.02)")
        # V22a (iii): the machine-frame fit's object given back verbatim builds what its typed tensor builds
        st5 = wait_job(c, call_ok(c, "lpbf_build_run", dict(args, body="bar", cut=fit_cut, inherent_strain=eps, build_orientation="X",
                                                            label="V22a (iii) the machine-frame fit verbatim"), "rebuild verbatim").get("job_id", ""))
        r5 = (st5.get("summary") or {}).get("results") or {}
        out5 = []
        _diff(r4, r5, "results", out5)
        print(f"   V22a (iii): the machine-frame fit given back verbatim: tip after the cut {r5.get('tip_uz_after_cut_mm')!r} against "
              f"{r4.get('tip_uz_after_cut_mm')!r} mm typed; {len(out5)} differences in results")
        check(st5.get("state") == "succeeded" and not out5 and (((st5.get("summary") or {}).get("model") or {}).get("inherent_strain") or {})
              .get("fitted") == eps.get("fitted"), f"V22a (iii): the machine-frame fit given back verbatim gives the typed tensor's results "
              f"({out5[:3]})")
        truth_section(c, tmp, run_dir, res)
        process_checks(c, tmp)
        compensation(c, tmp)
        service_checks(c, tmp)
        scan_checks(c, tmp)
        support_failure_checks(c, tmp)
        thermal_checks(c, tmp)
        completed = True
    except (_ProcessOnly, _ServiceOnly, _ScanOnly, _SupportsOnly, _ThermalOnly):
        completed = True
    finally:
        closed, stderr = False, ""
        try:
            code, stderr = c.close()
            closed = True
        finally:
            if completed and closed and not FAIL:
                shutil.rmtree(tmp, ignore_errors=True)
            else:
                (tmp / "mcp-stderr.log").write_text(stderr, encoding="utf-8")
                print(stderr[-3000:])
                print(f"LPBF workflow evidence preserved at {tmp}", flush=True)
    if FAIL:
        print(f"\nLPBF FLOW TESTS FAILED: {PASS} passed, {FAIL} failed")
        return 1
    print(f"\nALL LPBF FLOW TESTS PASSED: {PASS} passed, 0 failed")
    return 0


def main_compensate(keep=None):
    """only the distortion compensation: python3 tools/lpbfflow.py --compensate [DIR to keep the pictures and summaries]"""
    if not MCP.exists():
        print("openphysics-mcp not built (run: make)")
        return 2
    tmp = Path(tempfile.mkdtemp(prefix="nvlpbfcomp"))
    TMP_ROOTS.extend({str(tmp), str(tmp.resolve())})
    c = Client(["--embedded", "--workspace", str(tmp / "ws"), "--allow-read", str(tmp)])
    try:
        c.initialize()
        compensation(c, tmp, keep)
    finally:
        c.close()
        if not FAIL:
            shutil.rmtree(tmp, ignore_errors=True)
        else:
            print(f"evidence preserved at {tmp}")
    print(f"\n{'ALL LPBF COMPENSATION TESTS PASSED' if not FAIL else 'LPBF COMPENSATION TESTS FAILED'}: {PASS} passed, {FAIL} failed")
    return 1 if FAIL else 0


if __name__ == "__main__":
    if sys.argv[1:2] == ["--compare"] and len(sys.argv) >= 4:
        opts = {"--allow-new": [], "--allow-new-warning": [], "--allow-gone": [], "--allow-changed": CHANGED}
        rest = sys.argv[4:]
        while len(rest) >= 2 and rest[0] in opts:
            opts[rest[0]].append(rest[1])
            rest = rest[2:]
        if rest:
            print(f"--compare: unknown arguments {rest}")
            sys.exit(2)
        sys.exit(main_compare(sys.argv[2], sys.argv[3], opts["--allow-new"], opts["--allow-new-warning"], opts["--allow-gone"]))
    if sys.argv[1:2] == ["--compensate"]:
        sys.exit(main_compensate(sys.argv[2] if len(sys.argv) > 2 else None))
    sys.exit(main())
