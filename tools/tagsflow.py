#!/usr/bin/env python3
"""tagsflow.py - surface tags and values that vary along the part, over MCP (GOALS.md G22 item 3).

An independent client (the standard-library one of tools/mcptest.py) drives openphysics-mcp the way an agent would: it
writes a tagged binary STL and its sidecar itself (struct and hashlib, not the engine's writer), imports them, selects
by tag, applies a convection whose coefficient varies along a direction, and checks the engine's numbers against its
own. Contract: docs/contracts/stl-tags.md; syntax: docs/analysis.md.

Criteria, declared 2026-10-08 before the first run:
  T1 every tag's area in geometry_import's diagnostics equals this script's own sum within 1e-12 relative;
  T2 surfaces_list reports the same tag table; tag and tag_prefix selections (triangle mode) hold exactly the
     triangles this script tagged so;
  T3 a sidecar that does not name an id the STL carries is refused (INVALID_PARAMS, the id named);
  T4 a convection coefficient tabulated along the direction [1, 1, 0] through the origin, on 1 mm voxels of the box:
     setup_validate reports the integral of h dA the mesh faces apply and its closed form on the STL, both equal to
     this script's own value (h at the face centroid times its area: exact for a linear h on a flat face) within 1e-12
     relative;
  T5 a table that does not cover its selection is refused with OUT_OF_RANGE;
  T6 after project_save and project_open the tags and the tabulated condition are there with the same numbers.
Run from the repository root after `make am`:
    python3 tools/tagsflow.py
"""
import hashlib
import json
import math
import shutil
import struct
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mcptest import MCP, Client, structured  # noqa: E402

PASS = 0
FAIL = 0


def check(cond, what):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print(f"  FAIL: {what}")


def f32(x):
    return struct.unpack("<f", struct.pack("<f", x))[0]


def area(a, b, c):
    u = [b[k] - a[k] for k in range(3)]
    v = [c[k] - a[k] for k in range(3)]
    n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    return 0.5 * math.sqrt(n[0] ** 2 + n[1] ** 2 + n[2] ** 2)


def tagged_box(path, sx, sy, sz):
    """A box with its six faces tagged: +z top:lid, -z bottom (untagged), +x/-x wall:end, +y/-y wall:long.
    Returns the triangles, their tags and the areas per tag, from the float values as stored."""
    p = [(f32(x), f32(y), f32(z)) for z in (0, sz) for y in (0, sy) for x in (0, sx)]
    quads = [((0, 2, 3, 1), 0), ((4, 5, 7, 6), 1), ((0, 1, 5, 4), 3), ((2, 6, 7, 3), 3), ((0, 4, 6, 2), 2), ((1, 3, 7, 5), 2)]
    tris, tags = [], []
    for (a, b, c, d), t in quads:
        tris += [(p[a], p[b], p[c]), (p[a], p[c], p[d])]
        tags += [t, t]
    with open(path, "wb") as f:
        f.write(b"tagsflow box".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for tri, t in zip(tris, tags):
            f.write(struct.pack("<3f", 0, 0, 0))
            for v in tri:
                f.write(struct.pack("<3f", *v))
            f.write(struct.pack("<H", t))
    sums = {}
    for tri, t in zip(tris, tags):
        sums[t] = sums.get(t, 0.0) + area(*tri)
    return tris, tags, sums


def sidecar(stl, names, path=None):
    text = {"format": "openphysicsai-stl-tags/1", "generator": "tagsflow.py", "triangles": 12,
            "stl_sha256": hashlib.sha256(Path(stl).read_bytes()).hexdigest(), "tags": {str(k): v for k, v in names.items()}}
    Path(path or (str(stl) + ".tags.json")).write_text(json.dumps(text, indent=1))


def value(r):
    sc = structured(r)
    return sc.get("value") if sc else None


def main():
    if not MCP.exists():
        print("openphysics-mcp not built (run: make am)")
        return 2
    tmp = Path(tempfile.mkdtemp(prefix="openphysics-tags-flow"))
    stl = tmp / "box.stl"
    names = {1: "top:lid", 2: "wall:end", 3: "wall:long"}
    sx, sy, sz = 30.0, 20.0, 10.0
    tris, tags, sums = tagged_box(stl, sx, sy, sz)
    sidecar(stl, names)
    c = Client(["--embedded", "--workspace", str(tmp / "ws"), "--allow-read", str(tmp)])
    c.initialize()
    r = c.call("project_create", {"name": "tagsflow"})
    check(r["result"]["isError"] is False, "project_create")

    print("== T1 import with the sidecar, areas per tag")
    r = c.call("geometry_import", {"path": str(stl), "units": "mm", "name": "box"})
    v = value(r)
    check(r["result"]["isError"] is False, f"geometry_import: {r['result']['content'][0]['text'][:300]}")
    st = v["diagnostics"]["surface_tags"] if v else {}
    for tid, name in names.items():
        got = next((t["area_mm2"] for t in st.get("tags", []) if t["name"] == name), float("nan"))
        rel = abs(got - sums[tid]) / sums[tid]
        check(rel <= 1e-12, f"T1 {name}: {got!r} mm2 against the writer's {sums[tid]!r} ({rel:.2e})")
    check(abs(st.get("untagged", {}).get("area_mm2", -1) - sums[0]) <= 1e-12 * sums[0], "T1 the untagged area")

    print("== T2 surfaces_list and selections by tag")
    r = c.call("surfaces_list", {"body": "box"})
    v = value(r)
    check(v and len(v.get("surface_tags", {}).get("tags", [])) == 3, "T2 surfaces_list gives the tag table")
    for query, expect in (({"tag": "wall:end"}, tags.count(2)), ({"tag_prefix": "wall:"}, tags.count(2) + tags.count(3)),
                          ({"all": [{"tag_prefix": "wall:"}, {"facing": {"direction": "+y"}}]}, 2)):
        r = c.call("selection_create", {"name": "q", "query": query, "mode": "triangle", "replace": True})
        v = value(r)
        got = v["selection"]["triangles"] if v else -1
        check(got == expect, f"T2 {json.dumps(query)} holds {got} triangles, the writer tagged {expect}")

    print("== T3 a sidecar that does not name an id")
    stl2 = tmp / "box2.stl"
    shutil.copy(stl, stl2)
    sidecar(stl2, {1: "top:lid", 2: "wall:end"})
    r = c.call("geometry_import", {"path": str(stl2), "units": "mm", "name": "box2"})
    sc = structured(r) or {}
    msg = sc.get("error", {}).get("message", "")
    check(r["result"]["isError"] is True and sc.get("error", {}).get("code") == "INVALID_PARAMS" and "does not name: 3" in msg,
          f"T3 refused, naming id 3: {msg[:200]}")

    print("== T4 a convection coefficient tabulated along a direction")
    r = c.call("selection_create", {"name": "walls", "query": {"tag_prefix": "wall:"}, "mode": "triangle"})
    check(r["result"]["isError"] is False, "the walls by their tag prefix")
    r = c.call("material_define", {"material": {
        "id": "flow_al", "name": "tagsflow material", "family": "metal", "status": "user_supplied", "provenance": "tagsflow.py test values",
        "density_kg_m3": {"value": 2700}, "conductivity_w_per_mk": {"value": 200}, "specific_heat_j_per_kgk": {"value": 900}}})
    r = c.call("material_assign", {"body": "box", "material": "flow_al", "source": "user"})
    r = c.call("mesh_generate", {"element_size": 1})
    check(r["result"]["isError"] is False, "1 mm voxels")
    d = [1 / math.sqrt(2), 1 / math.sqrt(2), 0]
    # the build frame: the box is centred on the plate, x in [-15, 15], y in [-10, 10], z in [0, 10]
    smin, smax = -25 / math.sqrt(2) - 1, 25 / math.sqrt(2) + 1
    table = {"table": {"along": {"direction": [1, 1, 0], "origin_mm": [0, 0, 0]}, "at_mm": [smin, smax], "values": [50, 450]},
             "unit": "W/(m^2*K)"}
    r = c.call("boundary_apply", {"name": "film", "kind": "convection", "selection": "walls", "source": "user",
                                  "convection": {"coefficient": table, "ambient": "25 degC"}})
    check(r["result"]["isError"] is False, f"boundary_apply with a table: {r['result']['content'][0]['text'][:300]}")

    def h_at(x, y):  # W/(m^2 K) at a build-frame point in mm
        s = x * d[0] + y * d[1]
        return 50 + 400 * (s - smin) / (smax - smin)

    # this script's closed form: each wall is flat and h linear, so the integral is h at its centroid times its area
    walls = [((15, 0), sy * sz), ((-15, 0), sy * sz), ((0, 10), sx * sz), ((0, -10), sx * sz)]
    mine = sum(h_at(x, y) * a * 1e-6 for (x, y), a in walls)
    r = c.call("setup_validate", {"analysis": "transient_thermal", "end_time": 1, "time_step": 1})
    v = value(r)
    cond = next((b for b in v["model"]["thermal_conditions"] if b["name"] == "film"), {}) if v else {}
    tb = cond.get("tabulated", {}).get("integral_h_dA_w_per_k", {})
    ap, cf = tb.get("applied", float("nan")), tb.get("stl_closed_form", float("nan"))
    check(abs(ap - mine) <= 1e-12 * mine and abs(cf - mine) <= 1e-12 * mine,
          f"T4 integral of h dA: applied {ap!r}, closed form {cf!r}, this script {mine!r} W/K")
    print(f"  T4 integral of h dA: applied {ap!r}, STL closed form {cf!r}, this script {mine!r} W/K")

    print("== T5 a table that does not cover its selection")
    short = json.loads(json.dumps(table))
    short["table"]["at_mm"] = [0, smax]
    r = c.call("boundary_apply", {"name": "short", "kind": "convection", "selection": "walls", "source": "user",
                                  "convection": {"coefficient": short, "ambient": 25}})
    sc = structured(r) or {}
    check(r["result"]["isError"] is True and sc.get("error", {}).get("code") == "OUT_OF_RANGE", f"T5 refused: {sc.get('error', {}).get('message', '')[:200]}")

    print("== T6 save and open")
    r = c.call("project_save", {})
    check(r["result"]["isError"] is False, "project_save")
    r = c.call("project_open", {"path": str(tmp / "ws" / "tagsflow")})
    check(r["result"]["isError"] is False, f"project_open: {r['result']['content'][0]['text'][:200]}")
    r = c.call("geometry_diagnostics", {"body": "box", "self_intersections": "skip", "thickness": "skip"})
    v = value(r)
    got = next((t["area_mm2"] for t in v["diagnostics"]["surface_tags"]["tags"] if t["name"] == "top:lid"), float("nan")) if v else float("nan")
    check(abs(got - sums[1]) <= 1e-12 * sums[1], "T6 the tags are there after project_open")
    r = c.call("boundary_list", {})
    v = value(r)
    film = next((b for b in v["boundary_conditions"] if b["name"] == "film"), {}) if v else {}
    again = film.get("tabulated", {}).get("stl_closed_form", {}).get("integral_h_dA_w_per_k", float("nan"))
    check(again == cf, f"T6 the tabulated condition reopens with the same closed form ({again!r}, {cf!r})")
    code, err = c.close()
    check(code == 0, f"openphysics-mcp exits cleanly (code {code})")
    shutil.rmtree(tmp, ignore_errors=True)
    print(f"\n{'TAGS FLOW FAILED' if FAIL else 'ALL TAGS FLOW CHECKS PASSED'}: {PASS} passed, {FAIL} failed")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
