#!/usr/bin/env python3
"""ccx_crosscheck.py - check one OpenPhysicsAI static run against CalculiX (ccx) on the same assembled problem

    python3 tools/ccx_crosscheck.py export RUN_DIR OUT_DIR [--elements C3D8I|C3D8|C3D4|C3D10] [--probe X,Y,Z] [--all-nodes]
                                                             [--no-all-points] [--modulus-scale F]
    (cd OUT_DIR && ccx -i model)
    python3 tools/ccx_crosscheck.py compare RUN_DIR OUT_DIR [--tol 1e-6] [--stress-tol 1e-5]

export  reads RUN_DIR/results.nvr: the model OpenPhysicsAI solved (nodes, connectivity, element type, prescribed
        displacement components, consistent nodal loads, gravity, materials, the node sets of its selections). It
        writes OUT_DIR/model.inp with:
          - the same mesh: hex8 as C3D8I (incompatible modes, the default) or C3D8 (standard trilinear, 2x2x2 Gauss
            integration); TET4 as C3D4 (one point) and TET10 as C3D10 (four points), in the engine's own node order,
            which is CalculiX's (corners, then the mid-edge nodes of edges 1-2, 2-3, 3-1, 1-4, 2-4, 3-4);
          - the same supports (*BOUNDARY) and the same nodal forces (*CLOAD), which carry forces, tractions and
            pressures (tabulated ones too) as the engine integrated them;
          - gravity as *DLOAD GRAV on every element with each material's *DENSITY (kg/m^3 becomes t/mm^3, x 1e-12; the
            acceleration in m/s^2 becomes mm/s^2, x 1e3), since the engine applies it apart from the nodal forces;
          - linear isotropic *ELASTIC per material (--modulus-scale multiplies E: a deliberately wrong deck, to show
            that the comparison can fail), and one node set per OpenPhysicsAI selection;
          - an element set PROBE holding the element whose centroid is nearest to --probe (mm; default the model centre).
        Refused by name (exit status 3), never exported wrongly: an element type other than hex8, tet4 and tet10; a run
        of the printed orthotropic material model (the results file holds only isotropic E, nu and density); a
        cyclic_symmetry or coupled_displacement condition, or a frictionless_support held in rotated frames (a
        constraint map, which the deck does not carry); a results file of another kind than static_structural.
        Requested output: displacements of the load set, reaction forces with totals of every support set, total
        strain energy, the integration-point stresses of PROBE, the stresses and coordinates of every integration point
        (unless --no-all-points), and with --all-nodes the displacements of every node.
        openphysics_reference.json receives the same quantities from OpenPhysicsAI's stored result.
compare parses OUT_DIR/model.dat and writes OUT_DIR/comparison.json. Every quantity uses the same definition on both
        sides:
          - load-region displacement: unweighted mean over the load set's nodes of u . d, d the unit load direction;
          - reaction force and moment of each support set: the sum over its nodes of the reaction at the held components,
            moment about the set's nodal centroid. OpenPhysicsAI's reaction is the internal force minus the applied
            load at a held component; CalculiX prints the internal force at every component of the set's nodes. The
            CalculiX side is therefore taken at the held components only, less the load applied there (nodal forces and
            the consistent gravity load of OpenPhysicsAI's quadrature), so that both sides mean the same force;
          - strain energy: the total internal energy;
          - stress: the mean over the integration points of the probe element (the earlier hex8 measure), and every
            integration point of every element, matched by its coordinates within the element (CalculiX's COORD
            output against the engine's points: 2x2x2 Gauss for hex8, the centroid for TET4, volume coordinates
            (0.5854, 0.1382, 0.1382, 0.1382) and their permutations for TET10); the largest difference of any component
            divided by the largest von Mises stress of OpenPhysicsAI's points.
        A verdict holds every quantity against --tol (relative; default 1e-6) and the stress against --stress-tol
        (default 1e-5): the agreement of one formulation solved by two codes. C3D8I against incompatible_modes is not one
        formulation (X1c of release/evaluation/CRITERIA-independent.md: 2 % and 5 %), so its verdict at these defaults
        says nothing.

Units in the deck: mm, N, MPa, t/mm^3 (energies in N mm). Numbers carry the most digits that fit CalculiX's 20 characters
a field (15 significant digits, 14 for a small negative value with an exponent). What agrees by construction: geometry, mesh, supports, nodal
loads, material. What is tested: element formulation and implementation, assembly, solution, reaction and energy
recovery, stress recovery. Setup errors made before the export (wrong region, wrong load) are carried over and not
detected here: that needs an independently built model. CalculiX prints 7 significant digits, so agreement better than
about 1e-7 cannot be read. Requires NumPy. The cases this was verified on: tools/ccxtettest.py (make test-crosscheck),
criteria in docs/release/REFERENCE_CASES.md.
"""
import json
import re
import struct
import sys
from pathlib import Path

import numpy as np

TYPES = {"d": (np.float64, 8), "i": (np.int32, 4), "b": (np.uint8, 1), "c": (np.int8, 1)}
# element type of the results file: nodes per element, integration points, the CalculiX elements of that formulation
ELEMENTS = {"hex8": (8, 8, ("C3D8I", "C3D8")), "tet4": (4, 1, ("C3D4",)), "tet10": (10, 4, ("C3D10",))}
SUPPORT_KINDS = ("fixed", "displacement", "frictionless_support")
LOAD_KINDS = ("force", "traction", "pressure")
CMAP_KINDS = {"cyclic_symmetry": "ties one cut of a periodic sector to the other", "coupled_displacement": "gives its nodes one shared displacement"}
HEX_XI = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], dtype=float)
TET_EDGE = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
TET10_A, TET10_B = 0.5854101966249685, 0.1381966011250105


def num(v):
    """a number for the deck: CalculiX reads at most 20 characters a field, so the most digits that fit (15 or fewer)"""
    for d in range(15, 6, -1):
        t = f"{v:.{d}g}"
        if len(t) <= 20:
            return t
    return f"{v:.6g}"


class Refused(SystemExit):
    """a run the deck cannot reproduce: the message names the reason"""


def load_nvr(path):
    with open(path, "rb") as f:
        if f.read(8) != b"NVRES001":
            raise SystemExit(f"{path}: not an OpenPhysicsAI results file")
        (hlen,) = struct.unpack("<Q", f.read(8))
        header = json.loads(f.read(hlen))
        arrays = {}
        for a in header["arrays"]:
            dt, size = TYPES[a["type"]]
            n = int(a["count"])
            arrays[a["name"]] = np.frombuffer(f.read(n * size), dtype=dt, count=n) if n else np.zeros(0, dtype=dt)
    return header, arrays


# ---- shape functions and quadrature of the engine's elements (src/fem/hex8.h, src/fem/tet.h) --------------------------

def shape(etype, pts):
    """shape functions N (npts x npe) and their derivatives dN (npts x npe x 3) at natural points (npts x 3; for the
    tetrahedra xi, eta, zeta with L0 = 1 - xi - eta - zeta)"""
    pts = np.atleast_2d(np.asarray(pts, dtype=float))
    if etype == "hex8":
        g = 1 + pts[:, None, :] * HEX_XI[None, :, :]
        N = g.prod(axis=2) / 8
        dN = np.empty(pts.shape[:1] + (8, 3))
        for k in range(3):
            o = [j for j in range(3) if j != k]
            dN[:, :, k] = HEX_XI[None, :, k] * g[:, :, o[0]] * g[:, :, o[1]] / 8
        return N, dN
    L = np.column_stack([1 - pts.sum(axis=1), pts[:, 0], pts[:, 1], pts[:, 2]])
    DL = np.array([[-1, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
    if etype == "tet4":
        return L, np.broadcast_to(DL, (len(pts), 4, 3)).copy()
    N = np.empty((len(pts), 10))
    dN = np.empty((len(pts), 10, 3))
    for i in range(4):
        N[:, i] = L[:, i] * (2 * L[:, i] - 1)
        dN[:, i, :] = (4 * L[:, i] - 1)[:, None] * DL[i]
    for e, (a, b) in enumerate(TET_EDGE):
        N[:, 4 + e] = 4 * L[:, a] * L[:, b]
        dN[:, 4 + e, :] = 4 * (L[:, a][:, None] * DL[b] + L[:, b][:, None] * DL[a])
    return N, dN


def own_rule(etype):
    """the engine's quadrature: natural points (in the engine's point order) and weights"""
    if etype == "hex8":
        return HEX_XI / np.sqrt(3.0), np.ones(8)
    if etype == "tet4":
        return np.array([[0.25, 0.25, 0.25]]), np.array([1.0 / 6.0])
    pts = []
    for g in range(4):
        L = [TET10_A if k == g else TET10_B for k in range(4)]
        pts.append(L[1:])
    return np.array(pts), np.full(4, 1.0 / 24.0)


def gauss_points(m):
    """physical coordinates (ne x ngp x 3, mm) of the engine's integration points, in its point order"""
    pts, _ = own_rule(m["etype"])
    N, _ = shape(m["etype"], pts)
    return np.einsum("ga,eak->egk", N, m["xyz"][m["conn"]])


def gravity_load(m):
    """the consistent nodal load of gravity (N, nn x 3) as the engine integrates it: its own quadrature on each element
    (tet_body_load, hex8_body_load) with the element's material density"""
    g = np.array(m["header"].get("gravity", [0, 0, 0]), dtype=float)
    f = np.zeros((m["nn"], 3))
    if not np.any(g):
        return f
    pts, w = own_rule(m["etype"])
    N, dN = shape(m["etype"], pts)
    X = m["xyz"][m["conn"]] * 1e-3  # m
    J = np.einsum("gaj,eak->egkj", dN, X)  # J[k][j] = d x_k / d xi_j
    det = np.linalg.det(J)  # ne x ngp
    rho = np.array([mat["density"] for mat in m["header"]["materials"]])[m["emat"]]
    nodal = np.einsum("ga,eg,g->ea", N, det, w) * rho[:, None]  # ne x npe: the integral of N rho dV (kg)
    for k in range(3):
        np.add.at(f[:, k], m["conn"].ravel(), (nodal * g[k]).ravel())
    return f


# ---- the run ----------------------------------------------------------------------------------------------------------

def model(run_dir):
    header, A = load_nvr(Path(run_dir) / "results.nvr")
    kind = header.get("kind", "static_structural")
    if kind != "static_structural":
        raise Refused(f"refused: the results file is a {kind!r} run; only static_structural runs are exported")
    etype = header.get("element_type", "hex8")  # files written before element_type existed hold hexahedra
    npe = int(header.get("nodes_per_element", 8))
    if etype not in ELEMENTS or ELEMENTS[etype][0] != npe:
        raise Refused(f"refused: element type {etype!r} with {npe} nodes per element is not supported (hex8, tet4 and tet10 are)")
    if "strength" in header or "gp_index" in A:
        raise Refused("refused: the run used the printed-material model (analysis_run material_model orthotropic); the results file "
                      "holds only isotropic E, nu and density, so the deck cannot reproduce its stiffness")
    nn, ne = header["nnodes"], header["nelems"]
    ngp = ELEMENTS[etype][1]
    if A["gp_stress"].size != 6 * ngp * ne:
        raise Refused(f"refused: {A['gp_stress'].size} integration-point stress values do not match {ne} {etype} elements of {ngp} points")
    m = {"header": header, "nn": nn, "ne": ne, "etype": etype, "npe": npe, "ngp": ngp,
         "xyz": A["xyz"].reshape(nn, 3) * 1e3,
         "conn": A["conn"].reshape(ne, npe).astype(np.int64),
         "emat": A["elem_mat"].astype(np.int64),
         "fixed": A["fixed"].reshape(nn, 3).astype(bool),
         "fval": A["fixed_value"].reshape(nn, 3) * 1e3,
         "force": A["nodal_force"].reshape(nn, 3),
         "u": A["u"].reshape(nn, 3) * 1e3,
         "reaction": A["reaction"].reshape(nn, 3),
         "gp_stress": A["gp_stress"].reshape(ne, ngp, 6) * 1e-6,
         "sets": {}}
    for s, st in enumerate(header.get("sets", [])):
        nodes = A.get(f"set{s}_nodes")
        if nodes is not None and len(nodes):
            m["sets"][st["name"]] = np.array(nodes, dtype=np.int64)
    bcs = header.get("bcs", [])
    for b in bcs:
        if b["kind"] in CMAP_KINDS:
            raise Refused(f"refused: condition {b['name']!r} ({b['kind']}) {CMAP_KINDS[b['kind']]} through a constraint map, which the deck does not carry")
        if b["kind"] == "frictionless_support":
            nodes = m["sets"].get(b["selection"])
            free = int((~m["fixed"][nodes].any(axis=1)).sum()) if nodes is not None else -1
            if free != 0:
                raise Refused(f"refused: condition {b['name']!r} (frictionless_support) holds {free if free > 0 else 'its'} nodes in rotated frames (a "
                              "sliding support at an angle or on a curved face: a constraint map), which the deck does not carry")
    loads = [b for b in bcs if b["kind"] in LOAD_KINDS]
    supports = [b for b in bcs if b["kind"] in SUPPORT_KINDS and b.get("selection") in m["sets"]]
    if not supports:
        raise Refused("refused: the run needs a support on a selection (fixed, displacement or frictionless_support)")
    m["support_sets"] = list(dict.fromkeys(b["selection"] for b in supports))
    m["support_set"] = m["support_sets"][0]
    m["load_set"], m["direction"] = None, None
    for b in loads:
        F = np.array(b["applied"], dtype=float)
        if b.get("selection") in m["sets"] and np.linalg.norm(F) > 0:
            m["load_set"], m["direction"] = b["selection"], F / np.linalg.norm(F)
            break
    m["gravity_force"] = gravity_load(m)
    m["load_total_n"] = m["force"].sum(axis=0) + m["gravity_force"].sum(axis=0)
    return m


def probe_element(m, probe_mm):
    cent = m["xyz"][m["conn"]].mean(axis=1)
    p = np.array(probe_mm, dtype=float) if probe_mm is not None else 0.5 * (m["xyz"].min(axis=0) + m["xyz"].max(axis=0))
    e = int(np.argmin(np.linalg.norm(cent - p, axis=1)))
    return e, cent[e]


def von_mises(s):
    """s (..., 6) in Voigt order xx yy zz xy yz zx"""
    return np.sqrt(0.5 * ((s[..., 0] - s[..., 1]) ** 2 + (s[..., 1] - s[..., 2]) ** 2 + (s[..., 2] - s[..., 0]) ** 2)
                   + 3 * (s[..., 3] ** 2 + s[..., 4] ** 2 + s[..., 5] ** 2))


def support_totals(m, rf_nodes, name):
    """force and moment (about the set's nodal centroid) of nodal reactions rf_nodes (nn x 3) over the support set"""
    sup = m["sets"][name]
    c = m["xyz"][sup].mean(axis=0)
    rf = rf_nodes[sup]
    return rf.sum(axis=0), np.cross(m["xyz"][sup] - c, rf).sum(axis=0), c


def openphysics_quantities(m, probe):
    q = {"strain_energy_nmm": 1e3 * float(m["header"]["solution"]["strain_energy"]), "probe_element": probe + 1, "supports": {}}
    if m["load_set"]:
        q["load_region_nodal_mean_mm"] = float(np.mean(m["u"][m["sets"][m["load_set"]]] @ m["direction"]))
    for name in m["support_sets"]:
        f, mo, c = support_totals(m, m["reaction"], name)
        q["supports"][name] = {"reaction_force_n": f.tolist(), "reaction_moment_nmm": mo.tolist(), "moment_point_mm": c.tolist()}
    # the first support set under the earlier keys, as before
    for k in ("reaction_force_n", "reaction_moment_nmm", "moment_point_mm"):
        q[k] = q["supports"][m["support_set"]][k]
    s = m["gp_stress"][probe].mean(axis=0)  # Voigt xx yy zz xy yz zx
    q["probe_stress_mean_mpa"] = {"xx": float(s[0]), "yy": float(s[1]), "zz": float(s[2]), "xy": float(s[3]), "yz": float(s[4]), "zx": float(s[5])}
    q["largest_gauss_von_mises_mpa"] = float(von_mises(m["gp_stress"]).max())
    return q


def export(run_dir, out_dir, element=None, probe_mm=None, all_nodes=False, all_points=True, modulus_scale=1.0):
    m = model(run_dir)
    allowed = ELEMENTS[m["etype"]][2]
    element = element or allowed[0]
    if element not in allowed:
        raise Refused(f"refused: a {m['etype']} run is exported as {' or '.join(allowed)}, not {element}")
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    h = m["header"]
    e_probe, c_probe = probe_element(m, probe_mm)
    L = ["** OpenPhysicsAI run exported for an independent CalculiX check (units: mm, N, MPa, t/mm^3)", "*HEADING",
         f"OpenPhysicsAI job {h.get('job_id', '')} ({m['etype']}) as {element}", "*NODE, NSET=NALL"]
    L += [f"{i + 1}, {num(x[0])}, {num(x[1])}, {num(x[2])}" for i, x in enumerate(m["xyz"])]
    used = [k for k in range(len(h["materials"])) if np.any(m["emat"] == k)]
    for k in used:
        ids = np.nonzero(m["emat"] == k)[0]
        L.append(f"*ELEMENT, TYPE={element}, ELSET=MAT{k}")
        # the engine's node order is CalculiX's for all three types (hex8.h, tet.h): identity
        L += [f"{e + 1}, " + ", ".join(str(int(v) + 1) for v in m["conn"][e]) for e in ids]
    L.append("*ELSET, ELSET=EALL")
    L += [f"MAT{k}" for k in used]
    L += ["*ELSET, ELSET=PROBE", str(e_probe + 1)]
    for name, nodes in m["sets"].items():
        L.append(f"*NSET, NSET={name.upper()}")
        ids = [str(int(v) + 1) for v in nodes]
        L += [", ".join(ids[k:k + 16]) for k in range(0, len(ids), 16)]
    g = np.array(h.get("gravity", [0, 0, 0]), dtype=float)
    for k in used:
        mat = h["materials"][k]
        L += [f"*MATERIAL, NAME=M{k}", "*ELASTIC", f"{num(mat['E'] * 1e-6 * modulus_scale)}, {num(mat['nu'])}"]
        if np.any(g):
            L += ["*DENSITY", num(mat["density"] * 1e-12)]
        L.append(f"*SOLID SECTION, ELSET=MAT{k}, MATERIAL=M{k}")
    L += ["*STEP", "*STATIC", "*BOUNDARY"]
    for i in range(m["nn"]):
        for k in range(3):
            if m["fixed"][i, k]:
                L.append(f"{i + 1}, {k + 1}, {k + 1}, {num(m['fval'][i, k])}")
    if np.any(g):
        gn = float(np.linalg.norm(g))
        L += ["*DLOAD", f"EALL, GRAV, {num(gn * 1e3)}, {num(g[0] / gn)}, {num(g[1] / gn)}, {num(g[2] / gn)}"]
    if np.any(m["force"] != 0):
        L.append("*CLOAD")
        for i in range(m["nn"]):
            for k in range(3):
                if m["force"][i, k] != 0:
                    L.append(f"{i + 1}, {k + 1}, {num(m['force'][i, k])}")
    if m["load_set"]:
        L += [f"*NODE PRINT, NSET={m['load_set'].upper()}", "U"]
    for name in m["support_sets"]:
        L += [f"*NODE PRINT, NSET={name.upper()}, TOTALS=YES", "RF"]
    L += ["*EL PRINT, ELSET=EALL, TOTALS=ONLY", "ELSE", "*EL PRINT, ELSET=PROBE", "S"]
    if all_points:
        L += ["*EL PRINT, ELSET=EALL", "S, COORD"]
    if all_nodes:
        L += ["*NODE PRINT, NSET=NALL", "U"]
    L += ["*END STEP", ""]
    (out / "model.inp").write_text("\n".join(L))
    ref = {"run_directory": str(Path(run_dir).resolve()), "job_id": h.get("job_id"), "element_type": m["etype"],
           "openphysics_formulation": h["settings"]["formulation"] if m["etype"] == "hex8" else m["etype"],
           "openphysics_solver": h.get("solution", {}).get("method"), "ccx_element": element, "nodes": m["nn"], "elements": m["ne"],
           "element_size_mm": [1e3 * v for v in h["h_m"]], "direction": m["direction"].tolist() if m["direction"] is not None else None,
           "load_set": m["load_set"], "support_set": m["support_set"], "support_sets": m["support_sets"], "load_total_n": m["load_total_n"].tolist(),
           "gravity_m_s2": g.tolist(), "modulus_scale": modulus_scale, "probe_request_mm": probe_mm, "probe_centroid_mm": c_probe.tolist(),
           "all_nodes": all_nodes, "all_points": all_points, "openphysics": openphysics_quantities(m, e_probe)}
    (out / "openphysics_reference.json").write_text(json.dumps(ref, indent=1))
    print(f"wrote {out / 'model.inp'}: {m['nn']} nodes, {m['ne']} {element} elements, probe element {e_probe + 1} at {np.round(c_probe, 3).tolist()} mm")
    return ref


NUM = r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?"


def parse_dat(path):
    """sections of a ccx .dat file: title line -> list of numeric rows"""
    sections, current = {}, None
    for line in Path(path).read_text(errors="replace").splitlines():
        s = line.strip()
        if not s:
            continue
        if re.match(r"^[a-z]", s) and "for set" in s:
            current = s
            sections[current] = []
            continue
        if current is None:
            continue
        nums = re.findall(NUM, s)
        if nums and len(nums) == len(s.split()):
            sections[current].append([float(v) for v in nums])
    return sections


def find(sections, *words):
    """the first section whose title contains every word (case-insensitive: ccx prints set names in upper case)"""
    for title, rows in sections.items():
        if all(w.lower() in title.lower() for w in words):
            return title, rows
    return None, []


def rel(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    scale = max(np.linalg.norm(a), np.linalg.norm(b), 1e-300)
    return float(np.linalg.norm(a - b) / scale)


def match_points(m, gp_xyz, ccx_rows_s, ccx_rows_x):
    """CalculiX's integration-point stresses in the engine's point order, matched by coordinates within each element.
    Returns the stresses (ne x ngp x 6, the engine's Voigt order), the largest matching distance (mm) and the number of
    elements whose points do not match one to one"""
    ne, ngp = m["ne"], m["ngp"]
    S = np.full((ne, ngp, 6), np.nan)
    Xc = np.full((ne, ngp, 3), np.nan)
    for r in ccx_rows_s:
        if len(r) == 8 and 1 <= int(r[0]) <= ne and 1 <= int(r[1]) <= ngp:
            S[int(r[0]) - 1, int(r[1]) - 1] = [r[2], r[3], r[4], r[5], r[7], r[6]]  # ccx: sxx syy szz sxy sxz syz
    for r in ccx_rows_x:
        if len(r) == 5 and 1 <= int(r[0]) <= ne and 1 <= int(r[1]) <= ngp:
            Xc[int(r[0]) - 1, int(r[1]) - 1] = r[2:5]
    d = np.linalg.norm(gp_xyz[:, :, None, :] - Xc[:, None, :, :], axis=3)  # ne x engine point x ccx point
    d = np.where(np.isnan(d), np.inf, d)
    pick = np.argmin(d, axis=2)
    dist = np.take_along_axis(d, pick[:, :, None], axis=2)[:, :, 0]
    not_one_to_one = int(sum(len(set(row.tolist())) != ngp for row in pick))
    out = np.take_along_axis(S, np.repeat(pick[:, :, None], 6, axis=2), axis=1)
    return out, float(np.max(dist)) if dist.size else float("nan"), not_one_to_one


def compare(run_dir, out_dir, tol=1e-6, stress_tol=1e-5):
    out = Path(out_dir)
    ref = json.loads((out / "openphysics_reference.json").read_text())
    m = model(run_dir)
    dat = out / "model.dat"
    if not dat.exists():
        raise SystemExit(f"{dat} not found: run CalculiX first (ccx -i model)")
    sec = parse_dat(dat)
    nav = ref["openphysics"]
    res = {"case": ref, "ccx_sections": [], "criteria": {"relative": tol, "stress_of_largest_von_mises": stress_tol,
                                                         "note": "the agreement of one formulation solved by two codes"}}
    failed = []
    t_e, rows_e = find(sec, "energy")
    res["ccx_sections"].append(t_e)
    ccx_energy = float(rows_e[-1][-1]) if rows_e else float("nan")
    de = (ccx_energy - nav["strain_energy_nmm"]) / nav["strain_energy_nmm"]
    res["strain_energy_nmm"] = {"openphysics": nav["strain_energy_nmm"], "ccx": ccx_energy, "relative_difference": de}
    if not abs(de) <= tol:
        failed.append(f"strain energy {de:+.3e}")
    if m["load_set"]:
        t_u, rows_u = find(sec, "displacements", f"set {m['load_set']} ")
        res["ccx_sections"].append(t_u)
        u = {int(r[0]) - 1: r[1:4] for r in rows_u if len(r) == 4}
        uc = np.array([u.get(i, [np.nan] * 3) for i in m["sets"][m["load_set"]]])
        ccx_disp = float(np.mean(uc @ m["direction"]))
        dd = (ccx_disp - nav["load_region_nodal_mean_mm"]) / nav["load_region_nodal_mean_mm"]
        res["load_region_nodal_mean_mm"] = {"openphysics": nav["load_region_nodal_mean_mm"], "ccx": ccx_disp, "relative_difference": dd}
        if not np.any(m["gravity_force"]) and ccx_disp:
            res["strain_energy_nmm"]["work_check_ccx"] = ccx_energy / (0.5 * float(np.linalg.norm(m["force"].sum(axis=0))) * ccx_disp)
        if not abs(dd) <= tol:
            failed.append(f"load-region displacement {dd:+.3e}")
    # reactions: CalculiX's internal force at the held components, less the load applied there (see the docstring)
    fext = m["force"] + m["gravity_force"]
    rf_ccx = np.zeros((m["nn"], 3))
    seen = np.zeros(m["nn"], dtype=bool)
    for name in m["support_sets"]:
        t_f, rows_f = find(sec, "forces (fx", f"set {name} ")
        res["ccx_sections"].append(t_f)
        for r in rows_f:
            if len(r) == 4:
                rf_ccx[int(r[0]) - 1] = r[1:4]
                seen[int(r[0]) - 1] = True
    rf_ccx = np.where(m["fixed"], rf_ccx - fext, 0.0)
    load = np.asarray(m["load_total_n"])
    res["supports"] = {}
    for name in m["support_sets"]:
        f, mo, c = support_totals(m, rf_ccx, name)
        nv = nav["supports"][name]
        sup = m["sets"][name]
        # the lever of the scale, as before 2026-11-04: the largest distance from the moment point to a node of the load
        # set; a run with gravity and no load set takes the largest distance to any node of the model
        lever_nodes = m["sets"][m["load_set"]] if m["load_set"] else slice(None)
        lever = float(np.max(np.linalg.norm(m["xyz"][lever_nodes] - c, axis=1)))
        dm = float(np.linalg.norm(np.array(nv["reaction_moment_nmm"]) - mo) / (np.linalg.norm(load) * lever)) if np.linalg.norm(load) > 0 else None
        res["supports"][name] = {"reaction_force_n": {"openphysics": nv["reaction_force_n"], "ccx": f.tolist(), "relative_difference": rel(nv["reaction_force_n"], f),
                                                      "difference_over_applied_load": float(np.linalg.norm(np.array(nv["reaction_force_n"]) - f) / np.linalg.norm(load))
                                                      if np.linalg.norm(load) > 0 else None},
                                 "reaction_moment_nmm": {"openphysics": nv["reaction_moment_nmm"], "ccx": mo.tolist(), "relative_difference": dm,
                                                         "scale_note": "difference divided by |applied load| x the largest distance from the moment point to a load node" if m["load_set"] else "difference divided by |applied load| x the largest distance from the moment point to a node (no load set: gravity only)"},
                                 "nodes_printed_by_ccx": int(seen[sup].sum()), "nodes": int(len(sup))}
        if not res["supports"][name]["reaction_force_n"]["relative_difference"] <= tol:
            failed.append(f"reaction force of {name} {res['supports'][name]['reaction_force_n']['relative_difference']:.3e}")
        if seen[sup].sum() != len(sup):
            failed.append(f"CalculiX printed {int(seen[sup].sum())} of the {len(sup)} nodes of {name}")
    union = np.unique(np.concatenate([m["sets"][n] for n in m["support_sets"]]))
    res["reaction_force_n"] = dict(res["supports"][m["support_set"]]["reaction_force_n"],
                                   openphysics_balance=rel(m["reaction"][union].sum(axis=0), -load), ccx_balance=rel(rf_ccx[union].sum(axis=0), -load),
                                   balance_note="the reactions of every support node against the applied loads (nodal forces and gravity)")
    res["reaction_moment_nmm"] = res["supports"][m["support_set"]]["reaction_moment_nmm"]
    # stress: the probe element's mean (the earlier hex8 measure) and every integration point matched by coordinates
    t_s, rows_s = find(sec, "stresses", "PROBE")
    res["ccx_sections"].append(t_s)
    st = np.array([r[2:8] for r in rows_s if len(r) == 8]) if rows_s else np.zeros((0, 6))  # sxx syy szz sxy sxz syz
    res["probe_stress_mean_mpa"] = {}
    if len(st):
        mean = st.mean(axis=0)
        for key, idx in (("xx", 0), ("yy", 1), ("zz", 2), ("xy", 3)):
            nv = nav["probe_stress_mean_mpa"][key]
            res["probe_stress_mean_mpa"][key] = {"openphysics": nv, "ccx": float(mean[idx]), "relative_difference": (float(mean[idx]) - nv) / nv if abs(nv) > 1e-12 else None}
        res["probe_stress_mean_mpa"]["integration_points_ccx"] = int(len(st))
    if ref.get("all_points", False):
        t_a, rows_a = find(sec, "stresses", "set EALL ")
        t_x, rows_x = find(sec, "global coordinates", "set EALL ")
        res["ccx_sections"] += [t_a, t_x]
        gp = gauss_points(m)
        S, dist, not_one_to_one = match_points(m, gp, rows_a, rows_x)
        vm = float(von_mises(m["gp_stress"]).max())
        diff = np.abs(S - m["gp_stress"])
        finite = np.isfinite(diff).any()
        worst = float(np.nanmax(diff)) if finite else float("nan")
        missing = int(np.isnan(diff).any(axis=2).sum())
        bbox = float(np.linalg.norm(m["xyz"].max(axis=0) - m["xyz"].min(axis=0)))
        e_w, p_w, k_w = np.unravel_index(int(np.nanargmax(diff)), diff.shape) if finite else (0, 0, 0)
        res["integration_point_stress"] = {"points": int(m["ne"] * m["ngp"]), "points_missing_in_ccx": missing,
                                           "elements_not_matched_one_to_one": not_one_to_one, "largest_matching_distance_mm": dist,
                                           "matching_tolerance_mm": 1e-5 * bbox, "largest_von_mises_openphysics_mpa": vm,
                                           "largest_component_difference_mpa": worst, "relative_to_largest_von_mises": worst / vm if vm > 0 else None,
                                           "where": {"element": int(e_w) + 1, "engine_point": int(p_w) + 1,
                                                     "component": ["xx", "yy", "zz", "xy", "yz", "zx"][int(k_w)], "at_mm": gp[e_w, p_w].tolist()}}
        if missing or not_one_to_one or not dist <= 1e-5 * bbox:
            failed.append(f"integration points: {missing} missing, {not_one_to_one} elements not matched one to one, largest distance {dist:.3e} mm")
        if not (vm > 0 and worst / vm <= stress_tol):
            failed.append(f"integration-point stress {worst / vm if vm > 0 else float('nan'):.3e} of the largest von Mises stress")
    if ref.get("all_nodes"):
        _, rows_all = find(sec, "displacements", "set NALL ")
        ua = {int(r[0]) - 1: r[1:4] for r in rows_all if len(r) == 4}
        if len(ua) == m["nn"]:
            ucx = np.array([ua[i] for i in range(m["nn"])])
            res["all_nodes"] = {"max_displacement_difference_mm": float(np.max(np.linalg.norm(ucx - m["u"], axis=1))),
                                "max_displacement_openphysics_mm": float(np.max(np.linalg.norm(m["u"], axis=1)))}
    warn = [l.strip() for l in (out / "ccx.log").read_text(errors="replace").splitlines() if re.search(r"warning|error|singular|negative|zero pivot", l, re.I)] \
        if (out / "ccx.log").exists() else ["ccx.log not found"]
    res["ccx_messages"] = warn
    res["verdict"] = {"agrees": not failed, "failed": failed}
    (out / "comparison.json").write_text(json.dumps(res, indent=1))
    return res


def _opt(name, default, conv=str):
    return conv(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


if __name__ == "__main__":
    if len(sys.argv) < 4 or sys.argv[1] not in ("export", "compare"):
        print(__doc__)
        sys.exit(2)
    try:
        if sys.argv[1] == "export":
            probe = [float(v) for v in _opt("--probe", "").split(",")] if "--probe" in sys.argv else None
            export(sys.argv[2], sys.argv[3], _opt("--elements", None), probe, "--all-nodes" in sys.argv, "--no-all-points" not in sys.argv,
                   _opt("--modulus-scale", 1.0, float))
        else:
            print(json.dumps(compare(sys.argv[2], sys.argv[3], _opt("--tol", 1e-6, float), _opt("--stress-tol", 1e-5, float)), indent=1))
    except Refused as r:
        print(r.code, file=sys.stderr)
        sys.exit(3)
