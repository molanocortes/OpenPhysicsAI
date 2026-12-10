#!/usr/bin/env python3
"""aster.py - Code_Aster as an engine of OpenPhysicsAI (GOALS.md G26 step 4): a typed structural request in, Code_Aster's
own mesh and command files written from it, Code_Aster run unmodified as a separate program (GPL-3) where it is
installed, its answer read back into one JSON record.

    python3 tools/engines/aster.py build REQUEST.json DIR     write DIR/mesh.mail, DIR/case.comm, DIR/case.export
    python3 tools/engines/aster.py run DIR                    run Code_Aster on a built case (where run_aster is)
    python3 tools/engines/aster.py run-all BATCH              build and run every BATCH/*.json into BATCH/<name>/
    python3 tools/engines/aster.py remote BATCH [--node surface]   send a batch to a compute node, run it, fetch it

Units in every deck: mm, N, MPa, t/mm^3, s. A request:

  {"model": "3d" | "plane_stress" | "plane_strain" | "axisymmetric" | "beam" | "shell",
   "mesh": {"nodes_mm": [[x, y(, z)], ...], "elements": [["QUAD8", [n, ...]], ...],   (0-based node indices)
            "element_groups": {"name": [element index, ...]}, "node_groups": {"name": [node index, ...]},
            "quadratic": false},          true: Code_Aster makes the linear mesh quadratic (CREA_MAILLAGE LINE_QUAD), and
                                          every element group then also names the nodes of its elements
   "materials": [{"elements": "all" | group, "youngs_modulus_mpa", "poisson_ratio", "density_t_per_mm3"?,
                  "yield_stress_mpa"?, "hardening_modulus_mpa"?}],
   "section": {"rectangle_mm": [hy, hz]} (beams) | {"thickness_mm": t} (shells),
   "supports": [{"nodes": group, "dx_mm": 0, "dy_mm": 0, "dz_mm": 0, "drx_rad": 0, ...}],   a given value is imposed
   "loads": [{"nodes": group, "force_n": [fx, fy, fz]}            at each node of the group
           | {"faces": group, "traction_mpa": [tx, ty, tz]}       on boundary elements (faces in 3D, edges in 2D)
           | {"faces": group, "traction_formula_mpa": ["f(X, Y)", "g(X, Y)"]}
           | {"faces": group, "pressure_mpa": p}                  normal pressure (boundary elements, or a shell's face)],
   "analysis": {"kind": "static"} | {"kind": "plastic", "steps": N}    loads and imposed displacements ramped 0 to 1
             | {"kind": "modal", "modes": N} | {"kind": "buckling", "modes": N},
   "output": {"node_groups": [group, ...]}}

The record: displacements and nodal stresses of the output groups, reactions summed over each support's group (per
step for a plastic run), frequencies (Hz) or buckling load factors, Code_Aster's version and its run time.
"""
import json, math, os, shutil, subprocess, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODEL = {"3d": "3D", "plane_stress": "C_PLAN", "plane_strain": "D_PLAN", "axisymmetric": "AXIS", "beam": "POU_D_E", "shell": "DKT"}
TWO_D = {"plane_stress", "plane_strain", "axisymmetric"}
DOFS = {"dx_mm": "DX", "dy_mm": "DY", "dz_mm": "DZ", "drx_rad": "DRX", "dry_rad": "DRY", "drz_rad": "DRZ"}
STRESS = {"3d": ["SIXX", "SIYY", "SIZZ", "SIXY", "SIXZ", "SIYZ"], "2d": ["SIXX", "SIYY", "SIZZ", "SIXY"]}


def gname(g):
    """Code_Aster's group names: up to 24 characters"""
    n = "".join(c if c.isalnum() else "_" for c in g)[:24]
    if not n:
        raise ValueError("an empty group name")
    return n


def write_mail(path, req):
    m = req["mesh"]
    two_d = req["model"] in TWO_D
    out = ["TITRE", " OpenPhysicsAI G26 (tools/engines/aster.py)", "FINSF", "COOR_2D" if two_d else "COOR_3D"]
    for i, p in enumerate(m["nodes_mm"]):
        p = list(p) + [0.0] * (3 - len(p))
        out.append("N%d %.17g %.17g" % (i + 1, p[0], p[1]) if two_d else "N%d %.17g %.17g %.17g" % (i + 1, p[0], p[1], p[2]))
    out.append("FINSF")
    els = m["elements"]
    i = 0
    while i < len(els):  # runs of one type
        t = els[i][0]
        out.append(t)
        while i < len(els) and els[i][0] == t:
            out.append("M%d " % (i + 1) + " ".join("N%d" % (n + 1) for n in els[i][1]))
            i += 1
        out.append("FINSF")
    for g, ids in m.get("node_groups", {}).items():
        out += ["GROUP_NO", gname(g)] + [" ".join("N%d" % (n + 1) for n in ids[k:k + 10]) for k in range(0, len(ids), 10)] + ["FINSF"]
    groups = dict(m.get("element_groups", {}))
    groups["ALL_EL"] = list(range(len(els)))  # sections need a group: Code_Aster refuses TOUT there
    for g, ids in groups.items():
        out += ["GROUP_MA", gname(g)] + [" ".join("M%d" % (e + 1) for e in ids[k:k + 10]) for k in range(0, len(ids), 10)] + ["FINSF"]
    out.append("FIN")
    Path(path).write_text("\n".join(out) + "\n")


def mat_line(i, m, plastic):
    elas = "E=%.17g, NU=%.17g" % (m["youngs_modulus_mpa"], m["poisson_ratio"])
    if "density_t_per_mm3" in m:
        elas += ", RHO=%.17g" % m["density_t_per_mm3"]
    s = "MAT%d = DEFI_MATERIAU(ELAS=_F(%s)" % (i, elas)
    if plastic:
        if "yield_stress_mpa" not in m:
            raise ValueError("a plastic analysis needs yield_stress_mpa on every material")
        s += ", ECRO_LINE=_F(SY=%.17g, D_SIGM_EPSI=%.17g)" % (m["yield_stress_mpa"], m.get("hardening_modulus_mpa", 0.0))
    return s + ")"


def where(sel, kind):
    if sel in (None, "all"):
        return "TOUT='OUI'"
    return "%s='%s'" % ("GROUP_MA" if kind == "ma" else "GROUP_NO", gname(sel))


def write_comm(path, req, result_path):
    kind = req["analysis"]["kind"]
    model = req["model"]
    if model not in MODEL:
        raise ValueError("model: one of %s" % sorted(MODEL))
    if kind not in ("static", "plastic", "modal", "buckling"):
        raise ValueError("analysis.kind: static, plastic, modal or buckling")
    plastic = kind == "plastic"
    two_d = model in TWO_D
    L = ["# written by tools/engines/aster.py (OpenPhysicsAI, GOALS.md G26 step 4); units mm, N, MPa, t/mm^3",
         "import json, time", "T0 = time.time()", "DEBUT()",
         "MESH = LIRE_MAILLAGE(FORMAT='ASTER', UNITE=20)"]
    if req["mesh"].get("quadratic"):
        L.append("MESH = CREA_MAILLAGE(MAILLAGE=MESH, LINE_QUAD=_F(TOUT='OUI'))")
    # every element group also names its elements' nodes (after LINE_QUAD, the new middle nodes with them)
    groups = [g for g in req["mesh"].get("element_groups", {}) if g not in req["mesh"].get("node_groups", {})]
    if groups:
        L.append("MESH = DEFI_GROUP(reuse=MESH, MAILLAGE=MESH, CREA_GROUP_NO=(%s,))" %
                 ", ".join("_F(GROUP_MA='%s', NOM='%s')" % (gname(g), gname(g)) for g in groups))
    if (req.get("output") or {}).get("whole_field"):
        L.append("MESH = DEFI_GROUP(reuse=MESH, MAILLAGE=MESH, CREA_GROUP_NO=_F(GROUP_MA='ALL_EL', NOM='ALL_NO'))")
    L.append("MODEL = AFFE_MODELE(MAILLAGE=MESH, AFFE=_F(TOUT='OUI', PHENOMENE='MECANIQUE', MODELISATION='%s'))" % MODEL[model])
    mats = req["materials"]
    for i, m in enumerate(mats):
        L.append(mat_line(i, m, plastic))
    L.append("CHMAT = AFFE_MATERIAU(MAILLAGE=MESH, AFFE=(%s))" % ", ".join("_F(%s, MATER=MAT%d)" % (where(m.get("elements"), "ma"), i) for i, m in enumerate(mats)))
    cara = ""
    sec = req.get("section") or {}
    if model == "beam":
        hy, hz = sec["rectangle_mm"]
        L.append("CARA = AFFE_CARA_ELEM(MODELE=MODEL, POUTRE=_F(GROUP_MA='ALL_EL', SECTION='RECTANGLE', CARA=('HY', 'HZ'), VALE=(%.17g, %.17g)))" % (hy, hz))
        cara = ", CARA_ELEM=CARA"
    elif model == "shell":
        L.append("CARA = AFFE_CARA_ELEM(MODELE=MODEL, COQUE=_F(GROUP_MA='ALL_EL', EPAIS=%.17g))" % sec["thickness_mm"])
        cara = ", CARA_ELEM=CARA"
    # supports: zero values fixed, non-zero values imposed (ramped in a plastic run)
    fixed, moved = [], []
    for s in req.get("supports", []):
        z = ", ".join("%s=0.0" % DOFS[k] for k, v in s.items() if k in DOFS and v == 0)
        nz = ", ".join("%s=%.17g" % (DOFS[k], v) for k, v in s.items() if k in DOFS and v != 0)
        if z:
            fixed.append("_F(GROUP_NO='%s', %s)" % (gname(s["nodes"]), z))
        if nz:
            moved.append("_F(GROUP_NO='%s', %s)" % (gname(s["nodes"]), nz))
    if fixed:
        L.append("FIX = AFFE_CHAR_MECA(MODELE=MODEL, DDL_IMPO=(%s,))" % ", ".join(fixed))
    if moved:
        L.append("MOVE = AFFE_CHAR_MECA(MODELE=MODEL, DDL_IMPO=(%s,))" % ", ".join(moved))
    loads, flo = [], []
    for k, ld in enumerate(req.get("loads", [])):
        if "force_n" in ld:
            f = list(ld["force_n"]) + [0.0] * 3
            comp = ["FX=%.17g" % f[0], "FY=%.17g" % f[1]] + ([] if two_d else ["FZ=%.17g" % f[2]])
            loads.append("FORCE_NODALE=_F(GROUP_NO='%s', %s)" % (gname(ld["nodes"]), ", ".join(comp)))
        elif "traction_mpa" in ld:
            t = list(ld["traction_mpa"]) + [0.0] * 3
            key = "FORCE_CONTOUR" if two_d else "FORCE_FACE"
            comp = ["FX=%.17g" % t[0], "FY=%.17g" % t[1]] + ([] if two_d else ["FZ=%.17g" % t[2]])
            loads.append("%s=_F(GROUP_MA='%s', %s)" % (key, gname(ld["faces"]), ", ".join(comp)))
        elif "pressure_mpa" in ld:
            key = "FORCE_COQUE" if model == "shell" else "PRES_REP"
            loads.append("%s=_F(GROUP_MA='%s', PRES=%.17g)" % (key, gname(ld["faces"]), ld["pressure_mpa"]))
        elif "traction_formula_mpa" in ld:
            fx, fy = ld["traction_formula_mpa"][:2]
            L.append("FX%d = FORMULE(VALE=%r, NOM_PARA=('X', 'Y'))" % (k, fx))
            L.append("FY%d = FORMULE(VALE=%r, NOM_PARA=('X', 'Y'))" % (k, fy))
            flo.append("FORCE_CONTOUR=_F(GROUP_MA='%s', FX=FX%d, FY=FY%d)" % (gname(ld["faces"]), k, k))
        else:
            raise ValueError("load %d: force_n, traction_mpa, traction_formula_mpa or pressure_mpa" % k)
    # one AFFE_CHAR_MECA per load keyword family (a keyword may appear once per call)
    lnames = []
    for k, l in enumerate(loads):
        L.append("LOAD%d = AFFE_CHAR_MECA(MODELE=MODEL, %s)" % (k, l))
        lnames.append("LOAD%d" % k)
    for k, l in enumerate(flo):
        L.append("FLOAD%d = AFFE_CHAR_MECA_F(MODELE=MODEL, %s)" % (k, l))
        lnames.append("FLOAD%d" % k)
    out_groups = [gname(g) for g in (req.get("output") or {}).get("node_groups", [])]
    if (req.get("output") or {}).get("whole_field") and "ALL_NO" not in out_groups:
        out_groups.append("ALL_NO")  # every node: the record then carries the whole field, for a .lab result
    sup_groups = sorted({gname(s["nodes"]) for s in req.get("supports", [])})
    L += ["R = {'analysis': '%s', 'nodes': {}, 'reactions_n': {}}" % kind,
          "def table(t):",
          "    return t.EXTR_TABLE().values()",
          "def nodes(res, field, group, order=None):",
          "    kw = dict(OPERATION='EXTRACTION', INTITULE='x', RESULTAT=res, NOM_CHAM=field, GROUP_NO=group, TOUT_CMP='OUI')",
          "    kw.update(dict(NUME_ORDRE=order) if order else dict(TOUT_ORDRE='OUI'))",
          "    return table(POST_RELEVE_T(ACTION=_F(**kw)))"]
    exc = ["_F(CHARGE=FIX)"] if fixed else []
    if kind in ("static", "plastic"):
        if plastic:
            n = int(req["analysis"].get("steps", 20))
            L += ["LI = DEFI_LIST_REEL(DEBUT=0.0, INTERVALLE=_F(JUSQU_A=1.0, NOMBRE=%d))" % n,
                  "TIMES = DEFI_LIST_INST(DEFI_LIST=_F(LIST_INST=LI), ECHEC=_F(SUBD_NIVEAU=6))",
                  "RAMP = DEFI_FONCTION(NOM_PARA='INST', VALE=(0.0, 0.0, 1.0, 1.0))"]
            exc += ["_F(CHARGE=%s, FONC_MULT=RAMP)" % c for c in (["MOVE"] if moved else []) + lnames]
            L += ["RES = STAT_NON_LINE(MODELE=MODEL, CHAM_MATER=CHMAT%s, EXCIT=(%s,), COMPORTEMENT=_F(RELATION='VMIS_ISOT_LINE'),"
                  " INCREMENT=_F(LIST_INST=TIMES), NEWTON=_F(REAC_ITER=1), CONVERGENCE=_F(ITER_GLOB_MAXI=40))" % (cara, ", ".join(exc)),
                  "RES = CALC_CHAMP(reuse=RES, RESULTAT=RES, FORCE='REAC_NODA', CONTRAINTE=('SIEF_NOEU',), VARI_INTERNE=('VARI_NOEU',))"]
            sfield = "SIEF_NOEU"
        else:
            exc += ["_F(CHARGE=%s)" % c for c in (["MOVE"] if moved else []) + lnames]
            L += ["RES = MECA_STATIQUE(MODELE=MODEL, CHAM_MATER=CHMAT%s, EXCIT=(%s,))" % (cara, ", ".join(exc))]
            if model in ("beam", "shell"):
                L += ["RES = CALC_CHAMP(reuse=RES, RESULTAT=RES, FORCE='REAC_NODA')"]
                sfield = None
            else:
                L += ["RES = CALC_CHAMP(reuse=RES, RESULTAT=RES, FORCE='REAC_NODA', CONTRAINTE=('SIGM_NOEU',))"]
                sfield = "SIGM_NOEU"
        L += ["for g in %r:" % out_groups,
              "    d = nodes(RES, 'DEPL', g)",
              "    o = {'node': d['NOEUD'], 'step': d['NUME_ORDRE'], 'time': d.get('INST'), 'coord_mm': [list(c) for c in zip(d['COOR_X'], d['COOR_Y'], d.get('COOR_Z', [0.0] * len(d['COOR_X'])))]}",
              "    o['displacement_mm'] = {c: d[c] for c in ('DX', 'DY', 'DZ', 'DRX', 'DRY', 'DRZ') if c in d}"]
        if sfield:
            L += ["    s = nodes(RES, '%s', g)" % sfield,
                  "    o['stress_mpa'] = {c: s[c] for c in ('SIXX', 'SIYY', 'SIZZ', 'SIXY', 'SIXZ', 'SIYZ') if c in s}"]
        if plastic:
            L += ["    v = nodes(RES, 'VARI_NOEU', g)",
                  "    o['cumulated_plastic_strain'] = v.get('V1')"]
        L += ["    R['nodes'][g] = o",
              "for g in %r:" % sup_groups,
              "    d = nodes(RES, 'REAC_NODA', g)",
              "    steps = sorted(set(d['NUME_ORDRE']))",
              "    R['reactions_n'][g] = {'step': steps, 'time': [d['INST'][d['NUME_ORDRE'].index(k)] for k in steps] if 'INST' in d else None,",
              "        'sum': {c: [sum(v for v, k2 in zip(d[c], d['NUME_ORDRE']) if k2 == k) for k in steps] for c in ('DX', 'DY', 'DZ') if c in d}}"]
    elif kind == "modal":
        n = int(req["analysis"].get("modes", 6))
        L += ["ASSEMBLAGE(MODELE=MODEL, CHAM_MATER=CHMAT%s%s, NUME_DDL=CO('NUM'), MATR_ASSE=(_F(MATRICE=CO('K'), OPTION='RIGI_MECA'),"
              " _F(MATRICE=CO('M'), OPTION='MASS_MECA')))" % (cara, ", CHARGE=FIX" if fixed else ""),
              "MODES = CALC_MODES(MATR_RIGI=K, MATR_MASS=M, OPTION='PLUS_PETITE', CALC_FREQ=_F(NMAX_FREQ=%d))" % n,
              "R['frequencies_hz'] = table(RECU_TABLE(CO=MODES, NOM_PARA=('FREQ',)))['FREQ']"]
    else:
        n = int(req["analysis"].get("modes", 4))
        exc += ["_F(CHARGE=%s)" % c for c in lnames]
        L += ["RES = MECA_STATIQUE(MODELE=MODEL, CHAM_MATER=CHMAT%s, EXCIT=(%s,))" % (cara, ", ".join(exc)),
              "SIG = CREA_CHAMP(TYPE_CHAM='ELGA_SIEF_R', OPERATION='EXTR', RESULTAT=RES, NOM_CHAM='SIEF_ELGA', NUME_ORDRE=1)",
              "ASSEMBLAGE(MODELE=MODEL, CHAM_MATER=CHMAT%s%s, NUME_DDL=CO('NUM'), MATR_ASSE=(_F(MATRICE=CO('K'), OPTION='RIGI_MECA'),"
              " _F(MATRICE=CO('KG'), OPTION='RIGI_GEOM', SIEF_ELGA=SIG)))" % (cara, ", CHARGE=FIX" if fixed else ""),
              "MODES = CALC_MODES(TYPE_RESU='MODE_FLAMB', MATR_RIGI=K, MATR_RIGI_GEOM=KG, OPTION='PLUS_PETITE', CALC_CHAR_CRIT=_F(NMAX_CHAR_CRIT=%d))" % n,
              "R['buckling_load_factors'] = table(RECU_TABLE(CO=MODES, NOM_PARA=('CHAR_CRIT',)))['CHAR_CRIT']"]
    L += ["R['seconds'] = time.time() - T0",
          "try:",
          "    import code_aster",
          "    R['version'] = getattr(code_aster, '__version__', None) or '.'.join(map(str, code_aster.Utilities.aster_version.VERSION_MAJOR_MINOR_PATCH))",
          "except Exception:",
          "    R['version'] = None",
          "json.dump(R, open(%r, 'w'))" % str(result_path),
          "FIN()"]
    Path(path).write_text("\n".join(L) + "\n")


def build(req, d):
    d = Path(d).resolve()
    d.mkdir(parents=True, exist_ok=True)
    (d / "request.json").write_text(json.dumps(req))
    write_mail(d / "mesh.mail", req)
    write_comm(d / "case.comm", req, d / "result.json")
    (d / "case.export").write_text("\n".join([
        "P time_limit 1800", "P memory_limit 4096", "P ncpus 1", "P mpi_nbcpu 1", "P mpi_nbnoeud 1",
        "F comm %s D 1" % (d / "case.comm"), "F mail %s D 20" % (d / "mesh.mail"), "F mess %s R 6" % (d / "message")]) + "\n")
    return d


def run(d):
    d = Path(d).resolve()
    exe = shutil.which("run_aster")
    if not exe:
        return {"ok": False, "error": {"code": "UNAVAILABLE", "message": "run_aster is not on this machine's PATH",
                                       "hint": "Code_Aster runs on the Surface node: python3 tools/engines/aster.py remote BATCH"}}
    (d / "result.json").unlink(missing_ok=True)
    t0 = time.time()
    r = subprocess.run([exe, str(d / "case.export")], capture_output=True, text=True, cwd=d, timeout=3600)
    (d / "run.log").write_text(r.stdout + r.stderr)
    if not (d / "result.json").exists():
        msg = d / "message"
        tail = msg.read_text(errors="replace")[-3000:] if msg.exists() else (r.stdout + r.stderr)[-3000:]
        rec = {"ok": False, "error": {"code": "ENGINE_FAILED", "message": "Code_Aster wrote no result", "hint": tail}}
    else:
        rec = dict(json.loads((d / "result.json").read_text()), ok=True)
    rec["wall_seconds"] = time.time() - t0
    (d / "record.json").write_text(json.dumps(rec))
    return rec


def run_all(batch):
    batch = Path(batch).resolve()
    out = {}
    for f in sorted(batch.glob("*.json")):
        if f.name == "records.json":
            continue
        try:
            d = build(json.loads(f.read_text()), batch / f.stem)
            out[f.stem] = run(d)
        except Exception as ex:
            out[f.stem] = {"ok": False, "error": {"code": "INVALID_ARGUMENT", "message": "%s: %s" % (type(ex).__name__, ex)}}
        print(f.stem, "ok" if out[f.stem].get("ok") else out[f.stem]["error"]["message"], flush=True)
    (batch / "records.json").write_text(json.dumps(out))
    return out


def remote(batch, node="surface", poll=10, timeout=3600):
    """send BATCH/*.json and this file to the node, run them in Code_Aster's environment there, fetch the records"""
    batch = Path(batch).resolve()
    remote_py = HERE.parent / "remote.py"
    tag = "aster-%s-%d" % (batch.name, int(time.time()))
    dest = "/home/node/.openphysicsai/g26/aster/" + tag
    files = [str(HERE / "aster.py")] + [str(f) for f in sorted(batch.glob("*.json")) if f.name != "records.json"]
    sh = lambda *a: subprocess.run(["python3", str(remote_py)] + list(a), capture_output=True, text=True)
    r = sh("put", node, *files, "--to", dest)
    if r.returncode:
        return {"ok": False, "error": {"code": "UNAVAILABLE", "message": "cannot reach %s: %s" % (node, (r.stderr or r.stdout)[-400:])}}
    cmd = ("export MAMBA_ROOT_PREFIX=$HOME/.openphysicsai/engines/mamba; cd %s && "
           "$HOME/.openphysicsai/engines/bin/micromamba run -n aster python3 aster.py run-all ." % dest)
    r = sh("run", node, "--name", tag[:40], "--", cmd)
    job = next((l.split("started ")[1].strip() for l in r.stdout.splitlines() if "started " in l), None)
    if not job:
        return {"ok": False, "error": {"code": "ENGINE_FAILED", "message": "the job did not start: " + (r.stderr or r.stdout)[-400:]}}
    t0 = time.time()
    while time.time() - t0 < timeout:
        st = sh("log", node, job, "--lines", "1").stdout
        if "state: done" in st:
            break
        time.sleep(poll)
    r = sh("fetch", node, job, dest + "/records.json")
    sys.path.insert(0, str(HERE.parent))
    import remote
    got = remote.fetch_dir(node, job) / "records.json"  # in this checkout's lane, if it has one
    if not got.exists():
        log = sh("log", node, job, "--lines", "30").stdout
        return {"ok": False, "error": {"code": "ENGINE_FAILED", "message": "no records from %s" % node, "hint": log[-1500:]}}
    recs = json.loads(got.read_text())
    (batch / "records.json").write_text(json.dumps(recs))
    return {"ok": True, "node": node, "job": job, "folder": dest, "records": recs}


def write_lab(req, rec, path, scale=None):
    """the whole field of a static or plastic record as the lab's result file: the input mesh's corner nodes, moved by
    the displacement times scale (the shape exaggerated), one frame per step, with the displacement's magnitude and the
    von Mises stress at the nodes; it opens in the app, labfilm and labprobe like any solver's result"""
    import math
    sys.path.insert(0, str(HERE))
    from labwrite import LabWriter, AT_NODE
    m = req["mesh"]
    X = [list(p) + [0.0] * (3 - len(p)) for p in m["nodes_mm"]]
    o = rec["nodes"]["ALL_NO"]
    at = {}
    for k, c in enumerate(o["coord_mm"]):
        at.setdefault((round(c[0], 7), round(c[1], 7), round(c[2], 7)), []).append(k)
    steps = sorted(set(o["step"]))
    D = o["displacement_mm"]
    S = o.get("stress_mpa") or {}
    big = max(math.sqrt(sum(D.get(c, [0] * len(o["step"]))[k] ** 2 for c in ("DX", "DY", "DZ"))) for k in range(len(o["step"]))) or 1.0
    size = max(max(p[i] for p in X) - min(p[i] for p in X) for i in range(3))
    sc = scale if scale is not None else 0.08 * size / big
    kinds = {"HEXA8": 8, "QUAD4": 4, "QUAD8": 4, "SEG2": 2, "SEG3": 2, "TRIA3": 3, "TRIA6": 3}
    two_d = req["model"] in TWO_D
    vol = [e for e in m["elements"] if e[0] in (("QUAD4", "QUAD8", "TRIA3", "TRIA6") if two_d or req["model"] == "shell" else ("SEG2",) if req["model"] == "beam" else ("HEXA8",))]
    if not vol:
        raise ValueError("no elements the lab's format draws")
    per = kinds[vol[0][0]]
    conn = [e[1][:per] for e in vol if kinds[e[0]] == per]
    w = LabWriter(str(path), {"domain": "engine", "engine": "code_aster", "title": req.get("title", "Code_Aster"), "units": "mm, MPa",
                              "fields": {"displacement": "mm", "von_mises": "MPa"}, "deformation_scale": sc})
    for s in steps:
        idx = [k for k, st in enumerate(o["step"]) if st == s]
        pos = {}
        for k in idx:
            c = o["coord_mm"][k]
            pos[(round(c[0], 7), round(c[1], 7), round(c[2], 7))] = k
        xyz, um, vm = [], [], []
        for p in X:
            k = pos.get((round(p[0], 7), round(p[1], 7), round(p[2], 7)))
            u = [D[c][k] if (k is not None and c in D) else 0.0 for c in ("DX", "DY", "DZ")]
            xyz.append([p[i] + sc * u[i] for i in range(3)])
            um.append(math.sqrt(sum(x * x for x in u)))
            if S and k is not None:
                g = lambda c: S.get(c, [0.0] * len(o["step"]))[k]
                sx, sy, sz, txy, txz, tyz = g("SIXX"), g("SIYY"), g("SIZZ"), g("SIXY"), g("SIXZ"), g("SIYZ")
                vm.append(math.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3 * (txy * txy + txz * txz + tyz * tyz)))
            else:
                vm.append(0.0)
        t = o["time"][idx[0]] if o.get("time") else float(s)
        w.frame_begin(t)
        w.part_cells("code_aster", xyz, conn, per)
        w.field("displacement", AT_NODE, um)
        w.field("von_mises", AT_NODE, vm)
        w.frame_end()
    w.close()
    return {"lab": str(path), "frames": len(steps), "deformation_scale": sc}


def main():
    a = sys.argv[1:]
    if a[:1] == ["build"] and len(a) == 3:
        print(build(json.loads(Path(a[1]).read_text()), a[2]))
    elif a[:1] == ["run"] and len(a) == 2:
        print(json.dumps(run(a[1])))
    elif a[:1] == ["run-all"] and len(a) == 2:
        run_all(a[1])
    elif a[:1] == ["remote"] and len(a) >= 2:
        node = a[a.index("--node") + 1] if "--node" in a else "surface"
        print(json.dumps(remote(a[1], node)))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
