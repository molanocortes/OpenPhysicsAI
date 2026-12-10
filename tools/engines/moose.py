#!/usr/bin/env python3
"""moose.py - MOOSE as an engine of OpenPhysicsAI (GOALS.md G26 step 5): a physics-kernel scenario (docs/lab/kernel.md)
solved by MOOSE's combined application (LGPL-2.1, run unmodified as a separate program) instead of the kernel, its
probes read back in the kernel's record shape.

    python3 tools/engines/moose.py input SCENARIO.json DIR      write DIR/case.i (and copy the mesh beside it)
    python3 tools/engines/moose.py run DIR                       run MOOSE on a written case (where combined-opt is)
    python3 tools/engines/moose.py remote SCENARIO.json DIR [--node surface]   write, send, run, fetch, read

What it translates, and refuses the rest with the reason (the kernel itself takes everything):
  mesh.file (a Gmsh 2.2 mesh, its boundaries by physical tag) and mesh.scale; order 1 or 2
  one material: youngs_modulus_pa, poisson_ratio, expansion_per_k, conductivity_w_mk, density_kg_m3, specific_heat_j_kgk
  physics ["heat"] (steady) and/or ["elasticity"]; or fields {"T": {mass, diffusion, initial}} in time with
  loads.temperature_k "T"; mass and diffusion each a number or a product of the material's property names
  reference_temperature_k; boundaries where "all" or {"attribute": n}, with convection {h_w_m2k, ambient_k},
  exchange {"T": {h, ambient}}, temperature_k, fixed: true, fix [axes]
  time {end_s, step_s, method "bdf2" | "euler", outputs}; outputs.probes [{name, point_m}]
Units: SI, as the kernel's (m, Pa, K, W/(m K), W/(m^2 K), kg/m^3, J/(kg K), s).
"""
import csv, json, math, re, shutil, subprocess, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent


class Unsupported(ValueError):
    pass


def msh_boundary_tags(path):
    """the physical tags of a Gmsh 2.2 file's surface elements (its boundaries)"""
    tags, on = set(), False
    with open(path) as f:
        for line in f:
            if line.startswith("$Elements"):
                on, n = True, int(next(f))
                continue
            if line.startswith("$EndElements"):
                break
            if on:
                p = line.split()
                if int(p[1]) in (2, 3, 9, 10, 16) and int(p[2]) > 0:  # triangles and quadrilaterals, first and second order
                    tags.add(int(p[3]))
    return sorted(tags)


def product(expr, mat, what):
    """a number, or a product of the material's property names"""
    if isinstance(expr, (int, float)):
        return float(expr)
    v = 1.0
    for name in str(expr).replace(" ", "").split("*"):
        try:
            v *= float(name)
        except ValueError:
            if name not in mat:
                raise Unsupported("%s: %r is not a property of the material (MOOSE takes a number or a product of property names)" % (what, expr))
            v *= float(mat[name])
    return v


def where_ids(w, all_ids):
    if w in (None, "all"):
        return all_ids
    if isinstance(w, dict) and "attribute" in w and len(w) == 1:
        return [int(w["attribute"])]
    raise Unsupported("where %s: MOOSE takes \"all\" or {\"attribute\": n} (a boundary's physical tag in the mesh file)" % json.dumps(w))


def write_input(sc, d):
    d = Path(d)
    d.mkdir(parents=True, exist_ok=True)
    mj = sc.get("mesh") or {}
    if "file" not in mj:
        raise Unsupported("mesh: MOOSE takes a mesh file (mesh.file, Gmsh 2.2); a box, a map or an STL is the kernel's")
    src = Path(mj["file"])
    if src.suffix.lower() != ".msh":
        raise Unsupported("mesh.file: a Gmsh .msh file")
    shutil.copy(src, d / "mesh.msh")
    if mj.get("refine"):
        raise Unsupported("mesh.refine: refine the file itself")
    ids = msh_boundary_tags(d / "mesh.msh")
    order = int(sc.get("order", 1))
    if order not in (1, 2):
        raise Unsupported("order: 1 or 2")
    mats = sc.get("materials") or {}
    if len(mats) != 1:
        raise Unsupported("materials: one material (MOOSE's translation takes one block)")
    mname, mat = next(iter(mats.items()))
    phys = sc.get("physics") or []
    fields = sc.get("fields") or {}
    if set(fields) - {"T"} or (fields and "heat" in phys):
        raise Unsupported("fields: only a temperature field T, and not beside the library's heat")
    heat = "heat" in phys or "T" in fields
    elastic = "elasticity" in phys
    timed = bool(sc.get("time")) and "T" in fields
    if fields and (sc.get("loads") or {}).get("temperature_k", "T") != "T":
        raise Unsupported("loads.temperature_k: \"T\"")
    if not heat:
        raise Unsupported("a scenario without heat: write it in the kernel")
    O = "SECOND" if order == 2 else "FIRST"
    tref = float(sc.get("reference_temperature_k", 293.15))
    T0 = float(fields["T"].get("initial", tref)) if fields else tref
    if fields:
        k = product(fields["T"].get("diffusion", "conductivity_w_mk"), mat, "fields.T.diffusion")
        rc = product(fields["T"].get("mass", 0), mat, "fields.T.mass")
    else:
        k, rc = float(mat["conductivity_w_mk"]), 0.0
    L = ["# written by tools/engines/moose.py (OpenPhysicsAI, GOALS.md G26 step 5) from %s" % sc.get("title", "a kernel scenario"),
         "[Mesh]", "  [file]", "    type = FileMeshGenerator", "    file = mesh.msh", "  []"]
    sc_ = float(mj.get("scale", 1))
    if sc_ != 1:
        L += ["  [scale]", "    type = TransformGenerator", "    input = file", "    transform = SCALE", "    vector_value = '%r %r %r'" % (sc_, sc_, sc_), "  []"]
    if order == 2:
        L.append("  second_order = true")
    L += ["[]"]
    disp = ["disp_x", "disp_y", "disp_z"]
    if elastic:
        L += ["[GlobalParams]", "  displacements = '%s'" % " ".join(disp), "[]"]
    L += ["[Variables]", "  [T]", "    order = %s" % O, "    initial_condition = %r" % T0, "  []"]
    if elastic:
        for v in disp:
            L += ["  [%s]" % v, "    order = %s" % O, "  []"]
    # small strain on the undeformed shape, as the kernel's model: with displacements declared, MOOSE would otherwise
    # evaluate the heat terms on the displaced mesh (its first run on the ring read 0.1 K warm for that, GOALS.md G26 step 5)
    U0 = "    use_displaced_mesh = false"
    L += ["[]", "[Kernels]", "  [conduction]", "    type = HeatConduction", "    variable = T", U0, "  []"]
    if timed:
        L += ["  [storage]", "    type = HeatConductionTimeDerivative", "    variable = T", U0, "  []"]
    L += ["[]"]
    if elastic:
        L += ["[Physics/SolidMechanics/QuasiStatic]", "  [all]", "    strain = SMALL", "    add_variables = false",
              "    eigenstrain_names = thermal", "    temperature = T", "    generate_output = 'vonmises_stress max_principal_stress min_principal_stress stress_xx stress_yy stress_zz stress_xy stress_xz stress_yz'",
              "    material_output_order = SECOND", "    material_output_family = MONOMIAL", "  []", "[]"]
    L += ["[Materials]", "  [heat]", "    type = HeatConductionMaterial", "    thermal_conductivity = %r" % k,
          "    specific_heat = %r" % (rc if rc else 1.0), "  []",
          "  [density]", "    type = GenericConstantMaterial", "    prop_names = density", "    prop_values = 1.0", "  []"]
    if elastic:
        L += ["  [elasticity]", "    type = ComputeIsotropicElasticityTensor", "    youngs_modulus = %r" % float(mat["youngs_modulus_pa"]),
              "    poissons_ratio = %r" % float(mat["poisson_ratio"]), "  []",
              "  [expansion]", "    type = ComputeThermalExpansionEigenstrain", "    temperature = T",
              "    thermal_expansion_coeff = %r" % float(mat.get("expansion_per_k", 0.0)), "    stress_free_temperature = %r" % tref,
              "    eigenstrain_name = thermal", "  []", "  [stress]", "    type = ComputeLinearElasticStress", "  []"]
    L += ["[]", "[BCs]"]
    for n, b in enumerate(sc.get("boundaries") or []):
        bid = " ".join(str(i) for i in where_ids(b.get("where"), ids))
        known = {"name", "where", "convection", "exchange", "temperature_k", "fixed", "fix"}
        if set(b) - known:
            raise Unsupported("boundary %s: %s is not translated" % (b.get("name", n), sorted(set(b) - known)))
        conv = b.get("convection") or ((b.get("exchange") or {}).get("T"))
        if conv:
            h = conv.get("h_w_m2k", conv.get("h"))
            ta = conv.get("ambient_k", conv.get("ambient"))
            L += ["  [conv%d]" % n, "    type = ConvectiveHeatFluxBC", "    variable = T", U0, "    boundary = '%s'" % bid,
                  "    T_infinity = %r" % float(ta), "    heat_transfer_coefficient = %r" % float(h), "  []"]
        if "temperature_k" in b:
            L += ["  [held%d]" % n, "    type = DirichletBC", "    variable = T", "    boundary = '%s'" % bid, "    value = %r" % float(b["temperature_k"]), "  []"]
        axes = ["x", "y", "z"] if b.get("fixed") else list(b.get("fix") or [])
        if axes and not elastic:
            raise Unsupported("boundary %s: holds need elasticity" % b.get("name", n))
        for a in axes:
            L += ["  [hold%d%s]" % (n, a), "    type = DirichletBC", "    variable = disp_%s" % a, "    boundary = '%s'" % bid, "    value = 0", "  []"]
    L += ["[]"]
    probes = (sc.get("outputs") or {}).get("probes") or []
    pvars = ["T"] + (disp + ["vonmises_stress", "max_principal_stress", "min_principal_stress", "stress_xx", "stress_yy", "stress_zz",
                             "stress_xy", "stress_xz", "stress_yz"] if elastic else [])
    L += ["[Postprocessors]"]
    for i, p in enumerate(probes):
        for v in pvars:
            L += ["  [p%d_%s]" % (i, v), "    type = PointValue", "    variable = %s" % v, "    point = '%r %r %r'" % tuple(p["point_m"]), U0, "  []"]
    L += ["[]", "[Executioner]"]
    tj = sc.get("time") or {}
    if timed:
        method = tj.get("method", "bdf2")
        if method not in ("bdf2", "euler"):
            raise Unsupported("time.method: bdf2 or euler")
        L += ["  type = Transient", "  scheme = %s" % ("bdf2" if method == "bdf2" else "implicit-euler"),
              "  dt = %r" % float(tj["step_s"]), "  end_time = %r" % float(tj["end_s"])]
    else:
        L += ["  type = Steady"]
    # a direct solve by MUMPS (PETSc's own LU is serial and slow at this size); the heat-to-strain coupling is one way, so
    # Newton without that block of the Jacobian still converges in a few iterations
    L += ["  solve_type = NEWTON", "  petsc_options_iname = '-pc_type -pc_factor_mat_solver_type'", "  petsc_options_value = 'lu mumps'",
          "  line_search = none", "  nl_rel_tol = 1e-10", "  nl_abs_tol = 1e-8", "  l_tol = 1e-12", "  nl_max_its = 20", "[]", "[Outputs]", "  [csv]", "    type = CSV"]
    if timed:
        n = int(tj.get("outputs", 10))
        times = [float(tj["end_s"]) * (j + 1) / n for j in range(n)]
        L += ["    sync_times = '%s'" % " ".join("%r" % t for t in times), "    sync_only = true"]
    L += ["  []", "[]"]
    (d / "case.i").write_text("\n".join(L) + "\n")
    (d / "scenario.json").write_text(json.dumps(sc))
    (d / "probes.json").write_text(json.dumps({"probes": probes, "elastic": elastic}))
    return d


def read_csv(d):
    d = Path(d)
    f = d / "case_csv.csv"
    if not f.exists():
        return None
    meta = json.loads((d / "probes.json").read_text())
    rows = list(csv.DictReader(open(f)))
    series = []
    for r in rows:
        t = float(r["time"])
        ps = []
        for i, p in enumerate(meta["probes"]):
            g = lambda v: float(r["p%d_%s" % (i, v)])
            o = {"name": p["name"], "temperature_k": g("T")}
            if meta["elastic"]:
                o["displacement_m"] = [g("disp_x"), g("disp_y"), g("disp_z")]
                o["von_mises_pa"] = g("vonmises_stress")
                o["principal_pa"] = [g("max_principal_stress"), None, g("min_principal_stress")]
                o["stress_pa"] = [g("stress_xx"), g("stress_yy"), g("stress_zz"), g("stress_xy"), g("stress_xz"), g("stress_yz")]
            ps.append(o)
        series.append({"t_s": t, "probes": ps})
    series = [s for s in series if s["t_s"] > 0] or series
    return {"engine": "moose", "probes": series[-1]["probes"], "series": series}


def run(d):
    d = Path(d).resolve()
    exe = shutil.which("combined-opt")
    if not exe:
        return {"ok": False, "error": {"code": "UNAVAILABLE", "message": "MOOSE's combined-opt is not on this machine's PATH",
                                       "hint": "MOOSE runs on the Surface node: python3 tools/engines/moose.py remote SCENARIO DIR"}}
    t0 = time.time()
    sc = json.loads((d / "scenario.json").read_text())
    n = int(sc.get("processors", 4))
    mpi = shutil.which("mpiexec")
    cmd = ([mpi, "-n", str(n)] if mpi and n > 1 else []) + [exe, "-i", "case.i", "--color", "off"]
    r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=4 * 3600)
    (d / "run.log").write_text(r.stdout + r.stderr)
    rec = read_csv(d)
    if r.returncode or rec is None:
        tail = "\n".join(l for l in (r.stdout + r.stderr).splitlines()[-40:])
        rec = {"ok": False, "error": {"code": "ENGINE_FAILED", "message": "MOOSE stopped (exit %d)" % r.returncode, "hint": tail[-2500:]}}
    else:
        rec["ok"] = True
        m = re.search(r"MOOSE Version:\s*(.+)", r.stdout)
        rec["version"] = ("MOOSE " + m.group(1).strip()) if m else None
        rec["converged"] = "Solve Converged" in r.stdout and "Solve Did NOT Converge" not in r.stdout
    rec["wall_s"] = time.time() - t0
    (d / "record.json").write_text(json.dumps(rec))
    return rec


def remote(scenario, d, node="surface", poll=10, timeout=3600):
    d = Path(d).resolve()
    try:
        write_input(scenario, d)
    except (Unsupported, KeyError, TypeError) as ex:
        return {"ok": False, "error": {"code": "UNSUPPORTED" if isinstance(ex, Unsupported) else "INVALID_ARGUMENT", "message": str(ex),
                                       "hint": "the physics kernel itself (lab_run) takes the whole scenario"}}
    remote_py = HERE.parent / "remote.py"
    tag = "moose-%s-%d" % (d.name[:20], int(time.time()))
    dest = "/home/node/.openphysicsai/g26/moose/" + tag
    sh = lambda *a: subprocess.run(["python3", str(remote_py)] + list(a), capture_output=True, text=True)
    files = [str(HERE / "moose.py")] + [str(d / f) for f in ("case.i", "mesh.msh", "probes.json", "scenario.json")]
    r = sh("put", node, *files, "--to", dest)
    if r.returncode:
        return {"ok": False, "error": {"code": "UNAVAILABLE", "message": "cannot reach %s: %s" % (node, (r.stderr or r.stdout)[-400:])}}
    cmd = ("export MAMBA_ROOT_PREFIX=$HOME/.openphysicsai/engines/mamba; cd %s && "
           "$HOME/.openphysicsai/engines/bin/micromamba run -n moose python3 moose.py run ." % dest)
    r = sh("run", node, "--name", tag[:40], "--", cmd)
    job = next((l.split("started ")[1].strip() for l in r.stdout.splitlines() if "started " in l), None)
    if not job:
        return {"ok": False, "error": {"code": "ENGINE_FAILED", "message": "the job did not start: " + (r.stderr or r.stdout)[-400:]}}
    t0 = time.time()
    while time.time() - t0 < timeout:
        if "state: done" in sh("log", node, job, "--lines", "1").stdout:
            break
        time.sleep(poll)
    sh("fetch", node, job, dest + "/record.json", dest + "/run.log")
    sys.path.insert(0, str(HERE.parent))
    import remote
    got = remote.fetch_dir(node, job)  # in this checkout's lane, if it has one
    if not (got / "record.json").exists():
        return {"ok": False, "error": {"code": "ENGINE_FAILED", "message": "no record from %s" % node, "hint": sh("log", node, job, "--lines", "30").stdout[-1500:]}}
    for f in ("record.json", "run.log"):
        if (got / f).exists():
            shutil.copy(got / f, d / f)
    rec = json.loads((d / "record.json").read_text())
    rec.update(node=node, job=job, folder=dest, input=str(d / "case.i"))
    return rec


def main():
    a = sys.argv[1:]
    if a[:1] == ["input"] and len(a) == 3:
        print(write_input(json.loads(Path(a[1]).read_text()), a[2]))
    elif a[:1] == ["run"] and len(a) == 2:
        print(json.dumps(run(a[1])))
    elif a[:1] == ["remote"] and len(a) >= 3:
        node = a[a.index("--node") + 1] if "--node" in a else "surface"
        print(json.dumps(remote(json.loads(Path(a[1]).read_text()), a[2], node)))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
