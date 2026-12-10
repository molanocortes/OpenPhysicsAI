#!/usr/bin/env python3
"""additivefoam.py - AdditiveFOAM 2.0.0 (ORNL, GPL-3.0, on OpenFOAM-14) as an engine of OpenPhysicsAI (GOALS.md G26
step 6): a single laser track on a plate, written as an AdditiveFOAM case from a typed request, run unmodified as a
separate program on the node where it is built, the melt pool's width and depth read back.

    python3 tools/engines/additivefoam.py case REQUEST.json DIR
    python3 tools/engines/additivefoam.py remote REQUEST.json DIR [--node surface]    write, send, start (detached)
    python3 tools/engines/additivefoam.py collect DIR                                  fetch and read a finished run

A request (SI units):
  {"alloy": {"name", "density_kg_m3", "solidus_k", "liquidus_k", "latent_heat_j_kg",
             "conductivity_solid_w_mk": [a0, a1, a2], "specific_heat_solid_j_kgk": [b0, b1, b2],     polynomials in T (K)
             "conductivity_liquid_w_mk": [...], "specific_heat_liquid_j_kgk": [...],
             "viscosity_pa_s", "expansion_per_k", "dendrite_arm_spacing_m", "emissivity", "surface_tension_slope_n_mk",
             "source": "where every value comes from", "assumed": [the keys no source gives]},
   "laser": {"power_w", "speed_m_s", "d4sigma_m", "absorption", "depth_m", "shape_exponent": 2},
   "plate": {"temperature_k", "top_h_w_m2k"},
   "track_m": length, "domain_m": [[x0, y0, z0], [x1, y1, 0]], "cell_m": base size, "refine": 0 | 1,
   "processors": n, "max_thermo_number": 1}   AdditiveFOAM's limit on a step's temperature change over the freezing range
The pool is measured by AdditiveFOAM's own meltPoolDimensions at the liquidus: the bounding box of the liquidus
isosurface at each output time; on a quasi-steady track its width and depth are those of the region the track melts
in a cross-section. The record gives them over the track's second half, their mean and their spread.
"""
import json, math, shutil, subprocess, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
HEAD = "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n"


def need(d, k, what):
    if k not in d:
        raise ValueError("%s: %s is missing" % (what, k))
    return d[k]


def w(d, rel, cls, obj, body):
    p = Path(d) / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("// written by tools/engines/additivefoam.py (OpenPhysicsAI, GOALS.md G26 step 6)\n" + HEAD % (cls, obj) + body)


def poly(v):
    v = list(v) + [0.0] * (3 - len(v))
    return "(%r %r %r)" % tuple(float(x) for x in v[:3])


def write_case(req, d):
    d = Path(d)
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    a, las, pl = need(req, "alloy", "request"), need(req, "laser", "request"), need(req, "plate", "request")
    L = float(need(req, "track_m", "request"))
    (x0, y0, z0), (x1, y1, z1) = need(req, "domain_m", "request")
    h = float(need(req, "cell_m", "request"))
    n = [max(1, round((x1 - x0) / h)), max(1, round((y1 - y0) / h)), max(1, round((z1 - z0) / h))]
    nproc = int(req.get("processors", 1))
    T0 = float(need(pl, "temperature_k", "plate"))
    # the material, inline
    mat = ("solid\n{\n    kappa   %s;\n    Cp      %s;\n}\nliquid\n{\n    kappa   %s;\n    Cp      %s;\n}\npowder\n{\n    kappa   %s;\n    Cp      %s;\n}\n"
           "rho     [1 -3 0 0 0 0 0]    %r;\nmu      [1 -1 -1  0 0 0 0]  %r;\nbeta    [0 0 0 -1 0 0 0]    %r;\nDAS     [0 1 0 0 0 0 0]     %r;\n"
           "Lf      [0  2 -2  0 0 0 0]  %r;\nemissivity  %r;\ndSigmadT    %r;\nthermoPath\n(\n    (%r 1)\n    (%r 0)\n);\n"
           % (poly(need(a, "conductivity_solid_w_mk", "alloy")), poly(need(a, "specific_heat_solid_j_kgk", "alloy")),
              poly(need(a, "conductivity_liquid_w_mk", "alloy")), poly(need(a, "specific_heat_liquid_j_kgk", "alloy")),
              poly(a.get("conductivity_powder_w_mk", a["conductivity_solid_w_mk"])), poly(a.get("specific_heat_powder_j_kgk", a["specific_heat_solid_j_kgk"])),
              float(need(a, "density_kg_m3", "alloy")), float(need(a, "viscosity_pa_s", "alloy")), float(need(a, "expansion_per_k", "alloy")),
              float(need(a, "dendrite_arm_spacing_m", "alloy")), float(need(a, "latent_heat_j_kg", "alloy")), float(need(a, "emissivity", "alloy")),
              float(need(a, "surface_tension_slope_n_mk", "alloy")), float(need(a, "solidus_k", "alloy")), float(need(a, "liquidus_k", "alloy"))))
    w(d, "constant/transportProperties", "dictionary", "transportProperties", mat)
    w(d, "constant/g", "uniformDimensionedVectorField", "g", "dimensions      [0 1 -2 0 0 0 0];\nvalue           (0 0 -9.81);\n")
    P, v = float(need(las, "power_w", "laser")), float(need(las, "speed_m_s", "laser"))
    r = float(need(las, "d4sigma_m", "laser")) / 2
    hs = ("sources\n{\n    beam\n    {\n        path            scanPath;\n        widthReference  D4Sigma;\n        absorption\n        {\n"
          "            model       constant;\n            eta         %r;\n        }\n        heatSource\n        {\n            model       superGaussian;\n"
          "            radius      (%r %r);\n            definition  secondMoment;\n            depth       %r;\n            k           %r;\n"
          "            nPoints     (10 10 10);\n        }\n    }\n}\nrefinement\n{\n    model none;\n    refinementTemperature 1000;\n    buffers\n    {\n"
          "        beam (%r %r %r);\n    }\n    targetCellsPerProc 5000;\n    nBufferVolumes 4;\n    maxSearchIter 10;\n    timeTolerance 1e-4;\n}\n"
          % (float(need(las, "absorption", "laser")), r, r, float(need(las, "depth_m", "laser")), float(las.get("shape_exponent", 2.0)), r, r, 100e-6))
    w(d, "constant/heatSourceDict", "dictionary", "heatSourceDict", hs)
    (d / "constant/scanPath").write_text("Mode    X       Y       Z   Power   Param\n1       0.000   0.000   0   0       0\n0       %r   0.000   0   %r   %r\n" % (L, P, v))
    refine = int(req.get("refine", 0))
    if refine:
        w(d, "constant/dynamicMeshDict", "dictionary", "dynamicMeshDict",
          "topoChanger\n{\n    type refiner;\n    libs (\"libfvMeshTopoChangers.so\");\n    refineInterval 1;\n    field refinementField;\n"
          "    lowerRefineLevel 0.1;\n    upperRefineLevel 10.0;\n    nBufferLayers 5;\n    maxRefinement %d;\n    maxCells 40000000;\n    dumpLevel true;\n}\n" % refine)
    else:
        w(d, "constant/dynamicMeshDict", "dictionary", "dynamicMeshDict", "mover\n{\n    type none;\n}\n")
    bm = ("vertices\n(\n    (%r %r %r)\n    (%r %r %r)\n    (%r %r %r)\n    (%r %r %r)\n    (%r %r %r)\n    (%r %r %r)\n    (%r %r %r)\n    (%r %r %r)\n);\n"
          % (x0, y0, z0, x1, y0, z0, x1, y1, z0, x0, y1, z0, x0, y0, z1, x1, y0, z1, x1, y1, z1, x0, y1, z1)
          + "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1)\n);\nedges\n(\n);\nboundary\n(\n" % tuple(n)
          + "    bottom\n    {\n        type wall;\n        faces ((0 3 2 1));\n    }\n    top\n    {\n        type wall;\n        faces ((4 5 6 7));\n    }\n"
          + "    sides\n    {\n        type wall;\n        faces ((0 4 7 3) (2 6 5 1) (1 5 4 0) (3 7 6 2));\n    }\n);\n")
    w(d, "system/blockMeshDict", "dictionary", "blockMeshDict", bm)
    hT = float(pl.get("top_h_w_m2k", 0.0))
    w(d, "0/T", "volScalarField", "T", "dimensions [0 0 0 1 0 0 0];\ninternalField uniform %r;\nboundaryField\n{\n"
      "    bottom { type zeroGradient; value uniform %r; }\n    top { type mixedTemperature; h %r; Tinf uniform %r; value uniform %r; }\n"
      "    sides { type zeroGradient; value uniform %r; }\n}\n" % (T0, T0, hT, T0, T0, T0))
    w(d, "0/U", "volVectorField", "U", "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
      "    bottom { type noSlip; }\n    top { type marangoni; value uniform (0 0 0); }\n    sides { type noSlip; }\n}\n")
    w(d, "0/alpha.solid", "volScalarField", "alpha.solid", "dimensions [0 0 0 0 0 0 0];\ninternalField uniform 1;\nboundaryField\n{\n"
      "    bottom { type zeroGradient; }\n    top { type zeroGradient; }\n    sides { type zeroGradient; }\n}\n")
    w(d, "0/p_rgh", "volScalarField", "p_rgh", "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
      "    bottom { type fixedFluxPressure; rho rhok; value uniform 0; }\n    top { type fixedFluxPressure; rho rhok; value uniform 0; }\n"
      "    sides { type fixedFluxPressure; rho rhok; value uniform 0; }\n}\n")
    end = L / v
    ctl = ("application additiveFoam;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime %r;\ndeltaT 1e-07;\nwriteControl adjustableRunTime;\n"
           "writeInterval %r;\npurgeWrite 2;\nwriteFormat binary;\nwritePrecision 8;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 8;\n"
           "runTimeModifiable no;\nadjustTimeStep yes;\nmaxCo 0.5;\nmaxDi 1;\nmaxAlphaCo %r;\nfunctions\n{\n    meltPoolDimensions\n    {\n"
           "        libs (\"libadditiveFoamFunctionObjects.so\");\n        type meltPoolDimensions;\n        enabled true;\n        scanPathAngle 0.0;\n"
           "        isoValues (%r);\n        executeControl adjustableRunTime;\n        executeInterval %r;\n        writeControl adjustableRunTime;\n        writeInterval %r;\n    }\n}\n"
           % (end, end / 4, float(req.get("max_thermo_number", 1.0)), float(a["liquidus_k"]), end / 200, end / 200))
    ex = req.get("exaca")
    if ex:  # AdditiveFOAM's own ExaCA function object: the temperature history of a box, for ExaCA (G3)
        (bx0, by0, bz0), (bx1, by1, bz1) = ex["box_m"]
        ctl = ctl.rstrip().rstrip("}") + ("    ExaCA\n    {\n        libs (\"libadditiveFoamFunctionObjects.so\");\n        type ExaCA;\n        enabled true;\n"
                                          "        box (%r %r %r) (%r %r %r);\n        dx %r;\n    }\n}\n" % (bx0, by0, bz0, bx1, by1, bz1, float(ex["dx_m"])))
    w(d, "system/controlDict", "dictionary", "controlDict", ctl)
    w(d, "system/fvSchemes", "dictionary", "fvSchemes", "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
      "divSchemes { default Gauss upwind; }\nlaplacianSchemes { default Gauss linear corrected; laplacian(kappa,T) Gauss harmonic corrected; }\n"
      "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n")
    w(d, "system/fvSolution", "dictionary", "fvSolution",
      "solvers\n{\n    \"pcorr.*\" { solver PCG; preconditioner DIC; tolerance 1e-2; relTol 0; }\n"
      "    p_rgh { solver GAMG; tolerance 1e-06; relTol 0.01; smoother DIC; }\n    p_rghFinal { $p_rgh; relTol 0; }\n"
      "    \"T.*\" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; minIter 1; maxIter 20; }\n}\n"
      "PIMPLE\n{\n    momentumPredictor no;\n    nOuterCorrectors 0;\n    nCorrectors 1;\n    nNonOrthogonalCorrectors 0;\n    pRefCell 0;\n    pRefValue 0;\n"
      "    nThermoCorrectors 20;\n    thermoTolerance 1e-8;\n    explicitSolve true;\n}\nrelaxationFactors { equations { \".*\" 1; } }\n")
    if nproc > 1:
        w(d, "system/decomposeParDict", "dictionary", "decomposeParDict",
          "numberOfSubdomains %d;\ndecomposer hierarchical;\ndistributor hierarchical;\nhierarchicalCoeffs\n{\n    n (%d 1 1);\n    order xyz;\n}\n" % (nproc, nproc))
    run = "set -e\nblockMesh > log.blockMesh 2>&1\n"
    run += ("decomposePar > log.decomposePar 2>&1\nmpirun -np %d additiveFoam -parallel > log.additiveFoam 2>&1\n" % nproc) if nproc > 1 else "additiveFoam > log.additiveFoam 2>&1\n"
    if ex:
        exj = {"SimulationType": "FromFile", "MaterialFileName": "$ENG/ExaCA/examples/Materials/Inconel625.json",
               "GrainOrientationFile": "$ENG/ExaCA/examples/Substrate/GrainOrientationVectors.csv", "RandomSeed": 0,
               "Domain": {"CellSize": float(ex["dx_m"]) * 1e6, "TimeStep": float(ex.get("time_step_us", 0.125)), "NumberOfLayers": 1, "LayerOffset": 0},
               "Nucleation": {"Density": 100, "MeanUndercooling": 5, "StDev": 0.5},
               "TemperatureData": {"LayerwiseTempRead": False, "TemperatureFiles": ["./ExaCA/time-temperature.csv"]},
               "Substrate": {"MeanBaseplateGrainSize": 8.3, "MeanPowderGrainSize": 2.5},
               "Printing": {"PathToOutput": "./ExaCA/", "OutputFile": "Output", "PrintBinary": False, "PrintExaConstitSize": 0,
                            "Interlayer": {"Fields": ["GrainID", "LayerID", "GrainMisorientation", "SolidificationEventCounter"], "Layers": [0]}}}
        (d / "exaca_input.json").write_text(json.dumps(exj, indent=1))
        shutil.copy(HERE / "node" / "exaca_grains.py", d / "exaca_grains.py")
        run += ("reconstructExaCAData > log.reconstructExaCAData 2>&1\n"
                "ENG=$HOME/.openphysicsai/engines; sed \"s#\\$ENG#$ENG#g\" exaca_input.json > ExaCA/input.json\n"
                "( eval \"$($ENG/bin/micromamba shell hook -s bash)\"; micromamba activate exaca; OMP_NUM_THREADS=4 mpirun -np 1 $ENG/ExaCA/install/bin/ExaCA ExaCA/input.json > log.ExaCA 2>&1 )\n"
                "python3 exaca_grains.py ExaCA/Output.vtk exaca_grains.json > log.grains 2>&1\n")
    (d / "Allrun").write_text(run)
    (d / "request.json").write_text(json.dumps(req))
    return d


ENV = ("%s" % "export PRTE_MCA_hwloc_default_use_hwthread_cpus=1 PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe OMPI_MCA_rmaps_base_oversubscribe=1; "  # Open MPI counts hardware threads, not cores
       "export MAMBA_ROOT_PREFIX=$HOME/.openphysicsai/engines/mamba; eval \"$($HOME/.openphysicsai/engines/bin/micromamba shell hook -s bash)\"; "
       "micromamba activate of14; export LD_LIBRARY_PATH=$CONDA_PREFIX/lib:${LD_LIBRARY_PATH:-}; set +u; "
       "source $HOME/.openphysicsai/engines/OpenFOAM/OpenFOAM-14/etc/bashrc WM_MPLIB=SYSTEMOPENMPI WM_COMPILER=Gcc SCOTCH_TYPE=none ZOLTAN_TYPE=none METIS_TYPE=none PARMETIS_TYPE=none; "
       "source $HOME/.openphysicsai/engines/AdditiveFOAM/etc/bashrc; ")


def sh(*a):
    return subprocess.run(["python3", str(HERE.parent / "remote.py")] + list(a), capture_output=True, text=True)


def remote(req, d, node="surface"):
    d = Path(d).resolve()
    try:
        write_case(req, d)
    except (ValueError, KeyError) as ex:
        return {"ok": False, "error": {"code": "INVALID_ARGUMENT", "message": str(ex)}}
    tag = "af-%s-%d" % (d.name[:24], int(time.time()))
    dest = "/home/node/.openphysicsai/g26/additivefoam/" + tag
    r = sh("put", node, str(d), "--to", dest)
    if r.returncode:
        return {"ok": False, "error": {"code": "UNAVAILABLE", "message": (r.stderr or r.stdout)[-400:]}}
    case = dest + "/" + d.name
    r = sh("run", node, "--name", tag[:40], "--", ENV + "cd %s && nice -n 10 bash Allrun" % case)
    job = next((l.split("started ")[1].strip() for l in r.stdout.splitlines() if "started " in l), None)
    if not job:
        return {"ok": False, "error": {"code": "ENGINE_FAILED", "message": (r.stderr or r.stdout)[-400:]}}
    rec = {"ok": True, "node": node, "job": job, "folder": case}
    (d / "job.json").write_text(json.dumps(rec))
    return rec


def collect(d):
    d = Path(d)
    j = json.loads((d / "job.json").read_text())
    st = sh("log", j["node"], j["job"], "--lines", "3").stdout
    if "state: done" not in st:
        return {"ok": True, "state": "running", **j}
    sh("fetch", j["node"], j["job"], j["folder"] + "/postProcessing", j["folder"] + "/log.additiveFoam", j["folder"] + "/log.blockMesh",
       j["folder"] + "/exaca_grains.json", j["folder"] + "/log.ExaCA")
    sys.path.insert(0, str(HERE.parent))
    import remote
    got = remote.fetch_dir(j["node"], j["job"])  # in this checkout's lane, if it has one
    for p in (got.iterdir() if got.exists() else []):
        dst = d / p.name
        if dst.exists():
            shutil.rmtree(dst) if dst.is_dir() else dst.unlink()
        shutil.move(str(p), str(dst))
    return read(d, j)


def read(d, j=None):
    d = Path(d)
    req = json.loads((d / "request.json").read_text())
    rec = {"engine": "additivefoam", "version": "AdditiveFOAM 2.0.0 on OpenFOAM-14", "state": "done"}
    if j:
        rec.update(j)
    logf = d / "log.additiveFoam"
    tail = logf.read_text(errors="replace")[-1500:] if logf.exists() else ""
    rec["log_tail"] = tail if ("FOAM FATAL" in tail or "Error" in tail) else "ok"
    fs = sorted((d / "postProcessing").glob("meltPoolDimensions/**/*.csv"))  # with or without a time folder
    if not fs:
        rec.update(ok=False, error={"code": "ENGINE_FAILED", "message": "no meltPoolDimensions output", "hint": tail})
        return rec
    rows = []
    for line in fs[-1].read_text().splitlines()[1:]:
        p = line.split(",")
        if len(p) == 4:
            rows.append([float(x) for x in p])
    end = float(req["track_m"]) / float(req["laser"]["speed_m_s"])
    late = [r for r in rows if r[0] >= 0.5 * end]
    wd = [r[2] for r in late if r[2] > 0]
    dp = [r[3] for r in late if r[3] > 0]
    mean = lambda x: sum(x) / len(x) if x else None
    rec.update(ok=bool(wd), series={"time_s": [r[0] for r in rows], "length_m": [r[1] for r in rows], "width_m": [r[2] for r in rows], "depth_m": [r[3] for r in rows]},
               width_m=mean(wd), depth_m=mean(dp), width_spread_m=(max(wd) - min(wd)) if wd else None, depth_spread_m=(max(dp) - min(dp)) if dp else None,
               measured_over="the track's second half, the liquidus isosurface's bounding box (AdditiveFOAM's meltPoolDimensions)")
    if (d / "exaca_grains.json").exists():
        rec["exaca_grains"] = json.loads((d / "exaca_grains.json").read_text())
    return rec


def main():
    a = sys.argv[1:]
    if a[:1] == ["case"] and len(a) == 3:
        print(write_case(json.loads(Path(a[1]).read_text()), a[2]))
    elif a[:1] == ["remote"] and len(a) >= 3:
        node = a[a.index("--node") + 1] if "--node" in a else "surface"
        print(json.dumps(remote(json.loads(Path(a[1]).read_text()), a[2], node)))
    elif a[:1] == ["collect"] and len(a) == 2:
        print(json.dumps(collect(a[1])))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
