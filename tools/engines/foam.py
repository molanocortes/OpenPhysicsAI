#!/usr/bin/env python3
"""foam.py - OpenFOAM-14 as an engine of OpenPhysicsAI (GOALS.md G26 step 3): a typed flow request in, an OpenFOAM case
written from it, OpenFOAM run unmodified as a separate program (GPL-3) on the node where it is built, the forces,
coefficients, probes and wall shear read back into one JSON record.

    python3 tools/engines/foam.py case REQUEST.json DIR          write the OpenFOAM case into DIR
    python3 tools/engines/foam.py remote REQUEST.json DIR [--node surface] [--wait S]   write, send, run, fetch, read
    python3 tools/engines/foam.py read DIR                       read a finished case's results

A request (SI units, each key carrying its unit):

  {"geometry": {"benchmark": "schaefer_turek" | "backward_step"}
             | {"stl": PATH, "units": "mm", "tunnel_m": [[x0, y0, z0], [x1, y1, z1]], "floor": "wall" | "moving" | "slip",
                "cell_m": base cell, "surface_levels": [min, max], "reference_area_m2", "reference_length_m"},
   "fluid": {"density_kg_m3", "kinematic_viscosity_m2_s"},
   "inlet": {"velocity_m_s", "turbulence_intensity", "length_scale_m"},    (mean velocity; a channel's profile is parabolic)
   "model": "laminar" | "k_omega_sst",
   "time": {"steady": true, "iterations": N} | {"end_s", "step_s", "write_s"},
   "processors": n}

  Axisymmetric cold-gas nozzle (shockFluid, OpenFOAM-14's density-based compressible solver; see nozzle_case):
  {"geometry": {"benchmark": "cold_gas_nozzle", "throat_diameter_m", "area_ratio", "convergent_half_angle_deg",
                "divergent_half_angle_deg", "throat_curvature_ratio", "chamber_diameter_m", "chamber_length_m",
                "ambient_length_exit_radii", "ambient_radius_exit_radii", "wedge_angle_deg",
                "mesh": {"radial_cells", "axial_cell_m", "ambient_axial_cells", "ambient_radial_cells", "ambient_radial_grading"}},
   "gas": {"molecular_weight_kg_kmol", "gamma"}, "reservoir": {"total_pressure_Pa", "total_temperature_K"},
   "ambient": {"pressure_Pa", "temperature_K"}, "time": {"end_s", "write_s"}, "viscous": false, "processors": n,
   "initial": "ambient" (the default: the whole domain at the ambient state, the reservoir switched on at time 0) |
              "reservoir_in_nozzle" (chamber and nozzle, up to the exit plane, start at rest at the reservoir's state, the
              room beyond at the ambient state: a diaphragm at the exit, which does not ring the chamber as the first does)}

Every value the case needs and the request does not give is refused, not assumed; what OpenFOAM chooses itself (its
schemes, its solvers) is the case's own text, returned with the record.
"""
import json, math, re, shutil, subprocess, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
HEAD = "FoamFile\n{\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n"


def need(d, k, what):
    if k not in d:
        raise ValueError("%s: %s is missing" % (what, k))
    return d[k]


def write(d, rel, cls, obj, body):
    p = Path(d) / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("// written by tools/engines/foam.py (OpenPhysicsAI, GOALS.md G26 step 3)\n" + HEAD % (cls, obj) + body)


# ---- meshes -------------------------------------------------------------------------------------------------------

def schaefer_turek_mesh(N=48, Nr=40, nl=10, nb=24, nt=26, nd=150, dz=0.01):
    """Schaefer and Turek's channel, 2.2 x 0.41 m, cylinder of diameter 0.1 at (0.2, 0.2), an O-grid around it"""
    cx, cy, r = 0.2, 0.2, 0.05
    c = lambda deg: (cx + r * math.cos(math.radians(deg)), cy + r * math.sin(math.radians(deg)))
    V = [(0, 0), (0.1, 0), (0.3, 0), (2.2, 0), (0, 0.1), (0.1, 0.1), (0.3, 0.1), (2.2, 0.1), (0, 0.3), (0.1, 0.3), (0.3, 0.3), (2.2, 0.3),
         (0, 0.41), (0.1, 0.41), (0.3, 0.41), (2.2, 0.41), c(225), c(315), c(45), c(135)]
    n = len(V)
    verts = "\n".join("    (%.12g %.12g 0)" % v for v in V) + "\n" + "\n".join("    (%.12g %.12g %g)" % (v[0], v[1], dz) for v in V)
    g = 0.15  # radial cells shrink toward the cylinder: the last (at the wall) 0.15 times the first
    gd = 6.0  # downstream cells grow
    blk = [((0, 1, 5, 4), (nl, nb), "1 1 1"), ((1, 2, 6, 5), (N, nb), "1 1 1"), ((2, 3, 7, 6), (nd, nb), "%g 1 1" % gd),
           ((4, 5, 9, 8), (nl, N), "1 1 1"), ((6, 7, 11, 10), (nd, N), "%g 1 1" % gd),
           ((5, 6, 17, 16), (N, Nr), "1 %g 1" % g), ((6, 10, 18, 17), (N, Nr), "1 %g 1" % g), ((10, 9, 19, 18), (N, Nr), "1 %g 1" % g), ((9, 5, 16, 19), (N, Nr), "1 %g 1" % g),
           ((8, 9, 13, 12), (nl, nt), "1 1 1"), ((9, 10, 14, 13), (N, nt), "1 1 1"), ((10, 11, 15, 14), (nd, nt), "%g 1 1" % gd)]
    blocks = "\n".join("    hex (%s) (%d %d 1) simpleGrading (%s)" % (" ".join(str(i) for i in list(q) + [k + n for k in q]), a, b, gr) for q, (a, b), gr in blk)
    arcs = [(16, 17, 270), (17, 18, 0), (18, 19, 90), (19, 16, 180)]
    edges = "\n".join("    arc %d %d (%.12g %.12g %g)" % (a + o, b + o, *c(deg), z) for a, b, deg in arcs for o, z in ((0, 0), (n, dz)))
    f = lambda a, b: "(%d %d %d %d)" % (a, b, b + n, a + n)
    patches = {"inlet": ("patch", [f(4, 0), f(8, 4), f(12, 8)]), "outlet": ("patch", [f(3, 7), f(7, 11), f(11, 15)]),
               "walls": ("wall", [f(0, 1), f(1, 2), f(2, 3), f(13, 12), f(14, 13), f(15, 14)]),
               "cylinder": ("wall", [f(17, 16), f(18, 17), f(19, 18), f(16, 19)]),
               "frontAndBack": ("empty", ["(%s)" % " ".join(str(i) for i in reversed(q)) for q, _, _ in blk] + ["(%s)" % " ".join(str(i + n) for i in q) for q, _, _ in blk])}
    return blockmesh(verts, blocks, edges, patches), {"Aref": 0.1 * dz, "lRef": 0.1, "H": 0.41, "dz": dz}


def backward_step_mesh(H=0.0127, xu=110.0, xd=50.0, top=9.0, nu_=140, nd=220, nc=120, ns=70, r_wall=600.0, dz=None):
    """Driver and Seegmiller's step (NASA's turbulence modelling resource 2DBFS): step height H, the upper wall at 9 H,
    the upstream lower wall at H; the inflow at -110 H, the outflow at 50 H; cells crowd to every wall"""
    dz = dz or H
    P = lambda x, y: (x * H, y * H)
    V = [P(-xu, 1), P(0, 1), P(0, top), P(-xu, top), P(0, 0), P(xd, 0), P(xd, 1), P(xd, top)]
    n = len(V)
    verts = "\n".join("    (%.12g %.12g 0)" % v for v in V) + "\n" + "\n".join("    (%.12g %.12g %g)" % (v[0], v[1], dz) for v in V)
    yc = "((0.5 0.5 %g) (0.5 0.5 %g))" % (r_wall, 1 / r_wall)  # the channel's height: crowded at both walls
    ys = "((0.5 0.5 %g) (0.5 0.5 %g))" % (r_wall / 6, 6 / r_wall)
    blk = [((0, 1, 2, 3), (nu_, nc), "(%g %s 1)" % (1 / 40.0, yc)), ((1, 6, 7, 2), (nd, nc), "(%g %s 1)" % (30.0, yc)), ((4, 5, 6, 1), (nd, ns), "(%g %s 1)" % (30.0, ys))]
    blocks = "\n".join("    hex (%s) (%d %d 1) edgeGrading %s" % (" ".join(str(i) for i in list(q) + [k + n for k in q]), a, b, grade_edges(gr)) for q, (a, b), gr in blk)
    f = lambda a, b: "(%d %d %d %d)" % (a, b, b + n, a + n)
    patches = {"inlet": ("patch", [f(3, 0)]), "outlet": ("patch", [f(5, 6), f(6, 7)]),
               "lowerWall": ("wall", [f(4, 5)]), "upstreamWall": ("wall", [f(0, 1)]), "stepFace": ("wall", [f(1, 4)]),
               "upperWall": ("wall", [f(2, 3), f(7, 2)]),
               "frontAndBack": ("empty", ["(%s)" % " ".join(str(i) for i in reversed(q)) for q, _, _ in blk] + ["(%s)" % " ".join(str(i + n) for i in q) for q, _, _ in blk])}
    return blockmesh(verts, blocks, "", patches), {"H": H, "dz": dz}


def grade_edges(gr):
    """a simpleGrading triple '(gx gy gz)', any of them multi-graded, as the twelve edges of edgeGrading"""
    s = gr.strip()[1:-1]
    parts, depth, cur = [], 0, ""
    for ch in s:
        if ch == "(":
            depth += 1
        if ch == ")":
            depth -= 1
        if ch == " " and depth == 0:
            if cur:
                parts.append(cur)
            cur = ""
        else:
            cur += ch
    if cur:
        parts.append(cur)
    gx, gy, gz = parts
    return "(%s)" % " ".join([gx] * 4 + [gy] * 4 + [gz] * 4)


def blockmesh(verts, blocks, edges, patches):
    b = "convertToMeters 1;\nvertices\n(\n%s\n);\nblocks\n(\n%s\n);\nedges\n(\n%s\n);\nboundary\n(\n" % (verts, blocks, edges)
    for name, (kind, faces) in patches.items():
        b += "    %s\n    {\n        type %s;\n        faces\n        (\n%s\n        );\n    }\n" % (name, kind, "\n".join("            " + x for x in faces))
    return b + ");\n"


def body_mesh(g, d):
    """an STL in a tunnel box: blockMesh's background cells, then snappyHexMesh to the surface with layers"""
    parts = g.get("parts") or [{"name": "body", "stl": need(g, "stl", "geometry")}]
    units = need(g, "units", "geometry")
    sc = {"m": 1.0, "mm": 1e-3, "cm": 1e-2}[units]
    (Path(d) / "constant/geometry").mkdir(parents=True, exist_ok=True)
    for p in parts:
        shutil.copy(Path(p["stl"]), Path(d) / "constant/geometry" / (p["name"] + ".stl"))
    (x0, y0, z0), (x1, y1, z1) = need(g, "tunnel_m", "geometry")
    h = float(need(g, "cell_m", "geometry"))
    nx, ny, nz = (max(1, round((b - a) / h)) for a, b in ((x0, x1), (y0, y1), (z0, z1)))
    verts = "\n".join("    (%.12g %.12g %.12g)" % p for p in [(x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0), (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)])
    floor_kind = "wall" if g.get("floor", "wall") in ("wall", "moving") else "patch"
    patches = {"inlet": ("patch", ["(0 4 7 3)"]), "outlet": ("patch", ["(1 2 6 5)"]), "floor": (floor_kind, ["(0 3 2 1)"]),
               "sides": ("patch", ["(0 1 5 4)", "(3 7 6 2)", "(4 5 6 7)"])}
    lo, hi = g.get("surface_levels", [4, 5])
    inside = g.get("point_inside_m") or [x0 + 0.05 * (x1 - x0), 0.5 * (y0 + y1), z0 + 0.8 * (z1 - z0)]
    snappy = """castellatedMesh true;
snap            true;
addLayers       true;
geometry
{
%s
}
castellatedMeshControls
{
    maxLocalCells 4000000; maxGlobalCells 12000000; minRefinementCells 10; maxLoadUnbalance 0.10; nCellsBetweenLevels 3;
    features ();
    refinementSurfaces { %s }
    resolveFeatureAngle 30;
    refinementRegions {}
    insidePoint (%r %r %r);
    allowFreeStandingZoneFaces true;
}
snapControls { nSmoothPatch 3; tolerance 2.0; nSolveIter 50; nRelaxIter 5; nFeatureSnapIter 10; implicitFeatureSnap true; explicitFeatureSnap false; multiRegionFeatureSnap false; }
addLayersControls
{
    relativeSizes true;
    layers { %s }
    expansionRatio 1.2; finalLayerThickness 0.5; minThickness 0.1; nGrow 0; featureAngle 60; slipFeatureAngle 30; nRelaxIter 3;
    nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10; maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3;
    minMedialAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 50;
}
meshQualityControls { #includeEtc "caseDicts/meshQualityDict" }
mergeTolerance 1e-6;
""" % ("\n".join('    %s { type triSurfaceMesh; file "%s.stl"; scale %r; }' % (p["name"], p["name"], sc) for p in parts),
       " ".join("%s { level (%d %d); patchInfo { type wall; } }" % (p["name"], lo, hi) for p in parts), *inside,
       " ".join("%s { nSurfaceLayers 3; }" % p["name"] for p in parts))
    write(d, "system/snappyHexMeshDict", "dictionary", "snappyHexMeshDict", snappy)
    return blockmesh(verts, "    hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1)" % (nx, ny, nz), "", patches), \
        {"Aref": float(need(g, "reference_area_m2", "geometry")), "lRef": float(need(g, "reference_length_m", "geometry")),
         "parts": [p["name"] for p in parts], "force_on": g.get("force_on") or [p["name"] for p in parts]}


# ---- the case -----------------------------------------------------------------------------------------------------

def write_case(req, d):
    d = Path(d)
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    g = need(req, "geometry", "request")
    if g.get("benchmark") == "cold_gas_nozzle":
        return nozzle_case(req, d)
    fl = need(req, "fluid", "request")
    inl = need(req, "inlet", "request")
    model = req.get("model", "laminar")
    if model not in ("laminar", "k_omega_sst"):
        raise ValueError("model: laminar or k_omega_sst")
    tm = need(req, "time", "request")
    steady = bool(tm.get("steady"))
    nu = float(need(fl, "kinematic_viscosity_m2_s", "fluid"))
    rho = float(need(fl, "density_kg_m3", "fluid"))
    U = float(need(inl, "velocity_m_s", "inlet"))
    bench = g.get("benchmark")
    if bench == "schaefer_turek":
        bm, ref = schaefer_turek_mesh()
        walls, body = ["walls", "cylinder"], ["cylinder"]
        Um = 1.5 * U  # the parabola's centre: 3/2 of the mean
        H = ref["H"]
        # the parabola as a table of 201 points (OpenFOAM's polynomial profile takes scalars only): linear between them,
        # 1e-5 of the centre's velocity at most
        tab = " ".join("(%r (%r 0 0))" % (y, 4 * Um * y * (H - y) / (H * H)) for y in (H * k / 200 for k in range(201)))
        inlet_U = "        type fixedProfile;\n        profile table (%s);\n        direction (0 1 0);\n        origin 0;" % tab
        empty, outlet, slip = ["frontAndBack"], ["outlet"], []
        ref.update(drag=(1, 0, 0), lift=(0, 1, 0))
    elif bench == "backward_step":
        bm, ref = backward_step_mesh()
        walls, body = ["lowerWall", "upstreamWall", "stepFace", "upperWall"], ["lowerWall"]
        inlet_U = "        type fixedValue;\n        value uniform (%r 0 0);" % U
        empty, outlet, slip = ["frontAndBack"], ["outlet"], []
        ref.update(Aref=ref["H"] * ref["dz"], lRef=ref["H"], drag=(1, 0, 0), lift=(0, 1, 0))
    elif "stl" in g or "parts" in g:
        bm, ref = body_mesh(g, d)
        floor = g.get("floor", "wall")
        walls, body = ref["parts"] + (["floor"] if floor in ("wall", "moving") else []), ref["force_on"]
        inlet_U = "        type fixedValue;\n        value uniform (%r 0 0);" % U
        empty, outlet, slip = [], ["outlet"], ["sides"] + (["floor"] if floor == "slip" else [])
        ref.update(drag=(1, 0, 0), lift=(0, 0, 1))
    else:
        raise ValueError("geometry: {benchmark: schaefer_turek | backward_step} or {stl, units, tunnel_m, cell_m, ...}")
    write(d, "system/blockMeshDict", "dictionary", "blockMeshDict", bm)
    turb = model == "k_omega_sst"
    if turb:
        I = float(need(inl, "turbulence_intensity", "inlet"))
        ell = float(need(inl, "length_scale_m", "inlet"))
        k = 1.5 * (U * I) ** 2
        om = math.sqrt(k) / (0.09 ** 0.25 * ell)
    # fields
    def field(name, cls, dim, internal, inlet, wall, out="zeroGradient", extra=None):
        b = "dimensions      [%s];\ninternalField   %s;\nboundaryField\n{\n" % (dim, internal)
        b += "    inlet\n    {\n%s\n    }\n" % inlet
        for w in walls:
            wb = wall
            if w == "floor" and g.get("floor") == "moving" and name == "U":
                wb = "        type fixedValue;\n        value uniform (%r 0 0);" % U
            b += "    %s\n    {\n%s\n    }\n" % (w, wb)
        for o in outlet:
            b += "    %s\n    {\n        type %s;%s\n    }\n" % (o, out, "\n        value uniform 0;" if out in ("fixedValue", "calculated") else "")
        for s in slip:
            b += "    %s\n    {\n        type slip;\n    }\n" % s
        for e in empty:
            b += "    %s\n    {\n        type empty;\n    }\n" % e
        write(d, "0/" + name, cls, name, b + "}\n")
    field("U", "volVectorField", "velocity", "uniform (%r 0 0)" % (0 if bench == "schaefer_turek" else U), inlet_U, "        type noSlip;")
    field("p", "volScalarField", "kinematicPressure", "uniform 0", "        type zeroGradient;", "        type zeroGradient;", out="fixedValue")
    if turb:
        field("k", "volScalarField", "turbulentKineticEnergy", "uniform %r" % k, "        type fixedValue;\n        value uniform %r;" % k,
              "        type kqRWallFunction;\n        value uniform %r;" % k)
        field("omega", "volScalarField", "turbulentOmega", "uniform %r" % om, "        type fixedValue;\n        value uniform %r;" % om,
              "        type omegaWallFunction;\n        value uniform %r;" % om)
        field("nut", "volScalarField", "kinematicViscosity", "uniform 0", "        type calculated;\n        value uniform 0;",
              "        type nutLowReWallFunction;\n        value uniform 0;" if bench == "backward_step" else "        type nutkWallFunction;\n        value uniform 0;",
              out="calculated")
    write(d, "constant/physicalProperties", "dictionary", "physicalProperties", "viscosityModel  constant;\nnu              %r;\n" % nu)
    mt = "simulationType laminar;\n" if not turb else "simulationType RAS;\nRAS\n{\n    model kOmegaSST;\n    turbulence on;\n    viscosityModel Newtonian;\n}\n"
    write(d, "constant/momentumTransport", "dictionary", "momentumTransport", mt)
    # control
    if steady:
        end, dt, wi = int(tm.get("iterations", 3000)), 1, int(tm.get("iterations", 3000))
    else:
        end, dt, wi = float(need(tm, "end_s", "time")), float(need(tm, "step_s", "time")), float(tm.get("write_s", need(tm, "end_s", "time")))
    funcs = ["#includeFunc forceCoeffsIncompressible(patches=(%s), magUInf=%r, Aref=%r, lRef=%r, CofR=(0 0 0), dragDir=(%g %g %g), liftDir=(%g %g %g), pitchAxis=(0 0 1))"
             % (" ".join(body), U, ref["Aref"], ref["lRef"], *ref["drag"], *ref["lift"])]
    if bench == "schaefer_turek":
        funcs.append("#includeFunc probes(name=probes, points=((0.1499 0.2 %r) (0.2501 0.2 %r)), p)" % (ref["dz"] / 2, ref["dz"] / 2))
    funcs.append("#includeFunc wallShearStress")
    ctl = ("solver          incompressibleFluid;\nstartFrom       startTime;\nstartTime       0;\nstopAt          endTime;\nendTime         %r;\n"
           "deltaT          %r;\nwriteControl    %s;\nwriteInterval   %r;\npurgeWrite      2;\nwriteFormat     ascii;\nwritePrecision  10;\n"
           "timeFormat      general;\ntimePrecision   8;\nrunTimeModifiable false;\n%s\nfunctions\n{\n%s\n}\n"
           % (end, dt, "timeStep" if steady else "runTime", wi, "" if steady else "adjustTimeStep no;\n", "\n".join("    " + f for f in funcs)))
    write(d, "system/controlDict", "dictionary", "controlDict", ctl)
    lin = "linearUpwind grad(U)" if not steady else "linearUpwind grad(U)"
    sch = ("ddtSchemes\n{\n    default         %s;\n}\ngradSchemes\n{\n    default         Gauss linear;\n}\n"
           "divSchemes\n{\n    default         none;\n    div(phi,U)      %sGauss %s;\n    div(phi,k)      %sGauss limitedLinear 1;\n"
           "    div(phi,omega)  %sGauss limitedLinear 1;\n    div((nuEff*dev2(T(grad(U))))) Gauss linear;\n}\n"
           "laplacianSchemes\n{\n    default         Gauss linear corrected;\n}\ninterpolationSchemes\n{\n    default         linear;\n}\n"
           "snGradSchemes\n{\n    default         corrected;\n}\nwallDist\n{\n    method meshWave;\n}\n"
           % ("steadyState" if steady else "backward", "bounded " if steady else "", lin, "bounded " if steady else "", "bounded " if steady else ""))
    write(d, "system/fvSchemes", "dictionary", "fvSchemes", sch)
    if steady:
        # steady: OpenFOAM-14's own steady settings (its cylinder tutorial): the pressure relaxed 0.3, the equations 0.7
        # (the first F1 run, with SIMPLEC's `consistent` and no pressure relaxation, diverged)
        alg = ("PIMPLE\n{\n    momentumPredictor yes;\n    nOuterCorrectors 1;\n    nCorrectors 1;\n    nNonOrthogonalCorrectors %d;\n"
               "    residualControl\n    {\n        p 1e-6;\n        U 1e-7;\n        \"(k|omega)\" 1e-7;\n    }\n}\n"
               "relaxationFactors\n{\n    fields\n    {\n        p 0.3;\n    }\n    equations\n    {\n        U 0.7;\n        \".*\" 0.7;\n    }\n}\n" % (1 if ("stl" in g or "parts" in g) else 0))
    else:
        alg = ("PIMPLE\n{\n    momentumPredictor yes;\n    nOuterCorrectors 2;\n    nCorrectors 2;\n    nNonOrthogonalCorrectors 0;\n}\n"
               "relaxationFactors\n{\n    equations\n    {\n        \".*\" 1;\n    }\n}\n")
    sol = ("solvers\n{\n    p\n    {\n        solver GAMG;\n        smoother GaussSeidel;\n        tolerance 1e-9;\n        relTol 0.01;\n    }\n"
           "    pFinal\n    {\n        $p;\n        relTol 0;\n    }\n    pcorr\n    {\n        $pFinal;\n    }\n"
           "    \"(U|k|omega)\"\n    {\n        solver smoothSolver;\n        smoother symGaussSeidel;\n        tolerance 1e-10;\n        relTol 0.05;\n    }\n"
           "    \"(U|k|omega)Final\"\n    {\n        $U;\n        relTol 0;\n    }\n}\n" + alg)
    write(d, "system/fvSolution", "dictionary", "fvSolution", sol)
    nproc = int(req.get("processors", 1))
    if nproc > 1:
        write(d, "system/decomposeParDict", "dictionary", "decomposeParDict", "numberOfSubdomains %d;\ndecomposer hierarchical;\ndistributor hierarchical;\nhierarchicalCoeffs\n{\n    n (%d 1 1);\n    order xyz;\n}\n" % (nproc, nproc))
    steps = ["blockMesh"] + (["snappyHexMesh -overwrite"] if ("stl" in g or "parts" in g) else []) + ["checkMesh"]
    run = "set -e\n" + "\n".join("%s > log.%s 2>&1" % (s, s.split()[0]) for s in steps)
    if nproc > 1:
        run += "\ndecomposePar > log.decomposePar 2>&1\nmpirun -np %d foamRun -parallel > log.foamRun 2>&1\nreconstructPar -latestTime > log.reconstructPar 2>&1" % nproc
    else:
        run += "\nfoamRun > log.foamRun 2>&1"
    run += "\nfoamPostProcess -func writeCellCentres -latestTime > log.centres 2>&1 || true\n"
    if bench == "schaefer_turek":  # the pressure on the cylinder, interpolated to its points
        run += "foamPostProcess -latestTime -func 'patchSurface(patch=cylinder, p, surfaceFormat=raw)' > log.surface 2>&1 || true\n"
    (d / "Allrun").write_text(run)
    (d / "request.json").write_text(json.dumps(req))
    (d / "reference.json").write_text(json.dumps(ref))
    return d


# ---- the cold-gas nozzle (GOALS.md G26 step 3; written and first run 2026-10-29, results in docs/engines.md) -------------

# The pass criteria, written before the first run and not amended afterwards. The reference is the closed form of the
# quasi-one-dimensional isentropic flow of a perfect gas (Anderson, Modern Compressible Flow, ch. 5): choked mass flow
# m = A* p0 sqrt(gamma / (R T0)) (2 / (gamma + 1))^((gamma + 1) / (2 (gamma - 1))) and the exit Mach number M_e from
# A_e / A* = (1 / M) [2 / (gamma + 1) (1 + (gamma - 1) / 2 M^2)]^((gamma + 1) / (2 (gamma - 1))), supersonic branch.
# The case is inviscid (slip walls, mu = 0), so the one-dimensional flow is the ideal it approaches, not the truth of a
# real nozzle: the limits below allow for what the two-dimensional flow of a conical nozzle does to it (the sonic line is
# curved, so the discharge coefficient is a little below 1; the exit flow is not uniform, so the mass-averaged Mach number
# and the thrust differ from the one-dimensional values by the divergence loss, (1 + cos(half angle)) / 2 = 0.983 for 15
# degrees). They come from nozzle theory, not from this solver's output.
NOZZLE_CRITERIA = [
    # key, text, lower limit, upper limit of the measured number
    ("N1_mass_flow_ratio", "inlet mass flow over the choked isentropic value (full revolution)", 0.985, 1.005),
    ("N2_steadiness", "(max - min) / mean of the inlet mass flow over the last quarter of the run", 0.0, 0.01),
    ("N3_exit_mach_ratio", "mass-averaged exit Mach number over the isentropic exit Mach number", 0.96, 1.04),
    ("N4_exit_mass_flow_ratio", "mass flow through the last cell layer of the nozzle over the inlet mass flow", 0.98, 1.02),
    ("N5_total_temperature_ratio", "mass-averaged exit total temperature over the reservoir's", 0.99, 1.01),
    ("N6_thrust_ratio", "thrust (momentum plus pressure at the exit plane) over the one-dimensional isentropic thrust", 0.95, 1.01),
    ("N7_reached_end", "run reached the requested end time (1 = yes)", 1.0, 1.0),
]


def isentropic_nozzle(gamma, eps, p0, T0, MW, A_throat, p_amb):
    """the closed forms above: exit Mach, choked mass flow, and the one-dimensional thrust into the ambient pressure"""
    R = 8314.462618 / MW
    k = (gamma + 1) / (2 * (gamma - 1))
    ar = lambda M: (1 / M) * (2 / (gamma + 1) * (1 + (gamma - 1) / 2 * M * M)) ** k
    lo, hi = 1.0, 50.0
    for _ in range(200):  # the supersonic branch is increasing in M
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if ar(mid) < eps else (lo, mid)
    Me = 0.5 * (lo + hi)
    mdot = A_throat * p0 * math.sqrt(gamma / (R * T0)) * (2 / (gamma + 1)) ** k
    pe = p0 * (1 + (gamma - 1) / 2 * Me * Me) ** (-gamma / (gamma - 1))
    Te = T0 / (1 + (gamma - 1) / 2 * Me * Me)
    ue = Me * math.sqrt(gamma * R * Te)
    Ae = eps * A_throat
    return {"R_J_kgK": R, "exit_mach": Me, "mass_flow_kg_s": mdot, "exit_pressure_Pa": pe, "exit_temperature_K": Te,
            "exit_velocity_m_s": ue, "thrust_N": mdot * ue + (pe - p_amb) * Ae}


def nozzle_geometry(g):
    """the stations of the wall: chamber, converging cone, circular throat arc, diverging cone, and the ambient box"""
    t = lambda k: float(need(g, k, "geometry"))
    Rt, eps = t("throat_diameter_m") / 2, t("area_ratio")
    al, be = math.radians(t("convergent_half_angle_deg")), math.radians(t("divergent_half_angle_deg"))
    rho = t("throat_curvature_ratio") * Rt  # radius of the throat arc, on both sides of the throat
    Rc, Lc = t("chamber_diameter_m") / 2, t("chamber_length_m")
    x2, r2 = -rho * math.sin(al), Rt + rho * (1 - math.cos(al))
    x3, r3 = rho * math.sin(be), Rt + rho * (1 - math.cos(be))
    Re = Rt * math.sqrt(eps)
    if not (0 < al < math.pi / 2 and 0 < be < math.pi / 2 and eps > 1 and rho > 0):
        raise ValueError("geometry: half angles in (0, 90) degrees, area_ratio > 1, throat_curvature_ratio > 0")
    if Rc <= r2:
        raise ValueError("geometry: the chamber is narrower than the start of the throat arc (%.4g m)" % (2 * r2))
    if Re <= r3:
        raise ValueError("geometry: the exit is narrower than the end of the throat arc")
    x1 = x2 - (Rc - r2) / math.tan(al)
    x4 = x3 + (Re - r3) / math.tan(be)
    Lx, Rext = t("ambient_length_exit_radii") * Re, t("ambient_radius_exit_radii") * Re
    if Rext <= Re:
        raise ValueError("geometry: ambient_radius_exit_radii must exceed 1")
    return {"Rt": Rt, "Re": Re, "Rc": Rc, "rho": rho, "al": al, "be": be, "eps": eps,
            "x": [x1 - Lc, x1, x2, x3, x4, x4 + Lx], "R": [Rc, Rc, r2, r3, Re], "Rout": Rext, "Lx": Lx,
            "arc_len": rho * (al + be)}


def nozzle_mesh(G, mesh, wedge_deg):
    """blockMesh of the axisymmetric wedge: four nozzle blocks (chamber, cone, throat arc, cone), the jet core beyond the
    exit and the ambient ring around it; the axis is the collapsed edge of each block (as OpenFOAM-14's own
    shockFluid/LadenburgJet60psi), the wall edges of the throat block are circular arcs"""
    h = math.radians(wedge_deg / 2)
    x, R, Rout = G["x"], G["R"], G["Rout"]
    m = lambda xx, r: (xx, r * math.cos(h), -r * math.sin(h))
    p = lambda xx, r: (xx, r * math.cos(h), r * math.sin(h))
    A = [(xi, 0.0, 0.0) for xi in x]  # 0..5 on the axis
    verts = A + [m(x[i], R[i]) for i in range(5)] + [p(x[i], R[i]) for i in range(5)]
    Wm, Wp = (lambda i: 6 + i), (lambda i: 11 + i)
    E5m, E5p, O4m, O4p, O5m, O5p = 16, 17, 18, 19, 20, 21
    verts += [m(x[5], R[4]), p(x[5], R[4]), m(x[4], Rout), p(x[4], Rout), m(x[5], Rout), p(x[5], Rout)]
    dx, Nr = float(need(mesh, "axial_cell_m", "mesh")), int(need(mesh, "radial_cells", "mesh"))
    nxe, nro, gro = int(need(mesh, "ambient_axial_cells", "mesh")), int(need(mesh, "ambient_radial_cells", "mesh")), float(need(mesh, "ambient_radial_grading", "mesh"))
    seg = [math.hypot(x[1] - x[0], 0.0), math.hypot(x[2] - x[1], R[1] - R[2]), G["arc_len"], math.hypot(x[4] - x[3], R[4] - R[3])]
    nx = [max(2, math.ceil(L / dx)) for L in seg]
    # hex (A_i A_i+1 Wm_i+1 Wm_i  A_i A_i+1 Wp_i+1 Wp_i): the collapsed edge on the axis, as in the tutorial
    blk = []
    for i in range(4):
        blk.append("    hex (%d %d %d %d %d %d %d %d) (%d %d 1) simpleGrading (1 1 1)" % (i, i + 1, Wm(i + 1), Wm(i), i, i + 1, Wp(i + 1), Wp(i), nx[i], Nr))
    blk.append("    hex (4 5 %d %d 4 5 %d %d) (%d %d 1) simpleGrading (1 1 1)" % (E5m, Wm(4), E5p, Wp(4), nxe, Nr))
    blk.append("    hex (%d %d %d %d %d %d %d %d) (%d %d 1) simpleGrading (1 %g 1)" % (Wm(4), E5m, O5m, O4m, Wp(4), E5p, O5p, O4p, nxe, nro, gro))
    # throat arc: the wall edges pass through the throat (0, Rt), rotated onto each side of the wedge
    ed = ["    arc %d %d (%.12g %.12g %.12g)" % (Wm(2), Wm(3), *m(0.0, G["Rt"])), "    arc %d %d (%.12g %.12g %.12g)" % (Wp(2), Wp(3), *p(0.0, G["Rt"]))]
    face = lambda *v: "(%s)" % " ".join(str(i) for i in v)
    patches = {
        "inlet": ("patch", [face(0, Wm(0), Wp(0), 0)]),
        "nozzleWall": ("wall", [face(Wm(i), Wm(i + 1), Wp(i + 1), Wp(i)) for i in range(4)]),
        "base": ("wall", [face(Wm(4), O4m, O4p, Wp(4))]),
        "freestream": ("patch", [face(O4m, O5m, O5p, O4p)]),
        "outlet": ("patch", [face(5, E5m, E5p, 5), face(E5m, O5m, O5p, E5p)]),
        "wedge1": ("wedge", [face(i, i + 1, Wm(i + 1), Wm(i)) for i in range(4)] + [face(4, 5, E5m, Wm(4)), face(Wm(4), E5m, O5m, O4m)]),
        "wedge2": ("wedge", [face(i, i + 1, Wp(i + 1), Wp(i)) for i in range(4)] + [face(4, 5, E5p, Wp(4)), face(Wp(4), E5p, O5p, O4p)]),
    }
    vs = "\n".join("    (%.12g %.12g %.12g)" % v for v in verts)
    bm = blockmesh(vs, "\n".join(blk), "\n".join(ed), patches)
    bm += "defaultPatch\n{\n    type empty;\n}\n"  # as the tutorial: anything left over (the collapsed axis faces have no area)
    return bm, {"cells_estimate": sum(n * Nr for n in nx) + nxe * Nr + nxe * nro, "axial_cells_nozzle": nx, "dr_throat_m": G["Rt"] / Nr}


def nozzle_case(req, d):
    """a cold gas from a reservoir through a conical de Laval nozzle into a quiescent ambient, axisymmetric (a wedge of
    wedge_angle_deg), inviscid, with OpenFOAM-14's shockFluid (the Kurganov central scheme, the heir of rhoCentralFoam);
    first-run checks: blockMesh and checkMesh clean, the log's Courant number below maxCo, no negative p or T"""
    d = Path(d)
    g = req["geometry"]
    gas, res, amb = need(req, "gas", "request"), need(req, "reservoir", "request"), need(req, "ambient", "request")
    tm = need(req, "time", "request")
    if req.get("viscous"):
        raise ValueError("viscous: a wall-resolved boundary-layer mesh is not written yet; the nozzle case is inviscid (viscous false)")
    MW, gam = float(need(gas, "molecular_weight_kg_kmol", "gas")), float(need(gas, "gamma", "gas"))
    p0, T0 = float(need(res, "total_pressure_Pa", "reservoir")), float(need(res, "total_temperature_K", "reservoir"))
    pa, Ta = float(need(amb, "pressure_Pa", "ambient")), float(need(amb, "temperature_K", "ambient"))
    end, wr = float(need(tm, "end_s", "time")), float(need(tm, "write_s", "time"))
    wedge_deg = float(need(g, "wedge_angle_deg", "geometry"))
    if not (0 < wedge_deg <= 10):
        raise ValueError("geometry: wedge_angle_deg in (0, 10]")
    if gam <= 1 or p0 <= pa:
        raise ValueError("gas.gamma > 1 and reservoir.total_pressure_Pa above the ambient pressure are required")
    G = nozzle_geometry(g)
    initial = req.get("initial", "ambient")
    if initial not in ("ambient", "reservoir_in_nozzle"):
        raise ValueError("initial: ambient or reservoir_in_nozzle")
    bm, meshinfo = nozzle_mesh(G, need(g, "mesh", "geometry"), wedge_deg)
    write(d, "system/blockMeshDict", "dictionary", "blockMeshDict", bm)
    Rgas = 8314.462618 / MW
    Cp = gam / (gam - 1) * Rgas
    ref = isentropic_nozzle(gam, G["eps"], p0, T0, MW, math.pi * G["Rt"] ** 2, pa)
    ref.update({"benchmark": "cold_gas_nozzle", "gamma": gam, "Cp_J_kgK": Cp, "throat_area_m2": math.pi * G["Rt"] ** 2, "exit_area_m2": math.pi * G["Re"] ** 2,
                "exit_x_m": G["x"][4], "exit_radius_m": G["Re"], "exit_radial_cells": int(g["mesh"]["radial_cells"]), "wedge_deg": wedge_deg,
                "revolution_factor": 360.0 / wedge_deg, "reservoir_Pa_K": [p0, T0], "ambient_Pa_K": [pa, Ta], "end_s": end,
                "axial_cell_nozzle_exit_m": (G["x"][4] - G["x"][3]) / meshinfo["axial_cells_nozzle"][3],
                "criteria": [{"key": k, "what": w, "min": lo, "max": hi} for k, w, lo, hi in NOZZLE_CRITERIA], "mesh": meshinfo})
    # fields (the boundary conditions are OpenFOAM-14's own shockFluid/LadenburgJet60psi: a total-state inlet and freestream
    # with zeroGradient velocity, a wave-transmissive outflow)
    wedges = "    wedge1 {type wedge;}\n    wedge2 {type wedge;}\n"
    def fld(name, cls, dim, init, patches):
        b = "dimensions      [%s];\ninternalField   %s;\nboundaryField\n{\n" % (dim, init)
        for pn, body in patches:
            b += "    %s\n    {\n%s\n    }\n" % (pn, "\n".join("        " + l for l in body.split("\n")))
        write(d, "0/" + name, cls, name, b + wedges + "}\n")
    zg = "type zeroGradient;"
    fld("U", "volVectorField", "velocity", "uniform (0 0 0)", [
        ("inlet", zg), ("nozzleWall", "type slip;"), ("base", "type slip;"), ("freestream", zg),
        ("outlet", "type inletOutlet;\ninletValue uniform (0 0 0);\nvalue uniform (0 0 0);")])
    tp = lambda pp: "type totalPressure;\nvalue uniform %r;\np0 uniform %r;\nrho none;\npsi psi;\ngamma %r;" % (pp, pp, gam)
    fld("p", "volScalarField", "pressure", "uniform %r" % pa, [
        ("inlet", tp(p0)), ("nozzleWall", zg), ("base", zg), ("freestream", tp(pa)),
        ("outlet", "type waveTransmissive;\nfield p;\npsi psi;\nfieldInf %r;\ngamma %r;\nlInf %r;\nvalue uniform %r;" % (pa, gam, G["Lx"], pa))])
    tt = lambda TT: "type totalTemperature;\nvalue uniform %r;\nT0 uniform %r;\nrho none;\ngamma %r;" % (TT, TT, gam)
    fld("T", "volScalarField", "temperature", "uniform %r" % Ta, [
        ("inlet", tt(T0)), ("nozzleWall", zg), ("base", zg), ("freestream", tt(Ta)), ("outlet", zg)])
    write(d, "constant/physicalProperties", "dictionary", "physicalProperties",
          "thermoType\n{\n    type            hePsiThermo;\n    mixture         pureMixture;\n    transport       const;\n    thermo          hConst;\n"
          "    equationOfState perfectGas;\n    specie          specie;\n    energy          sensibleInternalEnergy;\n}\n"
          "// inviscid perfect gas: mu 0 (the case has slip walls); Cp = gamma R / (gamma - 1) from the request's gamma and molecular weight\n"
          "mixture\n{\n    specie\n    {\n        molWeight       %r;\n    }\n    thermodynamics\n    {\n        Cp              %r;\n        hf              0;\n    }\n"
          "    transport\n    {\n        mu              0;\n        Pr              1;\n    }\n}\n" % (MW, Cp))
    write(d, "constant/momentumTransport", "dictionary", "momentumTransport", "simulationType  laminar;\n")
    ctl = ("solver          shockFluid;\nstartFrom       startTime;\nstartTime       0;\nstopAt          endTime;\nendTime         %r;\ndeltaT          1e-10;\n"
           "writeControl    adjustableRunTime;\nwriteInterval   %r;\npurgeWrite      3;\nwriteFormat     ascii;\nwritePrecision  10;\nwriteCompression off;\n"
           "timeFormat      general;\ntimePrecision   8;\nrunTimeModifiable false;\nadjustTimeStep  yes;\nmaxCo           0.2;\nmaxDeltaT       1e-6;\n"
           "functions\n{\n    #includeFunc patchFlowRate(patch=inlet)\n}\n" % (end, wr))
    write(d, "system/controlDict", "dictionary", "controlDict", ctl)
    write(d, "system/fvSchemes", "dictionary", "fvSchemes",
          "fluxScheme      Kurganov;\nddtSchemes\n{\n    default         Euler;\n}\ngradSchemes\n{\n    default         Gauss linear;\n}\ndivSchemes\n{\n    default         none;\n}\n"
          "laplacianSchemes\n{\n    default         Gauss linear corrected;\n}\ninterpolationSchemes\n{\n    default         linear;\n    reconstruct(rho) vanLeer;\n"
          "    reconstruct(U)  vanLeerV;\n    reconstruct(T)  vanLeer;\n}\nsnGradSchemes\n{\n    default         corrected;\n}\n")
    write(d, "system/fvSolution", "dictionary", "fvSolution",
          "solvers\n{\n    \"(rho|rhoU|rhoE).*\"\n    {\n        solver          diagonal;\n    }\n    \"U.*\"\n    {\n        solver          smoothSolver;\n"
          "        smoother        GaussSeidel;\n        nSweeps         2;\n        tolerance       1e-09;\n        relTol          0.01;\n    }\n"
          "    \"e.*\"\n    {\n        $U;\n        tolerance       1e-10;\n        relTol          0;\n    }\n}\nPIMPLE\n{}\n")
    nproc = int(req.get("processors", 1))
    if nproc > 1:  # slabs along the axis, which is the long direction
        write(d, "system/decomposeParDict", "dictionary", "decomposeParDict", "numberOfSubdomains %d;\ndecomposer hierarchical;\ndistributor hierarchical;\nhierarchicalCoeffs\n{\n    n (%d 1 1);\n    order xyz;\n}\n" % (nproc, nproc))
    run = "set -e\nblockMesh > log.blockMesh 2>&1\ncheckMesh > log.checkMesh 2>&1\n"
    if initial == "reservoir_in_nozzle":  # cells whose centres lie upstream of the exit plane (the room's box starts there)
        write(d, "system/setFieldsDict", "dictionary", "setFieldsDict",
              "defaultValues\n{\n}\nzones\n{\n    nozzle\n    {\n        type        box;\n        box (-1 -1 -1) (%r 1 1);\n"
              "        values\n        {\n            p %r;\n            T %r;\n        }\n    }\n}\n" % (G["x"][4] - 1e-9, p0, T0))
        run += "setFields > log.setFields 2>&1\n"
    if nproc > 1:
        run += "decomposePar > log.decomposePar 2>&1\nmpirun -np %d foamRun -parallel > log.foamRun 2>&1\nreconstructPar -latestTime > log.reconstructPar 2>&1\n" % nproc
    else:
        run += "foamRun > log.foamRun 2>&1\n"
    run += "foamPostProcess -func writeCellCentres -latestTime > log.centres 2>&1 || true\nfoamPostProcess -func MachNo -latestTime > log.mach 2>&1 || true\n"
    (d / "Allrun").write_text(run)
    (d / "request.json").write_text(json.dumps(req))
    (d / "reference.json").write_text(json.dumps(ref))
    return d


def read_internal(path):
    """a volScalarField's or volVectorField's internal values from an ascii field file"""
    txt = Path(path).read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\((.*?)\n\)\s*;", txt, re.S)
    if m:
        if m.group(1) == "vector":
            return [[float(x) for x in t.split()] for t in re.findall(r"\(([^()]*)\)", m.group(3))]
        return [float(x) for x in m.group(3).split()]
    m = re.search(r"internalField\s+uniform\s+(\(([^()]*)\)|\S+);", txt)
    if m:
        return [[float(x) for x in m.group(2).split()]] if m.group(2) else [float(m.group(1))]
    return None


def nozzle_record(d, ref, req, rec, times):
    """the measured numbers of the criteria from the files of the finished case; the exit plane is the last layer of
    cells of the diverging block (centres half a cell upstream of the exit), weighted by the area of each radial ring"""
    out = {"reference": {k: ref[k] for k in ("exit_mach", "mass_flow_kg_s", "thrust_N", "exit_pressure_Pa", "exit_temperature_K")}, "measured": {}}
    ms = out["measured"]
    ms["N7_reached_end"] = 1.0 if (times and abs(float(times[-1].name) - ref["end_s"]) <= 1e-6 * ref["end_s"]) else 0.0
    fs = sorted((Path(d) / "postProcessing").glob("patchFlowRate*/*/*.dat"), key=lambda p: float(p.parent.name))
    if fs:
        cols, rows = table(fs[-1])
        t, q = [r[0] for r in rows], [-r[-1] * ref["revolution_factor"] for r in rows]  # inflow is negative; wedge to full revolution
        ms["inlet_mass_flow_kg_s"] = q[-1]
        n0 = len(q) - max(2, len(q) // 4)
        tail = q[n0:]
        ms["N1_mass_flow_ratio"] = q[-1] / ref["mass_flow_kg_s"]
        ms["N2_steadiness"] = (max(tail) - min(tail)) / (sum(tail) / len(tail))
        rec["inlet_mass_flow_history"] = {"time": t, "kg_s": q}
    if times:
        last = times[-1]
        try:
            C, U, T, P = (read_internal(last / f) for f in ("C", "U", "T", "p"))
        except OSError:
            C = None
        if C and U and T and P and len(C) == len(U) == len(T) == len(P):
            gam, R, Re, cp = ref["gamma"], ref["R_J_kgK"], ref["exit_radius_m"], ref["Cp_J_kgK"]
            Nr, dx = ref["exit_radial_cells"], ref["axial_cell_nozzle_exit_m"]
            dr, xe = Re / Nr, ref["exit_x_m"]
            cos_h = math.cos(math.radians(ref["wedge_deg"] / 2))
            sm = sMa = sT0 = sF = 0.0
            for c, u, tt, pp in zip(C, U, T, P):
                r = c[1] / cos_h
                if not (xe - dx < c[0] < xe and r < Re):
                    continue
                j = min(Nr - 1, int(r / dr))
                area = math.pi * (((j + 1) * dr) ** 2 - (j * dr) ** 2)  # one full ring
                rho = pp / (R * tt)
                mfl = rho * u[0] * area
                speed = math.sqrt(sum(x * x for x in u))
                sm += mfl
                sMa += mfl * speed / math.sqrt(gam * R * tt)
                sT0 += mfl * (tt + speed * speed / (2 * cp))
                sF += mfl * u[0] + (pp - ref["ambient_Pa_K"][0]) * area
            if sm > 0:
                ms["exit_mass_flow_kg_s"] = sm
                ms["exit_mach_mass_averaged"] = sMa / sm
                ms["exit_total_temperature_K"] = sT0 / sm
                ms["thrust_N"] = sF
                ms["N3_exit_mach_ratio"] = (sMa / sm) / ref["exit_mach"]
                ms["N5_total_temperature_ratio"] = (sT0 / sm) / ref["reservoir_Pa_K"][1]
                ms["N6_thrust_ratio"] = sF / ref["thrust_N"]
                if "inlet_mass_flow_kg_s" in ms:
                    ms["N4_exit_mass_flow_ratio"] = sm / ms["inlet_mass_flow_kg_s"]
    rows = []
    for c in ref["criteria"]:
        v = ms.get(c["key"])
        rows.append({"key": c["key"], "what": c["what"], "value": v, "min": c["min"], "max": c["max"], "pass": (v is not None and c["min"] <= v <= c["max"])})
    out["criteria"] = rows
    out["all_pass"] = all(r["pass"] for r in rows)
    return out


# ---- reading ------------------------------------------------------------------------------------------------------

def table(path):
    """an OpenFOAM function object's .dat: its header's column names and the rows"""
    cols, rows = None, []
    for line in open(path):
        if line.startswith("#"):
            p = line[1:].split()
            if p and p[0] == "Time":
                cols = p
            continue
        v = line.replace("(", " ").replace(")", " ").split()
        if v:
            rows.append([float(x) for x in v])
    return cols, rows


def latest(d, func, name):
    # OpenFOAM-14 names a function's folder with its arguments: forceCoeffsIncompressible(patches=(...),...)
    fs = sorted((p for p in (Path(d) / "postProcessing").glob(func + "*/*/" + name)), key=lambda p: float(p.parent.name))
    return fs[-1] if fs else None


def read_patch_field(timedir, field, patch):
    txt = (timedir / field).read_text()
    m = re.search(r"\b%s\b\s*\{(.*?)\n    \}" % re.escape(patch), txt, re.S)
    if not m:
        return None
    body = m.group(1)
    mv = re.search(r"value\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\((.*?)\)\s*;", body, re.S)
    if not mv:
        return None
    if mv.group(1) == "vector":
        return [[float(x) for x in t.split()] for t in re.findall(r"\(([^()]*)\)", mv.group(3))]
    return [float(x) for x in mv.group(3).split()]


def read_case(d):
    d = Path(d)
    req = json.loads((d / "request.json").read_text())
    ref = json.loads((d / "reference.json").read_text())
    rec = {"engine": "openfoam", "version": "OpenFOAM-14", "logs": {}}
    for lg in sorted(d.glob("log.*")):
        t = lg.read_text(errors="replace")
        rec["logs"][lg.name] = t[-1500:] if ("FOAM FATAL" in t or "Error" in t) else "ok"
    f = latest(d, "forceCoeffsIncompressible", "forceCoeffs.dat")
    if f:
        cols, rows = table(f)
        ci = {c: i for i, c in enumerate(cols)}
        rec["coefficients"] = {"time": [r[0] for r in rows], "Cd": [r[ci["Cd"]] for r in rows], "Cl": [r[ci["Cl"]] for r in rows]}
    f = latest(d, "probes", "p")
    if f:
        cols, rows = table(f)
        rec["probes_p"] = {"time": [r[0] for r in rows], "values": [r[1:] for r in rows]}
    f = latest(d, "patchSurface", "patch.xy")
    if f:
        pts = [[float(x) for x in l.split()] for l in f.read_text().splitlines() if l.strip() and not l.startswith("#")]
        rec["cylinder_surface_p"] = [[p[0], p[1], p[3]] for p in pts if abs(p[2]) < 1e-12]  # x, y, p on the front plane
    times = sorted([p for p in d.iterdir() if re.fullmatch(r"[0-9.eE+-]+", p.name) and p.name != "0"], key=lambda p: float(p.name))
    if times and req["geometry"].get("benchmark") == "backward_step":
        last = times[-1]
        tau = read_patch_field(last, "wallShearStress", "lowerWall")
        C = read_patch_field(last, "C", "lowerWall")
        if tau and C:
            rec["lower_wall"] = {"x_m": [c[0] for c in C], "tau_x": [t[0] for t in tau]}
    rec["end_time"] = float(times[-1].name) if times else None
    rec["reference"] = ref
    if req["geometry"].get("benchmark") == "cold_gas_nozzle":
        rec["nozzle"] = nozzle_record(d, ref, req, rec, times)
    return rec


def remote(req, d, node="surface", poll=20, timeout=6 * 3600, wait=True):
    d = Path(d).resolve()
    try:
        write_case(req, d)
    except (ValueError, KeyError) as ex:
        return {"ok": False, "error": {"code": "INVALID_ARGUMENT", "message": str(ex)}}
    remote_py = HERE.parent / "remote.py"
    tag = "foam-%s-%d" % (d.name[:24], int(time.time()))
    dest = "/home/node/.openphysicsai/g26/foam/" + tag
    sh = lambda *a: subprocess.run(["python3", str(remote_py)] + list(a), capture_output=True, text=True)
    r = sh("put", node, str(d), "--to", dest)
    if r.returncode:
        return {"ok": False, "error": {"code": "UNAVAILABLE", "message": "cannot reach %s: %s" % (node, (r.stderr or r.stdout)[-400:])}}
    case = dest + "/" + d.name
    cmd = ("export PRTE_MCA_hwloc_default_use_hwthread_cpus=1 PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe OMPI_MCA_rmaps_base_oversubscribe=1; "
           "export MAMBA_ROOT_PREFIX=$HOME/.openphysicsai/engines/mamba; eval \"$($HOME/.openphysicsai/engines/bin/micromamba shell hook -s bash)\"; "
           "micromamba activate of14; export LD_LIBRARY_PATH=$CONDA_PREFIX/lib:${LD_LIBRARY_PATH:-}; set +u; "
           "source $HOME/.openphysicsai/engines/OpenFOAM/OpenFOAM-14/etc/bashrc WM_MPLIB=SYSTEMOPENMPI WM_COMPILER=Gcc SCOTCH_TYPE=none ZOLTAN_TYPE=none METIS_TYPE=none PARMETIS_TYPE=none; "
           "cd %s && nice -n 10 bash Allrun" % case)
    r = sh("run", node, "--name", tag[:40], "--", cmd)
    job = next((l.split("started ")[1].strip() for l in r.stdout.splitlines() if "started " in l), None)
    if not job:
        return {"ok": False, "error": {"code": "ENGINE_FAILED", "message": "the job did not start: " + (r.stderr or r.stdout)[-400:]}}
    rec = {"ok": True, "node": node, "job": job, "folder": case, "case": str(d)}
    if not wait:
        return rec
    return dict(rec, **collect(node, job, case, d, poll, timeout))


def collect(node, job, case, d, poll=20, timeout=6 * 3600):
    remote_py = HERE.parent / "remote.py"
    sh = lambda *a: subprocess.run(["python3", str(remote_py)] + list(a), capture_output=True, text=True)
    t0 = time.time()
    while time.time() - t0 < timeout:
        st = sh("log", node, job, "--lines", "1").stdout
        if "state: done" in st:
            break
        time.sleep(poll)
    # fetch everything but the time directories' volume fields, which can be large: logs, postProcessing, the last time's patch values
    r = sh("sh", node, "--", "cd %s && t=$(foamListTimes -latestTime 2>/dev/null || ls -d [0-9]* | sort -g | tail -1); echo $t" % case)
    Path(d).mkdir(parents=True, exist_ok=True)
    sh("fetch", node, job, case + "/postProcessing", case + "/log.blockMesh", case + "/log.checkMesh", case + "/log.foamRun", case + "/log.snappyHexMesh", case + "/log.centres",
       case + "/request.json", case + "/reference.json")  # a later call has its own folder: the case's own record comes from the node
    sys.path.insert(0, str(HERE.parent))
    import remote
    got = remote.fetch_dir(node, job)  # in this checkout's lane, if it has one
    for p in got.iterdir() if got.exists() else []:
        dst = Path(d) / p.name
        if dst.exists():
            shutil.rmtree(dst) if dst.is_dir() else dst.unlink()
        shutil.move(str(p), str(dst))
    # the last time directory's wallShearStress and C (small: boundary values come with the field)
    ls = sh("sh", node, "--", "cd %s && ls -d [0-9]* | sort -g | tail -1" % case).stdout.strip().splitlines()
    last = ls[-1].strip() if ls else ""
    if last and last != "0":
        sh("fetch", node, job, "%s/%s" % (case, last))
        src = got / last
        if src.exists():
            shutil.move(str(src), str(Path(d) / last))
    rec = read_case(d)
    exitcode = sh("sh", node, "--", "cat ~/jobs/%s/exit 2>/dev/null" % job).stdout.strip().splitlines()
    rec["exit"] = exitcode[-1] if exitcode and exitcode[-1].strip().lstrip("-").isdigit() else None
    return rec


def main():
    a = sys.argv[1:]
    if a[:1] == ["case"] and len(a) == 3:
        print(write_case(json.loads(Path(a[1]).read_text()), a[2]))
    elif a[:1] == ["read"] and len(a) == 2:
        print(json.dumps(read_case(a[1])))
    elif a[:1] == ["remote"] and len(a) >= 3:
        node = a[a.index("--node") + 1] if "--node" in a else "surface"
        print(json.dumps(remote(json.loads(Path(a[1]).read_text()), a[2], node)))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
