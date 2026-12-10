# The engines under one roof

Up: [AGENTS.md](../AGENTS.md) · Goal: GOALS.md G26 (kept on the private branch) · Physics map: [docs/map/PHYSICS.md](map/PHYSICS.md)

OpenPhysicsAI reaches the best open-source engines through the same typed operations as its own solvers: units in every
key, sources on every material, refusals instead of guesses. Each engine is a **separate program**, pinned, installed
in the user's space of the machine that runs it, and run unmodified: we write its input, run it, read its answer.
Nothing of theirs is linked into ours, so OpenPhysicsAI stays Apache 2.0 (the owner's decision of 2026-10-09, GOALS.md
G26). An engine's numbers are claimed only for the setups its own verification case covers, listed below.

| Engine | Version | Licence | Runs on | Reached by (MCP) | Adapter | Verified by |
|---|---|---|---|---|---|---|
| [FreeCAD](https://www.freecad.org/) | 1.1.3 (conda-forge) | LGPL-2.0-or-later | this Mac | `cad_freecad` | `tools/engines/freecad_build.py` | step 2: C1 to C3 and a two-part assembly to 1e-16 (`tools/enginesflow.py` E3) |
| [PrusaSlicer](https://www.prusa3d.com/page/prusaslicer_424/) | 2.9.6 (Prusa's signed image) | AGPL-3.0 | this Mac | `print_slice`, then `mech_print_run` with `toolpath` | `tools/engines/slicing.py`, `src/mech/gcodepath.c` | step 1: toolpath volume against the slicer's filament, P-1 to P-4 in `tools/mechtest.c`, `tools/enginesflow.py` E4, E5 |
| [OrcaSlicer](https://github.com/OrcaSlicer/OrcaSlicer) | 2.4.2 | AGPL-3.0 | this Mac | its G-code is read by `mech_print_run` (`; FEATURE:` comments) | `tools/gcode_read.py` | not installed yet |
| [Code_Aster](https://code-aster.org/) | 18.1.8 (conda-forge) | GPL-3.0 | the Surface node | `struct_aster` | `tools/engines/aster.py` | step 4: A1 to A7 (`tools/astertest.py`): Timoshenko, Kirsch, the C-ring against CalculiX, a thick cylinder past yield, Euler's column, modal, a DKT plate |
| [MOOSE](https://mooseframework.inl.gov/) | 2026.09.25 (INL's conda channel), its combined application | LGPL-2.1 | the Surface node | `lab_moose` | `tools/engines/moose.py` | step 5: the kernel's heated ring and glass quench on one mesh (`tools/moosetest.py`) |
| [OpenFOAM](https://openfoam.org/) | 14 (Foundation), commit `a4867fc9`, built from source | GPL-3.0 | the Surface node (rebuilt there 2026-10-29; smoke PASS: lid-driven cavity) | `flow_foam` | `tools/engines/foam.py` | step 3: Schaefer and Turek 2D-1 and 2D-2, Driver and Seegmiller's step, Ahmed's body (`tools/foamtest.py`) |
| [AdditiveFOAM](https://github.com/ORNL/AdditiveFOAM) | 2.0.0 | GPL-3.0 | the Surface node (2026-10-29; smoke PASS: tutorial AMB2018-02-B to endTime 0.004) | (step 6) | `tools/engines/node/additivefoam.sh` | step 6 |
| [ExaCA](https://github.com/LLNL/ExaCA) | 2.1.0 | BSD-3-Clause | the Surface node (2026-10-29, Kokkos 4.6.00 OpenMP build; smoke PASS: its directional-solidification example wrote a grain field) | (step 6) | `tools/engines/node/exaca.sh` | step 0: its example writes a grain field; step 6 |

`engines_status` over MCP (or `python3 tools/engines/engines.py status`) says, read from each machine, which engine is
installed where and what its smoke case answered; an engine that is not installed is refused with how to install it.

From 2026-10-28 to 2026-10-29 OpenFOAM, AdditiveFOAM and ExaCA were installed nowhere: they had been built on the desktop node
(the first compute node), which was retired with its disks. On 2026-10-29 `tools/engines/node/chain_surface.sh` (job
20261029-134107-engines-install, detached, nice 15, `JOBS=3`) rebuilt them on the Surface node, and
`tools/engines/engines.json` says `"machine": "surface"` for all three (`was_on` keeps the history). What was run, and
nothing more:

| engine | result on the Surface node, 2026-10-29 |
|---|---|
| OpenFOAM-14 | built from the pinned commit; smoke PASS: the lid-driven cavity reached its endTime 0.5 |
| AdditiveFOAM 2.0.0 | built on that OpenFOAM; archive SHA-256 `1bcc44d2` pinned; smoke PASS: its tutorial AMB2018-02-B reached endTime 0.004 |
| ExaCA 2.1.0 | the chain's first try FAILED: conda-forge's newest Kokkos builds are CUDA ones, and their `KokkosConfig.cmake` runs `FindCUDAToolkit`, which WSL without a CUDA toolkit cannot satisfy. `exaca.sh` now pins `kokkos=4.6.00=hbbfbac7_3` (an OpenMP build; ExaCA 2.1.0 needs Kokkos 4.0 or later) and drops an environment made before the pin; rerun alone as job 20261029-172447-exaca-cpu, smoke PASS: `Inp_SmallDirSolidification` wrote its grain field |
| Code_Aster, MOOSE | unchanged; smoke PASS again in the same chain |

The benchmark records of the earlier OpenFOAM verification (F1 to F4: Schaefer and Turek, Driver and Seegmiller, Ahmed)
and of the additive cases were made on the desktop node and stand as history; they have not been rerun on the Surface
node, so nothing here claims them for the new install. `tools/foamtest.py launch|check` and `tools/additivetest.py`
rerun them.

Cold-gas nozzle case, first run 2026-10-29 on the Surface node: `flow_foam` with `geometry.benchmark = "cold_gas_nozzle"`
writes an axisymmetric wedge (5 degrees) of a conical de Laval nozzle with a circular throat, a total-state reservoir
inlet and an ambient box, for OpenFOAM-14's `shockFluid` (density-based, Kurganov scheme), inviscid. The demonstration
case F5 (`tools/foamtest.py`, not a real part): nitrogen, 10 bar and 300 K reservoir, 2 mm throat, area ratio 4, 30 and 15
degree half angles, into 1 atm at 300 K. Quasi-one-dimensional values: choked mass flow 7.209 g/s, exit Mach number
2.940, exit pressure 29 787 Pa, thrust 3.631 N (the exit is overexpanded, 0.29 of ambient, which a real nozzle would
separate in; the inviscid case cannot). Pass criteria N1 to N7 are `NOZZLE_CRITERIA` in
[foam.py](../tools/engines/foam.py), written before the first run and not changed since. The lab's own Euler nozzle
(`nozzle_flow`, [lab/nozzle-flow.md](lab/nozzle-flow.md)) was verified on a different nozzle (air, 10 mm throat radius,
area ratio 4.2346), so no number of the two solvers is compared here; running `nozzle_flow` on this contour is open.

The first mesh (40 cells across the throat radius, 4e-4 s) was started and stopped after two minutes: its time step sat at
1.16e-9 s, held by the thin cells at the axis of the wedge, which would have taken about 3.8 hours. Both runs below use
the coarser mesh, 20 cells across the throat radius (6980 cells), 100 um axial cells, 2.5e-4 s (about 12 flow-throughs
of the jet), 3 MPI processes at nice 10, about 20 minutes each. The criteria were not touched.

| criterion | limits | run 1 (job 20261029-172844-foam-f5-1793291321): the whole domain starts at 1 atm, the reservoir is switched on | run 2 (job 20261029-174537-foam-f5b-1793292334): chamber and nozzle start at rest at the reservoir state, a diaphragm at the exit |
|---|---|---|---|
| N1 inlet mass flow over the choked value | 0.985 to 1.005 | -0.098 FAIL | 1.284 FAIL |
| N2 steadiness of the inlet flow, last quarter | 0 to 0.01 | 2.95 FAIL | 0.81 FAIL |
| N3 exit Mach number (mass averaged) over 2.940 | 0.96 to 1.04 | 0.986 (2.899) pass | 0.994 (2.921) pass |
| N4 exit mass flow over inlet mass flow | 0.98 to 1.02 | -9.9 FAIL | 0.771 FAIL |
| N5 exit total temperature over the reservoir's | 0.99 to 1.01 | 1.184 FAIL | 0.9993 pass |
| N6 thrust over 3.631 N | 0.95 to 1.01 | 1.052 (3.821 N) FAIL | 0.968 (3.516 N) pass |
| N7 reached the end time | 1 | pass | pass |

2 of 7 pass in run 1 and 4 of 7 in run 2. The failures are of the inlet: it is a total-pressure boundary with a zero
gradient velocity, which reflects sound, and the chamber (about 7.7 mm long) rings at about 90 us periods without enough
damping in an inviscid case; N1, N2 and N4 read the inlet mass flow at one instant or over a window, and the history
swings (run 2, last quarter: 4.5 to 10.1 g/s about a mean of 6.95 g/s, 0.965 of the choked value). What is not an inlet
reading is close: in run 2 the exit plane's mass flow is 7.140 g/s, 0.990 of the choked value, the exit Mach number is
within 0.64 % and the total temperature within 0.07 % of the closed form, and the thrust is 3.2 % below the
one-dimensional value (the divergence loss alone is 1.7 %). Not done: a longer run, or a non-reflecting inlet, to see
whether the ringing dies out; neither was possible in the time. Until then F5 is recorded as failed on N1, N2 and N4, not
as passed. `python3 tools/foamtest.py nozzle [f5|f5b]` starts either run, `check` reads them;
`python3 tools/foamtest.py nozzle-selftest` checks the case writer and the reader without OpenFOAM. The request key
`initial` (`ambient`, the default, or `reservoir_in_nozzle`, which runs `setFields`) selects the start.

## Installing

Pins and checksums: [tools/engines/engines.json](../tools/engines/engines.json). On the Mac:

```bash
python3 tools/engines/engines.py install freecad prusaslicer
```

On a compute node ([compute-nodes.md](compute-nodes.md)), one script per engine under `tools/engines/node/`, each in
the user's space (micromamba 2.9.0 pinned, environments exported as explicit locks into
`~/.openphysicsai/engines/locks/`, source archives checked against their SHA256), each ending with its smoke case
(GOALS.md G26 step 0). OpenFOAM builds without the external decomposition libraries: conda's Scotch counts in 64-bit
integers where OpenFOAM's 32-bit labels expect 32, so runs are serial or decomposed by OpenFOAM's own methods.

## How a request travels

1. The agent (or the app) calls a typed MCP tool of `openphysics-mcp`; the tool writes the request into the run's folder
   under the lab's results and calls `tools/engines/engine.py TOOL REQUEST OUT`, the one door to the engines.
2. The adapter turns the request into the engine's own input: FreeCAD's PartDesign document, PrusaSlicer's command
   line, Code_Aster's `.mail` and `.comm`, MOOSE's `.i`, OpenFOAM's case directories. That input is returned with the
   answer, readable and rerunnable by hand with the engine's own tools.
3. A Mac engine runs here; a node engine is sent with `tools/remote.py put`, run detached (`remote.py run`), and its
   result fetched (`remote.py fetch`). A fault in an engine is an error record, never a crash of the server.
4. The answer comes back as one JSON record: the engine's version, what it computed, and what it assumed.

## What each adapter takes

- **FreeCAD** (`cad_freecad`): parts from fully constrained sketches (rectangles, circles, polygons; parameters by
  name, each a named constraint), pads, pockets, revolutions, fillets and chamfers by edge selectors; assemblies by
  placement. Out: STEP, a closed STL for `geometry_import`, the `.FCStd`, volume, centroid and inertia.
- **PrusaSlicer** (`print_slice`): an STL and a profile whose every key carries its unit; an unknown key is refused,
  what the slicer chose itself is listed as assumed with its value. Out: the G-code, its volumes by feature, the
  slicer's time estimate; `mech_print_run` with `toolpath` then lays each simulation layer down along that path.
- **Code_Aster** (`struct_aster`): a mesh (nodes, elements by type, groups), materials (with yield for plasticity),
  sections for beams and shells, supports, loads (nodal, traction, traction as formulas, pressure), and one analysis:
  static, plastic (von Mises with linear hardening, displacement or load ramped), modal, buckling.
- **MOOSE** (`lab_moose`): a physics-kernel scenario ([lab/kernel.md](lab/kernel.md)) with a Gmsh mesh: steady heat
  or a temperature field in time, elasticity strained by it, convection, exchange, held temperatures, holds, probes;
  anything else is refused with the reason, and the kernel itself takes it.
- **OpenFOAM** (`flow_foam`): incompressible flow, laminar or k-omega SST, steady or in time, in a benchmark channel
  or around an STL body in a tunnel (blockMesh and snappyHexMesh); forces, coefficients, probes and wall shear back.

## Tests

`make test-engines` runs what needs only the Mac and reachable nodes: `tools/engines/engines.py status`,
`tools/enginesflow.py` (FreeCAD, PrusaSlicer, the path-ordered print, Code_Aster through openphysics-mcp) and
`tools/astertest.py`. `tools/moosetest.py` and `tools/foamtest.py launch|check` run on the nodes, detached.
