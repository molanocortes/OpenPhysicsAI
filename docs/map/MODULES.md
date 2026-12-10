# Module map

Every directory of the repository: what it is, what to read, what it consumes and provides, how it is tested, and what
state it is in. Derived from the code (headers, `Makefile`, `src/ctl/ops_schema.json`) on 2026-09-17. Where a statement
comes from a document rather than from the code it is marked "(from &lt;file&gt;, not checked)".

Entry point: [../../AGENTS.md](../../AGENTS.md) · request path: [DATAFLOW.md](DATAFLOW.md) ·
what was built when: [HISTORY.md](HISTORY.md) · working things that are easy to miss: [GEMS.md](GEMS.md).

## State vocabulary

The five states of rule 4 in [AGENTS.md](../../AGENTS.md), used in every table below:

| State | Means |
|---|---|
| implemented | the code exists and builds into a binary named in the `Makefile` |
| verified | a suite in `tools/` checks it against a closed form, an analytical solution or an independent code |
| integrated | reachable from the app (`./openphysics`) or from a higher layer, not only from its own test |
| MCP | an operation in `src/ctl/ops_schema.json` reaches it |
| validated | compared against a physical measurement — **nothing in this repository is validated**, see [../release/LIMITATIONS.md](../release/LIMITATIONS.md) |

## Build targets (from `Makefile`)

| Target | Produces | Sources |
|---|---|---|
| `make` / `all` | `./openphysics` (app) and `openphysics-server`, `openphysics-mcp`, `openphysics-ctl` on macOS; on other systems the same as `headless` | `GUI_OBJ`, `CORE_OBJ` |
| `am` | the three headless binaries | `CORE_SRC` = `src/core` + `src/ctl` + `src/net` + `src/fem` + `src/render` + five files of `src/geom` |
| `headless` | the same plus the 13 test binaries (`TESTS`) | builds without Cocoa/OpenGL |
| `test` | runs 9 C suites, 1 renderer suite, 8 Python flows, `openphysics-ctl doctor` | see each module's *Tests* row |
| `test-labapp` | [`tools/labapptest.c`](../../tools/labapptest.c): scenario preparation, controls, asynchronous result ownership, failed publication rollback and saved-result ordering; synthetic lifecycle fixtures, not physics validation | no window |
| `test-ui` | `tools/femviewtest.c` (result-view contract: birth/death/group visibility, section, playback, on synthetic fields) then `tools/uicheck.py`: clicks every app control off-screen and checks the drawn pixels | needs the app |
| `tools` | `build/gltest`, `build/lbmbench`, `build/geomtest`, `build/vistest` | developer tools, not in `make test` ([GEMS.md](GEMS.md)) |
| `check` | the quality gate: warnings (every C file the build compiles, the lab's domains and the C++ where its headers exist), sanitizers (the headless core with the mechanics and the lab, each suite linked as its rule links it; `CHECK_SUITES`), tests, link check, coverage of both schemas and the local MCP tools, path and commit hygiene; its lists come from the build (`make -s print-VAR`), see [docs/release/GATES.md](../release/GATES.md) | `tools/check.sh` |
| `print-VAR` | the value of any make variable as the build has it (`make -s --no-print-directory print-CORE_SRC`), so that a gate reads the build's lists instead of keeping copies | Makefile |
| `smoke` | the first check after a clone, macOS or Linux: builds the servers, `build/labrun` and `build/labfilm`, then `openphysics-ctl doctor`, one lab scenario, one picture (`build/smoke/picture.png`) and an MCP `initialize` with `tools/list`, PASS or FAIL each | `tools/smoke.sh` |

Two compilation regimes, deliberate: `CFLAGS` (app, `-O3 -ffast-math`) and `CORE_CFLAGS` (everything numerical,
`-O2 -ffp-contract=off`, no fast-math) so results do not change between compilers. `src/lbm.c` is compiled twice, once
per regime; the two objects never meet in one binary.

---

## `src/core` — dependency-free foundations

| | |
|---|---|
| Purpose | JSON, JSON Schema, units, hashing, PNG, paths, error codes: everything the rest of the project is built on, with no third-party code |
| Read first | [README](../../src/core/README.md), `json.h`, `units.h`, `jschema.h` |
| Key files | `json.c` (strict RFC 8259 parser/DOM/writer), `jschema.c` (draft 2020-12 subset + defaults), `units.c` (unit expressions → SI, dimension checks), `sha256.c`, `png.c` (encoder incl. deflate), `paths.c` (root-confined resolution, atomic writes), `errors.c`, `base64.c`, `sbuf.c` |
| Entry points | `json_parse`, `json_dump`, `jschema_validate`, `unit_to_si`, `sha256_file`, `png_encode`, `path_resolve_new`, `path_within`, `nv_error_json` |
| Consumes | nothing inside the project |
| Provides | every other module; the operation layer's validation and every hash in an evidence record |
| Tests | `tools/coretest.c` (`build/coretest`), plus `tools/pngcheck.py` which decodes `src/core/png.c` output independently |
| State | implemented, verified |
| Neighbours | used by [`src/ctl`](#srcctl--engine-operations-projects-jobs-studies), [`src/net`](#srcnet--control-socket-and-mcp), [`src/fem`](#srcfem--finite-elements-and-time-integration), [`src/geom`](#srcgeom--geometry), [`src/render`](#srcrender--software-renderer) |

## `src/geom` — geometry

| | |
|---|---|
| Purpose | Triangle meshes and STL, surface topology and repair diagnostics, face patches for addressable selections, the voxel hexahedral mesher, the BVH, procedural shapes, and voxelisation for the fluid lattice |
| Read first | [README](../../src/geom/README.md), `hexmesh.h`, `surface.h`, `patches.h` |
| Key files | `mesh.c` (STL in/out, welding, statistics), `surface.c` (indexed surface, shells, self-intersections, thickness), `patches.c` (planar/smooth region growing → addressable patches), `hexmesh.c` (layer-aligned voxel hex8 mesh of a closed STL, boundary faces, staircase statistics; `hexmesh_coarsen_xy`, added 2026-09-19: the 2:1 balanced adaptive mesh, fine at the surface, coarse inside, with its hanging-node constraints, [adaptive-mesh.md](../contracts/adaptive-mesh.md)), `bvh.c`, `voxel.c` (fluid lattice), `shapes.c` (built-in bodies) |
| Entry points | `mesh_load_stl`/`mesh_save_stl`, `surface_build`, `patches_build`, `hexmesh_generate`, `hexmesh_locate`, `bvh_build`, `voxelize_mesh`, `shape_generate` |
| Consumes | `src/core` |
| Provides | meshes and patches to `src/ctl` (geometry, selection, mesh operations) and elements to `src/fem`; `voxel.c`/`shapes.c` also serve the fluid app |
| Tests | `tools/surftest.c`, `tools/meshtest.c` (patches and hex meshes against exact answers), `tools/geomtest.c` (developer target, not in `make test`) |
| State | implemented, verified, integrated, MCP (`geometry_import`, `geometry_place`, `geometry_diagnostics`, `surfaces_list`, `mesh_generate`, `mesh_inspect`) |
| Neighbours | [`src/ctl`](#srcctl--engine-operations-projects-jobs-studies), [`src/fem`](#srcfem--finite-elements-and-time-integration), the app's `src/sim.c` |

## `src/fem` — finite elements and time integration

| | |
|---|---|
| Purpose | The numerical core: static linear elasticity, transient heat conduction with phase change, the shared time-stepping and orchestration machinery, sparse and dense linear algebra, and a steady laminar flow field derived from the lattice Boltzmann kernel |
| Read first | [README](../../src/fem/README.md), `solid.h`, `thermal.h`, `orchestrator.h` |
| Key files | `hex8.c` (8-node hexahedron, full and incompatible-mode stiffness, stress recovery), `solid.c` (constraint analysis, coloured parallel assembly, solve, recovery; since 2026-09-19 hanging-node constraints eliminated in assembly and an optional full 6x6 matrix per material, `HexModel.mat_D`), `tet.c` (added 2026-09-19: TET4 and TET10 elements, loads, stress recovery and a two-level preconditioner, [tet-mesh.md](../contracts/tet-mesh.md)), `hex8_nl.c` and `nlsolid.c` (added 2026-09-20: total-Lagrangian hex8 with enhanced assumed strain, finite-strain J2, Newton with load stepping and buckling by loss of definiteness), `explicit.c` (central difference, lumped mass, hourglass control, energy account; contact in `excontact.h`), all three under [dynamics.md](../contracts/dynamics.md), `topopt.c` (added 2026-09-20: density-method topology optimisation on the voxel grid, compliance with a volume constraint, sensitivity filter, optimality criteria, [topology-optimisation.md](../contracts/topology-optimisation.md); since 2026-10-22 snapshots, a warm start, regions held solid and a volume continuation, amendment 3), `vmg.c` (added 2026-10-22: geometric multigrid preconditioned conjugate gradients for voxel meshes, `SOLID_SOLVER_MG`, Galerkin coarse levels built cell by cell, amendment 4 of the same contract), `sparse.c` (CSR, PCG, sparse Cholesky), `thermal.c` (theta method, Picard iterations, discrete energy balance), `thermal_integrator.c` (transactional fixed/adaptive steps with rollback), `timestep.c` (event schedule, PI controller), `orchestrator.c` (one lifecycle for coupled participants), `krylov.c` (BiCGSTAB + ILU(0) for advection), `flow.c`, `dense.c`, `shapesens.c` (added 2026-11-07: the shape sensitivity of linear statics on TET4 and TET10 by the discrete adjoint, analytic element and load derivatives, a per-patch surface density, [analysis.md](../analysis.md#shape-sensitivity-the-discrete-adjoint-on-tet4-and-tet10-2026-11-07)) |
| Entry points | `solid_solve`, `solid_check_constraints`, `thermal_*`, `thermal_integrator_*`, `orch_create`/`orch_step`, `csr_from_elements`, `bicgstab_solve`, `flow_solve` |
| Consumes | `src/core`, hex meshes from `src/geom`, the LBM kernel `src/lbm.c` (through `flow.c`) |
| Provides | solves to `src/ctl` analysis jobs; nothing here knows about projects, files or MCP |
| Tests | `tools/femtest.c` (against exact and analytical solutions), `tools/thermtest.c`, `tools/tsteptest.c`, `tools/orchtest.c`, `tools/advtest.c`, `tools/tettest.c` (the conforming tetrahedral mesher and the TET4/TET10 elements: patch test, cantilever, Kirsch, fillet, balance; added 2026-09-19), `tools/dyntest.c` (large deformation and explicit dynamics, D1 to D10: stretch, rotation, finite-strain J2, elastica, Euler buckling, bar wave, beam frequency, energy, hourglass; two superseded criteria printed as recorded failures on every run; added 2026-09-20), `tools/shapesenstest.c` (the shape sensitivity, S0 to S8 of docs/analysis.md: element derivatives and complete solves against central differences, a cantilever and a Lame tube against closed forms, invariances, `analysis_run` `sensitivity`; added 2026-11-07); the structural path is additionally cross-checked against CalculiX in [../../release/evaluation/EVALUATION_REPORT.md](../../release/evaluation/EVALUATION_REPORT.md) §2 |
| State | implemented, verified, integrated, MCP (through `analysis_run`) |
| Neighbours | [`src/ctl`](#srcctl--engine-operations-projects-jobs-studies), [`src/geom`](#srcgeom--geometry) |

## `src/ctl` — engine, operations, projects, jobs, studies

| | |
|---|---|
| Purpose | The headless application core: the typed operation registry and dispatcher, the persisted project, setup and materials, the job queue, the static and transient analyses, results and their exports, rendered views, and comparison studies with the Engineering Evidence Record. 53 files, about 19,800 lines — the largest module |
| Read first | [README](../../src/ctl/README.md), `ops.h`, `engine.h`, `project.h`, `ops_schema.json` |
| Key files | `ops.c` (registry from the embedded schema, validation, concurrency guard, idempotent replay, dispatch), `engine.c` (lifetime, access roots, revisions, journal), `jobs.c` (single worker thread, queue), `project.c` (bodies, patches, setup, `project.json`), `selection.c`, `setup.c`, `matlib.c`, the eleven `ops_*.c` handler files, `static_model.c`/`static_run.c`/`static_io.c`/`static_quantities.c`/`static_shape.c` (the shape sensitivity of `analysis_run`, added 2026-11-07), `thermal_model.c`/`thermal_run.c`/`thermal_io.c`/`thermal_checkpoint.c`, `contact.c`, `views.c`/`viewrender.c`, `study*.c` (7 files), `cli_local.c` (`openphysics-ctl` without a server: `study`, `doctor`), `runindex.c` (job records, run-directory locks, the index of the workspace's run directories), `results_probe.c`, `results_select.c`, `results_npz.c` and `npz.c` (GOALS.md G22 item 4) |
| Entry points | `ops_registry_init`, `ops_invoke`, `engine_create`, `jobs_submit`, `static_job_run`, `thermal_job_run`, `study_check`, `study_submit`, `cli_local_main` |
| Consumes | `src/core`, `src/geom`, `src/fem`, `src/render` |
| Provides | the 50 operations of `ops_schema.json` (contract 0.6.0), with the 26 of `src/mech/mech_ops_schema.json` merged in at start (76 over MCP, counted 2026-10-29), to `src/net` (socket, MCP), to `src/bin`, and to the app through `src/fembridge.c` |
| Tests | `tools/opstest.c` (operation layer), `tools/ctltest.c` (socket protocol), `tools/amtest.c` (control-to-solver path), `tools/evaltest.c` (evidence, roots, storage regressions), `tools/studyflow.py`, `tools/amflow.py`, `tools/thermflow.py`, `tools/transientflow.py`, `tools/restartflow.py`, `tools/contactflow.py`, `tools/chtflow.py`, `tools/mcptest.py`, `tools/resultstest.c` and `tools/resultsflow.py` (results that last, many points, npz) |
| State | implemented, verified, integrated, MCP |
| Neighbours | [`src/net`](#srcnet--control-socket-and-mcp), [`src/bin`](#srcbin--executables), [`src/fem`](#srcfem--finite-elements-and-time-integration), [`src/geom`](#srcgeom--geometry), [`src/render`](#srcrender--software-renderer), app bridge `src/fembridge.c` |

### Operations by handler file (all 45, from `ops_schema.json` and the `OPS_*_BINDINGS` tables)

| Handler file | Operations |
|---|---|
| `ops_project.c` | `capabilities_get`, `project_create`, `project_open`, `project_save`, `project_inspect` |
| `ops_geometry.c` | `geometry_import`, `geometry_place`, `geometry_diagnostics` |
| `ops_surface.c` | `surfaces_list`, `selection_create`, `selection_list`, `selection_delete`, `selection_preview` |
| `ops_view.c` | `view_render`, `view_pick` |
| `ops_setup.c` | `materials_list`, `material_define`, `material_assign`, `boundary_apply`, `boundary_list`, `boundary_remove` |
| `ops_mesh.c` | `mesh_generate`, `mesh_inspect` |
| `ops_contact.c` | `interface_define`, `interface_list`, `interface_remove`, `interface_preview` |
| `ops_analysis.c` | `setup_validate`, `analysis_run`, `job_status`, `job_cancel`, `job_checkpoint`, `job_pause`, `job_resume`, `job_list` |
| `ops_results.c` | `results_query`, `results_quantities`, `results_probe`, `results_render`, `results_export`, `results_interface` |
| `ops_study.c` | `study_check`, `study_run`, `study_evidence`, `study_replay` |
| `ops_transient.c` | no bindings of its own: it serves the transient side of `analysis_run`, `job_*` and `results_*` |

## `src/net` — control socket and MCP

| | |
|---|---|
| Purpose | The two remote transports over the same operations: a local Unix/TCP control socket with framing, limits, timeouts and authentication, and a transport-independent Model Context Protocol server core |
| Read first | [README](../../src/net/README.md), `ctlserver.h`, `mcp.h` |
| Key files | `ctlserver.c` (JSON-RPC over the socket, dispatch to `ops_invoke`), `ctlclient.c`, `mcp.c` (MCP lifecycle, `tools/list`, `tools/call` over an operation backend), `netutil.c` |
| Entry points | `ctl_server_start`, `ctl_request`, `mcp_session_create`, `mcp_handle_text` |
| Consumes | `src/core`, `src/ctl` (`ops_find`, `ops_invoke`) |
| Provides | remote access for `openphysics-server`, `openphysics-mcp`, `openphysics-ctl` |
| Tests | `tools/ctltest.c` (framing, partial reads, pipelining, malformed requests), `tools/mcptest.py` (protocol level) |
| State | implemented, verified, integrated, MCP |
| Neighbours | [`src/bin`](#srcbin--executables), [`src/ctl`](#srcctl--engine-operations-projects-jobs-studies) |

## `src/render` — software renderer

| | |
|---|---|
| Purpose | Headless images without OpenGL: triangle and line rasterisation with a depth buffer, bitmap text, colour maps and legends, so an agent can *see* geometry, selections and fields |
| Read first | [README](../../src/render/README.md), `swrender.h` |
| Key files | `swrender.c` (525 lines with its header) |
| Entry points | `sw_image_init`, `sw_camera_look`, `sw_camera_preset`, the `sw_draw_*` family |
| Consumes | `src/core` (PNG) |
| Provides | images to `src/ctl/viewrender.c` → `view_render`, `selection_preview`, `results_render`, `interface_preview` |
| Tests | `tools/rendertest.c` + `tools/pngcheck.py` |
| State | implemented, verified, integrated, MCP |
| Neighbours | [`src/ctl`](#srcctl--engine-operations-projects-jobs-studies), [`src/core`](#srccore--dependency-free-foundations) |

## `src/bin` — executables

| | |
|---|---|
| Purpose | The three headless programs. Thin: argument parsing, access roots, and one engine |
| Read first | [README](../../src/bin/README.md), `openphysics_mcp.c` |
| Key files | `openphysics_ctl.c` (client + `--embedded` local engine, `study`, `doctor` through `cli_local.c`), `openphysics_mcp.c` (stdio MCP, embedded engine or bridge to a server), `openphysics_server.c` (engine behind the control socket) |
| Entry points | `main` in each; `--help` in each |
| Consumes | `src/net`, `src/ctl` |
| Provides | `openphysics-ctl`, `openphysics-mcp`, `openphysics-server` |
| Tests | `tools/ctltest.c`, `tools/mcptest.py`, `tools/campaigntest.py`, `tools/mcplabtest.py` (the lab tools, `approve`, `setup_confirm`, `mech_component_remove`, `nozzle_design` against `build/propulsion`, the nozzle chain by name and a compensation job's picture; [GATES.md](../release/GATES.md#every-mcp-tool-exercised-criteria-of-2026-11-07-written-before-the-first-run)), every `*flow.py`, and `openphysics-ctl doctor` at the end of `make test`; `tools/mcpsizes.py` and `tools/schemaverdicts.py` for the served schemas ([compact schemas](../mcp-clients.md#compact-schemas-2026-11-07)) |
| Local tools (with `--lab`) | the lab, the headset, CAD, the outside engines, `lab_render`, `lab_probe` and the design chain `nozzle_design` (runs `build/propulsion design`), `nozzle_flow` and `nozzle_wall_loads` (run `tools/nozzle_flow.py`), `design_sweep` (runs `tools/design/sweep.py`); the campaign recorder in `mcp_campaign.c` files each under its stage, and `campaign_report` runs the lab's report scripts on a campaign (2026-11-08, [docs/campaign.md](../campaign.md#the-report-through-mcp-campaign_report-2026-11-07)); an answer that names a PNG by path under a read root carries it, at most two (`campaign_picture_paths`, the recorder's walk; `--no-inline-pictures`); the whole chain: [docs/design-pipeline.md](../design-pipeline.md). The long ones take `wait_seconds` and run in the background, followed by `run_status` (2026-11-04, [docs/mcp-clients.md](../mcp-clients.md#background-runs-of-the-long-tools-2026-11-04)); `--profile design` is the name table `mcp_profile.h` |
| State | implemented, verified, integrated, MCP |
| Neighbours | [`src/net`](#srcnet--control-socket-and-mcp), [`src/ctl`](#srcctl--engine-operations-projects-jobs-studies) |

## `src/` (root files) — the fluid tunnel and the app

| | |
|---|---|
| Purpose | The real-time 3D lattice Boltzmann water tunnel and the native macOS application that hosts both the fluid and the solid workspace |
| Read first | [README](../../src/README.md), `lbm.h`, `sim.h`, `app.h`, `fembridge.h` |
| Key files | `lbm.c` (D3Q19 fused stream-collide, regularised BGK + Smagorinsky LES), `sim.c` (units, placement, solver thread, snapshots, forces), `main.c` (entry point and frame loop), `render.c` (OpenGL 4.1), `ui.c`/`hud.c`/`console.c`/`commands.c` (immediate-mode UI and in-app terminal), `vis_fields.c`/`vis_stream.c`/`vis_iso.c`/`visworker.c` (CPU visualisation), `platform_macos.c` (Cocoa/OpenGL in plain C), `fembridge.c` (**the app calls the same operations agents call**, through `ops_invoke`), `common.c`, `threads.c` |
| Entry points | `./openphysics` (see `main.c`), the in-app terminal (`commands.c`), `fembridge.c` → `ops_invoke` |
| Consumes | `src/geom` (voxelisation, shapes), `src/ctl` (through `fembridge.c`), `src/core` |
| Provides | the human interface; the fluid solver also feeds `src/fem/flow.c` |
| Tests | `tools/uicheck.py` (`make test-ui`, clicks every control through the real input path), `tools/vistest.c`, `tools/lbmbench.c`, `tools/gltest.c` (developer targets, [GEMS.md](GEMS.md)); the fluid solver has no closed-form suite in `make test` |
| State | implemented, integrated; **fluid: not reachable through MCP**, and its benchmarks live in [../water-tunnel.md](../water-tunnel.md) (from that document, not checked) |
| Neighbours | [`src/ctl`](#srcctl--engine-operations-projects-jobs-studies) through `fembridge.c`, [`src/geom`](#srcgeom--geometry) |

## `python/`: the Python client

| | |
|---|---|
| Purpose | Drive the engine and read its results from Python without an MCP host: a typed client of `openphysics-mcp` and readers of the result files. In the repository only (not on PyPI, the owner's decision) |
| Read first | [docs/python.md](../python.md), `python/openphysicsai/client.py` |
| Key files | `openphysicsai/session.py` (the raw JSON-RPC sessions: stdio, the client `tools/mcptest.py` tests the server with, moved here; HTTP to `tools/mcp_http.py`), `openphysicsai/client.py` (`Client`, `Result`, `Image`, `ToolError` and the other errors, `job_wait`, `call_long`, campaign helpers), `openphysicsai/readers.py` (`read_npz`, `read_nvr`, `read_npy` with the standard library or NumPy; `LabFile`, which `tools/labread.py` re-exports), `pyproject.toml` |
| Consumes | `openphysics-mcp` (stdio) or `tools/mcp_http.py` (HTTP); the files of [results-npz.md](../contracts/results-npz.md), [analysis.md](../analysis.md#run-directory) and `src/lab/labio.h` |
| Provides | `from openphysicsai import Client`; `tools/mcptest.py`'s `Client` (53 importers), `tools/agent_standin.py` and the `Server` of `tools/pipeline/coldgas_nozzle.py` are built on it |
| Tests | `tools/pyclienttest.py` (with the scripted server `tools/pyclient_fake.py`), `tools/mcptest.py`, `tools/campaigntest.py` B11 |
| State | implemented, verified, integrated (a client of the MCP server, not one of its tools) |
| Neighbours | [`src/bin`](#srcbin--executables), [`tools/`](#tools--tests-verification-flows-and-developer-utilities) |

---

## `tools/` — tests, verification flows and developer utilities

| | |
|---|---|
| Purpose | Everything that checks the project, plus the packaging and install scripts and a few benchmarks |
| Key files | C suites: `coretest.c`, `surftest.c`, `meshtest.c`, `femtest.c`, `thermtest.c`, `tsteptest.c`, `orchtest.c`, `advtest.c`, `evaltest.c`, `rendertest.c`, `opstest.c`, `ctltest.c`, `amtest.c`, `tettest.c`, `dyntest.c`, `topotest.c` (the MBB beam and short cantilever of the published 99-line problem, a 3D box against a centred hole; since 2026-10-22 the optimiser's additions (T5) and the multigrid solver against the direct one (T6)), `gendesign.c` (added 2026-10-22: the titanium engine-mount bracket the optimiser grows for the generative-design film, its surfaces and checks; [tools/render/README.md](../../tools/render/README.md#generative-design)). Python flows over MCP: `mcptest.py`, `amflow.py`, `thermflow.py`, `transientflow.py`, `restartflow.py`, `contactflow.py`, `chtflow.py`, `studyflow.py`. Utilities: `pngcheck.py`, `uicheck.py`, `embed.c` (JSON → C array at build time), `package.sh`, `install_test.sh`, `ccx_crosscheck.py` (CalculiX comparison), `linkcheck.py` and `check.sh` (the quality gate). Developer-only: `gltest.c`, `lbmbench.c`, `geomtest.c`, `vistest.c`, `showcase.sh`, `wall_study.sh`, `*.nav` scripts (`walkthrough_tet.nav`, added 2026-09-19, is the structural walkthrough on tetrahedra: `python3 tools/uicheck.py --walkthrough-tet` or the command in `docs/app/tet-comparison.md`); `gallery.nav`, `gallery_bracket.nav`, `gallery_bracket_print.nav`, `gallery_three.nav` (the scripts that render every picture of `docs/images/GALLERY.md` in the app, each under ten minutes) and `topowalk.nav` (optimise, export the STL, import it, run the LPBF build); `tetcompare.py` (voxels against TET10 on the filleted bracket and the assembly, figures into `docs/app/`); `demo_playback.nav` (added 2026-09-18) runs a real thermomechanical analysis on the sample bracket and plays it back sectioned: `./openphysics --workspace /tmp/openphysics-playback --exec 'exec tools/demo_playback.nav'`. `Info.plist` is copied into the bundle by `make app` |
| Consumes | the binaries and the C objects |
| Provides | `make test`, `make test-ui`, `make check`, the release package |
| State | implemented; `make test` runs 18 of them, the rest are listed in [GEMS.md](GEMS.md) |
| Neighbours | every module; [ADDING_A_TEST](../release/ADDING_A_TEST.md) explains where a new case goes |

## `docs/` — documentation

| | |
|---|---|
| Purpose | Guides for humans and agents |
| Key files | [analysis.md](../analysis.md) (structural/thermal walk-through), [water-tunnel.md](../water-tunnel.md) (fluid app), [control-protocol.md](../control-protocol.md) (socket), [mcp-clients.md](../mcp-clients.md) (client set-up), `release/` (the eleven release documents, shipped in the package), `map/` (this map), `design/` ([certificate.md](../design/certificate.md)), `images/` (the README renders) |
| State | implemented; `docs/release/*` is the packaged documentation set |
| Neighbours | [AGENTS.md](../../AGENTS.md) links all of them |

## `examples/` — runnable inputs

| | |
|---|---|
| Purpose | Ready-made inputs: the bracket comparison study used by the release example and by `studyflow.py`, and four fluid `.nav` terminal scripts |
| Key files | `bracket_comparison/` (`study.json`, `make_geometry.py`, `geometry/*.stl`, `expected_output/` with the evidence record and previews, `README.md`), `glider_polar.nav`, `karman_street.nav`, `roughness_study.nav`, `my_model.nav` |
| Entry points | `./openphysics-ctl study run examples/bracket_comparison/study.json --dir <out>`; in the app: `exec examples/glider_polar.nav` |
| Tests | the bracket example is re-run and compared bitwise by `tools/install_test.sh` against the packaged copy of its expected output, which `tools/package.sh` makes again with the packaged binaries (the `expected_output/` folder here is the 0.3.0-rc2 record) |
| State | implemented, verified (the study), integrated; the `.nav` scripts are app-only and are listed in [GEMS.md](GEMS.md) |
| Neighbours | [`release/`](#release--packaging-readiness-and-the-independent-evaluation), [`src/ctl`](#srcctl--engine-operations-projects-jobs-studies) |

## `models/` — built-in geometry

| | |
|---|---|
| Purpose | Ten STL bodies used by the fluid app's scenes and by tests: `ahmed.stl`, `airfoil.stl`, `cube.stl`, `cylinder.stl`, `glider.stl`, `plate.stl`, `sphere.stl`, `submarine.stl`, `torus.stl`, `wing.stl` |
| Origin | written by this project's own geometry code (their STL header reads "NAVIER binary STL", the name before 2026-10-21), see [../../release/DISTRIBUTION_INVENTORY.md](../../release/DISTRIBUTION_INVENTORY.md) §2 |
| Entry points | in the app: `scene car`, `scene glider`, …; as input to any analysis |
| State | implemented, integrated; listed in [GEMS.md](GEMS.md) because nothing but the app's scene table references them |
| Neighbours | [`src/`](#src-root-files--the-fluid-tunnel-and-the-app), [`src/geom`](#srcgeom--geometry) |

## `release/` — packaging, readiness and the independent evaluation

| | |
|---|---|
| Purpose | The release candidate's evidence: what was tested, what is open, and the independent evaluation of rc1 that produced rc2 |
| Key files | [READINESS.md](../../release/READINESS.md) (rc1 assessment), [GAP_ASSESSMENT.md](../../release/GAP_ASSESSMENT.md), [DISTRIBUTION_INVENTORY.md](../../release/DISTRIBUTION_INVENTORY.md) (inventory + 8 open licensing decisions), `reference_cases/CRITERIA.md`, `evaluation/` (the whole independent evaluation: [EVALUATION_REPORT.md](../../release/evaluation/EVALUATION_REPORT.md), `EVALUATION_RECORD.md`, `CRITERIA-independent.md`, `independent/` CalculiX decks and scripts, `ai-client/` graded sessions, `user-test-kit/`, `physical/`, `baseline-rc1/`) |
| Entry points | `tools/package.sh` builds the package; `tools/install_test.sh <tarball>` installs and checks it |
| Tests | `install_test.sh` (27 checks, from that script's own output, not re-run here) |
| State | implemented; the AI-client evaluation is graded "not dependable yet" ([EVALUATION_REPORT.md](../../release/evaluation/EVALUATION_REPORT.md) §4) |
| Neighbours | [`tools/`](#tools--tests-verification-flows-and-developer-utilities), [`examples/`](#examples--runnable-inputs), [certificate.md](../design/certificate.md) builds on the evidence record |
| Note | **This branch does not modify `release/evaluation/**` or `dist/`.** |

## `Thermal Sim/` — the thermal module's own record

| | |
|---|---|
| Purpose | Not code: the thermal work's theory, capability matrix, verification logs and demonstration studies. The code lives in `src/fem/thermal*.c` and `src/ctl/thermal_*.c` |
| Key files | [README.md](../../Thermal%20Sim/README.md), [STATUS.md](../../Thermal%20Sim/STATUS.md) (checkpoint), `docs/theory.md`, `docs/capability-matrix.md`, `docs/audit.md`, `docs/baseline/`, `verification/`, `examples/` |
| State | (from `Thermal Sim/STATUS.md`, not checked) implemented and verified; the capability matrix marks each feature unavailable / experimental / verified / validated |
| Neighbours | [`src/fem`](#srcfem--finite-elements-and-time-integration), [`src/ctl`](#srcctl--engine-operations-projects-jobs-studies) |

## `dist/`, `OpenPhysicsAI.app/`, `build/`

| | |
|---|---|
| `dist/` | the rc1 and rc2 release packages with their `.sha256`. **Not touched by this branch**; rc1 must stay byte-identical |
| `OpenPhysicsAI.app/` | the macOS bundle produced by `make app`; reported stale against `./openphysics` (not checked here) |
| `build/` | build output: `build/obj`, `build/gen` (embedded schema and materials), the test binaries, and `build/asan` from `make check` |

---

## `src/mech/` and `src/ctl/print_analysis.*`: mechanics and print simulation (merged into main 2026-09-18)

Not in `main`. Read from a private working copy (branch `rebaseline-release`, last commit `9639919`) and from the
untracked port in the `am-process` worktree, on 2026-09-17. Described here so that it is not rebuilt from scratch.

| | |
|---|---|
| Purpose | Rigid multibody dynamics with joints, contact and friction; actuators, controllers and sensors; flexible bodies by Craig–Bampton reduction; modal and transient structural response; orthotropic printed materials; load transfer to the FEM mesh; and a layer-by-layer FFF print simulation |
| Key files | `src/mech/` (41 files, ~18,600 lines): `multibody.c`, `contact.c`, `assembly.c`, `mechsim.c`, `mechspec.c`, `massprops.c`, `flexbody.c`, `modal.c`, `ortho.c`, `loads.c`, `mech_ops.c` + `mech_ops_schema.json` (its own operations), `mmath.c`, `urdf.c`/`xml.c`, **`fffprint.c`/`fffprint.h`** (deposition plan, activation, incremental thermo-elastic stress, bed release; since 2026-09-19 homogenised supports in its heat model and stress history, removed after the release), **`support_cell.c`/`support_cell.h`** (added 2026-09-19: block, thin wall, cone, tree and lattice support patterns, their unit cells solved for the orthotropic stiffness by periodic homogenisation, the conduction and the surface per volume, [supports.md](../contracts/supports.md)), `lpbf.c` (the inherent-strain build; anisotropic support elements by `lpbf_set_elem_D`, tear-off forces by `lpbf_element_forces`) |
| Entry points | `mech_ops_schema.json` operations; `tools/mechtest.c`, `tools/mechflow.py`, `tools/printflow.py` (independent MCP client: a small PLA wall printed end to end, refusals, reopen, energy balance and release equilibrium), `tools/mechbench.c`; `demo/run_bridge_print.sh`, `demo/am_print.c`, `demo/build_arm_demo.py` |
| Consumes | the verified core unchanged: `src/fem/thermal.c` element activation, `src/fem/solid.c` per-element modulus scale and initial strain, `src/geom/hexmesh.c` |
| Tests | `tools/mechtest.c`: "235 passed, 0 failed" including `test_fff_print` (8 checks) (from the commit message of `9639919`, **not re-run here**) |
| State | implemented, verified (`mechtest` 237, `mechflow` 214, `printflow` 82, all passing on main 2026-09-18), integrated, reachable through MCP (`mech_*` operations, 22, contract navier-mech 0.6.0, and the `fff_print` job kind); results carry `elem_birth` for the app's growing-part display; NOT validated against any measured print |
| Superseded | `demo/print_player/player.html`, a browser viewer for print results, rejected by the owner on 2026-09-17: results belong in the native app ([VISION.md](../../VISION.md), [HISTORY.md](HISTORY.md)) |
| Neighbours | [`src/fem`](#srcfem--finite-elements-and-time-integration), [`src/ctl`](#srcctl--engine-operations-projects-jobs-studies) |

## `src/lab` — the physics lab (added 2026-09-25)

| | |
|---|---|
| Purpose | new physics domains, each a plain C library with no UI, writing one result format: compressible flow with adaptive mesh refinement and cut-cell bodies (`src/lab/gas`), room acoustics (`src/lab/acoustic`), impact of metals on a mesh and, for hypervelocity, with particles (`src/lab/impact`), orbits (`src/lab/orbit`), electromagnetism (`src/lab/em`), flow past bodies in 2D and on the GPU in 3D (`src/lab/flow`), heat and flow with conjugate heat transfer (`src/lab/heat`), magnetostatics for motors and shields in 2D and 3D, eddy currents (`src/lab/magnet`), light near a black hole (`src/lab/relativity`), water with a free surface (`src/lab/water`), brittle fracture by peridynamics (`src/lab/fracture`), thin sheets (`src/lab/sheet`), metal melting with Marangoni flow (`src/lab/melt`), fluid-structure interaction (`src/lab/fsi`), fire and rooms by low-Mach flow (`src/lab/fire`), the multigrid Poisson solver (`src/lab/mg`), batteries (`src/lab/battery`), gears and elastic parts in contact (`src/lab/mechanism`). What each computes, how it was verified and what to read first: [PHYSICS.md](PHYSICS.md) |
| Read first | [README](../../src/lab/README.md), `labio.h`, `lab_domains.h`, then each domain's header |
| Built by | `src/lab/lab.mk`, joined to `CORE_SRC`; `make lab` builds `build/labrun`, `build/labfilm`, `build/labprobe`, `build/labxr` |
| Tests | `tools/labtest.c` (format), `tools/gastest.c` (G1 to G8), `tools/actest.c` (A1 to A4), `tools/imptest.c` (I1 to I5), `tools/orbtest.c` (O1 to O4), `tools/emtest.c` (E1 to E3), `tools/flowtest.c` (F1, F2), `tools/sphtest.c` (S1 to S3), `tools/hftest.c` (H1 to H5), `tools/mgtest.c` (M1 to M7), `tools/rttest.c` (R1 to R4), `tools/wtest.c` (W0 to W2; W0 alone in `make test-fast`, the rest take minutes); all in `make test-fast` |
| State | implemented, verified against closed forms and balances; reachable from the command line (`build/labrun`) and from the app (`lab open`, `lab run`: `src/labapp.c` with retained 3D geometry in `src/lab/labscene.c` and GPU rendering in `src/labgpu.c`; other results use `src/lab/labview.c`, which `tools/labfilm.c` also uses); in a Meta Quest through `src/lab/labxr.c` and `build/labxr`, frame by frame as the window shows them ([docs/xr.md](../xr.md)); not yet from MCP |
| Docs | [docs/lab/README.md](../lab/README.md) |

### Printing and plugin verification additions (2026-10-03)

`tools/mcp_http.py` adapts the native stdio MCP server to bounded loopback Streamable HTTP; it does not compute physics.
`tools/mcp_http_test.py` is an independent HTTP client checking lifecycle, state, annotations, schemas and transport bounds.
Both are described in [the client guide](../mcp-clients.md). `make test-plugin` runs both transport suites.
`make test-printing` runs analytic printing checks, mesh checks and the complete FDM/LPBF MCP workflows.
`tools/demo_printing.py --capture --film` computes a small open-cell FDM/LPBF example, waits for both real jobs,
and records native views and replay frames with their inputs and numerical summaries. It uses demonstration materials
and explicitly inferred process choices, not measurements. See [the application guide](../analysis.md#in-the-application).

`tools/printing_refinement.py` compares three fixed-setup mesh levels and three FDM thermal substep counts through
the native MCP operations. It records criteria and amendments explicitly, including an invalid zero-net-reaction
normalization found on its first run. The study is numerical self-convergence, not experimental validation.

## `src/web`: the lab in a web page (added 2026-10-07)

| | |
|---|---|
| Purpose | the physics lab compiled to WebAssembly for the website's lab page (`site/lab/`): the same solvers and renderer as `build/labrun` and `build/labfilm`, run in the visitor's browser on one core |
| Read first | [README](../../src/web/README.md), `labweb.c` (the module's functions), then `site/lab/wasi.js` and `site/lab/worker.js` |
| Built by | `tools/web_build.py` with wasi-sdk, from a `git archive` of the branch the site describes (`origin/main`), into `build/web/site/lab/`; `tools/site_build.py` copies it into the site and refuses a module not built and checked from that commit |
| Tests | `python3 tools/web_build.py --check`: every scenario of the page in WebAssembly (Node, through the page's own WASI layer, `tools/web_run.mjs`) and natively from the same sources on one thread, compared |
| State | implemented; checked against the native build of the same sources |
| Neighbours | uses [`src/lab`](#srclab--the-physics-lab-added-2026-09-25), `src/core`, `src/render`, `src/fem`, `src/geom`; `src/threads.c` is replaced by `threads_serial.c` |

## The job queue: `src/ctl/queue*.c` and `src/bin/openphysics_queue.c` (added 2026-10-08)

| | |
|---|---|
| Purpose | one daemon per user that runs submitted commands within a budget of cores and memory, by priority class, with a crash-safe journal, each job under a supervisor of its own; estimates of an analysis's memory and time from the machine's history |
| Read first | [docs/queue.md](../queue.md), `src/ctl/queue.h`, then `queue_internal.h` (the files of a job attempt) |
| Key files | `queue.c` (budget, scheduler, journal, protocol, daemon loop), `queue_proc.c` (process identity and trees, the supervisor), `queue_estimate.c` (estimates), `queue_cli.c` (`openphysics-ctl queue`), `src/bin/openphysics_queue.c` |
| Entry points | `queue_daemon_main`, `queue_supervise_main`, `queue_schedule`, `queue_estimate`, `queue_cli_main` |
| Provides | `openphysics-queue`; `openphysics-ctl queue submit, status, cancel, wait, budget, estimate`; JSON-RPC methods `queue.*` on its socket; `tools/run_queue.py --via-queue`; the LaunchAgent template and scripts in `tools/queue/` |
| Tests | `./build/queuetest` (scheduler properties), `python3 tools/queuetest.py` (real processes), `python3 tools/queuetest.py --estimates` (detached); `make test-queue` |
| State | implemented, verified (see docs/queue.md), integrated with `openphysics-ctl` and the overnight runner; not reachable through MCP; the LaunchAgent is written but not installed |
| Neighbours | `src/core` (JSON, paths, errors), `src/net` (`netutil`, `ctlclient`), [`src/bin`](#srcbin--executables) |

## `src/cad`: printed-part geometry (added 2026-10-08)

| | |
|---|---|
| Purpose | parts made here instead of only imported: exact solids from a feature list with Open CASCADE (`cadpart.cpp`: primitives, sketches extruded and revolved, booleans, patterns, fillets, chamfers, shells; anyone's STEP file as a feature, read in its own unit, its solids counted and checked, finished by ShapeFix on every import with its named repairs and any gap wider than 0.01 mm taken only with `heal`; edges and faces chosen by selectors; every feature measured; STEP and STL out) and a part's skin and lattice core as one signed-distance level set made by Manifold (`lattice.cpp`: gyroid, Schwarz P, diamond, BCC, octet; a wall or a solid fraction; closed and manifold by construction, measured, cross-sections, enclosed voids counted and drained) and whether a part can be printed (`printcheck.cpp`: overhangs and their support along any build direction, thin walls, enclosed voids with their ways out; `cadmesh.cpp` reads, joins and pairs the triangles both use) and a core's cell homogenised (`lattice_cell`, through `support_cell_stiffness` of `src/mech/support_cell.c`) |
| Read first | [docs/cad.md](../cad.md), `cadpart.h`, `lattice.h`, then `src/bin/openphysics_cad.cpp` |
| Built by | `tools/build_cad.py` fetches and builds Open CASCADE 7.9.3 and Manifold 3.5.4 (with CMake 3.31.12 on macOS, the distribution's on Linux) into `~/.openphysicsai/third_party/`, once per machine for every copy of the repository (pinned checksums, [THIRD_PARTY.md](../THIRD_PARTY.md)); `src/cad/cad.mk` links them statically into `build/openphysics-cad` only, a program of its own that openphysics-mcp's `cad_*` tools run; plain `make` builds it |
| Tests | `make test-cad`: `tools/cadtest.cpp` (the libraries, C1 to C5 and M1, M2), `tools/cadparttest.py` (P1 to P19; P14 to P19 a STEP file as a feature), `tools/cadlatticetest.py` (L1 to L7, about 100 s), `tools/cadprinttest.py` (K1 to K7, about four minutes), `tools/cellstifftest.c` and `tools/cadcelltest.py` (H1 to H7 and 5b, about four minutes), `tools/specimentest.cpp` and `tools/cadspecimentest.py` (S1 to S4, about ten minutes, run detached); `tools/cadagenttest.py` through openphysics-mcp (A1, A2, A4: a STEP part through a tet mesh and a static analysis; A3 with `--real-model` spends a few cents) |
| State | implemented and verified against closed forms (GOALS.md G23 steps 1 to 4, 2026-10-08), reachable through MCP; printability (step 6) verified, drain holes included; not in the app's window or the headset yet; the lattice core's strength not modelled yet (step 5) |
| Neighbours | uses `src/core` (JSON); its STL enters a project through `geometry_import` ([`src/geom`](#srcgeom--geometry)) |

## `tools/design`: design sweeps (added 2026-10-29)

| | |
|---|---|
| Purpose | many design iterations in one call: the MCP tool `design_sweep` runs a template of tool calls (typically `cad_part`, `cad_check`, then `geometry_import`, `mesh_generate`, `analysis_run`, `results_quantities` or `lpbf_build_run`) with named parameters substituted, sampled by a grid or a Latin hypercube or optimised by CMA-ES or a Bayesian optimiser, with objectives and constraints as expressions over the calls' answers; answers with the table of every evaluation, the best point or the Pareto set and files |
| Read first | [docs/design-sweep.md](../design-sweep.md), then `tools/design/sweep.py` (the program `openphysics-mcp` runs: the expression language, the nested MCP session, the run and the answer), `tools/design/optim.py` (Latin hypercube, grid levels, Jacobi eigenvalues, CMA-ES; pure Python) and `tools/design/bo.py` (the numpy Bayesian optimiser) |
| Built by | nothing: Python 3 (numpy only for `sampler.kind` `bo`); the hook is one `LOCAL_TOOLS` entry and one function in `src/bin/openphysics_mcp.c` |
| Tests | `make test-design`: `tools/design/sweeptest.py` (D1 to D8: stratification, grids, expressions, eigenvalues, CMA-ES and the Bayesian optimiser on analytic functions, sweeps through the nested session on a stub server, and CAD sweeps against closed forms where Open CASCADE is built) |
| State | implemented and verified (criteria in the test's header, 2026-10-29); reachable through MCP with `--lab`; sweeps run one after another or on up to four nested servers, in the foreground of one tool call (no detached mode yet) |
| Neighbours | calls [`src/cad`](#srccad-printed-part-geometry-added-2026-10-08) and the engine's operations through `openphysics-mcp`; the physics lab and LPBF tools are reached the same way |
