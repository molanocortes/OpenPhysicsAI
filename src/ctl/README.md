# `src/ctl/` — engine, operations, projects, jobs, studies

The headless application core and the largest module (53 files, ~19,800 lines). Everything an agent, the command line
or the app can do arrives here as one of the **50 typed operations** of `ops_schema.json` (contract 0.6.0), or one of the 26
of mechanics merged in from `src/mech/mech_ops_schema.json`.

Up: [module map](../../docs/map/MODULES.md#srcctl--engine-operations-projects-jobs-studies) ·
request path: [DATAFLOW.md](../../docs/map/DATAFLOW.md) · [AGENTS.md](../../AGENTS.md).

## Read first

| File | What it gives you |
|---|---|
| `ops.h` / `ops.c` | the registry and `ops_invoke`: schema validation with defaults, the engine lock, idempotent replay, revision checks, dispatch; the served schemas of tool lists (`ops_served_schema`, `ops_list_entry`: a key shared with a sibling as "as in SIBLING"), `ops_validate` (the validation alone; one check, `check_request`, gives it and `ops_invoke` the same message) and the request log `OPENPHYSICS_REQUEST_LOG` ([compact schemas](../../docs/mcp-clients.md#compact-schemas-2026-11-07)) |
| `ops_schema.json` | **the contract itself** — every operation, its input schema, its title and description. Embedded into each binary at build time |
| `engine.h` / `engine.c` | engine lifetime, access roots (nothing outside them can be read or written), revisions, change journal |
| `project.h` / `project.c` | the persisted project: bodies with units and placement, patches, selections, setup entries, `project.json` |
| `study.h` + `study_*.c` | comparison studies and the Engineering Evidence Record — the seed of the [certificate](../../docs/design/certificate.md) |

## The rest, by job

- **Handlers** (one file per area, each with an `OPS_*_BINDINGS` table):
  `ops_project.c`, `ops_geometry.c`, `ops_surface.c`, `ops_view.c`, `ops_setup.c`, `ops_mesh.c`, `ops_contact.c`,
  `ops_analysis.c`, `ops_results.c`, `ops_study.c`, and `ops_transient.c` (no bindings of its own: it serves the
  transient side of `analysis_run`, `job_*` and `results_*`).
- **Static structural:** `static_model.c` (assembly + validation), `static_run.c` (the job), `static_io.c`
  (`results.nvr`, VTU, CSV), `static_quantities.c` (engineering quantities, each with one stated definition),
  `static_shape.c` (`analysis_run` `sensitivity`: what the shape sensitivity covers, its loads as it defines them, the
  gradient after the solve by `src/fem/shapesens.h`, its surface density and summary block; docs/analysis.md "Shape
  sensitivity", 2026-11-07).
- **Transient thermal:** `thermal_model.c`, `thermal_run.c`, `thermal_io.c` (`results.nvt`), `thermal_checkpoint.c`
  (durable checkpoints, bit-for-bit resume), `contact.c` (thermal interfaces).
- **Steady thermal:** `steady_run.c` (the `steady_thermal` and `steady_thermomechanical` job: one steady solve of the
  same case, the structure on it, the energy balance in watts; the result is one stored state of `results.nvt`).
- **Metal printing (LPBF):** `lpbf_build.c` (the inherent-strain build, job kind `lpbf_build`), `lpbf_calibrate.c`,
  `lpbf_results.c` (the sourced strain library `lpbf_strains.json`, element tensors, principal stresses, distortion of
  any part; [lpbf-build.md section 15](../../docs/contracts/lpbf-build.md), tested by `tools/lpbfresultstest.c`).
- **Selection and setup:** `selection.c` (queries, hashing, revalidation against a geometry revision; `tag` and
  `tag_prefix` select surface tags), `stltags.c` (the sidecar `NAME.stl.tags.json` that names an STL's tag ids,
  [docs/contracts/stl-tags.md](../../docs/contracts/stl-tags.md)), `bctable.c` (convection, heat flux and pressure as
  tables along an axis, a direction or a polyline: parsing, evaluation at a face point's true position, exact integrals
  over the STL triangles; [docs/analysis.md](../../docs/analysis.md#surface-tags-selections-by-tag-and-values-that-vary-along-the-part)), `setup.c`,
  `matlib.c` (material records with provenance; the built-in library is **demonstration data**, labelled as such).
- **Views:** `views.c` (camera cache, ray picking), `viewrender.c` (project and field images).
- **Jobs:** `jobs.c` — one worker thread, queue, progress, cancel, pause, resume.
- **Results that last and arrays out** (GOALS.md G22 item 4): `runindex.c` (each run directory's job record `job.json`,
  the lock its live owner holds, and the index of the run directories of the open project and the workspace that
  `job_list`, `job_status` and the result operations read), `results_select.c` (a selection made after a run, mapped onto
  the job's mesh at query time), `results_probe.c` (up to 100 000 points per call located with a grid, the full stress
  tensor, `.npy`/`.csv` output), `results_npz.c` and `npz.c` (`results_export` format `npz`, a NumPy archive written in C:
  [docs/contracts/results-npz.md](../../docs/contracts/results-npz.md)).
- **Command line without a server:** `cli_local.c` — `openphysics-ctl study …` and `openphysics-ctl doctor`.
- **The machine-wide job queue** (`openphysics-queue`, [docs/queue.md](../../docs/queue.md)): `queue.h` (the interface),
  `queue.c` (budget, scheduler, journal, protocol, the daemon's loop), `queue_proc.c` (process identity, a job's
  process tree, the supervisor), `queue_estimate.c` (memory and time of an analysis), `queue_cli.c`
  (`openphysics-ctl queue`). Tests: `tools/queuetest.c`, `tools/queuetest.py`.

## Talks to

- [`net/`](../net/README.md) and [`bin/`](../bin/README.md) — the transports that call `ops_invoke`.
- [`fem/`](../fem/README.md) — the solvers a job runs.
- [`geom/`](../geom/README.md) — geometry, patches, the hex mesh.
- [`render/`](../render/README.md) — images for `view_render`, `selection_preview`, `results_render`.
- [`../fembridge.c`](../README.md) — the app, through the same operations.

## Tests

```bash
make headless
./build/opstest ./build/ctltest ./build/amtest ./build/evaltest
./build/resultstest            # job records and locks, the NumPy writer, point location, 100 000 points on 200 000 elements
python3 tools/resultsflow.py   # results across sessions, later selections, full tensors, many points, npz (G22 item 4)
./build/steadytest             # steady_thermal and steady_thermomechanical through the operations
python3 tools/mcptest.py       # protocol level
python3 tools/amflow.py        # the complete structural path over MCP
python3 tools/studyflow.py     # comparison studies and the evidence record
./openphysics-ctl doctor            # self-diagnosis including a reference solve
```

## Rules this module enforces

1. **Never guess.** A missing unit, material source or mounting is an error or a blocking question, never a default
   that changes the answer. Defaults that do not change the ranking become recorded assumptions with their provenance.
2. **Everything is hashed.** Run specifications, geometry and evidence records carry SHA-256 so a result can be traced
   and replayed.
3. **Results are immutable** once written, which is why result operations run without the engine lock.
4. **No strength or safety statement** is produced anywhere in this module; see
   [../../docs/design/certificate.md](../../docs/design/certificate.md) for what a graded certificate would need.
