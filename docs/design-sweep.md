# design_sweep: many design iterations in one call

An agent that designs a part asks the same question many times with one number changed: how thick must the wall be, how
long the throat, which radius still prints without support. `design_sweep` (an `openphysics-mcp` tool, with `--lab`) takes
the calls that answer the question once, as a **template** with named **parameters**, and runs them for many parameter
values: sampled on a grid or a Latin hypercube, or chosen one after another by an optimiser. Objectives and constraints
are expressions over the calls' answers. The answer is the table of every evaluation, the best point (or the Pareto set),
and the files.

Status (2026-10-29): implemented and verified against closed forms and analytic functions
([Verification](#verification)); reachable through MCP; run in the foreground of one tool call.

## An example that was run

A tube, 30 mm long, turned from a rectangle in the xz plane about z; the smallest volume that still passes a flow area
of 800 mm^2 (a demonstration value, like the 0.8 mm minimum wall and the 45 degree overhang limit: ask for the real ones)
and needs no support when printed upright:

```json
{"name": "tube-min-volume",
 "parameters": [{"name": "r_mm", "min": 8, "max": 25, "unit": "mm"}, {"name": "w_mm", "min": 0.5, "max": 4, "unit": "mm"}],
 "template": [
   {"id": "part", "tool": "cad_part", "args": {"name": "${_id}", "model": {"features": [
      {"id": "s", "op": "sketch", "plane": "xz",
       "points_mm": [["${r_mm}", 0], ["${r_mm + w_mm}", 0], ["${r_mm + w_mm}", 30], ["${r_mm}", 30]]},
      {"id": "body", "op": "revolve", "sketch": "s", "axis": "z"}], "result": "body"}}},
   {"id": "chk", "tool": "cad_check", "args": {"name": "${_id}-chk", "part": "${_id}", "process": "powder_bed_fusion",
      "overhang_deg": 45, "min_wall_mm": 0.8}}],
 "outputs": {"volume_mm3": "part.part.volume_mm3", "flow_area_mm2": "pi * r_mm ** 2"},
 "objective": {"expr": "volume_mm3", "sense": "min"},
 "constraints": ["flow_area_mm2 >= 800", "w_mm >= 0.8", "not chk.needs_support"],
 "sampler": {"kind": "bo", "seed": 1}, "max_evaluations": 40}
```

With the Bayesian optimiser this took 22 s on the Mac (40 evaluations, 11 of them feasible) and ended at r = 15.9589 mm,
w = 0.80000 mm, volume 2466.87 mm^3; the closed-form optimum (r = sqrt(800 / pi), w = 0.8) is 2466.68 mm^3, 7.5e-5
below. The same problem by CMA-ES with 120 evaluations (25 s, 90 feasible) ended 24 per cent above it: see
[Choosing a sampler](#choosing-a-sampler).

## The request

| key | meaning |
|---|---|
| `name` | lowercase letters, digits, `_`, `-`; the folder `<lab results>/design/<name>/` and (through `${_id}`) the names of the evaluations' own files |
| `parameters` | `[{name, min, max, unit}]`, one to 40; `integer: true` rounds, `log: true` samples evenly in the logarithm (min above 0), `levels` is this parameter's grid levels. The unit is recorded, never converted: put it in the name (`r_mm`) |
| `derived` | `{name: expression}`, values computed from the parameters before the calls (`"r_out_mm": "r_mm + wall_mm"`) |
| `template` | `[{id, tool, args, timeout_s?}]`, one to 24 steps run in order for every evaluation, each a tool of the same server (`cad_part`, `cad_check`, `cad_lattice`, `project_create`, `geometry_import`, `mesh_generate`, `analysis_run`, `job_status`, `results_quantities`, `lpbf_build_run`, `lab_run`, ...). A step's answer is available to later steps and to the outputs under its `id` |
| `outputs` | `{name: expression}` scalar results, later ones may use earlier ones |
| `objective` / `objectives` | `{expr, sense: min or max}`; several objectives (grid or `lhs` only) give the Pareto set |
| `constraints` | expressions that must hold: `"a <= b"` and `"a >= b"` are measured by how far they are from holding (margin `a - b`), any other expression is true or false |
| `sampler` | `{kind: grid, levels: 4 or {name: n}}`, `{kind: lhs, n, seed, criterion: maximin or centred}`, `{kind: cmaes, seed, sigma0, popsize, start: {name: value}}`, `{kind: bo, seed}` |
| `max_evaluations` | at most 5000, default 100; a grid larger than it is refused |
| `time_budget_s` | default 600, at most 7200; no evaluation is started after it (one in flight finishes, at most `step_timeout_s`, default 300, per call) |
| `workers` | 1 to 4 nested servers working at once (grid, `lhs`, and each CMA-ES generation); the table does not depend on it |
| `table_rows`, `keep_steps` | rows of the table in the answer (default 60; the best ones first when there are more), and whether `evaluations.json` keeps every evaluation's raw answers (the first one's are always in the answer as `first_answers`) |

### Expressions

`${...}` in the template's strings, and every expression key, use one small language: numbers, the parameters, derived
values, step ids and outputs; `+ - * / // % **`, comparisons, `and or not`, `x if c else y`; `a.b` and `a[i]` into the
steps' answers; `abs min max sum len round sqrt exp log log10 sin cos tan atan atan2 hypot floor ceil pow radians degrees`
and `pi`, `e`. Nothing else: no imports, no attributes starting with an underscore, no calls of anything else. A string
that is only one placeholder (`"${r_mm}"`) becomes the value itself, a number stays a number; inside longer text it is
written in (`"run-${_id}"`). `_i` is the evaluation's number and `_id` is `<name>-0007`, a valid name for `cad_part`.
A tool's answer is given without its `{ok, value}` wrapper (`part.part.volume_mm3`, `chk.walls.thinnest_mm`). The first
call's answer names the fields: read `first_answers` in the answer of a first small sweep.

## Choosing a sampler

| | use it for | cost |
|---|---|---|
| `grid` | one to three parameters, a picture of the whole space, exact repeatable levels | levels^parameters evaluations |
| `lhs` | a first look at four or more parameters: n points with exactly one in each of the n strata of every axis (maximin keeps the most spread of 50 tries) | n |
| `bo` | expensive evaluations (a mesh, an analysis, a print) and constraints: a Gaussian process, expected improvement times the probability of feasibility (`tools/design/bo.py`, needs numpy), a few seconds of its own per step | tens of evaluations |
| `cmaes` | cheap evaluations and many of them (hundreds), rugged objectives; pure Python | hundreds |

Measured: on the tube above, `bo` reached the constrained optimum within 1.3e-4 in 40 evaluations (three seeds), `cmaes`
was 24 per cent off after 120, because CMA-ES ranks infeasible points by their violation and walks onto an active
constraint slowly (the constrained quadratic of the tests needed 2000 evaluations for 1e-3 on all seeds). With
constraints and a budget under a few hundred, use `bo`; use `cmaes` for unconstrained or lightly constrained searches,
or follow a first `bo` or `lhs` sweep with a narrower one. Failed evaluations count against the budget; an optimiser
treats them as the worst result. Integer parameters make flat steps in the optimisers' view; prefer a grid for them.

## The answer

`table` (columns and rows: `i`, the parameters, derived values, outputs, objective, `violation`, `feasible`, `status`),
`best` (a feasible point with the lowest objective; absent for several objectives, which give `pareto`; `least_violating`
when nothing is feasible), the counts (`evaluations`, `succeeded`, `failed`, `feasible`), `stopped` (`completed`,
`max_evaluations`, `time_budget` or `template_error`), `first_answers`, and `files`: `evaluations.csv` and
`evaluations.json` (every row, with each step's `files` such as the STL and the STEP), `result.json`, `request.json`,
`sweep.svg` (the objective against the evaluation, with the best so far, and against the first parameter), the folder,
and `progress.json` while it runs. The parts themselves are where their tools write them (`<results>/cad/<name>/`);
the nested servers' projects are in `<folder>/workspace/`.

A call that fails (a part the kernel refuses, a mesh that cannot be made, a missing field) makes that evaluation
`failed` with the tool's message and the sweep goes on; the point is never feasible. If the first three evaluations all
fail with one message the sweep stops as `template_error` and says it: a template mistake is not worth 100 failures.
Unknown tools are refused before any evaluation.

## How it runs

`openphysics-mcp` (the tool is in its `--lab` set) writes the request into `<results>/design/<name>/` and runs
`tools/design/sweep.py` as a program, as it runs `openphysics-cad`. The program starts the same binary again as a nested
stdio MCP session (`openphysics-mcp --embedded --lab REPO`), because the CAD tools are local tools that the engine's own
control socket cannot call, and speaks to it as any MCP client does. One nested session per worker, each with its own
engine and workspace, so projects made by a template belong to the evaluation that made them. The hook in
`src/bin/openphysics_mcp.c` is one table entry and one function. `python3 tools/design/sweep.py REQUEST.json --lab REPO
--results DIR [--mcp CMD]` runs a sweep without the server in front of it.

Since 2026-11-08 the nested sessions run with `--no-inline-pictures`, so that the answers a sweep reads carry no
pictures named by path ([mcp-clients.md](mcp-clients.md#pictures-a-result-names-by-path-2026-11-07)), as before that
change. And `--mcp` is taken as one program path when a file of that name exists, and split into words only otherwise:
the server passes its own path, and from a folder whose path holds a space (the development checkout's) the sweep
split it and failed with "No such file or directory". Checked by hand on 2026-11-08: a copy of the server in a folder
named with a space ran a two-point sweep of `materials_list` through `design_sweep` (2 rows), and with the old
`sweep.py` the same call failed that way; no test of the suite held this case then.

D11 of `tools/design/sweeptest.py` holds it since the package's review (criterion written 2026-11-08 before its first
run): `sweep.py` given `--mcp` naming an existing program whose path holds a space (a stub script named with a space in a
folder named with a space) runs a two-point sweep through it, and a `--mcp` of several words that is not a path (the
stub through python3, each word quoted) is still split and runs the same sweep; both answer the same two rows, each
volume pi r^2 h within 1e-12 relative. Its first run (2026-11-08, this Mac): 3 of 3 passed; the same D11 against the
`sweep.py` from before the fix failed the path case with "No such file or directory" (the path cut at its first space),
so the check holds the fix. `python3 tools/design/sweeptest.py --no-cad`: 33 passed, 0 failed (D8 needs Open CASCADE).

## Limits

- Without `wait_seconds` the sweep runs inside one tool call: a client with a short tool timeout (Claude Code: raise
  `MCP_TOOL_TIMEOUT`) needs a small `time_budget_s`, and a sweep killed on timeout leaves `progress.json` and the
  evaluations' files. With `wait_seconds` (2026-11-04, where `run_status` is served: `--profile full`) the call answers
  after at most that long with `{running: true, ...}`, the sweep goes on in the background, outliving the client and the
  server, and `run_status {tool: "design_sweep", name, wait_seconds}` answers the sweep's own answer when it ends
  ([mcp-clients.md](mcp-clients.md#background-runs-of-the-long-tools-2026-11-04)); its progress lines are in
  `<results>/design/<name>/background/stderr.log`. The sweep's own folder is left out of the rule that refuses a call
  reading a running run's folder (2026-11-05, campaigntest B10), since its nested calls work in its workspace while it
  runs. For hours of analysis, run the sweep program itself on a node
  (`tools/remote.py run NODE --name N -- python3 tools/design/sweep.py ...`).
- The Bayesian optimiser needs numpy; `cmaes`, `lhs` and `grid` need only Python 3.
- Nothing is guessed: the limits, loads, materials and process values in a template are the caller's, and the answer
  repeats the request. Demonstration values in an example are labelled as such.
- Every evaluation's files stay on disk (the STL of a tube is some tens of kB; a meshed project is more). Delete
  `<results>/cad/<name>-*` and the sweep's `workspace` when the sweep is done.
- Strict inequalities are treated as non-strict. A boolean constraint has margin 0 or 1, so an optimiser feels it only as
  feasible or not.
- A sweep cannot start a sweep.

## Verification

`make test-design` (`tools/design/sweeptest.py`; its header holds the criteria, written before the first run, and the
openly recorded amendments: two wrong budgets, one fault found and fixed in the optimiser, one wrong premise in a test).
Latin hypercube stratification (seeds 1 to 5, plain and maximin) and a log axis; grid levels; the expression language
against Python and its refusals; Jacobi eigenvalues to 1e-15; CMA-ES on a shifted quadratic (6e-21), Branin (1.5e-7 on
five seeds in 300 evaluations) and a constrained quadratic (1e-11); the Bayesian optimiser on Branin (3e-5 in 60);
sweeps through the nested session of a stub server (table equals pi r^2 h to 1e-12, constraints, failures,
`template_error`, budgets, workers, a Pareto set equal to the direct one, the optimisers through the sweep); and with Open
CASCADE built, a 4 x 3 grid of revolved tubes (volumes equal 2 pi (r + w/2) w L to 4e-15, closed STL), straight profile
shells (1e-15), the tube of the example for three seeds (within 1.3e-4 of its closed form), and the same through the
tool of the built server. The C hook was also built and run on Linux (Ubuntu 24.04, clang) against a template of engine
operations. D10 (2026-11-04, no CAD needed): the tool of the built server started with `wait_seconds` 0 answers running,
and `run_status` answers the same table and best point as the call that waits; `--wait-seconds S` sends D8's call of the
tool the same way.
