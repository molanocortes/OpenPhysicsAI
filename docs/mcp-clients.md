# Connecting AI clients to OpenPhysicsAI

`/path/to/OpenPhysicsAI` is the repository root when built from source, or `<release>/bin` for an installed release. Projects
are written below `~/OpenPhysicsAI-Projects` by default (`--workspace DIR` changes it). The release documentation for the
bracket comparison workflow, including the data that tool results send to an AI client, is in `docs/release/`.

`openphysics-mcp` is a Model Context Protocol server on stdio. It negotiates MCP revision 2025-11-25 and also accepts
2025-06-18, 2025-03-26 and 2024-11-05. Tools are generated from `src/ctl/ops_schema.json`, the same contract the
terminal (`am ...`), the control socket and the UI use.

## Build

```bash
make am
```

This produces `openphysics-mcp`, `openphysics-server` and `openphysics-ctl` in the repository root.

## Where the engine runs

| Mode | How | Use when |
|---|---|---|
| Embedded | `openphysics-mcp --embedded` | a single AI client; state lives as long as the client keeps the server process |
| Persistent server | start `openphysics-server`, then `openphysics-mcp --connect` | long simulations should survive client restarts; several clients share one project |
| Live GUI | start `./openphysics --listen`, then `openphysics-mcp --connect` | watch the AI's setup in the viewer |

Without `--embedded` or `--connect`, `openphysics-mcp` connects to `~/.openphysicsai/run/control.sock` if a server answers
there and otherwise runs embedded. It logs its choice to stderr.

## File access

The server reads input files only below its read roots and writes projects and exports only below its write roots
(`capabilities_get` lists them). Defaults: read `$HOME`, `/tmp`, `/Volumes` and the working directory; write
`~/OpenPhysicsAI-Projects` and `$TMPDIR`. Add roots with `--allow-read DIR` and `--allow-write DIR`, and change the
default project folder with `--workspace DIR`.

## Claude Code

Project scope, in a `.mcp.json` next to where you run `claude`:

```json
{
  "mcpServers": {
    "openphysics": {
      "command": "/path/to/OpenPhysicsAI/openphysics-mcp",
      "args": ["--lab", "/path/to/OpenPhysicsAI", "--allow-read", "/path/to/your/cad-exports"]
    }
  }
}
```

Or register it once for your user:

```bash
claude mcp add --scope user openphysics -- /path/to/OpenPhysicsAI/openphysics-mcp --lab /path/to/OpenPhysicsAI --allow-read /path/to/your/cad-exports
```

`--lab` (the repository, or the unpacked release folder) gives the agent the exact CAD (`cad_*`), the physics lab
(`lab_*`) and the campaign record beside the engine's operations; without it only the engine's operations and
`campaign_*` exist. Add `--profile design` for a design task: the tools a design campaign needs and half the tool
definitions (see [the design workbench](#the-design-workbench-campaigns-lab-pictures-and-the-design-profile-2026-10-29)).

A one-off session that loads only this server, without changing any settings (this is how the integration check
below was run):

```bash
claude -p "Call capabilities_get and summarise the model limitations" --mcp-config mcp.json --strict-mcp-config --allowedTools mcp__openphysics
```

## Codex

Add to `~/.codex/config.toml`:

```toml
[mcp_servers.openphysics]
command = "/path/to/OpenPhysicsAI/openphysics-mcp"
args = ["--lab", "/path/to/OpenPhysicsAI", "--allow-read", "/path/to/your/cad-exports"]
```

Codex's default tool timeout is short. Raise it (`tool_timeout_sec = 900` in the same table) or call the long tools with
`wait_seconds` and follow them with `run_status` ([background runs](#background-runs-of-the-long-tools-2026-11-04)).

## Claude Desktop

In `claude_desktop_config.json` (Settings, Developer, Edit Config; on macOS the file is in
`~/Library/Application Support/Claude/`), then restart Claude Desktop:

```json
{
  "mcpServers": {
    "openphysics": {
      "command": "/path/to/OpenPhysicsAI/openphysics-mcp",
      "args": ["--lab", "/path/to/OpenPhysicsAI", "--allow-read", "/path/to/your/cad-exports"]
    }
  }
}
```

## Any other client

Any MCP host that starts a server on stdio works: the command is the absolute path of `openphysics-mcp`, the arguments
are the options of this page (`--lab REPO` for the physics lab, `--allow-read DIR` for your files, `--embedded` or
`--connect`). The server writes only protocol messages to standard output and logs to standard error. Check it from a
shell with `./openphysics-ctl doctor`, whose `mcp_stdio_transport` line runs the same `initialize` and `tools/list` a
client does. Before the rename of 2026-10-21 the server was `navier-mcp`; that name still works as a link for one
release.

## Python (2026-11-07)

A script, a notebook or an agent without an MCP host uses the repository's Python client, `python/openphysicsai`
([docs/python.md](python.md)): `Client.spawn(...)` starts `openphysics-mcp` with the options of this page,
`Client.http(url)` reaches `tools/mcp_http.py`, and `call(tool, **arguments)` returns the tool's result or raises
`ToolError` with its code, message and hint. It keeps the pictures as files with their SHA-256, follows jobs
(`job_wait`) and the background runs of the next sections (`call_long`), writes the campaign record, and reads
`results.npz`, `results.nvr` and `.lab` files. Standard library only, NumPy optional; not on PyPI. Its session is the
client `tools/mcptest.py` tests the server with, moved into the package.

## The physics lab and permission prompts (the app's Ask AI, 2026-10-04)

`openphysics-mcp --lab REPO --lab-results DIR` adds four tools that the engine does not serve: `lab_scenarios`,
`lab_scenario_get` (a scenario with the documentation of its solver's keys from `docs/lab/<domain>.md`), `lab_run`
(saves the scenario under a new name in `DIR/agent-runs/`, runs `REPO/build/labrun` in its own session into `DIR/NAME.lab`,
answers with labrun's JSON record when it ends or after `wait_seconds`, at most 600) and `lab_run_status`. An example's own
name is refused, so the gallery's stored results stay. With these, making or changing a simulation needs no shell and no
file permission in the AI tool.

`lab_change` (2026-10-08, for a spoken change, [docs/xr.md](xr.md#talking-with-the-ai)) changes a simulation in one
call: `{"base": "flag_3d", "set": {"stream.speed_m_s": 12}}` takes the scenario of the result `DIR/flag_3d.lab` from
its own header (what was computed and is shown), else `DIR/agent-runs/flag_3d.json`, else the example, changes only the
values named by their path (`bodies.0.radius_m`, `run.end_s`), saves it as `flag_3d_v2` (then `_v3`...; or `name`) and
runs it as `lab_run` does, answering after `wait_seconds` (default 2). A path that is not in the scenario is refused with
the paths that are, as is a value of another kind (a number for a text, a list of another length, a group of keys
replaced whole), `domain` and a `source`: the solvers ignore keys they do not know, so a misspelt key would otherwise
change nothing. The title notes the change unless `title` is set, the `source` beside a changed value records the old
and new value, and `changed_from` keeps the base's name and the set. Tested in `tools/xr/change_test.py`.

With `--lab` it also offers four tools for the headset (2026-10-07, [docs/xr.md](xr.md)), which act while the headset
link runs and say so when it does not: `headset_status` (what the person sees in the Meta Quest: the result, its field,
frame and cut, whether the page is connected, the points the person pinned there with their parts, places and values,
and the marks), `headset_look` (a picture of what the person sees, returned as an MCP image: the result, the card, the
pointers, pins and marks from between their eyes, never the room; a new one, or the one taken as they asked their last
question), `headset_view` (view commands for the app and the headset together: playback, a frame, a stored time, a
field, a cut; each checked by `xrlink_command_allowed` in `src/core/xrlink.c`, the same rule the app applies, and
withdrawn if the app does not take them within 4 s) and `headset_mark` (labelled points on the result, at places in its
own coordinates: a part's build frame in mm, a lab result's axes in m). Verified by calling `openphysics-mcp` directly in
`make test-xr` against a headless app; not yet in a session with a real model.

`nozzle_design` (2026-10-29, with `--lab`; [docs/lab/nozzle-design.md](lab/nozzle-design.md)) designs a
supersonic nozzle for a gas from a reservoir: its size, ideal and estimated thrust with each loss's model and source,
separation and condensation checks, and the contour as a `revolve_profile_shell` feature for `cad_part`.
`nozzle_flow` and `nozzle_wall_loads` (2026-10-29, with `--lab`; [docs/lab/nozzle-flow.md](lab/nozzle-flow.md)) go from a
nozzle's inner contour (the list `revolve_profile_shell` takes) to its mass flow, Cd, thrust by the walls and by the exit
plane, Cf and a wall pressure table, and from that table to `boundary_apply` conditions on the inner wall. `nozzle_flow`
takes 3 to 5 minutes at level 0 on a loaded node (give the call a timeout of 10 minutes or more); `nozzle_wall_loads`
takes `scale` (a proof factor on the pressure above `pa_Pa`).

`cad_part` and `cad_lattice` (2026-10-08, with `--lab`; [docs/cad.md](cad.md), GOALS.md G23) make printed-part
geometry: `cad_part` an exact part from a list of features in millimetres (primitives, sketches extruded and revolved,
booleans, patterns, fillets, chamfers, shells; edges and faces chosen by geometric selectors, never by index), written
as STEP and as a closed STL with every feature's measures and the part's named faces; `cad_lattice` the part's skin
and lattice core (gyroid, Schwarz P or diamond sheets and networks, body-centred cubic or octet struts, or hollow) at a
wall or a solid fraction, one level set that is always closed and manifold, with the fraction it reached measured.
`cad_lattice` counts the enclosed voids a closed skin leaves and, with `drains`, drills them open
([docs/cad.md](cad.md#a-printed-parts-skin-and-lattice-core)). `cad_check`
(2026-10-08) says whether a part can be printed as it is, for a process named by its ISO/ASTM 52900 category and the
overhang angle and thinnest wall the caller gives (required, never guessed): the overhangs and the support under them
along the build direction and the six axes, walls thinner than the minimum, and enclosed voids with their shortest way
out ([docs/cad.md](cad.md#printability)). `cad_cell` (2026-10-08) homogenises one periodic cell of a core and
answers with its stiffness over the solid's ([docs/cad.md](cad.md#a-cells-stiffness)): an infinite lattice's, which
printed cubes of a few cells measured well below. All four run `build/openphysics-cad`, a program of its own (Open CASCADE and
Manifold are never loaded into this server), and write under `DIR/cad/NAME/`; `geometry_import` with the STL and units
mm then brings the part into a project for a mesh and an analysis.

**The metal print (LPBF).** `lpbf_build_run` builds any part on its plate: the elastic constants and yield come from
the material assigned to the body when the request leaves them out, `inherent_strain.library` names a sourced strain
(`src/ctl/lpbf_strains.json`), and the summary reports the part's distortion in each state, the element stress tensor,
principal stresses, plastic strain with `plasticity`, and a yield check ([lpbf-build.md section 15](contracts/lpbf-build.md#15-any-part-not-only-cantilevers-inputs-it-already-has-honest-outputs-2026-10-29)).
`layer_report`, `recoater`, `overheating` and `heat_treatment` add the process checks (section 16), and
`lpbf_compensate` pre-deforms the STL against the predicted distortion and writes the compensated STL (section 17).
`tools/lpbfflow.py` drives all of them over MCP.

`design_sweep` (2026-10-29, with `--lab`; [docs/design-sweep.md](design-sweep.md)) runs a template of tool calls (`cad_part`, `cad_check`, `geometry_import`, `mesh_generate`, `analysis_run`, ...) many times with named parameters changed, sampled by a grid or a Latin hypercube or optimised by CMA-ES or a Bayesian optimiser, and answers with the table of every evaluation, the best point or the Pareto set and the files. It calls the tools through a nested session of the same server, so it needs `tools/design/sweep.py` in the repository `--lab` names, and it takes as long as its evaluations: raise the client's tool timeout (Claude Code: `MCP_TOOL_TIMEOUT`), give a smaller `time_budget_s`, or pass `wait_seconds` and follow it with `run_status` ([background runs](#background-runs-of-the-long-tools-2026-11-04)).

`--lean` (with `--lab`), for a spoken conversation (2026-10-07, [docs/xr.md](xr.md#talking-with-the-ai)): instead of
listing the engine's operations one by one (83 tools, about 81 000 tokens of definitions that every question carries),
it offers `engine_ops` (every operation's name, kind and what it does in a line, narrowed by `match`), `engine_op` (one
operation's description and input schema) and `engine_call` (runs one with its input; its result, errors and images
are the operation's own), beside the lab, headset and geometry tools: 16 tools in about 5 400 tokens. The app's conversation
sessions use it.

`--approvals DIR` adds `approve`, for Claude Code's `--permission-prompt-tool mcp__openphysics__approve`: it writes
`DIR/ID.req` (`{"tool_name", "input"}`), waits up to 10 minutes for `DIR/ID.ans` (`allow` or `deny`) and answers in
the form Claude Code expects (`{"behavior":"allow","updatedInput":...}` or `{"behavior":"deny","message":...}`).
It also adds `setup_confirm` (GOALS.md G17 step 6): before an analysis of a part the person described in their own
words, the agent applies the supports and loads it made of them and calls it with `{"summary"}`, the setup in plain
words with units. The window colours the held faces violet and the loaded ones gold-brown, shows the summary on a card
("Is this how the part is held and loaded?", **Run it**, **Not right**) and returns `{"confirmed", "message"}`; the
agent runs only when confirmed. A question asked in the window also names the faces the person clicked on ("surface
patches 2, 3, 1545 mm2 in all"), which `selection_create` with `{"patches": [...]}` turns into a selection.

The app's Ask AI starts every question with both, and with the permission mode chosen in its model menu, in each tool's
own terms: Claude Code `--permission-mode default` (Ask first: its prompts become Allow / Deny cards in the window),
`acceptEdits`, `auto`, or `--dangerously-skip-permissions`, plus `--add-dir` for the lab's examples, docs and results;
Codex `--sandbox read-only`, `--full-auto` (the default) or `--dangerously-bypass-approvals-and-sandbox`, always with
`--skip-git-repo-check` and `tool_timeout_sec=900` for this server (Claude Code gets `MCP_TOOL_TIMEOUT=900000`). The
agent works in the open project's folder, otherwise in the lab's results folder. Verified with stand-in programs in
place of the AI tools (the flags each receives, the request and answer files, the cards) and by calling `openphysics-mcp`
directly (an orbit scenario run through `lab_run` in 1.8 s with its record); not yet in a session with a real model.

## The design workbench: campaigns, lab pictures and the design profile (2026-10-29)

For a request such as "design a rocket nozzle to be printed in metal and tested with cold-gas thrusters" an agent goes
around a loop many times: CAD, flow, thermal and structure, back to CAD, then the metal print. The server keeps the
record of that loop and lets the agent see what it computed (`src/bin/mcp_campaign.[ch]`, `src/bin/mcp_labview.[ch]`).
Every tool of that loop for a nozzle, with its stage, page and test, is on one page: [design-pipeline.md](design-pipeline.md).
The whole loop run through these tools alone, with what each call answers, how to resume a campaign on another machine
and what an agent trips over, is the guide [agent-pipeline.md](agent-pipeline.md) (its driver:
`tools/pipeline/coldgas_nozzle.py`, brief `examples/pipeline/coldgas_brief.json`).

**Campaign record.** `campaign_start {title, brief, root?, resume?}` opens `<root>/<id>/` (root by default
`~/OpenPhysicsAI-Projects/campaigns`, or `--campaigns DIR`; the id is the UTC time and the title,
`20261029-101500-cold-gas-nozzle`). From then on every tool call that passes the server is appended to
`events.jsonl`, one JSON object per line: `seq`, `time_utc`, `kind` (call or note), `tool`, `stage`, `iteration`,
`args` (strings over 2000 characters cut), `ok`, `duration_s`, `result` (capped at 48 KB, image bytes removed),
`images` (`[{path, sha256, caption}]`: every PNG the result carried, written to `images/<seq>_<tool>.png`), `files`
(`[{path, sha256, root?}]`: the files the result names that exist, such as cad_part's STL and lab_run's result; a path under
the campaign folder, the lab results folder or the workspace is relative, with the root named in `campaign.json`, also when the engine names it by the folder's real path, as on macOS where `/var` is `/private/var`, since 2026-11-04), `text`,
`numbers`, `decision`. `campaign.json` holds `id`, `title`, `brief`, `created_utc`, `tool_version` and, with a lab results
folder or an embedded engine, `file_roots`. The format is
shared with the report reader; `docs/campaign.md` describes it for readers. `campaign_note {text, stage?, iteration?,
numbers?, decision?}` adds the agent's own entry: numbers as `{"name": {"value", "unit", "state"}}` (a number without
a unit or a state is refused; `source_seq` or `source_tool` names the call or the tool that made a number, so that its
state is held against that tool's verification states), and an iteration that the calls after it inherit. `campaign_status` says what is open;
`campaign_start {resume: ID}` goes on recording into a campaign made before (another server, a restart). The
campaign's own `campaign_start` and `campaign_status` are not recorded. In `--lean` mode a call through `engine_call`
is recorded under the operation's own name.

The stage of a call is inferred: `cad_*` and `geometry_*` cad; `lab_run` by the scenario's domain (flow, gas, water,
fire: flow; heat: thermal; melt: print; impact, fracture, sheet, mechanism: structural; kernel: structural with
elasticity, else thermal), and `lab_change`, `lab_run_status`, `lab_render`, `lab_probe` by the domain of the result
they name; `analysis_run` thermal for transient_thermal and conjugate_heat_transfer, else structural;
`topology_optimize`, `study_*`, `struct_aster` and `lab_moose` structural; `flow_foam` flow; `mech_modal_run` modal;
`lpbf_*`, `mech_print_run` and `print_slice` print; `results_*`
and `job_*` the stage of the job they read (the job ids the runs answered with), else the last job's; `view_render`
the last job's, or cad before any job; a tool with report in its name report. Everything else (project, material,
mesh and boundary setup) takes the stage the last `campaign_note` gave, or other.

**Lab pictures and numbers** (with `--lab`). `lab_render {result, frame?, field?, view?, width?, height?, range?,
mirror?, mesh?, log?, azim_deg?, elev_deg?, zoom?}` answers a PNG of one frame of a `.lab` result, drawn by
`src/lab/labview.c` with the app's first look for its domain (an axisymmetric gas run mirrored with its mesh below, drawn `flat` unless a `view` or angles are given; `"auto"` asked
for by name stands it in a room);
the answer gives the frame, time, field, unit, colour range and the fields there are. `lab_probe {result, field,
frame?, points_m?, line_m?, stats?, mirror?, part?}` reads values by the rule of `tools/labprobe.c` (the finest block
covering a point, bilinear between cell centres), null outside the mesh, with the unit from the result's header.
`result` is the name `lab_run` gave or a path to a `.lab` file. Both run headless, on Linux too.

**The design profile.** `--profile design` lists only the tools named in
[`src/bin/mcp_profile.h`](../src/bin/mcp_profile.h), one name each and no prefixes (since 2026-11-04; before, a prefix
rule in the server, copied as a regex in the test and as prose here): the campaign record, the CAD tools, the lab's
tools, the nozzle chain and `design_sweep`, the engine's core chain from `project_create` to `results_export`, and
`lpbf_*`. `openphysics-mcp --print-profile design` prints the list. The rest cannot be called in that session: a call
is refused with the JSON-RPC error -32602 `Unknown tool: NAME (served by --profile full; this server runs --profile
design)`, and a misspelt name, in any profile, with `(did you mean nozzle_flow?)`. Which tools belong is the owner's
decision; `tools/campaigntest.py` (P1) holds the membership decided so far and fails when the table drifts from it.
Tools the guides name that only `--profile full` serves today: `flow_foam`, `engines_status`, `view_pick`,
`print_slice`, `mech_print_run`, `mech_material_define`, `study_*`, `job_checkpoint`, `job_pause`, `job_resume` and
`run_status`. The campaign record files `nozzle_design` under cad,
`nozzle_flow` under flow, `nozzle_wall_loads` under structural and `design_sweep` under its template's first step. Measured on 2026-10-29 with
`--lab` (characters of `tools/list`, `tools/campaigntest.py`): default 93 tools, 334 013; design 53 tools, 169 432;
`--lean` 21 tools, 28 210. Before this change the same build listed 88 tools in 326 203 characters by default and 16
in 20 400 with `--lean`. On the integrated head of 2026-10-29 (the outside engines' six tools and `lpbf_compensate`
added), with `--lab`: default 100 tools, 416 304; design 56 tools, 231 718; `--lean` 27 tools, 41 211; without `--lab`
79 tools, 381 605. With the design chain merged (`nozzle_design`, `nozzle_flow`, `nozzle_wall_loads`, `design_sweep`;
fleet/int, surface node, 2026-10-29): default 104 tools, 406 636; design 60 tools, 230 636; `--lean` 31 tools, 50 111;
without `--lab` 79 tools, 362 637. After `yield_check` and the fuller `lpbf_compensate` schema (fleet/fx-lpbf, surface node,
2026-10-29): default 408 363, design 232 363, `--lean` 50 111 (the other figures not measured again). On this Mac on
2026-11-04, app/integrated 7b7b111 before the single table: default 104 tools, 409 372; design 60, 233 372; `--lean` 31,
51 120; without `--lab` 79, 364 698. After it (the single table, `run_status`, and `wait_seconds` on eleven tools; same machine and day): default 105 tools, 412 875; design 60, 233 372, unchanged (the same names and schemas, since the design profile serves no `run_status`); `--lean` 32, 54 623; without `--lab` 79, 364 698, unchanged. The server's instructions name the local tools and the design pipeline in a few lines. On this Mac on 2026-11-07, af54646: default 105 tools, 421 965; design 60, 242 462; `--lean` 32, 55 244; without `--lab` 79, 373 167; with [compact schemas](#compact-schemas-2026-11-07) 350 161, 203 021, 55 244 and 301 363, and P1 now also counts the characters a model is shown, with a budget for the design profile. With `campaign_report` and the pictures named by path (2026-11-08, this Mac): default 106 tools, 352 613; design 60, 204 091; `--lean` 33, 57 397; without `--lab` 80, 303 044 (`campaign_report` is served when the lab's report scripts are found, through `--lab` or beside the program).

## Background runs of the long tools (2026-11-04)

`nozzle_flow`, `design_sweep`, `nozzle_design`, `cad_part`, `cad_lattice`, `cad_check`, `flow_foam`, `struct_aster`,
`lab_moose`, `print_slice` and `cad_freecad` each run one program while the call waits: minutes for a nozzle flow at
level 0, up to an hour for Code_Aster. A client whose tool timeout is shorter (Codex's default, Claude Code's
`MCP_TOOL_TIMEOUT`, the app's 900 s) loses the answer while the server goes on computing, and a stdio session answers
nothing else meanwhile. With `--lab`, each of these tools takes `wait_seconds` (0 to 600):

- left out, the call waits for the end and answers exactly as before;
- given, the run starts in the background, in a session of its own watched by a fresh copy of the server
  (`openphysics-mcp --run-supervise`, which is not called by hand), and the call answers after at most `wait_seconds`:
  the tool's own answer when the run ended in time, otherwise `{running: true, tool, name, folder, follow, started_utc,
  seconds, limit_s, log_path, log_tail}`;
- `run_status {tool, name, wait_seconds?}` waits up to `wait_seconds` (default 0) and answers the same way. The finished
  answer is made by the same function from the same output as when the call waits, so it is the answer the call would
  have given. A run outlives the client and the server: a new server on the same `--lab-results` finds it by tool and
  name. While a call waits the session answers nothing else, so keep `wait_seconds` below the client's tool timeout.
- A new start in the folder of a run that is still computing is refused with `BUSY`, with or without `wait_seconds`; a
  run whose watcher died without an answer (a restart) is `RUN_LOST`; a run never started is `NOT_FOUND`.
- A call that would read a run's folder while that run still computes is refused with `BUSY` too (2026-11-05, after the
  package's review found that `cad_lattice` of a part whose `cad_part` was still running answered ok with the earlier
  part): `cad_lattice` and `cad_check` of a part named by its name, and any call, a local tool or an engine operation
  such as `geometry_import`, whose arguments hold a path inside such a folder (as given or by its real path). The
  message names the run's tool and name, and `run_status` says when it has ended. A `design_sweep`'s folder is left out
  of this rule, because the sweep's own nested calls work in its workspace while it runs; `run_status` and
  `lab_run_status` are never refused.
- The run keeps its tool's usual folder under the lab results (`nozzle_flow/NAME`, `design/NAME`, `nozzle/NAME`,
  `cad/NAME`, `engines/NAME`; the outside engines share `engines/`, so two of them cannot run under one name at once)
  and its own files in `FOLDER/background/`: `run.json` (tool, name, the watcher's pid and start time, the limit),
  `record.log` (the program's standard output, whose last JSON line is the record), `stderr.log`, `end.json` (exit code,
  timed out, seconds) and `answer.json` (the answer, written last). The request written into the folder is the waiting
  call's, without `wait_seconds`. Each tool keeps its time limit (600 s for `nozzle_flow`, 3600 s for `struct_aster` and
  `lab_moose`, the budget and a margin for `design_sweep`); past it the watcher ends the program's process group and the
  answer is the tool's usual `TIMEOUT`. The watcher counts that limit on the wall clock, so `limit_s` is the limit that
  applies (2026-11-05; before, it counted polls of 50 ms, which at background priority made a 2 s limit last 5.5 s). A
  call that waits still counts polls as it always did, so there the limit can be longer than stated at background
  priority. A `TIMEOUT` message gives advice only where it applies (`resolution_mm` for `cad_lattice`, fewer
  `cells_per_throat_radius` or a shorter `end_time_s` for `nozzle_flow`), the same whether the call waited or not.
- Before a start, the earlier run's five files are removed, and so is what a watcher killed while writing one leaves
  (`answer.json.tmpPID`); anything else in `FOLDER/background/` is left, and no longer stops the next start.
- The campaign record files `run_status` under the stage of the tool that started the run (from the run's request), and
  the readers (`tools/campaign/common.py`) hold a number that names that event by `source_seq` against the starting
  tool's verification states.
- Left out, with the reason: `cad_cell` (no name and no folder of its own), `nozzle_wall_loads` (60 s at most, a new
  folder per call), `engines_status` (a status), `lab_run` and `lab_change` (detached already; `lab_run_status` follows
  them), the window's and the headset's tools (they wait on the person) and the engine's operations (their jobs run in
  the background already; `job_status` has its own `wait_seconds`).
- `--profile design` does not serve `run_status` (it is not in its table, and adding it is the owner's decision), so
  there the long tools offer no `wait_seconds`, and a call that passes it is refused before anything runs.

The drivers follow a run the same way: `tools/nozzleflowtest.py` `call_long(wait_seconds=)`, `tools/design/sweeptest.py`
`tool_sweep` and `tools/pipeline/coldgas_nozzle.py` `Server.call(wait_seconds=)`. A run still computing when the
helper's own timeout has passed is a failure (`TIMEOUT`, or `TimeoutError` in the pipeline, as a call that waits past
its timeout raises), never its running state taken for a result; `coldgas_nozzle.py --node` passes `--wait-seconds` on
to the stages it runs there.

Verified on the Mac by `tools/campaigntest.py` B0 to B13 on a stub lab (scripts that sleep and print a fixed record) and
by `tools/design/sweeptest.py` D10 (the real sweep program through the built server); the results are in the table
below. No outside engine was run in the background: the compute node was offline.

**Images from the command line.** `openphysics-ctl call OP JSON --images DIR` (through a server, or with
`--embedded`) writes the result's images into `DIR/<op>_<n>_<name>` and lists each with its `path` and `sha256` in
place of the base64 data, which is otherwise left out.

## Compact schemas (2026-11-07)

Some engine operations take the input of a sibling: `setup_validate` takes every key of `analysis_run`;
`lpbf_compensate`, `lpbf_supports_generate` and `lpbf_calibrate` take many of `lpbf_build_run`'s settings (its
9 055-character `supports` block among them); `study_run` takes `study_check`'s definition (32 465 characters). tools/list
inlined each of them in full, so a client that loads every definition (ChatGPT, the design profile) read the same grammar
up to four times. An operation of `src/ctl/ops_schema.json` or `src/mech/mech_ops_schema.json` may now declare
`"served": {"same_as": "SIBLING"}` beside its `input`. Its served schema keeps every top-level key, `required` and
`additionalProperties`; a key whose inlined schema is identical to the sibling's, and whose stand-in is shorter, is served
as `{"type": ..., "description": "as in SIBLING"}` (with the type only when the full schema has one at its top), and the
tool's description ends with a sentence naming the sibling. Nothing else changes: every call is still validated against
the operation's full `input` grammar, with the same errors; `engine_op` under `--lean`, `openphysics-ctl ops --schemas` and
the control socket's `ops.list` give the full schemas; and `openphysics-mcp --full-schemas` serves the full schemas in
tools/list, for a client that needs every detail inside each tool. Declared: `setup_validate` (as `analysis_run`),
`lpbf_compensate`, `lpbf_supports_generate` and `lpbf_calibrate` (as `lpbf_build_run`), and `study_run` (as `study_check`,
which its description already names; the survey proposed the other direction, but `study_check` is the call a model makes
first and the definition file's error hint already points to it).

Not done, and why: describing each shared definition once per tool (the survey's second step). After the step above,
the descriptions repeated inside one tool add up to at most 5 821 characters in the design profile and 19 229 with
`--lab` (most of them `study_check`'s and `boundary_apply`'s), and a description left only at its first occurrence may
sit in a branch the model does not read. It is a separate change with its own criteria.

Baseline, measured on this Mac on 2026-11-07 before any change (app/integrated af54646 built in the package's
worktree, `python3 tools/mcpsizes.py`, embedded engine). First the characters of the tools/list response lines (what
P1 of `tools/campaigntest.py` counts: every field and the JSON-RPC envelope), then the characters a model is shown (each
tool's name, description and inputSchema as compact JSON; outputSchema, annotations and title left out): default without
`--lab` 79 tools, 373 167 and 340 577; `--lab` 105 tools, 421 965 and 378 690; `--lab --lean` 32 tools, 55 244 and
42 163; `--lab --profile design` 60 tools, 242 462 and 218 080.

Acceptance criteria, written on 2026-11-07 before the first run of the change:

- **K1 sizes.** The design tools/list drops by at least 35 000 characters from 242 462 (estimate 39 000 to 40 000);
  `--lab` by at least 70 000 from 421 965 (estimate about 72 000); the default without `--lab` by at least 70 000 from
  373 167. `--lean` is unchanged, 55 244 characters exactly: it lists no engine operation.
- **K2 shape.** For each declared operation, the served schema's top-level property names, `required` and
  `additionalProperties` equal those of its full schema. Each compacted key is a stand-in with at most the two fields
  `type` and `description` "as in SIBLING", and the sibling's full schema of that key is byte for byte the operation's
  own. Every undeclared operation's served schema is byte for byte its full schema. The declared tools' descriptions name
  the sibling.
- **K3 validation unchanged.** The grammar each operation is validated against (its `input` and the `$defs` of both
  files) is identical, as parsed JSON, to af54646's. Every request recorded while the test suites run
  (`OPENPHYSICS_REQUEST_LOG` set during `make test-quick`, `tools/amflow.py` and `tools/lpbfflow.py`), every example
  (`examples/*/study.json` as the definition of `study_check` and of `study_run`) and every recorded operation in the
  repository (`release/evaluation/independent/navier_studies/*/operations.jsonl`, 150 lines) gets the same verdict and
  the same error text from the server's validation (`jschema_validate` of the operation's `input` against the registry,
  as `ops_invoke` calls it) built with af54646's schema files and with the new ones (`build/schemaverdicts`,
  `tools/schemaverdicts.py`). For each declared operation, every request that its af54646 served schema accepts is
  accepted by its new served schema too (the stand-ins only widen it, so a client that validates before calling never
  blocks a call it let through before); for every undeclared operation the served schema's verdict is the same as
  af54646's. Requests that the server's validation accepts but a served schema refuses, before or after, are counted
  and listed.
- **K4 errors.** `setup_validate` with the misspelt key `analysys` is refused `INVALID_PARAMS` with the issue text that
  `analysis_run` gives for the same request, naming `analysys`; `lpbf_compensate` with `supports` `{"rule": "no_such_rule"}`
  is refused with the issue text that `lpbf_build_run` gives for it. Both messages equal af54646's byte for byte (checked
  once against the baseline build in this package's run; the equality with the sibling is checked in `tools/mcptest.py`).
- **K5 engine_op.** Under `--lean`, `engine_op` of `setup_validate`, `lpbf_compensate` and `study_run` gives an
  `input_schema` identical to the one `--full-schemas` serves, which K6 ties to af54646.
- **K6 the escape hatch.** `openphysics-mcp --full-schemas` serves tools/list byte for byte as af54646 did, for the
  default, `--lab` and the design profile.
- **K7 the bridge.** Through `openphysics-server`, `openphysics-mcp --connect` lists the same served schemas as the
  embedded engine, and with `--full-schemas` the full ones; `ops.list` without parameters answers byte for byte as
  af54646's did, and with `{"schemas": "served"}` gives the served schemas.
- **K8 a budget.** P1 of `tools/campaigntest.py` prints the model-visible characters beside tools/list's for the
  default, lean and design profiles, and fails when the design profile's model-visible characters exceed 190 000
  (baseline 218 080, expected about 178 700 after the change). Raising the budget is a change to P1 with its date and
  reason.
- **K9 nothing else moves.** `make test-quick` passes all 33 steps through the limiter with QUICK_JOBS=2, and
  `tools/mcp_http_test.py` (the rest of `make test-plugin`) passes.

Added on 2026-11-07 after the package's review, written before their first run (K1 to K9 are unchanged):

- **K3a one message.** `ops_validate` (what `build/schemaverdicts` compares under K3) gives the message `ops_invoke`
  answers, byte for byte, for an unknown operation, parameters that are not an object, a refusal by the grammar and a
  refusal longer than the 1 023 characters an answer's message is cut at (`capabilities_get` with eight unknown keys of
  151 characters; both cut at 1 023), and accepts what `ops_invoke` runs. Checked in `tools/opstest.c`. Until the
  review `ops_validate` formatted its own copy of the messages and did not cut them, so K3's identical messages held
  between two schema files but were not tied to `ops_invoke` for a refusal over 1 023 characters (the longest in the
  corpus is 938).
- **K7a only full or served.** `ops.list` refuses with -32602 every value of `schemas` other than the strings `full` and
  `served`: another string, a number, `true`, `null` or an object (`tools/mcptest.py`). Until the review a value that
  was not a string was read as `full`.

Results on this Mac, 2026-11-07, improve/mcp-compact-schemas (every run at background priority through the wave's
limiter; no criterion was changed after the first run):

- K1 met. tools/list, then the characters shown to a model: the design profile 203 021 and 178 639 (39 441 fewer of
  each), `--lab` 350 161 and 306 886 (71 804 fewer), the default without `--lab` 301 363 and 268 773 (71 804 fewer),
  `--lean` 55 244 and 42 163, unchanged. Per tool, in characters shown to a model: `setup_validate` 15 501 to 3 262
  (its 35 keys all as in `analysis_run`), `study_run` 33 670 to 1 307 (`definition` and `file` as in `study_check`),
  `lpbf_compensate` 21 843 to 8 185 (10 of 16 keys), `lpbf_supports_generate` 15 770 to 4 218 (8 of 13),
  `lpbf_calibrate` 9 642 to 7 650 (5 of 14); the siblings are unchanged. The keys left in full differ from the
  sibling's (`plasticity`, `scan_strategy`, the narrower `material` and `inherent_strain`), are the operation's own, or
  are shorter than their stand-in (`label`, `allow_duplicate`).
- K2, K4 (against the sibling), K5 and K7 (the bridge and `ops.list`) met in `tools/mcptest.py`: 580 passed, 0 failed
  (545 before the 35 new checks).
- K3 met (`python3 tools/schemaverdicts.py --base-bin build/base --log ...`, the base binaries built from af54646 in
  this worktree). The grammar: both files' `$defs` (22 and 7) and the input of every operation (50 and 26) equal
  af54646's as parsed JSON; the operations differ in nothing but `served`, and the other top-level keys are identical
  but for the top-level `$comment` of `src/ctl/ops_schema.json`, which this change extended by one sentence on
  `served`, from 514 to 789 characters (an annotation: validation ignores it and no answer serves it, as K6 and K7's
  byte comparisons show). The corpus: 1 702 requests, 1 163 distinct,
  47 operations: `make test-quick` with `OPENPHYSICS_REQUEST_LOG` set (358), `tools/amflow.py` (25), the whole of
  `tools/lpbfflow.py` (427; it passed 734 checks in 722 s, run with `LPBFFLOW_SLOW=10` because at background priority
  under a load of 10 to 14 its tree supports request took more than 60 s against the client's 20 s; the earlier
  runs of the same day stopped on a supports request's 20 s limit, on af54646's binaries (tree supports) as on these,
  and the requests of the two partial runs on these binaries, 217, are in the corpus too), its `--process`,
  `--service` and `--scan` subsets (155), the two `examples/*/study.json` and the three recorded studies'
  `request.json` and `study.json` (each as the definition of `study_check` and `study_run`, 16), the 150 lines of `operations.jsonl`, and 354 derived requests (every request to a sibling sent again to each
  operation declared as it, so that the stand-ins meet real values). Of the 1 163, the server's validation accepts 877
  and refuses 286. Verdict and message are identical for all 1 163 between af54646's schema files and the new ones, as
  is the verdict of the full stand-alone schema; the served schema's verdict is identical for the 773 requests to
  undeclared operations; of the 390 to declared operations none that af54646's served schema accepted is refused now,
  and 10 that the server refuses are no longer refused by the served schema alone (the server still refuses them).
  Requests the server accepts but a served schema refuses: 0 before, 0 after.
- K4 met against af54646 too: both refusals answer byte for byte as af54646's binary did (`invalid parameters for
  setup_validate: /analysys: unknown property "analysys" (did you mean "analysis"?)`, and `/supports/rule: must be one
  of "overhang", "every_column", "overhang_all"` for `lpbf_compensate`).
- K6 met: with `--full-schemas`, tools/list is byte for byte af54646's for the default (373 167), `--lab` (421 965) and
  the design profile (242 462). K7's byte comparison met: `ops.list` without parameters is af54646's byte for byte
  (345 012 bytes); with `{"schemas": "served"}` it is 273 208.
- Added in the resumed run and written before its first run: P1f of `tools/campaigntest.py`, under the default and the
  design profile every sibling a key names "as in" is listed too (met; campaigntest 421 passed, 0 failed).
- K8 met: P1 prints 178 639 characters shown to a model for the design profile, within 190 000 (and 306 886 for the
  default with `--lab`, 42 163 for `--lean`).
- K9 met: `make test-quick` through the limiter with QUICK_JOBS=2 passed all 33 steps three times on this branch, the
  last after the resumed run's commits in 293 s at a load average of 9 to 11 (mcptest 580, mcp_http_test 198, opstest
  402, ctltest 50, campaigntest 421 passed, 0 failed); `tools/mcp_http_test.py` passed 198 of 198.
- After the review, 2026-11-07, on this Mac at background priority: K3a and K7a met. `tools/opstest.c` passed 408, 0
  failed; the same test built on the sources before the fix failed exactly the two K3a checks of the long refusal
  (`ops_validate` gave 2 088 characters where `ops_invoke` answered 1 023). `tools/mcptest.py` passed 584, 0 failed (the
  check of one unknown string became five, one per value); the server before the fix answered `{"schemas": 1}`, `true`,
  `null` and `{}` with the full listing, the fixed one refuses all five with -32602. `tools/schemaverdicts.py
  --base-bin build/base` with the same six request logs: the grammar identical to af54646's, the same verdict and
  message for all 1 163 distinct requests, and tools/list with `--full-schemas`, the two refusals and `ops.list`
  byte for byte af54646's binaries, so K3, K4, K6 and K7 still hold. `make test-quick` passed all 33 steps in 291 s
  (opstest 408, mcptest 584, mcp_http_test 198, ctltest 50, campaigntest 421), and `tools/mcp_http_test.py` 198 of 198.
- After the second review, 2026-11-08, on this Mac: the review found that the package's report said the schema files
  differ only in `served`, where the top-level `$comment` of `src/ctl/ops_schema.json` differs too, and that
  `tools/schemaverdicts.py` left that key out of its comparison without a word. No criterion changed: K3 names the
  operations' input and the `$defs`, and the `$comment` is part of neither. `tools/schemaverdicts.py` now prints, for
  each schema file, whether its top-level `$comment` is identical and, when it is not, what was added, and records it
  in `verdicts_summary.json` (`top_level_comment`); it never fails on it. Its docstring and GEMS.md say so. Run again
  with the same six request logs and `--base-bin build/base`: it printed that `src/ctl/ops_schema.json` keeps the
  base's 514 characters of `$comment` and adds 275, and that `src/mech/mech_ops_schema.json`'s is identical; 0
  failed, the same verdict and message for all 1 163 distinct requests, and tools/list with `--full-schemas`, the two
  refusals and `ops.list` byte for byte af54646's binaries. `make test-quick` passed all 33 steps in 329 s at a load
  average of 9 to 10 (mcptest 584, mcp_http_test 198, opstest 408, ctltest 50, campaigntest 421).
- Not run here, and why: `make test` and `make test-fast` (the long tiers, for a node or CI; the Surface node is
  offline), and no real model client was driven against the compact schemas.

## Pictures a result names by path (2026-11-07)

Several answers name their picture by a path instead of carrying it: `cad_part`'s and `cad_check`'s
`files.preview_png`, and the `history[k].render` and `compensated_stl.render` of an `lpbf_compensate` job's summary
(in `job_status` and `results_query`). MCP image content is made only from the pictures an answer carries
(`src/net/mcp.c`), so a model in a client with no file-reading tool never saw its CAD part or its compensation maps;
only the campaign recorder copied them, for the human report. And `results_render` refused a compensation job as
`UNSUPPORTED` (package mcp-agent-tools, survey candidate agent-experience-inline-path-pictures, with the skeptic's
corrections). Decided before the first run:

- When an answer is ok and carries no picture of its own, the server walks its value for the keys `preview_png` and
  `render`, in key order, with the walk the campaign recorder uses (one function in `src/bin/mcp_campaign.c` that both
  call), and attaches at most 2 pictures as image content, the first in walk order that are each: an absolute path
  whose real path lies under one of the server's read roots (the workspace, every `--allow-read` and `--allow-write`
  folder, and the lab results folder), a regular file of at most 1.5 MB (1 572 864 bytes), starting with the PNG
  signature. Its name is the file's name. Each picture costs a model 1 to 2 thousand tokens, hence the cap.
- The pictures are attached after the campaign has recorded the call, so the record is exactly what it was: the
  recorder still copies every named picture (up to 16) itself, and campaigntest's C9 to C11 stand unchanged.
- `--no-inline-pictures` switches it off; `design_sweep`'s nested session runs with it, so a sweep's answers are as
  before.
- `results_render` of an `lpbf_compensate` job answers the PNG of one build, `iteration` (default the job's
  `best_iteration`), read from the job's `summary.json`, with that build's numbers, instead of `UNSUPPORTED`; the
  render options of a static result do not apply to it.
- `cad_part`'s and `cad_check`'s descriptions say that the picture comes with the answer.

Criteria, written 2026-11-07 before the first run (I1 to I4 in `tools/campaigntest.py`, on a stand-in control server
like C11's; I5 in `tools/mcplabtest.py`, on the embedded engine):

- **I1** an answer `{files: {preview_png: P}}` of `cad_part`, with P a PNG under the server's `--allow-read` folder:
  the tools/call answer carries exactly one image content block, `image/png`, whose decoded bytes' SHA-256 equals P's;
  `structuredContent.images` is `[{name: P's file name, mime_type: image/png}]`; `structuredContent.value` equals the
  canned value.
- **I2** an answer naming five distinct PNGs under that folder (`history[0..4].render`) carries exactly two image
  blocks, the bytes of `history[0]` and `history[1]`, in that order.
- **I3** no picture is attached, and the whole JSON-RPC answer is byte for byte that of the same server with
  `--no-inline-pictures`, for an answer whose only named picture is (a) a PNG outside the read roots, (b) a file under
  them that is not a PNG, (c) a path that does not exist, (d) a PNG over 1.5 MB, (e) a relative path; an answer that
  carries a picture of its own keeps exactly that one.
- **I4** with `--no-inline-pictures`, the answers of I1, I2 and I3 are byte for byte the answers of the lane's base
  binary (improve/mcp-compact-schemas, built before this change) to the same requests; and campaigntest's C9 to C11
  pass unchanged.
- **I5** on the embedded engine, an `lpbf_compensate` job of the 12 x 4 x 4 mm block of `tools/lpbfflow.py` section 17
  (its test inherent strain and test elastic values, labelled as such there, one update): `results_render {job_id}`
  answers ok with one PNG whose SHA-256 equals that of the file `history[best_iteration].render` names, and the value's
  `iteration` equals `best_iteration` and its `max_deviation_mm` that build's in the summary; `{job_id, iteration: 0}`
  answers the PNG of `history[0].render`; an iteration the history does not hold is refused `INVALID_PARAMS` with a
  message naming the iterations it holds. `job_status` of the finished job, through MCP, carries two pictures, byte for
  byte the first two distinct PNG paths of its value in key order (found by the test's own walk).

Results, on the development Mac at background priority:

- First run, 2026-11-07: `python3 tools/campaigntest.py` 432 passed, 2 failed, both on the test's own fixture: its
  PNG meant to be over 1.5 MB was 600 713 bytes (the test's encoder compressed it), so it was attached, as a picture of
  that size should be, and I3 (d) did not test what it says. The fixture now stores the pixels uncompressed (1 700 x
  1 000, 1.7 MB); no criterion changed. Second run: 434 passed, 0 failed, I1 to I4 met, I4 against
  `build/base/openphysics-mcp` built from the lane's base before any source change (every one of the eight answers byte
  for byte), C9 to C11 unchanged. Again on 2026-11-08 with the package complete: 434 passed, 0 failed.
- The package's review (2026-11-08) found that I3 (e) did not test what it says either: its relative path,
  `preview.png`, led to no file from the servers' working directory, so it was refused as missing and the check would
  have passed without the rule against relative paths. The fixture now names the preview PNG by a path relative to the
  servers' working directory that does lead to it under the read root (the test checks that it does), so only that rule
  can refuse it; no criterion changed. Shown on a copy of the server built without the rule (`path[0] != '/'` taken out
  of `inline_pictures`): the old fixture passed there and the new one fails, while both pass on the real server.
  `python3 tools/campaigntest.py` then passed 435, 0 failed (the one added check is that premise), I4 again against
  `build/base/openphysics-mcp`.
- I5 (`tools/mcplabtest.py`) met on its first run (2026-11-07) and again on 2026-11-08: `results_render` of the
  compensation job answers the best build's picture and its `max_deviation_mm`, iteration 0 its own, iteration 7 is
  refused naming "0, 1", and `job_status` carries the job's first two pictures.
- What a model is shown grows by the descriptions and keys of this package (`tools/mcpsizes.py`, characters a model is
  shown, base binary against this one): `results_render` 4 066 to 4 365, `nozzle_wall_loads` 1 183 to 1 498,
  `nozzle_flow` 2 266 to 2 551, `cad_part` 3 673 to 3 818, `cad_check` 1 972 to 1 998, and the new `campaign_report` 958.
  The design profile 178 639 to 179 709 (still within P1's 190 000), `--lab` 306 886 to 308 914 (106 tools), the default
  268 773 to 270 030 (80 tools), `--lean` 42 163 to 43 892 (33 tools).
- On the merged tree of the third wave (improve/wave3-int, 2026-11-08; docs/release/GATES.md) the design profile
  shows a model 188 211 characters, 1 789 under P1's 190 000: the shape sensitivity (`analysis_run`, `results_query`,
  `results_render`) and sections 22 and 23 of lpbf-build.md (`lpbf_build_run` 28 818 to 33 661, its compact
  siblings 780 each) grew it beside this package. The next key added to a tool of the design profile will meet P1.

## Verification status

| Check | Kind | Result (2026-09-15) |
|---|---|---|
| `python3 tools/mcptest.py` | protocol test with an independent stdlib client | 194 passed, 0 failed: lifecycle, version negotiation, tool discovery, protocol errors, tool execution errors, idempotent retry, revision conflict, stdout purity, clean shutdown, bridge mode surviving client exit |
| `python3 tools/amflow.py` | complete analysis path over MCP stdio with a scripted client (no model) | 71 passed, 0 failed: STL import, surface discovery, selections, view images as MCP image content, material, mesh, supports and loads, validation, analysis job, result query and image, VTU/CSV/summary export with an independent VTU check, job surviving a client disconnect, idempotent retry without a duplicate run |
| Claude Code 2.1.217, `claude -p --mcp-config` | real client | the client started `openphysics-mcp`, completed initialization and discovered all 8 tools of that build (`status: connected`; the server now has 32). The model turn then failed with "OAuth session expired and could not be refreshed", so no tool was called by the model. Re-run after `claude` has been logged in again. |
| `python3 tools/campaigntest.py` | the design workbench with the independent stdlib client (2026-10-29, on the surface node) | 233 passed, 0 failed: campaign.json and every events.jsonl line hold exactly the contract's keys, seq without gaps, the stage of 18 calls (cad, flow, thermal, structural, modal, print, report, other), failed calls with their codes, PNGs saved with the SHA-256 of the bytes the client received, listed files hashed, notes with numbers and iterations, resume; lab_render's PNG of the size asked and labfilm's colour range; lab_probe against the closed form of a linear field written by an independent .lab writer (within 2e-5, float32 storage) and identical to build/labprobe's printed digits; the design profile's tool list; `openphysics-ctl call --images` |
| `python3 tools/campaigntest.py` | the same, with the design profile's single table and the background runs (2026-11-04, on the Mac, at background priority) | 372 passed, 0 failed in 46 s: P1a the 60 names `--print-profile design` prints and the design tools/list are the decided membership; P1c `mech_dynamics_run` under design refused -32602 with "served by --profile full"; P1d `nozle_flow` answered "did you mean nozzle_flow?" in both profiles; P1e no `run_status` and no long tool's `wait_seconds` under design, and a call with it refused before it runs; B0 to B9 on a stub lab: `nozzle_flow` with `wait_seconds` 1 answered running in 1.21 s, then a ping in under 1 ms and tools/list in 35 ms, a second start refused `BUSY`, the server killed with SIGKILL and a new one's `run_status` found the finished records, record.log's last line the stub's byte for byte, the answers equal to the waiting calls' (the waiting call took 8.7 s and left no background files), the campaign's two events under the starting tool's stage; the first run (370 of 371) failed only C9, on macOS's /var symlink, which failed the same way at 7b7b111 and was fixed in the recorder |
| `python3 tools/design/sweeptest.py --no-cad` | D1 to D7 and D10 (2026-11-04, the Mac; D8 needs Open CASCADE, not built here) | 31 passed, 0 failed: D10, the real sweep program through the built server in the background, answered the same table and best point as the waiting call |
| `python3 tools/campaigntest.py` | the review's fixes, B10 to B13 added and B9 amended before their first run (2026-11-05, on the Mac, at background priority) | 401 passed, 0 failed (also inside `make test-quick`: 29 steps passed in 218 s, campaigntest 64 s). B10: while `cad_part slowp` ran in the background, `cad_lattice` and `cad_check` of slowp, with and without `wait_seconds`, `print_slice` of a path in its folder and `geometry_import` of one were refused `BUSY` ("the background run of cad_part named slowp is still computing") and made no folder; a path in a running sweep's folder was not refused; after the run, `cad_lattice` of slowp started. B11: the drivers' helpers answered the record, said so under `--profile design`, and with a 3 s timeout raised `TimeoutError` or answered `TIMEOUT`. B12: a 2 s limit ended the run in 2.19 s (end.json 2.144 s), group gone, no `resolution_mm` advice. B13: a leftover `answer.json.tmp99999` no longer blocked the next start. The same test against the reviewed binary (51c3b56) failed 14: B10 ten times (`cad_lattice` of the running part started), B12 twice (5.54 s, the `resolution_mm` text), B3 and B13 (`IO_ERROR` on the start) |
| `python3 tools/design/sweeptest.py --no-cad`, `python3 tools/nozzleflowtest.py quick`, `python3 tools/mcptest.py` | after the fixes (2026-11-05, the Mac) | sweeptest 30 checks passed, 0 failed (D10 included; counted as the PASS lines of the log); nozzleflowtest quick 14 passed, 0 failed; mcptest 545 passed, 0 failed |
| `python3 tools/mcptest.py`, `python3 tools/campaigntest.py`, `python3 tools/schemaverdicts.py --base-bin build/base` | compact schemas, K1 to K9, P1f, and after the review K3a and K7a (2026-11-07, the Mac, at background priority; [the section above](#compact-schemas-2026-11-07)) | mcptest 584 passed, 0 failed (580 before the review); opstest 408 passed, 0 failed; campaigntest 421 passed, 0 failed; schemaverdicts: 1 163 distinct requests, the same verdict and message on af54646's schema files and the new ones for every one, and tools/list with `--full-schemas`, two refusals and `ops.list` byte for byte af54646's; mcp_http_test 198 passed, 0 failed |
| `python3 tools/pyclienttest.py` | the Python client `python/openphysicsai` (docs/python.md) on a scripted server and through the built engine (2026-11-07, the Mac, at background priority) | 42 passed, 0 failed in 8.4 s; after the review's fixes (job_wait on jobs of a run directory, P1m against a stubbed load, P3a skipped without NumPy) 45 passed, 0 failed in 17.5 s, and 43 passed with P3a skipped under Python 3.9.6 without NumPy; after the second review's fix (2026-11-08, job_wait stops on any state but queued and running, P1k3) 47 passed, 0 failed in 17.8 s, and 45 with P3a skipped under 3.9.6: tool errors, text-only answers, pictures with their SHA-256, JSON-RPC errors, a crash, a timeout, notifications, paged tools, jobs and background runs mapped exactly; a 100 x 10 x 10 mm cantilever -0.961 % from Timoshenko, the npz's tip mean equal to `results_query`'s, the HTTP adapter's bitwise the stdio one's; with `--ports af54646`, agent_standin.py and coldgas_nozzle.py `--stages design` gave the same transcript and record as before their port. mcptest 545 of 545 on the moved client |
| Codex | real client | not verified: no `codex` command-line client is installed on this machine; the configuration above follows the format of the existing `~/.codex/config.toml` |

Until a model-driven session completes, treat the Claude Code and Codex integrations as protocol-verified only.

## ChatGPT plugin development (2026-10-03)

The native C MCP tools also run through a local Streamable HTTP adapter. It is Python standard-library transport
and process glue; the physics, project validation, asynchronous jobs and result queries remain in the same C engine.
The native viewer remains the result inspector. No model API key or external inference service is needed by the adapter.

```bash
make am
./openphysics --listen
# Or run ./openphysics-server when the viewer is not needed.
python3 tools/mcp_http.py --port 8787
```

Endpoint: `http://127.0.0.1:8787/mcp`. The adapter defaults to `openphysics-mcp --connect`: all sessions use the running
native engine, and jobs survive an HTTP-session DELETE or disconnect. Start a persistent engine first. For an isolated
protocol check only: `python3 tools/mcp_http.py --port 8787 -- --embedded --workspace /tmp/openphysics-http`.
Embedded sessions each own an engine and stopping that session cancels its jobs; use connect mode for real work.

The adapter supports POST JSON responses, MCP session IDs, version checks and DELETE. GET returns 405 because this
implementation does not offer an optional SSE stream. There are at most eight native backend processes (configurable
1-32), and input messages are limited to 1 MiB. It binds loopback only and rejects foreign Host and Origin headers.
Close idle sessions with DELETE to recover capacity. It does not serve result files or arbitrary filesystem URLs.

Tool discovery now includes explicit read-only, destructive, idempotent and open-world annotations for every tool,
and output schemas for the structured result envelope. The capabilities result names the available FDM/FFF and
inherent-strain LPBF operations and their exclusions. It must not be read as a claim that all lab solvers are typed
MCP operations: lab scenarios still use `build/labrun` and the app's library.

Verification: `python3 tools/mcp_http_test.py` uses an independent HTTP client to check the native engine, lifecycle,
state retention, embedded-session isolation, bounds and rejected origins; `python3 tools/mcptest.py` checks stdio.
These are protocol checks, not a model-driven ChatGPT session or a published plugin.

The [official MCP server guide](https://developers.openai.com/plugins/build/mcp-server) specifies Streamable HTTP,
accurate tool annotations and a stable authenticated HTTPS deployment for public submission. This adapter is the
single-user local development building block. Public hosting, identity/authorization, multi-user workspace isolation,
privacy information and an actual ChatGPT developer-mode test remain required before publication. Do not expose this
local adapter through a public proxy as a production server.
