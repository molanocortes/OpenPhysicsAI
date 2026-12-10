# The Python client: `python/openphysicsai`

A Python package, in this repository only, for scripts, notebooks and agents that drive OpenPhysicsAI without an MCP
host: it starts or reaches `openphysics-mcp`, calls its tools, maps their errors to exceptions, keeps their pictures
with their SHA-256, waits for jobs and background runs, and reads the result files (`results.npz`, `results.nvr`,
`.lab`) with the Python standard library, NumPy being optional. It is not on PyPI: publishing it, and under what name,
is the owner's decision (survey candidate competitive-gaps-python-client, 2026-11-04). Its `pyproject.toml` carries the
classifier `Private :: Do Not Upload`, which PyPI refuses; [python/README.md](../python/README.md) is the package's own
short page.

Status (2026-11-07): the acceptance criteria below were written and committed before the first line of the package;
every one was met on its first run on this Mac ("Results"). The package's review found three defects the same day;
the criteria were amended first, with the date and the reason, and the fixes met them ("Review corrections"). A second
review (2026-11-08) found two more, a latent one in `job_wait` (P1k3 added first) and two references in this page to
work held back from the public copy; both are fixed ("Second review corrections").
Implemented, verified and integrated (tools/mcptest.py and
two ported scripts run on it); it is a client of the MCP server, not one of its tools.

## Where it comes from: it grows out of tools/mcptest.py's Client (decision of 2026-11-07)

`tools/mcptest.py` holds the protocol test of the server and, inside it, a JSON-RPC client written with the standard
library. 53 tracked Python files import that client (demos, Thermal Sim examples, the release evaluation, research
figures, most `tools/*flow.py`), so it is already the shared client in all but name. Eight
scripts still carry clients of their own (`tools/agent_standin.py`, `tools/cadagenttest.py`, `tools/cadcelltest.py`,
`tools/cadprinttest.py`, `tools/enginesflow.py`, `tools/render/printbuild.py`, `tools/xr/change_test.py` and the
`Server` of `tools/pipeline/coldgas_nozzle.py`).

A second shared client beside it would leave two to maintain, so the package grows out of it:

- `openphysicsai.session.StdioSession` is mcptest's `Client` moved into the package with its behaviour unchanged:
  the process, the line framing, the limit that stretches on a busy machine, and the raw `request`, `notify`,
  `initialize`, `call` and `close` that return the JSON-RPC messages as they came. What is added only widens it: a
  command given whole, a `timeout` on `request`, where the server's standard error goes, and whether every line is kept.
- `tools/mcptest.py` keeps the name `Client` as a subclass that only fixes the command (`$OPENPHYSICS_BIN/openphysics-mcp`
  and the arguments given) and its "mcptest:" label on standard error. `structured`, `box_stl`, `check`, `close`,
  `MCP`, `SERVER`, `CTL`, `ROOT`, `busy_factor` and `BUSY_MAX` stay importable from it. Its 53 importers change nothing.
  The protocol test stays independent of the C server, which is what its independence was for.
- `openphysicsai.Client`, the typed layer for scripts, is built on a session (stdio, or HTTP through
  `tools/mcp_http.py`).
- `tools/labread.py` keeps `LabFile` and `Part` and its command line, re-exported from `openphysicsai.readers`.
- Ported to the typed client in this package: `tools/agent_standin.py` and the `Server` of
  `tools/pipeline/coldgas_nozzle.py`. The six other own clients stay as they are here, each with the reason in
  "Results".

## Using it

```python
import sys; sys.path.insert(0, "/path/to/OpenPhysicsAI/python")   # or: pip install -e /path/to/OpenPhysicsAI/python
from openphysicsai import Client, ToolError
from openphysicsai.readers import read_npz

with Client.spawn(workspace="/tmp/ws", read_roots=["/tmp/parts"], write_roots=["/tmp/out"],
                  images_dir="/tmp/out/pictures") as c:
    c.call("project_create", name="beam", overwrite=True)
    c.call("geometry_import", path="/tmp/parts/beam.stl", units="mm", name="beam")
    # ... material_assign, selection_create, boundary_apply, mesh_generate, as over any MCP client
    job = c.call("analysis_run", analysis="static_structural")["job_id"]
    c.job_wait(job, on_progress=lambda st: print(st["state"], st.get("progress")))
    npz = c.call("results_export", job_id=job, formats=["npz"])["files"][0]["path"]
z = read_npz(npz)                     # NumPy arrays when NumPy is there, else Array objects
u = z["displacement_m"]               # (N, 3), SI units; z.metadata names every member's unit
```

| Part | What it does |
|---|---|
| `Client.spawn(binary=None, *, embedded=True, connect=None, workspace, read_roots, write_roots, lab, lab_results, campaigns, profile, args, env, cwd, stderr="tail", images_dir, timeout=120, busy_stretch=False)` | starts `openphysics-mcp` (the binary given, else `$OPENPHYSICS_BIN`, else this repository's, else the one on PATH) with the options of [docs/mcp-clients.md](mcp-clients.md) |
| `Client.command(cmd, ...)`, `Client.http(url, ...)` | any server command line (an MCP configuration's), or the local HTTP adapter `tools/mcp_http.py` |
| `call(tool, args=None, /, *, timeout=None, raise_error=True, images_dir=None, **arguments)` | one tool call: a `Result`. The tool's name and the dict are positional only, so every argument name (run_status's `tool` and `name` too) can be a keyword |
| `Result` | `ok`, `value`, `error`, `revision`, `replayed`, `images`, `structured` (the whole structuredContent), `raw` (the JSON-RPC answer without the pictures' base64), `seconds`; `result[key]` and `result.get(key)` read the value |
| `Image` | `name`, `mime_type`, `sha256`, `size`, and `path` (kept as `DIR/<tool>_<k>_<name>`, as `openphysics-ctl --images` names them; a name already taken in DIR by other bytes gets `-2`, `-3` before its extension, so an earlier file is never replaced) or `data` (in memory, without an `images_dir`) |
| `tools()`, `serves(name)` | the server's tools, every page, asked once |
| `job_wait(job_id, *, poll_s=20, limit_s=None, on_progress=None)` | follows `job_status` while the job is queued or running, as `openphysics-ctl --wait` does: the last status when the job succeeded or paused, `JobFailed` for any other state, which is when it failed or was cancelled, or, for a job found in a run directory (an earlier session or another process), was interrupted, unknown or unreadable, and also for a state the client does not know (code `UNEXPECTED_STATE`) or an answer without a state (code `NO_STATE`). `job_status` waits only for a job of this session and answers any other at once, so `job_wait` asks again no sooner than `poll_s` (at most 60 s, `job_status`'s bound) after the last question |
| `call_long(tool, args=None, /, *, wait_seconds=50, timeout=1200, ...)` | a long tool in the background, followed with `run_status` (docs/mcp-clients.md, background runs): the same answer as a call that waits, and no single answer waits longer than `wait_seconds`; where `run_status` is not served (`--profile design`), one call that waits |
| `campaign_start`, `campaign_note`, `campaign_status`, `Client.number(value, unit, state, ...)` | the campaign record of [docs/campaign.md](campaign.md) |
| Errors | `OpenPhysicsError`, and below it `ToolError` (`code`, `message`, `hint`, `details`, `tool`, `result`), `JobFailed` (a `ToolError` with `state` and `status`), `ProtocolError` (a JSON-RPC error: `code`, `message`), `ServerExited` (also an `EOFError`: `returncode`, `stderr_tail`), `CallTimeout` (also a `TimeoutError`: `folder` for a background run, which goes on) |
| `openphysicsai.readers` | `read_npz(path, numpy=None)` (members read when first asked, `metadata`), `read_npy` (probe files), `read_nvr` (`header`, `arrays` flat as stored, `vectors(name, width)`), `LabFile` and `Part` (NumPy needed), `Array` (an array without NumPy: `dtype`, `shape`, `values`, `tolist()`, `tobytes()`) |
| `openphysicsai.session` | `StdioSession` and `HttpSession`: the raw JSON-RPC, for protocol tests (mcptest uses it) |

A timeout is the caller's: the typed client does not stretch it on a busy machine unless `busy_stretch=True`, which
is mcptest's behaviour. The server's standard error is kept in a bounded tail by default ("tail", 64 KiB), so a long
session never blocks on a full pipe, and a crash says what the server said last.

What stays as it is, with the reason: `tools/mcp_http_test.py` keeps its own HTTP client, deliberately independent of
the adapter's users; `tools/design/sweep.py` is a program the server itself runs for `design_sweep`, with its own
nested client; `tools/cadagenttest.py`, `tools/cadcelltest.py` and `tools/cadprinttest.py` need the Open CASCADE build
to be rerun after a port, `tools/enginesflow.py` the outside engines (Code_Aster and MOOSE on the compute node, offline
on 2026-11-07), `tools/xr/change_test.py` and `tools/xr/xr_test.py` the app and the headset link, and
`tools/render/printbuild.py` long builds; `tools/nozzleflowtest.py` (`call_long`) works on mcptest's `Client`, so it
is on the package already. Porting those that need a prerequisite is a later
step, each with its own before and after run.

## Acceptance criteria (written 2026-11-07, before the first run)

The checks are `tools/pyclienttest.py` (with a scripted server, `tools/pyclient_fake.py`, and with the built engine),
and the existing suites named below. Every criterion is exact unless a tolerance is given.

**P1 The protocol, on a scripted server.** `tools/pyclient_fake.py` is a stdio MCP server in Python whose answers are
written in the test. Against it:

- P1a A tool that succeeds: `Client.call` returns a `Result` with `ok` true and the `value`, `revision` and `replayed`
  the server sent; `result["key"]` reads the value.
- P1b A tool that fails (`isError` true, `structuredContent.ok` false): `ToolError` whose `code`, `message`, `hint` and
  `details` are the server's error object's, and whose `tool` is the tool's name. With `raise_error=False` the call
  returns the `Result` with `ok` false and `error` equal to the server's error object.
- P1c An answer with no `structuredContent` (the envelope only as text content, as revision 2024-11-05 sends it): the
  same `Result` as P1a, and the same `ToolError` as P1b.
- P1d Pictures: an answer with two image items. With `images_dir`, the files are `DIR/<tool>_<k>_<name>` (k from 1,
  the name with only letters, digits, `.`, `_` and `-` kept, `image` when empty: the convention of
  `openphysics-ctl --images`), their bytes are the server's, `Image.sha256` is the SHA-256 of those bytes, and no
  base64 data is left in `Result.raw`. Without `images_dir`, `Image.data` holds the bytes, with the same SHA-256.
- P1e A JSON-RPC error (`-32602`): `ProtocolError` with that code and the server's message.
- P1f A server that writes a line to standard error and exits with code 3 during a call: `ServerExited` with
  `returncode` 3 and that line in `stderr_tail`. The next call raises `ServerExited` in under 1 s.
- P1g A tool that answers after 3 s, called with `timeout=0.5`: `CallTimeout` (a `TimeoutError`) after 0.5 to 1.5 s.
  The late answer is then skipped by its id, and the next call returns its own answer.
- P1h A notification (a message without an id) sent before the answer is skipped.
- P1i Arguments: `call("run_status", tool="t", name="n")` sends exactly `{"tool": "t", "name": "n"}` (the tool's name
  and the arguments are positional only, so any argument name works as a keyword), and `call("x", {"a": 1}, b=2)`
  sends `{"a": 1, "b": 2}`.
- P1j `tools()` follows `nextCursor` over two pages and returns the 5 tools of the script; `serves(name)` answers from
  that list.
- P1k `job_wait`: a job that answers queued, running at 0.5, then succeeded returns the last status, and
  `on_progress` is called once per intermediate answer (2). A job that ends failed raises `JobFailed` with `state`
  "failed" and the job's error code.
- P1k2 (added 2026-11-07 after the package's review, written and committed before the fix; P1k above is unchanged)
  `job_status` waits only for a job of this session. For a job found in a run directory (an earlier session or another
  process) the engine answers at once (`op_job_status`, src/ctl/ops_analysis.c), and there the states interrupted,
  unknown and unreadable are final (src/ctl/runindex.c). Before the fix, `job_wait` knew none of the three and asked
  again without pause: the review counted 33 383 `job_status` calls in 1 s against a stub (2 441 here at background
  priority), and without `limit_s` it never returned. Against the scripted server: a job that answers interrupted, one
  that answers unknown and one that answers unreadable, each at once, each raise `JobFailed` with that `state` after
  exactly one `job_status` call. A job that answers running at once every time (as a job running in another process
  does), followed with `poll_s=0.25` and `limit_s=1`, raises `CallTimeout` 1.0 to 2.5 s after the first call, having
  asked `job_status` 3 to 6 times.
- P1k3 (added 2026-11-08 after the package's second review, written and committed before the fix; P1k and P1k2 above
  are unchanged) `job_wait` asks again only while the state is queued or running, as `openphysics-ctl --wait` does
  (src/ctl/cli_local.c). Before the fix it stopped only on the states it listed by name, so any other state, or an
  answer without a state, made it ask forever when `limit_s` was left out (the default). No state the engine reports
  today (src/ctl/jobs.c, src/ctl/runindex.c) falls outside its lists: this guards against a state added later and an
  answer without one. Against the scripted server, followed with `poll_s=20` and `limit_s=5`: a job that answers a
  state the client does not know ("archived"), and one whose answer carries no state, each at once, each raise
  `JobFailed` (a `ToolError`) after exactly one `job_status` call, the first with `state` "archived" and that word in
  its message, the second with `state` None and a message saying the answer had no state. Run against the client
  before the fix, the same check must fail (by `CallTimeout` after about 5 s), so that it is seen to test the change.
- P1l `call_long`: a tool that answers `{running: true}` and whose `run_status` answers running once more and then the
  tool's own answer returns that answer, with `run_status` asked with the tool's name and the run's name. Against a
  run that never ends, with `timeout=2`, it raises `CallTimeout` whose message names the run's folder. On a server
  whose tool list has no `run_status`, it makes one call, without `wait_seconds` in the arguments sent.
- P1m The busy stretch is off by default in the typed client (a timeout is the caller's), and on with
  `busy_stretch=True` (mcptest's behaviour). How it is checked (changed 2026-11-07 after the package's review; the
  criterion's words are unchanged): the check first replaces the session class's measure of the load with one that
  says the machine is ten times oversubscribed. The default typed client must still raise `CallTimeout` after 0.5 to
  1.5 s when it calls the tool that answers after 3 s with `timeout=0.5`. With `busy_stretch=True`, the same call must
  return that tool's answer, because its limit stretches to 5 s. The first version compared the client's factor with
  1.0, which an idle machine gives anyway, so it could pass whether or not the stretch was off.

All of P1 runs in under 30 s.

**P2 mcptest's users keep working.**

- P2a `python3 tools/mcptest.py` on the same build passes the same number of checks after the move as before it
  (counted on this worktree's build of af54646 before any change), with 0 failed.
- P2b `python3 tools/labread.py` prints the same lines for the same `.lab` result before and after, and
  `labread.LabFile is openphysicsai.readers.LabFile`.
- P2c `make test-quick` through the limiter passes every step (campaigntest's B11 drives coldgas_nozzle's `Server`,
  which is then built on the package).

**P3 The readers against independent readers**, on the job of P4:

- P3a `read_npz` with NumPy and with `numpy=False` (standard library only) give every member with the same dtype,
  shape and values, bit for bit, and the NumPy path's arrays are bitwise those of `numpy.load(path, allow_pickle=False)`.
  Without NumPy (amended 2026-11-07 after the package's review): NumPy is optional for the package and for
  `make test-quick` (docs/release/INSTALL.md), and no other quick step imports it. Where NumPy cannot be imported, P3a
  cannot be evaluated, so `tools/pyclienttest.py` reports it as SKIPPED, by name, and counts it neither as passed nor
  as failed. The standard-library reader is still checked there, by P3b (read_nvr against read_npz, both without
  NumPy) and by P4a and P4b (the npz's tip mean against Timoshenko and against `results_query`). Before this amendment
  the test failed without NumPy (40 passed, 2 failed under `/usr/bin/python3` 3.9.6). With NumPy, P3a is unchanged.
- P3b `read_nvr` of the job's `results.nvr`: its arrays `u` and `xyz`, as (N, 3), equal the npz's `displacement_m` and
  `nodes_xyz_m` bit for bit, with NumPy and without.

**P4 End to end through the built engine** (`openphysics-mcp --embedded`, only the typed client): a box of
100 x 10 x 10 mm as STL in mm; a material defined by the test (E 200 GPa, nu 0.3, 7850 kg/m3, status user_supplied,
provenance "test values of the beam benchmark", labelled as test values, not a material of record); a voxel mesh of
2.5 mm (40 x 4 x 4 hex8 with incompatible modes, the default, the case of docs/analysis.md's verification table);
the face x = 0 fixed; 100 N in -z on the face x = 100 mm; `analysis_run`, `job_wait`, `results_export` npz.

- P4a The mean z displacement of the tip face's nodes, read from the npz (`selection_nodes__tip`), is within 2 % of
  Timoshenko's FL^3/(3EI) + FL/(kappa G A) = 0.20156 mm (kappa = 5/6, G = E/(2(1 + nu))), deflecting in -z.
  docs/analysis.md records -0.96 % for this beam on these elements (femtest); the bound is studyflow R1's.
- P4b That mean equals `results_query`'s mean of the z displacement on the selection `tip` within 1e-12 relative.
- P4c `results_render` with `images_dir` saves one PNG whose SHA-256 is that of the file's bytes and whose IHDR size is
  the width and height asked.
- P4d Campaign: `campaign_start` (root in the test's folder), the calls above, then `campaign_note` with the P4a number
  (unit mm, state computed): `campaign_status` reports the campaign open, and the last line of its `events.jsonl` is the
  note with that number as given.
- P4e The same model through the HTTP adapter (`tools/mcp_http.py`, embedded backend, a free port on 127.0.0.1), with
  `Client.http`: `results_query`'s mean is bitwise the stdio session's.

**P5 The ported scripts give the same answers.**

- P5a `tools/agent_standin.py` before the port (af54646's file) and after it, each run with the same MCP
  configuration (`openphysics-mcp --embedded`, its own workspace) on the same build: every transcript line identical.
- P5b `tools/pipeline/coldgas_nozzle.py --stages design` before and after, each in a fresh run folder on the same
  build: the same log lines apart from the clock at the start of each line and the seconds of each call, the same
  keys in `state.json` with the same values apart from the campaign's id and folder, and the same sequence of (tool,
  ok) in the campaign's `events.jsonl`. campaigntest B11 (h2, h3, h4) passes with the ported `Server` (within P2c).

**What these criteria do not claim.** P4a checks the path from a script to a number against beam theory; the solver's
own verification is femtest's and studyflow's. The HTTP check (P4e) is the local development adapter, not a hosted
deployment. Nothing here is a test with a real AI model.

## Results (2026-11-07, this Mac, through the wave's limiter at background priority)

Every criterion was met on its first run, and none was changed. The worktree's own build of af54646 (openphysics-mcp,
-server and -ctl, build/propulsion, build/labprobe, build/labrun) served every run.

| Criterion | Result |
|---|---|
| P1 the scripted server | 30 of 30 checks on the first run, in 7.5 s at a load average of about 10; the same 30 under Python 3.9.6 (`/usr/bin/python3`) and 3.12.2, 7.8 s each |
| P2a mcptest | 545 passed, 0 failed before the move (af54646's code on this build) and after it, alone and as a row of test-quick |
| P2b labread | the command line printed the same lines at af54646 and after, for the result of `examples/lab/apophis_flyby.json`; `labread.LabFile is openphysicsai.readers.LabFile` |
| P2c test-quick | `QUICK_JOBS=2 make -j2 test-quick`: all 34 steps passed in 306 s after the build, load average 7.4 to 9.3 (pyclienttest the 34th, 42 of 42 in 19 s; campaigntest 418 of 418 with B11 on the ported `Server`, the same 418 as af54646's tools give on this build) |
| P3a read_npz | 21 members: the same dtype, shape and bytes with NumPy, with the standard library only, and from `numpy.load` |
| P3b read_nvr | `u` and `xyz` as (N, 3) bitwise the npz's `displacement_m` and `nodes_xyz_m`, with NumPy and without |
| P4a Timoshenko | mean z displacement of the 25 tip nodes -0.1996224738499392 mm against 0.20156 mm: -0.961 % (bound 2 %; docs/analysis.md records -0.96 % for this case). The mesh: voxel_hex8, 640 elements, 1025 nodes |
| P4b the engine's query | `results_query`'s mean on `tip` equal to the npz's, relative difference 0 |
| P4c the picture | one PNG of 640 x 400, its SHA-256 that of the file |
| P4d the campaign | `campaign_status` open, 15 events; the last line of events.jsonl the note, `tip_deflection` -0.1996224738499392 mm, computed |
| P4e HTTP | the mean through `tools/mcp_http.py` bitwise the stdio session's |
| P5a agent_standin | the 9 transcript lines identical before and after ("The tip rises 1.384 mm once the part is cut off the plate (0.031 mm while it is still on it)."), exit 0 |
| P5b coldgas_nozzle | `--stages design` before and after: the same 7 log lines but the clock and the seconds, the same state.json keys and values but the campaign's, the same 5 (tool, ok) events, exit 0 both |

Beside the criteria: `tools/amflow.py`, one of mcptest's importers, passed 71 of 71 after the move. The release
layout (`share/openphysicsai/tests/` beside `share/openphysicsai/python/`, as `tools/package.sh` now copies it) imports
mcptest and studyflow. `pip install -e python/` works offline in a venv of Python 3.12.2 (pip 24.0, its setuptools
83.0.0, `--no-build-isolation --no-index`) and imports from `python/`; the Mac's Python 3.10 (pip 21.2, setuptools
57.4) cannot read the `[project]` table of `pyproject.toml` without fetching a newer setuptools, so there the package is
used from `sys.path`, as the repository's scripts use it. `tools/linkcheck.py` and `tools/states_check.py` (with its
selftest) pass. Logs: `build/pc-logs/`, `build/test-quick.log` and `build/pyclienttest.json` of the worktree.

### Review corrections (2026-11-07)

The package's review found three defects. The criteria were amended first (P1k2 added, P1m's check and P3a without
NumPy stated, in their own commit), and the code and the test were changed after that.

- `job_wait` did not know the final states of a job found in a run directory (interrupted, unknown, unreadable), and
  it never paused between questions, although `job_status` answers such a job at once. Against the review's stub it
  made 33 383 `job_status` calls in 1 s (2 441 here at background priority), and without `limit_s` it never returned.
  Now it raises `JobFailed` for those states, with the status's own reason in the message and its recovery options as
  the hint, and asks again no sooner than `poll_s`. It also sends `wait_seconds` as at most 60 s (the schema's bound,
  which a larger `poll_s` would have broken) and never past `limit_s`. P1k2 was met on the fix's first run: each of
  the three states raised `JobFailed` after one call. The job running in another process timed out after 1.00 s with
  4 calls; traced without the limiter it made 5, one every 0.25 s. The review's stub now ends after one call.
- P1m's check could pass on an idle machine whether or not the stretch was off. Against a stubbed load of ten times the
  cores, the default client timed out at 0.5 s, and `busy_stretch=True` accepted the 3 s answer ("stretched 10.00
  times").
- `pyclienttest.py` failed without NumPy (40 passed, 2 failed under `/usr/bin/python3` 3.9.6), which made NumPy an
  unwritten prerequisite of `make test-quick`. Under 3.9.6 it now gives 43 passed, 0 failed, 1 skipped (P3a, by name).
  The tip mean, read there by the standard-library reader, is the same -0.1996224738499392 mm as `results_query`'s.

After the fixes, `pyclienttest.py` passed 45 of 45 with NumPy (P1's 34 checks in 15.6 to 16.1 s, under the 30 s).
Alone through the limiter it took 17.5 s at a load average of 5.1 to 5.6, within GATES.md (h)'s 30 s. With
`--fake-only --ports af54646` it passed 42 of 42: P5a's 9 lines, and P5b's 7 lines and 5 events, identical again, and
P2b. Every P4 number is bitwise the one before the fix. `QUICK_JOBS=2 make -j2 test-quick` through the limiter at dbb6522, load average 7.3 at the start and the end, passed
all 34 steps in 263 s (mcptest 545 of 545, campaigntest 418 of 418, pyclienttest 45 of 45 in 17 s). Logs: `build/pc-logs/fix-*.log` and `.json`,
`build/test-quick-fix.log`.

### Second review corrections (2026-11-08)

The second review found two defects, both minor; P1k3 was written and committed first (c079a49), then the fixes.

- `job_wait` stopped only on the states it listed by name, so a state added to the engine later, or a `job_status`
  answer without a state, would have made it ask forever when `limit_s` was left out (`tools/agent_standin.py` calls
  it so). No state the engine reports today falls outside its lists, so nothing triggered it. Now it asks again only
  while the job is queued or running, as `openphysics-ctl --wait` does (src/ctl/cli_local.c), and raises `JobFailed`
  for any other state: code `UNEXPECTED_STATE` for a state it does not know, `NO_STATE` for an answer without one; a
  `job_status` value that is not an object is read as one without a state. The messages for failed, cancelled,
  interrupted, unknown and unreadable are unchanged. The new check was first run against the client before the fix,
  where it failed as P1k3 requires: both jobs raised `CallTimeout` after 5.19 and 5.22 s with two `job_status` calls
  each (`build/pc-logs/fix2-before.log`). After the fix, P1k3 was met: each raised `JobFailed` after one call, in 4 and
  2 ms, the first with `state` "archived", the second with `state` None (`build/pc-logs/fix2-default.json`, "P1k3").
- This page named tools of work held back from the public copy (`tools/release/private/never-public.txt` lists the
  word, `.release-exclude` the folder), which `tools/release/export_public.sh`'s privacy scan of the public copy would
  have flagged. The two references are gone; the count of 53 importers stays, since those files are still importers.
  The lines this package adds were scanned against every pattern of never-public.txt and the export's generic
  patterns: no other match.

After the fix, `pyclienttest.py` passed 47 of 47 with NumPy, alone through the limiter in 17.8 s at a load average of
9 to 10 (P1's 36 checks in 16.2 s), within GATES.md (h)'s 30 s; every P4 number, the picture's SHA-256 and P3's 21
members are bitwise those of the first review's run. Under `/usr/bin/python3` 3.9.6 without NumPy: 45 passed, 0 failed,
1 skipped (P3a, by name). With `--fake-only --ports af54646`: 44 of 44, P5a's 9 lines and P5b's 7 lines and 5 events
identical to the first review's run, and P2b. `QUICK_JOBS=2 make -j2 test-quick` through the limiter at d8aad8b, load
average 9.0 at the start and 7.6 at the end, passed all 34 steps in 244 s after the build (mcptest 545 of 545,
campaigntest 418 of 418, pyclienttest 47 of 47 in 19 s). Logs: `build/pc-logs/fix2-*.log` and `.json`,
`build/test-quick-fix2.log`.

**What waits.** A run on Linux (the compute node was offline; CI's Linux jobs do not run test-quick). The six own
clients named above, each after its prerequisite. Publishing, and its name, for the owner.
