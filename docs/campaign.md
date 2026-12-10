# A design campaign on disk, and its report

Up: [AGENTS.md](../AGENTS.md) · the operations an agent calls: [mcp-clients.md](mcp-clients.md) · the five verification
states per capability: [map/states.json](map/states.json)

A campaign is everything an agent did for one design brief ("Design a rocket nozzle to be printed in metal and tested
using cold-gas thrusters"): every tool call in order, the CAD iterations, the flow, thermal and structural analyses,
the print simulation, the pictures, and the decisions with their reasons. The MCP server's recorder writes it as a
folder; the tools in `tools/campaign/` read the folder and make the visual report of every stage. Results stay out of
the browser (AGENTS.md rule 5): the report is Markdown with PNG and SVG pictures.

## The folder (the shared contract)

```
<root>/<campaign_id>/campaign.json  {"id","title","brief","created_utc","tool_version", optional "file_roots": {"workspace": abs,
   "lab_results": abs}}
<root>/<campaign_id>/events.jsonl   one JSON object per line: {"seq": int, "time_utc": str, "kind": "call"|"note",
   "tool": str (for calls), "stage": "cad"|"flow"|"thermal"|"structural"|"modal"|"print"|"report"|"other",
   "iteration": int|null, "args": object (large values truncated), "ok": bool, "duration_s": number,
   "result": object (a size-capped subset), "images": [{"path": "images/<seq>_<tool>.png", "sha256": hex, "caption": str}],
   "files": [{"path": str, "sha256": hex, optional "root": "workspace"|"lab_results"}], "text": str (notes), "numbers": {"name": {"value": number, "unit": str,
   "state": "implemented|verified|integrated|mcp|validated|demonstration", optional "source_tool": str, "source_seq": int}}, "decision": str (notes, optional)}
<root>/<campaign_id>/images/*.png
```

A picture a result names by its path instead of carrying it is copied into `images/` the same way, with its SHA-256 and
the caption `<tool> picture (WHERE)`, so that the stage's pictures appear in the report (2026-10-29,
[agent-pipeline.md](agent-pipeline.md)). The recorder looks in the result's `value` for the keys `preview_png` (`cad_part`
and `cad_check`: `files.preview_png`) and `render` (`lpbf_compensate`: the picture of each build in `history[k].render`
and `compensated_stl.render`, which `results_query` and `job_status` return once the job is done), at most 16 pictures a
call, each file once, and only when the result carries no picture of its own. WHERE is the JSON path the file name was at.

What the readers take from it, field by field:

- `seq` orders the events; it is unique and increases down the file. `time_utc` is ISO 8601 (`2026-10-29T08:15:02Z`).
- `kind` `call` is one tool call (`tool`, `args`, `ok`, `duration_s`, `result`); `note` is the agent's own entry
  (`text`, and `decision` when it chose something). Both may carry `numbers`, `images` and `files`.
- `stage` places the event in the campaign; the report shows the stages in the order listed above, and inside each
  stage the iterations in increasing order (`null` last, as "no iteration").
- `images[].path` is relative to the campaign folder. `files[].path` is relative to the campaign folder, or, with a
  `root`, to that root's folder, or absolute for a file kept elsewhere (see Relocatable paths below); `sha256` is the
  lowercase hex SHA-256 of the file's bytes.
- `numbers` are the quantities the campaign stands on. Every number has a unit (`1` for a ratio or a count) and one of
  the five verification states of AGENTS.md rule 4 (`implemented`, `verified`, `integrated`, `mcp`, `validated`), or
  `demonstration` when its inputs are demonstration data (rule 3). The state is that of the capability that made the
  number, as [map/states.json](map/states.json) records it.

Optional fields a writer may add, which the readers use when present:

- `numbers.<name>.source_tool` or `numbers.<name>.source_seq`: the tool, or the seq of the recorded call, that made the
  number (see Numbers from a tool below).

- `numbers.<name>.source_path`: where in this event's `result` the value was read (a JSON path such as
  `value.statistics.max`); `check.py` then confirms that the value is the one there.
- `numbers.<name>.vs`: the name of another number of the same event that is this number's abscissa in a convergence
  plot (a maximum stress `vs` the element size).
- `series`: `{"name": {"x": [...], "y": [...], "x_unit": str, "y_unit": str, "kind": "convergence"|"history"|"layers"}}`
  for a sequence an event computed.

## Relocatable paths (2026-10-29)

A campaign can be split between machines (Open CASCADE on the Mac, the solvers on a node) or moved, so the recorder does
not write the absolute path of a file it hashes when the file lies under a root it knows:

| The file lies under | `files[].path` | `files[].root` |
|---|---|---|
| the campaign folder | relative to it | none |
| the lab's results folder (`--lab-results`, default `<projects>/lab`) | relative to it | `lab_results` |
| the engine's workspace (`--workspace`, only with the embedded engine) | relative to it | `workspace` |
| anywhere else | absolute | none |

The roots are named once, in `campaign.json`: `"file_roots": {"workspace": "/abs/ws", "lab_results": "/abs/lab"}`. They
are written when the campaign starts and **refreshed by `campaign_start {resume}`** to the roots of the machine that
resumes, so the first call recorded on the other machine already names its roots. A reader on a machine whose roots
differ from `file_roots` gives its own: `report.py`, `check.py` take `--root workspace=DIR` and `--root lab_results=DIR`
(repeatable). A path that is absolute is used as it is, so campaigns recorded before this rule still check where they were
recorded. A `root` that `file_roots` does not name, or a path with a `root` that is absolute, is a departure from the
format. A file with a `root` whose root no reader names is reported missing, not skipped. The files still have to be
copied along: the hashes say whether they arrived intact.

A file lies under a root when its path does as the two are named, or when its real path lies under the root's real
path (2026-11-05, TASKS.md T26): the engine names its files by their real paths, while a root may be given through a
symbolic link, as a temporary folder under `/var` is `/private/var` on macOS. The recorded path is relative to the
root all the same, so it resolves against the root as `file_roots` names it. When the file lies under both the results
folder and the workspace, the deeper of the two is its root. `tools/campaigntest.py` checks this (C9, and C12 on a
link the test makes, so on Linux too).

## Numbers from a tool (2026-10-29)

The state of a number is the state of the capability that made it ([map/states.json](map/states.json)). For a number
that a tool call computed, the event is the call and its tool is the capability. A `campaign_note` is the agent's own
entry and belongs to no family, so by default only `demonstration` is accepted for its numbers and any other state is
reported as over-claimed. A note's number can say where it came from:

```
"numbers": {"throat_wall_margin": {"value": 40.2, "unit": "1", "state": "verified", "source_seq": 112}}
"numbers": {"thrust_n": {"value": 10.167, "unit": "N", "state": "verified", "source_tool": "nozzle_flow"}}
```

`source_seq` is the seq of an earlier recorded call (it must have succeeded; the recorder refuses a seq that was not
recorded yet, `load_campaign` one that is not a call or failed), `source_tool` a tool name (when both are given, the
tool must be that call's). `check.py` and the report then hold the claim against the families of that tool in
`states.json`: a `verified` state is accepted when some family of the tool has `verified: true`, and is still reported
when none has. The report shows `made by <tool>` beside such a number. This accepts a claim; it does not prove the number
came from the result (use `source_path` for that on a call's own event).

## What the readers derive

- **Trade-offs**: a number name that has values in two or more iterations, the last value of each iteration, plotted
  against the iteration.
- **Convergence**: a number name that occurs in two or more events of the same stage and iteration, plotted against
  its `vs` number when every occurrence names one, else against the event order; and every `series` of kind
  `convergence`.
- **Histories**: every `history` array of a `results_probe` result (`result.value.probes[k].history`, or the same under
  `result` directly); in the `print` stage it is the per-layer history of an LPBF or FFF build (one stored time per
  simulated layer). And every `series` of kind `history` or `layers`.

## The tools

All three are Python with the standard library only (no matplotlib, no PIL): PNG through a small encoder and decoder
of their own, plots as SVG.

```
python3 tools/campaign/report.py CAMPAIGN_DIR [--out DIR] [--root NAME=DIR]    # DIR/report.md and DIR/plots/*.svg (default CAMPAIGN_DIR/report)
python3 tools/campaign/dossier.py CAMPAIGN_DIR [--out DIR]   # DIR/dossier.png (one page, 1200 px wide) and DIR/dossier.json
python3 tools/campaign/check.py CAMPAIGN_DIR [--out DIR] [--root NAME=DIR]     # every number of report.md, the plots and the dossier traced
```

`report.md` holds, in order: the brief; a summary; every stage with each iteration, each call (tool, arguments,
outcome, duration), its pictures and their captions, its numbers with their units and verification states; the
trade-off, convergence and per-layer plots; the decision log; the verification states of the tools called, from
[map/states.json](map/states.json), with every number whose claimed state no family of its tool reaches; a provenance
table of every image and file with its SHA-256, recomputed from the file on disk; and any departure of the folder from
the format above.

`dossier.png` is the campaign on one page: the brief, each stage with the last picture of each iteration and its
numbers coloured by verification state (validated green, demonstration amber, failed calls red), and the latest
decisions. It ports the idea of an earlier design study's one-page dossier script without PIL; its text is the
renderer's 5x7 font from `src/render/swrender.c`. Every number drawn on it is listed with its source in `dossier.json`.

## The report through MCP: campaign_report (2026-11-07)

The three tools above ran only from a shell, so an agent in a client without one (Claude Desktop, ChatGPT) could record
a campaign but could neither make its report nor learn whether its numbers trace. `campaign_report {campaign?, root?}`
runs `report.py`, `dossier.py` and `check.py --json` on a campaign folder from the MCP server itself (package
mcp-agent-tools of the improvement wave, survey candidate agent-experience-campaign-report-tool, with the skeptic's
corrections). Decided before the first run:

- The campaign is the open one, or `campaign` (an id) in `root` (an absolute folder of campaigns, by default the server's
  `--campaigns` folder). The report is written where the shell tools write it, `FOLDER/report/`; the tool takes no other
  output folder, so the server writes nothing outside the campaign folder.
- The scripts are the lab repository's (`--lab REPO`; without `--lab`, the folder of the server's own program when the
  scripts are there). `--states REPO/docs/map/states.json` is passed to `report.py` and `check.py`, and each root this
  server has (its embedded engine's workspace, the lab results folder) as `--root workspace=DIR` and
  `--root lab_results=DIR`, as "Relocatable paths" above describes.
- The answer gives `report_path`, `dossier_path`, `dossier_json_path`, `check.summary` (the summary `check.py --json`
  prints), its first 20 failures and their total, `passed`, and the seconds each script took; and `dossier.png` as image
  content. `dossier.py` draws the page 1200 px wide, so the picture is sent as it is, never scaled (this settles the
  skeptic's correction 4: the image block is compared with the file itself); a `dossier.png` over 4 MB is not sent and
  the answer says so.
- A script that fails is never taken for one that made its file (since the review, 2026-11-08): when `report.py`
  exits with a status other than 0 the call is refused `UNAVAILABLE` with the status and the end of its output, even
  where a `report.md` of an earlier call is there; when `dossier.py` fails, the answer is still ok (the report and the
  check are made) but carries no picture, `passed` is false and `dossier_note` gives the status and the end of its
  output (a `dossier.png` or `dossier.json` at `dossier_path` may then be an earlier run's, or this run's left
  unfinished, and the check read that `dossier.json`). `check.py`'s own status is not read, since it is 1 whenever it finds failures; its summary is the
  answer. The server's instructions name `campaign_report` only where `tools/list` lists it.
- Like `campaign_status`, the call is not recorded: the report never describes itself or changes the hashes it checks.
- It is served by `--profile full` (the default). Whether it joins `--profile design` is the owner's decision
  (`src/bin/mcp_profile.h`); until then the design profile's membership is unchanged.

Criteria, written 2026-11-07 before the first run (`tools/campaigntest_report.py`, Q1 to Q6, on that test's own recorded
tension-link campaign):

- **Q1** `campaign_report {campaign: ID}` on a server started with `--campaigns` the campaign's parent folder and
  `--lab REPO` answers ok, with `report_path` FOLDER/report/report.md and `dossier_path` FOLDER/report/dossier.png, both
  existing after the call, and a `check` whose summary equals, key for key, the summary of `python3
  tools/campaign/check.py FOLDER --json --states docs/map/states.json` run directly after it, and whose failures equal
  that run's.
- **Q2** the answer carries exactly one image content block, `image/png`, whose decoded bytes' SHA-256 equals
  `dossier.png`'s on disk.
- **Q3** the call is not recorded: after `campaign_start {resume: ID}` in that server, `events.jsonl` and
  `campaign.json` are byte for byte the same before and after `campaign_report {}` (no id: the open campaign),
  `campaign_status`'s event count is unchanged, and the next recorded call gets the next seq.
- **Q4** on a server with no campaign open, `campaign_report {}` is refused `NOT_FOUND` with a hint naming
  `campaign_status`; an id of no campaign is refused `NOT_FOUND`, an id that breaks the id pattern `INVALID_ARGUMENT`,
  and neither makes a folder. Under `--profile design` the tool is not listed and a call is refused with JSON-RPC
  -32602 and a message containing "profile full".
- **Q5** on two copies of the campaign, one with one picture's bytes changed (a byte appended after its end, so that it
  still decodes) and one with a note number at state `validated` and no source, `campaign_report` answers ok (the
  report is made) with `check.summary.failures` at least 1 and `passed` false, and its failures include "SHA-256 on
  disk differs" and "claims validated" respectively, equal to the failures of the direct run.
- **Q6** the test still meets its C9 (under 120 s on the development Mac), and prints the seconds `campaign_report` took.

Criteria added after the package's review, written 2026-11-08 before their first run (the same test):

- **Q7** a script that fails is never answered as a made report. On a server whose `--lab` is a copy of the
  repository's `tools/campaign` and `docs/map/states.json` with `dossier.py` replaced by a script that raises an
  exception (Python exits with status 1, its traceback on stderr), `campaign_report` on a copy of the campaign that
  already holds the report, `dossier.png` and `dossier.json` of an earlier call answers ok with no image content,
  `passed` false and a `dossier_note` that names exit status 1 and carries the exception's message; its `check` summary
  equals that of `check.py` run directly after it. With `report.py` of that copy replaced by a script that prints a
  line and exits with status 1, the earlier `report.md` still in place, the call is refused `UNAVAILABLE` with a message
  that names exit status 1 and carries that line.
- **Q8** the server names `campaign_report` in its instructions only where it serves it: a copy of `openphysics-mcp`
  alone in a folder without `tools/campaign`, started without `--lab`, neither lists it in `tools/list` nor names it
  in its instructions; the server of Q1 (`--lab REPO`) does both; under `--profile design` it does neither.

Results, on the development Mac at background priority (the improvement wave's limiter, other agents at work):

- First run, 2026-11-07, on the uncommitted implementation: `python3 tools/campaigntest_report.py` 203 passed, 0 failed
  in 73.0 s; Q1 to Q6 met on their first run. `campaign_report` took 7.7 s (report.py 0.32 s, dossier.py 6.84 s,
  check.py 0.51 s) on the test's campaign of 55 events; its dossier is 1200 x 1893 px, sent unscaled.
- Again on 2026-11-08 with the package complete (load average about 8): 203 passed, 0 failed in 108.4 s, so C9's 120 s
  holds with less room than before (the four `campaign_report` calls of Q1, Q3 and Q5 each draw the dossier again, about
  7 s each); `campaign_report` took 8.0 s (0.46, 7.03 and 0.48 s). No criterion was changed.
- After the package's review (2026-11-08). The review found that `campaign_report` read no script's exit status (a
  `dossier.py` that raised left the earlier `dossier.png` attached and `passed` true), that the instructions named the
  tool on a server that did not serve it, and that the test's four calls had doubled its time, 12 to 25 s under C9 at
  the loads this laptop sees. The server now reads each script's status (above), and Q7 and Q8 were met on their first
  run: `python3 tools/campaigntest_report.py` 212 passed, 0 failed in 95.6 s (load about 7), the failing `dossier.py`
  answered ok with no picture, `passed` false and its status and message in `dossier_note`, the failing `report.py`
  refused `UNAVAILABLE` with its status and line, and a copy of the server alone neither listed nor named
  `campaign_report`. The test's cost was cut without changing a criterion: Q3 and Q5 start beside C10 and C11, each
  server with its own workspace, Q1 runs alone (Q6's seconds are a call by itself), Q7 draws no dossier, and Q3 shares
  its call with Q5's copy with a changed picture, whose `events.jsonl` and `campaign.json` are the campaign's own byte
  for byte (Q3 reads the record before and after, Q5 that answer's failures). And `raster.py`'s decoder reverses PNG
  filters 1, 2 and 4 one channel at a time with the same integer steps (`_paeth` inlined): on 600 seeded synthetic PNGs
  of colour types 0, 2, 3, 4 and 6 and on the test's six pictures it gives the old decoder's bytes, `dossier.png` and
  `dossier.json` of the test's campaign are byte for byte as before (SHA-256 4ba1f8b5a067b0f7...), and `dossier.py`
  took 5.7 s instead of 6.8 s (load 2.5 to 3.5); C3b, written before the change, holds it against `tools/pngcheck.py`
  (8 of 8 on the old decoder, then in the test). Back to back at a load of 5 to 6 the base test (2bd51e77, no Q
  checks) took 46.7 and 52.8 s and this one 77.4 and 58.4 s, 219 passed, 0 failed: the Q checks add about 18 s on
  average where they added about 40 s, and `campaign_report` took 7.5 and 6.8 s alone. The cores are shared with the
  wave's other agents, so these times move by 20 s from one run to the next. In `make test-quick` the step took 60 s
  (95 s before the review). After that run the `dossier_note` was worded exactly (a file at `dossier_path` may be an
  earlier run's, or this run's left unfinished, since `dossier.py` writes the picture before `dossier.json`); on the
  rebuilt server the test passed 219 again in 58.6 s.

## How every number is traced

`report.py` writes each number it prints with a key straight after it, an HTML comment that Markdown does not show:

```
20<!--@e12:numbers.max_von_mises_mpa.value--> MPa
```

| Key | Meaning |
|---|---|
| `<!--@eSEQ:PATH-->` | the value at PATH (dotted names, `[3]` list indices, `["key"]` quoted names) of the event `seq` = SEQ |
| `<!--@c:PATH-->` | the value at PATH of campaign.json |
| `<!--@=EXPR-->` | an expression over `v('eSEQ:PATH')` and counts over the events that match their filters (any event field: `kind=`, `stage=`, `iteration=`, `ok=`, `tool=`): `count(...)`, `total('duration_s', ...)`, `iterations(...)`, `images(...)`, `files(...)`, `numbers(state=..., ...)`; with `+ - * /`, `abs`, `min`, `max`, `round` |
| `<!--q-->TEXT<!--@q:eSEQ:PATH-->` | TEXT is the string at PATH, quoted; its numbers are the event's own words |
| `` `JSON`<!--@j:eSEQ:PATH--> `` | the code span is the canonical JSON of the value at PATH (or its start, ending in `...`) |

`check.py` finds every number in `report.md` (a run of digits with an optional sign, decimals and exponent, not glued
to a letter, digit, underscore or point, not the power of a unit as in `mm^3`, not joined by a hyphen to a word as in
SHA-256) outside code spans, HTML comments and link targets, and outside the label `iteration N`. Each must carry a key, or lie in a checked quote. A printed number matches its source when it differs
from it by at most half a unit of its last printed digit (`20.13` matches 20.1349, not 20.1351). The check also
reads every plot: each plotted point carries `data-src` and `data-v`, its value must be the source's exactly and its
position must be the panel's linear map of that value; each tick label must sit where its value maps. It reads
`dossier.json` the same way and confirms that it describes the `dossier.png` beside it (its SHA-256). It recomputes the
SHA-256 of every image and file in the provenance table. Exit 0 means zero untraced numbers, zero mismatches.

The test: `tools/campaigntest_report.py` drives the engine over MCP through a real two-iteration campaign (a tension
link: STL import, pictures, static analysis at two mesh sizes, transient conduction, an LPBF build), writes the folder
in this format, runs the three tools and checks them against independent computations. Its criteria are written in its
docstring.
