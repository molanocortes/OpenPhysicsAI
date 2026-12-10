# `src/bin/`: the four executables

Thin programs: parse arguments, set the access roots, create or reach an engine, and serve. All the behaviour is in
[`ctl/`](../ctl/README.md) and [`net/`](../net/README.md).

Up: [module map](../../docs/map/MODULES.md#srcbin--executables) · [AGENTS.md](../../AGENTS.md).

## The four

| File | Binary | What it is |
|---|---|---|
| `openphysics_mcp.c` | `openphysics-mcp` | MCP server on stdio (newline-delimited JSON-RPC). Either an embedded engine (`--embedded`) or a bridge to a running `openphysics-server`. This is what an AI client launches. A key an operation shares with its sibling is served as "as in SIBLING"; `--full-schemas` serves every schema in full ([compact schemas](../../docs/mcp-clients.md#compact-schemas-2026-11-07)) |
| `mcp_campaign.[ch]`, `mcp_labview.[ch]` | (in `openphysics-mcp`) | the design workbench: the campaign record (`campaign_start`, `campaign_note`, `campaign_status`, every call into `events.jsonl` with its stage, files and pictures) and `lab_render`, `lab_probe` on lab results; `tools/campaigntest.py` tests them ([../../docs/mcp-clients.md](../../docs/mcp-clients.md#the-design-workbench-campaigns-lab-pictures-and-the-design-profile-2026-10-29)) |
| `mcp_profile.h` | (in `openphysics-mcp`) | the tools of `--profile design`, one name each (the owner decides what is there); `openphysics-mcp --print-profile design` prints them, `tools/campaigntest.py` P1 checks them |
| `openphysics_ctl.c` | `openphysics-ctl` | the command line: a socket client, or `--embedded` for an engine inside the process. Also `study` and `doctor`, implemented in [`ctl/cli_local.c`](../ctl/README.md) |
| `openphysics_server.c` | `openphysics-server` | the long-running headless engine behind the control socket |
| `openphysics_queue.c` | `openphysics-queue` | the machine-wide job queue: one daemon per user that runs submitted commands within a budget of cores and memory ([docs/queue.md](../../docs/queue.md)); `openphysics-ctl queue` is its client. Links only `src/ctl/queue*.c` and a few core files |

## Typical commands

```bash
./openphysics-ctl doctor                                   # self-diagnosis, including a reference solve
./openphysics-ctl --embedded call capabilities_get         # what the engine can and cannot do, machine-readable
./openphysics-ctl --embedded call geometry_import '{"path":"models/cube.stl","units":"mm"}'
./openphysics-ctl study run examples/bracket_comparison/study.json --dir /tmp/study
./openphysics-server &                                     # then: ./openphysics-ctl call job_list
./openphysics-mcp --embedded --allow-read /path/to/stl     # what an MCP client spawns
./openphysics-queue &                                      # then: ./openphysics-ctl queue submit --cores 4 -- CMD
```

Every binary takes `--help`. Access roots are given with `--allow-read` and `--allow-write` (up to 16 of each; a
folder inside an existing root needs none).

## Talks to

- [`net/`](../net/README.md) — transports.
- [`ctl/`](../ctl/README.md) — the engine and the operations.

## Tests

`./build/ctltest`, `python3 tools/mcptest.py`, `python3 tools/mcplabtest.py` (the tools no other test called, the
nozzle chain by name, a compensation job's picture), every `tools/*flow.py`, and `./openphysics-ctl doctor` at the end
of `make test`; `python3 tools/campaigntest.py` and `campaigntest_report.py` (the campaign tools, `campaign_report`, the
pictures an answer names by path) in `make test-quick`. Client set-up for humans: [../../docs/mcp-clients.md](../../docs/mcp-clients.md).
