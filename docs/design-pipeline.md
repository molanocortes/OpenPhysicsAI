# The design pipeline: from a brief to a printed, tested part, over MCP

Up: [AGENTS.md](../AGENTS.md) · the MCP server: [mcp-clients.md](mcp-clients.md) · the five states of every capability:
[map/states.json](map/states.json)

One page for an agent that is given a brief such as "Design a rocket nozzle to be printed in metal and tested using
cold-gas thrusters" (a demonstration requirement, not a customer's). Every step below is a tool of one server,
`openphysics-mcp --lab REPO --lab-results DIR --profile design`, which lists only what a design campaign needs and
records every call while a campaign is open. Each row names the tool, the campaign stage the recorder files it under,
the page that describes it and what verifies it. Nothing here is validated by measurement yet (rule 4).

The profile's tools are named one by one in [`src/bin/mcp_profile.h`](../src/bin/mcp_profile.h) (`openphysics-mcp
--print-profile design` prints them); which tools belong is the owner's decision. Two tools in the table below are not
among them today: `flow_foam` and `engines_status` are served by `--profile full`, and a call of either under the design
profile is refused with "served by --profile full". With `--profile full` the long tools (`nozzle_design`, `cad_part`,
`cad_check`, `nozzle_flow`, `flow_foam`, `design_sweep`) also take `wait_seconds` and run in the background, followed by
`run_status` ([mcp-clients.md](mcp-clients.md#background-runs-of-the-long-tools-2026-11-04)); the design profile does not
serve `run_status`, so there they wait for the end.

| Step | Tool | Stage | Read | Verified by |
|---|---|---|---|---|
| Open the record | `campaign_start`, later `campaign_note` (numbers with unit and state, decisions) | (not recorded) / the note's | [campaign.md](campaign.md) | `tools/campaigntest.py` |
| Size the nozzle from the gas, p0, T0, pa and a thrust or a throat | `nozzle_design` | cad | [lab/nozzle-design.md](lab/nozzle-design.md) | `tools/nozzledesigntest.c` |
| Exact CAD of the part round that contour (wall, flanges, tags) | `cad_part` with the `revolve_profile_shell` feature `nozzle_design` returns, or that feature with `contour_from: {nozzle_design: NAME}` in place of its contour; `cad_check` for the printing process; both answers carry their preview picture | cad | [cad.md](cad.md#a-wall-of-revolution-round-a-contour-revolve_profile_shell), [lab/nozzle-flow.md](lab/nozzle-flow.md#passing-the-contour-and-the-wall-table-by-name-2026-11-07) | `make test-cad` (`build/cadtest`, on the Mac: Open CASCADE); `tools/mcplabtest.py` R4 (the model by name is byte for byte the literal one) |
| Thrust, Cd, Cf and the wall pressure of that contour | `nozzle_flow` (the gas solver on an axisymmetric scenario), with `design: NAME` in place of `contour_mm` | flow | [lab/nozzle-flow.md](lab/nozzle-flow.md) | `tools/nozzleflowtest.py`; `tools/mcplabtest.py` R1 (by name, the literal call's scenario) |
| A second, independent flow solution | `flow_foam` with `geometry.benchmark = "cold_gas_nozzle"` (OpenFOAM-14 on the node) | flow | [engines.md](engines.md) | `tools/foamtest.py nozzle-selftest` (the case writer); run twice 2026-10-29: exit state within 1 %, inlet mass flow criteria fail (engines.md) |
| The wall loads for the structure | `nozzle_wall_loads` (pressure table, `boundary_apply` conditions, a Bartz convection), with `flow: NAME` in place of the table and `apply: true` to apply them | structural | [lab/nozzle-flow.md](lab/nozzle-flow.md) | `tools/nozzleflowtest.py` (Lame and p a / t on TET10); `tools/mcplabtest.py` R2, R3 |
| Structure and heat of the part | `geometry_import`, `mesh_generate`, `material_assign`, `boundary_apply`, `analysis_run`, `results_probe`, `results_render` | structural or thermal | [analysis.md](analysis.md) | `make test` |
| Many iterations in one call (wall, throat, angles) | `design_sweep` over a template of the calls above (grid, Latin hypercube, CMA-ES, Bayesian) | the stage of its template's first tool | [design-sweep.md](design-sweep.md) | `tools/design/sweeptest.py` (`make test-design`) |
| The metal print: distortion and residual stress, then a compensated STL | `lpbf_build_run`, `lpbf_compensate`; `results_render {job_id, iteration?}` answers a compensation job's picture of one build | print | [contracts/lpbf-build.md](contracts/lpbf-build.md), [mcp-clients.md](mcp-clients.md#pictures-a-result-names-by-path-2026-11-07) | `make test-quick` (LPBF results), sections 15 to 18 of that contract; `tools/mcplabtest.py` I5 |
| Pictures and values of any lab result | `lab_render`, `lab_probe` | the result's | [mcp-clients.md](mcp-clients.md#the-design-workbench-campaigns-lab-pictures-and-the-design-profile-2026-10-29) | `tools/campaigntest.py` (L1 to L3) |
| The visual report of every stage, and every number traced | `campaign_report` (served by `--profile full`; under the design profile, `python3 tools/campaign/report.py`, `dossier.py`, `check.py` on the campaign's folder from a shell) | report (not recorded) | [campaign.md](campaign.md#the-report-through-mcp-campaign_report-2026-11-07) | `tools/campaign/check.py`; `tools/campaigntest_report.py` Q1 to Q6 |

## Where each tool keeps its files

Under the lab results folder (`--lab-results DIR`): `nozzle/NAME/` (`nozzle_design`'s `request.json` and
`design.json`, which `nozzle_flow {design: NAME}` and `cad_part`'s `contour_from` read), `nozzle_flow/NAME/` (the flow's
request, scenario and result, and `record.json`, a run's answer, which `nozzle_wall_loads {flow: NAME}` reads),
`nozzle_wall_loads/STAMP-PID-N/` (one folder per call, so no call overwrites another's request), `design/NAME/` (a
sweep's table and files), and the campaign under `<projects>/campaigns/<id>/` (its report in `report/`).

## Limits worth knowing before the first call

- `nozzle_design`: a bell needs a throat curvature ratio whose ideal contour exists at the exit Mach number; without
  `throat_curvature_ratio` the tool takes the smallest from 1.5 to 6 that works (3 for nitrogen from 5 bar into 1 atm)
  and says so, and a given ratio that does not work is refused. 60 characteristics by default (about 6 s on the node);
  120 take about a minute on the Mac.
- `nozzle_flow` is inviscid: no boundary layer, no separation. `nozzle_wall_loads` passes the inviscid wall pressure.
  Level 0 takes 3 to 5 minutes: give the client a tool timeout of at least 10 minutes, or (with `--profile full`) pass
  `wait_seconds` and follow it with `run_status`.
- `flow_foam`'s nozzle case and the other outside engines run on a compute node; `engines_status` says where (both are
  served by `--profile full`, not by the design profile).
- Open CASCADE (`cad_part`, `cad_check`) runs on the Mac; the rest also runs on Linux.

The chain run end to end over MCP, with the answers, the decisions and the frictions of a real run: [agent-pipeline.md](agent-pipeline.md)
(driver `tools/pipeline/coldgas_nozzle.py`, brief `examples/pipeline/coldgas_brief.json`).

Measured tool counts and the size of their definitions: [mcp-clients.md](mcp-clients.md#the-design-workbench-campaigns-lab-pictures-and-the-design-profile-2026-10-29).
