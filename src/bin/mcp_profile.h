/* mcp_profile.h - the tools of openphysics-mcp's --profile design, declared once (docs/mcp-clients.md, "The design profile").
 *
 * One explicit name per tool, no prefixes: a tool is in the profile when its name is here and the server offers it (the
 * lab's tools need --lab, the engine's need an engine). `openphysics-mcp --print-profile design` prints this list, and
 * tools/campaigntest.py (P1) checks it and the profile's tools/list against the membership decided so far.
 *
 * Which tools belong is the owner's decision (P1 of tools/campaigntest.py, set 2026-10-29 and declared here 2026-11-04 with
 * the membership unchanged): add or remove a name only with that decision, amend P1 and its P1_BASELINE with the date in the
 * same change, and record the new tools/list sizes in docs/mcp-clients.md. Tools the guides name that are served only by
 * --profile full today: flow_foam, engines_status, view_pick, print_slice, mech_print_run, mech_material_define, study_*,
 * job_checkpoint, job_pause, job_resume and run_status (which follows a background run started with wait_seconds). */
#pragma once

static const char *const DESIGN_PROFILE_TOOLS[] = {
    /* the campaign record (src/bin/mcp_campaign.h) */
    "campaign_start", "campaign_note", "campaign_status",
    /* exact parts and their checks (docs/cad.md); cad_freecad runs on a compute node (docs/engines.md) */
    "cad_part", "cad_lattice", "cad_check", "cad_cell", "cad_freecad",
    /* the physics lab, its pictures and probes; lab_moose runs on a compute node (docs/engines.md) */
    "lab_scenarios", "lab_scenario_get", "lab_run", "lab_run_status", "lab_change", "lab_render", "lab_probe", "lab_moose",
    /* the nozzle design chain and the sweep (docs/design-pipeline.md) */
    "nozzle_design", "nozzle_flow", "nozzle_wall_loads", "design_sweep",
    /* the engine's core chain: project, geometry, selections, materials, mesh, loads, analysis, jobs, results */
    "capabilities_get", "project_create", "project_open", "project_save", "project_inspect",
    "geometry_import", "geometry_place", "geometry_diagnostics", "geometry_repair", "geometry_pick", "surfaces_list",
    "view_render", "selection_create", "selection_list", "selection_preview", "selection_delete",
    "materials_list", "material_list", "material_define", "material_assign",
    "mesh_generate", "mesh_inspect", "boundary_apply", "boundary_list", "boundary_remove", "setup_validate",
    "analysis_run", "job_status", "job_list", "job_cancel",
    "results_query", "results_probe", "results_quantities", "results_render", "results_export", "results_interface",
    /* the metal print (docs/contracts/lpbf-build.md) */
    "lpbf_build_run", "lpbf_calibrate", "lpbf_compensate", "lpbf_supports_generate",
};
enum { DESIGN_PROFILE_NTOOLS = sizeof DESIGN_PROFILE_TOOLS / sizeof DESIGN_PROFILE_TOOLS[0] };
