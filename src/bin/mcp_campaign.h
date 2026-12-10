/* mcp_campaign.h - a design campaign's record, kept by the MCP server while an agent works (docs/mcp-clients.md).
 *
 * campaign_start opens a campaign folder; from then on every tool call that passes the server's local_call is written to
 * its events.jsonl, with the stage of the work it belongs to, the iteration, its arguments, its outcome, a size-capped
 * copy of its result, the files the result names (with their SHA-256) and every PNG image the result carries, saved
 * under images/. campaign_note adds the agent's own numbers and decisions. The record is the input of the report.
 *
 * The format is a shared contract (docs/campaign.md describes it for readers):
 *   <root>/<id>/campaign.json   {"id", "title", "brief", "created_utc", "tool_version", optional "file_roots": {"workspace",
 *                               "lab_results"}: this machine's roots that "files" paths with a "root" are relative to}
 *   <root>/<id>/events.jsonl    one JSON object per line:
 *       {"seq", "time_utc", "kind": "call"|"note", "tool", "stage": "cad"|"flow"|"thermal"|"structural"|"modal"|"print"|
 *        "report"|"other", "iteration": int|null, "args", "ok", "duration_s", "result", "images": [{"path", "sha256",
 *        "caption"}], "files": [{"path", "sha256", optional "root"}], "text", "numbers": {"name": {"value", "unit", "state"}}, "decision"}
 *   <root>/<id>/images/<seq>_<tool>.png (a second image of the same call <seq>_<tool>_2.png, and so on)
 *
 * campaign_start, campaign_status, campaign_note and campaign_report are the campaign's own tools; campaign_start,
 * campaign_status and campaign_report are not recorded, a note is recorded as kind "note". campaign_report (the report,
 * the dossier and their check, docs/campaign.md "The report through MCP") runs the lab's Python scripts, so the server
 * (src/bin/openphysics_mcp.c) answers it; this file holds its definition and campaign_locate. */
#pragma once

#include <stdbool.h>

#include "../core/json.h"

enum { CAMPAIGN_NTOOLS = 4 };
/* name, title, description, input schema (JSON text) */
extern const char *const CAMPAIGN_TOOLS[CAMPAIGN_NTOOLS][4];

typedef struct Campaign Campaign;

/* default_root: where campaigns are made when campaign_start names no root; lab_results: the lab's results folder
 * (where lab_run writes NAME.lab, its scenarios in agent-runs/), "" without the lab */
Campaign *campaign_new(const char *default_root, const char *lab_results);
void campaign_free(Campaign *c);
/* the engine's workspace, a root that recorded file paths may be relative to (campaign.json's file_roots); "" or never called
 * when the server has no embedded engine */
void campaign_set_workspace(Campaign *c, const char *workspace);
bool campaign_is_tool(const char *name);
/* runs campaign_start, campaign_note or campaign_status; the server's envelope {ok, value | error} (campaign_report is the
 * server's) */
JsonValue *campaign_call(Campaign *c, const char *name, const JsonValue *args);
bool campaign_is_open(const Campaign *c);
/* one tool call, recorded while a campaign is open (nothing otherwise): its result in the server's envelope, or NULL
 * when the backend could not be reached (err says why) */
void campaign_record(Campaign *c, const char *tool, const JsonValue *args, const JsonValue *result, const char *err, double duration_s);
/* the same, filed under the stage of another call: run_status, which follows a background run, under the stage of the tool
 * that started the run (stage_tool, with the arguments that run was started with) */
void campaign_record_for(Campaign *c, const char *tool, const JsonValue *args, const JsonValue *result, const char *err, double duration_s,
                         const char *stage_tool, const JsonValue *stage_args);
/* the folder of the campaign campaign_report reads: the open one when id is NULL, else root/id (root NULL: the default
 * folder), which must hold a campaign.json; false with the server's refusal in *fail (caller frees) */
bool campaign_locate(Campaign *c, const char *id, const char *root, char *folder, size_t cap, JsonValue **fail);
/* this server's roots of recorded paths (campaign.json's file_roots): "" when it has none */
void campaign_roots(const Campaign *c, const char **workspace, const char **lab_results);

/* a picture a result names by its path (key "preview_png" or "render" in its value), and where in the value it was */
typedef struct {
    char path[1024];
    char where[200];
} CampaignPicture;
/* the distinct picture paths of a value in key order, at most max: the walk the recorder copies pictures by, which the
 * server also uses to attach them to an answer (docs/mcp-clients.md, "Pictures a result names by path") */
int campaign_picture_paths(const JsonValue *value, CampaignPicture *out, int max);

/* the stage a call belongs to (also used by the tests through campaign_record's output) */
const char *campaign_stage(Campaign *c, const char *tool, const JsonValue *args, const JsonValue *result);
