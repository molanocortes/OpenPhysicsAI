/* mcp_labview.h - an agent sees and reads a physics-lab result over MCP: lab_render and lab_probe.
 *
 * lab_render draws one frame of a .lab result (src/lab/labio.h) with the lab's own renderer (src/lab/labview.c, the code
 * behind build/labfilm and the app's window) and answers with a PNG of the size asked for. lab_probe reads a field's
 * values at points, along a line, or its statistics, by the rule of tools/labprobe.c: blocks parts are sampled in the
 * finest block covering the point, bilinearly between cell centres. Both run headless (no window, no GPU), on Linux too.
 *
 * A result is named as lab_run named it (NAME, read from the lab's results folder as NAME.lab) or by a path to a .lab
 * file. Answers use the server's envelope: {"ok", "value" | "error", "images"?}. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../core/json.h"

enum { LABVIEW_NTOOLS = 2 };
/* name, title, description, input schema (JSON text) of lab_render and lab_probe */
extern const char *const LABVIEW_TOOLS[LABVIEW_NTOOLS][4];

bool labview_is_tool(const char *name);
/* results: the lab's results folder (where lab_run writes NAME.lab) */
JsonValue *labview_tool_call(const char *results, const char *name, const JsonValue *args);
/* the file a result names: NAME (results/NAME.lab) or a path ending in .lab; false when it names neither */
bool labview_result_path(const char *results, const char *result, char *out, size_t cap);
