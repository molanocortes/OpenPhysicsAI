/* openphysics_mcp.c - MCP server for OpenPhysicsAI over stdio (newline-delimited JSON-RPC)
 *
 * Modes
 *   --connect [PATH]  bridge to a running openphysics-server (or GUI) on a control socket: projects and jobs outlive the
 *                     AI client and can be watched in the viewer
 *   --embedded        run the engine inside this process
 *   (default)         connect to ~/.openphysicsai/run/control.sock when a server answers there, otherwise embedded
 * stdout carries only MCP messages: file descriptor 1 is redirected to stderr at start-up, so no library output can
 * corrupt the protocol stream. Logs go to stderr. */
#include "../common.h"
#include "../ctl/engine.h"
#include "../ctl/ops.h"
#include "../ctl/queue.h"
#include "../net/ctlclient.h"
#include "../net/ctlserver.h"
#include "../net/mcp.h"
#include "../net/netutil.h"
#include "../core/base64.h"
#include "../core/sha256.h"
#include "../core/xrlink.h"
#include "mcp_campaign.h"
#include "mcp_labview.h"
#include "mcp_profile.h"

#include <limits.h>
#include <math.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <unistd.h>

typedef struct {
    Engine *engine;
    bool full_schemas; /* --full-schemas, or --lean (whose engine_op gives an operation's whole schema) */
} Embedded;

/* the engine's operations with the schemas a tool list serves: a key an operation shares with its sibling is served once,
 * there (docs/mcp-clients.md, "Compact schemas"); --full-schemas and --lean list every schema in full */
static JsonValue *embedded_list(void *ctx, char *err, size_t errlen) {
    Embedded *m = ctx;
    JsonValue *arr = json_array();
    for (int i = 0; i < ops_count(); i++) json_push(arr, ops_list_entry(ops_at(i), !m->full_schemas));
    return arr;
}

static JsonValue *embedded_call(void *ctx, const char *name, const JsonValue *args, const char *client, char *err, size_t errlen) {
    Embedded *m = ctx;
    OpResult r;
    OpCaller caller = {"mcp", client};
    ops_invoke(m->engine, name, args, &caller, &r);
    JsonValue *res = op_result_json(&r, true);
    op_result_free(&r);
    return res;
}

typedef struct {
    char path[512];
    CtlClient *client;
    bool full_schemas; /* as Embedded's */
} Bridge;

static CtlClient *bridge_connect(Bridge *b, char *err, size_t errlen) {
    if (!b->client) b->client = ctl_connect_unix(b->path, err, errlen);
    return b->client;
}

static JsonValue *bridge_list(void *ctx, char *err, size_t errlen) {
    Bridge *b = ctx;
    for (int attempt = 0; attempt < 2; attempt++) {
        CtlClient *c = bridge_connect(b, err, errlen);
        if (!c) return NULL;
        JsonValue *lp = json_object(); /* a server from before 2026-11-07 ignores it and lists the full schemas */
        json_set_string(lp, "schemas", b->full_schemas ? "full" : "served");
        JsonValue *resp = ctl_request(c, "ops.list", lp, 60000, err, errlen);
        json_free(lp);
        if (!resp) { /* listing is read-only, so one reconnect attempt is safe */
            ctl_close(b->client);
            b->client = NULL;
            continue;
        }
        JsonValue *ops = json_take(json_get(resp, "result"), "operations");
        if (!ops) snprintf(err, errlen, "unexpected ops.list response from the server");
        json_free(resp);
        return ops;
    }
    return NULL;
}

static JsonValue *bridge_call(void *ctx, const char *name, const JsonValue *args, const char *client, char *err, size_t errlen) {
    Bridge *b = ctx;
    CtlClient *c = bridge_connect(b, err, errlen);
    if (!c) return NULL;
    /* No automatic retry: if the connection drops mid-call the outcome is unknown. The client may retry with an
     * idempotency_key, which the server deduplicates. */
    JsonValue *resp = ctl_request(c, name, args, -1, err, errlen);
    if (!resp) {
        ctl_close(b->client);
        b->client = NULL;
        return NULL;
    }
    JsonValue *result = json_take(resp, "result");
    if (result) {
        json_free(resp);
        return result;
    }
    const JsonValue *e = json_get(resp, "error"), *d = json_get(e, "data");
    JsonValue *out = json_object();
    json_set_bool(out, "ok", false);
    json_set_number(out, "revision", json_get_num(d, "revision", 0));
    JsonValue *eo = json_set_object(out, "error");
    json_set_string(eo, "code", json_get_str(d, "error_code", "INTERNAL_ERROR"));
    json_set_string(eo, "message", json_get_str(e, "message", "request failed"));
    const char *hint = json_get_str(d, "hint", NULL);
    if (hint) json_set_string(eo, "hint", hint);
    const JsonValue *details = json_get(d, "details");
    if (details) json_set(eo, "details", json_clone(details));
    json_free(resp);
    return out;
}

/* ---- the physics lab and approvals, served by this program itself (not by the engine) ----
 * With --lab the agent lists, reads, changes and runs lab scenarios through these tools alone, so changing a
 * simulation never needs a shell or file permission in the AI tool. With --approvals, Claude Code's permission prompts
 * (--permission-prompt-tool mcp__openphysics__approve) are answered by the user in the app's window: a request file is
 * written there and the answer file the window writes back is awaited. */
#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <time.h>

typedef struct {
    McpBackend inner;
    char lab[1024], results[1024], runs[1100], approvals[1024];
    JsonValue *tools;
    bool lean; /* --lean: the engine's operations behind engine_ops, engine_op and engine_call, not each listed */
    /* the design workbench (src/bin/mcp_campaign.h, mcp_labview.h): the campaign record, --profile design */
    Campaign *campaign;
    bool design;
    /* the folders an answer's pictures may be read from to be attached (docs/mcp-clients.md, "Pictures a result names by
     * path"): the workspace, every --allow-read and --allow-write folder, the lab results folder; their real paths are
     * resolved when first needed (a folder may not exist yet at start) */
    char roots[24][1024], roots_real[24][PATH_MAX];
    int nroots;
    bool no_inline; /* --no-inline-pictures */
} Local;

static void add_read_root(Local *L, const char *dir) {
    if (!dir || !dir[0] || L->nroots >= 24) return;
    for (int i = 0; i < L->nroots; i++)
        if (!strcmp(L->roots[i], dir)) return;
    snprintf(L->roots[L->nroots], sizeof L->roots[0], "%s", dir);
    L->roots_real[L->nroots++][0] = 0;
}

/* --lean, for a spoken conversation: the engine's 75 operations are about 60 000 tokens of definitions that every
 * question would carry (10 s before the first word on 2026-10-07); behind these three they cost a call when needed */
static const char *const LEAN_TOOLS[][4] = {
    {"engine_ops", "The engine's operations",
     "Every operation of the engineering engine (projects, geometry, materials, loads, meshes, analyses, studies, printing, "
     "mechanics): its name, kind and what it does, in one line each. match narrows them by words in the name or the line. "
     "engine_op gives one operation's input, engine_call runs it.",
     "{\"type\":\"object\",\"properties\":{\"match\":{\"type\":\"string\"}},\"additionalProperties\":false}"},
    {"engine_op", "One engine operation",
     "One operation of the engine in full: what it does, and the JSON schema of the input engine_call passes to it.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\"}},\"required\":[\"name\"],\"additionalProperties\":false}"},
    {"engine_call", "Run an engine operation",
     "Runs one engine operation with its input (as engine_op describes it). Its result, its errors and its images are the "
     "operation's own, exactly as if it had been called by name.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\"},\"arguments\":{\"type\":\"object\"}},"
     "\"required\":[\"name\"],\"additionalProperties\":false}"},
};
enum { NLEAN = sizeof LEAN_TOOLS / sizeof LEAN_TOOLS[0] };
static void glue_list(Local *L, JsonValue *arr);

static const char *const LOCAL_TOOLS[][4] = {
    {"lab_scenarios", "Lab scenarios",
     "The physics lab's scenarios (name, title, domain) and the ones made in this lab before. Start here to make or change "
     "a simulation: read one with lab_scenario_get, change its keys, run your version with lab_run.",
     "{\"type\":\"object\",\"properties\":{},\"additionalProperties\":false}"},
    {"lab_scenario_get", "Read a lab scenario",
     "One scenario as JSON, with the documentation of every key its solver takes (units are in the key names) and of its "
     "limits. A version made here before is returned in preference to the example of the same name.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\",\"description\":\"a name from lab_scenarios\"}},"
     "\"required\":[\"name\"],\"additionalProperties\":false}"},
    {"lab_run", "Run a lab scenario",
     "Saves the scenario under a new name in the lab folder and computes it; the app's window opens the result when it is "
     "written. Answers when the run ends (with the solver's record: frames, steps, wall time and its own diagnostics) or "
     "after wait_seconds, while a longer run goes on (follow it with lab_run_status). Keep runs small first: a coarse "
     "grid and a short time show whether the setup is right in seconds.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\","
     "\"description\":\"a new name (lowercase, digits, _ and -), not one of the examples, so the gallery keeps its own\"},"
     "\"scenario\":{\"type\":\"object\",\"description\":\"the whole scenario, keys as lab_scenario_get documents them\"},"
     "\"wait_seconds\":{\"type\":\"number\",\"minimum\":0,\"maximum\":600,\"description\":\"default 120\"}},"
     "\"required\":[\"name\",\"scenario\"],\"additionalProperties\":false}"},
    {"lab_run_status", "Follow a lab run",
     "Whether a run started with lab_run is still computing, and when it has ended its record and the end of its log.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\"},\"wait_seconds\":{\"type\":\"number\",\"minimum\":0,"
     "\"maximum\":600}},\"required\":[\"name\"],\"additionalProperties\":false}"},
    {"lab_change", "Change a simulation and run it",
     "The quickest way to change a simulation: the scenario of a result (base: its name, as the headset's question or "
     "lab_scenarios gives it) with only the values you name changed, each by its path ('stream.speed_m_s', "
     "'bodies.0.radius_m', 'run.end_s'); everything else stays as it was. A path must already be in the scenario and keep "
     "its kind of value (a number stays a number, a list of numbers keeps its length); one that is not there is refused "
     "with the paths that are (lab_scenario_get and lab_run add keys). The title notes the change unless you set 'title', "
     "and the source beside a changed value records it. Saved as BASE_v2, _v3... (or name) and computed as lab_run does: "
     "the window and the headset open the result when it is written. Answers after wait_seconds (default 2, so that a "
     "value the solver refuses is reported) while a longer run goes on (lab_run_status follows it).",
     "{\"type\":\"object\",\"properties\":{\"base\":{\"type\":\"string\",\"description\":\"the result or scenario to "
     "change\"},\"set\":{\"type\":\"object\",\"description\":\"path: new value, one to 24 of them\"},\"name\":{\"type\":"
     "\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},\"wait_seconds\":{\"type\":\"number\",\"minimum\":0,"
     "\"maximum\":600}},\"required\":[\"base\",\"set\"],\"additionalProperties\":false}"},
    {"headset_status", "What the headset shows",
     "What the person sees in the Meta Quest (docs/xr.md), when the headset link runs: the result the app shows (a "
     "finite-element part or a lab simulation, its field, unit, range, frame or stored time, section), whether the "
     "headset page is connected, the points the person pinned there (each with its part, its place in the result's own "
     "coordinates, a part's build frame in mm or a lab result's axes in m, and the value read there), the marks "
     "placed with headset_mark, and how the headset runs (AR, VR or a screen, its frame rate, the page's errors).",
     "{\"type\":\"object\",\"properties\":{},\"additionalProperties\":false}"},
    {"headset_view", "Change what the headset shows",
     "Changes the view in the app and the headset together: playback, a frame, a stored time, a field, a cut. "
     "Commands: 'lab play', 'lab pause', 'lab next', 'lab prev', 'lab frame N' (from 0), 'lab field NAME', "
     "'lab section x|y|z FRACTION' (0 to 1), 'lab section off|flip', 'lab range auto'; for a finite-element part "
     "'fem play', 'fem pause', 'fem step N' (from 1) or 'fem step next|prev|first|last', 'fem field NAME', "
     "'fem deform auto|true|SCALE', 'fem section x|y|z FRACTION', 'fem section off|flip'. Anything else is refused.",
     "{\"type\":\"object\",\"properties\":{\"commands\":{\"type\":\"array\",\"items\":{\"type\":\"string\"},"
     "\"minItems\":1,\"maxItems\":12}},\"required\":[\"commands\"],\"additionalProperties\":false}"},
    {"headset_mark", "Mark places in the headset",
     "Shows labelled pins on the result in the headset, at places in the result's own coordinates (a part's build "
     "frame in mm, a lab result's axes in m: the coordinates headset_status gives for the person's pins): to show where "
     "a peak is, where to look, what you mean. The marks replace the ones placed before; an empty list removes them. "
     "They stay with the result they were made for.",
     "{\"type\":\"object\",\"properties\":{\"marks\":{\"type\":\"array\",\"maxItems\":12,\"items\":{"
     "\"type\":\"object\",\"properties\":{\"label\":{\"type\":\"string\",\"maxLength\":80},\"at\":{\"type\":"
     "\"array\",\"items\":{\"type\":\"number\"},\"minItems\":3,\"maxItems\":3}},\"required\":[\"label\",\"at\"],"
     "\"additionalProperties\":false}}},\"required\":[\"marks\"],\"additionalProperties\":false}"},
    {"headset_look", "See what the person sees",
     "A picture (JPEG, 960 x 720) of what the person sees in the headset: the result, the card with its field and "
     "legend, their pointers, pins and marks, drawn from between their eyes with a 70 degree view (on a computer screen, "
     "the window's view). The room is never in it: where passthrough shows the room the picture has the studio's colour. "
     "moment 'now' (the default) takes a new picture, which needs the headset page open; 'question' is the picture "
     "taken as the person asked their last question, of what they were looking at then.",
     "{\"type\":\"object\",\"properties\":{\"moment\":{\"type\":\"string\",\"enum\":[\"now\",\"question\"]}},"
     "\"additionalProperties\":false}"},
    {"setup_confirm", "Show the setup to the person and ask them to confirm it",
     "Before analysis_run on a part the person described in their own words (\"it holds a 5 kg bag from this hook\", \"I press "
     "here with my thumb\"): make the supports and loads of their words with selection_create and boundary_apply (the faces "
     "they pointed at are named in the question), then call this with the setup in plain words: where the part is held, "
     "what pushes or pulls where and which way, and how much, in kg and in N. The window colours the held faces and the "
     "loaded ones and asks the person to confirm. Run the analysis only when confirmed is true; when it is false, ask "
     "what to change, change it and confirm again. One question at a time, in the person's words; never call a part safe.",
     "{\"type\":\"object\",\"properties\":{\"summary\":{\"type\":\"string\",\"minLength\":1,\"maxLength\":600}},"
     "\"required\":[\"summary\"],\"additionalProperties\":false}"},
    {"cad_part", "Make an exact part",
     "Makes a part from a list of features in millimetres, built in order with Open CASCADE (docs/cad.md), and writes "
     "it as STEP and as a closed STL; answers with every feature's volume, area, box and validity and the part's named "
     "faces. model: {\"features\": [{\"id\", \"op\", ...}], \"result\": id}. ops: step {path, solid (1, 2... as "
     "solid_volumes_mm3 lists them, or \"all\", when the file holds several), heal}: anyone's part from a STEP file, read in "
     "the file's own length unit and converted to mm (its record's step block says the unit and the scale; never give a "
     "unit), its faces named by place F1, F2... until name_faces names them; ShapeFix finishes every import (closing and "
     "orienting its shells, as Open CASCADE's reader always does), and a file for which it names repairs, or whose edges "
     "and vertices meet only within more than 0.01 mm, is refused unless heal is true, which takes them and lists them "
     "under repairs; box {size_mm, at_mm (lowest "
     "corner) or centre_mm}; cylinder {radius_mm, height_mm, at_mm (base centre), axis \"z\" or \"-x\" or [x,y,z]}; "
     "cone {radius1_mm, radius2_mm, height_mm, at_mm, axis}; sphere {radius_mm, centre_mm}; sketch {plane xy|xz|yz, "
     "offset_mm, and points_mm [[u,v]...] (edge_names) or circle {centre_mm [u,v], radius_mm} or start_mm [u,v] with "
     "segments [{line_to_mm [u,v]} | {arc_to_mm, via_mm} | {arc_to_mm, centre_mm, turn ccw|cw} | {spline_through_mm "
     "[[u,v]...], start_tangent, end_tangent}], each with an optional name, closed by a line back to start_mm}: arcs "
     "and splines stay single smooth faces; extrude {sketch, distance_mm}; revolve {sketch, axis, axis_point_mm, "
     "angle_deg}; revolve_profile_shell {contour_mm [[axial, radius]...] of the inner surface (or contour_from "
     "{nozzle_design: NAME}: that design's ready contour, its curve and start tangent, named in the answer), contour_curve "
     "spline|polyline, start_tangent, end_tangent, wall_mm, wall_measured normal|radial, inlet_flange and exit_flange "
     "{outer_radius_mm, thickness_mm, bolts {count, circle_radius_mm, hole_radius_mm}}, axis, axis_point_mm}: one "
     "solid with faces named inner_wall, outer_wall, inlet_face, exit_face, flange_*; helix {radius_mm, pitch_mm, "
     "turns, axis, at_mm, hand}; path {points_mm [[x,y,z]...], curve spline|polyline}; sweep {path, profile {circle "
     "{radius_mm}} or {rectangle {width_mm, height_mm}} or {sketch}, name}: a channel to cut; union/intersect {of "
     "[ids]}; cut {from, remove [ids]}; translate {of, by_mm}; rotate {of, axis, about_mm, angle_deg}; pattern {of, "
     "count, step_mm or axis+about_mm+angle_deg}; fillet {of, edges, radius_mm}; chamfer {of, edges, distance_mm}; "
     "shell {of, open_faces, thickness_mm}; name_faces {of, faces, name}. Edges and faces are chosen by selectors, "
     "never by index: {parallel: \"z\"} {between: \"planes\"} {extreme: \"+z\"} {kind: line|circle|plane|cylinder} "
     "{near_mm: [x,y,z], count: n} {label: name}; all keys of one must hold, a list chooses what any chooses. Names "
     "follow faces through every later feature and are written as surface tags beside the STL (part.stl.tags.json). "
     "A feature that fails refuses the part with its id and the reason. The answer gives files.preview_png, a picture "
     "of the part (whole and cut in half), and carries that picture. To analyse it: geometry_import with the STL path and units mm.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},"
     "\"model\":{\"type\":\"object\"},\"deflection_mm\":{\"type\":\"number\",\"exclusiveMinimum\":0,"
     "\"description\":\"the STL's chordal deviation, 0.01 by default\"}},\"required\":[\"name\",\"model\"],"
     "\"additionalProperties\":false}"},
    {"cad_lattice", "Give a part a skin and a lattice core",
     "Turns a part into what a printer makes of it with a lattice inside: a solid skin of skin_mm under its surface "
     "and a core of gyroid, schwarz_p or diamond (form sheet of wall_mm, or network) or bcc or octet struts (wall_mm "
     "is the strut's diameter), or none (hollow) or solid; or a solid_fraction instead of wall_mm, solved on one cell. "
     "One level set (Manifold), so the result is always closed and manifold; writes it as an STL and answers with the "
     "core's measured solid fraction, the skin's thinnest depth where sampled, volumes, triangles and the seconds it "
     "took (a few seconds to minutes; resolution_mm, the grid step, sets both detail and time). part: a name made by "
     "cad_part, or a STEP or STL path. A closed skin round a core leaves enclosed voids (the answer counts them), which "
     "keep powder or resin when printed: drains {radius_mm} drills one hole along each void's shortest way out, or "
     "drains [{from_mm, to_mm, radius_mm}] the holes given. To analyse it: geometry_import with the STL path and units mm.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},"
     "\"part\":{\"type\":\"string\"},\"skin_mm\":{\"type\":\"number\",\"minimum\":0},\"resolution_mm\":{"
     "\"type\":\"number\",\"exclusiveMinimum\":0},\"origin_mm\":{\"type\":\"array\",\"items\":{\"type\":\"number\"},"
     "\"minItems\":3,\"maxItems\":3},\"core\":{\"type\":\"object\",\"properties\":{\"kind\":{\"type\":\"string\","
     "\"enum\":[\"gyroid\",\"schwarz_p\",\"diamond\",\"bcc\",\"octet\",\"none\",\"solid\"]},\"form\":{\"type\":"
     "\"string\",\"enum\":[\"sheet\",\"network\"]},\"cell_mm\":{\"type\":\"number\"},\"wall_mm\":{\"type\":"
     "\"number\"},\"solid_fraction\":{\"type\":\"number\"},\"level\":{\"type\":\"number\"}},\"required\":[\"kind\"]},"
     "\"drains\":{\"anyOf\":[{\"type\":\"object\",\"properties\":{\"radius_mm\":{\"type\":\"number\",\"exclusiveMinimum\":0}},"
     "\"required\":[\"radius_mm\"]},{\"type\":\"array\",\"items\":{\"type\":\"object\",\"properties\":{\"from_mm\":{"
     "\"type\":\"array\",\"items\":{\"type\":\"number\"},\"minItems\":3,\"maxItems\":3},\"to_mm\":{\"type\":\"array\","
     "\"items\":{\"type\":\"number\"},\"minItems\":3,\"maxItems\":3},\"radius_mm\":{\"type\":\"number\",\"exclusiveMinimum\":0}},"
     "\"required\":[\"from_mm\",\"to_mm\",\"radius_mm\"]}}]}},"
     "\"required\":[\"name\",\"part\",\"core\"],\"additionalProperties\":false}"},
    {"cad_cell", "Homogenise one lattice cell",
     "The stiffness of a lattice core as a material (docs/cad.md#a-cells-stiffness): one periodic cell of core (the "
     "same core object as cad_lattice: gyroid, schwarz_p or diamond as a sheet of wall_mm, a band (|G| < level, the sheet "
     "most papers use) or a network; bcc or octet struts; or a solid_fraction) voxelised and solved by periodic finite "
     "elements, six strains. Answers with the cell's stiffness over the solid's modulus E_s (6 x 6, order xx yy zz xy yz "
     "zx), the modulus, shear modulus and Poisson's ratio along the cube axes, the Zener ratio, and the measured solid "
     "fraction. poisson_ratio is the solid's own, never guessed. voxels across the cell: 48 by default (about a minute; "
     "64 for 2 per cent, 32 for a quick look). A periodic cell is an infinite lattice: printed specimens of a few cells "
     "measure softer.",
     "{\"type\":\"object\",\"properties\":{\"core\":{\"type\":\"object\"},\"poisson_ratio\":{\"type\":\"number\","
     "\"exclusiveMinimum\":-1,\"exclusiveMaximum\":0.5},\"voxels\":{\"type\":\"integer\",\"minimum\":8,\"maximum\":96}},"
     "\"required\":[\"core\",\"poisson_ratio\"],\"additionalProperties\":false}"},
    {"cad_check", "Check that a part can be printed",
     "Checks a part for printing (docs/cad.md#printability): the downward surfaces at less than overhang_deg to the "
     "plate and the support under them, along build_direction (the part's +z when not given) and along each of the six "
     "axes, with the best named; walls thinner than min_wall_mm (the depth along the inward normal), in regions with "
     "their thinnest point; enclosed voids, which keep powder (powder_bed_fusion, binder_jetting), resin "
     "(vat_photopolymerization) or support material (material_jetting), each with its shortest way out (for "
     "cad_lattice drains or a hole cut with cad_part); in material_extrusion they print as closed cavities. process is "
     "the ISO/ASTM 52900 category; overhang_deg and min_wall_mm are the process's or the machine's own values, never "
     "guessed: ask when they are not known. part: a name made by cad_part or cad_lattice, or a STEP or STL path. "
     "Answers with issues in words, the numbers, a coloured STL (overhang red, thin blue, voids orange) and "
     "files.preview_png, a picture of it in the same colours, which the answer carries.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},"
     "\"part\":{\"type\":\"string\"},\"process\":{\"type\":\"string\",\"enum\":[\"powder_bed_fusion\",\"binder_jetting\","
     "\"vat_photopolymerization\",\"material_jetting\",\"material_extrusion\"]},\"overhang_deg\":{\"type\":\"number\","
     "\"exclusiveMinimum\":0,\"exclusiveMaximum\":90},\"min_wall_mm\":{\"type\":\"number\",\"exclusiveMinimum\":0},"
     "\"build_direction\":{\"anyOf\":[{\"type\":\"string\",\"enum\":[\"+x\",\"-x\",\"+y\",\"-y\",\"+z\",\"-z\"]},{\"type\":"
     "\"array\",\"items\":{\"type\":\"number\"},\"minItems\":3,\"maxItems\":3}]},\"deflection_mm\":{\"type\":\"number\","
     "\"exclusiveMinimum\":0}},\"required\":[\"name\",\"part\",\"process\",\"overhang_deg\",\"min_wall_mm\"],"
     "\"additionalProperties\":false}"},
    {"engines_status", "List the outside engines",
     "The outside engines under OpenPhysicsAI's roof (GOALS.md G26, docs/engines.md): OpenFOAM, AdditiveFOAM, ExaCA, "
     "Code_Aster, MOOSE, FreeCAD, PrusaSlicer and OrcaSlicer, each with its pinned version, its licence, the machine it runs "
     "on (this Mac, a compute node, or none), whether it is installed there and its smoke case's result, and for an "
     "engine not installed the command that installs it. Each is a separate program, never linked into OpenPhysicsAI.",
     "{\"type\":\"object\",\"properties\":{},\"additionalProperties\":false}"},
    {"print_slice", "Slice a part for printing",
     "Slices an STL with PrusaSlicer, run unmodified as a separate program (GOALS.md G26 step 1), and reads the G-code "
     "back: the volume of every feature its path extrudes, layers, the slicer's own estimate of the time, and the settings "
     "it used. profile: every key with its unit: layer_height_mm, first_layer_height_mm, nozzle_diameter_mm, "
     "filament_diameter_mm, nozzle_temperature_c, first_layer_nozzle_temperature_c, bed_temperature_c, "
     "first_layer_bed_temperature_c, fill_density_percent, fill_pattern, perimeters, top_solid_layers, "
     "bottom_solid_layers, supports (true/false), support_threshold_angle_deg, brim_width_mm, extrusion_multiplier, "
     "center_mm [x, y]. An unknown key is refused; what is not given is the slicer's own default, listed under "
     "profile_assumed_slicer_defaults with the value it used. Never guess the person's printer or filament: ask, or say "
     "the defaults were used. part: an STL path (cad_part writes part.stl). The answer's gcode feeds mech_print_run's "
     "toolpath, which prints the part along this path.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},"
     "\"part\":{\"type\":\"string\"},\"profile\":{\"type\":\"object\"},\"engine\":{\"type\":\"string\",\"enum\":[\"prusaslicer\"]}},"
     "\"required\":[\"name\",\"part\"],\"additionalProperties\":false}"},
    {"cad_freecad", "Build parts in FreeCAD",
     "Builds parts in FreeCAD's PartDesign, run unmodified as a separate program (GOALS.md G26 step 2), from a typed model: "
     "{params: {name: mm}, parts: [{name, features: [...]}], assembly?: {name, items: [{part, at_mm [x,y,z], rotate?: {axis, "
     "angle_deg}}]}}. Features in order, each with an id and op: sketch {plane XY|XZ|YZ, offset_mm, shapes: [{rectangle: "
     "{corner_mm, size_mm}} | {circle: {centre_mm, radius_mm}} | {polygon: {points_mm}}]}, pad {sketch, length_mm, reversed}, "
     "pocket {sketch, length_mm | through_all}, revolution {sketch, axis V_Axis|H_Axis, angle_deg}, fillet {radius_mm, edges}, "
     "chamfer {size_mm, edges}; edges: {parallel x|y|z, near_mm [x,y,z], count}. Any number may be a parameter's name, and "
     "its sketch constraint then carries that name in the FreeCAD document. Every sketch is reported fully constrained or "
     "not by FreeCAD's own solver. Answers per part and for the assembly: volume, centroid, inertia about the centroid "
     "(unit density), box, and the files: STEP, a closed STL for geometry_import, and the .FCStd to edit in FreeCAD.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},"
     "\"model\":{\"type\":\"object\"}},\"required\":[\"name\",\"model\"],\"additionalProperties\":false}"},
    {"struct_aster", "Solve a structure in Code_Aster",
     "Runs Code_Aster 18.1.8, unmodified as a separate program on the compute node where it is installed (GOALS.md G26 "
     "step 4), on a typed request; the analyses OpenPhysicsAI's own solver lacks: plasticity (von Mises, linear hardening), "
     "buckling, modal, beams and shells. model: 3d, plane_stress, plane_strain, axisymmetric, beam or shell. mesh: "
     "{nodes_mm, elements [[type, [node, ...]]] (0-based; SEG2, QUAD4, QUAD8, SEG3, HEXA8, HEXA20, TETRA10 ...), "
     "element_groups, node_groups, quadratic}. materials: [{elements, youngs_modulus_mpa, poisson_ratio, "
     "density_t_per_mm3?, yield_stress_mpa?, hardening_modulus_mpa?}]. section: {rectangle_mm [hy, hz]} or {thickness_mm}. "
     "supports: [{nodes, dx_mm, dy_mm, dz_mm, drx_rad, dry_rad, drz_rad}] (a value given is imposed). loads: [{nodes, "
     "force_n} | {faces, traction_mpa} | {faces, traction_formula_mpa [f(X,Y), g(X,Y)]} | {faces, pressure_mpa}]. "
     "analysis: {kind static | plastic (steps) | modal (modes) | buckling (modes)}. output: {node_groups}. Units mm, N, "
     "MPa, t/mm^3; never guess a material or a support: ask. Answers with displacements and nodal stresses of the output "
     "groups, reactions per support group (per step when plastic), frequencies or buckling load factors, and the deck.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},"
     "\"model\":{\"type\":\"string\",\"enum\":[\"3d\",\"plane_stress\",\"plane_strain\",\"axisymmetric\",\"beam\",\"shell\"]},"
     "\"mesh\":{\"type\":\"object\"},\"materials\":{\"type\":\"array\"},\"section\":{\"type\":\"object\"},"
     "\"supports\":{\"type\":\"array\"},\"loads\":{\"type\":\"array\"},\"analysis\":{\"type\":\"object\"},"
     "\"output\":{\"type\":\"object\"},\"node\":{\"type\":\"string\"}},"
     "\"required\":[\"name\",\"model\",\"mesh\",\"materials\",\"analysis\"],\"additionalProperties\":false}"},
    {"lab_moose", "Run a kernel scenario in MOOSE",
     "Solves a physics-kernel scenario (docs/lab/kernel.md) in MOOSE 2026.09.25, its combined application run unmodified "
     "as a separate program on the compute node (GOALS.md G26 step 5), instead of the kernel: the same JSON, with a Gmsh "
     "mesh file whose boundaries are physical tags (where: all or {attribute: n}), one material, the library's steady heat "
     "or a temperature field T in time, elasticity strained by it, convection, exchange, held temperatures, fixed and "
     "symmetry holds, BDF2 or Euler steps, probes. Anything else is refused with the reason (the kernel itself takes the "
     "whole scenario). Answers with the probes and the series in the kernel's record shape, MOOSE's version and the input "
     "it ran (case.i). Use it so that two independent codes answer the same question.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},"
     "\"scenario\":{\"type\":\"object\"},\"node\":{\"type\":\"string\"}},\"required\":[\"name\",\"scenario\"],"
     "\"additionalProperties\":false}"},
    {"flow_foam", "Solve a flow in OpenFOAM",
     "Starts OpenFOAM-14 (GPL-3.0, run unmodified as a separate program on the compute node where it is installed; "
     "GOALS.md G26 step 3; engines_status says whether it is installed anywhere, and refuses with how to install it) on a "
     "typed incompressible flow: geometry {benchmark: schaefer_turek | backward_step} or {stl, units, tunnel_m [[x0,y0,z0], "
     "[x1,y1,z1]], floor wall|moving|slip, cell_m, surface_levels, reference_area_m2, reference_length_m} (blockMesh, then "
     "snappyHexMesh); fluid {density_kg_m3, kinematic_viscosity_m2_s}; inlet {velocity_m_s, turbulence_intensity, "
     "length_scale_m}; model laminar | k_omega_sst; time {steady, iterations} | {end_s, step_s, write_s}; processors. "
     "A cold-gas nozzle (compressible, shockFluid, inviscid, an axisymmetric wedge): geometry {benchmark: cold_gas_nozzle, "
     "throat_diameter_m, area_ratio, convergent_half_angle_deg, divergent_half_angle_deg, throat_curvature_ratio, "
     "chamber_diameter_m, chamber_length_m, ambient_length_exit_radii, ambient_radius_exit_radii, wedge_angle_deg, mesh "
     "{radial_cells, axial_cell_m, ambient_axial_cells, ambient_radial_cells, ambient_radial_grading}}, gas "
     "{molecular_weight_kg_kmol, gamma}, reservoir {total_pressure_Pa, total_temperature_K}, ambient {pressure_Pa, "
     "temperature_K}, time {end_s, write_s}, viscous false (docs/engines.md; written, not yet run on the node). "
     "Never guess the fluid or the speed: ask. A run takes minutes to hours: the first answer is its job and folder; call "
     "again with {name, job, node_folder} to fetch the force coefficients in time, probes and the wall shear when it is done.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},"
     "\"geometry\":{\"type\":\"object\"},\"fluid\":{\"type\":\"object\"},\"inlet\":{\"type\":\"object\"},"
     "\"model\":{\"type\":\"string\",\"enum\":[\"laminar\",\"k_omega_sst\"]},\"time\":{\"type\":\"object\"},"
     "\"processors\":{\"type\":\"integer\",\"minimum\":1},\"node\":{\"type\":\"string\"},\"job\":{\"type\":\"string\"},"
     "\"node_folder\":{\"type\":\"string\"},\"wait_s\":{\"type\":\"number\"},\"gas\":{\"type\":\"object\"},"
     "\"reservoir\":{\"type\":\"object\"},\"ambient\":{\"type\":\"object\"},\"viscous\":{\"type\":\"boolean\"}},"
     "\"required\":[\"name\"],\"additionalProperties\":false}"},
    {"nozzle_design", "Design a supersonic nozzle",
     "First design of a nozzle for a gas from a reservoir (cold gas, or any perfect gas): throat and exit size, ideal "
     "mdot, thrust, Isp, Cf and exit state, loss estimates each with its model and source (discharge coefficient of the "
     "throat's curvature, divergence, boundary layer, roughness note), checks for flow separation at pa (Summerfield, "
     "Schmucker) and for condensation at the exit (sourced vapour pressure), and the wall contour as [[x_mm, r_mm]] with a "
     "ready revolve_profile_shell feature for cad_part (add wall_mm and flanges). Runs build/propulsion design "
     "(docs/lab/nozzle-design.md). gas: N2, air, He, CO2, Ar, or {gamma, gas_constant_J_kgK}. Give thrust_N (at pa_Pa) "
     "or throat_diameter_m. expansion: \"optimal\" (pe = pa), {area_ratio} or {exit_pressure_Pa}. contour: {type: "
     "conical, half_angle_deg} or {type: bell, length_fraction (1 = ideal; less truncates it), characteristics (60 by default; 120 takes about a "
     "minute)}; without throat_curvature_ratio a bell takes the smallest ratio from 1.5 to 6 whose ideal contour exists "
     "at that exit Mach number; a Rao "
     "parabola is refused (no sourced angle data). Never guess p0, T0 or pa: ask.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},"
     "\"gas\":{\"anyOf\":[{\"type\":\"string\",\"enum\":[\"N2\",\"nitrogen\",\"air\",\"He\",\"helium\",\"CO2\",\"Ar\",\"argon\"]},"
     "{\"type\":\"object\",\"properties\":{\"gamma\":{\"type\":\"number\"},\"gas_constant_J_kgK\":{\"type\":\"number\"},"
     "\"name\":{\"type\":\"string\"}},\"required\":[\"gamma\",\"gas_constant_J_kgK\"]}]},"
     "\"p0_Pa\":{\"type\":\"number\",\"exclusiveMinimum\":0},\"T0_K\":{\"type\":\"number\",\"exclusiveMinimum\":0},"
     "\"pa_Pa\":{\"type\":\"number\",\"minimum\":0},\"thrust_N\":{\"type\":\"number\",\"exclusiveMinimum\":0},"
     "\"throat_diameter_m\":{\"type\":\"number\",\"exclusiveMinimum\":0},"
     "\"expansion\":{\"anyOf\":[{\"type\":\"string\",\"enum\":[\"optimal\"]},{\"type\":\"object\",\"properties\":{"
     "\"area_ratio\":{\"type\":\"number\"},\"exit_pressure_Pa\":{\"type\":\"number\"}}}]},"
     "\"contour\":{\"type\":\"object\",\"properties\":{\"type\":{\"type\":\"string\",\"enum\":[\"conical\",\"bell\",\"rao\"]},"
     "\"half_angle_deg\":{\"type\":\"number\"},\"length_fraction\":{\"type\":\"number\"},\"characteristics\":{\"type\":\"integer\"}},"
     "\"required\":[\"type\"]},"
     "\"throat_curvature_ratio\":{\"type\":\"number\",\"exclusiveMinimum\":0,\"description\":\"downstream throat wall radius over throat radius, 1.5 by default\"},"
     "\"convergent\":{\"type\":\"object\",\"properties\":{\"contraction_area_ratio\":{\"type\":\"number\"},\"half_angle_deg\":{\"type\":\"number\"},"
     "\"curvature_ratio\":{\"type\":\"number\"},\"chamber_length_mm\":{\"type\":\"number\"}},\"required\":[\"contraction_area_ratio\",\"half_angle_deg\"]},"
     "\"wall_roughness\":{\"type\":\"object\",\"properties\":{\"Ra_m\":{\"type\":\"number\"},\"source\":{\"type\":\"string\"}},\"required\":[\"Ra_m\",\"source\"]},"
     "\"wall_temperature_K\":{\"type\":\"number\",\"exclusiveMinimum\":0}},"
     "\"required\":[\"name\",\"gas\",\"p0_Pa\",\"T0_K\",\"pa_Pa\",\"expansion\",\"contour\"],\"additionalProperties\":false}"},
    /* the nozzle's flow and its wall loads (docs/lab/nozzle-flow.md): tools/nozzle_flow.py run by this program */
    {"nozzle_flow", "Thrust and wall pressures of a nozzle contour",
     "From a nozzle's inner contour_mm [[axial, radius]...] (the list cad_part's revolve_profile_shell takes; the first "
     "point the inlet, the last the exit, the smallest radius the throat) to its cold-gas flow: an axisymmetric Euler run "
     "of the lab's gas solver with the reservoir (p0_Pa, T0_K) at the inlet and a room at rest (pa_Pa) round the jet. "
     "Answers with mdot_kg_s, Cd (over the isentropic choked flow), thrust_N by the walls and by the exit plane, Cf, the "
     "exit plane's stream-thrust mean Mach number and pressure, the .lab path (lab_render draws it) and "
     "wall_pressure_table [[x_mm, p_Pa]] along the inner wall for nozzle_wall_loads. gas is air or nitrogen. Measured "
     "(2026-10-29, surface node, load 15 to 19 on 8 threads): level 0 takes 3 to 5 minutes, level 1 tens of minutes "
     "(not timed on an idle machine), so give the call a client timeout of at least 10 minutes; run false returns the "
     "scenario for lab_run instead. design: NAME, the name of a nozzle_design run, in place of contour_mm takes that "
     "design's contour (the answer names the file and its SHA-256). A run's answer is kept as record.json in its folder, "
     "for nozzle_wall_loads {flow: NAME}.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},"
     "\"contour_mm\":{\"type\":\"array\",\"items\":{\"type\":\"array\",\"items\":{\"type\":\"number\"},\"minItems\":2,"
     "\"maxItems\":2},\"minItems\":3},\"design\":{\"type\":\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},\"gas\":{\"type\":\"string\",\"enum\":[\"air\",\"nitrogen\"]},\"p0_Pa\":{\"type\":"
     "\"number\",\"exclusiveMinimum\":0},\"T0_K\":{\"type\":\"number\",\"exclusiveMinimum\":0},\"pa_Pa\":{\"type\":"
     "\"number\",\"exclusiveMinimum\":0},\"Ta_K\":{\"type\":\"number\",\"exclusiveMinimum\":0},\"level\":{\"type\":"
     "\"integer\",\"enum\":[0,1]},\"ambient\":{\"type\":\"object\",\"properties\":{\"downstream_exit_radii\":{\"type\":"
     "\"number\"},\"radial_exit_radii\":{\"type\":\"number\"}}},\"cells_per_throat_radius\":{\"type\":\"number\"},"
     "\"lip_mm\":{\"type\":\"number\"},\"end_time_s\":{\"type\":\"number\"},\"average_from_s\":{\"type\":\"number\"},"
     "\"wall_points\":{\"type\":\"integer\"},\"hlle_switch\":{\"type\":\"string\",\"enum\":[\"jumps\",\"compressions\"]},"
     "\"wall_limit_s\":{\"type\":\"number\",\"exclusiveMinimum\":0,\"maximum\":570,\"description\":\"the run is "
     "stopped after this (default 540)\"},\"run\":{\"type\":\"boolean\"}},\"required\":[\"name\",\"gas\",\"p0_Pa\",\"T0_K\",\"pa_Pa\"],"
     "\"additionalProperties\":false}"},
    {"nozzle_wall_loads", "Wall loads of a nozzle flow for its structure",
     "Turns a wall pressure table [[x_mm, p_Pa]] (nozzle_flow's) into boundary conditions for boundary_apply on the "
     "inner wall's selection: a pressure tabulated along the part's axis (along, default the CAD part's own z), absolute "
     "or relative to pa_Pa; with heat {gas, p0_Pa, T0_K, contour_mm, wall_temperature_K} also a convection whose "
     "coefficient is Bartz's (1957) and whose ambient is the adiabatic-wall temperature. The table's values are passed "
     "on unchanged and never extrapolated. scale k (default 1, e.g. a proof factor) multiplies the pressure above the "
     "room's: the table becomes pa_Pa + k (p - pa_Pa), or k (p - pa_Pa) with gauge relative_to_pa; pa_Pa is required "
     "when k is not 1, and the answer gives the scale it applied. flow: NAME, the name of a nozzle_flow run, in place of "
     "wall_pressure_table takes that run's table (the answer names its record.json and SHA-256); apply true sends each "
     "condition to boundary_apply in the open project and lists them under applied.",
     "{\"type\":\"object\",\"properties\":{\"wall_pressure_table\":{\"type\":\"array\"},\"flow\":{\"type\":\"string\","
     "\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},\"apply\":{\"type\":\"boolean\"},\"selection\":{\"type\":"
     "\"string\"},\"along\":{\"type\":\"object\"},\"gauge\":{\"type\":\"string\",\"enum\":[\"absolute\","
     "\"relative_to_pa\"]},\"pa_Pa\":{\"type\":\"number\"},\"scale\":{\"type\":\"number\",\"exclusiveMinimum\":0},\"name_prefix\":{\"type\":\"string\"},\"heat\":{\"type\":"
     "\"object\"}},\"required\":[\"selection\"],\"additionalProperties\":false}"},
    {"design_sweep", "Explore many design iterations in one call",
     "Runs a template of tool calls many times with named parameters changed (docs/design-sweep.md): parameters [{name, "
     "min, max, unit, integer?, log?}]; template [{id, tool, args}] with ${expression} in the args (a parameter, "
     "${_id} the evaluation's own name for cad_part's name, ${a.b[0]} a field of an earlier step's answer, + - * / ** and "
     "sqrt, min, max, abs, pi); typically cad_part, then cad_check, optionally geometry_import, mesh_generate, "
     "analysis_run, results_quantities or lpbf_build_run; derived {name: expr}; outputs {name: expr} over the steps' "
     "answers; objective {expr, sense min|max} (or objectives for a Pareto set); constraints [\"volume_mm3 <= 1200\"]; "
     "sampler {kind grid (levels), lhs (n, seed, criterion maximin), cmaes or bo (seed)}; max_evaluations, "
     "time_budget_s (default 600), workers (1 to 4). Answers with the table of every evaluation (parameters, outputs, "
     "objective, feasible, status, error), the best point or the Pareto set, and files (evaluations.csv and .json, a "
     "picture, each evaluation's tool files) and first_answers, what the first evaluation's calls answered, to name fields in outputs (keep_steps keeps all). Failed evaluations are recorded and the sweep goes on; three identical "
     "failures at the start stop it as template_error. Nothing is guessed: every number in the template is yours.",
     "{\"type\":\"object\",\"properties\":{\"name\":{\"type\":\"string\",\"pattern\":\"^[a-z0-9][a-z0-9_-]{0,63}$\"},"
     "\"parameters\":{\"type\":\"array\",\"minItems\":1,\"maxItems\":40,\"items\":{\"type\":\"object\",\"properties\":"
     "{\"name\":{\"type\":\"string\"},\"min\":{\"type\":\"number\"},\"max\":{\"type\":\"number\"},\"unit\":{\"type\":\"string\"},"
     "\"integer\":{\"type\":\"boolean\"},\"log\":{\"type\":\"boolean\"},\"levels\":{\"type\":\"integer\",\"minimum\":1}},"
     "\"required\":[\"name\",\"min\",\"max\"]}},\"template\":{\"type\":\"array\",\"minItems\":1,\"maxItems\":24,\"items\":"
     "{\"type\":\"object\",\"properties\":{\"id\":{\"type\":\"string\"},\"tool\":{\"type\":\"string\"},\"args\":{\"type\":\"object\"},"
     "\"timeout_s\":{\"type\":\"number\"}},\"required\":[\"id\",\"tool\"]}},\"derived\":{\"type\":\"object\"},\"outputs\":"
     "{\"type\":\"object\"},\"objective\":{\"type\":\"object\"},\"objectives\":{\"type\":\"array\"},\"constraints\":{\"type\":\"array\","
     "\"items\":{\"type\":\"string\"}},\"sampler\":{\"type\":\"object\",\"properties\":{\"kind\":{\"type\":\"string\",\"enum\":"
     "[\"grid\",\"lhs\",\"cmaes\",\"bo\"]}}},\"max_evaluations\":{\"type\":\"integer\",\"minimum\":1,\"maximum\":5000},"
     "\"time_budget_s\":{\"type\":\"number\",\"minimum\":1,\"maximum\":7200},\"step_timeout_s\":{\"type\":\"number\"},"
     "\"workers\":{\"type\":\"integer\",\"minimum\":1,\"maximum\":4},\"table_rows\":{\"type\":\"integer\",\"minimum\":1},"
     "\"keep_steps\":{\"type\":\"boolean\"}},"
     "\"required\":[\"name\",\"parameters\",\"template\"],\"additionalProperties\":false}"},
    {"run_status", "Follow a background run",
     "Follows a run of a long tool started with wait_seconds (nozzle_flow, design_sweep, nozzle_design, cad_part, "
     "cad_lattice, cad_check, flow_foam, struct_aster, lab_moose, print_slice, cad_freecad), by the tool and the name it was "
     "started with: waits up to wait_seconds (default 0) for its end, then answers what the tool itself answers; while it "
     "runs, running true, its seconds so far and the end of its log. A run goes on when the client or this server stops, "
     "and a new server finds it.",
     "{\"type\":\"object\",\"properties\":{\"tool\":{\"type\":\"string\",\"enum\":[\"nozzle_flow\",\"design_sweep\","
     "\"nozzle_design\",\"cad_part\",\"cad_lattice\",\"cad_check\",\"flow_foam\",\"struct_aster\",\"lab_moose\","
     "\"print_slice\",\"cad_freecad\"]},\"name\":{\"type\":\"string\"},\"wait_seconds\":{\"type\":\"number\","
     "\"minimum\":0,\"maximum\":600}},\"required\":[\"tool\",\"name\"],\"additionalProperties\":false}"},
    {"approve", "Ask the user in the app",
     "Permission prompts for Claude Code (--permission-prompt-tool): the user answers Allow or Deny in the app's window.",
     "{\"type\":\"object\",\"properties\":{\"tool_name\":{\"type\":\"string\"},\"input\":{\"type\":\"object\"},"
     "\"tool_use_id\":{\"type\":\"string\"}},\"required\":[\"tool_name\"]}"},
};
enum { NLOCAL = sizeof LOCAL_TOOLS / sizeof LOCAL_TOOLS[0] };

static JsonValue *local_ok(JsonValue *value) {
    JsonValue *o = json_object();
    json_set_bool(o, "ok", true);
    json_set(o, "value", value ? value : json_object());
    return o;
}

static JsonValue *local_fail(const char *code, const char *msg, const char *hint) {
    JsonValue *o = json_object(), *e;
    json_set_bool(o, "ok", false);
    e = json_set_object(o, "error");
    json_set_string(e, "code", code);
    json_set_string(e, "message", msg);
    if (hint) json_set_string(e, "hint", hint);
    return o;
}

static char *read_text(const char *path, size_t max) {
    FILE *f = fopen(path, "rb");
    if (!f) return NULL;
    char *b = malloc(max + 1);
    size_t n = b ? fread(b, 1, max, f) : 0;
    fclose(f);
    if (b) b[n] = 0;
    return b;
}

static bool lab_name_ok(const char *n) {
    size_t len = strlen(n);
    if (!len || len > 64 || !((n[0] >= 'a' && n[0] <= 'z') || (n[0] >= '0' && n[0] <= '9'))) return false;
    for (size_t i = 0; i < len; i++)
        if (!((n[i] >= 'a' && n[i] <= 'z') || (n[i] >= '0' && n[i] <= '9') || n[i] == '_' || n[i] == '-')) return false;
    return true;
}

static bool file_exists(const char *p) {
    struct stat st;
    return stat(p, &st) == 0;
}

static JsonValue *lab_list(Local *L) {
    JsonValue *v = json_object(), *list = json_set_array(v, "scenarios"), *mine = json_set_array(v, "made_here");
    json_set_string(v, "results_folder", L->results);
    char dir[1200], p[1400];
    snprintf(dir, sizeof dir, "%s/examples/lab", L->lab);
    for (int pass = 0; pass < 2; pass++) {
        DIR *d = opendir(pass ? L->runs : dir);
        struct dirent *e;
        while (d && (e = readdir(d))) {
            size_t n = strlen(e->d_name);
            if (n < 6 || strcmp(e->d_name + n - 5, ".json")) continue;
            snprintf(p, sizeof p, "%s/%s", pass ? L->runs : dir, e->d_name);
            JsonValue *j = json_read_file(p, 4u << 20, NULL), *o = json_object();
            json_set(o, "name", json_stringn(e->d_name, n - 5));
            json_set_string(o, "title", json_get_str(j, "title", ""));
            json_set_string(o, "domain", json_get_str(j, "domain", ""));
            json_push(pass ? mine : list, o);
            json_free(j);
        }
        if (d) closedir(d);
    }
    return local_ok(v);
}

static JsonValue *lab_get(Local *L, const JsonValue *args) {
    const char *name = json_get_str(args, "name", "");
    char p[1400], doc[1400];
    if (!lab_name_ok(name)) return local_fail("INVALID_ARGUMENT", "name: use a name from lab_scenarios", NULL);
    snprintf(p, sizeof p, "%s/%s.json", L->runs, name);
    if (!file_exists(p)) snprintf(p, sizeof p, "%s/examples/lab/%s.json", L->lab, name);
    JsonValue *j = json_read_file(p, 8u << 20, NULL);
    if (!j) return local_fail("NOT_FOUND", "no scenario of that name", "call lab_scenarios for the names");
    JsonValue *v = json_object();
    json_set_string(v, "name", name);
    json_set_string(v, "path", p);
    const char *domain = json_get_str(j, "domain", "");
    json_set(v, "scenario", j);
    snprintf(doc, sizeof doc, "%s/docs/lab/%s.md", L->lab, domain);
    char *text = domain[0] ? read_text(doc, 60000) : NULL;
    if (text) {
        json_set_string(v, "documentation_path", doc);
        json_set_string(v, "documentation", text);
        free(text);
    }
    snprintf(doc, sizeof doc, "%s/docs/lab/README.md", L->lab);
    json_set_string(v, "all_solvers", doc);
    return local_ok(v);
}

/* starts argv in a session of its own, so that it goes on when the agent's answer ends, the client goes away or this server
 * stops: stdin from /dev/null, stdout and stderr into log (NULL: /dev/null), no other descriptor of this server open.
 * Only async-signal-safe calls between fork and exec, since the embedded engine keeps threads. Its pid, or -1. lab_run's
 * labrun and the supervisor of a background run (run_supervise) start this way. */
static pid_t spawn_detached(char *const argv[], const char *log) {
    pid_t pid = fork();
    if (pid != 0) return pid;
    setsid();
    int fd = log ? open(log, O_WRONLY | O_CREAT | O_TRUNC, 0644) : open("/dev/null", O_WRONLY), nul = open("/dev/null", O_RDONLY);
    if (fd >= 0) dup2(fd, 1), dup2(fd, 2);
    if (nul >= 0) dup2(nul, 0);
    for (int k = 3; k < 256; k++) close(k);
    execv(argv[0], argv);
    _exit(127);
}

static pid_t run_pid(Local *L, const char *name) {
    char p[1400];
    snprintf(p, sizeof p, "%s/%s.pid", L->runs, name);
    char *t = read_text(p, 32);
    pid_t pid = t ? (pid_t)atol(t) : 0;
    free(t);
    return pid > 0 && kill(pid, 0) == 0 ? pid : 0;
}

/* waits up to `wait` seconds; then the run's state, its record (the last JSON line labrun prints) and its log's end */
static JsonValue *lab_state(Local *L, const char *name, double wait) {
    char p[1400];
    pid_t pid = run_pid(L, name);
    int status = 0;
    bool ours = false, exited = !pid;
    for (double t = 0; pid && t <= wait; t += 0.2) {
        pid_t w = waitpid(pid, &status, WNOHANG);
        if (w == pid) { ours = exited = true; break; }
        if (w < 0 && kill(pid, 0) != 0) { exited = true; break; } /* not our child, and gone */
        if (t + 0.2 > wait) break;
        usleep(200000);
    }
    JsonValue *v = json_object();
    json_set_string(v, "name", name);
    snprintf(p, sizeof p, "%s/%s.lab", L->results, name);
    json_set_string(v, "result_path", p);
    json_set_bool(v, "running", !exited);
    if (exited && ours) json_set_number(v, "exit_code", WIFEXITED(status) ? WEXITSTATUS(status) : -1);
    snprintf(p, sizeof p, "%s/%s.log", L->runs, name);
    json_set_string(v, "log_path", p);
    char *log = read_text(p, 4u << 20);
    if (log) {
        size_t n = strlen(log);
        for (char *line = log + n; exited && line > log;) { /* the record: the last line that is a JSON object */
            char *start = line - 1;
            while (start > log && start[-1] != '\n') start--;
            if (*start == '{') {
                JsonValue *r = json_parse(start, (size_t)(line - start), NULL, NULL);
                if (r) { json_set(v, "record", r); break; }
            }
            line = start;
        }
        json_set_string(v, "log_tail", log + (n > 1500 ? n - 1500 : 0));
        free(log);
    }
    if (exited) {
        snprintf(p, sizeof p, "%s/%s.pid", L->runs, name);
        unlink(p);
    } else json_set_string(v, "note", "still computing: the window opens the result when it is written; follow with lab_run_status");
    return local_ok(v);
}

/* saves the scenario as NAME in the lab folder and starts labrun on it; the run's state after up to `wait` seconds */
static JsonValue *lab_start(Local *L, const char *name, const JsonValue *sc, double wait) {
    char p[1400], out[1400], log[1400], labrun[1100];
    if (!lab_name_ok(name)) return local_fail("INVALID_ARGUMENT", "name: lowercase letters, digits, _ and - (up to 64)", NULL);
    snprintf(p, sizeof p, "%s/examples/lab/%s.json", L->lab, name);
    if (file_exists(p))
        return local_fail("INVALID_ARGUMENT", "that is an example's name", "give your version a new name, e.g. NAME_v2, so the gallery keeps its own result");
    if (!sc || sc->type != JSON_OBJECT || !json_get_str(sc, "domain", NULL))
        return local_fail("INVALID_ARGUMENT", "scenario: a JSON object with its \"domain\"", "start from lab_scenario_get");
    if (run_pid(L, name)) return local_fail("BUSY", "a run of that name is still computing", "lab_run_status follows it");
    snprintf(labrun, sizeof labrun, "%s/build/labrun", L->lab);
    if (access(labrun, X_OK) != 0) return local_fail("UNAVAILABLE", "the lab's labrun is not built", "make lab in the repository");
    mkdir(L->results, 0755);
    mkdir(L->runs, 0755);
    snprintf(p, sizeof p, "%s/%s.json", L->runs, name);
    size_t n;
    char *text = json_dump(sc, JSON_PRETTY, &n, NULL);
    FILE *f = text ? fopen(p, "w") : NULL;
    if (f) fwrite(text, 1, n, f), fputc('\n', f), fclose(f);
    free(text);
    if (!f) return local_fail("IO_ERROR", "cannot write the scenario in the lab folder", NULL);
    snprintf(out, sizeof out, "%s/%s.lab", L->results, name);
    snprintf(log, sizeof log, "%s/%s.log", L->runs, name);
    char *argv[] = {labrun, p, out, NULL};
    pid_t pid = spawn_detached(argv, log);
    if (pid < 0) return local_fail("IO_ERROR", "cannot start labrun", NULL);
    char pp[1400], num[32];
    snprintf(pp, sizeof pp, "%s/%s.pid", L->runs, name);
    snprintf(num, sizeof num, "%d\n", (int)pid);
    f = fopen(pp, "w");
    if (f) fputs(num, f), fclose(f);
    return lab_state(L, name, wait < 0 ? 0 : wait > 600 ? 600 : wait);
}

static JsonValue *lab_run(Local *L, const JsonValue *args) {
    return lab_start(L, json_get_str(args, "name", ""), json_get(args, "scenario"), json_get_num(args, "wait_seconds", 120));
}

/* ---- lab_change: a spoken change in one step (docs/xr.md "Talking with the AI") ----
 * The scenario of the result shown (its file's header: what was computed and is on screen), else one made here, else
 * the example, with only the named values changed by their path. Every path must be there already and keep its kind of
 * value: the solvers ignore keys they do not know, so a misspelt key is refused here instead of changing nothing. */

/* the scenario in a result's header (src/lab/labio.h: "OPLAB01\n", a uint32 length, the header's JSON) */
static JsonValue *result_scenario(const char *path) {
    FILE *f = fopen(path, "rb");
    if (!f) return NULL;
    unsigned char magic[8], len[4];
    JsonValue *sc = NULL;
    if (fread(magic, 1, 8, f) == 8 && !memcmp(magic, "OPLAB01\n", 8) && fread(len, 1, 4, f) == 4) {
        uint32_t n = (uint32_t)len[0] | (uint32_t)len[1] << 8 | (uint32_t)len[2] << 16 | (uint32_t)len[3] << 24;
        char *text = n <= (16u << 20) ? malloc((size_t)n + 1) : NULL;
        if (text && fread(text, 1, n, f) == n) {
            JsonValue *h = json_parse(text, n, NULL, NULL), *s = h ? json_take(h, "scenario") : NULL;
            if (s && s->type == JSON_OBJECT) sc = s;
            else json_free(s);
            json_free(h);
        }
        free(text);
    }
    fclose(f);
    return sc;
}

/* the value at a dotted path ("bodies.0.radius_m") and the container holding it; NULL if the path is not there */
static JsonValue *path_find(JsonValue *root, const char *path, JsonValue **holder, char *last, size_t lcap) {
    JsonValue *node = root;
    for (const char *p = path; node;) {
        size_t k = strcspn(p, ".");
        if (!k || k >= lcap) return NULL;
        snprintf(last, lcap, "%.*s", (int)k, p);
        JsonValue *up = node;
        if (node->type == JSON_OBJECT) node = json_get(node, last);
        else if (node->type == JSON_ARRAY) {
            size_t i = 0;
            for (const char *c = last; *c; c++) {
                if (*c < '0' || *c > '9' || i > 100000) return NULL;
                i = i * 10 + (size_t)(*c - '0');
            }
            node = json_at(node, i);
        } else return NULL;
        if (!p[k]) return *holder = up, node;
        p += k + 1;
    }
    return NULL;
}

/* why a new value cannot take the old one's place, or NULL: the same kind, and a list of numbers keeps its length */
static const char *kind_refusal(const JsonValue *old, const JsonValue *nv) {
    switch (old->type) {
    case JSON_NUMBER: return nv->type == JSON_NUMBER ? NULL : "it is a number";
    case JSON_STRING: return nv->type == JSON_STRING ? NULL : "it is a text";
    case JSON_BOOL: return nv->type == JSON_BOOL ? NULL : "it is true or false";
    case JSON_ARRAY:
        for (size_t i = 0; i < json_len(old); i++)
            if (json_at(old, i)->type == JSON_ARRAY || json_at(old, i)->type == JSON_OBJECT)
                return "it is a list of groups: change their values one by one (PATH.0.KEY)";
        if (nv->type != JSON_ARRAY || json_len(nv) != json_len(old)) return "it is a list that keeps its length";
        for (size_t i = 0; i < json_len(old); i++)
            if (json_at(nv, i)->type != json_at(old, i)->type) return "its entries keep their kind (numbers stay numbers)";
        return NULL;
    case JSON_OBJECT: return "it is a group of keys: change them one by one (PATH.KEY)";
    default: return "it holds nothing to change here: lab_scenario_get and lab_run set it";
    }
}

/* the scenario's paths, shallow ones first (top-level values, then one level down...), "source" texts left out */
static void path_collect(const JsonValue *v, char *path, size_t plen, int depth, int want, char *out, size_t cap) {
    bool leaf = v->type != JSON_OBJECT && v->type != JSON_ARRAY;
    if (v->type == JSON_ARRAY) {
        leaf = true;
        for (size_t i = 0; i < json_len(v); i++)
            if (json_at(v, i)->type == JSON_ARRAY || json_at(v, i)->type == JSON_OBJECT) leaf = false;
    }
    if (leaf) {
        size_t n = strlen(out);
        if (depth == want && plen && n + plen + 3 < cap) snprintf(out + n, cap - n, "%s%s", n ? ", " : "", path);
        return;
    }
    if (depth >= want) return;
    for (size_t i = 0; i < json_len(v); i++) {
        char seg[64];
        if (v->type == JSON_OBJECT) snprintf(seg, sizeof seg, "%s", json_key_at(v, i));
        else snprintf(seg, sizeof seg, "%zu", i);
        if (v->type == JSON_OBJECT && (!strcmp(seg, "source") || !strcmp(seg, "changed_from") || (!plen && !strcmp(seg, "domain"))))
            continue;
        size_t k = (size_t)snprintf(path + plen, 256 - plen, "%s%s", plen ? "." : "", seg);
        if (plen + k < 255) path_collect(v->type == JSON_OBJECT ? json_value_at(v, i) : json_at(v, i), path, plen + k, depth + 1, want, out, cap);
        path[plen] = 0;
    }
}

static void path_list(const JsonValue *sc, char *out, size_t cap) {
    char path[256] = "";
    out[0] = 0;
    for (int d = 1; d <= 6; d++) path_collect(sc, path, 0, 0, d, out, cap);
}

/* the title notes what was changed: "A flag in a 6 m/s wind (changed: stream.speed_m_s 12; cell_m 0.03)", earlier
 * changes kept and a value changed again shown once */
static void title_note(JsonValue *sc, const JsonValue *set) {
    const char *t = json_get_str(sc, "title", NULL);
    if (!t || json_get(set, "title")) return;
    char base[400], items[24][128];
    int n = 0;
    snprintf(base, sizeof base, "%s", t);
    char *open = strstr(base, " (changed: ");
    size_t bl = strlen(base);
    if (open && bl && base[bl - 1] == ')') {
        base[bl - 1] = 0;
        for (char *it = open + 11; it && *it && n < 24;) {
            char *semi = strstr(it, "; ");
            snprintf(items[n++], sizeof items[0], "%.*s", semi ? (int)(semi - it) : (int)strlen(it), it);
            it = semi ? semi + 2 : NULL;
        }
        *open = 0;
    }
    for (size_t i = 0; i < json_len(set); i++) {
        const char *path = json_key_at(set, i);
        char *val = json_dump(json_value_at(set, i), 0, NULL, NULL);
        int at = n;
        for (int k = 0; k < n; k++) {
            size_t pl = strlen(path);
            if (!strncmp(items[k], path, pl) && items[k][pl] == ' ') at = k;
        }
        if (at < 24) snprintf(items[at], sizeof items[0], "%s %s", path, val ? val : "?");
        if (at == n && n < 24) n++;
        free(val);
    }
    char title[1200];
    size_t w = (size_t)snprintf(title, sizeof title, "%s (changed: ", base);
    for (int k = 0; k < n && w < sizeof title; k++) w += (size_t)snprintf(title + w, sizeof title - w, "%s%s", k ? "; " : "", items[k]);
    if (w < sizeof title) snprintf(title + w, sizeof title - w, ")");
    json_set_string(sc, "title", title);
}

/* the next free name for a change of BASE: BASE_v2, _v3... (BASE's own _vN taken off first) */
static bool change_name(Local *L, const char *base, char *name, size_t cap) {
    char stem[80], p[1400];
    snprintf(stem, sizeof stem, "%s", base);
    size_t n = strlen(stem), d = n;
    while (d > 0 && stem[d - 1] >= '0' && stem[d - 1] <= '9') d--;
    if (d < n && d >= 3 && stem[d - 1] == 'v' && stem[d - 2] == '_') stem[d - 2] = 0;
    if (strlen(stem) > 56) stem[56] = 0;
    for (int k = 2; k < 10000; k++) {
        snprintf(name, cap, "%s_v%d", stem, k);
        snprintf(p, sizeof p, "%s/%s.json", L->runs, name);
        if (file_exists(p)) continue;
        snprintf(p, sizeof p, "%s/%s.lab", L->results, name);
        if (file_exists(p)) continue;
        snprintf(p, sizeof p, "%s/examples/lab/%s.json", L->lab, name);
        if (!file_exists(p)) return true;
    }
    return false;
}

static JsonValue *lab_change(Local *L, const JsonValue *args) {
    const char *base = json_get_str(args, "base", "");
    const JsonValue *set = json_get(args, "set");
    char p[1400], from[1400] = "", name[96], why[2400], keys[1800];
    if (!lab_name_ok(base)) return local_fail("INVALID_ARGUMENT", "base: the name of the result or scenario to change", "the headset's question and lab_scenarios give the names");
    if (!set || set->type != JSON_OBJECT || !json_len(set) || json_len(set) > 24)
        return local_fail("INVALID_ARGUMENT", "set: one to 24 values to change, each by its path: {\"stream.speed_m_s\": 12}", NULL);
    /* the base: what was computed and is shown, else the version made here, else the example */
    JsonValue *sc = NULL;
    snprintf(p, sizeof p, "%s/%s.lab", L->results, base);
    if ((sc = result_scenario(p))) snprintf(from, sizeof from, "%s", p);
    for (int k = 0; !sc && k < 2; k++) {
        if (k == 0) snprintf(p, sizeof p, "%s/%s.json", L->runs, base);
        else snprintf(p, sizeof p, "%s/examples/lab/%s.json", L->lab, base);
        JsonValue *j = file_exists(p) ? json_read_file(p, 16u << 20, NULL) : NULL;
        if (j && j->type == JSON_OBJECT) sc = j, snprintf(from, sizeof from, "%s", p);
        else json_free(j);
    }
    if (!sc) return local_fail("NOT_FOUND", "no result or scenario of that name", "the headset's question and lab_scenarios give the names");
    if (!json_get_str(sc, "domain", NULL)) {
        json_free(sc);
        return local_fail("INVALID_ARGUMENT", "that scenario names no domain", "lab_scenario_get and lab_run");
    }
    /* every value is checked before any is changed: a refusal leaves nothing behind */
    path_list(sc, keys, sizeof keys);
    for (size_t i = 0; i < json_len(set); i++) {
        const char *path = json_key_at(set, i);
        JsonValue *holder = NULL, *old;
        char last[128];
        const char *bad = NULL;
        if (!strcmp(path, "domain")) bad = "the solver is not changed here: lab_scenario_get and lab_run make a scenario of another domain";
        else if (!strncmp(path, "changed_from", 12)) bad = "it is kept by lab_change itself";
        else if (!(old = path_find(sc, path, &holder, last, sizeof last))) {
            snprintf(why, sizeof why, "%s is not in the scenario %s", path, base);
            json_free(sc);
            return local_fail("INVALID_ARGUMENT", why, keys[0] ? keys : NULL);
        } else if (!strcmp(last, "source") && holder->type == JSON_OBJECT) bad = "sources are kept as they are; the source beside a changed value records the change";
        else bad = kind_refusal(old, json_value_at(set, i));
        if (bad) {
            snprintf(why, sizeof why, "%s: %s", path, bad);
            json_free(sc);
            return local_fail("INVALID_ARGUMENT", why, NULL);
        }
    }
    const char *given = json_get_str(args, "name", NULL);
    if (given) {
        snprintf(name, sizeof name, "%s", given);
        snprintf(p, sizeof p, "%s/examples/lab/%s.json", L->lab, name);
        if (!lab_name_ok(name) || file_exists(p)) {
            json_free(sc);
            return local_fail("INVALID_ARGUMENT", "name: a new name (lowercase, digits, _ and -), not one of the examples",
                              "leave it out: the change is saved as BASE_v2, _v3...");
        }
    } else if (!change_name(L, base, name, sizeof name)) {
        json_free(sc);
        return local_fail("IO_ERROR", "no free name for the change", NULL);
    }
    /* the change, the source notes beside it, the title, and where it came from */
    char date[16];
    time_t now = time(NULL);
    strftime(date, sizeof date, "%Y-%m-%d", localtime(&now));
    JsonValue *changed = json_array();
    title_note(sc, set);
    for (size_t i = 0; i < json_len(set); i++) {
        const char *path = json_key_at(set, i);
        JsonValue *holder = NULL, *old = path_find(sc, path, &holder, p, sizeof p), *nv = json_clone(json_value_at(set, i));
        char *o = json_dump(old, 0, NULL, NULL), *n = json_dump(nv, 0, NULL, NULL);
        JsonValue *c = json_object();
        json_set_string(c, "path", path);
        json_set(c, "from", json_clone(old));
        json_set(c, "to", json_clone(nv));
        json_push(changed, c);
        const char *src = holder->type == JSON_OBJECT ? json_get_str(holder, "source", NULL) : NULL;
        if (src && strcmp(p, "title"))
            json_set(holder, "source", json_stringf("%s Changed on request on %s: %s was %s, now %s (what is cited above is for %s).",
                                                    src, date, p, o ? o : "?", n ? n : "?", o ? o : "?"));
        if (holder->type == JSON_OBJECT) json_set(holder, p, nv);
        else { /* an entry of a list */
            size_t at = (size_t)strtoul(p, NULL, 10);
            json_free(holder->u.array.items[at]);
            holder->u.array.items[at] = nv;
        }
        free(o), free(n);
    }
    JsonValue *cf = json_object();
    json_set_string(cf, "base", base);
    json_set(cf, "set", json_clone(set));
    json_set(sc, "changed_from", cf);
    JsonValue *r = lab_start(L, name, sc, json_get_num(args, "wait_seconds", 2));
    json_free(sc);
    JsonValue *v = json_get(r, "value");
    if (v) {
        json_set_string(v, "base", base);
        json_set_string(v, "base_from", from);
        json_set(v, "changed", changed);
    } else json_free(changed);
    return r;
}

/* a question for the window: a request file it shows as a card, then its answer (allow or deny), at most 10 min */
static bool window_ask(Local *L, const char *tool, const JsonValue *input, bool *answered) {
    static int seq;
    char base[1200], req[1300], ans[1300], tmp[1300];
    snprintf(base, sizeof base, "%s/%ld-%d-%d", L->approvals, (long)time(NULL), (int)getpid(), ++seq);
    snprintf(req, sizeof req, "%s.req", base), snprintf(ans, sizeof ans, "%s.ans", base), snprintf(tmp, sizeof tmp, "%s.tmp", base);
    JsonValue *r = json_object();
    json_set_string(r, "tool_name", tool);
    json_set(r, "input", input ? json_clone(input) : json_object());
    size_t n;
    char *text = json_dump(r, 0, &n, NULL);
    json_free(r);
    mkdir(L->approvals, 0700);
    FILE *f = text ? fopen(tmp, "w") : NULL;
    if (f) fwrite(text, 1, n, f), fclose(f);
    free(text);
    bool allow = false;
    *answered = false;
    if (f && rename(tmp, req) == 0) {
        for (int i = 0; i < 3000 && !*answered; i++) { /* 10 minutes */
            char *a = read_text(ans, 16);
            if (a) *answered = true, allow = !strncmp(a, "allow", 5), free(a);
            else usleep(200000);
        }
    }
    unlink(req), unlink(ans), unlink(tmp);
    return allow;
}

/* the setup in the person's words, confirmed in the window before a run (GOALS.md G17 step 6) */
static JsonValue *setup_confirm(Local *L, const JsonValue *args) {
    const char *summary = json_get_str(args, "summary", "");
    if (!summary[0]) return local_fail("INVALID_ARGUMENT", "summary: where the part is held and what loads it, in plain words with units", NULL);
    JsonValue *in = json_object();
    json_set_string(in, "summary", summary);
    bool answered, ok = window_ask(L, "setup_confirm", in, &answered);
    json_free(in);
    JsonValue *v = json_object();
    json_set_bool(v, "confirmed", ok);
    json_set_string(v, "message", ok ? "The person confirmed the setup: run it."
                                  : answered ? "The person says this is not right: ask what to change, change it, and confirm again."
                                             : "No answer came from the window within 10 minutes: do not run; ask again when they are back.");
    return local_ok(v);
}

/* ---- printed-part geometry (docs/cad.md): build/openphysics-cad as a program of its own, its record as the answer ---- */

/* runs argv, its stdout into out (cap bytes); false with a reason when it cannot be run or outlives timeout_s (then
 * *timed_out, when given, is set). The limit is counted in polls of 50 ms, as it always was: at background priority a
 * poll takes longer, so the limit is longer than timeout_s there (a background run's supervisor counts the wall clock).
 * *code, when given, is the program's exit status once it has ended (128 + the signal when a signal ended it); true
 * means only that it ran to its end, whatever its status. */
static bool run_capture_status(char *const argv[], double timeout_s, char *out, size_t cap, char *why, size_t wcap, bool *timed_out,
                               int *code) {
    if (timed_out) *timed_out = false;
    if (code) *code = -1;
    int fd[2];
    if (pipe(fd) != 0) return snprintf(why, wcap, "cannot open a pipe"), false;
    pid_t pid = fork();
    if (pid < 0) return close(fd[0]), close(fd[1]), snprintf(why, wcap, "cannot start %s", argv[0]), false;
    if (pid == 0) {
        int nul = open("/dev/null", O_RDWR);
        dup2(fd[1], 1);
        if (nul >= 0) dup2(nul, 0), dup2(nul, 2);
        for (int k = 3; k < 256; k++) close(k);
        execv(argv[0], argv);
        _exit(127);
    }
    close(fd[1]);
    fcntl(fd[0], F_SETFL, O_NONBLOCK);
    size_t n = 0;
    out[0] = 0;
    int status = 0;
    bool done = false;
    for (double t = 0; t < timeout_s; t += 0.05) {
        ssize_t got;
        while ((got = read(fd[0], out + n, cap - 1 - n)) > 0) n += (size_t)got;
        out[n] = 0;
        if (waitpid(pid, &status, WNOHANG) == pid) {
            done = true;
            while ((got = read(fd[0], out + n, cap - 1 - n)) > 0) n += (size_t)got;
            out[n] = 0;
            break;
        }
        usleep(50000);
    }
    close(fd[0]);
    if (!done) {
        kill(pid, SIGKILL), waitpid(pid, NULL, 0);
        if (timed_out) *timed_out = true;
        return snprintf(why, wcap, "it took longer than %.0f s: give a coarser resolution_mm", timeout_s), false;
    }
    if (code) *code = WIFEXITED(status) ? WEXITSTATUS(status) : WIFSIGNALED(status) ? 128 + WTERMSIG(status) : -1;
    return true;
}

static bool run_capture(char *const argv[], double timeout_s, char *out, size_t cap, char *why, size_t wcap, bool *timed_out) {
    return run_capture_status(argv, timeout_s, out, cap, why, wcap, timed_out, NULL);
}

/* openphysics-cad's record, as this server's answer */
static JsonValue *cad_answer(const char *out, const char *dir, const char *next) {
    const char *line = strrchr(out, '{') ? out : "";
    for (const char *p = out; *p; p++) /* the last line that is a JSON object */
        if ((p == out || p[-1] == '\n') && *p == '{') line = p;
    JsonValue *r = json_parse(line, strlen(line), NULL, NULL);
    if (!r) return local_fail("UNAVAILABLE", "openphysics-cad gave no record", "make build/openphysics-cad in the repository (docs/cad.md)");
    if (!json_get_bool(r, "ok", false)) {
        const JsonValue *e = json_get(r, "error");
        char msg[1200];
        snprintf(msg, sizeof msg, "%s%s%s", json_get_str(e, "feature", NULL) ? "feature " : "", json_get_str(e, "feature", ""),
                 json_get_str(e, "feature", NULL) ? ": " : "");
        snprintf(msg + strlen(msg), sizeof msg - strlen(msg), "%s", json_get_str(e, "message", "refused"));
        JsonValue *f = local_fail("INVALID_ARGUMENT", msg, "change that feature or value and call again");
        json_free(r);
        return f;
    }
    json_remove(r, "ok");
    json_set_string(r, "folder", dir);
    json_set_string(r, "next", next);
    return local_ok(r);
}

/* ---- the long local tools: one program each, run while the call waits, or in the background with wait_seconds ----
 * Each tool writes its request into its folder under the lab results and runs one program whose last JSON line is the
 * record; a finish function turns that output into the tool's answer. Without wait_seconds the call waits for the end
 * (run_capture), as these tools always did. With it the run is started detached (run_supervise, a fresh copy of this
 * program that watches it): the call answers when the run ends within wait_seconds, otherwise {running: true, ...}, and
 * run_status {tool, name} answers later with the same answer the call would have given. The run's files are kept in
 * FOLDER/background/ (run.json, record.log, stderr.log, end.json, answer.json), so a new server finds them by name. */

enum { CAD_PART, CAD_LATTICE, CAD_CHECK };

/* the last line of out that starts with '{', or "" */
static const char *last_object_line(const char *out) {
    const char *line = "";
    for (const char *p = out; *p; p++)
        if ((p == out || p[-1] == '\n') && *p == '{') line = p;
    return line;
}

static JsonValue *finish_nozzle_design(const char *dir, const char *out) {
    char file[1400];
    const char *line = last_object_line(out);
    JsonValue *r = json_parse(line, strlen(line), NULL, NULL);
    if (!r) return local_fail("UNAVAILABLE", "the propulsion program gave no record", "make build/propulsion in the repository");
    if (!json_get_bool(r, "ok", false)) {
        JsonValue *f = local_fail("INVALID_ARGUMENT", json_get_str(json_get(r, "error"), "message", "refused"), "change that value and call again");
        json_free(r);
        return f;
    }
    json_remove(r, "ok");
    snprintf(file, sizeof file, "%s/design.json", dir);
    json_write_file(file, r, JSON_PRETTY);
    json_set_string(r, "folder", dir);
    return local_ok(r);
}

/* nozzle_flow's and nozzle_wall_loads' record (tools/nozzle_flow.py). A contour or a wall table given by name (nozzle_tool
 * wrote its source into the run's folder) is named in the answer; nozzle_flow's answer is kept as record.json when it holds
 * a wall table, for nozzle_wall_loads {flow: NAME} (docs/lab/nozzle-flow.md, "Passing the contour and the wall table by
 * name"). The same function runs whether the call waited or ran in the background. */
static JsonValue *finish_nozzle(const char *tool, const char *dir, const char *out) {
    const char *line = last_object_line(out);
    JsonValue *r = json_parse(line, strlen(line), NULL, NULL);
    if (!r) return local_fail("UNAVAILABLE", "tools/nozzle_flow.py gave no record", "python3 must be on the PATH");
    if (!json_get_bool(r, "ok", false)) {
        JsonValue *f = local_fail("INVALID_ARGUMENT", json_get_str(json_get(r, "error"), "message", "refused"),
                                  "change that value and call again (docs/lab/nozzle-flow.md)");
        json_free(r);
        return f;
    }
    json_remove(r, "ok");
    json_set_string(r, "folder", dir);
    bool flow = !strcmp(tool, "nozzle_flow");
    char p[1500];
    snprintf(p, sizeof p, "%s/%s", dir, flow ? "contour_from.json" : "table_from.json");
    JsonValue *from = json_read_file(p, 1u << 16, NULL);
    if (from) json_set(r, flow ? "contour_from" : "table_from", from);
    if (flow && json_get(r, "wall_pressure_table")) {
        snprintf(p, sizeof p, "%s/record.json", dir);
        json_write_file(p, r, JSON_PRETTY);
    }
    return local_ok(r);
}

/* an outside engine's record (tools/engines/engine.py) */
static JsonValue *finish_engine(const char *dir, const char *out) {
    const char *line = last_object_line(out);
    JsonValue *r = json_parse(line, strlen(line), NULL, NULL);
    if (!r) return local_fail("UNAVAILABLE", "the engine gave no record", "python3 tools/engines/engines.py status");
    if (!json_get_bool(r, "ok", false)) {
        const JsonValue *e = json_get(r, "error");
        JsonValue *f = local_fail(json_get_str(e, "code", "ENGINE_FAILED"), json_get_str(e, "message", "refused"), json_get_str(e, "hint", NULL));
        json_free(r);
        return f;
    }
    json_remove(r, "ok");
    json_set_string(r, "folder", dir);
    return local_ok(r);
}

/* the sweep program's answer, already in the server's envelope (tools/design/sweep.py) */
static JsonValue *finish_sweep(const char *out) {
    const char *line = out;
    for (const char *p = out; *p; p++) /* the last line that is a JSON object */
        if ((p == out || p[-1] == '\n') && *p == '{') line = p;
    JsonValue *r = json_parse(line, strlen(line), NULL, NULL);
    if (!r || r->type != JSON_OBJECT) {
        if (r) json_free(r);
        return local_fail("UNAVAILABLE", "the sweep program gave no record", "python3 tools/design/sweep.py REQUEST --lab REPO --results DIR shows why (docs/design-sweep.md)");
    }
    return r;
}

/* a long tool's output -> its answer: the same function whether the call waited or the run went on in the background */
static JsonValue *run_finish(const char *tool, const char *dir, const char *out) {
    if (!strcmp(tool, "nozzle_design")) return finish_nozzle_design(dir, out);
    if (!strcmp(tool, "cad_part")) {
        JsonValue *a = cad_answer(out, dir, "geometry_import with the STL path and units mm brings it into the project, for a mesh and an analysis");
        char p[1500];
        snprintf(p, sizeof p, "%s/contour_from.json", dir);
        JsonValue *from = json_get(a, "value") ? json_read_file(p, 1u << 20, NULL) : NULL;
        if (from) json_set(json_get(a, "value"), "contour_from", from);
        return a;
    }
    if (!strcmp(tool, "cad_lattice")) return cad_answer(out, dir, "geometry_import with the STL path and units mm brings it into the project, for a mesh and an analysis");
    if (!strcmp(tool, "cad_check")) return cad_answer(out, dir, "change the part where the issues say (cad_part, or cad_lattice with drains), then check it again");
    if (!strcmp(tool, "nozzle_flow") || !strcmp(tool, "nozzle_wall_loads")) return finish_nozzle(tool, dir, out);
    if (!strcmp(tool, "design_sweep")) return finish_sweep(out);
    return finish_engine(dir, out);
}

/* the answer of a run that did not end within its limit (or could not be started), as each tool has always given it */
static JsonValue *run_timeout(const char *tool, const char *why) {
    const char *hint = !strcmp(tool, "nozzle_design") ? "fewer characteristics answer sooner (60 by default)"
                       : !strcmp(tool, "design_sweep") ? "a smaller time_budget_s or max_evaluations; progress.json in the sweep's folder tells how far it got"
                                                       : NULL;
    return local_fail("TIMEOUT", why, hint);
}

/* why a long tool's run was ended at its limit, with the advice that applies to that tool (the same text whether the call
 * waited or the run went on in the background) */
static void timeout_why(const char *tool, double timeout_s, char *why, size_t cap) {
    const char *advice = !strcmp(tool, "cad_lattice")   ? ": give a coarser resolution_mm"
                         : !strcmp(tool, "nozzle_flow") ? ": fewer cells_per_throat_radius or a shorter end_time_s answer sooner"
                                                        : "";
    snprintf(why, cap, "it took longer than %.0f s%s", timeout_s, advice);
}

/* the tools that run in the background with wait_seconds, and the folder of the lab results each keeps its runs in (a run
 * is FOLDER/NAME). Left out: cad_cell (no name, no folder of its own), nozzle_wall_loads (60 s at most, a new folder per
 * call), engines_status (a status), lab_run and lab_change (detached already, lab_run_status follows them), the window's
 * and the headset's tools (they wait on the person), and the engine's operations (their jobs run in the background). */
static const char *const BG_TOOLS[][2] = {
    {"nozzle_flow", "nozzle_flow"}, {"design_sweep", "design"}, {"nozzle_design", "nozzle"}, {"cad_part", "cad"},
    {"cad_lattice", "cad"}, {"cad_check", "cad"}, {"flow_foam", "engines"}, {"struct_aster", "engines"},
    {"lab_moose", "engines"}, {"print_slice", "engines"}, {"cad_freecad", "engines"},
};
enum { NBG = sizeof BG_TOOLS / sizeof BG_TOOLS[0] };
static const char BG_WAIT_SCHEMA[] =
    "{\"type\":\"number\",\"minimum\":0,\"maximum\":600,\"description\":\"answer after at most this many seconds; a run that "
    "goes on is followed with run_status (left out: the call waits for the end)\"}";

static const char *bg_folder_of(const char *tool) {
    for (int i = 0; tool && i < NBG; i++)
        if (!strcmp(BG_TOOLS[i][0], tool)) return BG_TOOLS[i][1];
    return NULL;
}

/* a run's folder: <lab results>/<the tool's folder>/<name>; false for a tool that does not run in the background */
static bool bg_dir(const Local *L, const char *tool, const char *name, char *dir, size_t cap) {
    const char *sub = bg_folder_of(tool);
    if (!sub || !lab_name_ok(name)) return false;
    snprintf(dir, cap, "%s/%s/%s", L->results, sub, name);
    return true;
}

static const char *const BG_FILES[] = {"run.json", "record.log", "stderr.log", "end.json", "answer.json"};

/* an earlier background run's files, removed before a new run of that folder starts, so run_status never answers an old one:
 * the five files and what json_write_file leaves of one when its writer is killed mid-write (NAME.tmpPID); anything else in
 * background/ is left where it is */
static void bg_clear(const char *dir) {
    char p[1500];
    for (size_t i = 0; i < sizeof BG_FILES / sizeof BG_FILES[0]; i++) {
        snprintf(p, sizeof p, "%s/background/%s", dir, BG_FILES[i]);
        unlink(p);
    }
    snprintf(p, sizeof p, "%s/background", dir);
    DIR *d = opendir(p);
    if (d) {
        struct dirent *e;
        while ((e = readdir(d)) != NULL)
            for (size_t i = 0; i < sizeof BG_FILES / sizeof BG_FILES[0]; i++) {
                size_t n = strlen(BG_FILES[i]);
                if (!strncmp(e->d_name, BG_FILES[i], n) && !strncmp(e->d_name + n, ".tmp", 4)) {
                    char q[1800];
                    snprintf(q, sizeof q, "%s/%s", p, e->d_name);
                    unlink(q);
                }
            }
        closedir(d);
    }
    rmdir(p);
}

/* the supervisors this server started, reaped when they end so that none stays a zombie while the session lasts */
static pid_t g_bg_pids[64];

static void bg_reap(void) {
    for (int i = 0; i < 64; i++)
        if (g_bg_pids[i] > 0 && waitpid(g_bg_pids[i], NULL, WNOHANG) == g_bg_pids[i]) g_bg_pids[i] = 0;
}

/* the supervising process of a run is alive: the same pid and the same start time (a pid used again is not it) */
static bool bg_alive(pid_t pid, uint64_t start) {
    bg_reap();
    if (pid <= 0) return false;
    uint64_t now = queue_proc_start(pid); /* 0 for a process that ended, a zombie included */
    return now != 0 && (start == 0 || now == start);
}

static double now_s(void) {
    struct timespec t;
    clock_gettime(CLOCK_REALTIME, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

typedef enum { BG_NONE, BG_RUNNING, BG_DONE, BG_LOST } BgState;

/* the state of the run in dir: none (or another tool's: *other), running, done (answer.json written) or lost (its supervisor
 * ended without an answer); *run is its run.json when there is one (caller frees) */
static BgState bg_peek(const char *dir, const char *tool, JsonValue **run, char *other, size_t ocap) {
    char p[1500];
    *run = NULL;
    if (other) other[0] = 0;
    snprintf(p, sizeof p, "%s/background/run.json", dir);
    JsonValue *r = json_read_file(p, 1u << 16, NULL);
    if (!r) return BG_NONE;
    if (tool && strcmp(json_get_str(r, "tool", ""), tool)) {
        if (other) snprintf(other, ocap, "%s", json_get_str(r, "tool", "?"));
        json_free(r);
        return BG_NONE;
    }
    *run = r;
    snprintf(p, sizeof p, "%s/background/answer.json", dir);
    if (file_exists(p)) return BG_DONE;
    if (bg_alive((pid_t)json_get_num(r, "pid", 0), (uint64_t)json_get_num(r, "process_start", 0))) return BG_RUNNING;
    return file_exists(p) ? BG_DONE : BG_LOST; /* it may have written its answer just now */
}

static bool bg_busy(const char *dir, char *who, size_t cap) {
    JsonValue *run;
    BgState st = bg_peek(dir, NULL, &run, NULL, 0);
    snprintf(who, cap, "%s", json_get_str(run, "tool", "?"));
    json_free(run);
    return st == BG_RUNNING;
}

/* the refusal of a call that would read what the background run in dir (of tool who) has not finished writing */
static JsonValue *bg_reads_fail(const char *what, const char *dir, const char *who) {
    const char *name = strrchr(dir, '/') ? strrchr(dir, '/') + 1 : dir;
    char msg[600], hint[300];
    snprintf(msg, sizeof msg, "%s: the background run of %s named %s is still computing, so its folder holds no finished result yet", what, who, name);
    snprintf(hint, sizeof hint, "run_status {tool: \"%s\", name: \"%s\"} answers when it ends; call again then", who, name);
    return local_fail("BUSY", msg, hint);
}

/* a call's arguments name a file or folder inside the folder of a background run that is still computing: some string,
 * at any depth, is <lab results>/<a long tool's folder>/<name>[/...], with the results folder as given or by its real
 * path (macOS names /var as /private/var). The folder of the run is put into dir and its tool into who. A design_sweep's
 * folder is left out: the sweep's own nested calls work in it (its workspace) while it runs. */
static bool bg_reads_running(const Local *L, const JsonValue *v, int depth, char *dir, size_t cap, char *who, size_t wcap) {
    if (!v || depth > 16) return false;
    if (v->type == JSON_ARRAY) {
        for (size_t i = 0; i < v->u.array.len; i++)
            if (bg_reads_running(L, v->u.array.items[i], depth + 1, dir, cap, who, wcap)) return true;
        return false;
    }
    if (v->type == JSON_OBJECT) {
        for (size_t i = 0; i < v->u.object.len; i++)
            if (bg_reads_running(L, v->u.object.values[i], depth + 1, dir, cap, who, wcap)) return true;
        return false;
    }
    if (v->type != JSON_STRING || !L->results[0]) return false;
    static char real[PATH_MAX];
    if (!real[0] && !realpath(L->results, real)) real[0] = 0; /* the folder may not exist yet: asked again next time */
    const char *s = v->u.string.ptr;
    for (int k = 0; k < 2; k++) {
        const char *root = k ? real : L->results;
        size_t n = strlen(root);
        if (!n || strncmp(s, root, n) || s[n] != '/') continue;
        const char *sub = s + n + 1, *slash = strchr(sub, '/');
        if (!slash || slash == sub || (size_t)(slash - sub) >= 32) continue;
        char folder[32], name[72];
        memcpy(folder, sub, (size_t)(slash - sub));
        folder[slash - sub] = 0;
        bool kept = false;
        for (int i = 0; i < NBG; i++) kept |= !strcmp(BG_TOOLS[i][1], folder);
        if (!kept || !strcmp(folder, "design")) continue;
        const char *nm = slash + 1, *end = strchr(nm, '/');
        size_t nl = end ? (size_t)(end - nm) : strlen(nm);
        if (nl == 0 || nl >= sizeof name) continue;
        memcpy(name, nm, nl);
        name[nl] = 0;
        if (!lab_name_ok(name)) continue;
        snprintf(dir, cap, "%s/%s/%s", L->results, folder, name);
        if (bg_busy(dir, who, wcap)) return true;
    }
    return false;
}

/* waits up to `wait` seconds for the run in dir to end; then its answer (what the tool answers), or its state */
static JsonValue *bg_state(const char *tool, const char *name, const char *dir, double wait) {
    char p[1500], other[64];
    JsonValue *run = NULL;
    double t0 = now_s();
    BgState st;
    for (;;) {
        json_free(run);
        st = bg_peek(dir, tool, &run, other, sizeof other);
        if (st != BG_RUNNING || now_s() - t0 >= wait) break;
        usleep(100000);
    }
    if (st == BG_NONE) {
        char msg[400];
        if (other[0]) {
            snprintf(msg, sizeof msg, "the folder of %s holds a background run of %s, not of %s", name, other, tool);
            char hint[200];
            snprintf(hint, sizeof hint, "run_status {tool: \"%s\", name: \"%s\"} follows it", other, name);
            return local_fail("NOT_FOUND", msg, hint);
        }
        snprintf(msg, sizeof msg, "no background run of %s named %s", tool, name);
        return local_fail("NOT_FOUND", msg, "a run starts in the background when its tool is called with wait_seconds");
    }
    if (st == BG_DONE) {
        json_free(run);
        snprintf(p, sizeof p, "%s/background/answer.json", dir);
        JsonValue *a = json_read_file(p, (size_t)64 << 20, NULL);
        return a ? a : local_fail("INTERNAL_ERROR", "the run's answer.json cannot be read", p);
    }
    if (st == BG_LOST) {
        json_free(run);
        char hint[1600];
        snprintf(hint, sizeof hint, "start it again; %s/background/stderr.log may say why", dir);
        return local_fail("RUN_LOST", "the run ended without an answer: the process that watched it is gone (the machine restarted?)", hint);
    }
    JsonValue *v = json_object();
    json_set_bool(v, "running", true);
    json_set_string(v, "tool", tool);
    json_set_string(v, "name", name);
    json_set_string(v, "folder", dir);
    json_set_string(v, "follow", "run_status with this tool and name (and wait_seconds) answers the tool's own answer when the run ends");
    json_set_string(v, "started_utc", json_get_str(run, "started_utc", ""));
    json_set_number(v, "seconds", round(10 * (now_s() - json_get_num(run, "started_s", now_s()))) / 10);
    json_set_number(v, "limit_s", json_get_num(run, "timeout_s", 0));
    snprintf(p, sizeof p, "%s/background/stderr.log", dir);
    json_set_string(v, "log_path", p);
    char *log = read_text(p, 4u << 20);
    if (log) {
        size_t n = strlen(log);
        json_set_string(v, "log_tail", log + (n > 1500 ? n - 1500 : 0));
        free(log);
    }
    json_free(run);
    return local_ok(v);
}

/* this program's own path, for the supervisor of a background run and the sweep's nested session */
static char g_self[1100];

static bool self_program(char *out, size_t cap) {
    if (queue_self_exe(out, cap)) return true;
    if (g_self[0]) return snprintf(out, cap, "%s", g_self), true;
    return false;
}

/* one run of a long tool, as its tool function prepared it */
typedef struct {
    const char *tool, *name, *dir;
    char *const *argv;  /* the program and its arguments */
    double timeout_s;   /* the run is ended after this, as before */
    size_t cap;         /* the output a waiting call reads (as before) */
} LongRun;

/* starts the run detached under its supervisor; its state after up to `wait` seconds */
static JsonValue *bg_start(const LongRun *r, double wait) {
    char self[1100], tmo[40], p[1500];
    if (!self_program(self, sizeof self))
        return local_fail("UNAVAILABLE", "this server cannot find its own program to watch a background run", "leave wait_seconds out: the call then waits for the end");
    bg_clear(r->dir);
    snprintf(p, sizeof p, "%s/background", r->dir);
    struct stat bst; /* a folder that holds something else of its own is used as it is: its run's files are gone */
    if (mkdir(p, 0755) != 0 && !(errno == EEXIST && stat(p, &bst) == 0 && S_ISDIR(bst.st_mode)))
        return local_fail("IO_ERROR", "cannot make the run's background folder in the lab folder", p);
    snprintf(tmo, sizeof tmo, "%.17g", r->timeout_s);
    char *sv[32];
    int k = 0;
    sv[k++] = self, sv[k++] = "--run-supervise", sv[k++] = (char *)r->tool, sv[k++] = (char *)r->dir, sv[k++] = tmo, sv[k++] = "--";
    for (int i = 0; r->argv[i] && k < 31; i++) sv[k++] = r->argv[i];
    sv[k] = NULL;
    double started = now_s();
    pid_t pid = spawn_detached(sv, NULL);
    if (pid < 0) return run_timeout(r->tool, "cannot start the run");
    bg_reap();
    for (int i = 0; i < 64; i++)
        if (g_bg_pids[i] <= 0) {
            g_bg_pids[i] = pid;
            break;
        }
    char utc[32];
    time_t now = time(NULL);
    strftime(utc, sizeof utc, "%Y-%m-%dT%H:%M:%SZ", gmtime(&now));
    JsonValue *run = json_object();
    json_set_string(run, "tool", r->tool);
    json_set_string(run, "name", r->name);
    json_set_int(run, "pid", (long long)pid);
    json_set_number(run, "process_start", (double)queue_proc_start(pid));
    json_set_string(run, "started_utc", utc);
    json_set_number(run, "started_s", started);
    json_set_number(run, "timeout_s", r->timeout_s);
    snprintf(p, sizeof p, "%s/background/run.json", r->dir);
    bool ok = json_write_file(p, run, JSON_PRETTY);
    json_free(run);
    if (!ok) {
        kill(pid, SIGKILL);
        return local_fail("IO_ERROR", "cannot write the run's run.json in the lab folder", p);
    }
    return bg_state(r->tool, r->name, r->dir, wait);
}

/* a long tool's run: waits for the end (wait < 0, the tools' behaviour without wait_seconds) or starts it in the background */
static JsonValue *long_run(const LongRun *r, double wait) {
    if (wait >= 0) return bg_start(r, wait > 600 ? 600 : wait);
    bg_clear(r->dir);
    char *out = malloc(r->cap), why[300];
    if (!out) return local_fail("INTERNAL_ERROR", "out of memory", NULL);
    bool late = false;
    bool ran = run_capture(r->argv, r->timeout_s, out, r->cap, why, sizeof why, &late);
    if (late) timeout_why(r->tool, r->timeout_s, why, sizeof why);
    JsonValue *a = ran ? run_finish(r->tool, r->dir, out) : run_timeout(r->tool, why);
    free(out);
    return a;
}

/* openphysics-mcp --run-supervise TOOL DIR TIMEOUT_S -- PROGRAM ARGS...: a background run's watcher, started detached by
 * bg_start as a fresh program (no threads of the server's engine are inherited). It runs PROGRAM in a process group of its
 * own with stdout into DIR/background/record.log and stderr into stderr.log, ends the group after TIMEOUT_S, and writes
 * end.json, then answer.json: what the tool answers for that output (run_finish), the same as when the call waits. */
static int run_supervise(int argc, char **argv) {
    if (argc < 7 || strcmp(argv[5], "--")) {
        fprintf(stderr, "usage: openphysics-mcp --run-supervise TOOL DIR TIMEOUT_S -- PROGRAM ARGS...\n");
        return 2;
    }
    const char *tool = argv[2], *dir = argv[3];
    double timeout_s = strtod(argv[4], NULL);
    char log[1500], err[1500], p[1500];
    snprintf(log, sizeof log, "%s/background/record.log", dir);
    snprintf(err, sizeof err, "%s/background/stderr.log", dir);
    double t0 = now_s();
    pid_t pid = fork();
    if (pid == 0) {
        setpgid(0, 0);
        int fd = open(log, O_WRONLY | O_CREAT | O_TRUNC, 0644), fe = open(err, O_WRONLY | O_CREAT | O_TRUNC, 0644), nul = open("/dev/null", O_RDONLY);
        if (fd >= 0) dup2(fd, 1);
        if (fe >= 0) dup2(fe, 2);
        if (nul >= 0) dup2(nul, 0);
        for (int k = 3; k < 256; k++) close(k);
        execv(argv[6], argv + 6);
        _exit(127);
    }
    int status = 0;
    bool done = false;
    for (;;) { /* the limit on the wall clock, which run_status reports as limit_s (a poll takes longer at background priority) */
        if (pid > 0 && waitpid(pid, &status, WNOHANG) == pid) {
            done = true;
            break;
        }
        if (pid <= 0 || now_s() - t0 >= timeout_s) break;
        usleep(50000);
    }
    if (pid > 0 && !done) kill(-pid, SIGKILL), kill(pid, SIGKILL), waitpid(pid, &status, 0);
    JsonValue *answer;
    char why[300];
    if (pid < 0) snprintf(why, sizeof why, "cannot start %s", argv[6]), answer = run_timeout(tool, why);
    else if (!done) timeout_why(tool, timeout_s, why, sizeof why), answer = run_timeout(tool, why);
    else {
        struct stat st;
        char *out = stat(log, &st) == 0 ? read_text(log, (size_t)st.st_size) : NULL;
        answer = run_finish(tool, dir, out ? out : "");
        free(out);
    }
    JsonValue *end = json_object();
    json_set_bool(end, "timed_out", pid > 0 && !done);
    if (done) json_set_int(end, "exit_code", WIFEXITED(status) ? WEXITSTATUS(status) : -1);
    if (done && WIFSIGNALED(status)) json_set_int(end, "signal", WTERMSIG(status));
    json_set_number(end, "seconds", round(1000 * (now_s() - t0)) / 1000);
    snprintf(p, sizeof p, "%s/background/end.json", dir);
    json_write_file(p, end, JSON_PRETTY);
    json_free(end);
    snprintf(p, sizeof p, "%s/background/answer.json", dir); /* written last and whole: its presence means the run ended */
    bool ok = json_write_file(p, answer, 0);
    json_free(answer);
    return ok ? 0 : 1;
}

/* ---- the nozzle chain by name (docs/lab/nozzle-flow.md, "Passing the contour and the wall table by name") ----
 * nozzle_flow {design: NAME}, nozzle_wall_loads {flow: NAME} and cad_part's contour_from {nozzle_design: NAME} read the
 * file the earlier tool keeps and write its values into the request they run, so that the run is the literal call's; the
 * answer names the file and its SHA-256. */

static int cmp_name(const void *a, const void *b) { return strcmp(*(char *const *)a, *(char *const *)b); }

/* the runs of folder that hold file, for a refusal: "a, b, c" (at most 20), or "none" */
static void names_with(const char *folder, const char *file, char *out, size_t cap) {
    DIR *d = opendir(folder);
    char *names[256];
    int n = 0;
    struct dirent *e;
    while (d && (e = readdir(d)) != NULL && n < 256) {
        char p[1700];
        if (!lab_name_ok(e->d_name)) continue;
        snprintf(p, sizeof p, "%s/%s/%s", folder, e->d_name, file);
        if (access(p, R_OK) == 0) names[n++] = strdup(e->d_name);
    }
    if (d) closedir(d);
    qsort(names, (size_t)n, sizeof names[0], cmp_name);
    out[0] = 0;
    for (int i = 0; i < n; i++) {
        size_t k = strlen(out);
        if (i < 20 && names[i]) snprintf(out + k, cap - k, "%s%s", i ? ", " : "", names[i]);
        free(names[i]);
    }
    if (!n) snprintf(out, cap, "none");
    else if (n > 20) snprintf(out + strlen(out), cap - strlen(out), " and %d more", n - 20);
}

/* <lab results>/<sub>/<name>/<file> as JSON, and {key: name, path, sha256} in *from; else NULL and the refusal in *fail:
 * BUSY while that run still computes in the background, NOT_FOUND naming the runs that have the file */
static JsonValue *read_ref(Local *L, const char *what, const char *sub, const JsonValue *namev, const char *file, JsonValue **from,
                           JsonValue **fail) {
    char dir[1300], p[1500], who[64], msg[1600], names[1000], hint[1200], sha[65];
    *from = *fail = NULL;
    const char *name = json_str(namev);
    if (!name || !lab_name_ok(name)) {
        snprintf(msg, sizeof msg, "%s: the name a run was given (lowercase letters, digits, _ and -, up to 64)", what);
        *fail = local_fail("INVALID_ARGUMENT", msg, NULL);
        return NULL;
    }
    snprintf(dir, sizeof dir, "%s/%s/%s", L->results, sub, name);
    if (bg_busy(dir, who, sizeof who)) {
        *fail = bg_reads_fail(what, dir, who);
        return NULL;
    }
    snprintf(p, sizeof p, "%s/%s", dir, file);
    JsonValue *j = json_read_file(p, (size_t)64 << 20, NULL);
    uint64_t size = 0;
    if (!j || !sha256_file(p, sha, &size)) {
        json_free(j);
        snprintf(dir, sizeof dir, "%s/%s", L->results, sub);
        names_with(dir, file, names, sizeof names);
        snprintf(msg, sizeof msg, "%s: no %s for %s in %s", what, file, name, dir);
        snprintf(hint, sizeof hint, "the names that have one: %s", names);
        *fail = local_fail("NOT_FOUND", msg, hint);
        return NULL;
    }
    *from = json_object();
    json_set_string(*from, what, name);
    json_set_string(*from, "path", p);
    json_set_string(*from, "sha256", sha);
    return j;
}

/* writes a reference's source into the run's folder for the answer (or removes an earlier one) */
static void put_source(const char *dir, const char *file, const JsonValue *from) {
    char p[1500];
    snprintf(p, sizeof p, "%s/%s", dir, file);
    if (from) json_write_file(p, from, JSON_PRETTY);
    else unlink(p);
}

/* cad_part: each revolve_profile_shell feature with contour_from {nozzle_design: NAME} gets the contour_mm of that design's
 * ready feature in its place, and its contour_curve and start_tangent where the feature gives none; *sources lists them */
static JsonValue *resolve_contour_from(Local *L, JsonValue *model, JsonValue **sources) {
    JsonValue *feats = json_get(model, "features");
    *sources = NULL;
    for (size_t i = 0; feats && feats->type == JSON_ARRAY && i < json_len(feats); i++) {
        JsonValue *f = json_at(feats, i), *cf = json_get(f, "contour_from");
        if (!cf) continue;
        char msg[600], id[128];
        snprintf(id, sizeof id, "%s", json_get_str(f, "id", "?")); /* f is replaced below */
        if (json_get(f, "contour_mm")) {
            snprintf(msg, sizeof msg, "feature %s: give contour_from or contour_mm, not both", id);
            json_free(*sources), *sources = NULL;
            return local_fail("INVALID_ARGUMENT", msg, NULL);
        }
        if (strcmp(json_get_str(f, "op", ""), "revolve_profile_shell") || cf->type != JSON_OBJECT || json_len(cf) != 1 ||
            !json_get(cf, "nozzle_design")) {
            snprintf(msg, sizeof msg, "feature %s: contour_from is {\"nozzle_design\": NAME} in a revolve_profile_shell feature", id);
            json_free(*sources), *sources = NULL;
            return local_fail("INVALID_ARGUMENT", msg, NULL);
        }
        JsonValue *from = NULL, *fail = NULL;
        JsonValue *d = read_ref(L, "nozzle_design", "nozzle", json_get(cf, "nozzle_design"), "design.json", &from, &fail);
        const JsonValue *rf = json_get(d, "revolve_profile_shell");
        if (d && !json_get(rf, "contour_mm")) {
            json_free(from), from = NULL;
            snprintf(msg, sizeof msg, "feature %s: the design %s holds no revolve_profile_shell contour", id, json_get_str(cf, "nozzle_design", ""));
            fail = local_fail("NOT_FOUND", msg, "nozzle_design makes it");
        }
        if (fail) {
            json_free(d), json_free(*sources), *sources = NULL;
            return fail;
        }
        /* the feature again, key by key, with the contour where contour_from stood: the model is the one with the ready
         * feature copied in */
        JsonValue *nf = json_object();
        for (size_t k = 0; k < json_len(f); k++) {
            const char *key = json_key_at(f, k);
            if (strcmp(key, "contour_from")) {
                json_set(nf, key, json_clone(json_value_at(f, k)));
                continue;
            }
            json_set(nf, "contour_mm", json_clone(json_get(rf, "contour_mm")));
            if (!json_get(f, "contour_curve") && json_get(rf, "contour_curve")) json_set(nf, "contour_curve", json_clone(json_get(rf, "contour_curve")));
            if (!json_get(f, "start_tangent") && json_get(rf, "start_tangent")) json_set(nf, "start_tangent", json_clone(json_get(rf, "start_tangent")));
        }
        json_free(d);
        json_free(feats->u.array.items[i]);
        feats->u.array.items[i] = nf;
        if (!*sources) *sources = json_array();
        JsonValue *s = json_object();
        json_set_string(s, "feature", id);
        for (size_t k = 0; k < json_len(from); k++) json_set(s, json_key_at(from, k), json_clone(json_value_at(from, k)));
        json_free(from);
        json_push(*sources, s);
    }
    return NULL;
}

/* ---- the first design of a nozzle (docs/lab/nozzle-design.md): build/propulsion design, its record as the answer ---- */
static JsonValue *nozzle_design(Local *L, const JsonValue *args, double wait) {
    const char *name = json_get_str(args, "name", "");
    char dir[1300], file[1400], tool[1100];
    if (!lab_name_ok(name)) return local_fail("INVALID_ARGUMENT", "name: lowercase letters, digits, _ and - (up to 64)", NULL);
    snprintf(tool, sizeof tool, "%s/build/propulsion", L->lab);
    if (access(tool, X_OK) != 0) return local_fail("UNAVAILABLE", "the propulsion program is not built", "make build/propulsion in the repository");
    snprintf(dir, sizeof dir, "%s/nozzle", L->results);
    mkdir(L->results, 0755), mkdir(dir, 0755);
    snprintf(dir, sizeof dir, "%s/nozzle/%s", L->results, name);
    mkdir(dir, 0755);
    JsonValue *req = json_clone(args);
    json_remove(req, "name");
    snprintf(file, sizeof file, "%s/request.json", dir);
    bool wrote = json_write_file(file, req, JSON_PRETTY);
    json_free(req);
    if (!wrote) return local_fail("IO_ERROR", "cannot write into the lab folder", NULL);
    char *argv[] = {tool, "design", file, NULL};
    /* a bell's time grows about as the cube of its characteristics: 60 (the default) about 6 s on the node, 120 about
     * 22 s there and 55 s on the Mac; above 120 the call may take minutes */
    int nchar = (int)json_get_num(json_get(args, "contour"), "characteristics", 60);
    LongRun r = {"nozzle_design", name, dir, argv, nchar > 120 ? 900 : 300, 1u << 18};
    return long_run(&r, wait);
}

/* one lattice cell homogenised by openphysics-cad cell: its record as the answer */
static JsonValue *cad_cell(Local *L, const JsonValue *args) {
    char dir[1300], file[1400], tool[1100], out[1u << 16], why[300];
    static int serial;
    snprintf(tool, sizeof tool, "%s/build/openphysics-cad", L->lab);
    if (access(tool, X_OK) != 0) return local_fail("UNAVAILABLE", "openphysics-cad is not built", "make cad && make build/openphysics-cad in the repository (docs/cad.md)");
    snprintf(dir, sizeof dir, "%s/cad", L->results);
    mkdir(L->results, 0755), mkdir(dir, 0755);
    snprintf(file, sizeof file, "%s/cell-request-%d-%d.json", dir, (int)getpid(), ++serial);
    if (!json_write_file(file, args, JSON_PRETTY)) return local_fail("IO_ERROR", "cannot write into the lab folder", NULL);
    char *argv[] = {tool, "cell", file, NULL};
    bool ran = run_capture(argv, 900, out, sizeof out, why, sizeof why, NULL);
    unlink(file);
    if (!ran) return local_fail("TIMEOUT", why, "fewer voxels answer sooner");
    return cad_answer(out, dir, "cad_lattice makes a part's core of this cell; the moduli are the infinite lattice's");
}

static JsonValue *cad_run(Local *L, const JsonValue *args, int tool_kind, double wait) {
    bool lattice = tool_kind != CAD_PART;
    const char *name = json_get_str(args, "name", "");
    char dir[1300], file[1400], tool[1100], p[1400];
    if (!lab_name_ok(name)) return local_fail("INVALID_ARGUMENT", "name: lowercase letters, digits, _ and - (up to 64)", NULL);
    snprintf(tool, sizeof tool, "%s/build/openphysics-cad", L->lab);
    if (access(tool, X_OK) != 0) return local_fail("UNAVAILABLE", "openphysics-cad is not built", "make cad && make build/openphysics-cad in the repository (docs/cad.md)");
    if (lattice && lab_name_ok(json_get_str(args, "part", ""))) { /* a part by its name, still being made in the background */
        char who[64];
        snprintf(p, sizeof p, "%s/cad/%s", L->results, json_get_str(args, "part", ""));
        if (bg_busy(p, who, sizeof who)) return bg_reads_fail("part", p, who);
    }
    JsonValue *req = NULL, *sources = NULL;
    if (!lattice) { /* a contour by name first: a refusal makes no folder */
        const JsonValue *model = json_get(args, "model");
        if (!model || model->type != JSON_OBJECT) return local_fail("INVALID_ARGUMENT", "model: {\"features\": [...]}", NULL);
        req = json_clone(model);
        JsonValue *fail = resolve_contour_from(L, req, &sources);
        if (fail) {
            json_free(req);
            return fail;
        }
    }
    snprintf(dir, sizeof dir, "%s/cad", L->results);
    mkdir(L->results, 0755), mkdir(dir, 0755);
    snprintf(dir, sizeof dir, "%s/cad/%s", L->results, name);
    mkdir(dir, 0755);
    if (!lattice) {
        put_source(dir, "contour_from.json", sources);
        json_free(sources);
        snprintf(file, sizeof file, "%s/model.json", dir);
    } else {
        req = json_clone(args);
        json_remove(req, "name");
        const char *part = json_get_str(args, "part", "");
        /* a part by its name: a lattice made by cad_lattice (checked as it would print), or a part made by cad_part */
        snprintf(p, sizeof p, "%s/cad/%s/infilled.stl", L->results, part);
        if (tool_kind != CAD_CHECK || !lab_name_ok(part) || access(p, R_OK) != 0) snprintf(p, sizeof p, "%s/cad/%s/part.step", L->results, part);
        if (lab_name_ok(part) && access(p, R_OK) == 0) json_set_string(req, "part", p);
        snprintf(file, sizeof file, "%s/request.json", dir);
    }
    bool wrote = json_write_file(file, req, JSON_PRETTY);
    json_free(req);
    if (!wrote) return local_fail("IO_ERROR", "cannot write into the lab folder", NULL);
    char defl[32];
    snprintf(defl, sizeof defl, "%g", json_get_num(args, "deflection_mm", 0.01));
    char *argv_part[] = {tool, "part", file, dir, "--deflection-mm", defl, NULL};
    char *argv_lat[] = {tool, tool_kind == CAD_CHECK ? "check" : "lattice", file, dir, NULL};
    LongRun r = {tool_kind == CAD_PART ? "cad_part" : tool_kind == CAD_LATTICE ? "cad_lattice" : "cad_check", name, dir,
                 lattice ? argv_lat : argv_part, tool_kind == CAD_LATTICE ? 900 : tool_kind == CAD_CHECK ? 600 : 120, 1u << 16};
    return long_run(&r, wait);
}

/* nozzle_flow and nozzle_wall_loads: the request written into the lab folder, tools/nozzle_flow.py run on it, its last
 * JSON line the answer (docs/lab/nozzle-flow.md) */
static JsonValue *nozzle_tool(Local *L, const JsonValue *args, bool loads, double wait) {
    char dir[1300], file[1400], script[1100];
    const char *name = loads ? "loads" : json_get_str(args, "name", "");
    if (!loads && !lab_name_ok(name)) return local_fail("INVALID_ARGUMENT", "name: lowercase letters, digits, _ and - (up to 64)", NULL);
    snprintf(script, sizeof script, "%s/tools/nozzle_flow.py", L->lab);
    if (access(script, R_OK) != 0) return local_fail("UNAVAILABLE", "tools/nozzle_flow.py is not in the lab's repository", NULL);
    /* a contour (design: NAME) or a wall table (flow: NAME) by name, resolved before any folder is made, so that the
     * request written is the literal call's; apply is the server's (local_call), not the script's */
    const char *lit = loads ? "wall_pressure_table" : "contour_mm", *ref = loads ? "flow" : "design";
    char msg[400];
    if (json_get(args, lit) && json_get(args, ref)) {
        snprintf(msg, sizeof msg, "give %s or %s, not both", lit, ref);
        return local_fail("INVALID_ARGUMENT", msg, NULL);
    }
    if (!json_get(args, lit) && !json_get(args, ref)) {
        snprintf(msg, sizeof msg, loads ? "wall_pressure_table: [[x_mm, p_Pa], ...], or flow: the name of a nozzle_flow run"
                                        : "contour_mm: [[axial, radius], ...] of the inner wall, or design: the name of a nozzle_design run");
        return local_fail("INVALID_ARGUMENT", msg, NULL);
    }
    JsonValue *req = json_clone(args), *from = NULL;
    json_remove(req, "apply");
    if (json_get(args, ref)) {
        JsonValue *fail = NULL;
        JsonValue *src = read_ref(L, ref, loads ? "nozzle_flow" : "nozzle", json_get(args, ref), loads ? "record.json" : "design.json", &from, &fail);
        const JsonValue *val = loads ? json_get(src, "wall_pressure_table") : json_get(json_get(src, "contour"), "points_mm");
        if (src && !val) {
            json_free(from), from = NULL;
            snprintf(msg, sizeof msg, "%s %s: its file holds no %s", ref, json_get_str(args, ref, ""), loads ? "wall_pressure_table" : "contour.points_mm");
            fail = local_fail("NOT_FOUND", msg, NULL);
        }
        if (fail) {
            json_free(src), json_free(req);
            return fail;
        }
        json_remove(req, ref);
        json_set(req, lit, json_clone(val));
        json_free(src);
    }
    /* a flow under results/nozzle_flow/<name> (nozzle_design keeps results/nozzle/<name>, so a design and its flow may
     * share a name); each wall-loads call in a folder of its own under results/nozzle_wall_loads/, so that no call
     * overwrites another's request.json */
    snprintf(dir, sizeof dir, "%s/%s", L->results, loads ? "nozzle_wall_loads" : "nozzle_flow");
    mkdir(L->results, 0755), mkdir(dir, 0755);
    if (!loads) {
        snprintf(dir, sizeof dir, "%s/nozzle_flow/%s", L->results, name);
        mkdir(dir, 0755);
    } else {
        static unsigned serial;
        char stamp[32];
        time_t now = time(NULL);
        strftime(stamp, sizeof stamp, "%Y%m%dT%H%M%S", gmtime(&now));
        for (int k = 0;; k++) {
            snprintf(dir, sizeof dir, "%s/nozzle_wall_loads/%s-%d-%u", L->results, stamp, (int)getpid(), ++serial);
            if (mkdir(dir, 0755) == 0) break;
            if (k > 1000) {
                json_free(req), json_free(from);
                return local_fail("IO_ERROR", "cannot make a folder for the wall loads in the lab folder", NULL);
            }
        }
    }
    if (!loads) { /* the record of an earlier run of this name never outlives the run that replaces it */
        char rec[1500];
        snprintf(rec, sizeof rec, "%s/record.json", dir);
        unlink(rec);
    }
    put_source(dir, loads ? "table_from.json" : "contour_from.json", from);
    json_free(from);
    snprintf(file, sizeof file, "%s/request.json", dir);
    bool wrote = json_write_file(file, req, JSON_PRETTY);
    json_free(req);
    if (!wrote) return local_fail("IO_ERROR", "cannot write into the lab folder", NULL);
    char *argv[] = {"/usr/bin/env", "python3", script, loads ? "loads" : "flow", file, dir, NULL};
    LongRun r = {loads ? "nozzle_wall_loads" : "nozzle_flow", name, dir, argv, loads ? 60 : 600, 1u << 18};
    return long_run(&r, loads ? -1 : wait);
}

/* ---- the outside engines (GOALS.md G26, docs/engines.md): tools/engines/engine.py, its record as the answer ---- */
static JsonValue *engine_tool(Local *L, const char *tool, const JsonValue *args, double timeout_s, double wait) {
    const char *name = json_get_str(args, "name", tool);
    char dir[1300], file[1400], script[1100];
    if (!lab_name_ok(name)) return local_fail("INVALID_ARGUMENT", "name: lowercase letters, digits, _ and - (up to 64)", NULL);
    snprintf(script, sizeof script, "%s/tools/engines/engine.py", L->lab);
    if (access(script, R_OK) != 0) return local_fail("UNAVAILABLE", "tools/engines/engine.py is not in the repository", NULL);
    snprintf(dir, sizeof dir, "%s/engines", L->results);
    mkdir(L->results, 0755), mkdir(dir, 0755);
    snprintf(dir, sizeof dir, "%s/engines/%s", L->results, name);
    mkdir(dir, 0755);
    snprintf(file, sizeof file, "%s/request.json", dir);
    if (!json_write_file(file, args, JSON_PRETTY)) return local_fail("IO_ERROR", "cannot write into the lab folder", NULL);
    char *argv[] = {"/usr/bin/env", "python3", script, (char *)tool, file, dir, NULL};
    LongRun r = {tool, name, dir, argv, timeout_s, 1u << 18};
    return long_run(&r, wait);
}

/* design_sweep (docs/design-sweep.md): tools/design/sweep.py as a program of its own. It calls this server's tools
 * (the CAD ones are local tools that the engine cannot call) through a nested stdio session of this same binary. */
static JsonValue *design_sweep(Local *L, const JsonValue *args, double wait) {
    char dir[1300], file[1400], script[1200];
    const char *name = json_get_str(args, "name", "");
    if (!lab_name_ok(name)) return local_fail("INVALID_ARGUMENT", "name: lowercase letters, digits, _ and - (up to 64)", NULL);
    snprintf(script, sizeof script, "%s/tools/design/sweep.py", L->lab);
    if (access(script, R_OK) != 0) return local_fail("UNAVAILABLE", "tools/design/sweep.py is not in the repository", "docs/design-sweep.md");
    snprintf(dir, sizeof dir, "%s/design", L->results);
    mkdir(L->results, 0755), mkdir(dir, 0755);
    snprintf(dir, sizeof dir, "%s/design/%s", L->results, name);
    mkdir(dir, 0755);
    snprintf(file, sizeof file, "%s/request.json", dir);
    if (!json_write_file(file, args, JSON_PRETTY)) return local_fail("IO_ERROR", "cannot write into the lab folder", NULL);
    double budget = json_get_num(args, "time_budget_s", 600);
    budget = budget < 1 ? 1 : budget > 7200 ? 7200 : budget;
    char self[1100];
    snprintf(self, sizeof self, "%s", g_self[0] ? g_self : "");
    if (!self[0]) snprintf(self, sizeof self, "%s/openphysics-mcp", L->lab);
    char *argv[] = {"/usr/bin/env", "python3", script, file, "--mcp", self, "--lab", L->lab, "--results", L->results, "--out", dir, NULL};
    /* the time budget, the evaluation in flight (step_timeout_s) and a margin */
    double step = json_get_num(args, "step_timeout_s", 300);
    LongRun r = {"design_sweep", name, dir, argv, budget + (step < 1 ? 1 : step > 3600 ? 3600 : step) + 120, 1u << 21};
    return long_run(&r, wait);
}

/* Claude Code's permission prompt: a request file for the window, then its answer (Allow or Deny), at most 10 min */
static JsonValue *approve(Local *L, const JsonValue *args) {
    const JsonValue *input = json_get(args, "input");
    bool answered, allow = window_ask(L, json_get_str(args, "tool_name", "?"), input, &answered);
    size_t n;
    char *text;
    JsonValue *d = json_object();
    if (allow) {
        json_set_string(d, "behavior", "allow");
        json_set(d, "updatedInput", input ? json_clone(input) : json_object());
    } else {
        json_set_string(d, "behavior", "deny");
        json_set_string(d, "message", answered ? "The user declined this in the app." : "No answer came from the app's window.");
    }
    text = json_dump(d, 0, &n, NULL);
    json_free(d);
    JsonValue *o = json_object();
    json_set_bool(o, "ok", true);
    json_set_string(o, "raw_text", text ? text : "{\"behavior\":\"deny\",\"message\":\"internal error\"}");
    free(text);
    return o;
}

/* ---- the headset (docs/xr.md): what the person sees in the Meta Quest, changed and marked by the agent ----
 * While the headset link's bridge runs it keeps a folder (src/core/xrlink.h): the app writes state.json there and runs
 * the view commands it finds (cmd-*.txt) when xrlink_command_allowed allows them, as this program checks first; the
 * bridge writes page.json (the page seen, the person's pins) and serves marks.json to the page, which draws each mark
 * as a labelled pin. */
static bool headset_dir(char *dir, size_t cap, JsonValue **fail) {
    struct stat st;
    if (!xrlink_dir(dir, cap) || stat(dir, &st) != 0 || !S_ISDIR(st.st_mode)) {
        *fail = local_fail("UNAVAILABLE", "the headset link is not running",
                           "the person starts it on the Mac with python3 tools/xr/xr_bridge.py (docs/xr.md)");
        return false;
    }
    return true;
}

static double file_age(const char *path) {
    struct stat st;
    return stat(path, &st) == 0 ? difftime(time(NULL), st.st_mtime) : -1;
}

static JsonValue *headset_status(void) {
    char dir[1024], p[1100];
    JsonValue *fail;
    if (!headset_dir(dir, sizeof dir, &fail)) return fail;
    snprintf(p, sizeof p, "%s/state.json", dir);
    JsonValue *st = json_read_file(p, 1 << 20, NULL), *out = json_object();
    double age = file_age(p);
    json_set_bool(out, "app_running", st && age >= 0 && age <= 6);
    if (st) { /* what is shown, without the AI's own conversation */
        json_remove(st, "agent");
        json_set(out, "shown", st);
    }
    snprintf(p, sizeof p, "%s/page.json", dir);
    JsonValue *page = json_read_file(p, 1 << 20, NULL);
    double seen = json_get_num(page, "seen", 0);
    json_set_bool(out, "headset_connected", seen > 0 && difftime(time(NULL), (time_t)seen) <= 5);
    json_set(out, "pins", page && json_get(page, "pins") ? json_clone(json_get(page, "pins")) : json_array());
    json_free(page);
    snprintf(p, sizeof p, "%s/marks.json", dir);
    JsonValue *marks = json_read_file(p, 1 << 20, NULL);
    json_set(out, "marks", marks && json_get(marks, "marks") ? json_clone(json_get(marks, "marks")) : json_array());
    json_free(marks);
    snprintf(p, sizeof p, "%s/health.json", dir); /* how the page runs: frame rate, the session, errors (fresh only) */
    JsonValue *health = json_read_file(p, 1 << 16, NULL);
    double hage = file_age(p);
    if (health && hage >= 0 && hage <= 15) json_set(out, "headset", health);
    else json_free(health);
    return local_ok(out);
}

static bool write_whole(const char *dir, const char *name, const char *text) { /* written whole before it appears */
    char tmp[1200], path[1200];
    snprintf(tmp, sizeof tmp, "%s/tmp-mcp-%d-%s", dir, (int)getpid(), name), snprintf(path, sizeof path, "%s/%s", dir, name);
    FILE *f = fopen(tmp, "w");
    if (!f) return false;
    bool ok = fputs(text, f) >= 0;
    ok = (fclose(f) == 0) && ok;
    if (ok && rename(tmp, path) == 0) return true;
    unlink(tmp);
    return false;
}

static JsonValue *headset_view(const JsonValue *args) {
    char dir[1024];
    JsonValue *fail;
    if (!headset_dir(dir, sizeof dir, &fail)) return fail;
    const JsonValue *cmds = json_get(args, "commands");
    if (!cmds || cmds->type != JSON_ARRAY || json_len(cmds) < 1 || json_len(cmds) > 12)
        return local_fail("INVALID_ARGUMENT", "commands: 1 to 12 view commands", "see this tool's description");
    JsonValue *out = json_object(), *sent = json_set_array(out, "sent"), *refused = json_set_array(out, "refused");
    struct timespec t;
    clock_gettime(CLOCK_REALTIME, &t);
    long long ns = (long long)t.tv_sec * 1000000000LL + t.tv_nsec;
    char names[12][64];
    int nn = 0;
    for (size_t i = 0; i < json_len(cmds); i++) {
        const char *c = json_str(json_at(cmds, i));
        char line[200];
        if (!c || !xrlink_command_allowed(c)) {
            json_push(refused, json_string(c ? c : "(not a text)"));
            continue;
        }
        snprintf(names[nn], sizeof names[nn], "cmd-%lld.txt", ns + (long long)i); /* the app takes them oldest first */
        snprintf(line, sizeof line, "%s\n", c);
        bool ok = write_whole(dir, names[nn], line);
        json_push(ok ? sent : refused, json_string(c));
        nn += ok;
    }
    bool taken = nn == 0;
    for (int k = 0; k < 40 && !taken; k++) { /* the app takes them within a quarter of a second while it runs */
        usleep(100000);
        taken = true;
        for (int i = 0; i < nn; i++) {
            char p[1200];
            snprintf(p, sizeof p, "%s/%s", dir, names[i]);
            taken = taken && access(p, F_OK) != 0;
        }
    }
    json_set_bool(out, "taken_by_app", taken);
    if (!taken) { /* withdrawn, so that they do not run whenever the app starts next */
        for (int i = 0; i < nn; i++) {
            char p[1200];
            snprintf(p, sizeof p, "%s/%s", dir, names[i]);
            unlink(p);
        }
        json_set_string(out, "note", "the app did not take the commands within 4 s, so they were withdrawn: is it running? (headset_status)");
    }
    return local_ok(out);
}

static JsonValue *headset_mark(const JsonValue *args) {
    char dir[1024], p[1100];
    JsonValue *fail;
    if (!headset_dir(dir, sizeof dir, &fail)) return fail;
    const JsonValue *marks = json_get(args, "marks");
    if (!marks || marks->type != JSON_ARRAY || json_len(marks) > 12) return local_fail("INVALID_ARGUMENT", "marks: up to 12 marks", NULL);
    JsonValue *doc = json_object(), *list = json_set_array(doc, "marks");
    for (size_t i = 0; i < json_len(marks); i++) {
        const JsonValue *m = json_at(marks, i);
        const char *label = json_get_str(m, "label", NULL);
        double at[3];
        if (!label || strlen(label) > 80 || !json_get_numbers(json_get(m, "at"), at, 3) || !isfinite(at[0]) || !isfinite(at[1]) || !isfinite(at[2])) {
            json_free(doc);
            return local_fail("INVALID_ARGUMENT", "each mark: a label (up to 80 characters) and at, three numbers", NULL);
        }
        JsonValue *o = json_object();
        json_set_string(o, "label", label);
        json_set(o, "at", json_numbers(at, 3));
        json_push(list, o);
    }
    snprintf(p, sizeof p, "%s/state.json", dir); /* the result they belong to: the page shows them only on it */
    JsonValue *st = json_read_file(p, 1 << 20, NULL);
    json_set_string(doc, "title", json_get_str(st, "title", ""));
    json_set_string(doc, "scene", json_get_str(st, "scene", ""));
    json_free(st);
    json_set_number(doc, "made", (double)time(NULL));
    char *text = json_dump(doc, JSON_PRETTY, NULL, NULL);
    json_free(doc);
    bool ok = text && write_whole(dir, "marks.json", text);
    free(text);
    if (!ok) return local_fail("INTERNAL_ERROR", "the marks could not be written into the headset's folder", NULL);
    JsonValue *out = json_object();
    json_set_int(out, "marks", (long long)json_len(marks));
    return local_ok(out);
}

static unsigned char *read_bytes(const char *path, size_t max, size_t *len) {
    FILE *f = fopen(path, "rb");
    if (!f) return NULL;
    unsigned char *b = malloc(max);
    *len = b ? fread(b, 1, max, f) : 0;
    bool whole = b && fgetc(f) == EOF;
    fclose(f);
    if (!whole) free(b), b = NULL;
    return b;
}

/* a picture of what the person sees: the page draws it when the bridge's state carries this request (look-request.json)
 * and the bridge writes look-now.jpg, then look-now.json with the request's id; a picture taken as a question was asked
 * is look-question.jpg, kept until the next question */
static JsonValue *headset_look(const JsonValue *args) {
    char dir[1024], p[1100], jpg[1100];
    JsonValue *fail;
    if (!headset_dir(dir, sizeof dir, &fail)) return fail;
    const char *moment = json_get_str(args, "moment", "now");
    if (strcmp(moment, "now") && strcmp(moment, "question")) return local_fail("INVALID_ARGUMENT", "moment: now or question", NULL);
    bool now = !strcmp(moment, "now");
    char id[40] = "";
    if (now) {
        snprintf(p, sizeof p, "%s/page.json", dir);
        JsonValue *page = json_read_file(p, 1 << 20, NULL);
        double seen = json_get_num(page, "seen", 0);
        json_free(page);
        if (!(seen > 0 && difftime(time(NULL), (time_t)seen) <= 5))
            return local_fail("UNAVAILABLE", "the headset page is not open",
                              "headset_status says what is shown; moment 'question' is the picture taken at the last question");
        struct timespec t;
        clock_gettime(CLOCK_REALTIME, &t);
        char req[160];
        snprintf(id, sizeof id, "%lld", (long long)t.tv_sec * 1000000000LL + t.tv_nsec);
        snprintf(req, sizeof req, "{\"id\": \"%s\", \"made\": %.3f}\n", id, (double)t.tv_sec + t.tv_nsec * 1e-9);
        if (!write_whole(dir, "look-request.json", req)) return local_fail("INTERNAL_ERROR", "cannot ask the headset page for a picture", NULL);
    }
    snprintf(p, sizeof p, "%s/look-%s.json", dir, moment);
    snprintf(jpg, sizeof jpg, "%s/look-%s.jpg", dir, moment);
    JsonValue *facts = NULL;
    for (int k = 0; k < (now ? 60 : 1); k++) { /* the page sees the request at its next look at the state */
        if (k) usleep(100000);
        facts = json_read_file(p, 1 << 16, NULL);
        if (facts && (!now || !strcmp(json_get_str(facts, "id", ""), id))) break;
        json_free(facts), facts = NULL;
    }
    if (!facts) {
        if (!now) return local_fail("NOT_FOUND", "no picture was taken at a question since the headset link started", "moment 'now' takes one");
        snprintf(p, sizeof p, "%s/look-request.json", dir); /* withdrawn, unless a newer request took its place */
        JsonValue *r = json_read_file(p, 4096, NULL);
        if (r && !strcmp(json_get_str(r, "id", ""), id)) unlink(p);
        json_free(r);
        return local_fail("UNAVAILABLE", "the headset page did not send a picture within 6 s",
                          "is the headset asleep or the page in the background? headset_status says what is shown");
    }
    size_t n = 0;
    unsigned char *b = read_bytes(jpg, 4u << 20, &n);
    char *b64 = b && n == (size_t)json_get_num(facts, "bytes", -1) ? base64_encode(b, n, NULL) : NULL;
    free(b);
    if (!b64) {
        json_free(facts);
        return local_fail("UNAVAILABLE", "the picture changed while it was read", "ask again");
    }
    JsonValue *v = json_object();
    const char *view = json_get_str(facts, "view", "");
    json_set_string(v, "moment", moment);
    json_set_string(v, "view", view);
    json_set_string(v, "seen_from", !strcmp(view, "screen") ? "the window's view on the computer's screen"
                                    : "between the person's eyes in the headset, a 70 degree view");
    json_set_number(v, "taken_s_ago", round(difftime(time(NULL), (time_t)json_get_num(facts, "made", 0))));
    json_set_string(v, "title", json_get_str(facts, "title", ""));
    json_set_string(v, "scene", json_get_str(facts, "scene", ""));
    json_set_int(v, "width", (long long)json_get_num(facts, "width", 0));
    json_set_int(v, "height", (long long)json_get_num(facts, "height", 0));
    json_free(facts);
    JsonValue *res = local_ok(v), *imgs = json_set_array(res, "images"), *im = json_object();
    json_set_string(im, "name", "headset-view.jpg");
    json_set_string(im, "mime_type", "image/jpeg");
    json_set_string(im, "data", b64);
    json_push(imgs, im);
    free(b64);
    return res;
}

/* ---- campaign_report (docs/campaign.md, "The report through MCP"): the lab's report scripts on a campaign folder ---- */

/* tools/campaign of the lab repository, or beside this program; false when report.py is in neither */
static bool report_scripts(const Local *L, char *dir, size_t cap) {
    char p[1400], self[1100];
    if (L->lab[0]) {
        snprintf(dir, cap, "%s/tools/campaign", L->lab);
        snprintf(p, sizeof p, "%s/report.py", dir);
        if (access(p, R_OK) == 0) return true;
    }
    if (self_program(self, sizeof self) && strrchr(self, '/')) {
        *strrchr(self, '/') = 0;
        snprintf(dir, cap, "%s/tools/campaign", self);
        snprintf(p, sizeof p, "%s/report.py", dir);
        if (access(p, R_OK) == 0) return true;
    }
    return false;
}

/* the last at most n bytes of a script's output, from the start of a UTF-8 character */
static const char *output_tail(const char *out, size_t n) {
    size_t len = strlen(out);
    const char *t = out + (len > n ? len - n : 0);
    while (t > out && t < out + len && ((unsigned char)*t & 0xC0) == 0x80) t++;
    return t;
}

/* one script of tools/campaign on the folder (stderr into the output, so that a refusal can say why); its seconds, and
 * its exit status in *code (true means only that it ran to its end) */
static bool report_step(const char *scripts, const char *script, char *const extra[], const char *folder, char *out, size_t cap,
                        double *seconds, char *why, size_t wcap, int *code) {
    char path[1300];
    snprintf(path, sizeof path, "%s/%s", scripts, script);
    char *argv[16];
    int k = 0;
    argv[k++] = "/bin/sh", argv[k++] = "-c", argv[k++] = "exec python3 \"$0\" \"$@\" 2>&1", argv[k++] = path, argv[k++] = (char *)folder;
    for (int i = 0; extra[i] && k < 15; i++) argv[k++] = extra[i];
    argv[k] = NULL;
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    bool ran = run_capture_status(argv, 600, out, cap, why, wcap, NULL, code);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    *seconds = round(100 * ((double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec))) / 100;
    return ran;
}

static JsonValue *campaign_report(Local *L, const JsonValue *args) {
    char folder[1300], scripts[1200], repo[1200], states[1300], why[300], p[1500];
    JsonValue *failure = NULL;
    if (!campaign_locate(L->campaign, json_get_str(args, "campaign", NULL), json_get_str(args, "root", NULL), folder, sizeof folder, &failure))
        return failure;
    if (!report_scripts(L, scripts, sizeof scripts))
        return local_fail("UNAVAILABLE", "the report scripts (tools/campaign/report.py, dossier.py, check.py) are not found", "start the server with --lab REPO");
    snprintf(repo, sizeof repo, "%.*s", (int)(strlen(scripts) - strlen("/tools/campaign")), scripts);
    snprintf(states, sizeof states, "%s/docs/map/states.json", repo);
    const char *ws, *lr;
    campaign_roots(L->campaign, &ws, &lr);
    char rws[1200], rlr[1200];
    snprintf(rws, sizeof rws, "workspace=%s", ws);
    snprintf(rlr, sizeof rlr, "lab_results=%s", lr);
    char *extra[12];
    int k = 0;
    if (access(states, R_OK) == 0) extra[k++] = "--states", extra[k++] = states;
    if (ws[0]) extra[k++] = "--root", extra[k++] = rws;
    if (lr[0]) extra[k++] = "--root", extra[k++] = rlr;
    extra[k] = NULL;
    char *none[] = {NULL};
    size_t cap = 1u << 20;
    char *out = malloc(cap);
    if (!out) return local_fail("INTERNAL_ERROR", "out of memory", NULL);
    double s_report = 0, s_dossier = 0, s_check = 0;
    int code = -1;
    /* report.md and its plots, the dossier, then the check of both. A script that fails is never taken for one that made
     * its file: a report.md or dossier.png already there may be an earlier call's (docs/campaign.md, Q7) */
    bool ran = report_step(scripts, "report.py", extra, folder, out, cap, &s_report, why, sizeof why, &code);
    snprintf(p, sizeof p, "%s/report/report.md", folder);
    if (!ran || code != 0 || access(p, R_OK) != 0) {
        char msg[1600];
        if (!ran) snprintf(msg, sizeof msg, "report.py did not run to its end: %s", why);
        else if (code != 0)
            snprintf(msg, sizeof msg, "report.py failed (exit status %d), so no report.md is this call's: %s", code, output_tail(out, 1200));
        else snprintf(msg, sizeof msg, "report.py made no report.md: %s", output_tail(out, 1200));
        free(out);
        return local_fail("UNAVAILABLE", msg, "python3 tools/campaign/report.py CAMPAIGN_DIR shows the same in a shell");
    }
    char dossier_failed[900] = "";
    ran = report_step(scripts, "dossier.py", none, folder, out, cap, &s_dossier, why, sizeof why, &code);
    if (!ran) snprintf(dossier_failed, sizeof dossier_failed, "dossier.py did not run to its end (%s)", why);
    else if (code != 0) {
        snprintf(dossier_failed, sizeof dossier_failed, "dossier.py failed (exit status %d): %s", code, output_tail(out, 700));
        for (size_t n = strlen(dossier_failed); n && (dossier_failed[n - 1] == '\n' || dossier_failed[n - 1] == ' '); n--) dossier_failed[n - 1] = 0;
    }
    extra[k++] = "--json", extra[k] = NULL;
    report_step(scripts, "check.py", extra, folder, out, cap, &s_check, why, sizeof why, NULL); /* its status: 1 when it found failures */
    const char *line = last_object_line(out);
    JsonValue *chk = json_parse(line, strlen(line), NULL, NULL);
    if (!chk || !json_get(chk, "summary")) {
        char msg[1600];
        snprintf(msg, sizeof msg, "check.py gave no summary: %s", output_tail(out, 1200));
        json_free(chk), free(out);
        return local_fail("UNAVAILABLE", msg, "python3 tools/campaign/check.py CAMPAIGN_DIR --json shows the same in a shell");
    }
    free(out);
    JsonValue *v = json_object(), *c = json_object(), *fl = json_array();
    const char *id = strrchr(folder, '/') ? strrchr(folder, '/') + 1 : folder;
    json_set_string(v, "campaign", id);
    json_set_string(v, "folder", folder);
    json_set_string(v, "report_path", p);
    snprintf(p, sizeof p, "%s/report/dossier.png", folder);
    json_set_string(v, "dossier_path", p);
    snprintf(p, sizeof p, "%s/report/dossier.json", folder);
    json_set_string(v, "dossier_json_path", p);
    JsonValue *fails = json_get(chk, "failures");
    json_set(c, "summary", json_clone(json_get(chk, "summary")));
    for (size_t i = 0; i < json_len(fails) && i < 20; i++) json_push(fl, json_clone(json_at(fails, i)));
    json_set(c, "failures", fl);
    json_set_int(c, "failures_total", (long long)json_len(fails));
    json_set(v, "check", c);
    json_set_bool(v, "passed", json_len(fails) == 0 && !dossier_failed[0]);
    JsonValue *secs = json_set_object(v, "seconds");
    json_set_number(secs, "report", s_report);
    json_set_number(secs, "dossier", s_dossier);
    json_set_number(secs, "check", s_check);
    json_free(chk);
    /* the dossier as it is: dossier.py draws it 1200 px wide, so it is never scaled */
    size_t n = 0;
    snprintf(p, sizeof p, "%s/report/dossier.png", folder);
    unsigned char *png = dossier_failed[0] ? NULL : read_bytes(p, 4u << 20, &n);
    char *b64 = png ? base64_encode(png, n, NULL) : NULL;
    free(png);
    if (dossier_failed[0]) {
        char note[1400];
        snprintf(note, sizeof note, "%s. dossier.png is not attached: a dossier.png or dossier.json at dossier_path may be an "
                 "earlier run's, or this run's left unfinished, and the check read that dossier.json", dossier_failed);
        json_set_string(v, "dossier_note", note);
    } else if (!b64) json_set_string(v, "dossier_note", "dossier.png is not attached: it is missing or over 4 MB; read it at dossier_path");
    json_set_string(v, "next", dossier_failed[0] ? "dossier.py failed (dossier_note): python3 tools/campaign/dossier.py CAMPAIGN_DIR shows "
                                                   "the same in a shell; fix it and call again"
                               : json_len(fails) ? "each failure names the event or the file to look at; fix the record (a note, a file) and call again"
                                                 : "every number of the report traces to its event");
    JsonValue *res = local_ok(v);
    if (b64) {
        JsonValue *imgs = json_set_array(res, "images"), *im = json_object();
        json_set_string(im, "name", "dossier.png");
        json_set_string(im, "mime_type", "image/png");
        json_set_string(im, "data", b64);
        json_set_string(im, "caption", "campaign_report dossier");
        json_push(imgs, im);
        free(b64);
    }
    return res;
}

/* ---- pictures a result names by path (docs/mcp-clients.md): attached to an answer that carries none, at most two ---- */
enum { INLINE_MAX = 2, INLINE_SCAN = 16, INLINE_BYTES = 1572864 };

static bool under_read_root(Local *L, const char *real) {
    for (int i = 0; i < L->nroots; i++) {
        if (!L->roots_real[i][0] && !realpath(L->roots[i], L->roots_real[i])) {
            L->roots_real[i][0] = 0; /* not there yet: asked again next time */
            continue;
        }
        size_t n = strlen(L->roots_real[i]);
        if (n && !strncmp(real, L->roots_real[i], n) && (real[n] == '/' || real[n] == 0 || L->roots_real[i][n - 1] == '/')) return true;
    }
    return false;
}

static void inline_pictures(Local *L, const char *tool, JsonValue *res) {
    static const unsigned char SIG[8] = {0x89, 'P', 'N', 'G', '\r', '\n', 0x1a, '\n'};
    if (L->no_inline || !res || res->type != JSON_OBJECT || !json_get_bool(res, "ok", false) || json_len(json_get(res, "images")) ||
        json_get(res, "raw_text"))
        return;
    CampaignPicture pics[INLINE_SCAN];
    int n = campaign_picture_paths(json_get(res, "value"), pics, INLINE_SCAN), added = 0;
    for (int i = 0; i < n && added < INLINE_MAX; i++) {
        char real[PATH_MAX];
        struct stat st;
        if (pics[i].path[0] != '/' || !realpath(pics[i].path, real) || !under_read_root(L, real) || stat(real, &st) != 0 ||
            !S_ISREG(st.st_mode) || st.st_size <= 8 || st.st_size > INLINE_BYTES)
            continue;
        size_t len = 0;
        unsigned char *b = read_bytes(real, INLINE_BYTES + 1, &len);
        if (!b || len <= 8 || len > INLINE_BYTES || memcmp(b, SIG, 8)) {
            free(b);
            continue;
        }
        char *b64 = base64_encode(b, len, NULL);
        free(b);
        if (!b64) continue;
        JsonValue *imgs = json_get(res, "images");
        if (!imgs) imgs = json_set_array(res, "images");
        JsonValue *im = json_object();
        char cap[300];
        snprintf(cap, sizeof cap, "%s picture (%s)", tool, pics[i].where);
        json_set_string(im, "name", strrchr(real, '/') ? strrchr(real, '/') + 1 : real);
        json_set_string(im, "mime_type", "image/png");
        json_set_string(im, "data", b64);
        json_set_string(im, "caption", cap);
        json_push(imgs, im);
        free(b64);
        added++;
    }
}

static bool local_has(Local *L, const char *name) {
    if (!strcmp(name, "campaign_report")) {
        char d[1200];
        return L->campaign != NULL && report_scripts(L, d, sizeof d);
    }
    if (campaign_is_tool(name)) return L->campaign != NULL;
    if (labview_is_tool(name)) return L->lab[0] != 0;
    for (int i = 0; i < NLOCAL; i++)
        if (!strcmp(LOCAL_TOOLS[i][0], name)) /* the window's own questions need its folder; the rest, the lab */
            return !strcmp(name, "approve") || !strcmp(name, "setup_confirm") ? L->approvals[0] != 0 : L->lab[0] != 0;
    return false;
}

static bool lean_has(Local *L, const char *name) {
    for (int i = 0; L->lean && i < NLEAN; i++)
        if (!strcmp(LEAN_TOOLS[i][0], name)) return true;
    return false;
}

/* the first sentence of a description: what an operation does, in a line */
static void first_line(const char *d, char *out, size_t cap) {
    const char *e = strstr(d, ". ");
    size_t n = e ? (size_t)(e - d + 1) : strlen(d);
    if (n > 220) n = 220;
    snprintf(out, cap, "%.*s", (int)n, d);
}

static bool contains_ci(const char *hay, const char *needle) {
    size_t n = strlen(needle);
    for (; *hay; hay++)
        if (!strncasecmp(hay, needle, n)) return true;
    return !n;
}

static JsonValue *lean_call(Local *L, const char *name, const JsonValue *args, const char *client, char *err, size_t errlen) {
    if (!strcmp(name, "engine_call")) {
        const char *op = json_get_str(args, "name", "");
        if (local_has(L, op) || lean_has(L, op)) return local_fail("INVALID_ARGUMENT", "that is not an engine operation: call it by its own name", NULL);
        const JsonValue *a = json_get(args, "arguments");
        return L->inner.call_op(L->inner.ctx, op, a && a->type == JSON_OBJECT ? a : NULL, client, err, errlen);
    }
    JsonValue *all = L->inner.list_ops(L->inner.ctx, err, errlen);
    if (!all) return NULL;
    JsonValue *v = json_object();
    if (!strcmp(name, "engine_op")) {
        const char *op = json_get_str(args, "name", "");
        for (size_t i = 0; i < json_len(all); i++)
            if (!strcmp(json_get_str(json_at(all, i), "name", ""), op)) {
                json_free(v);
                v = json_clone(json_at(all, i));
                json_free(all);
                return local_ok(v);
            }
        json_free(all), json_free(v);
        return local_fail("NOT_FOUND", "no engine operation of that name", "engine_ops lists them");
    }
    const char *match = json_get_str(args, "match", "");
    JsonValue *list = json_set_array(v, "operations");
    for (size_t i = 0; i < json_len(all); i++) {
        const JsonValue *o = json_at(all, i);
        char line[240];
        first_line(json_get_str(o, "description", ""), line, sizeof line);
        if (match[0] && !contains_ci(json_get_str(o, "name", ""), match) && !contains_ci(line, match)) continue;
        JsonValue *x = json_object();
        json_set_string(x, "name", json_get_str(o, "name", ""));
        json_set_string(x, "kind", json_get_str(o, "kind", ""));
        json_set_string(x, "does", line);
        json_push(list, x);
    }
    json_set_string(v, "next", "engine_op NAME gives an operation's input; engine_call {name, arguments} runs it");
    json_free(all);
    return local_ok(v);
}

static JsonValue *local_list(void *ctx, char *err, size_t errlen) {
    Local *L = ctx;
    JsonValue *arr = L->lean ? json_array() : L->inner.list_ops(L->inner.ctx, err, errlen);
    if (!arr) return NULL;
    for (int i = 0; i < NLEAN && L->lean; i++) {
        JsonValue *o = json_object();
        json_set_string(o, "name", LEAN_TOOLS[i][0]);
        json_set_string(o, "title", LEAN_TOOLS[i][1]);
        json_set_string(o, "description", LEAN_TOOLS[i][2]);
        json_set_string(o, "kind", i == 2 ? "mutation" : "query");
        json_set_bool(o, "idempotent", i != 2);
        json_set_bool(o, "destructive", false);
        json_set(o, "input_schema", json_parse(LEAN_TOOLS[i][3], strlen(LEAN_TOOLS[i][3]), NULL, NULL));
        json_push(arr, o);
    }
    for (int i = 0; i < NLOCAL; i++) {
        if (!local_has(L, LOCAL_TOOLS[i][0])) continue;
        JsonValue *o = json_object();
        json_set_string(o, "name", LOCAL_TOOLS[i][0]);
        json_set_string(o, "title", LOCAL_TOOLS[i][1]);
        json_set_string(o, "description", LOCAL_TOOLS[i][2]);
        const char *n = LOCAL_TOOLS[i][0];
        bool query = !strcmp(n, "lab_scenarios") || !strcmp(n, "lab_scenario_get") || !strcmp(n, "lab_run_status") ||
                     !strcmp(n, "headset_status") || !strcmp(n, "headset_look") || !strcmp(n, "cad_check") || !strcmp(n, "cad_cell") ||
                     !strcmp(n, "engines_status") || !strcmp(n, "nozzle_design") || !strcmp(n, "nozzle_wall_loads") || !strcmp(n, "run_status");
        json_set_string(o, "kind", query ? "query" : "mutation");
        json_set_bool(o, "idempotent", query);
        json_set_bool(o, "destructive", false);
        json_set(o, "input_schema", json_parse(LOCAL_TOOLS[i][3], strlen(LOCAL_TOOLS[i][3]), NULL, NULL));
        json_push(arr, o);
    }
    glue_list(L, arr);
    return arr;
}

/* ---- the design workbench: campaign record, lab pictures and probes, the design profile (src/bin/mcp_campaign.h,
 * mcp_labview.h) ---- */
static void glue_push(JsonValue *arr, const char *const t[4], bool query) {
    JsonValue *o = json_object();
    json_set_string(o, "name", t[0]);
    json_set_string(o, "title", t[1]);
    json_set_string(o, "description", t[2]);
    json_set_string(o, "kind", query ? "query" : "mutation");
    json_set_bool(o, "idempotent", query);
    json_set_bool(o, "destructive", false);
    json_set(o, "input_schema", json_parse(t[3], strlen(t[3]), NULL, NULL));
    json_push(arr, o);
}

/* --profile design: the tools named in src/bin/mcp_profile.h, one by one (what a design campaign needs: CAD, the lab, the
 * engine's core chain, LPBF, the nozzle chain, the record); the owner decides what is there */
static bool design_tool(const char *n) {
    for (int i = 0; i < DESIGN_PROFILE_NTOOLS; i++)
        if (!strcmp(n, DESIGN_PROFILE_TOOLS[i])) return true;
    return false;
}

/* a background run can be followed in this session: run_status is served (the lab is there, and the profile lists it) */
static bool bg_followable(Local *L) { return local_has(L, "run_status") && (!L->design || design_tool("run_status")); }

static void glue_list(Local *L, JsonValue *arr) {
    for (int i = 0; L->campaign && i < CAMPAIGN_NTOOLS; i++)
        if (local_has(L, CAMPAIGN_TOOLS[i][0])) glue_push(arr, CAMPAIGN_TOOLS[i], !strcmp(CAMPAIGN_TOOLS[i][0], "campaign_status"));
    for (int i = 0; L->lab[0] && i < LABVIEW_NTOOLS; i++) glue_push(arr, LABVIEW_TOOLS[i], true);
    for (size_t i = json_len(arr); L->design && i-- > 0;) /* the design profile: the rest are left out of the list (and so cannot be called) */
        if (!design_tool(json_get_str(json_at(arr, i), "name", ""))) {
            json_free(arr->u.array.items[i]);
            memmove(arr->u.array.items + i, arr->u.array.items + i + 1, (arr->u.array.len - i - 1) * sizeof arr->u.array.items[0]);
            arr->u.array.len--;
        }
    /* where run_status is served, the long tools offer wait_seconds (one definition, BG_WAIT_SCHEMA) */
    if (!bg_followable(L)) return;
    for (size_t i = 0; i < json_len(arr); i++) {
        JsonValue *o = json_at(arr, i), *props = json_get(json_get(o, "input_schema"), "properties");
        if (bg_folder_of(json_get_str(o, "name", NULL)) && props && props->type == JSON_OBJECT)
            json_set(props, "wait_seconds", json_parse(BG_WAIT_SCHEMA, strlen(BG_WAIT_SCHEMA), NULL, NULL));
    }
}

/* why a tool that this session does not list was asked for (McpBackend.explain_unknown): another profile serves it, --lean
 * keeps it behind engine_call, or a listed tool has a name within a few letters of it */
static bool local_explain(void *ctx, const char *name, char *out, size_t cap) {
    Local *L = ctx;
    char err[256];
    bool design = L->design;
    JsonValue *listed = local_list(L, err, sizeof err);
    L->design = false;
    JsonValue *all = design ? local_list(L, err, sizeof err) : NULL;
    L->design = design;
    JsonValue *engine = L->lean ? L->inner.list_ops(L->inner.ctx, err, sizeof err) : NULL;
    out[0] = 0;
    for (size_t i = 0; i < json_len(all) && !out[0]; i++)
        if (!strcmp(json_get_str(json_at(all, i), "name", ""), name)) snprintf(out, cap, "served by --profile full; this server runs --profile design");
    for (size_t i = 0; i < json_len(engine) && !out[0]; i++)
        if (!strcmp(json_get_str(json_at(engine, i), "name", ""), name))
            snprintf(out, cap, "an engine operation: this server runs --lean, so call it through engine_call {name, arguments}");
    /* the nearest name: listed first, then one another profile serves; near enough when at most 2 edits apart, or up to 4
     * in a name of at least three times as many letters */
    size_t len = strlen(name);
    for (int pass = 0; pass < 2 && !out[0]; pass++) {
        const JsonValue *set = pass ? all : listed;
        const char *best = NULL;
        int bd = 99;
        for (size_t i = 0; i < json_len(set); i++) {
            const char *n = json_get_str(json_at(set, i), "name", "");
            int d = ops_edit_distance(name, n);
            if (d < bd) bd = d, best = n;
        }
        if (best && (bd <= 2 || (bd <= 4 && (size_t)(3 * bd) <= len)))
            snprintf(out, cap, "did you mean %s?%s", best, pass ? " It is served by --profile full; this server runs --profile design" : "");
    }
    json_free(listed), json_free(all), json_free(engine);
    return out[0] != 0;
}

static JsonValue *local_dispatch(void *ctx, const char *name, const JsonValue *args, const char *client, char *err, size_t errlen);

/* nozzle_wall_loads {apply: true} (docs/lab/nozzle-flow.md): each condition of its answer to boundary_apply through the same
 * engine, each recorded by an open campaign as a call of its own after the wall-loads call; the answer gains applied */
static void apply_wall_loads(Local *L, JsonValue *res, const char *client) {
    JsonValue *v = json_get(res, "value");
    if (!json_get_bool(res, "ok", false) || !v) return;
    JsonValue *applied = json_array();
    const JsonValue *conds = json_get(v, "boundary_conditions");
    for (size_t i = 0; i < json_len(conds); i++) {
        const JsonValue *cond = json_at(conds, i);
        char err[1024] = "";
        struct timespec t0, t1;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        JsonValue *r = L->inner.call_op(L->inner.ctx, "boundary_apply", cond, client, err, sizeof err);
        clock_gettime(CLOCK_MONOTONIC, &t1);
        if (campaign_is_open(L->campaign))
            campaign_record(L->campaign, "boundary_apply", cond, r, r ? NULL : err, (double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec));
        JsonValue *a = json_object();
        bool ok = r && json_get_bool(r, "ok", false);
        json_set_string(a, "name", json_get_str(cond, "name", ""));
        json_set_bool(a, "ok", ok);
        if (ok && json_get(r, "revision")) json_set(a, "revision", json_clone(json_get(r, "revision")));
        if (!ok) {
            JsonValue *e = r ? json_clone(json_get(r, "error")) : NULL;
            if (!e) {
                e = json_object();
                json_set_string(e, "code", "BACKEND_UNAVAILABLE");
                json_set_string(e, "message", err);
            }
            json_set(a, "error", e);
        }
        json_push(applied, a);
        json_free(r);
        if (!ok) break; /* the first refusal stops it: the rest would rest on a setup that is not what was asked */
    }
    json_set(v, "applied", applied);
}

/* every call passes here: the workbench's own tools, then the rest; while a campaign is open each call is recorded */
static JsonValue *local_call(void *ctx, const char *name, const JsonValue *args, const char *client, char *err, size_t errlen) {
    Local *L = ctx;
    if (!strcmp(name, "campaign_report") && local_has(L, name)) return campaign_report(L, args); /* not recorded */
    if (L->campaign && campaign_is_tool(name)) return campaign_call(L->campaign, name, args);
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    JsonValue *res = L->lab[0] && labview_is_tool(name) ? labview_tool_call(L->results, name, args)
                                                       : local_dispatch(ctx, name, args, client, err, errlen);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    if (campaign_is_open(L->campaign)) {
        bool via = !strcmp(name, "engine_call") && json_get_str(args, "name", NULL); /* --lean: the operation itself */
        const JsonValue *inner = via ? json_get(args, "arguments") : args;
        double dt = (double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec);
        char dir[1300], p[1400];
        const char *started_by = json_get_str(args, "tool", "");
        if (!via && !strcmp(name, "run_status") && local_has(L, name) && bg_dir(L, started_by, json_get_str(args, "name", ""), dir, sizeof dir)) {
            /* run_status under the stage of the tool that started the run, with the request that run was started with */
            snprintf(p, sizeof p, "%s/request.json", dir);
            JsonValue *req = json_read_file(p, 16u << 20, NULL);
            campaign_record_for(L->campaign, name, args, res, err, dt, started_by, req);
            json_free(req);
        } else campaign_record(L->campaign, via ? json_get_str(args, "name", "") : name, inner, res, err, dt);
    }
    if (!strcmp(name, "nozzle_wall_loads") && json_get_bool(args, "apply", false) && local_has(L, name)) apply_wall_loads(L, res, client);
    /* after the record, so that the campaign keeps exactly what it kept before (its own copies of the pictures) */
    bool via = !strcmp(name, "engine_call") && json_get_str(args, "name", NULL);
    inline_pictures(L, via ? json_get_str(args, "name", "") : name, res);
    return res;
}

/* the server's instructions: the engine's, then the local tools and the design pipeline in a few lines */
static const char *glue_instructions(const Local *L) {
    static char text[8000];
    char scripts[1200]; /* campaign_report is named only where tools/list lists it (local_has; docs/campaign.md, Q8) */
    bool report = !L->design && L->campaign != NULL && report_scripts(L, scripts, sizeof scripts);
    snprintf(text, sizeof text,
             "%s\n"
             "Local tools: campaign_start, campaign_note and campaign_status keep a design campaign's record: every call after "
             "campaign_start is written to <campaigns>/<id>/events.jsonl with its stage, iteration, outcome, files and pictures "
             "(images/), and campaign_note adds numbers (each with unit and state) and decisions.%s%s",
             mcp_default_instructions(),
             report ? " campaign_report makes the campaign's report and dossier and checks that every number traces." : "",
             L->lab[0] ? "\nWith the lab: cad_part, cad_lattice, cad_check, cad_cell make and check exact parts (Open CASCADE, STEP and "
                         "STL in mm); lab_scenarios, lab_scenario_get, lab_run, lab_run_status, lab_change run the physics lab's "
                         "solvers (flow and gas dynamics, heat, the kernel's heat and elasticity on an STL, and more); lab_render "
                         "shows a lab result as a picture and lab_probe reads its values.\n"
                         "Design pipeline: campaign_start -> cad_part (cad_check for the printing process) -> geometry_import of its "
                         "STL (units mm) -> flow with lab_run (gas, flow), thermal and structure with lab_run (kernel on the STL) or "
                         "the engine's mesh_generate, boundary_apply, analysis_run -> lab_render or results_render to see, lab_probe "
                         "or results_probe to read -> campaign_note with the numbers and the decision -> cad_part again for the next "
                         "iteration -> lpbf_build_run for the metal print's distortion and residual stress -> campaign_note with "
                         "the final numbers. A nozzle: nozzle_design sizes it and gives the contour for cad_part, nozzle_flow its "
                         "thrust and wall pressure, nozzle_wall_loads the structure's loads; design_sweep repeats any chain of "
                         "calls over many values (docs/design-pipeline.md)."
                       : "");
    return text;
}

/* the local tools by name; wait (seconds, or -1 to wait for the end) goes to the long tools that run in the background */
static JsonValue *local_tool(Local *L, const char *name, const JsonValue *args, double wait) {
    if (!strcmp(name, "lab_scenarios")) return lab_list(L);
    if (!strcmp(name, "lab_scenario_get")) return lab_get(L, args);
    if (!strcmp(name, "lab_run")) return lab_run(L, args);
    if (!strcmp(name, "lab_change")) return lab_change(L, args);
    if (!strcmp(name, "cad_part")) return cad_run(L, args, CAD_PART, wait);
    if (!strcmp(name, "cad_lattice")) return cad_run(L, args, CAD_LATTICE, wait);
    if (!strcmp(name, "cad_check")) return cad_run(L, args, CAD_CHECK, wait);
    if (!strcmp(name, "cad_cell")) return cad_cell(L, args);
    if (!strcmp(name, "engines_status")) return engine_tool(L, "engines_status", args, 120, -1);
    if (!strcmp(name, "print_slice")) return engine_tool(L, "print_slice", args, 1800, wait);
    if (!strcmp(name, "cad_freecad")) return engine_tool(L, "cad_freecad", args, 900, wait);
    if (!strcmp(name, "struct_aster")) return engine_tool(L, "struct_aster", args, 3600, wait);
    if (!strcmp(name, "lab_moose")) return engine_tool(L, "lab_moose", args, 3600, wait);
    if (!strcmp(name, "flow_foam")) return engine_tool(L, "flow_foam", args, 900, wait);
    if (!strcmp(name, "nozzle_design")) return nozzle_design(L, args, wait);
    if (!strcmp(name, "nozzle_flow")) return nozzle_tool(L, args, false, wait);
    if (!strcmp(name, "nozzle_wall_loads")) return nozzle_tool(L, args, true, -1);
    if (!strcmp(name, "design_sweep")) return design_sweep(L, args, wait);
    if (!strcmp(name, "run_status")) {
        const char *tool = json_get_str(args, "tool", ""), *n = json_get_str(args, "name", "");
        char dir[1300];
        if (!bg_folder_of(tool))
            return local_fail("INVALID_ARGUMENT", "tool: a tool that runs in the background (nozzle_flow, design_sweep, nozzle_design, cad_part, cad_lattice, "
                              "cad_check, flow_foam, struct_aster, lab_moose, print_slice or cad_freecad)", NULL);
        if (!bg_dir(L, tool, n, dir, sizeof dir)) return local_fail("INVALID_ARGUMENT", "name: the name the run was started with", NULL);
        double w = json_get_num(args, "wait_seconds", 0);
        return bg_state(tool, n, dir, w < 0 || !isfinite(w) ? 0 : w > 600 ? 600 : w);
    }
    if (!strcmp(name, "headset_status")) return headset_status();
    if (!strcmp(name, "headset_view")) return headset_view(args);
    if (!strcmp(name, "headset_mark")) return headset_mark(args);
    if (!strcmp(name, "headset_look")) return headset_look(args);
    if (!strcmp(name, "lab_run_status")) {
        const char *n = json_get_str(args, "name", "");
        if (!lab_name_ok(n)) return local_fail("INVALID_ARGUMENT", "name: the name given to lab_run", NULL);
        double w = json_get_num(args, "wait_seconds", 0);
        return lab_state(L, n, w < 0 ? 0 : w > 600 ? 600 : w);
    }
    if (!strcmp(name, "setup_confirm")) return setup_confirm(L, args);
    return approve(L, args);
}

static JsonValue *local_dispatch(void *ctx, const char *name, const JsonValue *args, const char *client, char *err, size_t errlen) {
    Local *L = ctx;
    /* a call (a local tool or an engine operation) whose arguments name a file in the folder of a background run that is
     * still computing would read a result not finished yet, or an earlier one: refused, run_status follows the run */
    if (strcmp(name, "run_status") && strcmp(name, "lab_run_status")) {
        char rdir[1300], rwho[64];
        if (bg_reads_running(L, args, 0, rdir, sizeof rdir, rwho, sizeof rwho)) return bg_reads_fail(name, rdir, rwho);
    }
    if (lean_has(L, name)) return lean_call(L, name, args, client, err, errlen);
    if (!local_has(L, name)) return L->inner.call_op(L->inner.ctx, name, args, client, err, errlen);
    if (!bg_folder_of(name)) return local_tool(L, name, args, -1);
    /* a long tool: with wait_seconds it runs in the background (its request is written without that key, exactly as a call
     * that waits writes it); a run of that folder that is still computing refuses a new start either way */
    double wait = -1;
    JsonValue *plain = NULL;
    const JsonValue *w = json_get(args, "wait_seconds");
    if (w) {
        if (w->type != JSON_NUMBER || !isfinite(w->u.number))
            return local_fail("INVALID_ARGUMENT", "wait_seconds: a number of seconds, 0 to 600", NULL);
        if (!bg_followable(L))
            return local_fail("INVALID_ARGUMENT", "wait_seconds: this server does not serve run_status, which follows a background run (it runs "
                              "--profile design, whose tools are the owner's choice)", "leave wait_seconds out: the call then answers when the run ends");
        wait = w->u.number < 0 ? 0 : w->u.number;
        args = plain = json_clone(args);
        json_remove(plain, "wait_seconds");
    }
    char dir[1300], who[64];
    const char *engines = bg_folder_of(name);
    if (bg_dir(L, name, json_get_str(args, "name", !strcmp(engines, "engines") ? name : ""), dir, sizeof dir) && bg_busy(dir, who, sizeof who)) {
        char msg[300];
        snprintf(msg, sizeof msg, "a background run of %s under that name is still computing", who);
        json_free(plain);
        return local_fail("BUSY", msg, "run_status follows it; or give the new run another name");
    }
    JsonValue *res = local_tool(L, name, args, wait);
    json_free(plain);
    return res;
}

static void usage(FILE *f) {
    fprintf(f, "usage: openphysics-mcp [--connect [SOCKET] | --embedded] [--workspace DIR] [--allow-read DIR] [--allow-write DIR]\n"
               "                  [--lab REPO --lab-results DIR] [--approvals DIR]\n"
               "MCP server on stdio. See docs/mcp-clients.md for Claude Code and Codex configuration.\n"
               "--lab adds the physics lab's tools (design_sweep, lab_scenarios, lab_scenario_get, lab_run, lab_run_status) over the\n"
               "repository's examples/lab, docs/lab and build/labrun, writing results into --lab-results, and the headset's\n"
               "(headset_status, headset_look, headset_view, headset_mark), which act while the headset link runs\n"
               "(docs/xr.md); --approvals adds approve, Claude Code's --permission-prompt-tool answered in the app's window\n"
               "through that folder. --lean (with --lab), for a spoken conversation: the engine's operations are reached\n"
               "through engine_ops, engine_op and engine_call instead of each being listed (about 60 000 tokens fewer).\n"
               "campaign_start, campaign_note and campaign_status are always served: a design campaign's record in\n"
               "--campaigns DIR (default: the projects folder's campaigns/); campaign_report makes and checks its report\n"
               "(tools/campaign of --lab, or beside this program). --lab adds lab_render and lab_probe too.\n"
               "An answer that names a PNG by path (preview_png, render) under a read root carries it, at most two;\n"
               "--no-inline-pictures leaves them out.\n"
               "--profile design lists only what a design campaign needs, the tools named in src/bin/mcp_profile.h; use it\n"
               "with --lab. --print-profile design prints those names. The long lab tools (nozzle_flow, design_sweep, the\n"
               "CAD and outside-engine tools) take wait_seconds to run in the background; run_status follows them.\n"
               "An operation that takes a sibling's keys (setup_validate, study_run, lpbf_compensate, lpbf_supports_generate,\n"
               "lpbf_calibrate) serves them as \"as in SIBLING\"; --full-schemas serves every schema in full (calls are\n"
               "validated against the full schema either way).\n");
}

int main(int argc, char **argv) {
    if (argc > 1 && !strcmp(argv[1], "--run-supervise")) return run_supervise(argc, argv); /* a background run's watcher */
    enum { AUTO, CONNECT, EMBEDDED } mode = AUTO;
    char socket_path[512] = "", err[1024], campaigns[1024] = "";
    bool full_schemas = false;
    static Local local;
    char rp[PATH_MAX];
    if (strchr(argv[0], '/') && realpath(argv[0], rp)) snprintf(g_self, sizeof g_self, "%s", rp);
    EngineConfig ec;
    engine_config_default(&ec);
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
        if (!strcmp(a, "--embedded")) {
            mode = EMBEDDED;
        } else if (!strcmp(a, "--connect")) {
            mode = CONNECT;
            if (i + 1 < argc && argv[i + 1][0] != '-') snprintf(socket_path, sizeof socket_path, "%s", argv[++i]);
        } else if (!strcmp(a, "--socket") && i + 1 < argc) {
            snprintf(socket_path, sizeof socket_path, "%s", argv[++i]);
        } else if (!strcmp(a, "--workspace") && i + 1 < argc) {
            if (!engine_config_set_workspace(&ec, argv[++i], err, sizeof err)) {
                fprintf(stderr, "openphysics-mcp: %s\n", err);
                return 2;
            }
            add_read_root(&local, ec.workspace);
        } else if ((!strcmp(a, "--allow-read") || !strcmp(a, "--allow-write")) && i + 1 < argc) {
            if (!engine_config_add_root(&ec, !strcmp(a, "--allow-write"), argv[++i], err, sizeof err)) {
                fprintf(stderr, "openphysics-mcp: %s\n", err);
                return 2;
            }
            add_read_root(&local, argv[i]);
        } else if (!strcmp(a, "--no-inline-pictures")) {
            local.no_inline = true;
        } else if (!strcmp(a, "--lean")) {
            local.lean = true;
        } else if (!strcmp(a, "--full-schemas")) {
            full_schemas = true;
        } else if (!strcmp(a, "--profile") && i + 1 < argc) {
            const char *pr = argv[++i];
            if (strcmp(pr, "design") && strcmp(pr, "full")) {
                fprintf(stderr, "openphysics-mcp: --profile is design or full\n");
                return 2;
            }
            local.design = !strcmp(pr, "design");
        } else if (!strcmp(a, "--campaigns") && i + 1 < argc) {
            snprintf(campaigns, sizeof campaigns, "%s", argv[++i]);
        } else if ((!strcmp(a, "--lab") || !strcmp(a, "--lab-results") || !strcmp(a, "--approvals")) && i + 1 < argc) {
            char *dst = !strcmp(a, "--lab") ? local.lab : !strcmp(a, "--lab-results") ? local.results : local.approvals;
            snprintf(dst, 1024, "%s", argv[++i]);
        } else if (!strcmp(a, "--print-profile") && i + 1 < argc) {
            if (strcmp(argv[++i], "design")) {
                fprintf(stderr, "openphysics-mcp: --print-profile design (the full profile is every tool the server offers)\n");
                return 2;
            }
            for (int k = 0; k < DESIGN_PROFILE_NTOOLS; k++) fprintf(stdout, "%s\n", DESIGN_PROFILE_TOOLS[k]);
            return 0;
        } else if (!strcmp(a, "--version")) {
            fprintf(stdout, "openphysics-mcp %s (MCP %s)\n", OPENPHYSICS_VERSION, MCP_LATEST_VERSION);
            return 0;
        } else if (!strcmp(a, "--help") || !strcmp(a, "-h")) {
            usage(stdout);
            return 0;
        } else {
            fprintf(stderr, "openphysics-mcp: unknown option %s\n", a);
            usage(stderr);
            return 2;
        }
    }

    int proto_fd = dup(STDOUT_FILENO);
    if (proto_fd < 0 || dup2(STDERR_FILENO, STDOUT_FILENO) < 0) {
        fprintf(stderr, "openphysics-mcp: cannot set up the protocol stream\n");
        return 1;
    }
    net_set_cloexec(proto_fd);
    signal(SIGPIPE, SIG_IGN);

    McpBackend be = {0};
    Embedded emb = {NULL, full_schemas || local.lean};
    Bridge br = {{0}, NULL, full_schemas || local.lean};
    if (mode != EMBEDDED) {
        bool chosen = socket_path[0] != 0;
        if (!chosen) ctl_default_socket_path(socket_path, sizeof socket_path);
        CtlClient *c = socket_path[0] ? ctl_connect_unix(socket_path, err, sizeof err) : NULL;
        char old[512], oerr[256];
        if (!c && !chosen && ctl_legacy_socket_path(old, sizeof old) && (c = ctl_connect_unix(old, oerr, sizeof oerr)) != NULL)
            snprintf(socket_path, sizeof socket_path, "%s", old); /* a server started before the rename */
        if (c) {
            br.client = c;
            snprintf(br.path, sizeof br.path, "%s", socket_path);
            be.list_ops = bridge_list;
            be.call_op = bridge_call;
            be.ctx = &br;
            LOGI("openphysics-mcp: bridging to the server at %s", socket_path);
        } else if (mode == CONNECT) {
            LOGE("openphysics-mcp: %s", socket_path[0] ? err : "no socket path");
            return 1;
        }
    }
    if (!be.ctx) {
        /* what this server's own tools write (lab results, cad_part's and cad_lattice's files) can be read back, e.g.
         * by geometry_import: the lab's results folder is a read root of the embedded engine */
        if (local.results[0]) {
            mkdir(local.results, 0755);
            if (!engine_config_add_root(&ec, false, local.results, err, sizeof err)) LOGW("openphysics-mcp: %s", err);
        }
        emb.engine = engine_create(&ec, err, sizeof err);
        if (!emb.engine) {
            LOGE("openphysics-mcp: %s", err);
            return 1;
        }
        be.list_ops = embedded_list;
        be.call_op = embedded_call;
        be.ctx = &emb;
        LOGI("openphysics-mcp: embedded engine, workspace %s", ec.workspace);
    }

    if (local.design && local.lean) {
        fprintf(stderr, "openphysics-mcp: --profile design and --lean are two ways of listing fewer tools: choose one\n");
        return 2;
    }
    { /* the lab's, the window's and the workbench's own tools, in front of the engine's (the campaign tools always) */
        if (local.lab[0] && !local.results[0]) { /* the projects folder (the one from before the rename while only it exists) */
            char projects[NV_PATH_MAX];
            if (!op_projects_dir(projects, sizeof projects, NULL)) snprintf(projects, sizeof projects, "/tmp/OpenPhysicsAI-Projects");
            snprintf(local.results, sizeof local.results, "%s/lab", projects);
        }
        snprintf(local.runs, sizeof local.runs, "%s/agent-runs", local.results);
        if (!campaigns[0]) {
            char projects[NV_PATH_MAX];
            if (!op_projects_dir(projects, sizeof projects, NULL)) snprintf(projects, sizeof projects, "/tmp/OpenPhysicsAI-Projects");
            snprintf(campaigns, sizeof campaigns, "%s/campaigns", projects);
        }
        local.campaign = campaign_new(campaigns, local.lab[0] ? local.results : "");
        if (emb.engine) campaign_set_workspace(local.campaign, ec.workspace);
        /* the read roots of an answer's pictures: the embedded engine's workspace, the lab results folder (with the
         * --allow-read, --allow-write and --workspace folders added above) */
        if (emb.engine) add_read_root(&local, ec.workspace);
        if (local.lab[0]) add_read_root(&local, local.results);
        local.inner = be;
        be.list_ops = local_list;
        be.call_op = local_call;
        be.explain_unknown = local_explain;
        be.ctx = &local;
        be.instructions = glue_instructions(&local);
    }
    McpSession *s = mcp_session_create(&be);
    LineReader rd;
    line_reader_init(&rd, STDIN_FILENO, (size_t)64 << 20);
    int status = 0;
    for (;;) {
        char *line;
        size_t n;
        int r = line_reader_next(&rd, -1, &line, &n);
        if (r == -1) break;
        char *resp = NULL;
        size_t rlen = 0;
        if (r == -2) {
            static const char TOO_BIG[] = "{\"jsonrpc\":\"2.0\",\"id\":null,\"error\":{\"code\":-32600,\"message\":\"Invalid Request: message exceeds 67108864 bytes\"}}";
            resp = strdup(TOO_BIG);
            rlen = sizeof TOO_BIG - 1;
        } else if (r == 1) {
            size_t k = 0;
            while (k < n && (line[k] == ' ' || line[k] == '\t')) k++;
            if (k == n) continue; /* blank line */
            resp = mcp_handle_text(s, line, n, &rlen);
        }
        if (!resp) continue;
        char *msg = realloc(resp, rlen + 1);
        if (!msg) {
            free(resp);
            status = 1;
            break;
        }
        msg[rlen] = '\n';
        bool ok = net_write_all(proto_fd, msg, rlen + 1, 120000);
        free(msg);
        if (!ok) {
            status = 1;
            break;
        }
    }
    line_reader_free(&rd);
    mcp_session_destroy(s);
    if (br.client) ctl_close(br.client);
    if (emb.engine) engine_destroy(emb.engine);
    campaign_free(local.campaign);
    close(proto_fd);
    return status;
}
