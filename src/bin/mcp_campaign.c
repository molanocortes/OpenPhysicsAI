/* mcp_campaign.c - see mcp_campaign.h. */
#include "mcp_campaign.h"

#include <dirent.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#include "../core/base64.h"
#include "../core/paths.h"
#include "../core/sha256.h"
#include "../ctl/engine.h"
#include "../lab/labio.h"
#include "mcp_labview.h"

const char *const CAMPAIGN_TOOLS[CAMPAIGN_NTOOLS][4] = {
    {"campaign_start", "Start a design campaign's record",
     "Opens a campaign: a folder that records the work from here on, for the report and for whoever comes after. Every "
     "tool call is written to its events.jsonl with the stage it belongs to (cad, flow, thermal, structural, modal, "
     "print, report, other: inferred from the tool, the lab domain, the analysis or the job it reads), the iteration, its "
     "arguments, whether it succeeded, how long it took, a capped copy of its result, the files the result names with "
     "their SHA-256, and every PNG picture the result carries, saved in images/. Call it once at the start of a design "
     "task (title: a few words; brief: the request in the person's words and the constraints known). root: an absolute "
     "folder for the campaign (by default the projects folder's campaigns/). resume: the id of a campaign made before, to "
     "go on recording into it. Another campaign_start ends the open one.",
     "{\"type\":\"object\",\"properties\":{\"title\":{\"type\":\"string\",\"minLength\":1,\"maxLength\":200},"
     "\"brief\":{\"type\":\"string\",\"maxLength\":20000},\"root\":{\"type\":\"string\"},\"resume\":{\"type\":"
     "\"string\",\"pattern\":\"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$\"}},\"additionalProperties\":false}"},
    {"campaign_note", "Record a finding or a decision",
     "Writes the agent's own entry into the open campaign: what was found (text), the numbers it rests on, each with its "
     "unit and its state (computed, measured, assumed, target, demonstration...); a number computed by a tool call can name it "
     "(source_seq: the recorded call's seq, or source_tool: its tool name), so that a state above demonstration is checked "
     "against that tool's verification states instead of the note's own; and the decision taken (\"thicken the "
     "throat wall to 1.2 mm\"). iteration sets the design iteration that this note and the calls after it belong to "
     "(0, 1, 2...); stage sets the stage of the note, and of later calls whose stage cannot be told from the tool alone "
     "(project, material, mesh and boundary setup).",
     "{\"type\":\"object\",\"properties\":{\"text\":{\"type\":\"string\",\"minLength\":1,\"maxLength\":20000},"
     "\"stage\":{\"type\":\"string\",\"enum\":[\"cad\",\"flow\",\"thermal\",\"structural\",\"modal\",\"print\",\"report\","
     "\"other\"]},\"iteration\":{\"type\":\"integer\",\"minimum\":0},\"numbers\":{\"type\":\"object\",\"additionalProperties\":"
     "{\"type\":\"object\",\"properties\":{\"value\":{\"type\":\"number\"},\"unit\":{\"type\":\"string\",\"minLength\":1},"
     "\"state\":{\"type\":\"string\",\"minLength\":1},\"source_tool\":{\"type\":\"string\",\"minLength\":1,\"maxLength\":80},"
     "\"source_seq\":{\"type\":\"integer\",\"minimum\":1}},\"required\":[\"value\",\"unit\",\"state\"],\"additionalProperties\":"
     "false}},\"decision\":{\"type\":\"string\",\"maxLength\":4000}},\"required\":[\"text\"],\"additionalProperties\":false}"},
    {"campaign_status", "The open campaign",
     "Whether a campaign is open; its id, folder, title, iteration, the number of events and pictures recorded, the calls "
     "per stage and the last few events. With none open, the campaigns in the default folder, newest first.",
     "{\"type\":\"object\",\"properties\":{},\"additionalProperties\":false}"},
    {"campaign_report", "Make and check a campaign's report",
     "Makes the open campaign's report (or that of campaign, an id, in root, an absolute folder of campaigns: by default the "
     "folder campaign_start uses) and checks it, as tools/campaign/report.py, dossier.py and check.py do from a shell "
     "(docs/campaign.md): report.md with its plots and the one-page dossier.png in the campaign's report/ folder, then "
     "every number of them traced back to the event it came from, every picture and file hashed again, every claimed "
     "verification state held against docs/map/states.json. Answers with the paths, the check's summary (traced, "
     "untraced, failures...), its first 20 failures and passed, and the dossier as a picture. Not recorded in the "
     "campaign. Seconds on a small campaign, up to minutes on a large one.",
     "{\"type\":\"object\",\"properties\":{\"campaign\":{\"type\":\"string\",\"pattern\":\"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$\"},"
     "\"root\":{\"type\":\"string\"}},\"additionalProperties\":false}"},
};

static const char *const STAGES[] = {"cad", "flow", "thermal", "structural", "modal", "print", "report", "other"};
enum { NSTAGES = 8, MAX_JOBS = 256, MAX_HASHES = 64, MAX_FILES = 24, STR_CAP = 2000, RESULT_CAP = 48 * 1024 };

struct Campaign {
    char default_root[1024], lab_results[1100], workspace[1100];
    bool open;
    char root[1024], id[160], folder[1300], title[400];
    /* the real paths of the three roots a recorded file can lie under (recorded_path), resolved when each is set, or
     * when first needed if it did not exist yet; empty while unresolved */
    char folder_real[NV_PATH_MAX], lab_results_real[NV_PATH_MAX], workspace_real[NV_PATH_MAX];
    long long seq, images;
    long long iteration; /* -1: none set */
    char stage[16];      /* set by a note: the stage of calls that cannot be told from the tool */
    struct { char id[96]; char stage[16]; } jobs[MAX_JOBS];
    int njobs, jobs_next;
    char last_job_stage[16];
    struct { char path[1024]; long long size, mtime; char sha[65]; } hashes[MAX_HASHES];
    int hash_next;
    long long per_stage[NSTAGES];
};

/* a root's real path (symbolic links resolved: on macOS a folder named under /var is /private/var), or "" when the root
 * is not set or does not exist yet */
static void resolve_root(const char *given, char *real, size_t cap) {
    if (!given[0] || !path_real(given, real, cap)) real[0] = 0;
}

Campaign *campaign_new(const char *default_root, const char *lab_results) {
    Campaign *c = calloc(1, sizeof *c);
    if (!c) return NULL;
    snprintf(c->default_root, sizeof c->default_root, "%s", default_root ? default_root : "");
    snprintf(c->lab_results, sizeof c->lab_results, "%s", lab_results ? lab_results : "");
    resolve_root(c->lab_results, c->lab_results_real, sizeof c->lab_results_real);
    c->iteration = -1;
    return c;
}

void campaign_set_workspace(Campaign *c, const char *workspace) {
    if (!c) return;
    snprintf(c->workspace, sizeof c->workspace, "%s", workspace ? workspace : "");
    resolve_root(c->workspace, c->workspace_real, sizeof c->workspace_real);
}

void campaign_free(Campaign *c) { free(c); }

bool campaign_is_tool(const char *name) {
    for (int i = 0; i < CAMPAIGN_NTOOLS; i++)
        if (!strcmp(CAMPAIGN_TOOLS[i][0], name)) return true;
    return false;
}

bool campaign_is_open(const Campaign *c) { return c && c->open; }

static JsonValue *ok_with(JsonValue *value) {
    JsonValue *o = json_object();
    json_set_bool(o, "ok", true);
    json_set(o, "value", value);
    return o;
}

static JsonValue *fail(const char *code, const char *msg, const char *hint) {
    JsonValue *o = json_object(), *e;
    json_set_bool(o, "ok", false);
    e = json_set_object(o, "error");
    json_set_string(e, "code", code);
    json_set_string(e, "message", msg);
    if (hint) json_set_string(e, "hint", hint);
    return o;
}

static void utc_now(char *out, size_t cap, bool compact) {
    struct timespec t;
    clock_gettime(CLOCK_REALTIME, &t);
    struct tm tm;
    gmtime_r(&t.tv_sec, &tm);
    if (compact) strftime(out, cap, "%Y%m%d-%H%M%S", &tm);
    else {
        char s[32];
        strftime(s, sizeof s, "%Y-%m-%dT%H:%M:%S", &tm);
        snprintf(out, cap, "%s.%03ldZ", s, t.tv_nsec / 1000000);
    }
}

static bool mkdirs(const char *path) {
    char p[1300];
    snprintf(p, sizeof p, "%s", path);
    for (char *s = p + 1; *s; s++)
        if (*s == '/') {
            *s = 0;
            if (mkdir(p, 0755) != 0 && errno != EEXIST) return false;
            *s = '/';
        }
    return mkdir(p, 0755) == 0 || errno == EEXIST;
}

static int stage_index(const char *s) {
    for (int i = 0; i < NSTAGES; i++)
        if (!strcmp(STAGES[i], s)) return i;
    return -1;
}

/* ---- the stage of a call ---- */

/* a lab domain's stage; the kernel's by its equations (elasticity: structural, else heat or own fields: thermal) */
static const char *domain_stage(const char *d, const JsonValue *sc) {
    if (!d) return NULL;
    if (!strcmp(d, "flow") || !strcmp(d, "gas") || !strcmp(d, "water") || !strcmp(d, "fire")) return "flow";
    if (!strcmp(d, "heat")) return "thermal";
    if (!strcmp(d, "melt")) return "print";
    if (!strcmp(d, "impact") || !strcmp(d, "fracture") || !strcmp(d, "sheet") || !strcmp(d, "mechanism")) return "structural";
    if (!strcmp(d, "kernel")) {
        const JsonValue *ph = json_get(sc, "physics");
        for (size_t i = 0; i < json_len(ph); i++)
            if (json_str(json_at(ph, i)) && !strcmp(json_str(json_at(ph, i)), "elasticity")) return "structural";
        return "thermal";
    }
    return "other";
}

/* the stage of a lab result or scenario by its name (agent-runs/NAME.json, else NAME.lab's header) or a .lab path */
static const char *lab_stage(Campaign *c, const char *name) {
    if (!name || !name[0]) return NULL;
    char p[1400];
    const char *st = NULL;
    size_t n = strlen(name);
    if (!(n > 4 && !strcmp(name + n - 4, ".lab")) && c->lab_results[0] && !strchr(name, '/')) {
        snprintf(p, sizeof p, "%s/agent-runs/%s.json", c->lab_results, name);
        JsonValue *j = json_read_file(p, 16u << 20, NULL);
        if (j) st = domain_stage(json_get_str(j, "domain", NULL), j);
        json_free(j);
        if (st) return st;
    }
    if (!labview_result_path(c->lab_results, name, p, sizeof p)) return NULL;
    char err[128];
    LabFile *lf = lab_open(p, err, sizeof err);
    if (!lf) return NULL;
    JsonValue *h = json_parse(lab_header(lf), strlen(lab_header(lf)), NULL, NULL);
    st = domain_stage(json_get_str(h, "domain", NULL), json_get(h, "scenario"));
    json_free(h);
    lab_close_file(lf);
    return st;
}

static const char *job_stage(Campaign *c, const char *job) {
    for (int i = 0; job && i < c->njobs; i++)
        if (!strcmp(c->jobs[i].id, job)) return c->jobs[i].stage;
    return NULL;
}

static bool starts(const char *s, const char *prefix) { return !strncmp(s, prefix, strlen(prefix)); }

const char *campaign_stage(Campaign *c, const char *tool, const JsonValue *args, const JsonValue *result) {
    const JsonValue *value = json_get(result, "value");
    const char *st = NULL;
    if (starts(tool, "cad_") || starts(tool, "geometry_")) return "cad";
    if (strstr(tool, "report")) return "report";
    if (!strcmp(tool, "lab_run")) st = domain_stage(json_get_str(json_get(args, "scenario"), "domain", NULL), json_get(args, "scenario"));
    else if (!strcmp(tool, "lab_change")) st = lab_stage(c, json_get_str(value, "name", NULL)), st = st ? st : lab_stage(c, json_get_str(args, "base", NULL));
    else if (!strcmp(tool, "lab_run_status") || !strcmp(tool, "lab_scenario_get")) st = lab_stage(c, json_get_str(args, "name", NULL));
    else if (!strcmp(tool, "lab_render") || !strcmp(tool, "lab_probe")) st = lab_stage(c, json_get_str(args, "result", NULL));
    else if (!strcmp(tool, "analysis_run")) {
        const char *a = json_get_str(args, "analysis", "static_structural");
        st = !strcmp(a, "transient_thermal") || !strcmp(a, "conjugate_heat_transfer") ? "thermal" : "structural";
    } else if (!strcmp(tool, "topology_optimize") || starts(tool, "study_")) st = "structural";
    else if (!strcmp(tool, "mech_modal_run") || !strcmp(tool, "mech_vibration_query")) st = "modal";
    else if (starts(tool, "lpbf_") || !strcmp(tool, "mech_print_run") || !strcmp(tool, "print_slice")) st = "print";
    /* the outside engines (docs/engines.md): OpenFOAM flow, Code_Aster structure, MOOSE heat with elasticity */
    else if (!strcmp(tool, "flow_foam")) st = "flow";
    else if (!strcmp(tool, "struct_aster") || !strcmp(tool, "lab_moose")) st = "structural";
    /* the nozzle design chain (docs/lab/nozzle-design.md, nozzle-flow.md): the sizing gives the contour cad_part takes,
     * the flow gives thrust and wall pressures, the wall loads go to the structure */
    else if (!strcmp(tool, "nozzle_design")) st = "cad";
    else if (!strcmp(tool, "nozzle_flow")) st = "flow";
    else if (!strcmp(tool, "nozzle_wall_loads")) st = "structural";
    /* a design sweep (docs/design-sweep.md) belongs where its template's first step does */
    else if (!strcmp(tool, "design_sweep")) {
        const JsonValue *first = json_at(json_get(args, "template"), 0);
        const char *t = json_get_str(first, "tool", NULL);
        if (t && strcmp(t, "design_sweep")) st = campaign_stage(c, t, json_get(first, "args"), NULL);
    }
    else if (starts(tool, "results_") || starts(tool, "job_") || !strcmp(tool, "topology_result") || !strcmp(tool, "mech_results_query")) {
        st = job_stage(c, json_get_str(args, "job_id", NULL));
        if (!st && c->last_job_stage[0]) st = c->last_job_stage;
    } else if (!strcmp(tool, "view_render") || !strcmp(tool, "view_pick")) st = c->last_job_stage[0] ? c->last_job_stage : "cad";
    if (st) return st;
    return c->stage[0] ? c->stage : "other";
}

/* ---- the copies that go into an event ---- */

static JsonValue *truncated_string(const char *s, size_t n) {
    if (n <= STR_CAP) return json_stringn(s, n);
    size_t k = STR_CAP;
    while (k > 0 && ((unsigned char)s[k] & 0xC0) == 0x80) k--; /* never cut a UTF-8 character */
    char tail[64];
    snprintf(tail, sizeof tail, " ... (%zu characters in all)", n);
    char *b = malloc(k + sizeof tail);
    if (!b) return json_string("(left out)");
    memcpy(b, s, k);
    snprintf(b + k, sizeof tail, "%s", tail);
    JsonValue *v = json_string(b);
    free(b);
    return v;
}

/* a copy with long strings truncated; with cap_arrays, long lists shortened and deep levels left out */
static JsonValue *capped(const JsonValue *v, bool cap_arrays, int depth) {
    if (!v) return json_null();
    switch (v->type) {
    case JSON_STRING: return truncated_string(v->u.string.ptr, v->u.string.len);
    case JSON_ARRAY: {
        if (cap_arrays && depth > 10) return json_string("(deeper levels left out)");
        JsonValue *a = json_array();
        size_t n = json_len(v), keep = cap_arrays && n > 50 ? 50 : n;
        for (size_t i = 0; i < keep; i++) json_push(a, capped(json_at(v, i), cap_arrays, depth + 1));
        if (keep < n) json_push(a, json_stringf("... %zu more entries left out", n - keep));
        return a;
    }
    case JSON_OBJECT: {
        if (cap_arrays && depth > 10) return json_string("(deeper levels left out)");
        JsonValue *o = json_object();
        for (size_t i = 0; i < json_len(v); i++) json_set(o, json_key_at(v, i), capped(json_value_at(v, i), cap_arrays, depth + 1));
        return o;
    }
    default: return json_clone(v);
    }
}

/* the result's subset kept in the event: images without their bytes, strings and lists capped, at most RESULT_CAP bytes */
static JsonValue *result_subset(const JsonValue *res) {
    JsonValue *o = json_object();
    for (size_t i = 0; i < json_len(res); i++) {
        const char *k = json_key_at(res, i);
        const JsonValue *v = json_value_at(res, i);
        if (!strcmp(k, "images")) {
            JsonValue *a = json_set_array(o, "images");
            for (size_t m = 0; m < json_len(v); m++) {
                const JsonValue *im = json_at(v, m);
                JsonValue *x = json_object();
                json_set_string(x, "name", json_get_str(im, "name", ""));
                json_set_string(x, "mime_type", json_get_str(im, "mime_type", ""));
                if (json_get_str(im, "caption", NULL)) json_set_string(x, "caption", json_get_str(im, "caption", ""));
                json_push(a, x);
            }
        } else json_set(o, k, capped(v, true, 0));
    }
    size_t n = 0;
    char *text = json_dump(o, 0, &n, NULL);
    free(text);
    const JsonValue *value = json_get(o, "value");
    if (n > RESULT_CAP && value) { /* too big: the value's scalars and the names of its parts */
        JsonValue *small = json_object(), *keys = json_set_array(small, "keys");
        json_set_string(small, "left_out", "the value was too large for the record; its scalar members and keys are kept");
        json_set_int(small, "bytes", (long long)n);
        if (value->type == JSON_ARRAY) json_set_int(small, "entries", (long long)json_len(value)); /* a list has no keys */
        for (size_t i = 0; value->type == JSON_OBJECT && i < json_len(value); i++) {
            const JsonValue *x = json_value_at(value, i);
            json_push(keys, json_string(json_key_at(value, i)));
            if (x->type != JSON_ARRAY && x->type != JSON_OBJECT) json_set(small, json_key_at(value, i), json_clone(x));
        }
        json_set(o, "value", small);
    }
    return o;
}

static const char *file_sha(Campaign *c, const char *path, const struct stat *st) {
    long long mt = (long long)st->st_mtime;
    for (int i = 0; i < MAX_HASHES; i++)
        if (c->hashes[i].sha[0] && !strcmp(c->hashes[i].path, path) && c->hashes[i].size == (long long)st->st_size && c->hashes[i].mtime == mt)
            return c->hashes[i].sha;
    int k = c->hash_next++ % MAX_HASHES;
    if (!sha256_file(path, c->hashes[k].sha, NULL)) return c->hashes[k].sha[0] = 0, NULL;
    snprintf(c->hashes[k].path, sizeof c->hashes[k].path, "%s", path);
    c->hashes[k].size = (long long)st->st_size, c->hashes[k].mtime = mt;
    return c->hashes[k].sha;
}

/* the length of root when path lies under it (at a path boundary), else 0; a trailing slash of root is ignored */
static size_t under_root(const char *path, const char *root) {
    size_t n = strlen(root);
    while (n > 1 && root[n - 1] == '/') n--;
    if (n == 0 || n >= strlen(path) || strncmp(path, root, n) || path[n] != '/') return 0;
    return n;
}

/* the part of a file's path below a root when the file lies under it: as the file and the root are named, else by their
 * real paths (absreal, the file's real path, or NULL); NULL when it does not lie under the root. *depth is the length of
 * the root's real path (of the root as named while that is unresolved), which orders two roots one inside the other. */
static const char *below_root(const char *abs, const char *absreal, const char *given, char *real, size_t cap, size_t *depth) {
    *depth = 0;
    if (!given[0]) return NULL;
    if (!real[0]) resolve_root(given, real, cap);
    *depth = real[0] ? strlen(real) : strlen(given);
    size_t n = under_root(abs, given);
    if (n) return abs + n + 1;
    if (absreal && real[0] && (n = under_root(absreal, real))) return absreal + n + 1;
    return NULL;
}

/* how a file is recorded (docs/campaign.md, "Relocatable paths"): under the campaign folder, relative to it; under the lab's
 * results folder or the engine's workspace, relative to that root with its name in "root" (the roots are named once, in
 * campaign.json's file_roots); anywhere else, absolute. "Under" is decided on the paths as named and, failing that, on the
 * real paths of the file and of the roots (TASKS.md T26: the engine names its files by their real paths, while a root may
 * be given through a symbolic link, as a temporary folder under /var is on macOS); a relative path read off the real paths
 * is relative to the root as named all the same, since both name one folder. Returns the path to write (abs itself, or a
 * copy in buf) and sets *root to the root's name or NULL. */
static const char *recorded_path(Campaign *c, const char *abs, char *buf, size_t cap, const char **root) {
    *root = NULL;
    char absreal[NV_PATH_MAX];
    const char *ar = path_real(abs, absreal, sizeof absreal) ? absreal : NULL;
    size_t df, dl, dw;
    const char *rel = below_root(abs, ar, c->folder, c->folder_real, sizeof c->folder_real, &df);
    if (rel) return snprintf(buf, cap, "%s", rel), buf;
    const char *rl = below_root(abs, ar, c->lab_results, c->lab_results_real, sizeof c->lab_results_real, &dl);
    const char *rw = below_root(abs, ar, c->workspace, c->workspace_real, sizeof c->workspace_real, &dw);
    if (rl && (!rw || dl >= dw)) return *root = "lab_results", snprintf(buf, cap, "%s", rl), buf; /* the deeper of two roots */
    if (rw) return *root = "workspace", snprintf(buf, cap, "%s", rw), buf;
    return abs;
}

/* the files the result names that exist (absolute paths of regular files up to 1 GB), with their SHA-256 */
static void collect_files(Campaign *c, const JsonValue *v, JsonValue *list, int depth) {
    if (!v || depth > 8 || json_len(list) >= MAX_FILES) return;
    if (v->type == JSON_STRING) {
        const char *s = v->u.string.ptr;
        struct stat st;
        if (s[0] != '/' || v->u.string.len >= 1024 || strlen(s) != v->u.string.len || stat(s, &st) != 0 || !S_ISREG(st.st_mode) ||
            st.st_size > (1LL << 30))
            return;
        const char *root;
        char recbuf[NV_PATH_MAX];
        const char *rec = recorded_path(c, s, recbuf, sizeof recbuf, &root);
        for (size_t i = 0; i < json_len(list); i++)
            if (!strcmp(json_get_str(json_at(list, i), "path", ""), rec) && !strcmp(json_get_str(json_at(list, i), "root", ""), root ? root : ""))
                return;
        const char *sha = file_sha(c, s, &st);
        if (!sha) return;
        JsonValue *f = json_object();
        json_set_string(f, "path", rec);
        if (root) json_set_string(f, "root", root);
        json_set_string(f, "sha256", sha);
        json_push(list, f);
        return;
    }
    for (size_t i = 0; i < json_len(v); i++)
        collect_files(c, v->type == JSON_OBJECT ? json_value_at(v, i) : json_at(v, i), list, depth + 1);
}

enum { MAX_PATH_PICS = 16 };

/* copies the PNG at abs into images/<seq>_<tool>[_k].png (the first without a suffix) and appends its record to list */
static bool copy_png(Campaign *c, long long seq, const char *tool, const char *abs, const char *caption, int *k, JsonValue *list) {
    static const unsigned char PNG[8] = {0x89, 'P', 'N', 'G', '\r', '\n', 0x1a, '\n'};
    struct stat sb;
    if (abs[0] != '/' || stat(abs, &sb) != 0 || !S_ISREG(sb.st_mode) || sb.st_size <= 8 || sb.st_size >= (32 << 20)) return false;
    FILE *in = fopen(abs, "rb");
    unsigned char *b = in ? malloc((size_t)sb.st_size) : NULL;
    size_t n = b ? fread(b, 1, (size_t)sb.st_size, in) : 0;
    if (in) fclose(in);
    bool done = false;
    if (b && n == (size_t)sb.st_size && !memcmp(b, PNG, 8)) {
        char rel[300], path[1700], sha[65];
        if (*k == 0) snprintf(rel, sizeof rel, "images/%lld_%s.png", seq, tool);
        else snprintf(rel, sizeof rel, "images/%lld_%s_%d.png", seq, tool, *k + 1);
        snprintf(path, sizeof path, "%s/%s", c->folder, rel);
        FILE *f = fopen(path, "wb");
        bool ok = f && fwrite(b, 1, n, f) == n;
        if (f && fclose(f) != 0) ok = false;
        if (ok) {
            sha256_hex_of(b, n, sha);
            JsonValue *o = json_object();
            json_set_string(o, "path", rel);
            json_set_string(o, "sha256", sha);
            json_set_string(o, "caption", caption);
            json_push(list, o);
            c->images++;
            (*k)++;
            done = true;
        }
    }
    free(b);
    return done;
}

/* walks a value for the keys that name a picture by its path ("preview_png", "render"), in key order, each path once, at
 * most max; where says where in the value the path was (files.preview_png, history[2].render) */
static void walk_pictures(const JsonValue *v, const char *where, int depth, CampaignPicture *out, int max, int *n) {
    if (!v || depth > 8 || *n >= max || (v->type != JSON_OBJECT && v->type != JSON_ARRAY)) return;
    for (size_t i = 0; i < json_len(v) && *n < max; i++) {
        char w[200];
        const JsonValue *child = v->type == JSON_OBJECT ? json_value_at(v, i) : json_at(v, i);
        if (v->type == JSON_OBJECT) snprintf(w, sizeof w, "%s%s%.60s", where, where[0] ? "." : "", json_key_at(v, i));
        else snprintf(w, sizeof w, "%s[%zu]", where, i);
        const char *key = v->type == JSON_OBJECT ? json_key_at(v, i) : NULL;
        if (key && child && child->type == JSON_STRING && (!strcmp(key, "preview_png") || !strcmp(key, "render"))) {
            const char *abs = child->u.string.ptr;
            bool dup = false;
            for (int j = 0; j < *n && !dup; j++) dup = !strcmp(out[j].path, abs);
            if (dup || strlen(abs) >= sizeof out[0].path) continue;
            snprintf(out[*n].path, sizeof out[*n].path, "%s", abs);
            snprintf(out[*n].where, sizeof out[*n].where, "%s", w);
            (*n)++;
        } else {
            walk_pictures(child, w, depth + 1, out, max, n);
        }
    }
}

int campaign_picture_paths(const JsonValue *value, CampaignPicture *out, int max) {
    int n = 0;
    walk_pictures(value, "", 0, out, max, &n);
    return n;
}

/* every PNG the result carries, written to images/<seq>_<tool>[_k].png */
static JsonValue *save_images(Campaign *c, long long seq, const char *tool, const JsonValue *res) {
    JsonValue *list = json_array();
    const JsonValue *imgs = json_get(res, "images");
    int k = 0;
    for (size_t i = 0; i < json_len(imgs); i++) {
        const JsonValue *im = json_at(imgs, i);
        const char *data = json_get_str(im, "data", NULL);
        size_t n = 0;
        unsigned char *b = data ? base64_decode(data, strlen(data), &n) : NULL;
        static const unsigned char PNG[8] = {0x89, 'P', 'N', 'G', '\r', '\n', 0x1a, '\n'};
        if (!b || n < 8 || memcmp(b, PNG, 8)) {
            free(b);
            continue;
        }
        char rel[300], path[1700], sha[65];
        k++;
        if (k == 1) snprintf(rel, sizeof rel, "images/%lld_%s.png", seq, tool);
        else snprintf(rel, sizeof rel, "images/%lld_%s_%d.png", seq, tool, k);
        snprintf(path, sizeof path, "%s/%s", c->folder, rel);
        FILE *f = fopen(path, "wb");
        bool ok = f && fwrite(b, 1, n, f) == n;
        if (f && fclose(f) != 0) ok = false;
        if (ok) {
            sha256_hex_of(b, n, sha);
            JsonValue *o = json_object();
            json_set_string(o, "path", rel);
            json_set_string(o, "sha256", sha);
            const char *cap = json_get_str(im, "caption", NULL);
            json_set_string(o, "caption", cap ? cap : json_get_str(im, "name", tool));
            json_push(list, o);
            c->images++;
        }
        free(b);
    }
    /* a picture the result names by its path instead of carrying it (cad_part's and cad_check's files.preview_png, the
     * history[].render and compensated_stl.render of lpbf_compensate's result): copied into images/ the same way, so that
     * the report shows those stages' pictures and not only their hashes */
    if (k == 0) {
        CampaignPicture pics[MAX_PATH_PICS];
        int n = campaign_picture_paths(json_get(res, "value"), pics, MAX_PATH_PICS);
        for (int i = 0; i < n; i++) {
            char cap[300];
            snprintf(cap, sizeof cap, "%s picture (%s)", tool, pics[i].where);
            copy_png(c, seq, tool, pics[i].path, cap, &k, list);
        }
    }
    return list;
}

static bool append_event(Campaign *c, JsonValue *ev) {
    size_t n = 0;
    char *text = json_dump(ev, 0, &n, NULL);
    char path[1400];
    snprintf(path, sizeof path, "%s/events.jsonl", c->folder);
    FILE *f = text ? fopen(path, "a") : NULL;
    bool ok = f && fwrite(text, 1, n, f) == n && fputc('\n', f) != EOF;
    if (f && fclose(f) != 0) ok = false;
    free(text);
    return ok;
}

static JsonValue *event_head(Campaign *c, const char *kind, const char *tool, const char *stage) {
    char t[40];
    utc_now(t, sizeof t, false);
    JsonValue *ev = json_object();
    json_set_int(ev, "seq", ++c->seq);
    json_set_string(ev, "time_utc", t);
    json_set_string(ev, "kind", kind);
    json_set_string(ev, "tool", tool);
    json_set_string(ev, "stage", stage);
    json_set(ev, "iteration", c->iteration >= 0 ? json_number((double)c->iteration) : json_null());
    int si = stage_index(stage);
    if (si >= 0) c->per_stage[si]++;
    return ev;
}

void campaign_record(Campaign *c, const char *tool, const JsonValue *args, const JsonValue *result, const char *err, double duration_s) {
    campaign_record_for(c, tool, args, result, err, duration_s, tool, args);
}

void campaign_record_for(Campaign *c, const char *tool, const JsonValue *args, const JsonValue *result, const char *err, double duration_s,
                         const char *stage_tool, const JsonValue *stage_args) {
    if (!c || !c->open) return;
    const char *stage = campaign_stage(c, stage_tool ? stage_tool : tool, stage_tool ? stage_args : args, result);
    /* a job started here: the stage of the calls that read it later */
    const char *job = json_get_str(json_get(result, "value"), "job_id", NULL);
    if (job && json_get_bool(result, "ok", false) && strlen(job) < sizeof c->jobs[0].id) {
        int k = c->njobs < MAX_JOBS ? c->njobs++ : c->jobs_next++ % MAX_JOBS;
        snprintf(c->jobs[k].id, sizeof c->jobs[k].id, "%s", job);
        snprintf(c->jobs[k].stage, sizeof c->jobs[k].stage, "%s", stage);
        snprintf(c->last_job_stage, sizeof c->last_job_stage, "%s", stage);
    }
    JsonValue *ev = event_head(c, "call", tool, stage);
    json_set(ev, "args", args ? capped(args, false, 0) : json_object());
    bool ok = result && json_get_bool(result, "ok", false);
    json_set_bool(ev, "ok", ok);
    json_set_number(ev, "duration_s", round(duration_s * 1000) / 1000);
    if (result) json_set(ev, "result", result_subset(result));
    else {
        JsonValue *r = json_set_object(ev, "result"), *e;
        json_set_bool(r, "ok", false);
        e = json_set_object(r, "error");
        json_set_string(e, "code", "BACKEND_UNAVAILABLE");
        json_set_string(e, "message", err ? err : "");
    }
    json_set(ev, "images", result ? save_images(c, c->seq, tool, result) : json_array());
    JsonValue *files = json_array();
    if (result) collect_files(c, json_get(result, "value"), files, 0);
    json_set(ev, "files", files);
    char text[1200] = "";
    if (!result) snprintf(text, sizeof text, "BACKEND_UNAVAILABLE: %s", err ? err : "");
    else if (!ok) {
        const JsonValue *e = json_get(result, "error");
        snprintf(text, sizeof text, "%s: %s", json_get_str(e, "code", "ERROR"), json_get_str(e, "message", ""));
    }
    json_set_string(ev, "text", text);
    json_set_object(ev, "numbers");
    json_set_string(ev, "decision", "");
    if (!append_event(c, ev)) fprintf(stderr, "openphysics-mcp: cannot append to the campaign's events.jsonl in %s\n", c->folder);
    json_free(ev);
}

/* ---- the campaign's own tools ---- */

static bool safe_id(const char *s) {
    size_t n = strlen(s);
    if (!n || n > 128 || s[0] == '.') return false;
    for (size_t i = 0; i < n; i++)
        if (!((s[i] >= 'a' && s[i] <= 'z') || (s[i] >= 'A' && s[i] <= 'Z') || (s[i] >= '0' && s[i] <= '9') || s[i] == '-' || s[i] == '_' || s[i] == '.'))
            return false;
    return !strstr(s, "..");
}

/* an open campaign's counters from its events.jsonl: the last seq, the iteration and the note's stage, calls per stage */
static void resume_counts(Campaign *c) {
    char path[1400];
    snprintf(path, sizeof path, "%s/events.jsonl", c->folder);
    FILE *f = fopen(path, "r");
    if (!f) return;
    char *line = NULL;
    size_t cap = 0;
    ssize_t n;
    while ((n = getline(&line, &cap, f)) > 0) {
        JsonValue *ev = json_parse(line, (size_t)n, NULL, NULL);
        if (!ev) continue;
        long long s = json_get_int(ev, "seq", 0);
        if (s > c->seq) c->seq = s;
        const JsonValue *it = json_get(ev, "iteration");
        if (it && it->type == JSON_NUMBER) c->iteration = (long long)it->u.number;
        int si = stage_index(json_get_str(ev, "stage", ""));
        if (si >= 0) c->per_stage[si]++;
        c->images += (long long)json_len(json_get(ev, "images"));
        if (!strcmp(json_get_str(ev, "kind", ""), "note") && json_get_str(json_get(ev, "args"), "stage", NULL))
            snprintf(c->stage, sizeof c->stage, "%s", json_get_str(json_get(ev, "args"), "stage", ""));
        json_free(ev);
    }
    free(line);
    fclose(f);
}

static void reset(Campaign *c) {
    c->open = false;
    c->seq = c->images = 0;
    c->iteration = -1;
    c->stage[0] = c->last_job_stage[0] = 0;
    c->njobs = c->jobs_next = 0;
    memset(c->per_stage, 0, sizeof c->per_stage);
}

/* campaign.json's file_roots: where this machine keeps the roots that recorded file paths are relative to (named once;
 * docs/campaign.md, "Relocatable paths"). Written at the start and refreshed on a resume, so a campaign taken to another
 * machine names that machine's roots from the first call recorded there. Absent without a lab results folder and workspace. */
static void set_file_roots(const Campaign *c, JsonValue *cj) {
    if (!c->lab_results[0] && !c->workspace[0]) return;
    JsonValue *fr = json_object();
    if (c->workspace[0]) json_set_string(fr, "workspace", c->workspace);
    if (c->lab_results[0]) json_set_string(fr, "lab_results", c->lab_results);
    json_set(cj, "file_roots", fr);
}

static JsonValue *start(Campaign *c, const JsonValue *args) {
    const char *title = json_get_str(args, "title", ""), *brief = json_get_str(args, "brief", ""), *root = json_get_str(args, "root", NULL);
    const char *resume = json_get_str(args, "resume", NULL);
    char r[1024], id[160], folder[1300], p[1400], msg[1600];
    if (root && root[0] != '/') return fail("INVALID_ARGUMENT", "root: an absolute folder", "leave it out for the projects folder's campaigns/");
    snprintf(r, sizeof r, "%s", root ? root : c->default_root);
    if (!r[0]) return fail("UNAVAILABLE", "no folder for campaigns: give root", NULL);
    if (resume) {
        if (!safe_id(resume)) return fail("INVALID_ARGUMENT", "resume: a campaign id (letters, digits, - _ .)", NULL);
        snprintf(folder, sizeof folder, "%s/%s", r, resume);
        snprintf(p, sizeof p, "%s/campaign.json", folder);
        JsonValue *cj = json_read_file(p, 1u << 20, NULL);
        if (!cj) {
            snprintf(msg, sizeof msg, "no campaign %s in %s", resume, r);
            return fail("NOT_FOUND", msg, "campaign_status lists the campaigns of the default folder");
        }
        reset(c);
        snprintf(c->id, sizeof c->id, "%s", resume);
        snprintf(c->title, sizeof c->title, "%s", json_get_str(cj, "title", ""));
        JsonValue *before = json_clone(cj);
        set_file_roots(c, cj);
        if (!json_equal(before, cj) && !json_write_file(p, cj, JSON_PRETTY))
            fprintf(stderr, "openphysics-mcp: cannot refresh file_roots in %s\n", p);
        json_free(before);
        json_free(cj);
    } else {
        if (!title[0]) return fail("INVALID_ARGUMENT", "title: a few words naming the campaign", NULL);
        if (!mkdirs(r)) {
            snprintf(msg, sizeof msg, "cannot make the folder %s", r);
            return fail("IO_ERROR", msg, NULL);
        }
        char stamp[32], slug[48];
        size_t k = 0;
        utc_now(stamp, sizeof stamp, true);
        for (const char *s = title; *s && k < 40; s++) { /* the title's letters and digits, the rest as single dashes */
            char ch = *s >= 'A' && *s <= 'Z' ? (char)(*s - 'A' + 'a') : *s;
            bool alnum = (ch >= 'a' && ch <= 'z') || (ch >= '0' && ch <= '9');
            if (alnum) slug[k++] = ch;
            else if (k && slug[k - 1] != '-') slug[k++] = '-';
        }
        while (k && slug[k - 1] == '-') k--;
        slug[k] = 0;
        bool made = false;
        for (int n = 1; n < 100 && !made; n++) {
            if (n == 1) snprintf(id, sizeof id, "%s%s%s", stamp, k ? "-" : "", slug);
            else snprintf(id, sizeof id, "%s%s%s-%d", stamp, k ? "-" : "", slug, n);
            snprintf(folder, sizeof folder, "%s/%s", r, id);
            made = mkdir(folder, 0755) == 0;
        }
        snprintf(p, sizeof p, "%s/images", folder);
        if (!made || mkdir(p, 0755) != 0) {
            snprintf(msg, sizeof msg, "cannot make a campaign folder in %s", r);
            return fail("IO_ERROR", msg, NULL);
        }
        JsonValue *cj = json_object();
        char t[40];
        utc_now(t, sizeof t, false);
        json_set_string(cj, "id", id);
        json_set_string(cj, "title", title);
        json_set_string(cj, "brief", brief);
        json_set_string(cj, "created_utc", t);
        json_set_string(cj, "tool_version", "openphysics-mcp " OPENPHYSICS_VERSION);
        set_file_roots(c, cj);
        snprintf(p, sizeof p, "%s/campaign.json", folder);
        bool wrote = json_write_file(p, cj, JSON_PRETTY);
        json_free(cj);
        if (!wrote) return fail("IO_ERROR", "cannot write campaign.json", NULL);
        reset(c);
        snprintf(c->id, sizeof c->id, "%s", id);
        snprintf(c->title, sizeof c->title, "%s", title);
    }
    snprintf(c->root, sizeof c->root, "%s", r);
    snprintf(c->folder, sizeof c->folder, "%s", folder);
    resolve_root(c->folder, c->folder_real, sizeof c->folder_real);
    snprintf(p, sizeof p, "%s/images", folder);
    mkdir(p, 0755);
    if (resume) resume_counts(c);
    c->open = true;
    JsonValue *v = json_object();
    json_set_string(v, "id", c->id);
    json_set_string(v, "folder", c->folder);
    snprintf(p, sizeof p, "%s/events.jsonl", c->folder);
    json_set_string(v, "events", p);
    snprintf(p, sizeof p, "%s/images", c->folder);
    json_set_string(v, "images", p);
    json_set_bool(v, "resumed", resume != NULL);
    json_set_int(v, "events_so_far", c->seq);
    json_set_string(v, "next", "every tool call is recorded from now on; campaign_note records numbers, findings, decisions and the iteration");
    return ok_with(v);
}

static JsonValue *note(Campaign *c, const JsonValue *args) {
    if (!c->open) return fail("NOT_FOUND", "no campaign is open", "campaign_start opens one");
    const char *text = json_get_str(args, "text", "");
    if (!text[0]) return fail("INVALID_ARGUMENT", "text: what was found or decided, in words", NULL);
    const char *stage = json_get_str(args, "stage", NULL);
    if (stage && stage_index(stage) < 0) return fail("INVALID_ARGUMENT", "stage: cad, flow, thermal, structural, modal, print, report or other", NULL);
    const JsonValue *it = json_get(args, "iteration");
    if (it && (!json_is_integer(it) || it->u.number < 0)) return fail("INVALID_ARGUMENT", "iteration: a whole number from 0", NULL);
    const JsonValue *nums = json_get(args, "numbers");
    if (nums && nums->type != JSON_OBJECT) return fail("INVALID_ARGUMENT", "numbers: {\"name\": {\"value\", \"unit\", \"state\"}}", NULL);
    for (size_t i = 0; i < json_len(nums); i++) {
        const JsonValue *n = json_value_at(nums, i), *val = json_get(n, "value");
        char msg[300];
        snprintf(msg, sizeof msg, "numbers.%.80s: {\"value\": a number, \"unit\": its unit (\"1\" when it has none), \"state\": computed, "
                                  "measured, assumed, target, demonstration...}", json_key_at(nums, i));
        if (!val || val->type != JSON_NUMBER || !json_get_str(n, "unit", "")[0] || !json_get_str(n, "state", "")[0]) return fail("INVALID_ARGUMENT", msg, NULL);
        const JsonValue *sq = json_get(n, "source_seq");
        if (sq && (!json_is_integer(sq) || sq->u.number < 1 || sq->u.number > (double)c->seq)) {
            snprintf(msg, sizeof msg, "numbers.%.80s.source_seq: the seq of an earlier recorded call (1 to %lld)", json_key_at(nums, i), c->seq);
            return fail("INVALID_ARGUMENT", msg, "campaign_status lists the last events with their seq");
        }
        if (json_get(n, "source_tool") && !json_get_str(n, "source_tool", "")[0]) return fail("INVALID_ARGUMENT", msg, NULL);
    }
    if (it) c->iteration = (long long)it->u.number;
    if (stage) snprintf(c->stage, sizeof c->stage, "%s", stage);
    JsonValue *ev = event_head(c, "note", "campaign_note", stage ? stage : c->stage[0] ? c->stage : "other");
    json_set(ev, "args", capped(args, false, 0));
    json_set_bool(ev, "ok", true);
    json_set_number(ev, "duration_s", 0);
    json_set_object(ev, "result");
    json_set_array(ev, "images");
    json_set_array(ev, "files");
    json_set(ev, "text", capped(json_get(args, "text"), false, 0));
    JsonValue *nn = json_set_object(ev, "numbers");
    for (size_t i = 0; i < json_len(nums); i++) {
        const JsonValue *n = json_value_at(nums, i);
        JsonValue *o = json_set_object(nn, json_key_at(nums, i));
        json_set_number(o, "value", json_get_num(n, "value", 0));
        json_set_string(o, "unit", json_get_str(n, "unit", ""));
        json_set_string(o, "state", json_get_str(n, "state", ""));
        if (json_get(n, "source_tool")) json_set_string(o, "source_tool", json_get_str(n, "source_tool", ""));
        if (json_get(n, "source_seq")) json_set_int(o, "source_seq", (long long)json_get_num(n, "source_seq", 0));
    }
    json_set_string(ev, "decision", json_get_str(args, "decision", ""));
    long long seq = c->seq;
    const char *st = json_get_str(ev, "stage", "other");
    JsonValue *v = json_object();
    json_set_int(v, "seq", seq);
    json_set_string(v, "stage", st);
    json_set(v, "iteration", c->iteration >= 0 ? json_number((double)c->iteration) : json_null());
    bool ok = append_event(c, ev);
    json_free(ev);
    if (!ok) {
        json_free(v);
        return fail("IO_ERROR", "cannot append to the campaign's events.jsonl", NULL);
    }
    return ok_with(v);
}

static int cmp_desc(const void *a, const void *b) { return strcmp(*(char *const *)b, *(char *const *)a); }

static JsonValue *status(Campaign *c) {
    JsonValue *v = json_object();
    json_set_bool(v, "open", c->open);
    if (!c->open) {
        json_set_string(v, "root", c->default_root);
        JsonValue *list = json_set_array(v, "campaigns");
        DIR *d = c->default_root[0] ? opendir(c->default_root) : NULL;
        char *names[200];
        int n = 0;
        struct dirent *e;
        while (d && (e = readdir(d)) && n < 200) {
            char p[1400];
            snprintf(p, sizeof p, "%s/%s/campaign.json", c->default_root, e->d_name);
            if (e->d_name[0] != '.' && access(p, R_OK) == 0) names[n++] = strdup(e->d_name);
        }
        if (d) closedir(d);
        qsort(names, (size_t)n, sizeof names[0], cmp_desc);
        for (int i = 0; i < n; i++) {
            if (i < 20) json_push(list, json_string(names[i]));
            free(names[i]);
        }
        json_set_string(v, "next", "campaign_start opens one (resume: an id above goes on recording into it)");
        return ok_with(v);
    }
    json_set_string(v, "id", c->id);
    json_set_string(v, "title", c->title);
    json_set_string(v, "folder", c->folder);
    json_set(v, "iteration", c->iteration >= 0 ? json_number((double)c->iteration) : json_null());
    json_set_string(v, "stage_of_setup_calls", c->stage[0] ? c->stage : "other");
    json_set_int(v, "events", c->seq);
    json_set_int(v, "images", c->images);
    JsonValue *ps = json_set_object(v, "events_per_stage");
    for (int i = 0; i < NSTAGES; i++)
        if (c->per_stage[i]) json_set_int(ps, STAGES[i], c->per_stage[i]);
    /* the last events, from the file */
    char path[1400];
    snprintf(path, sizeof path, "%s/events.jsonl", c->folder);
    JsonValue *last = json_set_array(v, "last_events"), *ring[8] = {0};
    int k = 0;
    FILE *f = fopen(path, "r");
    char *line = NULL;
    size_t cap = 0;
    ssize_t n;
    while (f && (n = getline(&line, &cap, f)) > 0) {
        JsonValue *ev = json_parse(line, (size_t)n, NULL, NULL);
        if (!ev) continue;
        JsonValue *s = json_object();
        json_set_int(s, "seq", json_get_int(ev, "seq", 0));
        json_set_string(s, "kind", json_get_str(ev, "kind", ""));
        json_set_string(s, "tool", json_get_str(ev, "tool", ""));
        json_set_string(s, "stage", json_get_str(ev, "stage", ""));
        json_set_bool(s, "ok", json_get_bool(ev, "ok", false));
        const char *t = json_get_str(ev, "text", "");
        size_t tl = strnlen(t, 200);
        while (tl && t[tl] && ((unsigned char)t[tl] & 0xC0) == 0x80) tl--; /* never cut a UTF-8 character */
        if (t[0]) json_set(s, "text", json_stringn(t, tl));
        json_free(ev);
        json_free(ring[k % 8]);
        ring[k++ % 8] = s;
    }
    free(line);
    if (f) fclose(f);
    for (int i = k > 8 ? k - 8 : 0; i < k; i++) json_push(last, ring[i % 8]);
    return ok_with(v);
}

bool campaign_locate(Campaign *c, const char *id, const char *root, char *folder, size_t cap, JsonValue **failure) {
    char msg[1600], p[1400];
    *failure = NULL;
    if (!id) {
        if (!c->open) {
            *failure = fail("NOT_FOUND", "no campaign is open, and no campaign id was given",
                            "campaign_status lists the campaigns of the default folder; give one as campaign");
            return false;
        }
        snprintf(folder, cap, "%s", c->folder);
        return true;
    }
    if (!safe_id(id)) {
        *failure = fail("INVALID_ARGUMENT", "campaign: a campaign id (letters, digits, - _ .)", NULL);
        return false;
    }
    if (root && root[0] != '/') {
        *failure = fail("INVALID_ARGUMENT", "root: an absolute folder", "leave it out for the default folder of campaigns");
        return false;
    }
    if (!root && c->open && !strcmp(id, c->id)) { /* the open campaign by its id, wherever campaign_start put it */
        snprintf(folder, cap, "%s", c->folder);
        return true;
    }
    const char *r = root ? root : c->default_root;
    snprintf(folder, cap, "%s/%s", r, id);
    snprintf(p, sizeof p, "%s/campaign.json", folder);
    if (!r[0] || access(p, R_OK) != 0) {
        snprintf(msg, sizeof msg, "no campaign %s in %s", id, r[0] ? r : "(no folder of campaigns)");
        *failure = fail("NOT_FOUND", msg, "campaign_status lists the campaigns of the default folder");
        return false;
    }
    return true;
}

void campaign_roots(const Campaign *c, const char **workspace, const char **lab_results) {
    *workspace = c ? c->workspace : "";
    *lab_results = c ? c->lab_results : "";
}

JsonValue *campaign_call(Campaign *c, const char *name, const JsonValue *args) {
    if (!strcmp(name, "campaign_start")) return start(c, args);
    if (!strcmp(name, "campaign_note")) return note(c, args);
    if (!strcmp(name, "campaign_report")) return fail("UNAVAILABLE", "campaign_report is answered by the server", NULL);
    return status(c);
}
