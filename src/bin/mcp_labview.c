/* mcp_labview.c - see mcp_labview.h. */
#include "mcp_labview.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../core/base64.h"
#include "../lab/labio.h"
#include "../lab/labscene.h"
#include "../lab/labview.h"
#include "../render/swrender.h"

const char *const LABVIEW_TOOLS[LABVIEW_NTOOLS][4] = {
    {"lab_render", "See a lab result",
     "A picture (PNG of width x height pixels) of one frame of a physics-lab result, drawn by the lab's own renderer "
     "(the app's and build/labfilm's): the field in its colour map with a colour bar, the title and the time. result: the "
     "name lab_run gave it, or a path to a .lab file. frame: from 0, negative counts from the end (default -1, the last). "
     "field: one of the result's fields (the answer lists them with their units); by default the first that varies. "
     "view: auto (a planar section stands as a slab in the room; 3D results seen from iso; the default for them), flat "
     "(the section drawn flat, exactly as the solver's cells hold it; the default for an axisymmetric gas result such "
     "as a nozzle flow, whose flow \"auto\" would hide behind the solid it revolves into; \"auto\" asked for by name, "
     "or azim_deg and elev_deg, still stand it in the room), or iso, front, back, left, right, top, bottom; or "
     "azim_deg and elev_deg. range [lo, hi] fixes the colour range (by default the frame's values from their 0.5 to "
     "their 99.5 percentile, labfilm's rule, symmetric about zero for a field of both signs; given back in the answer, so "
     "pass it on to compare frames). mirror reflects an axisymmetric half plane about the axis; mesh "
     "draws the cells.",
     "{\"type\":\"object\",\"properties\":{\"result\":{\"type\":\"string\",\"description\":\"a name from lab_run or a "
     "path to a .lab file\"},\"frame\":{\"type\":\"integer\"},\"field\":{\"type\":\"string\"},\"view\":{\"type\":"
     "\"string\",\"enum\":[\"auto\",\"flat\",\"iso\",\"front\",\"back\",\"left\",\"right\",\"top\",\"bottom\"]},"
     "\"azim_deg\":{\"type\":\"number\"},\"elev_deg\":{\"type\":\"number\",\"minimum\":-90,\"maximum\":90},"
     "\"width\":{\"type\":\"integer\",\"minimum\":160,\"maximum\":1600},\"height\":{\"type\":\"integer\",\"minimum\":"
     "120,\"maximum\":1200},\"range\":{\"type\":\"array\",\"items\":{\"type\":\"number\"},\"minItems\":2,\"maxItems\":"
     "2},\"mirror\":{\"type\":\"boolean\"},\"mesh\":{\"type\":\"boolean\"},\"log\":{\"type\":\"boolean\"},\"zoom\":{"
     "\"type\":\"number\",\"exclusiveMinimum\":0}},\"required\":[\"result\"],\"additionalProperties\":false}"},
    {"lab_probe", "Read values from a lab result",
     "Numbers out of a physics-lab result, as build/labprobe reads them: a field's value at points_m [[x, y], ...] or at "
     "samples evenly spaced along line_m {from, to, samples} (in metres, in the result's own axes; blocks are sampled in "
     "the finest block that covers the point, bilinearly between cell centres; null outside the mesh), and with stats "
     "its minimum, maximum and mean over the part. Points and lines read 2D block parts; stats read any part. frame: "
     "from 0, negative from the end (default -1, the last). mirror reads a negative y as |y| (axisymmetric results). "
     "The field's unit comes from the result's header.",
     "{\"type\":\"object\",\"properties\":{\"result\":{\"type\":\"string\"},\"frame\":{\"type\":\"integer\"},\"field\":"
     "{\"type\":\"string\"},\"part\":{\"type\":\"string\"},\"points_m\":{\"type\":\"array\",\"maxItems\":1000,\"items\":"
     "{\"type\":\"array\",\"items\":{\"type\":\"number\"},\"minItems\":2,\"maxItems\":2}},\"line_m\":{\"type\":\"object\","
     "\"properties\":{\"from\":{\"type\":\"array\",\"items\":{\"type\":\"number\"},\"minItems\":2,\"maxItems\":2},\"to\":"
     "{\"type\":\"array\",\"items\":{\"type\":\"number\"},\"minItems\":2,\"maxItems\":2},\"samples\":{\"type\":\"integer\","
     "\"minimum\":1,\"maximum\":2000}},\"required\":[\"from\",\"to\",\"samples\"],\"additionalProperties\":false},"
     "\"stats\":{\"type\":\"boolean\"},\"mirror\":{\"type\":\"boolean\"}},\"required\":[\"result\",\"field\"],"
     "\"additionalProperties\":false}"},
};

bool labview_is_tool(const char *name) {
    for (int i = 0; i < LABVIEW_NTOOLS; i++)
        if (!strcmp(LABVIEW_TOOLS[i][0], name)) return true;
    return false;
}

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

static bool lab_name(const char *n) { /* the names lab_run gives (lowercase, digits, _ and -) */
    size_t len = strlen(n);
    if (!len || len > 64) return false;
    for (size_t i = 0; i < len; i++)
        if (!((n[i] >= 'a' && n[i] <= 'z') || (n[i] >= '0' && n[i] <= '9') || ((n[i] == '_' || n[i] == '-') && i)))
            return false;
    return true;
}

bool labview_result_path(const char *results, const char *result, char *out, size_t cap) {
    size_t n = result ? strlen(result) : 0;
    if (n > 4 && !strcmp(result + n - 4, ".lab")) return (size_t)snprintf(out, cap, "%s", result) < cap;
    if (result && lab_name(result) && results && results[0]) return (size_t)snprintf(out, cap, "%s/%s.lab", results, result) < cap;
    return false;
}

/* the result, opened, and the frame asked for (negative from the end); NULL with *failed set */
static LabFile *open_result(const char *results, const JsonValue *args, char *path, size_t pcap, int *frame, JsonValue **failed) {
    char err[300];
    if (!labview_result_path(results, json_get_str(args, "result", ""), path, pcap)) {
        *failed = fail("INVALID_ARGUMENT", "result: the name lab_run gave the run, or a path to a .lab file", "lab_scenarios lists the runs made here");
        return NULL;
    }
    LabFile *lf = lab_open(path, err, sizeof err);
    if (!lf) {
        char msg[700];
        snprintf(msg, sizeof msg, "cannot open the result %s: %s", path, err);
        *failed = fail("NOT_FOUND", msg, "a run still computing writes its first frame after a moment (lab_run_status)");
        return NULL;
    }
    int n = lab_frame_count(lf);
    long long f = json_get_int(args, "frame", -1);
    if (f < 0) f += n;
    if (n < 1 || f < 0 || f >= n) {
        char msg[200];
        snprintf(msg, sizeof msg, "frame: the result holds %d frame%s (0 to %d, or -1 for the last)", n, n == 1 ? "" : "s", n - 1);
        *failed = fail("INVALID_ARGUMENT", msg, NULL);
        lab_close_file(lf);
        return NULL;
    }
    *frame = (int)f;
    return lf;
}

/* the fields of a frame with their units from the header: [{"name", "part", "unit"}] */
static JsonValue *field_list(const LabFrame *fr, const JsonValue *units) {
    JsonValue *a = json_array();
    for (int p = 0; p < fr->nparts; p++)
        for (int k = 0; k < fr->parts[p].nfields; k++) {
            JsonValue *o = json_object();
            json_set_string(o, "name", fr->parts[p].fields[k].name);
            json_set_string(o, "part", fr->parts[p].name);
            json_set_string(o, "unit", json_get_str(units, fr->parts[p].fields[k].name, ""));
            json_push(a, o);
        }
    return a;
}

/* the first field that varies (the app's first look, src/labapp.c), else the first field; "" when there is none */
static void first_field(const LabFrame *fr, char *out, size_t cap) {
    out[0] = 0;
    for (int pass = 0; pass < 2 && !out[0]; pass++)
        for (int p = 0; p < fr->nparts && !out[0]; p++)
            for (int k = 0; k < fr->parts[p].nfields && !out[0]; k++) {
                const LabField *F = &fr->parts[p].fields[k];
                if (!strcmp(F->name, "solid") || !strcmp(F->name, "material") || !strcmp(F->name, "body")) continue;
                double lo = INFINITY, hi = -INFINITY;
                for (size_t q = 0; q < F->count; q++)
                    if (isfinite(F->data[q])) lo = fmin(lo, F->data[q]), hi = fmax(hi, F->data[q]);
                bool varies = hi > lo && (hi - lo) > 0.01 * fmax(fabs(hi), fabs(lo));
                if (pass == 1 || varies) snprintf(out, cap, "%s", F->name);
            }
}

static const LabField *find_field(const LabFrame *fr, const char *field, const char *part, const LabPart **owner) {
    for (int p = 0; p < fr->nparts; p++) {
        if (part && part[0] && strcmp(fr->parts[p].name, part)) continue;
        const LabField *f = lab_find_field(&fr->parts[p], field);
        if (f) return *owner = &fr->parts[p], f;
    }
    return NULL;
}

static JsonValue *no_field(const LabFrame *fr, const JsonValue *units, const char *field, int frame) {
    char msg[200];
    snprintf(msg, sizeof msg, "no field %s in frame %d", field, frame);
    JsonValue *f = fail("INVALID_ARGUMENT", msg, "choose one of error.details.fields");
    json_set(json_set_object(json_get(f, "error"), "details"), "fields", field_list(fr, units));
    return f;
}

static JsonValue *render(const char *results, const JsonValue *args) {
    char path[1400], err[256];
    int frame = 0;
    JsonValue *failed = NULL;
    LabFile *lf = open_result(results, args, path, sizeof path, &frame, &failed);
    if (!lf) return failed;
    LabFrame fr;
    if (!lab_read_frame(lf, frame, &fr, err, sizeof err)) {
        lab_close_file(lf);
        return fail("IO_ERROR", err, NULL);
    }
    JsonValue *h = json_parse(lab_header(lf), strlen(lab_header(lf)), NULL, NULL);
    const JsonValue *units = json_get(h, "fields");
    const char *domain = json_get_str(h, "domain", "");
    /* the first look the app gives a result (src/labapp.c labapp_open, src/web/labweb.c first_look) */
    LabViewOpts o;
    labview_defaults(&o);
    o.light = true;
    o.supersample = 2;
    static char title[400], field[48], unit[48], solid[16];
    snprintf(title, sizeof title, "%s", json_get_str(h, "title", ""));
    o.title = title;
    if (!strcmp(domain, "impact")) o.solid_points = true, o.mesh = true;
    if (strcmp(domain, "water") && json_get_num(h, "particle_spacing_m", 0) > 0) o.point_radius_m = 0.55 * json_get_num(h, "particle_spacing_m", 0);
    if (!strcmp(domain, "water")) o.point_radius_m = 0.62 * json_get_num(h, "particle_spacing_m", 0);
    if (!strcmp(domain, "gas") && strstr(json_get_str(h, "geometry", ""), "axisymmetric")) o.mesh_below = o.mirror = true;
    if (!strcmp(domain, "acoustic")) o.walls = true;
    o.solid_volume = !strcmp(json_get_str(h, "volume_look", ""), "solid");
    if (!strcmp(json_get_str(h, "palette", ""), "glass")) o.cmap = 103;
    if (!strcmp(json_get_str(h, "palette", ""), "fire")) o.cmap = 104;
    const JsonValue *looks = json_get(h, "looks");
    for (size_t i = 0; looks && i < json_len(looks) && o.nlooks < 12; i++) {
        const char *key = json_key_at(looks, i), *val = json_str(json_value_at(looks, i));
        int id = labscene_look_id(val);
        if (key && id) snprintf(o.looks[o.nlooks].part, sizeof o.looks[0].part, "%s", key), o.looks[o.nlooks++].look = id;
    }
    if (!strcmp(domain, "orbit")) o.labels = true, o.true_size = true, o.radius = 3;
    solid[0] = 0;
    for (int p = 0; p < fr.nparts; p++)
        if (lab_find_field(&fr.parts[p], "solid")) snprintf(solid, sizeof solid, "solid");
        else if (!solid[0] && lab_find_field(&fr.parts[p], "material") && fr.parts[p].kind == LAB_BLOCKS) snprintf(solid, sizeof solid, "material");
    if (solid[0]) o.solid = solid;
    /* what the agent asked for */
    const char *asked = json_get_str(args, "field", NULL);
    if (asked) snprintf(field, sizeof field, "%s", asked);
    else first_field(&fr, field, sizeof field);
    const LabPart *owner = NULL;
    if (field[0] && !find_field(&fr, field, NULL, &owner)) {
        JsonValue *f = no_field(&fr, units, field, frame);
        json_free(h), lab_frame_free(&fr), lab_close_file(lf);
        return f;
    }
    o.field = field;
    snprintf(unit, sizeof unit, "%s", json_get_str(units, field, ""));
    o.unit = unit;
    /* an axisymmetric gas result (a nozzle's) is drawn flat unless a view is asked for: "auto" stands its section in a room
     * behind the grey solid its bodies revolve into, which hides the flow (2026-10-29, the cold-gas campaign) */
    bool axi_gas = !strcmp(domain, "gas") && strstr(json_get_str(h, "geometry", ""), "axisymmetric") &&
                   !json_get(args, "azim_deg") && !json_get(args, "elev_deg");
    const char *view = json_get_str(args, "view", axi_gas ? "flat" : "auto");
    static char viewbuf[16];
    snprintf(viewbuf, sizeof viewbuf, "%s", view);
    o.view = strcmp(view, "auto") ? viewbuf : NULL;
    if (json_get(args, "azim_deg") || json_get(args, "elev_deg"))
        o.angles = true, o.azim = json_get_num(args, "azim_deg", -62), o.elev = json_get_num(args, "elev_deg", 38);
    if (json_get(args, "mirror")) o.mirror = json_get_bool(args, "mirror", false), o.mesh_below = o.mesh_below && o.mirror;
    if (json_get(args, "mesh")) o.mesh = json_get_bool(args, "mesh", false);
    if (json_get(args, "log")) o.logscale = json_get_bool(args, "log", false);
    if (json_get_num(args, "zoom", 1) > 0) o.zoom = json_get_num(args, "zoom", 1);
    o.w = (int)json_get_int(args, "width", 960), o.h = (int)json_get_int(args, "height", 600);
    if (o.w < 160 || o.w > 1600 || o.h < 120 || o.h > 1200) {
        json_free(h), lab_frame_free(&fr), lab_close_file(lf);
        return fail("INVALID_ARGUMENT", "width 160 to 1600 and height 120 to 1200 pixels", NULL);
    }
    double lo = 0, hi = 1, r[2];
    bool given = json_get_numbers(json_get(args, "range"), r, 2);
    if (given) {
        if (!(r[1] > r[0])) {
            json_free(h), lab_frame_free(&fr), lab_close_file(lf);
            return fail("INVALID_ARGUMENT", "range: [lo, hi] with hi above lo", NULL);
        }
        lo = r[0], hi = r[1], o.range_given = true;
    } else if (field[0]) {
        LabViewOpts ro = o;
        ro.first = ro.last = frame, ro.every = 1;
        labview_range(lf, &ro, &lo, &hi);
    }
    o.lo = lo, o.hi = hi;
    SwImage img;
    unsigned char *png = NULL;
    size_t len = 0;
    bool drawn = labview_render(lf, &fr, &o, lo, hi, &img);
    if (drawn) {
        drawn = sw_png(&img, &png, &len);
        sw_image_free(&img);
    }
    char *b64 = drawn ? base64_encode(png, len, NULL) : NULL;
    free(png);
    if (!b64) {
        json_free(h), lab_frame_free(&fr), lab_close_file(lf);
        return fail("INTERNAL_ERROR", "the frame could not be drawn", "another view or field may draw");
    }
    JsonValue *v = json_object();
    json_set_string(v, "result_path", path);
    json_set_string(v, "title", title);
    json_set_string(v, "domain", domain);
    json_set_int(v, "frame", frame);
    json_set_int(v, "frames", lab_frame_count(lf));
    json_set_number(v, "time_s", fr.time);
    json_set_string(v, "field", field);
    json_set_string(v, "unit", unit);
    json_set(v, "range", json_numbers((double[]){lo, hi}, 2));
    json_set_string(v, "range_from", given ? "given" : field[0] ? "this frame's 0.5 to 99.5 percentile" : "none (no field)");
    json_set_string(v, "view", view);
    json_set_int(v, "width", o.w);
    json_set_int(v, "height", o.h);
    json_set_int(v, "png_bytes", (long long)len);
    json_set(v, "fields", field_list(&fr, units));
    JsonValue *res = ok_with(v), *imgs = json_set_array(res, "images"), *im = json_object();
    const char *slash = strrchr(path, '/');
    char name[200], caption[700];
    snprintf(name, sizeof name, "%.*s_%s_f%d.png", (int)strcspn(slash ? slash + 1 : path, "."), slash ? slash + 1 : path,
             field[0] ? field : "geometry", frame);
    snprintf(caption, sizeof caption, "%s: %s%s%s%s at t = %.6g s (frame %d of %d)", title[0] ? title : path, field[0] ? field : "geometry",
             unit[0] ? " [" : "", unit, unit[0] ? "]" : "", fr.time, frame, lab_frame_count(lf));
    json_set_string(im, "name", name);
    json_set_string(im, "mime_type", "image/png");
    json_set_string(im, "caption", caption);
    json_set_string(im, "data", b64);
    json_push(imgs, im);
    free(b64);
    json_free(h);
    lab_frame_free(&fr);
    lab_close_file(lf);
    return res;
}

/* a blocks part's value at (x, y): the rule of tools/labprobe.c (and labfilm's), the finest block covering the point,
 * bilinear between cell centres, clamped at the block's edge; NAN outside every block */
static double sample(const LabPart *p, const float *f, double x, double y) {
    int best = -1, lev = -1;
    double bu = 0, bv = 0;
    for (int b = 0; b < p->nblocks; b++) {
        const LabBlock *bl = &p->blocks[b];
        double u = (x - bl->origin[0]) / bl->dx[0], v = (y - bl->origin[1]) / bl->dx[1];
        if (u >= 0 && v >= 0 && u < bl->n[0] && v < bl->n[1] && bl->level > lev) best = b, lev = bl->level, bu = u, bv = v;
    }
    if (best < 0) return NAN;
    size_t first = 0;
    for (int b = 0; b < best; b++) first += lab_block_cells(&p->blocks[b]);
    const LabBlock *bl = &p->blocks[best];
    const float *c = f + first;
    int nx = bl->n[0], ny = bl->n[1];
    double a = bu - 0.5, bb = bv - 0.5;
    int i0 = (int)floor(a), j0 = (int)floor(bb);
    double tx = a - i0, ty = bb - j0;
    int i1 = i0 + 1, j1 = j0 + 1;
    i0 = i0 < 0 ? 0 : i0, j0 = j0 < 0 ? 0 : j0;
    i1 = i1 > nx - 1 ? nx - 1 : i1, j1 = j1 > ny - 1 ? ny - 1 : j1;
    return (1 - ty) * ((1 - tx) * c[j0 * nx + i0] + tx * c[j0 * nx + i1]) + ty * ((1 - tx) * c[j1 * nx + i0] + tx * c[j1 * nx + i1]);
}

static void push_sample(JsonValue *list, const LabPart *p, const LabField *f, double x, double y, bool mirror) {
    double v = sample(p, f->data, x, mirror ? fabs(y) : y);
    JsonValue *o = json_object();
    json_set_number(o, "x_m", x);
    json_set_number(o, "y_m", y);
    json_set(o, "value", isfinite(v) ? json_number(v) : json_null());
    json_push(list, o);
}

static JsonValue *probe(const char *results, const JsonValue *args) {
    char path[1400], err[256];
    int frame = 0;
    const JsonValue *pts = json_get(args, "points_m"), *line = json_get(args, "line_m");
    bool stats = json_get_bool(args, "stats", false), mirror = json_get_bool(args, "mirror", false);
    const char *field = json_get_str(args, "field", "");
    if (!pts && !line && !stats) return fail("INVALID_ARGUMENT", "ask for points_m, line_m or stats (or several)", NULL);
    if (pts && (pts->type != JSON_ARRAY || json_len(pts) > 1000)) return fail("INVALID_ARGUMENT", "points_m: up to 1000 points [x, y] in m", NULL);
    double from[2], to[2];
    long long ns = json_get_int(line, "samples", 0);
    if (line && (!json_get_numbers(json_get(line, "from"), from, 2) || !json_get_numbers(json_get(line, "to"), to, 2) || ns < 1 || ns > 2000))
        return fail("INVALID_ARGUMENT", "line_m: {from: [x, y], to: [x, y], samples: 1 to 2000}, in m", NULL);
    JsonValue *failed = NULL;
    LabFile *lf = open_result(results, args, path, sizeof path, &frame, &failed);
    if (!lf) return failed;
    LabFrame fr;
    if (!lab_read_frame(lf, frame, &fr, err, sizeof err)) {
        lab_close_file(lf);
        return fail("IO_ERROR", err, NULL);
    }
    JsonValue *h = json_parse(lab_header(lf), strlen(lab_header(lf)), NULL, NULL);
    const JsonValue *units = json_get(h, "fields");
    const LabPart *part = NULL;
    const LabField *f = find_field(&fr, field, json_get_str(args, "part", NULL), &part);
    JsonValue *out = NULL;
    if (!f) out = no_field(&fr, units, field, frame);
    else if ((pts || line) && part->kind != LAB_BLOCKS) out = fail("INVALID_ARGUMENT", "points_m and line_m read block parts; this field is on points or cells", "stats reads any part");
    for (int b = 0; !out && (pts || line) && b < part->nblocks; b++)
        if (part->blocks[b].n[2] > 1) out = fail("INVALID_ARGUMENT", "points_m and line_m read 2D block parts, as tools/labprobe does; this part is 3D", "stats reads any part");
    for (size_t i = 0; !out && pts && i < json_len(pts); i++) {
        double xy[2];
        if (!json_get_numbers(json_at(pts, i), xy, 2)) out = fail("INVALID_ARGUMENT", "points_m: each point is [x, y] in m", NULL);
    }
    if (out) {
        json_free(h), lab_frame_free(&fr), lab_close_file(lf);
        return out;
    }
    JsonValue *v = json_object();
    json_set_string(v, "result_path", path);
    json_set_int(v, "frame", frame);
    json_set_int(v, "frames", lab_frame_count(lf));
    json_set_number(v, "time_s", fr.time);
    json_set_string(v, "field", field);
    json_set_string(v, "part", part->name);
    json_set_string(v, "unit", json_get_str(units, field, ""));
    if (pts) {
        JsonValue *list = json_set_array(v, "points");
        for (size_t i = 0; i < json_len(pts); i++) {
            double xy[2];
            json_get_numbers(json_at(pts, i), xy, 2);
            push_sample(list, part, f, xy[0], xy[1], mirror);
        }
    }
    if (line) {
        JsonValue *list = json_set_array(v, "line");
        for (long long i = 0; i < ns; i++) {
            double t = ns > 1 ? (double)i / (double)(ns - 1) : 0;
            push_sample(list, part, f, from[0] + t * (to[0] - from[0]), from[1] + t * (to[1] - from[1]), mirror);
        }
    }
    if (stats) { /* as labprobe --stats: over every value of the part's field */
        double lo = INFINITY, hi = -INFINITY, s = 0;
        for (size_t i = 0; i < f->count; i++) lo = fmin(lo, f->data[i]), hi = fmax(hi, f->data[i]), s += f->data[i];
        JsonValue *st = json_set_object(v, "stats");
        double mean = f->count ? s / (double)f->count : NAN;
        json_set(st, "min", isfinite(lo) ? json_number(lo) : json_null());
        json_set(st, "max", isfinite(hi) ? json_number(hi) : json_null());
        json_set(st, "mean", isfinite(mean) ? json_number(mean) : json_null());
        json_set_int(st, "count", (long long)f->count);
    }
    json_free(h);
    lab_frame_free(&fr);
    lab_close_file(lf);
    return ok_with(v);
}

JsonValue *labview_tool_call(const char *results, const char *name, const JsonValue *args) {
    if (!strcmp(name, "lab_render")) return render(results, args);
    return probe(results, args);
}
