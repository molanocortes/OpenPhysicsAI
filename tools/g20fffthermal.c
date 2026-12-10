/* g20fffthermal - the FFF print's thermal history at named points, from fff_print's own engine (GOALS.md G20 step 12)
 *
 * Runs fff_simulate (src/mech/fffprint.c, the engine of mech_print_run) on a structured hexahedral box resting on the
 * bed, with cells that may differ in size along x, y and z (the operation's voxel mesh has square cells in plan), the
 * slicer's path read from a G-code by gcode_path_times when one is given, and no stored frames: the temperature at each
 * probe is interpolated trilinearly in the element that holds it at every thermal step, from the instant that element
 * is laid, and the field points of a layer are read at the end of the last chunk of that layer. A point on a cell face
 * belongs to the cell below and behind it (the top of a layer is read in that layer). Prints one progress line per layer
 * and any error on stderr; writes one JSON file.
 *
 *   make build/g20fffthermal && ./build/g20fffthermal case.json out.json
 *
 * case.json (SI units, temperatures in K):
 *   {"box_m": [Lx, Ly, Lz], "cells": [nx, ny, nz],
 *    "material": {"rho"|"cp"|"k"|"E"|"alpha"|"emissivity": {"t_k": [...], "v": [...]} or {"v": x},
 *                 "nu": 0.36, "T_g_k": 338.15, "T_relax_k": 348.15, "E_floor_pa": 1e6},
 *    "process": {"layer_height_m", "T_nozzle_k", "T_bed_k", "T_ambient_k", "h_conv_w_m2k", "radiation",
 *                "deposition_rate_m3_s", "min_layer_time_s", "cooldown_bed_on_s", "cooldown_bed_off_s",
 *                "thermal_substeps", "path_chunks", "solver": "auto"|"direct"|"iterative", "pcg_tol", "skip_dt_k"},
 *    "gcode": "path.gcode", "printed_layer_height_m": 2e-4,       (optional: the path inside each layer)
 *    "path_fill_columns": false,     (true: cells thinner than the printed layer take their road's time, see below)
 *    "path_fill_road_m": 0,          (the road's width: cells narrower than the road take its time across its width)
 *    "probes": [{"label": "p1", "at_m": [x, y, z]}],
 *    "fields": [{"label": "layer 1", "layer": 1, "points_m": [[x, y, z], ...]}]}
 *
 * out.json: the mesh, the path's statistics, the engine's summary (heat ledger and balances, counts, seconds), every
 * probe's element, deposition time and history (time_s, temperature_c), and every field's time and temperatures. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../src/core/json.h"
#include "../src/ctl/matlib.h"
#include "../src/mech/fffprint.h"
#include "../src/mech/gcodepath.h"

typedef struct Probe {
    char label[64];
    double at[3];
    int elem;
    double w[8];  /* trilinear weights of the element's nodes */
    double birth; /* s: the time at which its element was laid (-1: not yet) */
    double *t, *T;
    int n, cap;
} Probe;

typedef struct Field {
    char label[64];
    int layer; /* 0-based simulation layer */
    int npts;
    int *elem;
    double *w; /* 8 per point */
    double *val, time;
    bool seen;
} Field;

typedef struct Run {
    int nx, ny, nz, nn, ne;
    const int *conn;
    Probe *pr;
    int npr;
    Field *fd;
    int nfd;
    double t_prev;
    int pending_layer; /* layer of the chunk whose first frame was the last one seen, -1 none */
    bool oom;
    double wall0;
} Run;

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* the cell that holds coordinate x on a grid of n cells of size h from 0: a point on a face goes to the lower cell */
static int cell_of(double x, double h, int n, double *xi) {
    double q = x / h;
    int i = (int)ceil(q - 1e-9) - 1;
    if (i < 0) i = 0;
    if (i > n - 1) i = n - 1;
    *xi = q - i;
    if (*xi < 0) *xi = 0;
    if (*xi > 1) *xi = 1;
    return i;
}

static bool locate(const Run *r, const double box[3], const double p[3], int *elem, double w[8]) {
    for (int k = 0; k < 3; k++)
        if (!(p[k] >= -1e-12 && p[k] <= box[k] + 1e-12)) return false;
    double a, b, c;
    int i = cell_of(p[0], box[0] / r->nx, r->nx, &a), j = cell_of(p[1], box[1] / r->ny, r->ny, &b), k = cell_of(p[2], box[2] / r->nz, r->nz, &c);
    *elem = i + r->nx * (j + r->ny * k);
    double W[8] = {(1 - a) * (1 - b) * (1 - c), a * (1 - b) * (1 - c), a * b * (1 - c), (1 - a) * b * (1 - c),
                   (1 - a) * (1 - b) * c,       a * (1 - b) * c,       a * b * c,       (1 - a) * b * c};
    memcpy(w, W, sizeof W);
    return true;
}

static double interp(const Run *r, int e, const double *w, const double *T) {
    double s = 0;
    for (int a = 0; a < 8; a++) s += w[a] * T[r->conn[8 * (size_t)e + (size_t)a]];
    return s;
}

static void on_step(double time, const double *T, const unsigned char *active, void *ctx) {
    Run *r = ctx;
    for (int i = 0; i < r->npr; i++) {
        Probe *p = &r->pr[i];
        if (!active[p->elem]) continue;
        if (p->birth < 0) p->birth = r->t_prev; /* laid between the previous step and this one */
        if (p->n == p->cap) {
            int cap = p->cap ? 2 * p->cap : 1024;
            double *t = realloc(p->t, (size_t)cap * sizeof(double)), *v = realloc(p->T, (size_t)cap * sizeof(double));
            if (t) p->t = t;
            if (v) p->T = v;
            if (!t || !v) {
                r->oom = true;
                continue;
            }
            p->cap = cap;
        }
        p->t[p->n] = time, p->T[p->n] = interp(r, p->elem, p->w, T), p->n++;
    }
    r->t_prev = time;
}

static bool on_frame(const FffFrame *f, void *ctx) {
    Run *r = ctx;
    if (!strcmp(f->stage, "deposited") || !strcmp(f->stage, "chunk deposited")) {
        if (!strcmp(f->stage, "deposited")) { /* progress on stderr, one line per layer */
            fprintf(stderr, "g20fffthermal: layer %d of %d at %.1f s of print, %.0f s of computing\n", f->layer + 1, f->nlayers, f->time,
                    now_s() - r->wall0);
            fflush(stderr);
        }
        r->pending_layer = f->layer;
        return true;
    }
    if (r->pending_layer == f->layer && (!strcmp(f->stage, "chunk laid") || !strcmp(f->stage, "layer cooled"))) {
        /* the end of a chunk of this layer; the last one of the layer is what remains */
        for (int i = 0; i < r->nfd; i++) {
            Field *d = &r->fd[i];
            if (d->layer != f->layer) continue;
            for (int q = 0; q < d->npts; q++) d->val[q] = d->elem[q] >= 0 && f->active[d->elem[q]] ? interp(r, d->elem[q], d->w + 8 * q, f->T) : NAN;
            d->time = f->time, d->seen = true;
        }
    }
    r->pending_layer = -1;
    return true;
}

static bool table(const JsonValue *m, const char *key, MatTable *t, bool required, char *err, size_t errlen) {
    memset(t, 0, sizeof *t);
    const JsonValue *o = json_get(m, key);
    if (!o) {
        if (required) snprintf(err, errlen, "material.%s is missing", key);
        return !required;
    }
    const JsonValue *v = json_get(o, "v"), *tk = json_get(o, "t_k");
    if (v && v->type == JSON_NUMBER) {
        t->n = 1, t->t[0] = 293.15, t->v[0] = v->u.number;
        return true;
    }
    size_t n = json_len(v);
    if (!v || v->type != JSON_ARRAY || !tk || json_len(tk) != n || n < 1 || n > MAT_TABLE_MAX) {
        snprintf(err, errlen, "material.%s needs v as a number, or t_k and v as arrays of equal length (1 to %d)", key, MAT_TABLE_MAX);
        return false;
    }
    for (size_t i = 0; i < n; i++) {
        t->t[i] = json_at(tk, i)->u.number, t->v[i] = json_at(v, i)->u.number;
        if (i && !(t->t[i] > t->t[i - 1])) {
            snprintf(err, errlen, "material.%s: t_k must increase strictly", key);
            return false;
        }
    }
    t->n = (int)n;
    return true;
}

static JsonValue *numbers(const double *v, int n, double offset) {
    JsonValue *a = json_array();
    for (int i = 0; i < n; i++) json_push(a, isfinite(v[i]) ? json_number(v[i] + offset) : json_null());
    return a;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: g20fffthermal case.json out.json\n");
        return 2;
    }
    char err[512] = "";
    JsonError je;
    JsonValue *root = json_read_file(argv[1], 64u << 20, &je);
    if (!root) {
        fprintf(stderr, "g20fffthermal: %s: line %d: %s\n", argv[1], je.line, je.message);
        return 2;
    }
    double box[3];
    double cells_d[3];
    if (!json_get_numbers(json_get(root, "box_m"), box, 3) || !json_get_numbers(json_get(root, "cells"), cells_d, 3) || !(box[0] > 0 && box[1] > 0 && box[2] > 0)) {
        fprintf(stderr, "g20fffthermal: box_m [Lx, Ly, Lz] and cells [nx, ny, nz] are required\n");
        return 2;
    }
    Run r;
    memset(&r, 0, sizeof r);
    r.nx = (int)cells_d[0], r.ny = (int)cells_d[1], r.nz = (int)cells_d[2], r.pending_layer = -1;
    if (r.nx < 1 || r.ny < 1 || r.nz < 1 || (double)r.nx * r.ny * r.nz > 2e6) {
        fprintf(stderr, "g20fffthermal: cells must be positive and at most 2 million in all\n");
        return 2;
    }
    r.nn = (r.nx + 1) * (r.ny + 1) * (r.nz + 1), r.ne = r.nx * r.ny * r.nz;
    double *xyz = malloc(3 * (size_t)r.nn * sizeof(double));
    int *conn = malloc(8 * (size_t)r.ne * sizeof(int));
    if (!xyz || !conn) {
        fprintf(stderr, "g20fffthermal: out of memory for the mesh\n");
        return 1;
    }
#define NODE(i, j, k) ((i) + (r.nx + 1) * ((j) + (r.ny + 1) * (k)))
    for (int k = 0; k <= r.nz; k++)
        for (int j = 0; j <= r.ny; j++)
            for (int i = 0; i <= r.nx; i++) {
                double *x = xyz + 3 * (size_t)NODE(i, j, k);
                x[0] = box[0] * i / r.nx, x[1] = box[1] * j / r.ny, x[2] = box[2] * k / r.nz;
            }
    for (int k = 0, e = 0; k < r.nz; k++)
        for (int j = 0; j < r.ny; j++)
            for (int i = 0; i < r.nx; i++, e++) {
                int n[8] = {NODE(i, j, k),     NODE(i + 1, j, k),     NODE(i + 1, j + 1, k),     NODE(i, j + 1, k),
                            NODE(i, j, k + 1), NODE(i + 1, j, k + 1), NODE(i + 1, j + 1, k + 1), NODE(i, j + 1, k + 1)};
                memcpy(conn + 8 * (size_t)e, n, sizeof n);
            }
#undef NODE
    r.conn = conn;

    /* the material */
    const JsonValue *jm = json_get(root, "material");
    FffMaterial mat;
    memset(&mat, 0, sizeof mat);
    if (!table(jm, "rho", &mat.rho, true, err, sizeof err) || !table(jm, "cp", &mat.cp, true, err, sizeof err) ||
        !table(jm, "k", &mat.k, true, err, sizeof err) || !table(jm, "E", &mat.E, true, err, sizeof err) ||
        !table(jm, "alpha", &mat.alpha, true, err, sizeof err) || !table(jm, "emissivity", &mat.emissivity, false, err, sizeof err)) {
        fprintf(stderr, "g20fffthermal: %s\n", err);
        return 2;
    }
    mat.nu = json_get_num(jm, "nu", 0.35), mat.T_g = json_get_num(jm, "T_g_k", 333.15);
    mat.T_relax = json_get_num(jm, "T_relax_k", mat.T_g + 10), mat.E_floor = json_get_num(jm, "E_floor_pa", 1e6);

    /* the process */
    const JsonValue *jp = json_get(root, "process");
    FffProcess P;
    memset(&P, 0, sizeof P);
    P.layer_height = json_get_num(jp, "layer_height_m", NAN);
    P.T_nozzle = json_get_num(jp, "T_nozzle_k", NAN), P.T_bed = json_get_num(jp, "T_bed_k", NAN), P.T_ambient = json_get_num(jp, "T_ambient_k", NAN);
    P.h_conv = json_get_num(jp, "h_conv_w_m2k", NAN), P.radiation = json_get_bool(jp, "radiation", true);
    P.deposition_rate = json_get_num(jp, "deposition_rate_m3_s", NAN), P.min_layer_time = json_get_num(jp, "min_layer_time_s", 0);
    P.cooldown_bed_on = json_get_num(jp, "cooldown_bed_on_s", 0), P.cooldown_bed_off = json_get_num(jp, "cooldown_bed_off_s", 0);
    P.thermal_substeps = (int)json_get_int(jp, "thermal_substeps", 8), P.path_chunks = (int)json_get_int(jp, "path_chunks", 1);
    const char *solver = json_get_str(jp, "solver", "auto");
    P.solver = !strcmp(solver, "direct") ? 1 : !strcmp(solver, "iterative") ? 2 : 0;
    P.pcg_tol = json_get_num(jp, "pcg_tol", 0), P.skip_dt = json_get_num(jp, "skip_dt_k", 0);
    if (!(P.layer_height > 0) || !isfinite(P.T_nozzle) || !isfinite(P.T_bed) || !isfinite(P.T_ambient) || !(P.h_conv >= 0) ||
        !(P.deposition_rate > 0) || P.thermal_substeps < 2) {
        fprintf(stderr, "g20fffthermal: process needs layer_height_m, T_nozzle_k, T_bed_k, T_ambient_k, h_conv_w_m2k, deposition_rate_m3_s and "
                        "thermal_substeps >= 2\n");
        return 2;
    }

    /* probes and fields */
    const JsonValue *jpr = json_get(root, "probes"), *jfd = json_get(root, "fields");
    r.npr = (int)json_len(jpr), r.nfd = (int)json_len(jfd);
    r.pr = calloc((size_t)(r.npr ? r.npr : 1), sizeof(Probe)), r.fd = calloc((size_t)(r.nfd ? r.nfd : 1), sizeof(Field));
    for (int i = 0; i < r.npr; i++) {
        Probe *p = &r.pr[i];
        const JsonValue *o = json_at(jpr, (size_t)i);
        snprintf(p->label, sizeof p->label, "%s", json_get_str(o, "label", ""));
        if (!json_get_numbers(json_get(o, "at_m"), p->at, 3) || !locate(&r, box, p->at, &p->elem, p->w)) {
            fprintf(stderr, "g20fffthermal: probe %d (%s) needs at_m inside the box\n", i, p->label);
            return 2;
        }
        p->birth = -1;
    }
    for (int i = 0; i < r.nfd; i++) {
        Field *d = &r.fd[i];
        const JsonValue *o = json_at(jfd, (size_t)i), *pts = json_get(o, "points_m");
        snprintf(d->label, sizeof d->label, "%s", json_get_str(o, "label", ""));
        d->layer = (int)json_get_int(o, "layer", 0) - 1, d->npts = (int)json_len(pts);
        d->elem = malloc((size_t)(d->npts ? d->npts : 1) * sizeof(int)), d->w = malloc((size_t)(d->npts ? d->npts : 1) * 8 * sizeof(double));
        d->val = malloc((size_t)(d->npts ? d->npts : 1) * sizeof(double)), d->time = NAN;
        for (int q = 0; q < d->npts; q++) {
            double x[3];
            if (!json_get_numbers(json_at(pts, (size_t)q), x, 3) || !locate(&r, box, x, &d->elem[q], d->w + 8 * q)) {
                fprintf(stderr, "g20fffthermal: field %s point %d is not inside the box\n", d->label, q);
                return 2;
            }
            d->val[q] = NAN;
        }
    }

    /* the path */
    FffMesh M = {r.nn, r.ne, xyz, conn, NULL, 0, NULL, NULL, NULL};
    double *path_time = NULL;
    GcodePathStats gst;
    memset(&gst, 0, sizeof gst);
    const char *gcode = json_get_str(root, "gcode", NULL);
    if (gcode && gcode[0]) {
        path_time = malloc((size_t)r.ne * sizeof(double));
        if (!path_time || !gcode_path_times(gcode, r.nn, xyz, r.ne, conn, NULL, json_get_num(root, "printed_layer_height_m", 0), path_time, &gst, err,
                                            sizeof err)) {
            fprintf(stderr, "g20fffthermal: %s\n", err[0] ? err : "out of memory for the path times");
            return 2;
        }
        M.path_time = path_time;
    }
    /* gcode_path_times samples each printed layer half a layer below the nozzle, so cells thinner than the printed layer
     * are reached only in the one cell plane that holds that height; with path_fill_columns, every cell of a road through
     * the height of its printed layer takes the time of the cells of that column and printed layer the path reached */
    int filled = 0;
    if (path_time && json_get_bool(root, "path_fill_columns", false)) {
        double plh = json_get_num(root, "printed_layer_height_m", 2e-4), hz = box[2] / r.nz;
        int per = (int)lround(plh / hz);
        if (per < 1) per = 1;
        for (int j = 0; j < r.ny; j++)
            for (int i = 0; i < r.nx; i++)
                for (int k0 = 0; k0 < r.nz; k0 += per) {
                    double t = -1;
                    for (int k = k0; k < k0 + per && k < r.nz; k++) {
                        double v = path_time[i + r.nx * (j + r.ny * k)];
                        if (v >= 0 && (t < 0 || v < t)) t = v;
                    }
                    for (int k = k0; k < k0 + per && k < r.nz && t >= 0; k++) {
                        double *v = &path_time[i + r.nx * (j + r.ny * k)];
                        if (*v < 0) *v = t, filled++;
                    }
                }
    }
    /* cells narrower than the road: the path is a line at the road's centre, so it reaches one cell of the road's width
     * (GOALS.md G20 step 12, S6); with path_fill_road_m, every cell of a road across its width, within one cell plane,
     * takes the time of the cells of that road and plane the path reached (after the column fill, if any) */
    int filled_road = 0;
    double road_m = json_get_num(root, "path_fill_road_m", 0);
    if (path_time && road_m > 0) {
        double hy = box[1] / r.ny, q = road_m / hy;
        int perj = (int)lround(q);
        if (perj < 1 || fabs(q - perj) > 1e-6 * perj || r.ny % perj) {
            fprintf(stderr, "g20fffthermal: path_fill_road_m %g m is not a whole number of cells of %g m that divides the %d cells across\n", road_m,
                    hy, r.ny);
            return 2;
        }
        for (int k = 0; k < r.nz; k++)
            for (int i = 0; i < r.nx; i++)
                for (int j0 = 0; j0 < r.ny; j0 += perj) {
                    double t = -1;
                    for (int j = j0; j < j0 + perj; j++) {
                        double v = path_time[i + r.nx * (j + r.ny * k)];
                        if (v >= 0 && (t < 0 || v < t)) t = v;
                    }
                    for (int j = j0; j < j0 + perj && t >= 0; j++) {
                        double *v = &path_time[i + r.nx * (j + r.ny * k)];
                        if (*v < 0) *v = t, filled_road++;
                    }
                }
    }

    FffCallbacks cb = {on_frame, on_step, &r};
    FffSummary S;
    memset(&S, 0, sizeof S);
    double t0 = now_s();
    r.wall0 = t0;
    bool ok = fff_simulate(&M, &mat, &P, &cb, &S, err, sizeof err);
    double wall = now_s() - t0;
    if (!ok || r.oom) {
        fprintf(stderr, "g20fffthermal: %s\n", r.oom ? "out of memory recording the probes" : err);
        return 1;
    }

    JsonValue *out = json_object();
    JsonValue *jmesh = json_set_object(out, "mesh");
    json_set_int(jmesh, "nodes", r.nn), json_set_int(jmesh, "elements", r.ne);
    json_set(jmesh, "cells", json_vec3(r.nx, r.ny, r.nz));
    json_set(jmesh, "cell_m", json_vec3(box[0] / r.nx, box[1] / r.ny, box[2] / r.nz));
    if (path_time) {
        JsonValue *tp = json_set_object(out, "toolpath");
        json_set_int(tp, "moves", gst.moves), json_set_int(tp, "extruding_moves", gst.extruding_moves);
        json_set_int(tp, "samples", gst.samples), json_set_int(tp, "samples_outside", gst.samples_outside);
        json_set_int(tp, "elements", gst.elements), json_set_int(tp, "elements_reached", gst.elements_reached);
        json_set_number(tp, "path_time_s", gst.path_time), json_set_number(tp, "time_scale", gst.time_scale);
        json_set(tp, "shift_m", json_vec3(gst.shift[0], gst.shift[1], 0));
        json_set_int(tp, "elements_filled_by_column", filled);
        json_set_int(tp, "elements_filled_by_road", filled_road);
    }
    JsonValue *js = json_set_object(out, "summary");
    json_set_int(js, "layers", S.nlayers), json_set_int(js, "frames", S.frames), json_set_int(js, "thermal_steps", S.thermal_steps);
    json_set_int(js, "mech_solves", S.mech_solves), json_set_int(js, "skipped_increments", S.skipped_increments);
    json_set_int(js, "unprintable_elements", S.unprintable_elements), json_set_int(js, "late_elements", S.late_elements);
    json_set_number(js, "print_time_s", S.print_time), json_set_number(js, "total_time_s", S.total_time);
    json_set_number(js, "printed_volume_m3", S.printed_volume);
    json_set_number(js, "deposition_heat_j", S.deposition_heat), json_set_number(js, "deposition_correction_j", S.deposition_correction);
    json_set_number(js, "stored_heat_j", S.stored_heat), json_set_number(js, "air_heat_j", S.air_heat);
    json_set_number(js, "bed_heat_j", S.bed_heat), json_set_number(js, "bed_heat_print_j", S.bed_heat_print);
    json_set_number(js, "deposition_balance", S.deposition_balance), json_set_number(js, "worst_energy_balance", S.worst_energy_balance);
    json_set_number(js, "global_heat_balance", S.global_heat_balance);
    json_set_number(js, "seconds_thermal", S.seconds_thermal), json_set_number(js, "seconds_mech", S.seconds_mech);
    json_set_number(js, "seconds_wall", wall);
    JsonValue *ap = json_set_array(out, "probes");
    for (int i = 0; i < r.npr; i++) {
        const Probe *p = &r.pr[i];
        JsonValue *o = json_object();
        json_set_string(o, "label", p->label);
        json_set(o, "at_m", json_vec3(p->at[0], p->at[1], p->at[2]));
        json_set_int(o, "element", p->elem);
        if (p->birth >= 0) json_set_number(o, "birth_s", p->birth);
        else json_set(o, "birth_s", json_null());
        json_set(o, "time_s", numbers(p->t, p->n, 0));
        json_set(o, "temperature_c", numbers(p->T, p->n, -273.15));
        json_push(ap, o);
    }
    JsonValue *af = json_set_array(out, "fields");
    for (int i = 0; i < r.nfd; i++) {
        const Field *d = &r.fd[i];
        JsonValue *o = json_object();
        json_set_string(o, "label", d->label);
        json_set_int(o, "layer", d->layer + 1);
        if (d->seen) json_set_number(o, "time_s", d->time);
        else json_set(o, "time_s", json_null());
        json_set(o, "temperature_c", numbers(d->val, d->npts, -273.15));
        json_push(af, o);
    }
    if (!json_write_file(argv[2], out, 0)) {
        fprintf(stderr, "g20fffthermal: cannot write %s\n", argv[2]);
        return 1;
    }
    json_free(out), json_free(root);
    for (int i = 0; i < r.npr; i++) free(r.pr[i].t), free(r.pr[i].T);
    for (int i = 0; i < r.nfd; i++) free(r.fd[i].elem), free(r.fd[i].w), free(r.fd[i].val);
    free(r.pr), free(r.fd), free(path_time), free(xyz), free(conn);
    return 0;
}
