/* lpbf_layers.c - per-layer report, recoater risk, overheating indicator and stress relief of the LPBF build
 * (see lpbf_layers.h; contract docs/contracts/lpbf-build.md section 16) */
#include "lpbf_layers.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../core/paths.h"
#include "../fem/dense.h"
#include "../fem/hex8.h"
#include "lpbf_build.h"
#include "ops_internal.h"

#define HITS_PER_LAYER 5   /* recoater points listed per flagged layer, the highest first */
#define HIT_LAYERS_MAX 64  /* flagged layers listed in full; the count is always complete */
#define ROWS_IN_SUMMARY 60 /* up to this many layers the summary carries every row; beyond, the files do */

typedef struct LayerRow {
    double z0, z1;                       /* m */
    double vol_part, vol_support;        /* m^3 active after the layer */
    double area;                         /* m^2: the layer's part volume over its height */
    double overhang, overhang_support;   /* m^2: downward part faces over powder, over support */
    double umax;                         /* m: over the part's active nodes */
    double uplift, uplift_xy[2];         /* m: the largest u_z over the new top surface, and where (nominal x, y) */
    int uplift_support;                  /* the largest rise is on a support */
    int above;                           /* top-surface nodes above the clearance */
    double vm;                           /* Pa: largest element-mean von Mises over the active part */
    int elements_part, elements_support;
    double hot, cl_mean, cl_max, hot_xyz[3]; /* hot-spot index and conduction lengths (m); NAN when not solved */
} LayerRow;

typedef struct Hit {
    int layer;
    double x, y, z, uplift; /* m: nominal position and rise */
    bool support;
} Hit;

typedef struct LpbfProcessReport {
    int layers;
    LayerRow *row;
    int *lay;                 /* nelems: each element's layer (a copy of the build's) */
    double clearance;         /* m, as applied */
    bool clearance_default;
    double zplate;
    int dim[3];
    double lo[3], h[3];
    int *at;                  /* voxel -> element, -1 empty */
    double *evol, *ezmin, *ezmax;
    double *evm;              /* scratch, nelems */
    unsigned char *top;       /* scratch, nelems: top-exposed in the current layer */
    int *nstamp;              /* nnodes: the layer (1-based) in which a node was last counted above the clearance */
    /* recoater */
    int nflagged, nhit;
    Hit *hit;                 /* HIT_LAYERS_MAX * HITS_PER_LAYER */
    /* overheating */
    LpbfHeat *heat;
    double *cond;
    int *hf_elem;
    unsigned char *hf_face;
    double *hf_T, *hf_A;
    int heat_failed;
    char heat_error[240];
    /* stress relief */
    bool ht_done;
    LpbfReliefStats ht;
    double ht_tip_before, ht_tip_after, ht_umax_before, ht_umax_after;
} LpbfProcessReport;

static bool is_support(const LpbfCase *lc, int e) {
    unsigned char g = lc->c.elem_group ? lc->c.elem_group[e] : 0;
    return g == 1 || g == 5;
}

/* ------------------------------------------------------------------------------------------------ settings */

void lpbf_process_defaults(LpbfProcessSettings *ps) {
    memset(ps, 0, sizeof *ps);
    ps->layer_report = true;
    ps->ht_hold = -1;
    ps->ht_max_iterations = 1000;
    ps->ht_tolerance = 1e-8;
}

static bool prov_word_ok(const char *w) {
    static const char *const OK[] = {"measured", "published", "user", "assumed", "inferred", "calibrated"};
    for (size_t i = 0; i < sizeof OK / sizeof OK[0]; i++)
        if (!strcmp(w, OK[i])) return true;
    return false;
}

bool lpbf_process_parse(const JsonValue *p, struct OpResult *out, LpbfProcessSettings *ps) {
    lpbf_process_defaults(ps);
    bool present = false;
    const JsonValue *lr = json_get(p, "layer_report");
    if (lr) {
        if (lr->type != JSON_BOOL) {
            op_fail(out, NV_ERR_INVALID_PARAMS, "true or false", "layer_report must be true or false");
            return false;
        }
        ps->layer_report = lr->u.boolean;
    }
    const JsonValue *rc = json_get(p, "recoater");
    if (rc) {
        if (!op_quantity(out, rc, "clearance", DIM_LENGTH, "mm", &ps->recoater_clearance, &present)) return false;
        if (present && !(ps->recoater_clearance > 0)) {
            op_fail(out, NV_ERR_INVALID_PARAMS, "for example \"0.03 mm\", the machine's powder layer",
                    "recoater.clearance must be a positive length");
            return false;
        }
        snprintf(ps->recoater_source, sizeof ps->recoater_source, "%s", json_get_str(rc, "source", present ? "given with the request" : ""));
        if (!ps->layer_report) {
            op_fail(out, NV_ERR_INVALID_PARAMS, "drop layer_report: false", "the recoater check reads the per-layer report, which was switched off");
            return false;
        }
    }
    const JsonValue *oh = json_get(p, "overheating");
    if (oh && oh->type == JSON_BOOL) ps->overheating = oh->u.boolean;
    else if (oh && oh->type == JSON_OBJECT) {
        ps->overheating = json_get_bool(oh, "enabled", true);
        ps->overheating_flag = json_get_num(oh, "flag_above", 0);
        if (json_get(oh, "flag_above") && !(ps->overheating_flag >= 1)) {
            op_fail(out, NV_ERR_INVALID_PARAMS, "a ratio of at least 1, for example 2",
                    "overheating.flag_above is a hot-spot index: the hottest point over the layer's mean, so at least 1");
            return false;
        }
    } else if (oh) {
        op_fail(out, NV_ERR_INVALID_PARAMS, "true, or {\"flag_above\": 2}", "overheating must be true, false or an object");
        return false;
    }
    if (ps->overheating && json_get(p, "adaptive_mesh")) {
        op_fail(out, NV_ERR_UNSUPPORTED, "drop adaptive_mesh for the overheating check, or drop overheating",
                "the overheating check solves heat conduction on the voxel mesh, and the heat solver has no hanging-node "
                "constraints: on an adaptive mesh its temperature would jump across every coarse face");
        return false;
    }
    if (ps->overheating && !ps->layer_report) {
        op_fail(out, NV_ERR_INVALID_PARAMS, "drop layer_report: false", "the overheating check is reported per layer, and the per-layer report was switched off");
        return false;
    }
    const JsonValue *ht = json_get(p, "heat_treatment");
    if (ht) {
        ps->heat_treatment = true;
        if (!op_quantity(out, ht, "temperature", DIM_TEMPERATURE, "K", &ps->ht_temperature, &present)) return false;
        if (!present) {
            op_fail(out, NV_ERR_PRECONDITION, "heat_treatment.temperature, for example \"300 degC\"",
                    "a stress-relief treatment needs its temperature: the yield stress it caps at belongs to it");
            return false;
        }
        if (!op_quantity(out, ht, "yield_strength_at_temperature", DIM_PRESSURE, "MPa", &ps->ht_yield, &present)) return false;
        if (!present || !(ps->ht_yield > 0)) {
            op_fail(out, NV_ERR_PRECONDITION, "heat_treatment.yield_strength_at_temperature with its provenance and source",
                    "a stress-relief treatment caps the residual stress at the yield stress at the treatment temperature; "
                    "it was not given, and none ships with the engine");
            return false;
        }
        if (!op_quantity(out, ht, "youngs_modulus_at_temperature", DIM_PRESSURE, "MPa", &ps->ht_E, &present)) return false;
        if (present && !(ps->ht_E > 0)) {
            op_fail(out, NV_ERR_INVALID_PARAMS, NULL, "heat_treatment.youngs_modulus_at_temperature must be positive");
            return false;
        }
        double hold = -1;
        if (!op_quantity(out, ht, "hold_time", DIM_TIME, "h", &hold, &present)) return false;
        ps->ht_hold = present ? hold : -1;
        snprintf(ps->ht_provenance, sizeof ps->ht_provenance, "%s", json_get_str(ht, "provenance", ""));
        snprintf(ps->ht_source, sizeof ps->ht_source, "%s", json_get_str(ht, "source", ""));
        if (!prov_word_ok(ps->ht_provenance) || !ps->ht_source[0]) {
            op_fail(out, NV_ERR_PRECONDITION,
                    "heat_treatment.provenance (measured, published, user, assumed, inferred or calibrated) and "
                    "heat_treatment.source naming the document or test",
                    "the yield stress at the treatment temperature is a material property, not a knob: it is refused "
                    "without %s", !ps->ht_source[0] ? "a source" : "a valid provenance");
            return false;
        }
        ps->ht_max_iterations = (int)json_get_num(ht, "max_iterations", 1000);
        ps->ht_tolerance = json_get_num(ht, "tolerance", 1e-8);
        if (ps->ht_max_iterations < 1 || !(ps->ht_tolerance > 0)) {
            op_fail(out, NV_ERR_INVALID_PARAMS, NULL, "heat_treatment.max_iterations must be at least 1 and tolerance positive");
            return false;
        }
    }
    return true;
}

static double clearance_of(const LpbfProcessSettings *ps, double layer_thickness, bool *dflt) {
    *dflt = !(ps->recoater_clearance > 0);
    return *dflt ? layer_thickness : ps->recoater_clearance;
}

#define CLEARANCE_DEFAULT_WHY                                                                                                      \
    "default: the simulation layer thickness, because the recoater spreads the next layer of powder at that depth over the "     \
    "nominal top, and a point that rose more than that stands proud of the powder it lays. With lumped simulation layers this "  \
    "is more lenient than the machine: give recoater.clearance as the machine's powder layer (for example 0.03 mm) to check "    \
    "against the real blade gap"

void lpbf_process_model_json(const LpbfProcessSettings *ps, double layer_thickness, JsonValue *model) {
    JsonValue *o = json_set_object(model, "process_checks");
    json_set_bool(o, "layer_report", ps->layer_report);
    if (ps->layer_report) {
        bool dflt;
        double cl = clearance_of(ps, layer_thickness, &dflt);
        JsonValue *r = json_set_object(o, "recoater");
        json_set_number(r, "clearance_mm", 1e3 * cl);
        json_set_string(r, "clearance_source", dflt ? CLEARANCE_DEFAULT_WHY : ps->recoater_source);
    }
    json_set_bool(o, "overheating", ps->overheating);
    if (ps->overheating && ps->overheating_flag > 0) json_set_number(o, "overheating_flag_above", ps->overheating_flag);
    if (ps->heat_treatment) {
        JsonValue *h = json_set_object(o, "heat_treatment");
        json_set_number(h, "temperature_c", ps->ht_temperature - 273.15);
        if (ps->ht_hold >= 0) json_set_number(h, "hold_time_h", ps->ht_hold / 3600.0);
        json_set_number(h, "yield_strength_at_temperature_mpa", ps->ht_yield / 1e6);
        if (ps->ht_E > 0) json_set_number(h, "youngs_modulus_at_temperature_mpa", ps->ht_E / 1e6);
        json_set_string(h, "provenance", ps->ht_provenance);
        json_set_string(h, "source", ps->ht_source);
        json_set_int(h, "max_iterations", ps->ht_max_iterations);
        json_set_number(h, "tolerance", ps->ht_tolerance);
    }
}

/* ------------------------------------------------------------------------------------------------ the report */

void lpbf_process_free(LpbfCase *lc) {
    LpbfProcessReport *r = lc->process;
    if (!r) return;
    lpbf_heat_free(r->heat);
    free(r->row), free(r->lay), free(r->at), free(r->evol), free(r->ezmin), free(r->ezmax), free(r->evm), free(r->top), free(r->nstamp);
    free(r->hit), free(r->cond), free(r->hf_elem), free(r->hf_face), free(r->hf_T), free(r->hf_A);
    free(r);
    lc->process = NULL;
}

static size_t vox(const LpbfProcessReport *r, int i, int j, int k) {
    return ((size_t)k * (size_t)r->dim[1] + (size_t)j) * (size_t)r->dim[0] + (size_t)i;
}

bool lpbf_process_begin(LpbfCase *lc, const int *layer_of, int layers, bool report, char *err, size_t errlen) {
    lpbf_process_free(lc);
    const LpbfProcessSettings *ps = &lc->s.process;
    if (!report || !(ps->layer_report || ps->overheating || ps->heat_treatment)) return true;
    const ThermalCase *c = &lc->c;
    size_t ne = (size_t)c->nelems, nn = (size_t)c->nnodes;
    LpbfProcessReport *r = calloc(1, sizeof *r);
    if (!r) goto oom;
    lc->process = r;
    r->layers = layers;
    r->clearance = clearance_of(ps, lc->s.layer_thickness, &r->clearance_default);
    r->row = calloc((size_t)(layers > 0 ? layers : 1), sizeof *r->row);
    r->lay = malloc((ne ? ne : 1) * sizeof(int));
    r->evol = malloc((ne ? ne : 1) * sizeof(double)), r->ezmin = malloc((ne ? ne : 1) * sizeof(double));
    r->ezmax = malloc((ne ? ne : 1) * sizeof(double)), r->evm = malloc((ne ? ne : 1) * sizeof(double));
    r->top = calloc(ne ? ne : 1, 1);
    r->nstamp = calloc(nn ? nn : 1, sizeof(int));
    r->hit = calloc(HIT_LAYERS_MAX * HITS_PER_LAYER, sizeof *r->hit);
    if (!r->row || !r->lay || !r->evol || !r->ezmin || !r->ezmax || !r->evm || !r->top || !r->nstamp || !r->hit) goto oom;
    memcpy(r->lay, layer_of, ne * sizeof(int));
    for (int k = 0; k < layers; k++) {
        LayerRow *w = &r->row[k];
        w->z0 = INFINITY, w->z1 = -INFINITY, w->uplift = -INFINITY;
        w->hot = w->cl_mean = w->cl_max = NAN;
        w->hot_xyz[0] = w->hot_xyz[1] = w->hot_xyz[2] = NAN;
    }
    /* the element geometry, and the voxel grid every element covers (an adaptive element covers several) */
    double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
    for (size_t n = 0; n < nn; n++)
        for (int k = 0; k < 3; k++) lo[k] = fmin(lo[k], c->xyz[3 * n + (size_t)k]), hi[k] = fmax(hi[k], c->xyz[3 * n + (size_t)k]);
    for (int k = 0; k < 3; k++) {
        r->lo[k] = lo[k], r->h[k] = c->h[k] > 0 ? c->h[k] : 1e-3;
        r->dim[k] = (int)lround((hi[k] - lo[k]) / r->h[k]);
        if (r->dim[k] < 1) r->dim[k] = 1;
    }
    r->zplate = INFINITY;
    for (size_t n = 0; n < nn; n++)
        if (c->fixed && c->fixed[n]) r->zplate = fmin(r->zplate, c->xyz[3 * n + 2]);
    size_t ncell = (size_t)r->dim[0] * (size_t)r->dim[1] * (size_t)r->dim[2];
    r->at = malloc((ncell ? ncell : 1) * sizeof(int));
    if (!r->at) goto oom;
    for (size_t i = 0; i < ncell; i++) r->at[i] = -1;
    for (size_t e = 0; e < ne; e++) {
        double X[8][3], m[3] = {INFINITY, INFINITY, INFINITY}, M[3] = {-INFINITY, -INFINITY, -INFINITY};
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++) {
                X[a][k] = c->xyz[3 * (size_t)c->conn[8 * e + (size_t)a] + (size_t)k];
                m[k] = fmin(m[k], X[a][k]), M[k] = fmax(M[k], X[a][k]);
            }
        r->evol[e] = hex8_volume(X), r->ezmin[e] = m[2], r->ezmax[e] = M[2];
        int k = r->lay[e];
        if (k >= 0 && k < layers) r->row[k].z0 = fmin(r->row[k].z0, m[2]), r->row[k].z1 = fmax(r->row[k].z1, M[2]);
        int i0 = (int)lround((m[0] - lo[0]) / r->h[0]), i1 = (int)lround((M[0] - lo[0]) / r->h[0]);
        int j0 = (int)lround((m[1] - lo[1]) / r->h[1]), j1 = (int)lround((M[1] - lo[1]) / r->h[1]);
        int k0 = (int)lround((m[2] - lo[2]) / r->h[2]), k1 = (int)lround((M[2] - lo[2]) / r->h[2]);
        for (int q = k0; q < k1 && q < r->dim[2]; q++)
            for (int j = j0; j < j1 && j < r->dim[1]; j++)
                for (int i = i0; i < i1 && i < r->dim[0]; i++)
                    if (i >= 0 && j >= 0 && q >= 0) r->at[vox(r, i, j, q)] = (int)e;
    }
    if (ps->overheating) {
        if (c->nhang > 0) {
            snprintf(err, errlen, "the overheating check needs a conforming mesh, and this one has %d hanging nodes", c->nhang);
            return false;
        }
        r->cond = malloc(3 * (ne ? ne : 1) * sizeof(double));
        r->hf_elem = malloc((ne ? ne : 1) * sizeof(int)), r->hf_face = malloc(ne ? ne : 1);
        r->hf_T = malloc((ne ? ne : 1) * sizeof(double)), r->hf_A = malloc((ne ? ne : 1) * sizeof(double));
        if (!r->cond || !r->hf_elem || !r->hf_face || !r->hf_T || !r->hf_A) goto oom;
        /* the part conducts as the solid; a support band with its homogenised conduction fractions (x, y, z) when
         * the type has them, a homogeneous support with its stiffness fraction standing in for its solid fraction */
        for (size_t e = 0; e < ne; e++) {
            double *q = r->cond + 3 * e;
            q[0] = q[1] = q[2] = 1.0;
            if (!is_support(lc, (int)e)) continue;
            int b = c->elem_band ? c->elem_band[e] : -1;
            if (b >= 0 && c->support_band_props && b < c->support_nbands)
                for (int d = 0; d < 3; d++) q[d] = c->support_band_props[6 * (size_t)b + (size_t)d];
            else if (c->elem_stiff_scale)
                q[0] = q[1] = q[2] = fmax(c->elem_stiff_scale[e], 1e-6);
        }
        r->heat = lpbf_heat_new(c->nnodes, c->nelems, c->xyz, c->conn, r->cond, c->fixed, err, errlen);
        if (!r->heat) return false;
    }
    return true;
oom:
    snprintf(err, errlen, "out of memory for the per-layer report");
    return false;
}

static int cmp_hit(const void *a, const void *b) {
    double x = ((const Hit *)a)->uplift, y = ((const Hit *)b)->uplift;
    return x < y ? 1 : x > y ? -1 : 0;
}

bool lpbf_process_layer(LpbfCase *lc, const LpbfModel *model, int k, const int *elems, int n, char *err, size_t errlen) {
    LpbfProcessReport *r = lc->process;
    if (!r || k < 0 || k >= r->layers || !lc->s.process.layer_report) return true;
    const ThermalCase *c = &lc->c;
    const LpbfProcessSettings *ps = &lc->s.process;
    LayerRow *w = &r->row[k];
    const unsigned char *act = lpbf_active(model);
    const double *u = lpbf_u(model);
    size_t ne = (size_t)c->nelems;
    /* volumes and the largest displacement and stress over what is active now */
    lpbf_von_mises(model, r->evm);
    for (size_t e = 0; e < ne; e++) {
        if (!act[e]) continue;
        if (is_support(lc, (int)e)) {
            w->vol_support += r->evol[e];
            continue;
        }
        w->vol_part += r->evol[e];
        w->vm = fmax(w->vm, r->evm[e]);
        for (int a = 0; a < 8; a++) {
            size_t q = (size_t)c->conn[8 * e + (size_t)a];
            w->umax = fmax(w->umax, sqrt(u[3 * q] * u[3 * q] + u[3 * q + 1] * u[3 * q + 1] + u[3 * q + 2] * u[3 * q + 2]));
        }
    }
    /* the new layer: its cross-section, its overhang and its top surface, read off the voxels its elements cover */
    double area_vol = 0, tol = 1e-6 * r->h[2];
    int nheat = 0;
    Hit cand[HITS_PER_LAYER];
    int ncand = 0;
    for (int i = 0; i < n; i++) {
        int e = elems[i];
        bool sup = is_support(lc, e);
        if (sup) w->elements_support++;
        else w->elements_part++, area_vol += r->evol[e];
        r->top[e] = 0;
        double m[3] = {INFINITY, INFINITY, INFINITY}, M[3] = {-INFINITY, -INFINITY, -INFINITY};
        for (int a = 0; a < 8; a++)
            for (int d = 0; d < 3; d++) {
                double x = c->xyz[3 * (size_t)c->conn[8 * (size_t)e + (size_t)a] + (size_t)d];
                m[d] = fmin(m[d], x), M[d] = fmax(M[d], x);
            }
        int i0 = (int)lround((m[0] - r->lo[0]) / r->h[0]), i1 = (int)lround((M[0] - r->lo[0]) / r->h[0]);
        int j0 = (int)lround((m[1] - r->lo[1]) / r->h[1]), j1 = (int)lround((M[1] - r->lo[1]) / r->h[1]);
        int k0 = (int)lround((m[2] - r->lo[2]) / r->h[2]), k1 = (int)lround((M[2] - r->lo[2]) / r->h[2]);
        for (int q = k0; q < k1; q++)
            for (int jj = j0; jj < j1; jj++)
                for (int ii = i0; ii < i1; ii++) {
                    if (ii < 0 || jj < 0 || q < 0 || ii >= r->dim[0] || jj >= r->dim[1] || q >= r->dim[2]) continue;
                    double cell = r->h[0] * r->h[1];
                    /* overhang: a downward face of the part that rests neither on the plate nor on the part */
                    if (!sup) {
                        double zb = r->lo[2] + q * r->h[2];
                        bool on_plate = fabs(zb - r->zplate) <= tol;
                        int below = q > 0 ? r->at[vox(r, ii, jj, q - 1)] : -1;
                        if (!on_plate && (below < 0 || is_support(lc, below))) {
                            if (below >= 0) w->overhang_support += cell;
                            else w->overhang += cell;
                        }
                    }
                    /* top surface: nothing above it is built yet */
                    int above = q + 1 < r->dim[2] ? r->at[vox(r, ii, jj, q + 1)] : -1;
                    if (above < 0 || r->lay[above] > k) r->top[e] = 1;
                }
        if (!r->top[e]) continue;
        if (ps->overheating && r->heat) {
            r->hf_elem[nheat] = e, r->hf_face[nheat] = (unsigned char)lpbf_hex_face(c->xyz, c->conn, e, +1);
            nheat++;
        }
        /* the rise of the top surface: u_z at the element's top corners (hanging nodes interpolate between them) */
        for (int a = 0; a < 8; a++) {
            size_t q = (size_t)c->conn[8 * (size_t)e + (size_t)a];
            if (fabs(c->xyz[3 * q + 2] - M[2]) > tol) continue;
            double uz = u[3 * q + 2];
            if (uz > w->uplift)
                w->uplift = uz, w->uplift_xy[0] = c->xyz[3 * q], w->uplift_xy[1] = c->xyz[3 * q + 1], w->uplift_support = sup;
            if (uz > r->clearance && r->nstamp[q] != k + 1) {
                r->nstamp[q] = k + 1; /* each node once per layer */
                w->above++;
                Hit hh = {k, c->xyz[3 * q], c->xyz[3 * q + 1], c->xyz[3 * q + 2], uz, sup};
                if (ncand < HITS_PER_LAYER) cand[ncand++] = hh;
                else {
                    int lowest = 0;
                    for (int h = 1; h < ncand; h++)
                        if (cand[h].uplift < cand[lowest].uplift) lowest = h;
                    if (uz > cand[lowest].uplift) cand[lowest] = hh;
                }
            }
        }
    }
    double height = w->z1 - w->z0;
    w->area = height > 0 ? area_vol / height : 0;
    if (!isfinite(w->uplift)) w->uplift = 0;
    if (w->above > 0) {
        r->nflagged++;
        qsort(cand, (size_t)ncand, sizeof cand[0], cmp_hit);
        for (int h = 0; h < ncand && r->nhit < HIT_LAYERS_MAX * HITS_PER_LAYER; h++) r->hit[r->nhit++] = cand[h];
    }
    /* the overheating indicator: one steady solve with the heat on the new top faces */
    if (ps->overheating && r->heat && nheat > 0) {
        char herr[200];
        if (lpbf_heat_solve(r->heat, act, nheat, r->hf_elem, r->hf_face, r->hf_T, r->hf_A, herr, sizeof herr)) {
            double sa = 0, sta = 0, tmax = -INFINITY;
            int imax = 0;
            for (int i = 0; i < nheat; i++) {
                sa += r->hf_A[i], sta += r->hf_T[i] * r->hf_A[i];
                if (r->hf_T[i] > tmax) tmax = r->hf_T[i], imax = i;
            }
            w->cl_mean = sa > 0 ? sta / sa : NAN, w->cl_max = tmax;
            w->hot = w->cl_mean > 0 ? tmax / w->cl_mean : NAN;
            const int *cn = c->conn + 8 * (size_t)r->hf_elem[imax];
            for (int d = 0; d < 3; d++) {
                double x = 0;
                for (int a = 0; a < 4; a++) x += c->xyz[3 * (size_t)cn[HEX8_FACE_NODES[r->hf_face[imax]][a]] + (size_t)d] / 4;
                w->hot_xyz[d] = x;
            }
        } else {
            if (!r->heat_failed) snprintf(r->heat_error, sizeof r->heat_error, "layer %d: %s", k + 1, herr);
            r->heat_failed++;
        }
    }
    (void)err, (void)errlen;
    return true;
}

/* the protocol's tip: the largest u_z over the nodes at the free end (x = the part's largest x) */
static double tip_uz(const LpbfCase *lc, const double *u) {
    const ThermalCase *c = &lc->c;
    double tol = 1e-6 * fmax(lc->tip_x, 1e-3), best = -INFINITY;
    for (int n = 0; n < c->nnodes; n++)
        if (fabs(c->xyz[3 * n] - lc->tip_x) < tol) best = fmax(best, u[3 * n + 2]);
    return isfinite(best) ? best : 0;
}

static double part_umax(const LpbfCase *lc, const LpbfModel *model) {
    const ThermalCase *c = &lc->c;
    const double *u = lpbf_u(model);
    const unsigned char *act = lpbf_active(model);
    double best = 0;
    for (int e = 0; e < c->nelems; e++) {
        if (!act[e] || is_support(lc, e)) continue;
        for (int a = 0; a < 8; a++) {
            size_t q = (size_t)c->conn[8 * (size_t)e + (size_t)a];
            best = fmax(best, sqrt(u[3 * q] * u[3 * q] + u[3 * q + 1] * u[3 * q + 1] + u[3 * q + 2] * u[3 * q + 2]));
        }
    }
    return best;
}

bool lpbf_process_heat_treatment(LpbfCase *lc, LpbfModel *model, char *err, size_t errlen) {
    const LpbfProcessSettings *ps = &lc->s.process;
    if (!ps->heat_treatment) return true;
    const ThermalCase *c = &lc->c;
    unsigned char *count = malloc((size_t)(c->nelems ? c->nelems : 1));
    if (!count) {
        snprintf(err, errlen, "out of memory for the stress relief");
        return false;
    }
    for (int e = 0; e < c->nelems; e++) count[e] = !is_support(lc, e);
    LpbfMesh mesh = {c->nnodes, c->nelems, c->xyz, c->conn};
    double tip0 = tip_uz(lc, lpbf_u(model)), um0 = part_umax(lc, model);
    LpbfReliefStats st;
    double cap = lpbf_relief_cap(ps->ht_yield, lc->s.E, ps->ht_E);
    bool ok = lpbf_stress_relief(model, &mesh, cap, lc->s.yield_stress, lc->s.hardening, lc->s.max_newton, lc->s.newton_tol,
                                 ps->ht_max_iterations, ps->ht_tolerance, count, &st, err, errlen);
    free(count);
    if (!ok) return false;
    LpbfProcessReport *r = lc->process;
    if (r) {
        r->ht_done = true, r->ht = st;
        r->ht_tip_before = tip0, r->ht_tip_after = tip_uz(lc, lpbf_u(model));
        r->ht_umax_before = um0, r->ht_umax_after = part_umax(lc, model);
    }
    return true;
}

/* ------------------------------------------------------------------------------------------------ output */

static JsonValue *row_json(const LpbfProcessReport *r, int k, bool heat) {
    const LayerRow *w = &r->row[k];
    JsonValue *o = json_object();
    json_set_int(o, "layer", k + 1);
    json_set_number(o, "z_bottom_mm", 1e3 * w->z0);
    json_set_number(o, "z_top_mm", 1e3 * w->z1);
    json_set_number(o, "part_volume_active_mm3", 1e9 * w->vol_part);
    if (w->vol_support > 0) json_set_number(o, "support_volume_active_mm3", 1e9 * w->vol_support);
    json_set_number(o, "cross_section_area_mm2", 1e6 * w->area);
    json_set_number(o, "overhang_area_mm2", 1e6 * w->overhang);
    json_set_number(o, "overhang_on_support_mm2", 1e6 * w->overhang_support);
    json_set_number(o, "max_displacement_mm", 1e3 * w->umax);
    json_set_number(o, "top_uplift_mm", 1e3 * w->uplift);
    json_set(o, "top_uplift_xyz_mm", json_vec3(1e3 * w->uplift_xy[0], 1e3 * w->uplift_xy[1], 1e3 * w->z1));
    json_set_int(o, "top_points_above_clearance", w->above);
    json_set_number(o, "max_von_mises_mpa", w->vm / 1e6);
    if (heat) {
        json_set_number(o, "hot_spot_index", w->hot);
        json_set_number(o, "conduction_length_mean_mm", 1e3 * w->cl_mean);
        json_set_number(o, "conduction_length_max_mm", 1e3 * w->cl_max);
        json_set(o, "hot_spot_xyz_mm", json_vec3(1e3 * w->hot_xyz[0], 1e3 * w->hot_xyz[1], 1e3 * w->hot_xyz[2]));
    }
    return o;
}

static const char *const ROW_DEFS =
    "per simulation layer, after its equilibrium: z range of its elements; the part volume active after it (supports "
    "separately); cross_section_area, the layer's part volume over its height (its mean cross-section); overhang_area, "
    "downward faces of the layer's part voxels resting neither on the plate nor on the part (over powder), and "
    "overhang_on_support, those resting on supports; max_displacement, the largest |u| over the active part's nodes; "
    "top_uplift, the largest u_z over the new top surface (the upward faces of the layer's part and support voxels that "
    "nothing built yet covers), measured from the nominal height where the recoater lays the next layer, with its "
    "nominal x y and the layer's top z; max_von_mises, the largest element mean of the eight Gauss-point values over "
    "the active part; largest_von_mises_layer, the lowest layer whose max_von_mises is within 1e-9 relative of the largest";

static void recoater_json(const LpbfProcessReport *r, JsonValue *rc, const LpbfProcessSettings *ps) {
    json_set_number(rc, "clearance_mm", 1e3 * r->clearance);
    json_set_string(rc, "clearance_source", r->clearance_default ? CLEARANCE_DEFAULT_WHY : ps->recoater_source);
    json_set_string(rc, "rule", "a layer is flagged when any point of its new top surface rose above its nominal height by more "
                                "than the clearance: the blade spreading the next layer would meet it");
    json_set_int(rc, "flagged_layers_count", r->nflagged);
    double best = -INFINITY;
    int kb = -1;
    for (int k = 0; k < r->layers; k++)
        if (r->row[k].uplift > best) best = r->row[k].uplift, kb = k;
    if (kb >= 0) {
        json_set_number(rc, "largest_uplift_mm", 1e3 * best);
        json_set_int(rc, "largest_uplift_layer", kb + 1);
        json_set(rc, "largest_uplift_xy_mm", json_numbers((double[2]){1e3 * r->row[kb].uplift_xy[0], 1e3 * r->row[kb].uplift_xy[1]}, 2));
        json_set_bool(rc, "largest_uplift_on_support", r->row[kb].uplift_support);
    }
    JsonValue *fl = json_set_array(rc, "flagged");
    for (int i = 0; i < r->nhit;) {
        int k = r->hit[i].layer;
        JsonValue *o = json_object();
        json_set_int(o, "layer", k + 1);
        json_set_number(o, "z_top_mm", 1e3 * r->row[k].z1);
        json_set_number(o, "uplift_mm", 1e3 * r->row[k].uplift);
        json_set_int(o, "points_above_clearance", r->row[k].above);
        JsonValue *pts = json_set_array(o, "highest_points");
        for (; i < r->nhit && r->hit[i].layer == k; i++) {
            JsonValue *p = json_object();
            json_set(p, "xy_mm", json_numbers((double[2]){1e3 * r->hit[i].x, 1e3 * r->hit[i].y}, 2));
            json_set_number(p, "uplift_mm", 1e3 * r->hit[i].uplift);
            json_set_string(p, "on", r->hit[i].support ? "support" : "part");
            json_push(pts, p);
        }
        json_push(fl, o);
    }
    if (r->nflagged > HIT_LAYERS_MAX)
        json_set_string(rc, "flagged_note", "the first 64 flagged layers are listed; layers.csv has every layer's count");
    json_set_string(rc, "verdict", r->nflagged ? "recoater interference risk: see flagged" : "no layer rose above the clearance");
}

typedef struct HotIdx {
    int k;
    double v;
} HotIdx;

static int cmp_hotidx(const void *a, const void *b) {
    double x = ((const HotIdx *)a)->v, y = ((const HotIdx *)b)->v;
    return x < y ? 1 : x > y ? -1 : 0;
}

static void overheating_json(const LpbfProcessReport *r, JsonValue *oh, const LpbfProcessSettings *ps) {
    json_set_string(oh, "method", "per layer, one steady heat-conduction solve on the active part and supports: a uniform flux "
                                  "into the new layer's top faces, the build plate at a fixed temperature, every other face "
                                  "adiabatic (powder left out). Linear with a uniform conductivity, so it needs no material value");
    json_set_string(oh, "conduction_length_definition", "k (T - T_plate) / q in mm: the length of a straight bar with the same thermal "
                                                         "resistance from that point of the new top to the plate");
    json_set_string(oh, "hot_spot_index_definition", "the largest conduction length over the new top faces divided by their "
                                                     "area-weighted mean: 1 is uniform, 2 means a spot heats twice the layer's mean");
    json_set_string(oh, "scope", "an indicator of where heat accumulates, not a temperature: no laser path, no time, no heat "
                                 "capacity, no powder conduction; supports conduct with their homogenised fractions");
    HotIdx *hi = malloc((size_t)(r->layers > 0 ? r->layers : 1) * sizeof *hi);
    int nh = 0;
    for (int k = 0; k < r->layers && hi; k++)
        if (isfinite(r->row[k].hot)) hi[nh].k = k, hi[nh].v = r->row[k].hot, nh++;
    json_set_int(oh, "layers_solved", nh);
    if (hi) qsort(hi, (size_t)nh, sizeof *hi, cmp_hotidx);
    JsonValue *worst = json_set_array(oh, "worst_layers");
    for (int i = 0; i < nh && i < 5; i++) json_push(worst, row_json(r, hi[i].k, true));
    if (ps->overheating_flag > 0) {
        json_set_number(oh, "flag_above", ps->overheating_flag);
        JsonValue *fl = json_set_array(oh, "flagged_layers");
        for (int i = 0; i < nh; i++)
            if (hi[i].v > ps->overheating_flag) json_push(fl, json_number(hi[i].k + 1));
    }
    if (r->heat_failed) {
        json_set_int(oh, "layers_not_solved", r->heat_failed);
        json_set_string(oh, "first_failure", r->heat_error);
    }
    free(hi);
}

static void heat_treatment_json(const LpbfCase *lc, const LpbfProcessReport *r, JsonValue *h) {
    const LpbfProcessSettings *ps = &lc->s.process;
    json_set_number(h, "temperature_c", ps->ht_temperature - 273.15);
    if (ps->ht_hold >= 0) json_set_number(h, "hold_time_h", ps->ht_hold / 3600.0);
    json_set_number(h, "yield_strength_at_temperature_mpa", ps->ht_yield / 1e6);
    if (ps->ht_E > 0) json_set_number(h, "youngs_modulus_at_temperature_mpa", ps->ht_E / 1e6);
    json_set_number(h, "cap_mpa", r->ht.cap / 1e6);
    json_set_string(h, "cap_rule", ps->ht_E > 0
        ? "the yield stress at temperature times E / E(T): uniform heating keeps the elastic strain, so the stress at "
          "temperature is E(T) / E of the stress at room temperature, and cooling scales it back"
        : "the yield stress at temperature itself: the modulus change with temperature was not given, so the stress at "
          "temperature is taken equal to the stress at room temperature (give youngs_modulus_at_temperature to refine)");
    json_set_string(h, "provenance", ps->ht_provenance);
    json_set_string(h, "source", ps->ht_source);
    json_set_number(h, "peak_von_mises_before_mpa", r->ht.peak_vm_before / 1e6);
    json_set_number(h, "peak_von_mises_after_mpa", r->ht.peak_vm_after / 1e6);
    json_set_string(h, "peak_von_mises_definition", "largest Gauss-point value over the part (supports excluded)");
    json_set_number(h, "peak_relaxation_strain", r->ht.peak_relaxation_strain);
    json_set_number(h, "relaxed_volume_fraction", r->ht.relaxed_volume_fraction);
    json_set_number(h, "max_displacement_change_mm", 1e3 * r->ht.max_du);
    json_set_number(h, "tip_uz_before_treatment_mm", 1e3 * r->ht_tip_before);
    json_set_number(h, "tip_uz_after_treatment_mm", 1e3 * r->ht_tip_after);
    json_set_number(h, "max_displacement_before_treatment_mm", 1e3 * r->ht_umax_before);
    json_set_number(h, "max_displacement_after_treatment_mm", 1e3 * r->ht_umax_after);
    json_set_int(h, "newton_iterations", r->ht.newton_iterations);
    json_set_number(h, "equilibrium_error", r->ht.equilibrium_error);
    json_set_string(h, "model", "between the build and the cut, on the plate and on its supports: every Gauss-point stress is "
                                "returned radially onto the von Mises cap (the hydrostatic part kept, perfectly plastic), then the "
                                "part re-equilibrates with the build's modified Newton loop; the cut and the support removal "
                                "follow with the build's own plasticity. Homogenised supports relax at their stiffness fraction of "
                                "the cap; typed supports are elastic and keep their stress");
    json_set_string(h, "scope", "the cap is the whole treatment: creep during the hold, recovery of hardening, a plate of "
                                "another material expanding differently, and distortion from the heating itself are not modelled. "
                                "With a plastic build the relaxation's plastic strain adds to the build's and hardens with it");
}

void lpbf_process_json(const LpbfCase *lc, JsonValue *results) {
    const LpbfProcessReport *r = lc->process;
    const LpbfProcessSettings *ps = &lc->s.process;
    if (!r) return;
    if (ps->layer_report && r->layers > 0) {
        JsonValue *L = json_set_object(results, "layer_report");
        json_set_int(L, "count", r->layers);
        json_set_string(L, "definitions", ROW_DEFS);
        json_set_string(L, "files", "layers.csv and layers.json in the run directory, one row per layer");
        if (r->layers <= ROWS_IN_SUMMARY) {
            JsonValue *rows = json_set_array(L, "rows");
            for (int k = 0; k < r->layers; k++) json_push(rows, row_json(r, k, ps->overheating));
        } else {
            json_set_string(L, "rows_note", "more than 60 layers: the rows are in the files; the extremes follow");
        }
        /* the layer of the largest von Mises: the lowest layer within 1e-9 relative of the largest, so that layers tied at
         * the yield cap (equal up to round-off) give the same answer whatever the solver's order of operations */
        int kv = 0, ko = 0;
        double vmax = r->row[0].vm;
        for (int k = 1; k < r->layers; k++) {
            if (r->row[k].vm > vmax) vmax = r->row[k].vm;
            if (r->row[k].overhang > r->row[ko].overhang) ko = k;
        }
        while (kv < r->layers - 1 && r->row[kv].vm < vmax - 1e-9 * fabs(vmax)) kv++;
        json_set_int(L, "largest_von_mises_layer", kv + 1);
        json_set_int(L, "largest_overhang_layer", ko + 1);
        recoater_json(r, json_set_object(results, "recoater"), ps);
    }
    if (ps->overheating) overheating_json(r, json_set_object(results, "overheating"), ps);
    if (ps->heat_treatment && r->ht_done) heat_treatment_json(lc, r, json_set_object(results, "heat_treatment"));
}

static void csv_num(FILE *f, double v, double scale) {
    if (isfinite(v)) fprintf(f, ",%.9g", v * scale);
    else fputs(",", f);
}

bool lpbf_process_write(const LpbfCase *lc, const char *run_dir, char *err, size_t errlen) {
    const LpbfProcessReport *r = lc->process;
    const LpbfProcessSettings *ps = &lc->s.process;
    if (!r || !ps->layer_report || r->layers <= 0) return true;
    char path[NV_PATH_MAX];
    path_join(path, sizeof path, run_dir, "layers.csv");
    FILE *f = fopen(path, "w");
    if (!f) {
        snprintf(err, errlen, "cannot write %s", path);
        return false;
    }
    /* a scan frame, an angle on the plate or a shear: each layer's tensor and printed layers (section 21) */
    int *layer_of = NULL, *count = NULL, layers = 0;
    long *first = NULL;
    double *eps6 = NULL;
    if (lpbf_strain_general(&lc->s)) {
        layer_of = malloc((size_t)(lc->c.nelems ? lc->c.nelems : 1) * sizeof(int));
        layers = layer_of ? lpbf_layer_assign(lc, layer_of) : 0;
        size_t L = (size_t)(layers > 0 ? layers : 1);
        eps6 = malloc(6 * L * sizeof(double)), first = malloc(L * sizeof(long)), count = malloc(L * sizeof(int));
        if (!layer_of || !eps6 || !first || !count || layers != r->layers ||
            !lpbf_strain_layers(lc, layer_of, layers, eps6, first, count, err, errlen)) {
            if (layers != r->layers) snprintf(err, errlen, "the layers' strains do not match the per-layer report");
            free(layer_of), free(eps6), free(first), free(count);
            fclose(f);
            return false;
        }
    }
    fputs("layer,z_bottom_mm,z_top_mm,part_volume_active_mm3,support_volume_active_mm3,cross_section_area_mm2,overhang_area_mm2,"
          "overhang_on_support_mm2,max_displacement_mm,top_uplift_mm,top_uplift_x_mm,top_uplift_y_mm,top_points_above_clearance,"
          "max_von_mises_mpa,hot_spot_index,conduction_length_mean_mm,conduction_length_max_mm", f);
    if (eps6) fputs(",printed_layer_first,printed_layers,eps_xx,eps_yy,eps_zz,eps_xy,eps_yz,eps_zx", f);
    fputc('\n', f);
    for (int k = 0; k < r->layers; k++) {
        const LayerRow *w = &r->row[k];
        fprintf(f, "%d", k + 1);
        csv_num(f, w->z0, 1e3), csv_num(f, w->z1, 1e3), csv_num(f, w->vol_part, 1e9), csv_num(f, w->vol_support, 1e9);
        csv_num(f, w->area, 1e6), csv_num(f, w->overhang, 1e6), csv_num(f, w->overhang_support, 1e6), csv_num(f, w->umax, 1e3);
        csv_num(f, w->uplift, 1e3), csv_num(f, w->uplift_xy[0], 1e3), csv_num(f, w->uplift_xy[1], 1e3);
        fprintf(f, ",%d", w->above);
        csv_num(f, w->vm, 1e-6), csv_num(f, w->hot, 1), csv_num(f, w->cl_mean, 1e3), csv_num(f, w->cl_max, 1e3);
        if (eps6) {
            if (count[k] > 0) fprintf(f, ",%ld,%d", first[k], count[k]);
            else fputs(",,", f);
            for (int q = 0; q < 6; q++) fprintf(f, ",%.17g", eps6[6 * (size_t)k + (size_t)q]);
        }
        fputc('\n', f);
    }
    bool ok = fclose(f) == 0;
    JsonValue *o = json_object();
    json_set_string(o, "analysis", "lpbf_build per-layer report");
    json_set_string(o, "definitions", ROW_DEFS);
    JsonValue *rows = json_set_array(o, "rows");
    for (int k = 0; k < r->layers; k++) {
        JsonValue *row = row_json(r, k, ps->overheating);
        if (eps6) {
            if (count[k] > 0) json_set_int(row, "printed_layer_first", first[k]), json_set_int(row, "printed_layers", count[k]);
            json_set(row, "inherent_strain_model_axes", json_numbers(eps6 + 6 * (size_t)k, 6));
        }
        json_push(rows, row);
    }
    free(layer_of), free(eps6), free(first), free(count);
    recoater_json(r, json_set_object(o, "recoater"), ps);
    if (ps->overheating) overheating_json(r, json_set_object(o, "overheating"), ps);
    path_join(path, sizeof path, run_dir, "layers.json");
    ok = json_write_file(path, o, JSON_PRETTY) && ok;
    json_free(o);
    if (!ok) snprintf(err, errlen, "cannot write the per-layer report in %s", run_dir);
    return ok;
}
