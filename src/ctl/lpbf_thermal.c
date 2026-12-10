/* lpbf_thermal.c - the layer-lumped thermal history of the LPBF build (docs/contracts/lpbf-build.md section 23) */

#include "lpbf_thermal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../core/paths.h"
#include "../fem/hex8.h"
#include "../fem/thermal.h"
#include "../mech/fffprint.h"
#include "../mech/lpbf_heat.h"
#include "jobs.h"
#include "lpbf_build.h"
#include "ops_internal.h"

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static bool prov_word_ok(const char *w) {
    static const char *const OK[] = {"measured", "published", "user", "assumed", "inferred", "calibrated"};
    for (size_t i = 0; i < sizeof OK / sizeof OK[0]; i++)
        if (!strcmp(w, OK[i])) return true;
    return false;
}

/* ------------------------------------------------------------------------------------------------ the input */

/* a temperature of thermal_history: a string with its unit. A bare number is refused naming the key (section 23.8, R3):
 * the FFF print reads its bare temperatures in degC, and kelvin here would turn "80" into a plate at -193 degC */
static bool temperature(struct OpResult *out, const JsonValue *th, const char *key, double *K, bool *present) {
    const JsonValue *v = json_get(th, key);
    if (v && v->type == JSON_NUMBER) {
        if (present) *present = true;
        op_fail(out, NV_ERR_INVALID_UNIT, "give the temperature with its unit, for example \"80 degC\" or \"353.15 K\"",
                "thermal_history.%s: the bare number %.10g has no unit; a temperature of the thermal history needs one", key, v->u.number);
        return false;
    }
    return op_quantity(out, th, key, DIM_TEMPERATURE, "K", K, present);
}

static const char *const KEYS[] = {"deposition_temperature", "plate_temperature", "layer_time", "recoat_time", "scan",
                                   "printed_layer_thickness", "film_coefficient", "gas_temperature", "report_above",
                                   "substeps", "provenance", "source"};

bool lpbf_thermal_parse(const JsonValue *p, struct OpResult *out, LpbfThermalSettings *ts, double sim_layer, double printed_from_scan) {
    memset(ts, 0, sizeof *ts);
    ts->T_gas = NAN, ts->report_above = NAN, ts->substeps = 16;
    const JsonValue *th = json_get(p, "thermal_history");
    if (!th) return true;
    if (th->type != JSON_OBJECT) {
        op_fail(out, NV_ERR_INVALID_PARAMS, "thermal_history: {deposition_temperature, plate_temperature, layer_time, printed_layer_thickness, "
                "provenance, source}", "thermal_history must be an object");
        return false;
    }
    for (size_t i = 0; i < json_len(th); i++) { /* the schema says the same; the engine is reached without it too */
        const char *k = json_key_at(th, i);
        bool known = false;
        for (size_t j = 0; j < sizeof KEYS / sizeof KEYS[0] && !known; j++) known = !strcmp(k, KEYS[j]);
        if (!known) {
            op_fail(out, NV_ERR_INVALID_PARAMS, "see lpbf-build.md section 23.2 for the keys", "thermal_history.%s is not a key of the thermal "
                    "history", k);
            return false;
        }
    }
    ts->on = true;
    if (json_get(p, "adaptive_mesh")) {
        op_fail(out, NV_ERR_UNSUPPORTED, "drop adaptive_mesh for the thermal history, or drop thermal_history",
                "thermal_history: the thermal history conducts heat on the voxel mesh, and the engine has no hanging-node constraints: "
                "on an adaptive mesh its temperature would jump across every coarse face");
        return false;
    }
    if (!strcmp(json_get_str(p, "mode", "layer_by_layer"), "whole_part")) {
        op_fail(out, NV_ERR_INVALID_PARAMS, "leave mode at layer_by_layer, or drop thermal_history",
                "thermal_history: a whole-part build has no layers in time, so it has no thermal history");
        return false;
    }
    const char *prov = json_get_str(th, "provenance", ""), *src = json_get_str(th, "source", "");
    if (!prov_word_ok(prov) || !src[0]) {
        op_fail(out, NV_ERR_PRECONDITION, "thermal_history.provenance (measured, published, user, assumed, inferred or calibrated) and "
                "thermal_history.source", "thermal_history: the plate temperature and the layer times are the machine's process "
                "values: say where they come from");
        return false;
    }
    if (strlen(src) >= sizeof ts->source) {
        op_fail(out, NV_ERR_INVALID_PARAMS, NULL, "thermal_history.source: must be at most %zu characters", sizeof ts->source - 1);
        return false;
    }
    snprintf(ts->prov, sizeof ts->prov, "%s", prov);
    snprintf(ts->source, sizeof ts->source, "%s", src);
    bool present = false;
    const JsonValue *dt = json_get(th, "deposition_temperature");
    const char *dw = json_str(dt);
    if (!dt) {
        op_fail(out, NV_ERR_PRECONDITION, "thermal_history.deposition_temperature, for example \"1260 degC\" or \"solidus\" (the assigned "
                "material's)", "thermal_history: the temperature a lumped layer is deposited at is required; it lumps the melt pool and "
                "the laser path, and the engine chooses none");
        return false;
    }
    if (dw && (!strcmp(dw, "solidus") || !strcmp(dw, "liquidus"))) {
        ts->dep_from = !strcmp(dw, "solidus") ? 1 : 2; /* lpbf_thermal_check takes the material's value and source */
    } else {
        if (!temperature(out, th, "deposition_temperature", &ts->T_dep, &present)) return false;
        snprintf(ts->dep_source, sizeof ts->dep_source, "thermal_history.source: %s", ts->source);
    }
    if (!temperature(out, th, "plate_temperature", &ts->T_plate, &present)) return false;
    if (!present) {
        op_fail(out, NV_ERR_PRECONDITION, "thermal_history.plate_temperature, for example \"80 degC\", the machine's preheat",
                "thermal_history: the build plate's temperature is required");
        return false;
    }
    if (!(ts->T_plate > 0)) {
        op_fail(out, NV_ERR_INVALID_PARAMS, NULL, "thermal_history.plate_temperature must be above absolute zero");
        return false;
    }
    bool lt = false, rt = false;
    if (!op_quantity(out, th, "layer_time", DIM_TIME, "s", &ts->layer_time, &lt)) return false;
    if (!op_quantity(out, th, "recoat_time", DIM_TIME, "s", &ts->recoat_time, &rt)) return false;
    const JsonValue *sc = json_get(th, "scan");
    if (lt && (rt || sc)) {
        op_fail(out, NV_ERR_INVALID_PARAMS, "give layer_time, or recoat_time with scan, not both",
                "thermal_history: layer_time is the whole time of a printed layer, so it cannot be given with recoat_time and scan");
        return false;
    }
    if (!lt && !(rt && sc)) {
        op_fail(out, NV_ERR_PRECONDITION, "thermal_history.layer_time (recoat and exposure of one printed layer, for example \"20 s\"), or "
                "recoat_time with scan {speed, hatch_spacing}", "thermal_history: the time between layers is required");
        return false;
    }
    if (lt && !(ts->layer_time > 0)) {
        op_fail(out, NV_ERR_INVALID_PARAMS, NULL, "thermal_history.layer_time must be a positive time");
        return false;
    }
    if (rt) {
        if (!(ts->recoat_time >= 0)) {
            op_fail(out, NV_ERR_INVALID_PARAMS, NULL, "thermal_history.recoat_time must be a time of at least 0 s");
            return false;
        }
        if (sc->type != JSON_OBJECT) {
            op_fail(out, NV_ERR_INVALID_PARAMS, "scan: {\"speed\": \"960 mm/s\", \"hatch_spacing\": \"0.11 mm\"}", "thermal_history.scan must be an object");
            return false;
        }
        bool ps = false, ph = false;
        if (!op_quantity(out, sc, "speed", DIM_SPEED, "mm/s", &ts->scan_speed, &ps)) return false;
        if (!op_quantity(out, sc, "hatch_spacing", DIM_LENGTH, "mm", &ts->hatch, &ph)) return false;
        if (!ps || !ph || !(ts->scan_speed > 0) || !(ts->hatch > 0)) {
            op_fail(out, NV_ERR_PRECONDITION, "scan: {\"speed\": \"960 mm/s\", \"hatch_spacing\": \"0.11 mm\"}",
                    "thermal_history.scan needs a positive speed and hatch_spacing: the exposure time of a layer is its scanned area over "
                    "their product");
            return false;
        }
        for (size_t i = 0; i < json_len(sc); i++)
            if (strcmp(json_key_at(sc, i), "speed") && strcmp(json_key_at(sc, i), "hatch_spacing")) {
                op_fail(out, NV_ERR_INVALID_PARAMS, NULL, "thermal_history.scan.%s is not a key of the scan", json_key_at(sc, i));
                return false;
            }
    }
    if (!op_quantity(out, th, "printed_layer_thickness", DIM_LENGTH, "mm", &ts->printed_layer, &present)) return false;
    if (!present) {
        op_fail(out, NV_ERR_PRECONDITION, "thermal_history.printed_layer_thickness, for example \"0.04 mm\"",
                "thermal_history: the printed layer thickness is required: a simulation layer lumps the printed layers inside it and lasts "
                "what the machine needs for all of them");
        return false;
    }
    if (!(ts->printed_layer > 0) || ts->printed_layer > sim_layer * (1 + 1e-9)) {
        op_fail(out, NV_ERR_INVALID_PARAMS, "a printed layer between 0 and the simulation layer thickness",
                "thermal_history.printed_layer_thickness %.6g mm must be positive and at most the simulation layer (%.6g mm)",
                1e3 * ts->printed_layer, 1e3 * sim_layer);
        return false;
    }
    if (printed_from_scan > 0 && fabs(printed_from_scan - ts->printed_layer) > 1e-9 * printed_from_scan) {
        op_fail(out, NV_ERR_PRECONDITION, "give the same printed layer in thermal_history and scan_strategy",
                "thermal_history.printed_layer_thickness %.6g mm differs from the scan strategy's printed layer %.6g mm", 1e3 * ts->printed_layer,
                1e3 * printed_from_scan);
        return false;
    }
    if (!op_quantity(out, th, "film_coefficient", DIM_HEAT_TRANSFER_COEFFICIENT, "W/(m^2 K)", &ts->film, &present)) return false;
    if (present && !(ts->film >= 0)) {
        op_fail(out, NV_ERR_INVALID_PARAMS, NULL, "thermal_history.film_coefficient must be at least 0");
        return false;
    }
    bool gp = false;
    if (!temperature(out, th, "gas_temperature", &ts->T_gas, &gp)) return false;
    if (!gp) ts->T_gas = NAN;
    if (ts->film > 0 && !gp) {
        op_fail(out, NV_ERR_PRECONDITION, "thermal_history.gas_temperature, for example \"40 degC\"",
                "thermal_history: a film coefficient exchanges heat with a gas, and its temperature is required");
        return false;
    }
    if (gp && !(ts->T_gas > 0)) {
        op_fail(out, NV_ERR_INVALID_PARAMS, NULL, "thermal_history.gas_temperature must be above absolute zero");
        return false;
    }
    if (!temperature(out, th, "report_above", &ts->report_above, &present)) return false;
    if (!present) ts->report_above = NAN;
    const JsonValue *ss = json_get(th, "substeps");
    if (ss) {
        if (!json_is_integer(ss) || ss->u.number < 2 || ss->u.number > 400) {
            op_fail(out, NV_ERR_INVALID_PARAMS, "an integer from 2 to 400 (default 16)", "thermal_history.substeps must be an integer from 2 to 400");
            return false;
        }
        ts->substeps = (int)ss->u.number;
    }
    if (ts->dep_from == 0) { /* the temperatures known now; solidus and liquidus are checked with the material */
        if (!(ts->T_dep > ts->T_plate)) {
            op_fail(out, NV_ERR_INVALID_PARAMS, NULL, "thermal_history.deposition_temperature (%.2f degC) must be above the plate temperature "
                    "(%.2f degC)", ts->T_dep - 273.15, ts->T_plate - 273.15);
            return false;
        }
        if (gp && !(ts->T_dep > ts->T_gas)) {
            op_fail(out, NV_ERR_INVALID_PARAMS, NULL, "thermal_history.deposition_temperature (%.2f degC) must be above the gas temperature "
                    "(%.2f degC)", ts->T_dep - 273.15, ts->T_gas - 273.15);
            return false;
        }
    }
    return true;
}

/* ------------------------------------------------------------------------------------------------ the case */

static void issue(JsonValue *arr, NvErr code, const char *hint, const char *msg) { json_push(arr, nv_error_json(code, hint, "%s", msg)); }

/* a warning as the build writes them: {code, message} */
static void warn(JsonValue *arr, const char *code, const char *msg) {
    JsonValue *o = json_object();
    json_set_string(o, "code", code);
    json_set_string(o, "message", msg);
    json_push(arr, o);
}

static void table_warning(JsonValue *warnings, const char *what, const MatTable *t, const char *mat, double T_hi) {
    double lo = 0, hi = 0;
    if (!mat_table_range(t, &lo, &hi) || T_hi <= hi * (1 + 1e-12)) return;
    char m[400];
    snprintf(m, sizeof m, "thermal_history: the %s table of '%s' ends at %.2f degC and the history reaches %.2f degC (the deposition "
             "temperature); the engine holds it at its last value above", what, mat, hi - 273.15, T_hi - 273.15);
    warn(warnings, "THERMAL_TABLE_EXTRAPOLATED", m);
}

/* what the history warns about, from the case's settings and tables: the operation's reply and results.thermal_history
 * carry them, the summary's warnings (the build's) do not */
static void thermal_warnings(const LpbfThermal *th, const LpbfThermalSettings *ts, JsonValue *warnings) {
    table_warning(warnings, "conductivity", &th->k, th->material_id, ts->T_dep);
    table_warning(warnings, "specific heat", &th->cp, th->material_id, ts->T_dep);
    table_warning(warnings, "density", &th->rho, th->material_id, ts->T_dep);
    if (isfinite(th->solidus_k) && ts->T_dep > th->solidus_k * (1 + 1e-12)) {
        char msg[300];
        snprintf(msg, sizeof msg, "thermal_history: the deposition temperature %.2f degC is above the material's solidus %.2f degC, and the "
                 "latent heat of solidification is not modelled", ts->T_dep - 273.15, th->solidus_k - 273.15);
        warn(warnings, "THERMAL_LATENT_HEAT_LEFT_OUT", msg);
    }
}

/* the engine holds the mesh's lowest node plane at the plate temperature: it must be the build's plate nodes, no more and
 * no fewer (false with the first node that differs in err) */
static bool plate_is_lowest_plane(const ThermalCase *c, char *err, size_t errlen) {
    size_t nn = (size_t)c->nnodes;
    double zmin = INFINITY, zmax = -INFINITY;
    for (size_t n = 0; n < nn; n++) zmin = fmin(zmin, c->xyz[3 * n + 2]), zmax = fmax(zmax, c->xyz[3 * n + 2]);
    double tol = 1e-6 * fmax(zmax - zmin, 1e-3);
    for (size_t n = 0; n < nn; n++) {
        bool low = fabs(c->xyz[3 * n + 2] - zmin) < tol;
        if (low != (c->fixed[n] != 0)) {
            snprintf(err, errlen, "the build's plate nodes are not the mesh's lowest node plane, which the thermal history holds at the plate "
                     "temperature: node %zu at z = %.6g mm %s", n, 1e3 * c->xyz[3 * n + 2], low ? "lies on the lowest plane and is not held by "
                     "the plate" : "is held by the plate above the lowest plane");
            return false;
        }
    }
    return true;
}

bool lpbf_thermal_check(struct LpbfCase *lc, struct Project *p, JsonValue *errors, JsonValue *warnings) {
    LpbfThermalSettings *ts = &lc->s.thermal;
    LpbfThermal *th = &lc->thermal;
    if (!ts->on) return true;
    char msg[600];
    if (lc->c.nhang > 0) {
        issue(errors, NV_ERR_UNSUPPORTED, "drop adaptive_mesh for the thermal history", "thermal_history: the mesh is adaptive (hanging nodes) "
              "and the thermal history needs a conforming voxel mesh");
        return false;
    }
    if (lc->s.whole_part) {
        issue(errors, NV_ERR_INVALID_PARAMS, "leave mode at layer_by_layer", "thermal_history: a whole-part build has no thermal history");
        return false;
    }
    /* the two conditions on the mesh that the run needs, refused here before any job (section 23.8, R4) */
    if (lc->c.elem_type != 0) {
        issue(errors, NV_ERR_UNSUPPORTED, "mesh the body with voxels (mesh_generate with element_size)", "thermal_history: the thermal "
              "history conducts on the build's voxel mesh (8-node hexahedra), and this mesh is not of voxels");
        return false;
    }
    char perr[300];
    if (!plate_is_lowest_plane(&lc->c, perr, sizeof perr)) {
        snprintf(msg, sizeof msg, "thermal_history: %s", perr);
        issue(errors, NV_ERR_PRECONDITION, "place the part on the plate, or its supports, so that the plate is the mesh's lowest node plane", msg);
        return false;
    }
    MaterialRecord rec;
    char err[300];
    if (!material_lookup(p ? p->user_materials : NULL, lc->material_id, &rec, err, sizeof err)) {
        snprintf(msg, sizeof msg, "thermal_history: the material '%s' assigned to the body cannot be read: %s", lc->material_id, err);
        issue(errors, NV_ERR_PRECONDITION, "assign a material with material_assign", msg);
        return false;
    }
    snprintf(th->material_id, sizeof th->material_id, "%s", lc->material_id);
    const char *names[3] = {"conductivity (conductivity_w_per_mk)", "specific heat (specific_heat_j_per_kgk)", "density (density_kg_m3)"};
    const MatTable *tab[3] = {&rec.prop[MATP_K], &rec.prop[MATP_CP], &rec.prop[MATP_DENSITY]};
    char missing[300] = "";
    int nmiss = 0;
    for (int i = 0; i < 3; i++)
        if (!tab[i]->n) {
            size_t l = strlen(missing);
            snprintf(missing + l, sizeof missing - l, "%s%s", nmiss ? ", " : "", names[i]);
            nmiss++;
        }
    if (nmiss) {
        snprintf(msg, sizeof msg, "thermal_history: the material '%s' states no %s; the thermal history needs conductivity, specific heat and "
                 "density with their sources", lc->material_id, missing);
        issue(errors, NV_ERR_PRECONDITION, "assign a material whose record states conductivity, specific heat and density (materials_list), "
              "or define one with its sources (material_define)", msg);
        return false;
    }
    if (rec.prop[MATP_K2].n || rec.prop[MATP_K3].n) {
        snprintf(msg, sizeof msg, "thermal_history: the material '%s' has an anisotropic conductivity, which the thermal history does not take",
                 lc->material_id);
        issue(errors, NV_ERR_UNSUPPORTED, "assign an isotropic material", msg);
        return false;
    }
    th->k = rec.prop[MATP_K], th->cp = rec.prop[MATP_CP], th->rho = rec.prop[MATP_DENSITY];
    snprintf(th->k_source, sizeof th->k_source, "%s", json_get_str(json_get(rec.json, "conductivity_w_per_mk"), "source", ""));
    snprintf(th->cp_source, sizeof th->cp_source, "%s", json_get_str(json_get(rec.json, "specific_heat_j_per_kgk"), "source", ""));
    snprintf(th->rho_source, sizeof th->rho_source, "%s", json_get_str(json_get(rec.json, "density_kg_m3"), "source", ""));
    if (ts->dep_from) {
        double v = ts->dep_from == 1 ? rec.solidus_k : rec.liquidus_k;
        const char *key = ts->dep_from == 1 ? "solidus_c" : "liquidus_c";
        if (!isfinite(v)) {
            snprintf(msg, sizeof msg, "thermal_history.deposition_temperature \"%s\": the material '%s' states no %s", ts->dep_from == 1 ? "solidus" : "liquidus",
                     lc->material_id, ts->dep_from == 1 ? "solidus" : "liquidus");
            issue(errors, NV_ERR_PRECONDITION, "give the deposition temperature as a temperature with its source", msg);
            return false;
        }
        ts->T_dep = v;
        snprintf(ts->dep_source, sizeof ts->dep_source, "the material '%s', %s: %s", lc->material_id, key,
                 json_get_str(json_get(rec.json, key), "source", ""));
        if (!(ts->T_dep > ts->T_plate) || (isfinite(ts->T_gas) && !(ts->T_dep > ts->T_gas))) {
            snprintf(msg, sizeof msg, "thermal_history.deposition_temperature: the material's %s (%.2f degC) is not above the plate (%.2f degC) or "
                     "gas temperature", ts->dep_from == 1 ? "solidus" : "liquidus", ts->T_dep - 273.15, ts->T_plate - 273.15);
            issue(errors, NV_ERR_INVALID_PARAMS, NULL, msg);
            return false;
        }
    }
    th->n_printed = lc->s.layer_thickness / ts->printed_layer;
    th->T_ref = ts->film > 0 ? ts->T_gas : ts->T_plate;
    th->solidus_k = rec.solidus_k;
    thermal_warnings(th, ts, warnings);
    return true;
}

/* ------------------------------------------------------------------------------------------------ the run */

typedef struct Run {
    LpbfCase *lc;
    const FffMesh *M;
    const int *dep;          /* the plan: the layer each element is deposited in, -1 never */
    const int *nb;           /* face neighbours */
    ThermalMaterial *tm;     /* the part (0) and each band (1 + b) */
    const double *vol;
    int nlayers;
    LpbfThermalRow *rows;
    double T_ref;
    Job *job;                /* NULL outside a job */
    int cancelled_at;        /* the layer whose frame saw the cancel, -1 none (section 23.8, R1) */
} Run;

static void elem_X(const FffMesh *M, int e, double X[8][3]) {
    for (int a = 0; a < 8; a++)
        for (int k = 0; k < 3; k++) X[a][k] = M->xyz[3 * (size_t)M->conn[8 * (size_t)e + a] + (size_t)k];
}

/* the enthalpy of element e relative to T_ref, at the engine's eight Gauss points (as fffprint.c's stored heat) */
static double elem_heat(const FffMesh *M, int e, const ThermalMaterial *tm, const double *T, double T_ref) {
    double X[8][3], energy = 0, href = thermal_enthalpy(tm, T_ref);
    elem_X(M, e, X);
    const double gp = 1.0 / sqrt(3.0);
    for (int g = 0; g < 8; g++) {
        double N[8], dN[8][3], J[3][3], dNdx[8][3], Tg = 0;
        hex8_shape(HEX8_XI[g][0] * gp, HEX8_XI[g][1] * gp, HEX8_XI[g][2] * gp, N, dN);
        double det = hex8_jacobian(X, dN, J, dNdx);
        for (int a = 0; a < 8; a++) Tg += N[a] * T[M->conn[8 * (size_t)e + (size_t)a]];
        energy += det * (thermal_enthalpy(tm, Tg) - href);
    }
    return energy;
}

static bool on_frame(const FffFrame *fr, void *ctx) {
    Run *r = ctx;
    if (r->job && job_cancel_requested(r->job)) { /* every frame: each layer's deposition and the end of its interval (R1) */
        r->cancelled_at = fr->layer > 0 ? fr->layer : 0;
        return false;
    }
    if (strcmp(fr->stage, "layer cooled") || fr->layer < 0 || fr->layer >= r->nlayers) return true;
    if (r->job) {
        char stage[96];
        snprintf(stage, sizeof stage, "the thermal history, layer %d of %d", fr->layer + 1, r->nlayers);
        job_progress(r->job, 0.90 + 0.08 * (fr->layer + 1) / r->nlayers, stage);
    }
    const FffMesh *M = r->M;
    LpbfThermalRow *w = &r->rows[fr->layer];
    memset(w, 0, sizeof *w);
    w->layer = fr->layer, w->done = true, w->time = fr->time;
    w->top_max = -INFINITY, w->part_max = -INFINITY;
    double area = 0, tsum = 0, vsum = 0, vt = 0, stored = 0;
    for (int e = 0; e < M->nelems; e++) {
        if (!fr->active[e]) continue;
        const int *cn = M->conn + 8 * (size_t)e;
        double tm = 0;
        for (int a = 0; a < 8; a++) {
            double t = fr->T[cn[a]];
            tm += t / 8;
            if (t > w->part_max) {
                w->part_max = t;
                for (int k = 0; k < 3; k++) w->part_max_xyz[k] = M->xyz[3 * (size_t)cn[a] + (size_t)k];
            }
        }
        vsum += r->vol[e], vt += r->vol[e] * tm;
        int b = M->support_band ? M->support_band[e] : -1;
        stored += elem_heat(M, e, &r->tm[b >= 0 ? 1 + b : 0], fr->T, r->T_ref);
        if (r->dep[e] != fr->layer) continue;
        w->elements++;
        int f = lpbf_hex_face(M->xyz, M->conn, e, +1), o = r->nb[6 * (size_t)e + (size_t)f];
        if (o >= 0 && fr->active[o]) continue; /* covered already (by an element of the same layer) */
        double X[8][3], zero[3] = {0, 0, 0}, fe[24], a = 0, nrm[3], fm = 0;
        elem_X(M, e, X);
        hex8_face_load(X, f, zero, fe, &a, nrm);
        for (int i = 0; i < 4; i++) {
            int n = cn[HEX8_FACE_NODES[f][i]];
            fm += fr->T[n] / 4;
            if (fr->T[n] > w->top_max) {
                w->top_max = fr->T[n];
                for (int k = 0; k < 3; k++) w->top_max_xyz[k] = M->xyz[3 * (size_t)n + (size_t)k];
            }
        }
        area += a, tsum += a * fm;
    }
    w->top_area = area;
    w->top_mean = area > 0 ? tsum / area : NAN;
    if (!(area > 0)) w->top_max = NAN;
    w->mean = vsum > 0 ? vt / vsum : NAN;
    w->deposited = fr->sum->deposition_heat, w->plate = fr->sum->bed_heat, w->gas = fr->sum->air_heat, w->stored = stored;
    return true;
}

/* the plan's layers against the build's (section 23.8, R2): the same count, no element deposited before its build layer,
 * and exactly the plan's late elements deposited after it. false with what differs in err */
static bool same_layers(const LpbfCase *lc, const int *dep, const FffPlanStats *st, char *err, size_t errlen) {
    size_t ne = (size_t)lc->c.nelems;
    int *layer_of = malloc((ne ? ne : 1) * sizeof(int));
    if (!layer_of) {
        snprintf(err, errlen, "out of memory comparing the thermal history's layers with the build's");
        return false;
    }
    int layers = lpbf_layer_assign(lc, layer_of);
    bool ok = layers == st->nlayers;
    if (!ok)
        snprintf(err, errlen, "the thermal history's plan has %d simulation layers and the build %d: its layer k would not be the build's",
                 st->nlayers, layers);
    int after = 0;
    for (size_t e = 0; ok && e < ne; e++) {
        if (dep[e] < 0) continue;
        if (dep[e] < layer_of[e]) {
            snprintf(err, errlen, "the thermal history would deposit element %zu in layer %d, before its build layer %d: its layer k would not "
                     "be the build's", e, dep[e] + 1, layer_of[e] + 1);
            ok = false;
        }
        after += dep[e] > layer_of[e];
    }
    if (ok && after != st->late) {
        snprintf(err, errlen, "the thermal history would deposit %d elements after their build layer, and its plan counts %d late: its layer k "
                 "would not be the build's", after, st->late);
        ok = false;
    }
    free(layer_of);
    return ok;
}

bool lpbf_thermal_run(struct LpbfCase *lc, Job *job, char *err, size_t errlen) {
    const LpbfThermalSettings *ts = &lc->s.thermal;
    LpbfThermal *th = &lc->thermal;
    ThermalCase *c = &lc->c;
    free(th->rows);
    th->rows = NULL, th->layers = 0; /* the rows and their count belong to this run, also when it stops before the engine */
    th->ran = th->failed = false, th->error[0] = 0;
    if (!ts->on) return true;
    double t0 = now_s();
    size_t ne = (size_t)c->nelems;
    bool ok = false;
    int *dep = NULL, *nb = NULL;
    double *vol = NULL, *tv = NULL;
    ThermalMaterial *tm = NULL;
    Run run;
    memset(&run, 0, sizeof run);
    if (c->nhang > 0 || c->elem_type != 0) { /* refused by lpbf_thermal_check; kept as guards (R4) */
        snprintf(err, errlen, "the thermal history needs a conforming voxel mesh");
        goto done;
    }
    if (!plate_is_lowest_plane(c, err, errlen)) goto done;
    int nbands = c->support_nbands > 0 && c->elem_band && c->support_band_props ? c->support_nbands : 0;
    FffMesh M = {c->nnodes, c->nelems, c->xyz, c->conn, nbands ? c->elem_band : NULL, nbands, nbands ? c->support_band_props : NULL, NULL, NULL};
    FffMaterial mat;
    memset(&mat, 0, sizeof mat);
    mat.k = th->k, mat.cp = th->cp, mat.rho = th->rho;
    FffProcess P;
    memset(&P, 0, sizeof P);
    P.layer_height = lc->s.layer_thickness;
    P.T_nozzle = ts->T_dep, P.T_bed = ts->T_plate, P.T_ambient = th->T_ref;
    P.h_conv = ts->film, P.radiation = false;
    P.deposition_rate = ts->scan_speed > 0 ? ts->hatch * ts->scan_speed * ts->printed_layer : INFINITY;
    P.min_layer_time = 0;
    P.thermal_substeps = ts->substeps;
    P.thermal_only = true;
    P.layer_dwell = th->n_printed * (ts->scan_speed > 0 ? ts->recoat_time : ts->layer_time);
    FffPlanStats st;
    dep = fff_plan(&M, P.layer_height, &st);
    nb = fff_face_neighbours(&M);
    vol = malloc((ne ? ne : 1) * sizeof(double));
    tm = calloc((size_t)nbands + 1, sizeof *tm);
    tv = malloc(((size_t)nbands + 1) * 4 * MAT_TABLE_MAX * sizeof(double));
    th->rows = calloc((size_t)(st.nlayers > 0 ? st.nlayers : 1), sizeof *th->rows);
    if (!dep || !nb || !vol || !tm || !tv || !th->rows) {
        snprintf(err, errlen, "out of memory for the thermal history (%zu elements)", ne);
        goto done;
    }
    if (!same_layers(lc, dep, &st, err, errlen)) goto done; /* layer k of the history is layer k of the build (R2) */
    th->layers = st.nlayers;
    for (size_t e = 0; e < ne; e++) {
        double X[8][3];
        elem_X(&M, (int)e, X);
        vol[e] = hex8_volume(X);
    }
    /* the materials the engine builds (fffprint.c): the part, and each band with its conductivity fractions and its density
     * scaled by its capacity fraction; here only the capacity matters (the stored heat) */
    tm[0].k = (ThermalTable){mat.k.n, mat.k.t, mat.k.v};
    tm[0].cp = (ThermalTable){mat.cp.n, mat.cp.t, mat.cp.v};
    tm[0].rho = (ThermalTable){mat.rho.n, mat.rho.t, mat.rho.v};
    for (int b = 0; b < nbands; b++) {
        double *rh = tv + (size_t)b * MAT_TABLE_MAX;
        for (int i = 0; i < mat.rho.n; i++) rh[i] = c->support_band_props[6 * (size_t)b + 3] * mat.rho.v[i];
        tm[b + 1] = tm[0];
        tm[b + 1].rho = (ThermalTable){mat.rho.n, mat.rho.t, rh};
    }
    run.lc = lc, run.M = &M, run.dep = dep, run.nb = nb, run.tm = tm, run.vol = vol, run.nlayers = st.nlayers, run.rows = th->rows;
    run.T_ref = th->T_ref;
    run.job = job, run.cancelled_at = -1;
    FffCallbacks cb = {on_frame, NULL, &run};
    FffSummary sum;
    if (!fff_simulate(&M, &mat, &P, &cb, &sum, err, errlen)) {
        if (run.cancelled_at >= 0)
            snprintf(err, errlen, "cancelled during the thermal history, at layer %d of %d", run.cancelled_at + 1, st.nlayers);
        else if (job && job_cancel_requested(job))
            snprintf(err, errlen, "cancelled during the thermal history");
        goto done;
    }
    th->late_elements = sum.late_elements, th->never_elements = sum.unprintable_elements;
    th->elements_deposited = 0;
    for (size_t e = 0; e < ne; e++) th->elements_deposited += dep[e] >= 0;
    th->deposition_heat = sum.deposition_heat, th->plate_heat = sum.bed_heat, th->gas_heat = sum.air_heat;
    th->stored_heat = sum.stored_heat, th->removed_heat = sum.removed_heat;
    th->global_heat_balance = sum.global_heat_balance, th->deposition_balance = sum.deposition_balance;
    th->worst_step_balance = sum.worst_energy_balance;
    th->thermal_steps = sum.thermal_steps, th->total_time = sum.total_time;
    th->hottest_top = -INFINITY, th->hottest_layer = -1;
    double prev = 0;
    for (int k = 0; k < th->layers; k++) {
        LpbfThermalRow *w = &th->rows[k];
        if (!w->done) continue;
        w->duration = w->time - prev, prev = w->time;
        if (isfinite(w->top_max) && w->top_max > th->hottest_top) {
            th->hottest_top = w->top_max, th->hottest_layer = k;
            memcpy(th->hottest_xyz, w->top_max_xyz, sizeof th->hottest_xyz);
        }
    }
    th->ran = true;
    ok = true;
done:
    th->seconds = now_s() - t0;
    if (!ok) {
        th->failed = true;
        snprintf(th->error, sizeof th->error, "%s", err);
    }
    free(dep), free(nb), free(vol), free(tm), free(tv);
    return ok;
}

/* ------------------------------------------------------------------------------------------------ the result */

void lpbf_thermal_model_json(const LpbfThermalSettings *ts, JsonValue *model) {
    if (!ts->on) return;
    JsonValue *o = json_set_object(model, "thermal_history");
    if (ts->dep_from) json_set_string(o, "deposition_temperature", ts->dep_from == 1 ? "solidus" : "liquidus");
    else json_set_number(o, "deposition_temperature_c", ts->T_dep - 273.15);
    json_set_number(o, "plate_temperature_c", ts->T_plate - 273.15);
    if (ts->scan_speed > 0) {
        json_set_number(o, "recoat_time_s", ts->recoat_time);
        json_set_number(o, "scan_speed_mm_s", 1e3 * ts->scan_speed);
        json_set_number(o, "hatch_spacing_mm", 1e3 * ts->hatch);
    } else {
        json_set_number(o, "layer_time_s", ts->layer_time);
    }
    json_set_number(o, "printed_layer_thickness_mm", 1e3 * ts->printed_layer);
    json_set_number(o, "film_coefficient_w_m2k", ts->film);
    if (isfinite(ts->T_gas)) json_set_number(o, "gas_temperature_c", ts->T_gas - 273.15);
    if (isfinite(ts->report_above)) json_set_number(o, "report_above_c", ts->report_above - 273.15);
    json_set_int(o, "substeps", ts->substeps);
    json_set_string(o, "provenance", ts->prov);
    json_set_string(o, "source", ts->source);
    json_set_bool(o, "coupled_to_strain", false);
}

static JsonValue *table_json(const MatTable *t, const char *unit, const char *source) {
    JsonValue *o = json_object();
    double lo = 0, hi = 0;
    if (mat_table_range(t, &lo, &hi)) {
        json_set_string(o, "form", "table, held at its end values beyond its range");
        json_set(o, "range_c", json_numbers((double[2]){lo - 273.15, hi - 273.15}, 2));
        json_set_int(o, "points", t->n);
    } else {
        json_set_string(o, "form", "constant");
        json_set_number(o, "value", mat_eval(t, 293.15));
    }
    json_set_string(o, "unit", unit);
    json_set_string(o, "source", source);
    return o;
}

static JsonValue *row_json(const LpbfThermalRow *w) {
    JsonValue *o = json_object();
    json_set_int(o, "layer", w->layer + 1);
    json_set_number(o, "time_s", w->time);
    json_set_number(o, "duration_s", w->duration);
    json_set_int(o, "elements", w->elements);
    if (isfinite(w->top_mean)) {
        json_set_number(o, "top_mean_c", w->top_mean - 273.15);
        json_set_number(o, "top_max_c", w->top_max - 273.15);
        json_set(o, "top_max_xyz_mm", json_vec3(1e3 * w->top_max_xyz[0], 1e3 * w->top_max_xyz[1], 1e3 * w->top_max_xyz[2]));
        json_set_number(o, "top_area_mm2", 1e6 * w->top_area);
    }
    json_set_number(o, "part_max_c", w->part_max - 273.15);
    json_set(o, "part_max_xyz_mm", json_vec3(1e3 * w->part_max_xyz[0], 1e3 * w->part_max_xyz[1], 1e3 * w->part_max_xyz[2]));
    json_set_number(o, "mean_c", w->mean - 273.15);
    json_set_number(o, "deposited_j", w->deposited);
    json_set_number(o, "plate_j", w->plate);
    json_set_number(o, "gas_j", w->gas);
    json_set_number(o, "stored_j", w->stored);
    return o;
}

#define ROWS_IN_SUMMARY 60

void lpbf_thermal_json(const struct LpbfCase *lc, JsonValue *results, JsonValue *warnings) {
    const LpbfThermalSettings *ts = &lc->s.thermal;
    const LpbfThermal *th = &lc->thermal;
    if (!ts->on) return;
    JsonValue *o = json_set_object(results, "thermal_history");
    json_set_bool(o, "model_only", true);
    json_set_bool(o, "coupled_to_strain", false);
    json_set_string(o, "label", "indicator_lumped_layers");
    json_set_string(o, "label_reason", "each simulation layer is deposited at once at a stated temperature that lumps the melt pool and the "
                                       "laser path, and conducts on the build's voxels: a temperature of the model, not a measured one. Not "
                                       "coupled to the inherent strain: a law that scales the strain with this history is GOALS.md G20 step 9, "
                                       "the owner's decision, and none is applied");
    json_set_string(o, "method", "the FFF print engine's thermal half with its mechanics off (fffprint.c, thermal_only): the build's "
                                 "layers in order, each deposited where it rests on the plate or on deposited material, flash deposition with "
                                 "the missing enthalpy of shared nodes as a pulse, conduction with k(T), rho(T), cp(T), backward Euler with "
                                 "lumped capacity in geometric substeps, the plate held at its temperature (docs/contracts/lpbf-build.md section 23)");
    json_set_string(o, "not_modelled", "the laser path and the melt pool, latent heat, radiation, the powder's conduction and capacity, "
                                       "the plate's heat capacity, a cool-down after the last layer, the cut, the stress relief and the service "
                                       "stage thermally");
    JsonValue *in = json_set_object(o, "inputs");
    json_set_number(in, "deposition_temperature_c", ts->T_dep - 273.15);
    json_set_string(in, "deposition_temperature_from", ts->dep_from == 1 ? "material solidus" : ts->dep_from == 2 ? "material liquidus" : "given");
    json_set_string(in, "deposition_temperature_source", ts->dep_source);
    json_set_number(in, "plate_temperature_c", ts->T_plate - 273.15);
    if (ts->scan_speed > 0) {
        json_set_number(in, "recoat_time_s", ts->recoat_time);
        json_set_number(in, "scan_speed_mm_s", 1e3 * ts->scan_speed);
        json_set_number(in, "hatch_spacing_mm", 1e3 * ts->hatch);
        json_set_string(in, "layer_time_rule", "n x recoat_time + the layer's scanned volume / (hatch_spacing x scan_speed x "
                                               "printed_layer_thickness); the scanned volume is the part's and each support element's "
                                               "times its capacity fraction; contours, jumps and skywriting not counted");
    } else {
        json_set_number(in, "layer_time_s", ts->layer_time);
        json_set_string(in, "layer_time_rule", "n x layer_time");
    }
    json_set_number(in, "printed_layer_thickness_mm", 1e3 * ts->printed_layer);
    json_set_number(in, "simulation_layer_thickness_mm", 1e3 * lc->s.layer_thickness);
    json_set_number(in, "printed_layers_per_simulation_layer", th->n_printed);
    json_set_number(in, "film_coefficient_w_m2k", ts->film);
    if (isfinite(ts->T_gas)) json_set_number(in, "gas_temperature_c", ts->T_gas - 273.15);
    json_set_string(in, "faces", ts->film > 0 ? "the film coefficient to the gas on every exposed face of the deposited part, and over the "
                                                "pattern surface of each support element; the plate held"
                                              : "adiabatic outside the plate (the powder's conduction left out, as the overheating indicator)");
    json_set_number(in, "reference_temperature_c", th->T_ref - 273.15);
    json_set_int(in, "substeps", ts->substeps);
    json_set_string(in, "provenance", ts->prov);
    json_set_string(in, "source", ts->source);
    JsonValue *mt = json_set_object(o, "material");
    json_set_string(mt, "id", th->material_id);
    json_set(mt, "conductivity", table_json(&th->k, "W/(m K)", th->k_source));
    json_set(mt, "specific_heat", table_json(&th->cp, "J/(kg K)", th->cp_source));
    json_set(mt, "density", table_json(&th->rho, "kg/m^3", th->rho_source));
    thermal_warnings(th, ts, json_set_array(o, "warnings"));
    if (th->failed) {
        json_set_bool(o, "ran", false);
        json_set_string(o, "error", th->error);
        json_set_string(o, "note", "the thermal solve failed; the build's results stand as they are");
        if (warnings) { /* the summary's warnings say it too, as the service stage's do (section 23.8, R4) */
            char m[600];
            snprintf(m, sizeof m, "the thermal history asked for did not run to its end, so results.thermal_history carries no rows; the "
                     "build's results stand: %s", th->error);
            warn(warnings, "THERMAL_HISTORY_FAILED", m);
        }
        return;
    }
    if (!th->ran) {
        json_set_bool(o, "ran", false);
        return;
    }
    json_set_bool(o, "ran", true);
    json_set_int(o, "layers", th->layers);
    int done = 0;
    for (int k = 0; k < th->layers; k++) done += th->rows[k].done;
    json_set_int(o, "layers_deposited", done);
    json_set_int(o, "elements_deposited", th->elements_deposited);
    json_set_int(o, "elements_late", th->late_elements);
    json_set_int(o, "elements_never", th->never_elements);
    if (th->late_elements || th->never_elements)
        json_set_string(o, "elements_note", "late: deposited after their own layer, when a later layer joined them to deposited material; never: "
                                            "joined to nothing deposited, left out of the history (the strain build activates them with "
                                            "their layer unless floating is defer)");
    json_set_number(o, "total_time_s", th->total_time);
    if (th->hottest_layer >= 0) {
        JsonValue *h = json_set_object(o, "hottest_top_on_arrival");
        json_set_int(h, "layer", th->hottest_layer + 1);
        json_set_number(h, "temperature_c", th->hottest_top - 273.15);
        json_set(h, "xyz_mm", json_vec3(1e3 * th->hottest_xyz[0], 1e3 * th->hottest_xyz[1], 1e3 * th->hottest_xyz[2]));
    }
    json_set_string(o, "top_definition", "the layer's top faces still uncovered when the next layer arrives: the area-weighted mean of "
                                         "each face's four nodal temperatures (top_mean_c) and the hottest of their nodes (top_max_c)");
    if (isfinite(ts->report_above)) {
        json_set_number(o, "report_above_c", ts->report_above - 273.15);
        JsonValue *ab = json_set_array(o, "layers_above");
        for (int k = 0; k < th->layers; k++)
            if (th->rows[k].done && isfinite(th->rows[k].top_max) && th->rows[k].top_max > ts->report_above) json_push(ab, json_number(k + 1));
    }
    JsonValue *rows = json_set_array(o, "rows");
    if (done <= ROWS_IN_SUMMARY) {
        for (int k = 0; k < th->layers; k++)
            if (th->rows[k].done) json_push(rows, row_json(&th->rows[k]));
    } else {
        int first = -1, last = -1;
        for (int k = 0; k < th->layers; k++)
            if (th->rows[k].done) {
                if (first < 0) first = k;
                last = k;
            }
        int pick[3] = {first, th->hottest_layer, last};
        for (int i = 0; i < 3; i++) {
            bool dup = pick[i] < 0;
            for (int j = 0; j < i && !dup; j++) dup = pick[j] == pick[i];
            if (!dup) json_push(rows, row_json(&th->rows[pick[i]]));
        }
        json_set_string(o, "rows_note", "more than 60 layers: the first, the hottest and the last; thermal_history.csv and thermal_history.json "
                                        "carry every layer");
    }
    JsonValue *L = json_set_object(o, "ledger");
    json_set_number(L, "deposited_j", th->deposition_heat);
    json_set_number(L, "plate_j", th->plate_heat);
    json_set_number(L, "gas_j", th->gas_heat);
    json_set_number(L, "stored_j", th->stored_heat);
    json_set_number(L, "global_heat_balance", th->global_heat_balance);
    json_set_number(L, "deposition_balance", th->deposition_balance);
    json_set_number(L, "worst_step_balance", th->worst_step_balance);
    json_set_string(L, "definition", "J relative to the reference temperature; deposited = stored + plate + gas at every step, "
                                     "global_heat_balance its relative error at the end");
    json_set_int(o, "thermal_steps", th->thermal_steps);
    json_set_number(o, "seconds", th->seconds);
    json_set_string(o, "files", "thermal_history.csv and thermal_history.json beside results.nvt, one row per deposited layer");
}

static void csv_num(FILE *f, double v) {
    if (isfinite(v)) fprintf(f, ",%.9g", v);
    else fputs(",", f);
}

bool lpbf_thermal_write(const struct LpbfCase *lc, const char *run_dir, char *err, size_t errlen) {
    const LpbfThermal *th = &lc->thermal;
    if (!lc->s.thermal.on || !th->ran || !th->rows) return true;
    char path[NV_PATH_MAX];
    path_join(path, sizeof path, run_dir, "thermal_history.csv");
    FILE *f = fopen(path, "w");
    if (!f) {
        snprintf(err, errlen, "cannot write %s", path);
        return false;
    }
    fputs("layer,time_s,duration_s,elements,top_mean_c,top_max_c,top_max_x_mm,top_max_y_mm,top_max_z_mm,top_area_mm2,part_max_c,"
          "part_max_x_mm,part_max_y_mm,part_max_z_mm,mean_c,deposited_j,plate_j,gas_j,stored_j\n", f);
    JsonValue *doc = json_object(), *arr = json_set_array(doc, "rows");
    json_set_string(doc, "format", "openphysics-lpbf-thermal-history");
    json_set_int(doc, "version", 1);
    json_set_string(doc, "contract", "docs/contracts/lpbf-build.md section 23");
    json_set_bool(doc, "model_only", true);
    json_set_bool(doc, "coupled_to_strain", false);
    for (int k = 0; k < th->layers; k++) {
        const LpbfThermalRow *w = &th->rows[k];
        if (!w->done) continue;
        fprintf(f, "%d", k + 1);
        csv_num(f, w->time), csv_num(f, w->duration);
        fprintf(f, ",%d", w->elements);
        bool top = isfinite(w->top_mean);
        csv_num(f, top ? w->top_mean - 273.15 : NAN), csv_num(f, top ? w->top_max - 273.15 : NAN);
        for (int i = 0; i < 3; i++) csv_num(f, top ? 1e3 * w->top_max_xyz[i] : NAN);
        csv_num(f, top ? 1e6 * w->top_area : NAN);
        csv_num(f, w->part_max - 273.15);
        for (int i = 0; i < 3; i++) csv_num(f, 1e3 * w->part_max_xyz[i]);
        csv_num(f, w->mean - 273.15), csv_num(f, w->deposited), csv_num(f, w->plate), csv_num(f, w->gas), csv_num(f, w->stored);
        fputc('\n', f);
        json_push(arr, row_json(w));
    }
    bool okc = fclose(f) == 0;
    path_join(path, sizeof path, run_dir, "thermal_history.json");
    bool okj = json_write_file(path, doc, JSON_PRETTY);
    json_free(doc);
    if (!okc || !okj) {
        snprintf(err, errlen, "cannot write the thermal history files in %s", run_dir);
        return false;
    }
    return true;
}

void lpbf_thermal_free(struct LpbfCase *lc) {
    free(lc->thermal.rows);
    lc->thermal.rows = NULL;
}
