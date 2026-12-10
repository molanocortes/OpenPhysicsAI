/* steadytest.c - the steady thermal and steady thermomechanical analyses through the operation layer (the path of
 * MCP, the control socket and the terminal), docs/platform/README.md section 5 "Steady thermal"
 *
 * Criteria, written on 2026-10-08 before the first run:
 *  (a) A 20 x 10 x 10 mm block (2 mm cubes) with a temperature-dependent conductivity, a prescribed temperature on one
 *      end, convection on the top, radiation on the other end and a heat source: steady_thermal equals a
 *      transient_thermal run carried to steady state (backward Euler, 1 s steps for 100 s, some 300 of the slowest time
 *      constants) within 0.01 K at every node. The wall time of both jobs is reported as the speed-up over the
 *      transient route.
 *  (b) The steady summary's energy balance closes: heat in through the conditions and sources equals heat out within
 *      1e-6 relative, and every condition reports its heat in and out in watts.
 *  (c) The steady result reads like a transient's final state: results_query, results_probe, results_render and
 *      results_export succeed on it, and a probe at a node equals that node's stored temperature within 1e-9 K.
 *  (d) Refusals with a clear error: a model with no prescribed temperature, convection or radiation
 *      (PRECONDITION_FAILED, naming the missing sink); a time setting such as end_time (INVALID_PARAMS); a condition
 *      with a time schedule (INVALID_PARAMS).
 *  (e) The linear solvers agree: steady_thermal with linear_solver direct, pcg_jacobi and pcg_amg give the same
 *      temperatures within 1e-8 relative.
 *  (f) steady_thermomechanical equals the final frame of a thermomechanical run carried to steady state: displacements
 *      within 1e-6 relative in the max norm (the temperatures agree within (a)'s 0.01 K).
 *  (g) The hollow cylinder of section 4 (radii 80 and 87 mm, k 110 W/(m K), inside 2400 W/(m^2 K) at 2348 K, outside
 *      50 000 W/(m^2 K) at 310 K; here a 2 mm slice, insulated top and bottom, on 0.5 mm voxels): the inner-surface
 *      temperature against the closed form 636.19 K is REPORTED, not judged (the voxel staircase over-weights curved
 *      convection faces, which another branch fixes; the 0.5 K criterion is for TET10); its energy balance closes as
 *      in (b).
 *  With --speed: the cylinder is also run as an earlier nozzle study did, 200 transient steps of 2 s (with the Jacobi solver
 *  that study had, and with this branch's automatic choice), and the speed-up of the steady solve over each is reported
 *  (no criterion; minutes).
 *
 *   make build/steadytest && ./build/steadytest [--speed]
 */
#include "../src/ctl/engine.h"
#include "../src/ctl/ops.h"
#include "../src/geom/mesh.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int g_fail, g_pass;
#define CHECK(cond, ...)                                                                                                                             \
    do {                                                                                                                                             \
        if (cond) g_pass++;                                                                                                                          \
        else {                                                                                                                                       \
            g_fail++;                                                                                                                                \
            printf("  FAIL %s:%d: ", __FILE__, __LINE__);                                                                                            \
            printf(__VA_ARGS__);                                                                                                                     \
            printf("\n");                                                                                                                            \
        }                                                                                                                                            \
    } while (0)

static const OpCaller CALLER = {"test", "steadytest"};

static double wall(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static OpResult run(Engine *e, const char *op, const char *json) {
    OpResult r;
    JsonError jerr;
    JsonValue *params = json ? json_parse(json, strlen(json), NULL, &jerr) : NULL;
    if (json && !params) printf("  (bad test JSON for %s: %s)\n", op, jerr.message);
    ops_invoke(e, op, params, &CALLER, &r);
    json_free(params);
    return r;
}

static const char *err_code(const OpResult *r) { return r->ok ? "OK" : json_get_str(r->error, "code", "?"); }
static const char *err_msg(const OpResult *r) { return r->ok ? "" : json_get_str(r->error, "message", ""); }

static const JsonValue *at(const JsonValue *v, const char *dotted) {
    char buf[256];
    snprintf(buf, sizeof buf, "%s", dotted);
    for (char *tok = strtok(buf, "."); tok && v; tok = strtok(NULL, ".")) {
        char *end;
        long idx = strtol(tok, &end, 10);
        v = (*end == 0 && v->type == JSON_ARRAY) ? json_at(v, (size_t)idx) : json_get(v, tok);
    }
    return v;
}

static double num(const JsonValue *v, const char *dotted) {
    const JsonValue *x = at(v, dotted);
    return x && x->type == JSON_NUMBER ? x->u.number : NAN;
}

static void ok_or_report(OpResult *r, const char *what) {
    if (!r->ok) printf("  (%s failed: %s %s)\n", what, err_code(r), err_msg(r));
    op_result_free(r);
}

static void add_box(Mesh *m, double x0, double y0, double z0, double x1, double y1, double z1) {
    vec3 p[8];
    for (int i = 0; i < 8; i++) p[i] = v3((float)(i & 1 ? x1 : x0), (float)(i & 2 ? y1 : y0), (float)(i & 4 ? z1 : z0));
    static const int q[6][4] = {{0, 2, 3, 1}, {4, 5, 7, 6}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 4, 6, 2}, {1, 3, 7, 5}};
    for (int f = 0; f < 6; f++) mesh_add_quad(m, p[q[f][0]], p[q[f][1]], p[q[f][2]], p[q[f][3]]);
}

/* an annulus of radii r0 < r1 (mm) from z = 0 to h, n segments, outward normals */
static void add_ring(Mesh *m, double r0, double r1, double h, int n) {
    for (int i = 0; i < n; i++) {
        double a = 2 * M_PI * i / n, b = 2 * M_PI * (i + 1) / n;
        vec3 o0 = v3((float)(r1 * cos(a)), (float)(r1 * sin(a)), 0), o1 = v3((float)(r1 * cos(b)), (float)(r1 * sin(b)), 0);
        vec3 i0 = v3((float)(r0 * cos(a)), (float)(r0 * sin(a)), 0), i1 = v3((float)(r0 * cos(b)), (float)(r0 * sin(b)), 0);
        vec3 O0 = o0, O1 = o1, I0 = i0, I1 = i1;
        O0.z = O1.z = I0.z = I1.z = (float)h;
        mesh_add_quad(m, o0, o1, O1, O0); /* outer wall, normal outward */
        mesh_add_quad(m, i1, i0, I0, I1); /* inner wall, normal toward the axis */
        mesh_add_quad(m, O0, O1, I1, I0); /* top */
        mesh_add_quad(m, o1, o0, i0, i1); /* bottom */
    }
}

static JsonValue *wait_job(Engine *e, const char *id) {
    char json[256];
    snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"wait_seconds\": 60}", id);
    for (int i = 0; i < 60; i++) {
        OpResult r = run(e, "job_status", json);
        if (!r.ok) {
            printf("  (job_status failed: %s)\n", err_msg(&r));
            op_result_free(&r);
            return NULL;
        }
        const char *st = json_get_str(r.value, "state", "");
        if (strcmp(st, "queued") && strcmp(st, "running")) {
            JsonValue *v = json_clone(r.value);
            op_result_free(&r);
            return v;
        }
        op_result_free(&r);
    }
    return NULL;
}

/* submits an analysis and waits for it: the job id, its summary (caller frees) and the wall time */
static JsonValue *solve(Engine *e, const char *params, char *id, size_t cap, double *seconds) {
    double t0 = wall();
    OpResult r = run(e, "analysis_run", params);
    if (!r.ok) {
        printf("  (analysis_run %s failed: %s %s)\n", params, err_code(&r), err_msg(&r));
        op_result_free(&r);
        return NULL;
    }
    snprintf(id, cap, "%s", json_get_str(r.value, "job_id", ""));
    op_result_free(&r);
    JsonValue *st = wait_job(e, id);
    if (seconds) *seconds = wall() - t0;
    if (!st || strcmp(json_get_str(st, "state", ""), "succeeded")) {
        printf("  (job %s ended %s: %s)\n", id, st ? json_get_str(st, "state", "?") : "without status", st ? json_get_str(at(st, "error"), "message", "") : "");
        json_free(st);
        return NULL;
    }
    return st;
}

/* every node's temperature (K) or displacement of a finished job, read from its exported VTU would need a parser: the
 * probes at the mesh nodes give the stored nodal values exactly (trilinear shape functions are 1 at their node) */
static int node_values(Engine *e, const char *id, const double *pts_mm, int npts, const char *field, double *out) {
    int done = 0;
    while (done < npts) {
        int m = npts - done < 64 ? npts - done : 64;
        size_t cap = 256 + (size_t)m * 64;
        char *json = malloc(cap);
        size_t w = (size_t)snprintf(json, cap, "{\"job_id\": \"%s\", \"points_mm\": [", id);
        for (int i = 0; i < m; i++)
            w += (size_t)snprintf(json + w, cap - w, "%s[%.9g, %.9g, %.9g]", i ? ", " : "", pts_mm[3 * (done + i)], pts_mm[3 * (done + i) + 1],
                                  pts_mm[3 * (done + i) + 2]);
        snprintf(json + w, cap - w, "]}");
        OpResult r = run(e, "results_probe", json);
        free(json);
        if (!r.ok) {
            printf("  (results_probe failed: %s)\n", err_msg(&r));
            op_result_free(&r);
            return done;
        }
        for (int i = 0; i < m; i++) out[done + i] = num(json_at(json_get(r.value, "probes"), (size_t)i), field);
        op_result_free(&r);
        done += m;
    }
    return done;
}

static double max_abs_diff(const double *a, const double *b, int n, double *scale) {
    double d = 0, s = 0;
    for (int i = 0; i < n; i++) d = fmax(d, fabs(a[i] - b[i])), s = fmax(s, fabs(b[i]));
    if (scale) *scale = s;
    return d;
}

/* the steady job of the block and its project, for the reload in a new engine */
static char g_steady_id[64], g_block_dir[1400];
static double g_steady_max = NAN;

static void block_tests(Engine *e, const char *base) {
    char stl[1300], json[4096], ids[64], idt[64], id2[64];
    snprintf(stl, sizeof stl, "%s/block.stl", base);
    Mesh m;
    mesh_init(&m);
    add_box(&m, 0, 0, 0, 20, 10, 10);
    char err[512];
    mesh_save_stl(stl, &m, err, sizeof err);
    mesh_free(&m);
    OpResult r = run(e, "project_create", "{\"name\": \"steady_block\"}");
    if (r.ok) snprintf(g_block_dir, sizeof g_block_dir, "%s", json_get_str(json_get(r.value, "project"), "directory", ""));
    ok_or_report(&r, "project_create");
    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"block\"}", stl);
    r = run(e, "geometry_import", json);
    ok_or_report(&r, "geometry_import");
    /* conductivity falling with temperature (an alloy-like table), a heat capacity that makes the transient settle fast */
    r = run(e, "material_define",
            "{\"material\": {\"id\": \"steady_alloy\", \"name\": \"alloy with k(T) (steadytest)\", \"family\": \"metal\", \"status\": \"user_supplied\", "
            "\"provenance\": \"steadytest: invented values for a verification case\", \"youngs_modulus_pa\": {\"value\": 70e9}, \"poisson_ratio\": "
            "{\"value\": 0.33}, \"density_kg_m3\": {\"value\": 1000}, \"conductivity_w_per_mk\": {\"t_c\": [0, 200, 400], \"value\": [60, 45, 30]}, "
            "\"specific_heat_j_per_kgk\": {\"value\": 100}, \"expansion_1_per_k\": {\"value\": 2.1e-5}}}");
    ok_or_report(&r, "material_define");
    r = run(e, "material_assign", "{\"body\": \"block\", \"material\": \"steady_alloy\", \"source\": \"user\"}");
    ok_or_report(&r, "material_assign");
    r = run(e, "mesh_generate", "{\"element_size\": 2}");
    ok_or_report(&r, "mesh_generate");
    r = run(e, "selection_create", "{\"name\": \"hot_end\", \"query\": {\"plane\": {\"axis\": \"x\", \"at\": \"min\"}}, \"source\": \"user\"}");
    /* the build frame places the part: its corner from the centroid of the end face x = min (10 x 10 mm) */
    double lo[3] = {NAN, NAN, NAN};
    if (r.ok) lo[0] = num(r.value, "selection.centroid_mm.0"), lo[1] = num(r.value, "selection.centroid_mm.1") - 5, lo[2] = num(r.value, "selection.centroid_mm.2") - 5;
    ok_or_report(&r, "selection hot_end");
    r = run(e, "selection_create", "{\"name\": \"far_end\", \"query\": {\"plane\": {\"axis\": \"x\", \"at\": \"max\"}}, \"source\": \"user\"}");
    ok_or_report(&r, "selection far_end");
    r = run(e, "selection_create", "{\"name\": \"top\", \"query\": {\"plane\": {\"axis\": \"z\", \"at\": \"max\"}}, \"source\": \"user\"}");
    ok_or_report(&r, "selection top");

    printf("== (d) refusals\n");
    r = run(e, "boundary_apply",
            "{\"name\": \"heater\", \"kind\": \"heat_source\", \"body\": \"block\", \"power_density\": \"2e6 W/m^3\", \"source\": \"user\"}");
    ok_or_report(&r, "heater");
    r = run(e, "analysis_run", "{\"analysis\": \"steady_thermal\"}");
    CHECK(!r.ok && !strcmp(err_code(&r), "PRECONDITION_FAILED") && strstr(err_msg(&r), "sink"), "a heated block without any sink is refused: %s %s",
          err_code(&r), err_msg(&r));
    op_result_free(&r);
    r = run(e, "boundary_apply",
            "{\"name\": \"held\", \"kind\": \"temperature\", \"selection\": \"hot_end\", \"temperature\": \"100 degC\", \"source\": \"user\"}");
    ok_or_report(&r, "held");
    r = run(e, "analysis_run", "{\"analysis\": \"steady_thermal\", \"end_time\": 10}");
    CHECK(!r.ok && !strcmp(err_code(&r), "INVALID_PARAMS") && strstr(err_msg(&r), "end_time"), "a time setting is refused: %s %s", err_code(&r), err_msg(&r));
    op_result_free(&r);
    r = run(e, "boundary_apply",
            "{\"name\": \"pulsed\", \"kind\": \"convection\", \"selection\": \"top\", \"convection\": {\"coefficient\": 40, \"ambient\": \"20 degC\"}, "
            "\"schedule\": [{\"time\": 0, \"factor\": 1}, {\"time\": 5, \"factor\": 0}], \"source\": \"user\"}");
    ok_or_report(&r, "pulsed");
    r = run(e, "analysis_run", "{\"analysis\": \"steady_thermal\"}");
    CHECK(!r.ok && !strcmp(err_code(&r), "INVALID_PARAMS") && strstr(err_msg(&r), "schedule"), "a scheduled condition is refused: %s %s", err_code(&r),
          err_msg(&r));
    op_result_free(&r);
    r = run(e, "boundary_remove", "{\"name\": \"pulsed\"}");
    ok_or_report(&r, "boundary_remove");
    r = run(e, "boundary_apply",
            "{\"name\": \"air\", \"kind\": \"convection\", \"selection\": \"top\", \"convection\": {\"coefficient\": 40, \"ambient\": \"20 degC\"}, "
            "\"source\": \"user\"}");
    ok_or_report(&r, "air");
    r = run(e, "boundary_apply",
            "{\"name\": \"glow\", \"kind\": \"radiation\", \"selection\": \"far_end\", \"radiation\": {\"emissivity\": 0.8, \"ambient\": \"20 degC\"}, "
            "\"source\": \"user\"}");
    ok_or_report(&r, "glow");

    printf("== (a) steady against a transient carried to steady state\n");
    double ts = 0, tt = 0;
    JsonValue *ss = solve(e, "{\"analysis\": \"steady_thermal\", \"temperature_tolerance\": 1e-9, \"max_iterations\": 200}", ids, sizeof ids, &ts);
    JsonValue *st = solve(e,
                          "{\"analysis\": \"transient_thermal\", \"end_time\": 100, \"time_step\": 1, \"output_every\": 100, \"temperature_tolerance\": 1e-9, "
                          "\"max_iterations\": 200, \"initial_temperature\": 20}",
                          idt, sizeof idt, &tt);
    CHECK(ss && st, "both jobs succeeded");
    if (!ss || !st) {
        json_free(ss), json_free(st);
        return;
    }
    printf("  steady: %d iterations (nonlinear %s), last change %.3g K, %s, %.3f s wall; transient: 100 steps, %.3f s wall (speed-up %.1f)\n",
           (int)num(ss, "summary.convergence.iterations"), json_get_bool(at(ss, "summary.convergence"), "nonlinear", false) ? "yes" : "no",
           num(ss, "summary.convergence.last_change_k"), json_get_str(at(ss, "summary.convergence.linear_solver"), "method", "?"), ts, tt, tt / ts);
    /* every node: the mesh is 11 x 6 x 6 nodes on 2 mm spacing */
    int npts = 11 * 6 * 6;
    double *pts = malloc(3 * (size_t)npts * sizeof(double)), *Ts = malloc((size_t)npts * sizeof(double)), *Tt = malloc((size_t)npts * sizeof(double));
    for (int k = 0, q = 0; k < 6; k++)
        for (int j = 0; j < 6; j++)
            for (int i = 0; i < 11; i++, q++) pts[3 * q] = 2.0 * i, pts[3 * q + 1] = 2.0 * j, pts[3 * q + 2] = 2.0 * k;
    for (int q = 0; q < npts; q++)
        for (int k = 0; k < 3; k++) pts[3 * q + k] += lo[k];
    CHECK(isfinite(lo[0] + lo[1] + lo[2]), "the part's corner in the build frame (%.3f, %.3f, %.3f) mm", lo[0], lo[1], lo[2]);
    int got1 = node_values(e, ids, pts, npts, "temperature_c", Ts), got2 = node_values(e, idt, pts, npts, "temperature_c", Tt);
    double dmax = got1 == npts && got2 == npts ? max_abs_diff(Ts, Tt, npts, NULL) : INFINITY;
    double tmin = INFINITY, tmax = -INFINITY;
    for (int q = 0; q < got1; q++) tmin = fmin(tmin, Ts[q]), tmax = fmax(tmax, Ts[q]);
    printf("  %d nodes from %.3f to %.3f degC; largest difference steady - transient %.3g K\n", npts, tmin, tmax, dmax);
    CHECK(dmax <= 0.01, "(a) steady equals the transient at steady state within 0.01 K at every node (%.3g K)", dmax);
    CHECK(json_get_bool(at(ss, "summary.convergence"), "nonlinear", false) && num(ss, "summary.convergence.iterations") > 1,
          "the steady solve iterated on k(T) and radiation (%d iterations)", (int)num(ss, "summary.convergence.iterations"));

    printf("== (b) the energy balance in watts\n");
    const JsonValue *eb = at(ss, "summary.energy_balance_w");
    double in = num(eb, "heat_in_w"), out = num(eb, "heat_out_w");
    printf("  heat in %.6f W, out %.6f W, relative imbalance %.3g\n", in, out, num(eb, "relative_imbalance"));
    for (size_t i = 0; i < json_len(json_get(eb, "conditions")); i++) {
        const JsonValue *c = json_at(json_get(eb, "conditions"), i);
        printf("    %-6s %-12s into the body %10.5f W (in %10.5f, out %10.5f)\n", json_get_str(c, "name", ""), json_get_str(c, "kind", ""),
               num(c, "into_body_w"), num(c, "in_w"), num(c, "out_w"));
    }
    double q_src = num(eb, "sources.0.power_w");
    printf("    source %.5f W (2e6 W/m^3 over 2000 mm^3 = 4 W)\n", q_src);
    CHECK(in > 0 && fabs(in - out) <= 1e-6 * in, "(b) heat in equals heat out within 1e-6 (%.3g)", fabs(in - out) / in);
    CHECK(json_len(json_get(eb, "conditions")) == 3 && fabs(q_src - 4) < 1e-9, "(b) three conditions report their heat, the source its 4 W (%.9g)", q_src);

    printf("== (c) the steady result through the result operations\n");
    snprintf(g_steady_id, sizeof g_steady_id, "%s", ids);
    g_steady_max = tmax;
    snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"quantity\": \"temperature\"}", ids);
    r = run(e, "results_query", json);
    CHECK(r.ok && fabs(num(r.value, "statistics.max") - tmax) < 1e-6 && fabs(num(r.value, "statistics.min") - tmin) < 1e-6,
          "(c) results_query: %s (max %.6f, probed max %.6f)", err_msg(&r), num(r.value, "statistics.max"), tmax);
    op_result_free(&r);
    snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"points_mm\": [[%.9g, %.9g, %.9g]]}", ids, pts[3 * 7], pts[3 * 7 + 1], pts[3 * 7 + 2]);
    r = run(e, "results_probe", json);
    CHECK(r.ok && fabs(num(r.value, "probes.0.temperature_c") - Ts[7]) <= 1e-9, "(c) results_probe at a node gives its stored value: %s", err_msg(&r));
    op_result_free(&r);
    snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"width\": 320, \"height\": 240}", ids);
    r = run(e, "results_render", json);
    CHECK(r.ok && r.nimages == 1 && !memcmp(r.images[0].data, "\x89PNG", 4), "(c) results_render returns a PNG: %s", err_msg(&r));
    op_result_free(&r);
    snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"formats\": [\"vtu\", \"csv\", \"summary\"]}", ids);
    r = run(e, "results_export", json);
    bool files = r.ok && json_len(json_get(r.value, "files")) == 3;
    for (size_t i = 0; files && i < json_len(json_get(r.value, "files")); i++) files = access(json_get_str(json_at(json_get(r.value, "files"), i), "path", ""), R_OK) == 0;
    CHECK(files, "(c) results_export writes vtu, csv and the summary: %s", err_msg(&r));
    op_result_free(&r);

    printf("== (e) the linear solvers agree\n");
    const char *solvers[3] = {"direct", "pcg_jacobi", "pcg_amg"};
    double *Tl = malloc((size_t)npts * sizeof(double));
    for (int k = 0; k < 3; k++) {
        snprintf(json, sizeof json, "{\"analysis\": \"steady_thermal\", \"temperature_tolerance\": 1e-9, \"max_iterations\": 200, \"linear_solver\": \"%s\"}",
                 solvers[k]);
        JsonValue *sl = solve(e, json, id2, sizeof id2, NULL);
        int got = sl ? node_values(e, id2, pts, npts, "temperature_c", Tl) : 0;
        double scale = 0, d = got == npts ? max_abs_diff(Tl, Ts, npts, &scale) : INFINITY;
        printf("  %-10s %s: largest difference %.3g K (%.3g relative)\n", solvers[k], sl ? json_get_str(at(sl, "summary.convergence.linear_solver"), "method", "?") : "failed", d,
               d / (scale + 273.15));
        CHECK(sl && d <= 1e-8 * (scale + 273.15), "(e) linear_solver %s gives the same temperatures (%.3g K)", solvers[k], d);
        json_free(sl);
    }
    free(Tl);

    printf("== (f) steady_thermomechanical against a thermomechanical run at steady state\n");
    r = run(e, "selection_create", "{\"name\": \"base\", \"query\": {\"plane\": {\"axis\": \"z\", \"at\": \"min\"}}, \"source\": \"user\"}");
    ok_or_report(&r, "selection base");
    r = run(e, "boundary_apply", "{\"name\": \"support\", \"kind\": \"fixed\", \"selection\": \"base\", \"source\": \"user\"}");
    ok_or_report(&r, "support");
    char idm[64], idmt[64];
    JsonValue *sm = solve(e, "{\"analysis\": \"steady_thermomechanical\", \"temperature_tolerance\": 1e-9, \"max_iterations\": 200, \"stress_free_temperature\": 20}",
                          idm, sizeof idm, NULL);
    JsonValue *smt = solve(e,
                           "{\"analysis\": \"thermomechanical\", \"end_time\": 100, \"time_step\": 1, \"output_every\": 100, \"temperature_tolerance\": 1e-9, "
                           "\"max_iterations\": 200, \"initial_temperature\": 20, \"stress_free_temperature\": 20}",
                           idmt, sizeof idmt, NULL);
    CHECK(sm && smt, "both thermomechanical jobs succeeded");
    if (sm && smt) {
        double *ux = malloc(3 * (size_t)npts * sizeof(double)), *vx = malloc(3 * (size_t)npts * sizeof(double));
        static const char *const FIELD[3] = {"displacement_mm.x", "displacement_mm.y", "displacement_mm.z"};
        double dmx = 0, smx = 0;
        for (int k = 0; k < 3; k++) {
            node_values(e, idm, pts, npts, FIELD[k], ux + (size_t)k * npts);
            node_values(e, idmt, pts, npts, FIELD[k], vx + (size_t)k * npts);
        }
        double s;
        dmx = max_abs_diff(ux, vx, 3 * npts, &s);
        smx = s;
        printf("  largest displacement %.6g mm; difference %.3g mm (%.3g relative); peak von Mises %.4g MPa (steady) and %.4g MPa\n", smx, dmx, dmx / smx,
               num(sm, "summary.structure.peak_von_mises_mpa"), num(json_at(at(smt, "summary.history"), json_len(at(smt, "summary.history")) - 1), "peak_von_mises_mpa"));
        CHECK(smx > 0 && dmx <= 1e-6 * smx, "(f) steady_thermomechanical displacements equal the thermomechanical run's final frame (%.3g)", dmx / smx);
        free(ux), free(vx);
    }
    json_free(sm), json_free(smt);
    free(pts), free(Ts), free(Tt);
    json_free(ss), json_free(st);
}

static void cylinder_test(Engine *e, const char *base, bool speed) {
    printf("== (g) the hollow cylinder on voxels\n");
    char stl[1300], json[2048], id[64];
    snprintf(stl, sizeof stl, "%s/ring.stl", base);
    Mesh m;
    mesh_init(&m);
    add_ring(&m, 80, 87, 2, 1440);
    char err[512];
    mesh_save_stl(stl, &m, err, sizeof err);
    mesh_free(&m);
    OpResult r = run(e, "project_create", "{\"name\": \"steady_cylinder\"}");
    ok_or_report(&r, "project_create");
    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"ring\"}", stl);
    r = run(e, "geometry_import", json);
    ok_or_report(&r, "geometry_import ring");

    r = run(e, "material_define",
            "{\"material\": {\"id\": \"k110\", \"name\": \"k = 110 W/(m K) (steadytest)\", \"family\": \"metal\", \"status\": \"user_supplied\", "
            "\"provenance\": \"docs/platform/README.md section 4: the hollow cylinder's conductivity\", \"youngs_modulus_pa\": {\"value\": 70e9}, "
            "\"poisson_ratio\": {\"value\": 0.33}, \"density_kg_m3\": {\"value\": 2670}, \"conductivity_w_per_mk\": {\"value\": 110}, "
            "\"specific_heat_j_per_kgk\": {\"value\": 900}, \"expansion_1_per_k\": {\"value\": 2.1e-5}}}");
    ok_or_report(&r, "material k110");
    r = run(e, "material_assign", "{\"body\": \"ring\", \"material\": \"k110\", \"source\": \"user\"}");
    ok_or_report(&r, "assign k110");
    r = run(e, "mesh_generate", "{\"element_size\": 0.5}");
    int nel = r.ok ? (int)num(r.value, "mesh.elements") : 0;
    ok_or_report(&r, "mesh ring");
    /* the walls are tessellated into many planar patches: select them by where their triangles lie (inside or outside the
     * mid-radius sphere about the ring's centre) and that they are not the flat ends */
    r = run(e, "selection_create",
            "{\"name\": \"bore\", \"query\": {\"all\": [{\"sphere\": {\"center\": [0, 0, 1], \"radius\": 83.5}}, {\"not\": {\"plane\": {\"axis\": \"z\", "
            "\"at\": \"min\"}}}, {\"not\": {\"plane\": {\"axis\": \"z\", \"at\": \"max\"}}}]}, \"mode\": \"triangle\", \"source\": \"user\"}");
    double abore = r.ok ? num(r.value, "selection.area_mm2") : NAN;
    ok_or_report(&r, "selection bore");
    r = run(e, "selection_create",
            "{\"name\": \"skin\", \"query\": {\"all\": [{\"not\": {\"sphere\": {\"center\": [0, 0, 1], \"radius\": 83.5}}}, {\"not\": {\"plane\": "
            "{\"axis\": \"z\", \"at\": \"min\"}}}, {\"not\": {\"plane\": {\"axis\": \"z\", \"at\": \"max\"}}}]}, \"mode\": \"triangle\", \"source\": \"user\"}");
    double askin = r.ok ? num(r.value, "selection.area_mm2") : NAN;
    ok_or_report(&r, "selection skin");
    printf("  %d voxel elements; bore %.2f mm^2 (2 pi 80 x 2 = %.2f), skin %.2f mm^2 (%.2f)\n", nel, abore, 2 * M_PI * 80 * 2, askin, 2 * M_PI * 87 * 2);
    r = run(e, "boundary_apply",
            "{\"name\": \"gas\", \"kind\": \"convection\", \"selection\": \"bore\", \"convection\": {\"coefficient\": 2400, \"ambient\": \"2348 K\"}, "
            "\"source\": \"user\"}");
    ok_or_report(&r, "gas");
    r = run(e, "boundary_apply",
            "{\"name\": \"coolant\", \"kind\": \"convection\", \"selection\": \"skin\", \"convection\": {\"coefficient\": 50000, \"ambient\": \"310 K\"}, "
            "\"source\": \"user\"}");
    ok_or_report(&r, "coolant");
    double ts = 0;
    JsonValue *ss = solve(e, "{\"analysis\": \"steady_thermal\"}", id, sizeof id, &ts);
    CHECK(ss != NULL, "the cylinder's steady job succeeded");
    if (!ss) return;
    snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"quantity\": \"temperature\", \"selection\": \"bore\"}", id);
    r = run(e, "results_query", json);
    double tin_mean = r.ok ? num(r.value, "statistics.mean") + 273.15 : NAN, tin_min = r.ok ? num(r.value, "statistics.min") + 273.15 : NAN;
    double tin_max = r.ok ? num(r.value, "statistics.max") + 273.15 : NAN;
    op_result_free(&r);
    const JsonValue *eb = at(ss, "summary.energy_balance_w");
    double in = num(eb, "heat_in_w"), out = num(eb, "heat_out_w");
    double exact = 636.19, Rl = 1 / (2 * M_PI * 0.080 * 2400) + log(87.0 / 80.0) / (2 * M_PI * 110) + 1 / (2 * M_PI * 0.087 * 50000);
    double qexact = (2348 - 310) / Rl * 2e-3;
    printf("  inner surface: mean %.2f K, %.2f to %.2f K, against the closed form %.2f K: error %+.2f K (mean), %+.2f / %+.2f K (extremes)\n", tin_mean,
           tin_min, tin_max, exact, tin_mean - exact, tin_min - exact, tin_max - exact);
    printf("  heat through the wall %.1f W against %.1f W for the 2 mm slice (%+.2f %%); in %.3f W, out %.3f W; %s, %d iterations, %.2f s wall\n", in, qexact,
           100 * (in - qexact) / qexact, in, out, json_get_str(at(ss, "summary.convergence.linear_solver"), "method", "?"),
           (int)num(ss, "summary.convergence.linear_solver.iterations"), ts);
    CHECK(in > 0 && fabs(in - out) <= 1e-6 * in, "(g) the cylinder's heat in equals heat out within 1e-6 (%.3g)", fabs(in - out) / in);
    CHECK(isfinite(tin_mean), "(g) the inner-surface temperature is reported (%.2f K, closed form 636.19 K, not judged on voxels)", tin_mean);
    if (speed) {
        /* the route of an earlier nozzle study: 200 transient steps, with the Jacobi solver it had and with the automatic choice
         * of this branch (which turns to multigrid once Jacobi needs more than 100 iterations, and keeps the hierarchy of the
         * unchanging matrix of a fixed step) */
        static const char *const ROUTE[2] = {"pcg_jacobi", "auto"};
        for (int k = 0; k < 2; k++) {
            char idt[64];
            double tt = 0;
            snprintf(json, sizeof json,
                     "{\"analysis\": \"transient_thermal\", \"end_time\": 400, \"time_step\": 2, \"output_every\": 200, \"initial_temperature\": "
                     "\"310 K\", \"linear_solver\": \"%s\"}",
                     ROUTE[k]);
            JsonValue *st = solve(e, json, idt, sizeof idt, &tt);
            if (st) {
                snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"quantity\": \"temperature\", \"selection\": \"bore\"}", idt);
                r = run(e, "results_query", json);
                double tt_mean = r.ok ? num(r.value, "statistics.mean") + 273.15 : NAN;
                op_result_free(&r);
                printf("  200 transient steps of 2 s, linear_solver %s: %.2f s wall (%d CG iterations) against %.2f s steady: speed-up %.1f; bore mean "
                       "%.3f K after 400 s (steady %.3f K)\n",
                       ROUTE[k], tt, (int)num(st, "summary.solver.total_cg_iterations"), ts, tt / ts, tt_mean, tin_mean);
            }
            json_free(st);
        }
    }
    json_free(ss);
}

int main(int argc, char **argv) {
    bool speed = argc > 1 && !strcmp(argv[1], "--speed");
    char base[1024], ws[1200], cmd[2600];
    const char *tmpdir = getenv("TMPDIR");
    snprintf(base, sizeof base, "%s/openphysics-solvers-steadytest-%ld", tmpdir ? tmpdir : "/tmp", (long)getpid());
    snprintf(ws, sizeof ws, "%s/workspace", base);
    snprintf(cmd, sizeof cmd, "mkdir -p '%s'", base);
    if (system(cmd) != 0) return 2;
    EngineConfig cfg;
    engine_config_default(&cfg);
    char err[512];
    CHECK(engine_config_set_workspace(&cfg, ws, err, sizeof err), "workspace: %s", err);
    CHECK(engine_config_add_root(&cfg, false, base, err, sizeof err), "read root");
    Engine *e = engine_create(&cfg, err, sizeof err);
    CHECK(e != NULL, "engine_create: %s", err);
    if (!e) return 1;
    block_tests(e, base);
    cylinder_test(e, base, speed);
    engine_destroy(e);
    printf("== (c) the steady result reloaded from its run directory in a new engine\n");
    e = engine_create(&cfg, err, sizeof err);
    CHECK(e != NULL, "second engine: %s", err);
    if (!e) return 1;
    char json[1600];
    snprintf(json, sizeof json, "{\"path\": \"%s\"}", g_block_dir);
    OpResult r = run(e, "project_open", json);
    ok_or_report(&r, "project_open");
    snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"quantity\": \"temperature\"}", g_steady_id);
    r = run(e, "results_query", json);
    CHECK(r.ok && fabs(num(r.value, "statistics.max") - g_steady_max) < 1e-9, "(c) results_query in a new engine gives the same maximum (%.9f, %.9f): %s",
          r.ok ? num(r.value, "statistics.max") : NAN, g_steady_max, err_msg(&r));
    op_result_free(&r);
    snprintf(json, sizeof json, "{\"job_id\": \"%s\"}", g_steady_id);
    r = run(e, "job_status", json);
    CHECK(r.ok && !strcmp(json_get_str(r.value, "state", ""), "succeeded") && at(r.value, "summary.energy_balance_w"),
          "(c) job_status from the run directory gives the steady summary: %s", err_msg(&r));
    op_result_free(&r);
    engine_destroy(e);
    if (!g_fail) {
        snprintf(cmd, sizeof cmd, "rm -rf '%s'", base);
        if (system(cmd) != 0) printf("  (could not remove %s)\n", base);
    }
    printf("\nsteadytest: %d passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
