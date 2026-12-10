/* opstest.c - integration tests of the typed operation layer (the path shared by terminal, UI, socket and MCP):
 * schema validation, error codes, revisions, idempotent retries, access roots, STL import, placement,
 * diagnostics and project save/open with input hash verification.
 *   make build/opstest && ./build/opstest
 *
 * Surface tags and values that vary along the part (GOALS.md G22 item 3, docs/platform/README.md section 3,
 * docs/contracts/stl-tags.md). Criteria declared 2026-10-08 before the first run:
 * (a) a 24-sided prism written by this test with three tags (top cap hot_wall:cowl, the lateral faces alternately
 *     channel:cowl and channel:spike, the bottom untagged) imports with every tag's area in diagnostics.surface_tags
 *     equal to the writer's own sum from the float coordinates it wrote, within 1e-12 relative.
 * (b) a damaged copy (a vertex copy moved within the weld tolerance, a degenerate facet, a duplicated facet, a missing
 *     cap facet and a stray tagged sheet inside), imported with its sidecar and repaired by geometry_repair, keeps its
 *     tag on at least 99.9 % of the surviving area, each surviving triangle compared with the writer's rule at its
 *     centroid.
 * (c) for each tag and the prefix "channel:", in triangle and patch mode, on a voxel and on a TET10 mesh, the mesh faces
 *     of the tag selection are exactly those of a triangle-list selection of the same triangles; tag terms compose with
 *     all, any, not and facing to the triangles an independent count from the writer's geometry gives.
 * (d) a fin: a 40 x 4 x 4 mm bar, k = 200 W/(m K), the base held at 100 degC, the four sides cooled by h rising linearly
 *     from 100 to 500 W/(m^2 K) along the bar (a body-frame table) to air at 20 degC, the tip adiabatic, on 1 mm voxels,
 *     solved to steady state by one backward-Euler step of 1e8 s (its distance from the steady solution is about tau/dt,
 *     below 1e-6 of the excess, tau ~ 10 s): the cross-section mean temperature at 8, 16, 24, 32 and 40 mm from the base
 *     equals the solution of d/dx(k A dT/dx) = h(x) P (T - Ta), T(0) = Tb, T'(L) = 0, by second-order finite
 *     differences on 20 000 cells, within 0.5 % of Tb - Ta. The Biot number h_max (a/2) / k is 0.005, so the
 *     one-dimensional model holds to about 0.1 %. (d2) The same with a three-point h table (500, 150, 400 W/(m^2 K), the
 *     middle point on a node plane) and an ambient rising linearly from 20 to 60 degC. In both, the integrals of h dA and
 *     h Ta dA the mesh applies equal their closed form on the STL and the analytic value within 1e-12 relative (the faces
 *     lie on the STL and the 2 x 2 rule is exact for these polynomials).
 * (e) a table evaluated outside its range is refused, not extrapolated: boundary_apply refuses a table that does not
 *     cover its selection (OUT_OF_RANGE, naming both ranges); after geometry_place moves the part under a build-frame
 *     table, geometry_place names the condition and setup_validate and analysis_run refuse with OUT_OF_RANGE; a
 *     body-frame table follows the part; bctable_eval refuses a point beyond the last table point and accepts the end.
 * (f) a pressure rising linearly from 1 to 3 MPa along x over the top of a 20 x 10 x 5 mm block: its closed form on the
 *     STL equals the analytic resultant (0, 0, -400) N and moment (0, 2/3, 0) N m within 1e-12, and the resultant and
 *     moment the mesh applies equal the closed form within 1e-9 relative on 1 mm voxels and 1e-6 on TET10.
 * (g) tags and tables survive project_save and project_open (the same tag areas and closed-form integrals); a changed
 *     sidecar in the project's inputs is refused on open; each refusal of the sidecar contract is exercised.
 * (h) added 2026-10-08 before its first run, for the design's choice of evaluation point: on a 20 x 10 x 5 mm block
 *     turned 30 degrees about z, on 1 mm voxels, a flux table along x that exactly covers one inclined side: some
 *     quadrature points of the staircase faces mapped to that side lie outside the table's x range, yet the case is
 *     accepted, because every point is evaluated at its true position on the side's STL triangles; the same table
 *     shortened by 1 mm is refused.
 *     Amended 2026-10-08 after its first run: the premise failed there (0 of 260 staircase points lay outside the
 *     side's x range: the faces mapped to an inclined flat side stay within its extent), so the check proved nothing.
 *     It now uses a cylinder of radius 5.6 mm (64 sides, 4 mm tall) on 1 mm voxels, whose outermost cells' faces lie
 *     at x = +-6 mm, outside the lateral surface's x range [-5.6, 5.6] mm, with a flux table along x exactly covering
 *     the lateral surface; the rest of the criterion is unchanged.
 * (i) added 2026-10-08 before its first run, for the heat-flux table: the fin of (d) without convection, its sides
 *     cooled by a flux q rising linearly from -1000 to -5000 W/m^2 along the bar (body frame), one backward-Euler step of
 *     1e10 s: the cross-section mean at the five stations equals the exact one-dimensional solution
 *     T = Tb + P / (k A) (q0 (L x - x^2 / 2) + b (L^2 x - x^3 / 3) / 2) within 1e-4 K (a drop of about 15 K; summed over
 *     a node plane, the trilinear equations are the one-dimensional linear finite-element equations with the exact
 *     load, whose nodal values are exact, so only the solver's tolerance and the step remain); the condition's mean
 *     power equals its closed form -1.92 W within 1e-9 relative, and the base takes it out within 1e-6 relative.
 * (j) added 2026-10-08 before its first run: a schedule multiplies a tabulated value as it multiplies a constant one:
 *     the (d) table with a schedule factor 2 gives the station temperatures of the table with doubled values within
 *     1e-9 K.
 * (k) added 2026-10-08 before its first run: the energy account of tabulated faces in a true transient: the (d2) fin,
 *     Crank-Nicolson, ten steps of 1 s from 20 degC, closes its energy balance within 1e-6 (summary.energy.closure_error,
 *     the criterion amtest holds constant conditions to). */
#include "../src/core/jschema.h"
#include "../src/core/sha256.h"
#include "../src/core/units.h"
#include "../src/ctl/bctable.h"
#include "../src/ctl/engine.h"
#include "../src/ctl/ops.h"
#include "../src/ctl/selection.h"
#include "../src/ctl/stltags.h"
#include "../src/fem/hex8.h"
#include "../src/geom/mesh.h"

#include <math.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

static int g_fail, g_pass;
#define CHECK(cond, ...)                                                                                              \
    do {                                                                                                              \
        if (cond) g_pass++;                                                                                           \
        else {                                                                                                        \
            g_fail++;                                                                                                 \
            printf("  FAIL %s:%d: ", __FILE__, __LINE__);                                                             \
            printf(__VA_ARGS__);                                                                                      \
            printf("\n");                                                                                             \
        }                                                                                                             \
    } while (0)

static const OpCaller CALLER = {"test", "opstest"};

/* A query about a job this session never started must come back, refusal or not, straight away. An operation that
 * holds the engine lock and then asks where the run directory is takes that lock a second time, and the process
 * stops there: without this watchdog the suite would hang instead of failing. */
static const char *g_watch_op;
static void on_stuck(int sig) {
    (void)sig;
    const char *op = g_watch_op ? g_watch_op : "(none)";
    ssize_t ignored = write(2, "  FAIL: ", 8);
    ignored = write(2, op, strlen(op));
    ignored = write(2, " did not answer a query about an unknown job within five seconds (the engine lock)\n", 84);
    (void)ignored;
    _exit(1);
}

/* runs an operation from a JSON literal; returns the result (caller frees) */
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

static void add_box(Mesh *m, double x0, double y0, double z0, double x1, double y1, double z1) {
    vec3 p[8];
    for (int i = 0; i < 8; i++) p[i] = v3((float)(i & 1 ? x1 : x0), (float)(i & 2 ? y1 : y0), (float)(i & 4 ? z1 : z0));
    static const int q[6][4] = {{0, 2, 3, 1}, {4, 5, 7, 6}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 4, 6, 2}, {1, 3, 7, 5}};
    for (int f = 0; f < 6; f++) mesh_add_quad(m, p[q[f][0]], p[q[f][1]], p[q[f][2]], p[q[f][3]]);
}

static double num_at(const JsonValue *arr, size_t i) {
    const JsonValue *v = json_at(arr, i);
    return v && v->type == JSON_NUMBER ? v->u.number : NAN;
}

/* ---- surface tags and values that vary along the part (criteria (a) to (k) in the header) ------------------------- */

static bool write_text(const char *path, const char *text) {
    FILE *f = fopen(path, "w");
    if (!f) return false;
    bool ok = fputs(text, f) >= 0;
    return fclose(f) == 0 && ok;
}

/* a sidecar written by hand, as a builder writes one: format, triangles, the STL's hash when asked, the tags */
static bool write_sidecar(const char *path, const char *stl, int ntri, bool with_hash, const char *tags_json) {
    char sha[65] = "", text[4096];
    if (with_hash && !sha256_file(stl, sha, NULL)) return false;
    snprintf(text, sizeof text, "{\"format\": \"openphysicsai-stl-tags/1\", \"generator\": \"opstest\", \"triangles\": %d%s%s%s, \"tags\": %s}\n", ntri,
             with_hash ? ", \"stl_sha256\": \"" : "", sha, with_hash ? "\"" : "", tags_json);
    return write_text(path, text);
}

static double tri_area_f(vec3 a, vec3 b, vec3 c) {
    double u[3] = {(double)b.x - a.x, (double)b.y - a.y, (double)b.z - a.z}, v[3] = {(double)c.x - a.x, (double)c.y - a.y, (double)c.z - a.z};
    double n[3] = {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
    return 0.5 * sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
}

enum { PRISM_N = 24 };
#define PRISM_R 10.0
#define PRISM_H 6.0
#define PRISM_TAGS "{\"1\": \"hot_wall:cowl\", \"2\": \"channel:cowl\", \"3\": \"channel:spike\"}"

/* the writer's rule: the tag of a point c of the prism's surface whose outward normal is n (file frame, mm) */
static uint16_t prism_rule(const double c[3], const double n[3]) {
    if (n[2] > 0.9) return 1;
    if (n[2] < -0.9) return 0;
    double a = atan2(c[1], c[0]);
    if (a < 0) a += 2 * M_PI;
    int i = (int)floor(a / (2 * M_PI / PRISM_N)) % PRISM_N;
    return i % 2 ? 3 : 2;
}

/* the 24-sided prism: top fan (tag 1), bottom fan (untagged), side quads alternately tag 2 and 3; area[id] sums the
 * areas of each tag from the float coordinates as stored */
static void prism_mesh(Mesh *m, uint16_t *tag, double area[4]) {
    mesh_init(m);
    vec3 top[PRISM_N], bot[PRISM_N], ct = v3(0, 0, (float)PRISM_H), cb = v3(0, 0, 0);
    for (int i = 0; i < PRISM_N; i++) {
        double a = 2 * M_PI * i / PRISM_N;
        top[i] = v3((float)(PRISM_R * cos(a)), (float)(PRISM_R * sin(a)), (float)PRISM_H);
        bot[i] = v3(top[i].x, top[i].y, 0);
    }
    for (int k = 0; k < 4; k++) area[k] = 0;
    int n = 0;
#define ADD(A, B, C, T) (mesh_add_tri(m, A, B, C), tag[n++] = (T), area[T] += tri_area_f(A, B, C))
    for (int i = 0; i < PRISM_N; i++) {
        int j = (i + 1) % PRISM_N;
        uint16_t side = i % 2 ? 3 : 2;
        ADD(ct, top[i], top[j], 1);
        ADD(cb, bot[j], bot[i], 0);
        ADD(bot[i], bot[j], top[j], side);
        ADD(bot[i], top[j], top[i], side);
    }
#undef ADD
}

static const JsonValue *named(const JsonValue *arr, const char *key, const char *name) {
    for (size_t i = 0; i < json_len(arr); i++)
        if (!strcmp(json_get_str(json_at(arr, i), key, ""), name)) return json_at(arr, i);
    return NULL;
}

static double tag_area(const JsonValue *diag, const char *name) {
    return json_get_num(named(json_get(json_get(diag, "surface_tags"), "tags"), "name", name), "area_mm2", NAN);
}

static JsonValue *wait_job_done(Engine *e, const char *id) {
    char json[256];
    snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"wait_seconds\": 60}", id);
    for (int i = 0; i < 20; i++) {
        OpResult r = run(e, "job_status", json);
        if (!r.ok) {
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

static bool has_error_code(const JsonValue *errors, const char *code, const char *text) {
    for (size_t i = 0; i < json_len(errors); i++) {
        const JsonValue *x = json_at(errors, i);
        if (!strcmp(json_get_str(x, "code", ""), code) && (!text || strstr(json_get_str(x, "message", ""), text))) return true;
    }
    return false;
}

/* the mesh faces of a selection, by name, compared with those of a triangle-list selection of the same triangles */
static bool same_mesh_faces(Engine *e, const char *query, const char *mode, char *why, size_t cap) {
    char json[8192];
    snprintf(json, sizeof json, "{\"name\": \"q_tag\", \"query\": %s, \"mode\": \"%s\", \"replace\": true}", query, mode);
    OpResult r = run(e, "selection_create", json);
    bool ok = r.ok;
    if (!ok) snprintf(why, cap, "the tag selection failed: %s", err_msg(&r));
    op_result_free(&r);
    if (!ok) return false;
    /* its triangles, as a list */
    engine_lock(e);
    Project *p = engine_project_locked(e);
    const Selection *s = project_selection(p, "q_tag");
    size_t L = (size_t)snprintf(json, sizeof json, "{\"name\": \"q_list\", \"query\": {\"triangles\": [");
    for (int i = 0; s && i < s->ntri && L + 16 < sizeof json; i++) L += (size_t)snprintf(json + L, sizeof json - L, "%s%d", i ? ", " : "", s->tris[i]);
    snprintf(json + L, sizeof json - L, "]}, \"mode\": \"%s\", \"replace\": true}", mode);
    engine_unlock(e);
    r = run(e, "selection_create", json);
    ok = r.ok;
    if (!ok) snprintf(why, cap, "the list selection failed: %s", err_msg(&r));
    op_result_free(&r);
    if (!ok) return false;
    engine_lock(e);
    p = engine_project_locked(e);
    const Selection *a = project_selection(p, "q_tag"), *b = project_selection(p, "q_list");
    int na = a ? selection_mesh_faces(p, a, NULL, 0, NULL) : -1, nb = b ? selection_mesh_faces(p, b, NULL, 0, NULL) : -2;
    bool same = na == nb && na > 0;
    if (same) {
        int *fa = malloc((size_t)na * sizeof(int)), *fb = malloc((size_t)nb * sizeof(int));
        same = fa && fb;
        if (same) {
            selection_mesh_faces(p, a, fa, na, NULL), selection_mesh_faces(p, b, fb, nb, NULL);
            same = !memcmp(fa, fb, (size_t)na * sizeof(int));
        }
        free(fa), free(fb);
    }
    engine_unlock(e);
    snprintf(why, cap, "%d against %d mesh faces", na, nb);
    return same;
}

static int selection_triangles(Engine *e, const char *query, const char *mode) {
    char json[2048];
    snprintf(json, sizeof json, "{\"name\": \"q_count\", \"query\": %s, \"mode\": \"%s\", \"replace\": true}", query, mode);
    OpResult r = run(e, "selection_create", json);
    int n = r.ok ? (int)json_get_int(json_get(r.value, "selection"), "triangles", -1) : -1;
    op_result_free(&r);
    return n;
}

/* T(x) of the fin d/dx(k A dT/dx) = h(x) P (T - Ta(x)), T(0) = Tb, T'(L) = 0, by second-order finite differences on n
 * cells (the tip by a ghost node), solved by the Thomas algorithm. h and Ta are piecewise linear in x (m). */
typedef struct {
    int n;
    const double *x, *v;
} PwLinear;

static double pwl(const PwLinear *f, double x) {
    if (x <= f->x[0]) return f->v[0];
    for (int i = 0; i + 1 < f->n; i++)
        if (x <= f->x[i + 1]) return f->v[i] + (f->v[i + 1] - f->v[i]) * (x - f->x[i]) / (f->x[i + 1] - f->x[i]);
    return f->v[f->n - 1];
}

static void fin_reference(double k, double A, double P, double L, double Tb, const PwLinear *h, const PwLinear *Ta, int n, double *T) {
    double d = L / n, *a = malloc((size_t)(n + 1) * sizeof(double)), *b = malloc((size_t)(n + 1) * sizeof(double)),
           *c = malloc((size_t)(n + 1) * sizeof(double)), *r = malloc((size_t)(n + 1) * sizeof(double));
    double kA = k * A / (d * d);
    for (int i = 0; i <= n; i++) {
        double x = i * d, hp = pwl(h, x) * P;
        if (i == 0) {
            a[i] = 0, b[i] = 1, c[i] = 0, r[i] = Tb;
        } else if (i == n) { /* T_{n+1} = T_{n-1} */
            a[i] = 2 * kA, b[i] = -2 * kA - hp, c[i] = 0, r[i] = -hp * pwl(Ta, x);
        } else {
            a[i] = kA, b[i] = -2 * kA - hp, c[i] = kA, r[i] = -hp * pwl(Ta, x);
        }
    }
    for (int i = 1; i <= n; i++) { /* forward elimination */
        double w = a[i] / b[i - 1];
        b[i] -= w * c[i - 1];
        r[i] -= w * r[i - 1];
    }
    T[n] = r[n] / b[n];
    for (int i = n - 1; i >= 0; i--) T[i] = (r[i] - c[i] * T[i + 1]) / b[i];
    free(a), free(b), free(c), free(r);
}

/* the cross-section mean of the temperature at build x (mm) of the 4 x 4 mm bar: trapezoidal weights on its 5 x 5 nodes,
 * the exact mean of the bilinear field between them */
static double section_mean(Engine *e, const char *job, double x) {
    char json[4096];
    size_t L = (size_t)snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"points_mm\": [", job);
    for (int j = 0; j < 5; j++)
        for (int k = 0; k < 5; k++) L += (size_t)snprintf(json + L, sizeof json - L, "%s[%.17g, %d, %d]", j || k ? ", " : "", x, j - 2, k);
    snprintf(json + L, sizeof json - L, "]}");
    OpResult r = run(e, "results_probe", json);
    double sum = 0, wsum = 0;
    bool ok = r.ok && json_len(json_get(r.value, "probes")) == 25;
    for (int j = 0; ok && j < 5; j++)
        for (int k = 0; k < 5; k++) {
            const JsonValue *pr = json_at(json_get(r.value, "probes"), (size_t)(5 * j + k));
            double w = (j == 0 || j == 4 ? 0.5 : 1) * (k == 0 || k == 4 ? 0.5 : 1), t = json_get_num(pr, "temperature_c", NAN);
            if (!json_get_bool(pr, "inside", false) || !isfinite(t)) ok = false;
            sum += w * t, wsum += w;
        }
    if (!ok) printf("  (probe at x = %g mm failed: %s)\n", x, err_msg(&r));
    op_result_free(&r);
    return ok ? sum / wsum : NAN;
}

static const JsonValue *model_condition(const OpResult *r, const char *list, const char *name) {
    return named(json_get(json_get(r->value, "model"), list), "name", name);
}

static void test_surface_tags(const char *base) {
    printf("== surface tags: import, refusals, repair, selections, placement, save and open\n");
    char ws[1300], prism[1300], side[1400], json[8192], err[512], cmd[3000];
    snprintf(ws, sizeof ws, "%s/tagsws", base);
    snprintf(prism, sizeof prism, "%s/prism.stl", base);
    snprintf(side, sizeof side, "%s.tags.json", prism);
    EngineConfig cfg;
    engine_config_default(&cfg);
    CHECK(engine_config_set_workspace(&cfg, ws, err, sizeof err) && engine_config_add_root(&cfg, false, base, err, sizeof err), "tags workspace: %s", err);
    Engine *e = engine_create(&cfg, err, sizeof err);
    CHECK(e != NULL, "engine for the tags: %s", err);
    if (!e) return;
    OpResult r = run(e, "project_create", "{\"name\": \"tags\"}");
    CHECK(r.ok, "a project for the tags: %s", err_msg(&r));
    op_result_free(&r);

    /* (a) the writer's STL, its sidecar, and the areas per tag */
    Mesh pm;
    uint16_t ptag[4 * PRISM_N];
    double parea[4];
    prism_mesh(&pm, ptag, parea);
    int ntri = (int)pm.tri_count;
    CHECK(mesh_save_stl_attr(prism, &pm, ptag, err, sizeof err) && write_sidecar(side, prism, ntri, true, PRISM_TAGS), "the tagged prism is written");
    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"prism\"}", prism);
    r = run(e, "geometry_import", json);
    {
        const JsonValue *d = json_get(r.value, "diagnostics");
        double a1 = tag_area(d, "hot_wall:cowl"), a2 = tag_area(d, "channel:cowl"), a3 = tag_area(d, "channel:spike");
        double a0 = json_get_num(json_get(json_get(d, "surface_tags"), "untagged"), "area_mm2", NAN);
        double e1 = fabs(a1 - parea[1]) / parea[1], e2 = fabs(a2 - parea[2]) / parea[2], e3 = fabs(a3 - parea[3]) / parea[3], e0 = fabs(a0 - parea[0]) / parea[0];
        CHECK(r.ok, "the prism imports with its sidecar: %s", err_msg(&r));
        CHECK(e1 <= 1e-12 && e2 <= 1e-12 && e3 <= 1e-12 && e0 <= 1e-12,
              "(a) every tag's area equals the writer's sum: hot_wall:cowl %.15g / %.15g mm2 (%.2e), channel:cowl %.2e, channel:spike %.2e, untagged %.2e", a1,
              parea[1], e1, e2, e3, e0);
        printf("  (a) tag areas against the writer's sums: %.2e, %.2e, %.2e relative (untagged %.2e)\n", e1, e2, e3, e0);
        CHECK(json_get_int(json_get(r.value, "body"), "surface_tags", 0) == 3 &&
                  strstr(json_get_str(json_get(json_get(r.value, "body"), "source"), "tags_file", ""), ".stl.tags.json"),
              "the body carries 3 tags and names its stored sidecar");
    }
    op_result_free(&r);
    /* the stored sidecar exists beside the stored STL */
    engine_lock(e);
    Project *p = engine_project_locked(e);
    char stored_side[1600] = "";
    if (p && p->nbodies) snprintf(stored_side, sizeof stored_side, "%s/%s", p->dir, p->bodies[0]->tags_file);
    engine_unlock(e);
    CHECK(stored_side[0] && access(stored_side, R_OK) == 0, "the sidecar is stored beside the project's copy of the STL (%s)", stored_side);

    /* surfaces_list: the table and the tags of each patch */
    r = run(e, "surfaces_list", "{\"body\": \"prism\", \"limit\": 100}");
    {
        const JsonValue *st = json_get(r.value, "surface_tags"), *pts = json_get(r.value, "patches");
        double top = 0;
        for (size_t i = 0; i < json_len(pts); i++) top += json_get_num(named(json_get(json_at(pts, i), "surface_tags"), "name", "hot_wall:cowl"), "area_mm2", 0);
        CHECK(r.ok && json_len(json_get(st, "tags")) == 3 && fabs(top - parea[1]) <= 1e-9 * parea[1],
              "surfaces_list gives the tag table and each patch's tag areas (top %.12g of %.12g mm2)", top, parea[1]);
    }
    op_result_free(&r);

    /* (c) a tag selection maps to the mesh faces a list of the same triangles maps to: voxel and TET10, both modes */
    static const char *QUERIES[] = {"{\"tag\": \"hot_wall:cowl\"}", "{\"tag\": \"channel:cowl\"}", "{\"tag\": \"channel:spike\"}", "{\"tag_prefix\": \"channel:\"}"};
    for (int mesh = 0; mesh < 2; mesh++) {
        r = run(e, "mesh_generate", mesh ? "{\"method\": \"tet\", \"surface_size\": 2}" : "{\"element_size\": 1}");
        CHECK(r.ok, "%s mesh of the bodies: %s", mesh ? "TET10" : "voxel", err_msg(&r));
        op_result_free(&r);
        for (int q = 0; q < 4; q++)
            for (int md = 0; md < 2; md++) {
                char why[200];
                const char *mode = md ? "patch" : "triangle";
                bool same = same_mesh_faces(e, QUERIES[q], mode, why, sizeof why);
                CHECK(same, "(c) %s, %s mode, %s mesh: the tag selection maps to the faces of the same triangles listed (%s)", QUERIES[q], mode,
                      mesh ? "TET10" : "voxel", why);
            }
    }
    {
        int sides = selection_triangles(e, "{\"all\": [{\"tag_prefix\": \"channel:\"}, {\"facing\": {\"direction\": \"+x\", \"max_angle_deg\": 45}}]}", "triangle");
        int others = selection_triangles(e, "{\"not\": {\"tag_prefix\": \"channel:\"}}", "triangle");
        int either = selection_triangles(e, "{\"any\": [{\"tag\": \"hot_wall:cowl\"}, {\"tag\": \"channel:spike\"}]}", "triangle");
        int every = selection_triangles(e, "{\"tag_prefix\": \"\"}", "triangle");
        /* the writer's count: sides i whose mid-azimuth (i + 0.5) 15 deg lies within 45 deg of +x are 0, 1, 2, 21, 22, 23 */
        CHECK(sides == 12 && others == 2 * PRISM_N && either == 2 * PRISM_N && every == 3 * PRISM_N,
              "(c) tag terms compose with all/facing (%d, expected 12), not (%d, expected %d), any (%d, expected %d), an empty prefix (%d, expected %d)", sides,
              others, 2 * PRISM_N, either, 2 * PRISM_N, every, 3 * PRISM_N);
        r = run(e, "selection_create", "{\"name\": \"q_bad\", \"query\": {\"tag\": \"channel:nozzle\"}}");
        CHECK(!r.ok && !strcmp(err_code(&r), "NOT_FOUND") && strstr(err_msg(&r), "channel:spike"), "an unknown tag is NOT_FOUND and the body's tags are named: %s",
              err_msg(&r));
        op_result_free(&r);
    }

    /* placement moves triangles, not their tags */
    r = run(e, "selection_create", "{\"name\": \"spikes\", \"body\": \"prism\", \"query\": {\"tag\": \"channel:spike\"}, \"mode\": \"triangle\"}");
    char hash0[65] = "";
    snprintf(hash0, sizeof hash0, "%s", json_get_str(json_get(r.value, "selection"), "set_hash", ""));
    op_result_free(&r);
    r = run(e, "geometry_place", "{\"body\": \"prism\", \"up_axis\": \"+Y\", \"rotate_z\": 30, \"position\": [5, -7]}");
    CHECK(r.ok && json_len(json_get(r.value, "stale_selections")) == 0, "a placement leaves the tag selection current: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "geometry_diagnostics", "{\"body\": \"prism\", \"self_intersections\": \"skip\", \"thickness\": \"skip\"}");
    CHECK(r.ok && fabs(tag_area(json_get(r.value, "diagnostics"), "channel:spike") - parea[3]) <= 1e-12 * parea[3],
          "after placement the tag areas are unchanged (channel:spike %.15g mm2)", tag_area(json_get(r.value, "diagnostics"), "channel:spike"));
    op_result_free(&r);
    r = run(e, "selection_list", "{\"detailed\": true}");
    CHECK(r.ok && !strcmp(json_get_str(named(json_get(r.value, "selections"), "name", "spikes"), "set_hash", ""), hash0),
          "the tag selection resolves to the same triangles after placement");
    op_result_free(&r);

    /* (b) repair: a damaged copy, its sidecar, and the share of the surviving area that keeps its tag */
    {
        char dmg[1400], dside[1500];
        snprintf(dmg, sizeof dmg, "%s/damaged.stl", base), snprintf(dside, sizeof dside, "%s.tags.json", dmg);
        Mesh dm;
        mesh_init(&dm);
        uint16_t dt[4 * PRISM_N + 8];
        int nd = 0;
        for (uint32_t t = 0; t < pm.tri_count; t++) {
            if (t == 4 * 5) continue; /* the sixth top-fan facet is missing: a hole of three edges */
            vec3 a = pm.pos[3 * t], b = pm.pos[3 * t + 1], c = pm.pos[3 * t + 2];
            if (t == 4 * 3 + 2) a.x += 1e-5f; /* a vertex copy moved within the weld tolerance (2.9e-5 mm here) */
            mesh_add_tri(&dm, a, b, c);
            dt[nd++] = ptag[t];
        }
        mesh_add_tri(&dm, v3(10, 0, 1), v3(10, 0, 2), v3(10, 0, 3)), dt[nd++] = 2;                 /* degenerate */
        mesh_add_tri(&dm, pm.pos[3 * 2], pm.pos[3 * 2 + 1], pm.pos[3 * 2 + 2]), dt[nd++] = ptag[2]; /* a facet twice */
        mesh_add_tri(&dm, v3(-2, -2, 3), v3(2, -2, 3), v3(2, 2, 3)), dt[nd++] = 3;                 /* a stray sheet inside */
        mesh_add_tri(&dm, v3(-2, -2, 3), v3(2, 2, 3), v3(-2, 2, 3)), dt[nd++] = 3;
        CHECK(mesh_save_stl_attr(dmg, &dm, dt, err, sizeof err) && write_sidecar(dside, dmg, nd, true, PRISM_TAGS), "the damaged copy is written");
        mesh_free(&dm);
        snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"damaged\"}", dmg);
        r = run(e, "geometry_import", json);
        CHECK(r.ok && json_get_int(json_get(r.value, "body"), "surface_tags", 0) == 3, "the damaged copy imports with its tags: %s", err_msg(&r));
        op_result_free(&r);
        r = run(e, "geometry_repair", "{\"body\": \"damaged\", \"provenance\": \"user\", \"max_hole_edges\": 8}");
        const JsonValue *ch = json_get(r.value, "changes");
        CHECK(r.ok && json_get_int(ch, "facets_added", 0) == 1 && json_get_int(ch, "shells_dropped", 0) == 1 && json_get_int(ch, "degenerate_facets_removed", 0) == 1 &&
                  json_get_int(ch, "duplicate_facets_removed", 0) == 1,
              "the repair drops the sheet, the degenerate and the duplicate, and fills the hole: %s", err_msg(&r));
        CHECK(r.ok && json_get_int(json_get(json_get(r.value, "surface_tags"), "added_facets_by_tag"), "hot_wall:cowl", 0) == 1,
              "the filling facet takes the cap's tag, which owns most of the hole's boundary");
        op_result_free(&r);
        engine_lock(e);
        p = engine_project_locked(e);
        Body *b = project_body(p, "damaged");
        double kept = 0, total = 0;
        for (int t = 0; b && b->tri_tag && t < b->surf.nt; t++) {
            double c[3] = {0, 0, 0};
            for (int q = 0; q < 3; q++)
                for (int k = 0; k < 3; k++) c[k] += b->surf.v[3 * (size_t)b->surf.tri[3 * t + q] + k] / 3;
            total += b->surf.area[t];
            kept += b->tri_tag[t] == prism_rule(c, b->surf.normal + 3 * (size_t)t) ? b->surf.area[t] : 0;
        }
        char repaired_side[1600] = "";
        if (b) snprintf(repaired_side, sizeof repaired_side, "%s/%s", p->dir, b->tags_file);
        engine_unlock(e);
        CHECK(total > 0 && kept >= 0.999 * total, "(b) %.6f %% of the surviving area keeps its tag (criterion 99.9 %%)", total > 0 ? 100 * kept / total : 0);
        printf("  (b) after repair %.6f %% of the surviving area keeps the writer's tag\n", total > 0 ? 100 * kept / total : 0);
        StlTagTable tt;
        CHECK(repaired_side[0] && stltags_read(repaired_side, &tt, err, sizeof err) && tt.n == 3 && tt.triangles == 4 * PRISM_N && tt.stl_sha256[0],
              "the repaired STL has its own sidecar: same names, its count and hash (%s)", err);
        stltags_free(&tt);
    }

    /* (g) save and open: the same tags; a changed sidecar is refused */
    r = run(e, "project_save", "{}");
    CHECK(r.ok, "save the tagged project: %s", err_msg(&r));
    char pdir[1300];
    engine_lock(e);
    snprintf(pdir, sizeof pdir, "%s", engine_project_locked(e)->dir);
    engine_unlock(e);
    op_result_free(&r);
    snprintf(json, sizeof json, "{\"path\": \"%s\"}", pdir);
    r = run(e, "project_open", json);
    CHECK(r.ok, "reopen the tagged project: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "geometry_diagnostics", "{\"body\": \"prism\", \"self_intersections\": \"skip\", \"thickness\": \"skip\"}");
    CHECK(r.ok && fabs(tag_area(json_get(r.value, "diagnostics"), "hot_wall:cowl") - parea[1]) <= 1e-12 * parea[1] &&
              fabs(tag_area(json_get(r.value, "diagnostics"), "channel:cowl") - parea[2]) <= 1e-12 * parea[2],
          "(g) after project_open the tag areas are those written");
    op_result_free(&r);
    r = run(e, "selection_list", "{\"detailed\": true}");
    {
        const JsonValue *sp = named(json_get(r.value, "selections"), "name", "spikes");
        CHECK(sp && !json_get_bool(sp, "stale", true) && !strcmp(json_get_str(sp, "set_hash", ""), hash0), "(g) the tag selection reopens current, the same triangles");
    }
    op_result_free(&r);
    snprintf(cmd, sizeof cmd, "printf ' ' >> '%s'", stored_side);
    CHECK(system(cmd) == 0, "change the stored sidecar");
    r = run(e, "project_open", json);
    CHECK(!r.ok && strstr(err_msg(&r), "sidecar was modified"), "(g) a changed sidecar in the project is refused: %s", err_msg(&r));
    op_result_free(&r);
    /* refusals of the sidecar contract, each on a copy, in a project of their own (the copies overlap) */
    r = run(e, "project_create", "{\"name\": \"tagrefusals\"}");
    CHECK(r.ok, "a project for the refusals: %s", err_msg(&r));
    op_result_free(&r);
    {
        char stl2[1400], side2[1500], ascii[1400];
        snprintf(stl2, sizeof stl2, "%s/copy.stl", base), snprintf(side2, sizeof side2, "%s.tags.json", stl2), snprintf(ascii, sizeof ascii, "%s/ascii.stl", base);
        mesh_save_stl_attr(stl2, &pm, ptag, err, sizeof err);
        struct {
            const char *what, *text, *expect;
        } bad[] = {
            {"an id the sidecar does not name", "{\"format\": \"openphysicsai-stl-tags/1\", \"triangles\": %d, \"tags\": {\"1\": \"hot_wall:cowl\", \"2\": \"channel:cowl\"}}", "does not name"},
            {"a name that is not valid", "{\"format\": \"openphysicsai-stl-tags/1\", \"triangles\": %d, \"tags\": {\"1\": \"hot wall\", \"2\": \"a\", \"3\": \"b\"}}", "no valid name"},
            {"a name missing", "{\"format\": \"openphysicsai-stl-tags/1\", \"triangles\": %d, \"tags\": {\"1\": \"\", \"2\": \"a\", \"3\": \"b\"}}", "no valid name"},
            {"two ids with one name", "{\"format\": \"openphysicsai-stl-tags/1\", \"triangles\": %d, \"tags\": {\"1\": \"a\", \"2\": \"a\", \"3\": \"b\"}}", "same name"},
            {"an id that is not plain decimal", "{\"format\": \"openphysicsai-stl-tags/1\", \"triangles\": %d, \"tags\": {\"01\": \"a\", \"2\": \"b\", \"3\": \"c\"}}", "not an integer"},
            {"id 0", "{\"format\": \"openphysicsai-stl-tags/1\", \"triangles\": %d, \"tags\": {\"0\": \"a\", \"2\": \"b\", \"3\": \"c\"}}", "not an integer"},
            {"another triangle count", "{\"format\": \"openphysicsai-stl-tags/1\", \"triangles\": 1%d, \"tags\": " PRISM_TAGS "}", "describes"},
            {"another format", "{\"format\": \"openphysicsai-stl-tags/2\", \"triangles\": %d, \"tags\": " PRISM_TAGS "}", "format"},
            {"an unknown key", "{\"format\": \"openphysicsai-stl-tags/1\", \"triangles\": %d, \"tag\": 1, \"tags\": " PRISM_TAGS "}", "unknown key"},
            {"another file's hash", "{\"format\": \"openphysicsai-stl-tags/1\", \"triangles\": %d, \"stl_sha256\": \"0000000000000000000000000000000000000000000000000000000000000000\", \"tags\": " PRISM_TAGS "}", "SHA-256"},
            {"no tags", "{\"format\": \"openphysicsai-stl-tags/1\", \"triangles\": %d, \"tags\": {}}", "at least one tag"},
            {"not JSON", "{\"format\": %d", "not valid JSON"},
        };
        for (size_t i = 0; i < sizeof bad / sizeof bad[0]; i++) {
            char text[1200];
            snprintf(text, sizeof text, bad[i].text, ntri);
            write_text(side2, text);
            snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"bad%zu\"}", stl2, i);
            r = run(e, "geometry_import", json);
            CHECK(!r.ok && !strcmp(err_code(&r), "INVALID_PARAMS") && strstr(err_msg(&r), bad[i].expect), "a sidecar with %s is refused: %s %s", bad[i].what,
                  err_code(&r), err_msg(&r));
            op_result_free(&r);
        }
        snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"ignored\", \"ignore_tags\": true}", stl2);
        r = run(e, "geometry_import", json);
        bool warned = false;
        for (size_t i = 0; r.ok && i < json_len(json_get(r.value, "warnings")); i++)
            warned |= strstr(json_str(json_at(json_get(r.value, "warnings"), i)) ? json_str(json_at(json_get(r.value, "warnings"), i)) : "", "not read as surface tags") != NULL;
        CHECK(r.ok && json_get_int(json_get(r.value, "body"), "surface_tags", 0) == 0 && warned,
              "ignore_tags imports the geometry alone and says the attribute fields were not read: %s", err_msg(&r));
        op_result_free(&r);
        snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"both\", \"ignore_tags\": true, \"tags_file\": \"%s\"}", stl2, side);
        r = run(e, "geometry_import", json);
        CHECK(!r.ok && !strcmp(err_code(&r), "INVALID_PARAMS"), "tags_file with ignore_tags is refused: %s", err_code(&r));
        op_result_free(&r);
        snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"missing\", \"tags_file\": \"%s/none.tags.json\"}", stl2, base);
        r = run(e, "geometry_import", json);
        CHECK(!r.ok && !strcmp(err_code(&r), "NOT_FOUND"), "a tags_file that does not exist is NOT_FOUND: %s", err_code(&r));
        op_result_free(&r);
        snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"explicit\", \"tags_file\": \"%s\"}", stl2, side);
        r = run(e, "geometry_import", json);
        CHECK(r.ok && json_get_int(json_get(r.value, "body"), "surface_tags", 0) == 3, "an explicit tags_file is read (the prism's own sidecar names this copy's ids): %s",
              err_msg(&r));
        op_result_free(&r);
        FILE *f = fopen(ascii, "w");
        if (f) {
            fprintf(f, "solid a\n");
            for (uint32_t t = 0; t < pm.tri_count; t++) {
                fprintf(f, "facet normal 0 0 0\nouter loop\n");
                for (int q = 0; q < 3; q++) fprintf(f, "vertex %.9g %.9g %.9g\n", pm.pos[3 * t + q].x, pm.pos[3 * t + q].y, pm.pos[3 * t + q].z);
                fprintf(f, "endloop\nendfacet\n");
            }
            fprintf(f, "endsolid a\n");
            fclose(f);
        }
        char aside[1500];
        snprintf(aside, sizeof aside, "%s.tags.json", ascii);
        write_sidecar(aside, ascii, ntri, false, PRISM_TAGS);
        snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"ascii\"}", ascii);
        r = run(e, "geometry_import", json);
        CHECK(!r.ok && !strcmp(err_code(&r), "INVALID_PARAMS") && strstr(err_msg(&r), "ASCII"), "a sidecar for an ASCII STL is refused: %s", err_msg(&r));
        op_result_free(&r);
        remove(side2); /* no sidecar: the non-zero attribute fields are only counted */
        snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"colours\"}", stl2);
        r = run(e, "geometry_import", json);
        CHECK(r.ok && json_get_int(json_get(r.value, "body"), "surface_tags", 0) == 0 &&
                  json_get_int(json_get(json_get(r.value, "diagnostics"), "surface_tags"), "records_with_nonzero_attribute", 0) == 3 * PRISM_N,
              "without a sidecar the attribute fields are counted, not read as tags (%lld records)",
              json_get_int(json_get(json_get(r.value, "diagnostics"), "surface_tags"), "records_with_nonzero_attribute", 0));
        op_result_free(&r);
        r = run(e, "selection_create", "{\"name\": \"q_bad\", \"body\": \"colours\", \"query\": {\"tag\": \"channel:cowl\"}}");
        CHECK(!r.ok && !strcmp(err_code(&r), "NOT_FOUND") && strstr(err_msg(&r), "carries no surface tags"), "a body without tags says so: %s", err_msg(&r));
        op_result_free(&r);
    }
    mesh_free(&pm);
    engine_destroy(e);
}

static void test_tables(const char *base) {
    printf("== values that vary along the part: tables, the fin, refusals, pressure\n");
    char ws[1300], bar[1300], side[1400], json[8192], err[512];
    snprintf(ws, sizeof ws, "%s/tablews", base);
    snprintf(bar, sizeof bar, "%s/fin.stl", base);
    snprintf(side, sizeof side, "%s.tags.json", bar);
    EngineConfig cfg;
    engine_config_default(&cfg);
    CHECK(engine_config_set_workspace(&cfg, ws, err, sizeof err) && engine_config_add_root(&cfg, false, base, err, sizeof err), "tables workspace: %s", err);
    Engine *e = engine_create(&cfg, err, sizeof err);
    CHECK(e != NULL, "engine for the tables: %s", err);
    if (!e) return;

    /* the evaluator alone: linear between points, the ends accepted, beyond them refused; a polyline's arc length */
    {
        JsonError je;
        const char *lin = "{\"table\": {\"along\": {\"axis\": \"x\"}, \"at_mm\": [0, 10, 30], \"values\": [1, 3, 2]}, \"unit\": \"MPa\"}";
        JsonValue *spec = json_parse(lin, strlen(lin), NULL, &je);
        BcTable t;
        bool ok = spec && bctable_parse(spec, DIM_PRESSURE, &t, err, sizeof err);
        double v = 0, s = 0, x5[3] = {0.005, 7, -3}, xend[3] = {0.030, 0, 0}, xout[3] = {0.0301, 0, 0}, xbelow[3] = {-1e-6, 0, 0}, xtol[3] = {0.030 * (1 + 1e-12), 0, 0};
        CHECK(ok && bctable_eval(&t, x5, &v, &s) && fabs(v - 2e6) <= 1e-9 && bctable_eval(&t, xend, &v, &s) && v == 2e6 && bctable_eval(&t, xtol, &v, &s),
              "(e) a table is linear between its points and accepts its ends (rounding included): %s", ok ? "" : err);
        CHECK(ok && !bctable_eval(&t, xout, &v, &s) && fabs(s - 0.0301) < 1e-15 && !bctable_eval(&t, xbelow, &v, &s),
              "(e) a point beyond the last table point, or before the first, is refused, not extrapolated");
        if (ok) bctable_free(&t);
        json_free(spec);
        const char *pl = "{\"table\": {\"along\": {\"polyline_mm\": [[0, 0, 0], [10, 0, 0], [10, 10, 0]]}, \"at_mm\": [0, 20], \"values\": [0, 20]}, \"unit\": \"MPa\"}";
        spec = json_parse(pl, strlen(pl), NULL, &je);
        ok = spec && bctable_parse(spec, DIM_PRESSURE, &t, err, sizeof err);
        double pa[3] = {0.005, 0.001, 0}, pb[3] = {0.011, 0.005, 0}, pc[3] = {0.012, -0.001, 0}, pd[3] = {-0.002, 0, 0}, pe[3] = {0.010, 0.013, 0};
        double sa = ok ? bctable_coordinate(&t, pa) : NAN, sb = ok ? bctable_coordinate(&t, pb) : NAN, sc = ok ? bctable_coordinate(&t, pc) : NAN;
        CHECK(ok && fabs(sa - 0.005) < 1e-15 && fabs(sb - 0.015) < 1e-15 && fabs(sc - 0.010) < 1e-15 && !bctable_eval(&t, pd, &v, &s) && !bctable_eval(&t, pe, &v, &s),
              "a polyline's arc length: 5, 15 and 10 mm (the corner) at three points, and before its start and beyond its end refused (%g, %g, %g mm)", 1e3 * sa,
              1e3 * sb, 1e3 * sc);
        /* the polyline integral against a fine independent sum: the value s over a triangle across the corner */
        double A[3] = {0.002, -0.002, 0}, B[3] = {0.014, -0.002, 0}, C[3] = {0.014, 0.008, 0}, out[5], un = 0, fine = 0;
        bool iok = ok && bctable_integrate_triangle(&t, 0, NULL, 1, A, B, C, out, &un, err, sizeof err);
        int n = 512; /* midpoints of n x n sub-triangles of the reference triangle */
        double area = 0.5 * fabs((B[0] - A[0]) * (C[1] - A[1]) - (C[0] - A[0]) * (B[1] - A[1]));
        for (int i = 0; ok && i < n; i++)
            for (int j = 0; j < n - i; j++)
                for (int up = 0; up < (j < n - i - 1 ? 2 : 1); up++) {
                    double u = (i + (up ? 2.0 : 1.0) / 3) / n, w = (j + (up ? 2.0 : 1.0) / 3) / n, x[3];
                    for (int k = 0; k < 3; k++) x[k] = A[k] + u * (B[k] - A[k]) + w * (C[k] - A[k]);
                    double vv;
                    bctable_eval(&t, x, &vv, NULL);
                    fine += vv * area / ((double)n * n);
                }
        CHECK(iok && fabs(out[0] - fine) <= 1e-4 * fabs(fine), "a polyline table's integral over a triangle across the corner equals a fine sum (%.9g, %.9g Pa m2, unresolved %.3g mm2)",
              out[0], fine, 1e6 * un);
        if (ok) bctable_free(&t);
        json_free(spec);
    }

    OpResult r = run(e, "project_create", "{\"name\": \"fin\"}");
    CHECK(r.ok, "a project for the fin: %s", err_msg(&r));
    op_result_free(&r);
    /* the bar, tagged: base (x = 0), sides, tip (x = 40 mm) */
    Mesh m;
    mesh_init(&m);
    add_box(&m, 0, 0, 0, 40, 4, 4); /* 0,1 bottom; 2,3 top; 4,5 y0; 6,7 y1; 8,9 x0; 10,11 x1 */
    uint16_t tg[12] = {2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 3, 3};
    CHECK(mesh_save_stl_attr(bar, &m, tg, err, sizeof err) && write_sidecar(side, bar, 12, true, "{\"1\": \"fin:base\", \"2\": \"fin:side\", \"3\": \"fin:tip\"}"),
          "the tagged bar is written");
    mesh_free(&m);
    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"fin\"}", bar);
    r = run(e, "geometry_import", json);
    CHECK(r.ok, "the fin imports: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "material_define",
            "{\"material\": {\"id\": \"fin_al\", \"name\": \"fin test material\", \"family\": \"metal\", \"status\": \"user_supplied\", \"provenance\": \"opstest: k = 200 "
            "W/(m K), rho = 2700 kg/m3, cp = 900 J/(kg K), chosen for a fin with a small Biot number\", \"youngs_modulus_pa\": {\"value\": 70e9}, "
            "\"poisson_ratio\": {\"value\": 0.33}, \"density_kg_m3\": {\"value\": 2700}, \"conductivity_w_per_mk\": {\"value\": 200}, "
            "\"specific_heat_j_per_kgk\": {\"value\": 900}}}");
    CHECK(r.ok, "the fin's material: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "material_assign", "{\"body\": \"fin\", \"material\": \"fin_al\", \"source\": \"user\"}");
    op_result_free(&r);
    r = run(e, "selection_create", "{\"name\": \"base\", \"query\": {\"tag\": \"fin:base\"}, \"mode\": \"triangle\"}");
    CHECK(r.ok, "the base by its tag: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "selection_create", "{\"name\": \"sides\", \"query\": {\"tag\": \"fin:side\"}, \"mode\": \"triangle\"}");
    CHECK(r.ok && json_get_int(json_get(r.value, "selection"), "triangles", 0) == 8, "the four sides by their tag: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "mesh_generate", "{\"element_size\": 1}");
    CHECK(r.ok && json_get_int(json_get(r.value, "mesh"), "elements", 0) == 640, "1 mm voxels: 640 elements (%lld): %s", json_get_int(json_get(r.value, "mesh"), "elements", 0),
          err_msg(&r));
    op_result_free(&r);
    r = run(e, "boundary_apply", "{\"name\": \"hot\", \"kind\": \"temperature\", \"selection\": \"base\", \"temperature\": 100, \"source\": \"user\"}");
    CHECK(r.ok, "the base at 100 degC: %s", err_msg(&r));
    op_result_free(&r);

    /* (e) a table that does not cover its selection is refused */
    r = run(e, "boundary_apply",
            "{\"name\": \"short\", \"kind\": \"convection\", \"selection\": \"sides\", \"source\": \"user\", \"convection\": {\"coefficient\": {\"table\": {\"along\": "
            "{\"axis\": \"x\", \"frame\": \"body\"}, \"at_mm\": [0, 30], \"values\": [100, 400]}, \"unit\": \"W/(m^2*K)\"}, \"ambient\": 20}}");
    CHECK(!r.ok && !strcmp(err_code(&r), "OUT_OF_RANGE") && strstr(err_msg(&r), "spans 0 to 40 mm") && strstr(err_msg(&r), "covers 0 to 30 mm"),
          "(e) a table that does not cover its selection is refused: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "boundary_apply",
            "{\"name\": \"unitless\", \"kind\": \"heat_flux\", \"selection\": \"sides\", \"source\": \"user\", \"heat_flux\": {\"table\": {\"along\": {\"axis\": \"x\"}, "
            "\"at_mm\": [-20, 20], \"values\": [1, 2]}, \"unit\": \"MPa\"}}");
    CHECK(!r.ok && strstr(err_msg(&r), "not a heat_flux"), "a table whose unit is not of the value's dimension is refused: %s", err_msg(&r));
    op_result_free(&r);

    /* (d) the fin: h from 100 to 500 W/(m^2 K) along the bar (body frame), air at 20 degC */
    const double L = 0.040, a = 0.004, k = 200, Tb = 100, A = a * a, P = 4 * a;
    double hx[2] = {0, L}, hv[2] = {100, 500}, tx[2] = {0, L}, tv[2] = {20, 20};
    r = run(e, "boundary_apply",
            "{\"name\": \"cool\", \"kind\": \"convection\", \"selection\": \"sides\", \"source\": \"user\", \"convection\": {\"coefficient\": {\"table\": {\"along\": "
            "{\"axis\": \"x\", \"frame\": \"body\"}, \"at_mm\": [0, 40], \"values\": [100, 500]}, \"unit\": \"W/(m^2*K)\"}, \"ambient\": 20}}");
    {
        const JsonValue *cf = json_get(json_get(json_get(r.value, "boundary_condition"), "tabulated"), "stl_closed_form");
        double ih = json_get_num(cf, "integral_h_dA_w_per_k", NAN), exact = P * L * 300;
        CHECK(r.ok && fabs(ih - exact) <= 1e-12 * exact, "boundary_apply gives the closed form of h dA on the STL: %.15g W/K (exact %.15g): %s", ih, exact, err_msg(&r));
    }
    op_result_free(&r);
    r = run(e, "setup_validate", "{\"analysis\": \"transient_thermal\", \"end_time\": 1e8, \"time_step\": 1e8}");
    {
        const JsonValue *tb = json_get(model_condition(&r, "thermal_conditions", "cool"), "tabulated");
        const JsonValue *h1 = json_get(tb, "integral_h_dA_w_per_k"), *h2 = json_get(tb, "integral_h_ambient_dA_w");
        double exact1 = P * L * 300, exact2 = exact1 * 293.15;
        double ap1 = json_get_num(h1, "applied", NAN), cf1 = json_get_num(h1, "stl_closed_form", NAN), ap2 = json_get_num(h2, "applied", NAN),
               cf2 = json_get_num(h2, "stl_closed_form", NAN);
        CHECK(r.ok && json_get_bool(r.value, "ready", false), "the fin is ready to solve: %s", r.ok ? json_get_str(json_at(json_get(r.value, "errors"), 0), "message", "") : err_msg(&r));
        CHECK(fabs(ap1 - exact1) <= 1e-12 * exact1 && fabs(cf1 - exact1) <= 1e-12 * exact1 && fabs(ap2 - exact2) <= 1e-12 * exact2 && fabs(cf2 - exact2) <= 1e-12 * exact2,
              "(d) h dA applied %.15g and closed form %.15g against %.15g W/K; h Ta dA %.15g and %.15g against %.15g W", ap1, cf1, exact1, ap2, cf2, exact2);
        printf("  (d) integral of h dA: applied %.15g, STL closed form %.15g, analytic %.15g W/K\n", ap1, cf1, exact1);
    }
    op_result_free(&r);
    int nref = 20000;
    double *Tref = malloc((size_t)(nref + 1) * sizeof(double));
    for (int pass = 0; pass < 2; pass++) {
        if (pass == 1) { /* (d2) h 500, 150, 400 at 0, 20, 40 mm (20 mm is a node plane), the air from 20 to 60 degC */
            r = run(e, "boundary_apply",
                    "{\"name\": \"cool\", \"kind\": \"convection\", \"selection\": \"sides\", \"source\": \"user\", \"replace\": true, \"convection\": {\"coefficient\": "
                    "{\"table\": {\"along\": {\"axis\": \"x\", \"frame\": \"body\"}, \"at_mm\": [0, 20, 40], \"values\": [500, 150, 400]}, \"unit\": \"W/(m^2*K)\"}, "
                    "\"ambient\": {\"table\": {\"along\": {\"axis\": \"x\", \"frame\": \"body\"}, \"at_mm\": [0, 40], \"values\": [20, 60]}, \"unit\": \"degC\"}}}");
            CHECK(r.ok, "(d2) a three-point h table and an ambient table: %s", err_msg(&r));
            op_result_free(&r);
            r = run(e, "setup_validate", "{\"analysis\": \"transient_thermal\", \"end_time\": 1e8, \"time_step\": 1e8}");
            const JsonValue *tb = json_get(model_condition(&r, "thermal_conditions", "cool"), "tabulated");
            /* analytic: h piecewise linear, Ta linear; the product is quadratic on each piece, so Simpson is exact */
            double exact1 = P * (0.02 * (500 + 150) / 2 + 0.02 * (150 + 400) / 2), exact2 = 0;
            for (int piece = 0; piece < 2; piece++) {
                double x0 = 0.02 * piece, x1 = x0 + 0.02, hs[3] = {piece ? 150 : 500, piece ? 275 : 325, piece ? 400 : 150};
                double ta[3] = {293.15 + 40 * x0 / L, 293.15 + 40 * (x0 + 0.01) / L, 293.15 + 40 * x1 / L};
                exact2 += P * (x1 - x0) / 6 * (hs[0] * ta[0] + 4 * hs[1] * ta[1] + hs[2] * ta[2]);
            }
            double ap1 = json_get_num(json_get(tb, "integral_h_dA_w_per_k"), "applied", NAN), cf1 = json_get_num(json_get(tb, "integral_h_dA_w_per_k"), "stl_closed_form", NAN);
            double ap2 = json_get_num(json_get(tb, "integral_h_ambient_dA_w"), "applied", NAN),
                   cf2 = json_get_num(json_get(tb, "integral_h_ambient_dA_w"), "stl_closed_form", NAN);
            CHECK(r.ok && fabs(ap1 - exact1) <= 1e-12 * exact1 && fabs(cf1 - exact1) <= 1e-12 * exact1 && fabs(ap2 - exact2) <= 1e-12 * exact2 &&
                      fabs(cf2 - exact2) <= 1e-12 * exact2,
                  "(d2) h dA applied %.15g, closed form %.15g, analytic %.15g W/K; h Ta dA %.15g, %.15g, %.15g W", ap1, cf1, exact1, ap2, cf2, exact2);
            printf("  (d2) integral of h Ta dA: applied %.15g, STL closed form %.15g, analytic %.15g W\n", ap2, cf2, exact2);
            op_result_free(&r);
        }
        static double hx3[3] = {0, 0.02, 0.04}, hv3[3] = {500, 150, 400};
        PwLinear H = pass ? (PwLinear){3, hx3, hv3} : (PwLinear){2, hx, hv};
        if (pass) tv[1] = 60;
        double tk[2] = {tv[0] + 273.15, tv[1] + 273.15}, tbk = Tb + 273.15;
        PwLinear TA = {2, tx, tk};
        fin_reference(k, A, P, L, tbk, &H, &TA, nref, Tref);
        if (pass == 0) { /* the reference itself, against the closed form of a constant h: cosh(m (L - x)) / cosh(m L) */
            double hc[2] = {300, 300}, *Tc = malloc((size_t)(nref + 1) * sizeof(double)), worst = 0;
            PwLinear HC = {2, hx, hc};
            fin_reference(k, A, P, L, tbk, &HC, &TA, nref, Tc);
            double mm = sqrt(300 * P / (k * A));
            for (int i = 0; i <= nref; i += nref / 5) worst = fmax(worst, fabs((Tc[i] - tk[0]) - (tbk - tk[0]) * cosh(mm * (L - i * L / nref)) / cosh(mm * L)));
            CHECK(worst <= 1e-6 * (tbk - tk[0]), "the finite-difference fin reproduces the closed form of a constant h to %.2e K", worst);
            free(Tc);
        }
        char job[64] = "";
        r = run(e, "analysis_run", "{\"analysis\": \"transient_thermal\", \"end_time\": 1e8, \"time_step\": 1e8, \"initial_temperature\": 20, \"allow_duplicate\": true}");
        CHECK(r.ok, "%s the fin is solved: %s", pass ? "(d2)" : "(d)", err_msg(&r));
        if (r.ok) snprintf(job, sizeof job, "%s", json_get_str(r.value, "job_id", ""));
        op_result_free(&r);
        JsonValue *st = job[0] ? wait_job_done(e, job) : NULL;
        CHECK(st && !strcmp(json_get_str(st, "state", ""), "succeeded"), "the fin's job succeeded");
        json_free(st);
        double worst = 0;
        for (int sidx = 1; sidx <= 5; sidx++) {
            double xs = 0.008 * sidx, mean = section_mean(e, job, -20 + 8.0 * sidx);
            double ref = Tref[(int)lround(xs / L * nref)] - 273.15, dev = fabs(mean - ref) / (Tb - tv[0]);
            worst = fmax(worst, isfinite(dev) ? dev : 1);
            printf("  %s station %4.1f mm: section mean %.6f degC, one-dimensional %.6f degC, difference %.4f %% of Tb - Ta\n", pass ? "(d2)" : "(d)", 1e3 * xs, mean, ref,
                   100 * (mean - ref) / (Tb - tv[0]));
        }
        CHECK(worst <= 0.005, "%s the fin's section means match the one-dimensional fin equation within 0.5 %% of Tb - Ta at five stations (worst %.4f %%)",
              pass ? "(d2)" : "(d)", 100 * worst);
    }
    free(Tref);

    /* (j) a schedule multiplies a tabulated value: the (d) table with factor 2 against the table with doubled values */
    {
        double Tj[2][5];
        static const char *const CJ[2] = {
            "{\"name\": \"cool\", \"kind\": \"convection\", \"selection\": \"sides\", \"source\": \"user\", \"replace\": true, \"schedule\": [{\"time\": 0, "
            "\"factor\": 2}], \"convection\": {\"coefficient\": {\"table\": {\"along\": {\"axis\": \"x\", \"frame\": \"body\"}, \"at_mm\": [0, 40], \"values\": "
            "[100, 500]}, \"unit\": \"W/(m^2*K)\"}, \"ambient\": 20}}",
            "{\"name\": \"cool\", \"kind\": \"convection\", \"selection\": \"sides\", \"source\": \"user\", \"replace\": true, \"convection\": {\"coefficient\": "
            "{\"table\": {\"along\": {\"axis\": \"x\", \"frame\": \"body\"}, \"at_mm\": [0, 40], \"values\": [200, 1000]}, \"unit\": \"W/(m^2*K)\"}, \"ambient\": "
            "20}}"};
        bool okj = true;
        for (int v = 0; v < 2; v++) {
            r = run(e, "boundary_apply", CJ[v]);
            okj &= r.ok;
            op_result_free(&r);
            char job[64] = "";
            r = run(e, "analysis_run", "{\"analysis\": \"transient_thermal\", \"end_time\": 1e8, \"time_step\": 1e8, \"initial_temperature\": 20}");
            if (r.ok) snprintf(job, sizeof job, "%s", json_get_str(r.value, "job_id", ""));
            okj &= r.ok;
            op_result_free(&r);
            JsonValue *st = job[0] ? wait_job_done(e, job) : NULL;
            okj &= st && !strcmp(json_get_str(st, "state", ""), "succeeded");
            json_free(st);
            for (int sidx = 1; sidx <= 5; sidx++) Tj[v][sidx - 1] = job[0] ? section_mean(e, job, -20 + 8.0 * sidx) : NAN;
        }
        double dj = 0;
        for (int k = 0; k < 5; k++) dj = fmax(dj, isfinite(Tj[0][k] - Tj[1][k]) ? fabs(Tj[0][k] - Tj[1][k]) : 1);
        CHECK(okj && dj <= 1e-9, "(j) a schedule factor 2 on the table gives the temperatures of the doubled table (largest difference %.3g K)", dj);
        printf("  (j) schedule factor 2 against doubled table values: largest difference %.3g K\n", dj);
    }

    /* (i) the heat-flux table: the fin cooled by q(x) on its sides alone, against the exact one-dimensional solution */
    {
        r = run(e, "boundary_remove", "{\"name\": \"cool\"}");
        op_result_free(&r);
        r = run(e, "boundary_apply",
                "{\"name\": \"flux\", \"kind\": \"heat_flux\", \"selection\": \"sides\", \"source\": \"user\", \"heat_flux\": {\"table\": {\"along\": {\"axis\": "
                "\"x\", \"frame\": \"body\"}, \"at_mm\": [0, 40], \"values\": [-1000, -5000]}, \"unit\": \"W/m^2\"}}");
        CHECK(r.ok, "(i) a flux table on the sides: %s", err_msg(&r));
        op_result_free(&r);
        char job[64] = "";
        r = run(e, "analysis_run", "{\"analysis\": \"transient_thermal\", \"end_time\": 1e10, \"time_step\": 1e10, \"initial_temperature\": 20}");
        CHECK(r.ok, "(i) the flux fin is solved: %s", err_msg(&r));
        if (r.ok) snprintf(job, sizeof job, "%s", json_get_str(r.value, "job_id", ""));
        op_result_free(&r);
        JsonValue *st = job[0] ? wait_job_done(e, job) : NULL;
        const JsonValue *conds = json_get(json_get(st, "summary"), "conditions");
        double pf = json_get_num(named(conds, "name", "flux"), "mean_power_w", NAN), pb = json_get_num(named(conds, "name", "hot"), "mean_power_w", NAN);
        double q0 = -1000, b = -4000 / L, exact_power = P * L * (q0 + 0.5 * b * L); /* -1.92 W */
        CHECK(st && fabs(pf - exact_power) <= 1e-9 * fabs(exact_power) && fabs(pb + pf) <= 1e-6 * fabs(exact_power),
              "(i) the flux delivers %.15g W against the closed form %.15g W, and the base takes out %.15g W", pf, exact_power, pb);
        printf("  (i) flux power %.15g W (closed form %.15g W), the base %.15g W\n", pf, exact_power, pb);
        json_free(st);
        double worst = 0;
        for (int sidx = 1; sidx <= 5; sidx++) {
            double x = 0.008 * sidx, exact = Tb + P / (k * A) * (q0 * (L * x - x * x / 2) + b * (L * L * x - x * x * x / 3) / 2);
            double mean = job[0] ? section_mean(e, job, -20 + 8.0 * sidx) : NAN;
            worst = fmax(worst, isfinite(mean) ? fabs(mean - exact) : 1);
            printf("  (i) station %4.1f mm: section mean %.9f degC, exact %.9f degC\n", 1e3 * x, mean, exact);
        }
        CHECK(worst <= 1e-4, "(i) the flux fin's section means equal the exact solution within 1e-4 K (worst %.3g K)", worst);
        r = run(e, "boundary_remove", "{\"name\": \"flux\"}");
        op_result_free(&r);
        r = run(e, "boundary_apply",
                "{\"name\": \"cool\", \"kind\": \"convection\", \"selection\": \"sides\", \"source\": \"user\", \"convection\": {\"coefficient\": {\"table\": "
                "{\"along\": {\"axis\": \"x\", \"frame\": \"body\"}, \"at_mm\": [0, 20, 40], \"values\": [500, 150, 400]}, \"unit\": \"W/(m^2*K)\"}, "
                "\"ambient\": {\"table\": {\"along\": {\"axis\": \"x\", \"frame\": \"body\"}, \"at_mm\": [0, 40], \"values\": [20, 60]}, \"unit\": \"degC\"}}}");
        CHECK(r.ok, "the (d2) convection is applied again for what follows: %s", err_msg(&r));
        op_result_free(&r);
    }

    /* (k) the energy account of tabulated faces in a true transient */
    {
        char job[64] = "";
        r = run(e, "analysis_run", "{\"analysis\": \"transient_thermal\", \"end_time\": 10, \"time_step\": 1, \"theta\": 0.5, \"initial_temperature\": 20}");
        if (r.ok) snprintf(job, sizeof job, "%s", json_get_str(r.value, "job_id", ""));
        op_result_free(&r);
        JsonValue *st = job[0] ? wait_job_done(e, job) : NULL;
        double closure = json_get_num(json_get(json_get(st, "summary"), "energy"), "closure_error", NAN);
        CHECK(st && !strcmp(json_get_str(st, "state", ""), "succeeded") && closure <= 1e-6,
              "(k) a Crank-Nicolson transient with tabulated convection closes its energy balance (closure error %.3g)", closure);
        printf("  (k) Crank-Nicolson transient of the (d2) fin: energy closure error %.3g\n", closure);
        json_free(st);
    }

    /* (e) a build-frame table, a placement that moves the part under it, and the refusals */
    r = run(e, "boundary_apply",
            "{\"name\": \"cool_build\", \"kind\": \"heat_flux\", \"selection\": \"sides\", \"source\": \"user\", \"heat_flux\": {\"table\": {\"along\": {\"axis\": "
            "\"x\"}, \"at_mm\": [-20, 20], \"values\": [-1000, -2000]}, \"unit\": \"W/m^2\"}}");
    CHECK(r.ok, "a build-frame flux table that covers the sides: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "geometry_place", "{\"body\": \"fin\", \"position\": [100, 0]}");
    const JsonValue *moved = json_get(r.value, "tabulated_conditions_in_build_frame");
    CHECK(r.ok && json_len(moved) == 1 && !strcmp(json_str(json_at(moved, 0)) ? json_str(json_at(moved, 0)) : "", "cool_build"),
          "(e) the placement names the condition whose table stays in the build frame");
    op_result_free(&r);
    r = run(e, "mesh_generate", "{\"element_size\": 1}");
    op_result_free(&r);
    r = run(e, "setup_validate", "{\"analysis\": \"transient_thermal\", \"end_time\": 1e8, \"time_step\": 1e8}");
    CHECK(r.ok && !json_get_bool(r.value, "ready", true) && has_error_code(json_get(r.value, "errors"), "OUT_OF_RANGE", "outside its range"),
          "(e) setup_validate refuses the moved part outside the build-frame table: %s",
          json_get_str(json_at(json_get(r.value, "errors"), 0), "message", ""));
    CHECK(r.ok && !has_error_code(json_get(r.value, "errors"), "OUT_OF_RANGE", "'cool'"), "(e) the body-frame table followed the part");
    op_result_free(&r);
    r = run(e, "analysis_run", "{\"analysis\": \"transient_thermal\", \"end_time\": 1e8, \"time_step\": 1e8}");
    char *dump = r.error ? json_dump(r.error, 0, NULL, NULL) : NULL;
    CHECK(!r.ok && dump && strstr(dump, "OUT_OF_RANGE") && strstr(dump, "outside its range"), "(e) analysis_run refuses it: %s", err_msg(&r));
    free(dump);
    op_result_free(&r);
    r = run(e, "boundary_list", "{}");
    {
        const JsonValue *cb = named(json_get(r.value, "boundary_conditions"), "name", "cool_build"), *cool = named(json_get(r.value, "boundary_conditions"), "name", "cool");
        CHECK(r.ok && json_get_str(json_get(json_get(cb, "tabulated"), "stl_closed_form"), "refused", NULL) &&
                  isfinite(json_get_num(json_get(json_get(cool, "tabulated"), "stl_closed_form"), "integral_h_dA_w_per_k", NAN)),
              "boundary_list says the build-frame table no longer covers its selection, and keeps the body-frame one's closed form");
    }
    op_result_free(&r);

    /* (g) the tables survive save and open */
    r = run(e, "boundary_remove", "{\"name\": \"cool_build\"}");
    op_result_free(&r);
    r = run(e, "boundary_list", "{}");
    double before = json_get_num(json_get(json_get(named(json_get(r.value, "boundary_conditions"), "name", "cool"), "tabulated"), "stl_closed_form"),
                                 "integral_h_ambient_dA_w", NAN);
    op_result_free(&r);
    r = run(e, "project_save", "{}");
    char pdir[1300];
    engine_lock(e);
    snprintf(pdir, sizeof pdir, "%s", engine_project_locked(e)->dir);
    engine_unlock(e);
    op_result_free(&r);
    snprintf(json, sizeof json, "{\"path\": \"%s\"}", pdir);
    r = run(e, "project_open", json);
    CHECK(r.ok, "reopen the fin: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "boundary_list", "{}");
    double after = json_get_num(json_get(json_get(named(json_get(r.value, "boundary_conditions"), "name", "cool"), "tabulated"), "stl_closed_form"),
                                "integral_h_ambient_dA_w", NAN);
    CHECK(r.ok && isfinite(before) && after == before, "(g) a tabulated condition reopens with the same closed form (%.15g, %.15g W)", before, after);
    op_result_free(&r);

    /* (f) a pressure rising along x on the top of a block, on voxels and on TET10 */
    char blk[1300];
    snprintf(blk, sizeof blk, "%s/block.stl", base);
    mesh_init(&m);
    add_box(&m, 0, 0, 0, 20, 10, 5);
    CHECK(mesh_save_stl(blk, &m, err, sizeof err), "the block is written");
    mesh_free(&m);
    r = run(e, "project_create", "{\"name\": \"pressure\"}");
    op_result_free(&r);
    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"block\"}", blk);
    r = run(e, "geometry_import", json);
    CHECK(r.ok, "the block imports: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "material_define",
            "{\"material\": {\"id\": \"blk\", \"name\": \"block test material\", \"family\": \"metal\", \"status\": \"user_supplied\", \"provenance\": \"opstest\", "
            "\"youngs_modulus_pa\": {\"value\": 70e9}, \"poisson_ratio\": {\"value\": 0.33}}}");
    op_result_free(&r);
    r = run(e, "material_assign", "{\"body\": \"block\", \"material\": \"blk\", \"source\": \"user\"}");
    op_result_free(&r);
    r = run(e, "selection_create", "{\"name\": \"top\", \"query\": {\"plane\": {\"axis\": \"z\", \"at\": \"max\"}}, \"mode\": \"triangle\"}");
    op_result_free(&r);
    r = run(e, "selection_create", "{\"name\": \"bottom\", \"query\": {\"plane\": {\"axis\": \"z\", \"at\": \"min\"}}, \"mode\": \"triangle\"}");
    op_result_free(&r);
    r = run(e, "boundary_apply", "{\"name\": \"held\", \"kind\": \"fixed\", \"selection\": \"bottom\", \"source\": \"user\"}");
    op_result_free(&r);
    r = run(e, "boundary_apply",
            "{\"name\": \"p\", \"kind\": \"pressure\", \"selection\": \"top\", \"source\": \"user\", \"pressure\": {\"table\": {\"along\": {\"axis\": \"x\"}, \"at_mm\": "
            "[-10, 10], \"values\": [1, 3]}, \"unit\": \"MPa\"}}");
    {
        const JsonValue *cf = json_get(json_get(json_get(r.value, "boundary_condition"), "tabulated"), "stl_closed_form");
        const JsonValue *F = json_get(cf, "resultant_n"), *M = json_get(cf, "moment_about_origin_n_m");
        double ef = fabs(num_at(F, 0)) + fabs(num_at(F, 1)) + fabs(num_at(F, 2) + 400), em = fabs(num_at(M, 0)) + fabs(num_at(M, 1) - 2.0 / 3) + fabs(num_at(M, 2));
        CHECK(r.ok && ef <= 1e-12 * 400 && em <= 1e-12 * 400 * 0.01,
              "(f) the closed form of the pressure on the STL: (%.15g, %.15g, %.15g) N against (0, 0, -400), moment (%.15g, %.15g, %.15g) N m against (0, 2/3, 0): %s",
              num_at(F, 0), num_at(F, 1), num_at(F, 2), num_at(M, 0), num_at(M, 1), num_at(M, 2), err_msg(&r));
    }
    op_result_free(&r);
    for (int mesh = 0; mesh < 2; mesh++) {
        r = run(e, "mesh_generate", mesh ? "{\"method\": \"tet\", \"surface_size\": 2.5}" : "{\"element_size\": 1}");
        CHECK(r.ok, "(f) %s mesh of the block: %s", mesh ? "TET10" : "voxel", err_msg(&r));
        op_result_free(&r);
        r = run(e, "setup_validate", "{}");
        const JsonValue *bc = model_condition(&r, "boundary_conditions", "p"), *tb = json_get(bc, "tabulated");
        const JsonValue *Fs = json_get(tb, "resultant_stl_closed_form_n"), *Fa = json_get(tb, "resultant_applied_n"), *Ms = json_get(tb, "moment_stl_closed_form_n_m"),
                        *Ma = json_get(tb, "moment_applied_n_m");
        double df = 0, dm = 0, fn = 0, mn = 0;
        for (int q = 0; q < 3; q++) {
            df += fabs(num_at(Fa, q) - num_at(Fs, q)), fn += fabs(num_at(Fs, q));
            dm += fabs(num_at(Ma, q) - num_at(Ms, q)), mn += fabs(num_at(Ms, q));
        }
        double tol = mesh ? 1e-6 : 1e-9;
        CHECK(r.ok && json_get_bool(r.value, "ready", false) && fn > 0 && df <= tol * fn && dm <= tol * mn,
              "(f) %s: the applied resultant (%.12g N) and moment (%.12g N m) equal the closed form within %.0e (%.2e, %.2e relative)", mesh ? "TET10" : "voxel",
              num_at(Fa, 2), num_at(Ma, 1), tol, fn > 0 ? df / fn : -1, mn > 0 ? dm / mn : -1);
        printf("  (f) %s: resultant applied %.15g N (closed form %.15g), moment %.15g N m (%.15g)\n", mesh ? "TET10" : "voxel", num_at(Fa, 2), num_at(Fs, 2), num_at(Ma, 1),
               num_at(Ms, 1));
        op_result_free(&r);
    }

    /* (h) the staircase of a curved side, and the true position of its quadrature points */
    char cyl[1300];
    snprintf(cyl, sizeof cyl, "%s/cylinder.stl", base);
    mesh_init(&m);
    for (int i = 0; i < 64; i++) { /* radius 5.6 mm, 4 mm tall, a vertex on the x axis */
        double a0 = 2 * M_PI * i / 64, a1 = 2 * M_PI * (i + 1) / 64;
        vec3 b0 = v3((float)(5.6 * cos(a0)), (float)(5.6 * sin(a0)), 0), b1 = v3((float)(5.6 * cos(a1)), (float)(5.6 * sin(a1)), 0);
        vec3 t0 = v3(b0.x, b0.y, 4), t1 = v3(b1.x, b1.y, 4);
        mesh_add_quad(&m, b0, b1, t1, t0);
        mesh_add_tri(&m, v3(0, 0, 4), t0, t1);
        mesh_add_tri(&m, v3(0, 0, 0), b1, b0);
    }
    CHECK(mesh_save_stl(cyl, &m, err, sizeof err), "(h) the cylinder is written");
    mesh_free(&m);
    r = run(e, "project_create", "{\"name\": \"curved\"}");
    op_result_free(&r);
    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"cylinder\"}", cyl);
    r = run(e, "geometry_import", json);
    CHECK(r.ok && json_get_bool(json_get(r.value, "body"), "closed_solid", false), "(h) the cylinder imports as a closed solid: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "material_define",
            "{\"material\": {\"id\": \"curv\", \"name\": \"cylinder test material\", \"family\": \"metal\", \"status\": \"user_supplied\", \"provenance\": "
            "\"opstest\", \"density_kg_m3\": {\"value\": 2700}, \"conductivity_w_per_mk\": {\"value\": 200}, \"specific_heat_j_per_kgk\": {\"value\": 900}}}");
    op_result_free(&r);
    r = run(e, "material_assign", "{\"body\": \"cylinder\", \"material\": \"curv\", \"source\": \"user\"}");
    op_result_free(&r);
    r = run(e, "selection_create", "{\"name\": \"incline\", \"query\": {\"not\": {\"any\": [{\"facing\": {\"direction\": \"up\", \"max_angle_deg\": 1}}, "
                                   "{\"facing\": {\"direction\": \"down\", \"max_angle_deg\": 1}}]}}, \"mode\": \"triangle\"}");
    double sx0 = num_at(json_get(json_get(json_get(r.value, "selection"), "bounds_mm"), "min"), 0),
           sx1 = num_at(json_get(json_get(json_get(r.value, "selection"), "bounds_mm"), "max"), 0);
    CHECK(r.ok && json_get_int(json_get(r.value, "selection"), "triangles", 0) == 128, "(h) the lateral surface, x from %.6g to %.6g mm: %s", sx0, sx1,
          err_msg(&r));
    op_result_free(&r);
    r = run(e, "selection_create", "{\"name\": \"floor\", \"query\": {\"plane\": {\"axis\": \"z\", \"at\": \"min\"}}, \"mode\": \"triangle\"}");
    op_result_free(&r);
    r = run(e, "boundary_apply", "{\"name\": \"cold\", \"kind\": \"temperature\", \"selection\": \"floor\", \"temperature\": 20, \"source\": \"user\"}");
    op_result_free(&r);
    r = run(e, "mesh_generate", "{\"element_size\": 1}");
    CHECK(r.ok, "(h) 1 mm voxels of the cylinder: %s", err_msg(&r));
    op_result_free(&r);
    for (int shorter = 0; shorter < 2; shorter++) {
        snprintf(json, sizeof json,
                 "{\"name\": \"q\", \"kind\": \"heat_flux\", \"selection\": \"incline\", \"source\": \"user\", \"replace\": true, \"heat_flux\": {\"table\": "
                 "{\"along\": {\"axis\": \"x\"}, \"at_mm\": [%.17g, %.17g], \"values\": [1000, 2000]}, \"unit\": \"W/m^2\"}}",
                 sx0, sx1 - (shorter ? 1.0 : 0.0));
        r = run(e, "boundary_apply", json);
        if (shorter) {
            CHECK(!r.ok && !strcmp(err_code(&r), "OUT_OF_RANGE"), "(h) the table shortened by 1 mm is refused: %s", err_code(&r));
            op_result_free(&r);
            break;
        }
        CHECK(r.ok, "(h) a table that exactly covers the lateral surface: %s", err_msg(&r));
        op_result_free(&r);
        /* the staircase's own quadrature points (the solver's 2 x 2 rule), counted outside the table's x range */
        int outside = 0, nf = 0;
        engine_lock(e);
        Project *p = engine_project_locked(e);
        const Selection *sel = project_selection(p, "incline");
        const HexMesh *hm = &p->mesh.hm;
        nf = sel ? selection_mesh_faces(p, sel, NULL, 0, NULL) : 0;
        int *faces = nf > 0 ? malloc((size_t)nf * sizeof(int)) : NULL;
        if (faces) selection_mesh_faces(p, sel, faces, nf, NULL);
        static const double S[4][2] = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
        for (int i = 0; faces && i < nf; i++) {
            int el = hm->face_elem[faces[i]], lf = hm->face_local[faces[i]];
            for (int g = 0; g < 4; g++) {
                double sv = (g / 2 ? 1 : -1) / sqrt(3.0), tv = (g % 2 ? 1 : -1) / sqrt(3.0), x = 0;
                for (int q = 0; q < 4; q++)
                    x += 0.25 * (1 + S[q][0] * sv) * (1 + S[q][1] * tv) * hm->xyz[3 * (size_t)hm->conn[8 * (size_t)el + HEX8_FACE_NODES[lf][q]]];
                outside += 1e3 * x < sx0 - 1e-6 || 1e3 * x > sx1 + 1e-6;
            }
        }
        free(faces);
        engine_unlock(e);
        r = run(e, "setup_validate", "{\"analysis\": \"transient_thermal\", \"end_time\": 1, \"time_step\": 1}");
        CHECK(outside > 0 && r.ok && json_get_bool(r.value, "ready", false),
              "(h) %d quadrature points of the %d staircase faces lie outside the table's x range, yet the case is accepted (their true positions are on the "
              "side): %s",
              outside, nf, json_get_str(json_at(json_get(r.value, "errors"), 0), "message", ""));
        printf("  (h) %d of %d staircase quadrature points lie outside the table's x range; evaluated at their true positions, the case is ready\n", outside,
               4 * nf);
        op_result_free(&r);
    }
    engine_destroy(e);
}

int main(void) {
    char base[1024], ws[1200], box_bin[1300], box_ascii[1300], garbage[1300], cmd[2600];
    const char *tmpdir = getenv("TMPDIR");
    snprintf(base, sizeof base, "%s/nv_opstest_%ld", tmpdir ? tmpdir : "/tmp", (long)getpid());
    snprintf(ws, sizeof ws, "%s/workspace", base);
    snprintf(box_bin, sizeof box_bin, "%s/box.stl", base);
    snprintf(box_ascii, sizeof box_ascii, "%s/box_ascii.stl", base);
    snprintf(garbage, sizeof garbage, "%s/garbage.stl", base);
    snprintf(cmd, sizeof cmd, "mkdir -p '%s'", base);
    if (system(cmd) != 0) return 2;

    /* test geometry: a 20 x 10 x 5 mm box, binary and ASCII */
    Mesh m;
    mesh_init(&m);
    add_box(&m, 0, 0, 0, 20, 10, 5);
    char err[512];
    if (!mesh_save_stl(box_bin, &m, err, sizeof err)) return 2;
    FILE *f = fopen(box_ascii, "w");
    fprintf(f, "solid box_in_mm\n");
    for (uint32_t t = 0; t < m.tri_count; t++) {
        fprintf(f, " facet normal 0 0 0\n  outer loop\n");
        for (int k = 0; k < 3; k++) fprintf(f, "   vertex %g %g %g\n", m.pos[3 * t + k].x, m.pos[3 * t + k].y, m.pos[3 * t + k].z);
        fprintf(f, "  endloop\n endfacet\n");
    }
    fprintf(f, "endsolid box_in_mm\n");
    fclose(f);
    f = fopen(garbage, "w");
    fprintf(f, "this is not an STL file at all\n");
    fclose(f);
    mesh_free(&m);

    EngineConfig cfg;
    engine_config_default(&cfg);
    CHECK(engine_config_set_workspace(&cfg, ws, err, sizeof err), "workspace: %s", err);
    CHECK(engine_config_add_root(&cfg, false, base, err, sizeof err), "read root");
    Engine *e = engine_create(&cfg, err, sizeof err);
    CHECK(e != NULL, "engine_create: %s", err);
    if (!e) return 1;

    printf("== registry and capabilities\n");
    CHECK(ops_count() >= 8, "operations registered: %d", ops_count());
    for (int i = 0; i < ops_count(); i++) {
        JsonValue *s = ops_input_schema(ops_at(i));
        char *text = json_dump(s, 0, NULL, NULL);
        CHECK(text && !strstr(text, "$ref"), "%s schema is self-contained", ops_at(i)->name);
        CHECK(text && strstr(text, "\"type\":\"object\""), "%s schema is an object schema", ops_at(i)->name);
        free(text);
        json_free(s);
    }
    OpResult r = run(e, "capabilities_get", "{}");
    CHECK(r.ok && json_len(json_get(r.value, "operations")) == (size_t)ops_count(), "capabilities lists operations");
    CHECK(r.ok && json_len(json_get(r.value, "model_limitations")) > 0, "capabilities states model limitations");
    op_result_free(&r);
    r = run(e, "capabilities_get", "{\"verbose\": true}");
    CHECK(!r.ok && !strcmp(err_code(&r), "INVALID_PARAMS") && strstr(err_msg(&r), "unknown property"), "extra parameter rejected: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "geometry_imprt", "{}");
    CHECK(!r.ok && !strcmp(err_code(&r), "UNKNOWN_OPERATION") && strstr(json_get_str(r.error, "hint", ""), "geometry_import"), "unknown op with suggestion");
    op_result_free(&r);
    {
        /* K3a (docs/mcp-clients.md, "Compact schemas"): ops_validate gives the message ops_invoke answers, byte for byte,
         * also for a refusal longer than the 1 023 characters an answer's message is cut at: eight unknown keys of 151
         * characters make a report of about 2 600 characters */
        char longreq[2048] = "{", key[151];
        memset(key, 'k', 150);
        key[150] = 0;
        size_t n = 1;
        for (int i = 0; i < 8; i++) n += (size_t)snprintf(longreq + n, sizeof longreq - n, "%s\"%c%s\": 1", i ? ", " : "", 'a' + i, key);
        snprintf(longreq + n, sizeof longreq - n, "}");
        const char *cases[][2] = {{"capabilities_get", "{\"verbose\": true}"}, {"capabilities_get", longreq}, {"geometry_imprt", "{}"},
                                  {"capabilities_get", "[1]"}, {"capabilities_get", NULL}};
        for (size_t c = 0; c < sizeof cases / sizeof cases[0]; c++) {
            const char *op = cases[c][0], *json = cases[c][1];
            OpResult rr = run(e, op, json);
            JsonError jerr;
            JsonValue *p = json ? json_parse(json, strlen(json), NULL, &jerr) : NULL;
            char vmsg[4096];
            bool vok = ops_validate(op, p, vmsg, sizeof vmsg);
            json_free(p);
            if (!json) CHECK(rr.ok && vok && !vmsg[0], "K3a: ops_validate accepts what ops_invoke runs (%s without parameters)", op);
            else
                CHECK(!rr.ok && !vok && !strcmp(err_msg(&rr), vmsg), "K3a: ops_validate refuses %s %.40s with ops_invoke's message (%zu and %zu characters)",
                      op, json, strlen(err_msg(&rr)), strlen(vmsg));
            if (json == longreq) CHECK(strlen(vmsg) == 1023, "K3a: the long refusal is cut at 1 023 characters in both (%zu)", strlen(vmsg));
            op_result_free(&rr);
        }
    }

    printf("== the material library at a glance\n");
    r = run(e, "material_list", "{}");
    {
        const JsonValue *mats = json_get(r.value, "materials"), *cnt = json_get(r.value, "counts");
        size_t n = json_len(mats);
        bool shaped = n > 0;
        const JsonValue *pla = NULL, *cocr = NULL, *ss316 = NULL;
        for (size_t i = 0; i < n; i++) {
            const JsonValue *m = json_at(mats, i);
            const char *id = json_get_str(m, "id", "");
            shaped &= id[0] && json_get_str(m, "status", "")[0] && json_get_str(m, "group", "")[0] &&
                      json_get(m, "properties") && json_get(json_get(m, "lacks"), "stress") && json_get(json_get(m, "lacks"), "heat") &&
                      json_get_str(m, "source_line", "")[0];
            if (!strcmp(id, "pla_fff")) pla = m;
            if (!strcmp(id, "cocr_f75_lpbf")) cocr = m;
            if (!strcmp(id, "ss316l_lpbf")) ss316 = m;
        }
        CHECK(r.ok && shaped && json_get_int(cnt, "materials", -1) == (long long)n &&
                  json_get_int(cnt, "with_a_source_on_every_value", 0) + json_get_int(cnt, "demonstration", 0) <= (long long)n,
              "material_list: %zu records, each with status, group, properties, lacks and a source line; counts agree", n);
        CHECK(pla && !strcmp(json_get_str(pla, "group", ""), "plastic filament (FFF)") && json_len(json_get(json_get(pla, "lacks"), "stress")) == 0 &&
                  json_len(json_get(json_get(pla, "lacks"), "heat")) == 0,
              "the sourced PLA is in the filament group and lacks nothing for a stress or a heat analysis");
        bool cocr_nu = false;
        const JsonValue *cs = cocr ? json_get(json_get(cocr, "lacks"), "stress") : NULL;
        for (size_t i = 0; i < json_len(cs); i++) cocr_nu |= !strcmp(json_str(json_at(cs, i)) ? json_str(json_at(cs, i)) : "", "Poisson's ratio");
        CHECK(cocr_nu && ss316 && json_len(json_get(json_get(ss316, "lacks"), "stress")) == 0,
              "a record without Poisson's ratio says so (CoCr F75); 316L, which has one now, lacks nothing for stress");
    }
    op_result_free(&r);
    r = run(e, "material_list", "{\"process\": \"fff\"}");
    {
        const JsonValue *mats = json_get(r.value, "materials");
        bool all = r.ok && json_len(mats) > 0;
        for (size_t i = 0; i < json_len(mats); i++) {
            const JsonValue *pr = json_get(json_at(mats, i), "processes");
            bool fff = false;
            for (size_t k = 0; k < json_len(pr); k++) fff |= json_str(json_at(pr, k)) && !strcmp(json_str(json_at(pr, k)), "fff");
            all &= fff;
        }
        CHECK(all, "material_list filtered to fff lists only records for that process (%zu, the build plate included)", json_len(mats));
    }
    op_result_free(&r);
    r = run(e, "material_list", "{\"process\": \"casting\"}");
    CHECK(!r.ok && !strcmp(err_code(&r), "INVALID_PARAMS"), "material_list refuses an unknown process");
    op_result_free(&r);

    printf("== project lifecycle\n");
    char json[4096];
    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\"}", box_bin);
    r = run(e, "geometry_import", json);
    CHECK(!r.ok && !strcmp(err_code(&r), "NO_PROJECT"), "import without project: %s", err_code(&r));
    op_result_free(&r);
    r = run(e, "project_create", "{\"name\": \"bad name!\"}");
    CHECK(!r.ok && !strcmp(err_code(&r), "INVALID_PARAMS"), "invalid project name");
    op_result_free(&r);
    r = run(e, "project_create", "{\"name\": \"x\", \"directory\": \"/usr/nv_forbidden_test\"}");
    CHECK(!r.ok && !strcmp(err_code(&r), "PERMISSION_DENIED"), "directory outside write roots: %s %s", err_code(&r), err_msg(&r));
    op_result_free(&r);
    r = run(e, "project_create", "{\"name\": \"demo\", \"description\": \"ops test\"}");
    CHECK(r.ok, "project_create: %s", err_msg(&r));
    const char *pfile = r.ok ? json_get_str(r.value, "project_file", "") : "";
    CHECK(access(pfile, F_OK) == 0, "project.json written at %s", pfile);
    char project_dir[1300];
    snprintf(project_dir, sizeof project_dir, "%s", r.ok ? json_get_str(json_get(r.value, "project"), "directory", "") : "");
    op_result_free(&r);
    r = run(e, "project_create", "{\"name\": \"demo\"}");
    CHECK(!r.ok && !strcmp(err_code(&r), "ALREADY_EXISTS"), "second create refuses to overwrite: %s", err_code(&r));
    op_result_free(&r);

    printf("== geometry import\n");
    r = run(e, "geometry_import", "{\"path\": \"x.stl\"}");
    CHECK(!r.ok && strstr(err_msg(&r), "units"), "units are required: %s", err_msg(&r));
    op_result_free(&r);
    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"milimeter\"}", box_bin);
    r = run(e, "geometry_import", json);
    CHECK(!r.ok && strstr(err_msg(&r), "must be one of"), "unit enum: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "geometry_import", "{\"path\": \"/etc/hosts\", \"units\": \"mm\"}");
    CHECK(!r.ok && !strcmp(err_code(&r), "PERMISSION_DENIED"), "read outside roots: %s %s", err_code(&r), err_msg(&r));
    op_result_free(&r);
    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\"}", garbage);
    r = run(e, "geometry_import", json);
    CHECK(!r.ok && !strcmp(err_code(&r), "GEOMETRY_INVALID"), "garbage file: %s %s", err_code(&r), err_msg(&r));
    op_result_free(&r);

    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"idempotency_key\": \"import-1\"}", box_bin);
    r = run(e, "geometry_import", json);
    CHECK(r.ok, "import binary box: %s", err_msg(&r));
    uint64_t rev_after_import = r.revision;
    const JsonValue *body = json_get(r.value, "body");
    CHECK(!strcmp(json_get_str(body, "name", ""), "box") && json_get_bool(body, "closed_solid", false), "body 'box' is a closed solid");
    CHECK(fabs(json_get_num(body, "volume_mm3", 0) - 1000) < 1e-6, "volume 1000 mm^3 (got %g)", json_get_num(body, "volume_mm3", 0));
    const JsonValue *size = json_get(body, "size_mm");
    CHECK(fabs(num_at(size, 0) - 20) < 1e-9 && fabs(num_at(size, 1) - 10) < 1e-9 && fabs(num_at(size, 2) - 5) < 1e-9, "size 20x10x5 mm");
    const JsonValue *bmin = json_get(json_get(body, "bounds_mm"), "min");
    CHECK(fabs(num_at(bmin, 2)) < 1e-12 && fabs(num_at(bmin, 0) + 10) < 1e-9, "placed on the plate, centred");
    CHECK(json_get_bool(json_get(r.value, "units_check"), "plausible", false), "20 mm part is plausible");
    CHECK(json_len(json_get(r.value, "assumptions")) == 1, "default up axis recorded as an assumption");
    op_result_free(&r);

    r = run(e, "geometry_import", json);
    CHECK(r.ok && r.replayed && r.revision == rev_after_import, "retry with the same idempotency key replays (revision %llu)", (unsigned long long)r.revision);
    op_result_free(&r);
    /* geometry_pick: the ray the native 3D view casts under the cursor, answered as a surface patch */
    r = run(e, "geometry_pick", "{\"origin_mm\": [0, 0, 50], \"direction\": [0, 0, -1]}");
    {
        const JsonValue *pi = json_get(r.value, "patch_info");
        CHECK(r.ok && json_get_bool(r.value, "hit", false) && !strcmp(json_get_str(r.value, "body", ""), "box"),
              "a ray from above hits the box: %s", err_msg(&r));
        CHECK(r.ok && fabs(num_at(json_get(r.value, "point_mm"), 2) - 5) < 1e-9, "it hits the top face at z = 5 mm");
        CHECK(pi && !strcmp(json_get_str(pi, "type", ""), "planar") && !strcmp(json_get_str(pi, "facing", ""), "up"),
              "the patch is the planar top face");
        CHECK(pi && fabs(json_get_num(pi, "area_mm2", 0) - 200) < 1e-6, "its area is 20 x 10 mm (got %g)",
              pi ? json_get_num(pi, "area_mm2", 0) : 0);
        CHECK(pi && fabs(num_at(json_get(pi, "normal"), 2) - 1) < 1e-9, "its outward normal points up");
    }
    op_result_free(&r);
    r = run(e, "geometry_pick", "{\"origin_mm\": [500, 0, 50], \"direction\": [0, 0, -1]}");
    CHECK(r.ok && !json_get_bool(r.value, "hit", true) && json_get_str(r.value, "message", NULL),
          "a ray beside the part reports no hit and says so");
    op_result_free(&r);
    r = run(e, "geometry_pick", "{\"origin_mm\": [0, 0, 50], \"direction\": [0, 0, 0]}");
    CHECK(!r.ok && !strcmp(err_code(&r), "INVALID_PARAMS"), "a zero direction is refused: %s", err_code(&r));
    op_result_free(&r);
    r = run(e, "geometry_pick", "{\"direction\": [0, 0, -1]}");
    CHECK(!r.ok, "the origin is required: %s", err_code(&r));
    op_result_free(&r);

    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"in\", \"idempotency_key\": \"import-1\"}", box_bin);
    r = run(e, "geometry_import", json);
    CHECK(!r.ok && !strcmp(err_code(&r), "IDEMPOTENCY_KEY_REUSED"), "key reuse with different params: %s", err_code(&r));
    op_result_free(&r);
    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\"}", box_bin);
    r = run(e, "geometry_import", json);
    CHECK(!r.ok && !strcmp(err_code(&r), "ALREADY_EXISTS"), "duplicate body name: %s", err_code(&r));
    op_result_free(&r);

    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"um\", \"units_source\": \"inferred\", \"name\": \"tiny\"}", box_ascii);
    r = run(e, "geometry_import", json);
    CHECK(r.ok, "ascii import: %s", err_msg(&r));
    const JsonValue *uc = json_get(r.value, "units_check");
    CHECK(!json_get_bool(uc, "plausible", true) && strstr(json_get_str(uc, "assessment", ""), "implausible"), "micrometre box flagged: %s",
          json_get_str(uc, "assessment", ""));
    CHECK(json_len(json_get(r.value, "warnings")) == 1, "missing units_note warned");
    CHECK(!strcmp(json_get_str(json_get(json_get(r.value, "body"), "source"), "format", ""), "ascii"), "ascii detected");
    op_result_free(&r);

    printf("== placement, units and revisions\n");
    r = run(e, "geometry_place", "{\"body\": \"box\", \"up_axis\": \"+Y\", \"rotate_z\": 90, \"position\": [\"0.5 in\", 3], \"expected_revision\": 1}");
    CHECK(!r.ok && !strcmp(err_code(&r), "REVISION_CONFLICT") && json_len(json_get(json_get(r.error, "details"), "changes_since")) > 0,
          "stale expected_revision rejected with the change list: %s", err_code(&r));
    op_result_free(&r);
    r = run(e, "project_inspect", "{\"sections\": [\"summary\"]}");
    uint64_t cur = r.revision;
    op_result_free(&r);
    snprintf(json, sizeof json, "{\"body\": \"box\", \"up_axis\": \"+Y\", \"rotate_z\": 90, \"position\": [\"0.5 in\", 3], \"expected_revision\": %llu}",
             (unsigned long long)cur);
    r = run(e, "geometry_place", json);
    CHECK(r.ok && r.revision == cur + 1, "placement with current revision: %s", err_msg(&r));
    body = json_get(r.value, "body");
    size = json_get(body, "size_mm");
    /* file Y up: build extents x=20, y=5, z=10; then 90 deg about Z swaps x and y */
    CHECK(fabs(num_at(size, 0) - 5) < 1e-9 && fabs(num_at(size, 1) - 20) < 1e-9 && fabs(num_at(size, 2) - 10) < 1e-9, "size after placement %g %g %g",
          num_at(size, 0), num_at(size, 1), num_at(size, 2));
    bmin = json_get(json_get(body, "bounds_mm"), "min");
    CHECK(fabs(num_at(bmin, 0) - (12.7 - 2.5)) < 1e-9 && fabs(num_at(bmin, 1) - (3 - 10)) < 1e-9 && fabs(num_at(bmin, 2)) < 1e-12,
          "position [0.5 in, 3 mm] applied: min %g %g %g", num_at(bmin, 0), num_at(bmin, 1), num_at(bmin, 2));
    op_result_free(&r);
    r = run(e, "geometry_place", "{\"body\": \"box\", \"z_offset\": -1}");
    CHECK(!r.ok && !strcmp(err_code(&r), "OUT_OF_RANGE"), "negative z_offset: %s", err_code(&r));
    op_result_free(&r);
    r = run(e, "geometry_place", "{\"body\": \"box\", \"z_offset\": \"3 kg\"}");
    CHECK(!r.ok && !strcmp(err_code(&r), "INVALID_PARAMS") && strstr(err_msg(&r), "length"), "wrong dimension: %s", err_msg(&r));
    op_result_free(&r);
    r = run(e, "geometry_place", "{\"body\": \"nope\"}");
    CHECK(!r.ok && !strcmp(err_code(&r), "NOT_FOUND"), "unknown body: %s", err_code(&r));
    op_result_free(&r);

    printf("== diagnostics\n");
    r = run(e, "geometry_diagnostics", "{\"body\": \"box\"}");
    const JsonValue *checks = json_get(json_get(r.value, "diagnostics"), "checks");
    CHECK(r.ok && json_get_int(checks, "self_intersecting_face_pairs", -1) == 0, "no self-intersections");
    CHECK(fabs(json_get_num(json_get(checks, "wall_thickness"), "min_mm", 0) - 5) < 1e-6, "min wall 5 mm (got %g)", json_get_num(json_get(checks, "wall_thickness"), "min_mm", 0));
    op_result_free(&r);

    /* Criterion declared 2026-10-03 before the first run: this measured 5 mm wall with hxy=4 mm and hz=0.5 mm
     * gets a conservative largest-spacing warning despite its fine z layers; a uniform 0.5 mm mesh does not.
     * Both API responses explicitly identify the boundary-distance mean as weighted by face area. */
    printf("== anisotropic printing-mesh diagnostics\n");
    for (int fine = 0; fine < 2; fine++) {
        r = run(e, "mesh_generate", fine ? "{\"element_size\":\"0.5 mm\"}" :
                                          "{\"element_size\":\"4 mm\",\"element_size_z\":\"0.5 mm\"}");
        CHECK(r.ok, "printing mesh diagnostic operation: %s", err_msg(&r));
        if (r.ok) {
            bool warned = false;
            const JsonValue *warnings = json_get(r.value, "warnings");
            for (size_t i = 0; i < json_len(warnings); i++) {
                const JsonValue *w = json_at(warnings, i);
                if (w && w->type == JSON_STRING && strstr(w->u.string.ptr, "walls of 'box'") &&
                    strstr(w->u.string.ptr, "largest element spacing")) warned = true;
            }
            CHECK(warned == !fine, "5 mm walls with %s XY spacing %s conservative warning", fine ? "0.5 mm" : "4 mm", warned ? "carry" : "omit");
            const JsonValue *boundary = json_get(json_get(r.value, "mesh"), "boundary");
            CHECK(!strcmp(json_get_str(boundary, "mean_distance_weighting", ""), "boundary-face area"),
                  "mesh API labels area-weighted boundary distance");
        }
        op_result_free(&r);
    }

    printf("== save, reopen, tamper\n");
    r = run(e, "project_save", "{}");
    CHECK(r.ok, "save: %s", err_msg(&r));
    op_result_free(&r);
    snprintf(json, sizeof json, "{\"path\": \"%s\"}", project_dir);
    r = run(e, "project_open", json);
    CHECK(r.ok && json_len(json_get(r.value, "bodies")) == 2, "reopen: %s", err_msg(&r));
    const JsonValue *bodies = json_get(r.value, "bodies");
    const JsonValue *b0 = json_at(bodies, 0);
    size = json_get(b0, "size_mm");
    CHECK(fabs(num_at(size, 0) - 5) < 1e-9 && fabs(num_at(size, 1) - 20) < 1e-9, "placement restored");
    CHECK(json_len(json_get(r.value, "assumptions")) == 2, "assumptions restored (%zu)", json_len(json_get(r.value, "assumptions")));
    op_result_free(&r);
    snprintf(cmd, sizeof cmd, "for f in '%s'/inputs/box-*.stl; do printf 'x' >> \"$f\"; done", project_dir);
    CHECK(system(cmd) == 0, "tamper");
    r = run(e, "project_open", json);
    CHECK(!r.ok && strstr(err_msg(&r), "SHA-256"), "tampered input detected: %s", err_msg(&r));
    op_result_free(&r);

    printf("== repairing a surface\n");
    /* geometry_repair: a box with a stray sheet inside it and one facet missing, made into something the mesher can
     * trust, with every change counted */
    {
        char rws[1300];
        snprintf(rws, sizeof rws, "%s/repairws", base);
        EngineConfig rcfg;
        engine_config_default(&rcfg);
        CHECK(engine_config_set_workspace(&rcfg, rws, err, sizeof err), "repair workspace: %s", err);
        CHECK(engine_config_add_root(&rcfg, false, base, err, sizeof err), "repair read root");
        Engine *re = engine_create(&rcfg, err, sizeof err);
        CHECK(re != NULL, "engine for the repair: %s", err);
        if (!re) return 1;
        r = run(re, "project_create", "{\"name\": \"repair\"}");
        CHECK(r.ok, "a project for the repair: %s", err_msg(&r));
        op_result_free(&r);
        char broken[1300];
        snprintf(broken, sizeof broken, "%s/broken.stl", base);
        Mesh full, bm;
        mesh_init(&full);
        mesh_init(&bm);
        add_box(&full, 0, 0, 0, 20, 10, 5);
        for (uint32_t t = 0; t + 1 < full.tri_count; t++) /* every facet but the last: a triangular hole */
            mesh_add_tri(&bm, full.pos[3 * t], full.pos[3 * t + 1], full.pos[3 * t + 2]);
        mesh_add_tri(&bm, v3(2, 2, 2), v3(8, 2, 2), v3(8, 8, 2)); /* a sheet of zero thickness inside the box */
        mesh_add_tri(&bm, v3(2, 2, 2), v3(8, 8, 2), v3(2, 8, 2));
        mesh_free(&full);
        if (!mesh_save_stl(broken, &bm, err, sizeof err)) {
            printf("  cannot write %s: %s\n", broken, err);
            return 2;
        }
        mesh_free(&bm);
        snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"broken\"}", broken);
        r = run(re, "geometry_import", json);
        CHECK(r.ok, "a box with a hole and a sheet inside imports: %s", err_msg(&r));
        op_result_free(&r);
        r = run(re, "geometry_repair", "{\"body\": \"broken\"}");
        CHECK(!r.ok, "a repair without provenance is refused: %s", err_code(&r));
        op_result_free(&r);
        r = run(re, "geometry_repair", "{\"body\": \"broken\", \"provenance\": \"user\", \"max_hole_edges\": 8}");
        {
            const JsonValue *ch = json_get(r.value, "changes"), *af = json_get(r.value, "after");
            CHECK(r.ok, "the repair runs: %s", err_msg(&r));
            CHECK(r.ok && json_get_int(ch, "shells_dropped", 0) == 1 && json_get_int(ch, "facets_dropped", 0) == 2,
                  "the sheet inside is dropped: %lld shell, %lld facets", json_get_int(ch, "shells_dropped", -1),
                  json_get_int(ch, "facets_dropped", -1));
            CHECK(r.ok && json_get_int(ch, "holes_filled", 0) == 1 && json_get_int(ch, "facets_added", 0) == 1,
                  "the hole is filled with one facet: %lld hole(s), %lld facet(s)",
                  json_get_int(ch, "holes_filled", -1), json_get_int(ch, "facets_added", -1));
            CHECK(r.ok && json_get_bool(af, "closed_solid", false), "the repaired box is a closed solid");
            CHECK(r.ok && fabs(json_get_num(af, "volume", 0) - 1000) < 1e-6,
                  "and it encloses the box's 1000 mm3 (got %g)", json_get_num(af, "volume", 0));
            CHECK(r.ok && !strcmp(json_get_str(ch, "provenance", ""), "user"), "the provenance is carried through");
        }
        op_result_free(&r);
        r = run(re, "geometry_repair", "{\"body\": \"nosuchbody\", \"provenance\": \"user\"}");
        CHECK(!r.ok && !strcmp(err_code(&r), "NOT_FOUND"), "an unknown body is refused: %s", err_code(&r));
        op_result_free(&r);
            engine_destroy(re);
    }

    /* every operation that takes a job id answers a query about a job this session does not know, within a second */
    {
        char pdir[1400], runs[1500], stale[1600], json[1800], jws[1300];
        snprintf(jws, sizeof jws, "%s/jobqueryws", base);
        EngineConfig jcfg;
        engine_config_default(&jcfg);
        CHECK(engine_config_set_workspace(&jcfg, jws, err, sizeof err), "job-query workspace: %s", err);
        Engine *je = engine_create(&jcfg, err, sizeof err);
        CHECK(je != NULL, "engine for the job queries: %s", err);
        if (!je) return 1;
        snprintf(json, sizeof json, "{\"name\": \"jobquery\", \"description\": \"queries about unknown jobs\"}");
        OpResult r = run(je, "project_create", json);
        snprintf(pdir, sizeof pdir, "%s", json_get_str(json_get(r.value, "project"), "directory", ""));
        op_result_free(&r);
        /* a run directory with nothing in it: known to the folder, unknown to this session */
        snprintf(runs, sizeof runs, "%s/runs", pdir);
        snprintf(stale, sizeof stale, "%s/job-20260101-000000-0000-1", runs);
        snprintf(cmd, sizeof cmd, "mkdir -p '%s'", stale);
        if (system(cmd) != 0) printf("  (could not make the stale run directory)\n");
        /* a second one that looks like a finished run of an earlier session: this is the path that looks the run
         * directory up while the operation already holds the engine lock */
        snprintf(cmd, sizeof cmd,
                 "mkdir -p '%s/job-20260101-000000-0000-2' && printf '{}' > '%s/job-20260101-000000-0000-2/spec.json' && "
                 "printf 'x' > '%s/job-20260101-000000-0000-2/results.nvt' && "
                 "printf 'x' > '%s/job-20260101-000000-0000-2/results.nvr'",
                 runs, runs, runs, runs);
        if (system(cmd) != 0) printf("  (could not make the finished-looking run directory)\n");
        static const char *JOB_OPS[] = {"job_status", "job_cancel",  "job_pause",     "job_resume",    "job_checkpoint",
                                        "results_query", "results_quantities", "results_probe", "results_export",
                                        "results_render", "results_interface", "topology_result", NULL};
        static const char *IDS[] = {"job-20260101-000000-0000-1", "job-20260101-000000-0000-2",
                                    "job-19700101-000000-0000-9", NULL};
        signal(SIGALRM, on_stuck);
        for (int i = 0; JOB_OPS[i]; i++)
            for (int k = 0; IDS[k]; k++) {
                snprintf(json, sizeof json, "{\"job_id\": \"%s\"}", IDS[k]);
                g_watch_op = JOB_OPS[i];
                alarm(5);
                struct timespec t0, t1;
                clock_gettime(CLOCK_MONOTONIC, &t0);
                r = run(je, JOB_OPS[i], json);
                clock_gettime(CLOCK_MONOTONIC, &t1);
                alarm(0);
                double ms = 1e3 * (t1.tv_sec - t0.tv_sec) + 1e-6 * (t1.tv_nsec - t0.tv_nsec);
                /* the answer may be a refusal or, for a run directory that holds results, an answer: what matters
                 * is that it comes back, and quickly */
                if (k == 2)
                    CHECK(!r.ok, "%s refuses a job that exists nowhere (%s): %s", JOB_OPS[i], IDS[k], err_code(&r));
                CHECK(ms < 1000.0, "%s answers about %s within a second (%.0f ms)", JOB_OPS[i], IDS[k], ms);
                op_result_free(&r);
            }
        engine_destroy(je);
    }

    engine_destroy(e);
    test_surface_tags(base);
    test_tables(base);
    snprintf(cmd, sizeof cmd, "rm -rf '%s'", base);
    if (system(cmd) != 0) printf("  (cleanup failed)\n");
    printf("\n%s: %d passed, %d failed\n", g_fail ? "OPS TESTS FAILED" : "ALL OPS TESTS PASSED", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
