/* resultstest.c - verification of the results layer of GOALS.md G22 item 4 (docs/platform/README.md section 4); the
 * criteria below were written before the first run.
 *
 *   R1 job records. A run directory whose job another live process is running (that process holds the lock) reads as
 *      queued or running, never as finished, even when a summary and a results file are already there. When that
 *      process dies without a final record it reads as interrupted. A final record is reported as written (a failure
 *      with its message). A damaged record, a record naming another job, an empty directory, a success without its
 *      summary and a success with a truncated results file read as unreadable, each with its reason; a run without a
 *      record or summary reads as unknown; a run without a record but with its summary and results reads as succeeded.
 *      A job cannot be submitted into a run directory another live process holds.
 *   R2 job ids order by creation: time, then process, then the counter as a number (job-...-10 after job-...-9).
 *   R3 the NumPy writer: CRC-32 of "123456789" is 0xCBF43926; a .npy header is the NEP 1 layout (magic, version 1.0,
 *      a dict ending in a newline, data at a multiple of 64 bytes); an archive, ordinary and with the zip64 records
 *      forced, is read by Python's zipfile (testzip() is None) and numpy.load(allow_pickle=False), every array equal
 *      bitwise to what was written. (Needs python3 with numpy; reported as not run otherwise.)
 *   R4 point location: results_probe on synthetic results of a HEX8 and a TET10 mesh whose fields the elements
 *      reproduce exactly (linear on boxes, quadratic on straight-sided TET10) returns the field at random inside points
 *      within 1e-12 of its largest value, reports an element that contains each point (the box of a HEX8 cell; non
 *      negative volume coordinates of a TET10), and gives outside points the node a scan of every node finds, at the
 *      same distance.
 *   R5 speed: 100 000 points on a voxel mesh of about 200 000 HEX8 elements in under 10 s, with the result loaded from
 *      its run directory (both the first call, which loads it, and the second are timed); the same on about 200 000
 *      TET10 elements, reported.
 *   R6 the solver's number in a results file (written 2026-10-29 before its first run, when the platform's solvers met
 *      the voxel multigrid, src/fem/solid.h): a file saved with each of AUTO, DIRECT, PCG, PCG_AMG and PCG_JACOBI
 *      reads back the same solver; one saved with 3, the voxel multigrid's number since 0.4.0, which no operation
 *      selects and which only the unreleased platform wrote (meaning PCG_AMG there), reads back as PCG_AMG; one saved
 *      with a number outside the enum (9) reads back as AUTO.
 *
 *   make build/resultstest && ./build/resultstest */
#include "../src/core/paths.h"
#include "../src/core/png.h"
#include "../src/ctl/engine.h"
#include "../src/ctl/jobs.h"
#include "../src/ctl/npz.h"
#include "../src/ctl/ops.h"
#include "../src/ctl/runindex.h"
#include "../src/ctl/static_analysis.h"
#include "../src/fem/hex8.h"
#include "../src/fem/tet.h"

#include <math.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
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

static const OpCaller CALLER = {"test", "resultstest"};

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static OpResult run(Engine *e, const char *op, const char *json) {
    OpResult r;
    JsonError jerr;
    JsonValue *params = json_parse(json, strlen(json), NULL, &jerr);
    if (!params) printf("  (bad test JSON for %s: %s)\n", op, jerr.message);
    ops_invoke(e, op, params, &CALLER, &r);
    json_free(params);
    return r;
}

static const char *err_msg(const OpResult *r) { return r->ok ? "" : json_get_str(r->error, "message", ""); }

static void write_text(const char *path, const char *text) {
    FILE *f = fopen(path, "w");
    if (f) fputs(text, f), fclose(f);
}

/* R1: a job manager in a child process, whose job blocks until the parent says how it ends */
static int g_up[2], g_down[2];

static bool blocking_run(Job *job, void *data, char *code, size_t codelen, char *err, size_t errlen) {
    (void)job, (void)data;
    char c = 'S', go = 0;
    if (write(g_up[1], &c, 1) != 1) return false;
    if (read(g_down[0], &go, 1) != 1) go = 'F';
    if (go == 'F') {
        snprintf(code, codelen, "SOLVER_FAILED");
        snprintf(err, errlen, "the test said fail");
        return false;
    }
    return true;
}

static bool quick_run(Job *job, void *data, char *code, size_t codelen, char *err, size_t errlen) {
    (void)job, (void)data, (void)code, (void)codelen, (void)err, (void)errlen;
    return true;
}

/* forks a process that submits job `id` into `dir` and runs it until told; returns its pid after the job started */
static pid_t child_job(const char *dir, const char *id) {
    if (pipe(g_up) != 0 || pipe(g_down) != 0) return -1;
    pid_t pid = fork();
    if (pid == 0) {
        JobManager *jm = jobs_create();
        char err[400];
        JobSpec js = {id, "mech_modal", "record test", dir, "abc123", "proj-id", "proj", 3, NULL, blocking_run, NULL};
        if (!jm || !jobs_submit(jm, &js, err, sizeof err)) _exit(3);
        JsonValue *st = jobs_status_json(jm, id, 60); /* waits for the end */
        json_free(st);
        jobs_destroy(jm);
        _exit(0);
    }
    char c = 0;
    if (pid < 0 || read(g_up[0], &c, 1) != 1 || c != 'S') return -1;
    return pid;
}

static void close_pipes(void) {
    close(g_up[0]), close(g_up[1]), close(g_down[0]), close(g_down[1]);
}

/* a run directory with a record written as jobs.c writes it */
static void fake_record(const char *dir, const char *id, const char *kind, const char *state) {
    JsonValue *r = json_object();
    json_set_string(r, "format", "openphysicsai-job-record");
    json_set_int(r, "format_version", 1);
    json_set_string(r, "job_id", id);
    json_set_string(r, "kind", kind);
    json_set_string(r, "state", state);
    json_set_string(r, "created", "2026-10-08T00:00:00Z");
    json_set_string(r, "spec_hash", "0123");
    runrec_write(dir, r);
    json_free(r);
}

/* Synthetic results: a box of nx x ny x nz cells of size h from x0, as HEX8 or as six TET10 per cell (Kuhn) */

typedef struct {
    int nx, ny, nz;
    double h, x0[3];
    bool tet;
} Grid;

static int corner_id(const Grid *g, int i, int j, int k) { return (k * (g->ny + 1) + j) * (g->nx + 1) + i; }

/* the exact fields: displacement and stress, linear (HEX8) or quadratic (TET10) in x (m) */
static void field(const Grid *g, const double x[3], double u[3], double s[6]) {
    double a = x[0] - g->x0[0], b = x[1] - g->x0[1], c = x[2] - g->x0[2];
    u[0] = 1e-4 + 2e-3 * a - 1e-3 * b + 5e-4 * c;
    u[1] = -2e-4 + 1e-3 * a + 3e-3 * b - 2e-3 * c;
    u[2] = 3e-4 - 5e-4 * a + 2e-3 * b + 1e-3 * c;
    for (int k = 0; k < 6; k++) s[k] = 1e6 * ((k + 1) + 300 * (k - 2) * a + 200 * (5 - k) * b - 100 * (k % 3) * c);
    if (g->tet) {
        u[0] += 0.05 * a * b, u[1] += 0.04 * b * c - 0.03 * a * a, u[2] += 0.02 * c * c;
        for (int k = 0; k < 6; k++) s[k] += 1e6 * (4e3 * (k + 1) * a * c - 3e3 * b * b + 2e3 * (k - 3) * a * b);
    }
}

/* builds the results and returns them, or NULL */
static StaticResults *synthetic(const Grid *g) {
    StaticResults *r = calloc(1, sizeof *r);
    StaticModel *m = &r->model;
    int nc = (g->nx + 1) * (g->ny + 1) * (g->nz + 1), ncell = g->nx * g->ny * g->nz;
    m->elem_type = g->tet ? SOLID_ELEM_TET10 : SOLID_ELEM_HEX8;
    int npe = g->tet ? 10 : 8, ne = g->tet ? 6 * ncell : ncell;
    /* TET10 mid-edge nodes: one per edge of the Kuhn triangulation, found through an open-addressing table */
    size_t cap = g->tet ? (size_t)32 * nc : 1;
    long long *keys = g->tet ? malloc(cap * sizeof *keys) : NULL;
    int *vals = g->tet ? malloc(cap * sizeof *vals) : NULL;
    for (size_t i = 0; keys && i < cap; i++) keys[i] = -1;
    int maxn = g->tet ? nc + 19 * ncell : nc; /* a cell has 19 edges (12 sides, 6 face diagonals, 1 body diagonal) */
    m->xyz = malloc((size_t)maxn * 3 * sizeof(double));
    m->conn = malloc((size_t)ne * npe * sizeof(int));
    if (!m->xyz || !m->conn || (g->tet && (!keys || !vals))) return NULL;
    for (int k = 0; k <= g->nz; k++)
        for (int j = 0; j <= g->ny; j++)
            for (int i = 0; i <= g->nx; i++) {
                double *x = m->xyz + 3 * (size_t)corner_id(g, i, j, k);
                x[0] = g->x0[0] + i * g->h, x[1] = g->x0[1] + j * g->h, x[2] = g->x0[2] + k * g->h;
            }
    int nn = nc, e = 0;
    static const int PERM[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    for (int k = 0; k < g->nz; k++)
        for (int j = 0; j < g->ny; j++)
            for (int i = 0; i < g->nx; i++) {
                if (!g->tet) {
                    for (int a = 0; a < 8; a++)
                        m->conn[8 * (size_t)e + a] = corner_id(g, i + (HEX8_XI[a][0] > 0), j + (HEX8_XI[a][1] > 0), k + (HEX8_XI[a][2] > 0));
                    e++;
                    continue;
                }
                for (int t = 0; t < 6; t++) {
                    int c[4][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}, {1, 1, 1}};
                    c[1][PERM[t][0]] = 1;
                    c[2][PERM[t][0]] = 1, c[2][PERM[t][1]] = 1;
                    int v[4];
                    for (int q = 0; q < 4; q++) v[q] = corner_id(g, i + c[q][0], j + c[q][1], k + c[q][2]);
                    const double *p0 = m->xyz + 3 * (size_t)v[0], *p1 = m->xyz + 3 * (size_t)v[1], *p2 = m->xyz + 3 * (size_t)v[2], *p3 = m->xyz + 3 * (size_t)v[3];
                    double d1[3], d2[3], d3[3];
                    for (int q = 0; q < 3; q++) d1[q] = p1[q] - p0[q], d2[q] = p2[q] - p0[q], d3[q] = p3[q] - p0[q];
                    double vol = d1[0] * (d2[1] * d3[2] - d2[2] * d3[1]) - d1[1] * (d2[0] * d3[2] - d2[2] * d3[0]) + d1[2] * (d2[0] * d3[1] - d2[1] * d3[0]);
                    if (vol < 0) {
                        int tmp = v[1];
                        v[1] = v[2], v[2] = tmp;
                    }
                    int *en = m->conn + 10 * (size_t)e;
                    for (int q = 0; q < 4; q++) en[q] = v[q];
                    for (int q = 0; q < 6; q++) {
                        int a = v[TET_EDGE[q][0]], b = v[TET_EDGE[q][1]];
                        long long key = a < b ? (long long)a * nc + b : (long long)b * nc + a;
                        size_t h = (size_t)(key * 2654435761LL) % cap;
                        while (keys[h] >= 0 && keys[h] != key) h = (h + 1) % cap;
                        if (keys[h] < 0) {
                            keys[h] = key, vals[h] = nn;
                            for (int d = 0; d < 3; d++) m->xyz[3 * (size_t)nn + d] = 0.5 * (m->xyz[3 * (size_t)a + d] + m->xyz[3 * (size_t)b + d]);
                            nn++;
                        }
                        en[4 + q] = vals[h];
                    }
                    e++;
                }
            }
    free(keys), free(vals);
    m->nnodes = nn, m->nelems = ne, m->nfaces = 0;
    m->h[0] = m->h[1] = m->h[2] = g->h;
    m->nbodies = 1;
    snprintf(m->body_name[0], sizeof m->body_name[0], "block");
    snprintf(m->mesh_hash, sizeof m->mesh_hash, "synthetic");
    m->nmat = 1;
    m->mat[0] = (SolidMaterial){200e9, 0.3, 7800};
    snprintf(m->mat_id[0], sizeof m->mat_id[0], "test_steel");
    snprintf(m->mat_status[0], sizeof m->mat_status[0], "user_supplied");
    m->elem_mat = calloc((size_t)ne, sizeof(int));
    m->elem_body = calloc((size_t)ne, 1);
    m->face_elem = malloc(sizeof(int));
    m->face_local = malloc(1);
    m->fixed = calloc(3 * (size_t)nn, 1);
    m->fixed_value = calloc(3 * (size_t)nn, sizeof(double));
    m->nodal_force = calloc(3 * (size_t)nn, sizeof(double));
    m->node_bc = malloc((size_t)nn * sizeof(int));
    for (int i = 0; m->node_bc && i < nn; i++) m->node_bc[i] = -1;
    int ngp = sa_ngp(m);
    r->sol.gp_per_elem = g->tet ? ngp : 0;
    r->sol.u = malloc(3 * (size_t)nn * sizeof(double));
    r->sol.reaction = calloc(3 * (size_t)nn, sizeof(double));
    r->sol.node_stress = malloc(6 * (size_t)nn * sizeof(double));
    r->sol.gp_stress = malloc(6 * (size_t)ngp * ne * sizeof(double));
    if (!m->elem_mat || !m->elem_body || !m->fixed || !m->fixed_value || !m->nodal_force || !m->node_bc || !r->sol.u || !r->sol.reaction ||
        !r->sol.node_stress || !r->sol.gp_stress)
        return NULL;
    for (int i = 0; i < nn; i++) field(g, m->xyz + 3 * (size_t)i, r->sol.u + 3 * (size_t)i, r->sol.node_stress + 6 * (size_t)i);
    for (int el = 0; el < ne; el++) /* Gauss-point stresses: the field at the element's centroid (not checked) */
        for (int q = 0; q < ngp; q++) {
            double c[3], u[3];
            sa_elem_centroid(m, el, c);
            field(g, c, u, r->sol.gp_stress + 6 * ((size_t)ngp * el + q));
        }
    static_results_derive(r);
    r->summary = json_object();
    json_set_string(r->summary, "analysis", "static_structural");
    return r;
}

/* writes the results as a finished job of an earlier session into <ws>/<project>/runs/<id> */
static bool publish(const char *ws, const char *project, const char *id, StaticResults *r) {
    char runs[NV_PATH_MAX], dir[NV_PATH_MAX], path[NV_PATH_MAX], err[400];
    snprintf(runs, sizeof runs, "%s/%s/runs", ws, project);
    snprintf(dir, sizeof dir, "%s/%s", runs, id);
    if (!path_mkdirs(dir)) return false;
    snprintf(r->job_id, sizeof r->job_id, "%s", id);
    snprintf(path, sizeof path, "%s/results.nvr", dir);
    if (!static_results_save(r, path, err, sizeof err)) {
        printf("  (save: %s)\n", err);
        return false;
    }
    snprintf(path, sizeof path, "%s/summary.json", dir);
    if (!json_write_file(path, r->summary, JSON_PRETTY | JSON_SORTED)) return false;
    fake_record(dir, id, "static_structural", "succeeded");
    return true;
}

static uint64_t g_rng = 0x9E3779B97F4A7C15ull;
static double urand(void) {
    g_rng ^= g_rng << 13, g_rng ^= g_rng >> 7, g_rng ^= g_rng << 17;
    return (double)(g_rng >> 11) * (1.0 / 9007199254740992.0);
}

/* R4 and R5 on one synthetic mesh: n points, a fraction inside the block */
/* timed: 0 not timed, 1 timed and reported, 2 timed and held to the 10 s criterion */
static void probe_case(Engine *e, const char *base, const char *ws, const Grid *g, const char *id, int n, double frac_inside, int timed) {
    StaticResults *r = synthetic(g);
    CHECK(r != NULL, "synthetic results of %s", id);
    if (!r) return;
    const StaticModel *m = &r->model;
    printf("  %s: %d %s elements, %d nodes\n", id, m->nelems, g->tet ? "TET10" : "HEX8", m->nnodes);
    CHECK(publish(ws, g->tet ? "tetblock" : "hexblock", id, r), "results of %s written to their run directory", id);
    double lo[3], hi[3], L[3];
    for (int k = 0; k < 3; k++) {
        int nk = k == 0 ? g->nx : (k == 1 ? g->ny : g->nz);
        lo[k] = g->x0[k], hi[k] = g->x0[k] + nk * g->h, L[k] = hi[k] - lo[k];
    }
    double *pts = malloc((size_t)n * 3 * sizeof(double));
    for (int i = 0; i < n; i++) {
        bool in = urand() < frac_inside;
        for (int k = 0; k < 3; k++) {
            double t = in ? 1e-6 + (1 - 2e-6) * urand() : -0.15 + 1.3 * urand();
            pts[3 * (size_t)i + k] = 1e3 * (lo[k] + t * L[k]); /* mm */
        }
    }
    char pts_path[NV_PATH_MAX], out_path[NV_PATH_MAX], json[3 * NV_PATH_MAX], err[400];
    snprintf(pts_path, sizeof pts_path, "%s/%s_points.npy", base, id);
    snprintf(out_path, sizeof out_path, "%s/%s_values.npy", base, id);
    size_t shape[2] = {(size_t)n, 3};
    CHECK(npy_write_file(pts_path, NPY_F8, shape, 2, pts, err, sizeof err), "points file: %s", err);
    snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"points_file\": \"%s\", \"output_file\": \"%s\"}", id, pts_path, out_path);
    double t0 = now_s();
    OpResult res = run(e, "results_probe", json);
    double t_cold = now_s() - t0;
    CHECK(res.ok, "results_probe of %d points on %s: %s", n, id, err_msg(&res));
    op_result_free(&res);
    t0 = now_s();
    res = run(e, "results_probe", json);
    double t_warm = now_s() - t0;
    CHECK(res.ok, "second results_probe on %s: %s", id, err_msg(&res));
    const JsonValue *cols = json_get(json_get(res.value, "output"), "columns");
    int ncol = (int)json_len(cols), c_in = -1, c_el = -1, c_ux = -1, c_sxx = -1, c_nn = -1, c_d = -1;
    for (int c = 0; c < ncol; c++) {
        const char *nm = json_get_str(json_at(cols, (size_t)c), "name", "");
        if (!strcmp(nm, "inside")) c_in = c;
        if (!strcmp(nm, "element")) c_el = c;
        if (!strcmp(nm, "ux_mm")) c_ux = c;
        if (!strcmp(nm, "sxx_mpa")) c_sxx = c;
        if (!strcmp(nm, "nearest_node")) c_nn = c;
        if (!strcmp(nm, "distance_mm")) c_d = c;
    }
    op_result_free(&res);
    if (timed) {
        printf("  %d points on %d elements: %.3f s with loading the result, %.3f s loaded\n", n, m->nelems, t_cold, t_warm);
#if defined(__has_feature)
#if __has_feature(address_sanitizer)
#define RESULTS_SANITIZED 1
#endif
#endif
#ifndef RESULTS_SANITIZED /* the speed criterion is the optimised build's; a sanitized build only reports it */
        if (timed == 2) CHECK(t_warm < 10 && t_cold < 10, "100 000 points under 10 s (%.3f s loaded, %.3f s with loading)", t_warm, t_cold);
#endif
    }
    size_t len = 0;
    char *bytes = path_read_file(out_path, (size_t)1 << 30, &len, err, sizeof err);
    CHECK(bytes && c_in >= 0 && c_ux >= 0 && c_sxx >= 0 && c_nn >= 0, "output read with its columns");
    if (!bytes || c_in < 0 || c_ux < 0 || c_sxx < 0 || c_nn < 0) {
        free(bytes), free(pts), static_results_free(r);
        return;
    }
    size_t hl = (size_t)(unsigned char)bytes[8] | ((size_t)(unsigned char)bytes[9] << 8);
    const double *rows = (const double *)(bytes + 10 + hl);
    CHECK(len == 10 + hl + (size_t)n * ncol * 8, "output holds %d rows of %d values", n, ncol);
    /* field scales: the largest displacement and stress component over the nodes */
    double umax = 0, smax = 0;
    for (int i = 0; i < m->nnodes; i++) {
        for (int k = 0; k < 3; k++) umax = fmax(umax, fabs(r->sol.u[3 * (size_t)i + k]));
        for (int k = 0; k < 6; k++) smax = fmax(smax, fabs(r->sol.node_stress[6 * (size_t)i + k]));
    }
    double worst_u = 0, worst_s = 0, worst_out = 0;
    int inside = 0, wrong_in = 0, wrong_elem = 0, outside_checked = 0, wrong_node = 0;
    for (int i = 0; i < n; i++) {
        const double *row = rows + (size_t)i * ncol, *p = pts + 3 * (size_t)i;
        double x[3] = {1e-3 * p[0], 1e-3 * p[1], 1e-3 * p[2]};
        bool in_box = x[0] >= lo[0] && x[0] <= hi[0] && x[1] >= lo[1] && x[1] <= hi[1] && x[2] >= lo[2] && x[2] <= hi[2];
        wrong_in += (row[c_in] != 0) != in_box;
        if (row[c_in] != 0) {
            inside++;
            double u[3], s[6];
            field(g, x, u, s);
            for (int k = 0; k < 3; k++) worst_u = fmax(worst_u, fabs(row[c_ux + k] - 1e3 * u[k]) / (1e3 * umax));
            for (int k = 0; k < 6; k++) worst_s = fmax(worst_s, fabs(row[c_sxx + k] - 1e-6 * s[k]) / (1e-6 * smax));
            int el = (int)row[c_el];
            double X[10][3];
            sa_elem_coords(m, el, X);
            if (!g->tet) { /* the cell's box */
                for (int k = 0; k < 3; k++)
                    if (x[k] < fmin(X[0][k], X[6][k]) - 1e-12 || x[k] > fmax(X[0][k], X[6][k]) + 1e-12) wrong_elem++;
            } else { /* volume coordinates of the straight-sided tetrahedron */
                double d[3][3], b[3];
                for (int k = 0; k < 3; k++) d[0][k] = X[1][k] - X[0][k], d[1][k] = X[2][k] - X[0][k], d[2][k] = X[3][k] - X[0][k], b[k] = x[k] - X[0][k];
                double det = d[0][0] * (d[1][1] * d[2][2] - d[1][2] * d[2][1]) - d[0][1] * (d[1][0] * d[2][2] - d[1][2] * d[2][0]) +
                             d[0][2] * (d[1][0] * d[2][1] - d[1][1] * d[2][0]);
                double l1 = (b[0] * (d[1][1] * d[2][2] - d[1][2] * d[2][1]) - b[1] * (d[1][0] * d[2][2] - d[1][2] * d[2][0]) + b[2] * (d[1][0] * d[2][1] - d[1][1] * d[2][0])) / det;
                double l2 = (d[0][0] * (b[1] * d[2][2] - b[2] * d[2][1]) - d[0][1] * (b[0] * d[2][2] - b[2] * d[2][0]) + d[0][2] * (b[0] * d[2][1] - b[1] * d[2][0])) / det;
                double l3 = (d[0][0] * (d[1][1] * b[2] - d[1][2] * b[1]) - d[0][1] * (d[1][0] * b[2] - d[1][2] * b[0]) + d[0][2] * (d[1][0] * b[1] - d[1][1] * b[0])) / det;
                if (l1 < -1e-9 || l2 < -1e-9 || l3 < -1e-9 || 1 - l1 - l2 - l3 < -1e-9) wrong_elem++;
            }
        } else if (outside_checked < 300) { /* the nearest node by a scan of every node */
            outside_checked++;
            int best = 0;
            double bd = INFINITY;
            for (int q = 0; q < m->nnodes; q++) {
                const double *pn = m->xyz + 3 * (size_t)q;
                double dd = (pn[0] - x[0]) * (pn[0] - x[0]) + (pn[1] - x[1]) * (pn[1] - x[1]) + (pn[2] - x[2]) * (pn[2] - x[2]);
                if (dd < bd) bd = dd, best = q;
            }
            wrong_node += (int)row[c_nn] != best;
            worst_out = fmax(worst_out, fabs(row[c_d] - 1e3 * sqrt(bd)) / fmax(1e3 * sqrt(bd), 1e-300));
        }
    }
    printf("  %d inside: largest error %.2e (displacement) and %.2e (stress) of the largest value; %d outside checked against a scan\n", inside,
           worst_u, worst_s, outside_checked);
    CHECK(wrong_in == 0, "inside flag agrees with the block for every point (%d disagree)", wrong_in);
    CHECK(worst_u <= 1e-12 && worst_s <= 1e-12, "the reproduced field within 1e-12 (displacement %.2e, stress %.2e)", worst_u, worst_s);
    CHECK(wrong_elem == 0, "every reported element contains its point (%d do not)", wrong_elem);
    CHECK(outside_checked > 0 && wrong_node == 0 && worst_out == 0, "outside points: the scan's nearest node and distance (%d of %d differ, distance %.2e)",
          wrong_node, outside_checked, worst_out);
    free(bytes), free(pts);
    remove(pts_path), remove(out_path);
    static_results_free(r);
}

int main(void) {
    setvbuf(stdout, NULL, _IOLBF, 0); /* progress survives a crash, and the forked children do not repeat buffered output */
    char base[1024], ws[1200], runs[1400], dir[1600], cmd[2600], err[600];
    snprintf(base, sizeof base, "/tmp/openphysics-results-test-%ld", (long)getpid());
    snprintf(ws, sizeof ws, "%s/ws", base);
    snprintf(runs, sizeof runs, "%s/records/runs", ws);
    snprintf(cmd, sizeof cmd, "mkdir -p '%s'", runs);
    if (system(cmd) != 0) return 2;

    printf("== R1 job records, locks and the states another process reads\n");
    {
        const char *id = "job-20261008-000001-0001-1";
        snprintf(dir, sizeof dir, "%s/%s", runs, id);
        path_mkdirs(dir);
        RunEntry re;
        pid_t pid = child_job(dir, id);
        CHECK(pid > 0, "a child process runs a job in %s", dir);
        /* files a finished run would have: they must not make a live job look finished */
        char p[NV_PATH_MAX];
        snprintf(p, sizeof p, "%s/summary.json", dir);
        write_text(p, "{\"analysis\": \"mech_modal\"}\n");
        runentry_read(dir, id, &re);
        CHECK(!strcmp(re.state, "running") && re.elsewhere && re.pid == pid, "a job running in a live process reads as running (%s, elsewhere %d, pid %ld)",
              re.state, re.elsewhere, re.pid);
        CHECK(runrec_locked(dir), "its run directory is locked");
        JobManager *jm = jobs_create();
        JobSpec js = {id, "mech_modal", "", dir, "", "", "", 0, NULL, blocking_run, NULL};
        CHECK(!jobs_submit(jm, &js, err, sizeof err) && strstr(err, "another live process"), "a submission into it is refused: %s", err);
        jobs_destroy(jm);
        bool elsewhere = false;
        int fd = runrec_lock(dir, &elsewhere, err, sizeof err);
        CHECK(fd < 0 && elsewhere, "its lock reports the other owner");
        if (fd >= 0) runrec_unlock(fd);
        kill(pid, SIGKILL);
        waitpid(pid, NULL, 0);
        close_pipes();
        runentry_read(dir, id, &re);
        CHECK(!strcmp(re.state, "interrupted") && !re.elsewhere, "the same job after its process was killed reads as interrupted (%s): %s", re.state, re.reason);
        CHECK(!runrec_locked(dir), "the kernel released the lock of the killed process");
        pid = child_job(dir, id); /* the run directory taken over by a new process, as job_resume does */
        CHECK(pid > 0, "a new process takes the run directory over");
        runentry_read(dir, id, &re);
        CHECK(!strcmp(re.state, "running") && re.elsewhere, "running again in the new process (%s)", re.state);
        char go = 'F';
        CHECK(write(g_down[1], &go, 1) == 1, "the child is told to fail");
        int status = 0;
        waitpid(pid, &status, 0);
        close_pipes();
        runentry_read(dir, id, &re);
        CHECK(!strcmp(re.state, "failed") && !strcmp(re.error_code, "SOLVER_FAILED") && strstr(re.error, "the test said fail") && !re.elsewhere,
              "a final record is reported as written (%s, %s: %s)", re.state, re.error_code, re.error);
        JsonValue *j = runentry_json(&re, true);
        CHECK(!strcmp(json_get_str(j, "spec_hash", ""), "abc123") && !strcmp(json_get_str(json_get(j, "project"), "name", ""), "proj"),
              "the record carries the spec hash and the project");
        json_free(j);
        { /* a run directory whose lock cannot be made (here: it does not exist) runs without a record, and says so */
            const char *gid = "job-20261008-000001-0001-2";
            char gone[NV_PATH_MAX];
            snprintf(gone, sizeof gone, "%s/missing/%s", runs, gid);
            JobManager *jm2 = jobs_create();
            JobSpec qs = {gid, "mech_modal", "", gone, "", "", "", 0, NULL, quick_run, NULL};
            CHECK(jobs_submit(jm2, &qs, err, sizeof err), "a job whose run directory cannot be locked still runs: %s", err);
            JsonValue *st = jobs_status_json(jm2, gid, 30);
            char *warnings = json_dump(json_get(st, "warnings"), 0, NULL, NULL);
            CHECK(!strcmp(json_get_str(st, "state", ""), "succeeded") && warnings && strstr(warnings, "no job record"), "and warns that no record is kept");
            free(warnings);
            json_free(st);
            jobs_destroy(jm2);
        }

        /* damaged and partial run directories */
        static const char *const IDS[7] = {"job-20261008-000002-0001-1", "job-20261008-000002-0001-2", "job-20261008-000002-0001-3",
                                           "job-20261008-000002-0001-4", "job-20261008-000002-0001-5", "job-20261008-000002-0001-6",
                                           "job-20261008-000002-0001-7"};
        char d[7][NV_PATH_MAX];
        for (int i = 0; i < 7; i++) snprintf(d[i], sizeof d[i], "%s/%s", runs, IDS[i]), path_mkdirs(d[i]);
        snprintf(p, sizeof p, "%s/job.json", d[1]);
        write_text(p, "{\"job_id\": \"job-20261008-000002-0001-2\", \"state\": \"succ");
        fake_record(d[2], IDS[2], "static_structural", "succeeded"); /* no summary */
        fake_record(d[3], IDS[3], "static_structural", "succeeded");
        snprintf(p, sizeof p, "%s/summary.json", d[3]);
        write_text(p, "{}\n");
        snprintf(p, sizeof p, "%s/results.nvr", d[3]);
        { /* a results file cut short: a valid header that declares 100 doubles, then 10 bytes */
            const char *hdr = "{\"arrays\": [{\"name\": \"u\", \"type\": \"d\", \"count\": 100}]}";
            uint64_t hl = strlen(hdr);
            FILE *f = fopen(p, "wb");
            if (f) fwrite("NVRES001", 1, 8, f), fwrite(&hl, 8, 1, f), fwrite(hdr, 1, hl, f), fwrite("0123456789", 1, 10, f), fclose(f);
        }
        fake_record(d[4], "job-20261008-000099-0001-1", "static_structural", "succeeded"); /* names another job */
        snprintf(p, sizeof p, "%s/spec.json", d[5]);
        write_text(p, "{\"analysis\": \"transient_thermal\", \"spec_hash\": \"feed\"}\n"); /* no record, no summary */
        snprintf(p, sizeof p, "%s/spec.json", d[6]);
        write_text(p, "{\"analysis\": \"mech_modal\", \"spec_hash\": \"beef\"}\n");
        snprintf(p, sizeof p, "%s/summary.json", d[6]);
        write_text(p, "{\"analysis\": \"mech_modal\"}\n");
        static const char *const WANT[7] = {"unreadable", "unreadable", "unreadable", "unreadable", "unreadable", "unknown", "succeeded"};
        static const char *const WHY[7] = {"empty", "damaged", "summary.json is missing", "truncated", "names job", "no job record", "summary.json"};
        for (int i = 0; i < 7; i++) {
            runentry_read(d[i], IDS[i], &re);
            CHECK(!strcmp(re.state, WANT[i]) && strstr(re.reason, WHY[i]), "%s reads as %s (%s: %s)", IDS[i], WANT[i], re.state, re.reason);
        }
        runentry_read(d[6], IDS[6], &re);
        CHECK(!strcmp(re.spec_hash, "beef") && !strcmp(re.kind, "mech_modal"), "a run without a record takes its kind and hash from spec.json");

        printf("== R2 job ids in creation order\n");
        CHECK(job_id_compare("job-20261008-000001-0001-9", "job-20261008-000001-0001-10") < 0, "counter 9 before 10");
        CHECK(job_id_compare("job-20261008-000001-ffff-99", "job-20261008-000002-0000-1") < 0, "an earlier second first");
        CHECK(job_id_compare("job-20261007-235959-0001-1", "job-20261008-000000-0001-1") < 0, "an earlier day first");
        CHECK(job_id_compare("job-20261008-000001-0001-3", "job-20261008-000001-0001-3") == 0, "equal ids");
        RunRef *refs = NULL;
        const char *folders[1] = {runs};
        int nref = runindex_scan(folders, 1, &refs);
        bool sorted = nref == 8;
        for (int i = 1; i < nref; i++) sorted = sorted && job_id_compare(refs[i - 1].id, refs[i].id) > 0;
        CHECK(sorted, "the index lists the %d run directories newest first", nref);
        runrefs_free(refs, nref);
    }

    printf("== R3 the NumPy writer\n");
    {
        CHECK(crc32_update(0, (const unsigned char *)"123456789", 9) == 0xCBF43926ul, "CRC-32 check value");
        char hdr[256];
        size_t sh1[1] = {3};
        size_t hl = npy_header(hdr, sizeof hdr, NPY_F8, sh1, 1);
        CHECK(hl > 0 && hl % 64 == 0 && !memcmp(hdr, "\x93NUMPY\x01\x00", 8) && hdr[hl - 1] == '\n' && (size_t)(unsigned char)hdr[8] + 256u * (unsigned char)hdr[9] == hl - 10 &&
                  !strncmp(hdr + 10, "{'descr': '<f8', 'fortran_order': False, 'shape': (3,), }", 57),
              "a .npy header of a one-dimensional array (%zu bytes)", hl);
        double a[12];
        int32_t b[5] = {-7, 0, 1, 2147483647, -2147483647 - 1};
        unsigned char c[4] = {0, 1, 254, 255};
        for (int i = 0; i < 12; i++) a[i] = i == 5 ? NAN : (i - 3.25) * (i % 2 ? 1e300 : 1e-300);
        char p1[NV_PATH_MAX], p2[NV_PATH_MAX], py[NV_PATH_MAX];
        for (int force = 0; force < 2; force++) {
            char *path = force ? p2 : p1;
            snprintf(path, NV_PATH_MAX, "%s/test%s.npz", base, force ? "_zip64" : "");
            NpzWriter *w = npz_open(path, err, sizeof err);
            CHECK(w != NULL, "npz_open: %s", err);
            if (!w) continue;
            if (force) npz_force_zip64(w);
            size_t s34[2] = {3, 4}, s5[1] = {5}, s4[1] = {4}, s0[1] = {0};
            npz_add(w, "doubles", NPY_F8, s34, 2, a);
            npz_add(w, "ints", NPY_I4, s5, 1, b);
            npz_add(w, "bytes", NPY_U1, s4, 1, c);
            npz_add(w, "empty", NPY_F8, s0, 1, NULL);
            CHECK(npz_close(w, err, sizeof err), "npz_close: %s", err);
        }
        snprintf(py, sizeof py, "%s/check.py", base);
        FILE *f = fopen(py, "w");
        if (f) {
            fprintf(f, "import sys, zipfile\n"
                       "try:\n    import numpy as np\nexcept ImportError:\n    sys.exit(77)\n"
                       "a = np.array([(i - 3.25) * (1e300 if i %% 2 else 1e-300) for i in range(12)]).reshape(3, 4); a.flat[5] = np.nan\n"
                       "for p in sys.argv[1:]:\n"
                       "    assert zipfile.ZipFile(p).testzip() is None, 'testzip ' + p\n"
                       "    z = np.load(p, allow_pickle=False)\n"
                       "    assert sorted(z.files) == ['bytes', 'doubles', 'empty', 'ints'], z.files\n"
                       "    assert z['doubles'].dtype == np.float64 and z['doubles'].tobytes() == a.tobytes(), 'doubles'\n"
                       "    assert z['ints'].tolist() == [-7, 0, 1, 2147483647, -2147483648], 'ints'\n"
                       "    assert z['bytes'].tolist() == [0, 1, 254, 255] and z['empty'].shape == (0,), 'bytes'\n"
                       "    if 'zip64' in p:\n"
                       "        zi = zipfile.ZipFile(p)\n"
                       "        assert all(i.extra[:2] == b'\\x01\\x00' for i in zi.infolist()), 'zip64 extra fields'\n"
                       "print('numpy', np.__version__)\n");
            fclose(f);
        }
        snprintf(cmd, sizeof cmd, "python3 '%s' '%s' '%s'", py, p1, p2);
        int rc = system(cmd);
        int code = WIFEXITED(rc) ? WEXITSTATUS(rc) : -1;
        if (code == 77) printf("  NOT RUN: python3 has no numpy; the archives were not read by NumPy\n");
        else CHECK(code == 0, "zipfile and numpy read both archives bitwise (exit %d)", code);
    }

    EngineConfig cfg;
    engine_config_default(&cfg);
    CHECK(engine_config_set_workspace(&cfg, ws, err, sizeof err), "workspace: %s", err);
    CHECK(engine_config_add_root(&cfg, false, base, err, sizeof err), "read root");
    CHECK(engine_config_add_root(&cfg, true, base, err, sizeof err), "write root");
    Engine *e = engine_create(&cfg, err, sizeof err);
    CHECK(e != NULL, "engine_create: %s", err);
    if (!e) return 1;

    printf("== R4 point location and interpolation (small meshes)\n");
    {
        Grid gh = {12, 9, 7, 2.5e-3, {-0.015, -0.011, 0.002}, false};
        probe_case(e, base, ws, &gh, "job-20261008-000010-0001-1", 4000, 0.8, 0);
        Grid gt = {6, 5, 4, 3e-3, {0.004, -0.008, 0.0}, true};
        probe_case(e, base, ws, &gt, "job-20261008-000010-0001-2", 4000, 0.8, 0);
    }
    printf("== R5 100 000 points on about 200 000 elements\n");
    {
        Grid gh = {60, 60, 56, 1e-3, {-0.03, -0.03, 0.0}, false};
        probe_case(e, base, ws, &gh, "job-20261008-000020-0001-1", 100000, 0.9, 2);
        Grid gt = {33, 33, 31, 1e-3, {-0.0165, -0.0165, 0.0}, true};
        probe_case(e, base, ws, &gt, "job-20261008-000020-0001-2", 100000, 0.9, 1); /* reported, as the criterion says */
    }
    printf("== R6 the solver's number in a results file\n");
    {
        Grid gs = {3, 2, 2, 1e-3, {0, 0, 0}, false};
        const int saved[7] = {SOLID_SOLVER_AUTO, SOLID_SOLVER_DIRECT, SOLID_SOLVER_PCG, SOLID_SOLVER_PCG_AMG, SOLID_SOLVER_PCG_JACOBI, 3, 9};
        const int want[7] = {SOLID_SOLVER_AUTO, SOLID_SOLVER_DIRECT, SOLID_SOLVER_PCG, SOLID_SOLVER_PCG_AMG, SOLID_SOLVER_PCG_JACOBI, SOLID_SOLVER_PCG_AMG,
                             SOLID_SOLVER_AUTO};
        for (int k = 0; k < 7; k++) {
            StaticResults *r = synthetic(&gs);
            char path[1400];
            snprintf(path, sizeof path, "%s/solver-%d.nvr", base, saved[k]);
            bool ok = r != NULL;
            if (ok) r->model.settings.solver = (SolidSolver)saved[k], ok = static_results_save(r, path, err, sizeof err);
            StaticResults *b = ok ? static_results_load(path, err, sizeof err) : NULL;
            CHECK(b && (int)b->model.settings.solver == want[k], "saved with solver %d, read back as %d (expected %d)%s%s", saved[k],
                  b ? (int)b->model.settings.solver : -1, want[k], b ? "" : ": ", b ? "" : err);
            if (r) static_results_free(r);
            if (b) static_results_free(b);
        }
    }
    engine_destroy(e);
    if (!g_fail) {
        snprintf(cmd, sizeof cmd, "rm -rf '%s'", base);
        if (system(cmd) != 0) printf("  (could not remove %s)\n", base);
    } else {
        printf("  kept %s for inspection\n", base);
    }
    printf("\n%s: %d passed, %d failed\n", g_fail ? "RESULTS TESTS FAILED" : "ALL RESULTS TESTS PASSED", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
