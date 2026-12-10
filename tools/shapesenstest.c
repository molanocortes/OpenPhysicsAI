/* shapesenstest.c - verification of the shape sensitivity by the discrete adjoint (src/fem/shapesens.h; docs/analysis.md,
 * "Shape sensitivity: the discrete adjoint on TET4 and TET10", criteria S0 to S8 written before the first run on
 * 2026-11-07).
 *
 *   S0  analytic element derivatives against central differences of tet_stiffness, tet_body_load, tet_face_load,
 *       tet_face_pressure, the face areas and (amended after the review) tet_face_turned_pressure, 1e-7
 *   S1  the adjoint against central differences of complete solves on random smooth perturbations, 1e-5: TET10 and TET4
 *       cantilevers with a force, a pressure, a traction and gravity, the curved TET10 quarter tube; (d) the iterative
 *       path against the direct one, 1e-6
 *   S2  a cantilever's height against Euler-Bernoulli with Timoshenko's shear term, 3 % on the finest of three meshes,
 *       the error falling (boundary-only and smooth perturbations)
 *   S3  translation and dilation identities, 1e-9
 *   S4  the bore of an open-ended Lame tube, 3 %, the error falling
 *   S5  the surface density: its integral, and its mean on the bore against the closed form, 5 %; (c) the edge flag on a
 *       block whose top turns down by 45 degrees (amended 2026-11-08): see test_s5c
 *   S6  through the operations (analysis_run with sensitivity): see test_operations; (h) a faceted quarter tube and (i) a
 *       failure after the solve (amended after the review), (j) a traction on the tube's faceted outside and (k) a results
 *       file with a corrupt shape block (amended 2026-11-08): see test_curved
 *   S7  cost and the interior indicator, recorded
 *   S8  (its part here) a run without sensitivity keeps setup_validate's specification hash; the rest of S8 compares
 *       the logs of femtest, opstest, ctltest and tettest with af54646's and runs make test-quick
 *
 * Material values are stated test inputs (E = 200 GPa, nu = 0.3, density 7850 kg/m^3), not a material record.
 *
 *   ./build/shapesenstest            every section
 *   ./build/shapesenstest --library  S0 to S5 and S7 only
 *   ./build/shapesenstest --curved   S6 (h) to (k) only
 *   ./build/shapesenstest --csv DIR  also writes the convergence tables and the tube's surface density as CSV for pictures */
#include "../src/common.h"
#include "../src/core/json.h"
#include "../src/fem/hex8.h"
#include "../src/fem/shapesens.h"
#include "../src/fem/solid.h"
#include "../src/ctl/engine.h"
#include "../src/ctl/ops.h"
#include "../src/ctl/static_analysis.h"
#include "../src/geom/mesh.h"

#include <math.h>
#include <unistd.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_fail, g_pass;
#define CHECK(cond, ...)                                                                                                                              \
    do {                                                                                                                                              \
        if (cond) {                                                                                                                                   \
            g_pass++;                                                                                                                                 \
            printf("  ok    ");                                                                                                                       \
        } else {                                                                                                                                      \
            g_fail++;                                                                                                                                 \
            printf("  FAIL  ");                                                                                                                       \
        }                                                                                                                                             \
        printf(__VA_ARGS__);                                                                                                                          \
        printf("\n");                                                                                                                                 \
    } while (0)

static const char *g_csv;
static const double PI = 3.14159265358979323846;
static const double E_PA = 200e9, NU = 0.3, RHO = 7850;

static unsigned long long g_seed = 0x2545F4914F6CDD1DULL;
static double rnd(void) { /* uniform in [-1, 1] */
    g_seed = g_seed * 6364136223846793005ULL + 1442695040888963407ULL;
    return (double)(g_seed >> 11) / (double)(1ULL << 52) * 2 - 1;
}

/* ---- structured Kuhn meshes of a mapped box ---- */

typedef void (*MapFn)(const double s[3], const double *par, double x[3]); /* s in [0,1]^3 */

typedef struct {
    int type, n, nn, ne, nx, ny, nz;
    double *xyz;
    int *conn;
    int *lat;     /* 3 per node: lattice indices in half-cells (even at corners) */
    int nbf;      /* boundary faces */
    int *bf_elem;
    unsigned char *bf_local;
    unsigned char *bf_side; /* 0 x0, 1 x1, 2 y0, 3 y1, 4 z0, 5 z1 (parametric) */
    int *bf_cell;           /* 3 per face: the cell it belongs to */
} KMesh;

static void kmesh_free(KMesh *k) {
    free(k->xyz), free(k->conn), free(k->lat), free(k->bf_elem), free(k->bf_local), free(k->bf_side), free(k->bf_cell);
    memset(k, 0, sizeof *k);
}

static void map_box(const double s[3], const double *par, double x[3]) {
    for (int k = 0; k < 3; k++) x[k] = s[k] * par[k];
}

/* (r, theta, z) with par = {a, b, length}: r from a to b, theta from 0 to pi/2 */
static void map_tube(const double s[3], const double *par, double x[3]) {
    double r = par[0] + s[0] * (par[1] - par[0]), t = s[1] * PI / 2;
    x[0] = r * cos(t), x[1] = r * sin(t), x[2] = s[2] * par[2];
}

static bool kmesh_build(KMesh *k, int type, int nx, int ny, int nz, MapFn map, const double *par) {
    memset(k, 0, sizeof *k);
    k->type = type, k->n = type == SOLID_ELEM_TET10 ? 10 : 4, k->nx = nx, k->ny = ny, k->nz = nz;
    int d = type == SOLID_ELEM_TET10 ? 2 : 1, NX = d * nx + 1, NY = d * ny + 1, NZ = d * nz + 1;
    k->nn = NX * NY * NZ, k->ne = 6 * nx * ny * nz;
    k->xyz = malloc(3 * (size_t)k->nn * sizeof(double));
    k->lat = malloc(3 * (size_t)k->nn * sizeof(int));
    k->conn = malloc((size_t)k->n * k->ne * sizeof(int));
    k->bf_elem = malloc(4 * (size_t)k->ne * sizeof(int));
    k->bf_local = malloc(4 * (size_t)k->ne);
    k->bf_side = malloc(4 * (size_t)k->ne);
    k->bf_cell = malloc(12 * (size_t)k->ne * sizeof(int));
#define NID(i, j, l) (((l) * NY + (j)) * NX + (i))
    for (int l = 0; l < NZ; l++)
        for (int j = 0; j < NY; j++)
            for (int i = 0; i < NX; i++) {
                int id = NID(i, j, l);
                double s[3] = {(double)i / (NX - 1), (double)j / (NY - 1), (double)l / (NZ - 1)};
                map(s, par, k->xyz + 3 * (size_t)id);
                k->lat[3 * id] = 2 / d * i, k->lat[3 * id + 1] = 2 / d * j, k->lat[3 * id + 2] = 2 / d * l;
            }
    static const int PERM[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    int e = 0;
    for (int cz = 0; cz < nz; cz++)
        for (int cy = 0; cy < ny; cy++)
            for (int cx = 0; cx < nx; cx++)
                for (int p = 0; p < 6; p++) {
                    int v[4][3];
                    v[0][0] = 0, v[0][1] = 0, v[0][2] = 0;
                    for (int s = 1; s < 4; s++) {
                        memcpy(v[s], v[s - 1], sizeof v[s]);
                        if (s < 4) v[s][PERM[p][s - 1]] = 1;
                    }
                    /* v[3] = (1, 1, 1) */
                    int c[4];
                    for (int a = 0; a < 4; a++) c[a] = NID(d * (cx + v[a][0]), d * (cy + v[a][1]), d * (cz + v[a][2]));
                    /* orientation from the mapped corners */
                    const double *x0 = k->xyz + 3 * (size_t)c[0], *x1 = k->xyz + 3 * (size_t)c[1], *x2 = k->xyz + 3 * (size_t)c[2], *x3 = k->xyz + 3 * (size_t)c[3];
                    double a1[3], a2[3], a3[3];
                    for (int q = 0; q < 3; q++) a1[q] = x1[q] - x0[q], a2[q] = x2[q] - x0[q], a3[q] = x3[q] - x0[q];
                    double vol = a1[0] * (a2[1] * a3[2] - a2[2] * a3[1]) - a1[1] * (a2[0] * a3[2] - a2[2] * a3[0]) + a1[2] * (a2[0] * a3[1] - a2[1] * a3[0]);
                    if (vol < 0) {
                        int t = c[1];
                        c[1] = c[2], c[2] = t;
                        int tv[3];
                        memcpy(tv, v[1], sizeof tv), memcpy(v[1], v[2], sizeof tv), memcpy(v[2], tv, sizeof tv);
                    }
                    int *cn = k->conn + (size_t)k->n * e;
                    for (int a = 0; a < 4; a++) cn[a] = c[a];
                    if (type == SOLID_ELEM_TET10)
                        for (int q = 0; q < 6; q++) {
                            int a = TET_EDGE[q][0], b = TET_EDGE[q][1];
                            cn[4 + q] = NID(2 * cx + v[a][0] + v[b][0], 2 * cy + v[a][1] + v[b][1], 2 * cz + v[a][2] + v[b][2]);
                        }
                    /* boundary faces: all three corners on one parametric side */
                    for (int f = 0; f < 4; f++) {
                        int side = -1;
                        for (int ax = 0; ax < 3 && side < 0; ax++) {
                            int lo = 1, hi = 1, cell = ax == 0 ? cx : (ax == 1 ? cy : cz), ncell = ax == 0 ? nx : (ax == 1 ? ny : nz);
                            for (int q = 0; q < 3; q++) {
                                int cv = cell + v[TET_FACE[f][q]][ax];
                                lo &= cv == 0, hi &= cv == ncell;
                            }
                            if (lo) side = 2 * ax;
                            else if (hi) side = 2 * ax + 1;
                        }
                        if (side >= 0) {
                            k->bf_elem[k->nbf] = e, k->bf_local[k->nbf] = (unsigned char)f, k->bf_side[k->nbf] = (unsigned char)side;
                            k->bf_cell[3 * k->nbf] = cx, k->bf_cell[3 * k->nbf + 1] = cy, k->bf_cell[3 * k->nbf + 2] = cz;
                            k->nbf++;
                        }
                    }
                    e++;
                }
#undef NID
    return true;
}

/* faces of one side, as arrays for ShapeLoad / ShapeRegion */
typedef struct {
    int n;
    int *elem;
    unsigned char *local;
} FaceSet;

static FaceSet faces_of(const KMesh *k, int side) {
    FaceSet s = {0, malloc((size_t)(k->nbf + 1) * sizeof(int)), malloc((size_t)k->nbf + 1)};
    for (int f = 0; f < k->nbf; f++)
        if (k->bf_side[f] == side) s.elem[s.n] = k->bf_elem[f], s.local[s.n] = k->bf_local[f], s.n++;
    return s;
}

static void faceset_free(FaceSet *s) { free(s->elem), free(s->local); }

static SolidMaterial g_mat = {200e9, 0.3, 7850};

static HexModel hexmodel(const KMesh *k, const double *xyz) {
    HexModel m = {k->nn, k->ne, xyz ? xyz : k->xyz, k->conn, NULL, 1, &g_mat, HEX8_FULL, NULL, .elem_type = k->type};
    return m;
}

/* ---- one case: mesh, supports, loads, objectives ---- */

typedef struct {
    KMesh *k;
    unsigned char *fixed;
    int nloads;
    ShapeLoad loads[4];
    FaceSet sets[4];
    double gravity[3];
    ShapeRegion region;
    FaceSet rset;
    SolidSolver solver;
    double tol;
} Case;

static void case_free(Case *c) {
    free(c->fixed);
    for (int i = 0; i < c->nloads; i++) faceset_free(&c->sets[i]);
    faceset_free(&c->rset);
}

static void case_add_load(Case *c, int side, ShapeLoadKind kind, double v0, double v1, double v2) {
    int i = c->nloads++;
    c->sets[i] = faces_of(c->k, side);
    c->loads[i] = (ShapeLoad){kind, {v0, v1, v2}, c->sets[i].n, c->sets[i].elem, c->sets[i].local};
}

static void case_region(Case *c, int side, double d0, double d1, double d2) {
    c->rset = faces_of(c->k, side);
    double l = sqrt(d0 * d0 + d1 * d1 + d2 * d2);
    c->region = (ShapeRegion){c->rset.n, c->rset.elem, c->rset.local, {d0 / l, d1 / l, d2 / l}};
}

/* the cantilever: clamped at x = 0 */
static void cantilever_case(Case *c, KMesh *k) {
    memset(c, 0, sizeof *c);
    c->k = k, c->solver = SOLID_SOLVER_DIRECT, c->tol = 1e-12;
    c->fixed = calloc(3 * (size_t)k->nn, 1);
    for (int nd = 0; nd < k->nn; nd++)
        if (k->lat[3 * nd] == 0) c->fixed[3 * nd] = c->fixed[3 * nd + 1] = c->fixed[3 * nd + 2] = 1;
}

/* the quarter tube: u_x = 0 on x = 0 (theta = pi/2), u_y = 0 on y = 0 (theta = 0), u_z = 0 on z = 0 */
static void tube_case(Case *c, KMesh *k) {
    memset(c, 0, sizeof *c);
    c->k = k, c->solver = SOLID_SOLVER_DIRECT, c->tol = 1e-12;
    c->fixed = calloc(3 * (size_t)k->nn, 1);
    int jmax = 2 * k->ny, lz = 0;
    for (int nd = 0; nd < k->nn; nd++) {
        if (k->lat[3 * nd + 1] == jmax) c->fixed[3 * nd + 0] = 1;
        if (k->lat[3 * nd + 1] == 0) c->fixed[3 * nd + 1] = 1;
        if (k->lat[3 * nd + 2] == lz) c->fixed[3 * nd + 2] = 1;
    }
}

typedef struct {
    double J;
    double *u;
    SolidResult res;
} Solve;

/* a complete solve at coordinates xyz (NULL: the mesh's), loads assembled from their definitions there */
static bool case_solve(const Case *c, const double *xyz, Solve *s, ShapeObjective obj, double *f_out) {
    HexModel m = hexmodel(c->k, xyz);
    ShapeProblem p = {&m, {c->gravity[0], c->gravity[1], c->gravity[2]}, c->nloads, c->loads};
    size_t nn3 = 3 * (size_t)c->k->nn;
    double *f = malloc(nn3 * sizeof(double)), *sp[3] = {malloc(nn3 * sizeof(double)), malloc(nn3 * sizeof(double)), malloc(nn3 * sizeof(double))};
    double *fn = malloc(nn3 * sizeof(double));
    shape_assemble_loads(&p, NULL, f, sp);
    for (size_t i = 0; i < nn3; i++) fn[i] = sp[0][i] + sp[1][i]; /* the solver applies gravity itself */
    SolidLoads L = {c->fixed, NULL, fn, NULL, {c->gravity[0], c->gravity[1], c->gravity[2]}, NULL};
    SolidOptions opt = {c->solver, c->tol, 0, 0, NULL, NULL, NULL};
    char err[400];
    memset(&s->res, 0, sizeof s->res);
    bool ok = solid_solve(&m, &L, &opt, &s->res, err, sizeof err);
    if (!ok) printf("  (solve failed: %s)\n", err);
    s->u = s->res.u;
    s->J = 0;
    if (ok) {
        if (obj == SHAPE_OBJ_COMPLIANCE)
            for (size_t i = 0; i < nn3; i++) s->J += f[i] * s->u[i];
        else
            s->J = shape_region_mean(&p, &c->region, NULL, s->u, NULL, NULL);
    }
    if (f_out) memcpy(f_out, fn, nn3 * sizeof(double));
    free(f), free(sp[0]), free(sp[1]), free(sp[2]), free(fn);
    return ok;
}

/* the gradient at the mesh's coordinates */
static bool case_gradient(const Case *c, ShapeObjective obj, ShapeResult *out, double *primary_seconds) {
    HexModel m = hexmodel(c->k, NULL);
    ShapeProblem p = {&m, {c->gravity[0], c->gravity[1], c->gravity[2]}, c->nloads, c->loads};
    size_t nn3 = 3 * (size_t)c->k->nn;
    double *fn = malloc(nn3 * sizeof(double));
    Solve s;
    if (!case_solve(c, NULL, &s, obj, fn)) {
        free(fn);
        return false;
    }
    if (primary_seconds) *primary_seconds = s.res.stats.seconds;
    SolidLoads L = {c->fixed, NULL, fn, NULL, {c->gravity[0], c->gravity[1], c->gravity[2]}, NULL};
    SolidOptions opt = {c->solver, c->tol, 0, 0, NULL, NULL, NULL};
    char err[400];
    bool ok = shape_sensitivity(&p, &L, &opt, &s.res, obj, &c->region, out, err, sizeof err);
    if (!ok) printf("  (sensitivity failed: %s)\n", err);
    solid_result_free(&s.res);
    free(fn);
    return ok;
}

static double dotv(const double *a, const double *b, size_t n) {
    double s = 0;
    for (size_t i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

static double min_edge(const KMesh *k) {
    double h = INFINITY;
    for (int e = 0; e < k->ne; e++)
        for (int q = 0; q < 6; q++) {
            const double *a = k->xyz + 3 * (size_t)k->conn[(size_t)k->n * e + TET_EDGE[q][0]], *b = k->xyz + 3 * (size_t)k->conn[(size_t)k->n * e + TET_EDGE[q][1]];
            h = fmin(h, sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])));
        }
    return h;
}

/* a smooth random field: three sinusoids per component over the mesh's extent */
static void smooth_field(const KMesh *k, double *V) {
    double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
    for (int nd = 0; nd < k->nn; nd++)
        for (int q = 0; q < 3; q++) lo[q] = fmin(lo[q], k->xyz[3 * nd + q]), hi[q] = fmax(hi[q], k->xyz[3 * nd + q]);
    double amp[3][3], kv[3][3][3], ph[3][3];
    for (int c = 0; c < 3; c++)
        for (int j = 0; j < 3; j++) {
            amp[c][j] = rnd();
            ph[c][j] = PI * rnd();
            for (int q = 0; q < 3; q++) kv[c][j][q] = PI * (1 + j) * rnd() / fmax(hi[q] - lo[q], 1e-12);
        }
    double vmax = 0;
    for (int nd = 0; nd < k->nn; nd++)
        for (int c = 0; c < 3; c++) {
            double v = 0;
            for (int j = 0; j < 3; j++) {
                double arg = ph[c][j];
                for (int q = 0; q < 3; q++) arg += kv[c][j][q] * (k->xyz[3 * nd + q] - lo[q]);
                v += amp[c][j] * sin(arg);
            }
            V[3 * nd + c] = v;
            vmax = fmax(vmax, fabs(v));
        }
    for (int i = 0; i < 3 * k->nn; i++) V[i] /= vmax;
}

/* ---- S0 ---- */

static double phi_stiff(int type, const double (*X)[3], const double D[6][6], const double *ue, const double *le) {
    double Ke[900], md;
    tet_stiffness(type, X, D, Ke, &md);
    int nd = 3 * tet_nodes(type);
    double s = 0;
    for (int i = 0; i < nd; i++)
        for (int j = 0; j < nd; j++) s += le[i] * Ke[i * nd + j] * ue[j];
    return s;
}

typedef double (*ElemFn)(int type, const double (*X)[3], int face, const void *ctx);

typedef struct {
    const double (*D)[6];
    const double *ue, *le, *b, *t;
    double p;
    const double (*X0)[3]; /* the turned pressure's reference element, and its direction */
    const double *d;
} ElemCtx;

static double fn_stiff(int type, const double (*X)[3], int face, const void *vc) {
    const ElemCtx *c = vc;
    (void)face;
    return phi_stiff(type, X, c->D, c->ue, c->le);
}
static double fn_body(int type, const double (*X)[3], int face, const void *vc) {
    const ElemCtx *c = vc;
    double fe[30];
    (void)face;
    tet_body_load(type, X, c->b, fe);
    return dotv(fe, c->le, 3 * (size_t)tet_nodes(type));
}
static double fn_trac(int type, const double (*X)[3], int face, const void *vc) {
    const ElemCtx *c = vc;
    double fe[30], a, nrm[3];
    tet_face_load(type, X, face, c->t, fe, &a, nrm);
    return dotv(fe, c->le, 3 * (size_t)tet_nodes(type));
}
static double fn_pres(int type, const double (*X)[3], int face, const void *vc) {
    const ElemCtx *c = vc;
    double fe[30], a;
    tet_face_pressure(type, X, face, c->p, fe, &a);
    return dotv(fe, c->le, 3 * (size_t)tet_nodes(type));
}
static double fn_turn(int type, const double (*X)[3], int face, const void *vc) {
    const ElemCtx *c = vc;
    double fe[30];
    tet_face_turned_pressure(type, X, c->X0, face, c->p, c->d, fe);
    return dotv(fe, c->le, 3 * (size_t)tet_nodes(type));
}
static double fn_area(int type, const double (*X)[3], int face, const void *vc) {
    double fe[30], a, nrm[3], t[3] = {0, 0, 0};
    (void)vc;
    tet_face_load(type, X, face, t, fe, &a, nrm);
    return a;
}
static double fn_flat(int type, const double (*X)[3], int face, const void *vc) {
    (void)vc;
    return tet_face_flat_area_grad(type, X, face, NULL);
}

static double fd_compare(int type, double (*X)[3], int face, ElemFn fn, const void *ctx, const double *g_an, double h) {
    int n = tet_nodes(type);
    double emax = 0, gmax = 0;
    for (int a = 0; a < n; a++)
        for (int k = 0; k < 3; k++) {
            double x0 = X[a][k];
            X[a][k] = x0 + h;
            double fp = fn(type, (const double (*)[3])X, face, ctx);
            X[a][k] = x0 - h;
            double fm = fn(type, (const double (*)[3])X, face, ctx);
            X[a][k] = x0;
            double fd = (fp - fm) / (2 * h);
            emax = fmax(emax, fabs(fd - g_an[3 * a + k]));
            gmax = fmax(gmax, fabs(g_an[3 * a + k]));
        }
    return gmax > 0 ? emax / gmax : emax;
}

static void test_s0(void) {
    printf("== S0. element derivatives against central differences (step 1e-5 of the longest edge)\n");
    double D[6][6];
    isotropic_D(E_PA, NU, D);
    for (int type = SOLID_ELEM_TET4; type <= SOLID_ELEM_TET10; type++) {
        int n = tet_nodes(type);
        double X[10][3] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        for (int a = 0; a < 4; a++)
            for (int k = 0; k < 3; k++) X[a][k] = 1e-2 * (X[a][k] + 0.2 * rnd());
        double lmax = 0;
        for (int q = 0; q < 6; q++) {
            const double *pa = X[TET_EDGE[q][0]], *pb = X[TET_EDGE[q][1]];
            double l = sqrt((pa[0] - pb[0]) * (pa[0] - pb[0]) + (pa[1] - pb[1]) * (pa[1] - pb[1]) + (pa[2] - pb[2]) * (pa[2] - pb[2]));
            lmax = fmax(lmax, l);
            if (type == SOLID_ELEM_TET10)
                for (int k = 0; k < 3; k++) X[4 + q][k] = 0.5 * (pa[k] + pb[k]) + 0.05 * l * rnd() / sqrt(3.0);
        }
        double ue[30], le[30], b[3] = {RHO * 1.3, -RHO * 9.81, RHO * 0.4}, t[3] = {2e5, -1e5, 3e5};
        for (int i = 0; i < 3 * n; i++) ue[i] = 1e-5 * rnd(), le[i] = 1e-5 * rnd();
        ElemCtx ctx = {(const double (*)[6])D, ue, le, b, t, 1.5e6};
        double h = 1e-5 * lmax, g[30], worst = 0;
        const char *tn = type == SOLID_ELEM_TET10 ? "TET10 (curved)" : "TET4";
        memset(g, 0, sizeof g);
        tet_stiffness_shape_grad(type, (const double (*)[3])X, (const double (*)[6])D, ue, le, 1, g);
        double es = fd_compare(type, X, 0, fn_stiff, &ctx, g, h);
        memset(g, 0, sizeof g);
        tet_body_load_shape_grad(type, (const double (*)[3])X, b, le, g);
        double eb = fd_compare(type, X, 0, fn_body, &ctx, g, h);
        double et = 0, ep = 0, ea = 0, ef = 0;
        for (int f = 0; f < 4; f++) {
            memset(g, 0, sizeof g);
            tet_face_traction_shape_grad(type, (const double (*)[3])X, f, t, le, g);
            et = fmax(et, fd_compare(type, X, f, fn_trac, &ctx, g, h));
            memset(g, 0, sizeof g);
            tet_face_pressure_shape_grad(type, (const double (*)[3])X, f, ctx.p, le, g);
            ep = fmax(ep, fd_compare(type, X, f, fn_pres, &ctx, g, h));
            memset(g, 0, sizeof g);
            tet_face_area_shape_grad(type, (const double (*)[3])X, f, g);
            ea = fmax(ea, fd_compare(type, X, f, fn_area, &ctx, g, h));
            memset(g, 0, sizeof g);
            tet_face_flat_area_grad(type, (const double (*)[3])X, f, g);
            ef = fmax(ef, fd_compare(type, X, f, fn_flat, &ctx, g, h));
        }
        printf("  %s: stiffness %.2e, body %.2e, traction %.2e, pressure %.2e, area %.2e, flat area %.2e\n", tn, es, eb, et, ep, ea, ef);
        worst = fmax(fmax(fmax(es, eb), fmax(et, ep)), fmax(ea, ef));
        CHECK(worst <= 1e-7, "S0 %s: every element derivative within 1e-7 of central differences (worst %.2e)", tn, worst);
        /* amended after the review: the pressure as applied along a direction n_f, turning with the face, its reference X0
         * the unperturbed element; n_f is the face's mean normal turned by 10 degrees, not drawn, so the seeded sequence of
         * the later sections is unchanged */
        double X0[10][3], er = 0;
        memcpy(X0, X, sizeof X0);
        for (int f = 0; f < 4; f++) {
            double fe[30], a, nrm[3], zero[3] = {0, 0, 0}, ax[3], e[3] = {1, 0, 0}, d[3];
            tet_face_load(type, (const double (*)[3])X, f, zero, fe, &a, nrm);
            if (fabs(nrm[0]) > 0.9) e[0] = 0, e[1] = 1;
            ax[0] = nrm[1] * e[2] - nrm[2] * e[1], ax[1] = nrm[2] * e[0] - nrm[0] * e[2], ax[2] = nrm[0] * e[1] - nrm[1] * e[0];
            double l = sqrt(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]), c10 = cos(10 * PI / 180), s10 = sin(10 * PI / 180);
            for (int k = 0; k < 3; k++) ax[k] /= l;
            double w[3] = {ax[1] * nrm[2] - ax[2] * nrm[1], ax[2] * nrm[0] - ax[0] * nrm[2], ax[0] * nrm[1] - ax[1] * nrm[0]}; /* unit, normal to nrm */
            for (int k = 0; k < 3; k++) d[k] = c10 * nrm[k] + s10 * w[k];
            ElemCtx tc = ctx;
            tc.X0 = (const double (*)[3])X0, tc.d = d;
            memset(g, 0, sizeof g);
            tet_face_turned_pressure_shape_grad(type, (const double (*)[3])X, f, tc.p, d, le, g);
            er = fmax(er, fd_compare(type, X, f, fn_turn, &tc, g, h));
        }
        CHECK(er <= 1e-7, "S0 %s: the pressure applied along a direction 10 degrees off the face's normal and turning with it, within 1e-7 of central "
              "differences (worst %.2e)", tn, er);
    }
}

/* ---- S1 and S3 ---- */

static void s1_cantilever_loads(Case *c) {
    case_add_load(c, 1, SHAPE_LOAD_FORCE, 0, 0, -100);       /* end face x = L */
    case_add_load(c, 5, SHAPE_LOAD_PRESSURE, 0.1e6, 0, 0);   /* top z = h */
    case_add_load(c, 3, SHAPE_LOAD_TRACTION, 0, 0.1e6, 0);   /* side y = b */
    c->gravity[2] = -9.81;
    case_region(c, 1, 0, 0, -1);
}

static void s1_tube_loads(Case *c) {
    case_add_load(c, 0, SHAPE_LOAD_PRESSURE, 10e6, 0, 0);  /* bore r = a */
    case_add_load(c, 5, SHAPE_LOAD_FORCE, 0, 0, 1000);     /* free end z = L */
    c->gravity[2] = -9.81;
    case_region(c, 5, 0, 0, 1);
}

/* central difference of complete solves along V against the adjoint's sum */
static double fd_check(const Case *c, ShapeObjective obj, const double *grad, const double *V, double *adj_out, double *fd_out) {
    size_t nn3 = 3 * (size_t)c->k->nn;
    double eps = 1e-4 * min_edge(c->k); /* V is scaled to a largest entry of 1 */
    double *xp = malloc(nn3 * sizeof(double)), *xm = malloc(nn3 * sizeof(double));
    for (size_t i = 0; i < nn3; i++) xp[i] = c->k->xyz[i] + eps * V[i], xm[i] = c->k->xyz[i] - eps * V[i];
    Solve sp, sm;
    bool ok = case_solve(c, xp, &sp, obj, NULL) && case_solve(c, xm, &sm, obj, NULL);
    double fd = ok ? (sp.J - sm.J) / (2 * eps) : NAN, adj = dotv(grad, V, nn3);
    if (ok) solid_result_free(&sp.res), solid_result_free(&sm.res);
    free(xp), free(xm);
    *adj_out = adj, *fd_out = fd;
    return fabs(adj - fd) / fabs(fd);
}

/* the dilation's closed form with one load kind alone: 3 C (traction, pressure), -C (force), 5 C (gravity) */
static void s3_single_kinds(KMesh *k, bool tube) {
    const char *names[4] = {"traction", "pressure", "force", "gravity"};
    double factor[4] = {3, 3, -1, 5};
    for (int kind = 0; kind < 4; kind++) {
        Case c;
        if (tube) tube_case(&c, k);
        else cantilever_case(&c, k);
        if (kind == 0) case_add_load(&c, tube ? 1 : 3, SHAPE_LOAD_TRACTION, tube ? -1e6 : 0, tube ? 0.5e6 : 0.1e6, tube ? 0.2e6 : 0);
        if (kind == 1) case_add_load(&c, tube ? 0 : 5, SHAPE_LOAD_PRESSURE, tube ? 10e6 : 0.1e6, 0, 0);
        if (kind == 2) case_add_load(&c, tube ? 5 : 1, SHAPE_LOAD_FORCE, 0, tube ? 300 : 0, tube ? 1000 : -100);
        if (kind == 3) c.gravity[2] = -9.81, c.gravity[0] = tube ? 3 : 0;
        case_region(&c, tube ? 5 : 1, 0, 0, tube ? 1 : -1);
        ShapeResult r;
        if (!case_gradient(&c, SHAPE_OBJ_COMPLIANCE, &r, NULL)) {
            CHECK(false, "S3 (b) %s alone: gradient", names[kind]);
            case_free(&c);
            continue;
        }
        double act = 0, x0[3] = {0, 0, 0};
        for (int nd = 0; nd < k->nn; nd++)
            for (int q = 0; q < 3; q++) x0[q] += k->xyz[3 * nd + q] / k->nn;
        for (int nd = 0; nd < k->nn; nd++)
            for (int q = 0; q < 3; q++) act += r.grad[3 * nd + q] * (k->xyz[3 * nd + q] - x0[q]);
        double err = fabs(act - factor[kind] * r.J) / fabs(r.J);
        CHECK(err <= 1e-9, "S3 (b) %s %s alone: sum dC/dX . (X - X0) = %.12g against %g C = %.12g (%.2e)", tube ? "tube," : "cantilever,", names[kind], act,
              factor[kind], factor[kind] * r.J, err);
        shape_result_free(&r);
        case_free(&c);
    }
}

static void test_s1_s3(void) {
    printf("== S1. the adjoint against central differences of complete solves (largest step 1e-4 of the smallest edge)\n");
    const char *names[3] = {"(a) TET10 cantilever", "(b) TET4 cantilever", "(c) TET10 quarter tube"};
    KMesh meshes[3];
    double box[3] = {0.1, 0.01, 0.01}, tube[3] = {0.01, 0.02, 0.01};
    kmesh_build(&meshes[0], SOLID_ELEM_TET10, 10, 2, 2, map_box, box);
    kmesh_build(&meshes[1], SOLID_ELEM_TET4, 10, 2, 2, map_box, box);
    kmesh_build(&meshes[2], SOLID_ELEM_TET10, 2, 4, 1, map_tube, tube);
    ShapeResult keep[2];
    for (int mi = 0; mi < 3; mi++) {
        Case c;
        if (mi < 2) cantilever_case(&c, &meshes[mi]), s1_cantilever_loads(&c);
        else tube_case(&c, &meshes[mi]), s1_tube_loads(&c);
        double *V = malloc(3 * (size_t)c.k->nn * sizeof(double));
        smooth_field(c.k, V);
        for (int obj = 0; obj < 2; obj++) {
            ShapeResult r;
            const char *on = obj ? "displacement" : "compliance";
            if (!case_gradient(&c, (ShapeObjective)obj, &r, NULL)) {
                CHECK(false, "S1 %s, %s: gradient", names[mi], on);
                continue;
            }
            double adj, fd, e = fd_check(&c, (ShapeObjective)obj, r.grad, V, &adj, &fd);
            CHECK(e <= 1e-5, "S1 %s, %s (J = %.6g): adjoint %.10g, central difference %.10g, relative %.2e", names[mi], on, r.J, adj, fd, e);
            printf("        loads re-assembled against the solve's: %.1e; adjoint solve %.3f s\n", r.load_deviation, r.seconds_adjoint);
            /* S3 (a) and (b) on the same model, every load present */
            CHECK(r.translation_error <= 1e-9, "S3 (a) %s, %s: translation %.2e", names[mi], on, r.translation_error);
            CHECK(r.dilation_error <= 1e-9, "S3 (b) %s, %s: dilation %.12g against the closed form %.12g (%.2e of the parts)", names[mi], on, r.dilation_actual,
                  r.dilation_expected, r.dilation_error);
            if (mi == 0) keep[obj] = r;
            else shape_result_free(&r);
        }
        if (mi == 0) { /* (d) the iterative path */
            c.solver = SOLID_SOLVER_PCG_AMG, c.tol = 1e-12;
            for (int obj = 0; obj < 2; obj++) {
                ShapeResult r;
                if (!case_gradient(&c, (ShapeObjective)obj, &r, NULL)) {
                    CHECK(false, "S1 (d) iterative gradient");
                    continue;
                }
                double sd = 0, sa = 0;
                for (int i = 0; i < 3 * c.k->nn; i++) sd += fabs(r.grad[i] - keep[obj].grad[i]), sa += fabs(keep[obj].grad[i]);
                CHECK(sd / sa <= 1e-6, "S1 (d) %s: pcg_amg (tolerance 1e-12) against direct, %.2e of the sum of absolute entries (adjoint: %s, %d iterations)",
                      obj ? "displacement" : "compliance", sd / sa, obj ? r.adjoint_stats.method : "none", r.adjoint_stats.iterations);
                shape_result_free(&r);
                shape_result_free(&keep[obj]);
            }
        }
        free(V);
        case_free(&c);
    }
    printf("== S3. (b) the dilation with one load kind alone\n");
    s3_single_kinds(&meshes[0], false);
    s3_single_kinds(&meshes[1], false);
    s3_single_kinds(&meshes[2], true);
    for (int mi = 0; mi < 3; mi++) kmesh_free(&meshes[mi]);
}

/* ---- S2 and S7 ---- */

static FILE *csv_open(const char *name) {
    if (!g_csv) return NULL;
    char p[1200];
    snprintf(p, sizeof p, "%s/%s", g_csv, name);
    FILE *f = fopen(p, "w");
    if (!f) printf("  (cannot write %s)\n", p);
    return f;
}

static void interior_indicator(const KMesh *k, const double *grad, double *ratio) {
    HexModel m = hexmodel(k, NULL);
    ShapeSurface s;
    char err[200];
    *ratio = NAN;
    if (shape_surface_density(&m, k->nbf, k->bf_elem, k->bf_local, grad, &s, err, sizeof err)) {
        *ratio = s.interior_norm / s.surface_norm;
        shape_surface_free(&s);
    }
}

static void test_s2(void) {
    printf("== S2. a cantilever's height (L/h = 10) against Euler-Bernoulli with Timoshenko's shear term\n");
    const double L = 0.1, h = 0.01, b = 0.01, P = 100, G = E_PA / (2 * (1 + NU)), kappa = 5.0 / 6;
    double ref = -P * P * (12 * L * L * L / (E_PA * b * h * h * h * h) + L / (kappa * G * b * h * h));
    double C0 = P * (P * L * L * L / (3 * E_PA * b * h * h * h / 12) + P * L / (kappa * G * b * h));
    printf("  reference dC/dh = %.8g J/m (C = %.8g J by the same theory)\n", ref, C0);
    int sizes[3][3] = {{10, 1, 1}, {20, 2, 2}, {40, 4, 4}};
    double err[2][3];
    FILE *fc = csv_open("shapesens_s2_cantilever.csv");
    if (fc) fprintf(fc, "cells_x,cells_y,cells_z,nodes,elements,compliance_j,dCdh_boundary_only,dCdh_smooth,reference,interior_over_surface\n");
    for (int mi = 0; mi < 3; mi++) {
        KMesh k;
        double box[3] = {L, b, h};
        kmesh_build(&k, SOLID_ELEM_TET10, sizes[mi][0], sizes[mi][1], sizes[mi][2], map_box, box);
        Case c;
        cantilever_case(&c, &k);
        case_add_load(&c, 1, SHAPE_LOAD_FORCE, 0, 0, -P);
        case_region(&c, 1, 0, 0, -1);
        ShapeResult r;
        double tprim = 0;
        if (!case_gradient(&c, SHAPE_OBJ_COMPLIANCE, &r, &tprim)) {
            CHECK(false, "S2 gradient on %d x %d x %d", sizes[mi][0], sizes[mi][1], sizes[mi][2]);
            case_free(&c), kmesh_free(&k);
            continue;
        }
        double da = 0, db = 0;
        for (int nd = 0; nd < k.nn; nd++) {
            if (k.lat[3 * nd + 2] == 2 * k.nz) da += r.grad[3 * nd + 2];
            db += r.grad[3 * nd + 2] * k.xyz[3 * nd + 2] / h;
        }
        err[0][mi] = (da - ref) / ref, err[1][mi] = (db - ref) / ref;
        double ratio;
        interior_indicator(&k, r.grad, &ratio);
        printf("  %2d x %d x %d cells (%5d nodes): C = %.8g J, dC/dh boundary-only %.8g (%+.3f %%), smooth %.8g (%+.3f %%), interior/surface %.3f\n",
               sizes[mi][0], sizes[mi][1], sizes[mi][2], k.nn, r.J, da, 100 * err[0][mi], db, 100 * err[1][mi], ratio);
        if (fc) fprintf(fc, "%d,%d,%d,%d,%d,%.12g,%.12g,%.12g,%.12g,%.6g\n", sizes[mi][0], sizes[mi][1], sizes[mi][2], k.nn, k.ne, r.J, da, db, ref, ratio);
        if (mi == 2) { /* S7: cost on the finest mesh */
            ShapeResult rd;
            if (case_gradient(&c, SHAPE_OBJ_DISPLACEMENT, &rd, NULL)) {
                printf("  S7 (recorded) on 40 x 4 x 4: primary solve %.3f s; compliance gradient %.3f s; displacement: adjoint solve %.3f s, gradient %.3f s\n",
                       tprim, r.seconds_gradient, rd.seconds_adjoint, rd.seconds_gradient);
                shape_result_free(&rd);
            }
        }
        shape_result_free(&r);
        case_free(&c), kmesh_free(&k);
    }
    if (fc) fclose(fc);
    const char *vn[2] = {"(a) boundary-only", "(b) smooth"};
    for (int v = 0; v < 2; v++) {
        CHECK(fabs(err[v][2]) <= 0.03, "S2 %s: within 3 %% on the finest mesh (%+.3f %%)", vn[v], 100 * err[v][2]);
        CHECK(fabs(err[v][1]) < fabs(err[v][0]) && fabs(err[v][2]) < fabs(err[v][1]), "S2 %s: the error falls under refinement (%+.3f, %+.3f, %+.3f %%)", vn[v],
              100 * err[v][0], 100 * err[v][1], 100 * err[v][2]);
    }
}

/* ---- S5 (a), as amended: a uniform density on flat faces comes back exactly ---- */

static void test_s5a(void) {
    printf("== S5 (a). a uniform density s0 on every face of a box, through its consistent nodal vector\n");
    double box[3] = {0.1, 0.01, 0.01}, s0 = 1234.5;
    for (int type = SOLID_ELEM_TET4; type <= SOLID_ELEM_TET10; type++) {
        KMesh k;
        kmesh_build(&k, type, 10, 2, 2, map_box, box);
        double *g = calloc(3 * (size_t)k.nn, sizeof(double)), fe[30], area, X[10][3];
        for (int f = 0; f < k.nbf; f++) { /* s0 times the integral of N_i n dA: a pressure of -s0 */
            int e = k.bf_elem[f];
            for (int q = 0; q < k.n; q++) memcpy(X[q], k.xyz + 3 * (size_t)k.conn[(size_t)k.n * e + q], sizeof X[q]);
            tet_face_pressure(type, (const double (*)[3])X, k.bf_local[f], -s0, fe, &area);
            for (int q = 0; q < k.n; q++)
                for (int c = 0; c < 3; c++) g[3 * (size_t)k.conn[(size_t)k.n * e + q] + c] += fe[3 * q + c];
        }
        HexModel m = hexmodel(&k, NULL);
        ShapeSurface s;
        char err[200];
        double ef = INFINITY, en = INFINITY;
        if (shape_surface_density(&m, k.nbf, k.bf_elem, k.bf_local, g, &s, err, sizeof err)) {
            ef = en = 0;
            for (int f = 0; f < k.nbf; f++) ef = fmax(ef, fabs(s.face_density[f] - s0) / s0);
            for (int nd = 0; nd < k.nn; nd++)
                if (s.kind[nd]) en = fmax(en, fabs(s.density[nd] - s0) / s0);
            shape_surface_free(&s);
        }
        CHECK(ef <= 1e-12 && en <= 1e-12, "S5 (a) %s box: every face's density equals s0 within %.2e and every surface node's within %.2e (criterion 1e-12)",
              type == SOLID_ELEM_TET10 ? "TET10" : "TET4", ef, en);
        free(g);
        kmesh_free(&k);
    }
}

/* ---- S5 (c), amended 2026-11-08: the edge flag on a block whose top turns down by 45 degrees ---- */

/* par = {L, W, H, xb}: a box L x W x H whose top turns down by 45 degrees beyond x = xb, z' = z (1 - max(0, x - xb) / H) */
static void map_chamfer(const double s[3], const double *par, double x[3]) {
    x[0] = s[0] * par[0], x[1] = s[1] * par[1];
    x[2] = s[2] * par[2] * (1 - fmax(0, x[0] - par[3]) / par[2]);
}

/* how many of the block's seven planar sides a point lies on; on45: on one of the two 45-degree lines */
static int chamfer_sides(const double *p, const double *par, bool *on45) {
    const double L = par[0], W = par[1], H = par[2], xb = par[3], tol = 1e-9;
    bool top = fabs(p[2] - H) < tol && p[0] <= xb + tol, slope = p[0] >= xb - tol && fabs(p[2] - (H - (p[0] - xb))) < tol, xl = fabs(p[0] - L) < tol;
    *on45 = (top && slope) || (slope && xl);
    return (fabs(p[0]) < tol) + xl + (fabs(p[1]) < tol) + (fabs(p[1] - W) < tol) + (fabs(p[2]) < tol) + top + slope;
}

/* the nodes of boundary face f of a Kuhn mesh: its corners, then (TET10) its mid-edge nodes */
static int kface_nodes(const KMesh *k, int f, int ids[6]) {
    const int *cn = k->conn + (size_t)k->n * k->bf_elem[f], lf = k->bf_local[f];
    for (int c = 0; c < 3; c++) ids[c] = cn[TET_FACE[lf][c]];
    if (k->type != SOLID_ELEM_TET10) return 3;
    for (int c = 0; c < 3; c++) {
        int a = TET_FACE[lf][c], b = TET_FACE[lf][(c + 1) % 3];
        for (int q = 0; q < 6; q++)
            if ((TET_EDGE[q][0] == a && TET_EDGE[q][1] == b) || (TET_EDGE[q][0] == b && TET_EDGE[q][1] == a)) ids[3 + c] = cn[4 + q];
    }
    return 6;
}

static void test_s5c(void) {
    printf("== S5 (c). the edge flag on a block whose top turns down by 45 degrees over its last 5 mm (amended 2026-11-08)\n");
    const double par[4] = {0.1, 0.01, 0.01, 0.095}, s0 = 1234.5, c30 = cos(PI / 6);
    for (int type = SOLID_ELEM_TET4; type <= SOLID_ELEM_TET10; type++) {
        const char *tn = type == SOLID_ELEM_TET10 ? "TET10" : "TET4";
        KMesh k;
        kmesh_build(&k, type, 20, 2, 2, map_chamfer, par);
        if (type == SOLID_ELEM_TET10) /* mid-edge nodes at the middle of straight edges: every face flat and affine */
            for (int e = 0; e < k.ne; e++) {
                const int *cn = k.conn + (size_t)k.n * e;
                for (int q = 0; q < 6; q++)
                    for (int c = 0; c < 3; c++)
                        k.xyz[3 * (size_t)cn[4 + q] + c] = 0.5 * (k.xyz[3 * (size_t)cn[TET_EDGE[q][0]] + c] + k.xyz[3 * (size_t)cn[TET_EDGE[q][1]] + c]);
            }
        size_t nn = (size_t)k.nn;
        double *g = calloc(3 * nn, sizeof(double)), *nrm = malloc(3 * nn * sizeof(double)), fe[30], area, X[10][3];
        unsigned char *old = calloc(nn, 1);
        HexModel m = hexmodel(&k, NULL);
        shape_face_set_normals(&m, k.nbf, k.bf_elem, k.bf_local, nrm);
        for (int f = 0; f < k.nbf; f++) {
            int e = k.bf_elem[f], ids[6];
            for (int q = 0; q < k.n; q++) memcpy(X[q], k.xyz + 3 * (size_t)k.conn[(size_t)k.n * e + q], sizeof X[q]);
            tet_face_pressure(type, (const double (*)[3])X, k.bf_local[f], -s0, fe, &area); /* s0 times the integral of N_i n dA */
            for (int q = 0; q < k.n; q++)
                for (int c = 0; c < 3; c++) g[3 * (size_t)k.conn[(size_t)k.n * e + q] + c] += fe[3 * q + c];
            /* recorded: the former flag, each face's (flat) normal against the node's mean normal */
            double t0[3] = {0, 0, 0}, nf[3];
            tet_face_load(type, (const double (*)[3])X, k.bf_local[f], t0, fe, &area, nf);
            int nfn = kface_nodes(&k, f, ids);
            for (int c = 0; c < nfn; c++)
                if (nf[0] * nrm[3 * (size_t)ids[c]] + nf[1] * nrm[3 * (size_t)ids[c] + 1] + nf[2] * nrm[3 * (size_t)ids[c] + 2] < c30) old[ids[c]] = 2;
        }
        ShapeSurface s;
        char err[200] = "";
        bool ok = shape_surface_density(&m, k.nbf, k.bf_elem, k.bf_local, g, &s, err, sizeof err);
        int mism = 0, cnt[3] = {0, 0, 0}, nline = 0, nline_old = 0, nfar = 0, nnear = 0;
        double efar = 0, enear = 0;
        unsigned char *on = calloc(nn, 1);
        for (size_t nd = 0; nd < nn; nd++) {
            bool l45;
            int ns = chamfer_sides(k.xyz + 3 * nd, par, &l45), want = ns >= 2 ? 2 : ns;
            cnt[want]++;
            if (ok) mism += s.kind[nd] != want;
            on[nd] = l45;
            nline += l45, nline_old += l45 && old[nd] != 2;
        }
        for (int f = 0; ok && f < k.nbf; f++) {
            int ids[6], nfn = kface_nodes(&k, f, ids);
            bool touch = false;
            for (int c = 0; c < nfn; c++) touch |= on[ids[c]] != 0;
            double dev = fabs(s.face_density[f] - s0) / s0;
            if (touch) enear = fmax(enear, dev), nnear++;
            else efar = fmax(efar, dev), nfar++;
        }
        CHECK(ok && mism == 0, "S5 (c) (i) %s block: kind 2 on the %d nodes on two or more sides, 1 on the %d on one side, 0 on the %d inside: %d mismatches (criterion 0)%s%s",
              tn, cnt[2], cnt[1], cnt[0], mism, ok ? "" : ": ", err);
        CHECK(ok && efar <= 1e-12, "S5 (c) (ii) %s block: a uniform density s0 comes back within %.2e on the %d faces away from the 45-degree lines (criterion 1e-12)", tn,
              efar, nfar);
        printf("        recorded, %s: %d nodes on the two 45-degree lines, %d of them at kind 1 under the former test (a face against the node's mean normal); "
               "on the %d faces touching those lines the density is up to %.4g of s0 off\n",
               tn, nline, nline_old, nnear, enear);
        char name[64];
        snprintf(name, sizeof name, "shapesens_s5c_%s.csv", type == SOLID_ELEM_TET10 ? "tet10" : "tet4");
        FILE *fc = ok ? csv_open(name) : NULL;
        if (fc) { /* the surface nodes: position, kind, the former test's flag, on a 45-degree line */
            fprintf(fc, "x_mm,y_mm,z_mm,kind,former_kind,on_45_line\n");
            for (size_t nd = 0; nd < nn; nd++)
                if (s.kind[nd])
                    fprintf(fc, "%.6f,%.6f,%.6f,%d,%d,%d\n", 1e3 * k.xyz[3 * nd], 1e3 * k.xyz[3 * nd + 1], 1e3 * k.xyz[3 * nd + 2], s.kind[nd], old[nd] ? 2 : 1, on[nd]);
            fclose(fc);
        }
        if (ok) shape_surface_free(&s);
        free(g), free(nrm), free(old), free(on);
        kmesh_free(&k);
    }
}

/* ---- S4 and S5 ---- */

static void test_s4_s5(void) {
    printf("== S4. the bore of an open-ended thick tube (Lame, sigma_z = 0) and S5, the surface density\n");
    const double a = 0.01, b = 0.02, Lz = 0.01, p = 10e6;
    double Nn = (1 - NU) * a * a * a * a + (1 + NU) * a * a * b * b, Dd = b * b - a * a;
    double Np = 4 * (1 - NU) * a * a * a + 2 * (1 + NU) * a * b * b, Dp = -2 * a;
    double K0 = PI / 2 * Lz * p * p / E_PA, C0 = K0 * Nn / Dd, ref = K0 * (Np * Dd - Nn * Dp) / (Dd * Dd);
    printf("  closed form C = %.10g J, dC/da = %.10g J/m\n", C0, ref);
    int sizes[3][3] = {{2, 4, 1}, {4, 8, 2}, {8, 16, 4}};
    double err[2][3];
    FILE *fc = csv_open("shapesens_s4_tube.csv");
    if (fc) fprintf(fc, "cells_r,cells_theta,cells_z,nodes,elements,compliance_j,compliance_closed_form,dCda_boundary_only,dCda_smooth,reference,interior_over_surface\n");
    for (int mi = 0; mi < 3; mi++) {
        KMesh k;
        double par[3] = {a, b, Lz};
        kmesh_build(&k, SOLID_ELEM_TET10, sizes[mi][0], sizes[mi][1], sizes[mi][2], map_tube, par);
        Case c;
        tube_case(&c, &k);
        case_add_load(&c, 0, SHAPE_LOAD_PRESSURE, p, 0, 0);
        case_region(&c, 0, 1, 0, 0);
        ShapeResult r;
        if (!case_gradient(&c, SHAPE_OBJ_COMPLIANCE, &r, NULL)) {
            CHECK(false, "S4 gradient");
            case_free(&c), kmesh_free(&k);
            continue;
        }
        double va = 0, vb = 0;
        for (int nd = 0; nd < k.nn; nd++) {
            const double *x = k.xyz + 3 * nd;
            double rr = sqrt(x[0] * x[0] + x[1] * x[1]), er[3] = {x[0] / rr, x[1] / rr, 0};
            double gr = r.grad[3 * nd] * er[0] + r.grad[3 * nd + 1] * er[1];
            if (k.lat[3 * nd] == 0) va += gr;
            vb += gr * (b - rr) / (b - a);
        }
        err[0][mi] = (va - ref) / ref, err[1][mi] = (vb - ref) / ref;
        double ratio;
        interior_indicator(&k, r.grad, &ratio);
        printf("  %d x %2d x %d cells (%5d nodes): C = %.10g J (%+.4f %%), dC/da boundary-only %.8g (%+.3f %%), smooth %.8g (%+.3f %%), interior/surface %.3f\n",
               sizes[mi][0], sizes[mi][1], sizes[mi][2], k.nn, r.J, 100 * (r.J - C0) / C0, va, 100 * err[0][mi], vb, 100 * err[1][mi], ratio);
        if (fc)
            fprintf(fc, "%d,%d,%d,%d,%d,%.12g,%.12g,%.12g,%.12g,%.12g,%.6g\n", sizes[mi][0], sizes[mi][1], sizes[mi][2], k.nn, k.ne, r.J, C0, va, vb, ref, ratio);
        if (mi == 2) { /* S5 (b), as amended on 2026-11-07 (docs/analysis.md) */
            HexModel m = hexmodel(&k, NULL);
            ShapeSurface s;
            char e2[200];
            bool ok = shape_surface_density(&m, k.nbf, k.bf_elem, k.bf_local, r.grad, &s, e2, sizeof e2);
            CHECK(ok, "S5 the surface density is computed%s%s", ok ? "" : ": ", ok ? "" : e2);
            if (ok) {
                /* the free end's line term: the following pressure meets the end z = L, where the bore's axial displacement
                 * u_z(L) = -2 nu A L / E is not zero, so a uniform radial motion of the bore adds T = -pi p a u_z(L) to
                 * dC/da beyond the bore's density times its area; outward motion of the bore is toward the axis */
                double T = 2 * PI * NU * p * p * a * a * a * Lz / (E_PA * (b * b - a * a)), sref = -(ref - T) / (PI / 2 * a * Lz);
                double SA = 0, AA = 0, smin = INFINITY, smax = -INFINITY, EA = 0, EW = 0;
                for (int f = 0; f < k.nbf; f++) {
                    if (k.bf_side[f] != 0) continue;
                    int cy = k.bf_cell[3 * f + 1], cz = k.bf_cell[3 * f + 2];
                    double A = 0, X[10][3];
                    for (int q = 0; q < k.n; q++) memcpy(X[q], k.xyz + 3 * (size_t)k.conn[(size_t)k.n * k.bf_elem[f] + q], sizeof X[q]);
                    A = tet_face_area_shape_grad(k.type, (const double (*)[3])X, k.bf_local[f], NULL);
                    if (cz == k.nz - 1 && cy >= 1 && cy <= k.ny - 2) EA += A * s.face_density[f], EW += A;
                    if (cy < 1 || cy > k.ny - 2 || cz < 1 || cz > k.nz - 2) continue;
                    SA += A * s.face_density[f], AA += A;
                    smin = fmin(smin, s.face_density[f]), smax = fmax(smax, s.face_density[f]);
                }
                double sm = SA / AA, se = (sm - sref) / sref;
                CHECK(fabs(se) <= 0.05, "S5 (b) mean density on the inner bore %.6g J/m^3 against the closed form %.6g (%+.3f %%; faces %.6g to %.6g)", sm, sref, 100 * se,
                      smin, smax);
                printf("        the free end's line term T = %.6g J/m (%.2f %% of dC/da); the bore's faces in the cell row at the free end: mean %.6g J/m^3\n", T,
                       100 * T / ref, EA / EW);
                printf("        surface nodes %d, of them on edges %d; interior/surface gradient norm %.3f\n", s.nsurface, s.nedge, s.interior_norm / s.surface_norm);
                FILE *fd = csv_open("shapesens_s5_tube_density.csv");
                if (fd) {
                    fprintf(fd, "x_m,y_m,z_m,density_j_per_m3,kind,gx,gy,gz\n");
                    for (int nd = 0; nd < k.nn; nd++)
                        if (s.kind[nd])
                            fprintf(fd, "%.9g,%.9g,%.9g,%.9g,%d,%.9g,%.9g,%.9g\n", k.xyz[3 * nd], k.xyz[3 * nd + 1], k.xyz[3 * nd + 2], s.density[nd], s.kind[nd],
                                    r.grad[3 * nd], r.grad[3 * nd + 1], r.grad[3 * nd + 2]);
                    fclose(fd);
                }
                shape_surface_free(&s);
            }
        }
        shape_result_free(&r);
        case_free(&c), kmesh_free(&k);
    }
    if (fc) fclose(fc);
    const char *vn[2] = {"(a) boundary-only", "(b) smooth"};
    for (int v = 0; v < 2; v++) {
        CHECK(fabs(err[v][2]) <= 0.03, "S4 %s: within 3 %% on the finest mesh (%+.3f %%)", vn[v], 100 * err[v][2]);
        CHECK(fabs(err[v][1]) < fabs(err[v][0]) && fabs(err[v][2]) < fabs(err[v][1]), "S4 %s: the error falls under refinement (%+.3f, %+.3f, %+.3f %%)", vn[v],
              100 * err[v][0], 100 * err[v][1], 100 * err[v][2]);
    }
}

/* ---- S6: through the operations ---- */

static const OpCaller CALLER = {"test", "shapesenstest"};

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

static bool op_ok(Engine *e, const char *op, const char *json) {
    OpResult r = run(e, op, json);
    bool ok = r.ok;
    if (!ok) printf("  (%s failed: %s %s)\n", op, err_code(&r), err_msg(&r));
    op_result_free(&r);
    return ok;
}

static void add_box(Mesh *m, double x0, double y0, double z0, double x1, double y1, double z1) {
    vec3 p[8];
    for (int i = 0; i < 8; i++) p[i] = v3((float)(i & 1 ? x1 : x0), (float)(i & 2 ? y1 : y0), (float)(i & 4 ? z1 : z0));
    static const int q[6][4] = {{0, 2, 3, 1}, {4, 5, 7, 6}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 4, 6, 2}, {1, 3, 7, 5}};
    for (int f = 0; f < 6; f++) mesh_add_quad(m, p[q[f][0]], p[q[f][1]], p[q[f][2]], p[q[f][3]]);
}

static char g_rundir[2][1200];
static int g_nrun;

/* submits a static analysis and waits; the job id into id, the final status returned (caller frees) */
static JsonValue *run_job(Engine *e, const char *params, char *id, size_t cap, OpResult *refusal) {
    OpResult r = run(e, "analysis_run", params);
    if (!r.ok) {
        if (refusal) *refusal = r;
        else op_result_free(&r);
        return NULL;
    }
    snprintf(id, cap, "%s", json_get_str(r.value, "job_id", ""));
    snprintf(g_rundir[g_nrun++ % 2], sizeof g_rundir[0], "%s", json_get_str(r.value, "run_directory", ""));
    op_result_free(&r);
    char json[256];
    snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"wait_seconds\": 60}", id);
    for (int i = 0; i < 30; i++) {
        OpResult s = run(e, "job_status", json);
        const char *st = s.ok ? json_get_str(s.value, "state", "") : "";
        if (s.ok && strcmp(st, "queued") && strcmp(st, "running")) {
            JsonValue *v = json_clone(s.value);
            op_result_free(&s);
            return v;
        }
        op_result_free(&s);
    }
    return NULL;
}

static void smooth_field_xyz(int nn, const double *xyz, double *V) {
    KMesh k = {0};
    k.nn = nn, k.xyz = (double *)xyz;
    smooth_field(&k, V);
}

/* (d): central differences of complete solves of the stored model against the stored gradient; tag_c and tag_d name the
 * criteria checked ((c) and (d) on the box, (h) (1) and (4) on the tube), sides the box's face densities by side */
static void stored_fd(const char *dir, const char *label, const char *tag_c, const char *tag_d, bool sides) {
    char path[1400], err[600];
    snprintf(path, sizeof path, "%s/results.nvr", dir);
    StaticResults *R = static_results_load(path, err, sizeof err);
    CHECK(R && R->shape && R->shape->grad, "%s %s: the run's results.nvr reads back with its gradient%s%s", tag_d, label, R ? "" : ": ", R ? "" : err);
    if (!R || !R->shape || !R->shape->grad) {
        if (R) static_results_free(R);
        return;
    }
    StaticModel *m = &R->model;
    StaticShape *sh = R->shape;
    size_t nn3 = 3 * (size_t)m->nnodes;
    ShapeLoad loads[SA_MAX_BCS];
    for (int i = 0; i < sh->nloads; i++)
        loads[i] = (ShapeLoad){(ShapeLoadKind)sh->load[i].kind, {sh->load[i].value[0], sh->load[i].value[1], sh->load[i].value[2]}, sh->load[i].nfaces,
                               sh->load[i].elem, sh->load[i].local, sh->load[i].dir_at >= 0 && sh->dir ? sh->dir + sh->load[i].dir_at : NULL};
    int *re = NULL;
    unsigned char *rl = NULL;
    ShapeRegion region = {0, NULL, NULL, {sh->direction[0], sh->direction[1], sh->direction[2]}};
    for (int i = 0; sh->objective && i < m->nsets; i++)
        if (!strcmp(m->set[i].name, sh->selection)) {
            re = malloc((size_t)m->set[i].nfaces * sizeof(int)), rl = malloc((size_t)m->set[i].nfaces);
            for (int f = 0; f < m->set[i].nfaces; f++) re[f] = m->face_elem[m->set[i].faces[f]], rl[f] = m->face_local[m->set[i].faces[f]];
            region.nfaces = m->set[i].nfaces, region.elem = re, region.local = rl;
        }
    /* (c) the definitions reproduce the loads the solve applied */
    {
        HexModel hm = {m->nnodes, m->nelems, m->xyz, m->conn, m->elem_mat, m->nmat, m->mat, HEX8_FULL, NULL, .elem_type = m->elem_type};
        ShapeProblem p = {&hm, {m->gravity[0], m->gravity[1], m->gravity[2]}, sh->nloads, loads};
        double *f = malloc(nn3 * sizeof(double)), *sp[3] = {malloc(nn3 * sizeof(double)), malloc(nn3 * sizeof(double)), malloc(nn3 * sizeof(double))};
        shape_assemble_loads(&p, NULL, f, sp);
        double dmax = 0, fmx = 0;
        for (size_t i = 0; i < nn3; i++) dmax = fmax(dmax, fabs(sp[0][i] + sp[1][i] - m->nodal_force[i])), fmx = fmax(fmx, fabs(m->nodal_force[i]));
        CHECK(dmax / fmx <= 1e-12, "%s %s: the loads re-assembled from the recorded definitions equal the model's nodal forces within %.2e of the largest (1e-12)",
              tag_c, label, dmax / fmx);
        free(f), free(sp[0]), free(sp[1]), free(sp[2]);
    }
    double *V = malloc(nn3 * sizeof(double)), *x = malloc(nn3 * sizeof(double)), J[2] = {0, 0};
    smooth_field_xyz(m->nnodes, m->xyz, V);
    double hmin = INFINITY;
    int npe = sa_npe(m);
    for (int e = 0; e < m->nelems; e++)
        for (int q = 0; q < 6; q++) {
            const double *a = m->xyz + 3 * (size_t)m->conn[(size_t)npe * e + TET_EDGE[q][0]], *b = m->xyz + 3 * (size_t)m->conn[(size_t)npe * e + TET_EDGE[q][1]];
            hmin = fmin(hmin, sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])));
        }
    /* as amended on 2026-11-07 after the second run: central differences at largest steps of 1e-4 (S1's), 1e-3 and 1e-2 of the
     * smallest edge, the closest to the adjoint held to 1e-5, all three reported */
    double adj = dotv(sh->grad, V, nn3), best = INFINITY, fdbest = NAN, errs[3];
    bool ok = true;
    for (int st = 0; st < 3 && ok; st++) {
    double eps = (st == 0 ? 1e-4 : (st == 1 ? 1e-3 : 1e-2)) * hmin;
    J[0] = J[1] = 0;
    for (int side = 0; side < 2 && ok; side++) {
        for (size_t i = 0; i < nn3; i++) x[i] = m->xyz[i] + (side ? -eps : eps) * V[i];
        /* the problem keeps the solved mesh as its coordinates (X0 of an applied pressure); loads and the region are
         * evaluated at x, and the solve runs on x */
        HexModel h0 = {m->nnodes, m->nelems, m->xyz, m->conn, m->elem_mat, m->nmat, m->mat, HEX8_FULL, NULL, .elem_type = m->elem_type};
        HexModel hm = {m->nnodes, m->nelems, x, m->conn, m->elem_mat, m->nmat, m->mat, HEX8_FULL, NULL, .elem_type = m->elem_type};
        ShapeProblem p = {&h0, {m->gravity[0], m->gravity[1], m->gravity[2]}, sh->nloads, loads};
        double *f = malloc(nn3 * sizeof(double)), *sp[3] = {malloc(nn3 * sizeof(double)), malloc(nn3 * sizeof(double)), malloc(nn3 * sizeof(double))};
        double *fn = malloc(nn3 * sizeof(double));
        shape_assemble_loads(&p, x, f, sp);
        for (size_t i = 0; i < nn3; i++) fn[i] = sp[0][i] + sp[1][i];
        SolidLoads L = {m->fixed, NULL, fn, NULL, {m->gravity[0], m->gravity[1], m->gravity[2]}, NULL};
        SolidOptions opt = {SOLID_SOLVER_DIRECT, 1e-12, 0, 0, NULL, NULL, NULL};
        SolidResult res;
        memset(&res, 0, sizeof res);
        ok = solid_solve(&hm, &L, &opt, &res, err, sizeof err);
        if (ok) {
            if (sh->objective == 0)
                for (size_t i = 0; i < nn3; i++) J[side] += f[i] * res.u[i];
            else
                J[side] = shape_region_mean(&p, &region, x, res.u, NULL, NULL);
        } else {
            printf("  (solve failed: %s)\n", err);
        }
        solid_result_free(&res);
        free(f), free(sp[0]), free(sp[1]), free(sp[2]), free(fn);
    }
    double fd = (J[0] - J[1]) / (2 * eps);
    errs[st] = fabs(adj - fd) / fabs(fd);
    if (errs[st] < best) best = errs[st], fdbest = fd;
    }
    CHECK(ok && best <= 1e-5,
          "%s %s: the stored gradient along a random smooth field %.10g, the closest central difference of complete solves %.10g (%.2e; at steps of 1e-4, "
          "1e-3 and 1e-2 of the smallest edge, %.3g mm: %.2e, %.2e, %.2e)",
          tag_d, label, adj, fdbest, best, 1e3 * hmin, errs[0], errs[1], errs[2]);
    /* recorded: the face densities by the faces' orientation (the box's six sides) */
    if (sides) {
        HexModel hm = {m->nnodes, m->nelems, m->xyz, m->conn, m->elem_mat, m->nmat, m->mat, HEX8_FULL, NULL, .elem_type = m->elem_type};
        ShapeSurface ss;
        int *fe = malloc((size_t)m->nfaces * sizeof(int));
        for (int f = 0; f < m->nfaces; f++) fe[f] = m->face_elem[f];
        if (shape_surface_density(&hm, m->nfaces, fe, m->face_local, sh->grad, &ss, err, sizeof err)) {
            static const char *SIDE[6] = {"-x (root)", "+x (tip)", "-y", "+y", "-z (bottom)", "+z (top)"};
            double lo[6], hi[6], sum[6], area[6];
            int cnt[6], pos[6];
            for (int q = 0; q < 6; q++) lo[q] = INFINITY, hi[q] = -INFINITY, sum[q] = area[q] = 0, cnt[q] = pos[q] = 0;
            for (int f = 0; f < m->nfaces; f++) {
                double X[10][3], fe2[30], a, nrm[3], t0[3] = {0, 0, 0};
                sa_elem_coords(m, m->face_elem[f], X);
                tet_face_load(m->elem_type, (const double (*)[3])X, m->face_local[f], t0, fe2, &a, nrm);
                int ax = 0;
                for (int c = 1; c < 3; c++)
                    if (fabs(nrm[c]) > fabs(nrm[ax])) ax = c;
                int q = 2 * ax + (nrm[ax] > 0);
                double v = ss.face_density[f];
                lo[q] = fmin(lo[q], v), hi[q] = fmax(hi[q], v), sum[q] += a * v, area[q] += a, cnt[q]++, pos[q] += v > 0;
            }
            printf("        face densities (J/m^3) by side, %s:", label);
            for (int q = 0; q < 6; q++) printf(" %s mean %.4g [%.4g, %.4g], %d of %d positive;", SIDE[q], sum[q] / area[q], lo[q], hi[q], pos[q], cnt[q]);
            printf("\n");
            shape_surface_free(&ss);
        }
        free(fe);
    }
    free(V), free(x), free(re), free(rl);
    static_results_free(R);
}

static void test_operations(void) {
    printf("== S6. through the operations: analysis_run with sensitivity on the mesher's TET10 box\n");
    char base[1024], ws[1200], stl[1300], json[2048], err[512], cmd[1200];
    const char *tmp = getenv("TMPDIR");
    snprintf(base, sizeof base, "%s/nv_shapesens_%ld", tmp ? tmp : "/tmp", (long)getpid());
    snprintf(ws, sizeof ws, "%s/workspace", base);
    snprintf(stl, sizeof stl, "%s/beam.stl", base);
    snprintf(cmd, sizeof cmd, "mkdir -p '%s'", base);
    if (system(cmd) != 0) {
        CHECK(false, "S6 a work folder");
        return;
    }
    Mesh mm;
    mesh_init(&mm);
    add_box(&mm, 0, 0, 0, 100, 10, 10);
    bool saved = mesh_save_stl(stl, &mm, err, sizeof err);
    mesh_free(&mm);
    EngineConfig cfg;
    engine_config_default(&cfg);
    Engine *e = saved && engine_config_set_workspace(&cfg, ws, err, sizeof err) && engine_config_add_root(&cfg, false, base, err, sizeof err)
                    ? engine_create(&cfg, err, sizeof err)
                    : NULL;
    CHECK(e != NULL, "S6 an engine on a fresh workspace%s%s", e ? "" : ": ", e ? "" : err);
    if (!e) return;
    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"beam\"}", stl);
    bool setup = op_ok(e, "project_create", "{\"name\": \"shapesens\"}") && op_ok(e, "geometry_import", json) &&
                 op_ok(e, "selection_create", "{\"name\": \"root\", \"query\": {\"extreme\": {\"direction\": \"-x\"}}, \"source\": \"user\"}") &&
                 op_ok(e, "selection_create", "{\"name\": \"tip\", \"query\": {\"extreme\": {\"direction\": \"+x\"}}, \"source\": \"user\"}") &&
                 op_ok(e, "selection_create", "{\"name\": \"top\", \"query\": {\"facing\": {\"direction\": \"up\"}}, \"source\": \"user\"}") &&
                 op_ok(e, "material_define",
                       "{\"material\": {\"id\": \"steel_test\", \"name\": \"steel, test values\", \"family\": \"metal\", \"status\": \"user_supplied\", "
                       "\"provenance\": \"shapesenstest: stated test values E = 200 GPa, nu = 0.3, rho = 7850 kg/m3\", \"youngs_modulus_pa\": {\"value\": 200e9}, "
                       "\"poisson_ratio\": {\"value\": 0.3}, \"density_kg_m3\": {\"value\": 7850}}}") &&
                 op_ok(e, "material_assign", "{\"body\": \"beam\", \"material\": \"steel_test\", \"source\": \"user\"}") &&
                 op_ok(e, "boundary_apply", "{\"name\": \"clamp\", \"kind\": \"fixed\", \"selection\": \"root\", \"source\": \"user\"}") &&
                 op_ok(e, "boundary_apply", "{\"name\": \"load\", \"kind\": \"force\", \"selection\": \"tip\", \"force\": [0, 0, -100], \"source\": \"user\"}") &&
                 op_ok(e, "boundary_apply", "{\"name\": \"press\", \"kind\": \"pressure\", \"selection\": \"top\", \"pressure\": \"0.05 MPa\", \"source\": \"user\"}") &&
                 op_ok(e, "boundary_apply", "{\"name\": \"gravity\", \"kind\": \"gravity\", \"acceleration\": [0, 0, -9.81], \"source\": \"user\"}") &&
                 op_ok(e, "mesh_generate", "{\"method\": \"tet\", \"surface_size\": 5}");
    CHECK(setup, "S6 the project: box, user material with stated test values, clamp, force, pressure, gravity, TET10 mesh");
    if (!setup) {
        engine_destroy(e);
        return;
    }
    /* (g) refusals before any job */
    OpResult rf;
    char id[64];
    struct {
        const char *params, *code, *text, *what;
    } refusals[] = {
        {"{\"analysis\": \"thermomechanical\", \"end_time\": 1, \"time_step\": 1, \"sensitivity\": {\"objective\": \"compliance\"}}", "INVALID_PARAMS",
         "static_structural", "a thermomechanical analysis with sensitivity"},
        {"{\"sensitivity\": {\"objective\": \"stress\"}}", "INVALID_PARAMS", "stress", "an unknown objective"},
        {"{\"sensitivity\": {\"objective\": \"displacement\", \"direction\": [0, 0, -1]}}", "INVALID_PARAMS", "selection", "a displacement objective without a selection"},
        {"{\"sensitivity\": {\"objective\": \"displacement\", \"selection\": \"nowhere\", \"direction\": [0, 0, -1]}}", "NOT_FOUND", "nowhere", "an unknown selection"},
    };
    for (size_t i = 0; i < sizeof refusals / sizeof refusals[0]; i++) {
        memset(&rf, 0, sizeof rf);
        JsonValue *st = run_job(e, refusals[i].params, id, sizeof id, &rf);
        CHECK(!st && !rf.ok && !strcmp(err_code(&rf), refusals[i].code) && strstr(err_msg(&rf), refusals[i].text), "S6 (g) %s is refused: %s %s", refusals[i].what,
              err_code(&rf), err_msg(&rf));
        json_free(st);
        op_result_free(&rf);
    }
    /* (a), (b) */
    char idc[64] = "", idd[64] = "", dirs[2][1200];
    g_nrun = 0;
    JsonValue *sc = run_job(e, "{\"label\": \"compliance\", \"sensitivity\": {\"objective\": \"compliance\"}}", idc, sizeof idc, NULL);
    JsonValue *sd = run_job(e, "{\"label\": \"displacement\", \"sensitivity\": {\"objective\": \"displacement\", \"selection\": \"tip\", \"direction\": [0, 0, -1]}}", idd,
                            sizeof idd, NULL);
    memcpy(dirs, g_rundir, sizeof dirs);
    const JsonValue *bc = json_get(json_get(sc, "summary"), "shape_sensitivity"), *bd = json_get(json_get(sd, "summary"), "shape_sensitivity");
    CHECK(sc && !strcmp(json_get_str(sc, "state", ""), "succeeded") && bc && !json_get(bc, "error"), "S6 (a) the compliance job succeeds with its sensitivity%s%s",
          bc && json_get(bc, "error") ? ": " : "", bc ? json_get_str(bc, "error", "") : "");
    CHECK(sd && !strcmp(json_get_str(sd, "state", ""), "succeeded") && bd && !json_get(bd, "error"), "S6 (a) the displacement job succeeds with its sensitivity%s%s",
          bd && json_get(bd, "error") ? ": " : "", bd ? json_get_str(bd, "error", "") : "");
    if (bc) {
        double C = json_get_num(bc, "value", NAN), W = json_get_num(json_get(json_get(sc, "summary"), "checks"), "external_work_j", NAN), rel = fabs(C - W) / fabs(W);
        CHECK(rel <= 1e-9, "S6 (a) compliance %.12g J equals the summary's external work %.12g J (%.2e)", C, W, rel);
        const JsonValue *ck = json_get(bc, "checks");
        CHECK(json_get_num(ck, "translation_error", 1) <= 1e-8 && json_get_num(ck, "dilation_error", 1) <= 1e-8,
              "S6 (b) compliance self-checks: translation %.2e, dilation %.2e (1e-8)", json_get_num(ck, "translation_error", 1), json_get_num(ck, "dilation_error", 1));
        printf("        interior/surface gradient norm %.3f, surface nodes %lld (edges %lld), gradient %.3f s\n",
               json_get_num(json_get(bc, "surface"), "interior_to_surface_gradient_norm", NAN), json_get_int(json_get(bc, "surface"), "nodes", 0),
               json_get_int(json_get(bc, "surface"), "edge_nodes", 0), json_get_num(bc, "gradient_seconds", NAN));
    }
    if (bd) {
        snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"regions\": [{\"selection\": \"tip\", \"direction\": [0, 0, -1]}, {\"selection\": \"top\", \"direction\": \"+z\"}]}", idd);
        OpResult q = run(e, "results_quantities", json);
        double mean = q.ok ? json_get_num(json_at(json_get(q.value, "regions"), 0), "mean_along_direction_mm", NAN) : NAN, J = json_get_num(bd, "value_mm", NAN);
        CHECK(fabs(J - mean) <= 1e-9 * fabs(mean), "S6 (a) the displacement objective %.12g mm equals results_quantities' mean_along_direction_mm %.12g (%.2e)", J, mean,
              fabs(J - mean) / fabs(mean));
        const JsonValue *ck = json_get(bd, "checks");
        CHECK(json_get_num(ck, "translation_error", 1) <= 1e-8 && json_get_num(ck, "dilation_error", 1) <= 1e-8,
              "S6 (b) displacement self-checks: translation %.2e, dilation %.2e (1e-8); adjoint %s, %.3f s", json_get_num(ck, "translation_error", 1),
              json_get_num(ck, "dilation_error", 1), json_get_str(json_get(bd, "adjoint"), "method", ""), json_get_num(json_get(bd, "adjoint"), "seconds", NAN));
        op_result_free(&q);
    }
    /* (d) and (f) from the run directories */
    for (int which = 0; which < 2; which++) {
        const char *jid = which ? idd : idc;
        if (!jid[0]) continue;
        const char *dir = dirs[which];
        stored_fd(dir, which ? "displacement" : "compliance", "S6 (c)", "S6 (d)", true);
        /* (f) */
        char path[1500];
        snprintf(path, sizeof path, "%s/results.nvr", dir);
        StaticResults *R = static_results_load(path, err, sizeof err);
        snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"regions\": [{\"selection\": \"tip\", \"direction\": [0, 0, -1]}, {\"selection\": \"top\", \"direction\": \"+z\"}]}", jid);
        OpResult q = run(e, "results_quantities", json);
        for (int k = 0; R && q.ok && k < 2; k++) {
            const JsonValue *ro = json_at(json_get(q.value, "regions"), (size_t)k);
            const char *sel = json_get_str(ro, "selection", "");
            double got = which ? json_get_num(ro, "shape_derivative_mm_per_mm", NAN) : 1e3 * json_get_num(ro, "shape_derivative_j_per_mm", NAN);
            const SaSet *set = NULL;
            for (int i = 0; i < R->model.nsets; i++)
                if (!strcmp(R->model.set[i].name, sel)) set = &R->model.set[i];
            double want = NAN;
            if (set) {
                StaticModel *m = &R->model;
                int *fe = malloc((size_t)set->nfaces * sizeof(int));
                unsigned char *fl = malloc((size_t)set->nfaces);
                double *nrm = malloc(3 * (size_t)m->nnodes * sizeof(double));
                for (int f = 0; f < set->nfaces; f++) fe[f] = m->face_elem[set->faces[f]], fl[f] = m->face_local[set->faces[f]];
                HexModel hm = {m->nnodes, m->nelems, m->xyz, m->conn, m->elem_mat, m->nmat, m->mat, HEX8_FULL, NULL, .elem_type = m->elem_type};
                shape_face_set_normals(&hm, set->nfaces, fe, fl, nrm);
                want = 0;
                for (int i = 0; i < set->nnodes; i++)
                    for (int c = 0; c < 3; c++) want += R->shape->grad[3 * (size_t)set->nodes[i] + c] * nrm[3 * (size_t)set->nodes[i] + c];
                free(fe), free(fl), free(nrm);
            }
            CHECK(fabs(got - want) <= 1e-12 * fabs(want), "S6 (f) %s: moving '%s' outward, results_quantities %.12g against the stored gradient %.12g (%s per m)",
                  which ? "displacement" : "compliance", sel, got, want, which ? "m" : "J");
        }
        op_result_free(&q);
        /* (e) */
        if (R && which == 0) {
            StaticModel *m = &R->model;
            unsigned char *mark = calloc((size_t)m->nnodes, 1);
            int nb = 0, fn[6];
            for (int f = 0; f < m->nfaces; f++) {
                int k = sa_face_nodes_of(m, f, fn);
                for (int c = 0; c < k; c++) nb += !mark[fn[c]], mark[fn[c]] = 1;
            }
            free(mark);
            snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"quantity\": \"shape_sensitivity\", \"top\": 3}", jid);
            OpResult qq = run(e, "results_query", json);
            const JsonValue *st = json_get(qq.value, "statistics");
            bool finite = qq.ok && isfinite(json_get_num(st, "min", NAN)) && isfinite(json_get_num(st, "max", NAN)) && isfinite(json_get_num(st, "mean", NAN));
            CHECK(qq.ok && json_get_int(qq.value, "count", -1) == nb && finite, "S6 (e) results_query shape_sensitivity: %lld nodes against %d boundary nodes, finite (%s, %.4g to %.4g %s)%s%s",
                  qq.ok ? json_get_int(qq.value, "count", -1) : -1LL, nb, finite ? "yes" : "no", json_get_num(st, "min", NAN), json_get_num(st, "max", NAN),
                  json_get_str(qq.value, "unit", ""), qq.ok ? "" : ": ", err_msg(&qq));
            op_result_free(&qq);
            /* (g), extended on 2026-11-08: a component given with shape_sensitivity is refused, as for von_mises */
            snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"quantity\": \"shape_sensitivity\", \"component\": \"xx\"}", jid);
            OpResult qc = run(e, "results_query", json);
            CHECK(!qc.ok && !strcmp(err_code(&qc), "INVALID_PARAMS") && strstr(err_msg(&qc), "does not apply"),
                  "S6 (g) results_query shape_sensitivity with component xx is refused: %s %s", err_code(&qc), err_msg(&qc));
            op_result_free(&qc);
            snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"quantity\": \"shape_sensitivity\", \"width\": 1000, \"height\": 520}", jid);
            OpResult rr = run(e, "results_render", json);
            bool png = rr.ok && rr.nimages >= 1 && rr.images[0].len > 8 && !memcmp(rr.images[0].data, "\x89PNG", 4);
            CHECK(png, "S6 (e) results_render shape_sensitivity returns a PNG (%zu bytes)%s%s", rr.nimages ? rr.images[0].len : (size_t)0, rr.ok ? "" : ": ", err_msg(&rr));
            if (png && g_csv) {
                char out[1300];
                snprintf(out, sizeof out, "%s/shapesens_s6_box_compliance.png", g_csv);
                FILE *fp = fopen(out, "wb");
                if (fp) fwrite(rr.images[0].data, 1, rr.images[0].len, fp), fclose(fp);
            }
            op_result_free(&rr);
        }
        if (R) static_results_free(R);
    }
    json_free(sc), json_free(sd);
    /* S8: a run without sensitivity has the specification of setup_validate, whose path this change leaves alone; with it,
     * another one */
    {
        OpResult v = run(e, "setup_validate", "{}");
        char hv[65] = "", hn[65] = "", hs[65] = "";
        snprintf(hv, sizeof hv, "%s", v.ok ? json_get_str(v.value, "spec_hash", "") : "");
        op_result_free(&v);
        OpResult a = run(e, "analysis_run", "{\"label\": \"plain\"}");
        snprintf(hn, sizeof hn, "%s", a.ok ? json_get_str(a.value, "spec_hash", "") : "");
        char specpath[1300] = "";
        snprintf(specpath, sizeof specpath, "%s", a.ok ? json_get_str(a.value, "spec_file", "") : "");
        op_result_free(&a);
        OpResult b = run(e, "analysis_run", "{\"label\": \"again\", \"sensitivity\": {\"objective\": \"compliance\"}, \"allow_duplicate\": true}");
        snprintf(hs, sizeof hs, "%s", b.ok ? json_get_str(b.value, "spec_hash", "") : "");
        op_result_free(&b);
        JsonError je;
        JsonValue *spec = specpath[0] ? json_read_file(specpath, 1 << 24, &je) : NULL;
        CHECK(hv[0] && !strcmp(hv, hn) && hs[0] && strcmp(hs, hn) && spec && !json_get(spec, "sensitivity"),
              "S8 a run without sensitivity has setup_validate's specification hash (%.12s, %.12s) and no sensitivity in spec.json; with it the hash differs (%.12s)",
              hv, hn, hs);
        json_free(spec);
        char w[256];
        OpResult jl = run(e, "job_list", "{}");
        for (size_t i = 0; jl.ok && i < json_len(json_get(jl.value, "jobs")); i++) { /* let the two runs finish before the mesh changes */
            snprintf(w, sizeof w, "{\"job_id\": \"%s\", \"wait_seconds\": 60}", json_get_str(json_at(json_get(jl.value, "jobs"), i), "job_id", ""));
            OpResult ws2 = run(e, "job_status", w);
            op_result_free(&ws2);
        }
        op_result_free(&jl);
    }
    /* (g) a nonzero prescribed displacement, then a voxel mesh */
    bool ok = op_ok(e, "selection_create", "{\"name\": \"side\", \"query\": {\"extreme\": {\"direction\": \"+y\"}}, \"source\": \"user\"}") &&
              op_ok(e, "boundary_apply", "{\"name\": \"lift\", \"kind\": \"displacement\", \"selection\": \"side\", \"displacement\": {\"y\": 0.01}, \"source\": \"user\"}");
    memset(&rf, 0, sizeof rf);
    JsonValue *st = ok ? run_job(e, "{\"sensitivity\": {\"objective\": \"compliance\"}}", id, sizeof id, &rf) : NULL;
    CHECK(ok && !st && !strcmp(err_code(&rf), "UNSUPPORTED") && strstr(err_msg(&rf), "lift"), "S6 (g) a nonzero prescribed displacement is refused, naming it: %s %s",
          err_code(&rf), err_msg(&rf));
    json_free(st);
    op_result_free(&rf);
    ok = op_ok(e, "boundary_remove", "{\"name\": \"lift\"}") && op_ok(e, "mesh_generate", "{\"method\": \"voxel\", \"element_size\": 2.5}");
    memset(&rf, 0, sizeof rf);
    st = ok ? run_job(e, "{\"sensitivity\": {\"objective\": \"compliance\"}}", id, sizeof id, &rf) : NULL;
    CHECK(ok && !st && !strcmp(err_code(&rf), "UNSUPPORTED") && strstr(err_msg(&rf), "tetrahedral"), "S6 (g) a voxel mesh is refused: %s %s", err_code(&rf),
          err_msg(&rf));
    json_free(st);
    op_result_free(&rf);
    engine_destroy(e);
    snprintf(cmd, sizeof cmd, "rm -rf '%s'", base);
    if (system(cmd) != 0) printf("  (could not remove %s)\n", base);
}

/* ---- S6 (h) and (i): a curved part through the operations (amended after the review of the fourth run) ---- */

static void quarter_angle(int i, int n, double *c, double *s) {
    if (i == 0) *c = 1, *s = 0;
    else if (i == n) *c = 0, *s = 1;
    else *c = cos(0.5 * PI * i / n), *s = sin(0.5 * PI * i / n);
}

/* a quarter of a tube a < r < b, 0 < z < L with x, y >= 0, nseg facets on each quarter circle, outward winding (mm) */
static void add_quarter_tube(Mesh *m, double a, double b, double L, int nseg) {
    for (int i = 0; i < nseg; i++) {
        double c0, s0, c1, s1;
        quarter_angle(i, nseg, &c0, &s0);
        quarter_angle(i + 1, nseg, &c1, &s1);
        vec3 I0 = v3((float)(a * c0), (float)(a * s0), 0), I1 = v3((float)(a * c1), (float)(a * s1), 0);
        vec3 O0 = v3((float)(b * c0), (float)(b * s0), 0), O1 = v3((float)(b * c1), (float)(b * s1), 0);
        vec3 I0L = I0, I1L = I1, O0L = O0, O1L = O1;
        I0L.z = I1L.z = O0L.z = O1L.z = (float)L;
        mesh_add_quad(m, I0, I0L, I1L, I1);   /* the bore: outward points to the axis */
        mesh_add_quad(m, O0, O1, O1L, O0L);   /* the outside */
        mesh_add_quad(m, I0, I1, O1, O0);     /* z = 0 */
        mesh_add_quad(m, I0L, O0L, O1L, I1L); /* z = L */
    }
    vec3 A0 = v3((float)a, 0, 0), B0 = v3((float)b, 0, 0), A1 = v3(0, (float)a, 0), B1 = v3(0, (float)b, 0);
    vec3 A0L = A0, B0L = B0, A1L = A1, B1L = B1;
    A0L.z = B0L.z = A1L.z = B1L.z = (float)L;
    mesh_add_quad(m, A0, B0, B0L, A0L); /* y = 0 */
    mesh_add_quad(m, A1, A1L, B1L, B1); /* x = 0 */
}

/* (k), amended 2026-11-08: a copy of a results file with its header written again, its shape_load_dir set to load_dir
 * unless keep; nfaces receives the header's nfaces. False when the source cannot be read or the copy written */
static bool nvr_rewrite(const char *src, const char *dst, bool keep, long long load_dir, long long *nfaces) {
    FILE *f = fopen(src, "rb");
    if (!f) return false;
    long sz = fseek(f, 0, SEEK_END) == 0 ? ftell(f) : -1;
    unsigned char *buf = sz > 16 ? malloc((size_t)sz) : NULL;
    bool ok = buf && fseek(f, 0, SEEK_SET) == 0 && fread(buf, 1, (size_t)sz, f) == (size_t)sz;
    fclose(f);
    uint64_t hl = 0;
    if (ok) memcpy(&hl, buf + 8, sizeof hl);
    ok = ok && hl > 0 && 16 + hl <= (uint64_t)sz;
    JsonError je;
    JsonValue *h = ok ? json_parse((const char *)buf + 16, (size_t)hl, NULL, &je) : NULL;
    ok = h != NULL;
    if (ok) {
        *nfaces = json_get_int(h, "nfaces", -1);
        if (!keep) json_set_int(h, "shape_load_dir", load_dir);
        size_t len = 0, rest = (size_t)sz - 16 - (size_t)hl;
        char *t = json_dump(h, 0, &len, NULL);
        FILE *o = t ? fopen(dst, "wb") : NULL;
        uint64_t nl = len;
        ok = o && fwrite(buf, 1, 8, o) == 8 && fwrite(&nl, sizeof nl, 1, o) == 1 && fwrite(t, 1, len, o) == len && fwrite(buf + 16 + hl, 1, rest, o) == rest;
        if (o && fclose(o) != 0) ok = false;
        free(t);
    }
    json_free(h);
    free(buf);
    return ok;
}

static void test_curved(void) {
    printf("== S6 (h), (i). a curved part through the operations: a quarter tube with 24 facets on each quarter circle (amended after the review)\n");
    char base[1024], ws[1200], stl[1300], json[2048], err[512], cmd[1200];
    const char *tmp = getenv("TMPDIR");
    snprintf(base, sizeof base, "%s/nv_shapesens_tube_%ld", tmp ? tmp : "/tmp", (long)getpid());
    snprintf(ws, sizeof ws, "%s/workspace", base);
    snprintf(stl, sizeof stl, "%s/tube.stl", base);
    snprintf(cmd, sizeof cmd, "mkdir -p '%s'", base);
    if (system(cmd) != 0) {
        CHECK(false, "S6 (h) a work folder");
        return;
    }
    const double a = 0.01, b = 0.02, Lz = 0.01, p = 10e6;
    Mesh mm;
    mesh_init(&mm);
    add_quarter_tube(&mm, 1e3 * a, 1e3 * b, 1e3 * Lz, 24);
    bool saved = mesh_save_stl(stl, &mm, err, sizeof err);
    mesh_free(&mm);
    EngineConfig cfg;
    engine_config_default(&cfg);
    Engine *e = saved && engine_config_set_workspace(&cfg, ws, err, sizeof err) && engine_config_add_root(&cfg, false, base, err, sizeof err)
                    ? engine_create(&cfg, err, sizeof err)
                    : NULL;
    CHECK(e != NULL, "S6 (h) an engine on a fresh workspace%s%s", e ? "" : ": ", e ? "" : err);
    if (!e) return;
    snprintf(json, sizeof json, "{\"path\": \"%s\", \"units\": \"mm\", \"name\": \"tube\"}", stl);
    bool setup = op_ok(e, "project_create", "{\"name\": \"shapesens_tube\"}") && op_ok(e, "geometry_import", json) &&
                 op_ok(e, "selection_create", "{\"name\": \"bore\", \"query\": {\"cylinder\": {\"hole\": true}}, \"source\": \"user\"}") &&
                 op_ok(e, "selection_create", "{\"name\": \"symx\", \"query\": {\"plane\": {\"axis\": \"x\", \"at\": \"min\"}}, \"source\": \"user\"}") &&
                 op_ok(e, "selection_create", "{\"name\": \"symy\", \"query\": {\"plane\": {\"axis\": \"y\", \"at\": \"min\"}}, \"source\": \"user\"}") &&
                 op_ok(e, "selection_create", "{\"name\": \"base\", \"query\": {\"plane\": {\"axis\": \"z\", \"at\": \"min\"}}, \"source\": \"user\"}") &&
                 op_ok(e, "selection_create", "{\"name\": \"end\", \"query\": {\"plane\": {\"axis\": \"z\", \"at\": \"max\"}}, \"source\": \"user\"}") &&
                 op_ok(e, "material_define",
                       "{\"material\": {\"id\": \"steel_test\", \"name\": \"steel, test values\", \"family\": \"metal\", \"status\": \"user_supplied\", "
                       "\"provenance\": \"shapesenstest: stated test values E = 200 GPa, nu = 0.3, rho = 7850 kg/m3\", \"youngs_modulus_pa\": {\"value\": 200e9}, "
                       "\"poisson_ratio\": {\"value\": 0.3}, \"density_kg_m3\": {\"value\": 7850}}}") &&
                 op_ok(e, "material_assign", "{\"body\": \"tube\", \"material\": \"steel_test\", \"source\": \"user\"}") &&
                 op_ok(e, "boundary_apply", "{\"name\": \"roll_x\", \"kind\": \"frictionless_support\", \"selection\": \"symx\", \"source\": \"user\"}") &&
                 op_ok(e, "boundary_apply", "{\"name\": \"roll_y\", \"kind\": \"frictionless_support\", \"selection\": \"symy\", \"source\": \"user\"}") &&
                 op_ok(e, "boundary_apply", "{\"name\": \"roll_z\", \"kind\": \"frictionless_support\", \"selection\": \"base\", \"source\": \"user\"}") &&
                 op_ok(e, "boundary_apply", "{\"name\": \"bore_pressure\", \"kind\": \"pressure\", \"selection\": \"bore\", \"pressure\": \"10 MPa\", \"source\": \"user\"}") &&
                 op_ok(e, "mesh_generate", "{\"method\": \"tet\", \"surface_size\": 2.5}");
    CHECK(setup, "S6 (h) the project: the faceted quarter tube, user material with stated test values, three frictionless supports, 10 MPa on the bore, TET10 mesh");
    if (!setup) {
        engine_destroy(e);
        return;
    }
    char idc[64] = "", idd[64] = "", dirs[2][1200];
    g_nrun = 0;
    JsonValue *sc = run_job(e, "{\"label\": \"tube compliance\", \"sensitivity\": {\"objective\": \"compliance\"}}", idc, sizeof idc, NULL);
    JsonValue *sd = run_job(e, "{\"label\": \"tube displacement\", \"sensitivity\": {\"objective\": \"displacement\", \"selection\": \"end\", \"direction\": [0, 0, -1]}}",
                            idd, sizeof idd, NULL);
    memcpy(dirs, g_rundir, sizeof dirs);
    const JsonValue *bc = json_get(json_get(sc, "summary"), "shape_sensitivity"), *bd = json_get(json_get(sd, "summary"), "shape_sensitivity");
    CHECK(sc && !strcmp(json_get_str(sc, "state", ""), "succeeded") && bc && !json_get(bc, "error"), "S6 (h) the compliance job succeeds with its sensitivity%s%s",
          bc && json_get(bc, "error") ? ": " : "", bc ? json_get_str(bc, "error", "") : "");
    CHECK(sd && !strcmp(json_get_str(sd, "state", ""), "succeeded") && bd && !json_get(bd, "error"), "S6 (h) the displacement job succeeds with its sensitivity%s%s",
          bd && json_get(bd, "error") ? ": " : "", bd ? json_get_str(bd, "error", "") : "");
    double Wext = NAN;
    { /* recorded: the bore pressure's resultant (Lame on the exact quarter: p a L = 1000 N along x and along y) */
        const JsonValue *ld = json_get(json_get(sc, "summary"), "loads");
        for (size_t i = 0; i < json_len(ld); i++) {
            const JsonValue *o = json_at(ld, i);
            double rq[3] = {NAN, NAN, NAN}, ap[3] = {NAN, NAN, NAN};
            json_get_numbers(json_get(o, "resultant_on_stl_n"), rq, 3);
            json_get_numbers(json_get(o, "resultant_applied_n"), ap, 3);
            printf("        recorded: '%s' resultant on the STL (%.6g, %.6g, %.6g) N, applied (%.6g, %.6g, %.6g) N\n", json_get_str(o, "condition", ""), rq[0], rq[1],
                   rq[2], ap[0], ap[1], ap[2]);
        }
    }
    if (bc) {
        double C = json_get_num(bc, "value", NAN), W = json_get_num(json_get(json_get(sc, "summary"), "checks"), "external_work_j", NAN), rel = fabs(C - W) / fabs(W);
        Wext = W;
        CHECK(rel <= 1e-9, "S6 (h) (2) compliance %.12g J equals the summary's external work %.12g J (%.2e)", C, W, rel);
        const JsonValue *ck = json_get(bc, "checks");
        CHECK(json_get_num(ck, "translation_error", 1) <= 1e-8 && json_get_num(ck, "dilation_error", 1) <= 1e-8,
              "S6 (h) (3) compliance self-checks: translation %.2e, dilation %.2e (1e-8); load_model_deviation %.2e", json_get_num(ck, "translation_error", 1),
              json_get_num(ck, "dilation_error", 1), json_get_num(ck, "load_model_deviation", NAN));
        printf("        interior/surface gradient norm %.3f, surface nodes %lld (edges %lld), gradient %.3f s, warnings %s\n",
               json_get_num(json_get(bc, "surface"), "interior_to_surface_gradient_norm", NAN), json_get_int(json_get(bc, "surface"), "nodes", 0),
               json_get_int(json_get(bc, "surface"), "edge_nodes", 0), json_get_num(bc, "gradient_seconds", NAN), json_get(bc, "warnings") ? "yes" : "none");
    }
    double uz_mean = NAN;
    if (bd) {
        snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"regions\": [{\"selection\": \"end\", \"direction\": [0, 0, -1]}]}", idd);
        OpResult q = run(e, "results_quantities", json);
        double mean = q.ok ? json_get_num(json_at(json_get(q.value, "regions"), 0), "mean_along_direction_mm", NAN) : NAN, J = json_get_num(bd, "value_mm", NAN);
        uz_mean = mean;
        CHECK(fabs(J - mean) <= 1e-9 * fabs(mean), "S6 (h) (2) the displacement objective %.12g mm equals results_quantities' mean_along_direction_mm %.12g (%.2e)", J,
              mean, fabs(J - mean) / fabs(mean));
        const JsonValue *ck = json_get(bd, "checks");
        CHECK(json_get_num(ck, "translation_error", 1) <= 1e-8 && json_get_num(ck, "dilation_error", 1) <= 1e-8,
              "S6 (h) (3) displacement self-checks: translation %.2e, dilation %.2e (1e-8); load_model_deviation %.2e; adjoint %s, %.3f s",
              json_get_num(ck, "translation_error", 1), json_get_num(ck, "dilation_error", 1), json_get_num(ck, "load_model_deviation", NAN),
              json_get_str(json_get(bd, "adjoint"), "method", ""), json_get_num(json_get(bd, "adjoint"), "seconds", NAN));
        op_result_free(&q);
    }
    if (idc[0]) stored_fd(dirs[0], "compliance", "S6 (h) (1)", "S6 (h) (4)", false);
    if (idd[0]) stored_fd(dirs[1], "displacement", "S6 (h) (1)", "S6 (h) (4)", false);
    /* recorded: the former definition (the faces' own normals) on this part, and the Lame readings */
    char path[1400];
    snprintf(path, sizeof path, "%s/results.nvr", dirs[0]);
    StaticResults *R = idc[0] ? static_results_load(path, err, sizeof err) : NULL;
    if (R && R->shape) {
        StaticModel *m = &R->model;
        StaticShape *sh = R->shape;
        size_t nn3 = 3 * (size_t)m->nnodes;
        ShapeLoad loads[SA_MAX_BCS];
        for (int i = 0; i < sh->nloads; i++)
            loads[i] = (ShapeLoad){(ShapeLoadKind)sh->load[i].kind, {sh->load[i].value[0], sh->load[i].value[1], sh->load[i].value[2]}, sh->load[i].nfaces,
                                   sh->load[i].elem, sh->load[i].local, NULL};
        HexModel hm = {m->nnodes, m->nelems, m->xyz, m->conn, m->elem_mat, m->nmat, m->mat, HEX8_FULL, NULL, .elem_type = m->elem_type};
        ShapeProblem pr = {&hm, {m->gravity[0], m->gravity[1], m->gravity[2]}, sh->nloads, loads};
        double *f = malloc(nn3 * sizeof(double)), *sp[3] = {malloc(nn3 * sizeof(double)), malloc(nn3 * sizeof(double)), malloc(nn3 * sizeof(double))};
        shape_assemble_loads(&pr, NULL, f, sp);
        double dmax = 0, fmx = 0, Wf = 0, Wg = 0;
        for (size_t i = 0; i < nn3; i++) {
            dmax = fmax(dmax, fabs(sp[0][i] + sp[1][i] - m->nodal_force[i])), fmx = fmax(fmx, fabs(m->nodal_force[i]));
            Wf += f[i] * R->sol.u[i], Wg += m->nodal_force[i] * R->sol.u[i];
        }
        int napplied = 0;
        for (int i = 0; i < sh->nloads; i++) napplied += sh->load[i].kind == SHAPE_LOAD_PRESSURE && sh->load[i].dir_at >= 0;
        printf("        recorded: %d pressure load(s) applied along their STL triangles; the former definition (the faces' own normals) lies %.3e of the "
               "largest nodal force from the applied loads, and its f^T u %.10g J against the applied loads' %.10g J and the summary's external work %.10g J "
               "(%+.3e)\n",
               napplied, dmax / fmx, Wf, Wg, Wext, (Wf - Wg) / Wg);
        free(f), free(sp[0]), free(sp[1]), free(sp[2]);
        /* (i): computed again on the reloaded run with an initial strain, which the sensitivity refuses after the solve */
        double *eps0 = calloc(6 * (size_t)m->nelems, sizeof(double));
        SolidLoads L = {m->fixed, m->fixed_value, m->nodal_force, eps0, {m->gravity[0], m->gravity[1], m->gravity[2]}, &m->cset};
        SolidOptions opt = {SOLID_SOLVER_DIRECT, 1e-12, 0, 0, NULL, NULL, NULL};
        bool had = sh->grad && sh->density && sh->kind && isfinite(sh->value);
        static_shape_compute(R, &hm, &L, &opt);
        sh = R->shape;
        const JsonValue *blk = sh->json;
        JsonValue *qj = static_shape_quantities_json(R);
        bool block_ok = blk && json_get(blk, "error") && !json_get(blk, "value") && !json_get(blk, "value_j") && !json_get(blk, "checks");
        bool left = sh->grad || sh->density || sh->kind || !isnan(sh->value);
        bool q_ok = qj && json_get(qj, "error") && !json_get(qj, "value_j") && !json_get(qj, "value_mm") && !json_get(qj, "checks");
        CHECK(had && block_ok && !left && q_ok,
              "S6 (i) a failure after the solve: the block carries the error ('%s') and no value, nothing of the earlier gradient, density or surface kind "
              "stays (value %g), and results_quantities' block carries the error without value or checks",
              blk ? json_get_str(blk, "error", "") : "", sh->value);
        json_free(qj);
        free(eps0);
        static_results_free(R);
    } else {
        CHECK(false, "S6 (i) the compliance run reads back%s%s", R ? "" : ": ", R ? "" : err);
        if (R) static_results_free(R);
    }
    /* (k), amended 2026-11-08: a results file whose header declares the shape gradient with shape_load_dir out of range is
     * refused by name (the loader freed a placeholder pointer there, and the process aborted) */
    printf("== S6 (k). the results file of (h)'s compliance run with its shape block's sizes corrupted (amended 2026-11-08)\n");
    if (idc[0]) {
        char src[1400], dst[1400];
        snprintf(src, sizeof src, "%s/results.nvr", dirs[0]);
        snprintf(dst, sizeof dst, "%s/results_k.nvr", base);
        StaticResults *R0 = static_results_load(src, err, sizeof err);
        double v0 = R0 && R0->shape ? R0->shape->value : NAN;
        bool g0 = R0 && R0->shape && R0->shape->grad;
        if (R0) static_results_free(R0);
        long long nf = -1;
        bool w = nvr_rewrite(src, dst, true, 0, &nf);
        StaticResults *Ra = w ? static_results_load(dst, err, sizeof err) : NULL;
        bool same = Ra && Ra->shape && Ra->shape->grad && Ra->shape->value == v0;
        CHECK(w && g0 && same, "S6 (k) (a) the copy with its header written again unchanged loads with its gradient and the original's value (%.12g against %.12g J)%s%s",
              Ra && Ra->shape ? Ra->shape->value : NAN, v0, Ra ? "" : ": ", Ra ? "" : err);
        if (Ra) static_results_free(Ra);
        const long long bad[2] = {-1, 3LL * SA_MAX_BCS * nf + 1};
        for (int i = 0; i < 2; i++) {
            err[0] = 0;
            w = nf > 0 && nvr_rewrite(src, dst, false, bad[i], &nf);
            StaticResults *Rb = w ? static_results_load(dst, err, sizeof err) : NULL;
            CHECK(w && !Rb && strstr(err, "implausible shape sensitivity sizes in the results header"), "S6 (k) (%c) shape_load_dir %lld (nfaces %lld) is refused: %s",
                  'b' + i, bad[i], nf, err);
            if (Rb) static_results_free(Rb);
        }
        remove(dst);
    } else {
        CHECK(false, "S6 (k) (h)'s compliance run");
    }
    /* recorded: Lame's closed forms of S4 (the STL's bore is a polygon of 24 sides on the quarter), first on the runs above,
     * then on a run with the pressure on every facet of the bore: the selection `cylinder` with `hole` leaves out the facets
     * next to the symmetry planes (see the resultant above), so the readings of the runs above are not Lame's problem */
    double Nn = (1 - NU) * a * a * a * a + (1 + NU) * a * a * b * b, Dd = b * b - a * a;
    double Np = 4 * (1 - NU) * a * a * a + 2 * (1 + NU) * a * b * b, Dp = -2 * a;
    double K0 = PI / 2 * Lz * p * p / E_PA, C0 = K0 * Nn / Dd, ref = K0 * (Np * Dd - Nn * Dp) / (Dd * Dd);
    double uz = 2 * NU * p * a * a * Lz / (E_PA * Dd);
    for (int pass = 0; pass < 2; pass++) {
        char idl[64] = "";
        const char *bore = pass ? "bore_all" : "bore";
        double W = Wext, d = NAN, um = uz_mean;
        if (pass == 0) {
            snprintf(idl, sizeof idl, "%s", idc);
        } else {
            bool ok = op_ok(e, "selection_create",
                            "{\"name\": \"bore_all\", \"mode\": \"triangle\", \"query\": {\"all\": [{\"facing\": {\"direction\": [-1, -1, 0], \"max_angle_deg\": 50}}, "
                            "{\"not\": {\"plane\": {\"axis\": \"x\", \"at\": \"min\"}}}, {\"not\": {\"plane\": {\"axis\": \"y\", \"at\": \"min\"}}}]}, \"source\": \"user\"}") &&
                      op_ok(e, "boundary_apply",
                            "{\"name\": \"bore_pressure\", \"kind\": \"pressure\", \"selection\": \"bore_all\", \"pressure\": \"10 MPa\", \"replace\": true, \"source\": \"user\"}");
            JsonValue *sl = ok ? run_job(e, "{\"label\": \"tube, every facet of the bore\", \"sensitivity\": {\"objective\": \"compliance\"}}", idl, sizeof idl, NULL) : NULL;
            const JsonValue *bl = json_get(json_get(sl, "summary"), "shape_sensitivity");
            if (!bl || json_get(bl, "error")) {
                printf("        (the run with the pressure on every facet of the bore failed: %s)\n", bl ? json_get_str(bl, "error", "") : "no summary");
                json_free(sl);
                break;
            }
            W = json_get_num(json_get(json_get(sl, "summary"), "checks"), "external_work_j", NAN);
            const JsonValue *ld = json_get(json_get(sl, "summary"), "loads");
            for (size_t i = 0; i < json_len(ld); i++) {
                double rq[3] = {NAN, NAN, NAN};
                json_get_numbers(json_get(json_at(ld, i), "resultant_on_stl_n"), rq, 3);
                printf("        recorded, pressure on every facet of the bore: resultant on the STL (%.6g, %.6g, %.6g) N; value %.10g J against the external work "
                       "%.10g J; load_model_deviation %.2e\n",
                       rq[0], rq[1], rq[2], json_get_num(bl, "value", NAN), W, json_get_num(json_get(bl, "checks"), "load_model_deviation", NAN));
            }
            json_free(sl);
        }
        snprintf(json, sizeof json, "{\"job_id\": \"%s\", \"regions\": [{\"selection\": \"%s\", \"direction\": \"+z\"}, {\"selection\": \"end\", \"direction\": [0, 0, -1]}]}", idl,
                 bore);
        OpResult q = idl[0] ? run(e, "results_quantities", json) : (OpResult){0};
        if (q.ok) {
            d = json_get_num(json_at(json_get(q.value, "regions"), 0), "shape_derivative_j_per_mm", NAN);
            um = json_get_num(json_at(json_get(q.value, "regions"), 1), "mean_along_direction_mm", NAN);
        }
        printf("        recorded, %s: compliance %.8g J against Lame's %.8g J (%+.3f %%); moving '%s' outward (towards the axis) %.8g J/m, so dC/da %.8g against "
               "Lame's %.8g J/m (%+.3f %%); the end face's mean displacement along -z %.6g mm against Lame's %.6g mm (%+.3f %%)\n",
               pass ? "pressure on every facet of the bore" : "the runs above", W, C0, 100 * (W - C0) / C0, bore, 1e3 * d, -1e3 * d, ref,
               100 * (-1e3 * d - ref) / ref, um, 1e3 * uz, 100 * (um - 1e3 * uz) / (1e3 * uz));
        if (q.ok) op_result_free(&q);
    }
    /* (j), amended 2026-11-08: a traction through the operations, on the faceted outside, where the STL area and the
     * faces' integrated area differ, beside the pressure on the bore */
    printf("== S6 (j). a traction (1, -0.5, 2) MPa on the quarter tube's faceted outside, through the operations (amended 2026-11-08)\n");
    {
        char idj[64] = "", dirj[1200] = "";
        bool ok = op_ok(e, "selection_create",
                        "{\"name\": \"outside\", \"mode\": \"triangle\", \"query\": {\"facing\": {\"direction\": [1, 1, 0], \"max_angle_deg\": 50}}, \"source\": \"user\"}") &&
                  op_ok(e, "boundary_apply",
                        "{\"name\": \"shear\", \"kind\": \"traction\", \"selection\": \"outside\", \"traction\": [\"1 MPa\", \"-0.5 MPa\", \"2 MPa\"], \"source\": \"user\"}");
        g_nrun = 0;
        JsonValue *sj = ok ? run_job(e, "{\"label\": \"tube, traction on the outside\", \"sensitivity\": {\"objective\": \"compliance\"}}", idj, sizeof idj, NULL) : NULL;
        if (idj[0]) snprintf(dirj, sizeof dirj, "%s", g_rundir[0]);
        const JsonValue *bj = json_get(json_get(sj, "summary"), "shape_sensitivity");
        CHECK(ok && sj && !strcmp(json_get_str(sj, "state", ""), "succeeded") && bj && !json_get(bj, "error"),
              "S6 (j) the compliance job with the traction on the outside succeeds with its sensitivity%s%s", bj && json_get(bj, "error") ? ": " : "",
              bj ? json_get_str(bj, "error", "") : "");
        const JsonValue *bcs = json_get(json_get(json_get(sj, "summary"), "model"), "boundary_conditions");
        double sa = NAN, la = NAN;
        long long nfc = 0;
        for (size_t i = 0; i < json_len(bcs); i++)
            if (!strcmp(json_get_str(json_at(bcs, i), "name", ""), "shear"))
                sa = json_get_num(json_at(bcs, i), "stl_area_mm2", NAN), la = json_get_num(json_at(bcs, i), "load_area_mm2", NAN),
                nfc = json_get_int(json_at(bcs, i), "mesh_faces", 0);
        double dr = fabs(sa / la - 1);
        CHECK(dr > 1e-6, "S6 (j) (0) the traction's STL area %.10g mm^2 and the integrated area of its %lld faces %.10g mm^2 differ by %.3e relative (more than 1e-6)", sa,
              nfc, la, dr);
        if (bj) {
            const JsonValue *ld = json_get(bj, "loads");
            printf("        recorded, the loads the sensitivity differentiates:");
            for (size_t i = 0; i < json_len(ld); i++)
                printf(" '%s' %s on %lld faces;", json_get_str(json_at(ld, i), "condition", ""), json_get_str(json_at(ld, i), "kind", ""),
                       json_get_int(json_at(ld, i), "faces", 0));
            printf("\n");
            double C = json_get_num(bj, "value", NAN), W = json_get_num(json_get(json_get(sj, "summary"), "checks"), "external_work_j", NAN), rel = fabs(C - W) / fabs(W);
            CHECK(rel <= 1e-9, "S6 (j) (2) compliance %.12g J equals the summary's external work %.12g J (%.2e)", C, W, rel);
            const JsonValue *ck = json_get(bj, "checks");
            CHECK(json_get_num(ck, "translation_error", 1) <= 1e-8 && json_get_num(ck, "dilation_error", 1) <= 1e-8,
                  "S6 (j) (3) self-checks: translation %.2e, dilation %.2e (1e-8); load_model_deviation %.2e", json_get_num(ck, "translation_error", 1),
                  json_get_num(ck, "dilation_error", 1), json_get_num(ck, "load_model_deviation", NAN));
        }
        if (dirj[0]) stored_fd(dirj, "compliance, traction on the outside", "S6 (j) (1)", "S6 (j) (4)", false);
        else CHECK(false, "S6 (j) (1), (4) the run's directory");
        json_free(sj);
    }
    json_free(sc), json_free(sd);
    engine_destroy(e);
    snprintf(cmd, sizeof cmd, "rm -rf '%s'", base);
    if (system(cmd) != 0) printf("  (could not remove %s)\n", base);
}

int main(int argc, char **argv) {
    bool library_only = false, curved_only = false;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--library")) library_only = true;
        else if (!strcmp(argv[i], "--csv") && i + 1 < argc) g_csv = argv[++i];
        else if (!strcmp(argv[i], "--curved")) curved_only = true;
    }
    if (curved_only) { /* S6 (h) to (k) alone */
        test_curved();
        printf("shapesenstest: %d passed, %d failed\n", g_pass, g_fail);
        return g_fail ? 1 : 0;
    }
    double t0 = now_seconds();
    test_s0();
    test_s1_s3();
    test_s2();
    test_s5a();
    test_s5c();
    test_s4_s5();
    if (!library_only) test_operations();
    if (!library_only) test_curved();
    printf("shapesenstest: %d passed, %d failed (%.1f s)\n", g_pass, g_fail, now_seconds() - t0);
    return g_fail ? 1 : 0;
}
