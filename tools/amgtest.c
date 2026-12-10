/* amgtest.c - verification of the smoothed-aggregation algebraic multigrid preconditioner (src/fem/amg.h)
 *
 * Criteria, written on 2026-10-08 before the first run (docs/platform/README.md section 5, "Multigrid"):
 *  (i)   A voxel Poisson problem (heat: trilinear cubes, a unit cube held at T = 0 on its face x = 0, a uniform
 *        source; changed on 2026-10-08 after the first run, see below) and a voxel elasticity problem (a
 *        40 x 10 x 10 mm cantilever of incompatible-mode cubes, steel,
 *        clamped at x = 0, a uniform shear traction on x = 40 mm), each at three refinements that halve the element
 *        size: the AMG-PCG iterations to a relative residual of 1e-8 grow by less than 1.5 times from the coarsest to
 *        the finest refinement, while those of the present preconditioners (Jacobi for heat, nodal block-Jacobi for
 *        elasticity) grow by at least 1.6 times per refinement (they roughly double). The table is printed.
 *  (ii)  AMG-PCG solutions to a relative residual of 1e-12 equal the direct solver's (sparse Cholesky, nested
 *        dissection) within 1e-8 relative in the max norm, max |x_amg - x_direct| / max |x_direct|, on the two
 *        coarser refinements of both problems (the direct factor of the finest takes too long for a fast test).
 *  (iii) The V-cycle is a symmetric positive definite operator: for pseudo-random u and v, |u.Mv - v.Mu| <= 1e-12
 *        |u.Mv| and u.Mu > 0 (extended on 2026-10-08 from the default Chebyshev degree 2 to degrees 1 and 3, after a fused
 *        kernel had broken degree 1 alone). The AMG-PCG solution is bitwise identical with one thread and with four.
 *  (iv)  (amgtest --large, a few minutes: run it detached) a structural voxel problem of at least 300 000
 *        unknowns (a 60 x 20 x 20 mm cantilever block on 0.5 mm cubes, 610 000 unknowns; 605 160 in fact) solves at least 5 times
 *        faster in wall time with AMG-PCG than with block-Jacobi PCG at the same tolerance (1e-8), the AMG setup
 *        included; setup, solve and peak resident memory are reported, and the two solutions agree within 1e-6
 *        relative in the max norm.
 *  (vi)  TET10 through solid_solve (Kuhn cubes, a 40 x 10 x 10 mm cantilever under a shear traction): multigrid
 *        (linear_solver pcg_amg, the automatic choice above the direct solver's size) equals the direct solver within
 *        1e-8 relative in the max norm at 7 776 unknowns, its iterations are reported at three refinements; with
 *        --large it is timed against the two-level preconditioner it replaced for auto at 418 176 unknowns (reported,
 *        no criterion; added on 2026-10-08 after the scratch measurement that motivated the change: 62 s against 7.8 s at
 *        a load average of about 30).
 *  (v)   Added on 2026-10-08 after the first run of (iv), which measured 1.87 (block-Jacobi needed only 677 iterations
 *        on that compact block, a case far easier for it than the thin curved walls of the nozzle that motivated the
 *        work, where it needed 3 700 to 6 500): the same criterion on a thin-walled voxel ring like the nozzle's
 *        sector (radii 80 and 87 mm, 6 mm high, 0.5 mm cubes, clamped at its base, spinning). (iv) stays as written and
 *        is reported whatever it gives.
 *  (vii) Added on 2026-10-08 after the first runs of (iv) and (v): (v) turned out as easy for block-Jacobi as (iv) (302
 *        iterations: a short wall clamped all along its base). What sets the speed-up is how many iterations
 *        block-Jacobi needs, which grows with the length of the load path in elements times its slenderness; the
 *        nozzle's sector needed 3 700 to 6 500. The same criterion on a slender voxel cantilever of that kind:
 *        120 x 12 x 12 mm on 0.5 mm cubes (450 000 unknowns), clamped at one end, a shear traction at the other. The
 *        timing cases run after one another in one process, so that both solvers of a case see the same machine; the
 *        machine is shared, so the load average is printed with every case.
 *  (viii) Added on 2026-10-08 after the runs of (iv), (v) and (vii) on a quieter machine (3.72, 1.75 and 4.60, with
 *        block-Jacobi at 677, 302 and 990 iterations; one multigrid iteration cost 6.6 block-Jacobi iterations and the
 *        setup about 70): none of them is as hard for block-Jacobi as the nozzle was. The same criterion on a thin
 *        shell of the nozzle's kind, a 3 mm cylindrical wall (radii 80 and 83 mm) 50 mm high on 1 mm cubes, held only
 *        on a 30-degree arc of its base and spinning, so that its soft modes reach across hundreds of elements. Like the
 *        others it is reported whatever it gives; (iv) remains the case written before the first run.
 *  The elasticity problems are solved with the threshold the voxel structural solver passes (AMG_THETA_HEX8, amg.h);
 *  the heat problems with the scalar default.
 *  Change to (i), 2026-10-08, after the first run: the heat problem held the whole face x = 0 under a uniform source,
 *  whose solution depends on x alone. Conjugate gradients then converge in as many iterations as the right side has
 *  distinct modes (Jacobi 16, 32, 64; AMG 15, 16, 16 on 16, 32, 64 cubes a side), which says nothing about a
 *  three-dimensional solve. The problem now holds T = 0 only on the half of that face with y <= 1/2 and heats only the
 *  octant x, y, z > 1/2; the criterion itself is unchanged.
 *
 *   make build/amgtest && ./build/amgtest          (seconds; part of make test-fast)
 *   nohup ./build/amgtest --large > /tmp/openphysics-solvers-amg-large.log 2>&1 &     (all timing cases)
 *   ./build/amgtest --large vii                    (one of iv, v, vi, vii, viii)
 *  The timing cases hold up to 1.4 GB. On this shared machine a run that pages (the memory compressor busy with other
 *  sessions) measures the paging, not the solvers: compare the user and system times that /usr/bin/time -l reports.
 */
#include "../src/fem/amg.h"
#include "../src/fem/hex8.h"
#include "../src/fem/solid.h"
#include "../src/fem/sparse.h"
#include "../src/geom/tetmesh.h"
#include "../src/threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int g_pass, g_fail;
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

static double wall(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static double peak_rss_mb(void) {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
#ifdef __APPLE__
    return (double)ru.ru_maxrss / 1048576.0; /* bytes on macOS */
#else
    return (double)ru.ru_maxrss / 1024.0; /* kilobytes on Linux */
#endif
}

/* ---- a voxel grid and its two problems --------------------------------------------------------------------------- */

typedef struct {
    int nx, ny, nz, nn, ne;
    double h;
    double *xyz;
    int *conn;
    int neq, ncomp; /* equations, components per node (1 heat, 3 elasticity) */
    int *eq;        /* 3 per node (heat: the first only), -1 held */
    CsrMatrix K;
    double *f;
    int *node_of;   /* node of every equation */
    double *B;      /* elasticity: rigid-body modes (neq x 6) */
} Problem;

static int nid(const Problem *p, int i, int j, int k) { return i + (p->nx + 1) * (j + (p->ny + 1) * k); }

static void grid(Problem *p, int nx, int ny, int nz, double h) {
    memset(p, 0, sizeof *p);
    p->nx = nx, p->ny = ny, p->nz = nz, p->h = h;
    p->nn = (nx + 1) * (ny + 1) * (nz + 1), p->ne = nx * ny * nz;
    p->xyz = malloc(3 * (size_t)p->nn * sizeof(double));
    p->conn = malloc(8 * (size_t)p->ne * sizeof(int));
    for (int k = 0; k <= nz; k++)
        for (int j = 0; j <= ny; j++)
            for (int i = 0; i <= nx; i++) {
                int v = nid(p, i, j, k);
                p->xyz[3 * v] = i * h, p->xyz[3 * v + 1] = j * h, p->xyz[3 * v + 2] = k * h;
            }
    int e = 0;
    for (int k = 0; k < nz; k++)
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++, e++) {
                int *c = p->conn + 8 * (size_t)e;
                c[0] = nid(p, i, j, k), c[1] = nid(p, i + 1, j, k), c[2] = nid(p, i + 1, j + 1, k), c[3] = nid(p, i, j + 1, k);
                c[4] = nid(p, i, j, k + 1), c[5] = nid(p, i + 1, j, k + 1), c[6] = nid(p, i + 1, j + 1, k + 1), c[7] = nid(p, i, j + 1, k + 1);
            }
}

static void problem_free(Problem *p) {
    free(p->xyz), free(p->conn), free(p->eq), free(p->f), free(p->node_of), free(p->B);
    csr_free(&p->K);
    memset(p, 0, sizeof *p);
}

/* assembles the element matrix Ke (npe x npe over the element's equations) into every element */
static void assemble(Problem *p, const double *Ke) {
    int npe = 8 * p->ncomp;
    int *ed = malloc((size_t)p->ne * (size_t)npe * sizeof(int));
    for (int e = 0; e < p->ne; e++)
        for (int a = 0; a < 8; a++)
            for (int c = 0; c < p->ncomp; c++) ed[(size_t)e * npe + a * p->ncomp + c] = p->eq[3 * p->conn[8 * (size_t)e + a] + c];
    char err[256];
    if (!csr_from_elements(&p->K, p->neq, p->ne, npe, ed, err, sizeof err)) {
        printf("pattern: %s\n", err);
        exit(2);
    }
    for (int e = 0; e < p->ne; e++) csr_add_element(&p->K, npe, ed + (size_t)e * npe, Ke);
    free(ed);
}

/* heat: unit k, T = 0 on the part y <= 1/2 of the face x = 0, a unit source in the octant x, y, z > 1/2, the rest
 * insulated; the trilinear cube's Laplacian is (h/12) (4 on the diagonal, 0 along an edge of the element, -1 across a
 * face diagonal or the body diagonal) */
static void heat_problem(Problem *p, int n) {
    grid(p, n, n, n, 1.0 / n);
    p->ncomp = 1;
    p->eq = malloc(3 * (size_t)p->nn * sizeof(int));
    for (int v = 0; v < p->nn; v++) {
        int i = v % (n + 1), j = (v / (n + 1)) % (n + 1);
        p->eq[3 * v] = i == 0 && 2 * j <= n ? -1 : p->neq++;
        p->eq[3 * v + 1] = p->eq[3 * v + 2] = -1;
    }
    double Ke[64];
    for (int a = 0; a < 8; a++)
        for (int b = 0; b < 8; b++) {
            int d = 0;
            for (int x = 0; x < 3; x++) d += HEX8_XI[a][x] != HEX8_XI[b][x];
            Ke[8 * a + b] = p->h / 12.0 * (d == 0 ? 4 : (d == 1 ? 0 : -1));
        }
    assemble(p, Ke);
    p->f = calloc((size_t)p->neq, sizeof(double));
    double v8 = p->h * p->h * p->h / 8;
    for (int e = 0; e < p->ne; e++) {
        int i = e % n, j = (e / n) % n, k = e / (n * n);
        if (2 * i < n || 2 * j < n || 2 * k < n) continue;
        for (int a = 0; a < 8; a++) {
            int q = p->eq[3 * p->conn[8 * (size_t)e + a]];
            if (q >= 0) p->f[q] += v8;
        }
    }
    p->node_of = malloc((size_t)p->neq * sizeof(int));
    for (int q = 0; q < p->neq; q++) p->node_of[q] = q;
}

/* elasticity: a cantilever L x W x W of steel, clamped at x = 0, shear traction t (Pa) in -z on x = L */
static void elastic_problem(Problem *p, int nx, int nyz, double h) {
    grid(p, nx, nyz, nyz, h);
    p->ncomp = 3;
    p->eq = malloc(3 * (size_t)p->nn * sizeof(int));
    for (int v = 0; v < p->nn; v++) {
        int i = v % (nx + 1);
        for (int c = 0; c < 3; c++) p->eq[3 * v + c] = i == 0 ? -1 : p->neq++;
    }
    double D[6][6], X[8][3], Ke[576], mdj;
    isotropic_D(200e9, 0.3, D);
    for (int a = 0; a < 8; a++)
        for (int c = 0; c < 3; c++) X[a][c] = 0.5 * (HEX8_XI[a][c] + 1) * h;
    hex8_stiffness(X, D, HEX8_INCOMPATIBLE, Ke, &mdj);
    assemble(p, Ke);
    p->f = calloc((size_t)p->neq, sizeof(double));
    double t = 1e6; /* 1 MPa */
    for (int k = 0; k <= nyz; k++)
        for (int j = 0; j <= nyz; j++) {
            double w = (j == 0 || j == nyz ? 0.5 : 1) * (k == 0 || k == nyz ? 0.5 : 1);
            int q = p->eq[3 * nid(p, nx, j, k) + 2];
            p->f[q] -= t * h * h * w;
        }
    p->node_of = malloc((size_t)p->neq * sizeof(int));
    amg_node_blocks(p->neq, p->nn, p->eq, p->node_of);
    p->B = amg_rigid_modes(p->neq, p->nn, p->xyz, p->eq);
}

/* ---- solvers ---------------------------------------------------------------------------------------------------------- */

typedef struct {
    int iterations;
    double seconds, setup, rel, true_rel;
    bool ok;
    int levels;
    double opc, gridc, mb;
} Run;

static Run solve_pcg(const Problem *p, PrecondType pt, double tol, ThreadPool *pool, double *x) {
    Run r = {0};
    int *block_of = NULL;
    if (pt == PRECOND_BLOCK_JACOBI) block_of = p->node_of;
    AmgOptions ao = {.node_of = p->ncomp == 3 ? p->node_of : NULL, .nb = p->ncomp == 3 ? 6 : 1, .B = p->ncomp == 3 ? p->B : NULL,
                     .theta = p->ncomp == 3 ? AMG_THETA_HEX8 : 0, .pool = pool}; /* as the voxel solvers call it */
    PcgOptions po = {pt, block_of, tol, 200000, pool, NULL, NULL, NULL, &ao};
    SolveStats st;
    char err[512];
    memset(x, 0, (size_t)p->neq * sizeof(double));
    r.ok = pcg_solve(&p->K, p->f, x, &po, &st, err, sizeof err);
    if (!r.ok) printf("  pcg failed: %s\n", err);
    r.iterations = st.iterations, r.seconds = st.seconds, r.rel = st.rel_residual, r.true_rel = st.true_residual;
    r.setup = st.amg_setup_seconds, r.levels = st.amg_levels, r.opc = st.amg_operator_complexity, r.gridc = st.amg_grid_complexity, r.mb = st.amg_mb;
    return r;
}

/* node adjacency of the grid (26 neighbours) for the nested-dissection ordering */
static bool solve_direct(const Problem *p, double *x, double *seconds) {
    double t0 = wall();
    int64_t *adjp = calloc((size_t)p->nn + 1, sizeof(int64_t));
    int *adj = malloc((size_t)p->nn * 26 * sizeof(int));
    for (int k = 0; k <= p->nz; k++)
        for (int j = 0; j <= p->ny; j++)
            for (int i = 0; i <= p->nx; i++) {
                int v = nid(p, i, j, k);
                int64_t w = (int64_t)v * 26, c = 0;
                for (int dk = -1; dk <= 1; dk++)
                    for (int dj = -1; dj <= 1; dj++)
                        for (int di = -1; di <= 1; di++) {
                            int a = i + di, b = j + dj, cc = k + dk;
                            if ((!di && !dj && !dk) || a < 0 || b < 0 || cc < 0 || a > p->nx || b > p->ny || cc > p->nz) continue;
                            adj[w + c++] = nid(p, a, b, cc);
                        }
                adjp[v + 1] = c;
            }
    /* compact */
    int64_t w = 0;
    for (int v = 0; v < p->nn; v++) {
        int64_t c = adjp[v + 1];
        memmove(adj + w, adj + (int64_t)v * 26, (size_t)c * sizeof(int));
        adjp[v] = w;
        w += c;
    }
    adjp[p->nn] = w;
    int *perm = malloc((size_t)p->neq * sizeof(int));
    char err[512];
    bool ok = nested_dissection_order(p->nn, p->xyz, adjp, adj, p->eq, p->neq, perm, err, sizeof err);
    CholFactor F;
    SolveStats st;
    int bad;
    ok = ok && chol_factor(&p->K, perm, &F, NULL, NULL, &st, &bad, err, sizeof err);
    if (ok) {
        chol_solve(&F, p->f, x);
        chol_free(&F);
    } else {
        printf("  direct solve failed: %s\n", err);
    }
    free(adjp), free(adj), free(perm);
    *seconds = wall() - t0;
    return ok;
}

static double max_rel_diff(const double *a, const double *b, int n) {
    double d = 0, m = 0;
    for (int i = 0; i < n; i++) d = fmax(d, fabs(a[i] - b[i])), m = fmax(m, fabs(b[i]));
    return m > 0 ? d / m : d;
}

/* ---- the fast checks ------------------------------------------------------------------------------------------------ */

static void iteration_table(const char *name, Problem *pr, int count, PrecondType classic, ThreadPool *pool) {
    int it_amg[3] = {0}, it_cl[3] = {0};
    printf("  %-10s %9s %8s %10s %9s %6s %7s %7s %9s %9s\n", name, "unknowns", classic == PRECOND_JACOBI ? "jacobi" : "block-j", "AMG", "levels",
           "op.c", "grid.c", "setup s", "AMG s", "classic s");
    for (int r = 0; r < count; r++) {
        Problem *p = &pr[r];
        double *x1 = malloc((size_t)p->neq * sizeof(double)), *x2 = malloc((size_t)p->neq * sizeof(double));
        Run a = solve_pcg(p, PRECOND_AMG, 1e-8, pool, x1);
        Run c = solve_pcg(p, classic, 1e-8, pool, x2);
        it_amg[r] = a.iterations, it_cl[r] = c.iterations;
        printf("  %-10s %9d %8d %10d %9d %6.3f %7.3f %7.3f %9.3f %9.3f\n", "", p->neq, c.iterations, a.iterations, a.levels, a.opc, a.gridc, a.setup,
               a.seconds, c.seconds);
        CHECK(a.ok && c.ok && a.true_rel < 2e-8 && c.true_rel < 2e-8, "%s, %d unknowns: both solves converge (true residuals %.2g, %.2g)", name, p->neq,
              a.true_rel, c.true_rel);
        free(x1), free(x2);
    }
    double g_amg = (double)it_amg[count - 1] / it_amg[0];
    printf("  %s: AMG iterations grow %.2f times from the coarsest to the finest; the classic preconditioner's grow %.2f and %.2f per refinement\n", name,
           g_amg, (double)it_cl[1] / it_cl[0], (double)it_cl[2] / it_cl[1]);
    CHECK(g_amg < 1.5, "(i) %s: AMG iterations grow %.2f times over three refinements (criterion < 1.5)", name, g_amg);
    for (int r = 1; r < count; r++)
        CHECK((double)it_cl[r] / it_cl[r - 1] >= 1.6, "(i) %s: the classic preconditioner's iterations grow %.2f times from refinement %d to %d (>= 1.6)",
              name, (double)it_cl[r] / it_cl[r - 1], r - 1, r);
}

static void direct_agreement(const char *name, Problem *p, ThreadPool *pool) {
    double *xa = malloc((size_t)p->neq * sizeof(double)), *xd = malloc((size_t)p->neq * sizeof(double)), td;
    Run a = solve_pcg(p, PRECOND_AMG, 1e-12, pool, xa);
    bool okd = solve_direct(p, xd, &td);
    double d = okd ? max_rel_diff(xa, xd, p->neq) : INFINITY;
    printf("  %s, %d unknowns: AMG-PCG %d iterations to %.2g (%.3f s), direct %.3f s, max difference %.3g of the max\n", name, p->neq, a.iterations,
           a.true_rel, a.seconds, td, d);
    CHECK(a.ok && okd && d <= 1e-8, "(ii) %s, %d unknowns: AMG-PCG equals the direct solution within %.3g relative (criterion 1e-8)", name, p->neq, d);
    free(xa), free(xd);
}

static void spd_and_threads(Problem *p, ThreadPool *pool4) {
    int n = p->neq;
    double *u = malloc((size_t)n * sizeof(double)), *v = malloc((size_t)n * sizeof(double)), *Mu = malloc((size_t)n * sizeof(double));
    double *Mv = malloc((size_t)n * sizeof(double));
    uint64_t s = 12345;
    for (int i = 0; i < n; i++) {
        s = s * 6364136223846793005ull + 1442695040888963407ull;
        u[i] = (double)(s >> 11) / 9007199254740992.0 - 0.5;
        s = s * 6364136223846793005ull + 1442695040888963407ull;
        v[i] = (double)(s >> 11) / 9007199254740992.0 - 0.5;
    }
    /* the default smoother degree (2) and its neighbours: each takes a different path through the fused kernels */
    for (int degree = 1; degree <= 3; degree++) {
        AmgOptions ao = {.node_of = p->ncomp == 3 ? p->node_of : NULL, .nb = p->ncomp == 3 ? 6 : 1, .B = p->ncomp == 3 ? p->B : NULL,
                         .theta = p->ncomp == 3 ? AMG_THETA_HEX8 : 0, .degree = degree, .pool = pool4};
        char err[512];
        Amg *h = amg_setup(&p->K, &ao, err, sizeof err);
        CHECK(h != NULL, "hierarchy for the symmetry check: %s", err);
        if (!h) continue;
        amg_vcycle(h, u, Mu);
        amg_vcycle(h, v, Mv);
        double uMv = 0, vMu = 0, uMu = 0;
        for (int i = 0; i < n; i++) uMv += u[i] * Mv[i], vMu += v[i] * Mu[i], uMu += u[i] * Mu[i];
        double asym = fabs(uMv - vMu) / fabs(uMv);
        printf("  V-cycle (%d unknowns, Chebyshev degree %d): |u.Mv - v.Mu| / |u.Mv| = %.3g, u.Mu = %.6g\n", n, degree, asym, uMu);
        CHECK(asym <= 1e-12 && uMu > 0, "(iii) the V-cycle of degree %d is symmetric (%.3g) and positive (%.3g)", degree, asym, uMu);
        amg_free(h);
    }
    /* the same solve with one thread and with four */
    double *x1 = malloc((size_t)n * sizeof(double)), *x4 = malloc((size_t)n * sizeof(double));
    Run r1 = solve_pcg(p, PRECOND_AMG, 1e-10, NULL, x1);
    Run r4 = solve_pcg(p, PRECOND_AMG, 1e-10, pool4, x4);
    bool same = r1.ok && r4.ok && r1.iterations == r4.iterations && !memcmp(x1, x4, (size_t)n * sizeof(double));
    printf("  one thread %d iterations (%.3f s), four threads %d iterations (%.3f s), identical: %s\n", r1.iterations, r1.seconds, r4.iterations, r4.seconds,
           same ? "yes" : "no");
    CHECK(same, "(iii) the AMG-PCG solution is bitwise the same with one thread and with four");
    free(u), free(v), free(Mu), free(Mv), free(x1), free(x4);
}

/* ---- TET10 through solid_solve -------------------------------------------------------------------------------------- */

typedef struct {
    int a, b, e, k;
} EdgeRef;

static int edgeref_cmp(const void *x, const void *y) {
    const EdgeRef *p = x, *q = y;
    if (p->a != q->a) return p->a < q->a ? -1 : 1;
    return p->b != q->b ? (p->b < q->b ? -1 : 1) : 0;
}

/* a box L x W x W of n x m x m cubes, six Kuhn tetrahedra each, with mid-edge nodes (TET10) */
static void kuhn_tet10(int n, int m, double L, double W, int *nn_out, int *ne_out, double **xyz_out, int **conn_out) {
    int nc = (n + 1) * (m + 1) * (m + 1), ne = 6 * n * m * m;
    double *xyz = malloc(3 * (size_t)nc * sizeof(double));
    int *c4 = malloc(4 * (size_t)ne * sizeof(int));
#define KID(i, j, k) ((i) + (n + 1) * ((j) + (m + 1) * (k)))
    for (int k = 0; k <= m; k++)
        for (int j = 0; j <= m; j++)
            for (int i = 0; i <= n; i++) {
                double *q = xyz + 3 * (size_t)KID(i, j, k);
                q[0] = L * i / n, q[1] = W * j / m, q[2] = W * k / m;
            }
    static const int PERM[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    int e = 0;
    for (int k = 0; k < m; k++)
        for (int j = 0; j < m; j++)
            for (int i = 0; i < n; i++)
                for (int pp = 0; pp < 6; pp++) {
                    int c[3] = {i, j, k}, v[4];
                    v[0] = KID(c[0], c[1], c[2]);
                    for (int s2 = 0; s2 < 3; s2++) {
                        c[PERM[pp][s2]]++;
                        v[s2 + 1] = KID(c[0], c[1], c[2]);
                    }
                    double X[4][3];
                    for (int a = 0; a < 4; a++) memcpy(X[a], xyz + 3 * (size_t)v[a], sizeof X[a]);
                    if (tet_signed_volume(X) < 0) {
                        int t = v[2];
                        v[2] = v[3], v[3] = t;
                    }
                    memcpy(c4 + 4 * e++, v, sizeof v);
                }
#undef KID
    EdgeRef *er = malloc(6 * (size_t)ne * sizeof *er);
    for (e = 0; e < ne; e++)
        for (int k = 0; k < 6; k++) {
            int a = c4[4 * e + TET_EDGE[k][0]], b = c4[4 * e + TET_EDGE[k][1]];
            er[6 * e + k] = (EdgeRef){a < b ? a : b, a < b ? b : a, e, k};
        }
    qsort(er, 6 * (size_t)ne, sizeof *er, edgeref_cmp);
    int nmid = 0;
    for (int i = 0; i < 6 * ne; i++) nmid += i == 0 || edgeref_cmp(&er[i], &er[i - 1]);
    int nn = nc + nmid;
    double *X10 = malloc(3 * (size_t)nn * sizeof(double));
    int *conn = malloc(10 * (size_t)ne * sizeof(int));
    memcpy(X10, xyz, 3 * (size_t)nc * sizeof(double));
    for (e = 0; e < ne; e++) memcpy(conn + 10 * (size_t)e, c4 + 4 * e, 4 * sizeof(int));
    int id = nc - 1;
    for (int i = 0; i < 6 * ne; i++) {
        if (i == 0 || edgeref_cmp(&er[i], &er[i - 1])) {
            id++;
            for (int d = 0; d < 3; d++) X10[3 * (size_t)id + d] = 0.5 * (xyz[3 * (size_t)er[i].a + d] + xyz[3 * (size_t)er[i].b + d]);
        }
        conn[10 * (size_t)er[i].e + 4 + er[i].k] = id;
    }
    free(er), free(xyz), free(c4);
    *nn_out = nn, *ne_out = ne, *xyz_out = X10, *conn_out = conn;
}

/* the TET10 cantilever (steel, clamped at x = 0, 1 MPa shear on x = L) by the given solver: displacements (3 nn) */
static bool tet10_cantilever(int n, int m, SolidSolver solver, ThreadPool *pool, double **u, int *nn_out, SolveStats *st) {
    const double L = 0.040, W = 0.010;
    int nn, ne;
    double *xyz;
    int *conn;
    kuhn_tet10(n, m, L, W, &nn, &ne, &xyz, &conn);
    unsigned char *fixed = calloc(3 * (size_t)nn, 1);
    double *force = calloc(3 * (size_t)nn, sizeof(double));
    for (int v = 0; v < nn; v++)
        if (xyz[3 * v] < 1e-12) fixed[3 * v] = fixed[3 * v + 1] = fixed[3 * v + 2] = 1;
    for (int e = 0; e < ne; e++)
        for (int f = 0; f < 4; f++) {
            bool on = true;
            for (int q = 0; q < 3; q++) on &= fabs(xyz[3 * (size_t)conn[10 * (size_t)e + TET_FACE[f][q]]] - L) < 1e-12;
            if (!on) continue;
            double X[10][3], fe[30], t[3] = {0, 0, -1e6}, area, nrm[3];
            for (int a = 0; a < 10; a++) memcpy(X[a], xyz + 3 * (size_t)conn[10 * (size_t)e + a], sizeof X[a]);
            tet_face_load(SOLID_ELEM_TET10, (const double (*)[3])X, f, t, fe, &area, nrm);
            for (int a = 0; a < 10; a++)
                for (int k = 0; k < 3; k++) force[3 * (size_t)conn[10 * (size_t)e + a] + k] += fe[3 * a + k];
        }
    SolidMaterial mat = {200e9, 0.3, 7850};
    HexModel hm = {nn, ne, xyz, conn, NULL, 1, &mat, HEX8_FULL, NULL, .elem_type = SOLID_ELEM_TET10};
    SolidLoads Ld = {fixed, NULL, force, NULL, {0, 0, 0}};
    SolidOptions o = {solver, 1e-12, 100000, 0, pool, NULL, NULL};
    SolidResult r;
    char err[256];
    bool ok = solid_solve(&hm, &Ld, &o, &r, err, sizeof err);
    if (ok) {
        *u = r.u, r.u = NULL;
        *st = r.stats;
        solid_result_free(&r);
    } else {
        printf("  TET10 solve failed: %s\n", err);
    }
    *nn_out = nn;
    free(fixed), free(force), free(xyz), free(conn);
    return ok;
}

static void tet10_checks(ThreadPool *pool, bool timing) {
    if (!timing) {
        printf("== (vi) TET10 through solid_solve\n");
        int sizes[3][2] = {{8, 2}, {16, 4}, {32, 8}};
        for (int i = 0; i < 3; i++) {
            double *ua = NULL;
            int nn;
            SolveStats sa;
            bool ok = tet10_cantilever(sizes[i][0], sizes[i][1], SOLID_SOLVER_PCG_AMG, pool, &ua, &nn, &sa);
            printf("  TET10 %d x %d x %d cubes, %d nodes: %s %d iterations, %d levels, operator complexity %.3f, %.3f s\n", sizes[i][0], sizes[i][1],
                   sizes[i][1], nn, sa.method, sa.iterations, sa.amg_levels, sa.amg_operator_complexity, sa.seconds);
            CHECK(ok && sa.converged, "(vi) TET10 multigrid converges at %d nodes", nn);
            if (i == 1 && ok) {
                double *ud = NULL;
                SolveStats sd;
                bool okd = tet10_cantilever(sizes[i][0], sizes[i][1], SOLID_SOLVER_DIRECT, pool, &ud, &nn, &sd);
                double d = okd ? max_rel_diff(ua, ud, 3 * nn) : INFINITY;
                printf("  against the direct solver (%.3f s): max difference %.3g of the max\n", sd.seconds, d);
                CHECK(okd && d <= 1e-8, "(vi) TET10 multigrid equals the direct solution within 1e-8 (%.3g)", d);
                free(ud);
            }
            free(ua);
        }
        return;
    }
    printf("== (vi) TET10, 418 176 unknowns: multigrid against the two-level preconditioner (reported)\n");
    double *u1 = NULL, *u2 = NULL;
    int nn;
    SolveStats s1, s2;
    bool ok1 = tet10_cantilever(64, 16, SOLID_SOLVER_PCG_AMG, pool, &u1, &nn, &s1);
    printf("  %s: %d iterations, %.2f s (setup %.2f s, %d levels, operator complexity %.3f, %.0f MB); peak memory %.0f MB\n", s1.method, s1.iterations,
           s1.seconds, s1.amg_setup_seconds, s1.amg_levels, s1.amg_operator_complexity, s1.amg_mb, peak_rss_mb());
    bool ok2 = tet10_cantilever(64, 16, SOLID_SOLVER_PCG, pool, &u2, &nn, &s2);
    printf("  %s: %d iterations, %.2f s (coarse factor %.0f MB); speed-up %.2f; displacements differ by %.3g of the max\n", s2.method, s2.iterations,
           s2.seconds, s2.factor_mb, s2.seconds / s1.seconds, ok1 && ok2 ? max_rel_diff(u1, u2, 3 * nn) : INFINITY);
    CHECK(ok1 && ok2, "(vi) both TET10 solves succeeded");
    free(u1), free(u2);
}

/* a voxel ring r0 <= r <= r1 (m) of height H on cubes of size h, steel, clamped at z = 0 where the polar angle lies within
 * +-arc of the x axis (pi: the whole base), spinning: the centrifugal body force rho omega^2 r along the radius
 * (rho omega^2 = 1e9 N/m^4) */
static void ring_problem(Problem *p, double r0, double r1, double H, double h, double arc) {
    memset(p, 0, sizeof *p);
    int n = (int)ceil(r1 / h) + 1, nz = (int)lround(H / h), side = 2 * n;
    p->h = h, p->ncomp = 3;
    int *node = malloc((size_t)(side + 1) * (side + 1) * (nz + 1) * sizeof(int));
    for (size_t q = 0; q < (size_t)(side + 1) * (side + 1) * (nz + 1); q++) node[q] = -1;
#define GID(i, j, k) (((size_t)(k) * (side + 1) + (size_t)(j)) * (side + 1) + (size_t)(i))
    int cap = 1 << 16;
    p->conn = malloc(8 * (size_t)cap * sizeof(int));
    for (int k = 0; k < nz; k++)
        for (int j = 0; j < side; j++)
            for (int i = 0; i < side; i++) {
                double xc = (i - n + 0.5) * h, yc = (j - n + 0.5) * h, rc = sqrt(xc * xc + yc * yc);
                if (rc < r0 || rc > r1) continue;
                if (p->ne == cap) cap *= 2, p->conn = realloc(p->conn, 8 * (size_t)cap * sizeof(int));
                int c[8][3] = {{i, j, k}, {i + 1, j, k}, {i + 1, j + 1, k}, {i, j + 1, k}, {i, j, k + 1}, {i + 1, j, k + 1}, {i + 1, j + 1, k + 1}, {i, j + 1, k + 1}};
                for (int a = 0; a < 8; a++) {
                    size_t gid = GID(c[a][0], c[a][1], c[a][2]);
                    if (node[gid] < 0) node[gid] = p->nn++;
                    p->conn[8 * (size_t)p->ne + a] = node[gid];
                }
                p->ne++;
            }
    p->xyz = malloc(3 * (size_t)p->nn * sizeof(double));
    for (int k = 0; k <= nz; k++)
        for (int j = 0; j <= side; j++)
            for (int i = 0; i <= side; i++) {
                int v = node[GID(i, j, k)];
                if (v >= 0) p->xyz[3 * v] = (i - n) * h, p->xyz[3 * v + 1] = (j - n) * h, p->xyz[3 * v + 2] = k * h;
            }
#undef GID
    free(node);
    p->eq = malloc(3 * (size_t)p->nn * sizeof(int));
    for (int v = 0; v < p->nn; v++)
        for (int c = 0; c < 3; c++)
            p->eq[3 * v + c] = p->xyz[3 * v + 2] < 0.5 * h && fabs(atan2(p->xyz[3 * v + 1], p->xyz[3 * v])) <= arc ? -1 : p->neq++;
    double D[6][6], X[8][3], Ke[576], mdj;
    isotropic_D(200e9, 0.3, D);
    for (int a = 0; a < 8; a++)
        for (int c = 0; c < 3; c++) X[a][c] = 0.5 * (HEX8_XI[a][c] + 1) * h;
    hex8_stiffness(X, D, HEX8_INCOMPATIBLE, Ke, &mdj);
    assemble(p, Ke);
    p->f = calloc((size_t)p->neq, sizeof(double));
    for (int e = 0; e < p->ne; e++) {
        double xc[3] = {0, 0, 0};
        for (int a = 0; a < 8; a++)
            for (int c = 0; c < 3; c++) xc[c] += 0.125 * p->xyz[3 * (size_t)p->conn[8 * (size_t)e + a] + c];
        for (int a = 0; a < 8; a++)
            for (int c = 0; c < 2; c++) {
                int q = p->eq[3 * p->conn[8 * (size_t)e + a] + c];
                if (q >= 0) p->f[q] += 1e9 * xc[c] * h * h * h / 8;
            }
    }
    p->node_of = malloc((size_t)p->neq * sizeof(int));
    amg_node_blocks(p->neq, p->nn, p->eq, p->node_of);
    p->B = amg_rigid_modes(p->neq, p->nn, p->xyz, p->eq);
}

static double load_average(void) {
    double l[3] = {0, 0, 0};
    return getloadavg(l, 3) > 0 ? l[0] : -1;
}

static bool timing_case(const char *tag, Problem *p, ThreadPool *pool, double *speed_out) {
    printf("  %d unknowns, %d elements, %lld matrix entries (%.0f MB); peak memory so far %.0f MB; load average %.1f\n", p->neq, p->ne,
           (long long)p->K.nnz, csr_memory_mb(&p->K), peak_rss_mb(), load_average());
    double *xa = malloc((size_t)p->neq * sizeof(double)), *xb = malloc((size_t)p->neq * sizeof(double));
    Run a = solve_pcg(p, PRECOND_AMG, 1e-8, pool, xa);
    printf("  AMG-PCG: %d iterations, setup %.2f s, total %.2f s (solve %.2f s), %d levels, operator complexity %.3f, grid complexity %.3f, hierarchy "
           "%.0f MB; peak memory %.0f MB\n",
           a.iterations, a.setup, a.seconds, a.seconds - a.setup, a.levels, a.opc, a.gridc, a.mb, peak_rss_mb());
    Run b = solve_pcg(p, PRECOND_BLOCK_JACOBI, 1e-8, pool, xb);
    printf("  block-Jacobi PCG: %d iterations, %.2f s; peak memory %.0f MB; load average %.1f\n", b.iterations, b.seconds, peak_rss_mb(), load_average());
    double d = max_rel_diff(xa, xb, p->neq), speed = b.seconds / a.seconds;
    printf("  speed-up %.2f (setup included); solutions differ by %.3g of the max\n", speed, d);
    CHECK(p->neq >= 300000, "%s at least 300 000 unknowns (%d)", tag, p->neq);
    CHECK(a.ok && b.ok && speed >= 5, "%s AMG-PCG at least 5 times faster than block-Jacobi (%.2f)", tag, speed);
    CHECK(d <= 1e-6, "%s the two solutions agree within 1e-6 relative (%.3g)", tag, d);
    free(xa), free(xb);
    *speed_out = speed;
    return a.ok && b.ok;
}

/* the timing cases, all or one (iv, v, vi, vii), each in turn so that a process holds one problem at a time */
static int large(ThreadPool *pool, const char *only) {
    Problem p;
    double speed;
    if (!only || !strcmp(only, "iv")) {
        printf("== (iv) a structural voxel problem of at least 300 000 unknowns: a 60 x 20 x 20 mm cantilever block\n");
        elastic_problem(&p, 120, 40, 0.5e-3); /* 60 x 20 x 20 mm on 0.5 mm cubes */
        timing_case("(iv)", &p, pool, &speed);
        problem_free(&p);
    }
    if (!only || !strcmp(only, "v")) {
        printf("== (v) a thin-walled voxel ring like the nozzle's sector: radii 80 and 87 mm, 6 mm high, 0.5 mm cubes, spinning\n");
        ring_problem(&p, 0.080, 0.087, 0.006, 0.5e-3, M_PI);
        timing_case("(v)", &p, pool, &speed);
        problem_free(&p);
    }
    if (!only || !strcmp(only, "vii")) {
        printf("== (vii) a slender voxel cantilever 120 x 12 x 12 mm on 0.5 mm cubes\n");
        elastic_problem(&p, 240, 24, 0.5e-3);
        timing_case("(vii)", &p, pool, &speed);
        problem_free(&p);
    }
    if (!only || !strcmp(only, "viii")) {
        printf("== (viii) a thin cylindrical shell held on a 30-degree arc of its base: radii 80 and 83 mm, 50 mm high, 1 mm cubes, spinning\n");
        ring_problem(&p, 0.080, 0.083, 0.050, 1e-3, M_PI / 12);
        timing_case("(viii)", &p, pool, &speed);
        problem_free(&p);
    }
    if (!only || !strcmp(only, "vi")) tet10_checks(pool, true);
    return 0;
}

int main(int argc, char **argv) {
    bool big = argc > 1 && !strcmp(argv[1], "--large");
    int threads = cpu_perf_count();
    ThreadPool *pool = pool_create(threads > 0 ? threads : 1), *pool4 = pool_create(4);
    if (big) {
        large(pool, argc > 2 ? argv[2] : NULL);
    } else {
        printf("== (i) iterations against refinement\n");
        Problem heat[3], el[3];
        for (int r = 0; r < 3; r++) heat_problem(&heat[r], 16 << r);
        iteration_table("heat", heat, 3, PRECOND_JACOBI, pool);
        for (int r = 0; r < 3; r++) elastic_problem(&el[r], 16 << r, 4 << r, 2.5e-3 / (1 << r));
        iteration_table("elasticity", el, 3, PRECOND_BLOCK_JACOBI, pool);
        printf("== (ii) agreement with the direct solver\n");
        for (int r = 0; r < 2; r++) direct_agreement("heat", &heat[r], pool);
        for (int r = 0; r < 2; r++) direct_agreement("elasticity", &el[r], pool);
        printf("== (iii) symmetry, positivity and thread independence\n");
        spd_and_threads(&heat[1], pool4);
        spd_and_threads(&el[1], pool4);
        for (int r = 0; r < 3; r++) problem_free(&heat[r]), problem_free(&el[r]);
        tet10_checks(pool, false);
    }
    pool_destroy(pool), pool_destroy(pool4);
    printf("\namgtest: %d passed, %d failed (peak memory %.0f MB)\n", g_pass, g_fail, peak_rss_mb());
    return g_fail ? 1 : 0;
}
