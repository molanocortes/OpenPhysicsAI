/* spdirecttest.c - the sparse symmetric direct solve of src/lab/magnet/spdirect.h on its built-in backend (the engine's
 * supernodal Cholesky, src/fem/snchol), and against Apple's Accelerate on macOS.
 *
 * Criteria, written on 2026-11-07 before the built-in backend's first run (docs/lab/kernel.md, "Without Accelerate"):
 *   S1  snchol_nd_graph returns a permutation, every index once, on (a) the 27-point pattern of a 16 x 16 x 16 grid
 *       numbered at random, (b) the same with three unknowns per node on a 10 x 10 x 10 grid, numbered at random by
 *       node, (c) two disjoint 8 x 8 x 8 grids in one matrix, (d) (a) with 50 more rows that hold only their diagonal.
 *       On (a) and (b) its factor (snchol's nonzeros of L) is no larger than that of the grid's lexicographic numbering,
 *       a band order. Its ratio to the coordinate order's factor on the same grid is printed, not judged.
 *   S2  on (a) as a matrix (the grid's graph Laplacian plus 1e-2 on the diagonal) and on a linear-elastic stiffness of
 *       8 x 8 x 8 trilinear hexahedra (hex8_stiffness, E 1, nu 0.3, one face held), in each order: the built-in
 *       solution's normwise backward error |b - A x| / (|A| |x| + |b|) (infinity norms) under 1e-13, and on macOS its
 *       distance to Accelerate's solution under 1e-9 of that solution's 2-norm. The negated Laplacian, the Laplacian
 *       without its shift (singular) and any call of spd_factor_indefinite are refused with a message and no factor.
 *
 *   build/spdirecttest      (a few seconds) */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../src/fem/hex8.h"
#include "../src/fem/snchol.h"
#include "../src/fem/sparse.h"
#include "../src/lab/magnet/spdirect.h"

static int failures;

static void verdict(int ok, const char *name) {
    printf("  %s: %s\n", name, ok ? "pass" : "FAIL");
    fflush(stdout);
    if (!ok) failures++;
}

static double wall(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static uint64_t rng = 0x9E3779B97F4A7C15ull;
static uint32_t rnd(void) {
    rng = rng * 6364136223846793005ull + 1442695040888963407ull;
    return (uint32_t)(rng >> 33);
}
static double urand(void) { return (rnd() + 0.5) / 2147483648.0 - 1.0; } /* in (-1, 1) */

/* a matrix in both forms: int rows for spdirect, the CsrMatrix (int64 rows) for snchol */
typedef struct {
    int n;
    int *rp, *col;
    double *val;
    CsrMatrix A;
    double *xyz; /* 3 n, or NULL */
} Mat;

static void mat_free(Mat *m) {
    free(m->rp), free(m->col), free(m->val), free(m->A.rowptr), free(m->xyz);
    memset(m, 0, sizeof *m);
}

typedef struct {
    int c;
    double v;
} Ent;
static int cmp_ent(const void *a, const void *b) {
    int x = ((const Ent *)a)->c, y = ((const Ent *)b)->c;
    return (x > y) - (x < y);
}

/* from rows of (column, value) lists, sorted here */
static void mat_from_rows(Mat *m, int n, Ent **rows, const int *len) {
    m->n = n;
    m->rp = malloc(((size_t)n + 1) * sizeof(int));
    m->rp[0] = 0;
    for (int r = 0; r < n; r++) m->rp[r + 1] = m->rp[r] + len[r];
    m->col = malloc((size_t)m->rp[n] * sizeof(int));
    m->val = malloc((size_t)m->rp[n] * sizeof(double));
    for (int r = 0; r < n; r++) {
        qsort(rows[r], (size_t)len[r], sizeof(Ent), cmp_ent);
        for (int k = 0; k < len[r]; k++) m->col[m->rp[r] + k] = rows[r][k].c, m->val[m->rp[r] + k] = rows[r][k].v;
    }
    m->A.n = n, m->A.nnz = m->rp[n];
    m->A.rowptr = malloc(((size_t)n + 1) * sizeof(int64_t));
    for (int r = 0; r <= n; r++) m->A.rowptr[r] = m->rp[r];
    m->A.col = m->col, m->A.val = m->val;
}

/* the 27-point pattern of an nx x ny x nz grid of nodes, b unknowns a node, nodes numbered by num[lexicographic index]
 * (NULL: lexicographic); values: the graph Laplacian of the nodes, coupled component by component, plus shift on the
 * diagonal (sign -1 negates it). Unit spacing for the coordinates. */
static void grid(Mat *m, int nx, int ny, int nz, int b, const int *num, double shift, double sign) {
    int nn = nx * ny * nz, n = nn * b;
    Ent **rows = malloc((size_t)n * sizeof(Ent *));
    int *len = calloc((size_t)n, sizeof(int));
    m->xyz = malloc(3 * (size_t)n * sizeof(double));
    for (int k = 0; k < nz; k++)
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++) {
                int L = i + nx * (j + ny * k), node = num ? num[L] : L;
                for (int c = 0; c < b; c++) {
                    int r = node * b + c;
                    rows[r] = malloc(27 * sizeof(Ent));
                    m->xyz[3 * (size_t)r] = i, m->xyz[3 * (size_t)r + 1] = j, m->xyz[3 * (size_t)r + 2] = k;
                    int deg = 0;
                    for (int dk = -1; dk <= 1; dk++)
                        for (int dj = -1; dj <= 1; dj++)
                            for (int di = -1; di <= 1; di++) {
                                int ii = i + di, jj = j + dj, kk = k + dk;
                                if (ii < 0 || jj < 0 || kk < 0 || ii >= nx || jj >= ny || kk >= nz || (!di && !dj && !dk)) continue;
                                int L2 = ii + nx * (jj + ny * kk), node2 = num ? num[L2] : L2;
                                rows[r][len[r]++] = (Ent){node2 * b + c, -sign};
                                deg++;
                            }
                    rows[r][len[r]++] = (Ent){r, sign * (deg + shift)};
                }
            }
    /* the other components of a node's neighbours, with zero values: the pattern of a vector field */
    if (b > 1)
        for (int r = 0; r < n; r++) {
            int base = len[r];
            Ent *e = realloc(rows[r], (size_t)base * b * sizeof(Ent));
            rows[r] = e;
            int c = r % b;
            for (int q = 0; q < base; q++)
                for (int c2 = 0; c2 < b; c2++)
                    if (c2 != c) e[len[r]++] = (Ent){e[q].c - c + c2, 0.0};
        }
    mat_from_rows(m, n, rows, len);
    for (int r = 0; r < n; r++) free(rows[r]);
    free(rows), free(len);
}

static void random_numbering(int nn, int *num) {
    for (int i = 0; i < nn; i++) num[i] = i;
    for (int i = nn - 1; i > 0; i--) {
        int j = (int)(rnd() % (uint32_t)(i + 1)), t = num[i];
        num[i] = num[j], num[j] = t;
    }
}

static bool is_perm(const int *p, int n) {
    unsigned char *seen = calloc((size_t)n, 1);
    bool ok = true;
    for (int i = 0; i < n && ok; i++) ok = p[i] >= 0 && p[i] < n && !seen[p[i]], ok && (seen[p[i]] = 1);
    free(seen);
    return ok;
}

static long long fill(const Mat *m, const int *perm) {
    char err[256];
    SnChol *F = snchol_analyse(&m->A, perm, err, sizeof err);
    long long z = F ? (long long)snchol_nnz(F) : -1;
    snchol_free(F);
    return z;
}

/* the order that numbers unknowns as the lexicographic grid does: perm[new] = old */
static void lex_perm(int nn, int b, const int *num, int *perm) {
    for (int L = 0; L < nn; L++)
        for (int c = 0; c < b; c++) perm[L * b + c] = num[L] * b + c;
}

static void s1(void) {
    printf("S1 the graph order: a permutation, and fewer nonzeros of L than a band order\n");
    char err[256];
    /* (a) */
    {
        int nn = 16 * 16 * 16, *num = malloc((size_t)nn * sizeof(int));
        random_numbering(nn, num);
        Mat m = {0};
        grid(&m, 16, 16, 16, 1, num, 1e-2, 1);
        int *p = malloc((size_t)m.n * sizeof(int)), *lex = malloc((size_t)m.n * sizeof(int));
        double t = wall();
        bool ok = snchol_nd_graph(m.n, m.A.rowptr, m.A.col, p, err, sizeof err);
        t = wall() - t;
        lex_perm(nn, 1, num, lex);
        long long fg = ok ? fill(&m, p) : -1, fl = fill(&m, lex);
        SpDirect *s = spd_factor_with(SPD_BUILTIN, m.n, m.rp, m.col, m.val, m.xyz, err, sizeof err);
        long long fc = spd_factor_nnz(s);
        spd_free(s);
        printf("  (a) 16^3 grid, 27 points, numbered at random: %d unknowns, ordered in %.3f s; nonzeros of L: graph order %lld, "
               "lexicographic %lld, by coordinates %lld (graph / coordinates %.2f, not judged)\n",
               m.n, t, fg, fl, fc, fc > 0 ? (double)fg / fc : NAN);
        verdict(ok && is_perm(p, m.n), "S1a a permutation");
        verdict(ok && fg > 0 && fg <= fl, "S1a no more fill than the lexicographic band order");
        free(p), free(lex), free(num), mat_free(&m);
    }
    /* (b) */
    {
        int nn = 10 * 10 * 10, *num = malloc((size_t)nn * sizeof(int));
        random_numbering(nn, num);
        Mat m = {0};
        grid(&m, 10, 10, 10, 3, num, 1e-2, 1);
        int *p = malloc((size_t)m.n * sizeof(int)), *lex = malloc((size_t)m.n * sizeof(int));
        bool ok = snchol_nd_graph(m.n, m.A.rowptr, m.A.col, p, err, sizeof err);
        lex_perm(nn, 3, num, lex);
        long long fg = ok ? fill(&m, p) : -1, fl = fill(&m, lex);
        SpDirect *s = spd_factor_with(SPD_BUILTIN, m.n, m.rp, m.col, m.val, m.xyz, err, sizeof err);
        long long fc = spd_factor_nnz(s);
        spd_free(s);
        bool together = ok; /* the three unknowns of a node follow one another */
        for (int i = 0; ok && i + 2 < m.n; i += 3) together = together && p[i] % 3 == 0 && p[i + 1] == p[i] + 1 && p[i + 2] == p[i] + 2;
        printf("  (b) 10^3 grid, 3 unknowns a node, numbered at random by node: %d unknowns; nonzeros of L: graph order %lld, "
               "lexicographic %lld, by coordinates %lld (graph / coordinates %.2f, not judged); a node's unknowns together: %s\n",
               m.n, fg, fl, fc, fc > 0 ? (double)fg / fc : NAN, together ? "yes" : "no");
        verdict(ok && is_perm(p, m.n), "S1b a permutation");
        verdict(ok && fg > 0 && fg <= fl, "S1b no more fill than the lexicographic band order");
        free(p), free(lex), free(num), mat_free(&m);
    }
    /* (c) two disjoint grids */
    {
        Mat g = {0}, m = {0};
        grid(&g, 8, 8, 8, 1, NULL, 1e-2, 1);
        int n = 2 * g.n;
        Ent **rows = malloc((size_t)n * sizeof(Ent *));
        int *len = malloc((size_t)n * sizeof(int));
        for (int r = 0; r < n; r++) {
            int r0 = r % g.n, off = r < g.n ? 0 : g.n;
            len[r] = g.rp[r0 + 1] - g.rp[r0];
            rows[r] = malloc((size_t)len[r] * sizeof(Ent));
            for (int k = 0; k < len[r]; k++) rows[r][k] = (Ent){g.col[g.rp[r0] + k] + off, g.val[g.rp[r0] + k]};
        }
        mat_from_rows(&m, n, rows, len);
        for (int r = 0; r < n; r++) free(rows[r]);
        free(rows), free(len);
        int *p = malloc((size_t)n * sizeof(int));
        bool ok = snchol_nd_graph(n, m.A.rowptr, m.A.col, p, err, sizeof err);
        printf("  (c) two disjoint 8^3 grids: %d unknowns, nonzeros of L %lld\n", n, ok ? fill(&m, p) : -1);
        verdict(ok && is_perm(p, n), "S1c a permutation");
        free(p), mat_free(&g), mat_free(&m);
    }
    /* (d) (a) with 50 rows of their diagonal alone */
    {
        int nn = 16 * 16 * 16, *num = malloc((size_t)nn * sizeof(int));
        random_numbering(nn, num);
        Mat g = {0}, m = {0};
        grid(&g, 16, 16, 16, 1, num, 1e-2, 1);
        int n = g.n + 50;
        Ent **rows = malloc((size_t)n * sizeof(Ent *));
        int *len = malloc((size_t)n * sizeof(int));
        for (int r = 0; r < n; r++) {
            if (r >= g.n) {
                len[r] = 1, rows[r] = malloc(sizeof(Ent)), rows[r][0] = (Ent){r, 1.0};
                continue;
            }
            len[r] = g.rp[r + 1] - g.rp[r];
            rows[r] = malloc((size_t)len[r] * sizeof(Ent));
            for (int k = 0; k < len[r]; k++) rows[r][k] = (Ent){g.col[g.rp[r] + k], g.val[g.rp[r] + k]};
        }
        mat_from_rows(&m, n, rows, len);
        for (int r = 0; r < n; r++) free(rows[r]);
        free(rows), free(len);
        int *p = malloc((size_t)n * sizeof(int));
        bool ok = snchol_nd_graph(n, m.A.rowptr, m.A.col, p, err, sizeof err);
        printf("  (d) (a) and 50 rows of a diagonal alone: %d unknowns, nonzeros of L %lld\n", n, ok ? fill(&m, p) : -1);
        verdict(ok && is_perm(p, n), "S1d a permutation");
        free(p), free(num), mat_free(&g), mat_free(&m);
    }
}

/* |b - A x|inf / (|A|inf |x|inf + |b|inf) */
static double backward_error(const Mat *m, const double *x, const double *b) {
    double rmax = 0, amax = 0, xmax = 0, bmax = 0;
    for (int r = 0; r < m->n; r++) {
        double s = b[r], a = 0;
        for (int k = m->rp[r]; k < m->rp[r + 1]; k++) s -= m->val[k] * x[m->col[k]], a += fabs(m->val[k]);
        rmax = fmax(rmax, fabs(s)), amax = fmax(amax, a), xmax = fmax(xmax, fabs(x[r])), bmax = fmax(bmax, fabs(b[r]));
    }
    return rmax / (amax * xmax + bmax);
}

/* solves m x = b on the built-in backend in both orders and, on macOS, on Accelerate; judges S2 */
static void solve_both_ways(const char *name, const Mat *m) {
    int n = m->n;
    double *b = malloc((size_t)n * sizeof(double)), *x = malloc((size_t)n * sizeof(double)), *xa = malloc((size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) b[i] = urand();
    char err[512] = "";
    bool have_acc = false;
    double ta = wall();
    SpDirect *a = spd_factor_with(SPD_ACCELERATE, n, m->rp, m->col, m->val, NULL, err, sizeof err);
    ta = wall() - ta;
    if (a) {
        memcpy(xa, b, (size_t)n * sizeof(double));
        have_acc = spd_solve(a, xa);
        printf("  %s, Accelerate: factor %.1f MB in %.3f s\n", name, spd_factor_bytes(a) / 1048576.0, ta);
    } else {
        printf("  %s: no Accelerate here (%s)\n", name, err);
    }
    for (int w = 0; w < 2; w++) {
        const char *how = w ? "coordinates" : "graph";
        double t = wall();
        SpDirect *s = spd_factor_with(SPD_BUILTIN, n, m->rp, m->col, m->val, w ? m->xyz : NULL, err, sizeof err);
        t = wall() - t;
        if (!s) {
            printf("  %s, built-in by %s: %s\n", name, how, err);
            char lab[160];
            snprintf(lab, sizeof lab, "S2 %s by %s: factored", name, how);
            verdict(0, lab);
            continue;
        }
        memcpy(x, b, (size_t)n * sizeof(double));
        bool ok = spd_solve(s, x);
        double be = backward_error(m, x, b), dist = 0, norm = 0;
        if (have_acc) {
            for (int i = 0; i < n; i++) dist += (x[i] - xa[i]) * (x[i] - xa[i]), norm += xa[i] * xa[i];
            dist = sqrt(dist / norm);
        }
        printf("  %s, built-in by %s (%s): factor %.1f MB (%lld nonzeros of L) in %.3f s; backward error %.2e", name, how, spd_method(s),
               spd_factor_bytes(s) / 1048576.0, spd_factor_nnz(s), t, be);
        if (have_acc) printf("; from Accelerate's solution %.2e of its norm; factor %.2f times Accelerate's", dist, spd_factor_bytes(s) / spd_factor_bytes(a));
        printf("\n");
        char lab[160];
        snprintf(lab, sizeof lab, "S2 %s by %s: backward error under 1e-13", name, how);
        verdict(ok && be < 1e-13, lab);
        if (have_acc) {
            snprintf(lab, sizeof lab, "S2 %s by %s: within 1e-9 of Accelerate's solution", name, how);
            verdict(ok && dist < 1e-9, lab);
        }
        spd_free(s);
    }
    spd_free(a);
    free(b), free(x), free(xa);
}

/* the stiffness of nc^3 trilinear hexahedra on the unit cube, E 1, nu 0.3, the face x = 0 held */
static void elastic_cube(Mat *m, int nc) {
    int np = nc + 1, nn = np * np * np;
    int *eq = malloc(3 * (size_t)nn * sizeof(int)), neq = 0;
    for (int k = 0; k < np; k++)
        for (int j = 0; j < np; j++)
            for (int i = 0; i < np; i++)
                for (int c = 0; c < 3; c++) eq[3 * (i + np * (j + np * k)) + c] = i == 0 ? -1 : neq++;
    int ne = nc * nc * nc, *edofs = malloc((size_t)ne * 24 * sizeof(int));
    static const int corner[8][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
    for (int k = 0, e = 0; k < nc; k++)
        for (int j = 0; j < nc; j++)
            for (int i = 0; i < nc; i++, e++)
                for (int a = 0; a < 8; a++)
                    for (int c = 0; c < 3; c++)
                        edofs[e * 24 + 3 * a + c] = eq[3 * ((i + corner[a][0]) + np * ((j + corner[a][1]) + np * (k + corner[a][2]))) + c];
    CsrMatrix K;
    char err[256];
    csr_from_elements(&K, neq, ne, 24, edofs, err, sizeof err);
    double D[6][6], X[8][3], Ke[24 * 24], h = 1.0 / nc, mind;
    isotropic_D(1.0, 0.3, D);
    for (int a = 0; a < 8; a++)
        for (int c = 0; c < 3; c++) X[a][c] = corner[a][c] * h;
    hex8_stiffness(X, D, HEX8_FULL, Ke, &mind); /* every element the same cube */
    for (int e = 0; e < ne; e++) csr_add_element(&K, 24, edofs + e * 24, Ke);
    m->n = neq;
    m->rp = malloc(((size_t)neq + 1) * sizeof(int));
    for (int r = 0; r <= neq; r++) m->rp[r] = (int)K.rowptr[r];
    m->col = K.col, m->val = K.val;
    m->A = K;
    m->xyz = malloc(3 * (size_t)neq * sizeof(double));
    for (int k = 0; k < np; k++)
        for (int j = 0; j < np; j++)
            for (int i = 0; i < np; i++)
                for (int c = 0; c < 3; c++) {
                    int q = eq[3 * (i + np * (j + np * k)) + c];
                    if (q >= 0) m->xyz[3 * (size_t)q] = i * h, m->xyz[3 * (size_t)q + 1] = j * h, m->xyz[3 * (size_t)q + 2] = k * h;
                }
    free(eq), free(edofs);
}

static void s2(void) {
    printf("S2 the solve: backward error, agreement with Accelerate, refusals\n");
    int nn = 16 * 16 * 16, *num = malloc((size_t)nn * sizeof(int));
    random_numbering(nn, num);
    Mat lap = {0};
    grid(&lap, 16, 16, 16, 1, num, 1e-2, 1);
    solve_both_ways("Laplacian 16^3 + 1e-2", &lap);
    Mat el = {0};
    elastic_cube(&el, 8);
    solve_both_ways("elasticity 8^3 hexahedra", &el);
    free(el.rp), free(el.xyz), csr_free(&el.A);
    char err[512] = "";
    Mat neg = {0}, sing = {0};
    grid(&neg, 16, 16, 16, 1, num, 1e-2, -1);
    SpDirect *s = spd_factor_with(SPD_BUILTIN, neg.n, neg.rp, neg.col, neg.val, neg.xyz, err, sizeof err);
    printf("  the negated Laplacian: %s\n", s ? "factored" : err);
    verdict(!s && strstr(err, "not positive"), "S2 the negated Laplacian refused with a message");
    spd_free(s);
    err[0] = 0;
    grid(&sing, 16, 16, 16, 1, num, 0.0, 1);
    s = spd_factor_with(SPD_BUILTIN, sing.n, sing.rp, sing.col, sing.val, sing.xyz, err, sizeof err);
    printf("  the Laplacian without its shift (singular): %s\n", s ? "factored" : err);
    verdict(!s && err[0], "S2 the singular Laplacian refused with a message");
    spd_free(s);
    err[0] = 0;
    setenv("OPENPHYSICS_SPARSE", "builtin", 1); /* the indefinite entry follows spd_backend() */
    s = spd_factor_indefinite(lap.n, lap.rp, lap.col, lap.val, err, sizeof err);
    unsetenv("OPENPHYSICS_SPARSE");
    printf("  spd_factor_indefinite on the built-in backend: %s\n", s ? "factored" : err);
    verdict(!s && strstr(err, "LDL^T"), "S2 spd_factor_indefinite refused with a message");
    spd_free(s);
    mat_free(&lap), mat_free(&neg), mat_free(&sing), free(num);
}

int main(void) {
    double t0 = wall();
    printf("sparse solver by default here: %s\n", spd_backend_description());
    s1();
    s2();
    printf("spdirecttest: %s (%d failures, %.1f s)\n", failures ? "FAIL" : "pass", failures, wall() - t0);
    return failures ? 1 : 0;
}
