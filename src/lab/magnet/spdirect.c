/* spdirect.c - sparse symmetric direct solves (spdirect.h): Accelerate on macOS, the engine's supernodal Cholesky
 * everywhere. Part of the core on every system since 2026-11-07 (src/lab/lab.mk); SPDIRECT_NO_ACCELERATE builds the
 * other systems' branch on a Mac, for the compile check of docs/lab/kernel.md S7. */
#include "spdirect.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../fem/snchol.h"
#include "../../threads.h"
#include "../kernel/kn_lu.h"

#if defined(__APPLE__) && !defined(SPDIRECT_NO_ACCELERATE)
#define SPD_HAVE_ACCELERATE 1
#include <Accelerate/Accelerate.h>
#else
#define SPD_HAVE_ACCELERATE 0
#endif

struct SpDirect {
    int n;
    bool builtin;
#if SPD_HAVE_ACCELERATE
    SparseOpaqueFactorization_Double f;
    long *starts;
    int *rows;
    double *vals;
#endif
    SnChol *F;
    double bytes;
    long long nnz;
    char method[128];
};

SpdBackend spd_backend(void) {
#if SPD_HAVE_ACCELERATE
    const char *e = getenv("OPENPHYSICS_SPARSE");
    return e && !strcmp(e, "builtin") ? SPD_BUILTIN : SPD_ACCELERATE;
#else
    return SPD_BUILTIN;
#endif
}

/* kn_lu.h: whether the kernel's non-symmetric LU (kn_lu.c, Accelerate's) is there. It lives here, in the core on every
 * system, rather than in kn_lu.c, which links only with MFEM, so that kerneltest links in a clone without MFEM; the gate
 * is the one kn_lu.c compiles by (2026-11-08). */
bool kn_lu_available(char *why, size_t whylen) {
#if SPD_HAVE_ACCELERATE
    if (spd_backend() == SPD_ACCELERATE) return true;
    snprintf(why, whylen, "the built-in sparse solver chosen by OPENPHYSICS_SPARSE=builtin has no LU for a non-symmetric system "
                          "(Accelerate's is used without that setting)");
#else
    snprintf(why, whylen, "a non-symmetric sparse direct solve needs the LU of Apple's Accelerate, which this system does not have: "
                          "it needs macOS for now (docs/lab/kernel.md)");
#endif
    return false;
}

const char *spd_backend_description(void) {
    return spd_backend() == SPD_ACCELERATE
               ? "Accelerate: sparse Cholesky in a METIS order (a pivoted LDL^T when a pivot fails)"
               : "built-in: supernodal Cholesky (src/fem/snchol) in a nested-dissection order, by the unknowns' coordinates where given";
}

/* ---- Accelerate ----------------------------------------------------------------------------------------------------- */

#if SPD_HAVE_ACCELERATE
static SpDirect *factor(int n, const int *row_ptr, const int *col, const double *val, bool indefinite, char *err, size_t errlen) {
    SpDirect *s = calloc(1, sizeof *s);
    if (!s) return NULL;
    s->n = n;
    /* the lower triangle in compressed columns: for a symmetric matrix, column j is row j, entries at or below it */
    long nnz = 0;
    for (int r = 0; r < n; r++)
        for (int k = row_ptr[r]; k < row_ptr[r + 1]; k++) nnz += col[k] >= r;
    s->starts = malloc(sizeof(long) * (size_t)(n + 1));
    s->rows = malloc(sizeof(int) * (size_t)nnz);
    s->vals = malloc(sizeof(double) * (size_t)nnz);
    if (!s->starts || !s->rows || !s->vals) {
        snprintf(err, errlen, "spdirect: out of memory for %ld entries", nnz);
        spd_free(s);
        return NULL;
    }
    long q = 0;
    for (int r = 0; r < n; r++) {
        s->starts[r] = q;
        for (int k = row_ptr[r]; k < row_ptr[r + 1]; k++)
            if (col[k] >= r) s->rows[q] = col[k], s->vals[q] = val[k], q++;
    }
    s->starts[n] = q;
    SparseMatrix_Double A = {
        .structure = {.rowCount = n, .columnCount = n, .columnStarts = s->starts, .rowIndices = s->rows,
                      .attributes = {.kind = SparseSymmetric, .triangle = SparseLowerTriangle}, .blockSize = 1},
        .data = s->vals};
    SparseSymbolicFactorOptions sym = {.control = SparseDefaultControl, .orderMethod = SparseOrderMetis,
                                       .malloc = malloc, .free = free, .reportError = NULL};
    SparseNumericFactorOptions num = {.control = SparseDefaultControl, .scalingMethod = SparseScalingDefault,
                                      .pivotTolerance = indefinite ? 0.01 : 0, .zeroTolerance = 0};
    s->f = SparseFactor(indefinite ? SparseFactorizationLDLTSBK : SparseFactorizationCholesky, A, sym, num);
    snprintf(s->method, sizeof s->method, "Accelerate: %s, METIS order", indefinite ? "LDL^T (Bunch-Kaufman)" : "Cholesky");
    if (s->f.status != SparseStatusOK && !indefinite) {
        /* nearly semidefinite (a curl-curl system's gradients carry only a tiny regularising mass): pivoted LDL^T */
        SparseCleanup(s->f);
        num.pivotTolerance = 0.01;
        s->f = SparseFactor(SparseFactorizationLDLTSBK, A, sym, num);
        snprintf(s->method, sizeof s->method, "Accelerate: LDL^T (Bunch-Kaufman) after Cholesky failed, METIS order");
    }
    if (s->f.status != SparseStatusOK) {
        snprintf(err, errlen, "spdirect: Cholesky and LDL^T factorisations failed (status %d: singular or out of memory)", (int)s->f.status);
        SparseCleanup(s->f);
        s->f.status = SparseStatusReleased;
        spd_free(s);
        return NULL;
    }
    s->bytes = (double)s->f.symbolicFactorization.factorSize_Double;
    return s;
}
#endif

/* ---- built-in ------------------------------------------------------------------------------------------------------- */

typedef struct {
    double x, y, z;
    int i;
} SpdPoint;

static int cmp_point(const void *a, const void *b) {
    const SpdPoint *p = a, *q = b;
    if (p->x != q->x) return p->x < q->x ? -1 : 1;
    if (p->y != q->y) return p->y < q->y ? -1 : 1;
    if (p->z != q->z) return p->z < q->z ? -1 : 1;
    return (p->i > q->i) - (p->i < q->i);
}

typedef struct {
    int c;
    double v;
} SpdEntry;

static int cmp_entry(const void *a, const void *b) {
    int x = ((const SpdEntry *)a)->c, y = ((const SpdEntry *)b)->c;
    return (x > y) - (x < y);
}

/* the order by coordinates: the unknowns at one point form a node, the nodes are dissected by planes (snchol_nd_nodes),
 * and each node's unknowns follow one another in increasing index. false when the coordinates are not all finite. */
static bool coord_order(const CsrMatrix *A, const double *xyz, int *perm, char *err, size_t errlen) {
    int n = A->n;
    for (size_t k = 0; k < 3 * (size_t)n; k++)
        if (!isfinite(xyz[k])) return false;
    SpdPoint *pt = malloc((size_t)n * sizeof(SpdPoint));
    int *node = malloc((size_t)n * sizeof(int)), *mark = NULL, *adj = NULL, *order = NULL, *memp = NULL, *mem = NULL;
    double *nxyz = NULL;
    int64_t *adjp = NULL;
    bool ok = false;
    if (!pt || !node) goto done;
    for (int i = 0; i < n; i++) pt[i] = (SpdPoint){xyz[3 * (size_t)i], xyz[3 * (size_t)i + 1], xyz[3 * (size_t)i + 2], i};
    qsort(pt, (size_t)n, sizeof(SpdPoint), cmp_point);
    int nn = 0;
    for (int k = 0; k < n; k++) {
        if (k == 0 || pt[k].x != pt[k - 1].x || pt[k].y != pt[k - 1].y || pt[k].z != pt[k - 1].z) nn++;
        node[pt[k].i] = nn - 1;
    }
    nxyz = malloc(3 * (size_t)nn * sizeof(double)), memp = calloc((size_t)nn + 1, sizeof(int)), mem = malloc((size_t)n * sizeof(int));
    mark = malloc((size_t)nn * sizeof(int)), adjp = calloc((size_t)nn + 1, sizeof(int64_t)), order = malloc((size_t)nn * sizeof(int));
    if (!nxyz || !memp || !mem || !mark || !adjp || !order) goto done;
    for (int i = 0; i < n; i++) memp[node[i] + 1]++;
    for (int v = 0; v < nn; v++) memp[v + 1] += memp[v];
    {
        int *fill = malloc((size_t)(nn ? nn : 1) * sizeof(int));
        if (!fill) goto done;
        memcpy(fill, memp, (size_t)nn * sizeof(int));
        for (int i = 0; i < n; i++) { /* in increasing index within each node */
            int v = node[i];
            if (fill[v] == memp[v]) nxyz[3 * (size_t)v] = xyz[3 * (size_t)i], nxyz[3 * (size_t)v + 1] = xyz[3 * (size_t)i + 1], nxyz[3 * (size_t)v + 2] = xyz[3 * (size_t)i + 2];
            mem[fill[v]++] = i;
        }
        free(fill);
    }
    /* the node graph: two nodes are neighbours when an unknown of one is coupled to an unknown of the other */
    for (int v = 0; v < nn; v++) mark[v] = -1;
    for (int v = 0; v < nn; v++)
        for (int m = memp[v]; m < memp[v + 1]; m++)
            for (int64_t k = A->rowptr[mem[m]]; k < A->rowptr[mem[m] + 1]; k++) {
                int u = node[A->col[k]];
                if (u != v && mark[u] != v) mark[u] = v, adjp[v + 1]++;
            }
    for (int v = 0; v < nn; v++) adjp[v + 1] += adjp[v];
    if (!(adj = malloc((size_t)(adjp[nn] ? adjp[nn] : 1) * sizeof(int)))) goto done;
    for (int v = 0; v < nn; v++) mark[v] = -1;
    for (int v = 0; v < nn; v++) {
        int64_t w = adjp[v];
        for (int m = memp[v]; m < memp[v + 1]; m++)
            for (int64_t k = A->rowptr[mem[m]]; k < A->rowptr[mem[m] + 1]; k++) {
                int u = node[A->col[k]];
                if (u != v && mark[u] != v) mark[u] = v, adj[w++] = u;
            }
    }
    int count = 0;
    if (!snchol_nd_nodes(nn, nxyz, adjp, adj, NULL, order, &count, err, errlen) || count != nn) goto done;
    {
        int k = 0;
        for (int i = 0; i < nn; i++)
            for (int m = memp[order[i]]; m < memp[order[i] + 1]; m++) perm[k++] = mem[m];
    }
    ok = true;
done:
    free(pt), free(node), free(mark), free(adj), free(order), free(memp), free(mem), free(nxyz), free(adjp);
    return ok;
}

static SpDirect *builtin_factor(int n, const int *row_ptr, const int *col, const double *val, const double *xyz, char *err, size_t errlen) {
    SpDirect *s = calloc(1, sizeof *s);
    CsrMatrix A = {0};
    int *perm = NULL;
    if (!s) return NULL;
    s->n = n, s->builtin = true;
    /* the symmetric matrix the upper triangle by rows says (what Accelerate reads as the lower one by columns), both
     * triangles stored and each row sorted, as snchol takes it */
    A.n = n;
    A.rowptr = calloc((size_t)n + 1, sizeof(int64_t));
    if (!A.rowptr) goto oom;
    for (int r = 0; r < n; r++)
        for (int k = row_ptr[r]; k < row_ptr[r + 1]; k++) {
            int c = col[k];
            if (c < r) continue;
            if (c >= n) {
                snprintf(err, errlen, "spdirect: column %d of row %d is outside the %d equations", c, r, n);
                goto fail;
            }
            A.rowptr[r + 1]++;
            if (c > r) A.rowptr[c + 1]++;
        }
    for (int r = 0; r < n; r++) A.rowptr[r + 1] += A.rowptr[r];
    A.nnz = A.rowptr[n];
    A.col = malloc((size_t)(A.nnz ? A.nnz : 1) * sizeof(int));
    A.val = malloc((size_t)(A.nnz ? A.nnz : 1) * sizeof(double));
    if (!A.col || !A.val) goto oom;
    {
        int64_t *fill = malloc((size_t)(n ? n : 1) * sizeof(int64_t));
        if (!fill) goto oom;
        memcpy(fill, A.rowptr, (size_t)n * sizeof(int64_t));
        /* rows in increasing order, so that row c receives its entries (c, r), r < c, before its own (c, c'), c' >= c:
         * each row comes out sorted when the given rows are */
        for (int r = 0; r < n; r++)
            for (int k = row_ptr[r]; k < row_ptr[r + 1]; k++) {
                int c = col[k];
                if (c < r) continue;
                int64_t q = fill[r]++;
                A.col[q] = c, A.val[q] = val[k];
                if (c > r) q = fill[c]++, A.col[q] = r, A.val[q] = val[k];
            }
        free(fill);
    }
    for (int r = 0; r < n; r++) { /* MFEM does not promise sorted rows: sort where needed, and refuse a repeated column */
        int64_t a = A.rowptr[r], b = A.rowptr[r + 1];
        bool sorted = true;
        for (int64_t k = a + 1; k < b; k++) sorted = sorted && A.col[k] > A.col[k - 1];
        if (sorted) continue;
        int64_t m = b - a;
        SpdEntry *e = malloc((size_t)m * sizeof(SpdEntry));
        if (!e) goto oom;
        for (int64_t k = 0; k < m; k++) e[k] = (SpdEntry){A.col[a + k], A.val[a + k]};
        qsort(e, (size_t)m, sizeof(SpdEntry), cmp_entry);
        bool repeated = false;
        for (int64_t k = 0; k < m; k++) A.col[a + k] = e[k].c, A.val[a + k] = e[k].v, repeated = repeated || (k && e[k].c == e[k - 1].c);
        free(e);
        if (repeated) {
            snprintf(err, errlen, "spdirect: row %d holds a column twice", r);
            goto fail;
        }
    }
    perm = malloc((size_t)(n ? n : 1) * sizeof(int));
    if (!perm) goto oom;
    {
        bool by_xyz = xyz && coord_order(&A, xyz, perm, err, errlen);
        if (!by_xyz && !snchol_nd_graph(n, A.rowptr, A.col, perm, err, errlen)) goto fail;
        snprintf(s->method, sizeof s->method, "built-in: supernodal Cholesky, nested dissection by %s",
                 by_xyz ? "the unknowns' coordinates" : "the matrix graph");
    }
    s->F = snchol_analyse(&A, perm, err, errlen);
    if (!s->F) goto fail;
    {
        ThreadPool *pool = pool_create(cpu_perf_count() > 0 ? cpu_perf_count() : 1);
        int bad = -1;
        char e2[256] = "";
        bool ok = snchol_factor(s->F, &A, pool, &bad, e2, sizeof e2);
        pool_destroy(pool);
        if (!ok) {
            (void)bad;
            snprintf(err, errlen, "spdirect: the built-in Cholesky stopped: %s; Accelerate would try a pivoted LDL^T here, which the built-in "
                                  "solver does not have", e2);
            goto fail;
        }
    }
    s->bytes = 8.0 * (double)snchol_stored(s->F);
    s->nnz = (long long)snchol_nnz(s->F);
    free(perm), free(A.rowptr), free(A.col), free(A.val);
    return s;
oom:
    snprintf(err, errlen, "spdirect: out of memory for the built-in factorisation (%d equations)", n);
fail:
    free(perm), free(A.rowptr), free(A.col), free(A.val);
    spd_free(s);
    return NULL;
}

/* ---- the interface -------------------------------------------------------------------------------------------------- */

SpDirect *spd_factor_with(SpdBackend b, int n, const int *row_ptr, const int *col, const double *val, const double *xyz, char *err,
                          size_t errlen) {
    if (b == SPD_BUILTIN) return builtin_factor(n, row_ptr, col, val, xyz, err, errlen);
#if SPD_HAVE_ACCELERATE
    return factor(n, row_ptr, col, val, false, err, errlen);
#else
    snprintf(err, errlen, "spdirect: Accelerate is a framework of macOS, which this system does not have");
    return NULL;
#endif
}

SpDirect *spd_factor_xyz(int n, const int *row_ptr, const int *col, const double *val, const double *xyz, char *err, size_t errlen) {
    return spd_factor_with(spd_backend(), n, row_ptr, col, val, xyz, err, errlen);
}

SpDirect *spd_factor(int n, const int *row_ptr, const int *col, const double *val, char *err, size_t errlen) {
    return spd_factor_with(spd_backend(), n, row_ptr, col, val, NULL, err, errlen);
}

SpDirect *spd_factor_indefinite(int n, const int *row_ptr, const int *col, const double *val, char *err, size_t errlen) {
#if SPD_HAVE_ACCELERATE
    if (spd_backend() == SPD_ACCELERATE) return factor(n, row_ptr, col, val, true, err, errlen);
#endif
    (void)n, (void)row_ptr, (void)col, (void)val;
    snprintf(err, errlen, "spdirect: a symmetric indefinite system needs a pivoted LDL^T, which the built-in solver does not have "
                          "(Accelerate's, on macOS only for now)");
    return NULL;
}

bool spd_solve(SpDirect *s, double *x) {
    if (!s) return false;
    if (s->builtin) return s->F && snchol_solve(s->F, x, x);
#if SPD_HAVE_ACCELERATE
    if (s->f.status != SparseStatusOK) return false;
    DenseVector_Double b = {.count = s->n, .data = x};
    SparseSolve(s->f, b);
    return true;
#else
    return false;
#endif
}

double spd_factor_bytes(const SpDirect *s) { return s ? s->bytes : 0; }

const char *spd_method(const SpDirect *s) { return s ? s->method : ""; }

long long spd_factor_nnz(const SpDirect *s) { return s ? s->nnz : 0; }

void spd_free(SpDirect *s) {
    if (!s) return;
#if SPD_HAVE_ACCELERATE
    if (!s->builtin && s->f.status == SparseStatusOK) SparseCleanup(s->f);
    free(s->starts), free(s->rows), free(s->vals);
#endif
    snchol_free(s->F);
    free(s);
}
