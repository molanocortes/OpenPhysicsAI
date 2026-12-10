/* amg.c - smoothed-aggregation algebraic multigrid (amg.h) */
#include "amg.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double wall(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

enum {
    PAR_ROWS = 8192,  /* rows above which a kernel runs on the pool */
    LANCZOS_STEPS = 15, /* the largest Ritz value is within 0.2 % (elasticity) and 1 % (heat) of rho on the test problems */
    COARSE_FACTOR_MAX = 8000000, /* entries of the coarsest level's Cholesky factor (about 100 MB); above, it is smoothed */
    COARSE_DIRECT_N = 30000,     /* a coarsest level with more unknowns is smoothed without trying to factorise it */
};

typedef struct {
    CsrMatrix A;        /* owned on the coarse levels */
    const CsrMatrix *M; /* the level's matrix: the caller's on level 0 */
    double *dinv;
    double rho;         /* spectral radius estimate of D^-1 A */
    CsrMatrix P, R;     /* to the next level: P is n x n_next (rows of the CsrMatrix: n), R = P^T */
    double *x, *b, *r, *d, *dn;
} Level;

struct Amg {
    int nlev;
    Level lev[AMG_MAX_LEVELS];
    CholFactor F;      /* the coarsest level */
    bool coarse_smooth; /* the coarsest level is smoothed instead (coarsening stalled on a level too large to factorise) */
    int degree;
    ThreadPool *pool;
    AmgStats st;
};

const AmgStats *amg_stats(const Amg *h) { return &h->st; }

/* ---- threaded kernels of the cycle --------------------------------------------------------------------------- */

typedef struct {
    const CsrMatrix *A;
    const double *dinv, *b, *xin;
    double *x, *r, *d, *dn, *y;
    double c0, c1, c2;
    bool add; /* also apply the update that follows (x += the direction just computed), saving a pass and a barrier */
} Kern;

static void run(ThreadPool *pool, int n, ParallelFn fn, void *ctx) {
    if (pool && n >= PAR_ROWS) pool_for(pool, n, 1024, fn, ctx);
    else fn(ctx, 0, n, 0);
}

/* r = b - A x, d = c2 D^-1 r (x is read by every row, so it cannot be updated here) */
static void k_resid(void *vc, int begin, int end, int tid) {
    Kern *k = vc;
    const CsrMatrix *A = k->A;
    (void)tid;
    for (int i = begin; i < end; i++) {
        double s = 0;
        for (int64_t p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) s += A->val[p] * k->x[A->col[p]];
        double ri = k->b[i] - s;
        k->r[i] = ri;
        k->d[i] = k->c2 * k->dinv[i] * ri;
    }
}

/* x += d */
static void k_add(void *vc, int begin, int end, int tid) {
    Kern *k = vc;
    (void)tid;
    for (int i = begin; i < end; i++) k->x[i] += k->d[i];
}

/* x = c0 D^-1 b (a single update from x = 0) */
static void k_start(void *vc, int begin, int end, int tid) {
    Kern *k = vc;
    (void)tid;
    for (int i = begin; i < end; i++) k->x[i] = k->c0 * k->dinv[i] * k->b[i];
}

/* the first step from x = 0 with d = c0 D^-1 b formed on the fly: x = d, r = b - A d, dn = c1 d + c2 D^-1 r (and x += dn) */
static void k_first(void *vc, int begin, int end, int tid) {
    Kern *k = vc;
    const CsrMatrix *A = k->A;
    (void)tid;
    for (int i = begin; i < end; i++) {
        double s = 0;
        for (int64_t p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) {
            int j = A->col[p];
            s += A->val[p] * (k->c0 * k->dinv[j] * k->b[j]);
        }
        double di = k->c0 * k->dinv[i] * k->b[i], ri = k->b[i] - s;
        k->x[i] = di;
        k->r[i] = ri;
        k->dn[i] = k->c1 * di + k->c2 * k->dinv[i] * ri;
        if (k->add) k->x[i] += k->dn[i];
    }
}

/* x += d, r -= A d, dn = c1 d + c2 D^-1 r (and x += dn); d is read by every row, so the new direction goes to dn */
static void k_step(void *vc, int begin, int end, int tid) {
    Kern *k = vc;
    const CsrMatrix *A = k->A;
    (void)tid;
    for (int i = begin; i < end; i++) {
        double s = 0;
        for (int64_t p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) s += A->val[p] * k->d[A->col[p]];
        k->x[i] += k->d[i];
        double ri = k->r[i] - s;
        k->r[i] = ri;
        k->dn[i] = k->c1 * k->d[i] + k->c2 * k->dinv[i] * ri;
        if (k->add) k->x[i] += k->dn[i];
    }
}

/* y = A x */
static void k_spmv(void *vc, int begin, int end, int tid) {
    Kern *k = vc;
    const CsrMatrix *A = k->A;
    (void)tid;
    for (int i = begin; i < end; i++) {
        double s = 0;
        for (int64_t p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) s += A->val[p] * k->xin[A->col[p]];
        k->y[i] = s;
    }
}

/* y += A x */
static void k_spmv_add(void *vc, int begin, int end, int tid) {
    Kern *k = vc;
    const CsrMatrix *A = k->A;
    (void)tid;
    for (int i = begin; i < end; i++) {
        double s = 0;
        for (int64_t p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) s += A->val[p] * k->xin[A->col[p]];
        k->y[i] += s;
    }
}

/* Chebyshev smoothing of A x = b with D^-1 over [rho/30, 1.1 rho] (Saad, Iterative Methods for Sparse Linear Systems,
 * algorithm 12.1, with the diagonal as preconditioner): degree updates of x. zero: start from x = 0. residual: leave
 * r = b - A x for the restriction (pre-smoothing); otherwise the last update is x += d alone, done inside the step that
 * forms d (it reads only d of other rows), or as a pass of its own after the residual of a degree-1 post-smoothing (which
 * reads x of other rows). Every kernel is one pass over the rows and one barrier of the pool; the arithmetic is that of
 * the textbook recurrence, operation for operation. */
static void chebyshev(Amg *h, Level *L, const double *b, double *x, bool zero, bool residual, int degree) {
    const CsrMatrix *A = L->M;
    int n = A->n;
    double hi = 1.1 * L->rho, lo = L->rho / 30.0, th = 0.5 * (hi + lo), de = 0.5 * (hi - lo), sig = th / de, rho_old = 1.0 / sig;
    Kern k = {.A = A, .dinv = L->dinv, .b = b, .x = x, .r = L->r, .d = L->d, .dn = L->dn, .c0 = 1.0 / th, .c2 = 1.0 / th};
    int steps = residual ? degree : degree - 1; /* updates that take a product with A */
    if (!zero) {
        run(h->pool, n, k_resid, &k);
        if (steps == 0) run(h->pool, n, k_add, &k);
    } else if (steps == 0) {
        run(h->pool, n, k_start, &k);
    }
    for (int it = 1; it <= steps; it++) {
        double rho_new = 1.0 / (2.0 * sig - rho_old);
        k.c1 = rho_new * rho_old;
        k.c2 = 2.0 * rho_new / de;
        k.add = !residual && it == steps;
        run(h->pool, n, zero && it == 1 ? k_first : k_step, &k);
        double *t = k.d;
        k.d = k.dn, k.dn = t;
        rho_old = rho_new;
    }
    L->d = k.d, L->dn = k.dn;
}

static void cycle(Amg *h, int l, const double *b, double *x) {
    if (l == h->nlev - 1) {
        if (h->coarse_smooth) chebyshev(h, &h->lev[l], b, x, true, false, 2 * h->degree > 4 ? 2 * h->degree : 4);
        else chol_solve(&h->F, b, x);
        return;
    }
    Level *L = &h->lev[l], *C = &h->lev[l + 1];
    chebyshev(h, L, b, x, true, true, h->degree);
    Kern kr = {.A = &L->R, .xin = L->r, .y = C->b};
    run(h->pool, L->R.n, k_spmv, &kr);
    cycle(h, l + 1, C->b, C->x);
    Kern kp = {.A = &L->P, .xin = C->x, .y = x};
    run(h->pool, L->P.n, k_spmv_add, &kp);
    chebyshev(h, L, b, x, false, false, h->degree);
}

void amg_vcycle(Amg *h, const double *r, double *z) { cycle(h, 0, r, z); }

/* ---- setup helpers ---------------------------------------------------------------------------------------------- */

static int cmp_int(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    return x < y ? -1 : (x > y);
}

/* largest eigenvalue of D^-1 A: Lanczos on D^-1/2 A D^-1/2 from a fixed pseudo-random start, then the largest
 * eigenvalue of the tridiagonal matrix by bisection on its Sturm sequence */
static double estimate_rho(const CsrMatrix *A, const double *dinv, ThreadPool *pool) {
    int n = A->n, steps = n < LANCZOS_STEPS ? n : LANCZOS_STEPS;
    if (n == 0) return 1;
    double *s = malloc((size_t)n * sizeof(double)), *v = malloc((size_t)n * sizeof(double)), *vo = calloc((size_t)n, sizeof(double));
    double *w = malloc((size_t)n * sizeof(double)), *t = malloc((size_t)n * sizeof(double));
    double alpha[LANCZOS_STEPS + 1], beta[LANCZOS_STEPS + 2];
    if (!s || !v || !vo || !w || !t) {
        free(s), free(v), free(vo), free(w), free(t);
        double g = 0; /* Gershgorin bound on D^-1 A when memory is short */
        for (int i = 0; i < n; i++) {
            double r = 0;
            for (int64_t p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) r += fabs(A->val[p]);
            g = fmax(g, r * dinv[i]);
        }
        return g;
    }
    uint64_t seed = 0x9e3779b97f4a7c15ull;
    double nv = 0;
    for (int i = 0; i < n; i++) {
        s[i] = sqrt(dinv[i]);
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        v[i] = (double)(seed >> 11) / 9007199254740992.0 - 0.5;
        nv += v[i] * v[i];
    }
    nv = sqrt(nv);
    for (int i = 0; i < n; i++) v[i] /= nv;
    beta[0] = 0;
    int k = 0;
    for (int j = 0; j < steps; j++) {
        for (int i = 0; i < n; i++) t[i] = s[i] * v[i];
        Kern km = {.A = A, .xin = t, .y = w};
        run(pool, n, k_spmv, &km);
        double a = 0;
        for (int i = 0; i < n; i++) w[i] = s[i] * w[i] - beta[j] * vo[i], a += w[i] * v[i];
        double bb = 0;
        for (int i = 0; i < n; i++) w[i] -= a * v[i], bb += w[i] * w[i];
        alpha[j] = a;
        beta[j + 1] = sqrt(bb);
        k = j + 1;
        if (!(beta[j + 1] > 1e-12 * fabs(a))) break;
        for (int i = 0; i < n; i++) vo[i] = v[i], v[i] = w[i] / beta[j + 1];
    }
    free(s), free(v), free(vo), free(w), free(t);
    /* Gershgorin interval of the tridiagonal matrix, then bisection for its largest eigenvalue */
    double lo = INFINITY, hi = -INFINITY;
    for (int j = 0; j < k; j++) {
        double r = (j > 0 ? fabs(beta[j]) : 0) + (j + 1 < k ? fabs(beta[j + 1]) : 0);
        lo = fmin(lo, alpha[j] - r), hi = fmax(hi, alpha[j] + r);
    }
    for (int it = 0; it < 200 && hi - lo > 1e-12 * fmax(fabs(hi), 1e-300); it++) {
        double mid = 0.5 * (lo + hi);
        int count = 0; /* eigenvalues below mid */
        double q = 1;
        for (int j = 0; j < k; j++) {
            q = alpha[j] - mid - (j > 0 ? beta[j] * beta[j] / q : 0);
            if (q == 0) q = 1e-300;
            if (q < 0) count++;
        }
        if (count == k) hi = mid; /* every eigenvalue lies below mid */
        else lo = mid;
    }
    return hi;
}

/* reverse Cuthill-McKee ordering of a symmetric pattern (perm[new] = old), from a pseudo-peripheral node of every
 * connected component */
static bool rcm_order(const CsrMatrix *A, int *perm) {
    int n = A->n;
    int *level = malloc((size_t)(n ? n : 1) * sizeof(int)), *queue = malloc((size_t)(n ? n : 1) * sizeof(int));
    int *deg = malloc((size_t)(n ? n : 1) * sizeof(int));
    if (!level || !queue || !deg) {
        free(level), free(queue), free(deg);
        return false;
    }
    for (int i = 0; i < n; i++) {
        deg[i] = (int)(A->rowptr[i + 1] - A->rowptr[i]);
        level[i] = -1;
    }
    int nout = 0;
    for (int start = 0; start < n; start++) {
        if (level[start] >= 0) continue;
        /* pseudo-peripheral node: repeat breadth-first searches from the farthest node of least degree (in the part of
         * the queue after the components already ordered) */
        int root = start, ecc = -1;
        for (int pass = 0; pass < 8; pass++) {
            int head = nout, tail = nout, last = root;
            queue[tail++] = root;
            level[root] = 0;
            while (head < tail) {
                int u = queue[head++];
                last = u;
                for (int64_t p = A->rowptr[u]; p < A->rowptr[u + 1]; p++) {
                    int v = A->col[p];
                    if (level[v] < 0) level[v] = level[u] + 1, queue[tail++] = v;
                }
            }
            int far = level[last], best = last;
            for (int q = nout; q < tail; q++)
                if (level[queue[q]] == far && deg[queue[q]] < deg[best]) best = queue[q];
            for (int q = nout; q < tail; q++) level[queue[q]] = -1;
            if (far <= ecc) break;
            ecc = far;
            root = best;
        }
        /* Cuthill-McKee from the root: neighbours in increasing degree */
        int head = nout, tail = nout;
        queue[tail++] = root;
        level[root] = 0;
        while (head < tail) {
            int u = queue[head++];
            int first = tail;
            for (int64_t p = A->rowptr[u]; p < A->rowptr[u + 1]; p++) {
                int v = A->col[p];
                if (level[v] < 0) level[v] = 1, queue[tail++] = v;
            }
            for (int a = first + 1; a < tail; a++) /* insertion sort by degree, then index: deterministic */
                for (int b = a; b > first && (deg[queue[b]] < deg[queue[b - 1]] || (deg[queue[b]] == deg[queue[b - 1]] && queue[b] < queue[b - 1])); b--) {
                    int x = queue[b];
                    queue[b] = queue[b - 1], queue[b - 1] = x;
                }
        }
        nout = tail;
    }
    for (int i = 0; i < n; i++) perm[i] = queue[n - 1 - i];
    free(level), free(queue), free(deg);
    return true;
}

/* ---- one level of the setup ------------------------------------------------------------------------------------- */

/* the nodes of a level: compact ids, and the equations of each node in increasing order */
typedef struct {
    int nn;
    int *node;   /* n: compact node of every equation */
    int *nstart; /* nn + 1 */
    int *neqs;   /* n */
} Nodes;

static void nodes_free(Nodes *N) { free(N->node), free(N->nstart), free(N->neqs); }

static bool nodes_build(int n, const int *node_of, Nodes *N, char *err, size_t errlen) {
    memset(N, 0, sizeof *N);
    N->node = malloc((size_t)(n ? n : 1) * sizeof(int));
    if (!N->node) goto oom;
    if (!node_of) {
        for (int i = 0; i < n; i++) N->node[i] = i;
        N->nn = n;
    } else {
        int mx = -1;
        for (int i = 0; i < n; i++) {
            if (node_of[i] < 0) {
                snprintf(err, errlen, "algebraic multigrid: equation %d has no node (%d)", i, node_of[i]);
                nodes_free(N);
                return false;
            }
            if (node_of[i] > mx) mx = node_of[i];
        }
        int *map = malloc((size_t)(mx + 1 > 0 ? mx + 1 : 1) * sizeof(int));
        if (!map) goto oom;
        for (int i = 0; i <= mx; i++) map[i] = -1;
        for (int i = 0; i < n; i++)
            if (map[node_of[i]] < 0) map[node_of[i]] = 0;
        int nn = 0;
        for (int i = 0; i <= mx; i++)
            if (map[i] == 0) map[i] = nn++;
        for (int i = 0; i < n; i++) N->node[i] = map[node_of[i]];
        free(map);
        N->nn = nn;
    }
    N->nstart = calloc((size_t)N->nn + 1, sizeof(int));
    N->neqs = malloc((size_t)(n ? n : 1) * sizeof(int));
    if (!N->nstart || !N->neqs) goto oom;
    for (int i = 0; i < n; i++) N->nstart[N->node[i] + 1]++;
    for (int I = 0; I < N->nn; I++) N->nstart[I + 1] += N->nstart[I];
    {
        int *fill = malloc((size_t)(N->nn ? N->nn : 1) * sizeof(int));
        if (!fill) goto oom;
        memcpy(fill, N->nstart, (size_t)N->nn * sizeof(int));
        for (int i = 0; i < n; i++) N->neqs[fill[N->node[i]]++] = i;
        free(fill);
    }
    return true;
oom:
    nodes_free(N);
    snprintf(err, errlen, "algebraic multigrid: out of memory for the nodes of %d equations", n);
    return false;
}

/* the strong node graph: neighbours J of I whose block norm passes the threshold (theta < 0: every nonzero block).
 * Threaded over nodes: every node's row is built by one thread from its own equations' rows. */
typedef struct {
    const CsrMatrix *A;
    const Nodes *N;
    double t2;
    int64_t *gp;
    int *gj, *sp, *sj;
    double *gs, *dnorm;
    int **mark, **list;
    double **acc;
    int pass; /* 0 count neighbours, 1 block norms, 2 count strong, 3 fill strong */
} SCtx;

static void strength_rows(void *vc, int begin, int end, int tid) {
    SCtx *c = vc;
    const CsrMatrix *A = c->A;
    const Nodes *N = c->N;
    for (int I = begin; I < end; I++) {
        if (c->pass <= 1) {
            int *mark = c->mark[tid], *list = c->list[tid], cnt = 0;
            double *acc = c->acc[tid];
            for (int q = N->nstart[I]; q < N->nstart[I + 1]; q++) {
                int i = N->neqs[q];
                for (int64_t p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) {
                    int J = N->node[A->col[p]];
                    if (mark[J] != I) mark[J] = I, list[cnt++] = J, acc[J] = 0;
                    acc[J] += A->val[p] * A->val[p];
                }
            }
            if (c->pass == 0) {
                c->gp[I + 1] = cnt;
                continue;
            }
            for (int k = 0; k < cnt; k++) {
                c->gj[c->gp[I] + k] = list[k];
                c->gs[c->gp[I] + k] = acc[list[k]];
                if (list[k] == I) c->dnorm[I] = sqrt(acc[I]);
            }
            continue;
        }
        int cnt = 0;
        for (int64_t p = c->gp[I]; p < c->gp[I + 1]; p++) {
            int J = c->gj[p];
            if (J == I || !(c->gs[p] > 0) || c->gs[p] < c->t2 * c->dnorm[I] * c->dnorm[J]) continue;
            if (c->pass == 3) c->sj[c->sp[I] + cnt] = J;
            cnt++;
        }
        if (c->pass == 2) c->sp[I + 1] = cnt;
        else
            for (int x = c->sp[I] + 1; x < c->sp[I] + cnt; x++) /* sorted, for a deterministic aggregation */
                for (int y = x; y > c->sp[I] && c->sj[y] < c->sj[y - 1]; y--) {
                    int t = c->sj[y];
                    c->sj[y] = c->sj[y - 1], c->sj[y - 1] = t;
                }
    }
}

static bool strength_graph(const CsrMatrix *A, const Nodes *N, double theta, ThreadPool *pool, int **sp_out, int **sj_out, char *err, size_t errlen) {
    int nn = N->nn, nt = pool ? pool_size(pool) : 1;
    SCtx c = {.A = A, .N = N, .t2 = theta > 0 ? theta * theta : 0};
    c.gp = calloc((size_t)nn + 1, sizeof(int64_t));
    c.sp = calloc((size_t)nn + 1, sizeof(int));
    c.dnorm = calloc((size_t)(nn ? nn : 1), sizeof(double));
    c.mark = calloc((size_t)nt, sizeof(int *)), c.list = calloc((size_t)nt, sizeof(int *)), c.acc = calloc((size_t)nt, sizeof(double *));
    bool ok = c.gp && c.sp && c.dnorm && c.mark && c.list && c.acc;
    for (int t = 0; ok && t < nt; t++) {
        c.mark[t] = malloc((size_t)(nn ? nn : 1) * sizeof(int)), c.list[t] = malloc((size_t)(nn ? nn : 1) * sizeof(int));
        c.acc[t] = malloc((size_t)(nn ? nn : 1) * sizeof(double));
        ok = c.mark[t] && c.list[t] && c.acc[t];
        for (int I = 0; ok && I < nn; I++) c.mark[t][I] = -1;
    }
    if (ok) {
        c.pass = 0;
        run(pool, nn, strength_rows, &c);
        for (int I = 0; I < nn; I++) c.gp[I + 1] += c.gp[I];
        c.gj = malloc((size_t)(c.gp[nn] ? c.gp[nn] : 1) * sizeof(int));
        c.gs = malloc((size_t)(c.gp[nn] ? c.gp[nn] : 1) * sizeof(double));
        ok = c.gj && c.gs;
    }
    if (ok) {
        for (int t = 0; t < nt; t++)
            for (int I = 0; I < nn; I++) c.mark[t][I] = -1;
        c.pass = 1;
        run(pool, nn, strength_rows, &c);
        c.pass = 2;
        run(pool, nn, strength_rows, &c);
        for (int I = 0; I < nn; I++) c.sp[I + 1] += c.sp[I];
        c.sj = malloc((size_t)(c.sp[nn] ? c.sp[nn] : 1) * sizeof(int));
        ok = c.sj != NULL;
    }
    if (ok) {
        c.pass = 3;
        run(pool, nn, strength_rows, &c);
    }
    for (int t = 0; t < nt; t++) {
        if (c.mark) free(c.mark[t]);
        if (c.list) free(c.list[t]);
        if (c.acc) free(c.acc[t]);
    }
    free(c.mark), free(c.list), free(c.acc), free(c.gp), free(c.gj), free(c.gs), free(c.dnorm);
    if (!ok) {
        free(c.sp), free(c.sj);
        snprintf(err, errlen, "algebraic multigrid: out of memory for the strength graph");
        return false;
    }
    *sp_out = c.sp, *sj_out = c.sj;
    return true;
}

/* standard aggregation (Vanek, Mandel and Brezina 1996, the three phases of PyAMG's standard_aggregation): agg[I] in
 * 0..naggs-1, or -1 for a node without strong couplings. phase1 is workspace (nn). Returns the number of aggregates. */
enum { AGG_FREE = -2, AGG_ISOLATED = -1 };

static int aggregate(int nn, const int *sp, const int *sj, int *agg, unsigned char *phase1) {
    int naggs = 0;
    for (int I = 0; I < nn; I++) agg[I] = AGG_FREE, phase1[I] = 0;
    for (int I = 0; I < nn; I++) { /* phase 1: a root whose strong neighbours are all free takes them */
        if (agg[I] != AGG_FREE) continue;
        if (sp[I + 1] == sp[I]) {
            agg[I] = AGG_ISOLATED;
            continue;
        }
        bool taken = false;
        for (int p = sp[I]; p < sp[I + 1] && !taken; p++) taken = agg[sj[p]] != AGG_FREE;
        if (taken) continue;
        agg[I] = naggs, phase1[I] = 1;
        for (int p = sp[I]; p < sp[I + 1]; p++) agg[sj[p]] = naggs, phase1[sj[p]] = 1;
        naggs++;
    }
    for (int I = 0; I < nn; I++) { /* phase 2: join the aggregate of a strong neighbour placed in phase 1 */
        if (agg[I] != AGG_FREE) continue;
        for (int p = sp[I]; p < sp[I + 1]; p++)
            if (phase1[sj[p]]) {
                agg[I] = agg[sj[p]];
                break;
            }
    }
    for (int I = 0; I < nn; I++) { /* phase 3: what remains forms new aggregates with its free strong neighbours */
        if (agg[I] != AGG_FREE) continue;
        agg[I] = naggs;
        for (int p = sp[I]; p < sp[I + 1]; p++)
            if (agg[sj[p]] == AGG_FREE) agg[sj[p]] = naggs;
        naggs++;
    }
    return naggs;
}

typedef struct {
    int nc;          /* coarse unknowns */
    int naggs;
    int *agg_c0;     /* naggs + 1: first coarse unknown of each aggregate */
    int *tc0;        /* n: first coarse unknown of the equation's aggregate, -1 isolated */
    int *tr;         /* n: coarse unknowns of that aggregate */
    double *tval;    /* n x nb: the equation's row of the tentative prolongator */
    double *Bc;      /* nc x nb, column-major */
    int *cnode;      /* nc: aggregate of every coarse unknown */
} Tentative;

static void tentative_free(Tentative *T) { free(T->agg_c0), free(T->tc0), free(T->tr), free(T->tval), free(T->Bc), free(T->cnode); }

/* QR of the near-null space on every aggregate (modified Gram-Schmidt, twice) */
static bool tentative(int n, const Nodes *N, const int *agg, int naggs, int nb, const double *B, Tentative *T, char *err, size_t errlen) {
    memset(T, 0, sizeof *T);
    T->naggs = naggs;
    int *astart = calloc((size_t)naggs + 1, sizeof(int)), *aeqs = malloc((size_t)(n ? n : 1) * sizeof(int));
    T->agg_c0 = calloc((size_t)naggs + 1, sizeof(int));
    T->tc0 = malloc((size_t)(n ? n : 1) * sizeof(int));
    T->tr = calloc((size_t)(n ? n : 1), sizeof(int));
    T->tval = calloc((size_t)(n ? n : 1) * (size_t)nb, sizeof(double));
    double *Q = NULL, *Rm = NULL;
    if (!astart || !aeqs || !T->agg_c0 || !T->tc0 || !T->tr || !T->tval) goto oom;
    for (int i = 0; i < n; i++) {
        T->tc0[i] = -1;
        int a = agg[N->node[i]];
        if (a >= 0) astart[a + 1]++;
    }
    int mmax = 0;
    for (int a = 0; a < naggs; a++) {
        if (astart[a + 1] > mmax) mmax = astart[a + 1];
        astart[a + 1] += astart[a];
    }
    {
        int *fill = malloc((size_t)(naggs ? naggs : 1) * sizeof(int));
        if (!fill) goto oom;
        memcpy(fill, astart, (size_t)naggs * sizeof(int));
        for (int I = 0; I < N->nn; I++) /* node order, then each node's equations in order */
            if (agg[I] >= 0)
                for (int q = N->nstart[I]; q < N->nstart[I + 1]; q++) aeqs[fill[agg[I]]++] = N->neqs[q];
        free(fill);
    }
    Q = malloc((size_t)(mmax ? mmax : 1) * (size_t)nb * sizeof(double));
    Rm = malloc((size_t)naggs * (size_t)nb * (size_t)nb * sizeof(double) + sizeof(double));
    if (!Q || !Rm) goto oom;
    int nc = 0;
    for (int a = 0; a < naggs; a++) {
        int s = astart[a], m = astart[a + 1] - s, r = 0;
        double *R = Rm + (size_t)a * (size_t)nb * (size_t)nb; /* r x nb, row-major with stride nb */
        memset(R, 0, (size_t)nb * (size_t)nb * sizeof(double));
        for (int k = 0; k < nb; k++) {
            double *v = Q + (size_t)r * (size_t)m;
            double n0 = 0;
            for (int p = 0; p < m; p++) {
                int i = aeqs[s + p];
                v[p] = B ? B[(size_t)k * (size_t)n + (size_t)i] : 1.0;
                n0 += v[p] * v[p];
            }
            n0 = sqrt(n0);
            for (int pass = 0; pass < 2; pass++)
                for (int l = 0; l < r; l++) {
                    const double *ql = Q + (size_t)l * (size_t)m;
                    double c = 0;
                    for (int p = 0; p < m; p++) c += ql[p] * v[p];
                    for (int p = 0; p < m; p++) v[p] -= c * ql[p];
                    R[l * nb + k] += c;
                }
            double nv = 0;
            for (int p = 0; p < m; p++) nv += v[p] * v[p];
            nv = sqrt(nv);
            if (r < m && n0 > 0 && nv > 1e-10 * n0) {
                for (int p = 0; p < m; p++) v[p] /= nv;
                R[r * nb + k] = nv;
                r++;
            }
        }
        T->agg_c0[a] = nc;
        for (int p = 0; p < m; p++) {
            int i = aeqs[s + p];
            T->tc0[i] = nc;
            T->tr[i] = r;
            for (int l = 0; l < r; l++) T->tval[(size_t)i * (size_t)nb + (size_t)l] = Q[(size_t)l * (size_t)m + (size_t)p];
        }
        nc += r;
    }
    T->agg_c0[naggs] = nc;
    T->nc = nc;
    T->Bc = malloc((size_t)(nc ? nc : 1) * (size_t)nb * sizeof(double));
    T->cnode = malloc((size_t)(nc ? nc : 1) * sizeof(int));
    if (!T->Bc || !T->cnode) goto oom;
    for (int a = 0; a < naggs; a++) {
        const double *R = Rm + (size_t)a * (size_t)nb * (size_t)nb;
        for (int c = T->agg_c0[a]; c < T->agg_c0[a + 1]; c++) {
            T->cnode[c] = a;
            int l = c - T->agg_c0[a];
            for (int k = 0; k < nb; k++) T->Bc[(size_t)k * (size_t)nc + (size_t)c] = R[l * nb + k];
        }
    }
    free(astart), free(aeqs), free(Q), free(Rm);
    return true;
oom:
    free(astart), free(aeqs), free(Q), free(Rm);
    tentative_free(T);
    snprintf(err, errlen, "algebraic multigrid: out of memory for the tentative prolongator");
    return false;
}

/* y[0..n) += a x[0..n), inlined with a constant n where the block size is the common 6 or 1 */
static inline void axpy_small(double *y, const double *x, double a, int n) {
    for (int l = 0; l < n; l++) y[l] += a * x[l];
}

static inline void axpy_block(double *y, const double *x, double a, int n) {
    if (n == 6) axpy_small(y, x, a, 6);
    else if (n == 1) y[0] += a * x[0];
    else axpy_small(y, x, a, n);
}

/* ---- smoothed prolongator P = (I - omega D^-1 A) T, whole aggregate blocks per row ------------------------------- */

typedef struct {
    const CsrMatrix *A;
    const double *dinv;
    const Tentative *T;
    const int *eq_agg; /* aggregate of every fine equation, -1 isolated */
    int nb;
    double omega;
    CsrMatrix *P;
    int **mark, **list; /* per thread: over aggregates */
    bool fill;
    const unsigned char *dense; /* AmgOptions.dense on this level, NULL: none */
} PCtx;

/* a coupling the smoothing step leaves out: between a dense equation and any other (the filtered matrix) */
static inline bool filtered(const PCtx *c, int i, int j) { return c->dense && i != j && (c->dense[i] || c->dense[j]); }

static int row_aggs(const PCtx *c, int i, int *mark, int *list) {
    const CsrMatrix *A = c->A;
    int cnt = 0;
    for (int64_t p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) {
        if (filtered(c, i, A->col[p])) continue;
        int a = c->eq_agg[A->col[p]];
        if (a >= 0 && mark[a] != i) mark[a] = i, list[cnt++] = a;
    }
    /* insertion sort: a row touches a handful of aggregates */
    for (int x = 1; x < cnt; x++)
        for (int y = x; y > 0 && list[y] < list[y - 1]; y--) {
            int t = list[y];
            list[y] = list[y - 1], list[y - 1] = t;
        }
    return cnt;
}

static void p_rows(void *vc, int begin, int end, int tid) {
    PCtx *c = vc;
    const CsrMatrix *A = c->A;
    const Tentative *T = c->T;
    int *mark = c->mark[tid], *list = c->list[tid];
    CsrMatrix *P = c->P;
    for (int i = begin; i < end; i++) {
        int cnt = row_aggs(c, i, mark, list);
        if (!c->fill) {
            int64_t len = 0;
            for (int q = 0; q < cnt; q++) len += T->agg_c0[list[q] + 1] - T->agg_c0[list[q]];
            P->rowptr[i + 1] = len;
            continue;
        }
        int64_t w = P->rowptr[i];
        for (int q = 0; q < cnt; q++)
            for (int cc = T->agg_c0[list[q]]; cc < T->agg_c0[list[q] + 1]; cc++) P->col[w] = cc, P->val[w] = 0, w++;
        /* (A T)[i, :]: a column of P is found by its aggregate's position in the sorted list */
        int64_t base = P->rowptr[i];
        for (int64_t p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) {
            int j = A->col[p], a = c->eq_agg[j];
            if (a < 0 || filtered(c, i, j)) continue;
            int64_t at = base;
            for (int q = 0; q < cnt && list[q] != a; q++) at += T->agg_c0[list[q] + 1] - T->agg_c0[list[q]];
            axpy_block(P->val + at, T->tval + (size_t)j * (size_t)c->nb, A->val[p], T->tr[j]);
        }
        double s = -c->omega * c->dinv[i];
        for (int64_t p = base; p < w; p++) P->val[p] *= s;
        if (T->tc0[i] >= 0) { /* + T[i, :] */
            int64_t at = base;
            int a = c->eq_agg[i];
            for (int q = 0; q < cnt && list[q] != a; q++) at += T->agg_c0[list[q] + 1] - T->agg_c0[list[q]];
            for (int l = 0; l < T->tr[i]; l++) P->val[at + l] += T->tval[(size_t)i * (size_t)c->nb + (size_t)l];
        }
    }
}

static bool transpose(const CsrMatrix *P, int ncols, CsrMatrix *R) {
    memset(R, 0, sizeof *R);
    R->n = ncols;
    R->nnz = P->nnz;
    R->rowptr = calloc((size_t)ncols + 1, sizeof(int64_t));
    R->col = malloc((size_t)(P->nnz ? P->nnz : 1) * sizeof(int));
    R->val = malloc((size_t)(P->nnz ? P->nnz : 1) * sizeof(double));
    int64_t *fill = malloc((size_t)(ncols ? ncols : 1) * sizeof(int64_t));
    if (!R->rowptr || !R->col || !R->val || !fill) {
        free(fill);
        csr_free(R);
        return false;
    }
    for (int64_t p = 0; p < P->nnz; p++) R->rowptr[P->col[p] + 1]++;
    for (int c = 0; c < ncols; c++) R->rowptr[c + 1] += R->rowptr[c];
    memcpy(fill, R->rowptr, (size_t)ncols * sizeof(int64_t));
    for (int i = 0; i < P->n; i++) /* rows in increasing order: R's columns come out sorted */
        for (int64_t p = P->rowptr[i]; p < P->rowptr[i + 1]; p++) {
            int64_t q = fill[P->col[p]]++;
            R->col[q] = i;
            R->val[q] = P->val[p];
        }
    free(fill);
    return true;
}

/* ---- Galerkin product A_c = P^T A P, one aggregate's block of coarse rows at a time --------------------------------
 * For the aggregate's rows c0 .. c0 + r: W = P[:, c0 .. c0 + r]^T A, accumulated from the fine rows i in the block's
 * support (R's row c0; every row of the block has the same support because P stores whole aggregate blocks), then the
 * rows W P. Neither A P nor P^T A is ever stored, and every coarse row is computed by one thread in a fixed order. */

typedef struct {
    int64_t cap, used;
    int *col;
    double *val;
} OutBuf;

typedef struct {
    const CsrMatrix *A, *P, *R;
    const Tentative *T;
    int nc, nb;
    /* per thread: positions of fine columns in W (-1 unmarked) and of coarse columns in the block's rows, the
     * columns, and the values (nb per column) */
    int **posW, **listW, **pos2, **list2;
    double **W, **acc2;
    int *capW;
    OutBuf *out;
    int *failed;
    int64_t *row_off; /* nc: where each coarse row lies in its thread's buffer */
    int *row_len, *row_tid;
} GCtx;

static bool outbuf_reserve(OutBuf *b, int64_t extra) {
    if (b->used + extra <= b->cap) return true;
    int64_t cap = b->cap ? b->cap : 4096;
    while (cap < b->used + extra) cap *= 2;
    int *nc = realloc(b->col, (size_t)cap * sizeof(int));
    if (nc) b->col = nc;
    double *nv = realloc(b->val, (size_t)cap * sizeof(double));
    if (nv) b->val = nv;
    if (!nc || !nv) return false;
    b->cap = cap;
    return true;
}

static void galerkin_aggs(void *vc, int begin, int end, int tid) {
    GCtx *g = vc;
    const CsrMatrix *A = g->A, *P = g->P, *R = g->R;
    int *posW = g->posW[tid], *pos2 = g->pos2[tid], *list2 = g->list2[tid], nb = g->nb;
    double *acc2 = g->acc2[tid];
    OutBuf *ob = &g->out[tid];
    for (int a = begin; a < end; a++) {
        int c0 = g->T->agg_c0[a], r = g->T->agg_c0[a + 1] - c0;
        if (r == 0 || g->failed[tid]) continue;
        /* W = P[:, block]^T A over the block's support */
        int nW = 0;
        for (int64_t q = R->rowptr[c0]; q < R->rowptr[c0 + 1]; q++) {
            int i = R->col[q];
            int64_t lo = P->rowptr[i], hi = P->rowptr[i + 1] - 1; /* P[i, c0 .. c0 + r): contiguous, sorted */
            while (lo < hi) {
                int64_t mid = (lo + hi) / 2;
                if (P->col[mid] < c0) lo = mid + 1;
                else hi = mid;
            }
            const double *pi = P->val + lo;
            for (int64_t p = A->rowptr[i]; p < A->rowptr[i + 1]; p++) {
                int k = A->col[p];
                if (posW[k] < 0) {
                    if (nW + 1 > g->capW[tid]) {
                        int cap = 2 * g->capW[tid] + 1024;
                        int *nl = realloc(g->listW[tid], (size_t)cap * sizeof(int));
                        if (nl) g->listW[tid] = nl;
                        double *nw = realloc(g->W[tid], (size_t)cap * (size_t)nb * sizeof(double));
                        if (nw) g->W[tid] = nw;
                        if (!nl || !nw) {
                            g->failed[tid] = 1;
                            return;
                        }
                        g->capW[tid] = cap;
                    }
                    posW[k] = nW;
                    g->listW[tid][nW] = k;
                    memset(g->W[tid] + (size_t)nW * (size_t)nb, 0, (size_t)r * sizeof(double));
                    nW++;
                }
                axpy_block(g->W[tid] + (size_t)posW[k] * (size_t)nb, pi, A->val[p], r);
            }
        }
        /* rows W P */
        int n2 = 0;
        const int *listW = g->listW[tid];
        const double *Wv = g->W[tid];
        for (int u = 0; u < nW; u++) {
            int k = listW[u];
            const double *w = Wv + (size_t)u * (size_t)nb;
            posW[k] = -1;
            for (int64_t t = P->rowptr[k]; t < P->rowptr[k + 1]; t++) {
                int J = P->col[t];
                if (pos2[J] < 0) {
                    pos2[J] = n2;
                    list2[n2] = J;
                    memset(acc2 + (size_t)n2 * (size_t)nb, 0, (size_t)r * sizeof(double));
                    n2++;
                }
                axpy_block(acc2 + (size_t)pos2[J] * (size_t)nb, w, P->val[t], r);
            }
        }
        /* emit the r rows with sorted columns */
        qsort(list2, (size_t)n2, sizeof(int), cmp_int);
        if (!outbuf_reserve(ob, (int64_t)n2 * r)) {
            g->failed[tid] = 1;
            return;
        }
        for (int l = 0; l < r; l++) {
            int I = c0 + l;
            g->row_off[I] = ob->used, g->row_len[I] = n2, g->row_tid[I] = tid;
            for (int u = 0; u < n2; u++) {
                int J = list2[u];
                ob->col[ob->used] = J;
                ob->val[ob->used] = acc2[(size_t)pos2[J] * (size_t)nb + (size_t)l];
                ob->used++;
            }
        }
        for (int u = 0; u < n2; u++) pos2[list2[u]] = -1;
    }
}

static bool galerkin(const CsrMatrix *A, const CsrMatrix *P, const CsrMatrix *R, const Tentative *T, int nb, ThreadPool *pool, CsrMatrix *Ac,
                     char *err, size_t errlen) {
    int nc = T->nc, n = A->n, nt = pool ? pool_size(pool) : 1;
    memset(Ac, 0, sizeof *Ac);
    GCtx g = {.A = A, .P = P, .R = R, .T = T, .nc = nc, .nb = nb};
    bool ok = false;
    size_t m = (size_t)(nc ? nc : 1), mf = (size_t)(n ? n : 1);
    g.posW = calloc((size_t)nt, sizeof(int *)), g.listW = calloc((size_t)nt, sizeof(int *)), g.pos2 = calloc((size_t)nt, sizeof(int *));
    g.list2 = calloc((size_t)nt, sizeof(int *)), g.W = calloc((size_t)nt, sizeof(double *)), g.acc2 = calloc((size_t)nt, sizeof(double *));
    g.capW = calloc((size_t)nt, sizeof(int)), g.failed = calloc((size_t)nt, sizeof(int)), g.out = calloc((size_t)nt, sizeof(OutBuf));
    g.row_off = malloc(m * sizeof(int64_t)), g.row_len = calloc(m, sizeof(int)), g.row_tid = malloc(m * sizeof(int));
    if (!g.posW || !g.listW || !g.pos2 || !g.list2 || !g.W || !g.acc2 || !g.capW || !g.failed || !g.out || !g.row_off || !g.row_len || !g.row_tid) goto done;
    for (int t = 0; t < nt; t++) {
        g.posW[t] = malloc(mf * sizeof(int)), g.pos2[t] = malloc(m * sizeof(int)), g.list2[t] = malloc(m * sizeof(int));
        g.acc2[t] = malloc(m * (size_t)nb * sizeof(double));
        if (!g.posW[t] || !g.pos2[t] || !g.list2[t] || !g.acc2[t]) goto done;
        for (int k = 0; k < n; k++) g.posW[t][k] = -1;
        for (int J = 0; J < nc; J++) g.pos2[t][J] = -1;
    }
    if (pool && T->naggs > 64) pool_for(pool, T->naggs, 8, galerkin_aggs, &g);
    else galerkin_aggs(&g, 0, T->naggs, nt - 1);
    for (int t = 0; t < nt; t++)
        if (g.failed[t]) goto done;
    Ac->n = nc;
    Ac->rowptr = calloc((size_t)nc + 1, sizeof(int64_t));
    if (!Ac->rowptr) goto done;
    for (int I = 0; I < nc; I++) Ac->rowptr[I + 1] = Ac->rowptr[I] + g.row_len[I];
    Ac->nnz = Ac->rowptr[nc];
    Ac->col = malloc((size_t)(Ac->nnz ? Ac->nnz : 1) * sizeof(int));
    Ac->val = malloc((size_t)(Ac->nnz ? Ac->nnz : 1) * sizeof(double));
    if (!Ac->col || !Ac->val) goto done;
    for (int I = 0; I < nc; I++) {
        if (!g.row_len[I]) continue;
        const OutBuf *ob = &g.out[g.row_tid[I]];
        memcpy(Ac->col + Ac->rowptr[I], ob->col + g.row_off[I], (size_t)g.row_len[I] * sizeof(int));
        memcpy(Ac->val + Ac->rowptr[I], ob->val + g.row_off[I], (size_t)g.row_len[I] * sizeof(double));
    }
    /* symmetrise to round-off: the two triangles were summed in different orders */
    for (int I = 0; I < nc; I++)
        for (int64_t p = Ac->rowptr[I]; p < Ac->rowptr[I + 1]; p++) {
            int J = Ac->col[p];
            if (J <= I) continue;
            int64_t q = csr_find(Ac, J, I);
            if (q < 0) continue; /* the pattern of P^T A P is symmetric; kept for safety */
            double mm = 0.5 * (Ac->val[p] + Ac->val[q]);
            Ac->val[p] = Ac->val[q] = mm;
        }
    ok = true;
done:
    for (int t = 0; t < nt; t++) {
        if (g.posW) free(g.posW[t]);
        if (g.listW) free(g.listW[t]);
        if (g.pos2) free(g.pos2[t]);
        if (g.list2) free(g.list2[t]);
        if (g.W) free(g.W[t]);
        if (g.acc2) free(g.acc2[t]);
        if (g.out) free(g.out[t].col), free(g.out[t].val);
    }
    free(g.posW), free(g.listW), free(g.pos2), free(g.list2), free(g.W), free(g.acc2), free(g.capW), free(g.failed), free(g.out);
    free(g.row_off), free(g.row_len), free(g.row_tid);
    if (!ok) {
        csr_free(Ac);
        snprintf(err, errlen, "algebraic multigrid: out of memory for the coarse operator (%d unknowns)", nc);
    }
    return ok;
}

/* ---- the hierarchy ---------------------------------------------------------------------------------------------- */

static double csr_mb(const CsrMatrix *A) { return A->rowptr ? ((double)A->nnz * 12.0 + (double)(A->n + 1) * 8.0) / 1048576.0 : 0; }

void amg_free(Amg *h) {
    if (!h) return;
    for (int l = 0; l < AMG_MAX_LEVELS; l++) {
        Level *L = &h->lev[l];
        csr_free(&L->A), csr_free(&L->P), csr_free(&L->R);
        free(L->dinv), free(L->x), free(L->b), free(L->r), free(L->d), free(L->dn);
    }
    chol_free(&h->F);
    free(h);
}

static bool level_vectors(Level *L, int n) {
    size_t m = (size_t)(n ? n : 1) * sizeof(double);
    L->x = malloc(m), L->b = malloc(m), L->r = malloc(m), L->d = malloc(m), L->dn = malloc(m);
    return L->x && L->b && L->r && L->d && L->dn;
}

Amg *amg_setup(const CsrMatrix *A0, const AmgOptions *optp, char *err, size_t errlen) {
    double t0 = wall();
    AmgOptions o = optp ? *optp : (AmgOptions){0};
    int nb = o.B ? (o.nb > 0 ? o.nb : 1) : 1;
    if (o.degree <= 0) o.degree = 2;
    if (o.coarse_max <= 0) o.coarse_max = 1000;
    if (o.max_levels <= 0 || o.max_levels > AMG_MAX_LEVELS) o.max_levels = AMG_MAX_LEVELS;
    double theta = o.theta == 0 ? (nb >= 3 ? AMG_THETA_ELASTICITY : AMG_THETA_HEAT) : o.theta;
    Amg *h = calloc(1, sizeof *h);
    if (!h) {
        snprintf(err, errlen, "algebraic multigrid: out of memory");
        return NULL;
    }
    h->degree = o.degree;
    h->pool = o.pool;
    const int *node_of = o.node_of;
    int *cnode = NULL;      /* the coarse levels' node of every unknown (owned) */
    double *Bl = NULL;      /* the coarse levels' near-null space (owned) */
    const double *B = o.B;
    const unsigned char *dmask = o.dense; /* this level's dense equations (AmgOptions.dense), NULL: none */
    unsigned char *cdense = NULL;          /* the coarse levels' (owned) */
    for (int l = 0;; l++) {
        Level *L = &h->lev[l];
        L->M = l == 0 ? A0 : &L->A;
        const CsrMatrix *A = L->M;
        int n = A->n;
        h->nlev = l + 1;
        h->st.n[l] = n;
        h->st.nnz[l] = A->nnz;
        L->dinv = malloc((size_t)(n ? n : 1) * sizeof(double));
        if (!L->dinv) goto oom;
        for (int i = 0; i < n; i++) {
            int64_t p = csr_find(A, i, i);
            double d = p >= 0 ? A->val[p] : 0;
            if (!(d > 0) || !isfinite(d)) {
                snprintf(err, errlen, "algebraic multigrid: diagonal entry %d of level %d is not positive (%g): the matrix is not positive definite", i, l, d);
                goto fail;
            }
            L->dinv[i] = 1.0 / d;
        }
        Nodes N;
        if (!nodes_build(n, node_of, &N, err, errlen)) goto fail;
        h->st.nodes[l] = N.nn;
        bool last = n <= o.coarse_max || l + 1 >= o.max_levels;
        double tp = wall();
        if (!last) {
            double th = theta > 0 ? theta * pow(0.5, l) : theta;
            h->st.theta[l] = th;
            int *sp = NULL, *sj = NULL, *agg = malloc((size_t)(N.nn ? N.nn : 1) * sizeof(int));
            unsigned char *phase1 = malloc((size_t)(N.nn ? N.nn : 1));
            if (!agg || !phase1 || !strength_graph(A, &N, th, o.pool, &sp, &sj, err, errlen)) {
                bool nomem = !agg || !phase1;
                free(agg), free(phase1), nodes_free(&N);
                if (nomem) goto oom;
                goto fail;
            }
            /* a dense equation's node aggregates alone: its strong couplings are dropped before aggregation */
            unsigned char *dnode = NULL;
            if (dmask) {
                dnode = calloc((size_t)(N.nn ? N.nn : 1), 1);
                if (!dnode) {
                    free(sp), free(sj), free(agg), free(phase1), nodes_free(&N);
                    goto oom;
                }
                for (int i = 0; i < n; i++)
                    if (dmask[i]) dnode[N.node[i]] = 1;
                int w = 0, start = 0;
                for (int I = 0; I < N.nn; I++) {
                    int end = sp[I + 1];
                    for (int p = start; p < end; p++)
                        if (!dnode[I] && !dnode[sj[p]]) sj[w++] = sj[p];
                    start = end, sp[I + 1] = w;
                }
            }
            int naggs = aggregate(N.nn, sp, sj, agg, phase1);
            int ndense_aggs = 0, first_dense = naggs;
            for (int I = 0; dnode && I < N.nn; I++)
                if (dnode[I]) agg[I] = naggs++, ndense_aggs++;
            free(sp), free(sj), free(phase1), free(dnode);
            for (int I = 0; I < N.nn; I++) h->st.isolated[l] += agg[I] < 0;
            h->st.seconds_strength += wall() - tp, tp = wall();
            Tentative T;
            if (!tentative(n, &N, agg, naggs, nb, B, &T, err, errlen)) {
                free(agg), nodes_free(&N);
                goto fail;
            }
            h->st.seconds_tentative += wall() - tp, tp = wall();
            /* coarsening stalls (or nothing aggregates): this level becomes the coarsest */
            if (T.nc == 0 || T.nc > 0.85 * n) {
                last = true;
                tentative_free(&T);
            } else {
                L->rho = estimate_rho(A, L->dinv, o.pool);
                h->st.rho[l] = L->rho;
                h->st.seconds_rho += wall() - tp, tp = wall();
                int *eq_agg = malloc((size_t)(n ? n : 1) * sizeof(int));
                int nt = o.pool ? pool_size(o.pool) : 1;
                int **mark = calloc((size_t)nt, sizeof(int *)), **list = calloc((size_t)nt, sizeof(int *));
                bool okp = eq_agg && mark && list;
                int maxrow = 1;
                for (int i = 0; i < n; i++) maxrow = (int)fmax(maxrow, (double)(A->rowptr[i + 1] - A->rowptr[i]));
                for (int t = 0; okp && t < nt; t++) {
                    mark[t] = malloc((size_t)(naggs ? naggs : 1) * sizeof(int)), list[t] = malloc((size_t)maxrow * sizeof(int));
                    okp = mark[t] && list[t];
                    for (int a = 0; okp && a < naggs; a++) mark[t][a] = -1;
                }
                if (okp) {
                    for (int i = 0; i < n; i++) eq_agg[i] = agg[N.node[i]];
                    L->P.n = n;
                    L->P.rowptr = calloc((size_t)n + 1, sizeof(int64_t));
                    okp = L->P.rowptr != NULL;
                }
                if (okp) {
                    PCtx pc = {A, L->dinv, &T, eq_agg, nb, (4.0 / 3.0) / L->rho, &L->P, mark, list, false, dmask};
                    run(o.pool, n, p_rows, &pc);
                    for (int i = 0; i < n; i++) L->P.rowptr[i + 1] += L->P.rowptr[i];
                    L->P.nnz = L->P.rowptr[n];
                    L->P.col = malloc((size_t)(L->P.nnz ? L->P.nnz : 1) * sizeof(int));
                    L->P.val = malloc((size_t)(L->P.nnz ? L->P.nnz : 1) * sizeof(double));
                    okp = L->P.col && L->P.val;
                    for (int t = 0; okp && t < nt; t++)
                        for (int a = 0; a < naggs; a++) mark[t][a] = -1;
                    if (okp) {
                        pc.fill = true;
                        run(o.pool, n, p_rows, &pc);
                    }
                }
                for (int t = 0; mark && list && t < nt; t++) free(mark[t]), free(list[t]);
                free(mark), free(list), free(eq_agg);
                if (!okp || !transpose(&L->P, T.nc, &L->R)) {
                    tentative_free(&T), free(agg), nodes_free(&N);
                    goto oom;
                }
                Level *C = &h->lev[l + 1];
                h->st.seconds_prolongator += wall() - tp, tp = wall();
                if (!galerkin(A, &L->P, &L->R, &T, nb, o.pool, &C->A, err, errlen)) {
                    tentative_free(&T), free(agg), nodes_free(&N);
                    goto fail;
                }
                h->st.seconds_galerkin += wall() - tp, tp = wall();
                /* the coarse unknowns of the dense equations' own aggregates are dense on the next level */
                unsigned char *nd = NULL;
                if (ndense_aggs) {
                    nd = calloc((size_t)(T.nc ? T.nc : 1), 1);
                    if (!nd) {
                        tentative_free(&T), free(agg), nodes_free(&N);
                        goto oom;
                    }
                    for (int a = first_dense; a < naggs; a++)
                        for (int cc = T.agg_c0[a]; cc < T.agg_c0[a + 1]; cc++) nd[cc] = 1;
                }
                free(cdense);
                cdense = nd, dmask = nd;
                free(cnode), free(Bl);
                cnode = T.cnode, T.cnode = NULL;
                Bl = T.Bc, T.Bc = NULL;
                node_of = cnode, B = Bl;
                tentative_free(&T);
            }
            free(agg);
        }
        nodes_free(&N);
        if (!level_vectors(L, n)) goto oom;
        if (last) {
            /* the coarsest level: sparse Cholesky in reverse Cuthill-McKee order */
            int *perm = malloc((size_t)(n ? n : 1) * sizeof(int));
            if (!perm || !rcm_order(A, perm)) {
                free(perm);
                goto oom;
            }
            int64_t fnnz = n <= COARSE_DIRECT_N ? chol_symbolic_nnz(A, perm, err, errlen) : COARSE_FACTOR_MAX + 1;
            if (fnnz < 0) {
                free(perm);
                goto fail;
            }
            if (fnnz > COARSE_FACTOR_MAX) {
                /* coarsening stopped on a level too large to factorise: its couplings are weak (a capacity-dominated
                 * transient, say), so smoothing alone solves it well enough, and the cycle stays symmetric positive */
                free(perm);
                h->coarse_smooth = true;
                L->rho = estimate_rho(A, L->dinv, o.pool);
                h->st.rho[l] = L->rho;
                h->st.coarse_smoothed = true;
                break;
            }
            SolveStats cs;
            int bad = -1;
            char cerr[300];
            bool okf = chol_factor(A, perm, &h->F, NULL, NULL, &cs, &bad, cerr, sizeof cerr);
            free(perm);
            if (!okf) {
                snprintf(err, errlen, "algebraic multigrid: the coarsest level (%d unknowns, level %d) cannot be factorised: %s", n, l, cerr);
                goto fail;
            }
            h->st.coarse_factor_nnz = h->F.nnz;
            h->st.seconds_coarse += wall() - tp;
            break;
        }
    }
    free(cnode), free(Bl), free(cdense);
    h->st.levels = h->nlev;
    double sn = 0, snnz = 0, mb = 0;
    for (int l = 0; l < h->nlev; l++) {
        sn += h->st.n[l], snnz += (double)h->st.nnz[l];
        const Level *L = &h->lev[l];
        mb += csr_mb(&L->A) + csr_mb(&L->P) + csr_mb(&L->R) + 6.0 * (double)h->st.n[l] * 8.0 / 1048576.0;
    }
    mb += ((double)h->F.nnz * 12.0 + 16.0 * (double)h->F.n) / 1048576.0;
    h->st.grid_complexity = h->st.n[0] ? sn / h->st.n[0] : 1;
    h->st.operator_complexity = h->st.nnz[0] ? snnz / (double)h->st.nnz[0] : 1;
    h->st.memory_mb = mb;
    h->st.setup_seconds = wall() - t0;
    return h;
oom:
    snprintf(err, errlen, "algebraic multigrid: out of memory building the hierarchy");
fail:
    free(cnode), free(Bl), free(cdense);
    amg_free(h);
    return NULL;
}

/* ---- helpers for callers ------------------------------------------------------------------------------------------- */

double *amg_rigid_modes(int neq, int nnodes, const double *xyz, const int *eq) {
    double *B = calloc((size_t)(neq ? neq : 1) * 6, sizeof(double));
    if (!B) return NULL;
    double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
    for (int v = 0; v < nnodes; v++) {
        if (eq[3 * v] < 0 && eq[3 * v + 1] < 0 && eq[3 * v + 2] < 0) continue;
        for (int k = 0; k < 3; k++) lo[k] = fmin(lo[k], xyz[3 * (size_t)v + k]), hi[k] = fmax(hi[k], xyz[3 * (size_t)v + k]);
    }
    double c[3], L = 0;
    for (int k = 0; k < 3; k++) c[k] = isfinite(lo[k]) ? 0.5 * (lo[k] + hi[k]) : 0, L = fmax(L, isfinite(lo[k]) ? hi[k] - lo[k] : 0);
    if (!(L > 0)) L = 1;
    for (int v = 0; v < nnodes; v++) {
        double d[3];
        for (int k = 0; k < 3; k++) d[k] = (xyz[3 * (size_t)v + k] - c[k]) / L;
        /* rotations about x, y, z: e_k x d */
        const double rot[3][3] = {{0, -d[2], d[1]}, {d[2], 0, -d[0]}, {-d[1], d[0], 0}};
        for (int k = 0; k < 3; k++) {
            int q = eq[3 * v + k];
            if (q < 0) continue;
            B[(size_t)k * (size_t)neq + (size_t)q] = 1;
            for (int r = 0; r < 3; r++) B[(size_t)(3 + r) * (size_t)neq + (size_t)q] = rot[r][k];
        }
    }
    return B;
}

int amg_node_blocks(int neq, int nnodes, const int *eq, int *node_of) {
    int nb = 0;
    for (int i = 0; i < neq; i++) node_of[i] = -1;
    for (int v = 0; v < nnodes; v++) {
        bool any = false;
        for (int k = 0; k < 3; k++)
            if (eq[3 * v + k] >= 0) node_of[eq[3 * v + k]] = nb, any = true;
        if (any) nb++;
    }
    return nb;
}
