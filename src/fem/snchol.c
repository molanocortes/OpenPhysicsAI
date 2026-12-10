/* snchol.c - supernodal multifrontal sparse Cholesky (snchol.h)
 *
 * Analysis: the lower triangle of P A P^T by columns, its elimination tree (Liu's algorithm), a postorder that keeps the
 * fill, the column counts of L (row subtrees), fundamental supernodes and their relaxed amalgamation (a child merges
 * into a contiguous parent when the merged block stays small or mostly nonzero, the rule of CHOLMOD's defaults), the row
 * list of every supernode (its own columns, then the rows below from A and from its children), and the maps that place
 * A's entries and the children's update matrices in the front.
 *
 * Factorisation: every supernode, children before parents, gathers its frontal matrix (A's columns plus the children's
 * update matrices), factorises its own columns in panels of SN_NB (a left-looking panel, then a right-looking update of
 * the rest of the front), keeps those columns of L and hands the Schur complement to its parent. With threads, the tree
 * is cut into whole subtrees of at most a quarter of a thread's share of the work, each factorised by one thread (the
 * largest first), and the fronts above them, the large ones near the roots, follow one by one with their trailing
 * update split by column blocks over the threads. Every entry's arithmetic (a sum over a panel from zero, then one
 * subtraction) is the same in every code path, which makes the result independent of the threads.
 *
 * Progress and cancel (2026-11-04): with a callback, every thread looks at a shared stop flag before each front and
 * between the panels of a front, and the first thread to pass such a point after 50 ms calls the callback (under a lock,
 * so one call at a time). The flag and the clock decide only whether a front is started, never how it is computed. */
#include "snchol.h"

#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum {
    SN_NB = 32, /* panel width of the dense partial factorisation */
    SN_CB = 64  /* column block of the parallel trailing update */
};

struct SnChol {
    int n;
    int *perm;            /* n: perm[new] = old, the caller's ordering postordered */
    int64_t *ap;          /* n + 1: A's lower triangle by new column */
    int64_t *ak;          /* the entry's index in A->val */
    int *apos;            /* the entry's row position in its supernode's row list */
    int64_t *adiag;       /* n: index of A(j, j) in A->val, -1 when not stored */
    double *scale;        /* n: |A(j, j)| of the last factorisation, the pivot test's reference */
    int ns;
    int *sfirst;          /* ns + 1: first column of each supernode */
    int *sparent;         /* ns: parent supernode, -1 at a root */
    int *schild, *snext;  /* first child and next sibling, in increasing order */
    int64_t *rp;          /* ns + 1 */
    int *ri;              /* row lists: own columns first, then the rows below, ascending */
    int64_t *cp;          /* ns + 1: offsets into cmap */
    int *cmap;            /* positions of a supernode's update rows in its parent's row list */
    int64_t *lxp;         /* ns + 1 */
    double *lx;           /* each supernode's m x k block of L, by columns */
    int *nsub;            /* ns: supernodes in the subtree of each (itself included) */
    double *swork;        /* ns: floating-point operations of each front */
    double *subwork;      /* ns: of its whole subtree */
    int64_t nnz;
    double flops;
    int maxfront;
    bool factored;
    bool cancelled;    /* the last factorisation was stopped by its progress callback */
    double pmin, pmax; /* the range of the pivots of the last successful factorisation */
};

void snchol_free(SnChol *F) {
    if (!F) return;
    free(F->perm), free(F->ap), free(F->ak), free(F->apos), free(F->adiag), free(F->scale);
    free(F->sfirst), free(F->sparent), free(F->schild), free(F->snext), free(F->rp), free(F->ri), free(F->cp), free(F->cmap);
    free(F->lxp), free(F->lx), free(F->nsub), free(F->swork), free(F->subwork);
    free(F);
}

int64_t snchol_nnz(const SnChol *F) { return F->nnz; }
int64_t snchol_stored(const SnChol *F) { return F->lxp[F->ns]; }
double snchol_flops(const SnChol *F) { return F->flops; }
int snchol_supernodes(const SnChol *F) { return F->ns; }
int snchol_largest_front(const SnChol *F) { return F->maxfront; }
bool snchol_cancelled(const SnChol *F) { return F->cancelled; }
void snchol_pivot_range(const SnChol *F, double *min_pivot, double *max_pivot) {
    if (min_pivot) *min_pivot = F->factored ? F->pmin : 0;
    if (max_pivot) *max_pivot = F->factored ? F->pmax : 0;
}

/* ---- analysis ----------------------------------------------------------------------------------------------------- */

static int cmp_int(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

/* The lower triangle of P A P^T by columns (ap, ai, ak), its transpose without the diagonal (up, ui: for column k the
 * rows i < k), and the elimination tree. */
typedef struct {
    int64_t *ap, *ak, *up;
    int *ai, *ui, *parent;
} Structure;

static void structure_free(Structure *S) {
    free(S->ap), free(S->ak), free(S->up), free(S->ai), free(S->ui), free(S->parent);
    memset(S, 0, sizeof *S);
}

static bool structure(const CsrMatrix *A, const int *perm, Structure *S) {
    int n = A->n;
    memset(S, 0, sizeof *S);
    int *iperm = malloc((size_t)(n ? n : 1) * sizeof(int));
    S->ap = calloc((size_t)n + 1, sizeof(int64_t));
    S->up = calloc((size_t)n + 1, sizeof(int64_t));
    S->parent = malloc((size_t)(n ? n : 1) * sizeof(int));
    int *anc = malloc((size_t)(n ? n : 1) * sizeof(int));
    int64_t *fill = malloc((size_t)(n ? n : 1) * sizeof(int64_t));
    if (!iperm || !S->ap || !S->up || !S->parent || !anc || !fill) goto oom;
    for (int i = 0; i < n; i++) iperm[perm[i]] = i;
    for (int r = 0; r < n; r++) {
        int i = iperm[r];
        for (int64_t k = A->rowptr[r]; k < A->rowptr[r + 1]; k++) {
            int j = iperm[A->col[k]];
            if (i >= j) S->ap[j + 1]++;
            if (i > j) S->up[i + 1]++;
        }
    }
    for (int j = 0; j < n; j++) S->ap[j + 1] += S->ap[j], S->up[j + 1] += S->up[j];
    S->ai = malloc((size_t)(S->ap[n] ? S->ap[n] : 1) * sizeof(int));
    S->ak = malloc((size_t)(S->ap[n] ? S->ap[n] : 1) * sizeof(int64_t));
    S->ui = malloc((size_t)(S->up[n] ? S->up[n] : 1) * sizeof(int));
    int64_t *ufill = malloc((size_t)(n ? n : 1) * sizeof(int64_t));
    if (!S->ai || !S->ak || !S->ui || !ufill) {
        free(ufill);
        goto oom;
    }
    memcpy(fill, S->ap, (size_t)n * sizeof(int64_t));
    memcpy(ufill, S->up, (size_t)n * sizeof(int64_t));
    for (int r = 0; r < n; r++) {
        int i = iperm[r];
        for (int64_t k = A->rowptr[r]; k < A->rowptr[r + 1]; k++) {
            int j = iperm[A->col[k]];
            if (i >= j) {
                int64_t q = fill[j]++;
                S->ai[q] = i, S->ak[q] = k;
            }
            if (i > j) S->ui[ufill[i]++] = j;
        }
    }
    free(ufill);
    /* Liu's algorithm with path compression */
    for (int k = 0; k < n; k++) {
        S->parent[k] = -1, anc[k] = -1;
        for (int64_t p = S->up[k]; p < S->up[k + 1]; p++) {
            int i = S->ui[p];
            while (i != -1 && i < k) {
                int inext = anc[i];
                anc[i] = k;
                if (inext == -1) S->parent[i] = k;
                i = inext;
            }
        }
    }
    free(iperm), free(anc), free(fill);
    return true;
oom:
    free(iperm), free(anc), free(fill);
    structure_free(S);
    return false;
}

/* postorder of the elimination tree, children in increasing order (post[k] = the k-th column visited) */
static bool postorder(int n, const int *parent, int *post) {
    int *head = malloc((size_t)(n ? n : 1) * sizeof(int)), *next = malloc((size_t)(n ? n : 1) * sizeof(int));
    int *stack = malloc((size_t)(n ? n : 1) * sizeof(int));
    if (!head || !next || !stack) {
        free(head), free(next), free(stack);
        return false;
    }
    for (int j = 0; j < n; j++) head[j] = -1;
    for (int j = n - 1; j >= 0; j--)
        if (parent[j] >= 0) next[j] = head[parent[j]], head[parent[j]] = j;
    int k = 0;
    for (int j = 0; j < n; j++) {
        if (parent[j] >= 0) continue;
        int top = 0;
        stack[top++] = j;
        while (top) {
            int p = stack[top - 1], i = head[p];
            if (i == -1) {
                top--;
                post[k++] = p;
            } else {
                head[p] = next[i];
                stack[top++] = i;
            }
        }
    }
    free(head), free(next), free(stack);
    return k == n;
}

/* the floating-point operations of a front of m rows with k pivots: a square root, m - j - 1 divisions and the update
 * of the (m - j - 1)(m - j) / 2 entries below and right of each pivot, a multiplication and a subtraction each */
static double front_flops(int64_t m, int k) {
    double w = 0;
    for (int j = 0; j < k; j++) {
        double r = (double)(m - j - 1);
        w += 1 + r + r * (r + 1);
    }
    return w;
}

SnChol *snchol_analyse(const CsrMatrix *A, const int *perm_in, char *err, size_t errlen) {
    int n = A->n;
    SnChol *F = calloc(1, sizeof *F);
    Structure S = {0};
    int *post = NULL, *perm1 = NULL, *nchild = NULL, *mark = NULL, *pos = NULL, *col2s = NULL;
    int *fs = NULL, *fk = NULL, *fpar = NULL, *ffirst = NULL;
    int64_t *colcount = NULL, *fm = NULL, *fnz = NULL;
    unsigned char *alive = NULL;
    if (!F) goto oom;
    F->n = n;
    perm1 = malloc((size_t)(n ? n : 1) * sizeof(int));
    post = malloc((size_t)(n ? n : 1) * sizeof(int));
    F->perm = malloc((size_t)(n ? n : 1) * sizeof(int));
    if (!perm1 || !post || !F->perm) goto oom;
    for (int i = 0; i < n; i++) perm1[i] = perm_in ? perm_in[i] : i;
    /* the caller's ordering, then its postorder (the same fill, and every subtree contiguous) */
    if (!structure(A, perm1, &S) || !postorder(n, S.parent, post)) goto oom;
    bool same = true; /* a nested dissection is often its own postorder already: then the structure stands */
    for (int k = 0; k < n; k++) F->perm[k] = perm1[post[k]], same &= post[k] == k;
    if (!same) {
        structure_free(&S);
        if (!structure(A, F->perm, &S)) goto oom;
    }
    F->ap = S.ap, F->ak = S.ak, S.ap = NULL, S.ak = NULL;
    F->adiag = malloc((size_t)(n ? n : 1) * sizeof(int64_t));
    F->scale = calloc((size_t)(n ? n : 1), sizeof(double));
    colcount = calloc((size_t)n + 1, sizeof(int64_t));
    mark = malloc((size_t)(n ? n : 1) * sizeof(int));
    nchild = calloc((size_t)(n ? n : 1), sizeof(int));
    if (!F->adiag || !F->scale || !colcount || !mark || !nchild) goto oom;
    for (int j = 0; j < n; j++) {
        F->adiag[j] = -1;
        for (int64_t p = F->ap[j]; p < F->ap[j + 1]; p++)
            if (S.ai[p] == j) F->adiag[j] = F->ak[p];
    }
    /* column counts: the row subtree of every row k marks the columns of L with an entry in row k */
    for (int j = 0; j < n; j++) mark[j] = -1;
    for (int k = 0; k < n; k++) {
        colcount[k]++;
        mark[k] = k;
        for (int64_t p = S.up[k]; p < S.up[k + 1]; p++)
            for (int i = S.ui[p]; i >= 0 && mark[i] != k; i = S.parent[i]) colcount[i]++, mark[i] = k;
    }
    F->nnz = 0;
    for (int j = 0; j < n; j++) F->nnz += colcount[j];
    for (int j = 0; j < n; j++)
        if (S.parent[j] >= 0) nchild[S.parent[j]]++;
    /* fundamental supernodes */
    fs = malloc(((size_t)n + 1) * sizeof(int));
    if (!fs) goto oom;
    int nf = 0;
    for (int j = 0; j < n; j++)
        if (j == 0 || !(S.parent[j - 1] == j && colcount[j - 1] == colcount[j] + 1 && nchild[j] == 1)) fs[nf++] = j;
    fs[nf] = n;
    /* relaxed amalgamation: a supernode merges into its parent when the parent follows it directly */
    fk = malloc((size_t)(nf ? nf : 1) * sizeof(int)), fpar = malloc((size_t)(nf ? nf : 1) * sizeof(int));
    ffirst = malloc((size_t)(nf ? nf : 1) * sizeof(int)), alive = malloc((size_t)(nf ? nf : 1));
    fm = malloc((size_t)(nf ? nf : 1) * sizeof(int64_t)), fnz = calloc((size_t)(nf ? nf : 1), sizeof(int64_t));
    col2s = malloc((size_t)(n ? n : 1) * sizeof(int));
    if (!fk || !fpar || !ffirst || !alive || !fm || !fnz || !col2s) goto oom;
    for (int t = 0; t < nf; t++) {
        ffirst[t] = fs[t], fk[t] = fs[t + 1] - fs[t], fm[t] = colcount[fs[t]], alive[t] = 1;
        for (int j = fs[t]; j < fs[t + 1]; j++) fnz[t] += colcount[j], col2s[j] = t;
    }
    for (int t = 0; t < nf; t++) {
        int pc = S.parent[fs[t + 1] - 1];
        fpar[t] = pc >= 0 ? col2s[pc] : -1;
    }
    for (int t = 0; t + 1 < nf; t++) {
        int p = fpar[t];
        if (p != t + 1) continue;
        double kn = (double)fk[t] + fk[p], mn = (double)fk[t] + (double)fm[p];
        double stored = kn * mn - kn * (kn - 1) / 2, nz = (double)fnz[t] + (double)fnz[p];
        double z = 1.0 - nz / stored;
        bool merge = kn <= 4 || (kn <= 16 && z < 0.8) || (kn <= 48 && z < 0.1) || z < 0.05;
        if (!merge) continue;
        ffirst[p] = ffirst[t], fk[p] += fk[t], fm[p] = (int64_t)mn, fnz[p] += fnz[t], alive[t] = 0;
    }
    int ns = 0;
    for (int t = 0; t < nf; t++) ns += alive[t];
    F->ns = ns;
    F->sfirst = malloc(((size_t)ns + 1) * sizeof(int));
    F->sparent = malloc((size_t)(ns ? ns : 1) * sizeof(int));
    F->schild = malloc((size_t)(ns ? ns : 1) * sizeof(int));
    F->snext = malloc((size_t)(ns ? ns : 1) * sizeof(int));
    F->rp = calloc((size_t)ns + 1, sizeof(int64_t));
    F->cp = calloc((size_t)ns + 1, sizeof(int64_t));
    F->lxp = calloc((size_t)ns + 1, sizeof(int64_t));
    F->swork = calloc((size_t)(ns ? ns : 1), sizeof(double));
    if (!F->sfirst || !F->sparent || !F->schild || !F->snext || !F->rp || !F->cp || !F->lxp || !F->swork) goto oom;
    for (int t = 0, s = 0; t < nf; t++)
        if (alive[t]) F->sfirst[s++] = ffirst[t];
    F->sfirst[ns] = n;
    for (int s = 0; s < ns; s++)
        for (int j = F->sfirst[s]; j < F->sfirst[s + 1]; j++) col2s[j] = s;
    for (int s = 0; s < ns; s++) {
        int pc = S.parent[F->sfirst[s + 1] - 1];
        F->sparent[s] = pc >= 0 ? col2s[pc] : -1, F->schild[s] = -1;
    }
    for (int s = ns - 1; s >= 0; s--)
        if (F->sparent[s] >= 0) F->snext[s] = F->schild[F->sparent[s]], F->schild[F->sparent[s]] = s;
    /* row lists: own columns, then the rows below from A's columns and from the children's update rows */
    int64_t cap = F->nnz + n + 16;
    F->ri = malloc((size_t)cap * sizeof(int));
    if (!F->ri) goto oom;
    for (int j = 0; j < n; j++) mark[j] = -1;
    for (int s = 0; s < ns; s++) {
        int f = F->sfirst[s], l = F->sfirst[s + 1];
        int64_t w = F->rp[s];
        for (int j = f; j < l; j++) {
            if (w >= cap) {
                cap *= 2;
                int *nr = realloc(F->ri, (size_t)cap * sizeof(int));
                if (!nr) goto oom;
                F->ri = nr;
            }
            F->ri[w++] = j, mark[j] = s;
        }
        int64_t below = w;
        for (int pass = 0; pass < 2; pass++) {
            if (pass == 0) {
                for (int j = f; j < l; j++)
                    for (int64_t p = F->ap[j]; p < F->ap[j + 1]; p++) {
                        int i = S.ai[p];
                        if (mark[i] == s) continue;
                        if (w >= cap) {
                            cap *= 2;
                            int *nr = realloc(F->ri, (size_t)cap * sizeof(int));
                            if (!nr) goto oom;
                            F->ri = nr;
                        }
                        F->ri[w++] = i, mark[i] = s;
                    }
            } else {
                for (int c = F->schild[s]; c >= 0; c = F->snext[c]) {
                    int kc = F->sfirst[c + 1] - F->sfirst[c];
                    for (int64_t t = F->rp[c] + kc; t < F->rp[c + 1]; t++) {
                        int i = F->ri[t];
                        if (mark[i] == s) continue;
                        if (w >= cap) {
                            cap *= 2;
                            int *nr = realloc(F->ri, (size_t)cap * sizeof(int));
                            if (!nr) goto oom;
                            F->ri = nr;
                        }
                        F->ri[w++] = i, mark[i] = s;
                    }
                }
            }
        }
        qsort(F->ri + below, (size_t)(w - below), sizeof(int), cmp_int);
        F->rp[s + 1] = w;
    }
    /* positions: A's entries and the children's update rows in each front; storage and work */
    pos = malloc((size_t)(n ? n : 1) * sizeof(int));
    F->apos = malloc((size_t)(F->ap[n] ? F->ap[n] : 1) * sizeof(int));
    if (!pos || !F->apos) goto oom;
    for (int s = 0; s < ns; s++) {
        int k = F->sfirst[s + 1] - F->sfirst[s];
        int64_t m = F->rp[s + 1] - F->rp[s];
        F->cp[s + 1] = F->cp[s] + (m - k);
        F->lxp[s + 1] = F->lxp[s] + m * k;
        F->swork[s] = front_flops(m, k);
        F->flops += F->swork[s];
        if (m > F->maxfront) F->maxfront = (int)m;
    }
    F->cmap = malloc((size_t)(F->cp[ns] ? F->cp[ns] : 1) * sizeof(int));
    if (!F->cmap) goto oom;
    for (int s = 0; s < ns; s++) {
        for (int64_t t = F->rp[s]; t < F->rp[s + 1]; t++) pos[F->ri[t]] = (int)(t - F->rp[s]);
        for (int j = F->sfirst[s]; j < F->sfirst[s + 1]; j++)
            for (int64_t p = F->ap[j]; p < F->ap[j + 1]; p++) F->apos[p] = pos[S.ai[p]];
        for (int c = F->schild[s]; c >= 0; c = F->snext[c]) {
            int kc = F->sfirst[c + 1] - F->sfirst[c];
            for (int64_t t = F->rp[c] + kc; t < F->rp[c + 1]; t++) F->cmap[F->cp[c] + (t - F->rp[c] - kc)] = pos[F->ri[t]];
        }
    }
    /* subtree sizes and work, children before parents */
    F->nsub = malloc((size_t)(ns ? ns : 1) * sizeof(int));
    F->subwork = malloc((size_t)(ns ? ns : 1) * sizeof(double));
    if (!F->nsub || !F->subwork) goto oom;
    for (int s = 0; s < ns; s++) F->nsub[s] = 1, F->subwork[s] = F->swork[s];
    for (int s = 0; s < ns; s++)
        if (F->sparent[s] >= 0) F->nsub[F->sparent[s]] += F->nsub[s], F->subwork[F->sparent[s]] += F->subwork[s];
    structure_free(&S); /* L's values are allocated by the first factorisation, so a guard can refuse it first */
    free(post), free(perm1), free(nchild), free(mark), free(pos), free(col2s);
    free(fs), free(fk), free(fpar), free(ffirst), free(colcount), free(fm), free(fnz), free(alive);
    return F;
oom:
    snprintf(err, errlen, "out of memory in the supernodal analysis (%d equations)", n);
    structure_free(&S);
    free(post), free(perm1), free(nchild), free(mark), free(pos), free(col2s);
    free(fs), free(fk), free(fpar), free(ffirst), free(colcount), free(fm), free(fnz), free(alive);
    snchol_free(F);
    return NULL;
}

/* ---- dense kernels -------------------------------------------------------------------------------------------------- */

/* The panel P (mt x kb, leading dimension ld) packed in blocks of eight rows: Q[(blk kb + p) 8 + r] = P(8 blk + r, p),
 * the rows past mt zero, so that a block's eight values of one column are adjacent and the columns follow each other. */
static void pack8(const double *P, int64_t ld, int mt, int kb, double *Q) {
    int nb8 = (mt + 7) / 8;
    for (int blk = 0; blk < nb8; blk++) {
        int rows = mt - 8 * blk < 8 ? mt - 8 * blk : 8;
        for (int p = 0; p < kb; p++) {
            double *q = Q + ((size_t)blk * (size_t)kb + (size_t)p) * 8;
            const double *src = P + 8 * (int64_t)blk + (int64_t)p * ld;
            for (int r = 0; r < rows; r++) q[r] = src[r];
            for (int r = rows; r < 8; r++) q[r] = 0;
        }
    }
}

/* C -= P P^T on the lower triangle, columns [c0, c1) (c0 a multiple of 4) of the mt x mt block C (leading dimension
 * ld), from the packed panel Q. Every entry: s = sum over p of P(i, p) P(j, p) from zero in increasing p, then
 * C(i, j) -= s; the same arithmetic whichever block or thread computes it. Four columns at a time against every block of
 * eight rows from the one holding their diagonal; entries above the diagonal or past mt are computed and not stored. */
static void trail_cols(double *C, int64_t ld, const double *Q, int mt, int kb, int c0, int c1) {
    for (int j = c0; j < c1; j += 4) {
        int jw = c1 - j < 4 ? c1 - j : 4;
        const double *Qb = Q + (size_t)(j / 8) * (size_t)kb * 8 + (size_t)(j % 8);
        for (int blk = j / 8; 8 * blk < mt; blk++) {
            const double *Qa = Q + (size_t)blk * (size_t)kb * 8;
            double s0[8] = {0}, s1[8] = {0}, s2[8] = {0}, s3[8] = {0};
            for (int p = 0; p < kb; p++) {
                const double *x = Qa + 8 * p, *y = Qb + 8 * p;
                const double b0 = y[0], b1 = y[1], b2 = y[2], b3 = y[3];
                for (int r = 0; r < 8; r++) {
                    s0[r] += x[r] * b0;
                    s1[r] += x[r] * b1;
                    s2[r] += x[r] * b2;
                    s3[r] += x[r] * b3;
                }
            }
            int i0 = 8 * blk, rows = mt - i0 < 8 ? mt - i0 : 8;
            const double *sv[4] = {s0, s1, s2, s3};
            if (i0 >= j + 3 && rows == 8 && jw == 4) { /* wholly below the diagonal: the common case */
                double *d0 = C + i0 + (int64_t)j * ld, *d1 = d0 + ld, *d2 = d1 + ld, *d3 = d2 + ld;
                for (int r = 0; r < 8; r++) d0[r] -= s0[r], d1[r] -= s1[r], d2[r] -= s2[r], d3[r] -= s3[r];
                continue;
            }
            for (int q = 0; q < jw; q++) {
                double *d = C + (int64_t)(j + q) * ld;
                for (int r = 0; r < rows; r++)
                    if (i0 + r >= j + q) d[i0 + r] -= sv[q][r];
            }
        }
    }
}

typedef struct {
    double *C;
    const double *Q;
    int64_t ld;
    int mt, kb;
} TrailCtx;

static void trail_range(void *vctx, int begin, int end, int tid) {
    (void)tid;
    TrailCtx *t = vctx;
    for (int b = begin; b < end; b++) {
        int c0 = b * SN_CB, c1 = c0 + SN_CB < t->mt ? c0 + SN_CB : t->mt;
        trail_cols(t->C, t->ld, t->Q, t->mt, t->kb, c0, c1);
    }
}

/* ---- progress and cancel ------------------------------------------------------------------------------------------ */

enum { SN_PROGRESS_NS = 50000000 }; /* at most one progress call per 50 ms */

typedef struct {
    SolveProgressFn fn;
    void *ctx;
    double total;          /* floating-point operations of the whole factorisation */
    atomic_int stop;       /* set once the callback returned false: no front starts after it */
    atomic_llong done;     /* operations of the fronts finished (rounded to whole operations) */
    atomic_int cols;       /* columns of L finished */
    atomic_llong next_ns;  /* the clock reading after which the next call is due */
    pthread_mutex_t lock;  /* one call at a time */
} Progress;

static long long clock_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (long long)ts.tv_sec * 1000000000LL + (long long)ts.tv_nsec;
}

/* false once the factorisation is to stop; calls the callback when one is due. NULL (no callback) is always true. */
static bool keep_going(Progress *P) {
    if (!P) return true;
    if (atomic_load_explicit(&P->stop, memory_order_relaxed)) return false;
    long long now = clock_ns();
    if (now < atomic_load_explicit(&P->next_ns, memory_order_relaxed)) return true;
    if (pthread_mutex_trylock(&P->lock) != 0) return true; /* another thread is making the call */
    if (now >= atomic_load(&P->next_ns) && !atomic_load(&P->stop)) {
        double frac = P->total > 0 ? (double)atomic_load(&P->done) / P->total : 0;
        if (frac > 0.999) frac = 0.999;
        int it = atomic_load(&P->cols) | 1; /* odd: static_run.c reads a multiple of ten as an iterative solver's report */
        if (!P->fn(P->ctx, it, frac)) atomic_store(&P->stop, 1);
        atomic_store(&P->next_ns, clock_ns() + SN_PROGRESS_NS);
    }
    pthread_mutex_unlock(&P->lock);
    return !atomic_load(&P->stop);
}

/* the first k columns of the m x m front (lower triangle, by columns) become L; the rest receives the Schur complement.
 * Q holds a packed panel (at least 8 ceil(m / 8) SN_NB doubles). 1 at the first pivot that collapses below 1e-13 of its
 * diagonal entry (*bad its local column, *badpiv the pivot), 2 when P says stop between two panels, 0 when done */
static int partial_factor(double *Fm, int64_t m, int k, const double *scale, double *Q, ThreadPool *pool, Progress *P, int *bad, double *badpiv) {
    for (int j0 = 0; j0 < k; j0 += SN_NB) {
        int j1 = j0 + SN_NB < k ? j0 + SN_NB : k;
        if (j0 > 0 && !keep_going(P)) return 2;
        for (int j = j0; j < j1; j++) {
            double *cj = Fm + (int64_t)j * m;
            for (int q = j0; q < j; q++) {
                const double *cq = Fm + (int64_t)q * m;
                double ljq = cq[j];
                if (ljq == 0) continue;
                for (int64_t i = j; i < m; i++) cj[i] -= cq[i] * ljq;
            }
            double d = cj[j];
            if (!(d > 1e-13 * scale[j]) || !isfinite(d)) {
                *bad = j, *badpiv = d;
                return 1;
            }
            double l = sqrt(d);
            cj[j] = l;
            for (int64_t i = j + 1; i < m; i++) cj[i] /= l;
        }
        int mt = (int)(m - j1);
        if (mt <= 0) continue;
        pack8(Fm + j1 + (int64_t)j0 * m, m, mt, j1 - j0, Q);
        TrailCtx t = {Fm + j1 + (int64_t)j1 * m, Q, m, mt, j1 - j0};
        int nblk = (mt + SN_CB - 1) / SN_CB;
        if (pool && nblk >= 3) pool_for(pool, nblk, 1, trail_range, &t);
        else trail_range(&t, 0, nblk, 0);
    }
    return 0;
}

/* ---- factorisation -------------------------------------------------------------------------------------------------- */

typedef struct {
    double *front, *Q; /* a thread's frontal matrix and packed panel, kept between fronts */
    size_t fcap, qcap;
} Work;

typedef struct {
    SnChol *F;
    const double *val;
    double **upd;     /* ns: each supernode's update matrix until its parent takes it */
    int *bad;         /* ns: -1, the failing local column, or -2 when memory ran out */
    double *badpiv;   /* ns: the failing pivot */
    const int *tasks; /* subtree roots for the parallel phase */
    Work *work;       /* one per thread id */
    Progress *prog;   /* NULL without a callback */
} FactorCtx;

static bool work_reserve(Work *w, int64_t m) {
    size_t need = (size_t)(m * m), qneed = (size_t)((m + 7) / 8) * 8 * SN_NB;
    if (need > w->fcap) {
        free(w->front);
        w->front = malloc((need ? need : 1) * sizeof(double)), w->fcap = w->front ? need : 0;
    }
    if (qneed > w->qcap) {
        free(w->Q);
        w->Q = malloc((qneed ? qneed : 1) * sizeof(double)), w->qcap = w->Q ? qneed : 0;
    }
    return w->front && w->Q;
}

static void front_one(FactorCtx *c, int s, ThreadPool *kpool, Work *w) {
    SnChol *F = c->F;
    int f = F->sfirst[s], k = F->sfirst[s + 1] - f;
    int64_t m = F->rp[s + 1] - F->rp[s];
    if (!keep_going(c->prog)) return; /* stopped: the call fails as cancelled, nothing below is used */
    if (!work_reserve(w, m)) {
        c->bad[s] = -2;
        for (int ch = F->schild[s]; ch >= 0; ch = F->snext[ch]) free(c->upd[ch]), c->upd[ch] = NULL;
        return;
    }
    double *Fm = w->front; /* only the lower triangle is ever read */
    for (int64_t j = 0; j < m; j++) memset(Fm + j * m + j, 0, (size_t)(m - j) * sizeof(double));
    for (int j = 0; j < k; j++) {
        double *col = Fm + (int64_t)j * m;
        for (int64_t p = F->ap[f + j]; p < F->ap[f + j + 1]; p++) col[F->apos[p]] += c->val[F->ak[p]];
    }
    for (int ch = F->schild[s]; ch >= 0; ch = F->snext[ch]) {
        double *U = c->upd[ch];
        if (!U) continue;
        int64_t mu = (F->rp[ch + 1] - F->rp[ch]) - (F->sfirst[ch + 1] - F->sfirst[ch]);
        const int *map = F->cmap + F->cp[ch];
        for (int64_t jj = 0; jj < mu; jj++) {
            double *dst = Fm + (int64_t)map[jj] * m;
            const double *src = U + jj * mu;
            for (int64_t ii = jj; ii < mu; ii++) dst[map[ii]] += src[ii];
        }
        free(U);
        c->upd[ch] = NULL;
    }
    int badl = -1;
    double piv = 0;
    int pf = partial_factor(Fm, m, k, F->scale + f, w->Q, kpool, c->prog, &badl, &piv);
    if (pf == 1) c->bad[s] = badl, c->badpiv[s] = piv;
    if (pf) return;
    memcpy(F->lx + F->lxp[s], Fm, (size_t)(m * k) * sizeof(double));
    if (m > k) {
        int64_t mu = m - k;
        double *U = malloc((size_t)(mu * mu) * sizeof(double));
        if (!U) {
            c->bad[s] = -2;
            return;
        }
        for (int64_t jj = 0; jj < mu; jj++) memcpy(U + jj * mu + jj, Fm + (k + jj) * m + k + jj, (size_t)(mu - jj) * sizeof(double));
        c->upd[s] = U;
    }
    if (c->prog) {
        atomic_fetch_add(&c->prog->done, (long long)F->swork[s]);
        atomic_fetch_add(&c->prog->cols, k);
    }
}

/* whole subtrees, one per task: a subtree is the contiguous range of its root's descendants in postorder */
static void subtree_range(void *vctx, int begin, int end, int tid) {
    FactorCtx *c = vctx;
    for (int t = begin; t < end; t++) {
        int r = c->tasks[t];
        for (int s = r - c->F->nsub[r] + 1; s <= r; s++) front_one(c, s, NULL, &c->work[tid]);
    }
}

/* the first failure in column order among the supernodes [lo, hi) marked in sel (NULL: all); true when one failed */
static bool first_failure(const SnChol *F, const int *bad, const double *badpiv, const unsigned char *sel, int lo, int hi, bool want_top,
                          int *bad_eq, char *err, size_t errlen) {
    int first = -1;
    double piv = 0;
    bool oom = false;
    for (int s = lo; s < hi; s++) {
        if (sel && (sel[s] != 0) != want_top) continue;
        if (bad[s] == -2) oom = true;
        else if (bad[s] >= 0 && (first < 0 || F->sfirst[s] + bad[s] < first)) first = F->sfirst[s] + bad[s], piv = badpiv[s];
    }
    if (oom) {
        snprintf(err, errlen, "out of memory in the supernodal factorisation (%d equations, largest front %d)", F->n, F->maxfront);
        return true;
    }
    if (first < 0) return false;
    if (bad_eq) *bad_eq = F->perm[first];
    snprintf(err, errlen, "matrix is singular or not positive definite at equation %d (pivot %.3g, diagonal %.3g): "
                          "typically an unconstrained rigid-body motion or a disconnected region",
             F->perm[first], piv, F->scale[first]);
    return true;
}

bool snchol_factor(SnChol *F, const CsrMatrix *A, ThreadPool *pool, int *bad_eq, char *err, size_t errlen) {
    return snchol_factor_progress(F, A, pool, NULL, NULL, bad_eq, err, errlen);
}

bool snchol_factor_progress(SnChol *F, const CsrMatrix *A, ThreadPool *pool, SolveProgressFn progress, void *pctx, int *bad_eq, char *err,
                            size_t errlen) {
    int n = F->n, ns = F->ns;
    if (bad_eq) *bad_eq = -1;
    F->factored = false, F->cancelled = false;
    if (A->n != n) {
        snprintf(err, errlen, "the matrix has %d equations, the analysis %d", A->n, n);
        return false;
    }
    for (int j = 0; j < n; j++) F->scale[j] = F->adiag[j] >= 0 ? fabs(A->val[F->adiag[j]]) : 0;
    Progress prog, *P = NULL;
    if (progress) {
        memset(&prog, 0, sizeof prog);
        prog.fn = progress, prog.ctx = pctx, prog.total = F->flops;
        atomic_init(&prog.stop, 0), atomic_init(&prog.done, 0), atomic_init(&prog.cols, 0);
        atomic_init(&prog.next_ns, clock_ns() + SN_PROGRESS_NS);
        pthread_mutex_init(&prog.lock, NULL);
        P = &prog;
    }
    if (!F->lx && !(F->lx = malloc((size_t)(F->lxp[ns] ? F->lxp[ns] : 1) * sizeof(double)))) {
        snprintf(err, errlen, "out of memory for the supernodal factor (%d equations, %lld doubles)", n, (long long)F->lxp[ns]);
        return false;
    }
    int threads = pool ? pool_size(pool) : 1;
    double **upd = calloc((size_t)(ns ? ns : 1), sizeof(double *));
    int *bad = malloc((size_t)(ns ? ns : 1) * sizeof(int)), *tasks = malloc((size_t)(ns ? ns : 1) * sizeof(int));
    double *badpiv = calloc((size_t)(ns ? ns : 1), sizeof(double));
    int *stack = malloc((size_t)(ns ? ns : 1) * sizeof(int));
    unsigned char *top = calloc((size_t)(ns ? ns : 1), 1);
    Work *work = calloc((size_t)threads + 1, sizeof(Work));
    bool ok = upd && bad && badpiv && tasks && stack && top && work;
    if (!ok) snprintf(err, errlen, "out of memory in the supernodal factorisation (%d equations)", n);
    for (int s = 0; ok && s < ns; s++) bad[s] = -1;
    /* the parallel phase: whole subtrees of at most a quarter thread's share of the work each, one thread each; the
     * supernodes above them ("top", the large fronts near the roots) follow in order, each with parallel kernels */
    int ntasks = 0;
    if (ok && pool && threads > 1) {
        double limit = F->flops / (4.0 * threads);
        int sp = 0;
        for (int s = 0; s < ns; s++)
            if (F->sparent[s] < 0) stack[sp++] = s;
        while (sp) {
            int s = stack[--sp];
            if (F->subwork[s] > limit) {
                top[s] = 1;
                for (int ch = F->schild[s]; ch >= 0; ch = F->snext[ch]) stack[sp++] = ch;
            } else {
                tasks[ntasks++] = s;
            }
        }
        /* the largest subtrees first, so that the small ones fill in at the end */
        for (int i = 1; i < ntasks; i++)
            for (int j = i; j > 0 && F->subwork[tasks[j]] > F->subwork[tasks[j - 1]]; j--) {
                int t = tasks[j];
                tasks[j] = tasks[j - 1], tasks[j - 1] = t;
            }
        FactorCtx ctx = {F, A->val, upd, bad, badpiv, tasks, work, P};
        pool_for(pool, ntasks, 1, subtree_range, &ctx);
        if (first_failure(F, bad, badpiv, top, 0, ns, false, bad_eq, err, errlen)) ok = false;
        for (int s = 0; ok && s < ns; s++) {
            if (!top[s]) continue;
            if (P && atomic_load(&P->stop)) break;
            front_one(&ctx, s, pool, &work[threads]);
            if (first_failure(F, bad, badpiv, NULL, s, s + 1, false, bad_eq, err, errlen)) ok = false;
        }
    } else if (ok) {
        FactorCtx ctx = {F, A->val, upd, bad, badpiv, NULL, work, P};
        for (int s = 0; ok && s < ns; s++) {
            if (P && atomic_load(&P->stop)) break;
            front_one(&ctx, s, NULL, &work[0]);
            if (first_failure(F, bad, badpiv, NULL, s, s + 1, false, bad_eq, err, errlen)) ok = false;
        }
    }
    if (ok && P && atomic_load(&P->stop)) { /* a pivot failure found before the stop is reported as such, above */
        snprintf(err, errlen, "cancelled");
        F->cancelled = true;
        ok = false;
    }
    if (ok) { /* the pivots, as chol_factor reports them: the squares of the diagonal of L */
        double dmin = INFINITY, dmax = 0;
        for (int s = 0; s < ns; s++) {
            int k = F->sfirst[s + 1] - F->sfirst[s];
            int64_t m = F->rp[s + 1] - F->rp[s];
            const double *L = F->lx + F->lxp[s];
            for (int j = 0; j < k; j++) {
                double l = L[(int64_t)j * m + j];
                if (l < dmin) dmin = l;
                if (l > dmax) dmax = l;
            }
        }
        F->pmin = ns ? dmin * dmin : 0, F->pmax = dmax * dmax;
    }
    for (int s = 0; upd && s < ns; s++) free(upd[s]);
    for (int t = 0; work && t <= threads; t++) free(work[t].front), free(work[t].Q);
    free(upd), free(bad), free(badpiv), free(tasks), free(stack), free(top), free(work);
    if (P) pthread_mutex_destroy(&P->lock);
    F->factored = ok;
    return ok;
}

bool snchol_solve(const SnChol *F, const double *b, double *x) {
    int n = F->n;
    if (!F->factored) return false;
    double *y = malloc((size_t)(n ? n : 1) * sizeof(double));
    if (!y) return false;
    for (int i = 0; i < n; i++) y[i] = b[F->perm[i]];
    for (int s = 0; s < F->ns; s++) {
        int f = F->sfirst[s], k = F->sfirst[s + 1] - f;
        int64_t m = F->rp[s + 1] - F->rp[s];
        const double *L = F->lx + F->lxp[s];
        const int *R = F->ri + F->rp[s];
        for (int j = 0; j < k; j++) {
            const double *col = L + (int64_t)j * m;
            double yj = y[f + j] / col[j];
            y[f + j] = yj;
            if (yj == 0) continue;
            for (int64_t i = j + 1; i < m; i++) y[R[i]] -= col[i] * yj;
        }
    }
    for (int s = F->ns - 1; s >= 0; s--) {
        int f = F->sfirst[s], k = F->sfirst[s + 1] - f;
        int64_t m = F->rp[s + 1] - F->rp[s];
        const double *L = F->lx + F->lxp[s];
        const int *R = F->ri + F->rp[s];
        for (int j = k - 1; j >= 0; j--) {
            const double *col = L + (int64_t)j * m;
            double t = y[f + j];
            for (int64_t i = j + 1; i < m; i++) t -= col[i] * y[R[i]];
            y[f + j] = t / col[j];
        }
    }
    for (int i = 0; i < n; i++) x[F->perm[i]] = y[i];
    free(y);
    return true;
}

/* ---- ordering ------------------------------------------------------------------------------------------------------- */

typedef struct {
    int start, count, out_end, id;
} NdPart;

static int cmp_double(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

bool snchol_nd_nodes(int nnodes, const double *xyz, const int64_t *adjp, const int *adj, const unsigned char *use, int *order, int *count,
                     char *err, size_t errlen) {
    enum { LEAF = 64, NQ = 5 };
    static const double QUANT[NQ] = {0.5, 0.4, 0.6, 0.3, 0.7};
    int *nodes = malloc((size_t)(nnodes ? nnodes : 1) * sizeof(int)), *owner = malloc((size_t)(nnodes ? nnodes : 1) * sizeof(int));
    double *coord = malloc((size_t)(nnodes ? nnodes : 1) * sizeof(double));
    unsigned char *side = malloc((size_t)(nnodes ? nnodes : 1));
    int cap = 1024, sp = 0, next_id = 1;
    NdPart *stack = malloc((size_t)cap * sizeof(NdPart));
    if (!nodes || !owner || !coord || !side || !stack) {
        free(nodes), free(owner), free(coord), free(side), free(stack);
        snprintf(err, errlen, "out of memory for the ordering");
        return false;
    }
    int m = 0;
    for (int v = 0; v < nnodes; v++) {
        owner[v] = -1;
        if (!use || use[v]) nodes[m++] = v, owner[v] = 0;
    }
    *count = m;
    stack[sp++] = (NdPart){0, m, m, 0};
    while (sp) {
        NdPart t = stack[--sp];
        int *nd = nodes + t.start;
        int best_axis = -1;
        double best_t = 0, best_score = INFINITY;
        if (t.count > LEAF)
            for (int a = 0; a < 3; a++) {
                for (int i = 0; i < t.count; i++) coord[i] = xyz[3 * (size_t)nd[i] + (size_t)a];
                qsort(coord, (size_t)t.count, sizeof(double), cmp_double);
                if (!(coord[t.count - 1] > coord[0])) continue;
                double tried[NQ];
                for (int qi = 0; qi < NQ; qi++) {
                    /* the plane just below the quantile's coordinate: left is everything strictly below it */
                    double th = coord[(int)(QUANT[qi] * (t.count - 1))];
                    if (!(th > coord[0])) {
                        int i = 0;
                        while (i < t.count && !(coord[i] > coord[0])) i++;
                        if (i == t.count) continue;
                        th = coord[i];
                    }
                    bool seen = false;
                    for (int r = 0; r < qi; r++) seen |= tried[r] == th;
                    tried[qi] = th;
                    if (seen) continue;
                    int nl = 0, ns = 0;
                    for (int i = 0; i < t.count; i++) {
                        int v = nd[i];
                        if (!(xyz[3 * (size_t)v + (size_t)a] < th)) continue;
                        nl++;
                        for (int64_t k = adjp[v]; k < adjp[v + 1]; k++) {
                            int w = adj[k];
                            if (owner[w] == t.id && !(xyz[3 * (size_t)w + (size_t)a] < th)) {
                                ns++;
                                break;
                            }
                        }
                    }
                    double A = nl - ns, B = t.count - nl, n = t.count;
                    if (A <= 0 || B <= 0) continue;
                    double score = ns / (4.0 * A * B / (n * n));
                    if (score < best_score) best_score = score, best_axis = a, best_t = th;
                }
            }
        if (best_axis < 0) { /* a leaf, or a part that no plane divides */
            memcpy(order + t.out_end - t.count, nd, (size_t)t.count * sizeof(int));
            continue;
        }
        /* side: 0 left, 1 separator, 2 right */
        int nl = 0, ns = 0, nr = 0;
        for (int i = 0; i < t.count; i++) {
            int v = nd[i];
            if (!(xyz[3 * (size_t)v + (size_t)best_axis] < best_t)) {
                side[v] = 2, nr++;
                continue;
            }
            side[v] = 0;
            for (int64_t k = adjp[v]; k < adjp[v + 1]; k++) {
                int w = adj[k];
                if (owner[w] == t.id && !(xyz[3 * (size_t)w + (size_t)best_axis] < best_t)) {
                    side[v] = 1;
                    break;
                }
            }
            if (side[v] == 0) nl++;
            else ns++;
        }
        /* nodes: left first, then right; the separator straight to the end of this part's output */
        int *tmp = order + t.out_end - t.count; /* scratch inside this part's output range */
        int wl = 0, wr = nl, wsep = nl + nr;
        for (int i = 0; i < t.count; i++) {
            int v = nd[i];
            if (side[v] == 0) tmp[wl++] = v;
            else if (side[v] == 2) tmp[wr++] = v;
            else tmp[wsep++] = v;
        }
        memcpy(nd, tmp, (size_t)(nl + nr) * sizeof(int));
        /* the separator is numbered last: tmp's tail is already in place, at the end of the output range */
        int idl = next_id++, idr = next_id++;
        for (int i = 0; i < nl; i++) owner[nd[i]] = idl;
        for (int i = nl; i < nl + nr; i++) owner[nd[i]] = idr;
        for (int i = nl + nr; i < t.count; i++) owner[tmp[i]] = -1;
        if (sp + 2 > cap) {
            cap *= 2;
            NdPart *n2 = realloc(stack, (size_t)cap * sizeof(NdPart));
            if (!n2) {
                free(nodes), free(owner), free(coord), free(side), free(stack);
                snprintf(err, errlen, "out of memory for the ordering");
                return false;
            }
            stack = n2;
        }
        stack[sp++] = (NdPart){t.start + nl, nr, t.out_end - ns, idr};
        stack[sp++] = (NdPart){t.start, nl, t.out_end - ns - nr, idl};
    }
    free(nodes), free(owner), free(coord), free(side), free(stack);
    return true;
}

/* ---- the graph's own nested dissection (2026-11-07) ------------------------------------------------------------------ */

typedef struct {
    int start, count, out_end, id;
} GdPart;

/* a breadth-first search over the vertices of part id from root (their lev[] set to -1 by the caller): q receives them
 * in the order visited, lev[] their levels; returns how many were reached, *depth the last level */
static int gd_bfs(int root, int id, const int64_t *qp, const int *qa, const int *owner, int *lev, int *q, int *depth) {
    int head = 0, tail = 0;
    q[tail++] = root, lev[root] = 0, *depth = 0;
    while (head < tail) {
        int v = q[head++];
        for (int64_t k = qp[v]; k < qp[v + 1]; k++) {
            int u = qa[k];
            if (owner[u] == id && lev[u] < 0) lev[u] = lev[v] + 1, *depth = lev[u], q[tail++] = u;
        }
    }
    return tail;
}

static int gd_degree(int v, int id, const int64_t *qp, const int *qa, const int *owner) {
    int d = 0;
    for (int64_t k = qp[v]; k < qp[v + 1]; k++) d += owner[qa[k]] == id;
    return d;
}

typedef struct {
    int deg, v;
    uint64_t h;
} GdKey;

static int cmp_gdkey(const void *a, const void *b) {
    const GdKey *x = a, *y = b;
    if (x->deg != y->deg) return x->deg < y->deg ? -1 : 1;
    if (x->h != y->h) return x->h < y->h ? -1 : 1;
    return (x->v > y->v) - (x->v < y->v);
}

/* the closed neighbourhoods of u and v (sorted lists without themselves) are the same */
static bool gd_same(int u, int v, const int64_t *ap, const int *aj) {
    if (ap[u + 1] - ap[u] != ap[v + 1] - ap[v]) return false;
    bool uv = false;
    for (int64_t k = ap[v]; k < ap[v + 1] && !uv; k++) uv = aj[k] == u;
    if (!uv) return false;
    int64_t i = ap[u], j = ap[v];
    while (i < ap[u + 1] || j < ap[v + 1]) {
        if (i < ap[u + 1] && aj[i] == v) { i++; continue; }
        if (j < ap[v + 1] && aj[j] == u) { j++; continue; }
        if (i >= ap[u + 1] || j >= ap[v + 1] || aj[i] != aj[j]) return false;
        i++, j++;
    }
    return true;
}

bool snchol_nd_graph(int n, const int64_t *rowptr, const int *col, int *perm, char *err, size_t errlen) {
    enum { LEAF = 64 };
    if (n <= 0) return true;
    bool ok = false;
    int64_t *ap = calloc((size_t)n + 1, sizeof(int64_t)), *qp = NULL;
    int *aj = NULL, *sup = malloc((size_t)n * sizeof(int)), *qa = NULL, *mem = NULL, *memp = NULL, *w = NULL;
    int *nodes = NULL, *owner = NULL, *lev = NULL, *q = NULL, *order = NULL, *mark = NULL, *csz = NULL;
    double *W = NULL, *SW = NULL;
    unsigned char *insep = NULL, *side = NULL;
    GdKey *key = NULL;
    GdPart *stack = NULL;
    if (!ap || !sup) goto done;
    /* the symmetric adjacency without the diagonal, sorted, each neighbour once */
    for (int r = 0; r < n; r++)
        for (int64_t k = rowptr[r]; k < rowptr[r + 1]; k++)
            if (col[k] != r && col[k] >= 0 && col[k] < n) ap[r + 1]++, ap[col[k] + 1]++;
    for (int r = 0; r < n; r++) ap[r + 1] += ap[r];
    if (!(aj = malloc((size_t)(ap[n] ? ap[n] : 1) * sizeof(int)))) goto done;
    {
        int64_t *fill = malloc((size_t)n * sizeof(int64_t));
        if (!fill) goto done;
        memcpy(fill, ap, (size_t)n * sizeof(int64_t));
        for (int r = 0; r < n; r++)
            for (int64_t k = rowptr[r]; k < rowptr[r + 1]; k++)
                if (col[k] != r && col[k] >= 0 && col[k] < n) aj[fill[r]++] = col[k], aj[fill[col[k]]++] = r;
        free(fill);
    }
    {
        int64_t wpos = 0;
        for (int r = 0; r < n; r++) {
            int64_t a = ap[r], b = ap[r + 1];
            qsort(aj + a, (size_t)(b - a), sizeof(int), cmp_int);
            ap[r] = wpos;
            for (int64_t k = a; k < b; k++)
                if (k == a || aj[k] != aj[k - 1]) aj[wpos++] = aj[k];
        }
        ap[n] = wpos;
    }
    /* supervariables: rows with the same closed neighbourhood */
    if (!(key = malloc((size_t)n * sizeof(GdKey)))) goto done;
    for (int v = 0; v < n; v++) {
        uint64_t h = (uint64_t)v;
        for (int64_t k = ap[v]; k < ap[v + 1]; k++) h += (uint64_t)aj[k];
        key[v] = (GdKey){(int)(ap[v + 1] - ap[v]), v, h};
    }
    qsort(key, (size_t)n, sizeof(GdKey), cmp_gdkey);
    for (int v = 0; v < n; v++) sup[v] = -1;
    for (int i = 0; i < n;) {
        int j = i;
        while (j < n && key[j].deg == key[i].deg && key[j].h == key[i].h) j++;
        for (int a = i; a < j; a++) { /* each joins the first earlier representative it matches, else leads its own */
            int v = key[a].v;
            sup[v] = v;
            for (int b = i; b < a; b++) {
                int u = key[b].v;
                if (sup[u] == u && gd_same(u, v, ap, aj)) {
                    sup[v] = u;
                    break;
                }
            }
        }
        i = j;
    }
    free(key), key = NULL;
    /* number the supervariables by their smallest member; members in increasing order */
    int ns = 0;
    if (!(memp = calloc((size_t)n + 1, sizeof(int))) || !(mem = malloc((size_t)n * sizeof(int))) || !(w = malloc((size_t)n * sizeof(int))) ||
        !(mark = malloc((size_t)n * sizeof(int))))
        goto done;
    for (int v = 0; v < n; v++) mark[v] = -1;
    for (int v = 0; v < n; v++) { /* a representative is the smallest member: the first of its group in index order */
        int r = sup[v];
        if (mark[r] < 0) mark[r] = ns++;
    }
    for (int v = 0; v < n; v++) sup[v] = mark[sup[v]], memp[sup[v] + 1]++;
    for (int s = 0; s < ns; s++) memp[s + 1] += memp[s], w[s] = memp[s + 1] - memp[s];
    {
        int *fill = malloc((size_t)(ns ? ns : 1) * sizeof(int));
        if (!fill) goto done;
        memcpy(fill, memp, (size_t)ns * sizeof(int));
        for (int v = 0; v < n; v++) mem[fill[sup[v]]++] = v;
        free(fill);
    }
    /* the quotient graph: a supervariable's neighbours are its first member's, in supervariables */
    if (!(qp = calloc((size_t)ns + 1, sizeof(int64_t)))) goto done;
    for (int s = 0; s < ns; s++) mark[s] = -1;
    for (int s = 0; s < ns; s++) {
        int r = mem[memp[s]];
        for (int64_t k = ap[r]; k < ap[r + 1]; k++) {
            int t = sup[aj[k]];
            if (t != s && mark[t] != s) mark[t] = s, qp[s + 1]++;
        }
    }
    for (int s = 0; s < ns; s++) qp[s + 1] += qp[s];
    if (!(qa = malloc((size_t)(qp[ns] ? qp[ns] : 1) * sizeof(int)))) goto done;
    for (int s = 0; s < ns; s++) mark[s] = -1;
    for (int s = 0; s < ns; s++) {
        int r = mem[memp[s]];
        int64_t wq = qp[s];
        for (int64_t k = ap[r]; k < ap[r + 1]; k++) {
            int t = sup[aj[k]];
            if (t != s && mark[t] != s) mark[t] = s, qa[wq++] = t;
        }
    }
    free(aj), aj = NULL;
    free(ap), ap = NULL;
    /* the dissection of the quotient graph */
    nodes = malloc((size_t)ns * sizeof(int)), owner = malloc((size_t)ns * sizeof(int)), lev = malloc((size_t)ns * sizeof(int));
    q = malloc((size_t)ns * sizeof(int)), order = malloc((size_t)ns * sizeof(int)), csz = malloc((size_t)ns * sizeof(int));
    W = malloc(((size_t)ns + 1) * sizeof(double)), SW = malloc(((size_t)ns + 1) * sizeof(double));
    insep = malloc((size_t)ns), side = malloc((size_t)ns);
    int cap = 1024, sp = 0, next_id = 1;
    stack = malloc((size_t)cap * sizeof(GdPart));
    if (!nodes || !owner || !lev || !q || !order || !csz || !W || !SW || !insep || !side || !stack) goto done;
    for (int s = 0; s < ns; s++) nodes[s] = s, owner[s] = 0, lev[s] = -1;
    stack[sp++] = (GdPart){0, ns, ns, 0};
    while (sp) {
        GdPart t = stack[--sp];
        int *nd = nodes + t.start, *tmp = order + t.out_end - t.count; /* tmp: this part's output range, free until written */
        if (t.count <= LEAF) {
            memcpy(tmp, nd, (size_t)t.count * sizeof(int));
            for (int i = 0; i < t.count; i++) owner[nd[i]] = -1;
            continue;
        }
        for (int i = 0; i < t.count; i++) lev[nd[i]] = -1;
        int depth, reached = gd_bfs(nd[0], t.id, qp, qa, owner, lev, q, &depth);
        if (reached < t.count) { /* it fell apart: each component on its own, one after another in the output range */
            int filled = 0, ncomp = 0;
            int *csize = csz; /* the components' sizes */
            memcpy(tmp, q, (size_t)reached * sizeof(int));
            filled = reached, csize[ncomp++] = reached;
            for (int i = 0; i < t.count; i++) {
                int v = nd[i];
                if (lev[v] >= 0) continue;
                int d2, got = gd_bfs(v, t.id, qp, qa, owner, lev, q, &d2);
                memcpy(tmp + filled, q, (size_t)got * sizeof(int));
                filled += got, csize[ncomp++] = got;
            }
            memcpy(nd, tmp, (size_t)t.count * sizeof(int));
            if (sp + ncomp > cap) {
                while (sp + ncomp > cap) cap *= 2;
                GdPart *s2 = realloc(stack, (size_t)cap * sizeof(GdPart));
                if (!s2) goto done;
                stack = s2;
            }
            int off = 0, out0 = t.out_end - t.count;
            for (int c = 0; c < ncomp; c++) {
                int id = next_id++;
                for (int i = off; i < off + csize[c]; i++) owner[nd[i]] = id;
                stack[sp++] = (GdPart){t.start + off, csize[c], out0 + off + csize[c], id};
                off += csize[c];
            }
            continue;
        }
        /* a pseudo-peripheral root (George and Liu): from the last level's vertex of least degree while the depth grows */
        for (int it = 0; it < 8; it++) {
            int best = -1, bd = 0;
            for (int i = reached - 1; i >= 0 && lev[q[i]] == depth; i--) {
                int d = gd_degree(q[i], t.id, qp, qa, owner);
                if (best < 0 || d < bd || (d == bd && q[i] < best)) best = q[i], bd = d;
            }
            for (int i = 0; i < t.count; i++) lev[nd[i]] = -1;
            int d2;
            gd_bfs(best, t.id, qp, qa, owner, lev, q, &d2);
            bool grew = d2 > depth;
            depth = d2;
            if (!grew) break;
        }
        /* the levels' weights, and each level's separator: its vertices with a neighbour in the next level */
        for (int l = 0; l <= depth; l++) W[l] = 0, SW[l] = 0;
        double total = 0;
        for (int i = 0; i < t.count; i++) {
            int v = nd[i];
            insep[v] = 0;
            for (int64_t k = qp[v]; k < qp[v + 1] && !insep[v]; k++) {
                int u = qa[k];
                insep[v] = owner[u] == t.id && lev[u] == lev[v] + 1;
            }
            W[lev[v]] += w[v], total += w[v];
            if (insep[v]) SW[lev[v]] += w[v];
        }
        int cut = -1;
        double best_score = INFINITY, before = W[0];
        for (int l = 1; l < depth; l++) {
            double A = before + W[l] - SW[l], B = total - before - W[l];
            before += W[l];
            if (A <= 0 || B <= 0) continue;
            double score = SW[l] / (4.0 * A * B / (total * total));
            if (score < best_score) best_score = score, cut = l;
        }
        if (cut < 0) { /* no level divides it */
            memcpy(tmp, nd, (size_t)t.count * sizeof(int));
            for (int i = 0; i < t.count; i++) owner[nd[i]] = -1;
            continue;
        }
        int nl = 0, nsep = 0, nr = 0;
        for (int i = 0; i < t.count; i++) {
            int v = nd[i];
            side[v] = lev[v] > cut ? 2 : lev[v] == cut && insep[v] ? 1 : 0;
            if (side[v] == 0) nl++;
            else if (side[v] == 1) nsep++;
            else nr++;
        }
        int wl = 0, wr = nl, wsep = nl + nr;
        for (int i = 0; i < t.count; i++) {
            int v = nd[i];
            if (side[v] == 0) tmp[wl++] = v;
            else if (side[v] == 2) tmp[wr++] = v;
            else tmp[wsep++] = v;
        }
        memcpy(nd, tmp, (size_t)(nl + nr) * sizeof(int)); /* the separator stays at the end of the output range */
        int idl = next_id++, idr = next_id++;
        for (int i = 0; i < nl; i++) owner[nd[i]] = idl;
        for (int i = nl; i < nl + nr; i++) owner[nd[i]] = idr;
        for (int i = nl + nr; i < t.count; i++) owner[tmp[i]] = -1;
        if (sp + 2 > cap) {
            cap *= 2;
            GdPart *s2 = realloc(stack, (size_t)cap * sizeof(GdPart));
            if (!s2) goto done;
            stack = s2;
        }
        stack[sp++] = (GdPart){t.start + nl, nr, t.out_end - nsep, idr};
        stack[sp++] = (GdPart){t.start, nl, t.out_end - nsep - nr, idl};
    }
    /* each supervariable's members, in its place */
    {
        int k = 0;
        for (int i = 0; i < ns; i++)
            for (int m = memp[order[i]]; m < memp[order[i] + 1]; m++) perm[k++] = mem[m];
    }
    ok = true;
done:
    if (!ok) snprintf(err, errlen, "out of memory for the graph ordering (%d unknowns)", n);
    free(ap), free(aj), free(sup), free(qp), free(qa), free(mem), free(memp), free(w), free(nodes), free(owner), free(lev), free(q);
    free(order), free(mark), free(csz), free(W), free(SW), free(insep), free(side), free(key), free(stack);
    return ok;
}
