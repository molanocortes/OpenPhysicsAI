/* direct.c - the direct solve of a mesh's assembled stiffness matrix (direct.h) */
#include "direct.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

bool direct_order(int nnodes, const double *xyz, const int64_t *adjp, const int *adj, const int *node_eq, int neq_nodal, int neq, int *perm,
                  char *err, size_t errlen) {
    unsigned char *use = malloc((size_t)(nnodes ? nnodes : 1));
    int *order = malloc((size_t)(nnodes ? nnodes : 1) * sizeof(int)), cnt = 0;
    if (!use || !order) {
        free(use), free(order);
        snprintf(err, errlen, "out of memory for the ordering");
        return false;
    }
    for (int v = 0; v < nnodes; v++) use[v] = node_eq[3 * (size_t)v] >= 0 || node_eq[3 * (size_t)v + 1] >= 0 || node_eq[3 * (size_t)v + 2] >= 0;
    bool ok = snchol_nd_nodes(nnodes, xyz, adjp, adj, use, order, &cnt, err, errlen);
    int w = 0;
    bool covered = true;
    for (int i = 0; ok && covered && i < cnt; i++)
        for (int k = 0; k < 3; k++) {
            int q = node_eq[3 * (size_t)order[i] + (size_t)k];
            if (q < 0) continue;
            if (w >= neq_nodal) {
                covered = false;
                break;
            }
            perm[w++] = q;
        }
    if (ok && (!covered || w != neq_nodal)) {
        snprintf(err, errlen, "ordering covers %d of %d equations", w, neq_nodal);
        ok = false;
    }
    for (int q = neq_nodal; ok && q < neq; q++) perm[w++] = q; /* shared unknowns couple many nodes: eliminated last */
    free(use), free(order);
    return ok;
}

bool direct_factor(DirectFactor *D, const CsrMatrix *K, int nnodes, const double *xyz, const int64_t *adjp, const int *adj, const int *node_eq,
                   int neq_nodal, const DirectOptions *o, SolveStats *st, bool *too_big, int *bad_eq, char *err, size_t errlen) {
    double t0 = now_s();
    int n = K->n;
    memset(D, 0, sizeof *D);
    D->n = n, D->is_reference = o->reference;
    *too_big = false;
    if (bad_eq) *bad_eq = -1;
    if (err && errlen) err[0] = 0;
    int *perm = malloc((size_t)(n ? n : 1) * sizeof(int));
    if (!perm) {
        snprintf(err, errlen, "out of memory for the ordering of %d equations", n);
        return false;
    }
    bool ok = false;
    if (o->reference) { /* the path before 2026-11-04, as solid.c, tet.c and ortho.c had it */
        if (!nested_dissection_order(nnodes, xyz, adjp, adj, node_eq, neq_nodal, perm, err, errlen)) goto done;
        for (int q = neq_nodal; q < n; q++) perm[q] = q;
        int64_t fnnz = chol_symbolic_nnz(K, perm, err, errlen);
        if (fnnz < 0 || (o->max_entries > 0 && fnnz > o->max_entries)) {
            *too_big = true;
            snprintf(err, errlen, "direct solver needs %lld factor entries (limit %lld)", (long long)fnnz, (long long)o->max_entries);
            goto done;
        }
        SolveStats cs = {0};
        ok = chol_factor(K, perm, &D->ref, o->progress, o->ctx, st ? st : &cs, bad_eq, err, errlen);
        goto done;
    }
    if (!direct_order(nnodes, xyz, adjp, adj, node_eq, neq_nodal, n, perm, err, errlen)) goto done;
    D->sn = snchol_analyse(K, perm, err, errlen);
    if (!D->sn) { /* out of memory in the analysis: as the reference's symbolic count, too big for this machine */
        *too_big = true;
        goto done;
    }
    int64_t need = snchol_stored(D->sn);
    if (o->max_entries > 0 && need > o->max_entries) {
        *too_big = true;
        snprintf(err, errlen, "direct solver needs %lld stored doubles for its factor (limit %lld)", (long long)need, (long long)o->max_entries);
        goto done;
    }
    ok = snchol_factor_progress(D->sn, K, o->pool, o->progress, o->ctx, bad_eq, err, errlen);
    if (st) {
        snprintf(st->method, sizeof st->method, "supernodal Cholesky (nested dissection)");
        st->factor_nnz = snchol_nnz(D->sn);
        st->factor_mb = (double)snchol_stored(D->sn) * 8.0 / 1048576.0;
        snchol_pivot_range(D->sn, &st->min_pivot, &st->max_pivot);
        if (snchol_cancelled(D->sn)) st->cancelled = true;
    }
done:
    free(perm);
    if (st) st->seconds = now_s() - t0;
    if (!ok) direct_free(D);
    return ok;
}

bool direct_solve(const DirectFactor *D, const double *b, double *x) {
    if (D->is_reference) {
        if (!D->ref.Lp) return false;
        chol_solve(&D->ref, b, x);
        return true;
    }
    return D->sn && snchol_solve(D->sn, b, x);
}

void direct_free(DirectFactor *D) {
    if (D->is_reference) chol_free(&D->ref);
    snchol_free(D->sn);
    D->sn = NULL;
}
