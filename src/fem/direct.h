/* direct.h - the direct solve of a mesh's assembled stiffness matrix (2026-11-04)
 *
 * One call orders the equations, analyses the pattern, applies the memory guard and factorises; the factor then serves
 * any number of right-hand sides. The method is the supernodal multifrontal Cholesky of snchol.h in the plane-cut nested
 * dissection of snchol_nd_nodes, the LPBF build's solver since 2026-10-29 (docs/contracts/lpbf-build.md section 18):
 * the equations of every node in the node order, then the unknowns that belong to no node (the shared unknowns of
 * couplings and ties, cmap.h), numbered last because each couples many nodes. The guard counts the doubles snchol stores
 * for L, the relaxed supernodes' padding included (snchol_stored).
 *
 * The reference (DirectOptions.reference): the path every static solve took before, nested_dissection_order over the
 * nodes, the guard on chol_symbolic_nnz and the up-looking chol_factor of sparse.h, a separate implementation kept so
 * that tools/directsolvetest.c can check the new path against it (docs/analysis.md, "The direct solver", S1 to S5).
 *
 * Used by solid.c (hex8 statics), tet.c (TET4 and TET10 statics, the TET4 coarse level of the two-level preconditioner)
 * and src/mech/ortho.c (ortho_solve). */
#pragma once

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "../threads.h"
#include "snchol.h"
#include "sparse.h"

typedef struct DirectOptions {
    int64_t max_entries;      /* the memory guard: doubles stored for L (the reference: entries of L); 0 for none */
    ThreadPool *pool;         /* NULL: one thread (the reference is always one thread) */
    SolveProgressFn progress; /* chol_factor's callback; snchol may call it from the pool's threads, one call at a time */
    void *ctx;
    bool reference;           /* the previous path, for verification */
} DirectOptions;

typedef struct DirectFactor {
    int n;
    bool is_reference;
    SnChol *sn;     /* the factor of the default path */
    CholFactor ref; /* the reference's */
} DirectFactor;

/* The equation order of a mesh for snchol_analyse: snchol_nd_nodes over the nodes that carry an equation (adjp/adj their
 * graph, CSR over nnodes; node_eq 3 * nnodes equation numbers, -1 for none), each node's equations in the order of
 * node_eq, then neq_nodal .. neq - 1 in their own order. perm[new] = old; false when the node equations do not cover
 * 0 .. neq_nodal - 1. */
bool direct_order(int nnodes, const double *xyz, const int64_t *adjp, const int *adj, const int *node_eq, int neq_nodal, int neq, int *perm,
                  char *err, size_t errlen);

/* Orders, analyses, guards and factorises K (both triangles stored). The node arguments are those of direct_order; the
 * unknowns from neq_nodal to K->n - 1 are numbered last. st (may be NULL) is filled as chol_factor fills it: method,
 * factor_nnz (entries of L), factor_mb (memory of L), min_pivot and max_pivot, cancelled, and seconds (ordering,
 * analysis, guard and factorisation). False with a message: *too_big when the guard refuses the factor (err says how
 * large it would be, nothing was factorised), *bad_eq the original equation of a pivot that collapsed (an unheld body),
 * st->cancelled when the progress callback returned false. On success D holds the factor (direct_free). */
bool direct_factor(DirectFactor *D, const CsrMatrix *K, int nnodes, const double *xyz, const int64_t *adjp, const int *adj, const int *node_eq,
                   int neq_nodal, const DirectOptions *o, SolveStats *st, bool *too_big, int *bad_eq, char *err, size_t errlen);
/* x = K^-1 b (x and b may be the same array) */
bool direct_solve(const DirectFactor *D, const double *b, double *x);
void direct_free(DirectFactor *D);
