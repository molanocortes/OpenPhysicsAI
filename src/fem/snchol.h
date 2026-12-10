/* snchol.h - supernodal multifrontal sparse Cholesky for symmetric positive definite systems
 *
 * The same factorisation as chol_factor (sparse.h), P A P^T = L L^T with the caller's ordering, computed by supernodes:
 * columns of L that share their structure are factorised together as one dense frontal matrix, with blocked dense
 * kernels: independent subtrees of the elimination tree run on the thread pool, then the large fronts above them with
 * their dense updates split over the threads. The
 * caller's ordering is only postordered (the same fill). Exact to round-off. The order of the floating-point operations
 * on every entry is fixed by the tree and the block size, never by the threads, so the factor and every solution are
 * the same bit for bit on one thread and on many.
 *
 * The analysis (postorder, elimination tree, relaxed supernodes, their row structures, where each entry of A and of each
 * child's update matrix goes in its front) depends only on the pattern of A and is kept: a matrix with the same pattern
 * is factorised again without it, and one factor serves any number of right-hand sides. A pivot that collapses below
 * 1e-13 of its diagonal entry is refused as chol_factor refuses it: an unheld rigid-body motion, not a solution.
 *
 * Verified against chol_factor by mechtest (lpbf-build.md section 18, criterion C1) and, as the direct solver of the
 * static solves (direct.h), by tools/directsolvetest.c (docs/analysis.md, "The direct solver", S1 to S5). */
#pragma once

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "../threads.h"
#include "sparse.h"

typedef struct SnChol SnChol;

/* Analyses the pattern of A (both triangles stored, as finite-element assembly makes it) in the ordering perm
 * (perm[new] = old; NULL is the identity). NULL with a message when memory runs out. */
SnChol *snchol_analyse(const CsrMatrix *A, const int *perm, char *err, size_t errlen);
/* Factorises A, whose pattern must be the analysed one. pool may be NULL (one thread). On a non-positive pivot it
 * fails, with the original equation in *bad_eq (when not NULL) and a message. */
bool snchol_factor(SnChol *F, const CsrMatrix *A, ThreadPool *pool, int *bad_eq, char *err, size_t errlen);
/* The same with chol_factor's progress callback (sparse.h; 2026-11-04). It is called about every 50 ms of the
 * factorisation, at the points where a thread passes from one front to the next or from one panel of a front to the
 * next, by whichever thread of the pool reaches such a point first, one call at a time, with an odd iteration number
 * (never a multiple of ten, as chol_factor's) and the fraction of the floating-point work done. When it returns false,
 * every thread stops at its next such point and the call fails with "cancelled" in err and snchol_cancelled true. The
 * checks never touch the arithmetic: the factor is the same bit for bit with and without a callback. */
bool snchol_factor_progress(SnChol *F, const CsrMatrix *A, ThreadPool *pool, SolveProgressFn progress, void *ctx, int *bad_eq, char *err,
                            size_t errlen);
bool snchol_cancelled(const SnChol *F); /* the last factorisation stopped because its progress callback returned false */
/* the range of the pivots of the last successful factorisation, the squares of the diagonal of L, as chol_factor
 * reports them in SolveStats (0 and 0 before one) */
void snchol_pivot_range(const SnChol *F, double *min_pivot, double *max_pivot);
/* x = A^-1 b with the last factor (x and b may be the same array). */
bool snchol_solve(const SnChol *F, const double *b, double *x);
int64_t snchol_nnz(const SnChol *F);    /* nonzeros of L, the diagonal included (chol_symbolic_nnz's count) */
int64_t snchol_stored(const SnChol *F); /* doubles stored for L, the relaxed supernodes' padding included */
double snchol_flops(const SnChol *F);   /* floating-point operations of one factorisation */
int snchol_supernodes(const SnChol *F);
int snchol_largest_front(const SnChol *F); /* rows of the largest frontal matrix */
void snchol_free(SnChol *F);

/* A nested-dissection order of the nodes of a mesh, for the equations that live on them (three per node, in this order,
 * give a fill-reducing ordering for snchol_analyse). Every part is cut by a plane between two distinct coordinates of
 * its nodes: of the three axes and the five quantiles 0.3 to 0.7 of each, the cut whose separator (the nodes before the
 * plane with a neighbour beyond it) is smallest for its balance, |S| / (4 |A| |B| / n^2). The separator is numbered
 * after both sides. adjp/adj is the node graph (CSR, nnodes + 1); nodes with use[v] == 0 are left out (use NULL takes
 * all). order receives the nodes kept, *count of them. A subset of a mesh keeps the cuts' quality in the order of the
 * whole: restricting the order to the nodes of a part of the mesh is again a nested dissection of that part. */
bool snchol_nd_nodes(int nnodes, const double *xyz, const int64_t *adjp, const int *adj, const unsigned char *use, int *order, int *count,
                     char *err, size_t errlen);

/* A nested-dissection order of the unknowns of a symmetric matrix from its pattern alone, for callers that have no
 * coordinates (2026-11-07, docs/lab/kernel.md "Without Accelerate", S1). rowptr/col: the pattern of the n rows (an
 * entry stored in one triangle only counts for both). Unknowns whose rows have the same pattern, the diagonal included
 * (the components of one node), are kept together and numbered one after another. Every part is cut by one level of a
 * breadth-first level structure from a pseudo-peripheral vertex (George 1973; George and Liu 1981): of its levels, the
 * one whose separator (its vertices with a neighbour in the next level) is smallest for its balance,
 * |S| / (4 |A| |B| / n^2), weighted by unknowns; the separator is numbered after both sides, a part that falls apart is
 * ordered component by component, and a part of at most 64 vertices, or one no level divides, keeps its order.
 * perm[new] = old. false with a message when memory runs out. */
bool snchol_nd_graph(int n, const int64_t *rowptr, const int *col, int *perm, char *err, size_t errlen);
