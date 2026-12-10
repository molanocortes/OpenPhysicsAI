/* cmap.h - linear constraint map: every nodal unknown as a short combination of the solver's unknowns
 *
 * A field with ncomp components per node (3: displacement, 1: temperature) is written component by component as
 *     u[ncomp n + c] = sum_k w_k x[q_k] + g[ncomp n + c]
 * where x are the unknowns the linear system keeps (its equations). An element matrix Ke and an element load fe enter
 * the reduced system as T^T Ke T and T^T (fe - Ke g): a symmetric positive definite matrix stays symmetric positive
 * definite, so sparse Cholesky and conjugate gradients apply unchanged. After the solve u = T x + g, and the force a
 * constraint carries at a node is the nodal residual of the unreduced system there.
 *
 * The map is built from
 *   prescribed components (fixed, fixed_value)  a component with no unknown, only the constant
 *   sliding (CmapSlide, ncomp 3)                 u . n = 0 at a node: the node keeps the unknowns along the tangent
 *                                                directions of a rotated frame (a symmetry plane at any angle, a
 *                                                frictionless support on a curved surface)
 *   coupling (CmapCouple, ncomp 3)               u . d = w at every node of a group, w one unknown shared by the
 *                                                group; a resultant force along d acts on w (zero: a free end, the
 *                                                generalized plane strain of a long body); the other directions stay
 *                                                free
 *   ties (CmapTie)                               u_s = R sum_j w_j u_j: the tied node keeps no unknown. R is the
 *                                                identity for a scalar field or a hanging node of an adaptive mesh,
 *                                                a rotation for cyclic periodicity
 * A node may carry several prescribed, sliding and coupled directions. They are orthonormalised in that order (Gram-
 * Schmidt) and the node keeps unknowns along the directions that remain. A direction that repeats an earlier one is
 * dropped when the values agree and refused when they do not. A tied node's own conditions are checked against what its
 * tie implies and refused when they disagree (hold the master instead). Ties may chain (a master tied in turn); a
 * cycle, or a chain deeper than CMAP_MAX_DEPTH, is refused.
 *
 * Equation numbering: the unknowns of a node are consecutive, numbered node by node; the shared unknowns of the
 * couplings come after all nodal ones, so that orderings over nodes (nested dissection) and nodal blocks (block-Jacobi)
 * still apply, with the shared unknowns eliminated last. A node whose components are each either prescribed or one
 * unknown of weight 1 is "plain": everything the solvers did before this map applies to it unchanged. */
#pragma once

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "sparse.h"

enum { CMAP_TIE_MAX = 10, CMAP_MAX_TERMS = 96, CMAP_MAX_DEPTH = 8 };

typedef struct CmapSlide {
    int node;
    double n[3]; /* the constrained direction (normalised by the map) */
} CmapSlide;

typedef struct CmapCouple {
    int nnodes;
    const int *nodes;
    double d[3];  /* the shared direction (normalised by the map) */
    double force; /* N: resultant applied along d to the shared unknown */
} CmapCouple;

typedef struct CmapTie {
    int node;    /* the tied (slave) node */
    int nmaster; /* 1 .. CMAP_TIE_MAX */
    int master[CMAP_TIE_MAX];
    double w[CMAP_TIE_MAX];
    double R[9]; /* row-major; ignored for ncomp 1. All zero is taken as the identity */
    /* 1: a tie inside the mesh (a hanging node of an adaptive mesh): its force is folded onto its masters and is no
     * reaction; 0: a tie that stands for a boundary (cyclic periodicity): its force is reported at both sides */
    unsigned char internal;
    /* optional: the exact point the tied node stands for (its cyclic image on side A, which the interpolation from the
     * masters reproduces only up to the gap between non-matching meshes); the rigid-body check uses it, so that a gap
     * does not make a free rotation look held */
    unsigned char has_image;
    double image[3];
} CmapTie;

typedef struct CmapSet {
    int nslide;
    const CmapSlide *slide;
    int ncouple;
    const CmapCouple *couple;
    int ntie;
    const CmapTie *tie;
} CmapSet;

typedef struct Cmap {
    int nnodes, ncomp;
    int neq;        /* all unknowns */
    int neq_nodal;  /* unknowns that belong to a node: 0 .. neq_nodal - 1 */
    int64_t *rstart; /* ncomp * nnodes + 1 */
    int *rq;         /* equation of each term */
    double *rw;      /* weight of each term */
    double *g;       /* ncomp * nnodes: the constant part */
    int *eq_node;    /* neq: the node an unknown belongs to, -1 for a shared unknown */
    int *plain_eq;   /* ncomp * nnodes: the unknown when the node is plain and the component free, else -1 */
    unsigned char *node_plain; /* nnodes */
    int ncouple;
    int *couple_eq;       /* ncouple: the shared unknown of each coupling */
    double *couple_force; /* ncouple */
    int maxterms;         /* longest row */
    int ntied, nframed;   /* tied nodes; nodes in a rotated frame or with a shared unknown */
    int ntie_order;
    int *tie_order;       /* tied nodes in the order they were resolved: every master before the nodes tied to it */
} Cmap;

/* used: nnodes, 1 for nodes of an element (NULL: all); fixed: ncomp * nnodes (NULL: none); fixed_value: NULL = 0;
 * set: NULL for none. On failure err names the node and the conditions that disagree. */
bool cmap_build(Cmap *c, int nnodes, int ncomp, const unsigned char *used, const unsigned char *fixed, const double *fixed_value,
                const CmapSet *set, char *err, size_t errlen);
void cmap_free(Cmap *c);
bool cmap_is_plain(const Cmap *c); /* every node plain: the solvers' original paths apply */

/* the terms of one nodal component */
static inline int cmap_row(const Cmap *c, int node, int comp, const int **q, const double **w) {
    int64_t i = (int64_t)c->ncomp * node + comp, a = c->rstart[i];
    *q = c->rq + a;
    *w = c->rw + a;
    return (int)(c->rstart[i + 1] - a);
}

/* The six rigid-body motions on the map's unknowns, for a multigrid's near-null space (amg.h): column-major, neq x 6,
 * translations then rotations about the centre of the used nodes, lengths scaled by their extent. Each unknown takes
 * the least-squares value over the rows it appears in (T^+ B): its own component on a plain node, the frame vector's
 * share on a node in a rotated frame, the mean along d over a coupled group. ncomp 3 only. A new array the caller
 * frees. */
double *cmap_rigid_modes(const Cmap *c, const double *xyz);

/* the unknowns that belong to each node, ncomp per node padded with -1 (a free component of a plain node, or the
 * tangential unknowns of a node in a rotated frame); a new array the caller frees */
int *cmap_node_eqs(const Cmap *c);
/* nodal blocks for block-Jacobi: the unknowns of a node form one block, every shared unknown its own */
void cmap_blocks(const Cmap *c, int *block_of);
/* Reactions from the nodal residual r = f_int - f_ext (ncomp * nnodes, overwritten): the residual of an internal tie
 * is folded onto its masters; reported[i] becomes 1 for every component that a condition acts on (prescribed, in a
 * rotated frame, coupled, tied by a boundary tie or master of one), where r[i] is the force the condition exerts.
 * rr (neq) receives T^T r, which vanishes at a solution: the equilibrium residual. set: the conditions the map was
 * built from (for the ties). */
void cmap_reactions(const Cmap *c, const CmapSet *set, const unsigned char *fixed, double *r, unsigned char *reported, double *rr);

/* u = T x + g over all nodes (ncomp * nnodes values) */
void cmap_expand(const Cmap *c, const double *x, double *u);
/* fr += T^T f for a nodal vector f (ncomp * nnodes): loads given at nodes, or residuals folded onto the unknowns */
void cmap_reduce(const Cmap *c, const double *f, double *fr);

/* Pattern of the reduced matrix for elements of npe nodes (conn: npe per element): each element couples every unknown
 * that the terms of its nodes reach. */
bool cmap_pattern(const Cmap *c, CsrMatrix *K, int nelem, int npe, const int *conn, char *err, size_t errlen);
/* true when an element has a node that is not plain */
bool cmap_elem_general(const Cmap *c, int npe, const int *nodes);
/* K += T_e^T Ke T_e, f += T_e^T (fe - Ke g_e) for one element (ncomp * npe unknowns, Ke row-major, fe may be NULL).
 * Not thread-safe for elements that share an unknown: callers colour by cmap_elem_keys. */
void cmap_assemble(const Cmap *c, CsrMatrix *K, double *f, int npe, const int *nodes, const double *Ke, const double *fe);
/* Colouring keys of an element: its own nodes, the node of each nodal unknown its terms reach, and nnodes + k for shared
 * unknown k. Elements with no key in common may be assembled at the same time. Returns the count (at most cap). */
int cmap_elem_keys(const Cmap *c, int npe, const int *nodes, int *keys, int cap);

/* For the rigid-body check of one region (region_of_node[n] == region): adds to the 6x6 Gram matrix G the squared
 * violation that the six rigid motions (translations x y z, rotations about x y z through cen, lengths scaled by L)
 * cause in the sliding, coupled and tied conditions of the set; prescribed components are counted by the caller. A
 * motion of zero violation is not prevented by them. */
void cmap_rigid_gram(const CmapSet *set, const unsigned char *fixed, const double *xyz, int nnodes, const int *region_of_node, int region,
                     const double cen[3], double L, double G[36]);
