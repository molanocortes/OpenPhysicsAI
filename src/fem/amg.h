/* amg.h - smoothed-aggregation algebraic multigrid, a preconditioner for conjugate gradients on symmetric positive
 * definite systems (P. Vanek, J. Mandel and M. Brezina, "Algebraic multigrid by smoothed aggregation for second and
 * fourth order elliptic problems", Computing 56, 179-196, 1996; the standard choices follow PyAMG and ML/MueLu).
 *
 * Setup, level by level, from the matrix and a near-null space that the caller supplies (nothing here knows about
 * meshes or coordinates):
 *   - strength of connection between nodes I and J: ||A_IJ|| >= theta_l sqrt(||A_II|| ||A_JJ||), with ||.|| the
 *     Frobenius norm of the block that couples the equations of node I with those of node J (the absolute value of
 *     the entry when every node carries one equation); theta_l = theta 2^-l on level l, the paper's halving, and an
 *     entry that is exactly zero is never strong;
 *   - standard aggregation in three phases (the paper's, as PyAMG's standard_aggregation): a node whose strong
 *     neighbours are all free becomes a root and takes them; the nodes left join an aggregate of a strong neighbour
 *     from the first phase; what remains forms new aggregates with its free strong neighbours. A node without any
 *     strong coupling (a prescribed temperature kept as an identity row, say) stays out of every aggregate;
 *   - tentative prolongator: per aggregate, a QR factorisation (modified Gram-Schmidt, twice) of the near-null space
 *     restricted to the aggregate's equations. Q gives the rows of the tentative prolongator, R the coarse near-null
 *     space. A column that is numerically dependent within the aggregate (two nodes cannot carry the rotation about the
 *     line through them) is dropped, so a small aggregate keeps fewer coarse unknowns;
 *   - prolongator smoothing: P = (I - omega D^-1 A) P_tent, omega = (4/3) / rho(D^-1 A), with rho from 20 Lanczos steps
 *     on D^-1/2 A D^-1/2;
 *   - Galerkin coarse operator A_c = P^T A P, one aggregate's block of coarse rows at a time, without storing A P,
 *     symmetrised to round-off;
 *   - until the coarse problem has at most coarse_max unknowns (or stops shrinking); the coarsest is factorised by
 *     the sparse Cholesky of sparse.h in a reverse Cuthill-McKee ordering. When coarsening stops early on a level too
 *     large to factorise (couplings too weak to aggregate, as in a capacity-dominated transient step), that level is
 *     smoothed instead (Chebyshev of twice the degree, at least 4), which keeps the cycle symmetric positive definite.
 * Application: one V-cycle from a zero start, with Chebyshev polynomial smoothing of the given degree over
 * [rho/30, 1.1 rho] of D^-1 A before and after the coarse correction. Pre- and post-smoother are the same polynomial in
 * D^-1 A, which is self-adjoint in the energy inner product and contracts in it, so the cycle is a symmetric positive
 * definite operator and conjugate gradients stay valid. Products and smoothing are threaded through the ThreadPool;
 * every entry is computed by one thread in a fixed order, so the result does not depend on the number of threads.
 *
 * Verification: tools/amgtest.c (iteration counts against refinement for heat and elasticity, agreement with the
 * direct solver, timing against block-Jacobi). */
#pragma once

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "../threads.h"
#include "sparse.h"

enum { AMG_MAX_LEVELS = 12 };

/* Strength thresholds on the finest level.
 *   AMG_THETA_ELASTICITY 0.08 (the default when nb >= 3): the value of Vanek, Mandel and Brezina. Measured best on TET10
 *   (amgtest's cantilevers: 22 to 25 iterations from 7776 to 180 000 unknowns; 0.02 coarsened TET10's wide
 *   neighbourhoods too fast, 32 to 38 iterations).
 *   AMG_THETA_HEAT 0.02 (the default when nb < 3): the weakest coupling of the trilinear voxel Laplacian, the corner
 *   (body-diagonal) neighbour, has |a_ij| / sqrt(a_ii a_jj) = 1/32 = 0.031 for every voxel aspect ratio (the edge
 *   neighbours 1/16 on cubes; the face neighbours' entries vanish on cubes). 0.02 keeps that whole 26-node
 *   neighbourhood in a homogeneous material, drops round-off entries and identity rows of prescribed nodes, and drops
 *   couplings across conductivity jumps of more than about 5 (corners) and 20 (edges), so that aggregates do not
 *   straddle a strong jump. 0.08 keeps nothing on a voxel Laplacian (measured: 92 iterations instead of 16 on 272 000
 *   unknowns).
 *   AMG_THETA_HEX8 0.02, what the voxel structural solver passes: the corner node block of the voxel hexahedron's
 *   stiffness has a Frobenius ratio of 0.035 to 0.070 (full integration) and 0.051 to 0.18 (incompatible modes) for
 *   Poisson's ratios 0 to 0.49, so 0.08 drops it for most metals and the aggregates come out irregular: the same
 *   iteration count at twice the coarse-operator size (a 605 000-unknown cantilever block: 14.9 against 6.9 million
 *   entries on level 1, a 797 against 522 MB hierarchy). 0.02 keeps every genuine coupling, as for heat. */
#define AMG_THETA_ELASTICITY 0.08
#define AMG_THETA_HEAT 0.02
#define AMG_THETA_HEX8 0.02

typedef struct AmgOptions {
    /* node of every equation (ids from 0, n entries): the equations of a node are aggregated together and their
     * couplings measured as one block. NULL: every equation is a node of its own (a scalar problem). */
    const int *node_of;
    /* near-null space, n x nb, column-major (column k at B + k n). Heat: the constant (nb 1). Elasticity: the six
     * rigid-body modes, translations then rotations about a point inside the part with lengths divided by the part's
     * size, so that all columns have comparable norms (amg_rigid_modes). B NULL: the constant vector, nb = 1. */
    int nb;
    const double *B;
    double theta;   /* strength threshold on the finest level; 0: AMG_THETA_ELASTICITY when nb >= 3, else
                     * AMG_THETA_HEAT; negative: every nonzero coupling is strong */
    int degree;     /* Chebyshev degree of each smoothing (default 2) */
    int coarse_max; /* coarsest level at most this many unknowns (default 1000) */
    int max_levels; /* default and limit AMG_MAX_LEVELS */
    ThreadPool *pool;
    /* n entries or NULL: nonzero for an equation coupled to a great many others, such as the shared unknown of a
     * constraint map's coupled face (cmap.h), whose row and column span the whole face. Such an equation forms an
     * aggregate of its own at every level, and the prolongator is not smoothed across its couplings (a filtered
     * matrix in the smoothing step), so its row stays one dense row on each coarse level instead of coupling every
     * aggregate it touches to every other. Trailing on purpose (designated initialisers elsewhere stay valid). */
    const unsigned char *dense;
} AmgOptions;

typedef struct AmgStats {
    int levels;
    int n[AMG_MAX_LEVELS];        /* unknowns per level */
    int nodes[AMG_MAX_LEVELS];    /* nodes per level (the aggregates of the level above) */
    int64_t nnz[AMG_MAX_LEVELS];  /* matrix entries per level */
    int isolated[AMG_MAX_LEVELS]; /* nodes left out of every aggregate (no strong coupling) */
    double theta[AMG_MAX_LEVELS];
    double rho[AMG_MAX_LEVELS];   /* estimated spectral radius of D^-1 A */
    double operator_complexity;   /* sum of the levels' matrix entries over the finest's */
    double grid_complexity;       /* sum of the levels' unknowns over the finest's */
    double setup_seconds;
    double memory_mb;             /* everything the hierarchy owns (the finest matrix is the caller's) */
    int64_t coarse_factor_nnz;
    bool coarse_smoothed;         /* the coarsest level is smoothed, not factorised (see above) */
    /* where the setup time went: strength and aggregation, tentative prolongator, spectral radius, smoothed prolongator
     * and its transpose, Galerkin products, the coarsest level's factorisation */
    double seconds_strength, seconds_tentative, seconds_rho, seconds_prolongator, seconds_galerkin, seconds_coarse;
} AmgStats;

typedef struct Amg Amg;

/* builds the hierarchy for A, which must stay alive and unchanged while the hierarchy is used; NULL with a message
 * when A is not positive definite or memory runs out */
Amg *amg_setup(const CsrMatrix *A, const AmgOptions *opt, char *err, size_t errlen);
const AmgStats *amg_stats(const Amg *h);
/* z = M^-1 r: one V-cycle from a zero start (r and z distinct, n each) */
void amg_vcycle(Amg *h, const double *r, double *z);
void amg_free(Amg *h);
/* a caller's helper for elasticity: the six rigid-body modes (column-major, neq x 6) of the equations eq[3 * node + k]
 * (-1: no equation) of nnodes nodes at xyz, rotations about the centre of the nodes' bounding box with lengths divided
 * by its largest side; NULL when out of memory */
double *amg_rigid_modes(int neq, int nnodes, const double *xyz, const int *eq);
/* a caller's helper: one block per node (the node's equations) from eq[3 * node + k]; returns the number of blocks */
int amg_node_blocks(int neq, int nnodes, const int *eq, int *node_of);
