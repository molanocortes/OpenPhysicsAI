/* lpbf_solve.h - the linear solves of an LPBF build, with the factorised operator kept between them
 *
 * lpbf_solve_step is solid_solve (src/fem/solid.h) for the models an inherent-strain build makes: hexahedra, one
 * isotropic material and optional full 6x6 matrices (homogenised supports), element stiffness scales, hanging nodes,
 * eigenstrains and nodal forces, no prescribed displacement values and no gravity. It assembles the same system (the same
 * equation numbers, hanging nodes eliminated through their resolved masters, the same nested-dissection ordering) and
 * solves it directly with the supernodal Cholesky of src/fem/snchol.h. The factor is kept while the operator is
 * unchanged (the same elements, materials, scales, constraints and held components), so the Newton iterations of a
 * plastic layer and any repeated solve on one configuration factorise once. Element matrices, eigenstrain loads and
 * the Gauss-point stress recovery are computed once per element shape and material and reused.
 *
 * What it does not take goes to solid_solve unchanged: the iterative solver (SOLID_SOLVER_PCG, SOLID_SOLVER_MG, and
 * SOLID_SOLVER_AUTO on a mesh with hanging nodes or beyond 250 000 equations), prescribed values, gravity, a first
 * guess, tetrahedra, and a factor that would exceed SolidOptions.max_factor_nnz under SOLID_SOLVER_AUTO. The criteria it
 * was accepted against are in docs/contracts/lpbf-build.md section 18. */
#pragma once

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "../fem/solid.h"

typedef struct LpbfSolve LpbfSolve;

typedef struct LpbfSolveStats {
    int solves;          /* linear solves made */
    int factorisations;  /* solves that numbered, assembled, ordered and factorised a new operator */
    int reuses;          /* solves on a kept factor */
    int fallbacks;       /* solves made by solid_solve */
    double setup_s;      /* wall seconds: numbering, assembly, ordering, analysis */
    double factor_s;     /* numeric factorisation */
    double solve_s;      /* right-hand side and triangular solves */
    double recover_s;    /* Gauss-point stresses and the equilibrium check */
    int neq;             /* equations of the last factorisation */
    int64_t factor_nnz;  /* its nonzeros of L */
    double factor_flops; /* its floating-point operations */
    int largest_front;   /* rows of its largest frontal matrix */
} LpbfSolveStats;

LpbfSolve *lpbf_solve_new(void);
void lpbf_solve_free(LpbfSolve *s);
/* The whole mesh the models are parts of (kept by reference, not copied): the equations are then ordered by one nested
 * dissection of the whole mesh, computed once (snchol_nd_nodes) and restricted to each model's nodes, instead of a new
 * ordering for every operator. Models whose coordinates are another array keep solid.c's ordering. */
void lpbf_solve_set_mesh(LpbfSolve *s, int nnodes, int nelems, const double *xyz, const int *conn);
/* As solid_solve(m, L, opt, res, err, errlen). With recover false only res->u (and res->neq) are filled: the stresses,
 * reactions and equilibrium check are skipped. res is freed with solid_result_free. */
bool lpbf_solve_step(LpbfSolve *s, const HexModel *m, const SolidLoads *L, const SolidOptions *opt, SolidResult *res, bool recover,
                     char *err, size_t errlen);
void lpbf_solve_stats(const LpbfSolve *s, LpbfSolveStats *st);
