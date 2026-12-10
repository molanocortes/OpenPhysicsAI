/* spdirect.h - a sparse symmetric positive-definite direct solve, with two backends (docs/lab/kernel.md, "Without
 * Accelerate"):
 *
 *   Accelerate  Apple's Accelerate framework (a system framework of macOS): SparseFactor with a Cholesky factorisation
 *               and METIS-style nested-dissection ordering, in double precision. When Cholesky breaks down on a nearly
 *               semidefinite matrix (rounding makes a pivot non-positive), a supernodal Bunch-Kaufman LDL^T is used
 *               instead. macOS only.
 *   built-in    the engine's supernodal multifrontal Cholesky (src/fem/snchol.h), in a nested-dissection order by the
 *               unknowns' coordinates when the caller gives them (snchol_nd_nodes over the points they sit on), by the
 *               matrix's graph otherwise (snchol_nd_graph). Every system. No pivoting: a pivot that is not positive
 *               is refused with its equation, and so is every indefinite matrix (2026-11-07).
 *
 * spd_backend() says which one spd_factor uses: Accelerate on macOS, unless the environment says
 * OPENPHYSICS_SPARSE=builtin; the built-in one everywhere else. The matrix comes as compressed rows with both triangles
 * present (as finite-element assembly makes it); only its upper triangle by rows (the lower by columns) is read, by
 * both backends. One factorisation serves any number of right-hand sides. */
#pragma once
#include <stdbool.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct SpDirect SpDirect;
typedef enum { SPD_ACCELERATE = 1, SPD_BUILTIN = 2 } SpdBackend;

/* the backend spd_factor uses (above) */
SpdBackend spd_backend(void);
/* a sentence for a run record naming that backend and its ordering */
const char *spd_backend_description(void);

/* n rows; row_ptr[n + 1], col[row_ptr[n]], val[row_ptr[n]] in compressed-row form. NULL with a message on failure
 * (not positive definite, out of memory). */
SpDirect *spd_factor(int n, const int *row_ptr, const int *col, const double *val, char *err, size_t errlen);
/* the same with the coordinates of every unknown (xyz[3 n], the components of one node at the same point), which the
 * built-in backend orders by; NULL is none. Accelerate does not read them. */
SpDirect *spd_factor_xyz(int n, const int *row_ptr, const int *col, const double *val, const double *xyz, char *err, size_t errlen);
/* the same on a given backend (Accelerate refused where it is not built in), for the comparisons of tools/spdirecttest.c */
SpDirect *spd_factor_with(SpdBackend b, int n, const int *row_ptr, const int *col, const double *val, const double *xyz, char *err,
                          size_t errlen);
/* the same for a symmetric indefinite matrix (a pivoted LDL^T straight away): Accelerate only, refused by the built-in
 * backend */
SpDirect *spd_factor_indefinite(int n, const int *row_ptr, const int *col, const double *val, char *err, size_t errlen);
/* solves in place: x holds the right-hand side on entry and the solution on return */
bool spd_solve(SpDirect *s, double *x);
/* bytes held by the factor (for the run record): Accelerate's factorSize_Double, or 8 a double stored for L */
double spd_factor_bytes(const SpDirect *s);
/* what factorised it: the backend, the factorisation and the ordering */
const char *spd_method(const SpDirect *s);
/* nonzeros of L for the built-in backend (snchol_nnz), 0 for Accelerate */
long long spd_factor_nnz(const SpDirect *s);
void spd_free(SpDirect *s);

#ifdef __cplusplus
}
#endif
