/* shapesens.h - shape sensitivity of linear statics on TET4 and TET10 by the discrete adjoint (docs/analysis.md, "Shape
 * sensitivity")
 *
 * For K(X) u = f(X) with the prescribed components held at zero and an objective J, the derivative dJ/dX with respect
 * to the coordinates X of every node (3 * nnodes, m^-1 times the unit of J):
 *   compliance C = f^T u:              dC/dX = 2 u^T df/dX - u^T dK/dX u            (self-adjoint, no second solve)
 *   J = q(X)^T u (a selection's mean):  dJ/dX = dq/dX^T u + lambda^T (df/dX - dK/dX u), K lambda = q
 *
 * Every term is an analytic derivative of the isoparametric element with the quadrature its forward function uses
 * (tet_stiffness, tet_body_load, the face rule of tet_face_load): moving node a along x_k changes det J by
 * det J dN_a/dx_k and dN_b/dx_m by -dN_b/dx_k dN_a/dx_m. The loads are differentiated from their definitions on the
 * faces (ShapeLoad), never from an assembled load vector. tools/shapesenstest.c checks them against central differences
 * and closed forms (S0 to S5). */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "solid.h"

/* ---- element terms: each adds d(...)/dX_e to g (3n, entry 3a + k = d/dX[a][k]) ---- */

/* d(le^T K_e ue)/dX, K_e = sum_g B^T D B det J w (tet_stiffness), times scale */
void tet_stiffness_shape_grad(int type, const double (*X)[3], const double D[6][6], const double *ue, const double *le, double scale, double *g);
/* d(le^T f_body)/dX for a body force b (N/m^3) (tet_body_load) */
void tet_body_load_shape_grad(int type, const double (*X)[3], const double b[3], const double *le, double *g);
/* d(le^T f)/dX of a uniform traction t (Pa) on local face `face` (tet_face_load); le may be NULL with t = NULL to get the
 * derivative of the face's integrated area instead */
void tet_face_traction_shape_grad(int type, const double (*X)[3], int face, const double t[3], const double *le, double *g);
/* d(le^T f)/dX of a pressure p (Pa) against the face's own outward normal, following it (tet_face_pressure) */
void tet_face_pressure_shape_grad(int type, const double (*X)[3], int face, double p, const double *le, double *g);
/* A pressure p (Pa) as a solve applied it along the unit direction d (the outward normal of the STL triangle behind the
 * face), turning with the face: the traction -p (d + n(x; X) - n(x; X0)) at each point of the face rule, n the face's own
 * unit normal there and X0 the reference coordinates of the element; at X = X0 exactly the traction -p d (tet_face_load
 * with t = -p d). fe as tet_face_load's (3 * nodes, overwritten). */
void tet_face_turned_pressure(int type, const double (*X)[3], const double (*X0)[3], int face, double p, const double d[3], double *fe);
/* d(le^T f)/dX of it at X = X0: the following pressure's derivative plus the change of area of the fixed difference
 * -p (d - n(x; X0)) */
void tet_face_turned_pressure_shape_grad(int type, const double (*X)[3], int face, double p, const double d[3], const double *le, double *g);
/* the integrated area of local face `face` (the face rule of tet_face_load) and its derivative (added to g) */
double tet_face_area_shape_grad(int type, const double (*X)[3], int face, double *g);
/* the flat triangle of the face's three corners: its area, and its derivative added to g (may be NULL) */
double tet_face_flat_area_grad(int type, const double (*X)[3], int face, double *g);

/* ---- a problem: mesh, materials, loads ---- */

typedef enum {
    SHAPE_LOAD_TRACTION = 0, /* value: traction (Pa), held as the face moves */
    SHAPE_LOAD_PRESSURE = 1, /* value[0]: pressure (Pa) against the face's own outward normal, following it; with dir,
                              * applied along dir at the problem's coordinates and turning with the face (ShapeLoad) */
    SHAPE_LOAD_FORCE = 2     /* value: total force (N) spread uniformly over the integrated area of the faces, which moves */
} ShapeLoadKind;

typedef struct ShapeLoad {
    ShapeLoadKind kind;
    double value[3];
    int nfaces;
    const int *elem;            /* element of each face */
    const unsigned char *local; /* its local face 0..3 */
    /* SHAPE_LOAD_PRESSURE only, may be NULL (trailing, so positional initialisers stay valid): 3 per face, the unit
     * direction the pressure acts against at the problem's own coordinates p->m->xyz (X0), the outward normal of the STL
     * triangle behind the face in analysis_run; the traction is then -p (dir + n(X) - n(X0)) (tet_face_turned_pressure),
     * the applied load at X0 turning with the face as it moves */
    const double *dir;
} ShapeLoad;

/* a selection's mean displacement along dir: J = sum_f A_f ubar_f . d / sum_f A_f, A_f the flat corner triangle's area,
 * ubar_f the mean of the corner values (TET4) or of the mid-edge values (TET10), exactly static_region_displacement */
typedef struct ShapeRegion {
    int nfaces;
    const int *elem;
    const unsigned char *local;
    double dir[3]; /* unit */
} ShapeRegion;

typedef struct ShapeProblem {
    const HexModel *m;  /* elem_type TET4 or TET10; mat (E, nu, density), elem_mat, elem_scale and mat_D are read */
    double gravity[3];  /* m/s^2, times each material's density */
    int nloads;
    const ShapeLoad *loads;
} ShapeProblem;

/* the consistent nodal forces of every load and of gravity at the coordinates xyz (3 * nnodes; NULL: the model's, which
 * are the reference X0 of a pressure with dir). The definitions the sensitivity differentiates; f has 3 * nnodes entries
 * and is overwritten. With split (may be NULL) also the three parts: traction and pressure loads (split[0]), forces
 * (split[1]), gravity (split[2]). */
void shape_assemble_loads(const ShapeProblem *p, const double *xyz, double *f, double *split[3]);
/* g += d/dX [lam^T f(X)] at the model's coordinates; false only when out of memory (g is then incomplete) */
bool shape_load_grad(const ShapeProblem *p, const double *lam, double *g);
/* g += d/dX [lam^T K(X) u] times scale */
void shape_stiffness_grad(const ShapeProblem *p, const double *u, const double *lam, double scale, double *g);
/* the region mean at coordinates xyz (NULL: the model's), its weights q = dJ/du (3 * nnodes, overwritten, may be NULL)
 * and the derivative at fixed u added to g (may be NULL) */
double shape_region_mean(const ShapeProblem *p, const ShapeRegion *r, const double *xyz, const double *u, double *q, double *g);

typedef enum { SHAPE_OBJ_COMPLIANCE = 0, SHAPE_OBJ_DISPLACEMENT = 1 } ShapeObjective;

typedef struct ShapeResult {
    double J;           /* compliance f^T u (J) or the region mean (m) */
    double *grad;       /* 3 * nnodes: dJ/dX (J/m or m/m), malloc'd */
    double *lambda;     /* 3 * nnodes: the adjoint (u for compliance), malloc'd */
    /* the dilation identity's closed form (sum grad . (X - X0) of a uniform scaling) and both self-check residuals,
     * relative to the sum of the magnitudes of their parts (docs/analysis.md S3) */
    double dilation_expected, dilation_actual, dilation_error;
    double translation_error;
    double parts[3];    /* lam^T f of the traction and pressure loads, of the forces, of gravity */
    double load_deviation; /* || f(definitions) - f(given) ||_inf / || f(given) ||_inf, f(given) the loads the solve used */
    double seconds_adjoint, seconds_gradient;
    bool adjoint_solved;
    SolveStats adjoint_stats;
} ShapeResult;

/* The gradient of an objective after the primary solve `primary` of (m, L) (L: fixed components with zero values, no
 * initial strain, no constraint set, nodal_force the loads as the solve applied them, gravity as in p). For the
 * displacement objective the adjoint is solved with opt (a second complete solve). Refuses what it does not derive. */
bool shape_sensitivity(const ShapeProblem *p, const SolidLoads *L, const SolidOptions *opt, const SolidResult *primary, ShapeObjective obj,
                       const ShapeRegion *region, ShapeResult *out, char *err, size_t errlen);
void shape_result_free(ShapeResult *r);

/* ---- on the surface ---- */

typedef struct ShapeSurface {
    int nnodes, nfaces;      /* of the mesh, and the boundary faces given */
    /* the density s on each boundary face (J per m of outward normal motion per m^2, the Hadamard form): from each node c
     * of face f the share of the gradient along the normal of f's patch at c (the faces at c within 30 degrees of f's)
     * over the patch's area there, s_f = sum_c g_c . n_P(c) / W(c, f); exact for a uniform density on flat faces */
    double *face_density;    /* nfaces */
    double *density;         /* nnodes: the area-weighted mean of the faces at each boundary node, NAN inside */
    double *normal;          /* 3 * nnodes: unit normal of each boundary node (the mean of its faces' normals there), 0 inside */
    unsigned char *kind;     /* nnodes: 0 inside, 1 on a smooth surface, 2 where faces meet at more than 30 degrees (two of
                              * the node's faces with normals there more than 30 degrees apart, the patches' test) */
    int nsurface, nedge;     /* boundary nodes, and those of kind 2 */
    double integral, gn_sum; /* sum of s_f A_f, and the same sum taken node by node: equal by construction */
    double interior_norm, surface_norm; /* ||g|| at interior nodes and at boundary nodes */
} ShapeSurface;

/* the boundary faces given as (element, local face) pairs */
bool shape_surface_density(const HexModel *m, int nfaces, const int *face_elem, const unsigned char *face_local, const double *g, ShapeSurface *out,
                           char *err, size_t errlen);
void shape_surface_free(ShapeSurface *s);
/* the nodal normals of a set of faces alone (3 * nnodes, 0 off the set), for the derivative of moving that set outward */
void shape_face_set_normals(const HexModel *m, int nfaces, const int *face_elem, const unsigned char *face_local, double *normal);
