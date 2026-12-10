/* bctable.h - boundary values that vary along the part: a piecewise-linear table of a coordinate (GOALS.md G22 item 3)
 *
 * A convection coefficient, a convection ambient temperature, a heat flux or a pressure may be given to boundary_apply,
 * instead of one number, as
 *     {"table": {"along": ALONG, "at_mm": [s0, s1, ...], "values": [v0, v1, ...]}, "unit": "W/(m^2*K)"}
 * with s0 < s1 < ... in mm and the values in the stated unit (required: a table always says its unit). ALONG names
 * the coordinate s of a point x, in mm:
 *     {"axis": "x"}                                           s = x (or y, z)
 *     {"direction": [dx, dy, dz] or "+x"..., "origin_mm": [ox, oy, oz]}   s = (x - o) . d / |d|
 *     {"polyline_mm": [[x, y, z], ...]}                       s = the arc length from the first vertex of the point of
 *                                                             the polyline closest to x; before the first vertex and
 *                                                             beyond the last, s continues along the end segments
 * and "frame": "build" (the default: build-frame coordinates) or "body" (the STL's own coordinates scaled to mm, which
 * move with the part when it is placed). The value at x is linear in s between the two table points around s(x).
 *
 * Never extrapolated: a point whose s lies outside [s0, s_last] is refused (within 1e-9 of the table's span of an end
 * counts as that end, which only absorbs rounding). The solvers evaluate a table at every quadrature point of a mesh
 * face, taken at its true position: the closest point of the condition's STL triangles (bcsurface_project), which on a
 * voxel face is up to half a cell diagonal away and on a TET10 face within the chordal error. Kept apart from a face's
 * share of the condition's area, so a correction of that share (branch fix/voxel-face-loads) composes with it. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../core/json.h"
#include "../geom/bvh.h"
#include "project.h"

typedef enum { BCT_AXIS = 0, BCT_DIRECTION, BCT_POLYLINE } BcTableAlong;

enum { BCT_MAX_POINTS = 4096 };

typedef struct BcTable {
    BcTableAlong along;
    bool body_frame;          /* coordinates in the STL's own frame (moves with the part) */
    int axis;                 /* BCT_AXIS: 0, 1, 2 */
    double origin[3], dir[3]; /* BCT_DIRECTION: m and a unit vector */
    int npoly;
    double *poly;             /* BCT_POLYLINE: 3 * npoly vertices (m) */
    double *arc;              /* npoly: arc length at each vertex (m) */
    int n;
    double *at, *v;           /* n positions (m, increasing) and values (SI) */
    int dim;                  /* Dimension of the values */
    char unit[32];            /* the unit the values were given in */
    double R[9], t[3];        /* body frame: x_body = R^T (x_build - t), set by bctable_bind */
} BcTable;

/* spec: {"table": {...}, "unit": "..."}; the values are converted to SI of dimension dim (units.h) */
bool bctable_parse(const JsonValue *spec, int dim, BcTable *t, char *err, size_t errlen);
void bctable_free(BcTable *t);
/* a table in the body frame follows the body's placement; a build-frame table ignores this */
void bctable_bind(BcTable *t, const Body *b);
/* the coordinate s (m) of a build-frame point x (m) */
double bctable_coordinate(const BcTable *t, const double x[3]);
/* the value at a build-frame point; false outside the table's range, with s (m) of the point in *s */
bool bctable_eval(const BcTable *t, const double x[3], double *v, double *s);
/* along, frame, points, range (mm), the value range in the stated unit */
JsonValue *bctable_json(const BcTable *t);

/* Integrals over one triangle (build frame, m) of a value w1 and of its products: out[0] = int w1 dA, out[1] = int w1 w2
 * dA, out[2..4] = int w1 x dA (for moments). w1 is the table t1, or the constant c1 when t1 is NULL; w2 likewise.
 * Exact where the coordinates are linear in x (axis, direction): the triangle is cut at every table point and each piece
 * integrated by a rule exact for quadratics. Along a polyline the triangle is subdivided until every piece lies in one
 * segment's region and one table interval (up to 7 levels; *unresolved_area receives the area of pieces that never
 * did, integrated by the same rule). False when a point of the triangle falls outside a table. */
bool bctable_integrate_triangle(const BcTable *t1, double c1, const BcTable *t2, double c2, const double a[3], const double b[3],
                                const double c[3], double out[5], double *unresolved_area, char *err, size_t errlen);

/* the STL triangles of a selection, for the true position of a mesh face's quadrature point */
typedef struct BcSurface {
    Bvh bvh;
    int *tri;          /* 3 * ntri vertex indices into the body's build_v */
    int ntri;
    const int *body_tri; /* ntri: the body triangle of each (the selection's sorted list) */
    bool ready;
} BcSurface;

bool bcsurface_build(BcSurface *s, const Body *b, const Selection *sel);
void bcsurface_free(BcSurface *s);
/* the closest point q of the surface to x (m); *tri (optional) the body triangle it lies on */
void bcsurface_project(const BcSurface *s, const double x[3], double q[3], int *tri);

/* the s range of the selection's STL vertices along a table, in m */
void bctable_selection_range(const BcTable *t, const Body *b, const Selection *sel, double *smin, double *smax);

/* ---- a condition's tables ---------------------------------------------------------------------------------------- */

/* the Dimension of a condition's table slot: 0 the value (pressure, heat flux, convection coefficient), 1 the ambient */
int bc_table_dimension(BcKind kind, int slot);
/* the tables of a condition parsed and bound to its body; has[k] false where the constant applies */
bool bc_tables_load(const BoundaryCondition *bc, const Body *b, BcTable t[2], bool has[2], char *err, size_t errlen);
void bc_tables_free(BcTable t[2], bool has[2]);

/* the closed-form integrals of a condition over the STL triangles of its selection (build frame, SI): the value w1
 * (pressure, heat flux or convection coefficient) and, for convection, the ambient w2 */
typedef struct BcStlIntegrals {
    double w1;         /* int w1 dA: W/K for convection (int h dA), W for a heat flux, N for a pressure's magnitude */
    double w1w2;       /* int w1 w2 dA: W for convection (int h Ta dA) */
    double force[3];   /* pressure: the resultant -int p n dA (N) */
    double moment[3];  /* pressure: its moment about the build-frame origin, -int p (x cross n) dA (N m) */
    double area;       /* m^2 */
    double unresolved; /* m^2 of polyline pieces integrated without resolving a region boundary */
} BcStlIntegrals;
bool bc_stl_integrals(const BoundaryCondition *bc, const Body *b, const Selection *sel, BcStlIntegrals *r, char *err, size_t errlen);
/* true when a table of the condition is in the build frame, so that placing the part moves the part under the table */
bool bc_table_in_build_frame(const BoundaryCondition *bc);
