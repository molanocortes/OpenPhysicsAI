/* sdf.h - implicit (signed-distance) solid modelling and a watertight surface mesh for printing (GOALS.md G19 step 6).
 *
 * A solid is a tree of nodes: primitives (a closed profile revolved about the x axis, a tube swept along a polyline
 * with a varying radius, a cylinder, a box, a sphere, a gyroid sheet inside a bound) combined by union, difference and
 * intersection (exact min/max, or a smooth union of radius k). Negative inside. Evaluation is accelerated by buckets:
 * the revolved profile's edges by bands and cells of the (x, r) half-plane, the tubes' segments by a 3D grid; far from
 * a tube the value returned is a lower bound of its distance, which is all the mesher's block test needs.
 *
 * Meshing: the bounding box sampled at spacing h in blocks of 16 cells; a block whose centre is farther from the
 * surface than its half-diagonal (times a safety factor for the approximate primitives) is skipped; in the others
 * each cube is split into six tetrahedra around its main diagonal (Freudenthal's subdivision, the same in every cube,
 * so neighbouring cubes share their faces' triangulations) and the zero level is triangulated per tetrahedron
 * (marching tetrahedra: no ambiguous cases, so the surface is watertight and manifold). Vertices lie on the grid's
 * edges by linear interpolation of the distance and are shared through a hash of the edge. Triangles face outward.
 *
 * Units: the modelling space is metres; the STL is written in millimetres (the slicers' convention). */
#pragma once

#include <stdbool.h>
#include <stddef.h>

typedef struct SdfNode SdfNode;

/* primitives (coordinates in m) */
SdfNode *sdf_revolve(const double *xr, int n);  /* closed polygon in (x, r >= 0), any orientation, about the x axis */
SdfNode *sdf_tube(const double *p, const double *radius, int n); /* polyline of n points (xyz), radius at each */
/* a channel swept along a polyline with a non-circular section: at each point a width (across), a height (along the
 * section's "up", given per point as a vector and made normal to the path) and a kind: a rectangle; a diamond (its
 * diagonals the width and height, self-supporting when up is the build direction); a teardrop (a circle of diameter
 * width topped by a 90 degree roof, the height counted from the bottom of the circle to the tip). The distance is the
 * section's 2D distance in the plane normal to the nearest segment: exact for straight runs, close where the path
 * bends slowly against the section's size. Ends are flat at the first and last points. */
typedef enum { SDF_RECT = 0, SDF_DIAMOND, SDF_TEARDROP } SdfSection;
SdfNode *sdf_channel(const double *p, const double *up, const double *width, const double *height, int n, SdfSection kind);
SdfNode *sdf_cylinder(const double a[3], const double b[3], double radius); /* from a to b, flat ends */
SdfNode *sdf_box(const double lo[3], const double hi[3]);
SdfNode *sdf_prism(const double *xz, int n, double y0, double y1); /* closed polygon in (x, z) extruded from y0 to y1 */
SdfNode *sdf_halfspace(const double n[3], double offset); /* the points with n . p <= offset: intersect, never mesh alone */
SdfNode *sdf_sphere(const double c[3], double radius);
SdfNode *sdf_gyroid(double cell, double thickness, SdfNode *bound); /* sheet gyroid of period cell, wall thickness, inside bound */
/* combinations; the operands become owned by the result */
SdfNode *sdf_union(SdfNode *a, SdfNode *b);
SdfNode *sdf_diff(SdfNode *a, SdfNode *b);       /* a minus b */
SdfNode *sdf_inter(SdfNode *a, SdfNode *b);
SdfNode *sdf_smooth_union(SdfNode *a, SdfNode *b, double k);
void sdf_free(SdfNode *n);
/* the field; operands whose boxes lie farther than the value already known are skipped, the result unchanged */
double sdf_eval(const SdfNode *n, double x, double y, double z);
/* the same with every node computed: the reference sdf_eval is checked against (tools/sdftest.c) */
double sdf_eval_all(const SdfNode *n, double x, double y, double z);
/* the bounding box of the solid (lo, hi), from its primitives */
void sdf_bounds(const SdfNode *n, double lo[3], double hi[3]);

typedef struct SdfMesh {
    size_t nv, nt;
    float *v;      /* 3 nv, m */
    unsigned *t;   /* 3 nt, counter-clockwise seen from outside */
    unsigned short *tag; /* nt surface tags (sdf_mesh_tags), NULL until computed */
} SdfMesh;

/* Surface tags (GOALS.md G22 item 3): a primitive carries a tag id (1..65535, 0 none), a revolved profile one per edge
 * (edge i joins points i and i + 1); sdf_eval_tag returns the value and the tag of the leaf that decides it, and
 * sdf_mesh_tags gives each triangle the tag at its centroid. sdf_write_stl writes them in the attribute field. */
void sdf_set_tag(SdfNode *n, int tag);
bool sdf_set_edge_tags(SdfNode *n, const int *tags);
double sdf_eval_tag(const SdfNode *n, double x, double y, double z, int *tag);
bool sdf_mesh_tags(const SdfNode *n, SdfMesh *m);

/* mesh the zero level inside [lo, hi] at spacing h (m); threads <= 0: all performance cores */
bool sdf_mesh(const SdfNode *n, const double lo[3], const double hi[3], double h, SdfMesh *out, char *err, size_t errlen);
void sdf_mesh_free(SdfMesh *m);
/* edges used by other than exactly two triangles with opposite orientations (0 for a closed manifold), the number of
 * connected shells, the enclosed volume (m^3, by the divergence theorem) */
void sdf_mesh_check(const SdfMesh *m, size_t *bad_edges, int *shells, double *volume);
/* the connected shells: signed volume (negative for the boundary of a void inside the solid), mean vertex position,
 * triangles; the largest by magnitude first, at most max written; returns the number of shells */
typedef struct SdfShell {
    double volume, centre[3];
    size_t triangles;
} SdfShell;
int sdf_mesh_shells(const SdfMesh *m, SdfShell *out, int max);
/* binary STL in millimetres */
bool sdf_write_stl(const SdfMesh *m, const char *path, const char *header, char *err, size_t errlen);
