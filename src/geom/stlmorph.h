/* stlmorph.h - move the vertices of a triangle surface by a field given at the nodes of a voxel hex mesh
 *
 * The surface (a triangle soup in double precision) and the hex mesh share one reference frame: the mesh's nodes at
 * their nominal positions, every element an axis-aligned box (the voxel mesher's uniform or adaptive elements). A point
 * is located in the element that holds it and a nodal field is interpolated there with the element's own trilinear
 * shape functions, so a field that is trilinear on each element (linear fields included) is reproduced exactly and a
 * smooth field to O(h^2). A point outside every element (a staircase mesh does not hold every vertex of the surface it
 * approximates) takes the value at the nearest point of the nearest element: its trilinear coordinates are clamped to
 * the box, which is the closest-point projection onto that box.
 *
 * Every corner of the soup is located on its own, and the result is a function of the position only, so corners that
 * coincide stay together and a closed surface stays closed.
 *
 * Used by the distortion compensation (src/ctl/lpbf_compensate.c, docs/contracts/lpbf-build.md section 17). Verified in
 * tools/mechtest.c (test_lpbf_compensate_morph): linear, trilinear and quadratic fields against their closed forms,
 * the clamp, the preference on shared faces, the weld and the binary STL round trip. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "mesh.h"

typedef struct MorphGrid {
    int nnodes, nelems;
    double *xyz;            /* 3 * nnodes, the reference positions (copied) */
    int *conn;              /* 8 * nelems (copied) */
    unsigned char *prefer;  /* nelems: 1 for elements that win a tie (a point on a face they share), NULL for none */
    double *box;            /* 6 * nelems: min xyz, max xyz; empty (min > max) for an element not indexed */
    double lo[3], h[3];     /* the voxel grid: origin and the smallest element extent per axis */
    int dim[3];
    int *cell;              /* dim[0] * dim[1] * dim[2]: the element that covers the cell, -1 for none */
} MorphGrid;

typedef struct MorphPoint {
    int elem;               /* -1: nothing found within the search */
    double w[8];            /* trilinear weights of the element's eight nodes (conn order) */
    double dist;            /* m: 0 inside the element, else the distance to it */
} MorphPoint;

/* Index the elements with use[e] != 0 (NULL: all). Elements must be axis-aligned boxes. false when memory runs out or
 * nothing is indexed. */
bool morph_grid_init(MorphGrid *g, int nnodes, int nelems, const double *xyz, const int *conn, const unsigned char *use,
                     const unsigned char *prefer);
void morph_grid_free(MorphGrid *g);
/* Locate p (same frame as the mesh). Inside an indexed element: that element (a preferred one when p lies on a face it
 * shares). Outside: the nearest indexed element within max_shell cells of p (a preferred one on a tie), clamped. false
 * when nothing is found. */
bool morph_locate(const MorphGrid *g, const double p[3], int max_shell, MorphPoint *mp);
/* out[ncomp] = sum_a w_a field[ncomp * node_a + c] */
void morph_eval(const MorphGrid *g, const MorphPoint *mp, const double *field, int ncomp, double *out);

/* ------------------------------------------------------------------------------------------- the surface */

typedef struct StlSoup {
    size_t ntri;
    double *v;              /* 9 * ntri: three corners per triangle */
} StlSoup;

bool stl_soup_from_mesh(const Mesh *m, StlSoup *s);
void stl_soup_free(StlSoup *s);
/* Split every edge longer than max_edge at its midpoint, in passes, until none is: a triangle with one, two or three
 * long edges becomes two, three or four. Whether an edge is split depends on its two end points only, and its midpoint is
 * (a + b) / 2 in either order, so the two triangles that share an edge split it alike and a closed surface stays closed
 * without any adjacency. The surface itself does not move. A vertex morph moves vertices only, so a flat CAD face made of
 * two long triangles cannot bend until it is refined to about the element size. false when more than max_tri triangles
 * would be needed or memory runs out (the soup is then unchanged). */
bool stl_soup_refine(StlSoup *s, double max_edge, size_t max_tri);
/* binary STL, float32 as the format requires, facet normals from the corners (right-hand rule) */
bool stl_soup_write(const char *path, const StlSoup *s, const char *header, char *err, size_t errlen);
/* The distinct corner positions (exact equality): *verts (3 * nv) and corner[3 * ntri] -> vertex. Returns nv, -1 when
 * memory runs out. */
int stl_soup_weld(const StlSoup *s, double **verts, int **corner);

/* the project's placement: b = scale R x + t (R row-major, file axes to build axes, t in metres) and its inverse for a
 * displacement (a vector moves without t) */
void stl_point_to_build(const double R[9], const double t[3], double scale, const double x[3], double b[3]);
void stl_vector_to_file(const double R[9], double scale, const double vb[3], double vf[3]);
