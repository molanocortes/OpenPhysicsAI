/* cyclic.h - ties of cyclic periodicity between two cut surfaces of a mesh (GOALS.md G22 item 2)
 *
 * A sector of angle phi about an axis (origin o, unit direction a) has two cut surfaces: A, and B, which is A turned
 * by phi (x_B = R(phi) (x_A - o) + o, right-handed about a). Every node of B is turned back onto A, located in the
 * mesh face of A nearest to it (a bilinear quadrilateral for a voxel face, a quadratic six-node triangle for a TET10
 * face, by projection with Gauss-Newton iterations clamped to the face), and tied to that face's nodes with the face's
 * shape functions as weights: u_B = R sum_j N_j u_j for a displacement, T_B = sum_j N_j T_j for a temperature. The
 * meshes of the two cuts need not match: on a voxel mesh the turned-back node lies within a cell of the staircase of
 * A, and the distance (the gap) is reported. A node that lies on the axis turns onto itself: it gets no tie, and a
 * displacement there keeps only its axial component (the caller adds the two sliding normals). */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../fem/cmap.h"

typedef struct CyclicFaces {
    int nfaces;
    int npf;           /* nodes per face: 4 (HEX8) or 6 (TET10: corners, then the mid-edge node after each corner) */
    const int *nodes;  /* npf per face */
} CyclicFaces;

typedef struct CyclicStats {
    int ties, on_axis;
    double gap_max, gap_mean; /* m: from a turned-back node of B to the surface of A */
    double angle;             /* rad, the sector angle used */
} CyclicStats;

/* rotation by angle about unit axis a (row-major) */
void cyclic_rotation(const double a[3], double angle, double R[9]);
/* the signed angle about a that turns point pa to point pb (both measured from o, projected on the plane normal to a) */
double cyclic_angle(const double o[3], const double a[3], const double pa[3], const double pb[3]);

/* Ties for the nodes b_nodes (side B) onto faces A. ties: room for nb entries; *ntie receives the count. axis_nodes
 * receives the nodes of B that lie on the axis (room for nb), *naxis their count. displacement: R in the ties; else
 * the identity (a scalar field). Returns false with err set when a node of B finds no face of A within max_gap. */
bool cyclic_ties(const double *xyz, const CyclicFaces *A, const int *b_nodes, int nb, const double o[3], const double a[3], double angle,
                 bool displacement, double max_gap, CmapTie *ties, int *ntie, int *axis_nodes, int *naxis, CyclicStats *st, char *err,
                 size_t errlen);
