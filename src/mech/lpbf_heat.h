/* lpbf_heat.h - two process checks of the inherent-strain LPBF build that the strain step alone cannot give
 *
 * 1. The overheating indicator. A steady heat-conduction solve on the part as it stands after a layer: a uniform heat
 *    flux into the new layer's top faces, the build plate held at a fixed temperature, every other face adiabatic
 *    (powder conducts about a hundredth of the solid and is left out). The problem is linear with a uniform
 *    conductivity, so the temperature rise scales with q / k and the ratio of any two temperatures does not depend on
 *    either: the solve runs with k = 1 W/(m K) and q = 1 W/m^2, and the temperature it returns in kelvin is then the
 *    conduction length k T / q in metres, the distance heat would travel through a straight bar of the same resistance.
 *    A layer whose top has a long conduction length somewhere (a thin overhang over powder, a tip far from the plate)
 *    accumulates heat there. It is an indicator, not a thermal history: no laser path, no time, no capacity.
 *    Verification: a bar of length L heated on its top gives k T / q = L exactly, a bar of 2 L gives 2 L
 *    (docs/contracts/lpbf-build.md section 16).
 *
 * 2. Stress relief. A heat treatment between the build and the cut caps every Gauss-point stress of the active part at
 *    a von Mises yield stress (perfectly plastic radial return, the hydrostatic part kept) and re-equilibrates the part
 *    on the plate with the build's own modified Newton loop, then restores the build's plasticity settings. The cap is
 *    the yield stress at the treatment temperature; when the modulus at that temperature is also given, the cap in
 *    room-temperature stress is sigma_y(T) E / E(T), because uniform heating keeps the elastic strain and so scales
 *    the stress by E(T) / E, and cooling scales it back. Homogenised supports with a stiffness fraction relax at that
 *    fraction of the cap; typed supports (their own orthotropic matrix) are elastic and do not relax. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "lpbf.h"

typedef struct LpbfHeat LpbfHeat;

/* cond: 3 * nelems conductivity fractions of the solid along x, y, z (1 1 1 for the part); NULL means 1 everywhere.
 * fixed: nnodes, 1 for a node of the build plate (held at 0). The element set is fixed here; activity changes per call. */
LpbfHeat *lpbf_heat_new(int nnodes, int nelems, const double *xyz, const int *conn, const double *cond, const unsigned char *fixed,
                        char *err, size_t errlen);
void lpbf_heat_free(LpbfHeat *h);
/* The local hex8 face (0..5, src/fem/hex8.h HEX8_FACE_NODES) of element e whose outward normal points most nearly
 * along +z (dir > 0) or -z (dir < 0), read off the node coordinates so that any corner order works. */
int lpbf_hex_face(const double *xyz, const int *conn, int e, int dir);
/* One steady solve: the active elements, a flux of 1 W/m^2 into each listed face (element, local face), conductivity
 * 1 W/(m K) times the fractions, the plate at 0 K. face_T (n, may be NULL) receives each heated face's mean nodal
 * temperature and face_area (n, may be NULL) its area in m^2. The temperatures equal conduction lengths in metres. */
bool lpbf_heat_solve(LpbfHeat *h, const unsigned char *active, int n, const int *elem, const unsigned char *face, double *face_T,
                     double *face_area, char *err, size_t errlen);
const double *lpbf_heat_T(const LpbfHeat *h); /* nnodes, of the last solve */

typedef struct LpbfReliefStats {
    double cap;                        /* Pa: the von Mises cap applied in room-temperature stress */
    double peak_vm_before, peak_vm_after; /* Pa: largest Gauss-point von Mises over the counted elements */
    double peak_relaxation_strain;     /* the largest equivalent plastic strain the treatment added (element mean) */
    double relaxed_volume_fraction;    /* of the counted elements' volume that flowed */
    double max_du;                     /* m: the largest displacement change over the counted elements' nodes */
    int newton_iterations;
    double equilibrium_error;
} LpbfReliefStats;

/* the cap in room-temperature stress: sigma_y(T), times E / E(T) when E(T) > 0 is given */
double lpbf_relief_cap(double yield_at_T, double E, double E_at_T);
/* Stress relief on the model as it stands (mesh: the model's own mesh): cap at `cap`, re-equilibrate, then restore
 * the build's plasticity (build_yield <= 0: elastic). count (nelems, NULL: every active element) selects the elements the statistics cover. */
bool lpbf_stress_relief(LpbfModel *m, const LpbfMesh *mesh, double cap, double build_yield, double build_hardening, int build_max_newton,
                        double build_tol, int max_newton, double tol, const unsigned char *count, LpbfReliefStats *st,
                        char *err, size_t errlen);
