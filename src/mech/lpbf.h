/* lpbf.h - inherent-strain build of a laser powder-bed part on a voxel hex mesh
 *
 * The part distorts because every layer solidifies stress-free on an already deformed, already stressed body and only
 * then contracts. This module steps that history on the shared solid solver: elements are activated (stress-free in the
 * configuration they are born into), the activated layer receives an orthotropic eigenstrain, and the whole active part
 * re-equilibrates. Removing elements (the cut) releases the internal forces they carried onto the rest.
 *
 * Every step solves for an increment du with the accumulated displacement u += du and the accumulated stress
 * sigma_e += D (B du - eps0_e), so an element activated in step k carries no stress from before k: its reference
 * configuration is the deformed configuration at its birth. That is the whole method (docs/contracts/lpbf-build.md).
 *
 * Default mechanics is elastic; optional J2 plasticity is rate independent and isothermal. Not modelled here:
 * temperature, powder conduction or melt flow, thermal laser tracks, or contact after the cut. Supports may carry
 * stated isotropic fractions or homogenised anisotropic matrices. The eigenstrain is a calibrated input, not a material
 * property. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../fem/hex8.h"
#include "../fem/solid.h"
#include "lpbf_solve.h"

typedef struct LpbfMesh {
    int nnodes, nelems;
    const double *xyz; /* 3 * nnodes, m; z is the build direction and the plate is at the lowest node plane */
    const int *conn;   /* 8 * nelems, hex8 */
} LpbfMesh;

typedef struct LpbfModel LpbfModel;

/* fixed_dof: 3 * nnodes, 1 for a held component. The build plate sets all three components of every node at z = 0;
 * a verification case can hold single components to remove rigid-body motion without restraining the strain. */
LpbfModel *lpbf_new(const LpbfMesh *mesh, double E, double nu, const unsigned char *fixed_dof, Hex8Formulation form, SolidSolver solver, double pcg_tol,
                    char *err, size_t errlen);
void lpbf_free(LpbfModel *m);

/* activates elements stress-free: they take the current (deformed) configuration as their reference */
void lpbf_activate(LpbfModel *m, const int *elems, int n);
/* one equilibrium step: the listed active elements receive the eigenstrain eps (xx, yy, zz), everything active
 * re-equilibrates. elems may be NULL with n = 0 to re-equilibrate without new strain. */
/* Give the model a yield stress and the plasticity is on: J2 (von Mises) with isotropic linear hardening, radial
 * return at the eight Gauss points, the equivalent plastic strain carried between layers and through the cut. Without
 * this call, or with sigma_y <= 0, every step takes the same single linear solve it always did. `hardening` is the
 * linear hardening modulus H (Pa); 0 is elastic-perfectly-plastic. See docs/contracts/lpbf-build.md section 9. */
void lpbf_set_plasticity(LpbfModel *m, double sigma_y, double hardening, int max_newton, double newton_tol);
bool lpbf_is_plastic(const LpbfModel *m);
/* A stiffness fraction per element (nelems; copied), for homogenised material such as lattice supports: the element's
 * D, and therefore the force its eigenstrain exerts, its stress, and with plasticity its yield stress and hardening,
 * are all scaled by it. NULL, or never called, means 1 everywhere and the build is unchanged. */
bool lpbf_set_scale(LpbfModel *m, const double *scale);
/* Replace the held components (3 * nnodes). Used when the part leaves the plate: the next step holds only what the
 * new mask holds. Holding a component constrains its increment from now on; what it moved before stays. */
void lpbf_set_fixed(LpbfModel *m, const unsigned char *fixed_dof);
/* The hanging nodes of an adaptive mesh (copied). Entry i ties node[i] to its nmaster[i] masters; it applies from the
 * step in which its owner element is active, to the increments from then on (a layer is activated on the deformed part,
 * so the constraint cannot and need not hold for what the node moved before). */
bool lpbf_set_hanging(LpbfModel *m, int n, const int *node, const int *nmaster, const int *master, const double *weight,
                      const int *owner);
/* the equivalent plastic strain per element (Gauss-point mean) and the largest of it; nelems, zero when elastic */
void lpbf_plastic_strain(const LpbfModel *m, double *alpha);
double lpbf_peak_plastic_strain(const LpbfModel *m);
int lpbf_newton_iterations(const LpbfModel *m);   /* total over the build */
double lpbf_last_newton_residual(const LpbfModel *m);

bool lpbf_strain(LpbfModel *m, const int *elems, int n, const double eps[3], char *err, size_t errlen);
/* The scan strategy (docs/contracts/lpbf-build.md section 21). Strain components here are TENSOR components
 * [xx, yy, zz, xy, yz, zx] (eps_xy = gamma_xy / 2); the solver's eigenstrain takes engineering shear, and lpbf_strain6
 * doubles the three shears when it fills it. lpbf_strain is lpbf_strain6 with zero shear. Angles are degrees about +z,
 * from machine +X toward machine +Y (counterclockwise seen from above). */
bool lpbf_strain6(LpbfModel *m, const int *elems, int n, const double eps[6], char *err, size_t errlen);
/* the same step with a tensor per listed element: eps + 6 i is the tensor of elems[i] */
bool lpbf_strain6_each(LpbfModel *m, const int *elems, int n, const double *eps, char *err, size_t errlen);
#define LPBF_SCAN_MAX_ANGLES 64
/* section 21 (d), (e): the thinnest printed layer an operation takes (m; thinner is refused as a slip of the unit) and the
 * most printed layers a part may be tall, so that the lump's memory and work stay bounded and every count fits an int */
#define LPBF_SCAN_MIN_PRINTED_LAYER 1e-6
#define LPBF_SCAN_MAX_PRINTED_LAYERS 1000000L
typedef struct LpbfScan {
    double start_deg, rotation_deg;          /* theta_j = start + j rotation, when nangles is 0 */
    int nangles;                             /* > 0: theta_j = angles_deg[j mod nangles] */
    double angles_deg[LPBF_SCAN_MAX_ANGLES];
    double printed_layer;                    /* m: the machine's layer thickness */
} LpbfScan;
/* sine and cosine of an angle in degrees, after an exact reduction of the angle: multiples of 90 give exactly 0 and +-1 */
void lpbf_sincosd(double deg, double *s, double *c);
/* out = R e R^T, R the rotation by deg about +z (a symmetric tensor, tensor shear; out may alias e) */
void lpbf_rotate_z(const double e[6], double deg, double out[6]);
/* the machine angle of the scan vectors of printed layer j (0: the first layer on the plate), in [0, 360) */
double lpbf_scan_angle(const LpbfScan *sc, long j);
/* the mean over n printed layers, of hatch angles theta_deg[0..n-1], of R(theta - phi) diag(e_par, e_perp, e_zz)
 * R(theta - phi)^T, summed with compensation: the tensor that a simulation layer lumping them gives a part whose model x
 * axis lies at the machine angle phi_deg (section 21, item 5) */
void lpbf_scan_mean(double e_par, double e_perp, double e_zz, const double *theta_deg, int n, double phi_deg, double out[6]);
/* removes elements (the cut): their internal forces are released onto the rest, which re-equilibrates. On an adaptive
 * mesh the hanging-node constraints of the removed coarse elements leave with them and release the forces they carried as
 * well (docs/contracts/lpbf-build.md section 14) */
bool lpbf_remove(LpbfModel *m, const int *elems, int n, char *err, size_t errlen);
/* the nodal forces (3 * nnodes, N, added into f) that removing the listed active elements would release onto the rest,
 * exactly what lpbf_remove releases: the elements' internal forces from their stress and, on an adaptive mesh, the forces
 * of the hanging-node constraints that leave with them (the interface tear-off of supports; on an adaptive mesh it also
 * acts on hanging nodes of the part's coarse faces). false when memory runs out */
bool lpbf_element_forces(const LpbfModel *m, const int *elems, int n, double *f);
/* anisotropic elements (homogenised supports): D_of[e] indexes the 36-entry matrices D (Pa, Voigt, engineering shear),
 * -1 for the isotropic material. They are elastic (no yield) and ignore the stiffness scale. NULL clears it. */
bool lpbf_set_elem_D(LpbfModel *m, const int *D_of, int nD, const double *D);

/* One equilibrium step under the external nodal forces f (3 * nnodes, N), with no new strain: the service load of
 * docs/contracts/lpbf-build.md section 19. The forces act on what the model holds now; with plasticity on, J2 continues
 * from the stress and plastic strain the steps before left. f may be NULL (a step with no load). */
bool lpbf_load(LpbfModel *m, const double *f, char *err, size_t errlen);
/* Replace the held components by new_fixed (3 * nnodes) and release what the old hold carried: at every component it
 * held, the internal force of the accumulated stress, which is its reaction, acts on the part with the opposite sign
 * (where new_fixed holds the component too, the new hold takes it back), and the part re-equilibrates in one step (the
 * part taken off the plate, section 19). Unlike
 * lpbf_set_fixed, which constrains increments only and leaves what a freed component carried on it as a dead load.
 * released (3 * nnodes, optional, zeroed by the caller) receives the released forces. Conforming meshes only: false
 * with err when the model has hanging nodes. */
bool lpbf_release_hold(LpbfModel *m, const unsigned char *new_fixed, double *released, char *err, size_t errlen);
/* the internal force of the accumulated stress of the active elements, B^T sigma summed into f (3 * nnodes, overwritten) */
void lpbf_internal_force(const LpbfModel *m, double *f);
const unsigned char *lpbf_fixed(const LpbfModel *m); /* 3 * nnodes: the components held now */
/* true when the last step failed only because its plastic Newton loop reached max_newton without converging (the
 * displacements and stresses stay those from before that step); false after a step that converged or failed otherwise */
bool lpbf_last_step_unconverged(const LpbfModel *m);
const double *lpbf_plastic_strain_gp(const LpbfModel *m); /* 8 * nelems, the equivalent plastic strain; NULL when elastic */

const double *lpbf_u(const LpbfModel *m);      /* 3 * nnodes, m, accumulated */
const double *lpbf_stress(const LpbfModel *m); /* 48 * nelems: 8 Gauss points x [xx yy zz xy yz zx] */
const unsigned char *lpbf_active(const LpbfModel *m);
void lpbf_von_mises(const LpbfModel *m, double *vm); /* nelems, Gauss-point mean */
int lpbf_solves(const LpbfModel *m);
double lpbf_seconds(const LpbfModel *m);
/* how the linear solves went: factorisations, reuses of a kept factor, solid_solve fallbacks, and where the time went */
void lpbf_solver_stats(const LpbfModel *m, LpbfSolveStats *st);
/* largest |reaction| at the plate nodes after the last step, and the residual of the last solve */
double lpbf_plate_reaction(const LpbfModel *m, double resultant[3]);
double lpbf_equilibrium_error(const LpbfModel *m);
