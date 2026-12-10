/* lpbf_results.h - what an LPBF build says about itself (docs/contracts/lpbf-build.md section 15)
 *
 * The inherent-strain library embedded from src/ctl/lpbf_strains.json; the stress tensor per element as the mean of its
 * eight Gauss-point tensors; principal stresses with their directions; and the distortion of any part (largest |u| and
 * where, the extremes of each component and where, the nominal against the deformed bounding box), and the form deviation
 * after a least-squares rigid alignment (section 20). Plain functions on arrays, so the verification
 * (tools/lpbfresultstest.c) calls exactly what the build calls. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../core/json.h"

/* the parsed library, NULL with err when the embedded file does not parse or lacks "strains" */
const JsonValue *lpbf_strain_library(char *err, size_t errlen);
/* the entry with this id, NULL when there is none */
const JsonValue *lpbf_strain_entry(const char *id);
/* the ids of every entry, comma separated, for messages */
void lpbf_strain_ids(char *out, size_t outlen);

/* principal values of a symmetric tensor in Voigt order [xx yy zz xy yz zx], descending (s[0] >= s[1] >= s[2]), and,
 * when dir is not NULL, their unit directions as the rows of dir (3 x 3), right-handed (row 2 = row 0 x row 1), each
 * with its largest component positive except where the right-hand rule decides the sign of the third */
void lpbf_principal(const double t[6], double s[3], double dir[9]);
/* the von Mises stress of a tensor in Voigt order */
double lpbf_von_mises6(const double t[6]);

/* per element the mean of its eight Gauss-point tensors (gp: 48 per element, 8 points x [xx yy zz xy yz zx]) for the
 * elements with act[e] set, zero for the others (act NULL: every element) */
void lpbf_element_tensors(const double *gp, const unsigned char *act, int nelems, double *out6);
/* the largest von Mises over the Gauss points of the active elements; *elem receives the element (-1 when none) */
double lpbf_peak_gauss_von_mises(const double *gp, const unsigned char *act, int nelems, int *elem);
/* the same over the active elements with keep[e] set (keep NULL: every active element), for the part apart from its supports */
double lpbf_peak_gauss_von_mises_in(const double *gp, const unsigned char *act, const unsigned char *keep, int nelems, int *elem);

/* The least-squares rigid motion of nominal points onto their displaced positions, with the correspondences the displacement
 * gives, by Horn's quaternion method (J. Opt. Soc. Am. A 4 (1987) 629): docs/contracts/lpbf-build.md section 20. */
#define LPBF_BEST_FIT_GAP_MIN 1e-6 /* below this relative eigenvalue gap of Horn's matrix no rotation is returned */

typedef struct LpbfBestFit {
    bool conditioned;          /* at least three points and gap >= LPBF_BEST_FIT_GAP_MIN; otherwise the rotation, the
                                * translation and the aligned numbers are NaN */
    int points;                /* points fitted */
    double gap;                /* (lambda1 - lambda2) / lambda1 of Horn's 4 x 4 matrix, 0 when lambda1 <= 0 */
    double q[4];               /* the rotation's unit quaternion (w, x, y, z), w >= 0 */
    double R[9], RmI[9];       /* the rotation, row-major, and R - I formed without subtracting from 1 */
    double angle;              /* rad, 0 to pi */
    double axis[3];            /* unit; zero when the angle is 0 */
    double xbar[3];            /* m, the nominal centroid, about which R turns */
    double ubar[3];            /* m, the mean displacement: the centroid's translation */
    double emax, erms, rms0;   /* m: largest and RMS |e| after the alignment, RMS |u| before it */
    double emax_at[3], emax_vec[3]; /* m: the nominal position of the largest |e|, and e there */
} LpbfBestFit;

/* the fit of the points xyz with mask[i] set (NULL: every point) onto xyz + u (3 * n each); returns f->conditioned */
bool lpbf_best_fit(int n, const double *xyz, const double *u, const unsigned char *mask, LpbfBestFit *f);
/* the form deviation of a point x displaced by u after the fit, in the design frame (the as-built point aligned back onto
 * the design, minus x): R^T (u - ubar - (R - I)(x - xbar)); affine in x and linear in u */
void lpbf_best_fit_form(const LpbfBestFit *f, const double x[3], const double u[3], double e[3]);
/* why a fit gave no rotation, for records and refusals */
void lpbf_best_fit_why(const LpbfBestFit *f, char *out, size_t outlen);
/* the record of a fit in mm and rad; count_key names the count ("nodes", "vertices"; NULL: "points") */
JsonValue *lpbf_best_fit_json(const LpbfBestFit *f, const char *count_key);

typedef struct LpbfDistortion {
    bool valid;
    int nodes;               /* nodes measured */
    double umax;             /* m, largest |u| */
    double umax_at[3];       /* m, nominal position of that node */
    double umax_vec[3];      /* m, its displacement */
    double cmin[3], cmax[3]; /* m, extremes of u_x, u_y, u_z */
    double cmin_at[3][3], cmax_at[3][3]; /* m, nominal positions of those nodes */
    double box0[6], box1[6]; /* m, nominal and deformed bounding box: lo x y z, hi x y z */
    LpbfBestFit fit;         /* the same nodes after the best-fit alignment (section 20) */
} LpbfDistortion;

/* the distortion over the nodes with node[n] set (NULL: every node) of a mesh with nominal coordinates xyz and
 * displacement u (3 * nnodes each), and its best fit over the same nodes. d->valid is false when no node is measured. */
void lpbf_distortion_measure(int nnodes, const double *xyz, const double *u, const unsigned char *node, LpbfDistortion *d);
/* the record of one state, in mm */
JsonValue *lpbf_distortion_json(const LpbfDistortion *d, const char *state, const char *frame);
