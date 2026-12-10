/* thermal.c - transient heat conduction on hex8 and tetrahedral (tet4, tet10) meshes: theta method, Picard iterations,
 * discrete energy balance */
#include "thermal.h"
#include "amg.h"
#include "hex8.h"
#include "krylov.h"
#include "sparse.h"
#include "tet.h"

#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const double GPT = 0.57735026918962576451;
/* the largest element the solver handles: nodes, volume quadrature points, face nodes and face quadrature points (tet10) */
enum { TH_NPE = 10, TH_NGP = 14, TH_NFN = 6, TH_FGP = 36 };
/* radiation: tangent[nfn * nfn], linearised load[nfn], old outward flux[nfn] (24 used on a hex8 face, 48 on a six-node
 * face); convection uses 4 */
enum { FACE_COEFFS = 48 };

double thermal_table_eval(const ThermalTable *t, double T) {
    if (!t || t->n <= 0) return NAN;
    if (t->n == 1 || T <= t->t[0]) return t->v[0];
    if (T >= t->t[t->n - 1]) return t->v[t->n - 1];
    int lo = 0, hi = t->n - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (t->t[mid] <= T) lo = mid;
        else hi = mid;
    }
    double w = (T - t->t[lo]) / (t->t[hi] - t->t[lo]);
    return t->v[lo] + w * (t->v[hi] - t->v[lo]);
}

double thermal_table_integral(const ThermalTable *t, double a, double b) {
    if (!t || t->n <= 0) return NAN;
    double sign = 1;
    if (b < a) {
        double x = a;
        a = b, b = x, sign = -1;
    }
    if (t->n == 1) return sign * t->v[0] * (b - a);
    double s = 0, x = a;
    if (x < t->t[0]) {
        double x1 = fmin(b, t->t[0]);
        s += t->v[0] * (x1 - x);
        x = x1;
    }
    for (int i = 0; i + 1 < t->n && x < b; i++) {
        if (x >= t->t[i + 1]) continue;
        double x1 = fmin(b, t->t[i + 1]);
        s += 0.5 * (thermal_table_eval(t, x) + thermal_table_eval(t, x1)) * (x1 - x); /* exact for a linear piece */
        x = x1;
    }
    if (x < b) s += t->v[t->n - 1] * (b - x);
    return sign * s;
}

/* ---- constitutive evaluation ----------------------------------------------------------------------
 *
 * Enthalpy. The volumetric enthalpy measured from THERMAL_H_REF is
 *     H(T) = integral rho(s) cp(s) ds + rho(T_melt) L f_liq(s)
 * The sensible part integrates the product of two piecewise-linear tables. On an interval where both are linear the
 * product is a quadratic, which Simpson's rule integrates exactly, so the integral below is exact (not a quadrature
 * approximation) as long as the interval ends at a breakpoint of either table.
 *
 * The latent part uses a liquid fraction that is linear between the solidus and the liquidus. Its density is taken at
 * the melting midpoint so that the latent heat released on freezing equals the latent heat absorbed on melting for a
 * temperature-dependent density; a model that varies the latent density with T would not conserve energy over a melt
 * and re-freeze cycle. */

static double rho_cp(const ThermalMaterial *m, double T) { return thermal_table_eval(&m->rho, T) * thermal_table_eval(&m->cp, T); }

static bool has_phase_change(const ThermalMaterial *m) {
    return m->latent_heat > 0 && m->liquidus > m->solidus && m->solidus > 0;
}

double thermal_liquid_fraction(const ThermalMaterial *m, double T) {
    if (!has_phase_change(m)) return 0;
    if (T <= m->solidus) return 0;
    if (T >= m->liquidus) return 1;
    return (T - m->solidus) / (m->liquidus - m->solidus);
}

/* true when the enthalpy is linear in T, so that H = rho cp T and the secant capacity is rho cp with no table work.
 * Constant properties are the common case (and the whole of most benchmarks), so this fast path matters. */
static bool linear_enthalpy(const ThermalMaterial *m) { return m->rho.n == 1 && m->cp.n == 1 && !has_phase_change(m); }

/* exact integral of rho cp from a to b: split at every breakpoint of either table, Simpson on each piece */
static double sensible_enthalpy(const ThermalMaterial *m, double a, double b) {
    if (m->rho.n == 1 && m->cp.n == 1) return m->rho.v[0] * m->cp.v[0] * (b - a);
    double sign = 1;
    if (b < a) {
        double x = a;
        a = b, b = x, sign = -1;
    }
    if (!(b > a)) return 0;
    int ir = 0, ic = 0;
    double x = a, s = 0;
    while (ir < m->rho.n && m->rho.t[ir] <= x) ir++;
    while (ic < m->cp.n && m->cp.t[ic] <= x) ic++;
    for (int guard = 0; x < b && guard <= m->rho.n + m->cp.n + 2; guard++) {
        double x1 = b;
        if (ir < m->rho.n && m->rho.t[ir] < x1) x1 = m->rho.t[ir];
        if (ic < m->cp.n && m->cp.t[ic] < x1) x1 = m->cp.t[ic];
        if (!(x1 > x)) x1 = b;
        double mid = 0.5 * (x + x1);
        s += (x1 - x) / 6 * (rho_cp(m, x) + 4 * rho_cp(m, mid) + rho_cp(m, x1)); /* exact for the quadratic product */
        x = x1;
        while (ir < m->rho.n && m->rho.t[ir] <= x) ir++;
        while (ic < m->cp.n && m->cp.t[ic] <= x) ic++;
    }
    return sign * s;
}

double thermal_enthalpy(const ThermalMaterial *m, double T) {
    double h = sensible_enthalpy(m, THERMAL_H_REF, T);
    if (has_phase_change(m)) h += thermal_table_eval(&m->rho, 0.5 * (m->solidus + m->liquidus)) * m->latent_heat * thermal_liquid_fraction(m, T);
    return h;
}

double thermal_capacity(const ThermalMaterial *m, double T) {
    double c = rho_cp(m, T);
    if (has_phase_change(m) && T > m->solidus && T < m->liquidus)
        c += thermal_table_eval(&m->rho, 0.5 * (m->solidus + m->liquidus)) * m->latent_heat / (m->liquidus - m->solidus);
    return c;
}

double thermal_secant_capacity(const ThermalMaterial *m, double T0, double T1) {
    if (linear_enthalpy(m)) return m->rho.v[0] * m->cp.v[0];
    double d = T1 - T0;
    if (fabs(d) < THERMAL_DH_MIN) return thermal_capacity(m, 0.5 * (T0 + T1));
    return (thermal_enthalpy(m, T1) - thermal_enthalpy(m, T0)) / d;
}

bool thermal_is_anisotropic(const ThermalMaterial *m) { return m->k2.n > 0 || m->k3.n > 0; }

void thermal_conductivity(const ThermalMaterial *m, double T, double K[9]) {
    double k1 = thermal_table_eval(&m->k, T);
    if (!thermal_is_anisotropic(m)) {
        for (int i = 0; i < 9; i++) K[i] = 0;
        K[0] = K[4] = K[8] = k1;
        return;
    }
    double k2 = m->k2.n > 0 ? thermal_table_eval(&m->k2, T) : k1, k3 = m->k3.n > 0 ? thermal_table_eval(&m->k3, T) : k1;
    double R[9];
    bool ident = true;
    for (int i = 0; i < 9 && ident; i++) ident = m->axes[i] == 0;
    if (ident) {
        for (int i = 0; i < 9; i++) R[i] = 0;
        R[0] = R[4] = R[8] = 1;
    } else {
        memcpy(R, m->axes, 9 * sizeof(double));
    }
    /* K_global = R^T diag(k) R with the rows of R the material directions expressed in global coordinates */
    double d[3] = {k1, k2, k3};
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double v = 0;
            for (int a = 0; a < 3; a++) v += R[3 * a + i] * d[a] * R[3 * a + j];
            K[3 * i + j] = v;
        }
}

/* the principal values must be positive and the axes must be orthonormal (a valid rotation), otherwise the
 * conductivity tensor is not positive definite and Fourier's law would transport heat up the gradient */
static bool material_axes_ok(const ThermalMaterial *m, char *err, size_t errlen, int idx) {
    if (!thermal_is_anisotropic(m)) return true;
    bool ident = true;
    for (int i = 0; i < 9 && ident; i++) ident = m->axes[i] == 0;
    if (ident) return true;
    for (int a = 0; a < 3; a++)
        for (int b = a; b < 3; b++) {
            double d = 0;
            for (int k = 0; k < 3; k++) d += m->axes[3 * a + k] * m->axes[3 * b + k];
            if (fabs(d - (a == b ? 1.0 : 0.0)) > 1e-9) {
                snprintf(err, errlen, "material %d: the conductivity axes must be orthonormal (row %d . row %d = %.12g)", idx, a, b, d);
                return false;
            }
        }
    return true;
}

/* ---- element kinds ------------------------------------------------------------------------------------------------
 *
 * One solver serves every element: an element has npe nodes, ngp volume quadrature points with tabulated shape values,
 * and faces of nfn nodes. The capacity, conduction, source, face and energy terms below are written once for that
 * description. HEX8 (elem_type 0) keeps its 2 x 2 x 2 Gauss rule, its faces, its geometry cache and every operation it
 * performed before tetrahedra were added, in the same order, so its results are bit-for-bit those of the earlier code.
 *
 * The tetrahedra of tet.h:
 *   TET4   volume rule of 4 points (degree 2: the consistent capacity of the linear element is exact); faces of 3 nodes
 *          integrated with a 4 x 4 Gauss-Legendre rule collapsed onto the triangle (exact to degree 6; radiation on a
 *          linear face needs 5).
 *   TET10  volume rule of 14 points with positive weights, exact to degree 5 (J. Walkington, Quadrature on simplices of
 *          arbitrary dimension, Carnegie Mellon University, 2000; the values tabulated in libMesh): the consistent
 *          capacity (degree 4), the Laplacian (degree 2) and a uniform source (degree 2) are exact on a straight element,
 *          and a temperature-dependent conductivity is sampled at 14 points. Curved six-node faces are integrated with a
 *          6 x 6 collapsed Gauss-Legendre rule, exact to degree 10 on a flat face: the convection matrix (degree 4), the
 *          flux load (degree 2) and the radiation load and tangent (degree 10, a quadratic temperature to the fourth
 *          power times a shape function) are exact there, and on a curved face the rule integrates the non-polynomial
 *          area element accurately. Nothing scales a face: its integrals are those of the curved face itself.
 * Lumped capacity: row sums for HEX8 and TET4 (positive for linear shape functions). For TET10 the integral of a
 * corner's shape function is -V/20, so row-sum lumping would give the corners negative capacity; TET10 is lumped by
 * HRZ diagonal scaling instead (E. Hinton, T. Rock and O. C. Zienkiewicz, A note on mass lumping and related processes
 * in the finite element method, Earthquake Engineering and Structural Dynamics 4, 245-249, 1976): the diagonal of the
 * consistent matrix scaled so that it sums to the element volume, which gives V/36 to each corner and 4V/27 to each
 * mid-edge node of a straight element, all positive, and integrates a linear field exactly. The lumped TET10 capacity is
 * a nodal quadrature, so its secant capacity is evaluated at the nodes, and the stored energy of a step is then exactly
 * the same nodal quadrature of the enthalpy change, which the enthalpy check evaluates (capacity_matrix, energy_pass).
 * Sources are integrated consistently (the integral of q N_a) for every element and capacity option, so a steady solve
 * and the limit of a transient agree. With HRZ lumping a uniform source in an insulated TET10 body therefore heats the
 * nodes of an element at slightly different rates (an element-scale ripple of order q h^2 / k that the consistent
 * capacity does not have); the energy is exact either way. */

typedef struct {
    double K[TH_NPE * TH_NPE]; /* integral of grad Na . grad Nb dV */
    double M[TH_NPE * TH_NPE]; /* integral of Na Nb dV */
    double ML[TH_NPE];         /* lumped capacity weights: the row sums of M (hex8, tet4), HRZ diagonal scaling (tet10) */
    double RS[TH_NPE];         /* row sums of M = integral of Na dV: the consistent load of a uniform source */
    double F[6][16];  /* hex8, per face: integral of Nq Nr dA (face-local node order); tetrahedral faces: face_view */
    double Fv[6][4];  /* hex8, per face: integral of Nq dA */
    double area[6];
    double vol;
    double dNdx[TH_NGP][TH_NPE][3]; /* [gauss point][node][direction]: shape-function gradients, for per-quadrature-point properties */
    double detw[TH_NGP];            /* det J times the weight at each Gauss point (hex8: unit weights) */
    /* faces, for open (advective) boundaries: 2x2 Gauss points g = 2 gs + gt */
    double face_n[6][3];  /* unit outward normal (faces of hex8 voxel elements are planar) */
    double face_w[6][4];  /* |ds x dt| at each face Gauss point */
    double face_N[4][4];  /* [face Gauss point][face node]: bilinear shape values, the same for every face */
    double rad_w[6][9];   /* 3x3 radiation Gauss weights times the physical surface Jacobian */
    double rad_N[9][4];   /* radiation needs degree-five face integrals: Ni T^4 and Ni Nj T^3 */
    double Bc[8][3];      /* shape-function gradients averaged over the element (volume-weighted), for SUPG */
} Geom;

/* trilinear shape functions at the 8 Gauss points: identical for every hexahedron, so they are tabulated once
 * (pthread_once: the error norm may be the first user, from any thread) */
static double GP_N[8][8];

/* the quadrature rules of a tetrahedron (indexed by elem_type: [1] tet4, [2] tet10) and the shape values at the volume
 * points, npe per point */
typedef struct {
    int ngp, nfgp;
    double L[TH_NGP][4], w[TH_NGP]; /* volume points (volume coordinates) and weights summing to 1/6 */
    double N[TH_NGP * TH_NPE];      /* shape values, N[npe * gp + a] */
    double fs[TH_FGP][3], fw[TH_FGP]; /* face points (barycentrics, s[0] = 1 - s[1] - s[2]) and weights summing to 1/2 */
} TetRule;
static TetRule TET_RULE[3];

/* Gauss-Legendre points and weights on [0, 1], by Newton iteration on the Legendre polynomial (converged to round-off) */
static void gauss_legendre01(int n, double *x, double *w) {
    for (int i = 0; i < n; i++) {
        double z = cos(M_PI * (i + 0.75) / (n + 0.5)), dp = 1;
        for (int it = 0; it < 100; it++) {
            double p0 = 1, p1 = z;
            for (int k = 2; k <= n; k++) {
                double p2 = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k;
                p0 = p1, p1 = p2;
            }
            dp = n * (z * p1 - p0) / (z * z - 1);
            double dz = p1 / dp;
            z -= dz;
            if (fabs(dz) < 1e-16) break;
        }
        double p0 = 1, p1 = z;
        for (int k = 2; k <= n; k++) {
            double p2 = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k;
            p0 = p1, p1 = p2;
        }
        dp = n * (z * p1 - p0) / (z * z - 1);
        x[i] = 0.5 * (1 - z);
        w[i] = 1.0 / ((1 - z * z) * dp * dp);
    }
}

static void fill_tet_rules(void) {
    TetRule *r = &TET_RULE[SOLID_ELEM_TET4];
    double b = (5 - sqrt(5.0)) / 20, a = 1 - 3 * b; /* degree 2, four points */
    r->ngp = 4;
    for (int g = 0; g < 4; g++) {
        for (int k = 0; k < 4; k++) r->L[g][k] = k == g ? a : b;
        r->w[g] = 1.0 / 24;
    }
    /* degree 5, fourteen points: two orbits of four (a, b, b, b) with a = 1 - 3b, one of six (c, c, 1/2 - c, 1/2 - c) */
    r = &TET_RULE[SOLID_ELEM_TET10];
    static const double B[2] = {0.31088591926330060980, 0.092735250310891226402}, W[2] = {0.018781320953002641800, 0.012248840519393658257};
    static const double C3 = 0.045503704125649649492, W3 = 0.0070910034628469110730;
    int g = 0;
    for (int orbit = 0; orbit < 2; orbit++)
        for (int k = 0; k < 4; k++, g++) {
            for (int j = 0; j < 4; j++) r->L[g][j] = j == k ? 1 - 3 * B[orbit] : B[orbit];
            r->w[g] = W[orbit];
        }
    for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++, g++) {
            for (int k = 0; k < 4; k++) r->L[g][k] = k == i || k == j ? C3 : 0.5 - C3;
            r->w[g] = W3;
        }
    r->ngp = g;
    for (int type = SOLID_ELEM_TET4; type <= SOLID_ELEM_TET10; type++) {
        r = &TET_RULE[type];
        int n = tet_nodes(type);
        for (int p = 0; p < r->ngp; p++) tet_shape(type, r->L[p], r->N + n * p, NULL);
        /* the triangle as the square (u, v) in [0, 1]^2: s1 = u, s2 = (1 - u) v, area element (1 - u) */
        int nq = type == SOLID_ELEM_TET10 ? 6 : 4;
        double x[6], wx[6];
        gauss_legendre01(nq, x, wx);
        int p = 0;
        for (int i = 0; i < nq; i++)
            for (int j = 0; j < nq; j++, p++) {
                r->fs[p][1] = x[i], r->fs[p][2] = (1 - x[i]) * x[j], r->fs[p][0] = 1 - r->fs[p][1] - r->fs[p][2];
                r->fw[p] = wx[i] * wx[j] * (1 - x[i]);
            }
        r->nfgp = p;
    }
}

static void fill_gp_shapes(void) {
    for (int gp = 0; gp < 8; gp++) {
        double dN[8][3];
        hex8_shape(HEX8_XI[gp][0] * GPT, HEX8_XI[gp][1] * GPT, HEX8_XI[gp][2] * GPT, GP_N[gp], dN);
    }
    fill_tet_rules();
}
static void init_gp_shapes(void) {
    static pthread_once_t once = PTHREAD_ONCE_INIT;
    pthread_once(&once, fill_gp_shapes);
}

/* ---- element geometry ----------------------------------------------------------------------------- */

enum { GEOM_CACHE_MAX = 4096, GEOM_HASH = 8192 };

static void element_coords(const ThermalModel *m, int npe, int e, double (*X)[3]) {
    for (int a = 0; a < npe; a++) {
        int nd = m->conn[(size_t)npe * e + a];
        for (int k = 0; k < 3; k++) X[a][k] = m->xyz[3 * (size_t)nd + k];
    }
}

static bool element_geometry(const double X[8][3], Geom *g) {
    memset(g, 0, sizeof *g);
    for (int gp = 0; gp < 8; gp++) {
        double N[8], dN[8][3], J[3][3], dNdx[8][3];
        hex8_shape(HEX8_XI[gp][0] * GPT, HEX8_XI[gp][1] * GPT, HEX8_XI[gp][2] * GPT, N, dN);
        double det = hex8_jacobian(X, dN, J, dNdx);
        if (!(det > 0)) return false;
        g->vol += det;
        g->detw[gp] = det;
        memcpy(g->dNdx[gp], dNdx, sizeof dNdx);
        for (int a = 0; a < 8; a++)
            for (int b = 0; b < 8; b++) {
                g->K[8 * a + b] += det * (dNdx[a][0] * dNdx[b][0] + dNdx[a][1] * dNdx[b][1] + dNdx[a][2] * dNdx[b][2]);
                g->M[8 * a + b] += det * N[a] * N[b];
            }
    }
    for (int a = 0; a < 8; a++)
        for (int b = 0; b < 8; b++) g->ML[a] += g->M[8 * a + b];
    memcpy(g->RS, g->ML, sizeof g->RS); /* row-sum lumping: the lumped weights are the row sums */
    for (int gp = 0; gp < 8; gp++)
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++) g->Bc[a][k] += g->detw[gp] * g->dNdx[gp][a][k] / g->vol;
    double ec[3] = {0, 0, 0};
    for (int a = 0; a < 8; a++)
        for (int k = 0; k < 3; k++) ec[k] += 0.125 * X[a][k];
    static const double S[4][2] = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
    for (int f = 0; f < 6; f++) {
        const int *fn = HEX8_FACE_NODES[f];
        double nsum[3] = {0, 0, 0}, fc[3] = {0, 0, 0};
        for (int q = 0; q < 4; q++)
            for (int k = 0; k < 3; k++) fc[k] += 0.25 * X[fn[q]][k];
        for (int gs = 0; gs < 2; gs++)
            for (int gt = 0; gt < 2; gt++) {
                double sv = (gs ? 1 : -1) * GPT, tv = (gt ? 1 : -1) * GPT, Nq[4], ds[3] = {0, 0, 0}, dt[3] = {0, 0, 0};
                for (int q = 0; q < 4; q++) {
                    Nq[q] = 0.25 * (1 + S[q][0] * sv) * (1 + S[q][1] * tv);
                    double dNs = 0.25 * S[q][0] * (1 + S[q][1] * tv), dNt = 0.25 * S[q][1] * (1 + S[q][0] * sv);
                    for (int k = 0; k < 3; k++) ds[k] += dNs * X[fn[q]][k], dt[k] += dNt * X[fn[q]][k];
                }
                double n0 = ds[1] * dt[2] - ds[2] * dt[1], n1 = ds[2] * dt[0] - ds[0] * dt[2], n2 = ds[0] * dt[1] - ds[1] * dt[0];
                double jac = sqrt(n0 * n0 + n1 * n1 + n2 * n2);
                g->area[f] += jac;
                for (int q = 0; q < 4; q++) {
                    g->Fv[f][q] += Nq[q] * jac;
                    for (int r = 0; r < 4; r++) g->F[f][4 * q + r] += Nq[q] * Nq[r] * jac;
                }
                int gq = 2 * gs + gt;
                g->face_w[f][gq] = jac;
                memcpy(g->face_N[gq], Nq, sizeof Nq);
                nsum[0] += n0, nsum[1] += n1, nsum[2] += n2;
            }
        double nl = sqrt(nsum[0] * nsum[0] + nsum[1] * nsum[1] + nsum[2] * nsum[2]);
        double out = (fc[0] - ec[0]) * nsum[0] + (fc[1] - ec[1]) * nsum[1] + (fc[2] - ec[2]) * nsum[2];
        for (int k = 0; k < 3; k++) g->face_n[f][k] = nl > 0 ? (out < 0 ? -1 : 1) * nsum[k] / nl : 0;
        /* A bilinear face temperature gives degree <=5 in each coordinate for both the radiative nodal flux and
         * its tangent. 3x3 Gauss integrates them exactly on planar parallelograms; a warped face retains its actual
         * pointwise Jacobian (there the geometric quadrature is an approximation). Coordinates are in metres. */
        static const double rp[3] = {-0.77459666924148337704, 0, 0.77459666924148337704};
        static const double rw[3] = {5.0/9, 8.0/9, 5.0/9};
        for (int gs = 0; gs < 3; gs++) for (int gt = 0; gt < 3; gt++) {
            int gp = 3 * gs + gt;
            double ds[3] = {0}, dt[3] = {0};
            for (int q = 0; q < 4; q++) {
                g->rad_N[gp][q] = 0.25 * (1 + S[q][0]*rp[gs]) * (1 + S[q][1]*rp[gt]);
                double dNs = 0.25 * S[q][0] * (1 + S[q][1]*rp[gt]);
                double dNt = 0.25 * S[q][1] * (1 + S[q][0]*rp[gs]);
                for (int k = 0; k < 3; k++) ds[k] += dNs * X[fn[q]][k], dt[k] += dNt * X[fn[q]][k];
            }
            double n0 = ds[1]*dt[2] - ds[2]*dt[1], n1 = ds[2]*dt[0] - ds[0]*dt[2], n2 = ds[0]*dt[1] - ds[1]*dt[0];
            g->rad_w[f][gp] = rw[gs] * rw[gt] * sqrt(n0*n0 + n1*n1 + n2*n2);
        }
    }
    return true;
}

/* what tet_geometry integrates beyond the volume, the gradients, the row sums and the lumped weights, which it always
 * forms: the Laplacian (used for a constant isotropic conductivity) and the consistent capacity matrix */
enum { TG_K = 1, TG_M = 2 };

/* the volume integrals of a tetrahedron with its thermal rule: shape-function gradients and det J times the weight at
 * every point, the volume, the row sums (the integral of each shape function) and the lumped weights (HRZ for tet10:
 * the diagonal of the consistent matrix scaled to the volume), and when asked the Laplacian and the consistent capacity;
 * false for a non-positive Jacobian at a point. A tetrahedron's geometry is not cached, so only what the step uses is
 * formed. Faces are integrated when a condition needs them (face_view). */
static bool tet_geometry(int type, const double (*X)[3], Geom *g, int need) {
    const TetRule *r = &TET_RULE[type];
    int n = tet_nodes(type);
    double diag[TH_NPE];
    g->vol = 0;
    for (int a = 0; a < n; a++) g->RS[a] = 0, diag[a] = 0;
    if (need & TG_K) memset(g->K, 0, (size_t)(n * n) * sizeof(double));
    if (need & TG_M) memset(g->M, 0, (size_t)(n * n) * sizeof(double));
    for (int gp = 0; gp < r->ngp; gp++) {
        double dN[TH_NPE][3], J[3][3], dNdx[TH_NPE][3];
        const double *N = r->N + n * gp;
        tet_shape(type, r->L[gp], NULL, dN);
        double det = tet_jacobian(type, X, (const double (*)[3])dN, J, dNdx);
        if (!(det > 0) || !isfinite(det)) return false;
        double w = det * r->w[gp];
        g->vol += w;
        g->detw[gp] = w;
        memcpy(g->dNdx[gp], dNdx, (size_t)n * sizeof dNdx[0]);
        for (int a = 0; a < n; a++) g->RS[a] += w * N[a], diag[a] += w * N[a] * N[a];
        if (need & TG_K)
            for (int a = 0; a < n; a++)
                for (int b = a; b < n; b++) g->K[n * a + b] += w * (dNdx[a][0] * dNdx[b][0] + dNdx[a][1] * dNdx[b][1] + dNdx[a][2] * dNdx[b][2]);
        if (need & TG_M)
            for (int a = 0; a < n; a++)
                for (int b = 0; b < n; b++) g->M[n * a + b] += w * N[a] * N[b];
    }
    if (need & TG_K)
        for (int a = 0; a < n; a++)
            for (int b = 0; b < a; b++) g->K[n * a + b] = g->K[n * b + a];
    if (type == SOLID_ELEM_TET10) { /* HRZ: the diagonal of M scaled to the element volume */
        double sum = 0;
        for (int a = 0; a < n; a++) sum += diag[a];
        for (int a = 0; a < n; a++) g->ML[a] = diag[a] * (g->vol / sum);
    } else {
        memcpy(g->ML, g->RS, (size_t)n * sizeof(double));
    }
    return true;
}

static uint64_t key_hash(const int64_t key[24]) {
    uint64_t h = 1469598103934665603ull;
    for (int i = 0; i < 24; i++) {
        h ^= (uint64_t)key[i];
        h *= 1099511628211ull;
        h ^= h >> 29;
    }
    return h;
}

/* ---- solver state ------------------------------------------------------------------------------- */

/* the energy terms of a step, summed over elements in element order (energy_pass) */
typedef struct {
    double stored, source, boundary, enthalpy, liquid, advection, inflow, enth_in, enth_out;
} EnergySums;

struct ThermalSolver {
    int nn, ne, neq;
    ThermalOptions opt;
    /* the element kind (see "element kinds"): type 0 hex8, else tet.h's type; npe nodes, nlf local faces, ngp volume points
     * with their shape values gpN (ngp x npe); nodal_lump: the lumped capacity is the nodal HRZ quadrature (tet10) */
    int type, npe, nlf, ngp;
    const double *gpN;
    bool nodal_lump;
    int *eq;                    /* node -> equation, -1 for nodes of no element */
    CsrMatrix A;
    int64_t *diag;
    int *emap;                  /* npe * npe per element: CSR entry of (a, b); NULL: looked up */
    int ncolors, *order, *cstart;
    int serial_colour;          /* a colour whose elements may share nodes (the overflow colour of tetrahedra), -1 none */
    int *geom;                  /* hex8, per element: cache entry or -1; NULL for tetrahedra (computed when needed) */
    Geom *cache;
    int ncache;
    double *coef;               /* 3 per element: k at the iterate, secant capacity of the step, k at the start of the step
                                 * (the element-mean path; the quadrature path reads the material directly) */
    bool any_anisotropic, any_phase;
    unsigned char *node_active;
    int *face_start, *face_list, *face_cursor, face_cap;
    double *face_h;             /* FACE_COEFFS per face; convection: h/ambient now/old; radiation: tangent/load/old flux */
    int *src_slot, nsrc, src_cap, *src_elem;
    double *src_vec, src_scale, src_power; /* npe per source element */
    double *rhs, *x, *res, *ax, *prev;
    EnergySums *eout;           /* tetrahedra: each element's energies of the parallel energy pass */
    double *face_q;             /* tetrahedra: each face's heat of the parallel energy pass (face_cap entries) */
    /* ties of cyclic periodicity (ThermalModel.ties): the scalar constraint map; NULL without ties. general marks the
     * elements that touch a tied node (assembled through the map, serially, in their own colour) */
    Cmap *cm;
    unsigned char *general;
    /* the symmetric linear solvers (ThermalLinearSolver): a multigrid hierarchy or a Cholesky factor of the matrix whose
     * values hash to amg_key or chol_key, kept while the matrix stays the same */
    Amg *amg;
    uint64_t amg_key;
    bool no_amg;    /* auto: a hierarchy could not be built (memory), Jacobi from then on */
    CholFactor chol;
    uint64_t chol_key;
    int *chol_perm; /* nested-dissection order of the equations (the pattern never changes) */
};

static double elapsed(struct timespec a, struct timespec b) { return (double)(b.tv_sec - a.tv_sec) + 1e-9 * (double)(b.tv_nsec - a.tv_nsec); }

double thermal_theta(const ThermalSolver *s) { return s->opt.theta; }

double thermal_node_reaction(const ThermalSolver *s, const ThermalModel *m, int n) {
    if (n < 0 || n >= s->nn || !s->node_active[n] || !m->fixed || !m->fixed[n]) return 0;
    return s->res[n]; /* energy_pass stores A T1 - b per node: at a prescribed node, the heat the constraint supplied (W) */
}

void thermal_free(ThermalSolver *s) {
    if (!s) return;
    free(s->eq), csr_free(&s->A), free(s->diag), free(s->emap), free(s->order), free(s->cstart), free(s->geom), free(s->cache);
    free(s->coef), free(s->node_active), free(s->face_start), free(s->face_list), free(s->face_cursor), free(s->face_h);
    free(s->src_slot), free(s->src_elem), free(s->src_vec), free(s->rhs), free(s->x), free(s->res), free(s->ax), free(s->prev);
    free(s->eout), free(s->face_q), free(s->general);
    if (s->cm) cmap_free(s->cm), free(s->cm);
    amg_free(s->amg), chol_free(&s->chol), free(s->chol_perm);
    free(s);
}

static bool table_ok(const ThermalTable *t) {
    if (t->n <= 0 || !t->t || !t->v) return false;
    for (int i = 0; i < t->n; i++) {
        if (!(t->v[i] > 0) || !isfinite(t->v[i])) return false;
        if (i && !(t->t[i] > t->t[i - 1])) return false;
    }
    return true;
}

/* ---- equations, pattern and scatter -------------------------------------------------------------------------------
 * The numbering of the unknowns and the scatter of element matrices into the global system are kept here, apart from
 * the element integrals, so that a linear constraint map (u = T x + g: sliding, cyclic and coupled conditions,
 * docs/platform/README.md section 2) can replace the one-to-one numbering and the scatter without touching the physics. */

/* every node used by an element gets an equation, in node order; a node of no element gets none (-1) */
static bool number_equations(ThermalSolver *s, const ThermalModel *m, char *err, size_t errlen) {
    int nn = s->nn, ne = s->ne, npe = s->npe;
    for (int i = 0; i < nn; i++) s->eq[i] = -1;
    for (int e = 0; e < ne; e++) {
        int mi = m->elem_mat ? m->elem_mat[e] : 0;
        if (mi < 0 || mi >= m->nmat) {
            snprintf(err, errlen, "element %d refers to material %d (valid 0..%d)", e, mi, m->nmat - 1);
            return false;
        }
        for (int a = 0; a < npe; a++) {
            int nd = m->conn[(size_t)npe * e + a];
            if (nd < 0 || nd >= nn) {
                snprintf(err, errlen, "element %d refers to node %d outside 0..%d", e, nd, nn - 1);
                return false;
            }
            s->eq[nd] = 0;
        }
    }
    s->neq = 0;
    for (int i = 0; i < nn; i++)
        if (s->eq[i] == 0) s->eq[i] = s->neq++;
        else s->eq[i] = -1;
    return true;
}

/* the sparsity pattern of the elements and of the interface pairs, the diagonal entries and the element-to-entry map;
 * edofs holds npe equations per element and room for the interface rows */
static int build_pattern(ThermalSolver *s, const ThermalModel *m, int **edofs_io, char *err, size_t errlen) {
    int nn = s->nn, ne = s->ne, npe = s->npe, *edofs = *edofs_io;
    for (int e = 0; e < ne; e++)
        for (int a = 0; a < npe; a++) edofs[(size_t)npe * e + a] = s->eq[m->conn[(size_t)npe * e + a]];
    /* interface pairs couple two nodes that need not share an element, so they must be in the sparsity pattern:
     * they enter csr_from_elements as two-node "elements" padded with -1 */
    int npat = ne;
    if (m->ninterface > 0) {
        if (!m->interfaces) {
            snprintf(err, errlen, "ninterface is %d but no interface array was given", m->ninterface);
            return 0;
        }
        int *ed2 = realloc(edofs, (size_t)npe * ((size_t)ne + (size_t)m->ninterface) * sizeof(int));
        if (!ed2) return -1;
        *edofs_io = edofs = ed2;
        for (int i = 0; i < m->ninterface; i++) {
            const ThermalInterfaceNode *it = &m->interfaces[i];
            if (it->node_a < 0 || it->node_a >= nn || it->node_b < 0 || it->node_b >= nn || it->node_a == it->node_b) {
                snprintf(err, errlen, "interface %d joins invalid nodes (%d, %d) of 0..%d", i, it->node_a, it->node_b, nn - 1);
                return 0;
            }
            if (!(it->conductance >= 0) || !(it->area >= 0) || !isfinite(it->conductance) || !isfinite(it->area)) {
                snprintf(err, errlen, "interface %d needs a non-negative conductance and area (got %g, %g)", i, it->conductance, it->area);
                return 0;
            }
            int *row = edofs + (size_t)npe * ((size_t)ne + (size_t)i);
            row[0] = s->eq[it->node_a], row[1] = s->eq[it->node_b];
            for (int a = 2; a < npe; a++) row[a] = -1;
        }
        npat = ne + m->ninterface;
    }
    if (!csr_from_elements(&s->A, s->neq, npat, npe, edofs, err, errlen)) return 0;
    s->diag = malloc((size_t)s->neq * sizeof(int64_t));
    if (!s->diag) return -1;
    for (int q = 0; q < s->neq; q++) s->diag[q] = csr_find(&s->A, q, q);
    if (s->A.nnz < INT32_MAX && (uint64_t)ne * (uint64_t)(npe * npe) * sizeof(int) <= (uint64_t)256 << 20) {
        s->emap = malloc((size_t)(npe * npe) * (size_t)ne * sizeof(int));
        for (int e = 0; s->emap && e < ne; e++)
            for (int a = 0; a < npe; a++)
                for (int b = 0; b < npe; b++)
                    s->emap[(size_t)(npe * npe) * e + npe * a + b] = (int)csr_find(&s->A, edofs[(size_t)npe * e + a], edofs[(size_t)npe * e + b]);
    }
    return 1;
}

/* adds an element's matrix and load to the global system. Prescribed nodes are eliminated into the load (their own rows
 * become the identity in thermal_step): the one place where element unknowns meet global equations. */
/* an element that touches a tied node: every local node is the combination of unknowns its map row holds (itself for a
 * free node, its masters for a tied one); a term on a prescribed or inactive node goes to the load or nowhere, as in the
 * plain scatter */
static void scatter_general(ThermalSolver *s, const ThermalModel *m, const int *cn, const double *Ae, const double *be) {
    int n = s->npe;
    const Cmap *cm = s->cm;
    for (int a = 0; a < n; a++) {
        const int *qa;
        const double *wa;
        int na = cmap_row(cm, cn[a], 0, &qa, &wa);
        for (int i = 0; i < na; i++) {
            int nodei = cm->eq_node[qa[i]];
            if (nodei < 0 || (m->fixed && m->fixed[nodei]) || !s->node_active[nodei]) continue; /* its row is the identity */
            double rhs = wa[i] * be[a];
            for (int b = 0; b < n; b++) {
                double kab = wa[i] * Ae[n * a + b];
                if (kab == 0) continue;
                const int *qb;
                const double *wb;
                int nb = cmap_row(cm, cn[b], 0, &qb, &wb);
                for (int j = 0; j < nb; j++) {
                    int nodej = cm->eq_node[qb[j]];
                    if (nodej >= 0 && m->fixed && m->fixed[nodej]) rhs -= kab * wb[j] * m->fixed_T[nodej];
                    else if (nodej >= 0 && !s->node_active[nodej]) continue;
                    else {
                        int64_t kk = csr_find(&s->A, qa[i], qb[j]);
                        if (kk >= 0) s->A.val[kk] += kab * wb[j];
                    }
                }
            }
            s->rhs[qa[i]] += rhs;
        }
    }
}

/* a tied node's temperature from its masters (after every update of the unknowns) */
static void tie_update(const ThermalSolver *s, double *T) {
    const Cmap *cm = s->cm;
    for (int o = 0; o < cm->ntie_order; o++) {
        int nd = cm->tie_order[o];
        const int *q;
        const double *w;
        int nq = cmap_row(cm, nd, 0, &q, &w);
        double v = cm->g[nd];
        for (int i = 0; i < nq; i++) v += w[i] * T[cm->eq_node[q[i]]];
        T[nd] = v;
    }
}

/* a tied node's residual handed to its masters: the tie carries its heat (the reaction stays where a master is held) */
static void tie_fold(const ThermalSolver *s, double *res) {
    const Cmap *cm = s->cm;
    for (int o = cm->ntie_order - 1; o >= 0; o--) {
        int nd = cm->tie_order[o];
        const int *q;
        const double *w;
        int nq = cmap_row(cm, nd, 0, &q, &w);
        for (int i = 0; i < nq; i++) res[cm->eq_node[q[i]]] += w[i] * res[nd];
        res[nd] = 0;
    }
}

static void scatter_element(ThermalSolver *s, const ThermalModel *m, int e, const int *cn, const bool *freev, const double *Ae, double *be) {
    if (s->cm && s->general[e]) {
        scatter_general(s, m, cn, Ae, be);
        return;
    }
    int n = s->npe;
    for (int a = 0; a < n; a++) {
        if (!freev[a]) continue;
        int qa = s->eq[cn[a]];
        for (int b = 0; b < n; b++) {
            if (freev[b]) {
                int64_t kk = s->emap ? s->emap[(size_t)(n * n) * e + n * a + b] : csr_find(&s->A, qa, s->eq[cn[b]]);
                s->A.val[kk] += Ae[n * a + b];
            } else {
                be[a] -= Ae[n * a + b] * m->fixed_T[cn[b]];
            }
        }
        s->rhs[qa] += be[a];
    }
}

ThermalSolver *thermal_create(const ThermalModel *m, const ThermalOptions *o, char *err, size_t errlen) {
    ThermalSolver *s = calloc(1, sizeof *s);
    if (!s) {
        snprintf(err, errlen, "out of memory");
        return NULL;
    }
    s->opt = o ? *o : (ThermalOptions){0};
    if (s->opt.theta == 0) s->opt.theta = 1;
    if (s->opt.max_picard <= 0) s->opt.max_picard = 50;
    if (s->opt.picard_tol <= 0) s->opt.picard_tol = 1e-6;
    if (s->opt.pcg_tol <= 0) s->opt.pcg_tol = 1e-12;
    if (s->opt.pcg_max_iter <= 0) s->opt.pcg_max_iter = 20000;
    int nn = m->nnodes, ne = m->nelems, *edofs = NULL, *color = NULL, *hslot = NULL;
    uint64_t *nodecol = NULL;
    int64_t (*keys)[24] = NULL;
    s->nn = nn, s->ne = ne;
    s->serial_colour = -1;
    if (!(s->opt.theta >= 0.5 && s->opt.theta <= 1)) {
        snprintf(err, errlen, "theta must lie within 0.5 and 1 (the unconditionally stable range)");
        goto fail;
    }
    if (nn <= 0 || ne <= 0 || !m->xyz || !m->conn || m->nmat <= 0 || !m->mat) {
        snprintf(err, errlen, "empty thermal model");
        goto fail;
    }
    if (m->elem_type != SOLID_ELEM_HEX8 && m->elem_type != SOLID_ELEM_TET4 && m->elem_type != SOLID_ELEM_TET10) {
        snprintf(err, errlen, "unknown element type %d (0 hex8, 1 tet4, 2 tet10)", m->elem_type);
        goto fail;
    }
    init_gp_shapes();
    s->type = m->elem_type;
    s->npe = s->type ? tet_nodes(s->type) : 8;
    s->nlf = s->type ? 4 : 6;
    s->ngp = s->type ? TET_RULE[s->type].ngp : 8;
    s->gpN = s->type ? TET_RULE[s->type].N : &GP_N[0][0];
    s->nodal_lump = s->type == SOLID_ELEM_TET10;
    int npe = s->npe;
    for (int i = 0; i < m->nmat; i++) {
        const ThermalMaterial *mt = &m->mat[i];
        if (!table_ok(&mt->k) || !table_ok(&mt->cp) || !table_ok(&mt->rho)) {
            snprintf(err, errlen, "material %d needs positive conductivity, specific heat and density tables with increasing temperatures", i);
            goto fail;
        }
        if ((mt->k2.n > 0 && !table_ok(&mt->k2)) || (mt->k3.n > 0 && !table_ok(&mt->k3))) {
            snprintf(err, errlen, "material %d: the second and third principal conductivities need positive increasing tables", i);
            goto fail;
        }
        if (!material_axes_ok(mt, err, errlen, i)) goto fail;
        if (mt->latent_heat != 0) {
            if (!(mt->latent_heat > 0) || !(mt->solidus > 0) || !(mt->liquidus > mt->solidus)) {
                snprintf(err, errlen, "material %d: a latent heat needs a positive solidus and a liquidus above it (got L = %g, Ts = %g, Tl = %g)", i,
                         mt->latent_heat, mt->solidus, mt->liquidus);
                goto fail;
            }
            s->any_phase = true;
        }
        if (thermal_is_anisotropic(mt)) s->any_anisotropic = true;
    }
    s->eq = malloc((size_t)nn * sizeof(int));
    edofs = malloc((size_t)npe * (size_t)ne * sizeof(int));
    color = malloc((size_t)ne * sizeof(int));
    nodecol = calloc((size_t)nn * (s->type ? 4 : 1), sizeof(uint64_t));
    if (!s->eq || !edofs || !color || !nodecol) goto oom;
    if (!number_equations(s, m, err, errlen)) goto fail;
    int pat;
    if (m->ntie > 0) {
        /* ties: no unknown on a tied node, the pattern of the folded matrix (cmap.h). A prescribed node keeps its unknown
         * (its row becomes the identity in thermal_step), as every node of an element does here */
        if (!m->ties || m->ninterface > 0 || m->velocity) {
            snprintf(err, errlen, "ties are not combined with interfaces or advection (and need their array)");
            goto fail;
        }
        unsigned char *used = calloc((size_t)nn, 1);
        s->cm = calloc(1, sizeof *s->cm);
        s->general = calloc((size_t)ne, 1);
        if (!used || !s->cm || !s->general) {
            free(used);
            goto oom;
        }
        for (int i = 0; i < nn; i++) used[i] = s->eq[i] >= 0;
        for (int t = 0; t < m->ntie; t++)
            if (m->fixed && m->ties[t].node >= 0 && m->ties[t].node < nn && m->fixed[m->ties[t].node]) {
                snprintf(err, errlen, "node %d is tied (cyclic periodicity) and carries a prescribed temperature: prescribe it on the nodes it is "
                                      "tied to instead", m->ties[t].node);
                free(used);
                goto fail;
            }
        CmapSet set = {.ntie = m->ntie, .tie = m->ties};
        bool built = cmap_build(s->cm, nn, 1, used, NULL, NULL, &set, err, errlen);
        free(used);
        if (!built) goto fail;
        for (int i = 0; i < nn; i++) s->eq[i] = s->cm->plain_eq[i];
        s->neq = s->cm->neq;
        for (int e = 0; e < ne; e++) s->general[e] = cmap_elem_general(s->cm, npe, m->conn + (size_t)npe * e);
        pat = cmap_pattern(s->cm, &s->A, ne, npe, m->conn, err, errlen) ? 1 : 0;
        if (pat) {
            s->diag = malloc((size_t)(s->neq ? s->neq : 1) * sizeof(int64_t));
            if (!s->diag) goto oom;
            for (int q = 0; q < s->neq; q++) s->diag[q] = csr_find(&s->A, q, q);
        }
    } else {
        pat = build_pattern(s, m, &edofs, err, errlen);
    }
    if (pat < 0) goto oom;
    if (pat == 0) goto fail;

    /* colours: elements of one colour share no node and assemble in parallel */
    if (!s->type) {
        for (int e = 0; e < ne; e++) {
            uint64_t mask = 0;
            for (int a = 0; a < 8; a++) mask |= nodecol[m->conn[8 * (size_t)e + a]];
            int c = 0;
            while (c < 63 && (mask >> c) & 1) c++;
            color[e] = c;
            if (c + 1 > s->ncolors) s->ncolors = c + 1;
            for (int a = 0; a < 8; a++) nodecol[m->conn[8 * (size_t)e + a]] |= (uint64_t)1 << c;
        }
    } else {
        /* a tetrahedral node has more neighbours: up to 256 colours (as in tet.c), the last one assembled serially */
        for (int e = 0; e < ne; e++) {
            uint64_t mask[4] = {0, 0, 0, 0};
            for (int a = 0; a < npe; a++)
                for (int w = 0; w < 4; w++) mask[w] |= nodecol[4 * (size_t)m->conn[(size_t)npe * e + a] + w];
            int c = 0;
            while (c < 255 && (mask[c >> 6] >> (c & 63)) & 1) c++;
            if (c == 255) s->serial_colour = 255;
            color[e] = c;
            if (c + 1 > s->ncolors) s->ncolors = c + 1;
            for (int a = 0; a < npe; a++) nodecol[4 * (size_t)m->conn[(size_t)npe * e + a] + (c >> 6)] |= (uint64_t)1 << (c & 63);
        }
    }
    if (s->cm) { /* the elements that touch a tied node write to their masters' rows: one colour of their own, assembled
                  * serially after the others (the overflow colour of tetrahedra when there is one) */
        int tc = s->serial_colour >= 0 ? s->serial_colour : s->ncolors;
        bool any = false;
        for (int e = 0; e < ne; e++)
            if (s->general[e]) color[e] = tc, any = true;
        if (any && tc == s->ncolors) s->ncolors++;
        if (any) s->serial_colour = tc;
    }
    s->cstart = calloc((size_t)s->ncolors + 1, sizeof(int));
    s->order = malloc((size_t)ne * sizeof(int));
    if (!s->cstart || !s->order) goto oom;
    for (int e = 0; e < ne; e++) s->cstart[color[e] + 1]++;
    for (int c = 0; c < s->ncolors; c++) s->cstart[c + 1] += s->cstart[c];
    {
        int fill[256];
        memcpy(fill, s->cstart, (size_t)s->ncolors * sizeof(int));
        for (int e = 0; e < ne; e++) s->order[fill[color[e]]++] = e;
    }

    if (s->type) {
        /* tetrahedra: no two are translated copies, so the geometry is integrated when it is needed; every element is
         * checked once here for a positive Jacobian at the points of its rule */
        for (int e = 0; e < ne; e++) {
            double X[TH_NPE][3];
            Geom tmp;
            element_coords(m, npe, e, X);
            if (!tet_geometry(s->type, (const double (*)[3])X, &tmp, 0)) {
                snprintf(err, errlen, "element %d is inverted or degenerate (a non-positive Jacobian at a quadrature point)", e);
                goto fail;
            }
        }
        goto allocated;
    }
    /* geometry cache for elements that are translated copies (voxel meshes) */
    s->geom = malloc((size_t)ne * sizeof(int));
    s->cache = malloc(64 * sizeof(Geom));
    keys = malloc(64 * sizeof *keys);
    hslot = malloc(GEOM_HASH * sizeof(int));
    if (!s->geom || !s->cache || !keys || !hslot) goto oom;
    int cache_cap = 64;
    for (int i = 0; i < GEOM_HASH; i++) hslot[i] = -1;
    for (int e = 0; e < ne; e++) {
        double X[8][3];
        element_coords(m, 8, e, X);
        double size = 0;
        for (int k = 0; k < 3; k++) size = fmax(size, fabs(X[6][k] - X[0][k]));
        int64_t key[24];
        bool keyed = size > 0;
        for (int a = 0; keyed && a < 8; a++)
            for (int k = 0; k < 3; k++) {
                double r = (X[a][k] - X[0][k]) / (size * 1e-9);
                if (!(fabs(r) < 9e15)) keyed = false;
                else key[3 * a + k] = llround(r);
            }
        s->geom[e] = -1;
        if (keyed) {
            uint64_t h = key_hash(key) & (GEOM_HASH - 1);
            while (hslot[h] >= 0 && memcmp(keys[hslot[h]], key, sizeof key)) h = (h + 1) & (GEOM_HASH - 1);
            if (hslot[h] >= 0) {
                s->geom[e] = hslot[h];
                continue;
            }
            if (s->ncache < GEOM_CACHE_MAX) {
                if (s->ncache == cache_cap) {
                    cache_cap *= 2;
                    Geom *nc = realloc(s->cache, (size_t)cache_cap * sizeof(Geom));
                    int64_t (*nk)[24] = realloc(keys, (size_t)cache_cap * sizeof *keys);
                    if (nc) s->cache = nc;
                    if (nk) keys = nk;
                    if (!nc || !nk) goto oom;
                }
                if (!element_geometry(X, &s->cache[s->ncache])) {
                    snprintf(err, errlen, "element %d is inverted or degenerate", e);
                    goto fail;
                }
                memcpy(keys[s->ncache], key, sizeof key);
                hslot[h] = s->ncache;
                s->geom[e] = s->ncache++;
                continue;
            }
        }
        Geom tmp;
        if (!element_geometry(X, &tmp)) {
            snprintf(err, errlen, "element %d is inverted or degenerate", e);
            goto fail;
        }
    }
allocated:
    s->coef = calloc(3 * (size_t)ne, sizeof(double));
    s->node_active = calloc((size_t)nn, 1);
    s->face_start = calloc((size_t)ne + 1, sizeof(int));
    s->face_cursor = malloc((size_t)ne * sizeof(int));
    s->src_slot = malloc((size_t)ne * sizeof(int));
    s->rhs = malloc((size_t)(s->neq ? s->neq : 1) * sizeof(double));
    s->x = malloc((size_t)(s->neq ? s->neq : 1) * sizeof(double));
    s->res = malloc((size_t)nn * sizeof(double));
    s->ax = malloc((size_t)(s->neq ? s->neq : 1) * sizeof(double));
    s->prev = malloc((size_t)(s->neq ? s->neq : 1) * sizeof(double));
    if (!s->coef || !s->node_active || !s->face_start || !s->face_cursor || !s->src_slot || !s->rhs || !s->x || !s->res || !s->ax || !s->prev) goto oom;
    if (s->type && !(s->eout = malloc((size_t)ne * sizeof *s->eout))) goto oom;
    for (int e = 0; e < ne; e++) s->src_slot[e] = -1;
    free(edofs), free(color), free(nodecol), free(keys), free(hslot);
    return s;
oom:
    snprintf(err, errlen, "out of memory in the thermal solver (%d nodes, %d elements)", nn, ne);
fail:
    free(edofs), free(color), free(nodecol), free(keys), free(hslot);
    thermal_free(s);
    return NULL;
}

/* ---- per-step preparation ------------------------------------------------------------------------ */

typedef struct {
    ThermalSolver *s;
    const ThermalModel *m;
    const double *T0, *T1;
    double dt, theta;
    bool steady;
    const int *order; /* elements of the colour being assembled */
} StepCtx;

static const Geom *geom_of(const ThermalSolver *s, const ThermalModel *m, int e, Geom *local) {
    if (s->type) { /* the Laplacian for a constant isotropic conductivity, the full capacity matrix only when consistent */
        const ThermalMaterial *mt = &m->mat[m->elem_mat ? m->elem_mat[e] : 0];
        bool aniso = thermal_is_anisotropic(mt), varying = mt->k.n > 1 || (aniso && (mt->k2.n > 1 || mt->k3.n > 1));
        int need = (!aniso && (s->opt.property_eval == THERMAL_PROP_ELEMENT || !varying) ? TG_K : 0) | (s->opt.consistent_capacity ? TG_M : 0);
        double X[TH_NPE][3];
        element_coords(m, s->npe, e, X);
        tet_geometry(s->type, (const double (*)[3])X, local, need);
        return local;
    }
    if (s->geom[e] >= 0) return &s->cache[s->geom[e]];
    double X[8][3];
    element_coords(m, 8, e, X);
    element_geometry(X, local);
    return local;
}

static bool group_faces(ThermalSolver *s, const ThermalModel *m, char *err, size_t errlen) {
    int ne = s->ne;
    memset(s->face_start, 0, ((size_t)ne + 1) * sizeof(int));
    for (int i = 0; i < m->nfaces; i++) {
        const ThermalFace *f = &m->faces[i];
        if (f->elem < 0 || f->elem >= ne || f->face >= s->nlf || f->kind > THERMAL_OPEN) {
            snprintf(err, errlen, "boundary face %d is invalid (element %d, face %d, kind %d)", i, f->elem, f->face, f->kind);
            return false;
        }
        if (s->type && f->kind == THERMAL_OPEN) {
            snprintf(err, errlen, "boundary face %d is an open (advective) boundary: advection is implemented on hexahedral meshes only", i);
            return false;
        }
        if ((f->kind == THERMAL_CONVECTION && !(f->value >= 0)) || (f->kind == THERMAL_RADIATION && !(f->value >= 0 && f->value <= 1)) ||
            (f->kind != THERMAL_FLUX && !(f->ambient > 0)) || !isfinite(f->value)) {
            snprintf(err, errlen, "boundary face %d has an invalid value (%g) or ambient temperature (%g K)", i, f->value, f->ambient);
            return false;
        }
        if (f->point) { /* values that vary over the face, at the points of its own rule: flux and convection only */
            int np = s->type ? TET_RULE[s->type].nfgp : 4;
            bool ok = f->kind == THERMAL_FLUX || f->kind == THERMAL_CONVECTION;
            for (int g = 0; g < np && ok; g++)
                ok = isfinite(f->point[g]) && (f->kind == THERMAL_FLUX || (f->point[g] >= 0 && f->point[np + g] > 0 && isfinite(f->point[np + g])));
            if (!ok) {
                snprintf(err, errlen, "boundary face %d has invalid point values (a varying value applies to flux and convection, with a coefficient >= 0 "
                                      "and an ambient above 0 K)", i);
                return false;
            }
        }
        s->face_start[f->elem + 1]++;
    }
    for (int e = 0; e < ne; e++) s->face_start[e + 1] += s->face_start[e];
    if (m->nfaces > s->face_cap) {
        int *nl = realloc(s->face_list, (size_t)m->nfaces * sizeof(int));
        double *nh = realloc(s->face_h, FACE_COEFFS * (size_t)m->nfaces * sizeof(double));
        double *nq = s->type ? realloc(s->face_q, (size_t)m->nfaces * sizeof(double)) : NULL;
        if (nl) s->face_list = nl;
        if (nh) s->face_h = nh;
        if (nq) s->face_q = nq;
        if (!nl || !nh || (s->type && !nq)) {
            snprintf(err, errlen, "out of memory");
            return false;
        }
        s->face_cap = m->nfaces;
    }
    memcpy(s->face_cursor, s->face_start, (size_t)ne * sizeof(int));
    for (int i = 0; i < m->nfaces; i++) s->face_list[s->face_cursor[m->faces[i].elem]++] = i;
    return true;
}

static bool source_position(const ThermalMovingSource *ms, double t, double p[3]) {
    if (!ms || ms->npoints < 1 || !ms->path || !(ms->power > 0)) return false;
    const double *P = ms->path;
    int n = ms->npoints, i = 0;
    if (t < P[3] || t > P[4 * (n - 1) + 3]) return false;
    while (i + 1 < n && P[4 * (i + 1) + 3] < t) i++;
    if (i + 1 >= n) {
        memcpy(p, P + 4 * i, 3 * sizeof(double));
        return true;
    }
    double t0 = P[4 * i + 3], t1 = P[4 * (i + 1) + 3], w = t1 > t0 ? (t - t0) / (t1 - t0) : 0;
    for (int k = 0; k < 3; k++) p[k] = P[4 * i + k] + w * (P[4 * (i + 1) + k] - P[4 * i + k]);
    return true;
}

static bool add_source(ThermalSolver *s, int e, const double *vec) {
    if (s->nsrc == s->src_cap) {
        int cap = s->src_cap ? 2 * s->src_cap : 64;
        int *ne = realloc(s->src_elem, (size_t)cap * sizeof(int));
        double *nv = realloc(s->src_vec, (size_t)s->npe * (size_t)cap * sizeof(double));
        if (ne) s->src_elem = ne;
        if (nv) s->src_vec = nv;
        if (!ne || !nv) return false;
        s->src_cap = cap;
    }
    s->src_elem[s->nsrc] = e;
    memcpy(s->src_vec + (size_t)s->npe * (size_t)s->nsrc, vec, (size_t)s->npe * sizeof(double));
    s->src_slot[e] = s->nsrc++;
    return true;
}

static bool prepare_source(ThermalSolver *s, const ThermalModel *m, double tsrc, ThermalStepStats *st, char *err, size_t errlen) {
    for (int i = 0; i < s->nsrc; i++) s->src_slot[s->src_elem[i]] = -1;
    s->nsrc = 0, s->src_scale = 0, s->src_power = 0;
    const ThermalMovingSource *ms = m->moving;
    double p[3];
    if (!source_position(ms, tsrc, p)) return true;
    if (!(ms->radius > 0) || !(ms->depth > 0)) {
        snprintf(err, errlen, "the moving source needs a positive radius and absorption depth");
        return false;
    }
    st->source_on = true;
    memcpy(st->source_position, p, sizeof p);
    double R = ms->radius, D = ms->depth, rcut = 3 * R, dcut = 10 * D, amp = 2 * ms->power / (M_PI * R * R * D), total = 0;
    for (int e = 0; e < m->nelems && s->type; e++) { /* tetrahedra: the same integral with the element's volume rule */
        if (m->active && !m->active[e]) continue;
        const TetRule *r = &TET_RULE[s->type];
        int n = s->npe;
        double X[TH_NPE][3], lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
        element_coords(m, n, e, X);
        for (int a = 0; a < n; a++)
            for (int k = 0; k < 3; k++) lo[k] = fmin(lo[k], X[a][k]), hi[k] = fmax(hi[k], X[a][k]);
        if (lo[0] > p[0] + rcut || hi[0] < p[0] - rcut || lo[1] > p[1] + rcut || hi[1] < p[1] - rcut || lo[2] > p[2] || hi[2] < p[2] - dcut) continue;
        double vec[TH_NPE] = {0}, pe = 0;
        for (int gp = 0; gp < r->ngp; gp++) {
            double dN[TH_NPE][3], J[3][3], x[3] = {0, 0, 0};
            const double *N = r->N + n * gp;
            tet_shape(s->type, r->L[gp], NULL, dN);
            double det = tet_jacobian(s->type, (const double (*)[3])X, (const double (*)[3])dN, J, NULL) * r->w[gp];
            for (int a = 0; a < n; a++)
                for (int k = 0; k < 3; k++) x[k] += N[a] * X[a][k];
            double dx = x[0] - p[0], dy = x[1] - p[1], d = p[2] - x[2], r2 = dx * dx + dy * dy;
            if (d < 0 || r2 > rcut * rcut || d > dcut) continue;
            double q = amp * exp(-2 * r2 / (R * R)) * exp(-d / D);
            for (int a = 0; a < n; a++) vec[a] += q * N[a] * det;
            pe += q * det;
        }
        if (pe > 0) {
            if (!add_source(s, e, vec)) {
                snprintf(err, errlen, "out of memory");
                return false;
            }
            total += pe;
        }
    }
    for (int e = 0; e < m->nelems && !s->type; e++) {
        if (m->active && !m->active[e]) continue;
        double X[8][3], lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
        element_coords(m, 8, e, X);
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++) lo[k] = fmin(lo[k], X[a][k]), hi[k] = fmax(hi[k], X[a][k]);
        if (lo[0] > p[0] + rcut || hi[0] < p[0] - rcut || lo[1] > p[1] + rcut || hi[1] < p[1] - rcut || lo[2] > p[2] || hi[2] < p[2] - dcut) continue;
        double vec[8] = {0}, pe = 0;
        for (int gp = 0; gp < 8; gp++) {
            double N[8], dN[8][3], J[3][3], x[3] = {0, 0, 0};
            hex8_shape(HEX8_XI[gp][0] * GPT, HEX8_XI[gp][1] * GPT, HEX8_XI[gp][2] * GPT, N, dN);
            double det = hex8_jacobian(X, dN, J, NULL);
            for (int a = 0; a < 8; a++)
                for (int k = 0; k < 3; k++) x[k] += N[a] * X[a][k];
            double dx = x[0] - p[0], dy = x[1] - p[1], d = p[2] - x[2], r2 = dx * dx + dy * dy;
            if (d < 0 || r2 > rcut * rcut || d > dcut) continue;
            double q = amp * exp(-2 * r2 / (R * R)) * exp(-d / D);
            for (int a = 0; a < 8; a++) vec[a] += q * N[a] * det;
            pe += q * det;
        }
        if (pe > 0) {
            if (!add_source(s, e, vec)) {
                snprintf(err, errlen, "out of memory");
                return false;
            }
            total += pe;
        }
    }
    if (total > 0) {
        s->src_power = total;
        s->src_scale = s->opt.raw_source ? 1 : ms->power / total;
    } else {
        /* the Gaussian falls between integration points: deposit its power in the element under the source point */
        int best = -1;
        double zp = p[2] - 1e-9 * fmax(1.0, fabs(p[2]));
        for (int e = 0; e < m->nelems && best < 0; e++) {
            if (m->active && !m->active[e]) continue;
            double X[TH_NPE][3], lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
            element_coords(m, s->npe, e, X);
            for (int a = 0; a < s->npe; a++)
                for (int k = 0; k < 3; k++) lo[k] = fmin(lo[k], X[a][k]), hi[k] = fmax(hi[k], X[a][k]);
            if (p[0] >= lo[0] && p[0] <= hi[0] && p[1] >= lo[1] && p[1] <= hi[1] && zp >= lo[2] && zp <= hi[2]) best = e;
        }
        if (best >= 0) {
            Geom local;
            const Geom *g = geom_of(s, m, best, &local);
            double vec[TH_NPE];
            for (int a = 0; a < s->npe; a++) vec[a] = ms->power * g->RS[a] / g->vol;
            if (!add_source(s, best, vec)) {
                snprintf(err, errlen, "out of memory");
                return false;
            }
            s->src_power = ms->power, s->src_scale = 1;
            st->source_fallback = true;
        } else {
            st->source_missed = true;
        }
    }
    st->source_power_mesh = s->src_power;
    st->source_scale = s->src_scale;
    return true;
}

/* ---- faces ----------------------------------------------------------------------------------------
 * A boundary face as the face loops see it: its nodes (element-local), the integrals of Nq Nr and of Nq over it, its area
 * and the points of its radiation rule (shape values, and weights times the area element). A hex8 face points into the
 * element's cached geometry; a tetrahedral face (three or six nodes, curved for tet10) is integrated here with the
 * collapsed Gauss rule of its element kind. */
typedef struct {
    int nfn, npts;
    const int *fn;
    const double *F, *Fv; /* nfn x nfn, nfn */
    double area;
    const double *rN, *rw; /* npts x nfn, npts */
    int idx[TH_NFN];
    double Fs[TH_NFN * TH_NFN], Fvs[TH_NFN], rNs[TH_FGP * TH_NFN], rws[TH_FGP];
} FaceView;

static void tet_face_view(int type, const double *xyz, const int *cn, int face, FaceView *v) {
    const TetRule *r = &TET_RULE[type];
    int nfn = tet_face_nodes(type, face, v->idx);
    double F[TH_NFN][3];
    for (int q = 0; q < nfn; q++)
        for (int k = 0; k < 3; k++) F[q][k] = xyz[3 * (size_t)cn[v->idx[q]] + k];
    memset(v->Fs, 0, sizeof v->Fs), memset(v->Fvs, 0, sizeof v->Fvs);
    v->area = 0;
    for (int p = 0; p < r->nfgp; p++) {
        double *N = v->rNs + nfn * p, nda[3];
        tet_face_shape(nfn, (const double (*)[3])F, r->fs[p], N, nda);
        double wa = r->fw[p] * sqrt(nda[0] * nda[0] + nda[1] * nda[1] + nda[2] * nda[2]);
        v->rws[p] = wa;
        v->area += wa;
        for (int q = 0; q < nfn; q++) {
            v->Fvs[q] += wa * N[q];
            for (int t = 0; t < nfn; t++) v->Fs[nfn * q + t] += wa * N[q] * N[t];
        }
    }
    v->nfn = nfn, v->npts = r->nfgp, v->fn = v->idx, v->F = v->Fs, v->Fv = v->Fvs, v->rN = v->rNs, v->rw = v->rws;
}

static void face_view(const ThermalSolver *s, const ThermalModel *m, int e, const Geom *g, int face, FaceView *v) {
    if (s->type) {
        tet_face_view(s->type, m->xyz, m->conn + (size_t)s->npe * e, face, v);
        return;
    }
    v->nfn = 4, v->npts = 9, v->fn = HEX8_FACE_NODES[face];
    v->F = g->F[face], v->Fv = g->Fv[face], v->area = g->area[face];
    v->rN = &g->rad_N[0][0], v->rw = g->rad_w[face];
}

/* ---- element system ------------------------------------------------------------------------------ */

/* the mean of a tetrahedron's temperature field: its integral over the element divided by the volume */
static double tet_mean(const ThermalSolver *s, const Geom *g, const double *Te) {
    double sum = 0;
    for (int gp = 0; gp < s->ngp; gp++) {
        const double *Ng = s->gpN + s->npe * gp;
        double tg = 0;
        for (int a = 0; a < s->npe; a++) tg += Ng[a] * Te[a];
        sum += g->detw[gp] * tg;
    }
    return sum / g->vol;
}

static void eval_coefficients(ThermalSolver *s, const StepCtx *c, int e, const Geom *g) {
    const ThermalModel *m = c->m;
    const int *cn = m->conn + (size_t)s->npe * e;
    double t0 = 0, t1 = 0;
    if (!s->type) {
        for (int a = 0; a < 8; a++) t0 += c->T0[cn[a]], t1 += c->T1[cn[a]];
        t0 /= 8, t1 /= 8;
    } else {
        double T0e[TH_NPE], T1e[TH_NPE];
        for (int a = 0; a < s->npe; a++) T0e[a] = c->T0[cn[a]], T1e[a] = c->T1[cn[a]];
        t0 = tet_mean(s, g, T0e), t1 = tet_mean(s, g, T1e);
    }
    const ThermalMaterial *mt = &m->mat[m->elem_mat ? m->elem_mat[e] : 0];
    double tm = 0.5 * (t0 + t1);
    s->coef[3 * (size_t)e] = thermal_table_eval(&mt->k, t1);
    /* secant capacity (H(T1) - H(T0)) / (T1 - T0): the discrete stored energy of the step is then exactly the
     * enthalpy change, which is what carries the latent heat without counting it twice. element_capacity restores
     * the older rho cp at the mean temperature. */
    s->coef[3 * (size_t)e + 1] = s->opt.element_capacity ? thermal_table_eval(&mt->rho, tm) * thermal_table_eval(&mt->cp, tm)
                                                         : thermal_secant_capacity(mt, t0, t1);
    s->coef[3 * (size_t)e + 2] = thermal_table_eval(&mt->k, t0);
    for (int k = s->face_start[e]; k < s->face_start[e + 1]; k++) {
        int fi = s->face_list[k];
        const ThermalFace *f = &m->faces[fi];
        double *fh = s->face_h + FACE_COEFFS * (size_t)fi;
        double h1 = 0, h0 = 0, a1 = f->ambient, a0 = f->ambient;
        if (f->kind == THERMAL_CONVECTION) {
            h1 = h0 = f->value;
        } else if (f->kind == THERMAL_RADIATION) {
            /* Newton tangent and flux at every face point, never at the face mean. At convergence the nodal
             * load is integral Ni eps sigma (T^4 - Ta^4) dA, with the same rule (3x3 on hex8 faces, the face rule of a
             * tetrahedron) used for its tangent and ledger. */
            FaceView fv;
            face_view(s, m, e, g, f->face, &fv);
            const int *fn = fv.fn;
            int nf = fv.nfn;
            double *tg = fh, *ld = fh + nf * nf, *old = ld + nf; /* tangent, linearised load, old outward flux */
            double Ta4 = pow(f->ambient,4), es = f->value * THERMAL_SIGMA;
            memset(fh,0,FACE_COEFFS * sizeof(double));
            for (int gp = 0; gp < fv.npts; gp++) {
                const double *N = fv.rN + nf * gp;
                double t1 = 0, t0 = 0;
                for (int q = 0; q < nf; q++) t1 += N[q] * c->T1[cn[fn[q]]], t0 += N[q] * c->T0[cn[fn[q]]];
                /* Positive temperatures are physical; retain the old 1 K tangent safeguard for a cold iterate. */
                double h = 4 * es * pow(fmax(t1,1.0),3);
                double q1 = es * (pow(t1,4) - Ta4), q0 = es * (pow(t0,4) - Ta4), w = fv.rw[gp];
                for (int a = 0; a < nf; a++) {
                    ld[a] += w * N[a] * (h * t1 - q1);
                    old[a] += w * N[a] * q0;
                    for (int b = 0; b < nf; b++) tg[nf*a+b] += w * h * N[a] * N[b];
                }
            }
            continue;
        }
        fh[0] = h1, fh[1] = a1, fh[2] = h0, fh[3] = a0;
    }
}

/* conduction matrix  Kc_ab = integral grad Na . K(T) grad Nb dV  at the nodal temperatures Te (npe x npe).
 * THERMAL_PROP_QUADRATURE evaluates K at every Gauss point from the temperature interpolated there; the cached
 * Laplacian g->K is still used whenever the conductivity is a single isotropic constant, where it is exact. */
static void conduction_matrix(const ThermalSolver *s, const ThermalMaterial *mt, const Geom *g, const double *Te, double kelem, double *Kc) {
    int n = s->npe, nn2 = n * n;
    bool aniso = thermal_is_anisotropic(mt);
    bool varying = mt->k.n > 1 || (aniso && (mt->k2.n > 1 || mt->k3.n > 1));
    if (s->opt.property_eval == THERMAL_PROP_ELEMENT && !aniso) {
        for (int i = 0; i < nn2; i++) Kc[i] = kelem * g->K[i];
        return;
    }
    if (!aniso && !varying) {
        double kv = thermal_table_eval(&mt->k, Te[0]); /* constant table: any temperature gives the same value */
        for (int i = 0; i < nn2; i++) Kc[i] = kv * g->K[i];
        return;
    }
    for (int i = 0; i < nn2; i++) Kc[i] = 0;
    if (s->opt.property_eval == THERMAL_PROP_ELEMENT) { /* anisotropic, one tensor per element */
        double Tm = 0, K3[9];
        if (!s->type)
            for (int a = 0; a < 8; a++) Tm += 0.125 * Te[a];
        else Tm = tet_mean(s, g, Te);
        thermal_conductivity(mt, Tm, K3);
        for (int gp = 0; gp < s->ngp; gp++) {
            const double(*B)[3] = g->dNdx[gp];
            double w = g->detw[gp];
            for (int a = 0; a < n; a++)
                for (int b = 0; b < n; b++) {
                    double v = 0;
                    for (int i = 0; i < 3; i++)
                        for (int j = 0; j < 3; j++) v += B[a][i] * K3[3 * i + j] * B[b][j];
                    Kc[n * a + b] += w * v;
                }
        }
        return;
    }
    for (int gp = 0; gp < s->ngp; gp++) {
        const double *Ng = s->gpN + n * gp;
        double Tg = 0;
        for (int a = 0; a < n; a++) Tg += Ng[a] * Te[a];
        const double(*B)[3] = g->dNdx[gp];
        double w = g->detw[gp];
        if (!aniso) {
            double kv = w * thermal_table_eval(&mt->k, Tg);
            for (int a = 0; a < n; a++)
                for (int b = 0; b < n; b++) Kc[n * a + b] += kv * (B[a][0] * B[b][0] + B[a][1] * B[b][1] + B[a][2] * B[b][2]);
        } else {
            double K3[9];
            thermal_conductivity(mt, Tg, K3);
            for (int i = 0; i < 9; i++) K3[i] *= w;
            for (int a = 0; a < n; a++) {
                double KB[3];
                for (int i = 0; i < 3; i++) KB[i] = K3[3 * i] * B[a][0] + K3[3 * i + 1] * B[a][1] + K3[3 * i + 2] * B[a][2];
                for (int b = 0; b < n; b++) Kc[n * a + b] += KB[0] * B[b][0] + KB[1] * B[b][1] + KB[2] * B[b][2];
            }
        }
    }
}

/* capacity of the step. Lumped or consistent; the coefficient is the secant capacity (H(T1) - H(T0)) / (T1 - T0).
 * Consistent, and lumped by row sums (hex8, tet4): evaluated at each Gauss point, so that
 *     sum_a CL_a (T1_a - T0_a) = sum_gp w_gp (H(T1_gp) - H(T0_gp))
 * exactly (row-sum lumping uses sum_b Nb = 1). The discrete stored energy of the step is therefore the Gauss
 * quadrature of the enthalpy change, which is what keeps latent heat consistent. Lumped tet10 (HRZ, a nodal
 * quadrature with the weights ML): evaluated at each node, so that sum_a CL_a (T1_a - T0_a) = sum_a ML_a (H(T1_a) -
 * H(T0_a)) exactly, the same identity for that quadrature. */
static void capacity_matrix(const ThermalSolver *s, const ThermalMaterial *mt, const Geom *g, const double *T0e, const double *T1e, double celem,
                            double *CL, double *CC) {
    int n = s->npe;
    bool per_gp = s->opt.property_eval == THERMAL_PROP_QUADRATURE && !s->opt.element_capacity && !linear_enthalpy(mt);
    if (!per_gp) {
        if (!s->opt.element_capacity && linear_enthalpy(mt)) celem = mt->rho.v[0] * mt->cp.v[0];
        for (int a = 0; a < n; a++) CL[a] = celem * g->ML[a];
        if (CC)
            for (int i = 0; i < n * n; i++) CC[i] = celem * g->M[i];
        return;
    }
    for (int a = 0; a < n; a++) CL[a] = 0;
    if (s->nodal_lump)
        for (int a = 0; a < n; a++) CL[a] = g->ML[a] * thermal_secant_capacity(mt, T0e[a], T1e[a]);
    if (s->nodal_lump && !CC) return;
    if (CC)
        for (int i = 0; i < n * n; i++) CC[i] = 0;
    for (int gp = 0; gp < s->ngp; gp++) {
        const double *Ng = s->gpN + n * gp;
        double t0 = 0, t1 = 0;
        for (int a = 0; a < n; a++) t0 += Ng[a] * T0e[a], t1 += Ng[a] * T1e[a];
        double cw = g->detw[gp] * thermal_secant_capacity(mt, t0, t1);
        for (int a = 0; a < n; a++) {
            if (!s->nodal_lump) CL[a] += cw * Ng[a];
            if (CC)
                for (int b = 0; b < n; b++) CC[n * a + b] += cw * Ng[a] * Ng[b];
        }
    }
}

/* ---- advection ------------------------------------------------------------------------------------------------ */

static bool advected(const ThermalModel *m, int e) { return m->velocity && (!m->advect || m->advect[e]); }

static double advected_rho_cp(const ThermalMaterial *mt) { return mt->rho.v[0] * mt->cp.v[0]; } /* constant by validation */

/* the SUPG parameter of an element (see ThermalOptions): independent of the time step by design */
static double supg_tau(const ThermalSolver *s, const ThermalMaterial *mt, const Geom *g, const double ue[8][3], const double T1e[8]) {
    if (s->opt.advection_stabilization == THERMAL_STAB_NONE) return 0;
    double uc[3] = {0, 0, 0};
    for (int a = 0; a < 8; a++)
        for (int k = 0; k < 3; k++) uc[k] += 0.125 * ue[a][k];
    double un = sqrt(uc[0] * uc[0] + uc[1] * uc[1] + uc[2] * uc[2]);
    if (!(un > 0)) return 0;
    double sum = 0;
    for (int a = 0; a < 8; a++) sum += fabs(uc[0] * g->Bc[a][0] + uc[1] * g->Bc[a][1] + uc[2] * g->Bc[a][2]);
    if (!(sum > 0)) return 0;
    double h = 2 * un / sum, Tm = 0, K3[9];
    for (int a = 0; a < 8; a++) Tm += 0.125 * T1e[a];
    thermal_conductivity(mt, Tm, K3);
    double ku = 0; /* conductivity along the flow */
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) ku += uc[i] * K3[3 * i + j] * uc[j];
    ku /= un * un;
    double alpha = ku / advected_rho_cp(mt), a1 = 2 * un / h, a2 = 12 * alpha / (h * h); /* 3 * (4 alpha / h^2) */
    return 1.0 / sqrt(a1 * a1 + a2 * a2);
}

/* advection, SUPG capacity and SUPG source terms of one advected element (theta rule, lumped Galerkin capacity kept in
 * the caller) */
static void advection_terms(const ThermalSolver *s, const StepCtx *c, int e, const Geom *g, const ThermalMaterial *mt, const double T0e[8],
                            const double T1e[8], double Ae[64], double be[8]) {
    const ThermalModel *m = c->m;
    const int *cn = m->conn + 8 * (size_t)e;
    double ue[8][3];
    for (int a = 0; a < 8; a++)
        for (int k = 0; k < 3; k++) ue[a][k] = m->velocity[3 * (size_t)cn[a] + k];
    double rc = advected_rho_cp(mt), tau = supg_tau(s, mt, g, ue, T1e), th = c->theta, idt = c->steady ? 0 : 1.0 / c->dt;
    double q = m->elem_source ? m->elem_source[e] : 0;
    for (int gp = 0; gp < 8; gp++) {
        const double *N = GP_N[gp];
        const double(*B)[3] = g->dNdx[gp];
        double w = g->detw[gp], u[3] = {0, 0, 0};
        for (int b = 0; b < 8; b++)
            for (int k = 0; k < 3; k++) u[k] += N[b] * ue[b][k];
        double adv[8], gT0 = 0, T0g = 0;
        for (int a = 0; a < 8; a++) {
            adv[a] = u[0] * B[a][0] + u[1] * B[a][1] + u[2] * B[a][2];
            gT0 += adv[a] * T0e[a];
            T0g += N[a] * T0e[a];
        }
        for (int a = 0; a < 8; a++) {
            double wa = w * rc * (N[a] + tau * adv[a]); /* Petrov-Galerkin weight of row a */
            for (int b = 0; b < 8; b++) Ae[8 * a + b] += th * wa * adv[b];
            if (!c->steady) {
                double ws = w * rc * tau * adv[a] * idt; /* the streamline part of the capacity term (consistent SUPG) */
                for (int b = 0; b < 8; b++) Ae[8 * a + b] += ws * N[b];
                be[a] += ws * T0g;
                if (th < 1) be[a] -= (1 - th) * wa * gT0;
            }
            if (q != 0 && tau > 0) be[a] += w * tau * adv[a] * q;
        }
    }
}

/* weak inflow on an open face where u.n < 0: rho cp |u.n| (T_ambient - T); nothing where the fluid leaves */
static void open_face_terms(const StepCtx *c, int e, const Geom *g, const ThermalMaterial *mt, const ThermalFace *f, const double T0e[8], double Ae[64],
                            double be[8]) {
    const ThermalModel *m = c->m;
    const int *cn = m->conn + 8 * (size_t)e, *fn = HEX8_FACE_NODES[f->face];
    const double *nrm = g->face_n[f->face];
    double rc = advected_rho_cp(mt), th = c->theta;
    for (int gq = 0; gq < 4; gq++) {
        const double *Nq = g->face_N[gq];
        double u[3] = {0, 0, 0}, T0q = 0;
        for (int q = 0; q < 4; q++) {
            for (int k = 0; k < 3; k++) u[k] += Nq[q] * m->velocity[3 * (size_t)cn[fn[q]] + k];
            T0q += Nq[q] * T0e[fn[q]];
        }
        double un = u[0] * nrm[0] + u[1] * nrm[1] + u[2] * nrm[2];
        if (!(un < 0)) continue;
        double coef = rc * (-un) * g->face_w[f->face][gq];
        for (int q = 0; q < 4; q++) {
            for (int r = 0; r < 4; r++) Ae[8 * fn[q] + fn[r]] += th * coef * Nq[q] * Nq[r];
            be[fn[q]] += th * coef * f->ambient * Nq[q];
            if (!c->steady && th < 1) be[fn[q]] += (1 - th) * coef * (f->ambient - T0q) * Nq[q];
        }
    }
}

static void element_system(const ThermalSolver *s, const StepCtx *c, int e, const Geom *g, const double *T0e, double *Ae, double *be) {
    const ThermalModel *m = c->m;
    const ThermalMaterial *mt = &m->mat[m->elem_mat ? m->elem_mat[e] : 0];
    int n = s->npe;
    const int *cn = m->conn + (size_t)n * e;
    double T1e[TH_NPE];
    for (int a = 0; a < n; a++) T1e[a] = c->T1[cn[a]];
    double kelem = s->coef[3 * (size_t)e], rc = s->coef[3 * (size_t)e + 1], k0elem = s->coef[3 * (size_t)e + 2], th = c->theta;
    conduction_matrix(s, mt, g, T1e, kelem, Ae);
    for (int i = 0; i < n * n; i++) Ae[i] *= th;
    for (int a = 0; a < n; a++) be[a] = 0;
    if (!c->steady) {
        double CL[TH_NPE], CC[TH_NPE * TH_NPE];
        capacity_matrix(s, mt, g, T0e, T1e, rc, CL, s->opt.consistent_capacity ? CC : NULL);
        double idt = 1.0 / c->dt;
        if (s->opt.consistent_capacity) {
            for (int a = 0; a < n; a++)
                for (int b = 0; b < n; b++) {
                    Ae[n * a + b] += idt * CC[n * a + b];
                    be[a] += idt * CC[n * a + b] * T0e[b];
                }
        } else {
            for (int a = 0; a < n; a++) {
                Ae[(n + 1) * a] += idt * CL[a];
                be[a] += idt * CL[a] * T0e[a];
            }
        }
        if (th < 1) {
            double K0[TH_NPE * TH_NPE];
            conduction_matrix(s, mt, g, T0e, k0elem, K0);
            for (int a = 0; a < n; a++) {
                double s0 = 0;
                for (int b = 0; b < n; b++) s0 += K0[n * a + b] * T0e[b];
                be[a] -= (1 - th) * s0;
            }
        }
    }
    if (advected(m, e)) advection_terms(s, c, e, g, mt, T0e, T1e, Ae, be); /* hexahedra only (thermal_step refuses the rest) */
    if (m->elem_source && m->elem_source[e] != 0)
        for (int a = 0; a < n; a++) be[a] += m->elem_source[e] * g->RS[a];
    if (s->src_slot[e] >= 0)
        for (int a = 0; a < n; a++) be[a] += s->src_scale * s->src_vec[(size_t)n * s->src_slot[e] + a];
    for (int kf = s->face_start[e]; kf < s->face_start[e + 1]; kf++) {
        int fi = s->face_list[kf];
        const ThermalFace *f = &m->faces[fi];
        if (f->kind == THERMAL_OPEN) {
            open_face_terms(c, e, g, mt, f, T0e, Ae, be);
            continue;
        }
        FaceView fv;
        face_view(s, m, e, g, f->face, &fv);
        const int *fn = fv.fn;
        int nf = fv.nfn;
        if (f->point && !s->type) { /* flux or convection that varies over a voxel face: its 2 x 2 rule point by point */
            for (int gq = 0; gq < 4; gq++) {
                const double *Nq = g->face_N[gq];
                double w = g->face_w[f->face][gq], vq = f->value * f->point[gq];
                if (f->kind == THERMAL_FLUX) {
                    for (int q = 0; q < 4; q++) be[fn[q]] += vq * Nq[q] * w;
                    continue;
                }
                double taq = f->point[4 + gq], t0q = 0;
                for (int r = 0; r < 4; r++) t0q += Nq[r] * T0e[fn[r]];
                for (int q = 0; q < 4; q++) {
                    for (int r = 0; r < 4; r++) Ae[n * fn[q] + fn[r]] += th * vq * Nq[q] * Nq[r] * w;
                    be[fn[q]] += th * vq * taq * Nq[q] * w;
                    if (!c->steady && th < 1) be[fn[q]] += (1 - th) * vq * (taq - t0q) * Nq[q] * w;
                }
            }
            continue;
        }
        if (f->point) { /* the same on a tetrahedral face, at the points of its rule (shape values and weights of the view) */
            int np = fv.npts;
            for (int p = 0; p < np; p++) {
                const double *Np = fv.rN + nf * p;
                double w = fv.rw[p], vq = f->value * f->point[p];
                if (f->kind == THERMAL_FLUX) {
                    for (int q = 0; q < nf; q++) be[fn[q]] += vq * Np[q] * w;
                    continue;
                }
                double taq = f->point[np + p], t0q = 0;
                for (int r = 0; r < nf; r++) t0q += Np[r] * T0e[fn[r]];
                for (int q = 0; q < nf; q++) {
                    for (int r = 0; r < nf; r++) Ae[n * fn[q] + fn[r]] += th * vq * Np[q] * Np[r] * w;
                    be[fn[q]] += th * vq * taq * Np[q] * w;
                    if (!c->steady && th < 1) be[fn[q]] += (1 - th) * vq * (taq - t0q) * Np[q] * w;
                }
            }
            continue;
        }
        if (f->kind == THERMAL_FLUX) {
            for (int q = 0; q < nf; q++) be[fn[q]] += f->value * fv.Fv[q];
            continue;
        }
        const double *fh = s->face_h + FACE_COEFFS * (size_t)fi;
        if (f->kind == THERMAL_RADIATION) {
            for (int q = 0; q < nf; q++) {
                for (int r = 0; r < nf; r++) Ae[n * fn[q] + fn[r]] += th * fh[nf*q+r];
                be[fn[q]] += th * fh[nf*nf+q];
                if (!c->steady && th < 1) be[fn[q]] -= (1-th) * fh[nf*nf+nf+q];
            }
            continue;
        }
        for (int q = 0; q < nf; q++) {
            for (int r = 0; r < nf; r++) Ae[n * fn[q] + fn[r]] += th * fh[0] * fv.F[nf * q + r];
            be[fn[q]] += th * fh[0] * fh[1] * fv.Fv[q];
            if (!c->steady && th < 1) {
                double s0 = 0;
                for (int r = 0; r < nf; r++) s0 += fv.F[nf * q + r] * T0e[fn[r]];
                be[fn[q]] += (1 - th) * fh[2] * (fh[3] * fv.Fv[q] - s0);
            }
        }
    }
}

/* finite-conductance interfaces: for a pair (a, b) with conductance h and nodal area A the exchange is
 * Q_a = h A (T_b - T_a), so the pair adds the symmetric positive-semidefinite block h A [[1,-1],[-1,1]].
 * Assembled sequentially after the coloured element passes (few pairs, and they may join any two nodes). */
static void assemble_interfaces(ThermalSolver *s, const StepCtx *c) {
    const ThermalModel *m = c->m;
    double th = c->theta;
    for (int i = 0; i < m->ninterface; i++) {
        const ThermalInterfaceNode *it = &m->interfaces[i];
        int na = it->node_a, nb = it->node_b;
        if (!s->node_active[na] || !s->node_active[nb]) continue; /* a side that is not yet built exchanges nothing */
        double g = it->conductance * it->area;
        if (!(g > 0)) continue;
        int q[2] = {s->eq[na], s->eq[nb]};
        int nd[2] = {na, nb};
        bool freev[2] = {!(m->fixed && m->fixed[na]), !(m->fixed && m->fixed[nb])};
        double T0[2] = {c->T0[na], c->T0[nb]};
        double blk[2][2] = {{th * g, -th * g}, {-th * g, th * g}};
        for (int a = 0; a < 2; a++) {
            if (!freev[a] || q[a] < 0) continue;
            double rhs = 0;
            if (!c->steady && th < 1) rhs -= (1 - th) * (a == 0 ? g * (T0[0] - T0[1]) : g * (T0[1] - T0[0]));
            for (int b = 0; b < 2; b++) {
                if (freev[b] && q[b] >= 0) {
                    int64_t kk = csr_find(&s->A, q[a], q[b]);
                    if (kk >= 0) s->A.val[kk] += blk[a][b];
                } else {
                    rhs -= blk[a][b] * m->fixed_T[nd[b]];
                }
            }
            s->rhs[q[a]] += rhs;
        }
    }
}

static void assemble_range(void *vctx, int begin, int end, int tid) {
    (void)tid;
    StepCtx *c = vctx;
    ThermalSolver *s = c->s;
    const ThermalModel *m = c->m;
    int n = s->npe;
    for (int idx = begin; idx < end; idx++) {
        int e = c->order[idx];
        if (m->active && !m->active[e]) continue;
        Geom local;
        const Geom *g = geom_of(s, m, e, &local);
        eval_coefficients(s, c, e, g);
        const int *cn = m->conn + (size_t)n * e;
        double T0e[TH_NPE], Ae[TH_NPE * TH_NPE], be[TH_NPE];
        bool freev[TH_NPE];
        for (int a = 0; a < n; a++) T0e[a] = c->T0[cn[a]], freev[a] = !(m->fixed && m->fixed[cn[a]]);
        element_system(s, c, e, g, T0e, Ae, be);
        scatter_element(s, m, e, cn, freev, Ae, be);
    }
}

/* one element's share of energy_pass: its residual A T1 - b into s->res, and its energies added to *E in the order of
 * the element loop. With st, the group sums are accumulated as well; without (the parallel pass of a tetrahedral mesh,
 * *E then this element's own), each face's heat is written to s->face_q for the reduction in element order. */
static void element_energy(ThermalSolver *s, const StepCtx *c, int e, ThermalStepStats *st, EnergySums *E) {
    const ThermalModel *m = c->m;
    int npe = s->npe;
    double w = c->steady ? 1 : c->dt, th = c->theta;
    Geom local;
    const Geom *g = geom_of(s, m, e, &local);
    const int *cn = m->conn + (size_t)npe * e;
    double T0e[TH_NPE], T1e[TH_NPE], Ae[TH_NPE * TH_NPE], be[TH_NPE];
    for (int a = 0; a < npe; a++) T0e[a] = c->T0[cn[a]], T1e[a] = c->T1[cn[a]];
    element_system(s, c, e, g, T0e, Ae, be);
    for (int a = 0; a < npe; a++) {
        double r = -be[a];
        for (int b = 0; b < npe; b++) r += Ae[npe * a + b] * T1e[b];
        s->res[cn[a]] += r;
    }
    double rc = s->coef[3 * (size_t)e + 1];
    const ThermalMaterial *mt = &m->mat[m->elem_mat ? m->elem_mat[e] : 0];
    if (!c->steady) {
        double CL[TH_NPE], CC[TH_NPE * TH_NPE];
        capacity_matrix(s, mt, g, T0e, T1e, rc, CL, s->opt.consistent_capacity ? CC : NULL);
        double e_stored = 0;
        if (s->opt.consistent_capacity) {
            for (int a = 0; a < npe; a++)
                for (int b = 0; b < npe; b++) e_stored += CC[npe * a + b] * (T1e[b] - T0e[b]);
        } else {
            for (int a = 0; a < npe; a++) e_stored += CL[a] * (T1e[a] - T0e[a]);
        }
        E->stored += e_stored;
        int sg = m->elem_group ? m->elem_group[e] : -1;
        if (st && sg >= 0 && sg < THERMAL_MAX_GROUPS) st->group_stored[sg] += e_stored;
        /* independent measure: the enthalpy H(T) integrated over the element by the same rule as the capacity (the
         * Gauss points; the nodes with their HRZ weights for a lumped tet10), with no reference to the capacity matrix
         * that was assembled. Agreement is evidence of energy conservation; a small linear-system residual on its own
         * is not. */
        bool nodal = s->nodal_lump && !s->opt.consistent_capacity;
        if (linear_enthalpy(mt)) { /* H = rho cp T: the Gauss sum collapses onto the cached row sums (the lumped weights) */
            double rcp = mt->rho.v[0] * mt->cp.v[0];
            const double *W = nodal ? g->ML : g->RS;
            for (int a = 0; a < npe; a++) E->enthalpy += rcp * W[a] * (T1e[a] - T0e[a]);
        } else if (nodal) {
            for (int a = 0; a < npe; a++) E->enthalpy += g->ML[a] * (thermal_enthalpy(mt, T1e[a]) - thermal_enthalpy(mt, T0e[a]));
        } else {
            for (int gp = 0; gp < s->ngp; gp++) {
                const double *Ng = s->gpN + npe * gp;
                double t0 = 0, t1 = 0;
                for (int a = 0; a < npe; a++) t0 += Ng[a] * T0e[a], t1 += Ng[a] * T1e[a];
                E->enthalpy += g->detw[gp] * (thermal_enthalpy(mt, t1) - thermal_enthalpy(mt, t0));
            }
        }
    }
    if (s->any_phase)
        for (int gp = 0; gp < s->ngp; gp++) {
            const double *Ng = s->gpN + npe * gp;
            double t1 = 0;
            for (int a = 0; a < npe; a++) t1 += Ng[a] * T1e[a];
            E->liquid += g->detw[gp] * thermal_liquid_fraction(mt, t1);
        }
    if (advected(m, e)) { /* hexahedra only */
        /* the Galerkin part only: the streamline terms sum to zero over the element's nodes */
        double rcA = advected_rho_cp(mt), adv = 0;
        for (int gp = 0; gp < 8; gp++) {
            double u[3] = {0, 0, 0}, g1[3] = {0, 0, 0}, g0[3] = {0, 0, 0};
            for (int b = 0; b < 8; b++)
                for (int k = 0; k < 3; k++) {
                    u[k] += GP_N[gp][b] * m->velocity[3 * (size_t)cn[b] + k];
                    g1[k] += g->dNdx[gp][b][k] * T1e[b];
                    g0[k] += g->dNdx[gp][b][k] * T0e[b];
                }
            double d1 = u[0] * g1[0] + u[1] * g1[1] + u[2] * g1[2], d0 = u[0] * g0[0] + u[1] * g0[1] + u[2] * g0[2];
            adv += g->detw[gp] * rcA * (c->steady ? d1 : th * d1 + (1 - th) * d0);
        }
        double ea = -w * adv;
        E->advection += ea;
        int ag = m->elem_group ? m->elem_group[e] : -1;
        if (st && ag >= 0 && ag < THERMAL_MAX_GROUPS) st->group_advection[ag] += ea;
    }
    double e_source = 0;
    if (m->elem_source) e_source += w * m->elem_source[e] * g->vol;
    if (s->src_slot[e] >= 0)
        for (int a = 0; a < npe; a++) e_source += w * s->src_scale * s->src_vec[(size_t)npe * s->src_slot[e] + a];
    E->source += e_source;
    int eg = m->elem_group ? m->elem_group[e] : -1;
    if (st && eg >= 0 && eg < THERMAL_MAX_GROUPS) st->group_source[eg] += e_source;
    for (int kf = s->face_start[e]; kf < s->face_start[e + 1]; kf++) {
        int fi = s->face_list[kf];
        const ThermalFace *f = &m->faces[fi];
        int fg = m->face_group ? m->face_group[fi] : -1;
        if (f->kind == THERMAL_OPEN) { /* hexahedra only */
            const int *fn = HEX8_FACE_NODES[f->face];
            double rcA = advected_rho_cp(mt), e_in = 0;
            for (int gq = 0; gq < 4; gq++) {
                const double *Nq = g->face_N[gq], *nrm = g->face_n[f->face];
                double u[3] = {0, 0, 0}, T1q = 0, T0q = 0;
                for (int q = 0; q < 4; q++) {
                    for (int k = 0; k < 3; k++) u[k] += Nq[q] * m->velocity[3 * (size_t)cn[fn[q]] + k];
                    T1q += Nq[q] * T1e[fn[q]], T0q += Nq[q] * T0e[fn[q]];
                }
                double un = u[0] * nrm[0] + u[1] * nrm[1] + u[2] * nrm[2], Tq = c->steady ? T1q : th * T1q + (1 - th) * T0q;
                double flux = w * rcA * un * g->face_w[f->face][gq];
                if (un < 0) {
                    e_in += -flux * (f->ambient - Tq);
                    E->enth_in += -flux * f->ambient;
                } else {
                    E->enth_out += flux * Tq;
                }
            }
            E->inflow += e_in;
            if (st && fg >= 0 && fg < THERMAL_MAX_GROUPS) st->group_inflow[fg] += e_in;
            continue;
        }
        FaceView fv;
        face_view(s, m, e, g, f->face, &fv);
        const int *fn = fv.fn;
        int nf = fv.nfn;
        double qf;
        if (f->point && !s->type) { /* varying over a voxel face: the same 2 x 2 rule as its assembly */
            qf = 0;
            for (int gq = 0; gq < 4; gq++) {
                const double *Nq = g->face_N[gq];
                double jw = g->face_w[f->face][gq], vq = f->value * f->point[gq];
                if (f->kind == THERMAL_FLUX) {
                    qf += w * vq * jw;
                    continue;
                }
                double t1q = 0, t0q = 0, taq = f->point[4 + gq];
                for (int r = 0; r < 4; r++) t1q += Nq[r] * T1e[fn[r]], t0q += Nq[r] * T0e[fn[r]];
                qf += w * th * vq * (taq - t1q) * jw;
                if (!c->steady && th < 1) qf += w * (1 - th) * vq * (taq - t0q) * jw;
            }
        } else if (f->point) { /* varying over a tetrahedral face: the same points as its assembly */
            int np = fv.npts;
            qf = 0;
            for (int p = 0; p < np; p++) {
                const double *Np = fv.rN + nf * p;
                double jw = fv.rw[p], vq = f->value * f->point[p];
                if (f->kind == THERMAL_FLUX) {
                    qf += w * vq * jw;
                    continue;
                }
                double t1q = 0, t0q = 0, taq = f->point[np + p];
                for (int r = 0; r < nf; r++) t1q += Np[r] * T1e[fn[r]], t0q += Np[r] * T0e[fn[r]];
                qf += w * th * vq * (taq - t1q) * jw;
                if (!c->steady && th < 1) qf += w * (1 - th) * vq * (taq - t0q) * jw;
            }
        } else if (f->kind == THERMAL_FLUX) {
            qf = w * f->value * fv.area;
        } else if (f->kind == THERMAL_RADIATION) {
            const double *fh = s->face_h + FACE_COEFFS * (size_t)fi;
            double out1 = 0, out0 = 0;
            for (int q = 0; q < nf; q++) {
                out1 -= fh[nf*nf+q], out0 += fh[nf*nf+nf+q];
                for (int r = 0; r < nf; r++) out1 += fh[nf*q+r] * T1e[fn[r]];
            }
            qf = -w * (th * out1 + (c->steady ? 0 : (1-th) * out0));
        } else {
            const double *fh = s->face_h + FACE_COEFFS * (size_t)fi;
            double a1 = 0, a0 = 0;
            for (int q = 0; q < nf; q++) {
                a1 += fh[1] * fv.Fv[q];
                a0 += fh[3] * fv.Fv[q];
                for (int r = 0; r < nf; r++) {
                    a1 -= fv.F[nf * q + r] * T1e[fn[r]];
                    a0 -= fv.F[nf * q + r] * T0e[fn[r]];
                }
            }
            qf = w * th * fh[0] * a1;
            if (!c->steady && th < 1) qf += w * (1 - th) * fh[2] * a0;
        }
        E->boundary += qf;
        if (st && fg >= 0 && fg < THERMAL_MAX_GROUPS) /* the net, and what entered and what left on its own (the steady account) */
            st->group_boundary[fg] += qf, *(qf > 0 ? &st->group_boundary_in[fg] : &st->group_boundary_out[fg]) += fabs(qf);
        if (!st) s->face_q[fi] = qf;
    }
}

typedef struct {
    ThermalSolver *s;
    const StepCtx *c;
    const int *order; /* elements of the colour */
} EnergyCtx;

static void energy_range(void *vctx, int begin, int end, int tid) {
    (void)tid;
    EnergyCtx *x = vctx;
    const ThermalModel *m = x->c->m;
    for (int idx = begin; idx < end; idx++) {
        int e = x->order[idx];
        if (m->active && !m->active[e]) continue;
        EnergySums El = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        element_energy(x->s, x->c, e, NULL, &El);
        x->s->eout[e] = El;
    }
}

/* residuals with the coefficients of the last assembly: heat through prescribed nodes, and the energy terms. A hex8 mesh
 * runs the elements in order on one thread, as it always did; a tetrahedral mesh, whose geometry is integrated anew,
 * runs them by colour on the pool (no two elements of a colour share a node) and sums their energies afterwards in
 * element order, so the result does not depend on the threads. */
static void energy_pass(ThermalSolver *s, const StepCtx *c, ThermalStepStats *st) {
    const ThermalModel *m = c->m;
    memset(s->res, 0, (size_t)s->nn * sizeof(double));
    double iface = 0, w = c->steady ? 1 : c->dt, th = c->theta;
    EnergySums E = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    if (!s->type) {
        for (int e = 0; e < m->nelems; e++) {
            if (m->active && !m->active[e]) continue;
            element_energy(s, c, e, st, &E);
        }
    } else {
        for (int col = 0; col < s->ncolors; col++) {
            EnergyCtx sub = {s, c, s->order + s->cstart[col]};
            int cnt = s->cstart[col + 1] - s->cstart[col];
            if (s->opt.pool && cnt > 512 && col != s->serial_colour) pool_for(s->opt.pool, cnt, 256, energy_range, &sub);
            else energy_range(&sub, 0, cnt, 0);
        }
        for (int e = 0; e < m->nelems; e++) {
            if (m->active && !m->active[e]) continue;
            const EnergySums *El = &s->eout[e];
            E.stored += El->stored, E.enthalpy += El->enthalpy, E.liquid += El->liquid, E.source += El->source, E.boundary += El->boundary;
            int sg = m->elem_group ? m->elem_group[e] : -1;
            if (sg >= 0 && sg < THERMAL_MAX_GROUPS) st->group_stored[sg] += El->stored, st->group_source[sg] += El->source;
            for (int kf = s->face_start[e]; kf < s->face_start[e + 1]; kf++) {
                int fi = s->face_list[kf], fg = m->face_group ? m->face_group[fi] : -1;
                if (fg >= 0 && fg < THERMAL_MAX_GROUPS) {
                    double qf = s->face_q[fi];
                    st->group_boundary[fg] += qf, *(qf > 0 ? &st->group_boundary_in[fg] : &st->group_boundary_out[fg]) += fabs(qf);
                }
            }
        }
    }
    if (s->cm) tie_fold(s, s->res); /* a tied node's heat goes to its masters, through the tie */
    if (m->node_power)
        for (int n = 0; n < s->nn; n++) {
            if (!s->node_active[n] || m->node_power[n] == 0) continue;
            if (m->fixed && m->fixed[n]) continue; /* a load on a prescribed node goes into its reaction, not into the body */
            s->res[n] -= m->node_power[n];
            E.source += w * m->node_power[n];
        }
    for (int i = 0; i < m->ninterface; i++) {
        const ThermalInterfaceNode *it = &m->interfaces[i];
        int na = it->node_a, nb = it->node_b;
        if (!s->node_active[na] || !s->node_active[nb]) continue;
        double g = it->conductance * it->area;
        if (!(g > 0)) continue;
        double q1 = g * (c->T1[na] - c->T1[nb]), q0 = g * (c->T0[na] - c->T0[nb]);
        double q = c->steady ? q1 : th * q1 + (1 - th) * q0; /* out of node a, into node b */
        s->res[na] += q;
        s->res[nb] -= q;
        int ig = m->interface_group ? m->interface_group[i] : -1;
        if (ig >= 0 && ig < THERMAL_MAX_GROUPS) st->interface_heat[ig] -= w * q; /* from side b into side a */
        /* both sides are inside the model, so a closed set of pairs transports energy without creating any: the
         * reported figure is the net into the active region, which is non-zero only when one side is prescribed */
        if (m->fixed && m->fixed[na] && !(m->fixed && m->fixed[nb])) iface += w * q;
        else if (m->fixed && m->fixed[nb] && !(m->fixed && m->fixed[na])) iface -= w * q;
    }
    double prescribed = 0;
    for (int n = 0; n < s->nn; n++)
        if (s->node_active[n] && m->fixed && m->fixed[n]) {
            prescribed += w * s->res[n];
            int ng = m->node_group ? m->node_group[n] : -1;
            double qn = w * s->res[n];
            if (ng >= 0 && ng < THERMAL_MAX_GROUPS) st->group_prescribed[ng] += qn, *(qn > 0 ? &st->group_prescribed_in[ng] : &st->group_prescribed_out[ng]) += fabs(qn);
        }
    double stored = E.stored, source = E.source, boundary = E.boundary, enthalpy = E.enthalpy, advection = E.advection, inflow = E.inflow;
    st->stored_energy = stored;
    st->source_energy = source;
    st->boundary_energy = boundary;
    st->prescribed_energy = prescribed;
    st->interface_energy = iface;
    st->enthalpy_change = enthalpy;
    st->liquid_volume = E.liquid;
    st->advection_energy = advection;
    st->inflow_energy = inflow;
    st->enthalpy_inflow = E.enth_in;
    st->enthalpy_outflow = E.enth_out;
    st->divergence_energy = advection + inflow - (E.enth_in - E.enth_out);
    double big = fmax(fabs(stored), fmax(fabs(source), fmax(fabs(boundary), fabs(prescribed))));
    big = fmax(big, fmax(fabs(advection), fabs(inflow)));
    st->balance_error = big > 0 ? fabs(stored - source - boundary - prescribed - advection - inflow) / big : 0;
    double eb = fmax(fabs(stored), fabs(enthalpy));
    st->enthalpy_mismatch = eb > 0 ? fabs(stored - enthalpy) / eb : 0;
}

/* ---- the symmetric linear solvers ---------------------------------------------------------------------------- */

/* the matrix values to the bit (FNV-1a over their bytes): a kept hierarchy or factor serves only the matrix it was
 * built from */
static uint64_t matrix_key(const CsrMatrix *A) {
    uint64_t h = 1469598103934665603ull ^ (uint64_t)A->n ^ ((uint64_t)A->nnz << 32);
    const unsigned char *b = (const unsigned char *)A->val;
    for (size_t i = 0, n = (size_t)A->nnz * sizeof(double); i < n; i++) h = (h ^ b[i]) * 1099511628211ull;
    return h;
}

static double since(struct timespec a) {
    struct timespec b;
    clock_gettime(CLOCK_MONOTONIC, &b);
    return (double)(b.tv_sec - a.tv_sec) + 1e-9 * (double)(b.tv_nsec - a.tv_nsec);
}

/* conjugate gradients with multigrid on s->A, s->rhs into s->ax (its initial guess) */
static bool amg_solve(ThermalSolver *s, ThermalStepStats *st, SolveStats *ss, char *err, size_t errlen) {
    uint64_t key = matrix_key(&s->A);
    if (s->amg && s->amg_key != key) amg_free(s->amg), s->amg = NULL;
    bool built = false;
    if (!s->amg) {
        struct timespec t0;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        AmgOptions ao = {.pool = s->opt.pool};
        if (!(s->amg = amg_setup(&s->A, &ao, err, errlen))) return false;
        s->amg_key = key, built = true;
        st->amg_setups++;
        st->seconds_setup += since(t0);
    }
    PcgOptions po = {PRECOND_AMG, NULL, s->opt.pcg_tol, s->opt.pcg_max_iter, s->opt.pool, NULL, NULL, s->amg, NULL};
    bool ok = pcg_solve(&s->A, s->rhs, s->ax, &po, ss, err, errlen);
    if (built) ss->amg_reused = false;
    st->amg_levels = ss->amg_levels, st->amg_operator_complexity = ss->amg_operator_complexity;
    return ok;
}

/* sparse Cholesky of s->A in a nested-dissection order of the nodes, refactorised when the matrix changes */
static bool direct_solve(ThermalSolver *s, const ThermalModel *m, ThermalStepStats *st, SolveStats *ss, char *err, size_t errlen) {
    struct timespec t0;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    memset(ss, 0, sizeof *ss);
    int n = s->neq;
    if (!s->chol_perm) {
        /* one equation per node: the matrix pattern is the node graph, and the equations stand for their nodes */
        double *exyz = malloc(3 * (size_t)(n ? n : 1) * sizeof(double));
        int *neq3 = malloc(3 * (size_t)(n ? n : 1) * sizeof(int)), *adj = malloc((size_t)(s->A.nnz ? s->A.nnz : 1) * sizeof(int));
        int64_t *adjp = calloc((size_t)n + 1, sizeof(int64_t));
        s->chol_perm = malloc((size_t)(n ? n : 1) * sizeof(int));
        bool ok = exyz && neq3 && adj && adjp && s->chol_perm;
        if (ok) {
            for (int v = 0; v < s->nn; v++)
                if (s->eq[v] >= 0) memcpy(exyz + 3 * (size_t)s->eq[v], m->xyz + 3 * (size_t)v, 3 * sizeof(double));
            for (int q = 0; q < n; q++) neq3[3 * q] = q, neq3[3 * q + 1] = neq3[3 * q + 2] = -1;
            int64_t w = 0;
            for (int q = 0; q < n; q++) {
                for (int64_t p = s->A.rowptr[q]; p < s->A.rowptr[q + 1]; p++)
                    if (s->A.col[p] != q) adj[w++] = s->A.col[p];
                adjp[q + 1] = w;
            }
            ok = nested_dissection_order(n, exyz, adjp, adj, neq3, n, s->chol_perm, err, errlen);
        } else {
            snprintf(err, errlen, "out of memory for the ordering of the direct solver");
        }
        free(exyz), free(neq3), free(adj), free(adjp);
        if (!ok) {
            free(s->chol_perm), s->chol_perm = NULL;
            return false;
        }
        int64_t fnnz = chol_symbolic_nnz(&s->A, s->chol_perm, err, errlen);
        if (fnnz < 0 || fnnz > 60000000) {
            if (fnnz > 0)
                snprintf(err, errlen, "the direct solver needs %lld factor entries (limit 60 million); use linear_solver pcg_amg", (long long)fnnz);
            free(s->chol_perm), s->chol_perm = NULL;
            return false;
        }
    }
    uint64_t key = matrix_key(&s->A);
    if (!s->chol.Lx || s->chol_key != key) {
        chol_free(&s->chol);
        SolveStats fs;
        int bad = -1;
        if (!chol_factor(&s->A, s->chol_perm, &s->chol, NULL, NULL, &fs, &bad, err, errlen)) return false;
        s->chol_key = key;
        st->factorizations++;
        st->seconds_setup += since(t0);
        ss->factor_nnz = fs.factor_nnz, ss->factor_mb = fs.factor_mb;
    }
    chol_solve(&s->chol, s->rhs, s->ax);
    snprintf(ss->method, sizeof ss->method, "sparse cholesky");
    ss->converged = true;
    /* the residual of the solve, recomputed */
    double rr = 0, bb = 0;
    double *y = malloc((size_t)(n ? n : 1) * sizeof(double));
    if (y) {
        csr_spmv(&s->A, s->ax, y, s->opt.pool);
        for (int q = 0; q < n; q++) rr += (s->rhs[q] - y[q]) * (s->rhs[q] - y[q]), bb += s->rhs[q] * s->rhs[q];
        free(y);
    }
    ss->true_residual = ss->rel_residual = bb > 0 ? sqrt(rr / bb) : 0;
    ss->seconds = since(t0);
    return true;
}

/* the symmetric system of a Picard iteration, by the solver the options choose (ThermalLinearSolver). Auto: multigrid
 * for a steady solve, and for a transient one whose matrix is the one the kept hierarchy was built from (a fixed step of
 * a linear problem: the hierarchy costs nothing more); otherwise Jacobi first, and multigrid from Jacobi's iterate when
 * Jacobi needs more than THERMAL_JACOBI_PROBE iterations. A step whose matrix changed so pays at most those iterations
 * on top of a multigrid solve, and a capacity-dominated step stays with Jacobi. */
static bool symmetric_solve(ThermalSolver *s, const ThermalModel *m, bool steady, ThermalStepStats *st, SolveStats *ss, char *err, size_t errlen) {
    int mode = s->opt.linear_solver;
    bool big = s->neq >= THERMAL_AMG_MIN_EQUATIONS && !s->no_amg;
    if (mode == THERMAL_LINEAR_AUTO) mode = big && (steady || (s->amg && matrix_key(&s->A) == s->amg_key)) ? THERMAL_LINEAR_AMG : THERMAL_LINEAR_JACOBI;
    if (mode == THERMAL_LINEAR_DIRECT) {
        st->linear_method = "sparse cholesky";
        return direct_solve(s, m, st, ss, err, errlen);
    }
    if (mode == THERMAL_LINEAR_AMG) {
        st->linear_method = "pcg/amg";
        if (amg_solve(s, st, ss, err, errlen)) return true;
        if (s->opt.linear_solver != THERMAL_LINEAR_AUTO || s->amg || ss->iterations > 0) return false;
        /* auto: the hierarchy could not be built (memory): Jacobi, as before multigrid, for the rest of the run */
        memset(s->ax, 0, (size_t)s->neq * sizeof(double));
        s->no_amg = true, big = false;
    }
    st->linear_method = "pcg/jacobi";
    bool probe = s->opt.linear_solver == THERMAL_LINEAR_AUTO && big;
    PcgOptions po = {PRECOND_JACOBI, NULL, s->opt.pcg_tol, probe ? THERMAL_JACOBI_PROBE : s->opt.pcg_max_iter, s->opt.pool, NULL, NULL};
    bool ok = pcg_solve(&s->A, s->rhs, s->ax, &po, ss, err, errlen);
    if (ok || !probe || ss->cancelled || ss->iterations < THERMAL_JACOBI_PROBE) return ok;
    /* Jacobi is slow on this system: multigrid from the iterate reached */
    int done = ss->iterations;
    st->linear_method = "pcg/amg";
    if (amg_solve(s, st, ss, err, errlen)) {
        ss->iterations += done;
        return true;
    }
    if (s->amg || ss->iterations != done) return false; /* multigrid ran and failed */
    /* the hierarchy could not be built (memory): Jacobi to the end, from the same iterate */
    s->no_amg = true;
    st->linear_method = "pcg/jacobi";
    po.max_iter = s->opt.pcg_max_iter;
    ok = pcg_solve(&s->A, s->rhs, s->ax, &po, ss, err, errlen);
    ss->iterations += done;
    return ok;
}

bool thermal_step(ThermalSolver *s, const ThermalModel *m, const double *T0, double *T1, double t, double dt, ThermalStepStats *st, char *err,
                  size_t errlen) {
    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);
    memset(st, 0, sizeof *st);
    st->failure = THERMAL_FAIL_INPUT; /* until the step is known to be well posed */
    if (m->nnodes != s->nn || m->nelems != s->ne || m->elem_type != s->type) {
        snprintf(err, errlen, "the mesh changed after the thermal solver was created");
        return false;
    }
    if (T0 == T1) {
        snprintf(err, errlen, "thermal_step needs distinct start and end temperature arrays");
        return false;
    }
    if (s->type && m->velocity) {
        snprintf(err, errlen, "advection by a velocity field is implemented on hexahedral (voxel) meshes only");
        return false;
    }
    for (int n = 0; n < s->nn; n++)
        if (!isfinite(T0[n])) {
            st->failure = THERMAL_FAIL_STATE;
            snprintf(err, errlen, "the start temperature of node %d is not finite", n);
            return false;
        }
    bool steady = !(dt > 0);
    StepCtx c = {s, m, T0, T1, dt, steady ? 1.0 : s->opt.theta, steady, NULL};
    if (!group_faces(s, m, err, errlen)) {
        if (strstr(err, "out of memory")) st->failure = THERMAL_FAIL_RESOURCE;
        return false;
    }
    memset(s->node_active, 0, (size_t)s->nn);
    for (int e = 0; e < m->nelems; e++)
        if (!m->active || m->active[e])
            for (int a = 0; a < s->npe; a++) s->node_active[m->conn[(size_t)s->npe * e + a]] = 1;
    bool sink = false, nonlinear = false, advective = false;
    for (int n = 0; n < s->nn && !sink; n++) sink = s->node_active[n] && m->fixed && m->fixed[n];
    for (int e = 0; e < m->nelems && m->velocity; e++) {
        if ((m->active && !m->active[e]) || !advected(m, e)) continue;
        advective = true;
        const ThermalMaterial *mt = &m->mat[m->elem_mat ? m->elem_mat[e] : 0];
        if (!linear_enthalpy(mt)) {
            snprintf(err, errlen,
                     "element %d is advected but its material has a temperature-dependent density or specific heat or a latent heat: advection is "
                     "implemented for constant-property fluids only",
                     e);
            return false;
        }
        const int *cn = m->conn + 8 * (size_t)e;
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++)
                if (!isfinite(m->velocity[3 * (size_t)cn[a] + k])) {
                    snprintf(err, errlen, "the velocity at node %d is not finite", cn[a]);
                    return false;
                }
    }
    for (int i = 0; i < m->nfaces; i++) {
        const ThermalFace *f = &m->faces[i];
        if (m->active && !m->active[f->elem]) continue;
        if (f->kind == THERMAL_OPEN) {
            if (!advected(m, f->elem)) {
                snprintf(err, errlen, "face %d is an open boundary but element %d is not advected (an open boundary needs a velocity field)", i, f->elem);
                return false;
            }
            sink = true; /* entering fluid fixes a temperature */
            continue;
        }
        if (f->kind != THERMAL_FLUX && f->value > 0) sink = true;
        if (f->kind == THERMAL_RADIATION) nonlinear = true;
    }
    for (int i = 0; i < m->nmat; i++) {
        const ThermalMaterial *mt = &m->mat[i];
        /* any property that depends on temperature makes the step nonlinear - a latent heat above all, because the
         * secant capacity is only the true enthalpy slope once the iteration has converged on T1 */
        nonlinear |= mt->k.n > 1 || mt->cp.n > 1 || mt->rho.n > 1 || mt->k2.n > 1 || mt->k3.n > 1 || has_phase_change(mt);
    }
    if (steady && !sink) {
        snprintf(err, errlen, "the steady state is undefined without a prescribed temperature, convection or radiation");
        return false;
    }
    if (!prepare_source(s, m, steady ? t : t + 0.5 * dt, st, err, errlen)) {
        st->failure = strstr(err, "out of memory") ? THERMAL_FAIL_RESOURCE : THERMAL_FAIL_INPUT;
        return false;
    }
    st->failure = THERMAL_FAIL_NONE;
    st->linear_method = advective ? "bicgstab/ilu0" : "pcg/jacobi"; /* the symmetric solver names itself when it runs */
    memcpy(T1, T0, (size_t)s->nn * sizeof(double));
    for (int n = 0; n < s->nn; n++)
        if (s->node_active[n] && m->fixed && m->fixed[n]) T1[n] = m->fixed_T[n];
    if (s->cm) tie_update(s, T1); /* a tied node starts where its masters are */
    bool converged = false;
    /* Aitken relaxation of the Picard iteration.
     *
     * The iteration is a fixed point T <- phi(T) whose correction is d = phi(T) - T. For a lumped node crossing the
     * mushy zone of a melting material the map has derivative -B/Q with B = rho L (Ts - T0) / (Tl - Ts) and Q the
     * heat delivered in the step, so it DIVERGES whenever the latent heat still to be absorbed exceeds the heat
     * supplied - exactly the case of an element that crosses the whole mushy interval in one step. Relaxing by
     * omega makes the derivative 1 - omega (1 + B/Q), and Aitken's formula
     *     omega <- -omega (d_prev . (d - d_prev)) / |d - d_prev|^2
     * estimates the omega that cancels it, from the corrections themselves and with no extra solves. It reduces to
     * omega = 1 for a linear problem, so nothing changes for conduction without phase change. */
    double change = 0, omega = 1, omega_min = 1;
    bool have_prev = false;
    struct timespec ta, tb;
    for (int it = 1; it <= s->opt.max_picard; it++) {
        clock_gettime(CLOCK_MONOTONIC, &ta);
        csr_zero(&s->A);
        memset(s->rhs, 0, (size_t)s->neq * sizeof(double));
        for (int col = 0; col < s->ncolors; col++) {
            StepCtx sub = c;
            sub.order = s->order + s->cstart[col];
            int cnt = s->cstart[col + 1] - s->cstart[col];
            if (s->opt.pool && cnt > 512 && col != s->serial_colour) pool_for(s->opt.pool, cnt, 256, assemble_range, &sub);
            else assemble_range(&sub, 0, cnt, 0);
        }
        if (m->ninterface > 0) assemble_interfaces(s, &c);
        if (m->node_power)
            for (int n = 0; n < s->nn; n++) {
                int q = s->eq[n];
                if (q < 0 || !s->node_active[n] || (m->fixed && m->fixed[n]) || m->node_power[n] == 0) continue;
                s->rhs[q] += m->node_power[n];
            }
        for (int n = 0; n < s->nn; n++) {
            int q = s->eq[n];
            if (q < 0) continue;
            bool fixed = s->node_active[n] && m->fixed && m->fixed[n];
            if (!s->node_active[n] || fixed) {
                s->A.val[s->diag[q]] = 1;
                s->rhs[q] = fixed ? m->fixed_T[n] : T0[n];
            }
            s->x[q] = T1[n];
        }
        clock_gettime(CLOCK_MONOTONIC, &tb);
        st->seconds_assembly += elapsed(ta, tb);
        st->assemblies++;
        /* solve for the correction of the current iterate: the tolerance then applies to the temperature change within the
         * step instead of absolute temperatures, which keeps the discrete energy balance closed to round-off */
        csr_spmv(&s->A, s->x, s->ax, s->opt.pool);
        double rn = 0;
        for (int q = 0; q < s->neq; q++) {
            s->rhs[q] -= s->ax[q];
            rn += s->rhs[q] * s->rhs[q];
            s->ax[q] = 0;
        }
        change = 0;
        if (!isfinite(rn)) {
            st->failure = THERMAL_FAIL_STATE;
            snprintf(err, errlen, "the residual became non-finite in iteration %d", it);
            return false;
        }
        if (rn > 0) {
            SolveStats ss;
            char lerr[256] = "";
            bool solved;
            if (advective) { /* nonsymmetric: conjugate gradients would have no convergence guarantee */
                KrylovOptions ko = {KRYLOV_PRECOND_ILU0, s->opt.pcg_tol, s->opt.pcg_max_iter, 0, s->opt.pool};
                solved = bicgstab_solve(&s->A, s->rhs, s->ax, &ko, &ss, lerr, sizeof lerr);
            } else {
                solved = symmetric_solve(s, m, steady, st, &ss, lerr, sizeof lerr);
            }
            st->linear_iterations += ss.iterations;
            st->linear_residual = ss.rel_residual;
            if (!solved) {
                /* pcg_solve reports breakdown, non-convergence and allocation failure through the same flag */
                st->failure = strstr(lerr, "out of memory") ? THERMAL_FAIL_RESOURCE : THERMAL_FAIL_LINEAR;
                snprintf(err, errlen, "the linear solver failed in Picard iteration %d: %s", it, lerr[0] ? lerr : "no convergence");
                return false;
            }
            if (have_prev) {
                double num = 0, den = 0;
                for (int q = 0; q < s->neq; q++) {
                    double dd = s->ax[q] - s->prev[q];
                    num += s->prev[q] * dd;
                    den += dd * dd;
                }
                if (den > 0) {
                    double w = -omega * num / den;
                    if (isfinite(w)) omega = fmin(1.5, fmax(0.02, w)); /* clamped: Aitken may overshoot early on */
                }
            }
            omega_min = fmin(omega_min, omega);
            bool finite = true;
            for (int n = 0; n < s->nn; n++) {
                int q = s->eq[n];
                if (q < 0) continue;
                change = fmax(change, fabs(s->ax[q])); /* the undamped correction is the convergence measure */
                T1[n] += omega * s->ax[q];
                finite &= isfinite(T1[n]);
            }
            if (s->cm) tie_update(s, T1);
            if (!finite) {
                st->failure = THERMAL_FAIL_STATE;
                snprintf(err, errlen, "the temperature became non-finite in Picard iteration %d", it);
                return false;
            }
            memcpy(s->prev, s->ax, (size_t)s->neq * sizeof(double));
            have_prev = true;
        }
        clock_gettime(CLOCK_MONOTONIC, &ta);
        st->seconds_solve += elapsed(tb, ta);
        st->picard_iterations = it;
        if (!nonlinear || change <= s->opt.picard_tol) {
            converged = true;
            break;
        }
    }
    st->relaxation = omega_min;
    st->nonlinear = nonlinear;
    st->last_change = change;
    if (!converged) {
        st->failure = THERMAL_FAIL_NONLINEAR;
        snprintf(err, errlen,
                 "temperature iterations did not converge: largest change %.3g K after %d iterations (relaxation fell to %.3g). Reduce the time step, "
                 "raise max_picard, or widen the mushy interval: an element that crosses the whole solidus-liquidus range in one step makes the "
                 "latent-heat iteration stiff.",
                 change, s->opt.max_picard, omega_min);
        return false;
    }
    clock_gettime(CLOCK_MONOTONIC, &ta);
    energy_pass(s, &c, st);
    clock_gettime(CLOCK_MONOTONIC, &tb);
    st->seconds_energy = elapsed(ta, tb);
    st->tmin = INFINITY, st->tmax = -INFINITY;
    for (int n = 0; n < s->nn; n++)
        if (s->node_active[n]) st->tmin = fmin(st->tmin, T1[n]), st->tmax = fmax(st->tmax, T1[n]);
    if (st->tmin < 0) {
        /* backward Euler with lumped capacity satisfies a discrete maximum principle and cannot get here; Crank-Nicolson
         * with a large step can ring below absolute zero near a sharp front. Either way the state is not physical. */
        st->failure = THERMAL_FAIL_STATE;
        snprintf(err, errlen, "the solution fell to %.4g K, below absolute zero (Crank-Nicolson ringing at a sharp front, or a bad input)", st->tmin);
        return false;
    }
    clock_gettime(CLOCK_MONOTONIC, &ts1);
    st->seconds = (double)(ts1.tv_sec - ts0.tv_sec) + 1e-9 * (double)(ts1.tv_nsec - ts0.tv_nsec);
    return true;
}

/* ---- temporal error estimate ------------------------------------------------------------------------ */

void thermal_error_norm(const ThermalModel *m, const double *T_start, const double *T_coarse, const double *T_fine, double factor, double T_ref,
                        const ThermalTimeTolerance *tol, ThermalErrorNorm *out) {
    init_gp_shapes();
    memset(out, 0, sizeof *out);
    out->worst_node = out->worst_elem = -1;
    int nn = m->nnodes, ne = m->nelems;
    if (m->elem_type != SOLID_ELEM_HEX8 && m->elem_type != SOLID_ELEM_TET4 && m->elem_type != SOLID_ELEM_TET10) {
        out->err = out->err_T = out->err_H = INFINITY; /* an unknown element: reject rather than accept blindly */
        return;
    }
    /* the element kind: nodes, Gauss points and the shape values there (see "element kinds") */
    int npe = m->elem_type ? tet_nodes(m->elem_type) : 8, ngp = m->elem_type ? TET_RULE[m->elem_type].ngp : 8;
    const double *gpN = m->elem_type ? TET_RULE[m->elem_type].N : &GP_N[0][0];
    unsigned char *act = calloc((size_t)(nn > 0 ? nn : 1), 1);
    if (!act) {
        out->err = out->err_T = out->err_H = INFINITY; /* no memory for the estimate: reject rather than accept blindly */
        return;
    }
    for (int e = 0; e < ne; e++)
        if (!m->active || m->active[e])
            for (int a = 0; a < npe; a++) act[m->conn[(size_t)npe * e + a]] = 1;
    double sum2 = 0;
    for (int n = 0; n < nn; n++) {
        if (!act[n] || (m->fixed && m->fixed[n])) continue; /* inactive and prescribed nodes carry no temporal error */
        double d = factor * fabs(T_fine[n] - T_coarse[n]);
        double scale = tol->temperature + tol->relative * fmax(fabs(T_start[n] - T_ref), fabs(T_fine[n] - T_ref));
        double r = scale > 0 ? d / scale : (d > 0 ? INFINITY : 0);
        if (!isfinite(d)) r = INFINITY;
        sum2 += r * r;
        out->nodes++;
        out->max_dT = fmax(out->max_dT, d);
        if (out->worst_node < 0 || r > out->err_T) out->err_T = r, out->worst_node = n;
    }
    out->rms_T = out->nodes ? sqrt(sum2 / out->nodes) : 0;
    free(act);
    if (!tol->temperature_only) {
        /* the enthalpy of every material at the reference temperature, and its absolute tolerance */
        int nm = m->nmat;
        double *Href = malloc(2 * (size_t)(nm > 0 ? nm : 1) * sizeof(double));
        if (!Href) {
            out->err = out->err_H = INFINITY;
            return;
        }
        double *atolH = Href + nm;
        for (int i = 0; i < nm; i++) {
            Href[i] = thermal_enthalpy(&m->mat[i], T_ref);
            atolH[i] = tol->enthalpy > 0 ? tol->enthalpy
                                         : tol->temperature * thermal_table_eval(&m->mat[i].rho, T_ref) * thermal_table_eval(&m->mat[i].cp, T_ref);
        }
        for (int e = 0; e < ne; e++) {
            if (m->active && !m->active[e]) continue;
            int mi = m->elem_mat ? m->elem_mat[e] : 0;
            if (mi < 0 || mi >= nm) continue;
            const ThermalMaterial *mt = &m->mat[mi];
            const int *cn = m->conn + (size_t)npe * e;
            bool lin = linear_enthalpy(mt);
            double rcp = lin ? mt->rho.v[0] * mt->cp.v[0] : 0;
            for (int gp = 0; gp < ngp; gp++) {
                double ts = 0, tc = 0, tf = 0;
                for (int a = 0; a < npe; a++) {
                    double w = gpN[npe * gp + a];
                    ts += w * T_start[cn[a]], tc += w * T_coarse[cn[a]], tf += w * T_fine[cn[a]];
                }
                double hs, hc, hf;
                if (lin) hs = rcp * ts, hc = rcp * tc, hf = rcp * tf;
                else hs = thermal_enthalpy(mt, ts), hc = thermal_enthalpy(mt, tc), hf = thermal_enthalpy(mt, tf);
                double d = factor * fabs(hf - hc);
                double href = lin ? rcp * T_ref : Href[mi];
                double scale = atolH[mi] + tol->relative * fmax(fabs(hs - href), fabs(hf - href));
                double r = scale > 0 ? d / scale : (d > 0 ? INFINITY : 0);
                if (!isfinite(d)) r = INFINITY;
                out->gauss_points++;
                out->max_dH = fmax(out->max_dH, d);
                if (out->worst_elem < 0 || r > out->err_H) out->err_H = r, out->worst_elem = e;
            }
        }
        free(Href);
    }
    out->err = fmax(out->err_T, out->err_H);
}

/* ---- inspection, for verification ---------------------------------------------------------------------------------- */

int thermal_tet_rule(int elem_type, bool face, double (*L)[4], double *w) {
    if (elem_type != SOLID_ELEM_TET4 && elem_type != SOLID_ELEM_TET10) return 0;
    init_gp_shapes();
    const TetRule *r = &TET_RULE[elem_type];
    if (face) {
        for (int p = 0; p < r->nfgp; p++) L[p][0] = r->fs[p][0], L[p][1] = r->fs[p][1], L[p][2] = r->fs[p][2], L[p][3] = 0, w[p] = r->fw[p];
        return r->nfgp;
    }
    for (int p = 0; p < r->ngp; p++) memcpy(L[p], r->L[p], sizeof r->L[p]), w[p] = r->w[p];
    return r->ngp;
}

int thermal_element_matrices(const ThermalModel *m, int e, double *K, double *M, double *ML, double *RS) {
    int type = m->elem_type;
    if ((type != SOLID_ELEM_HEX8 && type != SOLID_ELEM_TET4 && type != SOLID_ELEM_TET10) || e < 0 || e >= m->nelems) return 0;
    init_gp_shapes();
    int n = type ? tet_nodes(type) : 8;
    double X[TH_NPE][3];
    Geom *g = malloc(sizeof *g);
    if (!g) return 0;
    element_coords(m, n, e, X);
    bool ok = type ? tet_geometry(type, (const double (*)[3])X, g, TG_K | TG_M) : element_geometry(X, g);
    if (ok) {
        if (K) memcpy(K, g->K, (size_t)(n * n) * sizeof(double));
        if (M) memcpy(M, g->M, (size_t)(n * n) * sizeof(double));
        if (ML) memcpy(ML, g->ML, (size_t)n * sizeof(double));
        if (RS) memcpy(RS, g->RS, (size_t)n * sizeof(double));
    }
    free(g);
    return ok ? n : 0;
}

double thermal_face_area(const ThermalModel *m, int e, int face) {
    int type = m->elem_type;
    if ((type != SOLID_ELEM_HEX8 && type != SOLID_ELEM_TET4 && type != SOLID_ELEM_TET10) || e < 0 || e >= m->nelems || face < 0 || face >= (type ? 4 : 6))
        return NAN;
    init_gp_shapes();
    if (type) {
        FaceView *v = malloc(sizeof *v);
        if (!v) return NAN;
        tet_face_view(type, m->xyz, m->conn + (size_t)tet_nodes(type) * e, face, v);
        double a = v->area;
        free(v);
        return a;
    }
    double X[TH_NPE][3];
    Geom *g = malloc(sizeof *g);
    if (!g) return NAN;
    element_coords(m, 8, e, X);
    double a = element_geometry(X, g) ? g->area[face] : NAN;
    free(g);
    return a;
}

int thermal_face_points(const ThermalModel *m, int e, int face, double (*x)[3], double *wa) {
    int type = m->elem_type;
    if ((type != SOLID_ELEM_HEX8 && type != SOLID_ELEM_TET4 && type != SOLID_ELEM_TET10) || e < 0 || e >= m->nelems || face < 0 || face >= (type ? 4 : 6))
        return 0;
    init_gp_shapes();
    if (type) { /* the view's own points: the collapsed Gauss rule on the (curved) face */
        const TetRule *r = &TET_RULE[type];
        int npe = tet_nodes(type), idx[TH_NFN], nfn = tet_face_nodes(type, face, idx);
        double F[TH_NFN][3];
        for (int q = 0; q < nfn; q++) memcpy(F[q], m->xyz + 3 * (size_t)m->conn[(size_t)npe * e + idx[q]], sizeof F[q]);
        for (int p = 0; p < r->nfgp; p++) {
            double N[TH_NFN], nda[3];
            tet_face_shape(nfn, (const double (*)[3])F, r->fs[p], N, nda);
            x[p][0] = x[p][1] = x[p][2] = 0;
            for (int q = 0; q < nfn; q++)
                for (int k = 0; k < 3; k++) x[p][k] += N[q] * F[q][k];
            wa[p] = r->fw[p] * sqrt(nda[0] * nda[0] + nda[1] * nda[1] + nda[2] * nda[2]);
        }
        return r->nfgp;
    }
    /* the 2 x 2 Gauss points of the bilinear face through HEX8_FACE_NODES[face], p = 2 gs + gt (ThermalFace.point) */
    static const double S[4][2] = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
    const int *fn = HEX8_FACE_NODES[face];
    double X[4][3];
    for (int q = 0; q < 4; q++) memcpy(X[q], m->xyz + 3 * (size_t)m->conn[8 * (size_t)e + fn[q]], sizeof X[q]);
    for (int gs = 0; gs < 2; gs++)
        for (int gt = 0; gt < 2; gt++) {
            double sv = (gs ? 1 : -1) * GPT, tv = (gt ? 1 : -1) * GPT, ds[3] = {0, 0, 0}, dt[3] = {0, 0, 0};
            int p = 2 * gs + gt;
            x[p][0] = x[p][1] = x[p][2] = 0;
            for (int q = 0; q < 4; q++) {
                double N = 0.25 * (1 + S[q][0] * sv) * (1 + S[q][1] * tv);
                double dNs = 0.25 * S[q][0] * (1 + S[q][1] * tv), dNt = 0.25 * S[q][1] * (1 + S[q][0] * sv);
                for (int k = 0; k < 3; k++) x[p][k] += N * X[q][k], ds[k] += dNs * X[q][k], dt[k] += dNt * X[q][k];
            }
            double n0 = ds[1] * dt[2] - ds[2] * dt[1], n1 = ds[2] * dt[0] - ds[0] * dt[2], n2 = ds[0] * dt[1] - ds[1] * dt[0];
            wa[p] = sqrt(n0 * n0 + n1 * n1 + n2 * n2);
        }
    return 4;
}
