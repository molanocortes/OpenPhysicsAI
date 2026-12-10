/* tetthermtest.c - heat conduction on 4- and 10-node tetrahedra (src/fem/thermal.c) and the thermal strain of a TET10
 * structural solve (src/fem/tet.c), GOALS.md G22 item 4. The pass criteria (a) to (d) are those of docs/platform/README.md
 * section 4, last bullet, written by the architect on 2026-10-08 before any run; the others were written here on
 * 2026-10-08, also before the first run of this file. Every tolerance below was fixed before the first run.
 *
 *   Q  Quadrature and element integrals. The tet4 volume rule integrates every monomial of the volume coordinates up to
 *      degree 2 and the tet10 rule up to degree 5 over the reference tetrahedron; the face rules integrate every monomial
 *      up to degree 6 (tet4) and 10 (tet10) over the reference triangle; all to 1e-14 relative (exact integrals
 *      a! b! c! / (a + b + c + 3)! and a! b! / (a + b + 2)!). On a straight TET10: the consistent capacity equals the
 *      closed-form matrix from the integrals of products of volume coordinates, the HRZ weights are V/36 at the corners and
 *      4V/27 at the mid-edge nodes, the row sums -V/20 and V/5, and the Laplacian equals the one integrated independently
 *      with tet.c's four-point rule, all to 1e-13 relative.
 *   P  Patch tests on a distorted mesh with straight edges, steady, the exact field prescribed on the boundary: a linear
 *      field (TET4 and TET10, isotropic and rotated anisotropic conductivity) and, on TET10, a quadratic field with its
 *      uniform source; every interior node exact to 1e-9 of the temperature range.
 *   a  Hollow cylinder, radii 80 and 87 mm, 6 mm long, a quarter with adiabatic cut faces, k 110 W/(m K), inner convection
 *      2400 W/(m^2 K) at 2348 K, outer 50 000 W/(m^2 K) at 310 K, steady, TET10 (a structured mesh mapped onto the
 *      cylinder: 3 elements through the wall, 32 along the quarter, 2 along the axis, curved faces): every inner-surface
 *      node within 0.5 K of the closed form 636.19 K (one-dimensional radial conduction:
 *      q' = (T1 - T2) / (1/(h1 2 pi a) + ln(b/a)/(2 pi k) + 1/(h2 2 pi b)), T_inner = T1 - q'/(h1 2 pi a)), and heat in equal
 *      to heat out within 1e-8 relative. (a2) The inner face area the face integrals use equals the cylinder's pi a L / 2
 *      within 1e-6 relative (the curved six-node faces; the flat corner triangles are reported beside it).
 *   b  Convergence: the same cylinder with prescribed temperatures 200 degC inside and 50 degC outside; the L2 error of the
 *      TET10 temperature against the exact logarithmic profile on four meshes (1, 2, 4, 8 elements through the wall, 8 times
 *      as many along the quarter, as many along the axis as through the wall) falls at an observed order of at least 2.7
 *      at each of the three refinements (theory 3). TET4 is reported beside it (theory 2).
 *   c  Transient against a series solution: a sphere of radius R with a uniform initial temperature T0 cooled from t = 0
 *      by convection to Ta, Bi = hR/k = 1, meshed by tetmesh (isosurface stuffing of the analytic sphere, TET10, surface
 *      cells R/8, interior R/4), Crank-Nicolson with 50 steps to Fo = alpha t / R^2 = 0.1, where the second term of the
 *      series is 5 % of the centre value: the excess temperature T - Ta at the centre and at every surface node within
 *      0.5 % of the series solution there (Carslaw and Jaeger; Incropera eq. 5.50:
 *      (T - Ta)/(T0 - Ta) = sum C_n exp(-z_n^2 Fo) sin(z_n r/R)/(z_n r/R), 1 - z_n cot z_n = Bi,
 *      C_n = 4 (sin z_n - z_n cos z_n)/(2 z_n - sin 2 z_n)), with the consistent capacity; (c2) the same criterion with the
 *      HRZ-lumped capacity.
 *   d  Thermal stress: the cylinder of (a) (its structured TET10 mesh with 4 elements through the wall, 32 along the quarter,
 *      2 along the axis) with the steady temperature from 200 degC inside to 50 degC outside (the TET10 thermal solution of
 *      prescribed surface temperatures), stress free at 20 degC, E 70 GPa, nu 0.33, alpha 21e-6 /K,
 *      bottom held axially, top given the closed form's uniform axial displacement, cut planes held normal to themselves,
 *      the thermal strain alpha (T - T_ref) at every quadrature point of the structural TET10 from the temperature
 *      interpolated there: sigma_r, sigma_theta and sigma_z at both surfaces within 1 % of the closed form at mid-height
 *      (every node there; the nodal stresses the solver averages from its quadrature points). sigma_r vanishes at both
 *      surfaces in the closed form, so its error is measured against the largest closed-form stress magnitude; sigma_theta
 *      and sigma_z against their own values. (d2) A linear temperature field in a TET10 body held statically determinately
 *      gives zero stress at every quadrature point (below 1e-9 of E alpha times the largest temperature change); the
 *      per-element initial strain of the earlier path is reported beside it. Added after the first run as a regression
 *      guard, not a criterion of the architect: the structural equilibrium error of (d) below 1e-9 (it was 9.6e-14).
 *      The closed form (S. Timoshenko and J. N. Goodier, Theory of Elasticity, 3rd ed., sections 150 and 151):
 *      generalized plane strain of a tube a < r < b with a radial temperature change dT(r) = T(r) - T_ref and free ends.
 *      With I(r) = integral_a^r dT(s) s ds and E' = E alpha / (1 - nu), the plane solution with sigma_r(a) = sigma_r(b) = 0 is
 *        sigma_r = E'/r^2 [ (r^2 - a^2)/(b^2 - a^2) I(b) - I(r) ],
 *        sigma_theta = E'/r^2 [ (r^2 + a^2)/(b^2 - a^2) I(b) + I(r) ] - E' dT,
 *      a uniform axial strain eps_z changes only the radial displacement, not these two, and Hooke's law gives
 *      sigma_z = nu (sigma_r + sigma_theta) - E alpha dT + E eps_z. Equilibrium, d(r sigma_r)/dr = sigma_theta, makes
 *      integral_a^b (sigma_r + sigma_theta) r dr = [r^2 sigma_r]_a^b = 0, so the free end (no axial resultant) needs
 *      eps_z = 2 alpha I(b) / (b^2 - a^2), and then sigma_z = E' [ 2 I(b)/(b^2 - a^2) - dT ] = sigma_r + sigma_theta.
 *      For the logarithmic profile T = Ta + (Tb - Ta) ln(r/a)/ln(b/a), with A = Ta - T_ref and B = (Tb - Ta)/ln(b/a),
 *      I(r) = A (r^2 - a^2)/2 + B (r^2 ln(r/a)/2 - (r^2 - a^2)/4).
 *   e  Energy: TET4 and TET10, lumped (row sums, HRZ) and consistent capacity, a melting and refreezing cycle (latent
 *      heat, temperature-dependent conductivity and specific heat): every step's energy balance and enthalpy mismatch below
 *      1e-8, and melting actually happened.
 *   r  Radiation on curved faces: the sphere of (c) with a uniform source q, grey radiation to Ta, steady: every surface
 *      node within 0.1 K of T_s from q R/3 = eps sigma (T_s^4 - Ta^4), the centre within 0.1 K of T_s + q R^2/(6 k), and
 *      the radiated power equal to the source within 1e-9.
 *   k  Temperature-dependent conductivity at the quadrature points: a TET10 bar between 500 K and 300 K with
 *      k = 10 (1 + 0.005 (T - 300)) against the Kirchhoff-transform solution: the largest nodal error below 0.05 K with 8
 *      elements along the bar and at least 4 times smaller than with 4.
 *      Amendment after the first run (2026-10-08), the criterion unchanged: the first run kept one cell across the bar on
 *      both meshes (4 x 1 x 1 and 8 x 1 x 1 cells) and failed, 0.0589 K and 0.0237 K, a ratio of 2.48. The cause is the
 *      test, not the conduction: a Kuhn tetrahedral mesh couples the cross-section to x, so the discrete solution of a
 *      one-dimensional nonlinear profile varies across the bar by an amount set by the cross-section's cell, which
 *      refining x alone cannot remove (TET4 converged at order 1 the same way, and a constant conductivity, whose
 *      solution is linear, was exact to 1e-12 K on every mesh). The finer mesh now halves the cells in all three
 *      directions (4 x 1 x 1 and 8 x 2 x 2), which is a refinement; with 16 x 4 x 4 and 32 x 8 x 8 the errors went on to
 *      2.33e-3 K and 3.35e-4 K (TET4: order 2).
 *   m  A moving source on TET10: the energy it deposits per step equals power x dt within 1e-12 relative, balance 1e-8.
 *   n  The temporal error norm of adaptive stepping on tetrahedra (written after the other cases had run, before its own
 *      first run): with coarse and fine solutions that differ by 0.5 K at one interior corner node only, factor 1/3, a
 *      temperature tolerance of 0.01 K and no relative part, the temperature measure is 16.67 at that node, the enthalpy
 *      measure peaks at (1/3) rho cp 0.5 K times the node's largest shape value at a volume quadrature point of its
 *      elements, and every element contributes all of its volume points (4 per TET4, 14 per TET10); all to 1e-12.
 *   t  Values that vary over a tetrahedral face (docs/platform/README.md section 3 (f), written 2026-10-08 before the first
 *      run): ThermalFace.point at the points of the face rule (thermal_face_points). (i) Per-point multipliers of one and
 *      the constant ambient reproduce the constant faces (convection on one side, a flux on the opposite one, steady, a
 *      distorted 3 x 3 x 3 box) to 1e-12 of the temperature range, TET4 and TET10. (Amended after the first run, 2026-10-08:
 *      to 1e-13 of the largest temperature. The first measure sat below round-off: the two assemblies add the same terms
 *      in a different order and both solves stop at the solver's tolerance, and the 2.2 K range sits on 320 K, so TET10
 *      read 2.8e-12 of the range, 1.9e-14 of the temperature; TET4 3.8e-13 of the range.) (ii) On the TET10 box with every node
 *      held at 0 K but one interior node, a flux q0 (1 + x/L) on the top face delivers 1.5 q0 L^2 and a convection with
 *      the coefficient h0 and the ambient Ta0 (1 + x/L) delivers 1.5 h0 Ta0 L^2, both in the face's energy ledger and as
 *      minus the sum of the held nodes' reactions, within 1e-12 relative.
 *
 *   make build/tetthermtest && ./build/tetthermtest */
#include "../src/fem/solid.h"
#include "../src/fem/tet.h"
#include "../src/fem/thermal.h"
#include "../src/geom/tetmesh.h"
#include "../src/threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int g_fail, g_pass;
#define CHECK(cond, ...)                                                                                              \
    do {                                                                                                              \
        if (cond) g_pass++;                                                                                           \
        else {                                                                                                        \
            g_fail++;                                                                                                 \
            printf("  FAIL %s:%d: ", __FILE__, __LINE__);                                                             \
            printf(__VA_ARGS__);                                                                                      \
            printf("\n");                                                                                             \
        }                                                                                                             \
    } while (0)

static ThreadPool *g_pool;

/* ---- structured tetrahedral meshes, mapped ---------------------------------------------------------------------------
 * A box of n0 x n1 x n2 cells in parameter space, each cell split into the six Kuhn tetrahedra around its main diagonal
 * (the same diagonal in every cell, so neighbours agree), oriented positively in parameter space; TET10 mid-edge nodes at
 * the parametric midpoints. The map takes parameter points to physical ones: the identity gives straight elements, the
 * cylinder map elements whose edges follow the cylinder. Interior corner nodes may be moved randomly in parameter space
 * (straight elements with distorted shapes). Boundary faces carry the side of the parameter box they lie on. */
typedef void (*MapFn)(void *ctx, const double p[3], double x[3]);

typedef struct {
    int type, npe, nn, ne, nf, n[3];
    double *xyz, *par;
    int *conn, *face_elem;
    unsigned char *face_local, *face_side; /* side: 0 p0 low, 1 p0 high, 2 p1 low, 3 p1 high, 4 p2 low, 5 p2 high */
    unsigned char *node_side;              /* bit s set when the node lies on side s */
} TMesh;

static void tm_free(TMesh *m) {
    free(m->xyz), free(m->par), free(m->conn), free(m->face_elem), free(m->face_local), free(m->face_side), free(m->node_side);
    memset(m, 0, sizeof *m);
}

static double lcg(unsigned *s) {
    *s = *s * 1664525u + 1013904223u;
    return (double)(*s >> 8) / 16777216.0;
}

typedef struct {
    long long key;
    int tet, edge;
} EdgeRef;

static int edgeref_cmp(const void *a, const void *b) {
    const EdgeRef *x = a, *y = b;
    if (x->key != y->key) return x->key < y->key ? -1 : 1;
    return x->tet != y->tet ? (x->tet < y->tet ? -1 : 1) : x->edge - y->edge;
}

static double vol6(const double *a, const double *b, const double *c, const double *d) {
    double u[3], v[3], w[3];
    for (int k = 0; k < 3; k++) u[k] = b[k] - a[k], v[k] = c[k] - a[k], w[k] = d[k] - a[k];
    return u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + u[2] * (v[0] * w[1] - v[1] * w[0]);
}

static void tm_build(TMesh *m, int type, const int n[3], const double lo[3], const double hi[3], MapFn map, void *ctx, double distort, unsigned seed) {
    memset(m, 0, sizeof *m);
    m->type = type, m->npe = tet_nodes(type);
    memcpy(m->n, n, sizeof m->n);
    int nc = (n[0] + 1) * (n[1] + 1) * (n[2] + 1), ncell = n[0] * n[1] * n[2];
    m->ne = 6 * ncell;
    int maxn = nc + (type == SOLID_ELEM_TET10 ? 6 * m->ne : 0);
    m->par = malloc(3 * (size_t)maxn * sizeof(double));
    m->xyz = malloc(3 * (size_t)maxn * sizeof(double));
    m->conn = malloc((size_t)m->npe * m->ne * sizeof(int));
    unsigned s = seed;
    for (int k = 0; k <= n[2]; k++)
        for (int j = 0; j <= n[1]; j++)
            for (int i = 0; i <= n[0]; i++) {
                int id = i + (n[0] + 1) * (j + (n[1] + 1) * k), ijk[3] = {i, j, k};
                double *p = m->par + 3 * (size_t)id;
                bool interior = i > 0 && i < n[0] && j > 0 && j < n[1] && k > 0 && k < n[2];
                for (int d = 0; d < 3; d++) {
                    double hcell = (hi[d] - lo[d]) / n[d];
                    p[d] = ijk[d] == n[d] ? hi[d] : lo[d] + hcell * ijk[d];
                    if (interior && distort > 0) p[d] += distort * hcell * (lcg(&s) - 0.5);
                }
            }
    static const int KUHN[6][4] = {{0, 1, 3, 7}, {0, 1, 5, 7}, {0, 2, 3, 7}, {0, 2, 6, 7}, {0, 4, 5, 7}, {0, 4, 6, 7}};
    int t = 0;
    for (int k = 0; k < n[2]; k++)
        for (int j = 0; j < n[1]; j++)
            for (int i = 0; i < n[0]; i++) {
                int v[8];
                for (int q = 0; q < 8; q++) v[q] = (i + (q & 1)) + (n[0] + 1) * ((j + ((q >> 1) & 1)) + (n[1] + 1) * (k + ((q >> 2) & 1)));
                for (int a = 0; a < 6; a++, t++) {
                    int *c = m->conn + (size_t)m->npe * t;
                    for (int q = 0; q < 4; q++) c[q] = v[KUHN[a][q]];
                    if (vol6(m->par + 3 * (size_t)c[0], m->par + 3 * (size_t)c[1], m->par + 3 * (size_t)c[2], m->par + 3 * (size_t)c[3]) < 0) {
                        int x = c[1];
                        c[1] = c[2], c[2] = x;
                    }
                }
            }
    m->nn = nc;
    if (type == SOLID_ELEM_TET10) {
        EdgeRef *er = malloc(6 * (size_t)m->ne * sizeof *er);
        for (int e = 0; e < m->ne; e++)
            for (int q = 0; q < 6; q++) {
                int a = m->conn[10 * (size_t)e + TET_EDGE[q][0]], b = m->conn[10 * (size_t)e + TET_EDGE[q][1]];
                if (a > b) {
                    int x = a;
                    a = b, b = x;
                }
                er[6 * (size_t)e + q] = (EdgeRef){(long long)a * nc + b, e, q};
            }
        qsort(er, 6 * (size_t)m->ne, sizeof *er, edgeref_cmp);
        for (size_t i = 0; i < 6 * (size_t)m->ne; i++) {
            if (i == 0 || er[i].key != er[i - 1].key) {
                int a = (int)(er[i].key / nc), b = (int)(er[i].key % nc);
                for (int d = 0; d < 3; d++) m->par[3 * (size_t)m->nn + d] = 0.5 * (m->par[3 * (size_t)a + d] + m->par[3 * (size_t)b + d]);
                m->nn++;
            }
            m->conn[10 * (size_t)er[i].tet + 4 + er[i].edge] = m->nn - 1;
        }
        free(er);
    }
    m->node_side = calloc((size_t)m->nn, 1);
    for (int q = 0; q < m->nn; q++) {
        const double *p = m->par + 3 * (size_t)q;
        map(ctx, p, m->xyz + 3 * (size_t)q);
        for (int d = 0; d < 3; d++) {
            double tol = 1e-12 * (hi[d] - lo[d]);
            if (fabs(p[d] - lo[d]) < tol) m->node_side[q] |= (unsigned char)(1 << (2 * d));
            if (fabs(p[d] - hi[d]) < tol) m->node_side[q] |= (unsigned char)(1 << (2 * d + 1));
        }
    }
    m->face_elem = malloc(4 * (size_t)m->ne * sizeof(int));
    m->face_local = malloc(4 * (size_t)m->ne);
    m->face_side = malloc(4 * (size_t)m->ne);
    for (int e = 0; e < m->ne; e++)
        for (int f = 0; f < 4; f++) {
            int common = 0xff;
            for (int q = 0; q < 3; q++) common &= m->node_side[m->conn[(size_t)m->npe * e + TET_FACE[f][q]]];
            for (int sd = 0; sd < 6 && common; sd++)
                if (common & (1 << sd)) {
                    m->face_elem[m->nf] = e, m->face_local[m->nf] = (unsigned char)f, m->face_side[m->nf] = (unsigned char)sd;
                    m->nf++;
                    break;
                }
        }
}

static void map_identity(void *ctx, const double p[3], double x[3]) {
    (void)ctx;
    memcpy(x, p, 3 * sizeof(double));
}

/* (r, theta, z) -> (r cos theta, r sin theta, z); theta = pi/2 lands exactly on the plane x = 0 */
static void map_cylinder(void *ctx, const double p[3], double x[3]) {
    (void)ctx;
    double c = cos(p[1]), s = sin(p[1]);
    if (fabs(p[1] - 0.5 * M_PI) < 1e-15) c = 0, s = 1;
    if (p[1] == 0) c = 1, s = 0;
    x[0] = p[0] * c, x[1] = p[0] * s, x[2] = p[2];
}

static double radius(const double *x) { return sqrt(x[0] * x[0] + x[1] * x[1]); }

/* ---- materials and solves ------------------------------------------------------------------------------------------- */

typedef struct {
    double t[4], k[4], cp[4], rho[4];
    ThermalMaterial m;
} Mat;

static void mat_const(Mat *s, double k, double rho, double cp) {
    memset(s, 0, sizeof *s);
    s->t[0] = 293.15, s->k[0] = k, s->rho[0] = rho, s->cp[0] = cp;
    s->m.k = (ThermalTable){1, s->t, s->k};
    s->m.rho = (ThermalTable){1, s->t, s->rho};
    s->m.cp = (ThermalTable){1, s->t, s->cp};
}

static ThermalModel tmodel(const TMesh *m, const Mat *mt) {
    return (ThermalModel){.nnodes = m->nn, .nelems = m->ne, .xyz = m->xyz, .conn = m->conn, .nmat = 1, .mat = &mt->m, .elem_type = m->type};
}

/* steady solve from T (initial guess, and prescribed values where fixed); stats into st */
static bool steady(const ThermalModel *m, double *T, ThermalStepStats *st, double picard_tol) {
    char err[512];
    ThermalOptions o = {.theta = 1, .pcg_tol = 1e-14, .picard_tol = picard_tol, .max_picard = 200, .pool = g_pool};
    ThermalSolver *s = thermal_create(m, &o, err, sizeof err);
    if (!s) {
        printf("  thermal_create: %s\n", err);
        return false;
    }
    double *T0 = malloc((size_t)m->nnodes * sizeof(double));
    memcpy(T0, T, (size_t)m->nnodes * sizeof(double));
    bool ok = thermal_step(s, m, T0, T, 0, 0, st, err, sizeof err);
    if (!ok) printf("  thermal_step: %s\n", err);
    free(T0);
    thermal_free(s);
    return ok;
}

/* ---- Q: quadrature and element integrals ---------------------------------------------------------------------------- */

static double fact(int n) {
    double f = 1;
    for (int i = 2; i <= n; i++) f *= i;
    return f;
}

static void test_quadrature(void) {
    printf("== Q. quadrature rules and element integrals\n");
    double L[64][4], w[64];
    for (int type = SOLID_ELEM_TET4; type <= SOLID_ELEM_TET10; type++) {
        int deg = type == SOLID_ELEM_TET10 ? 5 : 2, n = thermal_tet_rule(type, false, L, w), bad = 0;
        double worst = 0;
        for (int a = 0; a <= deg; a++)
            for (int b = 0; a + b <= deg; b++)
                for (int c = 0; a + b + c <= deg; c++) {
                    double exact = fact(a) * fact(b) * fact(c) / fact(a + b + c + 3), q = 0;
                    for (int p = 0; p < n; p++) q += w[p] * pow(L[p][1], a) * pow(L[p][2], b) * pow(L[p][3], c);
                    double e = fabs(q - exact) / exact;
                    worst = fmax(worst, e);
                    bad += e > 1e-14;
                }
        printf("  %s volume rule: %d points, monomials to degree %d integrated with relative error %.2e\n", type == SOLID_ELEM_TET10 ? "tet10" : "tet4",
               n, deg, worst);
        CHECK(!bad, "%s volume rule inexact to degree %d (worst %.2e)", type == SOLID_ELEM_TET10 ? "tet10" : "tet4", deg, worst);
        int fdeg = type == SOLID_ELEM_TET10 ? 10 : 6, nf = thermal_tet_rule(type, true, L, w);
        bad = 0, worst = 0;
        for (int a = 0; a <= fdeg; a++)
            for (int b = 0; a + b <= fdeg; b++) {
                double exact = fact(a) * fact(b) / fact(a + b + 2), q = 0;
                for (int p = 0; p < nf; p++) q += w[p] * pow(L[p][1], a) * pow(L[p][2], b);
                double e = fabs(q - exact) / exact;
                worst = fmax(worst, e);
                bad += e > 1e-14;
            }
        printf("  %s face rule: %d points, monomials to degree %d integrated with relative error %.2e\n", type == SOLID_ELEM_TET10 ? "tet10" : "tet4", nf,
               fdeg, worst);
        CHECK(!bad, "%s face rule inexact to degree %d (worst %.2e)", type == SOLID_ELEM_TET10 ? "tet10" : "tet4", fdeg, worst);
    }
    /* a straight TET10 of general shape */
    double X[10][3] = {{0.001, 0.0002, -0.0003}, {0.0041, 0.0007, 0.0001}, {0.0013, 0.0038, 0.0004}, {0.0016, 0.0011, 0.0035}};
    for (int q = 0; q < 6; q++)
        for (int k = 0; k < 3; k++) X[4 + q][k] = 0.5 * (X[TET_EDGE[q][0]][k] + X[TET_EDGE[q][1]][k]);
    int conn[10];
    for (int a = 0; a < 10; a++) conn[a] = a;
    Mat mt;
    mat_const(&mt, 1, 1, 1);
    ThermalModel m = {.nnodes = 10, .nelems = 1, .xyz = &X[0][0], .conn = conn, .nmat = 1, .mat = &mt.m, .elem_type = SOLID_ELEM_TET10};
    double K[100], M[100], ML[10], RS[10];
    CHECK(thermal_element_matrices(&m, 0, K, M, ML, RS) == 10, "element matrices of a straight TET10");
    double V = vol6(X[0], X[1], X[2], X[3]) / 6;
    /* the shape functions as polynomials of the volume coordinates: N_i = 2 L_i^2 - L_i, N_ij = 4 L_i L_j */
    typedef struct {
        int nt;
        double c[3];
        int e[3][4];
    } Poly;
    Poly P[10];
    for (int i = 0; i < 4; i++) {
        P[i].nt = 2;
        P[i].c[0] = 2, P[i].c[1] = -1;
        memset(P[i].e, 0, sizeof P[i].e);
        P[i].e[0][i] = 2, P[i].e[1][i] = 1;
    }
    for (int q = 0; q < 6; q++) {
        Poly *p = &P[4 + q];
        p->nt = 1, p->c[0] = 4;
        memset(p->e, 0, sizeof p->e);
        p->e[0][TET_EDGE[q][0]] = 1, p->e[0][TET_EDGE[q][1]] = 1;
    }
    double worstM = 0, worstK = 0;
    for (int a = 0; a < 10; a++)
        for (int b = 0; b < 10; b++) {
            double s = 0;
            for (int i = 0; i < P[a].nt; i++)
                for (int j = 0; j < P[b].nt; j++) {
                    int e[4], tot = 0;
                    double f = P[a].c[i] * P[b].c[j];
                    for (int k = 0; k < 4; k++) e[k] = P[a].e[i][k] + P[b].e[j][k], tot += e[k], f *= fact(e[k]);
                    s += f * 6 * V / fact(tot + 3);
                }
            worstM = fmax(worstM, fabs(M[10 * a + b] - s) / (V / 70));
        }
    /* the Laplacian with tet.c's own four-point rule, exact for a straight element */
    double Lg[4][4], wg[4], Kref[100] = {0};
    tet_gauss_points(SOLID_ELEM_TET10, Lg, wg);
    for (int g = 0; g < 4; g++) {
        double dN[10][3], J[3][3], dNdx[10][3];
        tet_shape(SOLID_ELEM_TET10, Lg[g], NULL, dN);
        double det = tet_jacobian(SOLID_ELEM_TET10, (const double (*)[3])X, (const double (*)[3])dN, J, dNdx);
        for (int a = 0; a < 10; a++)
            for (int b = 0; b < 10; b++) Kref[10 * a + b] += det * wg[g] * (dNdx[a][0] * dNdx[b][0] + dNdx[a][1] * dNdx[b][1] + dNdx[a][2] * dNdx[b][2]);
    }
    double kscale = 0;
    for (int i = 0; i < 100; i++) kscale = fmax(kscale, fabs(Kref[i]));
    for (int i = 0; i < 100; i++) worstK = fmax(worstK, fabs(K[i] - Kref[i]) / kscale);
    double worstL = 0, worstR = 0;
    for (int a = 0; a < 10; a++) {
        worstL = fmax(worstL, fabs(ML[a] - (a < 4 ? V / 36 : 4 * V / 27)) / V);
        worstR = fmax(worstR, fabs(RS[a] - (a < 4 ? -V / 20 : V / 5)) / V);
    }
    printf("  straight TET10: capacity matrix %.2e, Laplacian %.2e, HRZ weights %.2e, row sums %.2e (relative errors)\n", worstM, worstK, worstL, worstR);
    CHECK(worstM < 1e-13 && worstK < 1e-13 && worstL < 1e-13 && worstR < 1e-13, "TET10 element integrals (M %.2e, K %.2e, ML %.2e, RS %.2e)", worstM,
          worstK, worstL, worstR);
}

/* ---- P: patch tests -------------------------------------------------------------------------------------------------- */

typedef double (*FieldFn)(const double x[3]);
static double f_linear(const double x[3]) { return 400 + 1000 * x[0] + 500 * x[1] - 700 * x[2]; }
static double f_quadratic(const double x[3]) { return 400 + 1e5 * (x[0] * x[0] + 2 * x[1] * x[1] - 0.5 * x[2] * x[2] + x[0] * x[1]); }

static double patch_error(int type, FieldFn f, const Mat *mt, double source) {
    TMesh m;
    int n[3] = {3, 3, 3};
    double lo[3] = {0, 0, 0}, hi[3] = {0.01, 0.008, 0.012};
    tm_build(&m, type, n, lo, hi, map_identity, NULL, 0.35, 7u);
    unsigned char *fixed = calloc((size_t)m.nn, 1);
    double *fixT = calloc((size_t)m.nn, sizeof(double)), *T = malloc((size_t)m.nn * sizeof(double)), *src = malloc((size_t)m.ne * sizeof(double));
    double lo_v = INFINITY, hi_v = -INFINITY;
    for (int q = 0; q < m.nn; q++) {
        double v = f(m.xyz + 3 * (size_t)q);
        lo_v = fmin(lo_v, v), hi_v = fmax(hi_v, v);
        if (m.node_side[q]) fixed[q] = 1, fixT[q] = v;
        T[q] = 400;
    }
    for (int e = 0; e < m.ne; e++) src[e] = source;
    ThermalModel tm = tmodel(&m, mt);
    tm.fixed = fixed, tm.fixed_T = fixT, tm.elem_source = src;
    ThermalStepStats st;
    double err = INFINITY;
    if (steady(&tm, T, &st, 1e-9)) {
        err = 0;
        for (int q = 0; q < m.nn; q++)
            if (!m.node_side[q]) err = fmax(err, fabs(T[q] - f(m.xyz + 3 * (size_t)q)));
        err /= hi_v - lo_v;
    }
    free(fixed), free(fixT), free(T), free(src);
    tm_free(&m);
    return err;
}

static void test_patch(void) {
    printf("== P. patch tests on distorted straight elements\n");
    Mat iso;
    mat_const(&iso, 50, 7800, 500);
    Mat an = iso;
    static double t1[1] = {293.15}, k2[1] = {12}, k3[1] = {80};
    an.m.k = (ThermalTable){1, an.t, an.k};
    an.m.rho = (ThermalTable){1, an.t, an.rho};
    an.m.cp = (ThermalTable){1, an.t, an.cp};
    an.m.k2 = (ThermalTable){1, t1, k2}, an.m.k3 = (ThermalTable){1, t1, k3};
    double c1 = cos(0.5), s1 = sin(0.5), c2 = cos(0.3), s2 = sin(0.3);
    /* a rotation about z by 0.5 then about x by 0.3: rows are the principal directions in global coordinates */
    double R[9] = {c1, s1, 0, -s1 * c2, c1 * c2, s2, s1 * s2, -c1 * s2, c2};
    memcpy(an.m.axes, R, sizeof R);
    double e4 = patch_error(SOLID_ELEM_TET4, f_linear, &iso, 0), e10 = patch_error(SOLID_ELEM_TET10, f_linear, &iso, 0);
    double a4 = patch_error(SOLID_ELEM_TET4, f_linear, &an, 0), a10 = patch_error(SOLID_ELEM_TET10, f_linear, &an, 0);
    /* -k lap T = q with lap T = 1e5 (2 + 4 - 1) for the quadratic field */
    double q10 = patch_error(SOLID_ELEM_TET10, f_quadratic, &iso, -50 * 1e5 * 5);
    printf("  linear field: TET4 %.2e, TET10 %.2e; anisotropic: TET4 %.2e, TET10 %.2e; quadratic with source, TET10 %.2e (of the range)\n", e4, e10, a4,
           a10, q10);
    CHECK(e4 < 1e-9 && e10 < 1e-9 && a4 < 1e-9 && a10 < 1e-9, "linear patch (%.2e %.2e %.2e %.2e)", e4, e10, a4, a10);
    CHECK(q10 < 1e-9, "quadratic patch with a uniform source on TET10 (%.2e)", q10);
}

/* ---- the hollow cylinder ------------------------------------------------------------------------------------------------ */

static const double CYL_A = 0.080, CYL_B = 0.087, CYL_L = 0.006;

static void cylinder_mesh(TMesh *m, int type, int nr, int nt, int nz) {
    int n[3] = {nr, nt, nz};
    double lo[3] = {CYL_A, 0, 0}, hi[3] = {CYL_B, 0.5 * M_PI, CYL_L};
    tm_build(m, type, n, lo, hi, map_cylinder, NULL, 0, 1u);
}

/* faces of the mesh on parameter side `side` with the given kind */
static int side_faces(const TMesh *m, int side, unsigned char kind, double value, double ambient, ThermalFace *out, int nf) {
    for (int i = 0; i < m->nf; i++)
        if (m->face_side[i] == side) out[nf++] = (ThermalFace){m->face_elem[i], m->face_local[i], kind, value, ambient};
    return nf;
}

static void test_cylinder_convection(void) {
    printf("== a. hollow cylinder, convection inside and outside, steady\n");
    const double k = 110, h1 = 2400, T1 = 2348, h2 = 50000, T2 = 310, a = CYL_A, b = CYL_B;
    double qp = (T1 - T2) / (1 / (h1 * 2 * M_PI * a) + log(b / a) / (2 * M_PI * k) + 1 / (h2 * 2 * M_PI * b));
    double Tin = T1 - qp / (h1 * 2 * M_PI * a), Tout = T2 + qp / (h2 * 2 * M_PI * b);
    printf("  closed form: q' = %.6g W/m, inner wall %.4f K, outer wall %.4f K\n", qp, Tin, Tout);
    CHECK(fabs(Tin - 636.19) < 0.005, "the closed form gives the stated 636.19 K (%.4f)", Tin);
    for (int type = SOLID_ELEM_TET10; type >= SOLID_ELEM_TET4; type--) {
        TMesh m;
        cylinder_mesh(&m, type, 3, 32, 2);
        Mat mt;
        mat_const(&mt, k, 2700, 900);
        ThermalFace *f = malloc((size_t)m.nf * sizeof *f);
        int nf = side_faces(&m, 0, THERMAL_CONVECTION, h1, T1, f, 0), nin = nf;
        nf = side_faces(&m, 1, THERMAL_CONVECTION, h2, T2, f, nf);
        int *fg = malloc((size_t)nf * sizeof(int));
        for (int i = 0; i < nf; i++) fg[i] = i < nin ? 0 : 1;
        ThermalModel tm = tmodel(&m, &mt);
        tm.nfaces = nf, tm.faces = f, tm.face_group = fg;
        double *T = malloc((size_t)m.nn * sizeof(double));
        for (int q = 0; q < m.nn; q++) T[q] = 500;
        ThermalStepStats st;
        bool ok = steady(&tm, T, &st, 1e-9);
        CHECK(ok, "steady solve of the cylinder");
        double worst = 0, tmin = INFINITY, tmax = -INFINITY;
        int ninner = 0;
        for (int q = 0; ok && q < m.nn; q++)
            if (m.node_side[q] & 1) {
                worst = fmax(worst, fabs(T[q] - Tin)), tmin = fmin(tmin, T[q]), tmax = fmax(tmax, T[q]);
                ninner++;
            }
        double qin = st.group_boundary[0], qout = st.group_boundary[1];
        double bal = fabs(qin + qout) / fabs(qin), quarter = qp * CYL_L / 4;
        printf("  %s: %d elements, %d nodes; inner surface %d nodes %.4f..%.4f K (worst %.2e K); heat in %.6f W, out %.6f W (closed form %.6f W), "
               "in + out %.2e relative\n",
               type == SOLID_ELEM_TET10 ? "TET10" : "TET4", m.ne, m.nn, ninner, tmin, tmax, worst, qin, -qout, quarter, bal);
        if (type == SOLID_ELEM_TET10) {
            CHECK(ok && worst <= 0.5, "every inner-surface node within 0.5 K of %.2f K (worst %.4f K)", Tin, worst);
            CHECK(ok && bal <= 1e-8, "heat in equals heat out within 1e-8 (%.2e)", bal);
            /* a2: the area the face integrals see, against the cylinder's and the flat corner triangles' */
            double area = 0, flat = 0;
            for (int i = 0; i < nin; i++) {
                area += thermal_face_area(&tm, f[i].elem, f[i].face);
                const int *c = m.conn + 10 * (size_t)f[i].elem;
                const double *p0 = m.xyz + 3 * (size_t)c[TET_FACE[f[i].face][0]], *p1 = m.xyz + 3 * (size_t)c[TET_FACE[f[i].face][1]],
                             *p2 = m.xyz + 3 * (size_t)c[TET_FACE[f[i].face][2]];
                double u[3], v[3];
                for (int d = 0; d < 3; d++) u[d] = p1[d] - p0[d], v[d] = p2[d] - p0[d];
                double nx = u[1] * v[2] - u[2] * v[1], ny = u[2] * v[0] - u[0] * v[2], nz = u[0] * v[1] - u[1] * v[0];
                flat += 0.5 * sqrt(nx * nx + ny * ny + nz * nz);
            }
            double exact = 0.5 * M_PI * a * CYL_L;
            printf("  a2: inner area %.10e m2 on the curved faces (%.2e relative), %.10e m2 on the flat corner triangles (%.2e); cylinder %.10e m2\n", area,
                   (area - exact) / exact, flat, (flat - exact) / exact, exact);
            CHECK(fabs(area - exact) / exact <= 1e-6, "the curved faces carry the cylinder's area within 1e-6 (%.2e)", (area - exact) / exact);
        }
        free(f), free(fg), free(T);
        tm_free(&m);
    }
}

/* the exact logarithmic profile between prescribed surface temperatures */
static const double LOG_TA = 473.15, LOG_TB = 323.15;
static double log_profile(double r) { return LOG_TA + (LOG_TB - LOG_TA) * log(r / CYL_A) / log(CYL_B / CYL_A); }

/* Gauss-Legendre on [0, 1] for the error integral, independent of the solver's rules */
static void gl01(int n, double *x, double *w) {
    for (int i = 0; i < n; i++) {
        double z = cos(M_PI * (i + 0.75) / (n + 0.5)), p0 = 1, p1 = z, dp = 1;
        for (int it = 0; it < 100; it++) {
            p0 = 1, p1 = z;
            for (int k = 2; k <= n; k++) {
                double p2 = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k;
                p0 = p1, p1 = p2;
            }
            dp = n * (z * p1 - p0) / (z * z - 1);
            double dz = p1 / dp;
            z -= dz;
            if (fabs(dz) < 1e-16) break;
        }
        x[i] = 0.5 * (1 - z), w[i] = 1.0 / ((1 - z * z) * dp * dp);
    }
}

/* L2 norm of T_h - T_exact over the mesh with a 5 x 5 x 5 collapsed Gauss rule on every element */
static double l2_error(const TMesh *m, const double *T, double (*exact)(double r)) {
    double x[5], w[5], sum = 0;
    gl01(5, x, w);
    int type = m->type, npe = m->npe;
    for (int e = 0; e < m->ne; e++) {
        double X[10][3], Te[10];
        for (int a = 0; a < npe; a++) memcpy(X[a], m->xyz + 3 * (size_t)m->conn[(size_t)npe * e + a], sizeof X[a]), Te[a] = T[m->conn[(size_t)npe * e + a]];
        for (int i = 0; i < 5; i++)
            for (int j = 0; j < 5; j++)
                for (int k = 0; k < 5; k++) {
                    /* (u, v, w) in the cube -> xi = u, eta = (1 - u) v, zeta = (1 - u)(1 - v) w, Jacobian (1 - u)^2 (1 - v) */
                    double u = x[i], v = x[j], s = x[k];
                    double L[4] = {0, u, (1 - u) * v, (1 - u) * (1 - v) * s};
                    L[0] = 1 - L[1] - L[2] - L[3];
                    double N[10], dN[10][3], J[3][3], p[3] = {0, 0, 0}, th = 0;
                    tet_shape(type, L, N, dN);
                    double det = tet_jacobian(type, (const double (*)[3])X, (const double (*)[3])dN, J, NULL);
                    for (int a = 0; a < npe; a++) {
                        th += N[a] * Te[a];
                        for (int d = 0; d < 3; d++) p[d] += N[a] * X[a][d];
                    }
                    double d = th - exact(radius(p));
                    sum += w[i] * w[j] * w[k] * (1 - u) * (1 - u) * (1 - v) * det * d * d;
                }
    }
    return sqrt(sum);
}

static void test_convergence(void) {
    printf("== b. convergence against the logarithmic profile (prescribed surface temperatures)\n");
    for (int type = SOLID_ELEM_TET10; type >= SOLID_ELEM_TET4; type--) {
        double E[4];
        int nel[4];
        for (int lvl = 0; lvl < 4; lvl++) {
            int nr = 1 << lvl;
            TMesh m;
            cylinder_mesh(&m, type, nr, 8 * nr, nr);
            Mat mt;
            mat_const(&mt, 110, 2700, 900);
            unsigned char *fixed = calloc((size_t)m.nn, 1);
            double *fixT = calloc((size_t)m.nn, sizeof(double)), *T = malloc((size_t)m.nn * sizeof(double));
            for (int q = 0; q < m.nn; q++) {
                if (m.node_side[q] & 1) fixed[q] = 1, fixT[q] = LOG_TA;
                if (m.node_side[q] & 2) fixed[q] = 1, fixT[q] = LOG_TB;
                T[q] = fixed[q] ? fixT[q] : 400;
            }
            ThermalModel tm = tmodel(&m, &mt);
            tm.fixed = fixed, tm.fixed_T = fixT;
            ThermalStepStats st;
            E[lvl] = steady(&tm, T, &st, 1e-9) ? l2_error(&m, T, log_profile) : NAN;
            nel[lvl] = m.ne;
            free(fixed), free(fixT), free(T);
            tm_free(&m);
        }
        double p[3];
        for (int i = 0; i < 3; i++) p[i] = log2(E[i] / E[i + 1]);
        printf("  %s: elements %d %d %d %d; L2 error %.3e %.3e %.3e %.3e K m^1.5; observed order %.3f %.3f %.3f\n", type == SOLID_ELEM_TET10 ? "TET10" : "TET4",
               nel[0], nel[1], nel[2], nel[3], E[0], E[1], E[2], E[3], p[0], p[1], p[2]);
        if (type == SOLID_ELEM_TET10) CHECK(p[0] >= 2.7 && p[1] >= 2.7 && p[2] >= 2.7, "TET10 L2 order at least 2.7 (%.3f %.3f %.3f)", p[0], p[1], p[2]);
    }
}

/* ---- the sphere ----------------------------------------------------------------------------------------------------------- */

typedef struct {
    double c[3], r;
} Sphere;

static double sphere_sdf(void *ctx, const double p[3]) {
    const Sphere *s = ctx;
    double d[3] = {p[0] - s->c[0], p[1] - s->c[1], p[2] - s->c[2]};
    return sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) - s->r;
}

static void sphere_project(void *ctx, const double p[3], double q[3]) {
    const Sphere *s = ctx;
    double d[3] = {p[0] - s->c[0], p[1] - s->c[1], p[2] - s->c[2]}, l = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    for (int k = 0; k < 3; k++) q[k] = s->c[k] + (l > 0 ? d[k] / l * s->r : (k == 0 ? s->r : 0));
}

static bool sphere_mesh(const Sphere *sp, double h, double isize, TetMesh *m) {
    TetMeshSettings s = {0};
    s.surface_size = h, s.interior_size = isize, s.order = 2;
    for (int k = 0; k < 3; k++) s.lo[k] = sp->c[k] - sp->r, s.hi[k] = sp->c[k] + sp->r;
    s.sdf = sphere_sdf, s.project = sphere_project, s.ctx = (void *)sp, s.ref_volume = 4.0 / 3.0 * M_PI * sp->r * sp->r * sp->r, s.pool = g_pool;
    char err[256];
    bool ok = tetmesh_generate(&s, m, err, sizeof err);
    if (!ok) printf("  tetmesh: %s\n", err);
    return ok;
}

/* the element containing p and its volume coordinates, -1 when none */
static int locate(const TetMesh *m, const double p[3], double L[4]) {
    for (int e = 0; e < m->nelems; e++) {
        double X[10][3], lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
        for (int a = 0; a < m->npe; a++)
            for (int k = 0; k < 3; k++) {
                X[a][k] = m->xyz[3 * (size_t)m->conn[(size_t)m->npe * e + a] + k];
                lo[k] = fmin(lo[k], X[a][k]), hi[k] = fmax(hi[k], X[a][k]);
            }
        if (p[0] < lo[0] || p[0] > hi[0] || p[1] < lo[1] || p[1] > hi[1] || p[2] < lo[2] || p[2] > hi[2]) continue;
        if (tet_point_coords(m->npe == 10 ? SOLID_ELEM_TET10 : SOLID_ELEM_TET4, (const double (*)[3])X, p, 1e-12, L)) return e;
    }
    return -1;
}

static double interp_at(const TetMesh *m, const double *T, int e, const double L[4]) {
    double N[10], v = 0;
    tet_shape(m->npe == 10 ? SOLID_ELEM_TET10 : SOLID_ELEM_TET4, L, N, NULL);
    for (int a = 0; a < m->npe; a++) v += N[a] * T[m->conn[(size_t)m->npe * e + a]];
    return v;
}

/* the series solution of a convectively cooled sphere: (T - Ta)/(T0 - Ta) at r/R = rs */
static double sphere_series(double Bi, double Fo, double rs) {
    double sum = 0;
    for (int n = 1; n <= 200; n++) {
        double lo = (n - 1) * M_PI + 1e-12, hi = n * M_PI - 1e-12;
        for (int it = 0; it < 200; it++) { /* f = 1 - z cot z - Bi rises from -inf (or -Bi) to +inf on the interval */
            double mid = 0.5 * (lo + hi), f = 1 - mid * cos(mid) / sin(mid) - Bi;
            if (f > 0) hi = mid;
            else lo = mid;
        }
        double z = 0.5 * (lo + hi), C = 4 * (sin(z) - z * cos(z)) / (2 * z - sin(2 * z));
        double term = C * exp(-z * z * Fo) * (rs > 0 ? sin(z * rs) / (z * rs) : 1);
        sum += term;
        if (z * z * Fo > 60) break;
    }
    return sum;
}

static void test_sphere_transient(void) {
    printf("== c. sphere cooled by convection against the series solution\n");
    const double R = 0.01, k = 20, rho = 8000, cp = 500, Bi = 1, T0 = 500, Ta = 300, Fo = 0.1;
    const double alpha = k / (rho * cp), h = Bi * k / R, tend = Fo * R * R / alpha;
    Sphere sp = {{0.000123, -0.000071, 0.000049}, R};
    TetMesh tm;
    if (!sphere_mesh(&sp, R / 8, R / 4, &tm)) {
        CHECK(false, "sphere mesh");
        return;
    }
    double c0 = sphere_series(Bi, Fo, 0), cs = sphere_series(Bi, Fo, 1);
    printf("  %d TET10 elements, %d nodes, %d boundary faces; series at Fo = %.2f: centre %.6f, surface %.6f of the initial excess\n", tm.nelems, tm.nnodes,
           tm.nfaces, Fo, c0, cs);
    Mat mt;
    mat_const(&mt, k, rho, cp);
    ThermalFace *f = malloc((size_t)tm.nfaces * sizeof *f);
    for (int i = 0; i < tm.nfaces; i++) f[i] = (ThermalFace){tm.face_elem[i], tm.face_local[i], THERMAL_CONVECTION, h, Ta};
    unsigned char *on_surface = calloc((size_t)tm.nnodes, 1);
    for (int i = 0; i < tm.nfaces; i++) {
        int idx[6], nfn = tet_face_nodes(SOLID_ELEM_TET10, tm.face_local[i], idx);
        for (int q = 0; q < nfn; q++) on_surface[tm.conn[10 * (size_t)tm.face_elem[i] + idx[q]]] = 1;
    }
    double Lc[4];
    int ec = locate(&tm, sp.c, Lc);
    CHECK(ec >= 0, "the centre lies in an element");
    for (int consistent = 1; consistent >= 0; consistent--) {
        ThermalModel m = {.nnodes = tm.nnodes, .nelems = tm.nelems, .xyz = tm.xyz, .conn = tm.conn, .nmat = 1, .mat = &mt.m, .nfaces = tm.nfaces,
                          .faces = f, .elem_type = SOLID_ELEM_TET10};
        ThermalOptions o = {.theta = 0.5, .consistent_capacity = consistent, .pcg_tol = 1e-13, .pool = g_pool};
        char err[512];
        ThermalSolver *s = thermal_create(&m, &o, err, sizeof err);
        CHECK(s != NULL, "thermal_create: %s", err);
        if (!s) continue;
        double *Ta0 = malloc((size_t)tm.nnodes * sizeof(double)), *Tb = malloc((size_t)tm.nnodes * sizeof(double));
        for (int q = 0; q < tm.nnodes; q++) Ta0[q] = T0;
        int nsteps = 50;
        double dt = tend / nsteps, worst_bal = 0;
        bool ok = true;
        for (int i = 0; i < nsteps && ok; i++) {
            ThermalStepStats st;
            ok = thermal_step(s, &m, Ta0, Tb, i * dt, dt, &st, err, sizeof err);
            if (!ok) printf("  step %d: %s\n", i, err);
            worst_bal = fmax(worst_bal, st.balance_error);
            double *x = Ta0;
            Ta0 = Tb, Tb = x;
        }
        CHECK(ok, "the transient ran");
        double ecentre = NAN, esurf = 0, rms = 0;
        int ns = 0;
        if (ok && ec >= 0) {
            double th = (interp_at(&tm, Ta0, ec, Lc) - Ta) / (T0 - Ta);
            ecentre = fabs(th - c0) / c0;
            for (int q = 0; q < tm.nnodes; q++) {
                if (!on_surface[q]) continue;
                const double *x = tm.xyz + 3 * (size_t)q;
                double r = sqrt((x[0] - sp.c[0]) * (x[0] - sp.c[0]) + (x[1] - sp.c[1]) * (x[1] - sp.c[1]) + (x[2] - sp.c[2]) * (x[2] - sp.c[2]));
                double ex = sphere_series(Bi, Fo, r / R), e = fabs((Ta0[q] - Ta) / (T0 - Ta) - ex) / ex;
                esurf = fmax(esurf, e), rms += e * e, ns++;
            }
            rms = sqrt(rms / (ns ? ns : 1));
        }
        printf("  %s capacity: centre excess error %.3f %%, surface nodes worst %.3f %% (rms %.3f %%, %d nodes); worst step balance %.1e\n",
               consistent ? "consistent" : "HRZ-lumped", 100 * ecentre, 100 * esurf, 100 * rms, ns, worst_bal);
        CHECK(ecentre <= 0.005 && esurf <= 0.005, "%s capacity: centre and every surface node within 0.5 %% (%.3f %%, %.3f %%)",
              consistent ? "consistent" : "HRZ-lumped", 100 * ecentre, 100 * esurf);
        free(Ta0), free(Tb);
        thermal_free(s);
    }
    free(f), free(on_surface);
    tetmesh_free(&tm);
}

static void test_sphere_radiation(void) {
    printf("== r. sphere with a uniform source radiating to its surroundings, steady\n");
    const double R = 0.01, k = 20, q = 1e7, eps = 0.8, Ta = 300;
    double Ts = pow(q * R / 3 / (eps * THERMAL_SIGMA) + pow(Ta, 4), 0.25), Tc = Ts + q * R * R / (6 * k);
    Sphere sp = {{0.000123, -0.000071, 0.000049}, R};
    TetMesh tm;
    if (!sphere_mesh(&sp, R / 8, R / 4, &tm)) {
        CHECK(false, "sphere mesh");
        return;
    }
    Mat mt;
    mat_const(&mt, k, 8000, 500);
    ThermalFace *f = malloc((size_t)tm.nfaces * sizeof *f);
    for (int i = 0; i < tm.nfaces; i++) f[i] = (ThermalFace){tm.face_elem[i], tm.face_local[i], THERMAL_RADIATION, eps, Ta};
    double *src = malloc((size_t)tm.nelems * sizeof(double)), *T = malloc((size_t)tm.nnodes * sizeof(double));
    for (int e = 0; e < tm.nelems; e++) src[e] = q;
    for (int n = 0; n < tm.nnodes; n++) T[n] = 900;
    ThermalModel m = {.nnodes = tm.nnodes, .nelems = tm.nelems, .xyz = tm.xyz, .conn = tm.conn, .nmat = 1, .mat = &mt.m, .elem_source = src,
                      .nfaces = tm.nfaces, .faces = f, .elem_type = SOLID_ELEM_TET10};
    ThermalStepStats st;
    bool ok = steady(&m, T, &st, 1e-10);
    CHECK(ok, "steady radiation solve");
    double worst = 0, ec = NAN;
    for (int i = 0; ok && i < tm.nfaces; i++) {
        int idx[6], nfn = tet_face_nodes(SOLID_ELEM_TET10, tm.face_local[i], idx);
        for (int a = 0; a < nfn; a++) worst = fmax(worst, fabs(T[tm.conn[10 * (size_t)tm.face_elem[i] + idx[a]]] - Ts));
    }
    double Lc[4];
    int e = locate(&tm, sp.c, Lc);
    if (ok && e >= 0) ec = fabs(interp_at(&tm, T, e, Lc) - Tc);
    double bal = fabs(st.source_energy + st.boundary_energy) / st.source_energy;
    printf("  closed form surface %.4f K, centre %.4f K; surface nodes worst %.4f K off, centre %.4f K off; source %.6f W, radiated %.6f W (%.2e)\n", Ts, Tc,
           worst, ec, st.source_energy, -st.boundary_energy, bal);
    CHECK(ok && worst <= 0.1 && ec <= 0.1, "surface within 0.1 K (%.4f) and centre within 0.1 K (%.4f)", worst, ec);
    CHECK(ok && bal <= 1e-9, "radiated power equals the source within 1e-9 (%.2e)", bal);
    free(f), free(src), free(T);
    tetmesh_free(&tm);
}

/* ---- d: thermal stress ------------------------------------------------------------------------------------------------- */

typedef struct {
    double a, b, Ta, Tb, Tref, E, nu, alpha;
} Tube;

static double tube_I(const Tube *t, double r) {
    double A = t->Ta - t->Tref, B = (t->Tb - t->Ta) / log(t->b / t->a);
    return A * (r * r - t->a * t->a) / 2 + B * (r * r * log(r / t->a) / 2 - (r * r - t->a * t->a) / 4);
}

static void tube_stress(const Tube *t, double r, double s[3]) {
    double Ep = t->E * t->alpha / (1 - t->nu), Ib = tube_I(t, t->b), Ir = tube_I(t, r), d2 = t->b * t->b - t->a * t->a;
    double dT = t->Ta + (t->Tb - t->Ta) * log(r / t->a) / log(t->b / t->a) - t->Tref;
    s[0] = Ep / (r * r) * ((r * r - t->a * t->a) / d2 * Ib - Ir);
    s[1] = Ep / (r * r) * ((r * r + t->a * t->a) / d2 * Ib + Ir) - Ep * dT;
    s[2] = Ep * (2 * Ib / d2 - dT);
}

/* thermal strain at the structural quadrature points of every element from the nodal temperature */
static double *gp_thermal_strain(int type, const int *conn, int ne, const double *T, double Tref, double alpha) {
    int npe = tet_nodes(type), ng = tet_gauss_count(type);
    double L[TET_MAX_GP][4], w[TET_MAX_GP];
    tet_gauss_points(type, L, w);
    double *e0 = calloc(6 * (size_t)ng * ne, sizeof(double));
    for (int e = 0; e < ne; e++)
        for (int g = 0; g < ng; g++) {
            double N[10], Tg = 0;
            tet_shape(type, L[g], N, NULL);
            for (int a = 0; a < npe; a++) Tg += N[a] * T[conn[(size_t)npe * e + a]];
            for (int k = 0; k < 3; k++) e0[6 * ((size_t)ng * e + g) + k] = alpha * (Tg - Tref);
        }
    return e0;
}

static void test_thermal_stress(void) {
    printf("== d. thermal stress in the tube: generalized plane strain, free ends (Timoshenko and Goodier)\n");
    Tube tb = {CYL_A, CYL_B, LOG_TA, LOG_TB, 293.15, 70e9, 0.33, 21e-6};
    TMesh m;
    cylinder_mesh(&m, SOLID_ELEM_TET10, 4, 32, 2);
    /* the temperature: the TET10 thermal solution with the surface temperatures prescribed */
    Mat mt;
    mat_const(&mt, 110, 2700, 900);
    unsigned char *fixed = calloc((size_t)m.nn, 1);
    double *fixT = calloc((size_t)m.nn, sizeof(double)), *T = malloc((size_t)m.nn * sizeof(double));
    for (int q = 0; q < m.nn; q++) {
        if (m.node_side[q] & 1) fixed[q] = 1, fixT[q] = tb.Ta;
        if (m.node_side[q] & 2) fixed[q] = 1, fixT[q] = tb.Tb;
        T[q] = fixed[q] ? fixT[q] : 400;
    }
    ThermalModel tm = tmodel(&m, &mt);
    tm.fixed = fixed, tm.fixed_T = fixT;
    ThermalStepStats st;
    bool ok = steady(&tm, T, &st, 1e-9);
    CHECK(ok, "steady temperature of the tube");
    double terr = 0;
    for (int q = 0; q < m.nn; q++) terr = fmax(terr, fabs(T[q] - log_profile(radius(m.xyz + 3 * (size_t)q))));
    printf("  temperature: largest nodal deviation from the logarithmic profile %.2e K\n", terr);
    /* supports: cut planes held normal to themselves, bottom held axially, top at the closed form's axial strain */
    double Ib = tube_I(&tb, tb.b), epsz = 2 * tb.alpha * Ib / (tb.b * tb.b - tb.a * tb.a);
    unsigned char *fx = calloc(3 * (size_t)m.nn, 1);
    double *fv = calloc(3 * (size_t)m.nn, sizeof(double));
    for (int q = 0; q < m.nn; q++) {
        if (m.node_side[q] & 4) fx[3 * q + 1] = 1;  /* theta = 0: the plane y = 0 */
        if (m.node_side[q] & 8) fx[3 * q + 0] = 1;  /* theta = pi/2: the plane x = 0 */
        if (m.node_side[q] & 16) fx[3 * q + 2] = 1; /* bottom */
        if (m.node_side[q] & 32) fx[3 * q + 2] = 1, fv[3 * q + 2] = epsz * CYL_L;
    }
    double *e0 = gp_thermal_strain(SOLID_ELEM_TET10, m.conn, m.ne, T, tb.Tref, tb.alpha);
    SolidMaterial sm = {tb.E, tb.nu, 2700};
    HexModel hm = {m.nn, m.ne, m.xyz, m.conn, NULL, 1, &sm, HEX8_INCOMPATIBLE, .elem_type = SOLID_ELEM_TET10};
    SolidLoads L = {fx, fv, NULL, NULL, {0, 0, 0}, .eps0_gp = e0};
    SolidOptions so = {SOLID_SOLVER_DIRECT, 1e-12, 0, 0, g_pool, NULL, NULL};
    SolidResult r;
    char err[512];
    bool sok = ok && solid_solve(&hm, &L, &so, &r, err, sizeof err);
    CHECK(sok, "structural solve: %s", err);
    if (sok) {
        double sa[3], sb[3];
        tube_stress(&tb, tb.a, sa), tube_stress(&tb, tb.b, sb);
        double scale = fmax(fabs(sa[1]), fabs(sb[1]));
        printf("  closed form, MPa: inner sigma_r %.4f, sigma_theta %.4f, sigma_z %.4f; outer %.4f, %.4f, %.4f; axial strain %.6e\n", 1e-6 * sa[0],
               1e-6 * sa[1], 1e-6 * sa[2], 1e-6 * sb[0], 1e-6 * sb[1], 1e-6 * sb[2], epsz);
        double worst[2][3] = {{0, 0, 0}, {0, 0, 0}}, vmin[2][3], vmax[2][3];
        int count[2] = {0, 0};
        for (int s2 = 0; s2 < 2; s2++)
            for (int c = 0; c < 3; c++) vmin[s2][c] = INFINITY, vmax[s2][c] = -INFINITY;
        for (int q = 0; q < m.nn; q++) {
            const double *x = m.xyz + 3 * (size_t)q;
            if (fabs(x[2] - 0.5 * CYL_L) > 1e-12 || !(m.node_side[q] & 3)) continue;
            int s2 = (m.node_side[q] & 1) ? 0 : 1;
            const double *ex = s2 ? sb : sa, *sg = r.node_stress + 6 * (size_t)q;
            double rr = radius(x), n[2] = {x[0] / rr, x[1] / rr};
            /* sigma_r = n . s . n, sigma_theta = t . s . t with t = (-n_y, n_x), Voigt [xx, yy, zz, xy, yz, zx] */
            double srr = n[0] * n[0] * sg[0] + n[1] * n[1] * sg[1] + 2 * n[0] * n[1] * sg[3];
            double stt = n[1] * n[1] * sg[0] + n[0] * n[0] * sg[1] - 2 * n[0] * n[1] * sg[3];
            double v[3] = {srr, stt, sg[2]};
            double e[3] = {fabs(srr - ex[0]) / scale, fabs(stt - ex[1]) / fabs(ex[1]), fabs(sg[2] - ex[2]) / fabs(ex[2])};
            for (int c = 0; c < 3; c++) worst[s2][c] = fmax(worst[s2][c], e[c]), vmin[s2][c] = fmin(vmin[s2][c], v[c]), vmax[s2][c] = fmax(vmax[s2][c], v[c]);
            count[s2]++;
        }
        static const char *const NM[3] = {"sigma_r", "sigma_theta", "sigma_z"};
        for (int s2 = 0; s2 < 2; s2++) {
            printf("  %s surface, %d nodes at mid-height:", s2 ? "outer" : "inner", count[s2]);
            for (int c = 0; c < 3; c++) printf(" %s %.3f..%.3f MPa (%.3f %%)", NM[c], 1e-6 * vmin[s2][c], 1e-6 * vmax[s2][c], 100 * worst[s2][c]);
            printf("\n");
            CHECK(count[s2] > 0 && worst[s2][0] <= 0.01 && worst[s2][1] <= 0.01 && worst[s2][2] <= 0.01, "%s surface stresses within 1 %% (%.3f %.3f %.3f %%)",
                  s2 ? "outer" : "inner", 100 * worst[s2][0], 100 * worst[s2][1], 100 * worst[s2][2]);
        }
        printf("  balance: equilibrium error %.2e (strain energy %.6e J)\n", r.equilibrium_error, r.strain_energy);
        CHECK(r.equilibrium_error <= 1e-9, "equilibrium of the thermal-stress solve (%.2e)", r.equilibrium_error);
        solid_result_free(&r);
    }
    free(e0), free(fx), free(fv), free(fixed), free(fixT), free(T);
    tm_free(&m);

    /* d2: a linear temperature in a body held statically determinately is stress free at every quadrature point */
    TMesh b;
    int n[3] = {3, 2, 2};
    double lo[3] = {0, 0, 0}, hi[3] = {0.03, 0.02, 0.02};
    tm_build(&b, SOLID_ELEM_TET10, n, lo, hi, map_identity, NULL, 0.3, 11u);
    double *Tl = malloc((size_t)b.nn * sizeof(double)), dTmax = 0;
    for (int q = 0; q < b.nn; q++) {
        const double *x = b.xyz + 3 * (size_t)q;
        Tl[q] = 293.15 + 100 + 2000 * x[0] - 1000 * x[1] + 500 * x[2];
        dTmax = fmax(dTmax, fabs(Tl[q] - 293.15));
    }
    unsigned char *fx2 = calloc(3 * (size_t)b.nn, 1);
    int c0 = 0, cx = b.n[0], cy = (b.n[0] + 1) * b.n[1]; /* corners (0,0,0), (Lx,0,0), (0,Ly,0) */
    fx2[3 * c0] = fx2[3 * c0 + 1] = fx2[3 * c0 + 2] = 1, fx2[3 * cx + 1] = fx2[3 * cx + 2] = 1, fx2[3 * cy + 2] = 1;
    double *eg = gp_thermal_strain(SOLID_ELEM_TET10, b.conn, b.ne, Tl, 293.15, 21e-6), *ee = calloc(6 * (size_t)b.ne, sizeof(double));
    for (int e = 0; e < b.ne; e++) { /* the earlier path: one strain per element, at the element's mean temperature */
        double m4 = 0;
        for (int g = 0; g < 4; g++) m4 += 0.25 * eg[6 * (4 * (size_t)e + g)];
        for (int k = 0; k < 3; k++) ee[6 * (size_t)e + k] = m4;
    }
    HexModel hb = {b.nn, b.ne, b.xyz, b.conn, NULL, 1, &sm, HEX8_INCOMPATIBLE, .elem_type = SOLID_ELEM_TET10};
    double smax[2] = {0, 0};
    for (int path = 0; path < 2; path++) {
        SolidLoads Lb = {fx2, NULL, NULL, path ? ee : NULL, {0, 0, 0}, .eps0_gp = path ? NULL : eg};
        SolidResult rb;
        if (!solid_solve(&hb, &Lb, &so, &rb, err, sizeof err)) {
            CHECK(false, "d2 solve: %s", err);
            continue;
        }
        for (size_t i = 0; i < 6 * 4 * (size_t)b.ne; i++) smax[path] = fmax(smax[path], fabs(rb.gp_stress[i]));
        solid_result_free(&rb);
    }
    double ref = 70e9 * 21e-6 * dTmax;
    printf("  d2: linear temperature, free expansion: largest quadrature-point stress %.2e of E alpha dT with the strain at every point, %.2e "
           "with one strain per element (reported)\n",
           smax[0] / ref, smax[1] / ref);
    CHECK(smax[0] / ref <= 1e-9, "a linear temperature leaves the body stress free (%.2e)", smax[0] / ref);
    free(Tl), free(fx2), free(eg), free(ee);
    tm_free(&b);
}

/* ---- e: energy with a latent heat ------------------------------------------------------------------------------------------- */

static void test_energy(void) {
    printf("== e. energy balance and enthalpy through melting and refreezing\n");
    static double tk[2] = {300, 1000}, vk[2] = {30, 25}, tc[2] = {300, 1000}, vc[2] = {500, 700}, tr[1] = {300}, vr[1] = {7800};
    ThermalMaterial mat;
    memset(&mat, 0, sizeof mat);
    mat.k = (ThermalTable){2, tk, vk}, mat.cp = (ThermalTable){2, tc, vc}, mat.rho = (ThermalTable){1, tr, vr};
    mat.latent_heat = 2.6e5, mat.solidus = 900, mat.liquidus = 950;
    for (int type = SOLID_ELEM_TET4; type <= SOLID_ELEM_TET10; type++)
        for (int consistent = 0; consistent < 2; consistent++) {
            TMesh m;
            int n[3] = {4, 2, 2};
            double lo[3] = {0, 0, 0}, hi[3] = {0.02, 0.005, 0.005};
            tm_build(&m, type, n, lo, hi, map_identity, NULL, 0.2, 3u);
            ThermalFace *heat = malloc((size_t)m.nf * sizeof *heat), *cool = malloc((size_t)m.nf * sizeof *cool);
            int nh = side_faces(&m, 0, THERMAL_FLUX, 2e6, 0, heat, 0), nc = 0;
            for (int sd = 0; sd < 6; sd++) nc = side_faces(&m, sd, THERMAL_CONVECTION, 500, 300, cool, nc);
            ThermalModel tm = {.nnodes = m.nn, .nelems = m.ne, .xyz = m.xyz, .conn = m.conn, .nmat = 1, .mat = &mat, .elem_type = type};
            ThermalOptions o = {.theta = 1, .consistent_capacity = consistent, .picard_tol = 1e-10, .max_picard = 200, .pcg_tol = 1e-14, .pool = g_pool};
            char err[512];
            ThermalSolver *s = thermal_create(&tm, &o, err, sizeof err);
            CHECK(s != NULL, "create: %s", err);
            double *T0 = malloc((size_t)m.nn * sizeof(double)), *T1 = malloc((size_t)m.nn * sizeof(double)), worst_bal = 0, worst_mis = 0, liquid = 0,
                   liquid_end = 0, stored = 0, supplied = 0;
            for (int q = 0; q < m.nn; q++) T0[q] = 850;
            bool ok = s != NULL;
            for (int i = 0; i < 60 && ok; i++) {
                bool heating = i < 30;
                tm.nfaces = heating ? nh : nc, tm.faces = heating ? heat : cool;
                ThermalStepStats st;
                ok = thermal_step(s, &tm, T0, T1, 0.05 * i, 0.05, &st, err, sizeof err);
                if (!ok) {
                    printf("  step %d: %s\n", i, err);
                    break;
                }
                worst_bal = fmax(worst_bal, st.balance_error), worst_mis = fmax(worst_mis, st.enthalpy_mismatch);
                liquid = fmax(liquid, st.liquid_volume), liquid_end = st.liquid_volume;
                stored += st.stored_energy, supplied += st.source_energy + st.boundary_energy + st.prescribed_energy;
                double *x = T0;
                T0 = T1, T1 = x;
            }
            printf("  %s %s: worst step balance %.1e, enthalpy mismatch %.1e; largest molten volume %.3g mm3, %.3g mm3 at the end; stored %.6g J, "
                   "supplied %.6g J\n",
                   type == SOLID_ELEM_TET10 ? "TET10" : "TET4", consistent ? "consistent" : (type == SOLID_ELEM_TET10 ? "HRZ-lumped" : "lumped"), worst_bal,
                   worst_mis, 1e9 * liquid, 1e9 * liquid_end, stored, supplied);
            CHECK(ok && worst_bal <= 1e-8 && worst_mis <= 1e-8, "balance %.1e and enthalpy mismatch %.1e below 1e-8", worst_bal, worst_mis);
            CHECK(ok && liquid > 0, "the part melted (%.3g mm3)", 1e9 * liquid);
            free(T0), free(T1), free(heat), free(cool);
            thermal_free(s);
            tm_free(&m);
        }
}

/* ---- k: temperature-dependent conductivity ------------------------------------------------------------------------------ */

static double kirchhoff_T(double x, double L) {
    /* k = 10 + 0.05 (T - 300): Phi(T) = 10 (T - 300) + 0.025 (T - 300)^2 falls linearly from Phi(500) = 3000 to 0 */
    double phi = 3000 * (1 - x / L);
    return 300 + (-10 + sqrt(100 + 0.1 * phi)) / 0.05;
}

static void test_kirchhoff(void) {
    printf("== k. temperature-dependent conductivity at the quadrature points (Kirchhoff transform)\n");
    static double tt[2] = {300, 500}, kk[2] = {10, 20}, one[1] = {1}, rho[1] = {8000}, cp[1] = {500};
    ThermalMaterial mat;
    memset(&mat, 0, sizeof mat);
    mat.k = (ThermalTable){2, tt, kk}, mat.cp = (ThermalTable){1, one, cp}, mat.rho = (ThermalTable){1, one, rho};
    double err[2];
    for (int i = 0; i < 2; i++) {
        TMesh m;
        int n[3] = {4 << i, 1 << i, 1 << i}; /* refined in all three directions (see the amendment in the header) */
        double lo[3] = {0, 0, 0}, hi[3] = {0.1, 0.01, 0.01};
        tm_build(&m, SOLID_ELEM_TET10, n, lo, hi, map_identity, NULL, 0, 1u);
        unsigned char *fixed = calloc((size_t)m.nn, 1);
        double *fixT = calloc((size_t)m.nn, sizeof(double)), *T = malloc((size_t)m.nn * sizeof(double));
        for (int q = 0; q < m.nn; q++) {
            if (m.node_side[q] & 1) fixed[q] = 1, fixT[q] = 500;
            if (m.node_side[q] & 2) fixed[q] = 1, fixT[q] = 300;
            T[q] = fixed[q] ? fixT[q] : 400;
        }
        ThermalModel tm = {.nnodes = m.nn, .nelems = m.ne, .xyz = m.xyz, .conn = m.conn, .nmat = 1, .mat = &mat, .fixed = fixed, .fixed_T = fixT,
                           .elem_type = SOLID_ELEM_TET10};
        ThermalStepStats st;
        err[i] = INFINITY;
        if (steady(&tm, T, &st, 1e-11)) {
            err[i] = 0;
            for (int q = 0; q < m.nn; q++) err[i] = fmax(err[i], fabs(T[q] - kirchhoff_T(m.xyz[3 * (size_t)q], 0.1)));
        }
        free(fixed), free(fixT), free(T);
        tm_free(&m);
    }
    printf("  largest nodal error: 4 x 1 x 1 cells %.3e K, 8 x 2 x 2 cells %.3e K (ratio %.2f)\n", err[0], err[1], err[0] / err[1]);
    CHECK(err[1] <= 0.05 && err[0] / err[1] >= 4, "Kirchhoff bar: %.3e K, ratio %.2f", err[1], err[0] / err[1]);
}

/* ---- m: moving source ------------------------------------------------------------------------------------------------------- */

static void test_moving_source(void) {
    printf("== m. a moving Gaussian source on TET10\n");
    TMesh m;
    int n[3] = {8, 3, 3};
    double lo[3] = {0, 0, 0}, hi[3] = {0.02, 0.006, 0.004};
    tm_build(&m, SOLID_ELEM_TET10, n, lo, hi, map_identity, NULL, 0, 1u);
    Mat mt;
    mat_const(&mt, 20, 8000, 500);
    double path[8] = {0.004, 0.003, 0.004, 0.0, 0.016, 0.003, 0.004, 0.1};
    ThermalMovingSource ms = {150, 0.0015, 0.0005, 2, path};
    ThermalModel tm = tmodel(&m, &mt);
    tm.moving = &ms;
    ThermalOptions o = {.theta = 1, .pcg_tol = 1e-13, .pool = g_pool};
    char err[512];
    ThermalSolver *s = thermal_create(&tm, &o, err, sizeof err);
    double *T0 = malloc((size_t)m.nn * sizeof(double)), *T1 = malloc((size_t)m.nn * sizeof(double)), worst = 0, bal = 0, scale = 0;
    for (int q = 0; q < m.nn; q++) T0[q] = 300;
    bool ok = s != NULL;
    for (int i = 0; i < 5 && ok; i++) {
        ThermalStepStats st;
        ok = thermal_step(s, &tm, T0, T1, 0.01 * i, 0.01, &st, err, sizeof err);
        if (!ok) break;
        worst = fmax(worst, fabs(st.source_energy - 150 * 0.01) / (150 * 0.01)), bal = fmax(bal, st.balance_error), scale = st.source_scale;
        double *x = T0;
        T0 = T1, T1 = x;
    }
    printf("  deposited energy per step off by %.2e of power x dt (scale of the mesh integral %.6f); worst balance %.1e\n", worst, scale, bal);
    CHECK(ok && worst <= 1e-12 && bal <= 1e-8, "moving source energy %.2e, balance %.1e (%s)", worst, bal, ok ? "" : err);
    free(T0), free(T1);
    thermal_free(s);
    tm_free(&m);
}

/* ---- n: the temporal error norm --------------------------------------------------------------------------------------- */

static void test_error_norm(void) {
    printf("== n. the temporal error norm of adaptive stepping on tetrahedra\n");
    for (int type = SOLID_ELEM_TET4; type <= SOLID_ELEM_TET10; type++) {
        TMesh m;
        int n[3] = {2, 2, 2};
        double lo[3] = {0, 0, 0}, hi[3] = {0.01, 0.01, 0.01};
        tm_build(&m, type, n, lo, hi, map_identity, NULL, 0, 1u);
        Mat mt;
        mat_const(&mt, 20, 8000, 500);
        ThermalModel tm = tmodel(&m, &mt);
        int j = 1 + 3 * (1 + 3 * 1); /* the corner node at the box's centre */
        double *Ts = malloc((size_t)m.nn * sizeof(double)), *Tc = malloc((size_t)m.nn * sizeof(double)), *Tf = malloc((size_t)m.nn * sizeof(double));
        for (int q = 0; q < m.nn; q++) Ts[q] = 300, Tc[q] = Tf[q] = 301;
        Tf[j] += 0.5;
        ThermalTimeTolerance tol = {0, 0.01, 0, false};
        ThermalErrorNorm en;
        thermal_error_norm(&tm, Ts, Tc, Tf, 1.0 / 3, 300, &tol, &en);
        double L[64][4], w[64], Nmax = 0;
        int ngp = thermal_tet_rule(type, false, L, w);
        for (int e = 0; e < m.ne; e++)
            for (int a = 0; a < m.npe; a++)
                if (m.conn[(size_t)m.npe * e + a] == j)
                    for (int g = 0; g < ngp; g++) {
                        double N[10];
                        tet_shape(type, L[g], N, NULL);
                        Nmax = fmax(Nmax, N[a]);
                    }
        double dH = 8000 * 500 * 0.5 / 3 * Nmax;
        bool ok = fabs(en.err_T - 0.5 / 3 / 0.01) <= 1e-12 * en.err_T && en.worst_node == j && fabs(en.max_dT - 0.5 / 3) <= 1e-12 &&
                  fabs(en.max_dH - dH) <= 1e-12 * dH && en.gauss_points == ngp * m.ne && en.nodes == m.nn;
        printf("  %s: temperature measure %.6f at node %d, enthalpy %.6e J/m3 (expected %.6e), %d volume points over %d elements\n",
               type == SOLID_ELEM_TET10 ? "TET10" : "TET4", en.err_T, en.worst_node, en.max_dH, dH, en.gauss_points, m.ne);
        CHECK(ok, "%s error norm (err_T %.12g, node %d, dH %.12g against %.12g, points %d)", type == SOLID_ELEM_TET10 ? "TET10" : "TET4", en.err_T,
              en.worst_node, en.max_dH, dH, en.gauss_points);
        free(Ts), free(Tc), free(Tf);
        tm_free(&m);
    }
}

/* ---- t: values that vary over a tetrahedral face ------------------------------------------------------------------ */

/* the steady state of model m; T in: initial guess and prescribed values, out: the solution; *bnd: the face group 0's
 * heat into the body (W), *react: minus the sum of the held nodes' reactions (the heat the faces put in, W) */
static bool steady_ledger(const ThermalModel *m, double *T, double *bnd, double *react) {
    char err[512];
    ThermalOptions o = {.theta = 1, .pcg_tol = 1e-15, .picard_tol = 1e-12, .max_picard = 20, .pool = g_pool};
    ThermalSolver *s = thermal_create(m, &o, err, sizeof err);
    if (!s) {
        printf("  thermal_create: %s\n", err);
        return false;
    }
    double *T0 = malloc((size_t)m->nnodes * sizeof(double));
    memcpy(T0, T, (size_t)m->nnodes * sizeof(double));
    ThermalStepStats st;
    bool ok = thermal_step(s, m, T0, T, 0, 0, &st, err, sizeof err);
    if (!ok) printf("  thermal_step: %s\n", err);
    if (ok && bnd) *bnd = st.group_boundary[0];
    if (ok && react) {
        *react = 0;
        for (int n = 0; n < m->nnodes; n++) *react -= thermal_node_reaction(s, m, n);
    }
    free(T0);
    thermal_free(s);
    return ok;
}

static void test_face_tables(void) {
    printf("== t. values that vary over a tetrahedral face\n");
    const double L = 0.01, q0 = 2e4, h0 = 700, Ta0 = 350;
    for (int type = SOLID_ELEM_TET4; type <= SOLID_ELEM_TET10; type++) {
        const char *tn = type == SOLID_ELEM_TET10 ? "TET10" : "TET4";
        TMesh tm;
        int n[3] = {3, 3, 3};
        double lo[3] = {0, 0, 0}, hi[3] = {L, L, L};
        tm_build(&tm, type, n, lo, hi, map_identity, NULL, 0.3, 11u);
        Mat mt;
        mat_const(&mt, 45, 7800, 460);
        ThermalModel m = tmodel(&tm, &mt);
        ThermalFace *fc = malloc((size_t)tm.nf * sizeof *fc);
        double *pts = malloc(2 * THERMAL_FACE_MAX_POINTS * (size_t)tm.nf * sizeof(double));
        int *grp = calloc((size_t)tm.nf, sizeof(int));
        /* (i) convection on the side x = 0, a flux on the side x = L: once constant, once as per-point multipliers of one */
        int nfc = 0;
        for (int f = 0; f < tm.nf; f++) {
            if (tm.face_side[f] != 0 && tm.face_side[f] != 1) continue;
            bool conv = tm.face_side[f] == 0;
            fc[nfc++] = (ThermalFace){tm.face_elem[f], tm.face_local[f], conv ? THERMAL_CONVECTION : THERMAL_FLUX, conv ? 500.0 : 1e4, conv ? 300.0 : 0, NULL};
        }
        m.nfaces = nfc, m.faces = fc;
        double *Ta = malloc((size_t)tm.nn * sizeof(double)), *Tb = malloc((size_t)tm.nn * sizeof(double));
        for (int q = 0; q < tm.nn; q++) Ta[q] = Tb[q] = 320;
        ThermalStepStats st0;
        bool ok = steady(&m, Ta, &st0, 1e-12);
        for (int k = 0; k < nfc; k++) {
            double x[THERMAL_FACE_MAX_POINTS][3], wa[THERMAL_FACE_MAX_POINTS], *pt = pts + 2 * THERMAL_FACE_MAX_POINTS * (size_t)k;
            int np = thermal_face_points(&m, fc[k].elem, fc[k].face, x, wa);
            for (int p = 0; p < np; p++) pt[p] = 1, pt[np + p] = fc[k].kind == THERMAL_CONVECTION ? 300.0 : 0;
            fc[k].point = pt;
        }
        ok = ok && steady(&m, Tb, &st0, 1e-12);
        double lo_t = 1e300, hi_t = -1e300, d = 0;
        for (int q = 0; q < tm.nn && ok; q++) lo_t = fmin(lo_t, Ta[q]), hi_t = fmax(hi_t, Ta[q]), d = fmax(d, fabs(Ta[q] - Tb[q]));
        double rel = hi_t > lo_t ? d / (hi_t - lo_t) : 1, relT = d / hi_t;
        CHECK(ok && relT <= 1e-13, "(i) %s: per-point multipliers of one equal the constant faces within %.2e of the temperature", tn, relT);
        printf("  (i) %s: per-point faces against constant faces %.2e of the temperature (%.2e of the %.3f K range)\n", tn, relT, rel, hi_t - lo_t);
        if (type == SOLID_ELEM_TET10) {
            /* (ii) every node held at 0 K but one interior node; the faces on the top z = L */
            unsigned char *fixed = calloc((size_t)tm.nn, 1);
            double *fT = calloc((size_t)tm.nn, sizeof(double));
            int interior = -1;
            for (int q = 0; q < tm.nn; q++) {
                fixed[q] = 1;
                if (interior < 0 && !tm.node_side[q]) interior = q;
            }
            fixed[interior] = 0;
            m.fixed = fixed, m.fixed_T = fT, m.face_group = grp;
            for (int pass = 0; pass < 2; pass++) {
                nfc = 0;
                for (int f = 0; f < tm.nf; f++) {
                    if (tm.face_side[f] != 5) continue;
                    double x[THERMAL_FACE_MAX_POINTS][3], wa[THERMAL_FACE_MAX_POINTS], *pt = pts + 2 * THERMAL_FACE_MAX_POINTS * (size_t)nfc;
                    fc[nfc] = (ThermalFace){tm.face_elem[f], tm.face_local[f], pass ? THERMAL_CONVECTION : THERMAL_FLUX, pass ? h0 : q0, pass ? Ta0 : 0, pt};
                    int np = thermal_face_points(&m, fc[nfc].elem, fc[nfc].face, x, wa);
                    for (int p = 0; p < np; p++) {
                        double lin = 1 + x[p][0] / L;
                        pt[p] = pass ? 1 : lin, pt[np + p] = pass ? Ta0 * lin : 0;
                    }
                    nfc++;
                }
                m.nfaces = nfc;
                double *T = calloc((size_t)tm.nn, sizeof(double)), bnd = 0, react = 0;
                bool ok2 = steady_ledger(&m, T, &bnd, &react);
                double exact = pass ? 1.5 * h0 * Ta0 * L * L : 1.5 * q0 * L * L;
                CHECK(ok2 && fabs(bnd - exact) <= 1e-12 * exact && fabs(react - exact) <= 1e-12 * exact,
                      "(ii) %s varying along x: ledger %.15g W, reactions %.15g W, exact %.15g W", pass ? "convection ambient" : "heat flux", bnd, react, exact);
                printf("  (ii) %s along x: ledger %.2e, reactions %.2e relative to the exact %.6g W\n", pass ? "convection ambient" : "heat flux",
                       fabs(bnd - exact) / exact, fabs(react - exact) / exact, exact);
                free(T);
            }
            free(fixed), free(fT);
        }
        free(fc), free(pts), free(grp), free(Ta), free(Tb);
        tm_free(&tm);
    }
}

int main(int argc, char **argv) {
    (void)argc, (void)argv;
    g_pool = pool_create(4);
    test_quadrature();
    test_patch();
    test_cylinder_convection();
    test_convergence();
    test_sphere_transient();
    test_sphere_radiation();
    test_thermal_stress();
    test_energy();
    test_kirchhoff();
    test_moving_source();
    test_error_norm();
    test_face_tables();
    pool_destroy(g_pool);
    if (g_fail) printf("\ntetthermtest: %d passed, %d FAILED\n", g_pass, g_fail);
    else printf("\nALL TETRAHEDRAL THERMAL TESTS PASSED: %d passed, 0 failed\n", g_pass);
    return g_fail ? 1 : 0;
}
