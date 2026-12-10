/* lpbfresultstest.c - verification of what an LPBF build says about itself (docs/contracts/lpbf-build.md section 15):
 * T1 principal stresses of known tensors, T2 a uniaxially restrained bar's stored tensor, T3 its plastic strain past
 * yield, T4 distortion metrics on a known affine field, T5 the metrics of a freely contracting block through the model,
 * and L1 the inherent-strain library; and (section 20) BF1 to BF5, the best-fit alignment: a rigid motion recovered, a
 * bent beam against the exact plane fit, the conditioning threshold, the compensation's update on a pure tilt, and the
 * loop's decision on an ill-conditioned fit. The criteria were written in the contract before the first run.
 *
 *   make build/lpbfresultstest && ./build/lpbfresultstest */
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../src/ctl/lpbf_compensate.h"
#include "../src/ctl/lpbf_results.h"
#include "../src/mech/lpbf.h"

static int g_pass, g_fail;
#define CHECK(cond, ...)                                                                                                   \
    do {                                                                                                                   \
        if (cond)                                                                                                          \
            g_pass++;                                                                                                      \
        else {                                                                                                             \
            g_fail++;                                                                                                      \
            printf("  FAIL %s:%d: ", __FILE__, __LINE__);                                                                 \
            printf(__VA_ARGS__);                                                                                           \
            printf("\n");                                                                                                  \
        }                                                                                                                  \
    } while (0)
#define REPORT(...)                                                                                                        \
    do {                                                                                                                   \
        printf("  ");                                                                                                      \
        printf(__VA_ARGS__);                                                                                               \
        printf("\n");                                                                                                      \
    } while (0)

typedef struct {
    int nx, ny, nz, nn, ne;
    double *xyz;
    int *conn;
} Box;

static int bnode(const Box *b, int i, int j, int k) { return i + (b->nx + 1) * (j + (b->ny + 1) * k); }

/* x in [0, L], y in [0, W], z in [0, H] */
static Box box(int nx, int ny, int nz, double L, double W, double H) {
    Box b = {nx, ny, nz, (nx + 1) * (ny + 1) * (nz + 1), nx * ny * nz, NULL, NULL};
    b.xyz = malloc(3 * (size_t)b.nn * sizeof(double));
    b.conn = malloc(8 * (size_t)b.ne * sizeof(int));
    for (int k = 0; k <= nz; k++)
        for (int j = 0; j <= ny; j++)
            for (int i = 0; i <= nx; i++) {
                double *x = b.xyz + 3 * bnode(&b, i, j, k);
                x[0] = L * i / nx, x[1] = W * j / ny, x[2] = H * k / nz;
            }
    int e = 0;
    for (int k = 0; k < nz; k++)
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++, e++) {
                int n[8] = {bnode(&b, i, j, k),     bnode(&b, i + 1, j, k),     bnode(&b, i + 1, j + 1, k),     bnode(&b, i, j + 1, k),
                            bnode(&b, i, j, k + 1), bnode(&b, i + 1, j, k + 1), bnode(&b, i + 1, j + 1, k + 1), bnode(&b, i, j + 1, k + 1)};
                memcpy(b.conn + 8 * e, n, sizeof n);
            }
    return b;
}

/* ------------------------------------------------------------------------------------------------ T1 */

static void rot(double a, double b, double c, double R[9]) { /* Rz(a) Ry(b) Rx(c) */
    double ca = cos(a), sa = sin(a), cb = cos(b), sb = sin(b), cc = cos(c), sc = sin(c);
    double Rz[9] = {ca, -sa, 0, sa, ca, 0, 0, 0, 1}, Ry[9] = {cb, 0, sb, 0, 1, 0, -sb, 0, cb}, Rx[9] = {1, 0, 0, 0, cc, -sc, 0, sc, cc}, T[9];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            T[3 * i + j] = 0;
            for (int k = 0; k < 3; k++) T[3 * i + j] += Rz[3 * i + k] * Ry[3 * k + j];
        }
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            R[3 * i + j] = 0;
            for (int k = 0; k < 3; k++) R[3 * i + j] += T[3 * i + k] * Rx[3 * k + j];
        }
}

/* the worst of: value error, residual |T v - s v|, orthonormality, det - 1, all over max |s| */
static double principal_error(const double t[6], const double want[3]) {
    double s[3], D[9], M[9] = {t[0], t[3], t[5], t[3], t[1], t[4], t[5], t[4], t[2]};
    lpbf_principal(t, s, D);
    double scale = fmax(fmax(fabs(want[0]), fabs(want[1])), fabs(want[2])), worst = 0;
    for (int i = 0; i < 3; i++) worst = fmax(worst, fabs(s[i] - want[i]) / scale);
    for (int i = 0; i < 3; i++) {
        const double *v = D + 3 * i;
        for (int r = 0; r < 3; r++) {
            double tv = M[3 * r] * v[0] + M[3 * r + 1] * v[1] + M[3 * r + 2] * v[2];
            worst = fmax(worst, fabs(tv - s[i] * v[r]) / scale);
        }
        for (int j = 0; j < 3; j++) {
            double dot = v[0] * D[3 * j] + v[1] * D[3 * j + 1] + v[2] * D[3 * j + 2];
            worst = fmax(worst, fabs(dot - (i == j)));
        }
    }
    double det = D[0] * (D[4] * D[8] - D[5] * D[7]) - D[1] * (D[3] * D[8] - D[5] * D[6]) + D[2] * (D[3] * D[7] - D[4] * D[6]);
    return fmax(worst, fabs(det - 1));
}

static void test_t1(void) {
    printf("T1 principal stresses of known tensors\n");
    const double sets[3][3] = {{300e6, 120e6, -50e6}, {200e6, 200e6, -100e6}, {75e6, 75e6, 75e6}};
    const double angles[3][3] = {{0.3, -0.7, 1.1}, {2.0, 0.4, -0.25}, {-1.3, 1.2, 0.6}};
    for (int v = 0; v < 3; v++)
        for (int a = 0; a < 3; a++) {
            double R[9], T[9];
            rot(angles[a][0], angles[a][1], angles[a][2], R);
            for (int i = 0; i < 3; i++) /* R diag(s) R^T */
                for (int j = 0; j < 3; j++) {
                    T[3 * i + j] = 0;
                    for (int k = 0; k < 3; k++) T[3 * i + j] += R[3 * i + k] * sets[v][k] * R[3 * j + k];
                }
            double t[6] = {T[0], T[4], T[8], T[1], T[5], T[2]};
            double err = principal_error(t, sets[v]);
            REPORT("values (%g, %g, %g) MPa, rotation %d: worst relative error %.2e", sets[v][0] / 1e6, sets[v][1] / 1e6, sets[v][2] / 1e6, a, err);
            CHECK(err <= 1e-12, "T1: principal values and directions of R diag(s) R^T (set %d, rotation %d): %.2e", v, a, err);
        }
    /* pure shear: tau, 0, -tau along (1,1,0)/sqrt 2, z, (1,-1,0)/sqrt 2 */
    const double tau = 80e6, t[6] = {0, 0, 0, tau, 0, 0}, want[3] = {tau, 0, -tau};
    double s[3], D[9];
    lpbf_principal(t, s, D);
    double err = principal_error(t, want), r2 = sqrt(0.5);
    double d0 = fmax(fabs(fabs(D[0]) - r2), fmax(fabs(fabs(D[1]) - r2), fabs(D[2])));
    double d1 = fmax(fabs(D[3]), fmax(fabs(D[4]), fabs(fabs(D[5]) - 1)));
    double d2 = fmax(fabs(fabs(D[6]) - r2), fmax(fabs(fabs(D[7]) - r2), fabs(D[8])));
    REPORT("pure shear %g MPa: values (%g, %g, %g) MPa, direction errors %.2e %.2e %.2e, worst %.2e", tau / 1e6, s[0] / 1e6, s[1] / 1e6,
           s[2] / 1e6, d0, d1, d2, err);
    CHECK(err <= 1e-12 && d0 <= 1e-12 && d1 <= 1e-12 && d2 <= 1e-12 && D[0] * D[1] > 0 && D[6] * D[7] < 0,
          "T1: pure shear gives tau, 0, -tau along (1,1,0)/sqrt 2, z and (1,-1,0)/sqrt 2");
}

/* ------------------------------------------------------------------------------------------------ T2, T3 */

/* both ends held in x; rigid-body motion removed at the ends without lateral restraint (the P1 bar of mechtest) */
static unsigned char *bar_holds(const Box *b) {
    unsigned char *h = calloc(3 * (size_t)b->nn, 1);
    for (int j = 0; j <= 1; j++)
        for (int k = 0; k <= 1; k++) h[3 * bnode(b, 0, j, k)] = h[3 * bnode(b, b->nx, j, k)] = 1;
    for (int i = 0; i <= b->nx; i += b->nx) {
        h[3 * bnode(b, i, 0, 0) + 1] = h[3 * bnode(b, i, 0, 0) + 2] = 1;
        h[3 * bnode(b, i, 1, 0) + 2] = 1;
        h[3 * bnode(b, i, 0, 1) + 1] = 1;
    }
    return h;
}

static void test_t2_t3(void) {
    printf("T2 a uniaxially restrained bar's stored tensor\n");
    const double E = 200e9, nu = 0.3, eps0 = -1e-3;
    char err[256] = "";
    Box b = box(4, 1, 1, 0.008, 0.002, 0.002);
    LpbfMesh M = {b.nn, b.ne, b.xyz, b.conn};
    unsigned char *h = bar_holds(&b);
    int *all = malloc((size_t)b.ne * sizeof(int));
    for (int e = 0; e < b.ne; e++) all[e] = e;
    LpbfModel *m = lpbf_new(&M, E, nu, h, HEX8_INCOMPATIBLE, SOLID_SOLVER_DIRECT, 1e-12, err, sizeof err);
    bool ok = m != NULL;
    const double iso[3] = {eps0, eps0, eps0};
    if (ok) lpbf_activate(m, all, b.ne);
    if (ok) ok = lpbf_strain(m, all, b.ne, iso, err, sizeof err);
    double *T = calloc(6 * (size_t)b.ne, sizeof(double)), worst = 0, pworst = 0, dworst = 0, vworst = 0;
    const double sxx = -E * eps0, scale = E * fabs(eps0);
    if (ok) {
        lpbf_element_tensors(lpbf_stress(m), lpbf_active(m), b.ne, T);
        for (int e = 0; e < b.ne; e++) {
            const double *t = T + 6 * e, want[6] = {sxx, 0, 0, 0, 0, 0};
            for (int k = 0; k < 6; k++) worst = fmax(worst, fabs(t[k] - want[k]) / scale);
            double s[3], D[9];
            lpbf_principal(t, s, D);
            pworst = fmax(pworst, fmax(fabs(s[0] - sxx), fmax(fabs(s[1]), fabs(s[2]))) / scale);
            dworst = fmax(dworst, fabs(fabs(D[0]) - 1));
            vworst = fmax(vworst, fabs(lpbf_von_mises6(t) - scale) / scale);
        }
    }
    lpbf_free(m);
    REPORT("sigma_xx should be %.6g MPa: tensor error %.2e, principal %.2e, direction along x %.2e, von Mises %.2e (of E |eps0|)",
           sxx / 1e6, worst, pworst, dworst, vworst);
    CHECK(ok && worst <= 1e-9 && pworst <= 1e-9 && dworst <= 1e-9 && vworst <= 1e-9,
          "T2: every element's tensor is (-E eps0, 0, 0, 0, 0, 0), its largest principal along x, its von Mises E |eps0|: %s", err);

    printf("T3 the same bar past yield: the element plastic strain\n");
    const double sy = 250e6, d = 1e-3;
    const int steps = 12;
    m = lpbf_new(&M, E, nu, h, HEX8_INCOMPATIBLE, SOLID_SOLVER_DIRECT, 1e-12, err, sizeof err);
    ok = m != NULL;
    if (ok) lpbf_set_plasticity(m, sy, 0, 40, 1e-12);
    if (ok) lpbf_activate(m, all, b.ne);
    for (int i = 0; ok && i < steps; i++) {
        const double ex[3] = {-d, 0, 0};
        ok = lpbf_strain(m, all, b.ne, ex, err, sizeof err);
    }
    double *al = calloc((size_t)b.ne, sizeof(double)), want = steps * d - sy / E, aworst = 0;
    if (ok) {
        lpbf_plastic_strain(m, al);
        for (int e = 0; e < b.ne; e++) aworst = fmax(aworst, fabs(al[e] - want) / want);
    }
    lpbf_free(m);
    REPORT("drive %.4g, sigma_y / E %.4g: plastic strain %.10g against %.10g, worst relative error %.2e", steps * d, sy / E, al[0], want, aworst);
    CHECK(ok && aworst <= 1e-9, "T3: the element plastic strain is |drive| - sigma_y / E: %s", err);
    free(al), free(T), free(all), free(h), free(b.xyz), free(b.conn);
}

/* ------------------------------------------------------------------------------------------------ T4, T5 */

static double rel(double a, double b, double scale) { return fabs(a - b) / scale; }

static void test_t4(void) {
    printf("T4 distortion metrics on a known affine field\n");
    Box b = box(3, 2, 2, 0.003, 0.002, 0.002);
    const double a[3] = {1e-4, -2e-4, 3e-4}, B[9] = {2e-3, -1e-3, 5e-4, 7e-4, -3e-3, 1.2e-3, -4e-4, 9e-4, 1.5e-3};
    double *u = malloc(3 * (size_t)b.nn * sizeof(double));
    for (int n = 0; n < b.nn; n++)
        for (int k = 0; k < 3; k++) {
            const double *x = b.xyz + 3 * n;
            u[3 * n + k] = a[k] + B[3 * k] * x[0] + B[3 * k + 1] * x[1] + B[3 * k + 2] * x[2];
        }
    LpbfDistortion d;
    lpbf_distortion_measure(b.nn, b.xyz, u, NULL, &d);
    /* what the eight corners give */
    double umax = -1, umax_at[3] = {0, 0, 0}, cmin[3], cmax[3], b1lo[3], b1hi[3];
    for (int k = 0; k < 3; k++) cmin[k] = b1lo[k] = INFINITY, cmax[k] = b1hi[k] = -INFINITY;
    for (int c = 0; c < 8; c++) {
        int n = bnode(&b, (c & 1) ? b.nx : 0, (c & 2) ? b.ny : 0, (c & 4) ? b.nz : 0);
        const double *x = b.xyz + 3 * n, *un = u + 3 * n;
        double m = sqrt(un[0] * un[0] + un[1] * un[1] + un[2] * un[2]);
        if (m > umax) umax = m, memcpy(umax_at, x, sizeof umax_at);
        for (int k = 0; k < 3; k++) {
            cmin[k] = fmin(cmin[k], un[k]), cmax[k] = fmax(cmax[k], un[k]);
            b1lo[k] = fmin(b1lo[k], x[k] + un[k]), b1hi[k] = fmax(b1hi[k], x[k] + un[k]);
        }
    }
    double sc = umax, worst = rel(d.umax, umax, sc);
    for (int k = 0; k < 3; k++) {
        worst = fmax(worst, fmax(rel(d.cmin[k], cmin[k], sc), rel(d.cmax[k], cmax[k], sc)));
        worst = fmax(worst, fmax(rel(d.box1[k], b1lo[k], 0.003), rel(d.box1[3 + k], b1hi[k], 0.003)));
        worst = fmax(worst, rel(d.umax_at[k], umax_at[k], 0.003));
    }
    REPORT("%d nodes: max |u| %.6e m at (%g, %g, %g) mm, worst relative difference from the corners %.2e", d.nodes, d.umax, 1e3 * d.umax_at[0],
           1e3 * d.umax_at[1], 1e3 * d.umax_at[2], worst);
    CHECK(d.valid && d.nodes == b.nn && worst <= 1e-12, "T4: the metrics of an affine field equal what its eight corners give (%.2e)", worst);
    /* a node mask: only the first layer of nodes (k = 0) */
    unsigned char *mask = calloc((size_t)b.nn, 1);
    for (int j = 0; j <= b.ny; j++)
        for (int i = 0; i <= b.nx; i++) mask[bnode(&b, i, j, 0)] = 1;
    LpbfDistortion d0;
    lpbf_distortion_measure(b.nn, b.xyz, u, mask, &d0);
    CHECK(d0.nodes == (b.nx + 1) * (b.ny + 1) && d0.box0[5] == 0 && d0.box0[2] == 0, "T4: a node mask measures only its nodes");
    free(mask), free(u), free(b.xyz), free(b.conn);
}

static void test_t5(void) {
    printf("T5 a freely contracting block through the model\n");
    const double E = 100e9, nu = 0.3, eps = -1e-3, L = 0.002;
    char err[256] = "";
    Box b = box(2, 2, 2, L, L, L);
    LpbfMesh M = {b.nn, b.ne, b.xyz, b.conn};
    unsigned char *h = calloc(3 * (size_t)b.nn, 1);
    int A = bnode(&b, 0, 0, 0), Bn = bnode(&b, 2, 0, 0), C = bnode(&b, 0, 2, 0);
    h[3 * A] = h[3 * A + 1] = h[3 * A + 2] = 1;
    h[3 * Bn + 1] = h[3 * Bn + 2] = h[3 * C + 2] = 1;
    int *all = malloc((size_t)b.ne * sizeof(int));
    for (int e = 0; e < b.ne; e++) all[e] = e;
    LpbfModel *m = lpbf_new(&M, E, nu, h, HEX8_INCOMPATIBLE, SOLID_SOLVER_DIRECT, 1e-12, err, sizeof err);
    bool ok = m != NULL;
    const double iso[3] = {eps, eps, eps};
    if (ok) lpbf_activate(m, all, b.ne);
    if (ok) ok = lpbf_strain(m, all, b.ne, iso, err, sizeof err);
    LpbfDistortion d;
    memset(&d, 0, sizeof d);
    if (ok) lpbf_distortion_measure(b.nn, b.xyz, lpbf_u(m), NULL, &d);
    lpbf_free(m);
    double want = fabs(eps) * sqrt(3.0) * L, worst = rel(d.umax, want, want);
    for (int k = 0; k < 3; k++) {
        worst = fmax(worst, rel(d.umax_at[k], L, L));                                  /* the far corner */
        worst = fmax(worst, rel(d.box1[3 + k] - d.box1[k], (1 + eps) * L, L * fabs(eps))); /* the box shrinks by eps */
        worst = fmax(worst, rel(d.box0[3 + k] - d.box0[k], L, L));
    }
    REPORT("max |u| %.10e m against %.10e m, at (%g, %g, %g) mm; deformed extents %.10g %.10g %.10g mm; worst %.2e (box against |eps| L)", d.umax,
           want, 1e3 * d.umax_at[0], 1e3 * d.umax_at[1], 1e3 * d.umax_at[2], 1e3 * (d.box1[3] - d.box1[0]), 1e3 * (d.box1[4] - d.box1[1]),
           1e3 * (d.box1[5] - d.box1[2]), worst);
    CHECK(ok && worst <= 1e-10, "T5: max |u| = |eps| times the distance to the far corner, there, and the box (1 + eps) L: %s", err);
    free(all), free(h), free(b.xyz), free(b.conn);
}

/* ------------------------------------------------------------------------------------------------ BF1 to BF5 */

/* a fixed pseudo-random sequence in [0, 1) (Knuth's MMIX constants), so the clouds are the same on every machine */
static double lcg(unsigned long long *s) {
    *s = *s * 6364136223846793005ULL + 1442695040888963407ULL;
    return (double)(*s >> 11) / 9007199254740992.0;
}

static void unit(double v[3]) {
    double n = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    for (int k = 0; k < 3; k++) v[k] /= n;
}

/* R - I of a rotation by th about the unit axis k (Rodrigues), formed without subtracting from 1 */
static void rot_minus_i(const double k[3], double th, double RmI[9]) {
    double K[9] = {0, -k[2], k[1], k[2], 0, -k[0], -k[1], k[0], 0}, s = sin(th), c1 = 2 * sin(0.5 * th) * sin(0.5 * th);
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double k2 = 0;
            for (int m = 0; m < 3; m++) k2 += K[3 * i + m] * K[3 * m + j];
            RmI[3 * i + j] = s * K[3 * i + j] + c1 * k2;
        }
}

static void mulv(const double A[9], const double x[3], double y[3]) {
    for (int i = 0; i < 3; i++) y[i] = A[3 * i] * x[0] + A[3 * i + 1] * x[1] + A[3 * i + 2] * x[2];
}

/* u = (R - I) x + T for every point: the rigid motion y = R x + T */
static void rigid(int n, const double *x, const double RmI[9], const double T[3], double *u) {
    for (int i = 0; i < n; i++) {
        double r[3];
        mulv(RmI, x + 3 * i, r);
        for (int k = 0; k < 3; k++) u[3 * i + k] = r[k] + T[k];
    }
}

static double norm3(const double v[3]) { return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); }

/* BF1's checks of a recovered rigid motion, against 1e-12 and 1e-15 m; true when they pass */
static bool recovered(const char *what, int n, const double *x, const double *u, double th, const double axis[3],
                      const double RmI0[9], const double T[3]) {
    LpbfBestFit f;
    bool cond = lpbf_best_fit(n, x, u, NULL, &f);
    double xbar[3] = {0, 0, 0};
    for (int i = 0; i < n; i++)
        for (int k = 0; k < 3; k++) xbar[k] += x[3 * i + k] / n;
    double ub[3], t[3], r[3], d[3];
    mulv(RmI0, xbar, r);
    for (int k = 0; k < 3; k++) ub[k] = r[k] + T[k];           /* the centroid's translation, applied */
    mulv(f.RmI, f.xbar, r);
    for (int k = 0; k < 3; k++) t[k] = f.ubar[k] - r[k];        /* t of y = R x + t, recovered */
    double ea = fabs(f.angle - th) / th, eR = 0;
    for (int k = 0; k < 3; k++) d[k] = f.axis[k] - axis[k];
    double eax = norm3(d);
    for (int k = 0; k < 9; k++) eR = fmax(eR, fabs(f.RmI[k] - RmI0[k]) / th);
    for (int k = 0; k < 3; k++) d[k] = f.ubar[k] - ub[k];
    double eu = norm3(d) / norm3(ub);
    for (int k = 0; k < 3; k++) d[k] = t[k] - T[k];
    double et = norm3(d) / norm3(T);
    REPORT("%s: gap %.4f, angle %.2e, axis %.2e, R %.2e (of the angle), centroid translation %.2e, t %.2e (relative); form deviation "
           "largest %.2e m, RMS %.2e m", what, f.gap, ea, eax, eR, eu, et, f.emax, f.erms);
    bool ok = cond && ea <= 1e-12 && eax <= 1e-12 && eR <= 1e-12 && eu <= 1e-12 && et <= 1e-12 && f.emax <= 1e-15;
    CHECK(ok, "%s: the rigid motion is recovered to 1e-12 and leaves at most 1e-15 m (conditioned %d)", what, cond);
    return ok;
}

static void test_bf1(void) {
    printf("BF1 a rigid motion of a 400-point cloud, recovered\n");
    enum { N = 400 };
    double *x = malloc(3 * N * sizeof(double)), *u = malloc(3 * N * sizeof(double));
    unsigned long long s = 20261104;
    const double lo[3] = {0.050, -0.020, 0.003}, size[3] = {0.030, 0.010, 0.008};
    for (int i = 0; i < N; i++)
        for (int k = 0; k < 3; k++) x[3 * i + k] = lo[k] + size[k] * lcg(&s);
    double axis[3] = {1, 2, 3}, RmI0[9];
    const double th = 0.01, T[3] = {1e-4, -2e-4, 5e-5};
    unit(axis);
    rot_minus_i(axis, th, RmI0);
    rigid(N, x, RmI0, T, u);
    recovered("BF1 box 30 x 10 x 8 mm", N, x, u, th, axis, RmI0, T);
    free(x), free(u);
}

/* the plane least-squares fit of bent points in x and z (the independent solution of BF2): phi and the residuals r
 * (3 per point, y component zero) of the points (a centred) without Horn's matrix */
static double plane_fit(int n, const double *x, const double *f, double *r) {
    double xb = 0, zb = 0, fb = 0;
    for (int i = 0; i < n; i++) xb += x[3 * i] / n, zb += x[3 * i + 2] / n, fb += f[i] / n;
    double cr = 0, dt = 0;
    for (int i = 0; i < n; i++) {
        double ax = x[3 * i] - xb, az = x[3 * i + 2] - zb, bx = ax, bz = az + f[i] - fb;
        cr += bx * az - bz * ax, dt += ax * bx + az * bz;
    }
    double phi = atan2(cr, dt), sn = sin(phi), c1 = -2 * sin(0.5 * phi) * sin(0.5 * phi); /* c1 = cos phi - 1 */
    for (int i = 0; i < n; i++) {
        double ax = x[3 * i] - xb, az = x[3 * i + 2] - zb;
        /* r = (b - a) - (R_y - I) a, b - a = (0, f - fb); R_y(phi) a = (ax cos + az sin, -ax sin + az cos) */
        r[3 * i] = 0 - (c1 * ax + sn * az);
        r[3 * i + 1] = 0;
        r[3 * i + 2] = (f[i] - fb) - (-sn * ax + c1 * az);
    }
    return phi;
}

/* R_y(phi)^T v */
static void ry_t(double phi, const double v[3], double out[3]) {
    double c = cos(phi), s = sin(phi);
    out[0] = c * v[0] - s * v[2], out[1] = v[1], out[2] = s * v[0] + c * v[2];
}

/* the residual of f about its least-squares line in x (z alone), the linearised problem */
static double parabola_line_max(int n, const double *x, const double *f, double *rms) {
    double sx = 0, sf = 0;
    for (int i = 0; i < n; i++) sx += x[3 * i] / n, sf += f[i] / n;
    double sxx = 0, sxf = 0;
    for (int i = 0; i < n; i++) sxx += (x[3 * i] - sx) * (x[3 * i] - sx), sxf += (x[3 * i] - sx) * (f[i] - sf);
    double b = sxf / sxx, mx = 0, s2 = 0;
    for (int i = 0; i < n; i++) {
        double r = f[i] - sf - b * (x[3 * i] - sx);
        mx = fmax(mx, fabs(r)), s2 += r * r;
    }
    if (rms) *rms = sqrt(s2 / n);
    return mx;
}

static void test_bf2(void) {
    printf("BF2 a bent beam against the exact plane fit, and BF2b the linear limit\n");
    for (int variant = 0; variant < 2; variant++) {
        const int nx = 49, ny = 5, nz = variant ? 1 : 6, n = nx * ny * nz;
        const double L = 0.024, kappa = variant ? 1e-6 / L : 1.0 / 0.576; /* per m: 1/576 per mm, or kappa L = 1e-6 */
        double *x = malloc(3 * (size_t)n * sizeof(double)), *u = malloc(3 * (size_t)n * sizeof(double));
        double *f = malloc((size_t)n * sizeof(double)), *r = malloc(3 * (size_t)n * sizeof(double));
        int p = 0;
        for (int k = 0; k < nz; k++)
            for (int j = 0; j < ny; j++)
                for (int i = 0; i < nx; i++, p++) {
                    x[3 * p] = 0.0005 * i, x[3 * p + 1] = -0.002 + 0.001 * j, x[3 * p + 2] = 0.001 * k;
                    f[p] = 0.5 * kappa * x[3 * p] * x[3 * p];
                }
        /* the bend, then the rigid motion: u = (R0 - I)(x + ub) + ub + T0 */
        double axis[3] = {-0.3, 1, 0.2}, RmI0[9];
        const double T0[3] = {2e-5, 1e-5, -3e-5};
        unit(axis);
        rot_minus_i(axis, 0.004, RmI0);
        for (int i = 0; i < n; i++) {
            double y[3] = {x[3 * i], x[3 * i + 1], x[3 * i + 2] + f[i]}, ry[3];
            mulv(RmI0, y, ry);
            u[3 * i] = ry[0] + T0[0], u[3 * i + 1] = ry[1] + T0[1], u[3 * i + 2] = f[i] + ry[2] + T0[2];
        }
        LpbfBestFit fit;
        bool cond = lpbf_best_fit(n, x, u, NULL, &fit);
        double phi = plane_fit(n, x, f, r), rmax = 0, r2 = 0, worst = 0;
        for (int i = 0; i < n; i++) rmax = fmax(rmax, norm3(r + 3 * i)), r2 += pow(norm3(r + 3 * i), 2);
        double rrms = sqrt(r2 / n);
        for (int i = 0; i < n; i++) {
            double e[3], want[3], dd[3];
            lpbf_best_fit_form(&fit, x + 3 * i, u + 3 * i, e);
            ry_t(phi, r + 3 * i, want);
            for (int k = 0; k < 3; k++) dd[k] = e[k] - want[k];
            worst = fmax(worst, norm3(dd) / rmax);
        }
        double lrms, lin = parabola_line_max(n, x, f, &lrms);
        if (!variant) {
            double em = fabs(fit.emax - rmax) / rmax, er = fabs(fit.erms - rrms) / rmax;
            REPORT("beam 24 x 4 x 5 mm, kappa %.6g per m: gap %.4f, plane fit phi %.6e rad; largest form deviation %.9e mm against %.9e mm, "
                   "RMS %.9e against %.9e mm; worst point %.2e, largest %.2e, RMS %.2e (of the largest)", kappa, fit.gap, phi, 1e3 * fit.emax,
                   1e3 * rmax, 1e3 * fit.erms, 1e3 * rrms, worst, em, er);
            REPORT("not a criterion: the parabola about its best line (z alone) leaves %.6e mm at most (RMS %.6e mm), %.2f %% from the exact "
                   "fit; its continuous limit at the ends kappa L^2 / 12 = %.6e mm", 1e3 * lin, 1e3 * lrms, 100 * (lin / rmax - 1),
                   1e3 * kappa * L * L / 12);
            CHECK(cond && worst <= 1e-12 && em <= 1e-12 && er <= 1e-12,
                  "BF2: the form deviation of every point equals the plane fit's residual within 1e-12 of the largest (%.2e)", worst);
        } else {
            double rel = fabs(fit.emax - lin) / lin;
            REPORT("plate 24 x 4 mm, kappa L = 1e-6: largest form deviation %.9e mm, the parabola about its best line %.9e mm (%.2e "
                   "relative); exact plane fit worst point %.2e", 1e3 * fit.emax, 1e3 * lin, rel, worst);
            CHECK(cond && rel <= 1e-5, "BF2b: in the linear limit the form deviation is the parabola's residual about its best line (%.2e)", rel);
        }
        free(x), free(u), free(f), free(r);
    }
}

static void test_bf3(void) {
    printf("BF3 conditioning: a near-line, a line, too few points, a thin bar, a sphere\n");
    enum { N = 300 };
    double *x = malloc(3 * 400 * sizeof(double)), *u = malloc(3 * 400 * sizeof(double));
    double dir[3] = {1, 0.5, -0.3}, e1[3], e2[3], axis[3] = {1, 2, 3}, RmI0[9];
    const double T[3] = {1e-4, -2e-4, 5e-5}, c0[3] = {0.04, 0.01, 0.006}, Ls = 0.020;
    unit(dir), unit(axis);
    rot_minus_i(axis, 0.01, RmI0);
    /* two unit vectors across the line */
    e1[0] = -dir[1], e1[1] = dir[0], e1[2] = 0, unit(e1);
    e2[0] = dir[1] * e1[2] - dir[2] * e1[1], e2[1] = dir[2] * e1[0] - dir[0] * e1[2], e2[2] = dir[0] * e1[1] - dir[1] * e1[0];
    const double widths[3] = {1e-4, 0, 2e-3}; /* of the length: (a) near-line, (b) line, (c) thin bar */
    for (int c = 0; c < 3; c++) {
        unsigned long long s = 7 + c;
        for (int i = 0; i < N; i++) {
            double t = Ls * ((double)i / (N - 1) - 0.5), o1 = widths[c] * Ls * (lcg(&s) - 0.5), o2 = widths[c] * Ls * (lcg(&s) - 0.5);
            for (int k = 0; k < 3; k++) x[3 * i + k] = c0[k] + t * dir[k] + o1 * e1[k] + o2 * e2[k];
        }
        rigid(N, x, RmI0, T, u);
        LpbfBestFit f;
        bool cond = lpbf_best_fit(N, x, u, NULL, &f);
        JsonValue *j = lpbf_best_fit_json(&f, "points");
        char why[300];
        lpbf_best_fit_why(&f, why, sizeof why);
        bool silent = json_get(j, "rotation_angle_rad") || json_get(j, "rotation_axis") || json_get(j, "max_deviation_mm") ||
                      json_get(j, "centroid_translation_mm");
        REPORT("width %.0e of the length: gap %.3e, conditioned %d, angle %g, largest %g; %s", widths[c], f.gap, cond, f.angle, f.emax,
               cond ? "" : why);
        if (c < 2)
            CHECK(!cond && !f.conditioned && f.gap < LPBF_BEST_FIT_GAP_MIN && isnan(f.angle) && isnan(f.axis[0]) && isnan(f.emax) &&
                      isnan(f.ubar[0]) && !silent && strstr(why, "1e-6") && json_get(j, "eigenvalue_gap_relative"),
                  "BF3 (%c): points within %.0e of their length of a line give no rotation and say why", c ? 'b' : 'a', widths[c]);
        else
            CHECK(cond && f.gap > LPBF_BEST_FIT_GAP_MIN && f.gap < 1e-4 && json_get(j, "rotation_angle_rad"),
                  "BF3 (c): a bar 2e-3 of its length wide is conditioned (gap %.2e)", f.gap);
        json_free(j);
    }
    for (int m = 0; m < 3; m++) {
        LpbfBestFit f;
        bool cond = lpbf_best_fit(m, x, u, NULL, &f);
        char why[300];
        lpbf_best_fit_why(&f, why, sizeof why);
        CHECK(!cond && isnan(f.angle) && strstr(why, "three"), "BF3 (b): %d point%s give no rotation (%s)", m, m == 1 ? "" : "s", why);
    }
    /* (d) a Fibonacci lattice on a sphere of radius 5 mm */
    const int ns = 400;
    const double cs[3] = {0.010, -0.005, 0.020}, rad = 0.005, ga = acos(-1.0) * (3 - sqrt(5.0));
    for (int i = 0; i < ns; i++) {
        double z = 1 - 2 * (i + 0.5) / ns, rr = sqrt(1 - z * z), a = ga * i;
        x[3 * i] = cs[0] + rad * rr * cos(a), x[3 * i + 1] = cs[1] + rad * rr * sin(a), x[3 * i + 2] = cs[2] + rad * z;
    }
    rigid(ns, x, RmI0, T, u);
    LpbfBestFit f;
    lpbf_best_fit(ns, x, u, NULL, &f);
    CHECK(f.gap >= 1.3, "BF3 (d): the sphere is the best-conditioned set, gap %.6f (4/3 for an isotropic set)", f.gap);
    recovered("BF3 (d) sphere of radius 5 mm", ns, x, u, 0.01, axis, RmI0, T);
    free(x), free(u);
}

static void test_bf4(void) {
    printf("BF4 the compensation's update on a pure tilt, through the functions the loop calls\n");
    Box b = box(24, 4, 5, 0.024, 0.004, 0.005);
    double *d = malloc(3 * (size_t)b.nn * sizeof(double)), *e = malloc(3 * (size_t)b.nn * sizeof(double));
    /* the "vertices": two points inside every boundary element, nominal position and deviation interpolated trilinearly */
    const double xi[2][3] = {{0.25, 0.25, 0.25}, {0.75, 0.6, 0.1}};
    int nv = 0;
    double *P = malloc(3 * 2 * (size_t)b.ne * sizeof(double)), *D = malloc(3 * 2 * (size_t)b.ne * sizeof(double));
    double *W = malloc(8 * 2 * (size_t)b.ne * sizeof(double));
    int *E = malloc(2 * (size_t)b.ne * sizeof(int));
    for (int k = 0, el = 0; k < b.nz; k++)
        for (int j = 0; j < b.ny; j++)
            for (int i = 0; i < b.nx; i++, el++) {
                if (!(i == 0 || j == 0 || k == 0 || i == b.nx - 1 || j == b.ny - 1 || k == b.nz - 1)) continue;
                for (int q = 0; q < 2; q++, nv++) {
                    E[nv] = el;
                    /* conn order: (0,0,0) (1,0,0) (1,1,0) (0,1,0) then the same at z + 1 */
                    static const int cx[8] = {0, 1, 1, 0, 0, 1, 1, 0}, cy[8] = {0, 0, 1, 1, 0, 0, 1, 1}, cz[8] = {0, 0, 0, 0, 1, 1, 1, 1};
                    for (int a = 0; a < 8; a++)
                        W[8 * nv + a] = (cx[a] ? xi[q][0] : 1 - xi[q][0]) * (cy[a] ? xi[q][1] : 1 - xi[q][1]) * (cz[a] ? xi[q][2] : 1 - xi[q][2]);
                }
            }
    double axis[3] = {0, 1, 0}, RmI0[9];
    const double T[3] = {1e-5, 0, -2e-5};
    rot_minus_i(axis, 0.002, RmI0);
    for (int bend = 0; bend < 2; bend++) {
        const double kappa = bend ? 2 * 0.05e-3 / (0.024 * 0.024) : 0;
        rigid(b.nn, b.xyz, RmI0, T, d);
        for (int n = 0; n < b.nn; n++) d[3 * n + 2] += 0.5 * kappa * b.xyz[3 * n] * b.xyz[3 * n];
        for (int v = 0; v < nv; v++)
            for (int k = 0; k < 3; k++) {
                P[3 * v + k] = D[3 * v + k] = 0;
                for (int a = 0; a < 8; a++) {
                    int nd = b.conn[8 * E[v] + a];
                    P[3 * v + k] += W[8 * v + a] * b.xyz[3 * nd + k], D[3 * v + k] += W[8 * v + a] * d[3 * nd + k];
                }
            }
        LpbfBestFit f;
        bool cond = lpbf_best_fit(nv, P, D, NULL, &f);
        double dmax = 0, emax = 0;
        for (int n = 0; n < b.nn; n++) {
            lpbf_best_fit_form(&f, b.xyz + 3 * n, d + 3 * n, e + 3 * n);
            dmax = fmax(dmax, norm3(d + 3 * n)), emax = fmax(emax, norm3(e + 3 * n));
        }
        if (!bend) {
            REPORT("%d vertices, gap %.4f: largest nodal deviation %.6e m, largest nodal form deviation (the update) %.2e m, %.2e of it", nv,
                   f.gap, dmax, emax, emax / dmax);
            CHECK(cond && emax <= 1e-12 * dmax, "BF4: a pure tilt makes no update beyond 1e-12 of the deviation (%.2e)", emax / dmax);
        } else {
            double worst = 0;
            for (int v = 0; v < nv; v++) {
                double ie[3] = {0, 0, 0}, own[3], dd[3];
                for (int a = 0; a < 8; a++)
                    for (int k = 0; k < 3; k++) ie[k] += W[8 * v + a] * e[3 * b.conn[8 * E[v] + a] + k];
                lpbf_best_fit_form(&f, P + 3 * v, D + 3 * v, own);
                for (int k = 0; k < 3; k++) dd[k] = ie[k] - own[k];
                worst = fmax(worst, norm3(dd));
            }
            REPORT("with the bend: largest vertex form deviation %.6e m, nodes interpolated to the vertices differ by %.2e of it", f.emax,
                   worst / f.emax);
            CHECK(cond && f.emax > 0 && worst <= 1e-12 * f.emax,
                  "BF4: the nodal form deviation interpolates to every vertex's own within 1e-12 (%.2e)", worst / f.emax);
        }
    }
    free(d), free(e), free(P), free(D), free(W), free(E), free(b.xyz), free(b.conn);
}

/* ------------------------------------------------------------------------------------------------ L1 */

static void test_library(void) {
    printf("L1 the inherent-strain library\n");
    char err[300] = "", ids[512];
    const JsonValue *lib = lpbf_strain_library(err, sizeof err);
    CHECK(lib != NULL, "L1: the embedded library parses: %s", err);
    lpbf_strain_ids(ids, sizeof ids);
    REPORT("ids: %s", ids);
    const JsonValue *a = lpbf_strain_entry("in625_eos_m270_amb2018_bridge"), *b = lpbf_strain_entry("in718_ammt_amb2022_bridge");
    CHECK(a && json_get_num(a, "exx", 0) == -3.790e-3 && json_get_num(a, "ezz", 0) == -3.790e-3,
          "L1: the IN625 entry holds the strain GOALS.md G20 step 3 recorded, -3.790e-3");
    /* the IN718 entry is the IN625 strain rescaled by the measured over the predicted free-end ridge (linear build) */
    double resc = -3.790e-3 * 1.8088 / 1.287, v = b ? json_get_num(b, "exx", 0) : 0;
    REPORT("IN718: %.6e in the file, -3.790e-3 x 1.8088 / 1.287 = %.6e (%.3f %% apart)", v, resc, 100 * fabs(v / resc - 1));
    CHECK(b && fabs(v / resc - 1) <= 5e-4, "L1: the IN718 entry is the stated rescaling to 0.05 %%");
    CHECK(lpbf_strain_entry("no_such_entry") == NULL, "L1: an unknown id finds nothing");
    const JsonValue *st = json_get(lib, "strains");
    bool sourced = json_len(st) > 0;
    for (size_t i = 0; i < json_len(st); i++) {
        const JsonValue *e = json_at(st, i);
        sourced &= json_get(e, "calibration") && json_get_str(json_get(e, "calibration"), "dataset", NULL) && json_get_str(e, "record", NULL) &&
                   json_get_str(e, "applies_to", NULL) && json_get(e, "fitted_with");
    }
    CHECK(sourced, "L1: every entry names its dataset, its record, the model it was fitted with and where it applies");
}

static bool starts_with(const char *s, const char *head) { return strncmp(s, head, strlen(head)) == 0; }
static bool ends_with(const char *s, const char *tail) {
    size_t n = strlen(s), m = strlen(tail);
    return n >= m && strcmp(s + n - m, tail) == 0;
}

static void test_bf5(void) {
    printf("BF5 the loop's decision on a best fit: go on, refuse after the first build, stop at a later one\n");
    enum { N = 400, NL = 300 };
    double *x = malloc(3 * N * sizeof(double)), *u = malloc(3 * N * sizeof(double));
    double axis[3] = {1, 2, 3}, RmI0[9];
    const double T[3] = {1e-4, -2e-4, 5e-5};
    unit(axis);
    rot_minus_i(axis, 0.01, RmI0);
    LpbfBestFit fit[3]; /* BF1's box, BF3 (a)'s near-line, 2 points */
    unsigned long long s = 20261104;
    const double lo[3] = {0.050, -0.020, 0.003}, size[3] = {0.030, 0.010, 0.008};
    for (int i = 0; i < N; i++)
        for (int k = 0; k < 3; k++) x[3 * i + k] = lo[k] + size[k] * lcg(&s);
    rigid(N, x, RmI0, T, u);
    lpbf_best_fit(N, x, u, NULL, &fit[0]);
    double dir[3] = {1, 0.5, -0.3}, e1[3], e2[3];
    const double c0[3] = {0.04, 0.01, 0.006}, Ls = 0.020;
    unit(dir);
    e1[0] = -dir[1], e1[1] = dir[0], e1[2] = 0, unit(e1);
    e2[0] = dir[1] * e1[2] - dir[2] * e1[1], e2[1] = dir[2] * e1[0] - dir[0] * e1[2], e2[2] = dir[0] * e1[1] - dir[1] * e1[0];
    s = 7;
    for (int i = 0; i < NL; i++) {
        double t = Ls * ((double)i / (NL - 1) - 0.5), o1 = 1e-4 * Ls * (lcg(&s) - 0.5), o2 = 1e-4 * Ls * (lcg(&s) - 0.5);
        for (int k = 0; k < 3; k++) x[3 * i + k] = c0[k] + t * dir[k] + o1 * e1[k] + o2 * e2[k];
    }
    rigid(NL, x, RmI0, T, u);
    lpbf_best_fit(NL, x, u, NULL, &fit[1]);
    lpbf_best_fit(2, x, u, NULL, &fit[2]);
    CHECK(fit[0].conditioned && !fit[1].conditioned && !fit[2].conditioned && fit[1].points == NL && fit[2].points == 2,
          "BF5: the box is conditioned (gap %.3g), the near-line (gap %.3g) and the 2 points are not", fit[0].gap, fit[1].gap);

    char code[48], msg[1024];
    const size_t stopped_size = sizeof(((LpbfCompensation *)0)->stopped);
    /* (a) build_frame goes on for every fit, (b) best_fit goes on for the box; neither writes a code or a text */
    bool a = true, b = true;
    for (int f = 0; f < 3; f++)
        for (int k = 0; k < 2; k++) {
            snprintf(code, sizeof code, "untouched");
            LpbfFitGate g = lpbf_compensate_fit_gate(false, &fit[f], k, code, sizeof code, msg, sizeof msg);
            a = a && g == LPBF_FIT_GO && !msg[0] && !strcmp(code, "untouched");
            if (f) continue;
            g = lpbf_compensate_fit_gate(true, &fit[f], k, code, sizeof code, msg, sizeof msg);
            b = b && g == LPBF_FIT_GO && !msg[0] && !strcmp(code, "untouched");
        }
    CHECK(a, "BF5 (a): with alignment build_frame the loop goes on for all three fits, at the first build and a later one");
    CHECK(b, "BF5 (b): with best_fit the loop goes on for the conditioned box, at the first build and a later one");
    /* (c) best_fit, first build: refused */
    char gap[32];
    snprintf(gap, sizeof gap, "%.3g", fit[1].gap);
    snprintf(code, sizeof code, "untouched");
    LpbfFitGate g = lpbf_compensate_fit_gate(true, &fit[1], 0, code, sizeof code, msg, sizeof msg);
    REPORT("near-line at the first build: %s, %s", code, msg);
    CHECK(g == LPBF_FIT_REFUSE && !strcmp(code, "PRECONDITION_FAILED") &&
              starts_with(msg, "alignment best_fit is refused: the best-fit rotation is ill-conditioned") && strstr(msg, gap) &&
              strstr(msg, "1e-6") && strstr(msg, "over the 300 vertices") && ends_with(msg, "(lpbf-build.md section 20)"),
          "BF5 (c): best_fit refuses the near-line after the first build with PRECONDITION_FAILED, naming g %s and 1e-6", gap);
    snprintf(code, sizeof code, "untouched");
    g = lpbf_compensate_fit_gate(true, &fit[2], 0, code, sizeof code, msg, sizeof msg);
    REPORT("2 points at the first build: %s, %s", code, msg);
    CHECK(g == LPBF_FIT_REFUSE && !strcmp(code, "PRECONDITION_FAILED") &&
              starts_with(msg, "alignment best_fit is refused: the best-fit rotation is undetermined") && strstr(msg, "three or more") &&
              strstr(msg, "over the 2 vertices") && ends_with(msg, "(lpbf-build.md section 20)"),
          "BF5 (c): best_fit refuses 2 points after the first build with PRECONDITION_FAILED, naming three or more");
    /* (d) best_fit, the second build: the loop stops */
    snprintf(code, sizeof code, "untouched");
    g = lpbf_compensate_fit_gate(true, &fit[1], 1, code, sizeof code, msg, sizeof msg);
    REPORT("near-line at the second build (%zu characters): %s", strlen(msg), msg);
    CHECK(g == LPBF_FIT_STOP && !strcmp(code, "untouched") && starts_with(msg, "the best-fit alignment became ill-conditioned at build 2") &&
              strstr(msg, "1e-6") && strlen(msg) < stopped_size,
          "BF5 (d): best_fit stops the loop at the second build on the near-line, naming 1e-6, in %zu characters of %zu", strlen(msg),
          stopped_size);
    g = lpbf_compensate_fit_gate(true, &fit[2], 1, code, sizeof code, msg, sizeof msg);
    CHECK(g == LPBF_FIT_STOP && !strcmp(code, "untouched") && starts_with(msg, "the best-fit alignment became ill-conditioned at build 2") &&
              strstr(msg, "three or more") && strlen(msg) < stopped_size,
          "BF5 (d): best_fit stops the loop at the second build on 2 points, naming three or more");
    /* (e) the longest texts: the largest count and a gap of three significant digits and a two-digit exponent */
    LpbfBestFit big = fit[1];
    big.points = INT_MAX, big.gap = 9.99e-7;
    g = lpbf_compensate_fit_gate(true, &big, LPBF_COMP_MAX_ITERATIONS, code, sizeof code, msg, sizeof msg);
    size_t nstop = strlen(msg);
    REPORT("the longest stop text: %zu characters (the field holds %zu; it held 256 before BF5)", nstop, stopped_size - 1);
    bool e = g == LPBF_FIT_STOP && strstr(msg, "9.99e-07") && strstr(msg, "2147483647") &&
             ends_with(msg, "about which the rotation is undetermined)") && nstop < stopped_size;
    g = lpbf_compensate_fit_gate(true, &big, 0, code, sizeof code, msg, sizeof msg);
    size_t nref = strlen(msg);
    REPORT("the longest refusal: %zu characters (the job's error holds 1023)", nref);
    e = e && g == LPBF_FIT_REFUSE && strstr(msg, "2147483647") && ends_with(msg, "(lpbf-build.md section 20)") && nref < 1024;
    CHECK(e, "BF5 (e): the longest stop text (%zu) and refusal (%zu) come out whole within their fields", nstop, nref);
    free(x), free(u);
}

int main(void) {
    setvbuf(stdout, NULL, _IOLBF, 0);
    test_t1();
    test_t2_t3();
    test_t4();
    test_t5();
    test_library();
    test_bf1();
    test_bf2();
    test_bf3();
    test_bf4();
    test_bf5();
    printf("\nLPBF RESULTS VERIFICATION: %d passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
