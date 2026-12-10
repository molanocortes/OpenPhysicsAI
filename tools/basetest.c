/* basetest.c - the closed-wake base pressure model of src/lab/propulsion/basep against Sieder-Katzmann et al. 2024
 * (GOALS.md G19 step 4; criteria written there before the first run).
 * The planar plug: gamma 1.4, design pressure ratio 45 (Me 3.136, area ratio 4.82), lip height R_E = 36 mm; base
 * edges 69.1 mm (64.5 %, plugs 1 to 3) and 36.9 mm (34.5 %, plug 4) behind the lip plane (their Table A1).
 *   K1  Korst's dividing streamline at zero Mach number without bleed: u/u_j = 0.616321 (the closed form) within 1e-4
 *   K2  the mass flow across each lip characteristic, from the lip to the inner boundary, equals the throat's within
 *       0.5 %, for both plugs at their solutions
 *   C   calibration: Nash's N from the 64.5 % plug's closed-wake p_b/p0 = 0.0140 (printed)
 *   B1  the 34.5 % plug's closed-wake p_b/p0 within 15 % of 0.0217
 *   B2  the 34.5 % plug's wake-closure pressure ratio within 20 % of 24
 *   B3  the 64.5 % plug's wake-closure pressure ratio within 20 % of 32 (closure has no fitted constant)
 *   B4  bleed raises the closed-wake base pressure: p_b grows with each bleed fraction of 0.5, 1, 2 and 3 %, both plugs
 * The first run (fully developed layers from the edges) failed B1 and B4, on record in GOALS.md; this is the second
 * model, stated there before its run: the boundary layer arriving at each edge (nitrogen, T0 288 K, p0 4 MPa) by a
 * virtual origin of the layer.
 * The exit status reports the verification (K1, K2); B1 to B4 compare with measurements, their verdicts are printed
 * and kept on record in GOALS.md without setting the status.
 * Usage: basetest [nlip nfan] */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "../src/lab/propulsion/basep.h"
#include "../src/lab/propulsion/moc.h"

static int failures = 0, validation_failures = 0;

static void check(const char *name, bool ok, const char *what, double a, double b)
{
    printf("%s %-3s %s: %.4e (limit %.1e)\n", ok ? "PASS" : "FAIL", name, what, a, b);
    if (!ok) failures++;
}

/* a comparison with measurements: printed, counted apart from the verification */
static void validate(const char *name, bool ok, const char *what, double a, double b)
{
    printf("%s %-3s (validation) %s: %.4e (limit %.1e)\n", ok ? "PASS" : "FAIL", name, what, a, b);
    if (!ok) validation_failures++;
}

static void show(const char *label, const BpResult *r)
{
    printf("     %-22s pb/p0 %.5f  Mj %.3f  edge M %.3f (x %.3f, y %.3f, p %.4f)  theta_r %6.2f deg  M* %.3f  "
           "closure NPR %.1f  pr/pb %.3f  phi_d %.4f  L %.3f  x0 %.3f  xr %.3f  lines %d  mass %.1e\n",
           label, r->pb, r->Mj, r->edge_M, r->edge_x, r->edge_y, r->edge_p, r->theta_r * 180.0 / M_PI, r->M_star,
           r->npr_closure, r->pr / r->pb, r->phi_d, r->L, r->x0, r->xr, r->lines_used, r->mass_error);
}

int main(int argc, char **argv)
{
    char err[200];
    int nlip = argc > 2 ? atoi(argv[1]) : 400, nfan = argc > 2 ? atoi(argv[2]) : 100;
    const double g = 1.4, Me = moc_mach_from_pr(45.0, g), RE_mm = 36.0;
    /* K1 */
    double phi0 = bp_korst_phi(0.0, 0.0);
    check("K1", fabs(phi0 - 0.616321) < 1e-4, "Korst's dividing streamline at zero Mach number against the closed form", fabs(phi0 - 0.616321), 1e-4);
    /* the plugs */
    BpSpec s1 = {.g = g, .Me = Me, .truncation = 0.645, .nlip = nlip, .nfan = nfan};
    BpSpec s4 = s1;
    s4.truncation = 0.345;
    /* the boundary layers at the edges: nitrogen (296.8 J/(kg K); Sutherland 1.663e-5 Pa s at 273 K, S 107 K) */
    const double p0 = 4.0e6, T0 = 288.0, Rg = 296.8;
    s1.theta_bl = bp_plug_boundary_layer(&s1, p0, T0, Rg, 1.663e-5, 273.0, 107.0, RE_mm * 1e-3);
    s4.theta_bl = bp_plug_boundary_layer(&s4, p0, T0, Rg, 1.663e-5, 273.0, 107.0, RE_mm * 1e-3);
    printf("     boundary layers at the edges: momentum thickness %.1f um (64.5 %%) and %.1f um (34.5 %%)\n",
           s1.theta_bl * RE_mm * 1e3, s4.theta_bl * RE_mm * 1e3);
    BpResult r;
    double N;
    if (!bp_calibrate(&s1, 0.0140, &N, &r, err, sizeof err)) {
        printf("FAIL C   calibration: %s\n", err);
        return 1;
    }
    printf("     ideal plug length %.4f lip heights = %.2f mm (Sieder-Katzmann: base edges 69.1 and 36.9 mm at 64.5 and "
           "34.5 %%: %.2f and %.2f mm here)\n", r.ideal_length, r.ideal_length * RE_mm, 0.645 * r.ideal_length * RE_mm,
           0.345 * r.ideal_length * RE_mm);
    printf("PASS C   Nash's N fitted on the 64.5 %% plug (p_b/p0 = 0.0140): N = %.4f (Korst's criterion is N = 1)\n", N);
    s1.N = N, s4.N = N;
    BpResult r1, r4;
    if (!bp_solve(&s1, &r1, err, sizeof err)) {
        printf("FAIL     64.5 %% plug: %s\n", err);
        failures++;
    } else
        show("64.5 % plug (fitted)", &r1);
    if (!bp_solve(&s4, &r4, err, sizeof err)) {
        printf("FAIL     34.5 %% plug: %s\n", err);
        return 1;
    }
    show("34.5 % plug", &r4);
    check("K2", fmax(r1.mass_error, r4.mass_error) < 5e-3, "mass across the lip characteristics to the boundary, worst relative",
          fmax(r1.mass_error, r4.mass_error), 5e-3);
    validate("B1", fabs(r4.pb / 0.0217 - 1.0) < 0.15, "34.5 % plug closed-wake p_b/p0 against 0.0217, relative", fabs(r4.pb / 0.0217 - 1.0), 0.15);
    validate("B2", fabs(r4.npr_closure / 24.0 - 1.0) < 0.20, "34.5 % plug closure pressure ratio against 24, relative",
          fabs(r4.npr_closure / 24.0 - 1.0), 0.20);
    validate("B3", fabs(r1.npr_closure / 32.0 - 1.0) < 0.20, "64.5 % plug closure pressure ratio against 32, relative",
          fabs(r1.npr_closure / 32.0 - 1.0), 0.20);
    /* B4 */
    const double bl[5] = {0.0, 0.005, 0.01, 0.02, 0.03};
    bool rising = true;
    for (int pl = 0; pl < 2; pl++) {
        BpSpec s = pl == 0 ? s1 : s4;
        double prev = 0.0;
        printf("     %s plug, bleed fraction: p_b/p0", pl == 0 ? "64.5 %" : "34.5 %");
        for (int k = 0; k < 5; k++) {
            s.bleed = bl[k];
            BpResult rb;
            if (!bp_solve(&s, &rb, err, sizeof err)) {
                printf("  %.3f: %s", bl[k], err);
                rising = false;
                continue;
            }
            printf("  %.3f: %.5f", bl[k], rb.pb);
            if (k > 0 && !(rb.pb > prev)) rising = false;
            prev = rb.pb;
        }
        printf("\n");
    }
    validate("B4", rising, "bleed raises the closed-wake base pressure at every step (1 = yes)", rising ? 1.0 : 0.0, 1.0);
    /* the design calibration (not a validation): N and the boundary layer's factor fitted on both plugs */
    double N2, k2;
    if (!bp_calibrate2(&s1, 0.0140, &s4, 0.0217, &N2, &k2, err, sizeof err)) {
        printf("     design calibration on both plugs: %s\n", err);
    } else {
        BpSpec d1 = s1, d4 = s4;
        d1.N = d4.N = N2, d1.bl_scale = d4.bl_scale = k2;
        BpResult q1, q4;
        bool ok1 = bp_solve(&d1, &q1, err, sizeof err), ok4 = bp_solve(&d4, &q4, err, sizeof err);
        printf("     design calibration on both plugs (no validation left): N %.4f, boundary-layer factor %.4f\n", N2, k2);
        if (ok1) show("64.5 % plug (design)", &q1);
        if (ok4) show("34.5 % plug (design)", &q4);
        for (int pl = 0; pl < 2; pl++) {
            BpSpec s = pl == 0 ? d1 : d4;
            printf("     %s plug (design), bleed fraction: p_b/p0", pl == 0 ? "64.5 %" : "34.5 %");
            const double bs[6] = {0.0, 0.0005, 0.001, 0.002, 0.005, 0.01};
            for (int k = 0; k < 6; k++) {
                s.bleed = bs[k];
                BpResult rb;
                if (bp_solve(&s, &rb, err, sizeof err)) printf("  %.4f: %.5f", bs[k], rb.pb);
                else printf("  %.4f: none", bs[k]);
            }
            printf("\n");
        }
    }
    printf("basetest: verification %s; validation against Sieder-Katzmann: %s\n", failures ? "FAILED" : "passed",
           validation_failures ? "failed, on record in GOALS.md G19 step 4" : "passed");
    return failures ? 1 : 0;
}
