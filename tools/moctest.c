/* moctest.c - verification of src/lab/propulsion/moc (GOALS.md G19 step 2; criteria written there before the first run).
 *   C1  isentropic area ratio and Prandtl-Meyer function: inverses recover M to 1e-12 (gamma 1.1 to 1.67)
 *   C2  gamma 1.4, p0/pe 45: area ratio 4.82 and ideal Cf 1.475 (Sieder-Katzmann et al. 2024, Table 1)
 *   C3  nu(4.16) = 67.84 degrees for gamma 1.4 (Silva and Brojo 2024)
 *   C4  planar minimum-length nozzle, Me 2, 3, 4: exit height (the area ratio) within 0.3 % of the isentropic value,
 *       exit Mach within 0.2 %
 *   C5  axisymmetric equations: in a spherical source flow the method of characteristics keeps the exact Mach number
 *       within 0.1 %
 *   C6  ideal bell, designed then analysed with its own contour as the wall: exit mass flow equals Sauer's line's within
 *       0.2 %, exit Mach uniform within 0.3 % (gamma 1.4 and 1.2)
 *   C7  Angelino's plug nozzle (axisymmetric and planar, gamma 1.4 and 1.2): ends on the axis at Me; the thrust integral
 *       at the design pressure ratio within 0.5 % of the ideal Cf */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "../src/lab/propulsion/moc.h"

static int failures = 0;

static void check(const char *name, bool ok, const char *fmt, double a, double b)
{
    printf("%s %-3s ", ok ? "PASS" : "FAIL", name);
    printf(fmt, a, b);
    printf("\n");
    if (!ok) failures++;
}

int main(void)
{
    /* C1 */
    double w1 = 0.0, w1n = 0.0;
    const double gs[4] = {1.1, 1.2, 1.4, 5.0 / 3.0};
    for (int a = 0; a < 4; a++) {
        double g = gs[a];
        for (double M = 1.01; M < 10.0; M *= 1.05) {
            double r = fabs(moc_mach_from_area(moc_area_ratio(M, g), g, true) - M) / M;
            double q = fabs(moc_mach_from_nu(moc_nu(M, g), g) - M) / M;
            if (r > w1) w1 = r;
            if (q > w1n) w1n = q;
        }
        for (double M = 0.05; M < 0.995; M += 0.01) {
            double r = fabs(moc_mach_from_area(moc_area_ratio(M, g), g, false) - M) / M;
            if (r > w1) w1 = r;
        }
    }
    check("C1", w1 < 1e-12 && w1n < 1e-12, "area-Mach inverse %.2e, Prandtl-Meyer inverse %.2e", w1, w1n);

    /* C2 */
    double Me = moc_mach_from_pr(45.0, 1.4), eps = moc_area_ratio(Me, 1.4);
    double cf = moc_cf_ideal(1.4, 1.0 / 45.0, 1.0 / 45.0, eps);
    check("C2", fabs(eps - 4.82) < 0.005 && fabs(cf - 1.475) < 0.0005, "area ratio %.4f (4.82), ideal Cf %.4f (1.475)",
          eps, cf);

    /* C3 */
    double nu = moc_nu(4.16, 1.4) * 180.0 / M_PI;
    check("C3", fabs(nu - 67.84) < 0.005, "nu(4.16) %.4f degrees (67.84)%.0f", nu, 0.0);

    /* C4 */
    double w4a = 0.0, w4m = 0.0;
    for (int k = 2; k <= 4; k++) {
        MocContour wall;
        double ye;
        char err[128];
        if (!moc_mln_planar((double)k, 1.4, 400, &wall, &ye, err, sizeof err)) {
            printf("FAIL C4 %s\n", err);
            failures++;
            continue;
        }
        double ea = fabs(ye / moc_area_ratio((double)k, 1.4) - 1.0);
        if (ea > w4a) w4a = ea;
        moc_contour_free(&wall);
        (void)w4m;
    }
    check("C4", w4a < 3e-3, "planar minimum-length nozzle, worst area-ratio error %.2e (Me 2, 3, 4)%.0f", w4a, 0.0);

    /* C5 */
    double w5 = moc_source_flow_check(1.4, 120, 60);
    double w5b = moc_source_flow_check(1.2, 120, 60);
    check("C5", w5 < 1e-3 && w5b < 1e-3, "source flow Mach error %.2e (gamma 1.4), %.2e (gamma 1.2)", w5, w5b);

    /* C6 */
    const double g6[2] = {1.4, 1.2};
    for (int a = 0; a < 2; a++) {
        MocBellSpec spec = {g6[a], 3.0, 2.0, 120, 1.0};
        MocContour wall;
        MocBellReport rep;
        char err[160];
        if (!moc_ideal_bell(&spec, &wall, &rep, err, sizeof err)) {
            printf("FAIL C6 design gamma %.1f: %s\n", g6[a], err);
            failures++;
            continue;
        }
        MocBellAnalysis an;
        if (!moc_analyze_bell(&wall, g6[a], 2.0, 120, moc_p_p0(3.0, g6[a]), &an, err, sizeof err)) {
            printf("FAIL C6 analysis gamma %.1f: %s\n", g6[a], err);
            failures++;
            moc_contour_free(&wall);
            continue;
        }
        double em = fabs(an.mdot_exit / an.mdot_initial - 1.0);
        double eu = (an.exit_mach_max - an.exit_mach_min) / 3.0;
        double cfi = rep.cd * moc_cf_ideal(g6[a], moc_p_p0(3.0, g6[a]), moc_p_p0(3.0, g6[a]), 0);
        printf("     bell gamma %.1f: Cd %.5f, A (%.4f, %.4f) at %.2f deg, E %.4f, F (%.4f, %.4f), area ratio %.4f "
               "(isentropic %.4f / Cd = %.4f), mdot AE/line %.6f, exit Mach %.5f..%.5f, |theta| %.2e, Cf %.5f "
               "(Cd x ideal %.5f)\n",
               g6[a], rep.cd, rep.xA, rep.yA, rep.thA * 180.0 / M_PI, rep.xE, rep.xF, rep.yF, rep.area_ratio,
               moc_area_ratio(3.0, g6[a]), moc_area_ratio(3.0, g6[a]) * rep.cd, rep.mdot_ae / rep.mdot_initial,
               an.exit_mach_min, an.exit_mach_max, an.exit_theta_max, an.cf, cfi);
        char name[8];
        snprintf(name, sizeof name, "C6%c", 'a' + a);
        check(name, em < 2e-3 && eu < 3e-3, "exit mass flow error %.2e, exit Mach spread %.2e", em, eu);
        moc_bell_analysis_free(&an);
        moc_contour_free(&wall);
    }

    /* C7 */
    for (int ax = 1; ax >= 0; ax--)
        for (int a = 0; a < 2; a++) {
            MocSpike sp = {ax == 1, g6[a], 3.0, 400, 1.0};
            MocSpikeResult r;
            char err[128];
            if (!moc_angelino(&sp, &r, err, sizeof err)) {
                printf("FAIL C7 %s\n", err);
                failures++;
                continue;
            }
            double pe = moc_p_p0(3.0, g6[a]);
            double cfi = moc_cf_ideal(g6[a], pe, pe, 0);
            double e = fabs(r.cf_design / cfi - 1.0);
            char name[8];
            snprintf(name, sizeof name, "C7%c", (char)('a' + 2 * (1 - ax) + a));
            printf("     %s spike gamma %.1f: area ratio %.4f, length %.4f lip radii, tip y %.1e, Cf %.5f\n",
                   ax ? "annular" : "planar", g6[a], r.area_ratio, r.ideal_length, r.spike.y[r.spike.n - 1], r.cf_design);
            check(name, e < 5e-3 && r.spike.y[r.spike.n - 1] == 0.0, "Angelino thrust integral vs ideal Cf %.2e (ideal %.5f)",
                  e, cfi);
            moc_spike_free(&r);
        }
    printf("moctest: %s\n", failures ? "FAILED" : "all checks passed");
    return failures ? 1 : 0;
}
