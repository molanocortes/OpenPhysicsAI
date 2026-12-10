/* nozzletest.c - the gas solver's nozzle extensions, fast checks (GOALS.md G19 step 3; criteria written there before
 * the first run). The steady nozzle flows (choked mass flow, thrust balance, the ideal plug nozzle) are run by
 * the scripts of the held-back nozzle study, detached.
 *   N1  a reservoir side with the gas at rest at the reservoir's state: the state stays at rest to 1e-12 (planar and
 *       axisymmetric); with a body in an axisymmetric run the solver's own drift (present before the reservoir existed)
 *       is printed for information
 *   N2  a body in a uniform gas at rest: the pressure force on it is zero to 1e-12 of p times its projected area
 *   N3  a bleed patch in a closed box: each step adds exactly the patch's mass flow times the step (1e-10), the
 *       patch's wall area equals the analytic area of the box-selected wall (2 %), and the injected gas's G spreads
 *       from the patch */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "../src/lab/gas/gas.h"

static int failures = 0;

static void check(const char *name, bool ok, const char *what, double a, double b)
{
    printf("%s %-3s %s: %.3e (limit %.1e)\n", ok ? "PASS" : "FAIL", name, what, a, b);
    if (!ok) failures++;
}

/* a 0.2 m square body, counter-clockwise, inside the 1 x 0.5 m domain and off the grid lines */
static double square[8] = {0.4013, 0.1517, 0.6011, 0.1517, 0.6011, 0.3523, 0.4013, 0.3523};

static GasSpec base(bool axi)
{
    GasSpec s;
    gas_spec_defaults(&s);
    s.axisymmetric = axi;
    s.x0 = 0, s.y0 = 0, s.length = 1.0, s.nbx = 4, s.nby = 2, s.max_level = 1;
    s.threads = 2;
    GasPrim w = {1.2, 0, 0, 1.0e5, 1.4};
    s.initial = s.inflow = w;
    s.gas_constant = 287.05;
    return s;
}

int main(void)
{
    /* N1 */
    double w1 = 0, w1body = 0;
    for (int axi = 0; axi < 2; axi++)
        for (int body = 0; body < 2; body++) {
            GasSpec s = base(axi);
            s.boundary[0] = GAS_RESERVOIR, s.boundary[1] = GAS_OUTFLOW, s.boundary[2] = axi ? GAS_AXIS : GAS_WALL, s.boundary[3] = GAS_WALL;
            s.res_p0 = 1.0e5, s.res_rho0 = 1.2, s.res_gamma = 1.4;
            if (body) {
                s.nbodies = 1;
                s.bodies[0].kind = GAS_BODY_POLYGON, s.bodies[0].npts = 4, s.bodies[0].pts = square;
            }
            char err[256];
            Gas *g = gas_create(&s, err, sizeof err);
            if (!g) {
                printf("FAIL N1 %s\n", err);
                failures++;
                continue;
            }
            for (int k = 0; k < 40; k++) gas_step(g, 0);
            double w = 0;
            for (int i = 0; i < 40; i++)
                for (int j = 0; j < 20; j++) {
                    GasPrim p;
                    if (!gas_sample(g, 0.0125 + 0.025 * i, 0.0125 + 0.025 * j, &p)) continue;
                    double e = fmax(fabs(p.p / 1e5 - 1), fmax(fabs(p.rho / 1.2 - 1), hypot(p.u, p.v) / 340.0));
                    if (e > w) w = e;
                }
            if (body) w1body = fmax(w1body, w);
            else w1 = fmax(w1, w);
            gas_free(g);
        }
    check("N1", w1 < 1e-12, "reservoir at rest, largest relative change of p, rho or speed / 340 m/s", w1, 1e-12);
    printf("     with a body: %.2e (the cut-cell scheme's own drift in 40 steps, for information)\n", w1body);

    /* N2 */
    double w2 = 0;
    for (int axi = 0; axi < 2; axi++) {
        GasSpec s = base(axi);
        for (int k = 0; k < 4; k++) s.boundary[k] = GAS_WALL;
        if (axi) s.boundary[2] = GAS_AXIS;
        s.nbodies = 1;
        s.bodies[0].kind = GAS_BODY_POLYGON, s.bodies[0].npts = 4, s.bodies[0].pts = square;
        char err[256];
        Gas *g = gas_create(&s, err, sizeof err);
        if (!g) {
            printf("FAIL N2 %s\n", err);
            failures++;
            continue;
        }
        /* at t = 0 the gas is exactly uniform: the sum of wall pressure times wall area vectors is the check itself
         * (after a step it would also contain the scheme's own drift, about 1e-12 per step with a body) */
        double fx[GAS_MAX_BODIES], fy[GAS_MAX_BODIES];
        gas_body_forces(g, 0.0, fx, fy);
        double scale = 1e5 * (axi ? M_PI * (0.5 * 0.5 - 0.3 * 0.3) : 0.2); /* p times the projected area */
        double e = fmax(fabs(fx[0]), axi ? 0 : fabs(fy[0])) / scale;
        if (e > w2) w2 = e;
        gas_free(g);
    }
    check("N2", w2 < 1e-12, "uniform gas at rest, axial (and planar normal) force on a closed body / (p A)", w2, 1e-12);

    /* N3: planar closed box, bleed through the square's right face (x = 0.6, y 0.3..0.5), 2 kg/(s m^2) per unit width */
    {
        GasSpec s = base(false);
        for (int k = 0; k < 4; k++) s.boundary[k] = GAS_WALL;
        s.max_level = 2;
        s.nbodies = 1;
        s.bodies[0].kind = GAS_BODY_POLYGON, s.bodies[0].npts = 4, s.bodies[0].pts = square;
        s.nbleeds = 1;
        GasBleed *bl = &s.bleeds[0];
        bl->body = 0, bl->x0 = 0.55, bl->x1 = 0.65, bl->y0 = 0.1617, bl->y1 = 0.3423;
        bl->mass_flux = 50.0, bl->t0 = 300.0, bl->gamma = 1.67, bl->gas_constant = 2077.0, bl->angle = NAN;
        char err[256];
        Gas *g = gas_create(&s, err, sizeof err);
        if (!g) {
            printf("FAIL N3 %s\n", err);
            failures++;
        } else {
            double md, area, worst_total = 0, injected = 0;
            GasStats first;
            gas_stats(g, &first);
            for (int k = 0; k < 30; k++) {
                GasStats a, b;
                gas_stats(g, &a);
                gas_bleed_rates(g, -1, &md, &area);
                double dt = gas_step(g, 0);
                gas_stats(g, &b);
                injected += md * dt;
                double e = fabs((b.mass - a.mass) - md * dt);
                if (e / b.mass > worst_total) worst_total = e / b.mass;
            }
            GasStats last;
            gas_stats(g, &last);
            double ecum = fabs((last.mass - first.mass) - injected) / injected;
            check("N3a", ecum < 1e-10, "mass added in 30 steps against the patch's flow times the time", ecum, 1e-10);
            check("N3b", worst_total < 1e-12, "the box's mass balance per step, relative to its mass", worst_total, 1e-12);
            double ea = fabs(area / 0.1806 - 1.0);
            check("N3c", ea < 0.02, "patch wall area against the analytic 0.1806 m (the face between y 0.1617 and 0.3423)", fabs(area / 0.1806 - 1.0), 0.02);
            GasPrim p;
            bool spread = gas_sample(g, 0.6011 + 0.004, 0.25, &p) && p.gamma > 1.42;
            printf("%s N3d the injected gas is next to the patch: gamma %.4f (pure 1.67, ambient 1.4)\n", spread ? "PASS" : "FAIL",
                   p.gamma);
            if (!spread) failures++;
            gas_free(g);
        }
    }
    printf("nozzletest: %s\n", failures ? "FAILED" : "all checks passed");
    return failures ? 1 : 0;
}
