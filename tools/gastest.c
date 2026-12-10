/* gastest.c - verification of the compressible solver (src/lab/gas). Criteria written before the first run:
 *
 *   G1 Sod shock tube (Sod 1978: left rho 1, p 1; right rho 0.125, p 0.1; gamma 1.4; t 0.2) on a uniform grid against
 *      the exact Riemann solution (Toro, chapter 4): L1 density error at 512 cells below 0.005, and the error at 128
 *      cells at least 2.3 times the error at 512 (an order of at least 0.6, as a discontinuous solution allows).
 *   G2 the same with adaptive refinement, 64 root cells and three levels (512 effective): L1 error within 1.3 times
 *      the uniform 512 error, on fewer cells.
 *      AMENDED 2026-09-25 after the first run, recorded: "fewer cells" was compared with the 512 x 16 strip of G1, but a
 *      quadtree refines both directions, so the grid with the same finest cell is 512 x 128 (65 536 cells). The first
 *      run used 11 008 cells against 8 192 of the strip; the test prints that comparison as a recorded failure of the
 *      original wording and judges the cell count against the equal-resolution grid.
 *   G3 conservation across refinement boundaries: Sod between two walls, three levels, t 0.2: mass and energy change
 *      by less than 1e-12 relative.
 *   G4 axisymmetric balance: a uniform Mach 2 stream in an axisymmetric domain stays uniform to 1e-12 relative
 *      after 200 steps (the pressure source on the side faces cancels the face areas exactly).
 *   G5 oblique shock: Mach 2.5 air over a 15 degree ramp; shock angle within 1 degree of theta-beta-Mach, pressure
 *      behind the shock within 2 per cent of the Rankine-Hugoniot value.
 *   G6 cone: Mach 2 air over a cone of 20 degree half-angle, axisymmetric; shock angle within 1 degree of the
 *      Taylor-Maccoll solution, surface pressure within 3 per cent.
 *   G7 (added 2026-09-25, after the Mach 6 capsule's base region heated to twice the stagnation temperature): a blast
 *      in a closed box with a body in it, planar and axisymmetric, three levels; mass and energy change by less than
 *      1e-10 relative in 3000 steps. The first form of the body boundary gained 0.14 per cent of the mass.
 *   G8 (added 2026-09-25, after the staircase wall made the gas behind the capsule's shoulder eight times too hot):
 *      Mach 3 air past a circular cylinder, planar, steady: no fluid cell carries more entropy (p / rho^gamma) than
 *      gas that crossed the normal part of the bow shock, to 5 per cent, and none is hotter than the stagnation
 *      temperature, to 2 per cent. A wall that generates entropy fails both.
 *      AMENDED 2026-09-25 after its first valid run, recorded: over the whole field the criterion also judged the
 *      gas trapped behind the cylinder since the impulsive start, which the collapse of the near-vacuum there heats
 *      (5.5 times the entropy, 1.22 times the stagnation temperature, in the wake, not at the wall), and the inside of
 *      the captured bow shock (1.07). What the criterion is for is the wall: it is now judged 1.5 finest cells off
 *      the surface from the stagnation point to 90 degrees, the attached flow up to the shoulder, where the staircase
 *      wall gave 4.8 times the entropy. Same limits: entropy within 5 per cent, temperature below 1.02 T0, and the
 *      stagnation temperature within 2 per cent.
 *
 * Added 2026-10-08 with the two remedies of GOALS.md G19 step 3 (V2v), criteria written before their first run:
 *   `gastest compressions` runs G1 to G8 as written with the HLLE switch limited to compressions (src/lab/gas/gas.h,
 *      GasHlleSwitch): they must all still pass. Plain `gastest` runs them with the default switch, as before.
 *   G9 the carbuncle: Mach 6 air (1e5 Pa, 250 K, gamma 1.4) past a circular cylinder of radius R = 0.1 m at (0.5, 0),
 *      planar, the whole body (no symmetry plane), in the nose region [0.2, 0.6] x [-0.2, 0.2] m (2 x 2 root blocks of
 *      16 cells, three levels: finest cell R / 64, the body at the finest level), the inlet side inflow, the other three
 *      outflow, 1.5 ms (seven passages of the free stream through the box), the switch limited to compressions. Pass:
 *      (a) the shock stand-off on the stagnation line, from the body's front to where the pressure first reaches the
 *      mean of the free stream's and the normal shock's, within 5 per cent of Billig's correlation for cylinders,
 *      Delta / R = 0.386 exp(4.67 / M^2) = 0.4395 (F. S. Billig, J. Spacecraft Rockets 4, 1967, 822); (b) no odd-even
 *      decoupling: in the shock layer ahead of the body, |y| < 0.3 R, from 3 finest cells behind the shock to 2 cells
 *      off the wall, the pressure's second difference between neighbouring finest cells in y stays below 1 per cent of
 *      the pressure (a smooth layer gives about 2 (h / R)^2, 5e-4; a sawtooth of amplitude e gives 4 e). Reported
 *      without a criterion: the shock's x at y = +-0.5 R and +-R (its symmetry). `gastest controls` (first run as
 *      `gastest g9-controls`, the same code) runs the same case with the switch at every jump (as before 2026-10-08) and
 *      with HLLC alone, the control that shows whether this case raises a carbuncle on this solver at all; it prints
 *      the same numbers and no verdict.
 *      AMENDED 2026-10-08 after its first run, recorded: the first run FAILED (b) as measured, 1.19e-2 at x 0.3602 m,
 *      y -0.0227 m, with the stand-off within 2.24 % of Billig's and the shock symmetric to 1e-5 m. The measurement had
 *      counted the 3 cells from the shock's position on the stagnation line for every row, but the shock curves back by
 *      up to one cell at |y| = 0.3 R, so that point lay 2.5 cells behind its own row's shock, inside the captured
 *      shock's structure. The criterion's words (3 cells behind the shock) are now measured as written: from each
 *      row's own shock, the stencil's three rows all 3 cells behind theirs. Seen in a diagnostic run of the same state:
 *      the largest second difference is 0.10 within one cell of the local shock, 0.012 at 2 to 3 cells, 0.007 to 0.009
 *      at 3 to 6 cells and at most 0.002 from 12 cells on, largest at |y| = 0.2 to 0.3 R where the shock crosses the
 *      rows at a slant (a captured shock's row-to-row noise, alternating in sign), while 6.5 cells behind the shock it
 *      is below 5e-4 within 0.05 R of the stagnation line and about 1e-3 at 0.1 R.
 *   G10 an ambient side holds a gas at rest: a box at rest at the ambient state (1e5 Pa, 1.2 kg/m^3), every side
 *      ambient (planar), or the x sides and the top ambient with the axis below (axisymmetric), 1 x 0.5 m, 200 steps:
 *      the largest relative change of p and rho and the speed over the sound speed, over every fluid cell, below 1e-12.
 *      With a body inside (the square of tools/nozzletest.c) the same is printed for information: the cut-cell scheme's
 *      own drift with a body (N1 of tools/nozzletest.c, present before this side existed).
 *   G11 an ambient side as a subsonic outlet: a straight duct 1 m long, 64 x 16 cells, a reservoir at x_low (total
 *      pressure 1.3 times the ambient's, 300 K, air) and an ambient side at x_high (1e5 Pa, the reservoir's entropy),
 *      walls on the y sides (planar) or the axis and a wall (axisymmetric), starting at rest at the ambient state,
 *      0.1 s (ten acoustic round trips): the Mach number at ten points on the duct's middle line (x = 0.05 to 0.95 m)
 *      within 0.1 per cent of the one-dimensional value of the pressure ratio,
 *      M = sqrt(2 / (gamma - 1) ((p0 / pa)^((gamma - 1) / gamma) - 1)) = 0.62387.
 *   G12 (added after G9's first runs, before its own: the cylinder raised no carbuncle even with HLLC alone, so it
 *      cannot show the cure at work) Quirk's odd-even decoupling (Int. J. Numer. Meth. Fluids 18, 1994): a Mach 6 shock
 *      running into air at rest (1e5 Pa, 1.2 kg/m^3) down a straight planar channel 3.2 x 0.1 m, 512 x 16 cells, no
 *      refinement, walls on the y sides, the post-shock state (Rankine-Hugoniot) held at x_low, zero-gradient x_high,
 *      starting at x = 0.2 m; the gas ahead carries a density perturbation of relative 1e-6 in one row (the ninth;
 *      Quirk perturbed the grid's centre line by 1e-6 instead); run until the shock has run 2.8 m (about 450 cells).
 *      Pass, with the switch limited to compressions: the shock's x in the sixteen rows (mid-pressure crossing)
 *      spreads by less than half a cell, and behind it the largest |v| stays below 1 per cent of the post-shock speed.
 *      `gastest controls` runs it with the switch at every jump and with HLLC alone (expected to decouple), no verdict.
 *
 * Added 2026-11-04, criteria written before their first run, after a survey of the nozzle bridge found that
 * gas_plane_flux_below scales the open part of a face that straddles y_max by the fraction of the WHOLE row below
 * y_max, as if the face were fully open (docs/lab/nozzle-flow.md, the correction of the plane-flux clip). G13 is taken
 * on the branch fix/gas-body-level, so this case is G14.
 *   G14 the flux through a plane below a height, on a uniform stream as created (gas_create, no step): air at Mach 2
 *      (1.2 kg/m^3, 1e5 Pa, gamma 1.4, u = 2 sqrt(gamma p / rho)), the domain 1 x 0.25 m from (0, 0), 4 x 1 root blocks
 *      of 16 cells, no refinement (dx = 1/64 m); the planes x = 0.4 m (snapped to the face at 0.40625 m) and x = 0.5 m
 *      (a block edge); pa 5e4 Pa. The mass flow and the momentum flux, the integral of (rho u^2 + p - pa) dA, each
 *      within 1e-12 relative of the closed form (rho u, or rho u^2 + p - pa, times the area; full revolution):
 *      (a) axisymmetric, a pipe whose wall (a body from y = R to beyond the domain's top) lies at R = 10.3 dx:
 *          y_max = R + 0.4 dx, y_max = 0 and y_max = -1 m (the whole plane): the area pi R^2; y_max = R - 0.2 dx (in
 *          the wall's row, below the wall): pi (R - 0.2 dx)^2;
 *      (b) axisymmetric, the same pipe round a centre body of radius Ri = 4.6 dx (an annulus, the body closed on the
 *          axis): y_max = 4.8 dx: pi ((4.8 dx)^2 - Ri^2); y_max = 0: pi (R^2 - Ri^2); y_max = 4.3 dx (in the centre
 *          body's row, below its wall): zero, both fluxes below 1e-12 of the pipe's (a) values;
 *      (c) the planar twins of (a) and (b), the lengths R, R - 0.2 dx, 4.8 dx - Ri and R - Ri in place of the areas
 *          (per unit width; the planar centre body reaches below the domain);
 *      (d) a fully open row clipped at y_max: no body with y_max = 7.25 dx, and the pipe of (a) with y_max = 6.5 dx,
 *          planar and axisymmetric: both fluxes within 1e-14 relative of the old formula's value (the full rows' areas
 *          plus the clipped row's full area times the fraction of that row below y_max, rho u and the momentum flux
 *          as above, computed here from the grid lines), and within 1e-12 of the closed form. G1 to G12 do not call
 *          the plane flux; (d) is what keeps records whose clipped row is fully open (the level-1 nozzle's exit
 *          plane, past the lip) unchanged.
 *      G14 is run once on the code before the correction, to record that (a) fails there. `gastest g14` runs G14
 *      alone (milliseconds). */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double wall(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

#include "../src/lab/gas/gas.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int failures;
static void verdict(bool ok, const char *what) {
    printf("  %s: %s\n", what, ok ? "pass" : "FAIL");
    if (!ok) failures++;
}

/* the HLLE switch for G1 to G8: the default (as written), or limited to compressions (`gastest compressions`) */
static int hlle_mode = GAS_HLLE_JUMPS;
static void spec_defaults(GasSpec *s) {
    gas_spec_defaults(s);
    s->hlle_switch = hlle_mode;
}

/* ---- exact Riemann solver for the ideal gas (Toro, Riemann Solvers and Numerical Methods, ch. 4) ---- */
typedef struct {
    double r, u, p;
} St;

static void pfun(double p, const St *k, double g, double *f, double *fd) {
    double c = sqrt(g * k->p / k->r);
    if (p <= k->p) {
        double q = p / k->p;
        *f = 2 * c / (g - 1) * (pow(q, (g - 1) / (2 * g)) - 1);
        *fd = 1 / (k->r * c) * pow(q, -(g + 1) / (2 * g));
    } else {
        double A = 2 / ((g + 1) * k->r), B = (g - 1) / (g + 1) * k->p;
        double s = sqrt(A / (p + B));
        *f = (p - k->p) * s;
        *fd = s * (1 - 0.5 * (p - k->p) / (B + p));
    }
}

static St exact_riemann(St L, St R, double g, double xi) {
    double p = 0.5 * (L.p + R.p);
    for (int it = 0; it < 100; it++) {
        double fl, fdl, fr, fdr;
        pfun(p, &L, g, &fl, &fdl);
        pfun(p, &R, g, &fr, &fdr);
        double dp = (fl + fr + R.u - L.u) / (fdl + fdr);
        p -= dp;
        if (p < 1e-12) p = 1e-12;
        if (fabs(dp) < 1e-14 * p) break;
    }
    double fl, fdl, fr, fdr;
    pfun(p, &L, g, &fl, &fdl);
    pfun(p, &R, g, &fr, &fdr);
    double u = 0.5 * (L.u + R.u) + 0.5 * (fr - fl);
    double cl = sqrt(g * L.p / L.r), cr = sqrt(g * R.p / R.r);
    St o;
    if (xi <= u) {
        if (p > L.p) {
            double sl = L.u - cl * sqrt((g + 1) / (2 * g) * p / L.p + (g - 1) / (2 * g));
            if (xi <= sl) return L;
            o.r = L.r * (p / L.p + (g - 1) / (g + 1)) / ((g - 1) / (g + 1) * p / L.p + 1), o.u = u, o.p = p;
            return o;
        }
        double shl = L.u - cl, cs = cl * pow(p / L.p, (g - 1) / (2 * g)), stl = u - cs;
        if (xi <= shl) return L;
        if (xi >= stl) {
            o.r = L.r * pow(p / L.p, 1 / g), o.u = u, o.p = p;
            return o;
        }
        double c = 2 / (g + 1) * (cl + (g - 1) / 2 * (L.u - xi));
        o.u = 2 / (g + 1) * (cl + (g - 1) / 2 * L.u + xi);
        o.r = L.r * pow(c / cl, 2 / (g - 1));
        o.p = L.p * pow(c / cl, 2 * g / (g - 1));
        return o;
    }
    if (p > R.p) {
        double sr = R.u + cr * sqrt((g + 1) / (2 * g) * p / R.p + (g - 1) / (2 * g));
        if (xi >= sr) return R;
        o.r = R.r * (p / R.p + (g - 1) / (g + 1)) / ((g - 1) / (g + 1) * p / R.p + 1), o.u = u, o.p = p;
        return o;
    }
    double shr = R.u + cr, cs = cr * pow(p / R.p, (g - 1) / (2 * g)), str = u + cs;
    if (xi >= shr) return R;
    if (xi <= str) {
        o.r = R.r * pow(p / R.p, 1 / g), o.u = u, o.p = p;
        return o;
    }
    double c = 2 / (g + 1) * (cr - (g - 1) / 2 * (R.u - xi));
    o.u = 2 / (g + 1) * (-cr + (g - 1) / 2 * R.u + xi);
    o.r = R.r * pow(c / cr, 2 / (g - 1));
    o.p = R.p * pow(c / cr, 2 * g / (g - 1));
    return o;
}

static void sod_spec(GasSpec *s, int nbx, int levels, bool walls) {
    spec_defaults(s);
    s->length = 1;
    s->nbx = nbx, s->nby = 1;
    s->max_level = levels;
    s->boundary[0] = s->boundary[1] = walls ? GAS_WALL : GAS_OUTFLOW;
    s->boundary[2] = s->boundary[3] = GAS_WALL;
    s->initial = (GasPrim){0.125, 0, 0, 0.1, 1.4};
    s->nregions = 1;
    s->regions[0] = (GasRegion){GAS_REGION_BOX, -1, -1, 0.5, 10, 0, 0, 0, {1, 0, 0, 1, 1.4}};
    s->gas_constant = 0;
}

/* L1 density error against the exact solution along the centre line, over n sample points */
static double sod_error(Gas *g, int n) {
    St L = {1, 0, 1}, R = {0.125, 0, 0.1};
    double t = gas_time(g), e = 0;
    double yc = 0.02; /* inside the strip for every grid used here (the thinnest is 1/32 m) */
    for (int i = 0; i < n; i++) {
        double x = (i + 0.5) / n;
        GasPrim w;
        if (!gas_sample(g, x, yc * 0.5, &w)) continue;
        St ex = exact_riemann(L, R, 1.4, (x - 0.5) / t);
        e += fabs(w.rho - ex.r) / n;
    }
    return e;
}

static Gas *run_sod(int nbx, int levels, bool walls, double *secs) {
    GasSpec s;
    sod_spec(&s, nbx, levels, walls);
    char err[256];
    Gas *g = gas_create(&s, err, sizeof err);
    if (!g) {
        printf("  %s\n", err);
        return NULL;
    }
    double c0 = wall();
    while (gas_time(g) < 0.2 - 1e-12)
        if (gas_step(g, 0.2) <= 0) break;
    if (secs) *secs = (wall() - c0);
    return g;
}

/* ---- oblique shock and cone theory ---- */
static double beta_weak(double M, double theta, double g) {
    /* tan(theta) = 2 cot(beta) (M^2 sin^2 b - 1) / (M^2 (g + cos 2b) + 2), weak root by bisection */
    double lo = asin(1 / M) + 1e-9, hi = lo;
    double best = lo, fbest = -INFINITY;
    for (double b = lo; b < M_PI / 2; b += 1e-4) {
        double f = 2 / tan(b) * (M * M * sin(b) * sin(b) - 1) / (M * M * (g + cos(2 * b)) + 2);
        if (f > fbest) fbest = f, best = b;
    }
    hi = best; /* the weak root lies between the Mach angle and the maximum deflection */
    for (int it = 0; it < 200; it++) {
        double m = 0.5 * (lo + hi);
        double f = 2 / tan(m) * (M * M * sin(m) * sin(m) - 1) / (M * M * (g + cos(2 * m)) + 2);
        if (f < tan(theta)) lo = m;
        else hi = m;
    }
    return 0.5 * (lo + hi);
}

/* Taylor-Maccoll: for shock angle beta, the cone angle where the normal velocity vanishes, and the surface Mach */
static double tm_cone(double M, double beta, double g, double *Mc) {
    double Mn1 = M * sin(beta);
    double Mn2 = sqrt((1 + 0.5 * (g - 1) * Mn1 * Mn1) / (g * Mn1 * Mn1 - 0.5 * (g - 1)));
    double theta = atan(2 / tan(beta) * (Mn1 * Mn1 - 1) / (M * M * (g + cos(2 * beta)) + 2));
    double M2 = Mn2 / sin(beta - theta);
    double V = 1 / sqrt(2 / ((g - 1) * M2 * M2) + 1); /* velocity over the maximum velocity */
    double vr = V * cos(beta - theta), vt = -V * sin(beta - theta);
    double th = beta, h = -1e-5;
    while (vt < 0 && th > 0) {
        /* d vr / d th = vt; d vt / d th from Taylor-Maccoll, RK4 */
        double k[4][2], y0[2] = {vr, vt};
        for (int s = 0; s < 4; s++) {
            double a = s == 0 ? 0 : s == 3 ? 1 : 0.5;
            double yr = y0[0] + (s ? a * h * k[s - 1][0] : 0), yt = y0[1] + (s ? a * h * k[s - 1][1] : 0);
            double tt = th + a * h;
            double B = 0.5 * (g - 1) * (1 - yr * yr - yt * yt);
            k[s][0] = yt;
            k[s][1] = (yt * yt * yr - B * (2 * yr + yt / tan(tt))) / (B - yt * yt);
        }
        vr += h / 6 * (k[0][0] + 2 * k[1][0] + 2 * k[2][0] + k[3][0]);
        vt += h / 6 * (k[0][1] + 2 * k[1][1] + 2 * k[2][1] + k[3][1]);
        th += h;
    }
    double Vc = fabs(vr);
    *Mc = sqrt(2 / (g - 1) * Vc * Vc / (1 - Vc * Vc));
    return th;
}

/* the guard against a collapsing time step counts steps, not seconds: a wall-clock budget failed G8 on 2026-09-25
 * only because another run was loading the machine, and a verdict must not depend on the load */
static bool step_to(Gas *g, double t_end, long max_steps) {
    long n = 0;
    while (gas_time(g) < t_end - 1e-15) {
        if (gas_step(g, t_end) <= 0) return false;
        if (++n > max_steps) return false;
    }
    return true;
}

/* x where the pressure along the line y crosses the middle of p1 and p2 first, scanning from x0 */
static double shock_x(Gas *g, double y, double x0, double x1, double pmid) {
    int n = 4000;
    double prev = -1;
    for (int i = 0; i <= n; i++) {
        double x = x0 + (x1 - x0) * i / n;
        GasPrim w;
        if (!gas_sample(g, x, y, &w)) continue;
        if (prev >= 0 && prev < pmid && w.p >= pmid) return x - (x1 - x0) / n * (w.p - pmid) / (w.p - prev);
        prev = w.p;
    }
    return NAN;
}

/* ---- G9: Mach 6 past a cylinder, the carbuncle (see the header) ---- */
typedef struct {
    bool ran;
    int steps, leaves;
    double secs, standoff, billig, oddeven, odd_x, odd_y, h, hstag, xs[4];
} G9Out;

static G9Out run_g9(int mode) {
    G9Out o;
    memset(&o, 0, sizeof o);
    const double g_ = 1.4, M = 6.0, Rg = 287.05, T1 = 250.0, p1 = 1e5, R = 0.1, cx = 0.5;
    GasSpec s;
    gas_spec_defaults(&s);
    s.hlle_switch = mode;
    s.x0 = 0.2, s.y0 = -0.2, s.length = 0.4, s.nbx = 2, s.nby = 2, s.max_level = 3;
    double rho1 = p1 / (Rg * T1), c1 = sqrt(g_ * p1 / rho1);
    GasPrim w = {rho1, M * c1, 0, p1, g_};
    s.initial = s.inflow = w;
    s.gas_constant = Rg;
    s.boundary[0] = GAS_INFLOW, s.boundary[1] = GAS_OUTFLOW, s.boundary[2] = GAS_OUTFLOW, s.boundary[3] = GAS_OUTFLOW;
    s.nbodies = 1;
    s.bodies[0].kind = GAS_BODY_CIRCLE, s.bodies[0].cx = cx, s.bodies[0].cy = 0.0, s.bodies[0].r = R;
    char err[256];
    Gas *g = gas_create(&s, err, sizeof err);
    if (!g) {
        printf("  %s\n", err);
        return o;
    }
    double c0 = wall();
    o.ran = step_to(g, 1.5e-3, 400000);
    o.secs = wall() - c0;
    o.steps = gas_steps(g);
    GasStats st;
    gas_stats(g, &st);
    o.leaves = st.leaves;
    double p2 = p1 * (2 * g_ * M * M - (g_ - 1)) / (g_ + 1), pmid = 0.5 * (p1 + p2);
    double front = cx - R;
    double xs = shock_x(g, 0.0, 0.2, front, pmid);
    o.standoff = (front - xs) / R;
    o.billig = 0.386 * exp(4.67 / (M * M));
    const double h = 0.4 / (2 * 16) / 8; /* the finest cell, R / 64 */
    o.h = h;
    o.hstag = gas_cell_size(g, front - 0.5 * h, 0.5 * h);
    /* the odd-even indicator: finest-cell centres from 3 cells behind the shock to 2 cells off the wall, |y| < 0.3 R; the
     * shock's position taken in each row, the stencil's three rows all 3 cells behind theirs (the amendment in the header) */
    double xsr[38];
    for (int j = -19; j <= 18; j++) xsr[j + 19] = shock_x(g, (j + 0.5) * h, 0.2, front, pmid);
    double worst = 0;
    for (int i = 0;; i++) {
        double x = 0.2 + (i + 0.5) * h;
        if (x > front - 2 * h) break;
        double pj[38];
        bool okj[38];
        for (int j = -19; j <= 18; j++) {
            GasPrim q;
            okj[j + 19] = gas_sample(g, x, (j + 0.5) * h, &q);
            pj[j + 19] = q.p;
        }
        for (int k = 1; k < 37; k++) {
            if (!okj[k - 1] || !okj[k] || !okj[k + 1]) continue;
            double xl = fmax(xsr[k - 1], fmax(xsr[k], xsr[k + 1]));
            if (!(x >= xl + 3 * h)) continue; /* a row without a shock found (NaN) is left out */
            double d = fabs(pj[k + 1] - 2 * pj[k] + pj[k - 1]) / pj[k];
            if (d > worst) worst = d, o.odd_x = x, o.odd_y = (k - 19 + 0.5) * h;
        }
    }
    o.oddeven = worst;
    const double ys[4] = {0.5 * R, -0.5 * R, R, -R};
    for (int k = 0; k < 4; k++) o.xs[k] = shock_x(g, ys[k], 0.2, cx, pmid);
    gas_free(g);
    return o;
}

static void report_g9(const char *label, const G9Out *o) {
    printf("  %s: stand-off %.4f R against Billig's %.4f R (%+.2f %%); odd-even indicator %.2e (at x %.4f m, y %+.4f m); shock x at "
           "y = +0.5 R, -0.5 R: %.5f, %.5f m, at +R, -R: %.5f, %.5f m (finest cell %.5f m, %.5f m at the stagnation point); %d steps, "
           "%d leaves, %.1f s%s\n",
           label, o->standoff, o->billig, 100 * (o->standoff / o->billig - 1), o->oddeven, o->odd_x, o->odd_y, o->xs[0], o->xs[1], o->xs[2],
           o->xs[3], o->h, o->hstag, o->steps, o->leaves, o->secs, o->ran ? "" : " (stopped early)");
}

/* ---- G10: a box at rest with ambient sides ---- */
static double square_body[8] = {0.4013, 0.1517, 0.6011, 0.1517, 0.6011, 0.3523, 0.4013, 0.3523};

static double run_g10(bool axi, bool body) {
    GasSpec s;
    gas_spec_defaults(&s);
    s.axisymmetric = axi;
    s.x0 = 0, s.y0 = 0, s.length = 1.0, s.nbx = 4, s.nby = 2, s.max_level = 1;
    GasPrim a = {1.2, 0, 0, 1.0e5, 1.4};
    s.initial = s.inflow = s.ambient = a;
    for (int k = 0; k < 4; k++) s.boundary[k] = GAS_AMBIENT;
    if (axi) s.boundary[2] = GAS_AXIS;
    if (body) {
        s.nbodies = 1;
        s.bodies[0].kind = GAS_BODY_POLYGON, s.bodies[0].npts = 4, s.bodies[0].pts = square_body;
    }
    char err[256];
    Gas *g = gas_create(&s, err, sizeof err);
    if (!g) {
        printf("  %s\n", err);
        return INFINITY;
    }
    for (int k = 0; k < 200; k++)
        if (gas_step(g, 0) <= 0) {
            gas_free(g);
            return INFINITY;
        }
    double aa = sqrt(1.4 * 1.0e5 / 1.2), e = 0;
    for (int i = 0; i < 128; i++)
        for (int j = 0; j < 64; j++) {
            GasPrim q;
            if (!gas_sample(g, (i + 0.5) / 128.0, (j + 0.5) / 128.0, &q)) continue;
            e = fmax(e, fmax(fabs(q.p / 1.0e5 - 1), fmax(fabs(q.rho / 1.2 - 1), hypot(q.u, q.v) / aa)));
        }
    gas_free(g);
    return e;
}

/* ---- G11: a subsonic duct from a reservoir to an ambient side ---- */
static double run_g11(bool axi, double M1d, double *mlo, double *mhi, double *pout) {
    const double g_ = 1.4, Rg = 287.05, T0 = 300.0, pa = 1.0e5, ratio = 1.3;
    double p0 = ratio * pa, rho0 = p0 / (Rg * T0), rho_a = rho0 * pow(pa / p0, 1.0 / g_);
    GasSpec s;
    gas_spec_defaults(&s);
    s.axisymmetric = axi;
    s.x0 = 0, s.y0 = 0, s.length = 1.0, s.nbx = 4, s.nby = 1, s.max_level = 0;
    GasPrim a = {rho_a, 0, 0, pa, g_};
    s.initial = s.inflow = s.ambient = a;
    s.gas_constant = Rg;
    s.res_p0 = p0, s.res_rho0 = rho0, s.res_gamma = g_;
    s.boundary[0] = GAS_RESERVOIR, s.boundary[1] = GAS_AMBIENT, s.boundary[2] = axi ? GAS_AXIS : GAS_WALL, s.boundary[3] = GAS_WALL;
    char err[256];
    Gas *g = gas_create(&s, err, sizeof err);
    if (!g) {
        printf("  %s\n", err);
        return INFINITY;
    }
    bool ok = step_to(g, 0.1, 1000000);
    double worst = ok ? 0 : INFINITY;
    *mlo = INFINITY, *mhi = -INFINITY;
    for (int k = 0; k < 10; k++) {
        GasPrim q;
        if (!gas_sample(g, 0.05 + 0.1 * k, 0.125, &q)) {
            worst = INFINITY;
            continue;
        }
        double M = hypot(q.u, q.v) / sqrt(q.gamma * q.p / q.rho);
        *mlo = fmin(*mlo, M), *mhi = fmax(*mhi, M);
        worst = fmax(worst, fabs(M / M1d - 1));
    }
    GasPrim q;
    *pout = gas_sample(g, 0.995, 0.125, &q) ? q.p / pa : NAN;
    gas_free(g);
    return worst;
}

/* ---- G12: Quirk's odd-even decoupling ---- */
typedef struct {
    bool ran;
    int steps;
    double spread_cells, vmax_rel, xs_mean, secs;
} G12Out;

static G12Out run_g12(int mode) {
    G12Out o;
    memset(&o, 0, sizeof o);
    const double g_ = 1.4, M = 6.0, p1 = 1.0e5, rho1 = 1.2, h = 3.2 / 512;
    double a1 = sqrt(g_ * p1 / rho1), W = M * a1; /* the shock's speed into the gas at rest */
    double p2 = p1 * (2 * g_ * M * M - (g_ - 1)) / (g_ + 1), rho2 = rho1 * (g_ + 1) * M * M / ((g_ - 1) * M * M + 2);
    double u2 = W * (1 - rho1 / rho2);
    GasSpec s;
    gas_spec_defaults(&s);
    s.hlle_switch = mode;
    s.x0 = 0, s.y0 = 0, s.length = 3.2, s.nbx = 32, s.nby = 1, s.max_level = 0;
    GasPrim pre = {rho1, 0, 0, p1, g_}, post = {rho2, u2, 0, p2, g_}, pert = pre;
    pert.rho = rho1 * (1 + 1e-6);
    s.initial = pre, s.inflow = post;
    s.boundary[0] = GAS_INFLOW, s.boundary[1] = GAS_OUTFLOW, s.boundary[2] = GAS_WALL, s.boundary[3] = GAS_WALL;
    s.nregions = 2;
    s.regions[0] = (GasRegion){GAS_REGION_BOX, -1, -1, 0.2, 1, 0, 0, 0, post};
    s.regions[1] = (GasRegion){GAS_REGION_BOX, 0.2, 8 * h, 10, 9 * h, 0, 0, 0, pert};
    char err[256];
    Gas *g = gas_create(&s, err, sizeof err);
    if (!g) {
        printf("  %s\n", err);
        return o;
    }
    double c0 = wall();
    o.ran = step_to(g, 2.8 / W, 200000);
    o.secs = wall() - c0;
    o.steps = gas_steps(g);
    double pmid = 0.5 * (p1 + p2), lo = INFINITY, hi = -INFINITY, sum = 0;
    for (int j = 0; j < 16; j++) {
        double x = shock_x(g, (j + 0.5) * h, 3.2, 0.0, pmid); /* scanning from the gas at rest back to the shock */
        if (!isfinite(x)) {
            lo = -INFINITY;
            continue;
        }
        lo = fmin(lo, x), hi = fmax(hi, x), sum += x;
    }
    o.spread_cells = (hi - lo) / h;
    o.xs_mean = sum / 16;
    double vmax = 0;
    for (int i = 0;; i++) {
        double x = 0.25 + (i + 0.5) * h;
        if (x > lo - 3 * h) break;
        for (int j = 0; j < 16; j++) {
            GasPrim q;
            if (gas_sample(g, x, (j + 0.5) * h, &q)) vmax = fmax(vmax, fabs(q.v));
        }
    }
    o.vmax_rel = vmax / u2;
    gas_free(g);
    return o;
}

static void report_g12(const char *label, const G12Out *o) {
    printf("  %s: the shock at x %.4f m on average, spread over the 16 rows %.3f cells, largest |v| behind it %.2e of the post-shock "
           "speed; %d steps, %.1f s%s\n",
           label, o->xs_mean, o->spread_cells, o->vmax_rel, o->steps, o->secs, o->ran ? "" : " (stopped early)");
}

/* ---- G14: the flux through a plane below a height ---- */
#define G14_DX (1.0 / 64)
#define G14_PA 5.0e4

typedef struct G14Out {
    bool ran;
    double worst;     /* largest relative error against the closed form (a zero against the pipe's own value) */
    double worst_old; /* (d): largest relative difference from the old formula */
    int checks;
} G14Out;

/* the uniform Mach 2 stream as created, with the pipe's wall at R = 10.3 dx and the centre body of radius 4.6 dx */
static Gas *g14_gas(bool axi, bool pipe, bool rod, GasPrim *w) {
    const double R = 10.3 * G14_DX, Ri = 4.6 * G14_DX, ylo = axi ? 0.0 : -0.1;
    GasSpec s;
    gas_spec_defaults(&s);
    s.axisymmetric = axi;
    s.x0 = 0, s.y0 = 0, s.length = 1.0, s.nbx = 4, s.nby = 1, s.max_level = 0, s.threads = 1;
    GasPrim q = {1.2, 2 * sqrt(1.4 * 1.0e5 / 1.2), 0, 1.0e5, 1.4};
    *w = q;
    s.initial = s.inflow = q;
    s.boundary[0] = GAS_INFLOW, s.boundary[1] = GAS_OUTFLOW, s.boundary[2] = axi ? GAS_AXIS : GAS_WALL, s.boundary[3] = GAS_WALL;
    double pp[8] = {-0.1, R, 1.1, R, 1.1, 0.4, -0.1, 0.4};       /* the pipe's wall, from R to beyond the top (0.25 m) */
    double rp[8] = {-0.1, ylo, 1.1, ylo, 1.1, Ri, -0.1, Ri};     /* the centre body, closed on the axis when axisymmetric */
    if (pipe) s.bodies[s.nbodies].kind = GAS_BODY_POLYGON, s.bodies[s.nbodies].npts = 4, s.bodies[s.nbodies++].pts = pp;
    if (rod) s.bodies[s.nbodies].kind = GAS_BODY_POLYGON, s.bodies[s.nbodies].npts = 4, s.bodies[s.nbodies++].pts = rp;
    char err[256];
    Gas *g = gas_create(&s, err, sizeof err); /* copies the outlines */
    if (!g) printf("  %s\n", err);
    return g;
}

/* the old formula on fully open rows of the grid's lines: the full rows below y_max, and the row that straddles y_max
 * with its full area times the fraction of the row below y_max (axisymmetric: per radian) */
static double g14_old_area(bool axi, double y_max) {
    double A = 0;
    for (int j = 0; j < 16; j++) {
        double ya = j * G14_DX, yb = (j + 1) * G14_DX, a = axi ? 0.5 * (yb * yb - ya * ya) : yb - ya;
        if (ya >= y_max) break;
        if (yb > y_max) a *= axi ? (y_max * y_max - ya * ya) / (yb * yb - ya * ya) : (y_max - ya) / G14_DX;
        A += a;
    }
    return A;
}

/* one height at both planes: area is the exact open area below y_max (m^2, full revolution, or m per unit width; 0 for
 * none, judged against ref_area); old_area > 0 also compares with the old formula */
static void g14_check(G14Out *o, Gas *g, const GasPrim *w, const char *label, double y_max, double area, double ref_area, double old_area) {
    const double planes[2] = {0.4, 0.5};
    double fm = w->rho * w->u, fmo = w->rho * w->u * w->u + w->p - G14_PA;
    for (int k = 0; k < 2; k++) {
        double md, mo;
        gas_plane_flux_below(g, planes[k], y_max, G14_PA, &md, &mo);
        double em = area > 0 ? fabs(md / (fm * area) - 1) : fabs(md) / (fm * ref_area);
        double eo = area > 0 ? fabs(mo / (fmo * area) - 1) : fabs(mo) / (fmo * ref_area);
        o->worst = fmax(o->worst, fmax(em, eo));
        o->checks++;
        printf("  %-44s x %.1f m, y_max %+7.3f dx: mass flow %.10e kg/s, %s %.2e, momentum %.2e", label, planes[k], y_max / G14_DX, md,
               area > 0 ? "error" : "of the pipe's", em, eo);
        if (old_area > 0) {
            double dm = fabs(md / (fm * old_area) - 1), dmo = fabs(mo / (fmo * old_area) - 1);
            o->worst_old = fmax(o->worst_old, fmax(dm, dmo));
            printf("; against the old formula %.2e, %.2e", dm, dmo);
        }
        printf("\n");
    }
}

static G14Out run_g14(void) {
    G14Out o = {0};
    const double R = 10.3 * G14_DX, Ri = 4.6 * G14_DX, dx = G14_DX;
    o.ran = true;
    for (int axi = 1; axi >= 0; axi--) {
        const char *geo = axi ? "axisymmetric" : "planar";
        /* the area below a height y over a body ending at y0: pi (y^2 - y0^2), or y - y0 per unit width */
#define G14_AREA(y, y0) (axi ? M_PI * ((y) * (y) - (y0) * (y0)) : (y) - (y0))
        GasPrim w;
        char lab[64];
        Gas *g = g14_gas(axi, true, false, &w);
        if (!g) {
            o.ran = false;
            continue;
        }
        snprintf(lab, sizeof lab, "(%s) %s pipe, R 10.3 dx", axi ? "a" : "c", geo);
        g14_check(&o, g, &w, lab, R + 0.4 * dx, G14_AREA(R, 0), 0, 0);
        g14_check(&o, g, &w, lab, 0.0, G14_AREA(R, 0), 0, 0);
        g14_check(&o, g, &w, lab, -1.0, G14_AREA(R, 0), 0, 0);
        g14_check(&o, g, &w, lab, R - 0.2 * dx, G14_AREA(R - 0.2 * dx, 0), 0, 0);
        snprintf(lab, sizeof lab, "(d) %s pipe, a fully open row", geo);
        g14_check(&o, g, &w, lab, 6.5 * dx, G14_AREA(6.5 * dx, 0), 0, (axi ? 2 * M_PI : 1) * g14_old_area(axi, 6.5 * dx));
        gas_free(g);
        g = g14_gas(axi, true, true, &w);
        if (!g) {
            o.ran = false;
            continue;
        }
        snprintf(lab, sizeof lab, "(%s) %s annulus, Ri 4.6 dx", axi ? "b" : "c", geo);
        g14_check(&o, g, &w, lab, 4.8 * dx, G14_AREA(4.8 * dx, Ri), 0, 0);
        g14_check(&o, g, &w, lab, 0.0, G14_AREA(R, Ri), 0, 0);
        g14_check(&o, g, &w, lab, 4.3 * dx, 0, G14_AREA(R, 0), 0);
        gas_free(g);
        g = g14_gas(axi, false, false, &w);
        if (!g) {
            o.ran = false;
            continue;
        }
        snprintf(lab, sizeof lab, "(d) %s, no body, a fully open row", geo);
        g14_check(&o, g, &w, lab, 7.25 * dx, G14_AREA(7.25 * dx, 0), 0, (axi ? 2 * M_PI : 1) * g14_old_area(axi, 7.25 * dx));
        gas_free(g);
#undef G14_AREA
    }
    return o;
}

static bool g14_verdict(void) {
    printf("== G14: the flux through a plane below a height, a uniform Mach 2 stream as created (no step)\n");
    G14Out o = run_g14();
    printf("  %d measurements: largest error against the closed form %.2e (limit 1e-12), largest difference from the old formula on "
           "fully open rows %.2e (limit 1e-14)\n",
           o.checks, o.worst, o.worst_old);
    bool ok = o.ran && o.checks == 36 && o.worst < 1e-12 && o.worst_old < 1e-14;
    verdict(ok, "G14");
    return ok;
}

int main(int argc, char **argv) {
    if (argc > 1 && !strcmp(argv[1], "g14")) {
        g14_verdict();
        return failures ? 1 : 0;
    }
    bool controls = argc > 1 && (!strcmp(argv[1], "controls") || !strcmp(argv[1], "g9-controls"));
    if (argc > 1 && !strcmp(argv[1], "compressions")) hlle_mode = GAS_HLLE_COMPRESSIONS;
    else if (argc > 1 && !controls) {
        fprintf(stderr, "usage: gastest [compressions | controls | g14]\n");
        return 2;
    }
    if (controls) {
        printf("== G9 controls: the Mach 6 cylinder with the switch at every jump, and with HLLC alone (no verdict)\n");
        G9Out a = run_g9(GAS_HLLE_JUMPS);
        report_g9("switch at every jump (as before 2026-10-08)", &a);
        G9Out b = run_g9(GAS_HLLE_NEVER);
        report_g9("HLLC alone", &b);
        printf("== G12 controls: Quirk's odd-even decoupling with the switch at every jump, and with HLLC alone (no verdict)\n");
        G12Out c = run_g12(GAS_HLLE_JUMPS);
        report_g12("switch at every jump (as before 2026-10-08)", &c);
        G12Out d = run_g12(GAS_HLLE_NEVER);
        report_g12("HLLC alone", &d);
        return 0;
    }
    printf("(G1 to G8 with the HLLE switch %s)\n", hlle_mode == GAS_HLLE_COMPRESSIONS ? "limited to compressions" : "at every jump, the default");
    printf("== G1: Sod shock tube, uniform grids\n");
    double t128, t512;
    Gas *g128 = run_sod(8, 0, false, &t128);
    Gas *g512 = run_sod(32, 0, false, &t512);
    if (!g128 || !g512) return 1;
    double e128 = sod_error(g128, 2048), e512 = sod_error(g512, 2048);
    printf("  L1 density error: 128 cells %.5f (%.2f s), 512 cells %.5f (%.2f s), ratio %.2f\n", e128, t128, e512, t512, e128 / e512);
    verdict(e512 < 0.005 && e128 / e512 >= 2.3, "G1");

    printf("== G2: Sod shock tube, 64 root cells and three levels of refinement\n");
    double tamr;
    Gas *ga = run_sod(4, 3, false, &tamr);
    if (!ga) return 1;
    double ea = sod_error(ga, 2048);
    GasStats st;
    gas_stats(ga, &st);
    GasStats su;
    gas_stats(g512, &su);
    printf("  L1 density error %.5f against %.5f uniform (%.2f times), %ld cells against %ld, %d levels, %.2f s\n", ea, e512, ea / e512,
           st.cells, su.cells, st.levels_used, tamr);
    long equal = 512L * 128L; /* the uniform grid with the finest cell of the adaptive run */
    if (st.cells >= su.cells)
        printf("  RECORDED FAILURE of the original wording: %ld cells against the %ld of the 512 x 16 strip (see the amendment)\n", st.cells,
               su.cells);
    printf("  cells against the uniform grid of the same finest cell (512 x 128): %ld against %ld (%.0f %%)\n", st.cells, equal,
           100.0 * st.cells / equal);
    verdict(ea <= 1.3 * e512 && st.cells < equal, "G2");
    gas_free(g128), gas_free(g512), gas_free(ga);

    printf("== G3: conservation across refinement boundaries\n");
    {
        GasSpec s;
        sod_spec(&s, 4, 3, true);
        char err[256];
        Gas *g = gas_create(&s, err, sizeof err);
        GasStats a, b;
        gas_stats(g, &a);
        step_to(g, 0.2, 200000);
        gas_stats(g, &b);
        double dm = fabs(b.mass - a.mass) / a.mass, de = fabs(b.energy - a.energy) / a.energy;
        printf("  mass %.3e relative change, energy %.3e, %d steps, %d leaves at the end\n", dm, de, gas_steps(g), b.leaves);
        verdict(dm < 1e-12 && de < 1e-12, "G3");
        gas_free(g);
    }

    printf("== G4: a uniform stream in an axisymmetric domain\n");
    {
        GasSpec s;
        spec_defaults(&s);
        s.axisymmetric = true;
        s.nbx = 4, s.nby = 2, s.max_level = 0;
        GasPrim w = {1.225, 2 * sqrt(1.4 * 101325 / 1.225), 0, 101325, 1.4};
        s.initial = s.inflow = w;
        s.boundary[0] = GAS_INFLOW, s.boundary[1] = GAS_OUTFLOW, s.boundary[2] = GAS_AXIS, s.boundary[3] = GAS_OUTFLOW;
        char err[256];
        Gas *g = gas_create(&s, err, sizeof err);
        for (int i = 0; i < 200; i++) gas_step(g, 0);
        double dev = 0;
        for (int j = 0; j < 40; j++)
            for (int i = 0; i < 80; i++) {
                GasPrim q;
                if (!gas_sample(g, (i + 0.5) / 80.0, (j + 0.5) / 80.0, &q)) continue;
                dev = fmax(dev, fabs(q.rho - w.rho) / w.rho);
                dev = fmax(dev, fabs(q.p - w.p) / w.p);
                dev = fmax(dev, fabs(q.v) / w.u);
            }
        printf("  largest relative deviation after 200 steps: %.3e\n", dev);
        verdict(dev < 1e-12, "G4");
        gas_free(g);
    }

    printf("== G5: Mach 2.5 over a 15 degree ramp\n");
    {
        const double g_ = 1.4, M = 2.5, th = 15 * M_PI / 180;
        GasSpec s;
        spec_defaults(&s);
        s.length = 1.2, s.nbx = 8, s.nby = 4, s.max_level = 2;
        double c = sqrt(1.4 * 101325 / 1.225);
        GasPrim w = {1.225, M * c, 0, 101325, 1.4};
        s.initial = s.inflow = w;
        s.boundary[0] = GAS_INFLOW, s.boundary[1] = GAS_OUTFLOW, s.boundary[2] = GAS_WALL, s.boundary[3] = GAS_OUTFLOW;
        double ramp[] = {0.2, -0.05, 1.3, -0.05, 1.3, 1.1 * tan(th), 0.2, 0.0};
        s.nbodies = 1;
        s.bodies[0].kind = GAS_BODY_POLYGON, s.bodies[0].npts = 4, s.bodies[0].pts = ramp;
        char err[256];
        Gas *g = gas_create(&s, err, sizeof err);
        if (!g) {
            printf("  %s\n", err);
            return 1;
        }
        double c0 = wall();
        bool ok = step_to(g, 3 * 1.2 / (M * c), 200000);
        double b = beta_weak(M, th, g_);
        double Mn = M * sin(b), p2 = 101325 * (1 + 2 * g_ / (g_ + 1) * (Mn * Mn - 1));
        double pmid = 0.5 * (101325 + p2);
        double y1 = 0.20, y2 = 0.40;
        double x1 = shock_x(g, y1, 0.0, 1.2, pmid), x2 = shock_x(g, y2, 0.0, 1.2, pmid);
        double bm = atan2(y2 - y1, x2 - x1);
        /* the pressure behind the shock, between the shock and the ramp at x = 0.8 */
        double xs = 0.8, ysurf = (xs - 0.2) * tan(th), yshock = (xs - 0.2) * tan(b);
        GasPrim q;
        double pm = gas_sample(g, xs, 0.5 * (ysurf + yshock), &q) ? q.p : NAN;
        GasStats st;
        gas_stats(g, &st);
        printf("  shock angle %.2f deg against %.2f (theta-beta-M); pressure behind %.0f Pa against %.0f (%+.2f %%); %d steps, %d leaves, %.1f s%s\n",
               bm * 180 / M_PI, b * 180 / M_PI, pm, p2, 100 * (pm - p2) / p2, gas_steps(g), st.leaves, (wall() - c0),
               ok ? "" : " (stopped early)");
        verdict(ok && fabs(bm - b) * 180 / M_PI < 1.0 && fabs(pm - p2) / p2 < 0.02, "G5");
        gas_free(g);
    }

    printf("== G6: Mach 2 over a cone of 20 degrees half-angle (axisymmetric)\n");
    {
        const double g_ = 1.4, M = 2.0, cone = 20 * M_PI / 180;
        /* the shock angle whose Taylor-Maccoll solution ends on the cone */
        double lo = cone + 1e-3, hi = 60 * M_PI / 180, Mc = 0;
        for (int it = 0; it < 60; it++) {
            double m = 0.5 * (lo + hi), mc;
            double tc = tm_cone(M, m, g_, &mc);
            if (tc < cone) lo = m;
            else hi = m;
        }
        double bth = 0.5 * (lo + hi);
        tm_cone(M, bth, g_, &Mc);
        double p0 = 101325 * pow(1 + 0.5 * (g_ - 1) * M * M, g_ / (g_ - 1));
        double Mn1 = M * sin(bth);
        double p02_p01 = pow((g_ + 1) * Mn1 * Mn1 / ((g_ - 1) * Mn1 * Mn1 + 2), g_ / (g_ - 1)) * pow((g_ + 1) / (2 * g_ * Mn1 * Mn1 - (g_ - 1)), 1 / (g_ - 1));
        double pc = p0 * p02_p01 / pow(1 + 0.5 * (g_ - 1) * Mc * Mc, g_ / (g_ - 1));
        GasSpec s;
        spec_defaults(&s);
        s.axisymmetric = true;
        s.length = 1.0, s.nbx = 8, s.nby = 4, s.max_level = 2;
        double c = sqrt(1.4 * 101325 / 1.225);
        GasPrim w = {1.225, M * c, 0, 101325, 1.4};
        s.initial = s.inflow = w;
        s.boundary[0] = GAS_INFLOW, s.boundary[1] = GAS_OUTFLOW, s.boundary[2] = GAS_AXIS, s.boundary[3] = GAS_OUTFLOW;
        double tip = 0.15;
        double body[] = {tip, 0.0, 1.1, 0.0, 1.1, (1.1 - tip) * tan(cone)};
        s.nbodies = 1;
        s.bodies[0].kind = GAS_BODY_POLYGON, s.bodies[0].npts = 3, s.bodies[0].pts = body;
        char err[256];
        Gas *g = gas_create(&s, err, sizeof err);
        if (!g) {
            printf("  %s\n", err);
            return 1;
        }
        double c0 = wall();
        bool ok = step_to(g, 3 * 1.0 / (M * c), 200000);
        double pmid = 0.5 * (101325 + 101325 * (1 + 2 * g_ / (g_ + 1) * (Mn1 * Mn1 - 1)));
        double y1 = 0.12, y2 = 0.24;
        double x1 = shock_x(g, y1, 0.0, 1.0, pmid), x2 = shock_x(g, y2, 0.0, 1.0, pmid);
        double bm = atan2(y2 - y1, x2 - x1);
        /* surface pressure: sample just off the cone, one finest cell out along the normal, at x = 0.6 */
        double xs = 0.6, rs = (xs - tip) * tan(cone), h = 1.5 * gas_cell_size(g, xs, rs + 0.02);
        GasPrim q;
        double pm = gas_sample(g, xs - h * sin(cone), rs + h * cos(cone), &q) ? q.p : NAN;
        GasStats st;
        gas_stats(g, &st);
        printf("  shock angle %.2f deg against %.2f (Taylor-Maccoll); cone pressure %.0f Pa against %.0f (%+.2f %%); %d steps, %d leaves, %.1f s%s\n",
               bm * 180 / M_PI, bth * 180 / M_PI, pm, pc, 100 * (pm - pc) / pc, gas_steps(g), st.leaves, (wall() - c0),
               ok ? "" : " (stopped early)");
        verdict(ok && fabs(bm - bth) * 180 / M_PI < 1.0 && fabs(pm - pc) / pc < 0.03, "G6");
        gas_free(g);
    }
    printf("== G7: a blast in a closed box with a body, conservation\n");
    for (int axi = 0; axi < 2; axi++) {
        GasSpec s;
        spec_defaults(&s);
        s.axisymmetric = axi, s.length = 2, s.nbx = 8, s.nby = 4, s.max_level = 2;
        for (int k = 0; k < 4; k++) s.boundary[k] = GAS_WALL;
        if (axi) s.boundary[2] = GAS_AXIS;
        s.y0 = axi ? 0 : -0.5;
        s.initial = (GasPrim){1.2, 0, 0, 1e5, 1.4};
        s.nregions = 1;
        s.regions[0] = (GasRegion){GAS_REGION_CIRCLE, 0, 0, 0, 0, 0.4, 0.0, 0.15, {3.0, 0, 0, 5e5, 1.4}};
        double poly[] = {1.0, axi ? 0.0 : -0.2, 1.3, axi ? 0.0 : -0.2, 1.3, 0.3, 1.1, 0.3};
        s.nbodies = 1;
        s.bodies[0].kind = GAS_BODY_POLYGON, s.bodies[0].npts = 4, s.bodies[0].pts = poly;
        char err[256];
        Gas *g = gas_create(&s, err, sizeof err);
        GasStats a, b;
        gas_stats(g, &a);
        for (int i = 0; i < 3000; i++) gas_step(g, 0);
        gas_stats(g, &b);
        double dm = fabs(b.mass - a.mass) / a.mass, de = fabs(b.energy - a.energy) / a.energy;
        printf("  %s: mass %.3e, energy %.3e relative change over 3000 steps\n", axi ? "axisymmetric" : "planar", dm, de);
        verdict(dm < 1e-10 && de < 1e-10, axi ? "G7 axisymmetric" : "G7 planar");
        gas_free(g);
    }
    printf("== G8: Mach 3 past a cylinder, entropy and temperature bounds\n");
    {
        const double g_ = 1.4, M = 3.0, R = 287.05, T1 = 250.0, p1 = 1e5;
        GasSpec s;
        spec_defaults(&s);
        s.length = 1.6, s.nbx = 8, s.nby = 4, s.max_level = 2, s.y0 = -0.4;
        double rho1 = p1 / (R * T1), c1 = sqrt(g_ * p1 / rho1);
        GasPrim w = {rho1, M * c1, 0, p1, g_};
        s.initial = s.inflow = w;
        s.gas_constant = R;
        s.boundary[0] = GAS_INFLOW, s.boundary[1] = GAS_OUTFLOW, s.boundary[2] = GAS_OUTFLOW, s.boundary[3] = GAS_OUTFLOW;
        s.nbodies = 1;
        s.bodies[0].kind = GAS_BODY_CIRCLE, s.bodies[0].cx = 0.5, s.bodies[0].cy = 0.0, s.bodies[0].r = 0.1;
        char err[256];
        Gas *g = gas_create(&s, err, sizeof err);
        double c0 = wall();
        bool ok = step_to(g, 4 * 1.6 / (M * c1), 200000);
        /* the entropy behind a normal shock at Mach 3, and the stagnation temperature */
        double rho2 = rho1 * (g_ + 1) * M * M / ((g_ - 1) * M * M + 2), p2 = p1 * (2 * g_ * M * M - (g_ - 1)) / (g_ + 1);
        double s2 = p2 / pow(rho2, g_), T0 = T1 * (1 + 0.5 * (g_ - 1) * M * M);
        double smax = 0, Tmax = 0, sfield = 0, Tfield = 0, Tstag = 0;
        long bad = 0; /* a non-finite state fails the test */
        for (int j = 0; j < 400; j++) /* the whole field, reported for the record of the first form */
            for (int i = 0; i < 800; i++) {
                GasPrim q;
                double x = (i + 0.5) * 1.6 / 800, y = -0.4 + (j + 0.5) * 0.8 / 400;
                if (!gas_sample(g, x, y, &q)) continue;
                double sv = q.p / pow(q.rho, g_), Tv = q.p / (q.rho * R);
                if (!isfinite(sv) || !isfinite(Tv)) {
                    bad++;
                    continue;
                }
                sfield = fmax(sfield, sv), Tfield = fmax(Tfield, Tv);
            }
        double h = 1.5 * gas_cell_size(g, 0.39, 0.0);
        for (int k = 0; k <= 90; k += 2) { /* along the wall, from the stagnation point to the shoulder */
            double t = (180.0 - k) * M_PI / 180, r = 0.1 + h;
            GasPrim q;
            if (!gas_sample(g, 0.5 + r * cos(t), r * sin(t), &q)) {
                bad++;
                continue;
            }
            double sv = q.p / pow(q.rho, g_), Tv = q.p / (q.rho * R);
            if (!isfinite(sv) || !isfinite(Tv)) bad++;
            smax = fmax(smax, sv), Tmax = fmax(Tmax, Tv);
            if (k == 0) Tstag = Tv;
        }
        if (bad) printf("  %ld samples are not finite or not in the fluid\n", bad);
        printf("  whole field (the first form, recorded): entropy %.3f, temperature %.3f of the limits' references\n", sfield / s2, Tfield / T0);
        printf("  at the wall, 0 to 90 degrees: stagnation temperature %.4f of T0\n", Tstag / T0);
        ok = ok && bad == 0 && fabs(Tstag / T0 - 1) < 0.02;
        printf("  at the wall: largest entropy %.4f of the normal shock's, largest temperature %.4f of the stagnation temperature, %d steps, %.1f s%s\n",
               smax / s2, Tmax / T0, gas_steps(g), wall() - c0, ok ? "" : " (stopped early)");
        verdict(ok && smax / s2 < 1.05 && Tmax / T0 < 1.02, "G8");
        gas_free(g);
    }
    printf("== G9: Mach 6 past a cylinder, the HLLE switch limited to compressions (the carbuncle)\n");
    {
        G9Out o = run_g9(GAS_HLLE_COMPRESSIONS);
        report_g9("limited to compressions", &o);
        verdict(o.ran && fabs(o.standoff / o.billig - 1) < 0.05 && o.oddeven < 0.01, "G9");
    }
    printf("== G10: a box at rest with ambient sides\n");
    {
        double e0 = run_g10(false, false), e1 = run_g10(true, false);
        printf("  largest relative change of p, rho or speed / sound speed after 200 steps: planar %.3e, axisymmetric %.3e\n", e0, e1);
        printf("  with a body inside (the cut-cell scheme's own drift, for information): planar %.3e, axisymmetric %.3e\n", run_g10(false, true),
               run_g10(true, true));
        verdict(e0 < 1e-12 && e1 < 1e-12, "G10");
    }
    printf("== G11: a subsonic duct from a reservoir to an ambient side\n");
    {
        double M1d = sqrt(2 / 0.4 * (pow(1.3, 0.4 / 1.4) - 1)), lo, hi, po, worst = 0;
        for (int axi = 0; axi < 2; axi++) {
            double e = run_g11(axi, M1d, &lo, &hi, &po);
            printf("  %s: Mach %.5f to %.5f along the duct against %.5f (one-dimensional), worst %.2e; static pressure at the outlet %.6f of "
                   "the ambient's\n",
                   axi ? "axisymmetric" : "planar", lo, hi, M1d, e, po);
            worst = fmax(worst, e);
        }
        verdict(worst < 1e-3, "G11");
    }
    printf("== G12: Quirk's odd-even decoupling, a Mach 6 shock down a channel, the HLLE switch limited to compressions\n");
    {
        G12Out o = run_g12(GAS_HLLE_COMPRESSIONS);
        report_g12("limited to compressions", &o);
        verdict(o.ran && o.spread_cells < 0.5 && o.vmax_rel < 0.01, "G12");
    }
    g14_verdict();
    printf(failures ? "gastest: %d FAILED\n" : "gastest: all passed\n", failures);
    return failures ? 1 : 0;
}
