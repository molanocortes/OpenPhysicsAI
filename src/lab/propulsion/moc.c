/* moc.c - the method of characteristics and the nozzle contours built on it (see moc.h). */
#include "moc.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void seterr(char *err, size_t n, const char *msg)
{
    if (err && n) snprintf(err, n, "%s", msg);
}

/* ---- isentropic relations ---- */

double moc_area_ratio(double M, double g)
{
    double t = 1.0 + 0.5 * (g - 1.0) * M * M;
    return pow(2.0 / (g + 1.0) * t, 0.5 * (g + 1.0) / (g - 1.0)) / M;
}

double moc_mach_from_area(double eps, double g, bool supersonic)
{
    if (eps <= 1.0) return 1.0;
    double lo = supersonic ? 1.0 : 0.0, hi = supersonic ? 2.0 : 1.0;
    if (supersonic)
        while (moc_area_ratio(hi, g) < eps) hi *= 2.0;
    double M = supersonic ? 0.5 * (lo + hi) : 0.5 / eps;
    for (int i = 0; i < 300; i++) {
        double t = 1.0 + 0.5 * (g - 1.0) * M * M;
        double f = log(moc_area_ratio(M, g)) - log(eps);
        if (supersonic) {
            if (f > 0.0) hi = M; else lo = M;
        } else {
            if (f > 0.0) lo = M; else hi = M;
        }
        double df = (M * M - 1.0) / (M * t), Mn = M - f / df;
        if (!(Mn > lo && Mn < hi)) Mn = 0.5 * (lo + hi);
        if (fabs(Mn - M) <= 1e-16 * M) {
            M = Mn;
            break;
        }
        M = Mn;
    }
    return M;
}

double moc_nu(double M, double g)
{
    if (M <= 1.0) return 0.0;
    double a = sqrt((g + 1.0) / (g - 1.0)), b = sqrt(M * M - 1.0);
    return a * atan(b / a) - atan(b);
}

double moc_mach_from_nu(double nu, double g)
{
    if (nu <= 0.0) return 1.0;
    double numax = 0.5 * M_PI * (sqrt((g + 1.0) / (g - 1.0)) - 1.0);
    if (nu >= numax) return INFINITY;
    double lo = 1.0, hi = 2.0;
    while (moc_nu(hi, g) < nu) hi *= 2.0;
    /* near M = 1, nu = (2 / (3 (g + 1))) s^3 with s^2 = M^2 - 1 */
    double s = cbrt(1.5 * (g + 1.0) * nu), M = sqrt(1.0 + s * s);
    if (!(M > lo && M < hi)) M = 0.5 * (lo + hi);
    for (int i = 0; i < 300; i++) {
        double f = moc_nu(M, g) - nu;
        if (f > 0.0) hi = M; else lo = M;
        double df = sqrt(M * M - 1.0) / (M * (1.0 + 0.5 * (g - 1.0) * M * M));
        double Mn = df > 0.0 ? M - f / df : 0.5 * (lo + hi);
        if (!(Mn > lo && Mn < hi)) Mn = 0.5 * (lo + hi);
        if (fabs(Mn - M) <= 1e-16 * M) {
            M = Mn;
            break;
        }
        M = Mn;
    }
    return M;
}

double moc_p_p0(double M, double g) { return pow(1.0 + 0.5 * (g - 1.0) * M * M, -g / (g - 1.0)); }
double moc_t_t0(double M, double g) { return 1.0 / (1.0 + 0.5 * (g - 1.0) * M * M); }
double moc_rho_rho0(double M, double g) { return pow(1.0 + 0.5 * (g - 1.0) * M * M, -1.0 / (g - 1.0)); }

double moc_cf_ideal(double g, double pe_p0, double pa_p0, double eps)
{
    double a = 2.0 * g * g / (g - 1.0) * pow(2.0 / (g + 1.0), (g + 1.0) / (g - 1.0));
    return sqrt(a * (1.0 - pow(pe_p0, (g - 1.0) / g))) + (pe_p0 - pa_p0) * eps;
}

double moc_mach_from_pr(double p0_pe, double g)
{
    return sqrt(2.0 / (g - 1.0) * (pow(p0_pe, (g - 1.0) / g) - 1.0));
}

void moc_contour_free(MocContour *c)
{
    free(c->x);
    free(c->y);
    c->x = c->y = NULL;
    c->n = 0;
}

/* ---- unit processes ---- */

static void set_from_nu(MocPoint *p, double g)
{
    p->M = moc_mach_from_nu(p->nu, g);
    p->mu = asin(1.0 / p->M);
}

static void set_from_M(MocPoint *p, double g)
{
    p->nu = moc_nu(p->M, g);
    p->mu = asin(1.0 / p->M);
}

/* the source coefficient of the compatibility relations, evaluated at a (mean) state: for C- (sign -1) d(th + nu) =
 * +Q dx, for C+ (sign +1) d(th - nu) = -Q dx */
static double coef(double y, double th, double mu, int sign)
{
    if (y <= 0.0) return 0.0;
    return sin(th) * sin(mu) / (y * cos(th + sign * mu));
}

/* the new point on the C- through p1 and the C+ through p2 */
static void interior(const MocPoint *p1, const MocPoint *p2, MocPoint *p3, double g, double delta)
{
    double Km0 = p1->th + p1->nu, Kp0 = p2->th - p2->nu;
    double am = p1->th - p1->mu, ap = p2->th + p2->mu;
    MocPoint q = *p1;
    for (int it = 0; it < 30; it++) {
        double lm = tan(am), lp = tan(ap);
        double x3 = (p2->y - p1->y + lm * p1->x - lp * p2->x) / (lm - lp);
        double y3 = p1->y + lm * (x3 - p1->x);
        double Qm, Qp;
        if (it == 0) {
            Qm = coef(p1->y, p1->th, p1->mu, -1);
            Qp = coef(p2->y, p2->th, p2->mu, +1);
        } else {
            Qm = coef(0.5 * (p1->y + y3), 0.5 * (p1->th + q.th), 0.5 * (p1->mu + q.mu), -1);
            Qp = coef(0.5 * (p2->y + y3), 0.5 * (p2->th + q.th), 0.5 * (p2->mu + q.mu), +1);
        }
        double Km = Km0 + delta * Qm * (x3 - p1->x), Kp = Kp0 - delta * Qp * (x3 - p2->x);
        double dx = fabs(x3 - q.x), dth = fabs(0.5 * (Km + Kp) - q.th);
        q.x = x3;
        q.y = y3;
        q.th = 0.5 * (Km + Kp);
        q.nu = 0.5 * (Km - Kp);
        set_from_nu(&q, g);
        am = 0.5 * (p1->th - p1->mu + q.th - q.mu);
        ap = 0.5 * (p2->th + p2->mu + q.th + q.mu);
        if (it > 0 && dx < 1e-14 * (1.0 + fabs(x3)) && dth < 1e-14) break;
    }
    *p3 = q;
}

/* the new point on the axis reached by the C- through p1 */
static void axis_point(const MocPoint *p1, MocPoint *p3, double g, double delta)
{
    double Km0 = p1->th + p1->nu, am = p1->th - p1->mu;
    MocPoint q = *p1;
    q.y = 0.0;
    q.th = 0.0;
    for (int it = 0; it < 30; it++) {
        double x3 = p1->x - p1->y / tan(am);
        double Qm = it == 0 ? coef(p1->y, p1->th, p1->mu, -1)
                            : coef(0.5 * p1->y, 0.5 * p1->th, 0.5 * (p1->mu + q.mu), -1);
        double nu = Km0 + delta * Qm * (x3 - p1->x);
        double d = fabs(nu - q.nu) + fabs(x3 - q.x);
        q.x = x3;
        q.nu = nu;
        set_from_nu(&q, g);
        am = 0.5 * (p1->th - p1->mu - q.mu);
        if (it > 0 && d < 1e-14) break;
    }
    *p3 = q;
}

void moc_interior(const MocPoint *p1, const MocPoint *p2, MocPoint *p3, double g, double delta)
{
    interior(p1, p2, p3, g, delta);
}

void moc_free_below(const MocPoint *p1, const MocPoint *b, double nu_b, MocPoint *p3, double g, double delta)
{
    double Km0 = p1->th + p1->nu;
    MocPoint q = *b;
    q.nu = nu_b;
    set_from_nu(&q, g);
    double am = p1->th - p1->mu, as = b->th;
    for (int it = 0; it < 30; it++) {
        double lm = tan(am), ls = tan(as);
        double x3 = (b->y - p1->y + lm * p1->x - ls * b->x) / (lm - ls);
        double y3 = p1->y + lm * (x3 - p1->x);
        double Qm = it == 0 ? coef(p1->y, p1->th, p1->mu, -1)
                            : coef(0.5 * (p1->y + y3), 0.5 * (p1->th + q.th), 0.5 * (p1->mu + q.mu), -1);
        double th3 = Km0 + delta * Qm * (x3 - p1->x) - nu_b;
        double d = fabs(x3 - q.x) + fabs(th3 - q.th);
        q.x = x3;
        q.y = y3;
        q.th = th3;
        am = 0.5 * (p1->th - p1->mu + q.th - q.mu);
        as = 0.5 * (b->th + q.th);
        if (it > 0 && d < 1e-14) break;
    }
    *p3 = q;
}

/* a wall: polyline with the wall angle at each vertex, y and angle linear in between */
typedef struct Wall {
    int n;
    const double *x, *y, *th;
} Wall;

static void wall_at(const Wall *w, double x, double *y, double *th, int *hint)
{
    int k = *hint;
    if (k < 0) k = 0;
    if (k > w->n - 2) k = w->n - 2;
    while (k > 0 && x < w->x[k]) k--;
    while (k < w->n - 2 && x > w->x[k + 1]) k++;
    *hint = k;
    double t = (x - w->x[k]) / (w->x[k + 1] - w->x[k]);
    *y = w->y[k] + t * (w->y[k + 1] - w->y[k]);
    *th = w->th[k] + t * (w->th[k + 1] - w->th[k]);
}

/* where the line y = y0 + s (x - x0) crosses the wall downstream of x0 (false past the wall's end) */
static bool wall_cross(const Wall *w, double x0, double y0, double s, double *xc, int *hint)
{
    int k = *hint > 0 ? *hint : 0;
    while (k > 0 && w->x[k] > x0) k--;
    for (; k < w->n - 1; k++) {
        double xa = w->x[k], xb = w->x[k + 1];
        double fa = w->y[k] - (y0 + s * (xa - x0)), fb = w->y[k + 1] - (y0 + s * (xb - x0));
        if (xb < x0) continue;
        if ((fa >= 0.0 && fb <= 0.0) || (fa <= 0.0 && fb >= 0.0)) {
            double t = fa / (fa - fb);
            double x = xa + t * (xb - xa);
            if (x >= x0 - 1e-12) {
                *xc = x;
                *hint = k;
                return true;
            }
        }
    }
    return false;
}

/* the new point on a wall above the flow, reached by the C+ through p2 */
static bool wall_point(const Wall *w, const MocPoint *p2, MocPoint *p3, double g, double delta, int *hint)
{
    double Kp0 = p2->th - p2->nu, ap = p2->th + p2->mu;
    MocPoint q = *p2;
    for (int it = 0; it < 30; it++) {
        double x3;
        if (!wall_cross(w, p2->x, p2->y, tan(ap), &x3, hint)) return false;
        double y3, th3;
        wall_at(w, x3, &y3, &th3, hint);
        double Qp = it == 0 ? coef(p2->y, p2->th, p2->mu, +1)
                            : coef(0.5 * (p2->y + y3), 0.5 * (p2->th + th3), 0.5 * (p2->mu + q.mu), +1);
        double Kp = Kp0 - delta * Qp * (x3 - p2->x);
        double d = fabs(x3 - q.x) + fabs(th3 - Kp - q.nu);
        q.x = x3;
        q.y = y3;
        q.th = th3;
        q.nu = th3 - Kp;
        if (q.nu < 0.0) q.nu = 0.0;
        set_from_nu(&q, g);
        ap = 0.5 * (p2->th + p2->mu + q.th + q.mu);
        if (it > 0 && d < 1e-14) break;
    }
    *p3 = q;
    return true;
}

/* gas state of a point with p0 = rho0 = 1 (so a0 = sqrt(g)) */
static void state(const MocPoint *p, double g, double *rho, double *u, double *v, double *pr)
{
    double t = 1.0 + 0.5 * (g - 1.0) * p->M * p->M;
    double a = sqrt(g / t), V = p->M * a;
    *rho = pow(t, -1.0 / (g - 1.0));
    *pr = pow(t, -g / (g - 1.0));
    *u = V * cos(p->th);
    *v = V * sin(p->th);
}

/* mass flow across a polyline (axisymmetric: 2 pi y rho (u dy - v dx); planar: rho (u dy - v dx)) */
static double mass_flux(const MocPoint *pts, int n, double g, double delta)
{
    double m = 0.0;
    for (int k = 0; k + 1 < n; k++) {
        double ra, ua, va, pa, rb, ub, vb, pb;
        state(&pts[k], g, &ra, &ua, &va, &pa);
        state(&pts[k + 1], g, &rb, &ub, &vb, &pb);
        double wa = delta > 0.0 ? 2.0 * M_PI * pts[k].y : 1.0, wb = delta > 0.0 ? 2.0 * M_PI * pts[k + 1].y : 1.0;
        double dy = pts[k + 1].y - pts[k].y, dx = pts[k + 1].x - pts[k].x;
        m += 0.5 * (wa * ra * ua + wb * rb * ub) * dy - 0.5 * (wa * ra * va + wb * rb * vb) * dx;
    }
    return m;
}

/* ---- the planar minimum-length nozzle ---- */

bool moc_mln_planar(double Me, double g, int N, MocContour *wall, double *exit_height, char *err, size_t errlen)
{
    if (N < 2 || !(Me > 1.0)) {
        seterr(err, errlen, "need Me > 1 and at least 2 characteristics");
        return false;
    }
    double thmax = 0.5 * moc_nu(Me, g);
    MocPoint *grid = calloc((size_t)(N + 1) * (N + 1), sizeof *grid);
    MocPoint *wpts = calloc((size_t)N + 1, sizeof *wpts);
    if (!grid || !wpts) {
        free(grid);
        free(wpts);
        seterr(err, errlen, "out of memory");
        return false;
    }
#define G(i, j) grid[(size_t)(i) * (N + 1) + (j)]
    /* fan from the corner (0, 1): C-_i carries theta_i = nu_i = thmax i / N */
    for (int i = 1; i <= N; i++) {
        MocPoint corner = {0.0, 1.0, thmax * i / N, thmax * i / N, 0, 0};
        set_from_nu(&corner, g);
        for (int j = 1; j <= i; j++) {
            const MocPoint *prev_m = j == 1 ? &corner : &G(i, j - 1); /* along C-_i */
            if (j < i) {
                /* on C+_j, the previous point is (i-1, j) */
                interior(prev_m, &G(i - 1, j), &G(i, j), g, 0.0);
            } else {
                axis_point(prev_m, &G(i, i), g, 0.0);
            }
        }
    }
    /* wall: from the corner with angle thmax, each C+_j ends on it with the state of (N, j) */
    wpts[0] = (MocPoint){0.0, 1.0, thmax, thmax, 0, 0};
    set_from_nu(&wpts[0], g);
    for (int j = 1; j <= N; j++) {
        const MocPoint *p = &G(N, j);
        double slope_w = tan(0.5 * (wpts[j - 1].th + p->th)), slope_c = tan(p->th + p->mu);
        double x = (wpts[j - 1].y - p->y + slope_c * p->x - slope_w * wpts[j - 1].x) / (slope_c - slope_w);
        wpts[j] = *p;
        wpts[j].x = x;
        wpts[j].y = wpts[j - 1].y + slope_w * (x - wpts[j - 1].x);
    }
#undef G
    wall->n = N + 1;
    wall->x = malloc(sizeof(double) * (size_t)(N + 1));
    wall->y = malloc(sizeof(double) * (size_t)(N + 1));
    for (int j = 0; j <= N; j++) {
        wall->x[j] = wpts[j].x;
        wall->y[j] = wpts[j].y;
    }
    *exit_height = wpts[N].y;
    free(grid);
    free(wpts);
    return true;
}

/* ---- the spherical source flow, an exact axisymmetric check ---- */

/* exact source flow: radial from the origin, A/A* = (r/r*)^2 with r* = 1 */
static void source_exact(double x, double y, double g, MocPoint *p)
{
    double r = sqrt(x * x + y * y);
    p->x = x;
    p->y = y;
    p->th = atan2(y, x);
    p->M = moc_mach_from_area(r * r, g, true);
    set_from_M(p, g);
}

double moc_source_flow_check(double g, int n, int fronts)
{
    /* initial line: an arc of radius 2 about the origin from the axis to 10 degrees, all at the same Mach number;
     * march fronts (axis points below, no wall: the top point of each front is dropped, so the net shrinks) */
    MocPoint *front = calloc((size_t)n + 1, sizeof *front), *next = calloc((size_t)n + 1, sizeof *next);
    double worst = 0.0, r0 = 2.0, phimax = 10.0 * M_PI / 180.0;
    for (int k = 0; k <= n; k++) {
        double phi = phimax * k / n;
        source_exact(r0 * cos(phi), r0 * sin(phi), g, &front[k]);
        front[k].th = phi;
    }
    int m = n + 1;
    for (int f = 0; f < fronts && m > 2; f++) {
        /* inner front */
        for (int k = 0; k + 1 < m; k++) interior(&front[k + 1], &front[k], &next[k], g, 1.0);
        int mi = m - 1;
        /* full front: axis point plus interior points (no wall: the domain of dependence shrinks by one) */
        axis_point(&next[0], &front[0], g, 1.0);
        for (int k = 1; k < mi; k++) interior(&next[k], &next[k - 1], &front[k], g, 1.0);
        m = mi;
        for (int k = 0; k < m; k++) {
            MocPoint ex;
            source_exact(front[k].x, front[k].y, g, &ex);
            double e = fabs(front[k].M - ex.M) / ex.M;
            if (e > worst) worst = e;
        }
        for (int k = 0; k < mi; k++) {
            MocPoint ex;
            source_exact(next[k].x, next[k].y, g, &ex);
            double e = fabs(next[k].M - ex.M) / ex.M;
            if (e > worst) worst = e;
        }
    }
    free(front);
    free(next);
    return worst;
}

/* ---- Sauer's transonic solution and the bell ---- */

typedef struct Sauer {
    double g, rc, alpha, eps; /* eps: the geometric throat in saddle-point coordinates */
} Sauer;

static void sauer_init(Sauer *s, double g, double rc)
{
    const double delta = 1.0;
    s->g = g;
    s->rc = rc;
    s->alpha = sqrt((1.0 + delta) / ((g + 1.0) * rc));
    s->eps = -(g + 1.0) * s->alpha / (2.0 * (3.0 + delta));
}

/* the state at (xs, y), xs measured from the saddle point */
static void sauer_state(const Sauer *s, double xs, double y, MocPoint *p)
{
    const double delta = 1.0;
    double g = s->g, a = s->alpha;
    double up = a * xs + (g + 1.0) * a * a * y * y / (2.0 * (1.0 + delta));
    double vp = (g + 1.0) * a * a * xs * y / (1.0 + delta) +
                (g + 1.0) * (g + 1.0) * a * a * a * y * y * y / (2.0 * (1.0 + delta) * (3.0 + delta));
    double q2 = (1.0 + up) * (1.0 + up) + vp * vp; /* (V / a*)^2 */
    double M2 = 2.0 / (g + 1.0) * q2 / (1.0 - (g - 1.0) / (g + 1.0) * q2);
    p->th = atan2(vp, 1.0 + up);
    p->M = sqrt(M2);
    set_from_M(p, g);
}

/* the throat arc of radius rc: y and wall angle at x (x from the geometric throat) */
static double arc_y(double rc, double x) { return 1.0 + rc - sqrt(rc * rc - x * x); }
static double arc_th(double rc, double x) { return asin(x / rc); }

/* Sauer's initial line, vertical at axial distance xi from the geometric throat, n + 1 points from axis to wall */
static void sauer_line(const Sauer *s, double xi, int n, MocPoint *line)
{
    double yw = arc_y(s->rc, xi);
    for (int k = 0; k <= n; k++) {
        double y = yw * k / n;
        sauer_state(s, xi + s->eps, y, &line[k]);
        line[k].x = xi;
        line[k].y = y;
    }
    line[0].th = 0.0;
    line[n].th = arc_th(s->rc, xi);
}

/* march the characteristic net from an initial line through a wall; fronts[f] holds full front f (n + 1 points),
 * inner[f] the inner front after it (n points). Stops after maxf fronts or when the wall ends. Returns the number of
 * full fronts computed. */
static int march(const MocPoint *line, int n, const Wall *w, double g, int maxf, double stop_axis_mach, MocPoint *fronts,
                 MocPoint *inner)
{
    memcpy(fronts, line, sizeof(MocPoint) * (size_t)(n + 1));
    int hint = 0, f;
    for (f = 0; f + 1 < maxf; f++) {
        if (stop_axis_mach > 0.0 && fronts[(size_t)f * (n + 1)].M >= stop_axis_mach) break;
        MocPoint *F = fronts + (size_t)f * (n + 1), *Q = inner + (size_t)f * n, *R = fronts + (size_t)(f + 1) * (n + 1);
        for (int k = 0; k < n; k++) interior(&F[k + 1], &F[k], &Q[k], g, 1.0);
        axis_point(&Q[0], &R[0], g, 1.0);
        for (int k = 1; k < n; k++) interior(&Q[k], &Q[k - 1], &R[k], g, 1.0);
        if (!wall_point(w, &Q[n - 1], &R[n], g, 1.0, &hint)) break;
    }
    return f + 1;
}

/* the arc as a wall polyline with exact angles, from x0 to the angle thmax, then a straight cone at thmax to far
 * downstream (m points in all): the kernel's wall beyond the attachment point lies outside the domain of dependence of
 * the characteristic AE and only keeps the march going */
static void arc_wall(double rc, double x0, double thmax, int m, double *x, double *y, double *th)
{
    double t0 = asin(x0 / rc);
    for (int k = 0; k < m - 1; k++) {
        double t = t0 + (thmax - t0) * k / (m - 2);
        x[k] = rc * sin(t);
        y[k] = 1.0 + rc - rc * cos(t);
        th[k] = t;
    }
    x[m - 1] = x[m - 2] + 1000.0;
    y[m - 1] = y[m - 2] + 1000.0 * tan(thmax);
    th[m - 1] = thmax;
}

/* the axis Mach number where the C- from wall point fa lands (full front fa + n) */
static double foot_mach(const MocPoint *fronts, int nf, int n, int fa)
{
    if (fa + n >= nf) return NAN;
    return fronts[(size_t)(fa + n) * (n + 1)].M;
}

bool moc_ideal_bell(const MocBellSpec *sp, MocContour *wall, MocBellReport *rep, char *err, size_t errlen)
{
    double g = sp->g, Me = sp->Me, rc = sp->rc;
    int n = sp->n;
    memset(rep, 0, sizeof *rep);
    if (n < 8 || !(Me > 1.2) || !(rc >= 1.5)) {
        /* Sauer's small-perturbation transonic solution needs a gentle throat: at rc = 1 it puts Mach 2 on the wall
         * of the initial line; Hall's or Kliegel and Levine's expansions would be needed below about 1.5 */
        seterr(err, errlen, "need n >= 8, Me > 1.2 and a downstream throat radius of at least 1.5 throat radii");
        return false;
    }
    Sauer s;
    sauer_init(&s, g, rc);
    /* the arc wall, generously long */
    enum { MARC = 2000 };
    double *ax = malloc(sizeof(double) * MARC), *ay = malloc(sizeof(double) * MARC), *ath = malloc(sizeof(double) * MARC);
    int maxf = 40 * n;
    MocPoint *fronts = malloc(sizeof(MocPoint) * (size_t)maxf * (n + 1));
    MocPoint *inner = malloc(sizeof(MocPoint) * (size_t)maxf * n);
    MocPoint *line = malloc(sizeof(MocPoint) * (size_t)(n + 1));
    if (!ax || !ay || !ath || !fronts || !inner || !line) {
        seterr(err, errlen, "out of memory");
        goto fail;
    }
    /* initial line position: the axis Mach number there is 1 + 0.05 at the start */
    double xi0 = 0.05 / s.alpha - s.eps;
    /* the wall point whose C- lands at Me: march once, then tune the initial line's position so that it is exact */
    int nf, fa = -1;
    double xi = xi0;
    for (int pass = 0; pass < 2 && fa < 0; pass++) {
        arc_wall(rc, xi, 45.0 * M_PI / 180.0, MARC, ax, ay, ath);
        Wall w = {MARC, ax, ay, ath};
        sauer_line(&s, xi, n, line);
        nf = march(line, n, &w, g, maxf, Me * 1.0001, fronts, inner);
        for (int f = 0; f + n < nf; f++)
            if (foot_mach(fronts, nf, n, f) >= Me) {
                fa = f;
                break;
            }
        if (fa < 0) {
            seterr(err, errlen, "the kernel did not reach the design Mach number on the axis (arc too short)");
            goto fail;
        }
    }
    /* bisection on xi: moving the initial line downstream raises the foot Mach number of wall point fa */
    {
        double lo = xi0 - 0.5 * (xi0 + s.eps) , hi = xi0;
        /* make sure lo gives a foot Mach below Me */
        for (int k = 0; k < 45; k++) {
            double mid = 0.5 * (lo + hi);
            arc_wall(rc, mid, 45.0 * M_PI / 180.0, MARC, ax, ay, ath);
            Wall w = {MARC, ax, ay, ath};
            sauer_line(&s, mid, n, line);
            nf = march(line, n, &w, g, fa + n + 2, 0.0, fronts, inner);
            double fm = foot_mach(fronts, nf, n, fa);
            if (!(fm == fm)) {
                seterr(err, errlen, "kernel march failed during tuning");
                goto fail;
            }
            if (fm >= Me) hi = mid; else lo = mid;
            if (hi - lo < 1e-15) break;
        }
        xi = hi;
        arc_wall(rc, xi, 45.0 * M_PI / 180.0, MARC, ax, ay, ath);
        Wall w = {MARC, ax, ay, ath};
        sauer_line(&s, xi, n, line);
        nf = march(line, n, &w, g, fa + n + 2, 0.0, fronts, inner);
    }
    {
        /* AE: from E on the axis (index 0) up to A on the wall (index 2n) */
        int na = 2 * n + 1;
        MocPoint *ae = malloc(sizeof(MocPoint) * (size_t)na);
        for (int k = 0; k < n; k++) {
            /* R_{n-k}(fa + k) and Q_{n-1-k}(fa + k) */
            ae[na - 1 - 2 * k] = fronts[(size_t)(fa + k) * (n + 1) + (n - k)];
            ae[na - 2 - 2 * k] = inner[(size_t)(fa + k) * n + (n - 1 - k)];
        }
        ae[0] = fronts[(size_t)(fa + n) * (n + 1)];
        MocPoint A = ae[na - 1], E = ae[0];
        double mdot_line = mass_flux(line, n + 1, g, 1.0);
        /* AE runs from E up to A: the flux with the flow crossing it from left to right */
        double mdot_ae = mass_flux(ae, na, g, 1.0);
        MocPoint pe = {0, 0, 0, 0, Me, 0};
        set_from_M(&pe, g);
        double re, ue, ve, pre;
        state(&pe, g, &re, &ue, &ve, &pre);
        double yF = sqrt(mdot_line / (M_PI * re * ue));
        /* the turning region: p(i, j), i along AE from E, j along EF from E */
        int m = n;
        MocPoint *P = malloc(sizeof(MocPoint) * (size_t)na * (m + 1));
#define PP(i, j) P[(size_t)(i) * (m + 1) + (j)]
        for (int j = 0; j <= m; j++) {
            MocPoint e = pe;
            e.y = yF * j / m;
            e.x = E.x + e.y / tan(pe.mu);
            e.th = 0.0;
            PP(0, j) = e;
        }
        for (int i = 1; i < na; i++) {
            PP(i, 0) = ae[i];
            for (int j = 1; j <= m; j++) interior(&PP(i - 1, j), &PP(i, j - 1), &PP(i, j), g, 1.0);
        }
        /* wall points by mass balance along each C- (from e_j up through p(1, j), p(2, j), ...) */
        MocPoint *wp = malloc(sizeof(MocPoint) * (size_t)(m + 1));
        MocPoint *col = malloc(sizeof(MocPoint) * (size_t)na);
        for (int j = 0; j <= m; j++) {
            double target = re * ue * M_PI * (yF * yF - PP(0, j).y * PP(0, j).y);
            for (int i = 0; i < na; i++) col[i] = PP(i, j);
            double cum = 0.0;
            int found = 0;
            for (int i = 0; i + 1 < na; i++) {
                double dm = mass_flux(&col[i], 2, g, 1.0);
                if (cum + dm >= target && dm > 0.0) {
                    /* the point where the trapezoidal mass from col[i] to it (its state interpolated) closes the
                     * balance: bisection on the fraction t of the segment */
                    double lo = 0.0, hi = 1.0;
                    MocPoint q = col[i];
                    for (int it = 0; it < 60; it++) {
                        double t = 0.5 * (lo + hi);
                        q = col[i];
                        q.x = col[i].x + t * (col[i + 1].x - col[i].x);
                        q.y = col[i].y + t * (col[i + 1].y - col[i].y);
                        q.th = col[i].th + t * (col[i + 1].th - col[i].th);
                        q.nu = col[i].nu + t * (col[i + 1].nu - col[i].nu);
                        set_from_nu(&q, g);
                        MocPoint seg[2] = {col[i], q};
                        if (cum + mass_flux(seg, 2, g, 1.0) >= target) hi = t; else lo = t;
                    }
                    wp[j] = q;
                    found = 1;
                    break;
                }
                cum += dm;
            }
            if (!found) wp[j] = (j == 0) ? A : col[na - 1];
        }
        wp[0] = A;
        /* the contour: arc from the throat to A, then the turning contour */
        int narc = 200;
        int ntot = narc + m;
        double *X = malloc(sizeof(double) * (size_t)ntot), *Y = malloc(sizeof(double) * (size_t)ntot);
        for (int k = 0; k < narc; k++) {
            double t = A.th * k / (narc - 1);
            X[k] = rc * sin(t);
            Y[k] = 1.0 + rc - rc * cos(t);
        }
        int c = narc;
        for (int j = 1; j <= m; j++) {
            if (wp[j].x <= X[c - 1]) continue; /* keep x increasing */
            X[c] = wp[j].x;
            Y[c] = wp[j].y;
            c++;
        }
        double xF = X[c - 1], yFw = Y[c - 1];
        rep->mdot_initial = mdot_line;
        rep->mdot_ae = mdot_ae;
        double mstar = pow(2.0 / (g + 1.0), 1.0 / (g - 1.0)) * sqrt(g * 2.0 / (g + 1.0)) * M_PI;
        rep->cd = mdot_line / mstar;
        rep->xA = A.x;
        rep->yA = A.y;
        rep->thA = A.th;
        rep->xE = E.x;
        rep->xF = xF;
        rep->yF = yFw;
        /* truncation */
        if (sp->length_fraction > 0.0 && sp->length_fraction < 1.0) {
            double xc = sp->length_fraction * xF;
            int k = 1;
            while (k < c && X[k] < xc) k++;
            if (k < c) {
                double t = (xc - X[k - 1]) / (X[k] - X[k - 1]);
                Y[k] = Y[k - 1] + t * (Y[k] - Y[k - 1]);
                X[k] = xc;
                c = k + 1;
            }
        }
        rep->length = X[c - 1];
        rep->area_ratio = Y[c - 1] * Y[c - 1];
        wall->n = c;
        wall->x = X;
        wall->y = Y;
#undef PP
        free(P);
        free(wp);
        free(col);
        free(ae);
    }
    free(ax);
    free(ay);
    free(ath);
    free(fronts);
    free(inner);
    free(line);
    return true;
fail:
    free(ax);
    free(ay);
    free(ath);
    free(fronts);
    free(inner);
    free(line);
    return false;
}

void moc_bell_analysis_free(MocBellAnalysis *a)
{
    free(a->wall);
    a->wall = NULL;
}

bool moc_analyze_bell(const MocContour *c, double g, double rc, int n, double pa_p0, MocBellAnalysis *out, char *err,
                      size_t errlen)
{
    memset(out, 0, sizeof *out);
    Sauer s;
    sauer_init(&s, g, rc);
    double xi = 0.05 / s.alpha - s.eps;
    if (c->n < 3 || c->x[0] > xi) {
        seterr(err, errlen, "contour must start at the throat");
        return false;
    }
    /* wall angles at the vertices: centred differences of the polyline */
    double *th = malloc(sizeof(double) * (size_t)c->n);
    for (int k = 0; k < c->n; k++) {
        int a = k > 0 ? k - 1 : 0, b = k < c->n - 1 ? k + 1 : c->n - 1;
        th[k] = atan2(c->y[b] - c->y[a], c->x[b] - c->x[a]);
    }
    /* on the throat arc use the exact angle */
    for (int k = 0; k < c->n; k++)
        if (c->x[k] <= rc * 0.999 && fabs(c->y[k] - arc_y(rc, c->x[k])) < 1e-9) th[k] = arc_th(rc, c->x[k]);
    Wall w = {c->n, c->x, c->y, th};
    MocPoint *line = malloc(sizeof(MocPoint) * (size_t)(n + 1));
    sauer_line(&s, xi, n, line);
    int maxf = 30 * n;
    MocPoint *fronts = malloc(sizeof(MocPoint) * (size_t)maxf * (n + 1));
    MocPoint *inner = malloc(sizeof(MocPoint) * (size_t)maxf * n);
    if (!fronts || !inner) {
        free(th);
        free(line);
        free(fronts);
        free(inner);
        seterr(err, errlen, "out of memory");
        return false;
    }
    int nf = march(line, n, &w, g, maxf, 0.0, fronts, inner);
    /* wall points: the top of each full front */
    out->wall = malloc(sizeof(MocPoint) * (size_t)nf);
    out->nwall = nf;
    for (int f = 0; f < nf; f++) out->wall[f] = fronts[(size_t)f * (n + 1) + n];
    /* the last front fully inside the contour */
    const MocPoint *last = fronts + (size_t)(nf - 1) * (n + 1);
    out->mdot_initial = mass_flux(line, n + 1, g, 1.0);
    out->mdot_exit = mass_flux(last, n + 1, g, 1.0);
    out->exit_mach_min = INFINITY;
    out->exit_mach_max = 0.0;
    for (int k = 0; k <= n; k++) {
        if (last[k].M < out->exit_mach_min) out->exit_mach_min = last[k].M;
        if (last[k].M > out->exit_mach_max) out->exit_mach_max = last[k].M;
        if (fabs(last[k].th) > out->exit_theta_max) out->exit_theta_max = fabs(last[k].th);
    }
    /* thrust: momentum and pressure through the initial line plus the wall pressure integral to the contour's end */
    double I = 0.0;
    for (int k = 0; k < n; k++) {
        double r1, u1, v1, p1, r2, u2, v2, p2;
        state(&line[k], g, &r1, &u1, &v1, &p1);
        state(&line[k + 1], g, &r2, &u2, &v2, &p2);
        double f1 = (p1 + r1 * u1 * u1) * 2.0 * M_PI * line[k].y, f2 = (p2 + r2 * u2 * u2) * 2.0 * M_PI * line[k + 1].y;
        I += 0.5 * (f1 + f2) * (line[k + 1].y - line[k].y);
    }
    /* wall from the initial line's wall point through the computed wall points, then the rest of the contour with the
     * last computed pressure (the contour's end lies within one net spacing of the last wall point) */
    double Wp = 0.0, yprev = line[n].y, pprev = moc_p_p0(line[n].M, g);
    for (int f = 1; f < nf; f++) {
        double pw = moc_p_p0(out->wall[f].M, g), yw = out->wall[f].y;
        Wp += 0.5 * (pprev + pw) * M_PI * (yw * yw - yprev * yprev);
        yprev = yw;
        pprev = pw;
    }
    double yexit = c->y[c->n - 1];
    Wp += pprev * M_PI * (yexit * yexit - yprev * yprev);
    out->cf_vac = (I + Wp) / M_PI;
    out->cf = (I + Wp - pa_p0 * M_PI * yexit * yexit) / M_PI;
    free(th);
    free(line);
    free(fronts);
    free(inner);
    return true;
}

/* ---- Angelino's plug (spike) nozzle ---- */

void moc_spike_free(MocSpikeResult *r)
{
    moc_contour_free(&r->spike);
    free(r->mach);
    r->mach = NULL;
}

bool moc_angelino(const MocSpike *sp, MocSpikeResult *out, char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    double g = sp->g, Me = sp->Me;
    int n = sp->n;
    if (n < 4 || !(Me > 1.0) || !(sp->truncation > 0.0 && sp->truncation <= 1.0)) {
        seterr(err, errlen, "need n >= 4, Me > 1, 0 < truncation <= 1");
        return false;
    }
    double nue = moc_nu(Me, g), eps_e = moc_area_ratio(Me, g);
    double *x = malloc(sizeof(double) * (size_t)(n + 1)), *y = malloc(sizeof(double) * (size_t)(n + 1));
    double *mach = malloc(sizeof(double) * (size_t)(n + 1));
    /* Mach numbers spaced evenly in the Prandtl-Meyer angle */
    for (int k = 0; k <= n; k++) {
        double nu = nue * k / n, M = moc_mach_from_nu(nu, g);
        if (k == 0) M = 1.0;
        double mu = asin(1.0 / M), al = nue - nu + mu, eps = moc_area_ratio(M, g);
        double r;
        if (sp->axisymmetric) {
            double r2 = 1.0 - eps * M * sin(al) / eps_e;
            r = r2 > 0.0 ? sqrt(r2) : 0.0;
            x[k] = (1.0 - r) / tan(al);
        } else {
            double l = M * eps / eps_e; /* lip height 1, throat gap 1 / eps_e */
            r = 1.0 - l * sin(al);
            if (r < 0.0) r = 0.0;
            x[k] = l * cos(al);
        }
        if (k == n) r = 0.0;
        y[k] = r;
        mach[k] = M;
    }
    /* thrust at the design pressure ratio, full length */
    double pe = moc_p_p0(Me, g), ts = 2.0 / (g + 1.0);
    double rs = pow(ts, 1.0 / (g - 1.0)), as = sqrt(g * ts), ps = pow(ts, g / (g - 1.0));
    double At = sp->axisymmetric ? M_PI / eps_e : 1.0 / eps_e; /* the frustum area (axisymmetric) or the gap */
    double tht = -nue;
    double F = (rs * as * as * At + (ps - pe) * At) * cos(tht);
    for (int k = 0; k < n; k++) {
        double pa = moc_p_p0(mach[k], g), pb = moc_p_p0(mach[k + 1], g);
        double dA = sp->axisymmetric ? M_PI * (y[k] * y[k] - y[k + 1] * y[k + 1]) : (y[k] - y[k + 1]);
        F += 0.5 * (pa + pb - 2.0 * pe) * dA;
    }
    out->cf_design = F / At;
    out->lip_x = 0.0;
    out->lip_y = 1.0;
    out->throat_area = sp->axisymmetric ? At / (2.0 * M_PI) : At;
    out->throat_angle = tht;
    out->area_ratio = eps_e;
    out->ideal_length = x[n];
    /* truncation: keep the spike up to truncation x the tip's distance from the lip plane */
    int c = n + 1;
    if (sp->truncation < 1.0) {
        double xc = sp->truncation * x[n];
        int k = 1;
        while (k <= n && x[k] < xc) k++;
        if (k <= n) {
            double t = (xc - x[k - 1]) / (x[k] - x[k - 1]);
            y[k] = y[k - 1] + t * (y[k] - y[k - 1]);
            mach[k] = mach[k - 1] + t * (mach[k] - mach[k - 1]);
            x[k] = xc;
            c = k + 1;
        }
    }
    out->base_y = y[c - 1];
    out->spike.n = c;
    out->spike.x = x;
    out->spike.y = y;
    out->mach = mach;
    return true;
}
