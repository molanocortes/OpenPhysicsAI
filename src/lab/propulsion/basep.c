/* basep.c - the closed-wake base pressure of a truncated planar plug (see basep.h for the model and its sources). */
#include "basep.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "moc.h"

static void seterr(char *err, size_t n, const char *msg)
{
    if (err && n) snprintf(err, n, "%s", msg);
}

/* ---- Korst's free shear layer ---- */

double bp_korst_phi(double C2, double B)
{
    return bp_korst(C2, B, NULL);
}

double bp_korst(double C2, double B, double *J)
{
    /* cumulative integrals of r phi and r phi^2 (r = rho / rho_j) from eta = -8, trapezoids of 5e-4; beyond eta = 8 the
     * profile is the outer stream to round-off, so the limits J = I(eta) - eta are reached there */
    enum { NE = 32000 };
    const double a = -8.0, b = 8.0, h = (b - a) / NE;
    double *I1 = malloc(sizeof(double) * (NE + 1));
    if (!I1) return NAN;
    double I2 = 0.0, f1p = 0.0, f2p = 0.0;
    I1[0] = 0.0;
    for (int k = 0; k <= NE; k++) {
        double eta = a + h * k, phi = 0.5 * (1.0 + erf(eta));
        double r = (1.0 - C2) / (1.0 - C2 * phi * phi);
        double f1 = r * phi, f2 = r * phi * phi;
        if (k > 0) {
            I1[k] = I1[k - 1] + 0.5 * h * (f1 + f1p);
            I2 += 0.5 * h * (f2 + f2p);
        }
        f1p = f1, f2p = f2;
    }
    double J1 = I1[NE] - b, J2 = I2 - b;
    if (J) *J = J1 - J2;
    double target = J1 - J2 - B; /* the jet streamline (B = 0) or the dividing streamline below it */
    double eta_d;
    if (target <= 0.0) {
        eta_d = a;
    } else {
        int k = 0;
        while (k < NE && I1[k + 1] < target) k++;
        double t = (target - I1[k]) / (I1[k + 1] - I1[k]);
        eta_d = a + h * (k + t);
    }
    free(I1);
    return 0.5 * (1.0 + erf(eta_d));
}

/* ---- oblique shock ---- */

static double deflection(double M, double beta, double g)
{
    double num = 2.0 / tan(beta) * (M * M * sin(beta) * sin(beta) - 1.0);
    double den = M * M * (g + cos(2.0 * beta)) + 2.0;
    return atan(num / den);
}

double bp_oblique_pressure(double M, double delta, double g)
{
    if (delta <= 0.0) return 1.0;
    double mu = asin(1.0 / M), lo = mu, hi = 0.5 * M_PI;
    for (int i = 0; i < 200; i++) { /* the angle of the largest deflection (golden section) */
        double m1 = lo + 0.381966 * (hi - lo), m2 = lo + 0.618034 * (hi - lo);
        if (deflection(M, m1, g) < deflection(M, m2, g)) lo = m1;
        else hi = m2;
    }
    double bmax = 0.5 * (lo + hi);
    if (delta > deflection(M, bmax, g)) return NAN;
    double a = mu, b = bmax;
    for (int i = 0; i < 200; i++) {
        double m = 0.5 * (a + b);
        if (deflection(M, m, g) < delta) a = m;
        else b = m;
    }
    double beta = 0.5 * (a + b);
    return 1.0 + 2.0 * g / (g + 1.0) * (M * M * sin(beta) * sin(beta) - 1.0);
}

/* ---- the planar plug and its inner jet boundary ---- */

/* the lip characteristic of Mach number M: flow angle, direction of the line (rad, negative = toward the centreline),
 * distance from the lip to the plug wall (ht M eps(M), the mass balance across it) */
static void lipline(double M, double g, double nue, double ht, double *th, double *dir, double *ell)
{
    double mu = asin(1.0 / M);
    *th = moc_nu(M, g) - nue;
    *dir = *th - mu;
    *ell = ht * M * moc_area_ratio(M, g);
}

static void set_state(MocPoint *p, double nu, double th, double g)
{
    p->nu = nu;
    p->th = th;
    p->M = nu > 0.0 ? moc_mach_from_nu(nu, g) : 1.0;
    p->mu = asin(1.0 / p->M);
}

/* gas state with p0 = rho0 = 1 (a0 = sqrt(g)) */
static void flow_state(const MocPoint *p, double g, double *rho, double *u, double *v)
{
    double t = 1.0 + 0.5 * (g - 1.0) * p->M * p->M, V = p->M * sqrt(g / t);
    *rho = pow(t, -1.0 / (g - 1.0));
    *u = V * cos(p->th);
    *v = V * sin(p->th);
}

static double mass_across(const MocPoint *a, const MocPoint *pts, int n, double g)
{
    double m = 0.0;
    const MocPoint *prev = a;
    for (int k = 0; k < n; k++) {
        const MocPoint *q = &pts[k];
        double ra, ua, va, rb, ub, vb;
        flow_state(prev, g, &ra, &ua, &va);
        flow_state(q, g, &rb, &ub, &vb);
        double dy = q->y - prev->y, dx = q->x - prev->x;
        m += 0.5 * (ra * ua + rb * ub) * (-dy) - 0.5 * (ra * va + rb * vb) * (-dx);
        prev = q;
    }
    return m;
}

/* the ideal plug's length and the base edge with the flow arriving there */
static void edge(const BpSpec *sp, BpResult *r)
{
    double g = sp->g, Me = sp->Me, nue = moc_nu(Me, g), ht = 1.0 / moc_area_ratio(Me, g);
    double th, dir, ell;
    lipline(Me, g, nue, ht, &th, &dir, &ell);
    double xt = ell * cos(dir);
    r->ideal_length = xt, r->h_throat = ht;
    /* the lip characteristic whose wall point lies at truncation * xt */
    double xT = sp->truncation * xt, lo = 1.0, hi = Me;
    for (int it = 0; it < 200; it++) {
        double M = 0.5 * (lo + hi);
        lipline(M, g, nue, ht, &th, &dir, &ell);
        if (ell * cos(dir) < xT) lo = M;
        else hi = M;
    }
    double MT = 0.5 * (lo + hi);
    lipline(MT, g, nue, ht, &th, &dir, &ell);
    r->edge_x = ell * cos(dir), r->edge_y = 1.0 + ell * sin(dir), r->edge_M = MT, r->edge_theta = th;
    r->edge_p = moc_p_p0(MT, g);
}

void bp_trace_free(BpTrace *t)
{
    if (!t) return;
    free(t->wx), free(t->wy), free(t->bx), free(t->by);
    for (int k = 0; k < t->nlines; k++) free(t->lx[k]), free(t->ly[k]);
    free(t->lx), free(t->ly), free(t->len);
    memset(t, 0, sizeof *t);
}

static bool evaluate(const BpSpec *sp, double pb, BpResult *r, BpTrace *tr, int stride, char *err, size_t errlen);

bool bp_evaluate(const BpSpec *sp, double pb, BpResult *r, char *err, size_t errlen)
{
    return evaluate(sp, pb, r, NULL, 0, err, errlen);
}

bool bp_evaluate_trace(const BpSpec *sp, double pb, BpResult *r, BpTrace *t, int stride, char *err, size_t errlen)
{
    memset(t, 0, sizeof *t);
    return evaluate(sp, pb, r, t, stride > 0 ? stride : 10, err, errlen);
}

static bool evaluate(const BpSpec *sp, double pb, BpResult *r, BpTrace *tr, int stride, char *err, size_t errlen)
{
    memset(r, 0, sizeof *r);
    double g = sp->g, Me = sp->Me;
    int n = sp->nlip > 4 ? sp->nlip : 400, m = sp->nfan > 2 ? sp->nfan : 100;
    double nue = moc_nu(Me, g), ht = 1.0 / moc_area_ratio(Me, g);
    edge(sp, r);
    double MT = r->edge_M, nuT = moc_nu(MT, g);
    if (pb >= r->edge_p) {
        seterr(err, errlen, "base pressure at or above the edge's: no expansion at the edge");
        return false;
    }
    r->pb = pb;
    /* Mach number at the base pressure */
    double ml = 1.0, mh = 50.0;
    for (int it = 0; it < 200; it++) {
        double M = 0.5 * (ml + mh);
        if (moc_p_p0(M, g) > pb) ml = M;
        else mh = M;
    }
    double Mj = 0.5 * (ml + mh), nuj = moc_nu(Mj, g);
    r->Mj = Mj;
    /* lip characteristics i = 0..n from the edge's to Me, evenly in nu; edge fan rays j = 0..m */
    MocPoint **line = calloc((size_t)n + 1, sizeof(MocPoint *));
    if (!line) {
        seterr(err, errlen, "out of memory");
        return false;
    }
    bool ok = false, crossed = false;
    double worst_mass = 0.0, mdot_t = ht * pow(2.0 / (g + 1.0), 1.0 / (g - 1.0)) * sqrt(2.0 * g / (g + 1.0));
    line[0] = malloc(sizeof(MocPoint) * ((size_t)m + 1));
    if (!line[0]) goto done;
    for (int j = 0; j <= m; j++) {
        double nu = nuT + (nuj - nuT) * j / m;
        MocPoint *p = &line[0][j];
        set_state(p, nu, 2.0 * nuT - nue - nu, g);
        p->x = r->edge_x, p->y = r->edge_y;
    }
    double blen = 0.0;
    int i;
    for (i = 1; i <= n; i++) {
        line[i] = malloc(sizeof(MocPoint) * ((size_t)m + i + 1));
        if (!line[i]) goto done;
        double nui = nuT + (nue - nuT) * i / n;
        MocPoint L;
        set_state(&L, nui, nui - nue, g);
        L.x = 0.0, L.y = 1.0;
        moc_interior(&L, &line[i - 1][0], &line[i][0], g, 0.0);
        for (int j = 1; j <= m + i - 1; j++) moc_interior(&line[i][j - 1], &line[i - 1][j], &line[i][j], g, 0.0);
        MocPoint *B = &line[i][m + i], *B0 = &line[i - 1][m + i - 1];
        moc_free_below(&line[i][m + i - 1], B0, nuj, B, g, 0.0);
        if (B->y <= 0.0) {
            double t = B0->y / (B0->y - B->y);
            double nu_star = nuT + (nue - nuT) * (i - 1 + t) / n;
            r->M_star = moc_mach_from_nu(nu_star, g);
            r->theta_r = B0->th + t * (B->th - B0->th);
            r->xr = B0->x + t * (B->x - B0->x);
            blen += t * hypot(B->x - B0->x, B->y - B0->y);
            crossed = true;
            break;
        }
        blen += hypot(B->x - B0->x, B->y - B0->y);
        double md = mass_across(&L, line[i], m + i + 1, g);
        if (fabs(md / mdot_t - 1.0) > worst_mass) worst_mass = fabs(md / mdot_t - 1.0);
    }
    if (!crossed) {
        /* past the last lip wave the waves arriving from above carry theta + nu = nue: the boundary runs straight */
        MocPoint *B = &line[n][m + n];
        double thb = nue - nuj;
        if (thb >= 0.0) {
            seterr(err, errlen, "the inner boundary does not reach the centreline (base pressure at or above design exit)");
            goto done;
        }
        r->theta_r = thb;
        r->xr = B->x + B->y / tan(-thb);
        blen += B->y / sin(-thb);
        r->M_star = Me;
        i = n;
    }
    r->lines_used = i;
    if (tr) {
        /* the wall from the throat to the edge, the boundary to the reattachment, every stride-th lip line */
        int nw = 200;
        tr->wx = malloc(sizeof(double) * nw), tr->wy = malloc(sizeof(double) * nw);
        tr->bx = malloc(sizeof(double) * (i + 2)), tr->by = malloc(sizeof(double) * (i + 2));
        int nlines = i / stride + 1;
        tr->lx = calloc((size_t)nlines, sizeof(double *)), tr->ly = calloc((size_t)nlines, sizeof(double *));
        tr->len = calloc((size_t)nlines, sizeof(int));
        if (!tr->wx || !tr->wy || !tr->bx || !tr->by || !tr->lx || !tr->ly || !tr->len) goto done;
        for (int k = 0; k < nw; k++) {
            double M = 1.0 + (MT - 1.0) * k / (nw - 1), th, dir, ell;
            lipline(M, g, nue, ht, &th, &dir, &ell);
            tr->wx[k] = ell * cos(dir), tr->wy[k] = 1.0 + ell * sin(dir);
        }
        tr->nwall = nw;
        int nb = 0;
        for (int k = 0; k < i && k <= n; k++) tr->bx[nb] = line[k][m + k].x, tr->by[nb++] = line[k][m + k].y;
        tr->bx[nb] = r->xr, tr->by[nb++] = 0.0;
        tr->nb = nb;
        for (int k = 0, q = 0; k < i && q < nlines; k += stride, q++) {
            int np = m + k + 2;
            tr->lx[q] = malloc(sizeof(double) * np), tr->ly[q] = malloc(sizeof(double) * np);
            if (!tr->lx[q] || !tr->ly[q]) goto done;
            tr->lx[q][0] = 0.0, tr->ly[q][0] = 1.0;
            for (int j = 0; j <= m + k; j++) tr->lx[q][j + 1] = line[k][j].x, tr->ly[q][j + 1] = line[k][j].y;
            tr->len[q] = np;
            tr->nlines = q + 1;
        }
    }
    r->L = blen;
    r->mass_error = worst_mass;
    r->npr_closure = 1.0 / moc_p_p0(r->M_star, g);
    /* mixing and reattachment */
    double k2 = 0.5 * (g - 1.0) * Mj * Mj;
    r->C2 = k2 / (1.0 + k2);
    r->sigma = 12.0 * (1.0 + 0.23 * Mj * Mj);
    bp_korst(r->C2, 0.0, &r->J);
    r->x0 = (sp->bl_scale > 0.0 ? sp->bl_scale : 1.0) * r->sigma * sp->theta_bl / r->J;
    /* bleed per shear layer and unit width: bleed * ht rho* a*; rho_j u_j = rho* a* / eps(Mj) */
    r->B = r->J * r->x0 / (r->L + r->x0) + r->sigma * sp->bleed * ht * moc_area_ratio(Mj, g) / (r->L + r->x0);
    r->phi_d = bp_korst_phi(r->C2, r->B);
    r->p0d = pb * pow(1.0 - r->C2 * r->phi_d * r->phi_d, -g / (g - 1.0));
    r->pr = pb * bp_oblique_pressure(Mj, -r->theta_r, g);
    ok = true;
done:
    for (int k = 0; k <= n; k++) free(line[k]);
    free(line);
    if (!ok && err && !err[0]) seterr(err, errlen, "out of memory");
    return ok;
}

double bp_plug_boundary_layer(const BpSpec *sp, double p0, double T0, double Rg, double mu_ref, double T_ref, double S,
                              double R_lip)
{
    BpResult e;
    memset(&e, 0, sizeof e);
    edge(sp, &e);
    double g = sp->g, nue = moc_nu(sp->Me, g), ht = 1.0 / moc_area_ratio(sp->Me, g);
    const double Hi = 1.4, rec = 0.89;
    const int n = 4000;
    double a0 = sqrt(g * Rg * T0), rho0 = p0 / (Rg * T0);
    double theta = 1e-7; /* m, at the throat; forgotten within a few millimetres */
    double xp = 0, yp = 0, up = 0;
    for (int k = 0; k <= n; k++) {
        /* wall points evenly in the Prandtl-Meyer angle from the throat (M = 1) to the edge */
        double nu = moc_nu(e.edge_M, g) * k / n, M = k == 0 ? 1.0 : moc_mach_from_nu(nu, g);
        double th, dir, ell;
        lipline(M, g, nue, ht, &th, &dir, &ell);
        double x = ell * cos(dir) * R_lip, y = (1.0 + ell * sin(dir)) * R_lip;
        double t = 1.0 + 0.5 * (g - 1.0) * M * M, Te = T0 / t, u = M * a0 / sqrt(t), rho = rho0 * pow(t, -1.0 / (g - 1.0));
        if (k > 0) {
            double ds = hypot(x - xp, y - yp), du = u - up;
            /* two half steps of the same right-hand side (explicit midpoint on the segment) */
            for (int h = 0; h < 2; h++) {
                double Ts = Te * (1.0 + 0.5 * (g - 1.0) * rec * M * M); /* adiabatic wall */
                double Tref = Te + 0.5 * (Ts - Te) + 0.22 * (Ts - Te);
                double mus = mu_ref * pow(Tref / T_ref, 1.5) * (T_ref + S) / (Tref + S);
                double rhos = rho * Te / Tref, Re = rhos * u * theta / mus;
                double cf = 0.246 * pow(10.0, -0.678 * Hi) * pow(Re > 1.0 ? Re : 1.0, -0.268) * rhos / rho;
                double H = Hi + (Hi + 1.0) * rec * 0.5 * (g - 1.0) * M * M;
                double dth = 0.5 * cf - theta * (2.0 + H - M * M) * du / (u * ds);
                theta += 0.5 * ds * dth;
            }
        }
        xp = x, yp = y, up = u;
    }
    return theta / R_lip;
}

/* p0d - pb - N (pr - pb), relative to pb; a detached shock counts as an impossible escape (negative) */
static bool residual(const BpSpec *sp, double pb, double *f, BpResult *r, char *err, size_t errlen)
{
    if (!bp_evaluate(sp, pb, r, err, errlen)) return false;
    *f = isnan(r->pr) ? -1e3 : (r->p0d - pb - sp->N * (r->pr - pb)) / pb;
    return true;
}

bool bp_solve(const BpSpec *sp, BpResult *r, char *err, size_t errlen)
{
    BpResult probe;
    char e2[160] = "";
    memset(&probe, 0, sizeof probe);
    edge(sp, &probe);
    /* scan down from just below the edge's pressure for the sign change from + to -, as far as the boundary leaving
     * the edge 80 degrees from the axis */
    double nu_lo = moc_nu(probe.edge_M, sp->g) + probe.edge_theta + 80.0 * M_PI / 180.0;
    double nu_max = 0.5 * M_PI * (sqrt((sp->g + 1.0) / (sp->g - 1.0)) - 1.0);
    if (nu_lo > 0.999 * nu_max) nu_lo = 0.999 * nu_max;
    double hi = 0.999 * probe.edge_p, fhi = NAN, lo = 0, flo = NAN;
    int nscan = 30;
    double plo = moc_p_p0(moc_mach_from_nu(nu_lo, sp->g), sp->g);
    double prev_p = NAN, prev_f = NAN, invalid_p = NAN;
    for (int k = 0; k <= nscan; k++) {
        double p = hi * pow(plo / hi, (double)k / nscan), f;
        if (!residual(sp, p, &f, r, e2, sizeof e2)) {
            invalid_p = p; /* the boundary misses the centreline here (or the edge would compress) */
            continue;
        }
        if (isnan(prev_f) && f <= 0.0 && !isnan(invalid_p)) {
            /* the first valid pressure is already negative: the positive side may be a narrow band just below the
             * highest pressure at which the boundary still reaches the centreline; find that limit by bisection */
            double a = p, b = invalid_p, fa = f;
            for (int it = 0; it < 40; it++) {
                double c = sqrt(a * b), fc;
                if (residual(sp, c, &fc, r, e2, sizeof e2)) a = c, fa = fc;
                else b = c;
                if (fa > 0.0 || b / a - 1.0 < 1e-9) break;
            }
            if (fa > 0.0) {
                lo = p, flo = f, hi = a, fhi = fa;
                break;
            }
        }
        if (!isnan(prev_f) && prev_f > 0.0 && f <= 0.0) {
            lo = p, flo = f, hi = prev_p, fhi = prev_f;
            break;
        }
        prev_p = p, prev_f = f;
    }
    if (isnan(flo) || isnan(fhi)) {
        seterr(err, errlen, "no closed-wake base pressure: the escape criterion has no root below the edge's pressure");
        return false;
    }
    for (int it = 0; it < 60; it++) { /* regula falsi in log p (Illinois), bracket kept */
        double llo = log(lo), lhi = log(hi), lp = (llo * fhi - lhi * flo) / (fhi - flo), p = exp(lp), f;
        if (!(p > lo && p < hi)) p = sqrt(lo * hi);
        if (!residual(sp, p, &f, r, err, errlen)) return false;
        if (f > 0.0) {
            hi = p, fhi = f;
            flo *= 0.5;
        } else {
            lo = p, flo = f;
            fhi *= 0.5;
        }
        if (hi / lo - 1.0 < 1e-9 || fabs(f) < 1e-12) break;
    }
    double f;
    return residual(sp, sqrt(lo * hi), &f, r, err, errlen);
}

bool bp_calibrate(const BpSpec *sp, double pb, double *N, BpResult *r, char *err, size_t errlen)
{
    if (!bp_evaluate(sp, pb, r, err, errlen)) return false;
    if (isnan(r->pr) || r->pr <= pb) {
        seterr(err, errlen, "no reattachment shock at this base pressure");
        return false;
    }
    *N = (r->p0d - pb) / (r->pr - pb);
    return true;
}

bool bp_calibrate2(const BpSpec *a, double pa, const BpSpec *b, double pbb, double *N, double *bl_scale, char *err,
                   size_t errlen)
{
    /* for a factor k, N from plug a; the predicted pressure of plug b falls as k grows: bisection on k in [1e-6, 1] */
    double lo = 1e-6, hi = 1.0, Nk = 0.0;
    BpSpec sa = *a, sb = *b;
    BpResult r;
    for (int it = 0; it < 60; it++) {
        double k = it == 0 ? lo : it == 1 ? hi : 0.5 * (lo + hi);
        sa.bl_scale = sb.bl_scale = k;
        if (!bp_calibrate(&sa, pa, &Nk, &r, err, errlen)) return false;
        sb.N = Nk;
        if (!bp_solve(&sb, &r, err, errlen)) return false;
        if (it == 0 && r.pb < pbb) {
            seterr(err, errlen, "plug b's base pressure is below the target already without the boundary layer");
            return false;
        }
        if (it == 1 && r.pb > pbb) {
            seterr(err, errlen, "plug b's base pressure stays above the target with the full boundary layer");
            return false;
        }
        if (it >= 2) {
            if (r.pb > pbb) lo = k;
            else hi = k;
            if (hi - lo < 1e-5 * hi) break;
        }
    }
    *bl_scale = 0.5 * (lo + hi);
    sa.bl_scale = *bl_scale;
    return bp_calibrate(&sa, pa, N, &r, err, errlen);
}
