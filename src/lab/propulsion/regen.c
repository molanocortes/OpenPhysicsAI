/* regen.c - regenerative cooling (see regen.h for the models and their sources). */
#include "regen.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "coolant_data.h"

static void seterr(char *err, size_t n, const char *msg)
{
    if (err && n) snprintf(err, n, "%s", msg);
}

/* ---- coolants ---- */

const RgCoolProps rg_testfluid = {1000.0, 4000.0, 1.0e-3, 0.6, 1.0e-3 * 4000.0 / 0.6};

double rg_tsat(RgCoolant kind, double p);

static const CoolantTable *coolant_table(RgCoolant kind)
{
    switch (kind) {
    case RG_WATER: return &coolant_water;
    case RG_METHANOL: return &coolant_methanol;
    case RG_DODECANE: return &coolant_dodecane;
    default: return NULL;
    }
}

const char *rg_coolant_name(RgCoolant kind)
{
    const CoolantTable *ct = coolant_table(kind);
    return ct ? ct->name : "test liquid";
}

/* the liquid on isobar i at T: false past the isobar's liquid rows */
static bool isobar(const CoolantTable *ct, int i, double T, double v[4])
{
    int n = ct->nrows[i];
    const double *tb = ct->rows + (size_t)i * (size_t)ct->maxrows * 5;
    if (T < tb[0] - 1e-9 || T > tb[5 * (n - 1)]) return false;
    int k = 0;
    while (k < n - 2 && T > tb[5 * (k + 1)]) k++;
    double t = (T - tb[5 * k]) / (tb[5 * (k + 1)] - tb[5 * k]);
    for (int c = 0; c < 4; c++) v[c] = tb[5 * k + c + 1] + t * (tb[5 * (k + 1) + c + 1] - tb[5 * k + c + 1]);
    return true;
}

bool rg_coolant(RgCoolant kind, double T, double p, RgCoolProps *o)
{
    const CoolantTable *ct = coolant_table(kind);
    if (!ct) {
        *o = rg_testfluid;
        return true;
    }
    int np = ct->np;
    const double *pp = ct->p_pa;
    double lp = log(p);
    int i = 0;
    if (p <= pp[0]) i = 0;
    else if (p >= pp[np - 1]) i = np - 2;
    else
        while (i < np - 2 && p > pp[i + 1]) i++;
    double v0[4], v1[4];
    bool a = isobar(ct, i, T, v0), b = isobar(ct, i + 1, T, v1);
    double t = (lp - log(pp[i])) / (log(pp[i + 1]) - log(pp[i]));
    if (t < 0) t = 0;
    if (t > 1) t = 1;
    if (!b) return false; /* above the boiling point of the higher isobar, or outside the table */
    double v[4];
    if (!a) {
        /* above the lower isobar's boiling point: still liquid if below the boiling point at p; interpolated in
         * log p between the saturated liquid at T (at its vapour pressure, below p) and the higher isobar */
        if (T < ct->rows[(size_t)i * (size_t)ct->maxrows * 5] || T > rg_tsat(kind, p)) return false;
        const double *sl = ct->satl;
        int n = ct->nsatl;
        if (T < sl[0] || T > sl[6 * (n - 1)]) return false;
        int k = 0;
        while (k < n - 2 && T > sl[6 * (k + 1)]) k++;
        double u = (T - sl[6 * k]) / (sl[6 * (k + 1)] - sl[6 * k]);
        double ps = exp(log(sl[6 * k + 1]) + u * (log(sl[6 * (k + 1) + 1]) - log(sl[6 * k + 1])));
        double vs[4];
        for (int c = 0; c < 4; c++) vs[c] = sl[6 * k + 2 + c] + u * (sl[6 * (k + 1) + 2 + c] - sl[6 * k + 2 + c]);
        double w = (lp - log(ps)) / (log(pp[i + 1]) - log(ps));
        if (w < 0) w = 0;
        if (w > 1) w = 1;
        for (int c = 0; c < 4; c++) v[c] = vs[c] + w * (v1[c] - vs[c]);
    } else
        for (int c = 0; c < 4; c++) v[c] = v0[c] + t * (v1[c] - v0[c]);
    o->rho = v[0], o->cp = v[1], o->mu = v[2], o->k = v[3];
    o->pr = o->mu * o->cp / o->k;
    return true;
}

double rg_tsat(RgCoolant kind, double p)
{
    const CoolantTable *ct = coolant_table(kind);
    if (!ct) return INFINITY;
    int n = ct->nsat;
    const double *sat = ct->sat;
    if (p > sat[2 * (n - 1) + 1]) return INFINITY; /* above the critical pressure: no boiling */
    if (p <= sat[1]) return sat[0];
    int k = 0;
    while (k < n - 2 && p > sat[2 * (k + 1) + 1]) k++;
    double t = (log(p) - log(sat[2 * k + 1])) / (log(sat[2 * (k + 1) + 1]) - log(sat[2 * k + 1]));
    return sat[2 * k] + t * (sat[2 * (k + 1)] - sat[2 * k]);
}

double rg_water_tsat(double p)
{
    return rg_tsat(RG_WATER, p);
}

/* ---- channel flow ---- */

static double colebrook(double Re, double rr)
{
    /* Haaland's explicit form as the start, then fixed-point iterations on 1/sqrt(f) */
    double x = -1.8 * log10(pow(rr / 3.7, 1.11) + 6.9 / Re);
    for (int i = 0; i < 50; i++) {
        double xn = -2.0 * log10(rr / 3.7 + 2.51 * x / Re);
        if (fabs(xn - x) < 1e-14 * fabs(x)) {
            x = xn;
            break;
        }
        x = xn;
    }
    return 1.0 / (x * x);
}

double rg_friction(double Re, double rr)
{
    if (Re < 2300.0) return 64.0 / Re;
    if (Re < 4000.0) {
        double fl = 64.0 / 2300.0, ft = colebrook(4000.0, rr);
        return fl + (ft - fl) * (Re - 2300.0) / 1700.0;
    }
    return colebrook(Re, rr);
}

static double nu_gnielinski_turb(double Re, double Pr)
{
    double f = pow(0.790 * log(Re) - 1.64, -2.0);
    return (f / 8.0) * (Re - 1000.0) * Pr / (1.0 + 12.7 * sqrt(f / 8.0) * (pow(Pr, 2.0 / 3.0) - 1.0));
}

double rg_nu_gnielinski(double Re, double Pr)
{
    const double lam = 4.36; /* fully developed laminar, uniform heat flux */
    if (Re < 2300.0) return lam;
    if (Re < 4000.0) return lam + (nu_gnielinski_turb(4000.0, Pr) - lam) * (Re - 2300.0) / 1700.0;
    return nu_gnielinski_turb(Re, Pr);
}

double rg_nu_dipprey_sabersky(double Re, double Pr, double f, double rr)
{
    double s = sqrt(f / 8.0), ksp = Re * s * rr; /* roughness Reynolds number */
    if (Re < 4000.0 || ksp < 5.0) return rg_nu_gnielinski(Re, Pr); /* hydraulically smooth: its form does not hold */
    return (f / 8.0) * Re * Pr / (1.0 + s * (5.19 * pow(ksp, 0.2) * pow(Pr, 0.44) - 8.48));
}

double rg_nu_norris(double Re, double Pr, double f_rough)
{
    double nu = rg_nu_gnielinski(Re, Pr);
    if (Re < 4000.0) return nu;
    double fs = pow(0.790 * log(Re) - 1.64, -2.0), ratio = f_rough / fs;
    if (ratio < 1.0) ratio = 1.0;
    if (ratio > 4.0) ratio = 4.0;
    return nu * pow(ratio, 0.68 * pow(Pr, 0.215));
}

/* ---- hot gas ---- */

static void fill_point(const ThSystem *sys, ThState *st, const ThState *c, double mflux_t, bool frozen, RgGasPoint *pt,
                       bool supersonic)
{
    th_transport(sys, st);
    double u = sqrt(fmax(2.0 * (c->h - st->h), 0.0));
    pt->T = st->T, pt->p = st->P, pt->rho = st->rho, pt->u = u;
    pt->M = u / (frozen ? st->a_fr : st->a_eq);
    pt->mu = st->mu, pt->k = st->k_fr, pt->cp = st->cp_fr, pt->pr = st->pr_fr;
    pt->gamma = frozen ? st->gamma_fr : st->gamma_s;
    pt->area_ratio = u > 0 ? mflux_t / (st->rho * u) : INFINITY;
    pt->supersonic = supersonic;
}

bool rg_gas_path(const ThSystem *sys, double pc, double sub_max, double sup_max, RgGasPath *gp, char *err, size_t errlen)
{
    memset(gp, 0, sizeof *gp);
    ThRocket rk;
    if (!th_rocket(sys, pc, false, NULL, 0, NULL, 0, &rk, err, errlen)) return false;
    const ThState *c = &rk.chamber.st, *t = &rk.throat.st;
    double ut = rk.throat.u, mflux = t->rho * ut;
    gp->pc = pc, gp->Tc = c->T, gp->cstar = rk.cstar;
    gp->mu0 = c->mu, gp->cp0 = c->cp_fr, gp->pr0 = c->pr_fr, gp->gamma0 = c->gamma_s;
    /* subsonic branch, shifting equilibrium: target area ratios log-spaced from sub_max down to 1, each solved for the
     * pressure by secant steps on ln(A/At) */
    int ns = 60;
    double lnp_c = log(pc), lnp_t = log(t->P);
    ThState s = *c;
    for (int k = 0; k < ns; k++) {
        double eps = exp(log(sub_max) * (1.0 - (double)k / ns));
        /* perfect-gas start with the chamber's gamma */
        double g = c->gamma_s, Mlo = 1e-6, Mhi = 1.0;
        for (int it = 0; it < 80; it++) {
            double Mm = 0.5 * (Mlo + Mhi), ar = pow(2.0 / (g + 1.0) * (1.0 + 0.5 * (g - 1.0) * Mm * Mm), 0.5 * (g + 1.0) / (g - 1.0)) / Mm;
            if (ar > eps) Mlo = Mm; else Mhi = Mm;
        }
        double M0 = 0.5 * (Mlo + Mhi);
        double xa = log(1.0 + 0.5 * (g - 1.0) * M0 * M0) * g / (g - 1.0), xb = xa * 1.02 + 1e-6;
        if (xa > lnp_c - lnp_t) xa = 0.98 * (lnp_c - lnp_t);
        if (xb > lnp_c - lnp_t) xb = 0.99 * (lnp_c - lnp_t);
        double fa, fb;
        ThState sa = s;
        if (!th_equilibrium(sys, TH_SP, c->s, pc * exp(-xa), &sa, err, errlen)) return false;
        fa = log(mflux / (sa.rho * sqrt(fmax(2.0 * (c->h - sa.h), 1e-30)))) - log(eps);
        ThState sb = sa;
        if (!th_equilibrium(sys, TH_SP, c->s, pc * exp(-xb), &sb, err, errlen)) return false;
        fb = log(mflux / (sb.rho * sqrt(fmax(2.0 * (c->h - sb.h), 1e-30)))) - log(eps);
        for (int it = 0; it < 60 && fabs(fb) > 1e-12; it++) {
            if (fb == fa) break;
            double xc = xb - fb * (xb - xa) / (fb - fa);
            if (xc <= 0) xc = 0.5 * xb;
            if (xc >= lnp_c - lnp_t) xc = 0.5 * (xb + lnp_c - lnp_t);
            xa = xb, fa = fb, xb = xc;
            if (!th_equilibrium(sys, TH_SP, c->s, pc * exp(-xb), &sb, err, errlen)) return false;
            fb = log(mflux / (sb.rho * sqrt(fmax(2.0 * (c->h - sb.h), 1e-30)))) - log(eps);
        }
        s = sb;
        fill_point(sys, &s, c, mflux, false, &gp->sub[gp->nsub++], false);
    }
    ThState tt = *t;
    fill_point(sys, &tt, c, mflux, false, &gp->sub[gp->nsub++], false);
    gp->sub[gp->nsub - 1].area_ratio = 1.0;
    /* supersonic branch, composition frozen at the throat */
    gp->sup[gp->nsup] = gp->sub[gp->nsub - 1];
    gp->sup[gp->nsup++].supersonic = true;
    int nu = 60;
    ThState prev = *t;
    for (int k = 1; k <= nu; k++) {
        double eps = exp(log(sup_max) * (double)k / nu);
        double g = t->gamma_fr, Mlo = 1.0, Mhi = 20.0;
        for (int it = 0; it < 80; it++) {
            double Mm = 0.5 * (Mlo + Mhi), ar = pow(2.0 / (g + 1.0) * (1.0 + 0.5 * (g - 1.0) * Mm * Mm), 0.5 * (g + 1.0) / (g - 1.0)) / Mm;
            if (ar < eps) Mlo = Mm; else Mhi = Mm;
        }
        double M0 = 0.5 * (Mlo + Mhi);
        double pt_p = pow(1.0 + 0.5 * (g - 1.0) * M0 * M0, g / (g - 1.0)) / pow(1.0 + 0.5 * (g - 1.0), g / (g - 1.0));
        double xa = log(pt_p) + (lnp_c - lnp_t), xb = xa * 1.02;
        ThState sa, sb;
        if (!th_frozen_sp(sys, &prev, c->s, pc * exp(-xa), &sa, err, errlen)) return false;
        double fa = log(mflux / (sa.rho * sqrt(fmax(2.0 * (c->h - sa.h), 1e-30)))) - log(eps);
        if (!th_frozen_sp(sys, &prev, c->s, pc * exp(-xb), &sb, err, errlen)) return false;
        double fb = log(mflux / (sb.rho * sqrt(fmax(2.0 * (c->h - sb.h), 1e-30)))) - log(eps);
        for (int it = 0; it < 60 && fabs(fb) > 1e-12; it++) {
            if (fb == fa) break;
            double xc = xb - fb * (xb - xa) / (fb - fa);
            if (xc < lnp_c - lnp_t) xc = 0.5 * (xb + lnp_c - lnp_t);
            xa = xb, fa = fb, xb = xc;
            if (!th_frozen_sp(sys, &prev, c->s, pc * exp(-xb), &sb, err, errlen)) return false;
            fb = log(mflux / (sb.rho * sqrt(fmax(2.0 * (c->h - sb.h), 1e-30)))) - log(eps);
        }
        prev = sb;
        fill_point(sys, &prev, c, mflux, true, &gp->sup[gp->nsup++], true);
    }
    return true;
}

bool rg_gas_at(const RgGasPath *gp, double eps, bool supersonic, RgGasPoint *out)
{
    const RgGasPoint *a = supersonic ? gp->sup : gp->sub;
    int n = supersonic ? gp->nsup : gp->nsub;
    if (eps < 1.0) eps = 1.0;
    double le = log(eps);
    /* subsonic points run from large area ratio to 1, supersonic from 1 up */
    for (int k = 0; k + 1 < n; k++) {
        double l0 = log(a[k].area_ratio), l1 = log(a[k + 1].area_ratio);
        double lo = fmin(l0, l1), hi = fmax(l0, l1);
        if (le >= lo - 1e-12 && le <= hi + 1e-12) {
            double t = (l1 == l0) ? 0.0 : (le - l0) / (l1 - l0);
            RgGasPoint p = a[k];
#define LERP(f) p.f = a[k].f + t * (a[k + 1].f - a[k].f)
            LERP(T), LERP(p), LERP(rho), LERP(u), LERP(M), LERP(mu), LERP(k), LERP(cp), LERP(pr), LERP(gamma);
#undef LERP
            p.area_ratio = eps;
            p.supersonic = supersonic;
            *out = p;
            return true;
        }
    }
    *out = supersonic ? a[n - 1] : a[0];
    return false;
}

bool rg_match_cstar(ThSystem *sys, double pc, double eta, char *err, size_t errlen)
{
    if (!(eta > 0.5 && eta <= 1.0)) {
        seterr(err, errlen, "c* efficiency must lie between 0.5 and 1");
        return false;
    }
    if (eta == 1.0) return true;
    double h0 = sys->h0;
    ThRocket rk;
    if (!th_rocket(sys, pc, false, NULL, 0, NULL, 0, &rk, err, errlen)) return false;
    double target = eta * rk.cstar, lo = 0.0, hi = 6.0e6;
    for (int it = 0; it < 80; it++) {
        double mid = 0.5 * (lo + hi);
        sys->h0 = h0 - mid;
        if (!th_rocket(sys, pc, false, NULL, 0, NULL, 0, &rk, err, errlen)) {
            hi = mid; /* too cold to burn: less shift */
            continue;
        }
        if (rk.cstar > target) lo = mid; else hi = mid;
        if (hi - lo < 1e-6 * (1.0 + mid)) break;
    }
    sys->h0 = h0 - 0.5 * (lo + hi);
    return true;
}

double rg_h_bartz(const RgGasPath *gp, double Dt, double rc, const RgGasPoint *pt, double Twg)
{
    double g = gp->gamma0, M = pt->M, w = 1.0 + 0.5 * (g - 1.0) * M * M;
    double sigma = pow(0.5 * (Twg / gp->Tc) * w + 0.5, -0.68) * pow(w, -0.12);
    return 0.026 / pow(Dt, 0.2) * pow(gp->mu0, 0.2) * gp->cp0 / pow(gp->pr0, 0.6) * pow(gp->pc / gp->cstar, 0.8) *
           pow(Dt / rc, 0.1) * pow(1.0 / pt->area_ratio, 0.9) * sigma;
}

double rg_h_nu(double C, double mdot, double D, const RgGasPoint *pt)
{
    double G = mdot / (0.25 * M_PI * D * D), Re = G * D / pt->mu;
    return C * pt->k / D * pow(Re, 0.8) * pow(pt->pr, 0.4);
}

double rg_taw(const RgGasPath *gp, const RgGasPoint *pt) { return pt->T + cbrt(pt->pr) * (gp->Tc - pt->T); }

double rg_h_flatplate(const RgGasPoint *pt, double x, double Twg, double Taw)
{
    double Te = pt->T, Ts = Te + 0.5 * (Twg - Te) + 0.22 * (Taw - Te);
    double mus = pt->mu * pow(Ts / Te, 0.6), rhos = pt->rho * Te / Ts;
    double Re = rhos * pt->u * x / mus;
    if (Re < 1.0) Re = 1.0;
    return 0.0296 * pow(Re, -0.2) * pow(pt->pr, -2.0 / 3.0) * rhos * pt->u * pt->cp;
}

/* ---- wall section ---- */

double rg_section_k(const RgSection *s, double T)
{
    if (s->nkt <= 0) return s->k;
    if (T <= s->kt_T[0]) return s->kt_k[0];
    if (T >= s->kt_T[s->nkt - 1]) return s->kt_k[s->nkt - 1];
    int k = 0;
    while (k < s->nkt - 2 && T > s->kt_T[k + 1]) k++;
    double t = (T - s->kt_T[k]) / (s->kt_T[k + 1] - s->kt_T[k]);
    return s->kt_k[k] + t * (s->kt_k[k + 1] - s->kt_k[k]);
}

/* rectilinear lines over [a, b] in n cells */
static int lines(double *out, int at, double a, double b, int n)
{
    for (int i = 0; i < n; i++) out[at + i] = a + (b - a) * i / n;
    return at + n;
}

static int ncell(double len, double cell)
{
    int n = (int)lround(len / cell);
    return n < 2 ? 2 : n;
}

bool rg_section_solve(const RgSection *s, double hg, double taw, double hc, double tc, RgSectionResult *r, char *err,
                      size_t errlen)
{
    memset(r, 0, sizeof *r);
    bool fixed_base = hg <= 0.0; /* hg <= 0: the hot side held at taw (Dirichlet) */
    double cell = s->cell > 0 ? s->cell : s->t / 20.0;
    double hb = 0.5 * s->b, hw = 0.5 * s->w;
    int nx1 = s->b > 0 ? ncell(hb, cell) : 0, nx2 = s->w > 0 ? ncell(hw, cell) : 0;
    int ny1 = s->t > 0 ? ncell(s->t, cell) : 0, ny2 = ncell(s->h, cell), ny3 = s->d > 0 ? ncell(s->d, cell) : 0;
    int nx = nx1 + nx2, ny = ny1 + ny2 + ny3;
    if (nx < 1 || ny < 1 || nx * ny > 400000) {
        seterr(err, errlen, "section: bad geometry or too fine a grid");
        return false;
    }
    double *xl = malloc(sizeof(double) * (size_t)(nx + 1)), *yl = malloc(sizeof(double) * (size_t)(ny + 1));
    int c = 0;
    c = lines(xl, c, 0.0, hb, nx1);
    c = lines(xl, c, hb, hb + hw, nx2);
    xl[c] = hb + hw;
    c = 0;
    c = lines(yl, c, 0.0, s->t, ny1);
    c = lines(yl, c, s->t, s->t + s->h, ny2);
    c = lines(yl, c, s->t + s->h, s->t + s->h + s->d, ny3);
    yl[c] = s->t + s->h + s->d;
    size_t N = (size_t)nx * ny;
    char *fluid = calloc(N, 1);
    double *T = malloc(sizeof(double) * N), *kc = malloc(sizeof(double) * N), *rhs = malloc(sizeof(double) * N);
    double *diag = malloc(sizeof(double) * N), *ce = malloc(sizeof(double) * N), *cn = malloc(sizeof(double) * N);
    double *p = malloc(sizeof(double) * N), *q = malloc(sizeof(double) * N), *res = malloc(sizeof(double) * N);
    double *z = malloc(sizeof(double) * N);
#define ID(i, j) ((size_t)(j) * nx + (i))
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            double xc = 0.5 * (xl[i] + xl[i + 1]), yc = 0.5 * (yl[j] + yl[j + 1]);
            fluid[ID(i, j)] = xc < hb && yc > s->t && yc < s->t + s->h;
            T[ID(i, j)] = 0.5 * (taw + tc);
        }
    int it;
    double dTmax = 0.0;
    for (it = 0; it < 30; it++) {
        for (size_t m = 0; m < N; m++) kc[m] = rg_section_k(s, T[m]);
        /* assemble: diag, east and north conductances (symmetric), rhs */
        for (size_t m = 0; m < N; m++) diag[m] = ce[m] = cn[m] = rhs[m] = 0.0;
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++) {
                size_t m = ID(i, j);
                if (fluid[m]) continue;
                double dx = xl[i + 1] - xl[i], dy = yl[j + 1] - yl[j];
                /* east neighbour */
                if (i + 1 < nx) {
                    size_t e = ID(i + 1, j);
                    double dxe = xl[i + 2] - xl[i + 1];
                    if (!fluid[e]) {
                        double g = dy / (0.5 * dx / kc[m] + 0.5 * dxe / kc[e]);
                        ce[m] = g, diag[m] += g, diag[e] += g;
                    } else {
                        double g = dy / (1.0 / hc + 0.5 * dx / kc[m]);
                        diag[m] += g, rhs[m] += g * tc;
                    }
                }
                /* west face against a fluid cell */
                if (i > 0 && fluid[ID(i - 1, j)]) {
                    double g = dy / (1.0 / hc + 0.5 * dx / kc[m]);
                    diag[m] += g, rhs[m] += g * tc;
                }
                /* north neighbour */
                if (j + 1 < ny) {
                    size_t nn = ID(i, j + 1);
                    double dyn = yl[j + 2] - yl[j + 1];
                    if (!fluid[nn]) {
                        double g = dx / (0.5 * dy / kc[m] + 0.5 * dyn / kc[nn]);
                        cn[m] = g, diag[m] += g, diag[nn] += g;
                    } else {
                        double g = dx / (1.0 / hc + 0.5 * dy / kc[m]);
                        diag[m] += g, rhs[m] += g * tc;
                    }
                }
                if (j > 0 && fluid[ID(i, j - 1)]) {
                    double g = dx / (1.0 / hc + 0.5 * dy / kc[m]);
                    diag[m] += g, rhs[m] += g * tc;
                }
                /* the hot side */
                if (j == 0) {
                    double g = fixed_base ? dx / (0.5 * dy / kc[m]) : dx / (1.0 / hg + 0.5 * dy / kc[m]);
                    diag[m] += g, rhs[m] += g * taw;
                }
            }
        /* conjugate gradients with a Jacobi preconditioner; fluid cells are identity rows */
        double *Tn = z; /* reuse */
        for (size_t m = 0; m < N; m++) Tn[m] = fluid[m] ? tc : T[m];
#define MATVEC(x, y)                                                                                                   \
    for (int jj = 0; jj < ny; jj++)                                                                                    \
        for (int ii = 0; ii < nx; ii++) {                                                                              \
            size_t mm = ID(ii, jj);                                                                                    \
            if (fluid[mm]) {                                                                                           \
                y[mm] = x[mm];                                                                                         \
                continue;                                                                                              \
            }                                                                                                          \
            double acc = diag[mm] * x[mm];                                                                             \
            if (ii + 1 < nx && !fluid[ID(ii + 1, jj)]) acc -= ce[mm] * x[ID(ii + 1, jj)];                              \
            if (ii > 0 && !fluid[ID(ii - 1, jj)]) acc -= ce[ID(ii - 1, jj)] * x[ID(ii - 1, jj)];                       \
            if (jj + 1 < ny && !fluid[ID(ii, jj + 1)]) acc -= cn[mm] * x[ID(ii, jj + 1)];                              \
            if (jj > 0 && !fluid[ID(ii, jj - 1)]) acc -= cn[ID(ii, jj - 1)] * x[ID(ii, jj - 1)];                       \
            y[mm] = acc;                                                                                               \
        }
        double *x = malloc(sizeof(double) * N);
        memcpy(x, Tn, sizeof(double) * N);
        MATVEC(x, q);
        double rr = 0.0, bnorm = 0.0;
        for (size_t m = 0; m < N; m++) {
            double bm = fluid[m] ? tc : rhs[m];
            res[m] = bm - q[m];
            bnorm += bm * bm;
        }
        double *zz = malloc(sizeof(double) * N);
        for (size_t m = 0; m < N; m++) zz[m] = res[m] / (fluid[m] ? 1.0 : diag[m]);
        memcpy(p, zz, sizeof(double) * N);
        for (size_t m = 0; m < N; m++) rr += res[m] * zz[m];
        for (int cg = 0; cg < 20000; cg++) {
            MATVEC(p, q);
            double pq = 0.0;
            for (size_t m = 0; m < N; m++) pq += p[m] * q[m];
            if (pq == 0.0) break;
            double alpha = rr / pq, rn = 0.0, rz = 0.0;
            for (size_t m = 0; m < N; m++) {
                x[m] += alpha * p[m];
                res[m] -= alpha * q[m];
                rn += res[m] * res[m];
            }
            if (sqrt(rn) <= 1e-11 * sqrt(bnorm)) break;
            for (size_t m = 0; m < N; m++) {
                zz[m] = res[m] / (fluid[m] ? 1.0 : diag[m]);
                rz += res[m] * zz[m];
            }
            double beta = rz / rr;
            rr = rz;
            for (size_t m = 0; m < N; m++) p[m] = zz[m] + beta * p[m];
        }
#undef MATVEC
        dTmax = 0.0;
        for (size_t m = 0; m < N; m++) {
            if (fluid[m]) continue;
            dTmax = fmax(dTmax, fabs(x[m] - T[m]));
            T[m] = x[m];
        }
        free(x);
        free(zz);
        if (s->nkt <= 0 || dTmax < 1e-3) break;
    }
    r->iterations = it + 1;
    /* results: hot face temperatures and heat, the coolant-wetted faces */
    double qin = 0.0, wsum = 0.0, Qc = 0.0, Qside = 0.0;
    r->twg_max = -INFINITY, r->twc_max = -INFINITY;
    for (int i = 0; i < nx; i++) {
        size_t m = ID(i, 0);
        double dx = xl[i + 1] - xl[i], dy = yl[1] - yl[0], kk = kc[m];
        double tf, qf;
        if (fixed_base) {
            tf = taw;
            qf = (taw - T[m]) * kk / (0.5 * dy);
        } else {
            tf = (hg * taw + 2.0 * kk / dy * T[m]) / (hg + 2.0 * kk / dy);
            qf = hg * (taw - tf);
        }
        qin += qf * dx;
        wsum += dx;
        r->twg_mean += tf * dx;
        if (tf > r->twg_max) r->twg_max = tf;
    }
    r->twg_mean /= wsum;
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            size_t m = ID(i, j);
            if (fluid[m]) continue;
            double dx = xl[i + 1] - xl[i], dy = yl[j + 1] - yl[j], kk = kc[m];
            /* faces against the channel: west/east (the side), south/north (floor, ceiling) */
            int nb[4][2] = {{i - 1, j}, {i + 1, j}, {i, j - 1}, {i, j + 1}};
            for (int f = 0; f < 4; f++) {
                int a = nb[f][0], b = nb[f][1];
                if (a < 0 || a >= nx || b < 0 || b >= ny || !fluid[ID(a, b)]) continue;
                double half = f < 2 ? 0.5 * dx : 0.5 * dy, len = f < 2 ? dy : dx;
                double tf = (hc * tc + kk / half * T[m]) / (hc + kk / half);
                double qf = hc * (tf - tc) * len;
                Qc += qf;
                if (f < 2) Qside += qf;
                if (tf > r->twc_max) r->twc_max = tf;
            }
        }
#undef ID
    r->q_hg = qin / wsum;
    r->Q = 2.0 * Qc;          /* both halves of the pitch */
    r->Q_rib_side = 2.0 * Qside;
    free(xl), free(yl), free(fluid), free(T), free(kc), free(rhs), free(diag), free(ce), free(cn), free(p), free(q), free(res),
        free(z);
    (void)dTmax;
    return true;
}

/* ---- the march ---- */

static bool station_heat(const RgSpec *sp, int i, double tc, double pc, RgStationOut *o, double *Qlen, char *err,
                         size_t errlen)
{
    const RgStation *st = &sp->st[i];
    const RgSection *sec = &st->sec;
    RgCoolProps cp;
    if (!rg_coolant(sp->coolant, tc, pc, &cp)) {
        double ts = rg_tsat(sp->coolant, pc);
        if (!(sp->clamp_boiling && isfinite(ts) && rg_coolant(sp->coolant, ts - 0.5, pc, &cp))) {
            char msg[160];
            snprintf(msg, sizeof msg, "coolant is not liquid at %.1f K and %.2f bar (station %d)", tc, pc / 1e5, i);
            seterr(err, errlen, msg);
            return false;
        }
    }
    double mch = sp->mdot_cool / (st->nch > 0 ? st->nch : sp->nch), A = sec->b * sec->h, Dh = 2.0 * sec->b * sec->h / (sec->b + sec->h);
    double V = mch / (cp.rho * A), Re = cp.rho * V * Dh / cp.mu, rr = sp->ks / Dh, f = rg_friction(Re, rr);
    /* the friction's own roughness when the spec gives one (the third pass, 2026-10-08: printed channels' friction at
     * ks = 11 Ra in Colebrook without coupon data, regen.h): f, from it, sets the pressure drop and Norris's f/f0;
     * Dipprey and Sabersky keep the heat-transfer roughness ks with its own friction factor fh. Without it fh = f, the
     * earlier rule, bit for bit. */
    double fh = f;
    if (sp->ks_friction > 0.0) f = rg_friction(Re, sp->ks_friction / Dh);
    double Nu = sp->coolant_nu == 1 ? rg_nu_norris(Re, cp.pr, f)
              : sp->coolant_nu == 2 ? rg_nu_gnielinski(Re, cp.pr)
                                    : rg_nu_dipprey_sabersky(Re, cp.pr, fh, rr);
    if (sp->nu_factor > 0.0) Nu *= sp->nu_factor; /* the fourth pass's factor; 0 leaves the earlier rule untouched */
    double hc = Nu * cp.k / Dh;
    o->tc = tc, o->pc = pc, o->vel = V, o->re = Re, o->f = f, o->hc = hc;
    o->tsat = rg_tsat(sp->coolant, pc);
    if (sp->q_prescribed > 0) {
        o->q = sp->q_prescribed, o->hg = 0, o->taw = 0, o->twg = o->twc = 0;
        *Qlen = sp->q_prescribed * (sec->b + sec->w);
        return true;
    }
    RgGasPoint gpnt;
    rg_gas_at(sp->gas, st->area_ratio, st->supersonic, &gpnt);
    double taw = rg_taw(sp->gas, &gpnt), twg = 0.5 * (taw + tc), hg = 0.0;
    RgSectionResult r;
    RgHotModel model = st->hot > 0 ? (RgHotModel)(st->hot - 1) : sp->model;
    for (int k = 0; k < (model == RG_NU_CORRELATION ? 1 : 8); k++) {
        hg = model == RG_BARTZ ? rg_h_bartz(sp->gas, sp->Dt, sp->rc_throat, &gpnt, twg)
             : model == RG_FLAT_PLATE ? rg_h_flatplate(&gpnt, sp->x_origin + (st->sbl > 0 ? st->sbl : st->s), twg,
                                                       rg_taw(sp->gas, &gpnt))
                                      : rg_h_nu(sp->C, sp->mdot_gas, 2.0 * st->r, &gpnt);
        if (!rg_section_solve(sec, hg, taw, hc, tc, &r, err, errlen)) return false;
        if (fabs(r.twg_mean - twg) < 0.01) break;
        twg = r.twg_mean;
    }
    o->hg = hg, o->taw = taw, o->q = r.q_hg, o->twg = r.twg_max, o->twc = r.twc_max;
    *Qlen = r.Q;
    return true;
}

bool rg_march(const RgSpec *sp, RgStationOut *out, RgResult *res, char *err, size_t errlen)
{
    memset(res, 0, sizeof *res);
    if (sp->n < 2 || sp->nch < 1 || !(sp->mdot_cool > 0)) {
        seterr(err, errlen, "march: need two stations, channels and a coolant flow");
        return false;
    }
    int n = sp->n, step = sp->counterflow ? -1 : 1, i0 = sp->counterflow ? n - 1 : 0;
    double tc = sp->tin, pc = sp->pin, Qtot = 0.0;
    double Qi;
    if (!station_heat(sp, i0, tc, pc, &out[i0], &Qi, err, errlen)) return false;
    res->twg_max = out[i0].twg, res->twc_max = out[i0].twc, res->q_max = out[i0].q, res->boil_margin = out[i0].tsat - out[i0].twc;
    for (int i = i0; i + step >= 0 && i + step < n; i += step) {
        int j = i + step;
        double ds = fabs(sp->st[j].s - sp->st[i].s);
        int ni = sp->st[i].nch > 0 ? sp->st[i].nch : sp->nch, nj = sp->st[j].nch > 0 ? sp->st[j].nch : sp->nch;
        /* per channel: the flow and heat of station i's channels; where channels merge, energy is kept by using the
         * heat per unit length of all channels, Q n, over the total flow */
        double mch = sp->mdot_cool / ni;
        RgCoolProps ci;
        rg_coolant(sp->coolant, tc, pc, &ci);
        const RgSection *si = &sp->st[i].sec, *sj = &sp->st[j].sec;
        double Ai = si->b * si->h, Aj = sj->b * sj->h, Dhi = 2 * si->b * si->h / (si->b + si->h), Dhj = 2 * sj->b * sj->h / (sj->b + sj->h);
        /* predictor with station i's heat, corrector with the mean of both */
        double tp = tc + Qi * ds / (mch * ci.cp);
        RgCoolProps cj;
        if (!rg_coolant(sp->coolant, tp, pc, &cj)) cj = ci;
        double mchj = sp->mdot_cool / nj;
        double Vi = mch / (ci.rho * Ai), Vj = mchj / (cj.rho * Aj);
        double dpf = 0.5 * (out[i].f * ci.rho * Vi * Vi / (2 * Dhi) + out[i].f * cj.rho * Vj * Vj / (2 * Dhj)) * ds;
        double pp = pc - dpf - 0.5 * (cj.rho * Vj * Vj - ci.rho * Vi * Vi);
        if (!(pp > 1e4)) {
            seterr(err, errlen, "coolant pressure exhausted: the channels' pressure drop exceeds the inlet pressure");
            return false;
        }
        double Qj;
        if (!station_heat(sp, j, tp, pp, &out[j], &Qj, err, errlen)) return false;
        double cpm = 0.5 * (ci.cp + cj.cp);
        double tn = tc + 0.5 * (Qi * ni + Qj * nj) * ds / (sp->mdot_cool * cpm);
        RgCoolProps cn;
        if (!rg_coolant(sp->coolant, tn, pp, &cn)) cn = cj;
        double Vn = mchj / (cn.rho * Aj);
        double dpf2 = 0.5 * (out[i].f * ci.rho * Vi * Vi / (2 * Dhi) + out[j].f * cn.rho * Vn * Vn / (2 * Dhj)) * ds;
        double pn = pc - dpf2 - 0.5 * (cn.rho * Vn * Vn - ci.rho * Vi * Vi);
        if (!(pn > 1e4)) {
            seterr(err, errlen, "coolant pressure exhausted: the channels' pressure drop exceeds the inlet pressure");
            return false;
        }
        if (!station_heat(sp, j, tn, pn, &out[j], &Qj, err, errlen)) return false;
        Qtot += 0.5 * (Qi * ni + Qj * nj) * ds;
        tc = tn, pc = pn, Qi = Qj;
        res->twg_max = fmax(res->twg_max, out[j].twg);
        res->twc_max = fmax(res->twc_max, out[j].twc);
        res->q_max = fmax(res->q_max, out[j].q);
        res->boil_margin = fmin(res->boil_margin, out[j].tsat - out[j].twc);
    }
    res->dT = tc - sp->tin;
    res->dp = sp->pin - pc;
    res->Q = Qtot;
    return true;
}
