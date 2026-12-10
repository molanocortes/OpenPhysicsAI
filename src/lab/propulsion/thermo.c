/* thermo.c - chemical equilibrium and the rocket problem (see thermo.h for the method and its sources). */
#include "thermo.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#include "thermo_data.h"

#define LN_TRACE (-18.420681) /* ln(1e-8): RP-1311's threshold between major and trace species */
#define LN_FLOOR (-92.0)      /* amounts below exp(-92) of the total are held there */

static void seterr(char *err, size_t n, const char *msg)
{
    if (err && n) snprintf(err, n, "%s", msg);
}

int th_find(const char *name)
{
    for (int i = 0; i < th_species_data_count; i++)
        if (strcmp(th_species_data[i].name, name) == 0) return i;
    return -1;
}

static const ThInterval *interval(const ThSpeciesData *d, double T)
{
    for (int k = 0; k < d->nint - 1; k++)
        if (T <= d->iv[k].thi) return &d->iv[k];
    return &d->iv[d->nint - 1]; /* past the last interval: extrapolate, as CEA does */
}

void th_species_thermo(int idx, double T, double *cp_R, double *h_RT, double *s_R)
{
    const ThSpeciesData *d = &th_species_data[idx];
    if (d->nint <= 0) {
        *cp_R = 0.0;
        *h_RT = d->hf / (TH_R * T);
        *s_R = 0.0;
        return;
    }
    const double *a = interval(d, T)->a, *b = interval(d, T)->b;
    double lnT = log(T), T2 = T * T, T3 = T2 * T, T4 = T3 * T;
    *cp_R = a[0] / T2 + a[1] / T + a[2] + a[3] * T + a[4] * T2 + a[5] * T3 + a[6] * T4;
    *h_RT = -a[0] / T2 + a[1] * lnT / T + a[2] + a[3] * T / 2.0 + a[4] * T2 / 3.0 + a[5] * T3 / 4.0 + a[6] * T4 / 5.0 +
            b[0] / T;
    *s_R = -a[0] / (2.0 * T2) - a[1] / T + a[2] * lnT + a[3] * T + a[4] * T2 / 2.0 + a[5] * T3 / 3.0 + a[6] * T4 / 4.0 +
           b[1];
}

bool th_reactant_enthalpy(int idx, double T, double *h, char *err, size_t errlen)
{
    const ThSpeciesData *d = &th_species_data[idx];
    if (d->nint <= 0) {
        if (fabs(T - d->tfixed) > 0.5) {
            char msg[160];
            snprintf(msg, sizeof msg, "%s is known only at %.2f K, not at %.2f K", d->name, d->tfixed, T);
            seterr(err, errlen, msg);
            return false;
        }
        *h = d->hf;
        return true;
    }
    if (T < d->iv[0].tlo - 1e-9 || T > d->iv[d->nint - 1].thi + 1e-9) {
        char msg[160];
        snprintf(msg, sizeof msg, "%s has data from %.1f to %.1f K, not at %.2f K", d->name, d->iv[0].tlo,
                 d->iv[d->nint - 1].thi, T);
        seterr(err, errlen, msg);
        return false;
    }
    double cp, hrt, s;
    th_species_thermo(idx, T, &cp, &hrt, &s);
    *h = hrt * TH_R * T;
    return true;
}

static int element_index(const ThSystem *sys, const char *el)
{
    for (int i = 0; i < sys->ne; i++)
        if (strcmp(sys->el[i], el) == 0) return i;
    return -1;
}

int th_pair(ThReactant out[2], const char *fuel, double T_fuel, const char *ox, double T_ox, double of_ratio)
{
    out[0] = (ThReactant){fuel, 1.0 / (1.0 + of_ratio), T_fuel};
    out[1] = (ThReactant){ox, of_ratio / (1.0 + of_ratio), T_ox};
    return 2;
}

bool th_system_init(ThSystem *sys, const ThReactant *reac, int nreac, const char *const *only, int nonly, char *err,
                    size_t errlen)
{
    memset(sys, 0, sizeof *sys);
    if (nreac < 1 || nreac > TH_MAXR) {
        seterr(err, errlen, "between 1 and 6 reactants");
        return false;
    }
    double wsum = 0.0;
    for (int r = 0; r < nreac; r++) {
        int idx = th_find(reac[r].name);
        if (idx < 0) {
            char msg[128];
            snprintf(msg, sizeof msg, "unknown reactant %s", reac[r].name);
            seterr(err, errlen, msg);
            return false;
        }
        if (!(reac[r].mass_fraction >= 0.0)) {
            seterr(err, errlen, "a reactant mass fraction is negative");
            return false;
        }
        wsum += reac[r].mass_fraction;
    }
    if (fabs(wsum - 1.0) > 1e-9) {
        seterr(err, errlen, "the reactant mass fractions do not add up to 1");
        return false;
    }
    for (int r = 0; r < nreac; r++) {
        int idx = th_find(reac[r].name);
        const ThSpeciesData *d = &th_species_data[idx];
        double mw = d->mw * 1e-3, mol = reac[r].mass_fraction / mw, h;
        if (!th_reactant_enthalpy(idx, reac[r].T, &h, err, errlen)) return false;
        sys->h0 += mol * h;
        for (int k = 0; k < 5 && d->el[k][0]; k++) {
            int e = element_index(sys, d->el[k]);
            if (e < 0) {
                if (sys->ne == TH_MAXE) {
                    seterr(err, errlen, "too many elements");
                    return false;
                }
                e = sys->ne++;
                snprintf(sys->el[e], sizeof sys->el[e], "%s", d->el[k]);
            }
            sys->b0[e] += mol * d->cnt[k];
        }
    }
    for (int i = 0; i < th_species_data_count; i++) {
        const ThSpeciesData *d = &th_species_data[i];
        if (d->phase != 0 || d->reactant_only || d->nint <= 0) continue;
        bool ok = true;
        for (int k = 0; k < 5 && d->el[k][0]; k++)
            if (element_index(sys, d->el[k]) < 0) ok = false;
        if (!ok) continue;
        if (only) {
            bool listed = false;
            for (int k = 0; k < nonly; k++)
                if (strcmp(only[k], d->name) == 0) listed = true;
            if (!listed) continue;
        }
        if (sys->ns == TH_MAXS) {
            seterr(err, errlen, "too many product species");
            return false;
        }
        int j = sys->ns++;
        sys->sp[j] = i;
        sys->mw[j] = d->mw * 1e-3;
        for (int k = 0; k < 5 && d->el[k][0]; k++) sys->a[j][element_index(sys, d->el[k])] += d->cnt[k];
        sys->tr_pure[j] = -1;
        for (int t = 0; t < th_transport_data_count; t++)
            if (th_transport_data[t].name2[0] == 0 && strcmp(th_transport_data[t].name, d->name) == 0)
                sys->tr_pure[j] = t;
    }
    if (only) {
        for (int k = 0; k < nonly; k++) {
            bool found = false;
            for (int j = 0; j < sys->ns; j++)
                if (strcmp(th_species_data[sys->sp[j]].name, only[k]) == 0) found = true;
            if (!found) {
                char msg[160];
                snprintf(msg, sizeof msg, "product %s is not a gas of these elements in the data", only[k]);
                seterr(err, errlen, msg);
                return false;
            }
        }
    }
    if (sys->ns == 0) {
        seterr(err, errlen, "no product species");
        return false;
    }
    return true;
}

/* Gaussian elimination with partial pivoting on a small dense system; false when singular */
static bool solve(int m, double A[][TH_MAXE + 2], double *rhs, double *x)
{
    double M[TH_MAXE + 2][TH_MAXE + 3];
    for (int i = 0; i < m; i++) {
        for (int k = 0; k < m; k++) M[i][k] = A[i][k];
        M[i][m] = rhs[i];
    }
    for (int c = 0; c < m; c++) {
        int p = c;
        for (int r = c + 1; r < m; r++)
            if (fabs(M[r][c]) > fabs(M[p][c])) p = r;
        if (fabs(M[p][c]) < 1e-300) return false;
        if (p != c)
            for (int k = 0; k <= m; k++) {
                double t = M[c][k];
                M[c][k] = M[p][k];
                M[p][k] = t;
            }
        for (int r = c + 1; r < m; r++) {
            double f = M[r][c] / M[c][c];
            if (f != 0.0)
                for (int k = c; k <= m; k++) M[r][k] -= f * M[c][k];
        }
    }
    for (int i = m - 1; i >= 0; i--) {
        double s = M[i][m];
        for (int k = i + 1; k < m; k++) s -= M[i][k] * x[k];
        x[i] = s / M[i][i];
    }
    return true;
}

/* per-species functions at T */
static void species_functions(const ThSystem *sys, double T, double *cp, double *h, double *s0)
{
    for (int j = 0; j < sys->ns; j++) th_species_thermo(sys->sp[j], T, &cp[j], &h[j], &s0[j]);
}

/* frozen properties and the bookkeeping fields of a state whose T, P and n are set */
static void finish_state(const ThSystem *sys, ThState *st)
{
    double cp[TH_MAXS], h[TH_MAXS], s0[TH_MAXS];
    species_functions(sys, st->T, cp, h, s0);
    double sumn = 0.0, H = 0.0, S = 0.0, CP = 0.0, lnP = log(st->P / TH_P0);
    for (int j = 0; j < sys->ns; j++) sumn += st->n[j];
    for (int j = 0; j < sys->ns; j++) {
        if (st->n[j] <= 0.0) continue;
        H += st->n[j] * h[j];
        S += st->n[j] * (s0[j] - log(st->n[j] / sumn) - lnP);
        CP += st->n[j] * cp[j];
    }
    st->ntot = sumn;
    st->h = H * TH_R * st->T;
    st->s = S * TH_R;
    st->M = 1.0 / sumn;
    st->rho = st->P / (sumn * TH_R * st->T);
    st->cp_fr = CP * TH_R;
    double cv = st->cp_fr - sumn * TH_R;
    st->gamma_fr = st->cp_fr / cv;
    st->a_fr = sqrt(st->gamma_fr * sumn * TH_R * st->T);
}

/* equilibrium derivatives, RP-1311 Tables 2.3 and 2.4 */
static bool equilibrium_derivatives(const ThSystem *sys, ThState *st)
{
    int ne = sys->ne, m = ne + 1;
    double cp[TH_MAXS], h[TH_MAXS], s0[TH_MAXS];
    species_functions(sys, st->T, cp, h, s0);
    double A[TH_MAXE + 2][TH_MAXE + 2] = {{0}}, rT[TH_MAXE + 2] = {0}, rP[TH_MAXE + 2] = {0};
    double xT[TH_MAXE + 2], xP[TH_MAXE + 2], bi[TH_MAXE] = {0}, aH[TH_MAXE] = {0};
    double sumn = 0.0, nH = 0.0, nCp = 0.0, nH2 = 0.0;
    for (int j = 0; j < sys->ns; j++) {
        double n = st->n[j];
        sumn += n;
        nH += n * h[j];
        nCp += n * cp[j];
        nH2 += n * h[j] * h[j];
        for (int i = 0; i < ne; i++) {
            bi[i] += sys->a[j][i] * n;
            aH[i] += sys->a[j][i] * n * h[j];
            for (int k = 0; k < ne; k++) A[i][k] += sys->a[j][i] * sys->a[j][k] * n;
        }
    }
    for (int i = 0; i < ne; i++) {
        A[i][ne] = bi[i];
        A[ne][i] = bi[i];
        rT[i] = -aH[i];
        rP[i] = bi[i];
    }
    A[ne][ne] = 0.0;
    rT[ne] = -nH;
    rP[ne] = sumn;
    if (!solve(m, A, rT, xT) || !solve(m, A, rP, xP)) return false;
    st->dlnV_dlnT = 1.0 + xT[ne];
    st->dlnV_dlnP = -1.0 + xP[ne];
    double cpR = nCp + nH2 + nH * xT[ne];
    for (int i = 0; i < ne; i++) cpR += aH[i] * xT[i];
    st->cp_eq = cpR * TH_R;
    double cv = st->cp_eq + sumn * TH_R * st->dlnV_dlnT * st->dlnV_dlnT / st->dlnV_dlnP;
    st->gamma_s = -(st->cp_eq / cv) / st->dlnV_dlnP;
    st->a_eq = sqrt(sumn * TH_R * st->T * st->gamma_s);
    return true;
}

double th_gibbs(const ThSystem *sys, const double *n, double T, double P)
{
    double cp[TH_MAXS], h[TH_MAXS], s0[TH_MAXS], sumn = 0.0, G = 0.0, lnP = log(P / TH_P0);
    species_functions(sys, T, cp, h, s0);
    for (int j = 0; j < sys->ns; j++) sumn += n[j];
    for (int j = 0; j < sys->ns; j++)
        if (n[j] > 0.0) G += n[j] * (h[j] - s0[j] + log(n[j] / sumn) + lnP);
    return G * TH_R * T;
}

bool th_equilibrium(const ThSystem *sys, ThProblem prob, double value, double P, ThState *st, char *err,
                    size_t errlen)
{
    int ns = sys->ns, ne = sys->ne;
    bool energy = prob != TH_TP;
    int m = ne + 1 + (energy ? 1 : 0);
    double T, lnn[TH_MAXS], lnN;
    if (!(P > 0.0)) {
        seterr(err, errlen, "pressure must be positive");
        return false;
    }
    if (st->ntot > 0.0) {
        T = prob == TH_TP ? value : st->T;
        lnN = log(st->ntot);
        for (int j = 0; j < ns; j++) lnn[j] = st->n[j] > 0.0 ? log(st->n[j]) : lnN + LN_FLOOR;
    } else {
        T = prob == TH_TP ? value : 3800.0;
        lnN = log(0.1);
        for (int j = 0; j < ns; j++) lnn[j] = log(0.1 / ns);
    }
    if (!(T > 0.0)) {
        seterr(err, errlen, "temperature must be positive");
        return false;
    }
    double lnP = log(P / TH_P0);
    double cp[TH_MAXS], h[TH_MAXS], s0[TH_MAXS], mu[TH_MAXS], n[TH_MAXS], dlnn[TH_MAXS];
    int iter;
    bool converged = false;
    for (iter = 0; iter < 400; iter++) {
        species_functions(sys, T, cp, h, s0);
        double sumn = 0.0;
        for (int j = 0; j < ns; j++) {
            n[j] = exp(lnn[j]);
            sumn += n[j];
        }
        for (int j = 0; j < ns; j++) mu[j] = h[j] - s0[j] + lnn[j] - lnN + lnP;
        double A[TH_MAXE + 2][TH_MAXE + 2] = {{0}}, rhs[TH_MAXE + 2] = {0}, x[TH_MAXE + 2] = {0};
        double bi[TH_MAXE] = {0};
        double nH = 0.0, nmu = 0.0, nHmu = 0.0, nCpH2 = 0.0, nS = 0.0, nSmu = 0.0, nCpHS = 0.0, S = 0.0;
        double Sj[TH_MAXS];
        for (int j = 0; j < ns; j++) {
            Sj[j] = s0[j] - (lnn[j] - lnN) - lnP;
            nH += n[j] * h[j];
            nmu += n[j] * mu[j];
            nHmu += n[j] * h[j] * mu[j];
            nCpH2 += n[j] * (cp[j] + h[j] * h[j]);
            nS += n[j] * Sj[j];
            nSmu += n[j] * Sj[j] * mu[j];
            nCpHS += n[j] * (cp[j] + h[j] * Sj[j]);
            S += n[j] * Sj[j];
            for (int i = 0; i < ne; i++) {
                double an = sys->a[j][i] * n[j];
                if (an == 0.0) continue;
                bi[i] += an;
                rhs[i] += an * mu[j];
                for (int k = 0; k < ne; k++) A[i][k] += an * sys->a[j][k];
                if (energy) {
                    A[i][ne + 1] += an * h[j];
                    A[ne + 1][i] += an * (prob == TH_HP ? h[j] : Sj[j]);
                }
            }
        }
        for (int i = 0; i < ne; i++) {
            A[i][ne] = bi[i];
            A[ne][i] = bi[i];
            rhs[i] += sys->b0[i] - bi[i];
        }
        A[ne][ne] = sumn - exp(lnN);
        rhs[ne] = exp(lnN) - sumn + nmu;
        if (energy) {
            A[ne][ne + 1] = nH;
            if (prob == TH_HP) {
                A[ne + 1][ne] = nH;
                A[ne + 1][ne + 1] = nCpH2;
                rhs[ne + 1] = value / (TH_R * T) - nH + nHmu;
            } else {
                A[ne + 1][ne] = nS;
                A[ne + 1][ne + 1] = nCpHS;
                rhs[ne + 1] = value / TH_R - S + exp(lnN) - sumn + nSmu;
            }
        }
        if (!solve(m, A, rhs, x)) {
            seterr(err, errlen, "singular equilibrium matrix");
            return false;
        }
        double dlnN = x[ne], dlnT = energy ? x[ne + 1] : 0.0;
        double big = fmax(5.0 * fabs(dlnT), 5.0 * fabs(dlnN)), lam2 = 1.0;
        for (int j = 0; j < ns; j++) {
            double d = -mu[j] + dlnN + h[j] * dlnT;
            for (int i = 0; i < ne; i++) d += sys->a[j][i] * x[i];
            dlnn[j] = d;
            double lx = lnn[j] - lnN;
            if (lx > LN_TRACE) {
                if (d > 0.0 && d > big) big = d;
            } else if (d >= 0.0 && d - dlnN != 0.0) {
                double l2 = fabs((-lx - 9.2103404) / (d - dlnN));
                if (l2 < lam2) lam2 = l2;
            }
        }
        double lam = 1.0;
        if (big > 2.0) lam = 2.0 / big;
        if (lam2 < lam) lam = lam2;
        /* convergence (RP-1311 (3.5), tightened): measured on the full Newton step */
        double worst = fabs(dlnN) * exp(lnN) / sumn;
        for (int j = 0; j < ns; j++) {
            double c = n[j] * fabs(dlnn[j]) / sumn;
            if (c > worst) worst = c;
        }
        double bal = 0.0, bmax = 0.0;
        for (int i = 0; i < ne; i++) {
            bal = fmax(bal, fabs(sys->b0[i] - bi[i]));
            bmax = fmax(bmax, sys->b0[i]);
        }
        lnN += lam * dlnN;
        if (energy) T *= exp(lam * dlnT);
        for (int j = 0; j < ns; j++) {
            lnn[j] += lam * dlnn[j];
            if (lnn[j] < lnN + LN_FLOOR) lnn[j] = lnN + LN_FLOOR;
        }
        if (worst < 1e-12 && fabs(dlnT) < 1e-12 && bal < 1e-12 * bmax && lam == 1.0 && iter > 0) {
            converged = true;
            break;
        }
    }
    if (!converged) {
        seterr(err, errlen, "equilibrium did not converge in 400 iterations");
        return false;
    }
    st->T = T;
    st->P = P;
    for (int j = 0; j < ns; j++) st->n[j] = exp(lnn[j]);
    for (int j = ns; j < TH_MAXS; j++) st->n[j] = 0.0;
    st->iterations = iter + 1;
    st->frozen = false;
    finish_state(sys, st);
    if (!equilibrium_derivatives(sys, st)) {
        seterr(err, errlen, "singular derivative matrix");
        return false;
    }
    return true;
}

bool th_frozen_tp(const ThSystem *sys, const ThState *comp, double T, double P, ThState *out)
{
    ThState st = *comp;
    st.T = T;
    st.P = P;
    st.frozen = true;
    finish_state(sys, &st);
    st.cp_eq = st.cp_fr;
    st.gamma_s = st.gamma_fr;
    st.a_eq = st.a_fr;
    st.dlnV_dlnT = 1.0;
    st.dlnV_dlnP = -1.0;
    st.iterations = 0;
    *out = st;
    return true;
}

bool th_frozen_sp(const ThSystem *sys, const ThState *comp, double s, double P, ThState *out, char *err, size_t errlen)
{
    ThState st;
    double T = comp->T;
    for (int it = 0; it < 100; it++) {
        th_frozen_tp(sys, comp, T, P, &st);
        double d = (s - st.s) / st.cp_fr;
        T *= exp(d);
        if (fabs(d) < 1e-14) {
            th_frozen_tp(sys, comp, T, P, out);
            out->iterations = it + 1;
            return true;
        }
    }
    seterr(err, errlen, "frozen isentrope did not converge");
    return false;
}

/* transport: CEA 3.3.4's mixing rules for the frozen viscosity and conductivity */
static double fit_eval(const ThFit *f, int nf, double T)
{
    int idx = 0;
    for (int i = 1; i < nf; i++)
        if (f[i].thi > 0.0 && T > f[i - 1].thi) idx = i;
    const double *c = f[idx].c;
    return exp(c[0] * log(T) + c[1] / T + c[2] / (T * T) + c[3]);
}

void th_transport(const ThSystem *sys, ThState *st)
{
    enum { MAXTR = 40 };
    int list[MAXTR], nm = 0, ns = sys->ns;
    double sumn = 0.0;
    for (int j = 0; j < ns; j++) sumn += st->n[j];
    /* species by abundance until 0.999999999 of the amount is covered (at most 40), as CEA selects them */
    bool used[TH_MAXS] = {false};
    double total = 0.0;
    while (nm < MAXTR && total < 0.999999999 * sumn) {
        int best = -1;
        for (int j = 0; j < ns; j++)
            if (!used[j] && (best < 0 || st->n[j] > st->n[best])) best = j;
        if (best < 0 || st->n[best] <= 0.0) break;
        used[best] = true;
        list[nm++] = best;
        total += st->n[best];
    }
    double T = st->T, xs[MAXTR], eta[MAXTR][MAXTR], cond[MAXTR], mw[MAXTR], cpR[MAXTR];
    const double viscns = 0.3125 * sqrt(1e5 * 1.3806580 / (M_PI * 6.0221367));
    for (int a = 0; a < nm; a++) {
        int j = list[a];
        xs[a] = st->n[j] / total;
        mw[a] = sys->mw[j] * 1e3;
        double h, s;
        th_species_thermo(sys->sp[j], T, &cpR[a], &h, &s);
        for (int b = 0; b < nm; b++) eta[a][b] = 0.0;
        cond[a] = 0.0;
        int t = sys->tr_pure[j];
        if (t >= 0) {
            const ThTransportData *d = &th_transport_data[t];
            if (d->nv > 0) eta[a][a] = fit_eval(d->v, d->nv, T);
            if (d->nc > 0) cond[a] = fit_eval(d->c, d->nc, T);
        }
    }
    /* binary interaction viscosities from the data */
    for (int t = 0; t < th_transport_data_count; t++) {
        const ThTransportData *d = &th_transport_data[t];
        if (d->name2[0] == 0) continue;
        int ia = -1, ib = -1;
        for (int a = 0; a < nm; a++) {
            const char *nm_a = th_species_data[sys->sp[list[a]]].name;
            if (strcmp(nm_a, d->name) == 0) ia = a;
            if (strcmp(nm_a, d->name2) == 0) ib = a;
        }
        if (ia >= 0 && ib >= 0) eta[ia][ib] = eta[ib][ia] = fit_eval(d->v, d->nv, T);
    }
    /* missing pure values: CEA's estimates */
    for (int a = 0; a < nm; a++) {
        if (eta[a][a] == 0.0) {
            double omega = log(50.0 * pow(mw[a], 4.6) / pow(T, 1.4));
            if (omega < 1.0) omega = 1.0;
            eta[a][a] = viscns * sqrt(mw[a] * T) / omega;
        }
        if (cond[a] == 0.0) cond[a] = eta[a][a] * 8314.51 * (0.00375 + 0.00132 * (cpR[a] - 2.5)) / mw[a];
    }
    /* missing unlike interactions: the rigid-sphere estimate */
    for (int a = 0; a < nm; a++)
        for (int b = a; b < nm; b++) {
            if (eta[a][b] == 0.0) eta[a][b] = eta[b][a];
            if (eta[b][a] == 0.0) eta[b][a] = eta[a][b];
            if (eta[a][b] == 0.0) {
                double ratio = sqrt(mw[b] / mw[a]);
                double e = 5.656854 * eta[a][a] * sqrt(mw[b] / (mw[a] + mw[b]));
                e /= pow(1.0 + sqrt(ratio * eta[a][a] / eta[b][b]), 2.0);
                eta[a][b] = eta[b][a] = e;
            }
        }
    double visc = 0.0, kfr = 0.0, cpx = 0.0;
    for (int a = 0; a < nm; a++) {
        double sv = 0.0, sc = 0.0;
        for (int b = 0; b < nm; b++) {
            double phi = 1.0, psi = 1.0;
            if (a != b) {
                phi = 2.0 * mw[b] * eta[a][a] / (eta[a][b] * (mw[a] + mw[b]));
                psi = phi * (1.0 + 2.41 * (mw[a] - mw[b]) * (mw[a] - 0.142 * mw[b]) / ((mw[a] + mw[b]) * (mw[a] + mw[b])));
            }
            sv += phi * xs[b];
            sc += psi * xs[b];
        }
        visc += eta[a][a] * xs[a] / sv;
        kfr += cond[a] * xs[a] / sc;
        cpx += cpR[a] * xs[a];
    }
    st->mu = visc * 1e-7;  /* micropoise to Pa s */
    st->k_fr = kfr * 1e-4; /* microwatt/(cm K) to W/(m K) */
    /* CEA's Prandtl number uses the specific heat of the transport species, per kg of the whole mixture */
    double cp_tr = cpx * TH_R * total;
    st->pr_fr = st->mu * cp_tr / st->k_fr;
}

/* the rocket problem */
static bool expand(const ThSystem *sys, const ThState *c, bool frozen, double P, ThState *st, char *err, size_t errlen)
{
    if (frozen) return th_frozen_sp(sys, c, c->s, P, st, err, errlen);
    return th_equilibrium(sys, TH_SP, c->s, P, st, err, errlen);
}

static void point(ThRocketPoint *pt, const ThState *c, const ThState *st, bool frozen, double mflux_t, double cstar)
{
    pt->st = *st;
    double dh = c->h - st->h;
    pt->u = dh > 0.0 ? sqrt(2.0 * dh) : 0.0;
    pt->mach = pt->u / (frozen ? st->a_fr : st->a_eq);
    pt->pc_p = c->P / st->P;
    pt->ae_at = pt->u > 0.0 ? mflux_t / (st->rho * pt->u) : 0.0;
    pt->cf = cstar > 0.0 ? pt->u / cstar : 0.0;
    pt->isp = pt->u;
    pt->isp_vac = pt->u > 0.0 ? pt->u + st->P / (st->rho * pt->u) : 0.0;
}

bool th_rocket(const ThSystem *sys, double pc, bool frozen, const double *ae, int nae, const double *pr, int npr,
               ThRocket *out, char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    if (nae + npr > TH_MAXX) {
        seterr(err, errlen, "too many exit points");
        return false;
    }
    out->pc = pc;
    out->frozen = frozen;
    ThState c = {0};
    if (!th_equilibrium(sys, TH_HP, sys->h0, pc, &c, err, errlen)) return false;
    th_transport(sys, &c);
    /* throat: u = a, solved for x = ln(pc/p) by secant steps from the isentropic estimate */
    double g = frozen ? c.gamma_fr : c.gamma_s;
    double x0 = g / (g - 1.0) * log((g + 1.0) / 2.0), x1 = x0 * 1.02, f0 = 0.0, f1 = 0.0;
    ThState t = c;
    for (int k = 0; k < 2; k++) {
        double x = k == 0 ? x0 : x1;
        if (!expand(sys, &c, frozen, pc * exp(-x), &t, err, errlen)) return false;
        double a = frozen ? t.a_fr : t.a_eq, u2 = 2.0 * (c.h - t.h);
        if (k == 0)
            f0 = (u2 - a * a) / (a * a);
        else
            f1 = (u2 - a * a) / (a * a);
    }
    int it;
    for (it = 0; it < 60; it++) {
        if (f1 == f0) break;
        double x2 = x1 - f1 * (x1 - x0) / (f1 - f0);
        x0 = x1;
        f0 = f1;
        x1 = x2;
        if (!expand(sys, &c, frozen, pc * exp(-x1), &t, err, errlen)) return false;
        double a = frozen ? t.a_fr : t.a_eq, u2 = 2.0 * (c.h - t.h);
        f1 = (u2 - a * a) / (a * a);
        if (fabs(f1) < 1e-13) break;
    }
    if (fabs(f1) > 1e-9) {
        seterr(err, errlen, "throat iteration did not converge");
        return false;
    }
    th_transport(sys, &t);
    double ut = sqrt(2.0 * (c.h - t.h)), mflux = t.rho * ut;
    out->cstar = pc / mflux;
    point(&out->chamber, &c, &c, frozen, mflux, out->cstar);
    point(&out->throat, &c, &t, frozen, mflux, out->cstar);
    out->throat.ae_at = 1.0;
    ThState prev = t;
    double xprev = x1;
    for (int k = 0; k < nae; k++) {
        double eps = ae[k];
        if (!(eps > 1.0)) {
            seterr(err, errlen, "a supersonic area ratio must exceed 1");
            return false;
        }
        /* initial estimate: perfect gas with the throat's exponent */
        double gt = frozen ? t.gamma_fr : t.gamma_s, M = 2.0;
        for (int i = 0; i < 100; i++) {
            double tt = 1.0 + 0.5 * (gt - 1.0) * M * M, e = 0.5 * (gt + 1.0) / (gt - 1.0);
            double ar = pow(2.0 / (gt + 1.0) * tt, e) / M;
            /* Newton on ln(ar) with d ln(ar)/dM = (M^2 - 1)/(M tt) */
            double step = (log(ar) - log(eps)) / ((M * M - 1.0) / (M * tt));
            M -= step;
            if (M < 1.0001) M = 1.0001;
            if (fabs(step) < 1e-12) break;
        }
        double xa = gt / (gt - 1.0) * log(1.0 + 0.5 * (gt - 1.0) * M * M);
        if (k > 0 && xprev > xa) xa = xprev; /* never start below the previous exit */
        double xb = xa * 1.01, fa, fb;
        ThState st = prev;
        if (!expand(sys, &c, frozen, pc * exp(-xa), &st, err, errlen)) return false;
        fa = log(mflux / (st.rho * sqrt(2.0 * (c.h - st.h)))) - log(eps);
        if (!expand(sys, &c, frozen, pc * exp(-xb), &st, err, errlen)) return false;
        fb = log(mflux / (st.rho * sqrt(2.0 * (c.h - st.h)))) - log(eps);
        for (it = 0; it < 80; it++) {
            if (fb == fa) break;
            double xc = xb - fb * (xb - xa) / (fb - fa);
            if (xc < 0.5 * xb) xc = 0.5 * xb;
            xa = xb;
            fa = fb;
            xb = xc;
            if (!expand(sys, &c, frozen, pc * exp(-xb), &st, err, errlen)) return false;
            fb = log(mflux / (st.rho * sqrt(2.0 * (c.h - st.h)))) - log(eps);
            if (fabs(fb) < 1e-13) break;
        }
        if (fabs(fb) > 1e-9) {
            seterr(err, errlen, "exit area-ratio iteration did not converge");
            return false;
        }
        th_transport(sys, &st);
        point(&out->exit[out->nexit++], &c, &st, frozen, mflux, out->cstar);
        prev = st;
        xprev = xb;
    }
    for (int k = 0; k < npr; k++) {
        ThState st = prev;
        if (!expand(sys, &c, frozen, pc / pr[k], &st, err, errlen)) return false;
        th_transport(sys, &st);
        point(&out->exit[out->nexit++], &c, &st, frozen, mflux, out->cstar);
    }
    return true;
}
