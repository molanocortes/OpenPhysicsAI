/* thermotest.c - verification of src/lab/propulsion/thermo against NASA CEA 3.3.4 (GOALS.md G19 step 1).
 *
 * The reference, validation/propulsion/cea_reference.json, was produced by CEA itself (tools/propulsion/cea_reference.py):
 * 150 rocket problems, LOX with ethanol, 75 % ethanol, methane, RP-1 and hydrogen at five mixture ratios each and
 * 5, 20 and 50 bar, shifting equilibrium and frozen at the chamber, exits at area ratios 4, 10 and 40. CEA was given
 * the same product list as the lab's solver. Criteria (written in GOALS.md before the first run):
 *   T1  chamber temperature, molecular weight, gamma_s, c* and Isp at the three area ratios within 0.1 % (equilibrium)
 *   T2  frozen Isp within 0.2 %
 *   T3  mole fractions above 1e-3 within 0.5 % (chamber, throat and exits, equilibrium)
 *   T4  frozen viscosity, conductivity and Prandtl number within 2 % (equilibrium runs, every point)
 *   T5  element balance to 1e-10 at every point
 *   T6  at the chamber, the Gibbs energy at the solution is below that of 100 random element-conserving perturbations
 * Usage: thermotest [reference.json] */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../src/core/json.h"
#include "../src/lab/propulsion/thermo.h"
#include "../src/lab/propulsion/thermo_data.h"

static int failures = 0;

static void check(const char *name, double worst, double limit, const char *what)
{
    bool ok = worst <= limit;
    printf("%s %-4s worst %.3e (limit %.1e) %s\n", ok ? "PASS" : "FAIL", name, worst, limit, what);
    if (!ok) failures++;
}

static double rel(double a, double b) { return fabs(a - b) / fabs(b); }

static double num_at(const JsonValue *pts, const char *key, int i)
{
    const JsonValue *v = json_at(json_get(pts, key), (size_t)i);
    return v && v->type == JSON_NUMBER ? v->u.number : NAN;
}

static double element_balance(const ThSystem *sys, const ThState *st)
{
    double worst = 0.0;
    for (int i = 0; i < sys->ne; i++) {
        double b = 0.0;
        for (int j = 0; j < sys->ns; j++) b += sys->a[j][i] * st->n[j];
        double r = fabs(b - sys->b0[i]) / sys->b0[i];
        if (r > worst) worst = r;
    }
    return worst;
}

/* 100 random perturbations in the null space of the element matrix; returns the number that lowered G */
static int gibbs_minimum(const ThSystem *sys, const ThState *st, unsigned *seed)
{
    int ns = sys->ns, ne = sys->ne, lower = 0;
    double G0 = th_gibbs(sys, st->n, st->T, st->P);
    for (int trial = 0; trial < 100; trial++) {
        double d[TH_MAXS], basis[TH_MAXE][TH_MAXS];
        for (int j = 0; j < ns; j++) d[j] = ((double)rand_r(seed) / RAND_MAX - 0.5) * st->n[j];
        /* Gram-Schmidt on the weighted element vectors, then remove their components from d */
        for (int i = 0; i < ne; i++) {
            for (int j = 0; j < ns; j++) basis[i][j] = sys->a[j][i];
            for (int k = 0; k < i; k++) {
                double dot = 0.0;
                for (int j = 0; j < ns; j++) dot += basis[i][j] * basis[k][j];
                for (int j = 0; j < ns; j++) basis[i][j] -= dot * basis[k][j];
            }
            double nrm = 0.0;
            for (int j = 0; j < ns; j++) nrm += basis[i][j] * basis[i][j];
            nrm = sqrt(nrm);
            for (int j = 0; j < ns; j++) basis[i][j] /= nrm;
        }
        for (int i = 0; i < ne; i++) {
            double dot = 0.0;
            for (int j = 0; j < ns; j++) dot += d[j] * basis[i][j];
            for (int j = 0; j < ns; j++) d[j] -= dot * basis[i][j];
        }
        double scale = 1e-3, n2[TH_MAXS];
        for (int j = 0; j < ns; j++)
            if (st->n[j] + scale * d[j] <= 0.0) scale = 0.5 * st->n[j] / fabs(d[j]);
        for (int j = 0; j < ns; j++) n2[j] = st->n[j] + scale * d[j];
        if (th_gibbs(sys, n2, st->T, st->P) < G0) lower++;
    }
    return lower;
}

int main(int argc, char **argv)
{
    const char *path = argc > 1 ? argv[1] : "validation/propulsion/cea_reference.json";
    JsonError jerr;
    JsonValue *root = json_read_file(path, 64u << 20, &jerr);
    if (!root) {
        fprintf(stderr, "thermotest: %s: %s\n", path, jerr.message);
        return 2;
    }
    const JsonValue *cases = json_get(root, "cases");
    double ae[3];
    if (!json_get_numbers(json_get(root, "area_ratios"), ae, 3)) {
        fprintf(stderr, "thermotest: area_ratios missing\n");
        return 2;
    }
    double w1 = 0, w2 = 0, w3 = 0, w4v = 0, w4k = 0, w4p = 0, w5 = 0;
    int gibbs_bad = 0, ncase = 0, neq = 0;
    char w1what[160] = "", w3what[160] = "", w4what[160] = "";
    unsigned seed = 12345;
    for (size_t c = 0; c < json_len(cases); c++) {
        const JsonValue *cs = json_at(cases, c);
        const JsonValue *rl = json_get(cs, "reactants"), *pts = json_get(cs, "points");
        const JsonValue *pl = json_get(json_get(root, "product_sets"), json_get_str(cs, "label", ""));
        bool frozen = json_get_bool(cs, "frozen", false);
        double pc = json_get_num(cs, "pc_bar", 0) * 1e5;
        ThReactant r[TH_MAXR];
        int nr = (int)json_len(rl);
        for (int k = 0; k < nr; k++) {
            const JsonValue *o = json_at(rl, (size_t)k);
            r[k] = (ThReactant){json_get_str(o, "name", ""), json_get_num(o, "mass_fraction", 0), json_get_num(o, "T", 0)};
        }
        /* renormalise the mass fractions to 1 within round-off of the JSON */
        double ws = 0;
        for (int k = 0; k < nr; k++) ws += r[k].mass_fraction;
        for (int k = 0; k < nr; k++) r[k].mass_fraction /= ws;
        const char *only[TH_MAXS];
        int nonly = (int)json_len(pl);
        for (int k = 0; k < nonly; k++) only[k] = json_str(json_at(pl, (size_t)k));
        ThSystem sys;
        char err[256];
        if (!th_system_init(&sys, r, nr, only, nonly, err, sizeof err)) {
            printf("FAIL setup %s: %s\n", json_get_str(cs, "label", "?"), err);
            failures++;
            continue;
        }
        ThRocket rk;
        if (!th_rocket(&sys, pc, frozen, ae, 3, NULL, 0, &rk, err, sizeof err)) {
            printf("FAIL rocket %s of %.2f pc %.0f %s: %s\n", json_get_str(cs, "label", "?"), json_get_num(cs, "of", 0),
                   pc / 1e5, frozen ? "frozen" : "eq", err);
            failures++;
            continue;
        }
        ncase++;
        const ThRocketPoint *P[5] = {&rk.chamber, &rk.throat, &rk.exit[0], &rk.exit[1], &rk.exit[2]};
        char tag[96];
        snprintf(tag, sizeof tag, "%s O/F %.2f %.0f bar %s", json_get_str(cs, "label", "?"), json_get_num(cs, "of", 0),
                 pc / 1e5, frozen ? "frozen" : "equilibrium");
        for (int p = 0; p < 5; p++) {
            double eb = element_balance(&sys, &P[p]->st);
            if (eb > w5) w5 = eb;
        }
        double cstar_ref = num_at(pts, "c_star", 0);
        if (!frozen) {
            neq++;
            double e[8] = {rel(rk.chamber.st.T, num_at(pts, "T", 0)), rel(rk.chamber.st.M * 1e3, num_at(pts, "M", 0)),
                           rel(rk.chamber.st.gamma_s, num_at(pts, "gamma_s", 0)), rel(rk.cstar, cstar_ref),
                           rel(rk.exit[0].isp, num_at(pts, "Isp", 2)), rel(rk.exit[1].isp, num_at(pts, "Isp", 3)),
                           rel(rk.exit[2].isp, num_at(pts, "Isp", 4)), 0};
            const char *names[7] = {"Tc", "M", "gamma_s", "c*", "Isp(4)", "Isp(10)", "Isp(40)"};
            for (int k = 0; k < 7; k++)
                if (e[k] > w1) {
                    w1 = e[k];
                    snprintf(w1what, sizeof w1what, "%s, %s", names[k], tag);
                }
            /* mole fractions */
            const JsonValue *mf = json_get(pts, "mole_fractions");
            for (int p = 0; p < 5; p++) {
                double sumn = P[p]->st.ntot;
                for (int j = 0; j < sys.ns; j++) {
                    const char *nm = th_species_data[sys.sp[j]].name;
                    const JsonValue *arr = json_get(mf, nm);
                    if (!arr) continue;
                    double ref = json_at(arr, (size_t)p)->u.number;
                    if (ref < 1e-3) continue;
                    double x = P[p]->st.n[j] / sumn, d = rel(x, ref);
                    if (d > w3) {
                        w3 = d;
                        snprintf(w3what, sizeof w3what, "%s at point %d, %s", nm, p, tag);
                    }
                }
            }
            /* transport at every point */
            for (int p = 0; p < 5; p++) {
                double v = rel(P[p]->st.mu, num_at(pts, "viscosity", p) * 1e-4);
                double kk = rel(P[p]->st.k_fr, num_at(pts, "conductivity_fr", p) * 0.1);
                double pr = rel(P[p]->st.pr_fr, num_at(pts, "Pr_fr", p));
                if (v > w4v) w4v = v;
                if (kk > w4k) w4k = kk;
                if (pr > w4p) {
                    w4p = pr;
                    snprintf(w4what, sizeof w4what, "point %d, %s", p, tag);
                }
            }
            /* Gibbs minimum at the chamber */
            if (gibbs_minimum(&sys, &rk.chamber.st, &seed) > 0) gibbs_bad++;
        } else {
            for (int p = 2; p < 5; p++) {
                double d = rel(P[p]->isp, num_at(pts, "Isp", p));
                if (d > w2) w2 = d;
            }
            double d = rel(rk.cstar, cstar_ref);
            if (d > w2) w2 = d;
        }
    }
    printf("thermotest: %d of %zu cases solved (%d equilibrium)\n", ncase, json_len(cases), neq);
    check("T1", w1, 1e-3, w1what);
    check("T2", w2, 2e-3, "frozen c* and Isp");
    check("T3", w3, 5e-3, w3what);
    check("T4v", w4v, 2e-2, "frozen viscosity");
    check("T4k", w4k, 2e-2, "frozen conductivity");
    check("T4p", w4p, 2e-2, w4what);
    check("T5", w5, 1e-10, "element balance");
    printf("%s T6   %d of %d chambers had a perturbation with lower Gibbs energy\n", gibbs_bad ? "FAIL" : "PASS",
           gibbs_bad, neq);
    if (gibbs_bad) failures++;
    if (ncase != (int)json_len(cases)) failures++;
    json_free(root);
    printf("thermotest: %s\n", failures ? "FAILED" : "all checks passed");
    return failures ? 1 : 0;
}
