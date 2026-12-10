/* regentest.c - verification and validation of src/lab/propulsion/regen (GOALS.md G19 step 5; criteria written there
 * before the first run).
 *   R1  a channel network under a uniform heat flux with a constant-property liquid: the coolant rises by
 *       Q / (m cp) to 1e-10
 *   R2  the section solver on a plain wall (the channel spans the pitch): the heat flux equals the series of hot-gas
 *       film, wall and coolant film, (Taw - Tc) / (1/hg + t/k + 1/hc), to 1e-6
 *   R3  a rib with its base held at a temperature and an adiabatic tip: the heat through its flanks equals the fin's,
 *       sqrt(2 hc k w) (Tb - Tc) tanh(m h), m = sqrt(2 hc / (k w)), within 0.5 %
 *   R4  validation on the printed Inconel 718 nozzle of Fagherazzi et al. 2023 (validation/propulsion/fagherazzi2023.json):
 *       for the four bi-propellant tests, with Pizzarelli's C = 0.031 (not their calibrated value), the coolant
 *       temperature rise within 10 % of measured and the pressure drop within 25 %
 *   R5  (added before its first run, 2026-10-08) the coolant tables at states not in them
 *       (validation/propulsion/nist_coolant_check.json: isobars of 15 and 40 bar, temperatures midway between the
 *       tables' rows, at least 10 K below boiling): density and specific heat within 0.5 %, viscosity and conductivity
 *       within 1 % of the NIST WebBook's values; the saturation temperature within 0.2 K from 1 to 80 bar; water,
 *       methanol and n-dodecane
 *   R6  (added before its first run, 2026-10-08) the turbulent flat plate at Eckert's reference temperature against its
 *       closed form computed here (1e-12), and against Bartz on the divergent section of Fagherazzi's nozzle (test 57,
 *       wall 500 K, boundary layer from the first station): within a factor 1.5 beyond area ratio 1.5 (plausibility)
 *   R7  (added before its first run, 2026-10-08, for the AI loop's third pass, GOALS.md G19 step 9) the coolant side's
 *       options against closed forms computed here, apart from the library's code:
 *       R7a Gnielinski's smooth form, Nu = (f/8)(Re - 1000) Pr / (1 + 12.7 sqrt(f/8) (Pr^(2/3) - 1)) with Petukhov's
 *           smooth f = (0.790 ln Re - 1.64)^-2, at Re 4e3 to 1e6 and Pr 0.7 to 10 (the turbulent form; the laminar
 *           blend below Re 4000 is not part of it): within 1e-12 relative
 *       R7b Norris's capped form, Nu_G (f/f0)^(0.68 Pr^0.215), f0 Petukhov's smooth f, f/f0 held between 1 and 4, at
 *           the same states with f/f0 from 0.8 to 12 (below 1, inside, at the cap and past it): within 1e-12 relative
 *       R7c Colebrook's equation, 1/sqrt(f) = -2 log10(ks/(3.7 Dh) + 2.51/(Re sqrt(f))), solved here by bisection on
 *           1/sqrt(f), against the library's friction factor at Re 4e3 to 1e6 and ks/Dh 0 to 0.32 (the third pass's
 *           friction roughness reaches about 0.25): within 1e-12 relative
 *       R7d the options in the march, on a straight duct (2 by 2 mm channels, the test liquid, uniform heating) with the
 *           heat-transfer roughness 20 um and a friction roughness of 507 um: the coolant's pressure drop equals
 *           f (L / Dh) rho V^2 / 2 with R7c's f at the friction roughness (within 1e-10 relative); every station's
 *           coolant coefficient equals Nu k / Dh with Nu from the closed forms (option 2 smooth Gnielinski, option 1
 *           Norris with the friction roughness's f, option 0 Dipprey and Sabersky with the heat-transfer roughness and
 *           its own f, 5.19 ks+^0.2 Pr^0.44 - 8.48) within 1e-12 relative; and with the friction roughness left at 0
 *           the march equals, bit for bit, the one with it set to ks (the earlier rule of one roughness). (The code ran
 *           a second friction roughness, 100 um, with f/f0 inside Norris's cap, from its first run; this description
 *           names it after that run, 2026-10-08, the criteria unchanged.)
 * The exit status reports the verification checks (R1 to R3, R5 to R7); R4 compares with measurements, its verdict is
 * printed and kept on record in GOALS.md (its first run failed as written) without setting the status.
 * Usage: regentest [validation/propulsion/fagherazzi2023.json [validation/propulsion/nist_coolant_check.json]]
 *        regentest --analytic-only (R1-R3 only; no external reference files) */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../src/core/json.h"
#include "../src/lab/propulsion/regen.h"

static int failures = 0, validation_failures = 0;

static void check(const char *name, bool ok, const char *what, double a, double b)
{
    printf("%s %-4s %s: %.4e (limit %.1e)\n", ok ? "PASS" : "FAIL", name, what, a, b);
    if (!ok) failures++;
}

/* a comparison with measurements: printed, counted apart from the verification */
static void validate(const char *name, bool ok, const char *what, double a, double b)
{
    printf("%s %-4s (validation) %s: %.4e (limit %.1e)\n", ok ? "PASS" : "FAIL", name, what, a, b);
    if (!ok) validation_failures++;
}

/* R7's closed forms, written here from the correlations, not from regen.c */
static double r7_f_petukhov(double Re) { return 1.0 / pow(0.790 * log(Re) - 1.64, 2.0); }

static double r7_gnielinski(double Re, double Pr)
{
    double f = r7_f_petukhov(Re);
    return (f / 8.0) * (Re - 1000.0) * Pr / (1.0 + 12.7 * sqrt(f / 8.0) * (pow(Pr, 2.0 / 3.0) - 1.0));
}

static double r7_norris(double Re, double Pr, double f_rough)
{
    double ratio = f_rough / r7_f_petukhov(Re);
    if (ratio < 1.0) ratio = 1.0;
    if (ratio > 4.0) ratio = 4.0;
    return r7_gnielinski(Re, Pr) * pow(ratio, 0.68 * pow(Pr, 0.215));
}

/* Colebrook by bisection on x = 1/sqrt(f): g(x) = x + 2 log10(rr/3.7 + 2.51 x/Re) rises with x */
static double r7_colebrook(double Re, double rr)
{
    double lo = 0.1, hi = 50.0;
    for (int it = 0; it < 400; it++) {
        double mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) break;
        double g = mid + 2.0 * log10(rr / 3.7 + 2.51 * mid / Re);
        if (g > 0) hi = mid; else lo = mid;
    }
    double x = 0.5 * (lo + hi);
    return 1.0 / (x * x);
}

static double r7_dipprey_sabersky(double Re, double Pr, double rr)
{
    double f = r7_colebrook(Re, rr), s = sqrt(f / 8.0), ksp = Re * s * rr;
    return (f / 8.0) * Re * Pr / (1.0 + s * (5.19 * pow(ksp, 0.2) * pow(Pr, 0.44) - 8.48));
}

/* Inconel 718 conductivity, wrought (Special Metals SMC-045, as in src/ctl/materials.json, in718_lpbf) */
static const double IN718_TC[11] = {21.11, 93.33, 204.44, 315.56, 426.67, 537.78, 648.89, 760.0, 871.11, 982.22, 1093.33};
static const double IN718_K[11] = {11.11, 12.4, 14.13, 16.01, 17.74, 19.47, 21.2, 23.08, 24.95, 26.68, 28.27};

int main(int argc, char **argv)
{
    char err[256];
    /* R1 */
    {
        enum { NS = 11 };
        RgStation st[NS];
        RgStationOut out[NS];
        for (int i = 0; i < NS; i++) {
            memset(&st[i], 0, sizeof st[i]);
            st[i].x = st[i].s = 0.01 * i;
            st[i].r = 0.02;
            st[i].sec = (RgSection){.b = 1e-3, .h = 2e-3, .w = 1e-3, .t = 1e-3, .d = 1e-3, .k = 20.0};
        }
        RgSpec sp = {0};
        sp.n = NS, sp.st = st, sp.nch = 20, sp.coolant = RG_TESTFLUID, sp.mdot_cool = 0.2, sp.tin = 300, sp.pin = 2e6;
        sp.counterflow = true, sp.ks = 1e-5, sp.q_prescribed = 1.0e6;
        RgResult res;
        if (!rg_march(&sp, out, &res, err, sizeof err)) {
            printf("FAIL R1 %s\n", err);
            failures++;
        } else {
            double expect = 1.0e6 * 2e-3 * 20 * 0.1 / (0.2 * 4000.0);
            check("R1", fabs(res.dT / expect - 1) < 1e-10, "uniform heating, coolant rise against Q/(m cp) = 5 K", fabs(res.dT / expect - 1), 1e-10);
        }
    }
    /* R2 */
    {
        RgSection s = {.b = 2e-3, .h = 1e-3, .w = 0.0, .t = 1e-3, .d = 1e-3, .k = 20.0};
        RgSectionResult r;
        double hg = 5000, taw = 2000, hc = 20000, tc = 300;
        if (!rg_section_solve(&s, hg, taw, hc, tc, &r, err, sizeof err)) {
            printf("FAIL R2 %s\n", err);
            failures++;
        } else {
            double q = (taw - tc) / (1 / hg + s.t / s.k + 1 / hc);
            double e = fmax(fabs(r.q_hg / q - 1), fabs(r.twg_max - (taw - q / hg)) / (taw - tc));
            check("R2", e < 1e-6, "plain wall, heat flux and hot-wall temperature against the series resistances", e, 1e-6);
        }
    }
    /* R3 */
    {
        double w = 1e-3, h = 5e-3, k = 200.0, hc = 2000.0, tb = 400.0, tc = 300.0;
        RgSection s = {.b = 2e-3, .h = h, .w = w, .t = 1e-5, .d = 0.0, .k = k, .cell = 1.25e-5};
        RgSectionResult r;
        if (!rg_section_solve(&s, 0.0, tb, hc, tc, &r, err, sizeof err)) {
            printf("FAIL R3 %s\n", err);
            failures++;
        } else {
            double m = sqrt(2 * hc / (k * w)), q = sqrt(2 * hc * k * w) * (tb - tc) * tanh(m * h);
            double e = fabs(r.Q_rib_side / q - 1);
            check("R3", e < 5e-3, "rib with a held base, heat through its flanks against the fin", e, 5e-3);
        }
    }
    if (argc == 2 && strcmp(argv[1], "--analytic-only") == 0) {
        printf("SKIP R4 to R7: analytic-only subset; no measurement or coolant-table validation claimed\n");
        printf("regentest analytic R1-R3: %d failure(s)\n", failures);
        return failures ? 1 : 0;
    }
    /* R4 */
    const char *path = argc > 1 ? argv[1] : "validation/propulsion/fagherazzi2023.json";
    JsonError jerr;
    JsonValue *root = json_read_file(path, 1 << 20, &jerr);
    if (!root) {
        printf("FAIL R4 %s: %s\n", path, jerr.message);
        failures++;
    } else {
        const JsonValue *xs = json_get(root, "station_x_mm"), *rs = json_get(root, "r_mm"), *bs = json_get(root, "b_mm");
        const JsonValue *hs = json_get(root, "h_mm"), *ws = json_get(root, "w_mm");
        int n = (int)json_len(xs);
        double Dt = json_get_num(root, "throat_diameter_m", 0), rt = 0.5 * Dt;
        double cell = getenv("REGEN_CELL") ? atof(getenv("REGEN_CELL")) : 5e-5; /* grid study: 2.5e-5 changes dT by 0.1 % */
        RgStation *st = calloc((size_t)n, sizeof *st);
        RgStationOut *out = calloc((size_t)n, sizeof *out);
        double s = 0;
        for (int i = 0; i < n; i++) {
            st[i].x = json_at(xs, (size_t)i)->u.number * 1e-3;
            st[i].r = json_at(rs, (size_t)i)->u.number * 1e-3;
            if (i > 0) s += hypot(st[i].x - st[i - 1].x, st[i].r - st[i - 1].r);
            st[i].s = s;
            st[i].area_ratio = fmax((st[i].r / rt) * (st[i].r / rt), 1.0);
            st[i].supersonic = st[i].x > 0;
            RgSection sec = {.b = json_at(bs, (size_t)i)->u.number * 1e-3, .h = json_at(hs, (size_t)i)->u.number * 1e-3,
                             .w = json_at(ws, (size_t)i)->u.number * 1e-3, .t = json_get_num(root, "t_m", 0),
                             .d = json_get_num(root, "d_m", 0), .nkt = 11, .cell = cell};
            for (int k = 0; k < 11; k++) sec.kt_T[k] = IN718_TC[k] + 273.15, sec.kt_k[k] = IN718_K[k];
            st[i].sec = sec;
        }
        const JsonValue *tests = json_get(root, "tests");
        double wdT = 0, wdp = 0;
        printf("     test  p0 bar  eta   dT meas  dT C=.031  dT C=.0296  dp meas  dp model  peak q MW/m2  peak Twg K\n");
        for (size_t t = 0; t < json_len(tests); t++) {
            const JsonValue *T = json_at(tests, t);
            if (strcmp(json_get_str(T, "configuration", ""), "bi-propellant") != 0) continue;
            double mox = json_get_num(T, "mdot_ox_g_s", 0) * 1e-3, mfu = json_get_num(T, "mdot_fu_g_s", 0) * 1e-3;
            double mt = mox + mfu, p0 = json_get_num(T, "p0_bar", 0) * 1e5;
            ThReactant r[3] = {{"H2O2(L)", 0.915 * mox / mt, 298.15}, {"H2O(L)", 0.085 * mox / mt, 298.15}, {"Jet-A(L)", mfu / mt, 298.15}};
            ThSystem sys;
            if (!th_system_init(&sys, r, 3, NULL, 0, err, sizeof err) || !rg_match_cstar(&sys, p0, json_get_num(T, "eta_cstar", 1), err, sizeof err)) {
                printf("FAIL R4 thermochemistry: %s\n", err);
                failures++;
                continue;
            }
            static RgGasPath gp;
            if (!rg_gas_path(&sys, p0, 12.0, 3.0, &gp, err, sizeof err)) {
                printf("FAIL R4 gas path: %s\n", err);
                failures++;
                continue;
            }
            RgSpec sp = {0};
            if ((int)json_get_int(T, "id", 0) == 57) {
                /* R6: the flat plate against its closed form and against Bartz on the divergent section */
                double worst_cf = 0, lo_ratio = INFINITY, hi_ratio = 0;
                for (int i = 0; i < n; i++) {
                    if (!st[i].supersonic || st[i].area_ratio < 1.5) continue;
                    RgGasPoint pt;
                    if (!rg_gas_at(&gp, st[i].area_ratio, true, &pt)) continue;
                    double xbl = st[i].x - st[0].x, Tw = 500.0, taw = rg_taw(&gp, &pt);
                    double hf = rg_h_flatplate(&pt, xbl, Tw, taw);
                    double Ts = pt.T + 0.5 * (Tw - pt.T) + 0.22 * (taw - pt.T);
                    double rs = pt.rho * pt.T / Ts, ms = pt.mu * pow(Ts / pt.T, 0.6), Rex = rs * pt.u * xbl / ms;
                    double hc = 0.0296 / pow(Rex, 0.2) / pow(pt.pr, 2.0 / 3.0) * rs * pt.u * pt.cp;
                    worst_cf = fmax(worst_cf, fabs(hf / hc - 1.0));
                    double hb = rg_h_bartz(&gp, Dt, Dt, &pt, Tw), ratio = hf / hb;
                    lo_ratio = fmin(lo_ratio, ratio), hi_ratio = fmax(hi_ratio, ratio);
                }
                check("R6a", worst_cf < 1e-12, "flat plate against its closed form, worst relative", worst_cf, 1e-12);
                double wr = fmax(hi_ratio, 1.0 / lo_ratio);
                printf("     flat plate over Bartz on the divergent section: %.3f to %.3f\n", lo_ratio, hi_ratio);
                check("R6b", wr < 1.5, "flat plate against Bartz beyond area ratio 1.5, worst factor", wr, 1.5);
            }
            sp.n = n, sp.st = st, sp.nch = (int)json_get_int(root, "channels", 41), sp.gas = &gp, sp.model = RG_NU_CORRELATION;
            sp.Dt = Dt, sp.rc_throat = Dt, sp.mdot_gas = mt, sp.coolant = RG_WATER;
            sp.mdot_cool = json_get_num(T, "mdot_cool_g_s", 0) * 1e-3, sp.tin = 293.15, sp.pin = 30e5, sp.counterflow = true;
            sp.ks = json_get_num(root, "ks_m", 2e-5), sp.coolant_nu = 0;
            RgResult res, res2;
            sp.C = 0.031;
            if (!rg_march(&sp, out, &res, err, sizeof err)) {
                printf("FAIL R4 march: %s\n", err);
                failures++;
                continue;
            }
            sp.C = 0.0296;
            rg_march(&sp, out, &res2, err, sizeof err);
            double dTm = json_get_num(T, "dT_cool_k", 0), dpm = json_get_num(T, "dp_cool_bar", 0) * 1e5;
            printf("     %4d  %6.2f  %.2f  %7.2f  %9.2f  %10.2f  %7.2f  %8.2f  %12.2f  %10.1f\n", (int)json_get_int(T, "id", 0),
                   p0 / 1e5, json_get_num(T, "eta_cstar", 1), dTm, res.dT, res2.dT, dpm / 1e5, res.dp / 1e5, res.q_max / 1e6, res.twg_max);
            wdT = fmax(wdT, fabs(res.dT / dTm - 1));
            wdp = fmax(wdp, fabs(res.dp / dpm - 1));
        }
        validate("R4a", wdT < 0.10, "coolant temperature rise against Fagherazzi's measurements (C = 0.031), worst", wdT, 0.10);
        validate("R4b", wdp < 0.25, "coolant pressure drop against Fagherazzi's measurements, worst", wdp, 0.25);
        free(st);
        free(out);
        json_free(root);
    }
    /* R5 */
    {
        const char *cpath = argc > 2 ? argv[2] : "validation/propulsion/nist_coolant_check.json";
        JsonError cerr;
        JsonValue *croot = json_read_file(cpath, 1 << 22, &cerr);
        if (!croot) {
            printf("FAIL R5 %s: %s\n", cpath, cerr.message);
            failures++;
        } else {
            static const struct { const char *name; RgCoolant kind; } FL[3] = {
                {"water", RG_WATER}, {"methanol", RG_METHANOL}, {"dodecane", RG_DODECANE}};
            double w_rc = 0, w_mk = 0, w_ts = 0;
            const JsonValue *fluids = json_get(croot, "fluids");
            for (int f = 0; f < 3; f++) {
                const JsonValue *F = json_get(fluids, FL[f].name);
                double f_rc = 0, f_mk = 0, f_ts = 0, at_rc[2] = {0, 0}, at_mk[2] = {0, 0};
                int nstates = 0, nmissing = 0, nsat = 0;
                const JsonValue *isob = json_get(F, "isobars");
                for (size_t i = 0; i < json_len(isob); i++) {
                    const JsonValue *I = json_at(isob, i);
                    double p = json_get_num(I, "p_Pa", 0);
                    const JsonValue *ts = json_get(I, "tsat_K");
                    double tsat = ts && ts->type == JSON_NUMBER ? ts->u.number : INFINITY;
                    const JsonValue *rows = json_get(I, "rows");
                    for (size_t r = 0; r < json_len(rows); r++) {
                        const JsonValue *R = json_at(rows, r);
                        double v[5];
                        for (int c = 0; c < 5; c++) v[c] = json_at(R, (size_t)c)->u.number;
                        if (v[0] > tsat - 10.0) continue;
                        RgCoolProps cp;
                        nstates++;
                        if (!rg_coolant(FL[f].kind, v[0], p, &cp)) {
                            nmissing++;
                            f_rc = fmax(f_rc, 1.0);
                            continue;
                        }
                        double erc = fmax(fabs(cp.rho / v[1] - 1), fabs(cp.cp / v[2] - 1));
                        double emk = fmax(fabs(cp.mu / v[3] - 1), fabs(cp.k / v[4] - 1));
                        if (erc > f_rc) f_rc = erc, at_rc[0] = v[0], at_rc[1] = p;
                        if (emk > f_mk) f_mk = emk, at_mk[0] = v[0], at_mk[1] = p;
                    }
                }
                const JsonValue *sat = json_get(F, "saturation_T_K_p_Pa");
                for (size_t i = 0; i < json_len(sat); i++) {
                    const JsonValue *S = json_at(sat, i);
                    double T = json_at(S, 0)->u.number, p = json_at(S, 1)->u.number;
                    f_ts = fmax(f_ts, fabs(rg_tsat(FL[f].kind, p) - T));
                    nsat++;
                }
                printf("     %-8s %3d liquid states (%d outside the tables): rho, cp worst %.2e (%.1f K, %.0f bar); mu, k worst "
                       "%.2e (%.1f K, %.0f bar); %3d saturation states: worst %.3f K\n", FL[f].name, nstates, nmissing, f_rc,
                       at_rc[0], at_rc[1] / 1e5, f_mk, at_mk[0], at_mk[1] / 1e5, nsat, f_ts);
                w_rc = fmax(w_rc, f_rc), w_mk = fmax(w_mk, f_mk), w_ts = fmax(w_ts, f_ts);
            }
            check("R5a", w_rc < 5e-3, "coolant density and specific heat off the tables' states, worst relative", w_rc, 5e-3);
            check("R5b", w_mk < 1e-2, "coolant viscosity and conductivity off the tables' states, worst relative", w_mk, 1e-2);
            check("R5c", w_ts < 0.2, "saturation temperature off the tables' states, worst (K)", w_ts, 0.2);
            json_free(croot);
        }
    }
    /* R7 */
    {
        static const double RE[7] = {4000.0, 1.0e4, 3.0e4, 76080.0, 1.0e5, 3.0e5, 1.0e6};
        static const double PR[4] = {0.7, 2.0, 5.66, 10.0};
        static const double RATIO[7] = {0.8, 1.0, 1.5, 2.5, 4.0, 6.0, 12.0};
        static const double RR[7] = {0.0, 1.0e-3, 0.01, 0.05, 0.1, 0.25, 0.32};
        double wa = 0, wb = 0, wc = 0, w76 = 0;
        for (int i = 0; i < 7; i++) {
            /* information, not judged: Gnielinski's 1976 print of the smooth f, (1.82 log10 Re - 1.64)^-2, against
             * Petukhov's (0.790 ln Re - 1.64)^-2 that the library and R7a use */
            w76 = fmax(w76, fabs(pow(1.82 * log10(RE[i]) - 1.64, -2.0) / r7_f_petukhov(RE[i]) - 1.0));
            for (int j = 0; j < 4; j++) {
                wa = fmax(wa, fabs(rg_nu_gnielinski(RE[i], PR[j]) / r7_gnielinski(RE[i], PR[j]) - 1.0));
                for (int k = 0; k < 7; k++) {
                    double fr = RATIO[k] * r7_f_petukhov(RE[i]);
                    wb = fmax(wb, fabs(rg_nu_norris(RE[i], PR[j], fr) / r7_norris(RE[i], PR[j], fr) - 1.0));
                }
            }
            for (int k = 0; k < 7; k++) wc = fmax(wc, fabs(rg_friction(RE[i], RR[k]) / r7_colebrook(RE[i], RR[k]) - 1.0));
        }
        check("R7a", wa < 1e-12, "smooth Gnielinski against its closed form, worst relative", wa, 1e-12);
        check("R7b", wb < 1e-12, "Norris capped at f/f0 = 4 against its closed form, worst relative", wb, 1e-12);
        check("R7c", wc < 1e-12, "Colebrook's friction factor against the equation solved by bisection, worst relative", wc, 1e-12);
        printf("     (information) Gnielinski's printed smooth f, 1.82 log10 Re, against Petukhov's 0.790 ln Re: within %.2e\n", w76);
        /* R7d: the options in the march */
        enum { NS = 11 };
        RgStation st[NS];
        RgStationOut out[NS], out0[NS];
        for (int i = 0; i < NS; i++) {
            memset(&st[i], 0, sizeof st[i]);
            st[i].x = st[i].s = 0.01 * i;
            st[i].r = 0.02;
            st[i].sec = (RgSection){.b = 2e-3, .h = 2e-3, .w = 1e-3, .t = 1e-3, .d = 1e-3, .k = 20.0};
        }
        const double KS = 20e-6, nch = 20, mdot = 0.8, L = 0.1, Dh = 2e-3, A = 4e-6;
        const RgCoolProps *tf = &rg_testfluid;
        double V = mdot / nch / (tf->rho * A), Re = tf->rho * V * Dh / tf->mu, Pr = tf->pr;
        double worst_dp = 0, worst_hc = 0;
        bool same = true, ran = true, ds_form = Re >= 4000.0 && Re * sqrt(r7_colebrook(Re, KS / Dh) / 8.0) * KS / Dh >= 5.0;
        static const double KSF[2] = {507e-6, 100e-6}; /* the third pass's friction roughness; one with f/f0 below the cap */
        for (int opt = 0; opt < 3; opt++) {
            RgSpec sp = {0};
            sp.n = NS, sp.st = st, sp.nch = (int)nch, sp.coolant = RG_TESTFLUID, sp.mdot_cool = mdot, sp.tin = 300, sp.pin = 2e6;
            sp.counterflow = true, sp.ks = KS, sp.q_prescribed = 1.0e6, sp.coolant_nu = opt;
            for (int m = 0; m < 2; m++) {
                sp.ks_friction = KSF[m];
                RgResult res;
                if (!rg_march(&sp, out, &res, err, sizeof err)) {
                    printf("FAIL R7d march: %s\n", err);
                    ran = false;
                    continue;
                }
                double f = r7_colebrook(Re, KSF[m] / Dh), dp = f * (L / Dh) * 0.5 * tf->rho * V * V;
                worst_dp = fmax(worst_dp, fabs(res.dp / dp - 1.0));
                double nu = opt == 2 ? r7_gnielinski(Re, Pr) : opt == 1 ? r7_norris(Re, Pr, f) : r7_dipprey_sabersky(Re, Pr, KS / Dh);
                for (int i = 0; i < NS; i++) worst_hc = fmax(worst_hc, fabs(out[i].hc / (nu * tf->k / Dh) - 1.0));
            }
            /* the default: no friction roughness is the earlier rule, ks for both */
            RgResult r0, r1;
            sp.ks_friction = 0.0;
            bool a = rg_march(&sp, out0, &r0, err, sizeof err);
            sp.ks_friction = KS;
            bool b = rg_march(&sp, out, &r1, err, sizeof err);
            if (!a || !b || memcmp(out0, out, sizeof out) != 0 || memcmp(&r0, &r1, sizeof r0) != 0) same = false;
        }
        printf("     R7d duct: V %.3f m/s, Re %.1f, Pr %.4f, Dipprey and Sabersky's form applies: %s\n", V, Re, Pr, ds_form ? "yes" : "no");
        check("R7d", ran && ds_form && worst_dp < 1e-10, "the march's pressure drop with the friction roughness, worst relative", worst_dp, 1e-10);
        check("R7d", ran && worst_hc < 1e-12, "the march's coolant coefficient by each Nusselt option, worst relative", worst_hc, 1e-12);
        check("R7d", same, "no friction roughness equals ks for both, bit for bit (1 = yes)", same ? 1.0 : 0.0, 1.0);
    }
    printf("regentest: verification %s; validation against measurements: %s\n", failures ? "FAILED" : "passed",
           validation_failures ? "failed, on record in GOALS.md G19 step 5" : "passed");
    return failures ? 1 : 0;
}
