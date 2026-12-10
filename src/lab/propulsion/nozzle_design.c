/* nozzle_design.c - see nozzle_design.h and docs/lab/nozzle-design.md */
#include "nozzle_design.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "moc.h"
#include "thermo.h"
#include "thermo_data.h"

#define G0 9.80665 /* m/s^2, standard gravity (Isp in seconds) */

/* ---- gases ---- */

typedef struct NdGas {
    const char *names[3];  /* accepted names, lower case */
    const char *species;   /* NASA Glenn thermo_data.c name */
    const char *transport; /* thermo_data.c transport record, or NULL for Sutherland's law of air */
    bool antoine;
    double A, B, C, tlo, thi; /* log10(p / bar) = A - B / (T / K + C), measured from tlo to thi K */
    const char *antoine_source;
    /* a second relation, preferred where it holds (a narrower range measured more closely) */
    double A2, B2, C2, tlo2, thi2;
    const char *antoine_source2;
} NdGas;

static const NdGas GASES[] = {
    {{"n2", "nitrogen", NULL}, "N2", "N2", true, 3.7362, 264.651, -6.788, 63.14, 126.0,
     "NIST Chemistry WebBook (SRD 69), nitrogen, phase-change data: Antoine coefficients fitted by NIST to Edejer and "
     "Thodos 1967, liquid-vapour, 63.14 to 126 K",
     3.63792, 257.877, -6.344, 63.14, 78.0,
     "NIST Chemistry WebBook (SRD 69), nitrogen, phase-change data: Antoine coefficients fitted by NIST to Moussa, "
     "Muijlwijk et al. 1966, liquid-vapour, 63.14 to 78 K"},
    {{"co2", "carbon dioxide", NULL}, "CO2", "CO2", true, 6.81228, 1301.679, -3.494, 154.26, 195.89,
     "NIST Chemistry WebBook (SRD 69), carbon dioxide, phase-change data: Antoine coefficients fitted by NIST to Giauque "
     "and Egan 1937, solid-vapour (sublimation), 154.26 to 195.89 K; triple point 216.58 K, 5.185 bar",
     0, 0, 0, 0, 0, NULL},
    {{"ar", "argon", NULL}, "Ar", "Ar", true, 3.29555, 215.24, -22.233, 83.78, 150.72,
     "NIST Chemistry WebBook (SRD 69), argon, phase-change data: Antoine coefficients fitted by NIST to Drii and "
     "Rabinovich 1966, 83.78 to 150.72 K",
     0, 0, 0, 0, 0, NULL},
    {{"he", "helium", NULL}, "He", "He", false, 0, 0, 0, 0, 0, NULL, 0, 0, 0, 0, 0, NULL},
    {{"air", NULL, NULL}, "Air", NULL, false, 0, 0, 0, 0, 0, NULL, 0, 0, 0, 0, 0, NULL},
};
enum { NGAS = sizeof GASES / sizeof GASES[0] };

static const NdGas *gas_find(const char *name)
{
    char low[32];
    size_t i = 0;
    for (; name[i] && i < sizeof low - 1; i++) low[i] = (char)tolower((unsigned char)name[i]);
    low[i] = 0;
    for (int k = 0; k < NGAS; k++)
        for (int j = 0; j < 3 && GASES[k].names[j]; j++)
            if (!strcmp(GASES[k].names[j], low)) return &GASES[k];
    return NULL;
}

bool nd_saturation_K(const char *gas, double p_Pa, double *T_K, bool *in_range, const char **source)
{
    const NdGas *gs = gas_find(gas);
    if (!gs || !gs->antoine || p_Pa <= 0) return false;
    double lp = log10(p_Pa / 1e5);
    if (gs->antoine_source2 && lp < gs->A2) {
        double T2 = gs->B2 / (gs->A2 - lp) - gs->C2;
        if (T2 >= gs->tlo2 && T2 <= gs->thi2) {
            *T_K = T2;
            *in_range = true;
            *source = gs->antoine_source2;
            return true;
        }
    }
    if (lp >= gs->A) return false;
    *T_K = gs->B / (gs->A - lp) - gs->C;
    *in_range = *T_K >= gs->tlo && *T_K <= gs->thi;
    *source = gs->antoine_source;
    return true;
}

/* dynamic viscosity, Pa s; *note says where it came from and whether T was inside the fit */
static double viscosity(const NdGas *gs, double T, char *note, size_t cap)
{
    if (!gs->transport) { /* Sutherland's law for air: White, Viscous Fluid Flow, 3rd ed. 2006, Table 1-2 */
        snprintf(note, cap, "Sutherland's law for air (mu0 1.716e-5 Pa s at 273 K, S 111 K; White, Viscous Fluid Flow, "
                            "3rd ed., 2006, Table 1-2)%s", T < 170 || T > 1900 ? ", outside its 170 to 1900 K range" : "");
        return 1.716e-5 * pow(T / 273.0, 1.5) * (273.0 + 111.0) / (T + 111.0);
    }
    for (int i = 0; i < th_transport_data_count; i++) {
        const ThTransportData *d = &th_transport_data[i];
        if (strcmp(d->name, gs->transport) || d->name2[0]) continue;
        int k = 0;
        while (k < d->nv - 1 && T > d->v[k].thi) k++;
        bool in = T >= d->v[0].tlo && T <= d->v[d->nv - 1].thi;
        const double *c = d->v[k].c;
        snprintf(note, cap, "NASA Glenn transport fit of %s (Svehla, NASA TM-4647; thermo_data.c)%s", gs->transport,
                 in ? "" : ", extrapolated outside its temperature range");
        return 1e-7 * exp(c[0] * log(T) + c[1] / T + c[2] / (T * T) + c[3]);
    }
    snprintf(note, cap, "no viscosity data");
    return NAN;
}

/* ---- closed forms ---- */

double nd_mdot_choked(double p0, double T0, double g, double R, double At)
{
    return p0 * At / sqrt(R * T0) * sqrt(g) * pow(2.0 / (g + 1.0), (g + 1.0) / (2.0 * (g - 1.0)));
}

double nd_cd_kliegel_levine(double g, double R)
{
    double s = 1.0 + R;
    return 1.0 - (g + 1.0) / (s * s) *
                     (1.0 / 96.0 - (8.0 * g - 27.0) / (2304.0 * s) + (754.0 * g * g - 757.0 * g + 3633.0) / (276480.0 * s * s));
}

double nd_cd_hall(double g, double R)
{
    return 1.0 - (g + 1.0) / (R * R) *
                     (1.0 / 96.0 - (8.0 * g + 21.0) / (2304.0 * R) + (754.0 * g * g + 2123.0 * g + 2553.0) / (552960.0 * R * R));
}

double nd_divergence_conical(double a) { return 0.5 * (1.0 + cos(a)); }

double nd_schmucker_psep_pa(double M) { return pow(1.88 * M - 1.0, -0.64); }

/* ---- helpers ---- */

static bool fail(char *err, size_t n, const char *fmt, const char *a)
{
    snprintf(err, n, fmt, a ? a : "");
    return false;
}

typedef struct Pts {
    double *x, *r;
    int n, cap;
} Pts;

static void pts_add(Pts *p, double x, double r)
{
    if (p->n > 0 && x <= p->x[p->n - 1] + 1e-9 * fabs(r)) return; /* axial strictly increasing */
    if (p->n == p->cap) {
        p->cap = p->cap ? 2 * p->cap : 128;
        p->x = realloc(p->x, sizeof(double) * (size_t)p->cap);
        p->r = realloc(p->r, sizeof(double) * (size_t)p->cap);
    }
    p->x[p->n] = x, p->r[p->n] = r, p->n++;
}

static JsonValue *labelled(double value, const char *key, const char *model, const char *source)
{
    JsonValue *o = json_object();
    json_set_number(o, key, value);
    json_set_string(o, "model", model);
    if (source) json_set_string(o, "source", source);
    return o;
}

/* the boundary layer on the divergent wall as a flat plate of the wall's length at the exit's edge state */
typedef struct Bl {
    bool ok;
    double T_ref, mu_ref, Re, theta, dF;
    bool turbulent;
    char mu_note[200];
} Bl;

static Bl boundary_layer(const NdGas *gs, double R, double Te, double pe, double ue, double Me, double Tw, double L, double re)
{
    Bl b = {0};
    if (!gs) return b;
    b.T_ref = Te * (1.0 + 0.032 * Me * Me + 0.58 * (Tw / Te - 1.0)); /* Eckert's reference temperature */
    b.mu_ref = viscosity(gs, b.T_ref, b.mu_note, sizeof b.mu_note);
    if (!(b.mu_ref > 0)) return b;
    double rho_e = pe / (R * Te), rho_ref = pe / (R * b.T_ref);
    b.Re = rho_ref * ue * L / b.mu_ref;
    b.turbulent = b.Re > 5e5;
    b.theta = rho_ref / rho_e * (b.turbulent ? 0.036 * L * pow(b.Re, -0.2) : 0.664 * L / sqrt(b.Re));
    b.dF = 2.0 * M_PI * re * rho_e * ue * ue * b.theta;
    b.ok = true;
    return b;
}

static const char *const KEYS[] = {"gas", "p0_Pa", "T0_K", "pa_Pa", "thrust_N", "throat_diameter_m", "expansion",
                                   "contour", "throat_curvature_ratio", "convergent", "wall_roughness",
                                   "wall_temperature_K", NULL};

static JsonValue *nd_design_at(const JsonValue *rq, char *err, size_t errlen)
{
    if (!rq || rq->type != JSON_OBJECT) return fail(err, errlen, "the request must be a JSON object%s", NULL), NULL;
    for (size_t i = 0; i < json_len(rq); i++) {
        const char *k = json_key_at(rq, i);
        bool known = false;
        for (int j = 0; KEYS[j]; j++) known |= !strcmp(k, KEYS[j]);
        if (!known) return fail(err, errlen, "unknown key %s", k), NULL;
    }
    /* the gas */
    const JsonValue *gv = json_get(rq, "gas");
    const NdGas *gs = NULL;
    double g = 0, R = 0;
    const char *gamma_source = NULL, *gname = NULL;
    char gsrc[300];
    double data_tlo = 0;
    int sidx = -1;
    if (gv && gv->type == JSON_STRING) {
        gname = json_str(gv);
        gs = gas_find(gname);
        if (!gs) return fail(err, errlen, "gas %s is not in the table (N2, air, He, CO2, Ar); give {\"gamma\", "
                                          "\"gas_constant_J_kgK\"} instead", gname), NULL;
        sidx = th_find(gs->species);
        if (sidx < 0) return fail(err, errlen, "species %s missing from thermo_data.c", gs->species), NULL;
        R = TH_R / (th_species_data[sidx].mw * 1e-3);
        data_tlo = th_species_data[sidx].iv[0].tlo;
    } else if (gv && gv->type == JSON_OBJECT) {
        g = json_get_num(gv, "gamma", 0);
        R = json_get_num(gv, "gas_constant_J_kgK", 0);
        gname = json_get_str(gv, "name", "given gas");
        if (!(g > 1.0 && g < 2.0) || !(R > 0)) return fail(err, errlen, "gas: gamma between 1 and 2 and gas_constant_J_kgK above 0%s", NULL), NULL;
        gamma_source = "given";
        if (json_get_str(gv, "name", NULL)) gs = gas_find(gname); /* its vapour pressure and viscosity, if known */
    } else
        return fail(err, errlen, "gas: a name (N2, air, He, CO2, Ar) or {\"gamma\", \"gas_constant_J_kgK\"}%s", NULL), NULL;

    double p0 = json_get_num(rq, "p0_Pa", 0), T0 = json_get_num(rq, "T0_K", 0), pa = json_get_num(rq, "pa_Pa", -1);
    if (!(p0 > 0) || !(T0 > 0) || !(pa >= 0) || pa >= p0)
        return fail(err, errlen, "p0_Pa and T0_K above 0, pa_Pa from 0 to below p0_Pa%s", NULL), NULL;
    if (sidx >= 0) {
        double cpR, hRT, sR;
        th_species_thermo(sidx, T0, &cpR, &hRT, &sR);
        g = cpR / (cpR - 1.0);
        snprintf(gsrc, sizeof gsrc, "cp of %s at T0 from NASA Glenn's coefficients (McBride, Zehe and Gordon, NASA "
                                    "TP-2002-211556; thermo_data.c)%s", gs->species,
                 T0 < data_tlo ? ", T0 below the data's range" : "");
        gamma_source = gsrc;
    }

    /* the throat's curvature and the contour */
    double rcd = json_get_num(rq, "throat_curvature_ratio", 1.5);
    bool rc_default = !json_get(rq, "throat_curvature_ratio");
    if (!(rcd > 0)) return fail(err, errlen, "throat_curvature_ratio above 0%s", NULL), NULL;
    const JsonValue *cv = json_get(rq, "contour");
    const char *ctype = json_get_str(cv, "type", "");
    bool bell = !strcmp(ctype, "bell");
    double alpha = 0, lfrac = 1.0;
    int nchar = (int)json_get_num(cv, "characteristics", 60); /* 120 took about 55 s on the Mac, 22 s on the node */
    if (!strcmp(ctype, "conical")) {
        alpha = json_get_num(cv, "half_angle_deg", 0) * M_PI / 180.0;
        if (!(alpha > 0 && alpha < 45.0 * M_PI / 180.0)) return fail(err, errlen, "contour.half_angle_deg between 0 and 45%s", NULL), NULL;
    } else if (bell) {
        lfrac = json_get_num(cv, "length_fraction", 1.0);
        if (!(lfrac >= 0.3 && lfrac <= 1.0)) return fail(err, errlen, "contour.length_fraction from 0.3 to 1%s", NULL), NULL;
        if (rcd < 1.5) return fail(err, errlen, "a bell starts from Sauer's transonic line, which needs throat_curvature_ratio of at least 1.5%s", NULL), NULL;
        if (nchar < 30 || nchar > 400) return fail(err, errlen, "contour.characteristics from 30 to 400%s", NULL), NULL;
    } else if (!strcmp(ctype, "rao")) {
        return fail(err, errlen, "a Rao thrust-optimised parabola needs the published initial and exit wall angles (Rao 1958; "
                                 "Huzel and Huang's charts), which this tool does not hold as sourced data: use bell with "
                                 "length_fraction for a truncated ideal contour, or conical%s", NULL), NULL;
    } else
        return fail(err, errlen, "contour.type: conical {half_angle_deg} or bell {length_fraction, characteristics}%s", NULL), NULL;

    /* the expansion */
    const JsonValue *ev = json_get(rq, "expansion");
    double eps = 0, Me = 0;
    double pstar_p0 = pow(2.0 / (g + 1.0), g / (g - 1.0));
    const char *exp_kind = NULL;
    if (ev && ev->type == JSON_STRING && !strcmp(json_str(ev), "optimal")) {
        if (pa <= 0) return fail(err, errlen, "expansion optimal needs pa_Pa above 0 (in vacuum there is no optimum)%s", NULL), NULL;
        if (pa / p0 >= pstar_p0) return fail(err, errlen, "p0_Pa is too low to choke against pa_Pa%s", NULL), NULL;
        Me = moc_mach_from_pr(p0 / pa, g);
        eps = moc_area_ratio(Me, g);
        exp_kind = "optimal: exit pressure equal to pa_Pa";
    } else if (ev && ev->type == JSON_OBJECT && json_get(ev, "area_ratio")) {
        eps = json_get_num(ev, "area_ratio", 0);
        if (!(eps > 1.0005 && eps < 1000)) return fail(err, errlen, "expansion.area_ratio above 1 and below 1000%s", NULL), NULL;
        Me = moc_mach_from_area(eps, g, true);
        exp_kind = "area_ratio given";
    } else if (ev && ev->type == JSON_OBJECT && json_get(ev, "exit_pressure_Pa")) {
        double pe = json_get_num(ev, "exit_pressure_Pa", 0);
        if (!(pe > 0) || pe / p0 >= pstar_p0 * 0.999) return fail(err, errlen, "expansion.exit_pressure_Pa above 0 and below the sonic pressure%s", NULL), NULL;
        Me = moc_mach_from_pr(p0 / pe, g);
        eps = moc_area_ratio(Me, g);
        exp_kind = "exit_pressure_Pa given";
    } else
        return fail(err, errlen, "expansion: \"optimal\", {\"area_ratio\"} or {\"exit_pressure_Pa\"}%s", NULL), NULL;

    double pe = p0 * moc_p_p0(Me, g), Te = T0 * moc_t_t0(Me, g);
    double ue = Me * sqrt(g * R * Te);

    /* the convergent */
    const JsonValue *conv = json_get(rq, "convergent");
    double CR = 0, beta = 0, rcu = rcd, Lc_mm = 0;
    if (conv) {
        CR = json_get_num(conv, "contraction_area_ratio", 0);
        beta = json_get_num(conv, "half_angle_deg", 0) * M_PI / 180.0;
        rcu = json_get_num(conv, "curvature_ratio", rcd);
        Lc_mm = json_get_num(conv, "chamber_length_mm", 0);
        if (!(CR > 1.0) || !(beta > 5.0 * M_PI / 180 && beta < 75.0 * M_PI / 180) || !(rcu > 0) || !(Lc_mm >= 0))
            return fail(err, errlen, "convergent: contraction_area_ratio above 1, half_angle_deg from 5 to 75, curvature_ratio "
                                     "above 0, chamber_length_mm from 0%s", NULL), NULL;
        double rU = 1.0 + rcu * (1.0 - cos(beta));
        if (sqrt(CR) <= rU) return fail(err, errlen, "convergent: the contraction is too small for that arc and angle (the "
                                                      "chamber radius must exceed the arc's end)%s", NULL), NULL;
    }

    /* discharge coefficient: one circular arc through the throat (mean of the two when they differ) */
    double Rcd = conv ? 0.5 * (rcd + rcu) : rcd;
    double Cd = nd_cd_kliegel_levine(g, Rcd);

    /* the divergent wall, in throat radii, and its divergence factor */
    MocContour wall = {0};
    MocBellReport rep = {0};
    int bell_iterations = 0;
    double lambda, Me_design = Me, mach_spread = 0, ldiv_rt = 0, cd_sauer = 1, exit_wall_deg = 0;
    if (bell) {
        MocBellSpec spec = {g, Me, rcd, nchar, lfrac};
        double Mtry = Me;
        bool conv_ok = false;
        /* the design Mach number whose contour ends at the requested area ratio: one step with the contour's own
         * ratio to the isentropic one, then secant steps */
        double Mprev = 0, fprev = 0;
        for (int it = 0; it < 30; it++) {
            spec.Me = Mtry;
            moc_contour_free(&wall);
            if (!moc_ideal_bell(&spec, &wall, &rep, err, errlen)) {
                char why[200];
                snprintf(why, sizeof why, "%s", err);
                snprintf(err, errlen, "bell at design Mach %.3f: %s; moc.c's kernel needs a larger "
                                      "throat_curvature_ratio at low exit Mach numbers (3 works at Mach 2), or use conical", Mtry, why);
                moc_contour_free(&wall);
                return NULL;
            }
            bell_iterations = it + 1;
            double f = log(rep.area_ratio / eps);
            if (fabs(f) < 2e-7) {
                conv_ok = true;
                break;
            }
            double Mnext;
            if (it == 0 || f == fprev)
                Mnext = moc_mach_from_area(eps * moc_area_ratio(Mtry, g) / rep.area_ratio, g, true);
            else
                Mnext = Mtry - f * (Mtry - Mprev) / (f - fprev);
            if (!(Mnext > 1.0)) Mnext = 0.5 * (1.0 + Mtry);
            Mprev = Mtry, fprev = f, Mtry = Mnext;
        }
        if (!conv_ok) {
            moc_contour_free(&wall);
            return fail(err, errlen, "the bell's area ratio did not converge on the requested one%s", NULL), NULL;
        }
        Me_design = Mtry;
        cd_sauer = rep.cd;
        MocBellAnalysis an;
        if (!moc_analyze_bell(&wall, g, rcd, nchar, 0.0, &an, err, errlen)) {
            moc_contour_free(&wall);
            return NULL;
        }
        double eps_eff = eps / cd_sauer, Meff = moc_mach_from_area(eps_eff, g, true), pe_p0 = moc_p_p0(Meff, g);
        double cfm = moc_cf_ideal(g, pe_p0, pe_p0, eps_eff);
        lambda = (an.cf_vac / cd_sauer - pe_p0 * eps_eff) / cfm;
        mach_spread = (an.exit_mach_max - an.exit_mach_min) / an.exit_mach_max;
        moc_bell_analysis_free(&an);
        for (int i = 1; i < wall.n; i++) ldiv_rt += hypot(wall.x[i] - wall.x[i - 1], wall.y[i] - wall.y[i - 1]);
        int m = wall.n;
        exit_wall_deg = atan2(wall.y[m - 1] - wall.y[m - 2], wall.x[m - 1] - wall.x[m - 2]) * 180.0 / M_PI;
    } else {
        lambda = nd_divergence_conical(alpha);
        double rT = 1.0 + rcd * (1.0 - cos(alpha));
        double re1 = sqrt(eps);
        if (re1 <= rT * (1.0 + 1e-6)) return fail(err, errlen, "the area ratio ends inside the throat arc: a smaller throat_curvature_ratio or a larger area ratio%s", NULL), NULL;
        ldiv_rt = rcd * alpha + (re1 - rT) / sin(alpha);
        exit_wall_deg = alpha * 180.0 / M_PI;
    }

    /* the size */
    double mdot_At = nd_mdot_choked(p0, T0, g, R, 1.0); /* kg/s per m^2 of throat */
    double Tw = json_get_num(rq, "wall_temperature_K", T0);
    bool tw_default = !json_get(rq, "wall_temperature_K");
    double thrust = json_get_num(rq, "thrust_N", 0), dthroat = json_get_num(rq, "throat_diameter_m", 0);
    if ((thrust > 0) == (dthroat > 0)) {
        moc_contour_free(&wall);
        return fail(err, errlen, "give either thrust_N (at pa_Pa) or throat_diameter_m, above 0%s", NULL), NULL;
    }
    double rt, At;
    Bl bl = {0};
    double c1 = Cd * lambda * mdot_At * ue + (pe - pa) * eps; /* estimated thrust per m^2 of throat, before friction */
    if (dthroat > 0) {
        rt = 0.5 * dthroat;
        At = M_PI * rt * rt;
        bl = boundary_layer(gs, R, Te, pe, ue, Me, Tw, ldiv_rt * rt, sqrt(eps) * rt);
    } else {
        if (c1 <= 0) {
            moc_contour_free(&wall);
            return fail(err, errlen, "this nozzle gives no positive thrust at pa_Pa: it is far overexpanded%s", NULL), NULL;
        }
        At = thrust / c1;
        for (int it = 0; it < 60; it++) {
            rt = sqrt(At / M_PI);
            bl = boundary_layer(gs, R, Te, pe, ue, Me, Tw, ldiv_rt * rt, sqrt(eps) * rt);
            double An = (thrust + (bl.ok ? bl.dF : 0)) / c1;
            if (fabs(An / At - 1.0) < 1e-13) break;
            At = An;
        }
        rt = sqrt(At / M_PI);
    }
    double re = sqrt(eps) * rt, Ae = eps * At;
    double mdot = mdot_At * At;
    double F = mdot * ue + (pe - pa) * Ae, Fv = mdot * ue + pe * Ae;
    double dF = bl.ok ? bl.dF : 0;
    double Fest = Cd * lambda * mdot * ue + (pe - pa) * Ae - dF, Fvest = Cd * lambda * mdot * ue + pe * Ae - dF;

    /* the contour, metres, throat at x = 0 */
    Pts P = {0};
    double start_t[2] = {1, 0};
    bool polyline = false;
    if (conv) {
        double Rc = rt * sqrt(CR), Ru = rcu * rt;
        double xU = -Ru * sin(beta), rU = rt + Ru * (1.0 - cos(beta));
        double xc = xU - (Rc - rU) / tan(beta);
        if (Lc_mm > 0) {
            pts_add(&P, xc - Lc_mm * 1e-3, Rc);
            polyline = true; /* the corner between the chamber and the cone */
        }
        for (int i = 0; i < 8; i++) pts_add(&P, xc + (xU - xc) * i / 8.0, Rc + (rU - Rc) * i / 8.0);
        int na = (int)ceil(beta * 180.0 / M_PI / 2.0);
        for (int i = 0; i < na; i++) {
            double ph = beta * (1.0 - (double)i / na);
            pts_add(&P, -Ru * sin(ph), rt + Ru * (1.0 - cos(ph)));
        }
        start_t[0] = cos(beta), start_t[1] = -sin(beta);
    }
    pts_add(&P, 0.0, rt);
    if (bell) {
        double step = ldiv_rt / 140.0, acc = 0;
        for (int i = 1; i < wall.n; i++) {
            acc += hypot(wall.x[i] - wall.x[i - 1], wall.y[i] - wall.y[i - 1]);
            if (acc >= step || i == wall.n - 1) {
                pts_add(&P, wall.x[i] * rt, wall.y[i] * rt);
                acc = 0;
            }
        }
    } else {
        double Rd = rcd * rt;
        int na = (int)ceil(alpha * 180.0 / M_PI / 2.0);
        for (int i = 1; i <= na; i++) {
            double ph = alpha * i / na;
            pts_add(&P, Rd * sin(ph), rt + Rd * (1.0 - cos(ph)));
        }
        double xT = Rd * sin(alpha), rT = rt + Rd * (1.0 - cos(alpha)), xe = xT + (re - rT) / tan(alpha);
        for (int i = 1; i <= 12; i++) pts_add(&P, xT + (xe - xT) * i / 12.0, rT + (re - rT) * i / 12.0);
    }
    double x0 = P.x[0];

    /* ---- the record ---- */
    JsonValue *o = json_object();
    json_set_bool(o, "ok", true);
    JsonValue *gj = json_set_object(o, "gas");
    json_set_string(gj, "name", gname);
    json_set_number(gj, "gamma", g);
    json_set_string(gj, "gamma_source", gamma_source);
    json_set_number(gj, "gas_constant_J_kgK", R);
    if (sidx >= 0) {
        if (Te >= data_tlo) {
            double cpR, hRT, sR;
            th_species_thermo(sidx, Te, &cpR, &hRT, &sR);
            json_set_number(gj, "gamma_at_exit_temperature", cpR / (cpR - 1.0));
        }
        json_set(gj, "model_note", json_stringf("calorically perfect gas with gamma at T0; the data's fit starts at %.0f K%s",
                                                data_tlo, Te < data_tlo ? ", above the exit temperature" : ""));
    }
    JsonValue *ij = json_set_object(o, "inputs");
    json_set_number(ij, "p0_Pa", p0);
    json_set_number(ij, "T0_K", T0);
    json_set_number(ij, "pa_Pa", pa);
    json_set_string(ij, "expansion", exp_kind);
    json_set_number(ij, "throat_curvature_ratio", rcd);
    json_set_string(ij, "throat_curvature_ratio_source", rc_default ? "default 1.5 (the least Sauer's transonic line accepts)" : "given");
    json_set_string(ij, "sized_on", thrust > 0 ? "thrust_N as the estimated thrust at pa_Pa (losses below included)" : "throat_diameter_m");

    json_set_number(o, "throat_radius_m", rt);
    json_set_number(o, "throat_diameter_m", 2 * rt);
    json_set_number(o, "throat_area_m2", At);
    json_set_number(o, "exit_radius_m", re);
    json_set_number(o, "exit_diameter_m", 2 * re);
    json_set_number(o, "area_ratio", eps);

    JsonValue *id = json_set_object(o, "ideal");
    json_set_string(id, "model", "one-dimensional isentropic flow of a calorically perfect gas, choked throat, uniform parallel exit");
    json_set_number(id, "mdot_kg_s", mdot);
    json_set_number(id, "thrust_N", F);
    json_set_number(id, "thrust_vacuum_N", Fv);
    json_set_number(id, "Isp_s", F / (mdot * G0));
    json_set_number(id, "Isp_vacuum_s", Fv / (mdot * G0));
    json_set_number(id, "Cf", F / (p0 * At));
    json_set_number(id, "Cf_vacuum", Fv / (p0 * At));
    json_set_number(id, "c_star_m_s", p0 * At / mdot);
    json_set_number(id, "exit_mach", Me);
    json_set_number(id, "exit_pressure_Pa", pe);
    json_set_number(id, "exit_temperature_K", Te);
    json_set_number(id, "exit_velocity_m_s", ue);
    json_set_number(id, "exit_density_kg_m3", pe / (R * Te));

    JsonValue *lo = json_set_object(o, "losses");
    JsonValue *cdj = labelled(Cd, "value", "inviscid discharge coefficient of a circular-arc throat: Hall's transonic "
                                           "series, in the form expanded about 1/(1 + R) that converges for every R",
                              "Hall, Q. J. Mech. Appl. Math. 15 (1962) 487; Kliegel and Levine, AIAA J. 7 (1969) 1375; "
                              "as written by Cao, Wang, Li and Ding, FLOMEKO 2019, eq. (3)");
    json_set_number(cdj, "throat_curvature_ratio_used", Rcd);
    json_set_number(cdj, "hall_series_value", nd_cd_hall(g, Rcd));
    if (conv && rcu != rcd) json_set_string(cdj, "note", "the series assumes one arc through the throat: the mean of the upstream and downstream ratios is used");
    if (bell) json_set_number(cdj, "sauer_line_value", cd_sauer);
    json_set(lo, "discharge_coefficient", cdj);
    JsonValue *dv;
    if (bell) {
        dv = labelled(lambda, "value", "the contour's vacuum thrust from the method of characteristics (moc_analyze_bell "
                                       "from Sauer's line), written as F = lambda mdot ve + pe Ae with the one-dimensional "
                                       "exit state of the same mass flow", "src/lab/propulsion/moc.c (Zucrow and Hoffman, Gas Dynamics, 1976)");
        json_set_number(dv, "exit_mach_spread", mach_spread);
    } else
        dv = labelled(lambda, "value", "conical nozzle: (1 + cos a) / 2", "Malina 1940; Sutton and Biblarz, Rocket Propulsion Elements");
    json_set(lo, "divergence_factor", dv);
    JsonValue *blj = json_set_object(lo, "boundary_layer");
    json_set_string(blj, "model", "flat plate of the divergent wall's length at the exit's edge state, properties at "
                                  "Eckert's reference temperature; laminar (Blasius, theta = 0.664 x / Re^0.5) below "
                                  "Re 5e5, else fully turbulent from the throat (1/7 power law, theta = 0.036 x / Re^0.2); "
                                  "thrust loss as the exit plane's momentum deficit 2 pi re rho_e u_e^2 theta. No pressure "
                                  "gradient, no displacement correction: an estimate");
    json_set_string(blj, "source", "Schlichting, Boundary-Layer Theory; Eckert, J. Aeronaut. Sci. 22 (1955) 585; White, Viscous Fluid Flow");
    json_set_number(blj, "wall_temperature_K", Tw);
    json_set_string(blj, "wall_temperature_source", tw_default ? "assumed equal to T0 (an uncooled wall of a cold-gas nozzle); give wall_temperature_K" : "given");
    json_set_number(blj, "running_length_m", ldiv_rt * rt);
    if (bl.ok) {
        json_set_number(blj, "reference_temperature_K", bl.T_ref);
        json_set_number(blj, "viscosity_Pa_s", bl.mu_ref);
        json_set_string(blj, "viscosity_source", bl.mu_note);
        json_set_number(blj, "reynolds_number", bl.Re);
        json_set_string(blj, "regime", bl.turbulent ? "turbulent" : "laminar");
        json_set_number(blj, "momentum_thickness_m", bl.theta);
        json_set_number(blj, "thrust_loss_N", bl.dF);
        json_set_number(blj, "thrust_loss_fraction", bl.dF / Fv);
    } else
        json_set_string(blj, "not_computed", "no viscosity for this gas: name a gas of the table (N2, air, He, CO2, Ar)");
    const JsonValue *rv = json_get(rq, "wall_roughness");
    JsonValue *rj = json_set_object(lo, "roughness");
    if (rv) {
        double Ra = json_get_num(rv, "Ra_m", 0);
        json_set_number(rj, "Ra_m", Ra);
        json_set_string(rj, "Ra_source", json_get_str(rv, "source", "not given: say where the value comes from"));
        if (bl.ok && Ra > 0) {
            double cfl = bl.turbulent ? 0.0576 * pow(bl.Re, -0.2) : 0.664 / sqrt(bl.Re); /* local, at the exit */
            double rho_ref = pe / (R * bl.T_ref);
            double kplus = Ra * ue * sqrt(0.5 * cfl) * rho_ref / bl.mu_ref;
            json_set_number(rj, "Ra_over_momentum_thickness", Ra / bl.theta);
            json_set_number(rj, "k_plus_from_Ra", kplus);
            json_set_string(rj, "note", kplus < 5 ? "k+ below 5: hydraulically smooth by Nikuradse's sand-grain limit (Schlichting); "
                                                    "Ra is not the equivalent sand-grain height, so this is an indication. No loss is applied for roughness."
                                                  : "k+ of 5 or more: roughness raises the friction above the smooth-wall estimate (Nikuradse, in Schlichting); "
                                                    "Ra is not the equivalent sand-grain height. No loss is applied for roughness: the boundary-layer loss is a smooth-wall lower bound.");
        }
    } else
        json_set_string(rj, "note", "no wall roughness given: the boundary-layer loss is for a smooth wall");

    JsonValue *es = json_set_object(o, "estimated");
    json_set_string(es, "model", "F = Cd lambda mdot_ideal ve + (pe - pa) Ae - boundary-layer loss; each factor above with its source");
    json_set_number(es, "mdot_kg_s", Cd * mdot);
    json_set_number(es, "thrust_N", Fest);
    json_set_number(es, "thrust_vacuum_N", Fvest);
    json_set_number(es, "Isp_s", Fest / (Cd * mdot * G0));
    json_set_number(es, "Isp_vacuum_s", Fvest / (Cd * mdot * G0));
    json_set_number(es, "Cf", Fest / (p0 * At));

    JsonValue *ck = json_set_object(o, "checks");
    JsonValue *sp = json_set_object(ck, "separation");
    if (pa > 0) {
        double psch = pa * nd_schmucker_psep_pa(Me);
        json_set_number(sp, "exit_to_ambient_pressure_ratio", pe / pa);
        JsonValue *su = json_set_object(sp, "summerfield");
        json_set_number(su, "threshold_pe_over_pa", 0.4);
        json_set_bool(su, "separation_expected", pe / pa < 0.4);
        json_set_string(su, "source", "Summerfield, Foster and Swan, Jet Propulsion 24 (1954) 319: separation at pe/pa of about 0.4 (later data 0.25 to 0.4)");
        JsonValue *sc = json_set_object(sp, "schmucker");
        json_set_number(sc, "separation_pressure_Pa", psch);
        json_set_bool(sc, "separation_expected", pe < psch);
        json_set_string(sc, "source", "Schmucker 1973, p_sep/pa = (1.88 M - 1)^-0.64, as given by Ostlund and Muhammad-Klingmann, Appl. Mech. Rev. 58 (2005) 143");
        json_set_bool(sp, "separation_expected", pe / pa < 0.4 || pe < psch);
    } else
        json_set_string(sp, "note", "vacuum: no separation");
    JsonValue *cn = json_set_object(ck, "condensation");
    double Ts;
    bool inr;
    const char *src;
    json_set_number(cn, "exit_temperature_K", Te);
    if (gname && nd_saturation_K(gname, pe, &Ts, &inr, &src)) {
        json_set_number(cn, "saturation_temperature_K", Ts);
        json_set_number(cn, "margin_K", Te - Ts);
        json_set_bool(cn, "condensation_possible", Te <= Ts);
        json_set_bool(cn, "within_relation_range", inr);
        json_set_string(cn, "source", src);
        json_set_string(cn, "note", Te <= Ts ? "the exit is colder than the gas's saturation temperature at the exit pressure: "
                                               "the gas may condense (supersaturation can delay it); the expansion was computed dry"
                                             : "the exit stays warmer than the gas's saturation temperature at the exit pressure");
    } else
        json_set_string(cn, "warning", "no sourced vapour-pressure relation for this gas here: condensation at the exit is not checked");

    JsonValue *ct = json_set_object(o, "contour");
    json_set_string(ct, "type", bell ? (lfrac < 1 ? "bell, truncated ideal (TIC) by the method of characteristics" : "bell, ideal contour by the method of characteristics") : "conical");
    JsonValue *pts = json_array();
    for (int i = 0; i < P.n; i++) {
        double xy[2] = {(P.x[i] - x0) * 1e3, P.r[i] * 1e3};
        json_push(pts, json_numbers(xy, 2));
    }
    json_set(ct, "points_mm", pts);
    json_set_number(ct, "throat_axial_mm", -x0 * 1e3);
    json_set_number(ct, "exit_axial_mm", (P.x[P.n - 1] - x0) * 1e3);
    json_set_number(ct, "divergent_wall_length_mm", ldiv_rt * rt * 1e3);
    json_set_number(ct, "exit_wall_angle_deg", exit_wall_deg);
    json_set_string(ct, "contour_curve", polyline ? "polyline" : "spline");
    if (bell) {
        json_set_number(ct, "design_exit_mach", Me_design);
        json_set_number(ct, "length_fraction", lfrac);
        json_set_int(ct, "characteristics", nchar);
        json_set_int(ct, "design_iterations", bell_iterations);
        json_set_number(ct, "attachment_angle_deg", rep.thA * 180.0 / M_PI);
    } else
        json_set_number(ct, "half_angle_deg", alpha * 180.0 / M_PI);
    if (conv) {
        json_set_number(ct, "chamber_radius_mm", rt * sqrt(CR) * 1e3);
        json_set_number(ct, "contraction_area_ratio", CR);
    }
    JsonValue *rf = json_set_object(o, "revolve_profile_shell");
    json_set_string(rf, "id", "nozzle");
    json_set_string(rf, "op", "revolve_profile_shell");
    json_set(rf, "contour_mm", json_clone(pts));
    json_set_string(rf, "contour_curve", polyline ? "polyline" : "spline");
    if (!polyline) json_set(rf, "start_tangent", json_numbers(start_t, 2));
    json_set_string(o, "next", "flow: nozzle_flow with contour.points_mm, the gas, p0_Pa, T0_K and pa_Pa; part: cad_part with the "
                               "revolve_profile_shell feature above plus wall_mm and flanges (docs/cad.md), then cad_check for printing");
    free(P.x);
    free(P.r);
    moc_contour_free(&wall);
    return o;
}

/* A bell whose request leaves throat_curvature_ratio out. An ideal contour that starts from a circular-arc throat
 * exists only while the C- characteristic from the arc's wall still lands on the axis below the design Mach number;
 * a tight throat accelerates the core past a low design Mach number first (moc.c refuses: "the kernel did not reach
 * the design Mach number on the axis"), whatever the number of characteristics. That limit is real for the given
 * ratio, so a ratio that was given is refused with it; the default instead takes the smallest ratio of a short ladder
 * whose bell exists, and says so in inputs.throat_curvature_ratio_source (the discharge coefficient follows it). */
JsonValue *nd_design(const JsonValue *rq, char *err, size_t errlen)
{
    JsonValue *r = nd_design_at(rq, err, errlen);
    const char *ct = json_get_str(json_get(rq, "contour"), "type", "");
    if (r || strcmp(ct, "bell") || json_get(rq, "throat_curvature_ratio") || !strstr(err, "did not reach the design Mach"))
        return r;
    static const double LADDER[] = {2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0};
    char first[400];
    snprintf(first, sizeof first, "%s", err);
    for (size_t i = 0; i < sizeof LADDER / sizeof LADDER[0]; i++) {
        JsonValue *q = json_clone(rq);
        json_set_number(q, "throat_curvature_ratio", LADDER[i]);
        r = nd_design_at(q, err, errlen);
        json_free(q);
        if (r) {
            JsonValue *in = json_get(r, "inputs");
            char why[200];
            snprintf(why, sizeof why, "default: the smallest of 1.5, 2, 2.5, 3, 3.5, 4, 5 and 6 whose ideal bell exists at "
                                      "this exit Mach number: %g (the smaller ones failed)", LADDER[i]);
            if (in) json_set_string(in, "throat_curvature_ratio_source", why);
            return r;
        }
        if (!strstr(err, "did not reach the design Mach")) return NULL;
    }
    snprintf(err, errlen, "%s (and with every throat_curvature_ratio up to 6)", first);
    return NULL;
}
