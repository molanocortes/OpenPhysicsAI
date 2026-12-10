/* regen.h - regenerative cooling of a thrust chamber (GOALS.md G19 step 5): the hot gas along the nozzle, its heat
 * transfer to the wall, conduction across one channel pitch of the wall, the coolant's flow and heat transfer in the
 * channels, and the march of the coolant along the chamber.
 *
 * Hot gas: a one-dimensional expansion from the chamber (shifting equilibrium to the throat, composition frozen after
 * it, as Fagherazzi et al. 2023 did with CEA), states and frozen transport from thermo.h at each area ratio. Heat
 * transfer coefficient either Bartz's (J. Jet Propulsion 27, 1957, with his sigma correction; properties at the
 * chamber), Nu = C Re^0.8 Pr^0.4 with bulk properties and the local diameter (Pizzarelli 2021: C = 0.031 for
 * O2/hydrocarbons; Fagherazzi 2023: 0.0296 for H2O2/diesel), or the turbulent flat plate at Eckert's reference
 * temperature along the path from a boundary-layer origin (the open spike of a plug nozzle). Adiabatic wall temperature T + Pr^(1/3) (T0 - T).
 * Coolant: liquid water, methanol or n-dodecane from NIST tables (coolant_data.c), or a constant-property test liquid. Darcy friction factor by
 * Colebrook-White with the equivalent sand-grain roughness ks (laminar 64/Re below Re 2300, linear blend to 4000).
 * Nusselt number: Gnielinski (smooth, Petukhov's friction factor), Dipprey and Sabersky (1963) for rough walls, or
 * Norris's ratio (Nu_rough/Nu_smooth = (f_rough/f_smooth)^n, n = 0.68 Pr^0.215, the ratio capped at 4).
 * The coolant side's options (GOALS.md G19 step 9, the AI loop's third pass, 2026-10-08; the defaults are the earlier
 * rule, one roughness ks for friction and heat with Dipprey and Sabersky's Nusselt number, so earlier records
 * reproduce bit for bit): RgSpec.coolant_nu chooses the Nusselt number, and RgSpec.ks_friction gives the friction its
 * own roughness, apart from the heat-transfer roughness ks. Printed channels need both: their friction follows an
 * equivalent roughness of about ten times Ra (ks = 11 Ra in Colebrook without coupon data, Thole, Lynch and Wildgoose's
 * review as tabulated by Wildgoose et al., J. Turbomach. 146 (2024) 051008; Stimpson et al., J. Turbomach. 138 (2016)
 * 051008, measured 9 to 21 Ra), while no Nusselt correlation is validated for liquids in printed channels and the rough
 * friction factor must not be put into Gnielinski (2 to 8 times too high, Stimpson et al., J. Turbomach. 139 (2017)
 * 021003), so the coolant's Nu is bracketed between smooth Gnielinski (the lower bound, for wall temperatures) and
 * Norris's augmentation with f/f0 capped at 4 (the upper bound). The hot gas's c* efficiency for the
 * heat is the regen spec's own eta_cstar (tools/propulsion.c); the specific impulse's is the caller's design
 * model's, so the two can differ.
 * Wall: steady conduction by finite volumes on half a channel pitch unrolled at the hot-gas radius (channel centre to
 * rib centre): inner wall t, channel b x h beside a rib w, close-out d; the hot gas below, the coolant on the
 * channel's floor, side and ceiling, symmetry at both ends, the outside adiabatic; conductivity k(T) by Picard steps.
 * March: station by station along the channels (counter-flow or co-flow), energy and friction balances.
 * Units: SI. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "thermo.h"

/* ---- coolants ---- */
typedef enum { RG_WATER = 0, RG_TESTFLUID, RG_METHANOL, RG_DODECANE } RgCoolant;
typedef struct RgCoolProps {
    double rho, cp, mu, k, pr;
} RgCoolProps;
/* liquid properties at T (K) and p (Pa); false when the state is not liquid in the table */
bool rg_coolant(RgCoolant kind, double T, double p, RgCoolProps *o);
double rg_tsat(RgCoolant kind, double p); /* boiling temperature (K); INFINITY above the critical pressure */
double rg_water_tsat(double p);             /* rg_tsat(RG_WATER, p) */
const char *rg_coolant_name(RgCoolant kind);
/* the constant-property test liquid (rho 1000, cp 4000, mu 1e-3, k 0.6) */
extern const RgCoolProps rg_testfluid;

/* ---- channel flow ---- */
double rg_friction(double Re, double rel_rough);            /* Darcy */
double rg_nu_gnielinski(double Re, double Pr);              /* smooth */
double rg_nu_dipprey_sabersky(double Re, double Pr, double f, double rel_rough);
double rg_nu_norris(double Re, double Pr, double f_rough);  /* Gnielinski times Norris's roughness ratio */

/* ---- hot gas along the nozzle ---- */
#define RG_MAXGAS 160
typedef struct RgGasPoint {
    double area_ratio;   /* A / At */
    bool supersonic;
    double T, p, rho, u, M, mu, k, cp, pr, gamma;
} RgGasPoint;

typedef struct RgGasPath {
    double pc, Tc, cstar;  /* chamber pressure, temperature, characteristic velocity */
    double mu0, cp0, pr0, gamma0; /* chamber frozen transport and gamma (Bartz) */
    int nsub, nsup;
    RgGasPoint sub[RG_MAXGAS], sup[RG_MAXGAS]; /* area ratio decreasing to 1, then increasing from 1 */
} RgGasPath;

/* the expansion of a propellant system's chamber gas (shifting equilibrium to the throat, frozen after it), subsonic to
 * area ratio sub_max and supersonic to sup_max */
bool rg_gas_path(const ThSystem *sys, double pc, double sub_max, double sup_max, RgGasPath *gp, char *err, size_t errlen);
/* the state at an area ratio on either branch, interpolated in log area ratio */
bool rg_gas_at(const RgGasPath *gp, double area_ratio, bool supersonic, RgGasPoint *out);
/* a reactant enthalpy shift dh (J/kg of propellant) that lowers c* to eta times its ideal value (Fagherazzi's way of
 * representing incomplete combustion); returns the shifted system's h0 in sys */
bool rg_match_cstar(ThSystem *sys, double pc, double eta, char *err, size_t errlen);

typedef enum { RG_BARTZ = 0, RG_NU_CORRELATION, RG_FLAT_PLATE } RgHotModel;
double rg_h_bartz(const RgGasPath *gp, double Dt, double rc_throat, const RgGasPoint *pt, double Twg);
/* the turbulent flat plate by Eckert's reference temperature (for the open spike of a plug nozzle, where no diameter
 * exists): St* = 0.0296 Re_x*^-0.2 Pr*^(-2/3), h = St* rho* u_e cp, properties at T* = Te + 0.5 (Twg - Te) + 0.22 (Taw -
 * Te), viscosity mu_e (T* / Te)^0.6 (Bartz's exponent), density at the edge pressure; x the boundary layer's length */
double rg_h_flatplate(const RgGasPoint *pt, double x, double Twg, double Taw);
double rg_h_nu(double C, double mdot, double D, const RgGasPoint *pt);
double rg_taw(const RgGasPath *gp, const RgGasPoint *pt);

/* ---- wall across one channel pitch ---- */
typedef struct RgSection {
    double b, h, w, t, d;   /* channel width and height, rib width, inner wall, close-out (m) */
    int nkt;                /* conductivity table points (0: constant k) */
    double kt_T[32], kt_k[32]; /* K, W/(m K) */
    double k;               /* constant conductivity when nkt == 0 */
    double cell;            /* target cell size (m); 0: 20 cells across the inner wall */
} RgSection;

typedef struct RgSectionResult {
    double twg_max, twg_mean;   /* hot-gas side wall temperature, K */
    double twc_max;             /* largest wall temperature wetted by the coolant, K */
    double q_hg;                /* mean heat flux into the wall from the gas, W/m^2 */
    double Q;                   /* heat per unit length into the coolant of one channel, W/m */
    double Q_rib_side;          /* the part through the channel's side walls (the rib's flanks), W/m */
    int iterations;
} RgSectionResult;

/* hg, taw on the hot side; hc, tc in the channel; when fixed_base is true the hot side is held at taw (the fin check) */
bool rg_section_solve(const RgSection *s, double hg, double taw, double hc, double tc, RgSectionResult *r, char *err,
                      size_t errlen);
double rg_section_k(const RgSection *s, double T);

/* ---- the march ---- */
typedef struct RgStation {
    double x;            /* axial position, m */
    double r;            /* hot-gas wall radius, m */
    double area_ratio;   /* (r / rt)^2 */
    bool supersonic;
    double s;            /* path length of the channel from the first station, m */
    RgSection sec;       /* the channel's section here (b, w at the hot-gas radius) */
    int hot;             /* 0: the spec's hot-gas model; 1 + an RgHotModel: this station's own */
    double sbl;          /* the hot gas's boundary-layer length along the wall here, for RG_FLAT_PLATE (0: s; differs
                          * from s for helical channels, whose path is longer than the wall's) */
    int nch;             /* channels at this station (0: the spec's); fewer where channels merge, each carrying more */
} RgStation;

typedef struct RgSpec {
    int n;
    RgStation *st;
    int nch;              /* number of channels */
    const RgGasPath *gas;
    RgHotModel model;
    double C;             /* for RG_NU_CORRELATION */
    double Dt, rc_throat; /* for Bartz */
    double x_origin;      /* for RG_FLAT_PLATE: the boundary layer's length at the first station (m) */
    double mdot_gas;      /* hot-gas mass flow, kg/s */
    RgCoolant coolant;
    double mdot_cool;     /* total, kg/s */
    double tin, pin;      /* coolant inlet temperature (K) and pressure (Pa) */
    bool counterflow;     /* the coolant enters at the last station and leaves at the first */
    double ks;            /* equivalent sand-grain roughness of the channels, m: the heat transfer's (Dipprey and
                           * Sabersky), and the friction's too unless ks_friction is set */
    double ks_friction;   /* the friction's own equivalent sand-grain roughness (m) in Colebrook, for the pressure
                           * drop and for Norris's f/f0; 0 (the default): ks, the earlier rule of one roughness */
    int coolant_nu;       /* 0 (default) Dipprey and Sabersky with ks and its own Colebrook f (smooth Gnielinski where
                           * Re < 4000 or ks+ < 5, outside its form); 1 Norris: smooth Gnielinski times (f/f0)^n, f the
                           * channel's friction factor (ks_friction when set), f0 Petukhov's smooth one, f/f0 held
                           * between 1 and 4; 2 Gnielinski with the smooth (Petukhov's) friction factor, the lower bound
                           * of the coolant's Nu in printed channels (the bracket above) */
    double q_prescribed;  /* > 0: a uniform heat flux (W/m^2 of hot-gas wall) instead of the hot gas (the check) */
    double nu_factor;     /* a factor on the coolant's Nusselt number, whichever correlation gives it (GOALS.md G19 step 9,
                           * the AI loop's fourth pass, 2026-10-09: the augmentation of printed channels over smooth
                           * Gnielinski that a design needs, and the witness coupons' measured one once it exists,
                           * once printed witness coupons give it); 0 (the default): none, the earlier rule bit for bit */
    bool clamp_boiling;   /* a design search's option: where the coolant would boil, march on with the liquid's
                           * properties at its boiling point and report the overshoot as a negative boil margin,
                           * instead of stopping (the result is then not a physical state, only a measure of how far) */
} RgSpec;

typedef struct RgStationOut {
    double tc, pc, vel, re, f, hc;   /* coolant */
    double hg, taw, q;               /* hot gas, heat flux into the wall W/m^2 */
    double twg, twc, tsat;           /* wall maxima and the coolant's boiling temperature at its pressure */
} RgStationOut;

typedef struct RgResult {
    double dT, dp;        /* coolant temperature rise and pressure drop, K and Pa */
    double Q;             /* heat into the coolant, W */
    double twg_max, twc_max, q_max;
    double boil_margin;   /* smallest tsat - twc over the stations, K */
} RgResult;

bool rg_march(const RgSpec *spec, RgStationOut *out, RgResult *res, char *err, size_t errlen);
