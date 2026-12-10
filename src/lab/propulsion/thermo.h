/* thermo.h - chemical equilibrium of ideal-gas mixtures and the rocket problem, after NASA's CEA.
 *
 * Method (Gordon and McBride, NASA RP-1311 Part I, 1994): the Gibbs energy is minimised under the element balances by
 * Newton's method on the logarithms of the species amounts, the total amount and (for fixed enthalpy or entropy) the
 * logarithm of temperature, with the element potentials as Lagrange multipliers; the step is limited as in RP-1311
 * (3.1) to (3.3). Thermodynamic derivatives, the equilibrium specific heat and the isentropic exponent gamma_s follow
 * RP-1311 Tables 2.3 and 2.4. The rocket problem is the infinite-area-combustor one (RP-1311 chapter 6): the chamber at
 * the propellants' enthalpy and chamber pressure, the throat where the flow speed equals the speed of sound, the exit
 * at a given area or pressure ratio, with shifting equilibrium or with the composition frozen at the chamber.
 * Transport: the frozen viscosity and conductivity of the mixture by the mixing rules of CEA (RP-1311 eqs. 5.1 to 5.5,
 * as coded in CEA 3.3.4's equilibrium.f90), pure-species and binary fits from thermo_data.c.
 *
 * Data: NASA Glenn's coefficients (thermo_data.c). Products are gases only: no condensed phase (soot, liquid water)
 * and no ions, which holds for the propellant mixtures and pressures of the propulsion scenarios (checked against CEA
 * by tools/thermotest.c, which would report any case where CEA forms a condensed product).
 *
 * Units: SI. Amounts are per kilogram of mixture (mol/kg), as in CEA. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#define TH_R 8.314510      /* J/(mol K), the value NASA's coefficients were fitted with (and CEA's) */
#define TH_P0 1.0e5        /* Pa, standard-state pressure of the coefficients */
#define TH_MAXS 200        /* product species */
#define TH_MAXE 6          /* elements */
#define TH_MAXR 6          /* reactants */

typedef enum { TH_TP = 0, TH_HP, TH_SP } ThProblem;

typedef struct ThReactant {
    const char *name;     /* a species of thermo_data.c */
    double mass_fraction; /* of the propellant mixture */
    double T;             /* K; a reactant known at one temperature only (liquids at their boiling point, RP-1) must be
                           * given at that temperature within 0.5 K */
} ThReactant;

typedef struct ThSystem {
    int ne, ns;
    char el[TH_MAXE][3];
    int sp[TH_MAXS];              /* index into th_species_data */
    double a[TH_MAXS][TH_MAXE];   /* atoms of element i in species j */
    double mw[TH_MAXS];           /* kg/mol */
    double b0[TH_MAXE];           /* mol of each element per kg of propellant */
    double h0;                    /* J/kg, the propellants' total enthalpy */
    int tr_pure[TH_MAXS];         /* index into th_transport_data, -1 when the species has no pure-species fit */
} ThSystem;

typedef struct ThState {
    double T, P;            /* K, Pa */
    double n[TH_MAXS];      /* mol/kg */
    double ntot;            /* mol/kg of gas, the Newton variable "n" of RP-1311 */
    double h, s;            /* J/kg, J/(kg K) */
    double rho;             /* kg/m^3 */
    double M;               /* kg/mol */
    double cp_fr, cp_eq;    /* J/(kg K) */
    double gamma_fr, gamma_s;
    double dlnV_dlnT, dlnV_dlnP; /* equilibrium, RP-1311 (2.50), (2.51) */
    double a_eq, a_fr;      /* speed of sound, m/s: equilibrium (gamma_s) and frozen */
    double mu, k_fr, pr_fr; /* frozen transport: Pa s, W/(m K), Prandtl number with cp_fr */
    int iterations;
    bool frozen;            /* the composition was held fixed */
} ThState;

/* the index of a species of thermo_data.c by its CEA name, or -1 */
int th_find(const char *name);
/* cp/R, H/(R T) and S/R (S at the standard pressure) of species `idx` of thermo_data.c at temperature T */
void th_species_thermo(int idx, double T, double *cp_R, double *h_RT, double *s_R);
/* the molar enthalpy of a reactant at T, J/mol (a fixed-temperature reactant returns its assigned value) */
bool th_reactant_enthalpy(int idx, double T, double *h_J_mol, char *err, size_t errlen);

/* Set up a propellant system: elements, b0 and h0 from the reactants; products are every gas species of the data made
 * of those elements, or only the `nonly` names in `only` when given. */
bool th_system_init(ThSystem *sys, const ThReactant *reac, int nreac, const char *const *only, int nonly,
                    char *err, size_t errlen);
/* A fuel/oxidiser pair at an oxidiser-to-fuel mass ratio (the reactant array is filled; returns 2) */
int th_pair(ThReactant out[2], const char *fuel, double T_fuel, const char *ox, double T_ox, double of_ratio);

/* Equilibrium at fixed (T, P), (h, P) or (s, P); `value` is T in K, h in J/kg or s in J/(kg K). A state with ntot > 0
 * on entry is taken as the initial estimate. Fills every field of ThState except the transport ones. */
bool th_equilibrium(const ThSystem *sys, ThProblem prob, double value, double P, ThState *st, char *err, size_t errlen);
/* The composition of `st` held fixed: the state at (T, P) or at (s, P) */
bool th_frozen_tp(const ThSystem *sys, const ThState *comp, double T, double P, ThState *out);
bool th_frozen_sp(const ThSystem *sys, const ThState *comp, double s, double P, ThState *out, char *err, size_t errlen);
/* frozen viscosity, conductivity and Prandtl number of the state's composition at its temperature */
void th_transport(const ThSystem *sys, ThState *st);
/* the Gibbs energy of a composition at (T, P), J/kg (for the minimum check) */
double th_gibbs(const ThSystem *sys, const double *n, double T, double P);

/* the rocket problem, infinite-area combustor */
#define TH_MAXX 24
typedef struct ThRocketPoint {
    ThState st;
    double u;        /* m/s */
    double mach;
    double ae_at;    /* area ratio to the throat */
    double pc_p;     /* chamber to local pressure */
    double cf;       /* u / c*, the thrust coefficient with the ambient at the local pressure (CEA's CF) */
    double isp;      /* m/s (N s/kg), ambient at the local pressure */
    double isp_vac;  /* m/s */
} ThRocketPoint;

typedef struct ThRocket {
    double pc;          /* Pa */
    bool frozen;        /* composition frozen at the chamber */
    ThRocketPoint chamber, throat;
    int nexit;
    ThRocketPoint exit[TH_MAXX];
    double cstar;       /* m/s */
} ThRocket;

/* exits at the `nae` supersonic area ratios, then at the `npr` chamber-to-exit pressure ratios */
bool th_rocket(const ThSystem *sys, double pc, bool frozen, const double *ae, int nae, const double *pr, int npr,
               ThRocket *out, char *err, size_t errlen);
