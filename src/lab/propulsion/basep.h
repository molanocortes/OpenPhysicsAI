/* basep.h - the base pressure of a truncated plug (spike) nozzle in the closed-wake regime, with and without base bleed
 * (GOALS.md G19 step 4): a Chapman-Korst component model.
 *
 * Outer flow (moc.h): for the planar plug designed by the simple wave (Lee's Prandtl-Meyer method, Angelino's for the
 * planar case), the cowl lip's centred fan reaches the base edge exactly; there a centred fan turns the flow to the
 * base pressure p_b, and the inner jet boundary at p_b is marched by characteristics, with the compression waves it
 * reflects, until it meets the centreline. The boundary's angle there is the reattachment angle, its length the
 * mixing length, and the lip wave that reaches it there fixes the wake closure (below).
 * Mixing (Korst, J. Appl. Mech. 23, 1956): u/u_j = (1 + erf eta) / 2 across the free shear layer, total temperature
 * constant (rho/rho_j = (1 - C^2) / (1 - C^2 phi^2), C^2 = u_j^2 / (2 cp T0)); the jet streamline from the mass and
 * momentum balance; with bleed the dividing streamline lies below it by the bleed's mass flow, through the parameter
 * sigma mdot' / (rho_j u_j L), sigma = 12 (1 + 0.23 M_j^2), an empirical compressibility correction of Korst's
 * incompressible 12 found in base-flow work (its original source not verified here; at Mach 3.45 it gives 45, about
 * the fourfold slowing of mixing-layer growth measured at convective Mach numbers above 1).
 * The approaching boundary layer (Nash, ARC R&M 3344, his equivalent mixing length): a virtual origin x0 = sigma theta
 * / (J1 - J2) upstream of the edge, where the fully developed layer has the boundary layer's momentum thickness theta;
 * the layer at the reattachment has length L + x0, and the dividing streamline lies below the jet streamline by the
 * boundary layer's own fluid and the bleed: I1(eta_d) = (J1 - J2) L / (L + x0) - sigma mdot' / (rho_j u_j (L + x0)).
 * theta from the compressible momentum integral along the plug from the throat (bp_plug_boundary_layer).
 * Reattachment (Nash, ARC R&M 3344): the dividing streamline's total pressure p0d = p_b + N (p_r - p_b), p_r behind
 * the oblique shock that turns the boundary's flow parallel to the centreline; Korst's original criterion is N = 1.
 * Wake closure: the closed wake holds while the last expansion wave from the lip (bringing the flow to the ambient
 * pressure) meets the inner boundary at or after the reattachment point; the closure pressure ratio is p0 over the
 * pressure of the lip wave that arrives exactly there.
 * Against Sieder-Katzmann et al. 2024 (tools/basetest.c, GOALS.md G19 step 4) the model calibrated on one truncation
 * missed the other by +38 % (fully developed layers) and -46 % (with the boundary layer); bp_calibrate2 fits N and the
 * virtual origin's factor on both, for design use with that spread as its uncertainty.
 * Units: lengths in lip heights (the lip at y = 1, the centreline y = 0), pressures relative to p0. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

typedef struct BpSpec {
    double g, Me;       /* ratio of specific heats, design exit Mach number of the plug */
    double truncation;  /* axial position of the base edge behind the lip plane / ideal plug length */
    double N;           /* Nash's reattachment constant */
    double bleed;       /* base bleed mass flow / primary mass flow (0: none) */
    double theta_bl;    /* momentum thickness of the boundary layer arriving at the edge, lip heights (0: none) */
    double bl_scale;    /* factor on the virtual origin x0 (0 is taken as 1; the design calibration fits it) */
    int nlip, nfan;     /* lip characteristics from the edge's to Me; rays of the edge's fan */
} BpSpec;

typedef struct BpResult {
    double pb;            /* base pressure / p0 */
    double Mj, theta_r;   /* Mach number on the inner boundary, its angle at the centreline (rad, < 0 toward it) */
    double M_star;        /* the lip wave that meets the boundary at the reattachment point */
    double npr_closure;   /* p0 / p(M_star) */
    double pr;            /* pressure behind the reattachment shock / p0 (NaN when the shock would detach) */
    double phi_d, p0d;    /* dividing streamline: u / u_j, total pressure / p0 */
    double C2, sigma, B;  /* Crocco number squared, spreading parameter, the dividing streamline's shift below the
                           * jet streamline in I1 (boundary layer and bleed) */
    double J, x0;         /* J1 - J2 of the profile (the momentum thickness per x / sigma), the virtual origin */
    double L, xr;         /* boundary length from the edge to the centreline, axial position of the reattachment */
    double edge_x, edge_y, edge_M, edge_theta, edge_p; /* the base edge and the flow arriving there */
    double ideal_length, h_throat;
    double mass_error;    /* largest relative error of the mass flow across the lip characteristics to the boundary */
    int lines_used;       /* lip characteristics marched before the reattachment */
} BpResult;

/* the characteristic net of an evaluation, for pictures: the plug wall from the throat to the edge, the inner jet
 * boundary from the edge to the centreline, and every stride-th lip characteristic from the lip to the boundary */
typedef struct BpTrace {
    int nwall, nb, nlines;
    double *wx, *wy, *bx, *by;
    int *len;
    double **lx, **ly;
} BpTrace;
void bp_trace_free(BpTrace *t);
bool bp_evaluate_trace(const BpSpec *sp, double pb, BpResult *r, BpTrace *t, int stride, char *err, size_t errlen);

/* Korst's dividing streamline: u/u_j for the Crocco number squared C2 and the shift B of I1 below the jet
 * streamline (0: none); J (may be NULL) receives J1 - J2 */
double bp_korst(double C2, double B, double *J);
double bp_korst_phi(double C2, double B);
/* the momentum thickness (lip heights) of the turbulent boundary layer on the plug at the base edge, from the throat:
 * compressible momentum integral d theta/ds = cf/2 - theta (2 + H - M^2) du/(u ds), cf by Ludwieg-Tillmann at Eckert's
 * reference temperature, H = Hi + (Hi + 1) r (g - 1) M^2 / 2 (Hi 1.4, r 0.89), adiabatic wall; the gas with p0 (Pa),
 * T0 (K), gas constant Rg, Sutherland's viscosity mu_ref (Pa s) at T_ref with constant S; R_lip the lip height (m) */
double bp_plug_boundary_layer(const BpSpec *sp, double p0, double T0, double Rg, double mu_ref, double T_ref, double S,
                              double R_lip);
/* the pressure ratio across a weak oblique shock turning a flow at Mach M by delta (rad); NaN past detachment */
double bp_oblique_pressure(double M, double delta, double g);
/* the flow and the mixing for a given base pressure (sp->N unused); false when the model has no closed wake there */
bool bp_evaluate(const BpSpec *sp, double pb, BpResult *r, char *err, size_t errlen);
/* the closed-wake base pressure for sp->N: the root of p0d - pb - N (pr - pb) */
bool bp_solve(const BpSpec *sp, BpResult *r, char *err, size_t errlen);
/* Nash's N that makes the closed-wake base pressure equal pb (the calibration) */
bool bp_calibrate(const BpSpec *sp, double pb, double *N, BpResult *r, char *err, size_t errlen);
/* the design calibration on two plugs: N and the factor on the virtual origin such that both closed-wake base
 * pressures are met (a and b carry their geometry and boundary layers; their N and bl_scale are ignored) */
bool bp_calibrate2(const BpSpec *a, double pa, const BpSpec *b, double pbb, double *N, double *bl_scale, char *err,
                   size_t errlen);
