/* moc.h - nozzle contours by the method of characteristics: isentropic relations, the Prandtl-Meyer function,
 * the unit processes of steady planar and axisymmetric irrotational supersonic flow, and the contours built on them.
 *
 * Equations (Zucrow and Hoffman, Gas Dynamics, 1976; checked here against a spherical source flow): along the
 * characteristics dy/dx = tan(theta -+ mu),
 *   C-: d(theta + nu) = +delta sin(theta) sin(mu) / (y cos(theta - mu)) dx
 *   C+: d(theta - nu) = -delta sin(theta) sin(mu) / (y cos(theta + mu)) dx
 * with delta = 1 axisymmetric (y the radius) and 0 planar. Each unit process is a predictor followed by correctors with
 * the coefficients evaluated at the mean of the end points (second order). On the axis, sin(theta)/y is taken as the
 * limit theta/y of the upstream point.
 *
 * Contours:
 *   moc_mln_planar   the planar minimum-length nozzle (sharp throat, centred fan; Anderson, Modern Compressible Flow,
 *                    section 11.7), the check of the planar machinery against the isentropic area ratio
 *   moc_ideal_bell   the axisymmetric ideal contour: Sauer's transonic solution (Zucrow and Hoffman section 15-3) for a
 *                    throat of downstream radius of curvature rc, a circular-arc kernel up to the point A whose
 *                    C- characteristic reaches the axis at the design Mach number, then the turning contour from A to
 *                    the exit F found by mass balance along the C- characteristics of the region between AE and the
 *                    uniform final characteristic EF; truncated (TIC) at a fraction of its length when asked
 *   moc_analyze_bell the flow through a given axisymmetric contour from Sauer's line: wall pressure, exit state, thrust
 *   moc_angelino     the annular (or planar) plug nozzle by Angelino's method (AIAA J. 2, 1964): straight Mach lines from
 *                    the cowl lip and mass balance across each, truncated at a fraction of its length
 *
 * Units: lengths in throat radii (bell) or as given; pressures relative to the chamber (stagnation) pressure. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

/* isentropic perfect gas, ratio of specific heats g */
double moc_area_ratio(double M, double g);                    /* A/A* */
double moc_mach_from_area(double eps, double g, bool supersonic);
double moc_nu(double M, double g);                            /* Prandtl-Meyer angle, rad */
double moc_mach_from_nu(double nu, double g);
double moc_p_p0(double M, double g);
double moc_t_t0(double M, double g);
double moc_rho_rho0(double M, double g);
/* ideal thrust coefficient for exit pressure pe/p0, ambient pa/p0 and area ratio eps */
double moc_cf_ideal(double g, double pe_p0, double pa_p0, double eps);
/* the exit Mach number and area ratio for a design pressure ratio p0/pe */
double moc_mach_from_pr(double p0_pe, double g);

typedef struct MocPoint {
    double x, y;     /* position */
    double th, nu;   /* flow angle and Prandtl-Meyer angle, rad */
    double M, mu;    /* Mach number and Mach angle */
} MocPoint;

/* unit processes (delta 1 axisymmetric with y the radius, 0 planar): the point on the C- through p1 and the C+
 * through p2 */
void moc_interior(const MocPoint *p1, const MocPoint *p2, MocPoint *p3, double g, double delta);
/* the point where the C- through p1 meets a free boundary (constant pressure, Prandtl-Meyer angle nu_b) lying below
 * the flow and passing through its previous point b; the boundary's direction follows from the C- compatibility */
void moc_free_below(const MocPoint *p1, const MocPoint *b, double nu_b, MocPoint *p3, double g, double delta);

/* a wall polyline, x increasing */
typedef struct MocContour {
    int n;
    double *x, *y;
} MocContour;
void moc_contour_free(MocContour *c);

/* planar minimum-length nozzle with nchar characteristics in the throat fan; throat half-height 1. Returns the wall
 * (from the throat corner to the exit) and the exit height (the area ratio, by the method) */
bool moc_mln_planar(double Me, double g, int nchar, MocContour *wall, double *exit_height, char *err, size_t errlen);

/* axisymmetric source flow check: march the method of characteristics from an exact initial line in a spherical source
 * flow and return the largest relative Mach-number error against the exact solution over the computed net */
double moc_source_flow_check(double g, int n, int fronts);

typedef struct MocBellSpec {
    double g;          /* ratio of specific heats */
    double Me;         /* design exit Mach number */
    double rc;         /* downstream throat wall radius of curvature, in throat radii, at least 1.5 (Sauer) */
    int n;             /* points on the initial line */
    double length_fraction; /* 1 = the full ideal contour; < 1 truncates it (TIC) at that fraction of its length
                             * measured from the throat */
} MocBellSpec;

typedef struct MocBellReport {
    double mdot_initial;   /* mass flow through Sauer's initial line, units of rho0 a0 (throat radius 1) */
    double mdot_ae;        /* through the kernel's last characteristic AE */
    double cd;             /* discharge coefficient: mdot_initial / ideal choked flow through the geometric throat */
    double xA, yA, thA;    /* the end of the circular arc (attachment point), wall angle there */
    double xE;             /* where the kernel's last characteristic meets the axis */
    double xF, yF;         /* exit of the full ideal contour */
    double area_ratio;     /* (yF)^2 for the full contour, or of the truncated exit */
    double length;         /* from the throat to the exit */
} MocBellReport;

/* the wall from the throat to the exit, including the downstream throat arc; x = 0 at the geometric throat */
bool moc_ideal_bell(const MocBellSpec *spec, MocContour *wall, MocBellReport *rep, char *err, size_t errlen);

typedef struct MocBellAnalysis {
    double mdot_initial, mdot_exit; /* through Sauer's line and the last characteristic front */
    double exit_mach_min, exit_mach_max, exit_theta_max; /* over the last front */
    double cf;            /* thrust coefficient with the ambient at pa (F / (p0 At), At the geometric throat) */
    double cf_vac;
    int nwall;            /* wall points computed */
    MocPoint *wall;       /* owned; the wall points with their state (pressure follows from M) */
} MocBellAnalysis;
void moc_bell_analysis_free(MocBellAnalysis *a);

/* march through the contour (from its first point, the throat at x = 0) from Sauer's line; pa_p0 the ambient */
bool moc_analyze_bell(const MocContour *wall, double g, double rc, int n, double pa_p0, MocBellAnalysis *out,
                      char *err, size_t errlen);

typedef struct MocSpike {
    bool axisymmetric;
    double g, Me;         /* design exit Mach number */
    int n;                /* Mach lines between the throat and Me */
    double truncation;    /* fraction of the ideal length kept (1 = full) */
} MocSpike;

typedef struct MocSpikeResult {
    MocContour spike;     /* from the throat point on the spike to the truncated end (x from the lip) */
    double *mach;         /* Mach number at each spike point (n entries) */
    double lip_x, lip_y;  /* the cowl lip, the origin of the expansion: (0, 1) */
    double throat_area;   /* per radian (axisymmetric: the annular frustum area / 2 pi) or per unit width */
    double throat_angle;  /* the flow direction at the throat (rad, negative = toward the axis) */
    double area_ratio;    /* lip circle area / throat area (axisymmetric) or lip height / throat (planar) */
    double ideal_length;  /* lip to the tip of the full spike */
    double base_y;        /* radius of the truncated base */
    double cf_design;     /* thrust coefficient at the design pressure ratio by the spike pressure integral, full
                           * length, Angelino's isentropic pressures */
} MocSpikeResult;
void moc_spike_free(MocSpikeResult *r);

/* lengths in lip radii (the lip at radius 1) */
bool moc_angelino(const MocSpike *spec, MocSpikeResult *out, char *err, size_t errlen);
