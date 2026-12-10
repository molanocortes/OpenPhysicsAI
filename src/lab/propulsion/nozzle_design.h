/* nozzle_design.h - a first design of a supersonic nozzle for a cold (or any perfect) gas: its size, ideal
 * performance, labelled loss estimates, checks for separation and condensation, and its contour as points for
 * openphysics-cad's revolve_profile_shell. docs/lab/nozzle-design.md; verified by tools/nozzledesigntest.c.
 *
 * Model: one-dimensional isentropic flow of a calorically perfect gas (gamma and R constant, gamma taken from NASA
 * Glenn's cp of the species at the chamber temperature, or given). Every loss is an estimate with its model and
 * source in the record; none is fitted. The bell is the ideal (or truncated ideal) contour of moc.c.
 *
 * Units: SI in the request and the record, except the contour (mm, as cad_part takes it); every key carries its
 * unit. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../../core/json.h"

/* the design: request (see docs/lab/nozzle-design.md) to record; NULL with a reason in err when refused */
JsonValue *nd_design(const JsonValue *request, char *err, size_t errlen);

/* the pieces, exposed for the verification */
/* choked mass flow of a perfect gas through area At, kg/s */
double nd_mdot_choked(double p0_Pa, double T0_K, double gamma, double R_J_kgK, double At_m2);
/* inviscid discharge coefficient of a circular-arc throat of radius R throat radii: Kliegel and Levine 1969, the
 * series about 1/(1 + R) that converges for every R */
double nd_cd_kliegel_levine(double gamma, double R);
/* Hall's 1962 series in 1/R as corrected by Kliegel and Levine (poor below R of about 1) */
double nd_cd_hall(double gamma, double R);
/* the conical nozzle's divergence factor (1 + cos a) / 2 */
double nd_divergence_conical(double half_angle_rad);
/* Schmucker's separation pressure ratio p_sep / p_a at Mach M (as given by Ostlund and Muhammad-Klingmann 2005) */
double nd_schmucker_psep_pa(double M);
/* the saturation (or sublimation) temperature of a gas at pressure p from its sourced Antoine relation; returns false
 * when the table has no relation for it. *in_range tells whether p lies within the relation's measured range. */
bool nd_saturation_K(const char *gas, double p_Pa, double *T_K, bool *in_range, const char **source);
