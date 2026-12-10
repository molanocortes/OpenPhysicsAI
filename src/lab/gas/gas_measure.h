/* gas_measure.h - time-averaged measurements of a gas run for nozzles (GOALS.md G19 step 3): mass flow and axial
 * momentum flux through planes, pressure forces on the bodies, the thrust by two independent routes, bleed rates and
 * wall pressure probes, written as JSON beside the result.
 *
 * Thrust (N, positive against the exhaust, full revolution when axisymmetric):
 *   by the walls:  T_wall = integral over the inlet plane of (rho u^2 + p - pa) dA minus the sum of the bodies' axial
 *                  pressure forces (for a closed body the ambient pressure cancels)
 *   by a plane:    T_plane = integral over a plane downstream of the nozzle of (rho u^2 + p - pa) dA
 * In a steady inviscid flow with a quiet far field the two agree; their difference is the check of the run.
 * pa is the scenario's measure.ambient_pressure_pa; with a ramp of the room (gas.h, GasSpec.nramp; scenario key
 * ambient_ramp) it is the room's pressure at that moment instead, in every step's averages and every history line, and
 * the JSON adds "ambient_follows_ramp": true and "history_ambient_pa", the pressure of each history line. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "gas.h"
#include "gas_scenario.h"

typedef struct GasMeasure GasMeasure;

GasMeasure *gas_measure_create(const GasScenario *sc, Gas *g, char *err, size_t errlen);
/* after every step: accumulates the time averages once the time has reached the averaging start */
void gas_measure_step(GasMeasure *m, const Gas *g, double dt);
/* at every frame: one line of the history */
void gas_measure_frame(GasMeasure *m, const Gas *g);
/* the JSON file (planes, forces, thrusts, probes, history) and a short summary for the run's diagnostics */
bool gas_measure_write(const GasMeasure *m, const char *path, char *summary, size_t summary_len);
void gas_measure_free(GasMeasure *m);
