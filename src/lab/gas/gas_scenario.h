/* gas_scenario.h - a gas run read from JSON: the solver spec plus what to run and what to write. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../../core/json.h"
#include "gas.h"

typedef struct GasScenario {
    GasSpec spec;       /* bodies' points owned here */
    char title[160];
    double end_time;    /* s */
    int frames;         /* written at equal intervals, the first at t = 0 */
    char fields[160];
    /* measurements (GOALS.md G19 step 3), optional */
    bool measure;
    double ambient_pa;          /* the pressure subtracted in thrusts (with an ambient_ramp: the room's at each moment) */
    int nplanes;
    double planes_x[16];        /* planes x = const for mass and momentum fluxes */
    double planes_ymax[16];     /* each up to this height (0: the whole plane) */
    bool thrust_box;            /* the wall route of the thrust counts only cut cells in this box */
    double thrust_box_m[4];
    double average_from;        /* s: time averages from here to the end */
    int nprobes;                /* wall probes */
    int probe_body[GAS_MAX_BODIES], probe_points[GAS_MAX_BODIES];
    double probe_offset_cells;  /* how far into the gas each wall probe sits, in finest cells */
    double bleed_flow[GAS_MAX_BLEEDS]; /* kg/s when given as a total mass flow, else 0 */
} GasScenario;

bool gas_scenario_parse(const JsonValue *root, GasScenario *sc, char *err, size_t errlen);
void gas_scenario_free(GasScenario *sc);
