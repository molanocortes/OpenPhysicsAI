/* lpbf_layers.h - the process checks of the LPBF build that every commercial part-scale simulator ships
 *
 *   per-layer report   for each simulation layer: its z range, the active volume, the new cross-section, the overhang,
 *                      the largest displacement, the largest rise of the new top surface and the largest von Mises
 *   recoater risk      layers whose new top surface rose above a clearance, with where
 *   overheating        a steady heat-conduction indicator per layer (src/mech/lpbf_heat.h): the conduction length
 *                      from the new layer's top to the plate, and its hot spot relative to the layer's mean
 *   stress relief      an optional heat treatment between the build and the cut: residual stress capped at the
 *                      yield stress at the treatment temperature (sourced, or refused), then re-equilibrated
 *
 * The build (src/ctl/lpbf_build.c) calls these through four small hooks; the inputs arrive in lpbf_build_run and the
 * answers leave in its summary and in layers.csv and layers.json beside results.nvt.
 * Contract and verification: docs/contracts/lpbf-build.md section 16. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../core/json.h"
#include "../mech/lpbf.h"
#include "../mech/lpbf_heat.h"

struct LpbfCase;
struct OpResult;

typedef struct LpbfProcessSettings {
    bool layer_report;          /* the per-layer report and the recoater check (default on; cheap) */
    double recoater_clearance;  /* m; <= 0 takes the default, the simulation layer thickness */
    char recoater_source[160];  /* why this clearance */
    bool overheating;           /* the steady conduction indicator per layer (default off: one solve per layer) */
    double overheating_flag;    /* hot-spot index above which a layer is listed; <= 0 lists the worst layers only */
    bool heat_treatment;        /* stress relief between the build and the cut */
    double ht_temperature;      /* K */
    double ht_hold;             /* s, recorded with the treatment (the cap does not depend on it); < 0 not given */
    double ht_yield;            /* Pa: the yield stress at the treatment temperature */
    double ht_E;                /* Pa: the Young's modulus at the treatment temperature; <= 0 not given */
    char ht_provenance[24];
    char ht_source[200];
    int ht_max_iterations;      /* modified Newton iterations allowed for the relaxation (default 1000) */
    double ht_tolerance;        /* relative residual (default 1e-8) */
} LpbfProcessSettings;

/* defaults: the per-layer report on, everything else off */
void lpbf_process_defaults(LpbfProcessSettings *ps);
/* the process keys of lpbf_build_run (layer_report, recoater, overheating, heat_treatment); false with `out` failed */
bool lpbf_process_parse(const JsonValue *params, struct OpResult *out, LpbfProcessSettings *ps);
/* what the settings say, for the model description and so for the spec hash */
void lpbf_process_model_json(const LpbfProcessSettings *ps, double layer_thickness, JsonValue *model);

/* the hooks of lpbf_build_once. begin allocates the report when `report` is true (the stored build, not a calibration
 * loop) and frees an earlier one; layer is called after each layer's equilibrium with that layer's elements; the heat
 * treatment runs after the last layer and before the cut whether or not a report is kept. */
bool lpbf_process_begin(struct LpbfCase *lc, const int *layer_of, int layers, bool report, char *err, size_t errlen);
bool lpbf_process_layer(struct LpbfCase *lc, const LpbfModel *model, int k, const int *elems, int n, char *err, size_t errlen);
bool lpbf_process_heat_treatment(struct LpbfCase *lc, LpbfModel *model, char *err, size_t errlen);
/* the blocks the summary carries under results: layer_report, recoater, overheating, heat_treatment */
void lpbf_process_json(const struct LpbfCase *lc, JsonValue *results);
/* layers.csv and layers.json in the run directory */
bool lpbf_process_write(const struct LpbfCase *lc, const char *run_dir, char *err, size_t errlen);
void lpbf_process_free(struct LpbfCase *lc);
