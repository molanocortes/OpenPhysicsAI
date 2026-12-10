/* lpbf_thermal.h - a layer-lumped thermal history of the LPBF build (docs/contracts/lpbf-build.md section 23)
 *
 * The FFF print engine's thermal half (src/mech/fffprint.h, FffProcess.thermal_only) runs on the build's own voxel mesh and
 * supports: the build's simulation layers in its order, each deposited at once at a stated temperature (the missing
 * enthalpy of the nodes it shares supplied as a pulse), conducting with the assigned material's k(T), rho(T) and cp(T),
 * the plate held at its temperature, every other face adiabatic or with a stated film coefficient, each layer cooling for
 * the time the machine needs for the printed layers it lumps. Reported per layer: the new top's temperature when the next
 * layer arrives, the hottest point, the ledger. A model quantity, an indicator in kelvin: not a measured temperature, and
 * not coupled to the inherent strain (a law that scales the strain with it is GOALS.md G20 step 9, the owner's decision).
 *
 * lpbf_build_run parses `thermal_history` (lpbf_thermal_parse), lpbf_case_build checks the material and the mesh
 * (lpbf_thermal_check), lpbf_job_run runs it after the strain build (lpbf_thermal_run), and the summary and the run
 * directory carry it (lpbf_thermal_json, lpbf_thermal_write: thermal_history.csv and thermal_history.json). */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../core/json.h"
#include "matlib.h"

struct Job;
struct LpbfCase;
struct OpResult;
struct Project;

typedef struct LpbfThermalSettings {
    bool on;
    int dep_from;               /* 0: a temperature as given; 1: the material's solidus; 2: its liquidus */
    double T_dep, T_plate;      /* K */
    double film;                /* W/(m^2 K); 0: adiabatic outside the plate */
    double T_gas;               /* K, with a film; NAN otherwise */
    double layer_time;          /* s per printed layer (recoat and exposure); <= 0 when the scan gives it */
    double recoat_time;         /* s per printed layer, with the scan */
    double scan_speed, hatch;   /* m/s and m; scan_speed <= 0: no scan */
    double printed_layer;       /* m */
    double report_above;        /* K; NAN: not asked */
    int substeps;               /* per simulation layer (default 16) */
    char prov[24];              /* the word as given */
    char source[200];
    char dep_source[400];       /* where the deposition temperature comes from (the material's source for solidus or liquidus) */
} LpbfThermalSettings;

typedef struct LpbfThermalRow {
    int layer;                  /* 0-based simulation layer */
    bool done;                  /* the layer deposited something and its interval ended */
    double time, duration;      /* s: when the next layer arrives (from the first deposition), and the layer's own interval */
    double top_mean, top_max;   /* K over the layer's top faces still uncovered then */
    double top_max_xyz[3];      /* m */
    double top_area;            /* m^2 */
    double part_max, part_max_xyz[3], mean; /* K and m: the deposited material's hottest node and its volume mean */
    double deposited, plate, gas, stored;   /* J, cumulative, relative to the reference temperature */
    int elements;               /* deposited in this layer */
} LpbfThermalRow;

typedef struct LpbfThermal {
    /* filled by lpbf_thermal_check */
    MatTable k, cp, rho;        /* the assigned material's, as used */
    char material_id[64];
    char k_source[400], cp_source[400], rho_source[400];
    double n_printed;           /* printed layers per simulation layer */
    double T_ref;               /* K: the ledger's reference (the gas temperature with a film, else the plate's) */
    double solidus_k;           /* K, the material's (NAN when it states none): above it the latent heat is warned about */
    /* filled by lpbf_thermal_run */
    bool ran, failed;
    char error[320];
    int layers;                 /* simulation layers of the plan */
    LpbfThermalRow *rows;       /* layers of them (owned; lpbf_thermal_free) */
    int late_elements, never_elements, elements_deposited;
    double deposition_heat, plate_heat, gas_heat, stored_heat, removed_heat; /* J at the end */
    double global_heat_balance, deposition_balance, worst_step_balance;
    int thermal_steps;
    double total_time, seconds;
    double hottest_top;         /* K: the largest top_max over the layers */
    int hottest_layer;
    double hottest_xyz[3];
} LpbfThermal;

/* the key thermal_history of lpbf_build_run into ts (ts->on false when absent); sim_layer is the simulation layer
 * thickness (m) and printed_from_scan the scan strategy's printed layer (m, <= 0 when none). false with `out` failed */
bool lpbf_thermal_parse(const JsonValue *params, struct OpResult *out, LpbfThermalSettings *ts, double sim_layer, double printed_from_scan);
/* at case build: an adaptive mesh, a whole-part build, a mesh not of voxels and plate nodes that are not the mesh's lowest
 * node plane refused (section 23.8, R4); the material's conductivity, specific heat and density (and solidus or liquidus
 * when asked) copied into lc->thermal, refused (into errors) when missing; tables that end below the deposition
 * temperature warned. Does nothing when lc->s.thermal.on is false */
bool lpbf_thermal_check(struct LpbfCase *lc, struct Project *p, JsonValue *errors, JsonValue *warnings);
/* the history on the case as it stands (its mesh, plate nodes and support bands) with lc->s.thermal and the tables in
 * lc->thermal. job (NULL outside one) is asked for a cancel at every frame of the engine and told the progress from 0.90
 * to 0.98 (section 23.8, R1). Before the engine starts, its plan's layers are compared with lpbf_layer_assign's (R2). A
 * failure, a cancel or a difference of layers returns false with err and leaves lc->thermal.failed set and its error
 * filled */
bool lpbf_thermal_run(struct LpbfCase *lc, struct Job *job, char *err, size_t errlen);
/* what the settings say, for the model description and so for the spec hash (nothing when off) */
void lpbf_thermal_model_json(const LpbfThermalSettings *ts, JsonValue *model);
/* results.thermal_history (nothing when off); when the history failed and warnings is given, THERMAL_HISTORY_FAILED with
 * its error is pushed there (the summary's warnings, section 23.8, R4) */
void lpbf_thermal_json(const struct LpbfCase *lc, JsonValue *results, JsonValue *warnings);
/* thermal_history.csv and thermal_history.json in the run directory (nothing when it did not run) */
bool lpbf_thermal_write(const struct LpbfCase *lc, const char *run_dir, char *err, size_t errlen);
void lpbf_thermal_free(struct LpbfCase *lc);
