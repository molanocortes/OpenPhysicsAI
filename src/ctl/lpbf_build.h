/* lpbf_build.h - the inherent-strain LPBF build as an engine analysis (job kind "lpbf_build")
 *
 * lpbf_case_build turns the persisted setup (meshed body, elastic constants, inherent strain, cut) into a self-contained
 * case and refuses what it cannot answer for: a stale mesh, a strain or a cut or elastic constants without provenance, a
 * part that does not rest on the plate, several bodies or materials, a cut that removes nothing. The case is built on
 * the job worker by src/mech/lpbf.c and every stored time is written into the ordinary time-indexed result file
 * (results.nvt) with elem_birth, elem_death and elem_group, so the result operations and the application's stored-time
 * slider show the build growing and the cut. There is no temperature field in results.nvt; a layer-lumped thermal history,
 * not coupled to the strain, can be asked for (thermal_history, lpbf_thermal.h, docs/contracts/lpbf-build.md section 23).
 *
 * Scope: the inherent strain is a calibrated input, not a material property; the method is the one the commercial tools
 * use. See docs/contracts/lpbf-build.md. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../core/json.h"
#include "../mech/lpbf.h"
#include "../mech/support_cell.h"
#include "jobs.h"
#include "lpbf_results.h"
#include "lpbf_layers.h"
#include "lpbf_thermal.h"
#include "project.h"
#include "transient_analysis.h"

/* a von Mises peak with where it was met */
typedef struct LpbfPeak {
    double value;                /* Pa; 0 when no element qualified */
    int time, stage, elem;       /* stored time, its stage (0 layer, 1 cut, 2 support removal), the element (-1 none) */
} LpbfPeak;

typedef struct LpbfSettings {
    char body[64];
    int orientation;             /* 0: the part's long axis lay along machine X; 1: along machine Y (swaps exx and eyy) */
    double layer_thickness;      /* m, the simulation layer */
    double eps[3];               /* the inherent strain as given, in the machine frame */
    char strain_source[160];     /* where the tensor comes from (a file row, or "user") */
    Provenance strain_provenance;
    char prov_text[3][24];       /* the words as given, for strain, material and cut: "assumed" has no enum value */
    double cut_height, cut_kerf; /* m; cut_height <= 0: no cut */
    double cut_from_x;           /* m: measured from the part's own minimum x, the cut acts only beyond it (the wire
                                  * enters from the free end and stops at the block that keeps the part on the plate);
                                  * 0 cuts the whole section. Measuring it from the part, not from the build frame,
                                  * keeps it independent of where the mesher centres the geometry */
    Provenance cut_provenance;
    bool has_cut;
    double E, nu;                /* Pa, - */
    double yield_stress;         /* Pa; <= 0: elastic, and the step takes the same single solve it always did */
    double hardening;            /* Pa: linear isotropic hardening modulus H; 0 is elastic-perfectly-plastic */
    int max_newton;              /* iterations allowed per step (default 25) */
    double newton_tol;           /* relative residual (default 1e-8) */
    char plastic_source[192];    /* where the yield stress comes from */
    Provenance plastic_provenance;
    char plastic_prov_text[24];
    Provenance material_provenance;
    bool whole_part;             /* all layers activated and strained at once: the cross-check, never a production answer */
    double max_element_size;     /* m: > the mesh size makes the mesh adaptive, coarse inside up to this size in x and y
                                  * (2:1 balanced, fine at the surface, one layer tall); 0 keeps the uniform mesh */
    int fine_band;               /* voxels of fine band along every surface (default 2) */
    /* supports: every voxel column below a part element down to the plate that is not part becomes support, a
     * homogenised lattice with `support_fraction` of the solid's stiffness (and, with plasticity, of its yield
     * stress). The plate is z = 0; with supports a part may stand above it. Removed after the cut. */
    bool supports;
    bool remove_supports;        /* after the cut, or after the build when there is no cut */
    int support_rule;            /* 0 overhang (faces below the critical angle, columns that reach the plate), 1 every
                                  * column under a part voxel (wave 4), 2 overhang_all (faces below the critical angle,
                                  * down to the plate or the part: a sensitivity) */
    double support_angle;        /* rad: a downward face flatter than this from the horizontal needs support */
    char support_angle_source[160];
    double support_fraction;     /* homogeneous type only (wave 4) */
    SupportSpec support;         /* the type and its geometry (docs/contracts/supports.md) */
    double support_offset;       /* m: no support column within this horizontal distance of a part wall */
    double support_height;       /* m: supports.height_above_plate as given, checked against the placement; < 0 absent */
    int support_nparam;          /* every support parameter used, with its provenance, for the result */
    struct {
        char name[24], unit[8], prov[16];
        double value;            /* in unit */
        char source[200];
    } support_param[24];
    char support_source[192];
    Provenance support_provenance;
    char support_prov_text[24];
    Hex8Formulation formulation;
    SolidSolver solver;
    double pcg_tol;
    bool defer_floating;         /* floating "defer" (GOALS.md G19 step 9): an element is activated with its layer only if
                                  * its piece, joined across faces through the active elements and its layer's own,
                                  * reaches a node the plate holds; otherwise it waits for the layer that joins it, and a
                                  * piece never joined is never activated. false ("with_layer"): every element with its
                                  * layer, as always */
    /* where the inputs come from (docs/contracts/lpbf-build.md section 15) */
    bool material_E_given, material_nu_given; /* material.youngs_modulus / poissons_ratio given with the request; what is
                                  * not given comes from the material assigned to the body */
    bool yield_from_material;    /* plasticity without a yield strength: the assigned material's */
    bool hardening_given;        /* plasticity.hardening_modulus given; else, with yield_from_material, the material's */
    char strain_library[64];     /* the src/ctl/lpbf_strains.json entry the strain came from, "" when typed */
    bool yield_all_elements;     /* yield_check.scope "all_elements": the YIELD_EXCEEDED check takes the peak over every
                                  * element, supports included; false ("part", the default): over the part's own elements */
    LpbfProcessSettings process; /* per-layer report, recoater, overheating, stress relief (lpbf_layers.h) */
    bool service;                /* the service stage (docs/contracts/lpbf-build.md section 19): after the build's last
                                  * stage the part is released from the plate if it still stands on it, mounted in the
                                  * project's fixed selections and loaded by its loads and gravity */
    /* the scan strategy (docs/contracts/lpbf-build.md section 21); all false or zero: the build applies eps as before */
    bool angle_given;            /* build_orientation was an angle: the tensor is rotated onto the model axes by plate_angle */
    double plate_angle;          /* deg, with angle_given: the machine angle of the part's model x axis (X is 0, Y 90) */
    bool has_shear;              /* machine frame: shears were given */
    double eps_shear[3];         /* machine frame: the tensor shears exy, eyz, ezx */
    bool scan_frame;             /* inherent_strain.frame "scan": eps holds e_parallel, e_perpendicular, e_zz */
    LpbfScan scan;               /* the schedule of a scan-frame strain (the machine angle of every printed layer's hatch) */
    char scan_source[160];       /* where the schedule comes from */
    char scan_prov_text[24];
    Provenance scan_provenance;
    char printed_layer_source[160]; /* where the printed layer thickness comes from */
    char fitted_json[2048];      /* inherent_strain.fitted as given (compact JSON), what an lpbf_calibrate fit was made on;
                                  * written back in model.inherent_strain.fitted. "" when absent (section 22.1) */
    LpbfThermalSettings thermal; /* the layer-lumped thermal history (section 23), off unless thermal_history is given; it
                                  * never touches the strain build */
} LpbfSettings;

/* will the supports fail (docs/contracts/supports.md section 6): the wall stress estimate sigma_zz / a_z of every support
 * element over the strength, during the build and at removal; stresses in Pa. The label every result carries, set by the
 * outcome of F3 and F5 (F5 not met on 2026-11-07) and amended after the review of the same day: the supports are elastic
 * and the index takes sigma_zz alone, without the transverse shear a wall carries, so it is an estimate and not a bound */
#define LPBF_SUPPORT_INDEX_LABEL "elastic_sigma_zz_estimate"
typedef struct LpbfSupportFailure {
    bool computed;               /* false: why says why (homogeneous type, porous support, no strength) */
    char why[240];
    double strength;             /* Pa */
    char strength_what[160], strength_source[400];
    double tension, compression; /* the largest wall stress estimates in tension and in compression (both >= 0) */
    int tension_elem, compression_elem, tension_layer, compression_layer, tension_stage, compression_stage;
    double tension_shear, compression_shear; /* the macroscopic transverse shear sqrt(tau_yz^2 + tau_zx^2) of those elements
                                  * at those states, which the index leaves out (supports.md section 6, after the review) */
    bool exceeded;               /* the index passed 1 */
    int first_layer, first_stage, first_elem; /* where it did first (stage 0 a layer, layer its index; 4 the stress
                                  * relief; 1 the cut) */
    double first_index;
    bool at_removal;             /* the tear-off index was taken (the supports were removed) */
    double removal_wall;         /* the largest |wall stress| over the interface elements just before the removal */
    int removal_elem, interface_elements;
    int nband;                   /* the listed bands of LpbfCase.support_band, and the largest |wall stress| of each */
    double band_wall[24];
    int states;                  /* states measured during the build */
} LpbfSupportFailure;

/* what the service stage found (section 19); stresses in Pa, lengths in m, forces in N */
typedef struct LpbfService {
    bool ran;
    bool failed;                 /* a step of the stage did not converge within max_newton: the build is kept (section 19) */
    char stopped_in[16];         /* then: "release" or "load" */
    char error[320];             /* and the solver's message */
    int stored_time;             /* index in results.nvt; -1 when the times are not stored */
    int as_built_time;           /* the build's last stored time, before the release and the load; -1 when not stored */
    double time;                 /* its stored time */
    bool released;               /* the part was taken off the plate in this stage (false: it stood 3-2-1 already) */
    int left_on_plate;           /* elements not joined to the part (stubs of a cut), removed with the plate */
    double release_max;          /* the largest released nodal force */
    double release_resultant[3];
    double hold_after_release;   /* the largest reaction of the 3-2-1 hold after the release (or of the hold it stood on) */
    double release_umax_change;  /* the largest change of the part's displacement in the release */
    int fixture_components, fixture_nodes;
    double nodal_resultant[3];   /* the project's loads as nodal forces on the part */
    double gravity[3], weight[3];/* m/s^2 and N */
    double applied[3], reaction[3]; /* resultants of what was applied and of the fixture's reactions */
    double peak_total, peak_service_at, peak_residual_at; /* the largest total von Mises, and the two parts at its point */
    int peak_elem, peak_gp;
    double peak_gp_xyz[3];
    double peak_service, peak_residual; /* their own peaks */
    int peak_service_elem, peak_residual_elem;
    double alpha_added, alpha_total; /* the largest equivalent plastic strain the load added, and the largest after it */
    int alpha_added_elem;
    double umax_total, umax_service; /* the largest |u| over the part's nodes, total and what the load added */
    bool nominal_ok;
    char nominal_error[256];
    double nominal_peak, nominal_umax, nominal_diff; /* the nominal static solve: its Gauss-point peak, |u|, and the largest
                                  * difference of the service-only stress components from its own, over its largest component */
    int nominal_elem;
    int solves, newton_iterations;
    double newton_residual, equilibrium_error, seconds;
} LpbfService;

/* the job data; ThermalCase first, so a LpbfCase * is a ThermalCase * for the result operations */
typedef struct LpbfCase {
    ThermalCase c;
    LpbfSettings s;
    /* filled by the run */
    int layers, elements_cut, solves;
    double eps_model[3];        /* the strain actually applied, after the orientation swap */
    double tip_before, tip_after, springback; /* m, max u_z over the free-end face */
    double tip_x;               /* m, the x of the free-end face */
    double plate_reaction, equilibrium_error;
    double peak_plastic_strain;  /* largest equivalent plastic strain over the part */
    int support_elements;        /* generated below overhangs, 0 when supports are off */
    int support_faces, support_faces_on_part, support_faces_steep; /* overhang rule: supported, skipped (the column
                                  * lands on the part), and downward voxel faces steeper than the angle */
    int support_columns_offset;  /* support columns dropped because they came within the offset of a part wall */
    double support_volume;       /* m^3 of support material (element volume x solid fraction x relative density) */
    double support_contact_area; /* m^2 of support touching the part */
    double support_contact_fraction; /* of the supported faces' area */
    int support_nband;           /* the homogenised bands, for the result (the most populated first) */
    struct {
        double d0, d1, height;   /* m: depth range below the part; the support height (cones) or 0 */
        int elements;
        int index;               /* the band's index in c.elem_band */
        SupportCellProps p;
    } support_band[24];
    int support_bands_total;     /* distinct bands solved (support_nband of them are listed) */
    double tearoff_max, tearoff_sum, tearoff_resultant[3]; /* N: the supports' forces on the part before removal */
    bool held_321;
    bool cut_with_supports;      /* the cut, the stub below it and the supports went in one step */               /* the part was left free by the support removal and held 3-2-1 */
    int island_elements;         /* part elements tied to the rest only through supports, removed with them */
    int part_elements;           /* the elements of the part itself */
    int uniform_elements;        /* before coarsening (part, supports and the cut), equal to nelems when uniform */
    int coarse_levels[8];        /* elements per level after coarsening: 0 is a voxel */
    double tip_after_support_removal; /* m; equals tip_after when there are no supports */
    double umax_before_cut, umax_after_cut, umax_final; /* m: largest total displacement over the part */
    int newton_iterations;       /* extra solves the plasticity cost */
    double last_newton_residual;
    double seconds;
    double peak_vm_before, peak_vm_after; /* Pa */
    /* floating "defer" only, zero otherwise */
    int floating_late;           /* elements activated after their own layer, */
    int floating_most_layers;    /* the most layers one of them waited, */
    int floating_never;          /* elements never activated, */
    int floating_never_pieces;   /* the face-connected pieces they form, */
    int floating_never_part;     /* and those of the part, counted with the islands the support removal takes away */
    /* section 15: the assigned material, the distortion of the part in each state, the Gauss-point stress peak */
    char material_id[64], material_status[24], material_name[160];
    char material_source[400];   /* the document the elastic constants come from */
    double material_yield, material_hardening; /* Pa, at 20 degC; NAN when the material states none */
    char material_yield_source[400];
    char material_yield_note[200]; /* the material record's note on its yield strength (for example a direction mean) */
    double material_yield_along, material_yield_across; /* Pa at 20 degC: the record's directional yield strengths (XY, in the
                                  * plane of the layers; Z, along the build direction), NAN when it states them not
                                  * (docs/contracts/lpbf-build.md section 22.2) */
    char material_yield_dir_source[400]; /* the document both come from */
    LpbfDistortion dist[3];      /* after the build, after the cut, after the support removal (valid when reached) */
    int store_stage;             /* what the next stored time is: 0 a layer, 1 the cut, 2 the support removal */
    double peak_vm_gauss;        /* Pa, the largest Gauss-point von Mises at any stored time, over every element */
    int peak_vm_time, peak_vm_stage, peak_vm_elem; /* where: stored time, its stage, the element (-1 none) */
    /* the same peak for the part apart from its supports (groups other than 1, 4 and 5) and for the supports (1 and 5);
     * islands (4) are in the all-element peak only. peak_vm_part_before/after: the nodal-mean peak of the part's own
     * elements at the last stored time before the cut and at the end (Pa) */
    LpbfPeak peak_part, peak_support;
    double peak_vm_part_before, peak_vm_part_after, last_peak_part;
    struct LpbfProcessReport *process; /* the per-layer report of the stored build (lpbf_layers.h); NULL otherwise */
    const double *layer_xyz;     /* NULL: an element's layer comes from its centroid in c.xyz; else from these node
                                  * positions (3 * nnodes, not owned): lpbf_compensate keeps the nominal part's layers */
    LpbfSolveStats solver;       /* the linear solves: factorisations, reuses of the kept factor, where the time went */
    LpbfService service;         /* the service stage, when asked for (section 19) */
    LpbfSupportFailure sfail;    /* the supports' wall-stress index (supports.md section 6) */
    LpbfThermal thermal;         /* the layer-lumped thermal history and its material tables (section 23) */
} LpbfCase;

bool lpbf_case_build(Project *p, const LpbfSettings *s, LpbfCase **out, JsonValue *errors, JsonValue *warnings);
bool lpbf_job_run(Job *job, void *data, char *code, size_t codelen, char *err, size_t errlen);
/* One build of the case as its settings stand, filling the tip and peak fields. `store_times` writes the
 * time-indexed fields into the case (what the result file and the application need); a calibration runs the
 * same build many times and does not want them. Progress is reported into [lo, hi]. The case may be run again
 * afterwards with different settings: the run resets what it accumulates. */
bool lpbf_build_once(Job *job, LpbfCase *lc, bool store_times, double lo, double hi,
                     char *code, size_t codelen, char *err, size_t errlen);
/* The service stage (docs/contracts/lpbf-build.md section 19), on the model the build left, in two halves that
 * lpbf_build_once calls in turn and the verification calls apart. lpbf_service_release removes what is not joined to the
 * part, takes the part off the plate when the plate still holds it (3-2-1 on its lowest plane, the plate's forces
 * released) and mounts it in the project's fixed selections (lc->c.mech.fixed); the state it leaves is the residual
 * state. lpbf_service_load applies the project's nodal loads and gravity in one step, fills lc->service, solves the
 * nominal static problem for comparison and, with store_times, stores one more time t (stage 3, "service"; cap is the
 * stored times' capacity, as lpbf_build_once keeps it). Both fail with code and err. */
bool lpbf_service_release(LpbfCase *lc, LpbfModel *model, char *code, size_t codelen, char *err, size_t errlen);
bool lpbf_service_load(LpbfCase *lc, LpbfModel *model, bool store_times, int *cap, double t, char *code, size_t codelen, char *err,
                       size_t errlen);
/* the stage as lpbf_build_once runs it: release, load, and a step that does not converge kept as a soft failure (the build
 * stands, results.service records where it stopped; section 19, factored out for V22c of section 22.3). as_built: the
 * build's last stored time, -1 when the times are not stored. False with code and err for every other failure */
bool lpbf_service_run(LpbfCase *lc, LpbfModel *model, bool store_times, int *cap, double ts, int as_built, char *code, size_t codelen,
                      char *err, size_t errlen);
/* results.service into r (an object) and its warnings, as lpbf_summary_json writes them */
void lpbf_service_json(const LpbfCase *lc, JsonValue *r, JsonValue *warnings);
JsonValue *lpbf_summary_json(const LpbfCase *lc);
/* The scan strategy (docs/contracts/lpbf-build.md section 21). lpbf_strain_general: the request has a scan frame, an
 * angle on the plate or a shear, so each layer's tensor comes from lpbf_strain_layers; otherwise the build applies
 * eps_model with lpbf_strain exactly as before. lpbf_plate_angle: the machine angle of the part's model x axis in degrees
 * (X 0, Y 90, or the angle given). lpbf_layer_assign fills layer_of (nelems) as the build assigns layers (by element
 * centroid height at the layer positions) and returns the number of layers. lpbf_strain_layers gives every simulation
 * layer its tensor in model axes (eps6, 6 * layers, tensor shear) and, in the scan frame, the first printed layer it
 * lumps and how many (first and count, layers each; -1 and 0 in the machine frame and for an empty layer); false with
 * err when a layer lumps no printed layer, the part is more than LPBF_SCAN_MAX_PRINTED_LAYERS printed layers tall (checked
 * before anything is allocated) or memory runs out. */
bool lpbf_strain_general(const LpbfSettings *s);
double lpbf_plate_angle(const LpbfSettings *s);
int lpbf_layer_assign(const LpbfCase *lc, int *layer_of);
bool lpbf_strain_layers(const LpbfCase *lc, const int *layer_of, int layers, double *eps6, long *first, int *count, char *err,
                        size_t errlen);
JsonValue *lpbf_model_json(const LpbfCase *lc);
/* the supports as generated (before any run): what lpbf_supports_generate returns */
JsonValue *lpbf_supports_json(const LpbfCase *lc);
/* the supports of s applied to another voxel case (the FFF print): generated under the overhangs, homogenised;
 * stats (zeroed by the caller) receives the counts and bands. Returns the support elements, -1 on failure. */
int lpbf_supports_apply(Project *p, ThermalCase *c, const LpbfSettings *s, LpbfCase *stats, JsonValue *errors, JsonValue *warnings);
