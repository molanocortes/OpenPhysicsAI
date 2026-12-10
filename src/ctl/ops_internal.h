/* ops_internal.h - helpers for operation handlers (the engine lock is held while a handler runs) */
#pragma once

#include "../core/units.h"
#include "engine_internal.h"
#include "static_analysis.h"
#include "viewrender.h"

typedef void (*OpHandlerFn)(Engine *e, JsonValue *params, OpResult *out);

typedef struct OpBinding {
    const char *name;
    OpHandlerFn fn;
} OpBinding;

extern const OpBinding OPS_PROJECT_BINDINGS[];
extern const OpBinding OPS_GEOMETRY_BINDINGS[];
extern const OpBinding OPS_SURFACE_BINDINGS[];
extern const OpBinding OPS_VIEW_BINDINGS[];
extern const OpBinding OPS_SETUP_BINDINGS[];
extern const OpBinding OPS_MESH_BINDINGS[];
extern const OpBinding OPS_ANALYSIS_BINDINGS[];
extern const OpBinding OPS_RESULTS_BINDINGS[];
extern const OpBinding OPS_CONTACT_BINDINGS[];
extern const OpBinding OPS_STUDY_BINDINGS[];
extern const OpBinding OPS_TOPOPT_BINDINGS[]; /* topology optimisation: src/ctl/ops_topopt.c */
extern const OpBinding OPS_MECH_BINDINGS[]; /* mech-integration: src/mech/mech_ops.c */

void op_fail(OpResult *r, NvErr code, const char *hint, const char *fmt, ...) __attribute__((format(printf, 4, 5)));
void op_fail_detail(OpResult *r, const char *key, JsonValue *v); /* attaches details to the current error */
void op_succeed(OpResult *r, JsonValue *value);
bool op_need_project(Engine *e, OpResult *r);
/* resolves the body named by params[key] (or the default part); fails the result when missing */
Body *op_need_body(Engine *e, const JsonValue *params, const char *key, OpResult *r);
/* quantity in SI from params[key]; *present tells whether the key was given */
bool op_quantity(OpResult *r, const JsonValue *params, const char *key, Dimension dim, const char *default_unit, double *si,
                 bool *present);
bool op_attach_image(OpResult *r, const char *mime, const char *name, unsigned char *data, size_t len); /* takes data */
/* rendered views (ops_view.c): parse camera/size options; store the view, attach its PNG and describe it in value */
bool op_parse_view(OpResult *out, const JsonValue *params, ViewOptions *o);
void op_finish_view(Engine *e, OpResult *out, ViewResult *vr, const char *kind, const char *job_id, const char *image_name, JsonValue *value);
/* mesh_generate itself, for an operation that meshes on its way (ops_mesh.c; analysis_run, GOALS.md G17 step 9) */
void op_mesh_generate_call(Engine *e, JsonValue *params, OpResult *out);
/* transient thermal and thermomechanical analyses (ops_transient.c) */
void op_thermal_submit(Engine *e, JsonValue *params, OpResult *out, const char *analysis);
bool op_thermal_job(Engine *e, const char *job_id); /* true when the job (or its run directory) is a transient analysis */
void op_thermal_query(Engine *e, JsonValue *params, OpResult *out);
void op_thermal_probe(Engine *e, JsonValue *params, OpResult *out);
void op_thermal_render(Engine *e, JsonValue *params, OpResult *out);
void op_thermal_export(Engine *e, JsonValue *params, OpResult *out);
void op_thermal_resume(Engine *e, JsonValue *params, OpResult *out);
void op_thermal_interface_results(Engine *e, JsonValue *params, OpResult *out);
typedef struct ThermalSettings ThermalSettings;
bool op_thermal_settings(OpResult *out, const JsonValue *params, const char *analysis, ThermalSettings *s);
/* results_probe of a pinned static result, and of a pinned transient result at stored time `time` (results_probe.c) */
typedef struct ThermalCase ThermalCase;
void op_probe_static(Engine *e, const JsonValue *params, OpResult *out, const char *job_id, const StaticResults *r);
void op_probe_transient(Engine *e, const JsonValue *params, OpResult *out, const char *job_id, const ThermalCase *c, int time);
/* analysis_run's linear_solver (auto, direct, pcg_jacobi, pcg_amg) over the older solver (auto, direct, iterative):
 * the structure's SolidSolver and the thermal model's ThermalLinearSolver (ops_analysis.c) */
bool op_linear_solver(OpResult *out, const JsonValue *params, int *solid_solver, int *thermal_solver);
const char *op_linear_solver_name(int solid_solver); /* the name a run specification records */

/* run directory runs/<job_id> of the open project, when it exists (ops_analysis.c; takes the engine lock briefly) */
bool op_project_run_dir(Engine *e, const char *id, char *out, size_t cap);
/* a job unknown to this session: what its run directory says, from the open project's runs folder or from any project of
 * the workspace (ops_analysis.c, runindex.h) */
bool op_find_disk_run(Engine *e, const char *id, RunEntry *out);
/* the run directory of such a job when it succeeded and holds results_file (NULL: any); otherwise fails the result with
 * the job's state and why (running in another process, interrupted, unreadable, ...) */
bool op_disk_results_dir(Engine *e, const char *id, const char *results_file, char *dir, size_t cap, OpResult *out);

/* selections on a stored result (results_select.c): the mesh of the result as far as a selection needs it */
typedef struct ResultMesh {
    const char *mesh_hash;
    int nelems, nfaces, npe, elem_type;
    const int *conn, *face_elem;
    const unsigned char *face_local;
    const SaSet *sets; /* the selections recorded with the run */
    int nsets;
} ResultMesh;
typedef struct ResultSet {
    const SaSet *set;  /* the recorded set, or `owned` */
    SaSet owned;
    bool mapped;       /* a selection made after the run, mapped onto the job's mesh at query time */
    char source[64];
    char note[400];    /* the recorded set differs from the selection's current definition */
} ResultSet;
/* the set recorded with the run when there is one, else the open project's current selection of that name mapped onto the
 * job's mesh, which requires the project's current mesh to be the job's (same hash, same boundary faces); otherwise fails
 * the result: NOT_FOUND, PRECONDITION (no mesh in this session) or STALE_REFERENCE (another mesh, a stale selection) */
bool results_set_find(Engine *e, const ResultMesh *rm, const char *job_id, const char *name, ResultSet *out, OpResult *res);
void results_set_free(ResultSet *rs);
