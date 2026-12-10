/* ops_analysis.c - setup validation, analysis submission and job control */
#include "../core/sha256.h"
#include "matlib.h"
#include "selection.h"
#include "ops_internal.h"
#include "static_analysis.h"
#include "transient_analysis.h"
#include "../mech/mech_struct.h"

#include <dirent.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

bool op_linear_solver(OpResult *out, const JsonValue *p, int *solid, int *thermal) {
    const char *sv = json_get_str(p, "solver", "auto");
    *solid = !strcmp(sv, "direct") ? SOLID_SOLVER_DIRECT : (!strcmp(sv, "iterative") ? SOLID_SOLVER_PCG : SOLID_SOLVER_AUTO);
    *thermal = THERMAL_LINEAR_AUTO;
    const JsonValue *ls = json_get(p, "linear_solver");
    if (!ls) return true;
    static const char *const NAME[4] = {"auto", "direct", "pcg_jacobi", "pcg_amg"};
    static const int SOLID[4] = {SOLID_SOLVER_AUTO, SOLID_SOLVER_DIRECT, SOLID_SOLVER_PCG_JACOBI, SOLID_SOLVER_PCG_AMG};
    static const int THERMAL[4] = {THERMAL_LINEAR_AUTO, THERMAL_LINEAR_DIRECT, THERMAL_LINEAR_JACOBI, THERMAL_LINEAR_AMG};
    const char *v = json_str(ls) ? json_str(ls) : "";
    int k = 0;
    while (k < 4 && strcmp(v, NAME[k])) k++;
    if (k == 4) {
        op_fail(out, NV_ERR_INVALID_PARAMS, "auto, direct, pcg_jacobi or pcg_amg", "unknown linear_solver '%s'", v);
        return false;
    }
    if (k == 0) return true; /* auto leaves the older solver's choice */
    if ((*solid == SOLID_SOLVER_DIRECT && k != 1) || (*solid == SOLID_SOLVER_PCG && k == 1)) {
        op_fail(out, NV_ERR_INVALID_PARAMS, "give linear_solver alone (solver is its older, coarser form)", "solver '%s' contradicts linear_solver '%s'", sv, v);
        return false;
    }
    *solid = SOLID[k], *thermal = THERMAL[k];
    return true;
}

const char *op_linear_solver_name(int s) {
    switch (s) {
    case SOLID_SOLVER_DIRECT: return "direct";
    case SOLID_SOLVER_PCG: return "iterative";
    case SOLID_SOLVER_PCG_AMG: return "pcg_amg";
    case SOLID_SOLVER_PCG_JACOBI: return "pcg_jacobi";
    case SOLID_SOLVER_MG: return "mg"; /* the voxel multigrid: no operation selects it (gendesign and topotest do) */
    default: return "auto";
    }
}

static bool parse_settings(OpResult *out, const JsonValue *p, StaticSettings *s) {
    memset(s, 0, sizeof *s);
    s->formulation = strcmp(json_get_str(p, "formulation", "incompatible_modes"), "full_integration") ? HEX8_INCOMPATIBLE : HEX8_FULL;
    int solid = 0, thermal = 0;
    if (!op_linear_solver(out, p, &solid, &thermal)) return false;
    s->solver = (SolidSolver)solid;
    s->pcg_tol = json_get_num(p, "tolerance", 1e-10);
    s->reference_temperature_k = 293.15;
    s->printed = !strcmp(json_get_str(json_get(p, "material_model"), "type", ""), "orthotropic"); /* G17: the printed model's stiffness */
    bool present = false;
    double t = 0;
    if (!op_quantity(out, p, "reference_temperature", DIM_TEMPERATURE, "degC", &t, &present)) return false;
    if (present) s->reference_temperature_k = t;
    return true;
}

static const char *solver_name(SolidSolver s) { return op_linear_solver_name(s); }

/* the complete, hashable description of a run: settings, software, setup, mesh and the resolved material records */
static JsonValue *run_spec(Engine *e, const StaticSettings *s, const StaticModel *m, const JsonValue *material_model, const JsonValue *sensitivity,
                           char hash[65]) {
    Project *proj = e->proj;
    JsonValue *spec = json_object();
    json_set_string(spec, "format", "navier-am-run-spec");
    json_set_int(spec, "format_version", 1);
    json_set_string(spec, "analysis", "static_structural");
    JsonValue *st = json_set_object(spec, "settings");
    json_set_string(st, "formulation", static_formulation_name(s->formulation));
    json_set_string(st, "solver", solver_name(s->solver));
    json_set_number(st, "tolerance", s->pcg_tol);
    json_set_number(st, "reference_temperature_c", s->reference_temperature_k - 273.15);
    JsonValue *sw = json_set_object(spec, "software");
    json_set_string(sw, "name", "OpenPhysicsAI");
    json_set_string(sw, "version", OPENPHYSICS_VERSION);
    json_set_string(sw, "contract_version", ops_contract_version());
    json_set_string(sw, "compiler", __VERSION__);
    json_set_string(sw, "floating_point", "IEEE 754 double precision; no -ffast-math; no floating-point contraction");
    JsonValue *pj = project_to_json(proj);
    json_remove(pj, "created");
    json_remove(pj, "modified");
    json_remove(pj, "revision");
    json_set(spec, "project", pj);
    JsonValue *mesh = json_set_object(spec, "mesh");
    json_set_string(mesh, "hash", m->mesh_hash);
    json_set_int(mesh, "nodes", m->nnodes);
    json_set_int(mesh, "elements", m->nelems);
    json_set(mesh, "element_size_mm", json_vec3(1e3 * m->h[0], 1e3 * m->h[1], 1e3 * m->h[2]));
    JsonValue *mats = json_set_array(spec, "materials_resolved");
    for (int i = 0; i < m->nmat; i++) {
        MaterialRecord rec;
        char err[300];
        if (material_lookup(proj->user_materials, m->mat_id[i], &rec, err, sizeof err)) json_push(mats, json_clone(rec.json));
    }
    if (material_model) json_set(spec, "material_model", json_clone(material_model)); /* a printed part: another run */
    if (sensitivity) json_set(spec, "sensitivity", json_clone(sensitivity)); /* the shape sensitivity: another run */
    size_t n = 0;
    char *text = json_dump(spec, JSON_SORTED, &n, NULL);
    sha256_hex_of(text ? text : "", text ? n : 0, hash);
    free(text);
    return spec;
}

static void op_setup_validate(Engine *e, JsonValue *p, OpResult *out) {
    if (!op_need_project(e, out)) return;
    const char *analysis = json_get_str(p, "analysis", "static_structural");
    if (strcmp(analysis, "static_structural") != 0) {
        ThermalSettings ts;
        if (!op_thermal_settings(out, p, analysis, &ts)) return;
        ThermalCase *c = calloc(1, sizeof *c);
        if (!c) {
            op_fail(out, NV_ERR_RESOURCE_LIMIT, NULL, "out of memory");
            return;
        }
        JsonValue *errors = json_array(), *warnings = json_array();
        bool ready = thermal_case_build(e->proj, &ts, c, errors, warnings);
        JsonValue *v = json_object();
        json_set_string(v, "analysis", analysis);
        json_set_bool(v, "ready", ready);
        json_set(v, "errors", errors);
        json_set(v, "warnings", warnings);
        if (c->nnodes) json_set(v, "model", thermal_case_model_json(c));
        json_set(v, "assumptions", assumptions_json(e->proj));
        json_set_string(v, "next_step", ready ? "analysis_run starts the solve as a job" : "fix the listed errors, then validate again");
        thermal_case_free(c);
        op_succeed(out, v);
        return;
    }
    StaticSettings s;
    if (!parse_settings(out, p, &s)) return;
    StaticModel m;
    JsonValue *errors = json_array(), *warnings = json_array();
    bool ready = static_model_build(e->proj, &s, &m, errors, warnings);
    JsonValue *v = json_object();
    json_set_string(v, "analysis", "static_structural");
    json_set_bool(v, "ready", ready);
    json_set(v, "errors", errors);
    json_set(v, "warnings", warnings);
    if (m.fixed) json_set(v, "model", static_model_summary_json(&m));
    if (ready) {
        char hash[65];
        json_free(run_spec(e, &s, &m, NULL, NULL, hash));
        json_set_string(v, "spec_hash", hash);
    }
    json_set(v, "assumptions", assumptions_json(e->proj));
    json_set_string(v, "next_step", ready ? "analysis_run starts the solve as a job" : "fix the listed errors (each carries a hint), then validate again");
    static_model_free(&m);
    op_succeed(out, v);
}

/* GOALS.md G17 step 9: a printed answer without walls and infill, asked on a voxel mesh of a part with surfaces inclined
 * to the grid, is solved on TET10, because the voxels' steps distort the stress there (step 8: the ratio 5 to 24 % low on
 * a ring and a hole, and 18 % higher than TET10's at the same size on a small fillet). The part is meshed as
 * mesh_generate with method tet and order 2 would mesh it, at the voxel size within 150 000 elements (the voxel
 * autosize's budget), the size growing by half again when the mesher refuses that many, at most three times (twice the
 * voxel size, tried first, left a coarse edge's peak 12 % low on a ring); the project keeps that mesh.
 * material_model.mesh "as_meshed" keeps the voxels. *record receives what was done (NULL when nothing applies); false
 * only for an invalid request. When TET10 meshing fails the voxels stay, and the record says why. */
static bool printed_mesh_choice(Engine *e, const JsonValue *mm, JsonValue **record, OpResult *out) {
    *record = NULL;
    if (!mm || mm->type != JSON_OBJECT || strcmp(json_get_str(mm, "type", ""), "orthotropic")) return true;
    const char *choice = json_get_str(mm, "mesh", "auto");
    if (strcmp(choice, "auto") && strcmp(choice, "as_meshed")) {
        op_fail(out, NV_ERR_INVALID_PARAMS, "auto (the default) or as_meshed", "material_model.mesh '%s' is neither auto nor as_meshed", choice);
        return false;
    }
    Project *proj = e->proj;
    MeshState *ms = &proj->mesh;
    if (!strcmp(choice, "as_meshed") || json_get(mm, "walls") || json_get(mm, "infill") || !ms->valid || ms->hm.elem_type != SOLID_ELEM_HEX8 ||
        ms->include_plate)
        return true;
    int nstair = 0;
    for (int f = 0; f < ms->hm.nfaces; f++) {
        int bi = ms->hm.body[ms->hm.face_elem[f]];
        const Body *b = bi >= 0 && bi < ms->nbodies ? project_body(proj, ms->body_name[bi]) : NULL;
        if (b && b->role != ROLE_SUPPORT && mesh_face_staircase(&ms->hm, b, f) > 1 + 1e-9) nstair++;
    }
    if (!nstair) return true;
    double hv = fmin(ms->h[0], fmin(ms->h[1], ms->h[2])), hs = hv;
    int voxels = ms->hm.nelems;
    char why[600] = "";
    for (int attempt = 0; attempt < 4; attempt++, hs *= 1.5) {
        JsonValue *mp = json_object();
        char size[64];
        snprintf(size, sizeof size, "%.6g mm", 1e3 * hs);
        json_set_string(mp, "method", "tet"), json_set_string(mp, "surface_size", size), json_set_int(mp, "order", 2);
        json_set_int(mp, "max_elements", 150000);
        OpResult mr;
        memset(&mr, 0, sizeof mr);
        op_mesh_generate_call(e, mp, &mr);
        json_free(mp);
        if (mr.ok) {
            const JsonValue *me = json_get(mr.value, "mesh");
            JsonValue *r = json_object();
            json_set_string(r, "solved_on", "TET10");
            json_set_number(r, "surface_size_mm", 1e3 * hs);
            json_set_int(r, "elements", json_get_int(me, "elements", 0));
            json_set_number(r, "replaced_voxel_size_mm", 1e3 * hv);
            json_set_int(r, "replaced_voxels", voxels);
            json_set_int(r, "inclined_voxel_faces", nstair);
            json_set_string(r, "why", "the part has surfaces inclined to the voxel grid, whose steps distort a printed part's stress there (GOALS.md "
                                      "G17 step 8: the strength ratio 5 to 24 % low on a ring and a hole, 18 % higher than TET10's on a small "
                                      "fillet); TET10 follows the surface (within 1.2 % on that ring and hole), meshed at the voxel size within "
                                      "150 000 elements. The project keeps this mesh; mesh_generate makes voxels again for the "
                                      "analyses that need them, and material_model.mesh \"as_meshed\" solves on the mesh as it is (GOALS.md G17 "
                                      "step 9)");
            json_set_string(r, "check", "a fillet or hole only a few surface cells across reads differently at half the surface size "
                                        "(GOALS.md G17 step 9: a 5 mm fillet moved 8 % between 2.5 and 1.25 mm): before relying on a stress "
                                        "there, repeat with mesh_generate {method: tet, order: 2} at half this surface size");
            op_result_free(&mr);
            *record = r;
            return true;
        }
        snprintf(why, sizeof why, "%s", json_get_str(mr.error, "message", "TET10 meshing failed"));
        bool limit = !strcmp(json_get_str(mr.error, "code", ""), nv_err_name(NV_ERR_RESOURCE_LIMIT));
        op_result_free(&mr);
        if (!limit) break;
    }
    JsonValue *r = json_object();
    json_set_string(r, "solved_on", "voxels");
    json_set_string(r, "tet10_refused", why);
    json_set_int(r, "inclined_voxel_faces", nstair);
    json_set_string(r, "why", "TET10 meshing failed, so the voxels stay: where a surface is inclined to their grid the stated ratio reads low, "
                              "and the answer says where (GOALS.md G17 steps 8 and 9)");
    *record = r;
    return true;
}

static void op_analysis_run(Engine *e, JsonValue *p, OpResult *out) {
    if (!op_need_project(e, out)) return;
    const char *analysis = json_get_str(p, "analysis", "static_structural");
    const JsonValue *sensitivity = json_get(p, "sensitivity");
    if (sensitivity && strcmp(analysis, "static_structural") != 0) {
        op_fail(out, NV_ERR_INVALID_PARAMS, "omit sensitivity, or run static_structural", "sensitivity applies to static_structural analyses, not to %s",
                analysis);
        return;
    }
    if (strcmp(analysis, "static_structural") != 0) {
        op_thermal_submit(e, p, out, analysis);
        return;
    }
    Project *proj = e->proj;
    StaticSettings s;
    if (!parse_settings(out, p, &s)) return;
    char err[1024], tmp[NV_PATH_MAX];
    if (!engine_resolve_write_path(e, NULL, proj->dir, true, false, tmp, sizeof tmp, err, sizeof err)) {
        op_fail(out, NV_ERR_PERMISSION, "the project folder must be writable to store the run", "%s", err);
        return;
    }
    StaticResults *r = calloc(1, sizeof *r);
    if (!r) {
        op_fail(out, NV_ERR_RESOURCE_LIMIT, NULL, "out of memory");
        return;
    }
    JsonValue *mesh_choice = NULL; /* a printed answer on a curved voxel part: TET10 first (G17 step 9) */
    if (!printed_mesh_choice(e, json_get(p, "material_model"), &mesh_choice, out)) {
        static_results_free(r);
        return;
    }
    JsonValue *errors = json_array(), *warnings = json_array();
    if (mesh_choice) {
        JsonValue *w = json_object();
        bool tet = !strcmp(json_get_str(mesh_choice, "solved_on", ""), "TET10");
        json_set_string(w, "code", tet ? "MESHED_TET10_FOR_PRINTED_ANSWER" : "TET10_MESHING_FAILED");
        json_set_string(w, "message", json_get_str(mesh_choice, "why", ""));
        json_push(warnings, w);
    }
    if (!static_model_build(proj, &s, &r->model, errors, warnings)) {
        const JsonValue *first = json_at(errors, 0);
        NvErr code = nv_err_from_name(json_get_str(first, "code", "PRECONDITION_FAILED"));
        char msg[1024];
        snprintf(msg, sizeof msg, "%s", json_get_str(first, "message", "the setup is invalid"));
        char hint[512];
        snprintf(hint, sizeof hint, "%s", json_get_str(first, "hint", "run setup_validate for the full report"));
        op_fail(out, code, hint, "the setup cannot be solved: %s%s", msg, json_len(errors) > 1 ? " (further problems in details.errors)" : "");
        op_fail_detail(out, "errors", errors);
        op_fail_detail(out, "warnings", warnings);
        static_results_free(r), json_free(mesh_choice);
        return;
    }
    json_free(errors);
    /* a printed part (G17): material_model "orthotropic" solves it as a printed solid with its strength criterion */
    const JsonValue *mm = json_get(p, "material_model");
    if (mm && mm->type == JSON_OBJECT && strcmp(json_get_str(mm, "type", "project_material"), "project_material")) {
        if (strcmp(json_get_str(mm, "type", ""), "orthotropic")) {
            op_fail(out, NV_ERR_INVALID_PARAMS, "material_model.type is project_material or orthotropic", "unknown material model '%s'",
                    json_get_str(mm, "type", ""));
            json_free(warnings), static_results_free(r), json_free(mesh_choice);
            return;
        }
        if (!mech_static_printed_attach(proj, mm, r, out)) {
            json_free(warnings), static_results_free(r), json_free(mesh_choice);
            return;
        }
    }
    if (sensitivity) { /* the shape sensitivity (static_shape.c): refused here, before a job, when it does not apply */
        char scode[48] = "", serr[800] = "";
        if (!static_shape_prepare(proj, sensitivity, r, scode, sizeof scode, serr, sizeof serr)) {
            op_fail(out, nv_err_from_name(scode), "docs/analysis.md, \"Shape sensitivity\", lists what the derivative covers", "%s", serr);
            json_free(warnings), static_results_free(r), json_free(mesh_choice);
            return;
        }
    }
    char hash[65];
    JsonValue *spec = run_spec(e, &s, &r->model, mech_static_printed_description(r), sensitivity, hash);
    char active[64];
    if (!json_get_bool(p, "allow_duplicate", false) && jobs_find_active(e->jobs, hash, active, sizeof active)) {
        JsonValue *v = json_object();
        json_set_string(v, "job_id", active);
        json_set_bool(v, "deduplicated", true);
        json_set_string(v, "spec_hash", hash);
        json_set_string(v, "message", "an identical analysis is already queued or running; its job is returned instead of starting a second one");
        if (mesh_choice) json_set(v, "mesh_choice", mesh_choice);
        json_free(spec), json_free(warnings);
        static_results_free(r);
        op_succeed(out, v);
        return;
    }
    char id[64], runs[NV_PATH_MAX], dir[NV_PATH_MAX], specpath[NV_PATH_MAX];
    jobs_new_id(e->jobs, id, sizeof id);
    path_join(runs, sizeof runs, proj->dir, "runs");
    path_join(dir, sizeof dir, runs, id);
    if (path_exists(dir) || !engine_resolve_write_path(e, NULL, dir, true, true, dir, sizeof dir, err, sizeof err)) {
        json_free(spec), json_free(warnings), json_free(mesh_choice);
        static_results_free(r);
        op_fail(out, NV_ERR_IO, NULL, "cannot create the run directory %s%s%s", dir, err[0] ? ": " : "", err);
        return;
    }
    char now[32];
    iso_time_now(now, sizeof now);
    json_set_string(spec, "job_id", id);
    json_set_string(spec, "created", now);
    json_set_int(spec, "project_revision", (long long)proj->revision);
    json_set_string(spec, "spec_hash", hash);
    json_set_string(spec, "spec_hash_covers", "every field except job_id, created, project_revision and spec_hash");
    path_join(specpath, sizeof specpath, dir, "spec.json");
    bool written = json_write_file(specpath, spec, JSON_PRETTY | JSON_SORTED);
    json_free(spec);
    if (!written) {
        json_free(warnings), json_free(mesh_choice);
        static_results_free(r);
        op_fail(out, NV_ERR_IO, NULL, "cannot write %s", specpath);
        return;
    }
    JsonValue *model = static_model_summary_json(&r->model), *warn_copy = json_clone(warnings);
    snprintf(r->job_id, sizeof r->job_id, "%s", id);
    snprintf(r->run_dir, sizeof r->run_dir, "%s", dir);
    r->build_warnings = warnings;
    JobSpec js = {id, "static_structural", json_get_str(p, "label", ""), dir, hash, proj->id, proj->name, proj->revision, r, static_job_run, static_results_free};
    if (!jobs_submit(e->jobs, &js, err, sizeof err)) {
        json_free(model), json_free(warn_copy), json_free(mesh_choice);
        op_fail(out, NV_ERR_BUSY, "check job_list and retry when jobs have finished", "%s", err);
        return;
    }
    JsonValue *v = json_object();
    json_set_string(v, "job_id", id);
    json_set_string(v, "state", "queued");
    json_set_string(v, "analysis", "static_structural");
    json_set_string(v, "run_directory", dir);
    json_set_string(v, "spec_file", specpath);
    json_set_string(v, "spec_hash", hash);
    json_set(v, "model", model);
    json_set(v, "warnings", warn_copy);
    if (mesh_choice) json_set(v, "mesh_choice", mesh_choice);
    json_set_string(v, "next_step",
                    "poll job_status with {\"job_id\": \"...\", \"wait_seconds\": 30} until the state is succeeded, failed or cancelled; then use "
                    "results_query, results_render and results_export");
    op_succeed(out, v);
}

bool op_project_run_dir(Engine *e, const char *id, char *out, size_t cap) {
    bool ok = false;
    engine_lock(e);
    Project *proj = engine_project_locked(e);
    if (proj && job_id_valid(id)) {
        char runs[NV_PATH_MAX];
        ok = path_join(runs, sizeof runs, proj->dir, "runs") && path_join(out, cap, runs, id) && path_is_dir(out);
    }
    engine_unlock(e);
    return ok;
}

/* the runs folders the index covers: the open project's first, then <workspace>/<name>/runs of every project in the
 * workspace; malloc'd, free with free_folders */
static int runs_folders(Engine *e, char ***out) {
    int n = 0, cap = 16;
    char **f = malloc((size_t)cap * sizeof *f);
    if (!f) {
        *out = NULL;
        return 0;
    }
    engine_lock(e);
    Project *proj = engine_project_locked(e);
    char p[NV_PATH_MAX], own[NV_PATH_MAX] = "", real[NV_PATH_MAX];
    if (proj && path_join(p, sizeof p, proj->dir, "runs") && path_is_dir(p) && (f[n] = strdup(p))) {
        n++;
        if (!path_real(p, own, sizeof own)) own[0] = 0;
    }
    engine_unlock(e);
    int first_ws = n;
    DIR *d = opendir(e->cfg.workspace);
    struct dirent *de;
    while (d && (de = readdir(d))) {
        if (de->d_name[0] == '.') continue;
        char proj_dir[NV_PATH_MAX];
        if (!path_join(proj_dir, sizeof proj_dir, e->cfg.workspace, de->d_name) || !path_join(p, sizeof p, proj_dir, "runs") || !path_is_dir(p)) continue;
        bool canonical = path_real(p, real, sizeof real); /* run directories are reported by their canonical path in every session */
        if (own[0] && canonical && !strcmp(real, own)) continue; /* the open project, already first */
        if (n == cap) {
            char **g = realloc(f, (size_t)(2 * cap) * sizeof *g);
            if (!g) break;
            f = g, cap *= 2;
        }
        f[n] = strdup(canonical ? real : p);
        if (f[n]) n++;
    }
    if (d) closedir(d);
    /* readdir order is the file system's: sort the workspace folders so that the first folder of a duplicated job id is
     * always the same one */
    for (int i = first_ws + 1; i < n; i++)
        for (int j = i; j > first_ws && strcmp(f[j - 1], f[j]) > 0; j--) {
            char *t = f[j];
            f[j] = f[j - 1], f[j - 1] = t;
        }
    *out = f;
    return n;
}

static void free_folders(char **f, int n) {
    for (int i = 0; i < n; i++) free(f[i]);
    free(f);
}

bool op_find_disk_run(Engine *e, const char *id, RunEntry *out) {
    if (!job_id_valid(id)) return false;
    char **f = NULL;
    int n = runs_folders(e, &f);
    bool found = runindex_find(e->runs, (const char *const *)f, n, id, out);
    free_folders(f, n);
    return found;
}

bool op_disk_results_dir(Engine *e, const char *id, const char *results_file, char *dir, size_t cap, OpResult *out) {
    RunEntry re;
    if (!op_find_disk_run(e, id, &re)) {
        op_fail(out, NV_ERR_NOT_FOUND, "job_list shows the jobs of this session and the run directories of the open project and the workspace",
                "no job '%s' in this session, in the runs folder of the open project or in a project of the workspace (%s)", id, e->cfg.workspace);
        return false;
    }
    if (!strcmp(re.state, "unreadable")) {
        op_fail(out, NV_ERR_IO, "run the analysis again; the damaged run directory can be deleted", "the run directory of '%s' is unreadable: %s", id, re.reason);
        op_fail_detail(out, "run_directory", json_string(re.run_dir));
        return false;
    }
    if (strcmp(re.state, "succeeded")) {
        bool resumable = re.has_checkpoint && (!strcmp(re.state, "interrupted") || !strcmp(re.state, "paused") || !strcmp(re.state, "cancelled"));
        op_fail(out, NV_ERR_PRECONDITION,
                re.elsewhere ? "wait for it: job_status reports its state from the run directory, and its results appear when it finishes"
                : resumable  ? "job_resume continues the run from its checkpoint (open its project first); a partial history is not published as results"
                             : "job_status shows why it did not finish",
                "job '%s' is %s and has no results: %s%s%s", id, re.state, re.reason, re.error[0] ? ": " : "", re.error);
        op_fail_detail(out, "run_directory", json_string(re.run_dir));
        return false;
    }
    if (results_file && strcmp(re.results_file, results_file)) {
        op_fail(out, NV_ERR_UNSUPPORTED, "use the operations of its kind", "job '%s' (%s) has no %s that this operation reads", id, re.kind[0] ? re.kind : "unknown kind",
                results_file);
        return false;
    }
    snprintf(dir, cap, "%s", re.run_dir);
    return true;
}

static void op_job_status(Engine *e, JsonValue *p, OpResult *out) {
    const char *id = json_get_str(p, "job_id", "");
    JsonValue *st = jobs_status_json(e->jobs, id, json_get_num(p, "wait_seconds", 0));
    /* a job this session only loaded results of is reported as its run directory says, as in any other session */
    bool loaded = st && !strncmp(json_get_str(st, "source", ""), "run directory", 13);
    RunEntry re;
    if (st && !(loaded && op_find_disk_run(e, id, &re))) {
        op_succeed(out, st);
        return;
    }
    bool in_memory = loaded && json_get_bool(st, "results_in_memory", false);
    json_free(st);
    /* a job of an earlier session or another process: what its run directory says (runindex.h) */
    if (loaded || op_find_disk_run(e, id, &re)) {
        JsonValue *v = runentry_json(&re, true);
        if (loaded) json_set_bool(v, "results_in_memory", in_memory);
        char path[NV_PATH_MAX], err[512];
        if (!strcmp(re.state, "succeeded") && re.has_summary) {
            path_join(path, sizeof path, re.run_dir, "summary.json");
            JsonError je;
            JsonValue *summary = json_read_file(path, (size_t)64 << 20, &je);
            if (summary) json_set(v, "summary", summary);
        }
        ThermalCheckpoint *ck = strcmp(re.state, "succeeded") && re.has_checkpoint ? thermal_checkpoint_read(re.run_dir, true, err, sizeof err) : NULL;
        if (ck) {
            json_set(v, "checkpoint", thermal_checkpoint_info_json(ck));
            thermal_checkpoint_free(ck);
        }
        if (!strcmp(re.state, "interrupted") || !strcmp(re.state, "unknown"))
            json_set_string(v, "message", ck ? "the run stopped before it finished, but it has a checkpoint" : "the run did not finish: there are no results");
        if (ck && !re.elsewhere) {
            JsonValue *rec = json_set_array(v, "recovery_options");
            json_push(rec, json_string("job_resume continues it from the checkpoint time, provided mesh, materials, conditions and settings are unchanged"));
            json_push(rec, json_string("analysis_run starts it again from the beginning"));
        }
        op_succeed(out, v);
        return;
    }
    op_fail(out, NV_ERR_NOT_FOUND, "job_list shows the jobs of this session and the run directories of the open project and the workspace",
            "no job '%s' in this session, in the runs folder of the open project or in a project of the workspace", id);
}

static void op_job_cancel(Engine *e, JsonValue *p, OpResult *out) {
    const char *id = json_get_str(p, "job_id", "");
    JobState st;
    if (!jobs_cancel(e->jobs, id, &st)) {
        RunEntry re;
        if (op_find_disk_run(e, id, &re)) {
            if (re.elsewhere) {
                op_fail(out, NV_ERR_PRECONDITION, "cancel it through the server or session that runs it",
                        "job '%s' is %s in another process (pid %ld); only that process can cancel it", id, re.state, re.pid);
                return;
            }
            JsonValue *v = json_object();
            json_set_string(v, "job_id", id);
            json_set_string(v, "state", re.state);
            json_set_string(v, "note", "the job ran in an earlier session or another process and is not running: nothing to cancel");
            op_succeed(out, v);
            return;
        }
        op_fail(out, NV_ERR_NOT_FOUND, "job_list shows the jobs of this session", "no job '%s' in this session", id);
        return;
    }
    JsonValue *v = json_object();
    json_set_string(v, "job_id", id);
    json_set_string(v, "state", job_state_name(st));
    json_set_string(v, "note",
                    st == JOB_RUNNING ? "cancellation requested: the solve stops at its next progress check; poll job_status"
                                      : (st == JOB_CANCELLED ? "the job is cancelled" : "the job had already finished and is unchanged"));
    op_succeed(out, v);
}

static void checkpoint_request(Engine *e, JsonValue *p, OpResult *out, bool pause) {
    const char *id = json_get_str(p, "job_id", "");
    JobState st;
    void *data = NULL;
    char kind[32] = "";
    if (!jobs_acquire(e->jobs, id, &st, &data, kind, sizeof kind, NULL, 0)) {
        RunEntry re;
        if (op_find_disk_run(e, id, &re) && re.elsewhere)
            op_fail(out, NV_ERR_PRECONDITION, "ask the server or session that runs it", "job '%s' is %s in another process (pid %ld); only that process can %s it",
                    id, re.state, re.pid, pause ? "pause" : "checkpoint");
        else
            op_fail(out, NV_ERR_NOT_FOUND, "job_list shows the jobs of this session", "no job '%s' running in this session", id);
        return;
    }
    if (data) jobs_release(e->jobs, id);
    if (!transient_analysis_kind(kind)) {
        op_fail(out, NV_ERR_UNSUPPORTED, "a static or steady analysis is one solve; cancel it with job_cancel if needed",
                "job '%s' is a %s analysis, which has no checkpoints", id, kind);
        return;
    }
    jobs_request_checkpoint(e->jobs, id, pause, &st);
    JsonValue *v = json_object();
    json_set_string(v, "job_id", id);
    json_set_string(v, "state", job_state_name(st));
    bool active = st == JOB_RUNNING || st == JOB_QUEUED;
    json_set_bool(v, "requested", active);
    json_set_string(v, "note", !active ? "the job is not active: nothing to checkpoint"
                               : pause ? "the job writes a checkpoint at its next accepted step and stops in state paused; job_resume continues it"
                                       : "a checkpoint is written at the next accepted step and the job continues; job_status reports it under checkpoint");
    op_succeed(out, v);
}

static void op_job_checkpoint(Engine *e, JsonValue *p, OpResult *out) { checkpoint_request(e, p, out, false); }
static void op_job_pause(Engine *e, JsonValue *p, OpResult *out) { checkpoint_request(e, p, out, true); }

static void op_job_resume(Engine *e, JsonValue *p, OpResult *out) {
    if (!op_need_project(e, out)) return;
    op_thermal_resume(e, p, out);
}

typedef struct {
    const char *id;
    JsonValue *session; /* the entry of a job of this session (borrowed from the session list) */
    const char *dir;    /* or the run directory of a job on disk */
} ListItem;

static int cmp_item_newest(const void *a, const void *b) {
    const ListItem *x = a, *y = b;
    int c = job_id_compare(y->id, x->id);
    if (c) return c;
    return (x->session == NULL) - (y->session == NULL);
}

/* the jobs of this session and the run directories on disk, one entry per job id, newest first */
static void op_job_list(Engine *e, JsonValue *p, OpResult *out) {
    int limit = (int)json_get_int(p, "limit", 32);
    JsonValue *mem = jobs_list_json(e->jobs, 0);
    char **f = NULL;
    int nf = runs_folders(e, &f);
    RunRef *refs = NULL;
    int nref = runindex_scan((const char *const *)f, nf, &refs);
    size_t nmem = json_len(mem);
    ListItem *it = malloc(((size_t)nref + nmem + 1) * sizeof *it);
    if (!it) {
        json_free(mem), runrefs_free(refs, nref), free_folders(f, nf);
        op_fail(out, NV_ERR_RESOURCE_LIMIT, NULL, "out of memory listing %d run directories", nref);
        return;
    }
    int n = 0, nsession = 0, ndisk = 0;
    for (size_t i = 0; i < nmem; i++) {
        JsonValue *j = json_at(mem, i);
        const char *id = json_get_str(j, "job_id", "");
        /* a job loaded from its run directory in this session is listed with what its run directory says */
        bool loaded = !strncmp(json_get_str(j, "source", ""), "run directory", 13);
        bool on_disk = false;
        for (int k = 0; loaded && k < nref && !on_disk; k++) on_disk = !strcmp(refs[k].id, id);
        if (on_disk) continue;
        it[n++] = (ListItem){id, j, NULL};
        nsession++;
    }
    for (int k = 0; k < nref; k++) {
        bool in_session = false;
        for (int i = 0; i < n && !in_session; i++) in_session = it[i].session && !strcmp(it[i].id, refs[k].id);
        if (in_session) continue;
        it[n++] = (ListItem){refs[k].id, NULL, refs[k].dir};
        ndisk++;
    }
    if (n > 1) qsort(it, (size_t)n, sizeof *it, cmp_item_newest);
    JsonValue *v = json_object(), *arr = json_set_array(v, "jobs");
    int unreadable = 0;
    for (int i = 0; i < n && i < limit; i++) {
        if (it[i].session) {
            json_push(arr, json_clone(it[i].session));
            continue;
        }
        RunEntry re;
        runindex_get(e->runs, it[i].id, it[i].dir, &re);
        unreadable += !strcmp(re.state, "unreadable");
        json_push(arr, runentry_json(&re, false));
    }
    json_set_int(v, "total", n);
    json_set_int(v, "listed", n < limit ? n : limit);
    json_set_int(v, "of_this_session", nsession);
    json_set_int(v, "from_run_directories", ndisk);
    if (unreadable) json_set_int(v, "unreadable_listed", unreadable);
    JsonValue *fo = json_set_array(v, "runs_folders");
    for (int i = 0; i < nf; i++) json_push(fo, json_string(f[i]));
    json_set_string(v, "note",
                    "jobs of this session and of the run directories of the open project and of every project in the workspace, newest first by job "
                    "id; a job queued or running in another process is reported as that process recorded it, never as finished");
    free(it);
    json_free(mem);
    runrefs_free(refs, nref);
    free_folders(f, nf);
    op_succeed(out, v);
}

const OpBinding OPS_ANALYSIS_BINDINGS[] = {
    {"setup_validate", op_setup_validate},
    {"analysis_run", op_analysis_run},
    {"job_status", op_job_status},
    {"job_cancel", op_job_cancel},
    {"job_checkpoint", op_job_checkpoint},
    {"job_pause", op_job_pause},
    {"job_resume", op_job_resume},
    {"job_list", op_job_list},
    {NULL, NULL},
};
