/* steady_run.c - the steady thermal and steady thermomechanical jobs (docs/platform/README.md section 5): the conduction
 * problem without time, solved once and iterated to convergence on temperature-dependent conductivity and radiation
 * (thermal_step with no time step), the structure solved once on that temperature, results stored as one state that
 * the transient result operations read, and a summary with the convergence and the energy balance in watts */
#include "../core/sha256.h"
#include "../fem/dense.h"
#include "../threads.h"
#include "contact.h"
#include "transient_analysis.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double wall_now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static JsonValue *at_mm(const ThermalCase *c, int n) {
    return json_vec3(1e3 * c->xyz[3 * (size_t)n], 1e3 * c->xyz[3 * (size_t)n + 1], 1e3 * c->xyz[3 * (size_t)n + 2]);
}

/* the heat every condition, source and interface exchanges with the body, in watts: what enters and what leaves through
 * each, from the solver's own ledger of the converged state (face by face and node by node) */
static JsonValue *energy_balance_json(const ThermalCase *c, const ThermalStepStats *st) {
    JsonValue *eb = json_object();
    double in = 0, out = 0;
    JsonValue *conds = json_set_array(eb, "conditions");
    for (int b = 0; b < c->nbc && b < THERMAL_MAX_GROUPS; b++) {
        const SaBcInfo *bi = &c->bc[b];
        if (bi->kind == BC_HEAT_SOURCE) continue; /* volumetric: counted per body under sources */
        bool node = bi->kind == BC_TEMPERATURE;
        double gin = node ? st->group_prescribed_in[b] : st->group_boundary_in[b], gout = node ? st->group_prescribed_out[b] : st->group_boundary_out[b];
        JsonValue *o = json_object();
        json_set_string(o, "name", bi->name);
        json_set_string(o, "kind", bc_kind_name(bi->kind));
        if (bi->selection[0]) json_set_string(o, "applies_to", bi->selection);
        json_set_number(o, "into_body_w", node ? st->group_prescribed[b] : st->group_boundary[b]);
        json_set_number(o, "in_w", gin);
        json_set_number(o, "out_w", gout);
        json_push(conds, o);
        in += gin, out += gout;
    }
    JsonValue *src = json_set_array(eb, "sources");
    for (int g = 0; g <= c->nbodies && g < THERMAL_MAX_GROUPS; g++) {
        double q = st->group_source[g];
        if (q == 0) continue;
        JsonValue *o = json_object();
        json_set_string(o, "body", g < c->nbodies ? c->body_name[g] : "build_plate");
        json_set_number(o, "power_w", q);
        json_push(src, o);
        if (q > 0) in += q;
        else out -= q;
    }
    if (c->ncontacts > 0) {
        JsonValue *ifs = json_set_array(eb, "interfaces");
        for (int i = 0; i < c->ncontacts && i < THERMAL_MAX_GROUPS; i++) {
            JsonValue *o = json_object();
            json_set_string(o, "name", c->contact[i].name);
            json_set_string(o, "body_a", c->contact[i].body_a);
            json_set_string(o, "body_b", c->contact[i].body_b);
            if (c->contact[i].model == CONTACT_PERFECT) json_set_string(o, "heat", "not measured: perfect contact shares nodes");
            else json_set_number(o, "heat_b_to_a_w", st->interface_heat[i]);
            json_push(ifs, o);
        }
    }
    json_set_number(eb, "heat_in_w", in);
    json_set_number(eb, "heat_out_w", out);
    json_set_number(eb, "net_w", in - out);
    double big = fmax(in, out);
    json_set_number(eb, "relative_imbalance", big > 0 ? fabs(in - out) / big : 0);
    json_set_number(eb, "solver_balance_error", st->balance_error);
    json_set_string(eb, "note",
                    "watts at the steady state. in_w and out_w are the gross heat that enters and leaves through each condition, face by face "
                    "(a prescribed temperature node by node, as the reaction of the constraint); into_body_w is their difference. Sources "
                    "are volumetric heat per body. At a steady state nothing is stored, so heat_in_w equals heat_out_w up to the linear "
                    "solver's tolerance: relative_imbalance is that closure");
    return eb;
}

static JsonValue *steady_summary_json(const ThermalCase *c, const ThermalStepStats *st, double seconds, double structure_seconds) {
    const ThermalSettings *set = &c->settings;
    JsonValue *o = json_object();
    json_set_string(o, "analysis", thermal_case_analysis(set));
    json_set(o, "model", thermal_case_model_json(c));
    const double *T = c->T;
    int imin = 0, imax = 0;
    for (int n = 1; n < c->nnodes; n++) {
        if (T[n] < T[imin]) imin = n;
        if (T[n] > T[imax]) imax = n;
    }
    JsonValue *tm = json_set_object(o, "temperature");
    json_set_number(tm, "min_c", T[imin] - 273.15);
    json_set_number(tm, "max_c", T[imax] - 273.15);
    json_set(tm, "min_at_mm", at_mm(c, imin));
    json_set(tm, "max_at_mm", at_mm(c, imax));
    JsonValue *cv = json_set_object(o, "convergence");
    json_set_bool(cv, "converged", true);
    json_set_bool(cv, "nonlinear", st->nonlinear);
    json_set_int(cv, "iterations", st->picard_iterations);
    json_set_number(cv, "last_change_k", st->last_change);
    json_set_number(cv, "temperature_tolerance_k", set->picard_tol);
    json_set_number(cv, "smallest_relaxation", st->relaxation);
    json_set_string(cv, "measure",
                    st->nonlinear ? "the largest temperature correction of the last iteration, below temperature_tolerance_k (Picard iteration with "
                                    "Newton linearisation of radiation and Aitken relaxation)"
                                  : "a linear problem: one solve, exact to the linear solver's tolerance");
    JsonValue *ls = json_set_object(cv, "linear_solver");
    json_set_string(ls, "method", st->linear_method ? st->linear_method : "");
    json_set_int(ls, "iterations", st->linear_iterations);
    json_set_number(ls, "last_relative_residual", st->linear_residual);
    if (st->amg_setups > 0) {
        JsonValue *mg = json_set_object(ls, "multigrid");
        json_set_int(mg, "hierarchies_built", st->amg_setups);
        json_set_int(mg, "levels", st->amg_levels);
        json_set_number(mg, "operator_complexity", st->amg_operator_complexity);
    }
    if (st->factorizations > 0) json_set_int(ls, "factorizations", st->factorizations);
    json_set_number(ls, "setup_seconds", st->seconds_setup);
    JsonValue *ws = json_set_object(cv, "seconds");
    json_set_number(ws, "total", seconds);
    json_set_number(ws, "assembly", st->seconds_assembly);
    json_set_number(ws, "solve", st->seconds_solve);
    json_set_number(ws, "energy", st->seconds_energy);
    if (c->has_mech) json_set_number(ws, "structure", structure_seconds);
    json_set(o, "energy_balance_w", energy_balance_json(c, st));
    if (c->has_mech) {
        JsonValue *sm = json_set_object(o, "structure");
        json_set_number(sm, "max_displacement_mm", 1e3 * c->mech_umax[0]);
        json_set_number(sm, "peak_von_mises_mpa", 1e-6 * c->mech_peak[0]);
        json_set_number(sm, "stress_free_temperature_c", set->reference_temperature - 273.15);
        json_set_string(sm, "coupling",
                        "one-way: the structure is solved once on the steady temperature, with the thermal strain from the stress-free temperature "
                        "and the modulus at the local temperature; nothing feeds back into the temperature");
    }
    JsonValue *as = json_set_object(o, "assessment");
    json_set_string(as, "execution", "COMPLETED");
    double in = json_get_num(json_get(o, "energy_balance_w"), "heat_in_w", 0), out = json_get_num(json_get(o, "energy_balance_w"), "heat_out_w", 0);
    double imb = fmax(in, out) > 0 ? fabs(in - out) / fmax(in, out) : 0;
    JsonValue *cs = json_set_object(as, "conservation");
    json_set_number(cs, "relative_imbalance", imb);
    json_set_bool(cs, "passed", imb < 1e-6);
    json_set_string(as, "spatial",
                    "not estimated: one mesh was solved. Repeat with a finer element_size; voxel boundaries are staircases, so convection and "
                    "radiation act on the mesh area and surface temperatures on curved faces depend on the element size");
    json_set(as, "element_size_mm", json_vec3(1e3 * c->h[0], 1e3 * c->h[1], 1e3 * c->h[2]));
    json_set_string(as, "experimental_validation", "none: no comparison with measurements is part of this run");
    json_set(o, "setup_warnings", c->build_warnings ? json_clone(c->build_warnings) : json_array());
    JsonValue *notes = json_set_array(o, "interpretation");
    json_push(notes, json_string("A steady state: the temperature at which every node's heat balance vanishes, for the conditions as given and held forever. "
                                 "It is the long-time limit of a transient run with the same conditions; how long the part takes to get there is not "
                                 "part of this answer (run transient_thermal for that)."));
    json_push(notes, json_string("Latent heat and heat capacity play no part in a steady state; conductivity may depend on temperature, and radiation "
                                 "is to one ambient temperature per condition."));
    if (c->has_mech)
        json_push(notes, json_string("The structure is linear elastic, solved once on the steady temperature: thermal stresses of the steady field, not "
                                     "residual stresses."));
    JsonValue *units = json_set_object(o, "units");
    json_set_string(units, "temperature", "degC");
    json_set_string(units, "power", "W");
    json_set_string(units, "length", "mm");
    json_set_string(units, "stress", "MPa");
    return o;
}

bool steady_job_run(Job *job, void *data, char *code, size_t codelen, char *err, size_t errlen) {
    ThermalCase *c = data;
    const ThermalSettings *set = &c->settings;
    int nn = c->nnodes, ne = c->nelems;
    int threads = cpu_perf_count();
    ThreadPool *pool = pool_create(threads > 0 ? threads : 1);
    snprintf(c->status, sizeof c->status, "RUNNING");
    job_progress(job, 0.02, "building the thermal system");
    int *elem_group = malloc((size_t)(ne > 0 ? ne : 1) * sizeof(int));
    double *T0 = malloc((size_t)(nn > 0 ? nn : 1) * sizeof(double)), *T1 = malloc((size_t)(nn > 0 ? nn : 1) * sizeof(double));
    if (!elem_group || !T0 || !T1) {
        free(elem_group), free(T0), free(T1), pool_destroy(pool);
        snprintf(code, codelen, "RESOURCE_LIMIT");
        snprintf(err, errlen, "out of memory building the thermal system");
        return false;
    }
    for (int e = 0; e < ne; e++) elem_group[e] = c->elem_body[e] >= 0 ? c->elem_body[e] : c->nbodies; /* the plate after the bodies */
    ThermalModel m = {.nnodes = nn,
                      .nelems = ne,
                      .xyz = c->xyz,
                      .conn = c->conn,
                      .elem_mat = c->elem_mat,
                      .nmat = c->nmat,
                      .mat = c->tmat,
                      .fixed = c->fixed,
                      .fixed_T = c->fixed_T,
                      .elem_source = c->elem_source,
                      .nfaces = c->ntfaces,
                      .faces = c->tfaces,
                      .ninterface = c->ninterface,
                      .interfaces = c->interfaces,
                      .elem_group = elem_group,
                      .face_group = c->tface_bc,
                      .node_group = c->fixed_bc,
                      .interface_group = c->interface_contact,
                      .elem_type = c->elem_type, /* hexahedra or tetrahedra (TET4, TET10), as the transient job */
                      .ntie = c->ntie,
                      .ties = c->ties}; /* cyclic periodicity: tied nodes follow their masters (cmap.h) */
    ThermalOptions o = {.theta = 1,
                        .max_picard = set->max_picard,
                        .picard_tol = set->picard_tol,
                        .property_eval = set->property_eval,
                        .pool = pool,
                        .linear_solver = set->linear_solver};
    double w0 = wall_now();
    ThermalSolver *s = thermal_create(&m, &o, err, errlen);
    bool ok = s != NULL;
    ThermalStepStats st;
    memset(&st, 0, sizeof st);
    if (!ok) snprintf(code, codelen, "SOLVER_FAILED");
    if (ok) {
        /* the initial guess of the iteration: prescribed temperatures where given, the initial temperature elsewhere */
        for (int n = 0; n < nn; n++) T0[n] = c->fixed[n] ? c->fixed_T[n] : set->initial_temperature;
        job_progress(job, 0.1, "solving the steady state");
        ok = thermal_step(s, &m, T0, T1, 0, 0, &st, err, errlen);
        if (!ok) {
            snprintf(code, codelen, "%s", st.failure == THERMAL_FAIL_INPUT ? "INVALID_PARAMS" : st.failure == THERMAL_FAIL_RESOURCE ? "RESOURCE_LIMIT" : "SOLVER_FAILED");
            JsonValue *d = json_object();
            json_set_string(d, "failure_class", st.failure == THERMAL_FAIL_NONLINEAR ? "NONLINEAR_FAILURE"
                                                 : st.failure == THERMAL_FAIL_LINEAR  ? "LINEAR_FAILURE"
                                                 : st.failure == THERMAL_FAIL_STATE   ? "INVALID_STATE"
                                                 : st.failure == THERMAL_FAIL_RESOURCE ? "RESOURCE_LIMIT"
                                                                                       : "INVALID_PARAMS");
            json_set_int(d, "iterations", st.picard_iterations);
            json_set_number(d, "last_change_k", st.last_change);
            json_set_number(d, "temperature_tolerance_k", set->picard_tol);
            JsonValue *rec = json_set_array(d, "recovery_options");
            if (st.failure == THERMAL_FAIL_NONLINEAR) {
                json_push(rec, json_string("raise max_iterations: strongly temperature-dependent conductivity and radiation need more iterations"));
                json_push(rec, json_string("start closer to the answer with initial_temperature, or run transient_thermal to approach it in time"));
            } else if (st.failure == THERMAL_FAIL_LINEAR) {
                json_push(rec, json_string("try linear_solver \"direct\" (exact, for meshes whose factor fits) or check for parts without a way to lose heat"));
            } else {
                json_push(rec, json_string("run setup_validate and check the conditions' values and units"));
            }
            job_set_error_details(job, d);
        }
    }
    double thermal_seconds = wall_now() - w0, structure_seconds = 0;
    if (ok) {
        c->times[0] = 0;
        memcpy(c->T, T1, (size_t)nn * sizeof(double));
        double lo = INFINITY, hi = -INFINITY;
        for (int n = 0; n < nn; n++) lo = fmin(lo, T1[n]), hi = fmax(hi, T1[n]);
        c->tmin[0] = lo, c->tmax[0] = hi;
        c->noutputs = 1, c->nsteps = 0;
        /* the energies of the steady state are powers (W) */
        c->energy_source = st.source_energy, c->energy_boundary = st.boundary_energy, c->energy_prescribed = st.prescribed_energy;
        c->energy_stored = 0, c->energy_enthalpy = 0, c->worst_balance = st.balance_error;
        c->picard_max = st.picard_iterations, c->linear_total = st.linear_iterations;
        for (int g = 0; g < THERMAL_MAX_GROUPS; g++) {
            c->group_budget.group_source[g] = st.group_source[g], c->group_budget.group_boundary[g] = st.group_boundary[g];
            c->group_budget.group_prescribed[g] = st.group_prescribed[g], c->group_budget.interface_heat[g] = st.interface_heat[g];
        }
        if (ok && job_cancel_requested(job)) {
            ok = false;
            snprintf(code, codelen, "CANCELLED");
            snprintf(err, errlen, "cancelled after the steady temperature, before %s", c->has_mech ? "the structure" : "storing the results");
        }
        if (ok && c->has_mech) {
            job_progress(job, 0.7, "solving the structure on the steady temperature");
            double w1 = wall_now();
            ok = thermal_structure_solve(c, 0, T1, pool, err, errlen);
            structure_seconds = wall_now() - w1;
            if (!ok) snprintf(code, codelen, "SOLVER_FAILED");
        }
    }
    thermal_free(s);
    free(elem_group), free(T0), free(T1);
    pool_destroy(pool);
    snprintf(c->status, sizeof c->status, "%s", ok ? "COMPLETED" : "FAILED");
    if (!ok) return false;
    job_progress(job, 0.93, "writing results");
    json_free(c->summary);
    c->summary = steady_summary_json(c, &st, thermal_seconds + structure_seconds, structure_seconds);
    if (c->run_dir[0]) {
        char path[NV_PATH_MAX], hex[65];
        uint64_t bytes = 0;
        path_join(path, sizeof path, c->run_dir, "results.nvt");
        if (!thermal_results_save(c, path, err, errlen)) {
            snprintf(code, codelen, "IO_ERROR");
            return false;
        }
        JsonValue *files = json_set_array(c->summary, "files");
        if (sha256_file(path, hex, &bytes)) {
            JsonValue *fo = json_object();
            json_set_string(fo, "name", "results.nvt");
            json_set_string(fo, "format", "navier-am-thermal-results: JSON header and little-endian arrays, one stored state");
            json_set_int(fo, "bytes", (long long)bytes);
            json_set_string(fo, "sha256", hex);
            json_push(files, fo);
        }
        path_join(path, sizeof path, c->run_dir, "summary.json");
        if (!json_write_file(path, c->summary, JSON_PRETTY | JSON_SORTED)) {
            snprintf(code, codelen, "IO_ERROR");
            snprintf(err, errlen, "cannot write %s", path);
            return false;
        }
    }
    job_set_summary(job, json_clone(c->summary));
    return true;
}
