/* static_shape.c - the shape sensitivity of a static run (analysis_run sensitivity): what it covers, the loads as it
 * defines them, the gradient after the solve, its surface density and the summary block (src/fem/shapesens.h,
 * docs/analysis.md "Shape sensitivity: the discrete adjoint on TET4 and TET10") */
#include "../fem/shapesens.h"
#include "selection.h"
#include "static_analysis.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const char *const LOAD_KIND[3] = {"traction", "pressure", "force"};

void static_shape_free(StaticShape *s) {
    if (!s) return;
    for (int i = 0; i < s->nloads; i++) free(s->load[i].elem), free(s->load[i].local);
    free(s->grad), free(s->density), free(s->kind), free(s->dir);
    json_free(s->json);
    free(s);
}

static const SaSet *model_set(const StaticModel *m, const char *name) {
    for (int i = 0; name && i < m->nsets; i++)
        if (!strcmp(m->set[i].name, name)) return &m->set[i];
    return NULL;
}

static const SaBcInfo *model_bc(const StaticModel *m, const char *name) {
    for (int i = 0; i < m->nbc; i++)
        if (!strcmp(m->bc[i].name, name)) return &m->bc[i];
    return NULL;
}

/* on failure nothing is left allocated and the load has no faces */
static bool set_faces(const StaticModel *m, const SaSet *set, StaticShapeLoad *l) {
    l->nfaces = set->nfaces;
    l->elem = malloc((size_t)(set->nfaces ? set->nfaces : 1) * sizeof(int));
    l->local = malloc((size_t)(set->nfaces ? set->nfaces : 1));
    if (!l->elem || !l->local) {
        free(l->elem), free(l->local);
        l->elem = NULL, l->local = NULL, l->nfaces = 0;
        return false;
    }
    for (int f = 0; f < set->nfaces; f++) l->elem[f] = m->face_elem[set->faces[f]], l->local[f] = m->face_local[set->faces[f]];
    return true;
}

static bool fail(char *code, size_t codelen, const char *c, char *err, size_t errlen, const char *msg) {
    snprintf(code, codelen, "%s", c);
    snprintf(err, errlen, "%s", msg);
    return false;
}

bool static_shape_prepare(const Project *p, const JsonValue *spec, StaticResults *r, char *code, size_t codelen, char *err, size_t errlen) {
    const StaticModel *m = &r->model;
    char msg[700];
    if (!spec || spec->type != JSON_OBJECT) return fail(code, codelen, "INVALID_PARAMS", err, errlen, "sensitivity must be an object {objective, selection?, direction?}");
    const char *obj = json_get_str(spec, "objective", "");
    int objective = !strcmp(obj, "compliance") ? 0 : (!strcmp(obj, "displacement") ? 1 : -1);
    if (objective < 0) {
        snprintf(msg, sizeof msg, "unknown sensitivity objective '%s': compliance or displacement", obj);
        return fail(code, codelen, "INVALID_PARAMS", err, errlen, msg);
    }
    if (m->elem_type != SOLID_ELEM_TET4 && m->elem_type != SOLID_ELEM_TET10)
        return fail(code, codelen, "UNSUPPORTED", err, errlen,
                    "the shape sensitivity needs a tetrahedral mesh (mesh_generate with method \"tet\"): on a voxel mesh the boundary is a staircase whose "
                    "nodes do not stand for the surface");
    if (r->printed) return fail(code, codelen, "UNSUPPORTED", err, errlen, "the shape sensitivity does not derive a printed (orthotropic) material model");
    StaticShape *s = calloc(1, sizeof *s);
    if (!s) return fail(code, codelen, "RESOURCE_LIMIT", err, errlen, "out of memory");
    s->objective = objective;
    s->value = NAN;
    if (objective == 1) {
        const char *sel = json_get_str(spec, "selection", NULL);
        if (!sel || !sel[0]) {
            static_shape_free(s);
            return fail(code, codelen, "INVALID_PARAMS", err, errlen, "the displacement objective needs a selection (its area-weighted mean displacement along direction)");
        }
        if (!json_get(spec, "direction")) {
            static_shape_free(s);
            return fail(code, codelen, "INVALID_PARAMS", err, errlen, "the displacement objective needs a direction (+x, -z, ... or [x, y, z])");
        }
        char derr[300];
        if (!direction_from_json(json_get(spec, "direction"), s->direction, derr, sizeof derr)) {
            static_shape_free(s);
            return fail(code, codelen, "INVALID_PARAMS", err, errlen, derr);
        }
        const SaSet *set = model_set(m, sel);
        if (!set || set->nfaces <= 0) {
            static_shape_free(s);
            snprintf(msg, sizeof msg, "selection '%s' has no mesh faces in this model (it does not exist, is stale, or is smaller than the elements)", sel);
            return fail(code, codelen, "NOT_FOUND", err, errlen, msg);
        }
        snprintf(s->selection, sizeof s->selection, "%s", sel);
    }
    /* what the derivative does not cover, by name */
    for (int i = 0; i < p->nbcs; i++) {
        const BoundaryCondition *bc = &p->bcs[i];
        if (bc_is_thermal(bc->kind)) continue;
        const SaBcInfo *info = model_bc(m, bc->name);
        bool bad = false;
        const char *why = "";
        if (bc->kind == BC_DISPLACEMENT)
            for (int k = 0; k < 3; k++)
                if (bc->component[k] && bc->vec[k] != 0) bad = true, why = "a prescribed displacement that is not zero";
        if (bc->kind == BC_FRICTIONLESS && info && info->sliding) bad = true, why = "a frictionless support in rotated frames (its normals move with the surface)";
        if (bc->kind == BC_COUPLED) bad = true, why = "a coupled condition";
        if (bc->kind == BC_CYCLIC) bad = true, why = "a cyclic condition";
        if (bc->kind == BC_PRESSURE && bc->table[0]) bad = true, why = "a pressure tabulated along the part";
        if (bad) {
            static_shape_free(s);
            snprintf(msg, sizeof msg, "the shape sensitivity does not derive '%s', %s; remove it or run without sensitivity", bc->name, why);
            return fail(code, codelen, "UNSUPPORTED", err, errlen, msg);
        }
        if (bc->kind != BC_FORCE && bc->kind != BC_TRACTION && bc->kind != BC_PRESSURE) continue;
        if (!info) continue; /* not applied (an error the build reported) */
        const SaSet *set = model_set(m, bc->selection);
        if (!set) {
            static_shape_free(s);
            snprintf(msg, sizeof msg, "the faces of '%s' (selection '%s') are not recorded in the model", bc->name, bc->selection);
            return fail(code, codelen, "PRECONDITION_FAILED", err, errlen, msg);
        }
        StaticShapeLoad *l = &s->load[s->nloads];
        snprintf(l->condition, sizeof l->condition, "%s", bc->name);
        snprintf(l->selection, sizeof l->selection, "%s", bc->selection);
        l->dir_at = -1;
        double scale = info->load_area > 0 ? info->stl_area / info->load_area : 1;
        if (bc->kind == BC_FORCE) {
            l->kind = SHAPE_LOAD_FORCE;
            for (int k = 0; k < 3; k++) l->value[k] = bc->vec[k];
        } else if (bc->kind == BC_TRACTION) { /* as static_model applies it: the traction times the STL area over the faces' area */
            l->kind = SHAPE_LOAD_TRACTION;
            for (int k = 0; k < 3; k++) l->value[k] = bc->vec[k] * scale;
        } else {
            l->kind = SHAPE_LOAD_PRESSURE;
            l->value[0] = bc->magnitude * scale;
        }
        if (!set_faces(m, set, l)) {
            static_shape_free(s);
            return fail(code, codelen, "RESOURCE_LIMIT", err, errlen, "out of memory");
        }
        s->nloads++;
        if (l->kind == SHAPE_LOAD_PRESSURE) { /* as static_model applies it: along the STL triangle behind each face */
            Selection *sel = project_selection((Project *)p, bc->selection);
            const Body *body = sel ? project_body((Project *)p, sel->body) : NULL;
            if (!body || !body->build_normal || !m->face_tri) {
                static_shape_free(s);
                snprintf(msg, sizeof msg, "the STL triangles behind the faces of '%s' (selection '%s') are not known, so the pressure as applied cannot be defined", bc->name,
                         bc->selection);
                return fail(code, codelen, "PRECONDITION_FAILED", err, errlen, msg);
            }
            double *grown = realloc(s->dir, (size_t)(s->ndir + 3 * set->nfaces + 1) * sizeof(double));
            if (!grown) {
                static_shape_free(s);
                return fail(code, codelen, "RESOURCE_LIMIT", err, errlen, "out of memory");
            }
            s->dir = grown;
            for (int f = 0; f < set->nfaces; f++) {
                int tri = m->face_tri[set->faces[f]];
                if (tri < 0 || tri >= body->surf.nt) {
                    static_shape_free(s);
                    snprintf(msg, sizeof msg, "a face of '%s' (selection '%s') maps to no STL triangle, so the pressure as applied cannot be defined", bc->name, bc->selection);
                    return fail(code, codelen, "PRECONDITION_FAILED", err, errlen, msg);
                }
                memcpy(s->dir + s->ndir + 3 * f, body->build_normal + 3 * (size_t)tri, 3 * sizeof(double));
            }
            l->dir_at = s->ndir;
            s->ndir += 3 * set->nfaces;
        }
    }
    static_shape_free(r->shape);
    r->shape = s;
    return true;
}

static JsonValue *loads_json(const StaticShape *s) {
    JsonValue *a = json_array();
    for (int i = 0; i < s->nloads; i++) {
        const StaticShapeLoad *l = &s->load[i];
        JsonValue *o = json_object();
        json_set_string(o, "condition", l->condition);
        json_set_string(o, "selection", l->selection);
        json_set_string(o, "kind", LOAD_KIND[l->kind]);
        if (l->kind == SHAPE_LOAD_PRESSURE) {
            json_set_number(o, "pressure_pa", l->value[0]);
            /* applied: along the outward normal of the STL triangle behind each face (results.nvr shape_load_dir), as the
             * solve applied it, turning with the face as it moves; following: the faces' own normals */
            json_set_string(o, "direction", l->dir_at >= 0 ? "applied" : "following");
        } else {
            json_set(o, l->kind == SHAPE_LOAD_FORCE ? "force_n" : "traction_pa", json_numbers(l->value, 3));
        }
        json_set_int(o, "faces", l->nfaces);
        json_push(a, o);
    }
    return a;
}

bool static_shape_from_json(StaticResults *r, const JsonValue *b) {
    const StaticModel *m = &r->model;
    StaticShape *s = calloc(1, sizeof *s);
    if (!s) return false;
    s->objective = !strcmp(json_get_str(b, "objective", ""), "displacement");
    snprintf(s->selection, sizeof s->selection, "%s", json_get_str(b, "selection", ""));
    json_get_numbers(json_get(b, "direction"), s->direction, 3);
    s->value = json_get_num(b, "value", NAN);
    const JsonValue *loads = json_get(b, "loads");
    for (size_t i = 0; i < json_len(loads) && s->nloads < SA_MAX_BCS; i++) {
        const JsonValue *o = json_at(loads, i);
        StaticShapeLoad *l = &s->load[s->nloads];
        const char *k = json_get_str(o, "kind", "");
        l->kind = !strcmp(k, "force") ? SHAPE_LOAD_FORCE : (!strcmp(k, "pressure") ? SHAPE_LOAD_PRESSURE : SHAPE_LOAD_TRACTION);
        snprintf(l->condition, sizeof l->condition, "%s", json_get_str(o, "condition", ""));
        snprintf(l->selection, sizeof l->selection, "%s", json_get_str(o, "selection", ""));
        if (l->kind == SHAPE_LOAD_PRESSURE) l->value[0] = json_get_num(o, "pressure_pa", 0);
        else json_get_numbers(json_get(o, l->kind == SHAPE_LOAD_FORCE ? "force_n" : "traction_pa"), l->value, 3);
        const SaSet *set = model_set(m, l->selection);
        if (set && !set_faces(m, set, l)) {
            static_shape_free(s);
            return false;
        }
        l->dir_at = -1;
        if (l->kind == SHAPE_LOAD_PRESSURE && !strcmp(json_get_str(o, "direction", ""), "applied")) { /* static_shape_attach_dirs supplies them */
            l->dir_at = s->ndir;
            s->ndir += 3 * l->nfaces;
        }
        s->nloads++;
    }
    s->json = json_clone(b);
    static_shape_free(r->shape);
    r->shape = s;
    return true;
}

bool static_shape_attach_dirs(StaticShape *s, double *dir, int ndir) {
    if (ndir != s->ndir || (ndir > 0 && !dir)) {
        free(dir);
        return false;
    }
    free(s->dir);
    s->dir = dir;
    return true;
}

static void shape_problem(const StaticResults *r, const HexModel *hmod, ShapeLoad *loads, ShapeProblem *p) {
    const StaticShape *s = r->shape;
    for (int i = 0; i < s->nloads; i++)
        loads[i] = (ShapeLoad){(ShapeLoadKind)s->load[i].kind,
                               {s->load[i].value[0], s->load[i].value[1], s->load[i].value[2]},
                               s->load[i].nfaces,
                               s->load[i].elem,
                               s->load[i].local,
                               s->load[i].dir_at >= 0 && s->dir ? s->dir + s->load[i].dir_at : NULL};
    *p = (ShapeProblem){hmod, {r->model.gravity[0], r->model.gravity[1], r->model.gravity[2]}, s->nloads, loads};
}

static JsonValue *mm3(const double *x) { return json_vec3(1e3 * x[0], 1e3 * x[1], 1e3 * x[2]); }

typedef struct {
    double v;
    int node;
} NodeVal;

static int cmp_abs_desc(const void *a, const void *b) {
    double x = fabs(((const NodeVal *)a)->v), y = fabs(((const NodeVal *)b)->v);
    return (x < y) - (x > y);
}

void static_shape_compute(StaticResults *r, const HexModel *hmod, const SolidLoads *L, const SolidOptions *opt) {
    StaticShape *s = r->shape;
    const StaticModel *m = &r->model;
    if (!s) return;
    JsonValue *o = json_object();
    json_set_string(o, "objective", s->objective ? "displacement" : "compliance");
    json_set_string(o, "definition",
                    s->objective ? "J = the area-weighted mean of u . d over the selection's boundary faces (results_quantities' mean_along_direction); its "
                                   "derivative by the discrete adjoint, K lambda = dJ/du (a second solve)"
                                 : "J = f^T u, the compliance (the external work of the loads and gravity); self-adjoint, dJ/dX = 2 u^T df/dX - u^T dK/dX u");
    if (s->objective) {
        json_set_string(o, "selection", s->selection);
        json_set(o, "direction", json_vec3(s->direction[0], s->direction[1], s->direction[2]));
    }
    json_set(o, "loads", loads_json(s));
    ShapeLoad loads[SA_MAX_BCS];
    ShapeProblem prob;
    shape_problem(r, hmod, loads, &prob);
    ShapeRegion region = {0, NULL, NULL, {s->direction[0], s->direction[1], s->direction[2]}};
    StaticShapeLoad rl = {0};
    ShapeResult res;
    memset(&res, 0, sizeof res);
    char err[600] = "";
    bool ok = true;
    if (s->objective) {
        const SaSet *set = model_set(m, s->selection);
        if (set && !set_faces(m, set, &rl)) {
            ok = false;
            snprintf(err, sizeof err, "out of memory for the shape sensitivity's selection faces");
        }
        region.nfaces = rl.nfaces, region.elem = rl.elem, region.local = rl.local;
    }
    SolidOptions o2 = *opt;
    if (ok) ok = shape_sensitivity(&prob, L, &o2, &r->sol, (ShapeObjective)s->objective, &region, &res, err, sizeof err);
    free(rl.elem), free(rl.local);
    ShapeSurface surf;
    memset(&surf, 0, sizeof surf);
    if (ok) ok = shape_surface_density(hmod, m->nfaces, m->face_elem, m->face_local, res.grad, &surf, err, sizeof err);
    if (!ok) { /* the run keeps its answer; nothing of a sensitivity stays, its value included */
        json_set_string(o, "error", err[0] ? err : "the shape sensitivity failed");
        json_free(s->json);
        s->json = o;
        shape_result_free(&res);
        shape_surface_free(&surf);
        free(s->grad), free(s->density), free(s->kind);
        s->grad = s->density = NULL, s->kind = NULL;
        s->value = NAN;
        return;
    }
    s->value = res.J;
    s->grad = res.grad, res.grad = NULL;
    s->density = surf.density, surf.density = NULL;
    s->kind = surf.kind, surf.kind = NULL;
    free(res.lambda);
    bool comp = s->objective == 0;
    json_set_number(o, "value", res.J);
    json_set_string(o, "value_unit", comp ? "J" : "m");
    if (comp) json_set_number(o, "value_j", res.J);
    else json_set_number(o, "value_mm", 1e3 * res.J);
    json_set_string(o, "gradient_unit", comp ? "J/m" : "m/m");
    json_set_string(o, "density_unit", comp ? "J/m^3 (results_query and results_render: mJ/mm^3)" : "m/m^3 (results_query and results_render: mm/mm^3)");
    JsonValue *adj = json_set_object(o, "adjoint");
    json_set_bool(adj, "solved", res.adjoint_solved);
    if (res.adjoint_solved) {
        json_set_string(adj, "method", res.adjoint_stats.method);
        json_set_int(adj, "iterations", res.adjoint_stats.iterations);
        json_set_number(adj, "seconds", res.seconds_adjoint);
        json_set_string(adj, "note", "a second complete solve: the factor of the first is not kept");
    } else {
        json_set_string(adj, "note", "none: the compliance is self-adjoint (lambda = u)");
    }
    json_set_number(o, "gradient_seconds", res.seconds_gradient);
    JsonValue *ck = json_set_object(o, "checks");
    json_set_number(ck, "translation_error", res.translation_error);
    json_set_number(ck, "dilation_error", res.dilation_error);
    json_set_number(ck, "dilation_expected", res.dilation_expected);
    json_set_number(ck, "dilation_actual", res.dilation_actual);
    json_set_bool(ck, "ok", res.translation_error <= 1e-6 && res.dilation_error <= 1e-6);
    json_set_number(ck, "load_model_deviation", res.load_deviation);
    json_set_string(ck, "notes",
                    "a rigid translation of every node leaves J alone (translation_error: |sum of the gradient| over the sum of its magnitudes, worst axis); a "
                    "uniform scaling scales the model exactly, so sum grad . (X - X0) has a closed form (dilation_error, relative to the sum of the "
                    "magnitudes of its parts); load_model_deviation compares the loads the sensitivity differentiates with those the solve applied, "
                    "equal by construction (a pressure is the applied one, along the STL triangles' normals, turning with the faces as they move): a "
                    "guard, warned above 1e-9");
    JsonValue *sf = json_set_object(o, "surface");
    json_set_int(sf, "nodes", surf.nsurface);
    json_set_int(sf, "edge_nodes", surf.nedge);
    json_set_number(sf, "interior_to_surface_gradient_norm", surf.surface_norm > 0 ? surf.interior_norm / surf.surface_norm : 0);
    NodeVal *nv = malloc((size_t)(m->nnodes ? m->nnodes : 1) * sizeof *nv);
    int nsm = 0;
    double lo = INFINITY, hi = -INFINITY;
    for (int nd = 0; nv && nd < m->nnodes; nd++)
        if (s->kind[nd] == 1) {
            nv[nsm++] = (NodeVal){s->density[nd], nd};
            lo = fmin(lo, s->density[nd]), hi = fmax(hi, s->density[nd]);
        }
    if (nsm) {
        json_set_number(sf, "density_min", lo);
        json_set_number(sf, "density_max", hi);
        qsort(nv, (size_t)nsm, sizeof *nv, cmp_abs_desc);
        JsonValue *top = json_set_array(sf, "largest_magnitude");
        for (int i = 0; i < nsm && i < 5; i++) {
            JsonValue *t = json_object();
            json_set_int(t, "node", nv[i].node);
            json_set(t, "location_mm", mm3(m->xyz + 3 * (size_t)nv[i].node));
            json_set_number(t, "density", nv[i].v);
            json_push(top, t);
        }
    }
    free(nv);
    json_set_string(sf, "notes",
                    "density: the objective's change per unit outward normal motion per unit area of the surface (Hadamard form), each face taking from its "
                    "nodes their gradient along its patch's normal over the patch's area there; positive: adding material there raises J. min, max and "
                    "largest are over smooth-surface nodes; on edges (faces meeting at more than 30 degrees) a node's value mixes its faces and is not a "
                    "design value. Interior nodes carry gradient entries too, a property of the mesh: their norm against the surface's is an indicator "
                    "(near 0: the boundary nodes carry the derivative)");
    json_set_string(o, "not_included",
                    "voxel meshes, pressures tabulated along the part, nonzero prescribed displacements, frictionless supports in rotated frames, coupled "
                    "and cyclic conditions, thermal or initial strains, printed (orthotropic) materials and contact are refused, not derived");
    if (res.load_deviation > 1e-9) {
        JsonValue *w = json_set_array(o, "warnings");
        char t[400];
        snprintf(t, sizeof t,
                 "the loads the sensitivity differentiates differ from those the solve applied by %.2e of the largest nodal force: the gradient is "
                 "that of loads the solve did not apply",
                 res.load_deviation);
        json_push(w, json_string(t));
    }
    json_free(s->json);
    s->json = o;
    shape_surface_free(&surf);
}

JsonValue *static_shape_quantities_json(const StaticResults *r) {
    if (!r->shape || !r->shape->json) return NULL;
    const StaticShape *s = r->shape;
    const JsonValue *b = s->json;
    JsonValue *so = json_object();
    json_set_string(so, "objective", json_get_str(b, "objective", ""));
    if (s->objective) json_set_string(so, "selection", s->selection);
    const char *error = json_get_str(b, "error", NULL);
    if (error || !isfinite(s->value)) { /* failed after the solve (or never computed): its reason, and no value */
        json_set_string(so, "error", error ? error : "the shape sensitivity was not computed");
        return so;
    }
    if (s->objective == 0) json_set_number(so, "value_j", s->value);
    else json_set_number(so, "value_mm", 1e3 * s->value);
    if (json_get(b, "checks")) json_set(so, "checks", json_clone(json_get(b, "checks")));
    json_set_string(so, "region_derivative",
                    "shape_derivative_j_per_mm (compliance) or _mm_per_mm (displacement) in each region: the change of the objective when every node "
                    "of the selection's faces moves 1 mm along the selection's own outward normal there and every other node stays (a "
                    "boundary-only perturbation): the stored gradient along those normals, summed over the selection's nodes");
    return so;
}

double static_shape_set_derivative(const StaticResults *r, const SaSet *set) {
    const StaticModel *m = &r->model;
    if (!r->shape || !r->shape->grad || !set || set->nfaces <= 0) return NAN;
    int *fe = malloc((size_t)set->nfaces * sizeof(int));
    unsigned char *fl = malloc((size_t)set->nfaces);
    double *nrm = malloc(3 * (size_t)m->nnodes * sizeof(double)), d = NAN;
    if (fe && fl && nrm) {
        for (int f = 0; f < set->nfaces; f++) fe[f] = m->face_elem[set->faces[f]], fl[f] = m->face_local[set->faces[f]];
        HexModel hm = {m->nnodes, m->nelems, m->xyz, m->conn, m->elem_mat, m->nmat, m->mat, m->settings.formulation, NULL, .elem_type = m->elem_type};
        shape_face_set_normals(&hm, set->nfaces, fe, fl, nrm);
        d = 0;
        for (int i = 0; i < set->nnodes; i++) {
            int nd = set->nodes[i];
            for (int k = 0; k < 3; k++) d += r->shape->grad[3 * (size_t)nd + k] * nrm[3 * (size_t)nd + k];
        }
    }
    free(fe), free(fl), free(nrm);
    return d;
}
