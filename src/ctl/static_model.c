/* static_model.c - static structural model assembly from a project setup, with setup validation */
#include "../fem/hex8.h"
#include "bctable.h"
#include "cyclic.h"
#include "matlib.h"
#include "selection.h"
#include "static_analysis.h"

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

const char *static_formulation_name(Hex8Formulation f) { return f == HEX8_FULL ? "full_integration" : "incompatible_modes"; }

static void issue(JsonValue *arr, NvErr code, const char *hint, JsonValue *details, const char *fmt, ...) __attribute__((format(printf, 5, 6)));
static void issue(JsonValue *arr, NvErr code, const char *hint, JsonValue *details, const char *fmt, ...) {
    char msg[1024];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof msg, fmt, ap);
    va_end(ap);
    JsonValue *o = nv_error_json(code, hint, "%s", msg);
    if (details) json_set(o, "details", details);
    json_push(arr, o);
}

static void warn(JsonValue *arr, const char *code, const char *fmt, ...) __attribute__((format(printf, 3, 4)));
static void warn(JsonValue *arr, const char *code, const char *fmt, ...) {
    char msg[1024];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof msg, fmt, ap);
    va_end(ap);
    JsonValue *o = json_object();
    json_set_string(o, "code", code);
    json_set_string(o, "message", msg);
    json_push(arr, o);
}

static void *dup_mem(const void *src, size_t n) {
    void *d = malloc(n ? n : 1);
    if (d && n) memcpy(d, src, n);
    return d;
}

static int cmp_int(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

int sa_npe(const StaticModel *m) { return m->elem_type == SOLID_ELEM_TET10 ? 10 : (m->elem_type == SOLID_ELEM_TET4 ? 4 : 8); }
int sa_ngp(const StaticModel *m) { return m->elem_type == SOLID_ELEM_TET10 ? 4 : (m->elem_type == SOLID_ELEM_TET4 ? 1 : 8); }
const char *sa_element_name(const StaticModel *m) {
    return m->elem_type == SOLID_ELEM_TET10 ? "tet10" : (m->elem_type == SOLID_ELEM_TET4 ? "tet4" : "hex8");
}

void sa_elem_coords(const StaticModel *m, int e, double (*X)[3]) {
    int n = sa_npe(m);
    for (int a = 0; a < n; a++) {
        int nd = m->conn[(size_t)n * e + a];
        for (int k = 0; k < 3; k++) X[a][k] = m->xyz[3 * (size_t)nd + k];
    }
}

int sa_face_nodes_of(const StaticModel *m, int face, int *nodes) {
    int e = m->face_elem[face], lf = m->face_local[face], n = sa_npe(m);
    if (!m->elem_type) {
        for (int q = 0; q < 4; q++) nodes[q] = m->conn[8 * (size_t)e + HEX8_FACE_NODES[lf][q]];
        return 4;
    }
    for (int q = 0; q < 3; q++) nodes[q] = m->conn[(size_t)n * e + TET_FACE[lf][q]];
    if (m->elem_type != SOLID_ELEM_TET10) return 3;
    for (int q = 0; q < 3; q++) nodes[3 + q] = m->conn[(size_t)n * e + TET10_FACE_MID[lf][q]];
    return 6;
}

double sa_elem_volume(const StaticModel *m, int e) {
    double X[10][3];
    sa_elem_coords(m, e, X);
    return m->elem_type ? tet_volume(m->elem_type, (const double (*)[3])X) : hex8_volume(X);
}

void sa_elem_centroid(const StaticModel *m, int e, double c[3]) {
    double X[10][3];
    sa_elem_coords(m, e, X);
    int nc = m->elem_type ? 4 : 8;
    c[0] = c[1] = c[2] = 0;
    for (int a = 0; a < nc; a++)
        for (int k = 0; k < 3; k++) c[k] += X[a][k] / nc;
}

void sa_face_load(const StaticModel *m, int face, const double t[3], double *fe, double *area, double normal[3]) {
    double X[10][3];
    int e = m->face_elem[face];
    sa_elem_coords(m, e, X);
    if (m->elem_type) tet_face_load(m->elem_type, (const double (*)[3])X, m->face_local[face], t, fe, area, normal);
    else hex8_face_load(X, m->face_local[face], t, fe, area, normal);
}


static double norm3(const double v[3]) { return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); }

/* a pressure tabulated along the part (bctable.h) at a quadrature point of a mesh face: the table at the point's true
 * position on the selection's STL triangles, acting along -n of the STL triangle behind the face, times the face's
 * share of the condition (kept apart from the value, so that a share per face composes with it) */
typedef struct {
    const BcTable *table;
    const BcSurface *surf;
    double n[3];  /* unit normal of the STL triangle the face maps to */
    double share; /* the face's share: its staircase weight times the selection's STL area over its load area */
    bool failed;
    double x[3], q[3], s;
} PressurePoint;

static void pressure_at(void *ctx, const double x[3], const double nf[3], double t[3]) {
    (void)nf;
    PressurePoint *pp = ctx;
    double q[3], p = 0, s = 0;
    bcsurface_project(pp->surf, x, q, NULL);
    if (!bctable_eval(pp->table, q, &p, &s)) {
        if (!pp->failed) memcpy(pp->x, x, sizeof pp->x), memcpy(pp->q, q, sizeof pp->q), pp->s = s;
        pp->failed = true;
        p = 0;
    }
    for (int k = 0; k < 3; k++) t[k] = -p * pp->n[k] * pp->share;
}

/* sorted, unique nodes of boundary faces; -1 on allocation failure */
static int face_nodes(const StaticModel *m, const int *faces, int nf, int **out) {
    int *nodes = malloc((size_t)(nf > 0 ? 6 * nf : 1) * sizeof(int));
    *out = nodes;
    if (!nodes) return -1;
    int k = 0;
    for (int i = 0; i < nf; i++) k += sa_face_nodes_of(m, faces[i], nodes + k);
    qsort(nodes, (size_t)k, sizeof(int), cmp_int);
    int u = 0;
    for (int i = 0; i < k; i++)
        if (!u || nodes[i] != nodes[u - 1]) nodes[u++] = nodes[i];
    return u;
}

/* On a tetrahedral mesh a few boundary faces straddle a sharp edge the mesher could not follow (docs/contracts/tet-mesh.md
 * section 12): they map to one of the edge's two surfaces while lying partly on the other. A condition that holds nodes
 * to a surface (sliding, coupling, a cyclic cut) takes only the faces that lie on their STL triangle, their normal
 * within 30 degrees of the triangle's; otherwise a node of the top face beside a turned symmetry plane would slide
 * along the plane's normal (measured: 2.3 % of the radial displacement near such an edge). Voxel faces depart from
 * their triangles by construction (a staircase) and are all kept. Compacts faces; returns the count kept. */
static int faces_on_surface(const StaticModel *m, const HexMesh *hm, const Body *b, int *faces, int nf) {
    if (!m->elem_type || !b || !b->build_normal) return nf;
    const double c = cos(30.0 * 3.14159265358979323846 / 180.0);
    double zero[3] = {0, 0, 0}, fe[30], area, nrm[3];
    int w = 0;
    for (int i = 0; i < nf; i++) {
        int fc = faces[i], tri = hm->face_tri[fc];
        if (tri < 0) continue;
        sa_face_load(m, fc, zero, fe, &area, nrm);
        const double *n = b->build_normal + 3 * (size_t)tri;
        if (nrm[0] * n[0] + nrm[1] * n[1] + nrm[2] * n[2] >= c) faces[w++] = fc;
    }
    return w;
}

static int shared_triangles(const Selection *a, const Selection *b) {
    if (strcmp(a->body, b->body) != 0) return 0;
    int i = 0, j = 0, n = 0;
    while (i < a->ntri && j < b->ntri) {
        if (a->tris[i] < b->tris[j]) i++;
        else if (a->tris[i] > b->tris[j]) j++;
        else n++, i++, j++;
    }
    return n;
}

typedef struct {
    Selection *sel;
    Body *body;
    int nfaces;
    int *faces;
    double mesh_area;
} BcTarget;

static bool bc_target(Project *p, const BoundaryCondition *bc, BcTarget *t, JsonValue *errors) {
    memset(t, 0, sizeof *t);
    Selection *sel = project_selection(p, bc->selection);
    if (!sel) {
        issue(errors, NV_ERR_NOT_FOUND, "recreate the selection or remove the condition with boundary_remove", NULL,
              "boundary condition '%s' refers to selection '%s', which does not exist", bc->name, bc->selection);
        return false;
    }
    if (sel->stale) {
        issue(errors, NV_ERR_STALE_REFERENCE, "check the selection against the changed geometry, redefine it (selection_create with replace) and re-apply the condition",
              NULL, "selection '%s' used by '%s' is stale: %s", sel->name, bc->name, sel->stale_reason);
        return false;
    }
    if (strcmp(sel->set_hash, bc->selection_hash) != 0) {
        issue(errors, NV_ERR_STALE_REFERENCE, "check the selection, then re-apply the condition with boundary_apply (replace: true)", NULL,
              "selection '%s' now resolves to different faces than when '%s' was applied", sel->name, bc->name);
        return false;
    }
    int n = selection_mesh_faces(p, sel, NULL, 0, &t->mesh_area);
    if (n <= 0) {
        issue(errors, NV_ERR_MESH_INVALID, "refine the mesh (smaller element_size) or check that the selection lies on a meshed body", NULL,
              "no mesh face carries selection '%s' used by '%s' (%.4g mm2 on the STL surface)", sel->name, bc->name, sel->area * 1e6);
        return false;
    }
    t->faces = malloc((size_t)n * sizeof(int));
    if (!t->faces) {
        issue(errors, NV_ERR_RESOURCE_LIMIT, NULL, NULL, "out of memory mapping '%s'", bc->name);
        return false;
    }
    selection_mesh_faces(p, sel, t->faces, n, NULL);
    t->nfaces = n;
    t->sel = sel;
    t->body = project_body(p, sel->body);
    return t->body != NULL;
}

/* the prescribed components of a support; a frictionless support on a surface that is not a flat face normal to x, y or z
 * (within 1 degree) prescribes none and slides in rotated frames instead (*sliding) */
static bool constraint_components(const BoundaryCondition *bc, const BcTarget *t, bool comp[3], double val[3], bool *sliding, JsonValue *errors) {
    for (int k = 0; k < 3; k++) comp[k] = false, val[k] = 0;
    *sliding = false;
    if (bc->kind == BC_FIXED) {
        comp[0] = comp[1] = comp[2] = true;
    } else if (bc->kind == BC_DISPLACEMENT) {
        for (int k = 0; k < 3; k++) comp[k] = bc->component[k], val[k] = bc->component[k] ? bc->vec[k] : 0;
    } else if (bc->kind == BC_FRICTIONLESS) {
        int ax = 0;
        for (int k = 1; k < 3; k++)
            if (fabs(t->sel->normal[k]) > fabs(t->sel->normal[ax])) ax = k;
        const double c = cos(1.0 * 3.14159265358979323846 / 180.0);
        bool on_axis = true;
        for (int i = 0; i < t->sel->ntri && on_axis; i++) on_axis = fabs(t->body->build_normal[3 * (size_t)t->sel->tris[i] + ax]) >= c;
        if (on_axis) comp[ax] = true;
        else *sliding = true;
    }
    return true;
}

/* Normals of a sliding support at its nodes: the selection's mean normal when every STL triangle of it lies within 1
 * degree of it (a plane at any angle), else at each node the mean of the STL normals of the mesh faces around it,
 * weighted by their areas (a curved support). nodes: sorted. */
static void slide_normals(const StaticModel *m, const HexMesh *hm, const Body *b, const Selection *sel, const int *faces, int nf, const int *nodes,
                          int nnod, double *nrm) {
    double mean[3] = {sel->normal[0], sel->normal[1], sel->normal[2]}, mn = norm3(mean);
    bool flat = mn > 0;
    for (int k = 0; k < 3 && flat; k++) mean[k] /= mn;
    const double c = cos(1.0 * 3.14159265358979323846 / 180.0);
    for (int i = 0; i < sel->ntri && flat; i++) {
        const double *n = b->build_normal + 3 * (size_t)sel->tris[i];
        flat = n[0] * mean[0] + n[1] * mean[1] + n[2] * mean[2] >= c;
    }
    for (int a = 0; a < nnod; a++)
        for (int k = 0; k < 3; k++) nrm[3 * (size_t)a + k] = flat ? mean[k] : 0;
    if (flat) return;
    double zero[3] = {0, 0, 0}, fe[30], area, fn[3];
    for (int f = 0; f < nf; f++) {
        int fc = faces[f], tri = hm->face_tri[fc], fnodes[6];
        if (tri < 0) continue;
        const double *n = b->build_normal + 3 * (size_t)tri;
        sa_face_load(m, fc, zero, fe, &area, fn);
        int q = sa_face_nodes_of(m, fc, fnodes);
        for (int j = 0; j < q; j++) {
            const int *hit = bsearch(&fnodes[j], nodes, (size_t)nnod, sizeof(int), cmp_int);
            if (!hit) continue;
            size_t a = (size_t)(hit - nodes);
            for (int k = 0; k < 3; k++) nrm[3 * a + k] += area * n[k];
        }
    }
    for (int a = 0; a < nnod; a++) {
        double l = norm3(nrm + 3 * (size_t)a);
        for (int k = 0; k < 3; k++) nrm[3 * (size_t)a + k] = l > 0 ? nrm[3 * (size_t)a + k] / l : mean[k];
    }
}

bool static_model_build(Project *p, const StaticSettings *s, StaticModel *m, JsonValue *errors, JsonValue *warnings) {
    memset(m, 0, sizeof *m);
    m->settings = *s;
    size_t nerr0 = json_len(errors);
    char why[300];
    if (!p->nbodies) {
        issue(errors, NV_ERR_PRECONDITION, "import geometry with geometry_import", NULL, "the project has no bodies");
        return false;
    }
    if (!project_mesh_current_any(p, why, sizeof why)) {
        issue(errors, p->mesh.valid ? NV_ERR_STALE_REFERENCE : NV_ERR_PRECONDITION, "generate the mesh with mesh_generate", NULL, "no current mesh: %s", why);
        return false;
    }
    if (p->mesh.include_plate) {
        issue(errors, NV_ERR_UNSUPPORTED, "regenerate the mesh with include_build_plate: false; plate interaction belongs to the process analyses", NULL,
              "static_structural analyses the parts alone, but the mesh includes the build plate");
        return false;
    }
    const HexMesh *hm = &p->mesh.hm;
    int nn = hm->nnodes, ne = hm->nelems, nf = hm->nfaces;

    /* materials, evaluated at the reference temperature */
    bool need_density = false;
    for (int i = 0; i < p->nbcs; i++) need_density |= p->bcs[i].kind == BC_GRAVITY;
    int mat_of_body[MESH_MAX_BODIES];
    double T = s->reference_temperature_k;
    m->nbodies = p->mesh.nbodies;
    for (int bi = 0; bi < p->mesh.nbodies; bi++) {
        const char *bn = p->mesh.body_name[bi];
        snprintf(m->body_name[bi], sizeof m->body_name[bi], "%s", bn);
        mat_of_body[bi] = -1;
        if (bi < 32 && (s->exclude_bodies >> bi) & 1) continue; /* no stiffness: left out of the structural solve by the caller */
        MaterialAssignment *ma = project_material_for(p, bn);
        if (!ma) {
            issue(errors, NV_ERR_PRECONDITION, "assign a material with material_assign (materials_list shows what is available)", NULL, "body '%s' has no material", bn);
            continue;
        }
        MaterialRecord rec;
        char err[300];
        if (!material_lookup(p->user_materials, ma->material, &rec, err, sizeof err)) {
            issue(errors, NV_ERR_NOT_FOUND, "assign an existing material with material_assign", NULL, "body '%s': %s", bn, err);
            continue;
        }
        double E = mat_eval(&rec.prop[MATP_E], T), nu = mat_eval(&rec.prop[MATP_NU], T), rho = mat_eval(&rec.prop[MATP_DENSITY], T);
        if (s->printed && isfinite(E) && !isfinite(nu)) { /* the printed model's stiffness is solved; this one is not */
            nu = 0.35;
            warn(warnings, "POISSON_RATIO_ASSUMED", "material '%s' gives no Poisson's ratio: the printed-material model assumes 0.35, as its result states",
                 rec.id);
        }
        if (!isfinite(E) || !isfinite(nu)) {
            issue(errors, NV_ERR_PRECONDITION, "define youngs_modulus_pa and poisson_ratio (material_define)", NULL, "material '%s' of body '%s' has no elastic properties",
                  rec.id, bn);
            continue;
        }
        if (need_density && !isfinite(rho)) {
            issue(errors, NV_ERR_PRECONDITION, "define density_kg_m3 (material_define)", NULL, "gravity needs the density of material '%s' (body '%s')", rec.id, bn);
            continue;
        }
        static const MatProperty USED[3] = {MATP_E, MATP_NU, MATP_DENSITY};
        for (int q = 0; q < 3; q++) {
            double a, b;
            if (mat_table_range(&rec.prop[USED[q]], &a, &b) && (T < a || T > b))
                warn(warnings, "TEMPERATURE_OUTSIDE_TABLE", "%s of '%s' is tabulated from %.4g to %.4g degC; at the reference temperature %.4g degC the nearest table value is used",
                     matprop_key(USED[q]), rec.id, a - 273.15, b - 273.15, T - 273.15);
        }
        int slot = -1;
        for (int k = 0; k < m->nmat; k++)
            if (!strcmp(m->mat_id[k], rec.id)) slot = k;
        if (slot < 0) {
            if (m->nmat == SA_MAX_MATERIALS) {
                issue(errors, NV_ERR_RESOURCE_LIMIT, NULL, NULL, "more than %d different materials", SA_MAX_MATERIALS);
                continue;
            }
            slot = m->nmat++;
            snprintf(m->mat_id[slot], sizeof m->mat_id[slot], "%s", rec.id);
            snprintf(m->mat_status[slot], sizeof m->mat_status[slot], "%s", rec.status);
            m->mat[slot] = (SolidMaterial){E, nu, isfinite(rho) ? rho : 0};
            if (!strcmp(rec.status, "demonstration"))
                warn(warnings, "DEMONSTRATION_MATERIAL", "material '%s' holds demonstration values that are not calibrated: displacement and stress magnitudes are indicative only",
                     rec.id);
        }
        mat_of_body[bi] = slot;
    }

    /* owned copy of the mesh */
    m->nnodes = nn, m->nelems = ne, m->nfaces = nf;
    memcpy(m->h, hm->h, sizeof m->h);
    for (int bi = 0; bi < MESH_MAX_BODIES; bi++) {
        bool known = bi < hm->nbodies && bi < p->mesh.nbodies;
        m->body_volume_stl[bi] = known ? hm->body_volume_stl[bi] : NAN;
        m->body_volume_mesh[bi] = known ? hm->body_volume_mesh[bi] : NAN;
    }
    snprintf(m->mesh_hash, sizeof m->mesh_hash, "%s", p->mesh.hash);
    m->xyz = dup_mem(hm->xyz, 3 * (size_t)nn * sizeof(double));
    m->elem_type = hm->elem_type;
    m->conn = dup_mem(hm->conn, (size_t)sa_npe(m) * ne * sizeof(int));
    m->elem_body = dup_mem(hm->body, (size_t)ne);
    m->face_elem = dup_mem(hm->face_elem, (size_t)nf * sizeof(int));
    m->face_local = dup_mem(hm->face_local, (size_t)nf);
    if (hm->face_tri) m->face_tri = dup_mem(hm->face_tri, (size_t)nf * sizeof(int)); /* kept with the results: faces to STL triangles */
    m->elem_mat = malloc((size_t)(ne ? ne : 1) * sizeof(int));
    m->fixed = calloc(3 * (size_t)(nn ? nn : 1), 1);
    m->fixed_value = calloc(3 * (size_t)(nn ? nn : 1), sizeof(double));
    m->nodal_force = calloc(3 * (size_t)(nn ? nn : 1), sizeof(double));
    m->node_bc = malloc((size_t)(nn ? nn : 1) * sizeof(int));
    int *owner = malloc(3 * (size_t)(nn ? nn : 1) * sizeof(int));
    if (!m->xyz || !m->conn || !m->elem_body || !m->face_elem || !m->face_local || !m->elem_mat || !m->fixed || !m->fixed_value || !m->nodal_force ||
        !m->node_bc || !owner) {
        free(owner);
        issue(errors, NV_ERR_RESOURCE_LIMIT, "use a coarser mesh", NULL, "out of memory copying the mesh (%d nodes, %d elements)", nn, ne);
        return false;
    }
    for (int e = 0; e < ne; e++) {
        int bi = hm->body[e];
        m->elem_mat[e] = bi >= 0 && bi < MESH_MAX_BODIES && mat_of_body[bi] >= 0 ? mat_of_body[bi] : 0;
    }
    if (!m->elem_type) { /* the share of each voxel face's area that a surface load acts on (GOALS.md G22) */
        const Body *fbody[MESH_MAX_BODIES] = {0};
        for (int bi = 0; bi < p->mesh.nbodies && bi < MESH_MAX_BODIES; bi++) fbody[bi] = project_body(p, p->mesh.body_name[bi]);
        m->face_weight = malloc((size_t)(nf ? nf : 1) * sizeof(double));
        if (!m->face_weight) {
            free(owner);
            issue(errors, NV_ERR_RESOURCE_LIMIT, "use a coarser mesh", NULL, "out of memory copying the mesh (%d boundary faces)", nf);
            return false;
        }
        m->face_weighted = true;
        for (int f = 0; f < nf; f++) {
            int bi = hm->body[hm->face_elem[f]];
            m->face_weight[f] = 1 / mesh_face_staircase(hm, bi >= 0 && bi < MESH_MAX_BODIES ? fbody[bi] : NULL, f);
        }
    }
    for (int i = 0; i < nn; i++) m->node_bc[i] = -1;
    for (size_t i = 0; i < 3 * (size_t)nn; i++) owner[i] = -1;

    /* sharp re-entrant edges (inside corners) of the meshed bodies: stress singularities in linear elasticity */
    const double sharp = cos(30.0 * 3.14159265358979323846 / 180.0);
    int segcap = 0;
    for (int bi = 0; bi < p->mesh.nbodies; bi++) {
        Body *b = project_body(p, p->mesh.body_name[bi]);
        for (int t = 0; b && t < b->surf.nt; t++)
            for (int k = 0; k < 3; k++) {
                int nb = b->surf.nbr[3 * t + k];
                if (nb <= t) continue; /* each manifold edge once */
                const double *n1 = b->build_normal + 3 * (size_t)t, *n2 = b->build_normal + 3 * (size_t)nb;
                if (n1[0] * n2[0] + n1[1] * n2[1] + n1[2] * n2[2] > sharp) continue;
                int va = b->surf.tri[3 * t + k], vb = b->surf.tri[3 * t + (k + 1) % 3], opp = -1;
                for (int q = 0; q < 3; q++)
                    if (b->surf.tri[3 * nb + q] != va && b->surf.tri[3 * nb + q] != vb) opp = b->surf.tri[3 * nb + q];
                if (opp < 0) continue;
                const double *pa = b->build_v + 3 * (size_t)va, *po = b->build_v + 3 * (size_t)opp;
                /* concave when the neighbouring face rises above the outward side of this face's plane */
                if (!((po[0] - pa[0]) * n1[0] + (po[1] - pa[1]) * n1[1] + (po[2] - pa[2]) * n1[2] > 1e-9)) continue;
                if (m->nconcave == segcap) {
                    if (segcap >= 1 << 20) continue;
                    int nc = segcap ? 2 * segcap : 64;
                    double *ns = realloc(m->concave_seg, 6 * (size_t)nc * sizeof(double));
                    if (!ns) continue;
                    m->concave_seg = ns, segcap = nc;
                }
                double *sg = m->concave_seg + 6 * (size_t)m->nconcave++;
                memcpy(sg, pa, 3 * sizeof(double));
                memcpy(sg + 3, b->build_v + 3 * (size_t)vb, 3 * sizeof(double));
            }
    }

    /* selections on the mesh, for result queries */
    for (int i = 0; i < p->nselections && m->nsets < SA_MAX_SETS; i++) {
        Selection *sel = &p->selections[i];
        int n = sel->stale ? 0 : selection_mesh_faces(p, sel, NULL, 0, NULL);
        if (n <= 0) continue;
        SaSet *st = &m->set[m->nsets];
        st->faces = malloc((size_t)n * sizeof(int));
        if (!st->faces) continue;
        selection_mesh_faces(p, sel, st->faces, n, NULL);
        st->nfaces = n;
        st->nnodes = face_nodes(m, st->faces, n, &st->nodes);
        if (st->nnodes < 0) {
            free(st->faces), free(st->nodes);
            memset(st, 0, sizeof *st);
            continue;
        }
        snprintf(st->name, sizeof st->name, "%s", sel->name);
        m->nsets++;
    }

    /* supports: prescribed displacement components, and sliding, coupled and cyclic conditions for the constraint map */
    size_t nerr_bcs = json_len(errors);
    int nconstraints = 0, nslide = 0, slide_cap = 0, ncouple = 0, couple_cap = 0, ntie = 0, tie_cap = 0;
    for (int i = 0; i < p->nbcs; i++) {
        const BoundaryCondition *bc = &p->bcs[i];
        if (!bc_is_constraint(bc->kind)) continue;
        nconstraints++;
        if (m->nbc == SA_MAX_BCS) {
            issue(errors, NV_ERR_RESOURCE_LIMIT, NULL, NULL, "more than %d boundary conditions", SA_MAX_BCS);
            break;
        }
        if (bc->at_point) { /* a point support: the used mesh node nearest to the point */
            unsigned char *usedn = calloc((size_t)(nn ? nn : 1), 1);
            int best = -1, npe = sa_npe(m);
            double bd = INFINITY;
            if (usedn) {
                for (size_t q = 0; q < (size_t)npe * ne; q++) usedn[m->conn[q]] = 1;
                for (int nd = 0; nd < nn; nd++) {
                    if (!usedn[nd]) continue;
                    double d = 0;
                    for (int k = 0; k < 3; k++) d += (m->xyz[3 * (size_t)nd + k] - bc->point[k]) * (m->xyz[3 * (size_t)nd + k] - bc->point[k]);
                    if (d < bd) bd = d, best = nd;
                }
                free(usedn);
            }
            if (best < 0) {
                issue(errors, NV_ERR_MESH_INVALID, NULL, NULL, "point support '%s' finds no mesh node", bc->name);
                continue;
            }
            SaBcInfo *info = &m->bc[m->nbc];
            memset(info, 0, sizeof *info);
            snprintf(info->name, sizeof info->name, "%s", bc->name);
            info->kind = bc->kind, info->nodes = 1, info->couple = -1;
            info->node_list = malloc(sizeof(int));
            if (info->node_list) info->node_list[0] = best, info->nnode_list = 1;
            memcpy(info->origin, m->xyz + 3 * (size_t)best, sizeof info->origin); /* where it holds */
            info->gap_max = sqrt(bd);
            for (int k = 0; k < 3; k++) {
                bool on = bc->kind == BC_FIXED || bc->component[k];
                size_t idx = 3 * (size_t)best + (size_t)k;
                if (!on) continue;
                double v = bc->kind == BC_FIXED ? 0 : bc->vec[k];
                if (m->fixed[idx] && fabs(m->fixed_value[idx] - v) > 1e-12 + 1e-9 * fabs(v))
                    warn(warnings, "CONSTRAINT_OVERLAP", "point support '%s' meets an earlier support at node %d; the earlier value is kept", bc->name, best);
                else
                    m->fixed[idx] = 1, m->fixed_value[idx] = v;
            }
            if (m->node_bc[best] < 0) m->node_bc[best] = m->nbc;
            if (sqrt(bd) > 2 * fmax(m->h[0], fmax(m->h[1], m->h[2])))
                warn(warnings, "POINT_SUPPORT_FAR", "point support '%s' holds the node nearest its point, %.4g mm away", bc->name, 1e3 * sqrt(bd));
            m->nbc++;
            continue;
        }
        BcTarget t;
        if (!bc_target(p, bc, &t, errors)) {
            free(t.faces);
            continue;
        }
        bool comp[3], sliding = false;
        double val[3];
        int *nodes = NULL, dropped = 0;
        bool comps_ok = constraint_components(bc, &t, comp, val, &sliding, errors);
        if (comps_ok && (sliding || bc->kind == BC_COUPLED || bc->kind == BC_CYCLIC)) {
            int kept = faces_on_surface(m, hm, t.body, t.faces, t.nfaces);
            dropped = t.nfaces - kept;
            t.nfaces = kept;
            if (kept == 0) {
                issue(errors, NV_ERR_MESH_INVALID, "refine the mesh", NULL, "no mesh face of '%s' lies on its surface", t.sel->name);
                free(t.faces);
                continue;
            }
        }
        int nnod = comps_ok ? face_nodes(m, t.faces, t.nfaces, &nodes) : -2;
        if (dropped > 0)
            warn(warnings, "FACES_ACROSS_EDGES", "%d mesh faces of '%s' straddle an edge of the mesh (the mesher's rounding of a sharp edge) and are left out of "
                 "'%s', which holds nodes to the surface", dropped, t.sel->name, bc->name);
        if (nnod < 0) {
            if (nnod == -1) issue(errors, NV_ERR_RESOURCE_LIMIT, NULL, NULL, "out of memory applying '%s'", bc->name);
            free(nodes), free(t.faces);
            continue;
        }
        SaBcInfo *info = &m->bc[m->nbc];
        memset(info, 0, sizeof *info);
        snprintf(info->name, sizeof info->name, "%s", bc->name);
        snprintf(info->selection, sizeof info->selection, "%s", bc->selection);
        info->kind = bc->kind;
        info->faces = t.nfaces, info->nodes = nnod, info->mesh_area = t.mesh_area, info->stl_area = t.sel->area;
        int conflicts = 0, other = -1;
        double where[3] = {0, 0, 0};
        for (int a = 0; a < nnod; a++) {
            int nd = nodes[a];
            for (int k = 0; k < 3; k++) {
                if (!comp[k]) continue;
                size_t idx = 3 * (size_t)nd + (size_t)k;
                if (m->fixed[idx]) {
                    if (fabs(m->fixed_value[idx] - val[k]) > 1e-12 + 1e-9 * fabs(val[k])) {
                        if (!conflicts) other = owner[idx], memcpy(where, m->xyz + 3 * (size_t)nd, sizeof where);
                        conflicts++;
                    }
                } else {
                    m->fixed[idx] = 1;
                    m->fixed_value[idx] = val[k];
                    owner[idx] = i;
                }
            }
            if (m->node_bc[nd] < 0) m->node_bc[nd] = m->nbc;
        }
        if (conflicts && other >= 0) {
            const BoundaryCondition *ob = &p->bcs[other];
            Selection *os = project_selection(p, ob->selection);
            int shared = os ? shared_triangles(t.sel, os) : 0;
            if (shared > 0) {
                JsonValue *d = json_object();
                json_set_string(d, "condition", bc->name);
                json_set_string(d, "other_condition", ob->name);
                json_set_int(d, "shared_faces", shared);
                json_set_int(d, "conflicting_node_components", conflicts);
                json_set(d, "example_location_mm", json_vec3(1e3 * where[0], 1e3 * where[1], 1e3 * where[2]));
                issue(errors, NV_ERR_CONFLICTING_BC, "remove one of the conditions or make their prescribed values agree", d,
                      "'%s' and '%s' prescribe different displacements on %d shared faces", bc->name, ob->name, shared);
            } else {
                warn(warnings, "CONSTRAINT_OVERLAP",
                     "'%s' and '%s' prescribe different displacements on %d node components where their faces meet (e.g. at %.4g, %.4g, %.4g mm); the "
                     "earlier condition '%s' is kept there",
                     bc->name, ob->name, conflicts, 1e3 * where[0], 1e3 * where[1], 1e3 * where[2], ob->name);
            }
        }
        info->couple = -1;
        if (sliding || bc->kind == BC_COUPLED || bc->kind == BC_CYCLIC) { /* the model keeps the node list for reactions */
            info->node_list = nodes, info->nnode_list = nnod;
            nodes = NULL;
        }
        if (sliding) { /* a plane at any angle, or a curved support: each node slides along its own normal */
            info->sliding = 1;
            double *nrm = malloc(3 * (size_t)(nnod > 0 ? nnod : 1) * sizeof(double));
            if (nslide + nnod > slide_cap) {
                int nc = 2 * (nslide + nnod) + 64;
                CmapSlide *ns = realloc(m->slides, (size_t)nc * sizeof *ns);
                if (ns) m->slides = ns, slide_cap = nc;
            }
            if (!nrm || nslide + nnod > slide_cap) {
                free(nrm), free(t.faces);
                issue(errors, NV_ERR_RESOURCE_LIMIT, NULL, NULL, "out of memory applying '%s'", bc->name);
                m->nbc++;
                continue;
            }
            slide_normals(m, hm, t.body, t.sel, t.faces, t.nfaces, info->node_list, nnod, nrm);
            info->slide0 = nslide, info->nslide = nnod;
            for (int a = 0; a < nnod; a++) {
                m->slides[nslide] = (CmapSlide){info->node_list[a], {nrm[3 * (size_t)a], nrm[3 * (size_t)a + 1], nrm[3 * (size_t)a + 2]}};
                nslide++;
            }
            free(nrm);
        }
        if (bc->kind == BC_COUPLED) { /* one shared displacement along d, the resultant along it applied to that unknown */
            if (ncouple == couple_cap) {
                int nc = 2 * couple_cap + 4;
                CmapCouple *ncp = realloc(m->couples, (size_t)nc * sizeof *ncp);
                if (ncp) m->couples = ncp, couple_cap = nc;
            }
            int *cn = malloc((size_t)(nnod > 0 ? nnod : 1) * sizeof(int));
            if (!cn || ncouple == couple_cap) {
                free(cn), free(t.faces);
                issue(errors, NV_ERR_RESOURCE_LIMIT, NULL, NULL, "out of memory applying '%s'", bc->name);
                m->nbc++;
                continue;
            }
            memcpy(cn, info->node_list, (size_t)nnod * sizeof(int));
            m->couples[ncouple] = (CmapCouple){nnod, cn, {bc->vec[0], bc->vec[1], bc->vec[2]}, bc->magnitude};
            info->couple = ncouple++;
            memcpy(info->direction, bc->vec, sizeof info->direction);
        }
        if (bc->kind == BC_CYCLIC) {
            /* side B, turned back by the angle, tied to the faces of side A (src/ctl/cyclic.h) */
            Selection *ps = project_selection(p, bc->partner);
            int nbf = ps && !ps->stale ? selection_mesh_faces(p, ps, NULL, 0, NULL) : 0;
            int npf = m->elem_type == SOLID_ELEM_TET10 ? 6 : (m->elem_type ? 3 : 4);
            if (!ps || ps->stale || strcmp(ps->set_hash, bc->partner_hash) != 0 || nbf <= 0) {
                issue(errors, NV_ERR_STALE_REFERENCE, "check the partner selection, then re-apply the condition with boundary_apply (replace: true)", NULL,
                      "the partner selection '%s' of '%s' is missing, stale, changed since the condition was applied, or carries no mesh face",
                      bc->partner, bc->name);
            } else if (npf == 3) {
                issue(errors, NV_ERR_UNSUPPORTED, "mesh with tet10 or voxels", NULL, "cyclic symmetry '%s' is not available on TET4 meshes", bc->name);
            } else {
                int *bf = malloc((size_t)nbf * sizeof(int)), *bn = NULL, *afn = malloc((size_t)t.nfaces * 6 * sizeof(int));
                if (bf) {
                    selection_mesh_faces(p, ps, bf, nbf, NULL);
                    nbf = faces_on_surface(m, hm, project_body(p, ps->body), bf, nbf); /* side B as side A: faces on the cut */
                }
                int nb = bf && nbf > 0 ? face_nodes(m, bf, nbf, &bn) : -1;
                if (nb > 0 && ntie + nb > tie_cap) {
                    int nc = 2 * (ntie + nb) + 64;
                    CmapTie *nt = realloc(m->ties, (size_t)nc * sizeof *nt);
                    if (nt) m->ties = nt, tie_cap = nc;
                }
                int *axis = nb > 0 ? malloc((size_t)nb * sizeof(int)) : NULL;
                if (!bf || nb <= 0 || !afn || !axis || ntie + nb > tie_cap) {
                    issue(errors, NV_ERR_RESOURCE_LIMIT, NULL, NULL, "out of memory applying '%s'", bc->name);
                    free(bn), free(axis);
                } else {
                    for (int f = 0; f < t.nfaces; f++) sa_face_nodes_of(m, t.faces[f], afn + (size_t)npf * f);
                    /* a node on both cuts away from the axis would be tied to itself */
                    int shared = -1;
                    for (int a = 0; a < nb && shared < 0; a++)
                        if (bsearch(&bn[a], info->node_list, (size_t)info->nnode_list, sizeof(int), cmp_int)) shared = bn[a];
                    double hmax = fmax(m->h[0], fmax(m->h[1], m->h[2]));
                    CyclicFaces A = {t.nfaces, npf, afn};
                    CyclicStats cst;
                    int nt = 0, nax = 0;
                    char cerr[512] = "";
                    /* voxel cuts are staircases a cell apart at most; the cuts of a conforming mesh are the STL's own surfaces, but the
                     * mesher rounds sharp edges about a cell wide where its feature recovery cannot follow them (tet-mesh.md section 12) */
                    double max_gap = m->elem_type ? hmax : 2 * hmax;
                    bool ok_t = cyclic_ties(m->xyz, &A, bn, nb, bc->origin, bc->vec, bc->magnitude, true, max_gap + 1e-9, m->ties + ntie, &nt, axis,
                                            &nax, &cst, cerr, sizeof cerr);
                    bool shared_off_axis = false;
                    for (int a = 0; a < nt && shared >= 0; a++) shared_off_axis |= m->ties[ntie + a].node == shared;
                    if (!ok_t) {
                        issue(errors, NV_ERR_INVALID_PARAMS, "check the axis, the angle and the two selections", NULL, "cyclic symmetry '%s': %s", bc->name, cerr);
                        free(bn), free(axis);
                    } else if (shared_off_axis) {
                        issue(errors, NV_ERR_INVALID_PARAMS, "the two cuts may meet only on the axis", NULL,
                              "cyclic symmetry '%s': node %d lies on both cuts away from the axis", bc->name, shared);
                        free(bn), free(axis);
                    } else {
                        ntie += nt;
                        /* a node on the axis turns onto itself: it may move along the axis only */
                        if (nslide + 2 * nax > slide_cap) {
                            int nc = 2 * (nslide + 2 * nax) + 64;
                            CmapSlide *ns = realloc(m->slides, (size_t)nc * sizeof *ns);
                            if (ns) m->slides = ns, slide_cap = nc;
                        }
                        double a3[3] = {bc->vec[0], bc->vec[1], bc->vec[2]}, e1[3], e2[3];
                        int lo = fabs(a3[0]) <= fabs(a3[1]) && fabs(a3[0]) <= fabs(a3[2]) ? 0 : (fabs(a3[1]) <= fabs(a3[2]) ? 1 : 2);
                        double ek[3] = {lo == 0, lo == 1, lo == 2}, dd = ek[0] * a3[0] + ek[1] * a3[1] + ek[2] * a3[2];
                        for (int k = 0; k < 3; k++) e1[k] = ek[k] - dd * a3[k];
                        double l1 = norm3(e1);
                        for (int k = 0; k < 3; k++) e1[k] /= l1;
                        e2[0] = a3[1] * e1[2] - a3[2] * e1[1], e2[1] = a3[2] * e1[0] - a3[0] * e1[2], e2[2] = a3[0] * e1[1] - a3[1] * e1[0];
                        for (int a = 0; a < nax && nslide + 2 <= slide_cap; a++) {
                            m->slides[nslide++] = (CmapSlide){axis[a], {e1[0], e1[1], e1[2]}};
                            m->slides[nslide++] = (CmapSlide){axis[a], {e2[0], e2[1], e2[2]}};
                        }
                        info->node_list_b = bn, info->nnode_list_b = nb;
                        memcpy(info->direction, bc->vec, sizeof info->direction);
                        memcpy(info->origin, bc->origin, sizeof info->origin);
                        info->angle = cst.angle, info->gap_max = cst.gap_max, info->gap_mean = cst.gap_mean, info->on_axis = nax;
                        for (int a = 0; a < nb; a++)
                            if (m->node_bc[bn[a]] < 0) m->node_bc[bn[a]] = m->nbc;
                        if (cst.gap_max > 0.25 * hmax && m->elem_type)
                            warn(warnings, "CYCLIC_GAP", "'%s': nodes of side B turned back by %.4g degrees lie up to %.4g mm from side A (%.4g mm on average): "
                                 "the two cuts are not the same surface turned; check the angle and the axis", bc->name, cst.angle * 180 / 3.14159265358979323846,
                                 1e3 * cst.gap_max, 1e3 * cst.gap_mean);
                        free(axis);
                    }
                }
                free(bf), free(afn);
            }
        }
        free(nodes), free(t.faces);
        m->nbc++;
    }
    /* a node tied by a cyclic condition takes its displacement from side A: its own prescribed, sliding and coupled
     * directions are left to the tie (they hold on side A when the support is symmetric) */
    if (ntie > 0) {
        unsigned char *tied = calloc((size_t)(nn ? nn : 1), 1);
        int stripped = 0;
        if (tied) {
            for (int i = 0; i < ntie; i++) tied[m->ties[i].node] = 1;
            for (int nd = 0; nd < nn; nd++)
                for (int k = 0; k < 3 && tied[nd]; k++)
                    if (m->fixed[3 * (size_t)nd + k]) m->fixed[3 * (size_t)nd + k] = 0, m->fixed_value[3 * (size_t)nd + k] = 0, stripped++;
            /* one pass in order; each sliding support's range follows its entries (cyclic axis nodes lie outside any range) */
            int *newidx = malloc((size_t)(nslide > 0 ? nslide : 1) * sizeof(int)), w = 0;
            for (int i = 0; i < nslide; i++) {
                if (!tied[m->slides[i].node]) {
                    if (newidx) newidx[i] = w;
                    m->slides[w++] = m->slides[i];
                } else {
                    if (newidx) newidx[i] = -1;
                    stripped++;
                }
            }
            for (int b = 0; b < m->nbc && newidx; b++) {
                SaBcInfo *bi = &m->bc[b];
                if (bi->nslide <= 0) continue;
                int start = -1, kept = 0;
                for (int i = bi->slide0; i < bi->slide0 + bi->nslide; i++)
                    if (newidx[i] >= 0) {
                        if (start < 0) start = newidx[i];
                        kept++;
                    }
                bi->slide0 = start < 0 ? 0 : start, bi->nslide = kept;
            }
            free(newidx);
            nslide = w;
            for (int c = 0; c < ncouple; c++) {
                int *cn = (int *)m->couples[c].nodes, wc = 0;
                for (int i = 0; i < m->couples[c].nnodes; i++)
                    if (!tied[cn[i]]) cn[wc++] = cn[i];
                    else stripped++;
                m->couples[c].nnodes = wc;
            }
            free(tied);
        }
        if (stripped)
            warn(warnings, "CYCLIC_TIE_GOVERNS", "%d prescribed, sliding or coupled directions on nodes of a cyclic side B are taken from side A through the tie "
                 "(hold side A the same way)", stripped);
    }
    m->cset = (CmapSet){nslide, m->slides, ncouple, m->couples, ntie, m->ties};

    /* loads: consistent nodal forces; surface loads reproduce their resultant on the STL surface */
    int nloads = 0, nthermal = 0;
    for (int i = 0; i < p->nbcs; i++) {
        const BoundaryCondition *bc = &p->bcs[i];
        if (bc_is_constraint(bc->kind)) continue;
        if (bc_is_thermal(bc->kind)) {
            nthermal++;
            continue;
        }
        if (m->nbc == SA_MAX_BCS) {
            issue(errors, NV_ERR_RESOURCE_LIMIT, NULL, NULL, "more than %d boundary conditions", SA_MAX_BCS);
            break;
        }
        SaBcInfo *info = &m->bc[m->nbc];
        memset(info, 0, sizeof *info);
        snprintf(info->name, sizeof info->name, "%s", bc->name);
        info->kind = bc->kind;
        if (bc->kind == BC_GRAVITY) {
            double mass = 0, first[3] = {0, 0, 0}; /* first moment of mass about the origin (kg m) */
            for (int e = 0; e < ne; e++) {
                double c[3];
                sa_elem_centroid(m, e, c);
                double me = m->mat[m->elem_mat[e]].density * sa_elem_volume(m, e);
                mass += me;
                for (int k = 0; k < 3; k++) first[k] += me * c[k];
            }
            for (int k = 0; k < 3; k++) {
                m->gravity[k] += bc->vec[k];
                info->requested[k] = info->applied[k] = mass * bc->vec[k];
            }
            const double *g = bc->vec;
            double mg[3] = {first[1] * g[2] - first[2] * g[1], first[2] * g[0] - first[0] * g[2], first[0] * g[1] - first[1] * g[0]};
            memcpy(info->requested_moment, mg, sizeof mg);
            memcpy(info->applied_moment, mg, sizeof mg);
            m->nbc++, nloads++;
            continue;
        }
        snprintf(info->selection, sizeof info->selection, "%s", bc->selection);
        BcTarget t;
        if (!bc_target(p, bc, &t, errors)) {
            free(t.faces);
            continue;
        }
        /* A voxel face carries the load of the surface it stands for: its own area over the staircase factor |nx| +
         * |ny| + |nz| of its STL triangle (GOALS.md G22). One ratio for a whole curved selection over-loaded the faces
         * at 45 degrees and under-loaded those along the grid axes; a ring under internal pressure came out four-lobed.
         * The selection keeps its normalization to the STL area, now over the area so corrected: on a flat face, where
         * the factor is one number, that is exactly the old single ratio, bit for bit when the face is normal to an axis. */
        double load_area = t.mesh_area;
        if (m->face_weighted) {
            load_area = 0;
            for (int f = 0; f < t.nfaces; f++) load_area += mesh_voxel_face_area(hm, t.faces[f]) * m->face_weight[t.faces[f]];
        }
        double scale = load_area > 0 ? t.sel->area / load_area : 1, req[3] = {0, 0, 0}, reqm[3] = {0, 0, 0};
        bool ptable = bc->kind == BC_PRESSURE && bc->table[0];
        BcTable ptab[2];
        bool phas[2] = {false, false};
        BcSurface psurf;
        memset(&psurf, 0, sizeof psurf);
        if (bc->kind == BC_FORCE || bc->kind == BC_TRACTION) {
            /* uniform over the selected STL area: the resultant acts at the area centroid */
            for (int k = 0; k < 3; k++) req[k] = bc->kind == BC_FORCE ? bc->vec[k] : bc->vec[k] * t.sel->area;
            const double *c = t.sel->centroid;
            reqm[0] = c[1] * req[2] - c[2] * req[1], reqm[1] = c[2] * req[0] - c[0] * req[2], reqm[2] = c[0] * req[1] - c[1] * req[0];
        } else if (ptable) {
            /* a pressure that varies along the part: the resultant and its moment over the STL triangles in closed form */
            BcStlIntegrals si;
            char perr[400];
            if (!bc_stl_integrals(bc, t.body, t.sel, &si, perr, sizeof perr) || !bc_tables_load(bc, t.body, ptab, phas, perr, sizeof perr) ||
                !bcsurface_build(&psurf, t.body, t.sel)) {
                issue(errors, NV_ERR_OUT_OF_RANGE, "extend the table to cover the selection, or narrow the selection", NULL, "%s", perr);
                bc_tables_free(ptab, phas);
                free(t.faces);
                continue;
            }
            memcpy(req, si.force, sizeof req);
            memcpy(reqm, si.moment, sizeof reqm);
            info->tabulated = 1;
        } else {
            for (int a = 0; a < t.sel->ntri; a++) {
                int tri = t.sel->tris[a];
                double ft[3];
                for (int k = 0; k < 3; k++) {
                    ft[k] = -bc->magnitude * t.body->build_normal[3 * (size_t)tri + k] * t.body->build_area[tri];
                    req[k] += ft[k];
                }
                const double *c = t.body->build_centroid + 3 * (size_t)tri;
                reqm[0] += c[1] * ft[2] - c[2] * ft[1], reqm[1] += c[2] * ft[0] - c[0] * ft[2], reqm[2] += c[0] * ft[1] - c[1] * ft[0];
            }
        }
        /* A force is its resultant. On a tetrahedral mesh every load is spread over the areas the faces are integrated
         * over (the curved six-node faces of TET10), not the selection's mesh area of flat corner triangles: a force so
         * applies exactly the requested resultant (on the C-ring's tip the flat area was 1.9 to 2.8 % smaller, GOALS.md
         * G17 step 4), and a uniform traction exactly its value times the STL area (on a block whose rounded edges
         * bulge, the flat area left it 6.8e-4 short, G22 item 2); on a voxel mesh loads are spread over the corrected
         * area above. */
        double force_area = load_area;
        if (m->elem_type) {
            double sum = 0, zero[3] = {0, 0, 0}, fe[30], area, nrm[3];
            for (int f = 0; f < t.nfaces; f++) {
                sa_face_load(m, t.faces[f], zero, fe, &area, nrm);
                sum += area;
            }
            if (sum > 0) {
                force_area = sum;
                if (bc->kind != BC_FORCE) load_area = sum, scale = t.sel->area / sum;
            }
        }
        info->load_area = bc->kind == BC_FORCE ? force_area : load_area;
        bool pfailed = false;
        for (int f = 0; f < t.nfaces && !pfailed; f++) {
            int fc = t.faces[f], e = m->face_elem[fc], npe = sa_npe(m);
            double tr[3], fe[30], area, nrm[3], w = m->face_weighted ? m->face_weight[fc] : 1;
            for (int k = 0; k < 3; k++) {
                if (bc->kind == BC_FORCE) tr[k] = bc->vec[k] * w / force_area;
                else if (bc->kind == BC_TRACTION) tr[k] = bc->vec[k] * (w * scale);
                else tr[k] = -bc->magnitude * t.body->build_normal[3 * (size_t)hm->face_tri[fc] + k] * (w * scale);
            }
            if (ptable) { /* the table at every quadrature point of the face, at its true position */
                PressurePoint pp = {&ptab[0], &psurf, {0, 0, 0}, w * scale, false, {0, 0, 0}, {0, 0, 0}, 0}; /* the face's share */
                memcpy(pp.n, t.body->build_normal + 3 * (size_t)hm->face_tri[fc], sizeof pp.n);
                double X[10][3];
                sa_elem_coords(m, e, X);
                if (m->elem_type) tet_face_load_fn(m->elem_type, (const double (*)[3])X, m->face_local[fc], pressure_at, &pp, fe);
                else hex8_face_load_fn((const double (*)[3])X, m->face_local[fc], pressure_at, &pp, fe);
                if (pp.failed) {
                    issue(errors, NV_ERR_OUT_OF_RANGE, "extend the table to cover the surface (stating the values there), or narrow the selection", NULL,
                          "'%s': a quadrature point of a mesh face at (%.6g, %.6g, %.6g) mm, at its true position (%.6g, %.6g, %.6g) mm on selection '%s', "
                          "lies at %.6g mm along the pressure table, outside its range [%.6g, %.6g] mm: a table is not extrapolated",
                          bc->name, 1e3 * pp.x[0], 1e3 * pp.x[1], 1e3 * pp.x[2], 1e3 * pp.q[0], 1e3 * pp.q[1], 1e3 * pp.q[2], t.sel->name, 1e3 * pp.s,
                          1e3 * ptab[0].at[0], 1e3 * ptab[0].at[ptab[0].n - 1]);
                    pfailed = true;
                    break;
                }
            } else {
                sa_face_load(m, fc, tr, fe, &area, nrm);
            }
            for (int a = 0; a < npe; a++) {
                int nd = m->conn[(size_t)npe * e + a];
                const double *x = m->xyz + 3 * (size_t)nd, *fa = fe + 3 * a;
                for (int k = 0; k < 3; k++) {
                    m->nodal_force[3 * (size_t)nd + k] += fa[k];
                    info->applied[k] += fa[k];
                }
                info->applied_moment[0] += x[1] * fa[2] - x[2] * fa[1];
                info->applied_moment[1] += x[2] * fa[0] - x[0] * fa[2];
                info->applied_moment[2] += x[0] * fa[1] - x[1] * fa[0];
            }
        }
        if (ptable) {
            bc_tables_free(ptab, phas);
            bcsurface_free(&psurf);
        }
        if (pfailed) {
            free(t.faces);
            continue;
        }
        int *nodes = NULL;
        int nnod = face_nodes(m, t.faces, t.nfaces, &nodes), cn = 0;
        for (int a = 0; a < nnod; a++) {
            size_t q = 3 * (size_t)nodes[a];
            cn += m->fixed[q] || m->fixed[q + 1] || m->fixed[q + 2];
        }
        info->faces = t.nfaces, info->nodes = nnod > 0 ? nnod : 0, info->mesh_area = t.mesh_area, info->stl_area = t.sel->area;
        memcpy(info->requested, req, sizeof req);
        memcpy(info->requested_moment, reqm, sizeof reqm);
        info->constrained_nodes = cn;
        if (cn)
            warn(warnings, "LOAD_ON_SUPPORT", "%d of the %d nodes loaded by '%s' also carry prescribed displacements; load on those components goes directly into the reactions",
                 cn, nnod, bc->name);
        double d[3] = {info->applied[0] - req[0], info->applied[1] - req[1], info->applied[2] - req[2]};
        double rn = norm3(req);
        if (rn == 0)
            warn(warnings, "ZERO_LOAD", "boundary condition '%s' has a zero resultant", bc->name);
        else if (norm3(d) > 0.02 * rn)
            warn(warnings, "LOAD_RESULTANT_DEVIATION",
                 "the %s faces carrying '%s' reproduce its resultant with %.1f%% deviation (%.4g N applied, %.4g N on the STL surface): %s",
                 m->elem_type ? "tetrahedral" : "voxel", bc->name, 100 * norm3(d) / rn, norm3(info->applied), rn,
                 m->elem_type ? "the faceted mesh surface departs from the STL surface there"
                              : "the voxel steps stand for the surface face by face but map onto its triangles unevenly where they are coarse "
                                "against its curvature or edges");
        free(nodes), free(t.faces);
        m->nbc++, nloads++;
    }
    free(owner);

    if (!nconstraints) {
        issue(errors, NV_ERR_INSUFFICIENT_CONSTRAINTS, "add a fixed, displacement or frictionless_support condition with boundary_apply", NULL,
              "the model has no supports, so it can move as a rigid body");
    } else if (json_len(errors) == nerr_bcs) {
        HexModel hmod = {nn, ne, m->xyz, m->conn, m->elem_mat, m->nmat, m->mat, s->formulation, NULL, .elem_type = m->elem_type};
        ConstraintReport rep;
        if (!solid_check_constraints_set(&hmod, m->fixed, &m->cset, &rep)) {
            for (int k = 0; k < rep.nissues; k++) {
                const ConstraintIssue *is = &rep.issue[k];
                char text[1024];
                constraint_issue_text(is, text, sizeof text);
                JsonValue *d = json_object();
                json_set_int(d, "region", is->region);
                json_set_int(d, "elements", is->elements);
                json_set(d, "centroid_mm", json_vec3(1e3 * is->centroid[0], 1e3 * is->centroid[1], 1e3 * is->centroid[2]));
                json_set_int(d, "free_rigid_body_modes", is->free_modes);
                json_set_int(d, "edge_or_vertex_links", is->weak_links);
                issue(errors, NV_ERR_INSUFFICIENT_CONSTRAINTS, "add supports that remove these motions; no artificial springs or stabilisation are added", d, "%s", text);
            }
            if (!rep.nissues) issue(errors, NV_ERR_INSUFFICIENT_CONSTRAINTS, NULL, NULL, "rigid-body motion is not fully prevented");
        }
    }

    if (nthermal && !s->thermal_load)
        warn(warnings, "THERMAL_CONDITIONS_IGNORED",
             "%d thermal conditions (temperature, flux, convection, radiation or heat source) are part of the setup but do not act in a static structural "
             "analysis; run a thermal or thermomechanical analysis to use them",
             nthermal);
    bool imposed = false;
    for (size_t i = 0; i < 3 * (size_t)nn && !imposed; i++) imposed = m->fixed[i] && m->fixed_value[i] != 0;
    if (!nloads && !imposed)
        warn(warnings, "NO_LOADS", "there are no external mechanical loads, gravity or nonzero prescribed displacements; "
                                  "without additional thermal or eigenstrain loading, displacement and stress are zero");
    for (int bi = 0; bi < hm->nbodies && bi < MESH_MAX_BODIES; bi++) {
        double vs = hm->body_volume_stl[bi], vm = hm->body_volume_mesh[bi];
        if (vs > 0 && fabs(vm - vs) > 0.03 * vs)
            warn(warnings, "MESH_VOLUME_ERROR", "the voxel mesh of '%s' has %.1f%% %s volume than the STL, which changes stiffness and weight; refine the mesh",
                 m->body_name[bi], 100 * fabs(vm - vs) / vs, vm > vs ? "more" : "less");
    }
    if (hm->edge_contacts > 0)
        warn(warnings, "EDGE_CONTACTS", "%d mesh nodes join regions only along edges or corners; such joints are not realistic load paths", hm->edge_contacts);
    if (!m->elem_type) /* a tetrahedral mesh follows the surface: its own report carries the distances */
        warn(warnings, "STAIRCASE_BOUNDARY",
             "the voxel mesh approximates inclined and curved surfaces by steps (boundary faces lie up to %.3g mm from the STL surface); stresses at those "
             "surfaces and at re-entrant steps depend on the mesh",
             1e3 * hm->max_face_distance);
    return json_len(errors) == nerr0;
}

void static_model_free(StaticModel *m) {
    for (int i = 0; i < m->nbc; i++) free(m->bc[i].node_list), free(m->bc[i].node_list_b);
    for (int c = 0; c < m->cset.ncouple; c++) free((int *)m->couples[c].nodes);
    free(m->slides), free(m->couples), free(m->ties);
    free(m->xyz), free(m->conn), free(m->elem_mat), free(m->elem_body), free(m->face_elem), free(m->face_local), free(m->face_weight), free(m->face_tri);
    free(m->fixed), free(m->fixed_value), free(m->nodal_force), free(m->node_bc), free(m->concave_seg);
    for (int i = 0; i < m->nsets; i++) free(m->set[i].nodes), free(m->set[i].faces);
    memset(m, 0, sizeof *m);
}

JsonValue *static_model_summary_json(const StaticModel *m) {
    JsonValue *o = json_object();
    int prescribed = 0;
    for (size_t i = 0; i < 3 * (size_t)m->nnodes; i++) prescribed += m->fixed[i] != 0;
    json_set_int(o, "nodes", m->nnodes);
    json_set_int(o, "elements", m->nelems);
    json_set_int(o, "dofs", 3LL * m->nnodes);
    json_set_int(o, "prescribed_dofs", prescribed);
    json_set_int(o, "free_dofs", 3LL * m->nnodes - prescribed);
    json_set_string(o, "element", sa_element_name(m));
    json_set_string(o, "formulation", static_formulation_name(m->settings.formulation));
    json_set(o, "element_size_mm", json_vec3(1e3 * m->h[0], 1e3 * m->h[1], 1e3 * m->h[2]));
    json_set_number(o, "reference_temperature_c", m->settings.reference_temperature_k - 273.15);
    json_set_string(o, "mesh_hash", m->mesh_hash);
    JsonValue *bodies = json_set_array(o, "bodies");
    for (int i = 0; i < m->nbodies; i++) json_push(bodies, json_string(m->body_name[i]));
    JsonValue *mats = json_set_array(o, "materials");
    for (int i = 0; i < m->nmat; i++) {
        JsonValue *mo = json_object();
        json_set_string(mo, "id", m->mat_id[i]);
        json_set_string(mo, "status", m->mat_status[i]);
        json_set_number(mo, "youngs_modulus_mpa", m->mat[i].E * 1e-6);
        json_set_number(mo, "poisson_ratio", m->mat[i].nu);
        json_set_number(mo, "density_kg_m3", m->mat[i].density);
        json_push(mats, mo);
    }
    JsonValue *bcs = json_set_array(o, "boundary_conditions");
    for (int i = 0; i < m->nbc; i++) {
        const SaBcInfo *b = &m->bc[i];
        JsonValue *bo = json_object();
        json_set_string(bo, "name", b->name);
        json_set_string(bo, "kind", bc_kind_name(b->kind));
        if (b->selection[0]) {
            json_set_string(bo, "selection", b->selection);
            json_set_int(bo, "mesh_faces", b->faces);
            json_set_int(bo, "nodes", b->nodes);
            json_set_number(bo, "mesh_area_mm2", b->mesh_area * 1e6);
            json_set_number(bo, "stl_area_mm2", b->stl_area * 1e6);
            if (!bc_is_constraint(b->kind) && b->load_area > 0) json_set_number(bo, "load_area_mm2", b->load_area * 1e6);
        }
        if (b->kind == BC_FRICTIONLESS) json_set_string(bo, "held", b->sliding ? "normal of each node (rotated frames)" : "normal component");
        if (!b->selection[0] && b->nnode_list == 1 && (b->kind == BC_FIXED || b->kind == BC_DISPLACEMENT)) {
            json_set(bo, "node_mm", json_vec3(1e3 * b->origin[0], 1e3 * b->origin[1], 1e3 * b->origin[2]));
            json_set_number(bo, "distance_from_point_mm", 1e3 * b->gap_max);
        }
        if (b->kind == BC_COUPLED) json_set(bo, "direction", json_vec3(b->direction[0], b->direction[1], b->direction[2]));
        if (b->kind == BC_CYCLIC) {
            json_set_number(bo, "angle_deg", b->angle * 180 / 3.14159265358979323846);
            json_set(bo, "axis_origin_mm", json_vec3(1e3 * b->origin[0], 1e3 * b->origin[1], 1e3 * b->origin[2]));
            json_set(bo, "axis_direction", json_vec3(b->direction[0], b->direction[1], b->direction[2]));
            json_set_int(bo, "tied_nodes", b->nnode_list_b - b->on_axis);
            json_set_int(bo, "nodes_on_axis", b->on_axis);
            json_set_number(bo, "tie_gap_max_mm", 1e3 * b->gap_max);
            json_set_number(bo, "tie_gap_mean_mm", 1e3 * b->gap_mean);
        }
        if (!bc_is_constraint(b->kind)) {
            json_set(bo, "resultant_on_stl_n", json_vec3(b->requested[0], b->requested[1], b->requested[2]));
            json_set(bo, "resultant_applied_n", json_vec3(b->applied[0], b->applied[1], b->applied[2]));
            if (b->constrained_nodes) json_set_int(bo, "loaded_nodes_on_supports", b->constrained_nodes);
        }
        if (b->tabulated) { /* a pressure tabulated along the part: closed form on the STL beside what the mesh applies */
            JsonValue *tb = json_set_object(bo, "tabulated");
            json_set(tb, "resultant_stl_closed_form_n", json_vec3(b->requested[0], b->requested[1], b->requested[2]));
            json_set(tb, "resultant_applied_n", json_vec3(b->applied[0], b->applied[1], b->applied[2]));
            json_set(tb, "moment_stl_closed_form_n_m", json_vec3(b->requested_moment[0], b->requested_moment[1], b->requested_moment[2]));
            json_set(tb, "moment_applied_n_m", json_vec3(b->applied_moment[0], b->applied_moment[1], b->applied_moment[2]));
            json_set_string(tb, "evaluated", "at every quadrature point of the mesh faces (2 x 2 on a voxel face, 6 on a tetrahedral face), each at its true "
                                             "position on the selection's STL triangles; moments about the build-frame origin");
        }
        json_push(bcs, bo);
    }
    if (m->gravity[0] != 0 || m->gravity[1] != 0 || m->gravity[2] != 0) json_set(o, "gravity_m_s2", json_vec3(m->gravity[0], m->gravity[1], m->gravity[2]));
    return o;
}

void static_strain_from_stress(const SolidMaterial *mt, const double s[6], double eps[6]) {
    double E = mt->E, nu = mt->nu, g = 2 * (1 + nu) / E;
    eps[0] = (s[0] - nu * (s[1] + s[2])) / E;
    eps[1] = (s[1] - nu * (s[0] + s[2])) / E;
    eps[2] = (s[2] - nu * (s[0] + s[1])) / E;
    eps[3] = g * s[3], eps[4] = g * s[4], eps[5] = g * s[5];
}
