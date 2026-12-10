/* results_npz.c - results_export format "npz" (GOALS.md G22 item 4; contract: docs/contracts/results-npz.md): the mesh,
 * its boundary faces with the STL triangle each maps to, every stored field at every stored time, the selections recorded
 * with the run, and a metadata member that names each array with its shape, type and unit. SI units throughout. */
#include "../fem/hex8.h"
#include "../fem/tet.h"
#include "npz.h"
#include "ops_internal.h"
#include "transient_analysis.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/statvfs.h>

typedef struct {
    NpzWriter *w;
    JsonValue *arrays; /* the metadata's description of every member */
    uint64_t bytes;    /* the data written so far */
    bool counting;     /* first pass: only add up the size */
} Out;

static const char *const TYPE_NAME[3] = {"float64", "int32", "uint8"};

static void put(Out *o, const char *name, NpyType t, const size_t *shape, int ndim, const void *data, const char *unit, const char *what) {
    size_t n = 1;
    for (int i = 0; i < ndim; i++) n *= shape[i];
    o->bytes += 128 + 2 * strlen(name) + n * npy_type_size(t);
    if (o->counting) return;
    npz_add(o->w, name, t, shape, ndim, data);
    JsonValue *a = json_object();
    json_set_string(a, "name", name);
    json_set_string(a, "dtype", TYPE_NAME[t]);
    JsonValue *sh = json_set_array(a, "shape");
    for (int i = 0; i < ndim; i++) json_push(sh, json_number((double)shape[i]));
    json_set_string(a, "unit", unit);
    json_set_string(a, "description", what);
    json_push(o->arrays, a);
}

static void put1(Out *o, const char *name, NpyType t, size_t n0, const void *d, const char *unit, const char *what) {
    size_t s[1] = {n0};
    put(o, name, t, s, 1, d, unit, what);
}
static void put2(Out *o, const char *name, NpyType t, size_t n0, size_t n1, const void *d, const char *unit, const char *what) {
    size_t s[2] = {n0, n1};
    put(o, name, t, s, 2, d, unit, what);
}
static void put3(Out *o, const char *name, NpyType t, size_t n0, size_t n1, size_t n2, const void *d, const char *unit, const char *what) {
    size_t s[3] = {n0, n1, n2};
    put(o, name, t, s, 3, d, unit, what);
}

/* int32 copies of narrower per-element and per-face arrays (NULL source: n values of fill) */
static int32_t *widen_s8(const signed char *a, size_t n) {
    int32_t *o = malloc((n ? n : 1) * sizeof *o);
    for (size_t i = 0; o && i < n; i++) o[i] = a ? a[i] : -1;
    return o;
}
static int32_t *widen_u8(const unsigned char *a, size_t n) {
    int32_t *o = malloc((n ? n : 1) * sizeof *o);
    for (size_t i = 0; o && i < n; i++) o[i] = a[i];
    return o;
}
static int32_t *filled(size_t n, int32_t v) {
    int32_t *o = malloc((n ? n : 1) * sizeof *o);
    for (size_t i = 0; o && i < n; i++) o[i] = v;
    return o;
}

static JsonValue *conventions(int elem_type) {
    JsonValue *c = json_object();
    JsonValue *v = json_set_array(c, "stress_voigt_order");
    static const char *const V[6] = {"xx", "yy", "zz", "xy", "yz", "zx"};
    for (int k = 0; k < 6; k++) json_push(v, json_string(V[k]));
    json_set_string(c, "stress_shear", "stress shear entries are the tensor components sigma_xy, sigma_yz, sigma_zx (no factor 2)");
    json_set_string(c, "frame", "the build frame in metres: +z is the build direction, z = 0 the top of the build plate; undeformed geometry");
    json_set_string(c, "element_node_order",
                    elem_type == SOLID_ELEM_TET10  ? "VTK_QUADRATIC_TETRA (24): corners 0-3, then the mid-edge nodes of edges 0-1, 1-2, 2-0, 0-3, 1-3, 2-3"
                    : elem_type == SOLID_ELEM_TET4 ? "VTK_TETRA (10): corners 0-3"
                                                   : "VTK_HEXAHEDRON (12): corners (xi, eta, zeta) = (-1,-1,-1), (1,-1,-1), (1,1,-1), (-1,1,-1), then the same at zeta = 1");
    json_set_string(c, "boundary_face_local",
                    elem_type ? "local face k of a tetrahedron is the face opposite corner k"
                              : "local faces of a hexahedron (outward): 0 zeta = -1, 1 zeta = +1, 2 eta = -1, 3 xi = +1, 4 eta = +1, 5 xi = -1");
    json_set_string(c, "boundary_face_stl_triangle",
                    "the triangle of the owning body's analysis surface (its STL after repair, the numbering selections use) nearest the face with a "
                    "compatible normal; -1 where none");
    json_set_string(c, "gauss_points",
                    elem_type ? "the element's quadrature points in the order of src/fem/tet.c (tet_gauss_points)"
                              : "2 x 2 x 2 Gauss points ordered like the nodes, point g at the node's natural coordinates divided by sqrt(3)");
    return c;
}

static void put_sets(Out *o, const SaSet *sets, int nsets, JsonValue *meta) {
    JsonValue *arr = meta ? json_set_array(meta, "selections") : NULL;
    for (int i = 0; i < nsets; i++) {
        char fname[128], nname[128];
        snprintf(fname, sizeof fname, "selection_faces__%s", sets[i].name);
        snprintf(nname, sizeof nname, "selection_nodes__%s", sets[i].name);
        put1(o, fname, NPY_I4, (size_t)sets[i].nfaces, sets[i].faces, "index", "the boundary faces (rows of boundary_face_*) the selection maps to");
        put1(o, nname, NPY_I4, (size_t)sets[i].nnodes, sets[i].nodes, "index", "the nodes of those faces, sorted");
        if (o->counting) continue;
        JsonValue *s = json_object();
        json_set_string(s, "name", sets[i].name);
        json_set_string(s, "faces_array", fname);
        json_set_string(s, "nodes_array", nname);
        json_set_int(s, "faces", sets[i].nfaces);
        json_set_int(s, "nodes", sets[i].nnodes);
        json_push(arr, s);
    }
}

static bool enough_space(const char *path, uint64_t bytes, char *err, size_t errlen) {
    char dir[NV_PATH_MAX];
    snprintf(dir, sizeof dir, "%s", path);
    char *slash = strrchr(dir, '/');
    if (slash) *slash = 0;
    struct statvfs vs;
    if (statvfs(dir[0] ? dir : ".", &vs) != 0) return true; /* unknown: let the write report a full disk */
    uint64_t avail = (uint64_t)vs.f_bavail * (uint64_t)vs.f_frsize;
    if (bytes + ((uint64_t)256 << 20) > avail) {
        snprintf(err, errlen, "the archive needs %.2f GB and the disk holding %s has %.2f GB free (256 MB kept in reserve)", bytes / 1e9, dir, avail / 1e9);
        return false;
    }
    return true;
}

static bool finish(Out *o, JsonValue *meta, const char *path, char *err, size_t errlen) {
    json_set(meta, "arrays", o->arrays);
    o->arrays = NULL;
    size_t len = 0;
    char *text = json_dump(meta, JSON_PRETTY, &len, NULL);
    json_free(meta);
    if (!text) {
        npz_abort(o->w);
        snprintf(err, errlen, "out of memory writing the metadata");
        return false;
    }
    size_t s[1] = {len};
    npz_add(o->w, "metadata", NPY_U1, s, 1, text);
    free(text);
    return npz_close(o->w, err, errlen);
}

static void static_members(Out *o, const StaticResults *r, double *gpx, int32_t *vtk, int32_t *body, int32_t *flocal, int32_t *ftri) {
    const StaticModel *m = &r->model;
    size_t nn = (size_t)m->nnodes, ne = (size_t)m->nelems, nf = (size_t)m->nfaces, npe = (size_t)sa_npe(m), ngp = (size_t)sa_ngp(m);
    put2(o, "nodes_xyz_m", NPY_F8, nn, 3, m->xyz, "m", "node coordinates");
    put2(o, "element_connectivity", NPY_I4, ne, npe, m->conn, "index", "the nodes of each element in the order of conventions.element_node_order");
    put1(o, "element_vtk_type", NPY_I4, ne, vtk, "VTK cell type", "12 hexahedron, 10 tetrahedron, 24 quadratic tetrahedron");
    put1(o, "element_body", NPY_I4, ne, body, "index into bodies", "the body each element belongs to");
    put1(o, "element_material", NPY_I4, ne, m->elem_mat, "index into materials", "the material of each element");
    put1(o, "boundary_face_element", NPY_I4, nf, m->face_elem, "index", "the element each boundary face belongs to");
    put1(o, "boundary_face_local", NPY_I4, nf, flocal, "index", "the face of that element (conventions.boundary_face_local)");
    if (m->face_tri) put1(o, "boundary_face_stl_triangle", NPY_I4, nf, ftri, "index", "the STL triangle each boundary face maps to (conventions)");
    put2(o, "displacement_m", NPY_F8, nn, 3, r->sol.u, "m", "nodal displacement");
    put2(o, "reaction_force_n", NPY_F8, nn, 3, r->sol.reaction, "N", "reaction force at supported nodes (zero elsewhere)");
    put2(o, "prescribed_displacement", NPY_U1, nn, 3, m->fixed, "1 or 0", "which displacement components are prescribed");
    put2(o, "stress_nodal_average_pa", NPY_F8, nn, 6, r->sol.node_stress, "Pa", "nodal-average stress tensor, Voigt order xx yy zz xy yz zx");
    put1(o, "von_mises_nodal_average_pa", NPY_F8, nn, r->node_vm, "Pa", "von Mises stress of the nodal-average tensor");
    put3(o, "stress_gauss_point_pa", NPY_F8, ne, ngp, 6, r->sol.gp_stress, "Pa", "stress tensor at each Gauss point, Voigt order xx yy zz xy yz zx");
    put3(o, "gauss_point_xyz_m", NPY_F8, ne, ngp, 3, gpx, "m", "the position of each Gauss point");
    put1(o, "von_mises_gauss_point_max_pa", NPY_F8, ne, r->elem_vm, "Pa", "the largest Gauss-point von Mises stress of each element");
    if (r->has_strength && r->gp_index && r->node_index && r->gp_mode) {
        put2(o, "failure_index_gauss_point", NPY_F8, ne, ngp, r->gp_index, "1", "printed-material failure index at each Gauss point (1 on the envelope)");
        put1(o, "failure_index_nodal", NPY_F8, nn, r->node_index, "1", "largest failure index of the Gauss points around each node");
        put2(o, "failure_mode_gauss_point", NPY_U1, ne, ngp, r->gp_mode, "code", "governing term at each Gauss point (255 unloaded)");
    }
}

bool static_export_npz(const StaticResults *r, const char *path, char *err, size_t errlen) {
    const StaticModel *m = &r->model;
    size_t ne = (size_t)m->nelems, nf = (size_t)m->nfaces, ngp = (size_t)sa_ngp(m);
    if (!r->sol.u || !r->sol.node_stress || !r->sol.gp_stress || !r->node_vm || !r->elem_vm || !r->sol.reaction) {
        snprintf(err, errlen, "results are incomplete; cannot export");
        return false;
    }
    double *gpx = malloc((ne ? ne : 1) * ngp * 3 * sizeof(double));
    int32_t *vtk = filled(ne, m->elem_type == SOLID_ELEM_TET10 ? 24 : (m->elem_type == SOLID_ELEM_TET4 ? 10 : 12));
    int32_t *body = widen_s8(m->elem_body, ne), *flocal = widen_u8(m->face_local, nf);
    if (!gpx || !vtk || !body || !flocal) {
        free(gpx), free(vtk), free(body), free(flocal);
        snprintf(err, errlen, "out of memory exporting %zu elements", ne);
        return false;
    }
    for (size_t e = 0; e < ne; e++) {
        double X[10][3];
        sa_elem_coords(m, (int)e, X);
        for (size_t g = 0; g < ngp; g++) {
            double N[10], *x = gpx + 3 * (e * ngp + g);
            if (m->elem_type) {
                double L[4][4], w[4];
                tet_gauss_points(m->elem_type, L, w);
                tet_shape(m->elem_type, L[g], N, NULL);
            } else {
                double dN[8][3];
                const double r3 = 1 / sqrt(3.0);
                hex8_shape(HEX8_XI[g][0] * r3, HEX8_XI[g][1] * r3, HEX8_XI[g][2] * r3, N, dN);
            }
            x[0] = x[1] = x[2] = 0;
            for (int a = 0; a < sa_npe(m); a++)
                for (int k = 0; k < 3; k++) x[k] += N[a] * X[a][k];
        }
    }
    Out count = {.counting = true};
    static_members(&count, r, gpx, vtk, body, flocal, m->face_tri);
    put_sets(&count, m->set, m->nsets, NULL);
    if (!enough_space(path, count.bytes, err, errlen)) {
        free(gpx), free(vtk), free(body), free(flocal);
        return false;
    }
    Out o = {.arrays = json_array()};
    o.w = npz_open(path, err, errlen);
    if (!o.w) {
        json_free(o.arrays);
        free(gpx), free(vtk), free(body), free(flocal);
        return false;
    }
    JsonValue *meta = json_object();
    json_set_string(meta, "format", "openphysicsai-results-npz");
    json_set_int(meta, "format_version", 1);
    json_set_string(meta, "job_id", r->job_id);
    json_set_string(meta, "kind", "static_structural");
    json_set_string(meta, "element_type", sa_element_name(m));
    json_set_int(meta, "nodes_per_element", sa_npe(m));
    json_set_int(meta, "gauss_points_per_element", (long long)ngp);
    json_set_string(meta, "mesh_hash", m->mesh_hash);
    json_set_string(meta, "time", "a static result: one state, no time axis");
    JsonValue *u = json_set_object(meta, "units");
    json_set_string(u, "length", "m"), json_set_string(u, "force", "N"), json_set_string(u, "stress", "Pa");
    json_set(meta, "conventions", conventions(m->elem_type));
    JsonValue *bn = json_set_array(meta, "bodies");
    for (int b = 0; b < m->nbodies; b++) json_push(bn, json_string(m->body_name[b]));
    JsonValue *mats = json_set_array(meta, "materials");
    for (int i = 0; i < m->nmat; i++) {
        JsonValue *mo = json_object();
        json_set_string(mo, "id", m->mat_id[i]);
        json_set_string(mo, "status", m->mat_status[i]);
        json_set_number(mo, "youngs_modulus_pa", m->mat[i].E);
        json_set_number(mo, "poisson_ratio", m->mat[i].nu);
        json_set_number(mo, "density_kg_m3", m->mat[i].density);
        json_push(mats, mo);
    }
    if (!m->face_tri) json_set_string(meta, "boundary_face_stl_triangle", "absent: the result was written before faces kept their STL triangles");
    static_members(&o, r, gpx, vtk, body, flocal, m->face_tri);
    put_sets(&o, m->set, m->nsets, meta);
    free(gpx), free(vtk), free(body), free(flocal);
    return finish(&o, meta, path, err, errlen);
}

static void thermal_members(Out *o, const ThermalCase *c, int32_t *vtk, int32_t *body, int32_t *flocal, int32_t *group) {
    size_t nn = (size_t)c->nnodes, ne = (size_t)c->nelems, nf = (size_t)c->nfaces, no = (size_t)c->noutputs;
    put2(o, "nodes_xyz_m", NPY_F8, nn, 3, c->xyz, "m", "node coordinates (a node split by a thermal interface appears once per side)");
    if (c->tnode_mesh) put1(o, "node_mesh_node", NPY_I4, nn, c->tnode_mesh, "index", "the mesh node of each node (differs only for interface twins)");
    put2(o, "element_connectivity", NPY_I4, ne, (size_t)tc_npe(c), c->conn, "index", "the nodes of each element in the order of conventions.element_node_order");
    put1(o, "element_vtk_type", NPY_I4, ne, vtk, "VTK cell type",
         c->elem_type == SOLID_ELEM_TET10 ? "24 quadratic tetrahedron" : (c->elem_type == SOLID_ELEM_TET4 ? "10 tetrahedron" : "12 hexahedron"));
    put1(o, "element_body", NPY_I4, ne, body, "index into bodies, -1 the build plate", "the body each element belongs to");
    put1(o, "element_material", NPY_I4, ne, c->elem_mat, "index into materials", "the material of each element");
    put1(o, "boundary_face_element", NPY_I4, nf, c->face_elem, "index", "the element each boundary face belongs to");
    put1(o, "boundary_face_local", NPY_I4, nf, flocal, "index", "the face of that element (conventions.boundary_face_local)");
    if (c->face_tri) put1(o, "boundary_face_stl_triangle", NPY_I4, nf, c->face_tri, "index", "the STL triangle each boundary face maps to (conventions)");
    put1(o, "times_s", NPY_F8, no, c->times, "s", "the stored times");
    if (c->T) put2(o, "temperature_k", NPY_F8, no, nn, c->T, "K", "nodal temperature at each stored time");
    if (c->has_mech) {
        put3(o, "displacement_m", NPY_F8, no, nn, 3, c->mech_u, "m", "nodal displacement at each stored time");
        put2(o, "von_mises_nodal_average_pa", NPY_F8, no, nn, c->mech_vm, "Pa", "von Mises stress of the nodal-average tensor at each stored time");
        if (c->mech_stress)
            put3(o, "stress_nodal_average_pa", NPY_F8, no, nn, 6, c->mech_stress, "Pa", "nodal-average stress tensor at each stored time, Voigt order xx yy zz xy yz zx");
    }
    if (c->velocity) put2(o, "velocity_m_s", NPY_F8, nn, 3, c->velocity, "m/s", "the steady flow of a conjugate heat transfer run (zero outside the fluid)");
    if (c->elem_birth) put1(o, "element_birth_index", NPY_I4, ne, c->elem_birth, "stored time index", "first stored time at which the element exists, -1 never");
    if (c->elem_death) put1(o, "element_death_index", NPY_I4, ne, c->elem_death, "stored time index", "first stored time at which the element no longer exists, -1 never");
    if (c->elem_group) put1(o, "element_group", NPY_I4, ne, group, "code", "0 part, 1 support, 2 plate");
}

bool thermal_export_npz(const ThermalCase *c, const char *path, char *err, size_t errlen) {
    size_t ne = (size_t)c->nelems, nf = (size_t)c->nfaces;
    int32_t *vtk = filled(ne, c->elem_type == SOLID_ELEM_TET10 ? 24 : (c->elem_type == SOLID_ELEM_TET4 ? 10 : 12));
    int32_t *body = widen_s8(c->elem_body, ne), *flocal = widen_u8(c->face_local, nf);
    int32_t *group = c->elem_group ? widen_u8(c->elem_group, ne) : NULL;
    if (!vtk || !body || !flocal || (c->elem_group && !group)) {
        free(vtk), free(body), free(flocal), free(group);
        snprintf(err, errlen, "out of memory exporting %zu elements", ne);
        return false;
    }
    Out count = {.counting = true};
    thermal_members(&count, c, vtk, body, flocal, group);
    put_sets(&count, c->set, c->nsets, NULL);
    if (!enough_space(path, count.bytes, err, errlen)) {
        free(vtk), free(body), free(flocal), free(group);
        return false;
    }
    Out o = {.arrays = json_array()};
    o.w = npz_open(path, err, errlen);
    if (!o.w) {
        json_free(o.arrays);
        free(vtk), free(body), free(flocal), free(group);
        return false;
    }
    JsonValue *meta = json_object();
    json_set_string(meta, "format", "openphysicsai-results-npz");
    json_set_int(meta, "format_version", 1);
    json_set_string(meta, "job_id", c->job_id);
    json_set_string(meta, "kind",
                    c->elem_birth ? "fff_print" : (c->settings.cht ? "conjugate_heat_transfer" : (c->has_mech ? "thermomechanical" : "transient_thermal")));
    json_set_string(meta, "element_type", c->elem_type == SOLID_ELEM_TET10 ? "tet10" : (c->elem_type == SOLID_ELEM_TET4 ? "tet4" : "hex8"));
    json_set_int(meta, "nodes_per_element", tc_npe(c));
    json_set_string(meta, "mesh_hash", c->mesh_hash);
    json_set(meta, "times_s", json_numbers(c->times, (size_t)c->noutputs));
    JsonValue *u = json_set_object(meta, "units");
    json_set_string(u, "length", "m"), json_set_string(u, "stress", "Pa"), json_set_string(u, "temperature", "K"), json_set_string(u, "time", "s");
    json_set(meta, "conventions", conventions(c->elem_type));
    JsonValue *bn = json_set_array(meta, "bodies");
    for (int b = 0; b < c->nbodies; b++) json_push(bn, json_string(c->body_name[b]));
    /* the results file keeps no material names: only what it stores goes into the archive, so that every session
     * writes the same bytes */
    json_set_string(meta, "materials", "element_material indexes the material records listed as materials_resolved in the run's spec.json");
    JsonValue *absent = json_set_array(meta, "not_stored");
    json_push(absent, json_string("Gauss-point stresses and reactions: a transient run stores nodal fields only"));
    if (c->has_mech && !c->mech_stress)
        json_push(absent, json_string("the stress tensor: this run stored displacement and von Mises only (a print or build, a result written before "
                                      "2026-10-08, or more stored times than the memory guard allows)"));
    if (!c->face_tri) json_push(absent, json_string("boundary_face_stl_triangle: the mesh did not come from the project mesh, or the result predates it"));
    thermal_members(&o, c, vtk, body, flocal, group);
    put_sets(&o, c->set, c->nsets, meta);
    free(vtk), free(body), free(flocal), free(group);
    return finish(&o, meta, path, err, errlen);
}
