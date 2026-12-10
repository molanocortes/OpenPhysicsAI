/* results_select.c - selections on a stored result (GOALS.md G22 item 4): the set recorded with the run, or a selection
 * made after the run mapped onto the job's mesh at query time, with the mapping static_model.c and thermal_model.c use
 * when they record a set (selection_mesh_faces, then the sorted unique nodes of those faces). */
#include "../fem/hex8.h"
#include "../fem/tet.h"
#include "ops_internal.h"
#include "selection.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int cmp_int(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

/* sorted, unique nodes of boundary faces of the result mesh: corners (and TET10 mid-edge nodes) of each face */
static int faces_to_nodes(const ResultMesh *rm, const int *faces, int nf, int **out) {
    int per = rm->elem_type == SOLID_ELEM_TET10 ? 6 : (rm->elem_type == SOLID_ELEM_TET4 ? 3 : 4);
    int *nodes = malloc((size_t)(nf > 0 ? per * nf : 1) * sizeof(int));
    *out = nodes;
    if (!nodes) return -1;
    int k = 0;
    for (int i = 0; i < nf; i++) {
        int e = rm->face_elem[faces[i]], lf = rm->face_local[faces[i]];
        const int *en = rm->conn + (size_t)rm->npe * e;
        if (!rm->elem_type) {
            for (int q = 0; q < 4; q++) nodes[k++] = en[HEX8_FACE_NODES[lf][q]];
            continue;
        }
        for (int q = 0; q < 3; q++) nodes[k++] = en[TET_FACE[lf][q]];
        if (rm->elem_type == SOLID_ELEM_TET10)
            for (int q = 0; q < 3; q++) nodes[k++] = en[TET10_FACE_MID[lf][q]];
    }
    qsort(nodes, (size_t)k, sizeof(int), cmp_int);
    int u = 0;
    for (int i = 0; i < k; i++)
        if (!u || nodes[i] != nodes[u - 1]) nodes[u++] = nodes[i];
    return u;
}

typedef enum { MAP_OK, MAP_NO_PROJECT, MAP_NO_SELECTION, MAP_STALE, MAP_NO_MESH, MAP_OTHER_MESH, MAP_DIFFERENT_FACES, MAP_EMPTY, MAP_OOM } MapStatus;

/* the current selection `name` of the open project on the result mesh, when the project's current mesh is that mesh */
static MapStatus map_current(Engine *e, const ResultMesh *rm, const char *name, int **faces, int *nfaces, char *why, size_t cap) {
    *faces = NULL, *nfaces = 0;
    why[0] = 0;
    MapStatus st = MAP_OK;
    engine_lock(e);
    Project *p = engine_project_locked(e);
    Selection *sel = p ? project_selection(p, name) : NULL;
    char reason[300];
    if (!p) st = MAP_NO_PROJECT;
    else if (!sel) st = MAP_NO_SELECTION;
    else if (sel->stale) st = MAP_STALE, snprintf(why, cap, "%s", sel->stale_reason);
    else if (!project_mesh_current_any(p, reason, sizeof reason)) st = MAP_NO_MESH, snprintf(why, cap, "%s", reason);
    else if (strcmp(p->mesh.hash, rm->mesh_hash)) st = MAP_OTHER_MESH, snprintf(why, cap, "%s", p->mesh.hash);
    else {
        /* the same hash must mean the same boundary faces: the face numbers below index both meshes */
        const HexMesh *hm = &p->mesh.hm;
        if (hm->nelems != rm->nelems || hm->nfaces != rm->nfaces || hm->elem_type != rm->elem_type ||
            memcmp(hm->face_elem, rm->face_elem, (size_t)rm->nfaces * sizeof(int)) || memcmp(hm->face_local, rm->face_local, (size_t)rm->nfaces))
            st = MAP_DIFFERENT_FACES;
        else {
            int n = selection_mesh_faces(p, sel, NULL, 0, NULL);
            int *f = n > 0 ? malloc((size_t)n * sizeof(int)) : NULL;
            if (n <= 0) st = MAP_EMPTY;
            else if (!f) st = MAP_OOM;
            else {
                selection_mesh_faces(p, sel, f, n, NULL);
                *faces = f, *nfaces = n;
            }
        }
    }
    engine_unlock(e);
    return st;
}

bool results_set_find(Engine *e, const ResultMesh *rm, const char *job_id, const char *name, ResultSet *rs, OpResult *res) {
    memset(rs, 0, sizeof *rs);
    const SaSet *rec = NULL;
    for (int i = 0; i < rm->nsets; i++)
        if (!strcmp(rm->sets[i].name, name)) rec = &rm->sets[i];
    int *faces = NULL, nf = 0;
    char why[400];
    MapStatus st = map_current(e, rm, name, &faces, &nf, why, sizeof why);
    if (rec) {
        rs->set = rec;
        snprintf(rs->source, sizeof rs->source, "recorded with the run");
        if (st == MAP_OK && (nf != rec->nfaces || memcmp(faces, rec->faces, (size_t)nf * sizeof(int))))
            snprintf(rs->note, sizeof rs->note,
                     "selection '%s' was changed after the run: the %d mesh faces recorded with the run are used; the current definition maps to %d "
                     "faces (create it under another name to query it)",
                     name, rec->nfaces, nf);
        free(faces);
        return true;
    }
    switch (st) {
    case MAP_OK: break;
    case MAP_NO_PROJECT:
        op_fail(res, NV_ERR_NOT_FOUND, "open the project the job ran in (project_open) and generate its mesh to query a selection made after the run",
                "selection '%s' was not recorded with job '%s', and no project is open to map it", name, job_id);
        return false;
    case MAP_NO_SELECTION:
        op_fail(res, NV_ERR_NOT_FOUND, "selection_list shows the project's selections; the job's own are listed in its summary",
                "no selection '%s' in the open project, and none was recorded with job '%s'", name, job_id);
        return false;
    case MAP_STALE:
        op_fail(res, NV_ERR_STALE_REFERENCE, "redefine the selection on the current geometry (selection_create with replace: true)",
                "selection '%s' is stale: %s", name, why);
        return false;
    case MAP_NO_MESH:
        op_fail(res, NV_ERR_PRECONDITION,
                "generate the mesh (mesh_generate with the stored settings reproduces the mesh the job ran on), then query again",
                "selection '%s' was made after job '%s' ran and is mapped onto the job's mesh through the project's current mesh, which is not "
                "available: %s",
                name, job_id, why);
        return false;
    case MAP_OTHER_MESH:
        op_fail(res, NV_ERR_STALE_REFERENCE,
                "regenerate the mesh the job ran on (its settings are in the job's spec.json), or run the analysis again on the current mesh",
                "selection '%s' was made after the run, and the project's current mesh (hash %.12s...) is not the mesh job '%s' ran on (hash %.12s...)",
                name, why, job_id, rm->mesh_hash);
        op_fail_detail(res, "job_mesh_hash", json_string(rm->mesh_hash));
        op_fail_detail(res, "current_mesh_hash", json_string(why));
        return false;
    case MAP_DIFFERENT_FACES:
        op_fail(res, NV_ERR_STALE_REFERENCE, "run the analysis again on the current mesh",
                "the project's current mesh carries the hash of the mesh of job '%s' but different boundary faces (generated by another version "
                "of the mesher?): selection '%s' cannot be mapped onto the job's mesh",
                job_id, name);
        return false;
    case MAP_EMPTY:
        op_fail(res, NV_ERR_NOT_FOUND, "refine the mesh or check that the selection lies on a meshed body",
                "selection '%s' maps to no boundary face of the mesh of job '%s'", name, job_id);
        return false;
    case MAP_OOM:
        op_fail(res, NV_ERR_RESOURCE_LIMIT, NULL, "out of memory mapping selection '%s'", name);
        return false;
    }
    int *nodes = NULL;
    int nn = faces_to_nodes(rm, faces, nf, &nodes);
    if (nn < 0) {
        free(faces);
        op_fail(res, NV_ERR_RESOURCE_LIMIT, NULL, "out of memory mapping selection '%s'", name);
        return false;
    }
    snprintf(rs->owned.name, sizeof rs->owned.name, "%s", name);
    rs->owned.faces = faces, rs->owned.nfaces = nf;
    rs->owned.nodes = nodes, rs->owned.nnodes = nn;
    rs->set = &rs->owned;
    rs->mapped = true;
    snprintf(rs->source, sizeof rs->source, "made after the run, mapped onto the job's mesh now");
    return true;
}

void results_set_free(ResultSet *rs) {
    if (rs->mapped) free(rs->owned.faces), free(rs->owned.nodes);
    memset(rs, 0, sizeof *rs);
}
