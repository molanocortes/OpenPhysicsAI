/* lpbf_build.c - the inherent-strain LPBF build as an engine analysis (see lpbf_build.h) */
#include "lpbf_build.h"

#include "../fem/hex8.h"
#include "../geom/hexmesh.h"

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../core/errors.h"
#include "../core/paths.h"
#include "../core/sha256.h"
#include "matlib.h"
#include "static_analysis.h"

static void issue(JsonValue *arr, NvErr code, const char *hint, const char *fmt, ...) __attribute__((format(printf, 4, 5)));
static void issue(JsonValue *arr, NvErr code, const char *hint, const char *fmt, ...) {
    char msg[1024];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof msg, fmt, ap);
    va_end(ap);
    if (arr) json_push(arr, nv_error_json(code, hint, "%s", msg));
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

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static void *dup_mem(const void *p, size_t n) {
    void *q = malloc(n ? n : 1);
    if (q && p && n) memcpy(q, p, n);
    return q;
}

/* ------------------------------------------------------------------------------------------------ build */

/* Supports, the simplest defensible kind: every voxel column below a part element, down to the plate at z = 0, that
 * is not part becomes support (group 1). The part's own voxel grid is extended downward; where the part stands above
 * the plate by a distance that is not a whole number of elements, the lowest support layer ends exactly at z = 0.
 * Returns the number of support elements added, or -1 when memory runs out. The arrays of the case grow in place. */
/* The flat downward faces of the STL, rasterised onto the voxel columns: for each column, the heights at which a face
 * flatter than the critical angle lies over it. A triangle marks every column whose centre it covers, and the column of
 * its centroid, so a triangle smaller than a column is not lost. */
typedef struct Overhangs {
    int *start;  /* ncolumns + 1 */
    double *z;   /* heights (m) */
    int faces, on_part, steep;
} Overhangs;

static bool overhangs_build(const Body *b, const double lo[3], const double h[3], const int dim[3], double crit, Overhangs *ov) {
    memset(ov, 0, sizeof *ov);
    size_t ncol = (size_t)dim[0] * (size_t)dim[1];
    int *cnt = calloc(ncol + 1, sizeof(int));
    if (!cnt) return false;
    double cmin = cos(crit);
    for (int pass = 0; pass < 2; pass++) {
        for (int t = 0; t < b->surf.nt; t++) {
            const double *n = b->build_normal + 3 * (size_t)t;
            if (!(-n[2] > cmin)) continue; /* not a downward face flatter than the angle */
            const double *A = b->build_v + 3 * (size_t)b->surf.tri[3 * t], *B = b->build_v + 3 * (size_t)b->surf.tri[3 * t + 1],
                         *C = b->build_v + 3 * (size_t)b->surf.tri[3 * t + 2];
            double xmin = fmin(A[0], fmin(B[0], C[0])), xmax = fmax(A[0], fmax(B[0], C[0]));
            double ymin = fmin(A[1], fmin(B[1], C[1])), ymax = fmax(A[1], fmax(B[1], C[1]));
            int i0 = (int)floor((xmin - lo[0]) / h[0]), i1 = (int)floor((xmax - lo[0]) / h[0]);
            int j0 = (int)floor((ymin - lo[1]) / h[1]), j1 = (int)floor((ymax - lo[1]) / h[1]);
            double den = (B[1] - C[1]) * (A[0] - C[0]) + (C[0] - B[0]) * (A[1] - C[1]);
            int ic = (int)floor(((A[0] + B[0] + C[0]) / 3 - lo[0]) / h[0]), jc = (int)floor(((A[1] + B[1] + C[1]) / 3 - lo[1]) / h[1]);
            for (int j = j0; j <= j1; j++)
                for (int i = i0; i <= i1; i++) {
                    if (i < 0 || j < 0 || i >= dim[0] || j >= dim[1]) continue;
                    double px = lo[0] + (i + 0.5) * h[0], py = lo[1] + (j + 0.5) * h[1], z;
                    bool in = false;
                    if (fabs(den) > 1e-30) {
                        double l1 = ((B[1] - C[1]) * (px - C[0]) + (C[0] - B[0]) * (py - C[1])) / den;
                        double l2 = ((C[1] - A[1]) * (px - C[0]) + (A[0] - C[0]) * (py - C[1])) / den;
                        in = l1 >= -1e-9 && l2 >= -1e-9 && 1 - l1 - l2 >= -1e-9;
                        z = l1 * A[2] + l2 * B[2] + (1 - l1 - l2) * C[2];
                    }
                    if (!in && (i != ic || j != jc)) continue;
                    if (!in) z = (A[2] + B[2] + C[2]) / 3;
                    size_t col = (size_t)j * (size_t)dim[0] + (size_t)i;
                    if (pass == 0) cnt[col + 1]++;
                    else ov->z[cnt[col]++] = z;
                }
        }
        if (pass == 0) {
            for (size_t k = 0; k < ncol; k++) cnt[k + 1] += cnt[k];
            ov->start = malloc((ncol + 1) * sizeof(int));
            ov->z = malloc((size_t)(cnt[ncol] ? cnt[ncol] : 1) * sizeof(double));
            if (!ov->start || !ov->z) {
                free(cnt), free(ov->start), free(ov->z);
                return false;
            }
            memcpy(ov->start, cnt, (ncol + 1) * sizeof(int));
        }
    }
    free(cnt);
    return true;
}

static int add_supports(ThermalCase *c, const Body *part_body, double crit, bool on_part_too, double offset, int *dropped,
                        Overhangs *ovout) {
    size_t ne = (size_t)c->nelems, nn = (size_t)c->nnodes;
    double h[3] = {c->h[0], c->h[1], c->h[2]}, lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
    for (size_t n = 0; n < nn; n++)
        for (int k = 0; k < 3; k++) lo[k] = fmin(lo[k], c->xyz[3 * n + (size_t)k]), hi[k] = fmax(hi[k], c->xyz[3 * n + (size_t)k]);
    int dim[3];
    for (int k = 0; k < 3; k++) dim[k] = (int)lround((hi[k] - lo[k]) / h[k]);
    /* levels below the part: nb of them, the lowest one ending at z = 0 */
    int nb = lo[2] > 1e-6 * h[2] ? (int)ceil(lo[2] / h[2] - 1e-6) : 0;
    int nzt = dim[2] + nb; /* levels in the extended grid, level q = k + nb */
    size_t ncell = (size_t)dim[0] * (size_t)dim[1] * (size_t)nzt;
    unsigned char *cell = calloc(ncell ? ncell : 1, 1); /* 1 part, 2 support */
    if (!cell) return -1;
    Overhangs ovs, *ov = NULL;
    if (part_body && crit > 0) {
        /* the columns in the overhang table index the part's own grid (without the levels below it) */
        if (!overhangs_build(part_body, lo, h, dim, crit, &ovs)) {
            free(cell);
            return -1;
        }
        ov = &ovs;
    }
#define CELL(i, j, q) cell[((size_t)(q) * (size_t)dim[1] + (size_t)(j)) * (size_t)dim[0] + (size_t)(i)]
    int pattern[8][3]; /* the corner order of the mesher's hex8, read off element 0, so new elements match it */
    {
        double c0[3] = {INFINITY, INFINITY, INFINITY};
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++) c0[k] = fmin(c0[k], c->xyz[3 * (size_t)c->conn[(size_t)a] + (size_t)k]);
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++)
                pattern[a][k] = (int)lround((c->xyz[3 * (size_t)c->conn[(size_t)a] + (size_t)k] - c0[k]) / h[k]);
    }
    for (size_t e = 0; e < ne; e++) {
        double m[3] = {INFINITY, INFINITY, INFINITY};
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++) m[k] = fmin(m[k], c->xyz[3 * (size_t)c->conn[8 * e + (size_t)a] + (size_t)k]);
        int i = (int)lround((m[0] - lo[0]) / h[0]), j = (int)lround((m[1] - lo[1]) / h[1]), q = (int)lround((m[2] - lo[2]) / h[2]) + nb;
        if (i >= 0 && i < dim[0] && j >= 0 && j < dim[1] && q >= 0 && q < nzt) CELL(i, j, q) = 1;
    }
    int nsup = 0;
    if (!ov) { /* wave 4: every column under a part voxel, down to the plate or the part below */
        for (int j = 0; j < dim[1]; j++)
            for (int i = 0; i < dim[0]; i++)
                for (int q = 1; q < nzt; q++)
                    if (CELL(i, j, q) == 1 && CELL(i, j, q - 1) == 0)
                        for (int r = q - 1; r >= 0 && CELL(i, j, r) == 0; r--) CELL(i, j, r) = 2, nsup++;
    } else {
        /* the overhang rule: a downward voxel face gets support only where a face of the STL flatter than the critical
         * angle lies over it (within one and a half voxels in z), and only when the column below reaches the plate
         * through empty space: a column that would land on the part, which is what the inside of a closed channel
         * does, gets none */
        for (int j = 0; j < dim[1]; j++)
            for (int i = 0; i < dim[0]; i++)
                for (int q = 1; q < nzt; q++) {
                    if (CELL(i, j, q) != 1 || CELL(i, j, q - 1) != 0) continue;
                    double zf = q == nb ? lo[2] : lo[2] + (q - nb) * h[2]; /* the face's height */
                    bool flat = false;
                    for (int t = ov->start[(size_t)j * (size_t)dim[0] + (size_t)i]; t < ov->start[(size_t)j * (size_t)dim[0] + (size_t)i + 1] && !flat; t++)
                        flat = fabs(ov->z[t] - zf) <= 1.5 * h[2];
                    if (!flat) {
                        ov->steep++;
                        continue;
                    }
                    int r = q - 1;
                    while (r >= 0 && CELL(i, j, r) == 0) r--;
                    if (r >= 0) { /* it would stand on the part */
                        ov->on_part++;
                        if (!on_part_too) continue;
                    }
                    /* the offset: a column that would come within it of a part wall at any of its levels is not built */
                    int R = offset > 0 ? (int)ceil(offset / h[0] - 1e-9) : 0;
                    bool near = false;
                    for (int w = q - 1; w > r && R > 0 && !near; w--)
                        for (int dj = -R; dj <= R && !near; dj++)
                            for (int di = -R; di <= R && !near; di++) {
                                int ii = i + di, jj = j + dj;
                                near = ii >= 0 && ii < dim[0] && jj >= 0 && jj < dim[1] && CELL(ii, jj, w) == 1;
                            }
                    if (near) {
                        (*dropped)++;
                        continue;
                    }
                    ov->faces++;
                    for (int w = q - 1; w > r; w--) CELL(i, j, w) = 2, nsup++;
                }
    }
    if (ov) {
        *ovout = *ov;
        free(ov->start), free(ov->z);
        ovout->start = NULL, ovout->z = NULL;
    }
    if (!nsup) {
        free(cell);
        return 0;
    }
    /* nodes: the existing ones keyed by their grid point, new ones appended */
    size_t npt = (size_t)(dim[0] + 1) * (size_t)(dim[1] + 1) * (size_t)(nzt + 1);
    int *node_at = malloc(npt * sizeof(int));
    if (!node_at) {
        free(cell);
        return -1;
    }
    for (size_t i = 0; i < npt; i++) node_at[i] = -1;
#define PT(i, j, q) node_at[((size_t)(q) * (size_t)(dim[1] + 1) + (size_t)(j)) * (size_t)(dim[0] + 1) + (size_t)(i)]
    for (size_t n = 0; n < nn; n++) {
        int i = (int)lround((c->xyz[3 * n] - lo[0]) / h[0]), j = (int)lround((c->xyz[3 * n + 1] - lo[1]) / h[1]);
        int q = (int)lround((c->xyz[3 * n + 2] - lo[2]) / h[2]) + nb;
        if (i >= 0 && i <= dim[0] && j >= 0 && j <= dim[1] && q >= 0 && q <= nzt) PT(i, j, q) = (int)n;
    }
    size_t cap_n = nn + (size_t)nsup * 4 + 64, cap_e = ne + (size_t)nsup;
    double *xyz = realloc(c->xyz, 3 * cap_n * sizeof(double));
    if (xyz) c->xyz = xyz;
    int *conn = realloc(c->conn, 8 * cap_e * sizeof(int));
    if (conn) c->conn = conn;
    int *mat = realloc(c->elem_mat, cap_e * sizeof(int));
    if (mat) c->elem_mat = mat;
    signed char *body = realloc(c->elem_body, cap_e);
    if (body) c->elem_body = body;
    double *src = realloc(c->elem_source, cap_e * sizeof(double));
    if (src) c->elem_source = src;
    int *birth = realloc(c->elem_birth, cap_e * sizeof(int));
    if (birth) c->elem_birth = birth;
    int *death = realloc(c->elem_death, cap_e * sizeof(int));
    if (death) c->elem_death = death;
    unsigned char *group = realloc(c->elem_group, cap_e);
    if (group) c->elem_group = group;
    unsigned char *fixed = realloc(c->fixed, cap_n);
    if (fixed) c->fixed = fixed;
    double *fixed_T = realloc(c->fixed_T, cap_n * sizeof(double));
    if (fixed_T) c->fixed_T = fixed_T;
    if (!xyz || !conn || !mat || !body || !src || !birth || !death || !group || !fixed || !fixed_T) {
        free(cell), free(node_at);
        return -1;
    }
    size_t n_now = nn, e_now = ne;
    for (int q = 0; q < nzt; q++)
        for (int j = 0; j < dim[1]; j++)
            for (int i = 0; i < dim[0]; i++) {
                if (CELL(i, j, q) != 2) continue;
                int corner[8];
                for (int a = 0; a < 8; a++) {
                    int pi = i + pattern[a][0], pj = j + pattern[a][1], pq = q + pattern[a][2];
                    int nd = PT(pi, pj, pq);
                    if (nd < 0) {
                        if (n_now >= cap_n) {
                            cap_n *= 2;
                            double *x2 = realloc(c->xyz, 3 * cap_n * sizeof(double));
                            unsigned char *f2 = realloc(c->fixed, cap_n);
                            double *t2 = realloc(c->fixed_T, cap_n * sizeof(double));
                            if (x2) c->xyz = x2;
                            if (f2) c->fixed = f2;
                            if (t2) c->fixed_T = t2;
                            if (!x2 || !f2 || !t2) {
                                free(cell), free(node_at);
                                return -1;
                            }
                        }
                        nd = (int)n_now++;
                        c->xyz[3 * (size_t)nd] = lo[0] + pi * h[0];
                        c->xyz[3 * (size_t)nd + 1] = lo[1] + pj * h[1];
                        c->xyz[3 * (size_t)nd + 2] = pq == 0 ? 0.0 : lo[2] + (pq - nb) * h[2]; /* the lowest plane is the plate */
                        c->fixed[nd] = 0, c->fixed_T[nd] = 0;
                        PT(pi, pj, pq) = nd;
                    }
                    corner[a] = nd;
                }
                memcpy(c->conn + 8 * e_now, corner, sizeof corner);
                c->elem_mat[e_now] = 0, c->elem_body[e_now] = 0, c->elem_source[e_now] = 0;
                c->elem_birth[e_now] = -1, c->elem_death[e_now] = -1, c->elem_group[e_now] = 1;
                e_now++;
            }
#undef PT
#undef CELL
    free(cell), free(node_at);
    c->nnodes = (int)n_now, c->nelems = (int)e_now, c->nmesh_nodes = (int)n_now;
    return nsup;
}

/* Replace the case's uniform voxel mesh by its adaptive coarsening (docs/contracts/adaptive-mesh.md). Parts and supports
 * coarsen among themselves; the cut band and anything else never does. Every per-element array follows the element's
 * parent voxel, the plate constraint follows the nodes, and the boundary faces are recomputed (a face shared with a
 * coarser neighbour counts as boundary here, which only matters for drawing: it is inside the part). */
static int cmp_face4(const void *a, const void *b) {
    const int *x = a, *y = b;
    for (int k = 0; k < 4; k++)
        if (x[k] != y[k]) return x[k] < y[k] ? -1 : 1;
    return 0;
}

static bool coarsen_case(LpbfCase *lc, JsonValue *errors) {
    ThermalCase *c = &lc->c;
    int max_level = 0;
    while (max_level < 6 && ldexp(c->h[0], max_level + 1) <= lc->s.max_element_size * (1 + 1e-9)) max_level++;
    lc->uniform_elements = c->nelems;
    if (max_level == 0) return true;
    size_t ne = (size_t)c->nelems;
    unsigned char *kind = malloc(ne);
    if (!kind) goto oom;
    for (size_t e = 0; e < ne; e++) kind[e] = c->elem_group[e] <= 1 ? c->elem_group[e] : 255;
    HexCoarsened H;
    char err[256];
    bool ok = hexmesh_coarsen_xy(c->xyz, c->nnodes, c->conn, c->nelems, c->h, kind, max_level,
                                 lc->s.fine_band > 0 ? lc->s.fine_band : 2, &H, err, sizeof err);
    free(kind);
    if (!ok) {
        issue(errors, NV_ERR_INTERNAL, NULL, "the adaptive mesh could not be built: %s", err);
        return false;
    }
    int neo = H.nelems, nno = H.nnodes;
    int *mat = malloc((size_t)neo * sizeof(int)), *birth = malloc((size_t)neo * sizeof(int)), *death = malloc((size_t)neo * sizeof(int));
    signed char *body = malloc((size_t)neo);
    unsigned char *group = malloc((size_t)neo), *fixed = calloc((size_t)nno, 1);
    double *src = calloc((size_t)neo, sizeof(double)), *fixed_T = calloc((size_t)nno, sizeof(double));
    int *faces = malloc((size_t)neo * 6 * 6 * sizeof(int)); /* sorted 4 nodes, element, local face */
    if (!mat || !birth || !death || !body || !group || !fixed || !src || !fixed_T || !faces) {
        free(mat), free(birth), free(death), free(body), free(group), free(fixed), free(src), free(fixed_T), free(faces);
        hexmesh_coarsened_free(&H);
        goto oom;
    }
    for (int e = 0; e < neo; e++) {
        int pe = H.parent[e];
        mat[e] = c->elem_mat[pe], body[e] = c->elem_body[pe], group[e] = c->elem_group[pe];
        birth[e] = death[e] = -1;
        lc->coarse_levels[H.level[e] < 8 ? H.level[e] : 7]++;
    }
    for (int n = 0; n < c->nnodes; n++)
        if (H.node_of_input[n] >= 0) fixed[H.node_of_input[n]] = c->fixed[n];
    for (int i = 0; i < c->nsets; i++) { /* node sets follow the nodes; face sets no longer mean anything */
        int k = 0;
        for (int j = 0; j < c->set[i].nnodes; j++)
            if (H.node_of_input[c->set[i].nodes[j]] >= 0) c->set[i].nodes[k++] = H.node_of_input[c->set[i].nodes[j]];
        c->set[i].nnodes = k, c->set[i].nfaces = 0;
    }
    /* boundary faces: the faces that no other element shares */
    int nf = 0;
    for (int e = 0; e < neo; e++)
        for (int f = 0; f < 6; f++) {
            int *r = faces + 6 * (size_t)nf++;
            for (int a = 0; a < 4; a++) r[a] = H.conn[8 * (size_t)e + HEX8_FACE_NODES[f][a]];
            for (int a = 1; a < 4; a++) /* sort the four */
                for (int b = a; b > 0 && r[b - 1] > r[b]; b--) {
                    int t = r[b];
                    r[b] = r[b - 1], r[b - 1] = t;
                }
            r[4] = e, r[5] = f;
        }
    qsort(faces, (size_t)nf, 6 * sizeof(int), cmp_face4);
    int nb = 0;
    for (int i = 0; i < nf;) {
        int j = i + 1;
        while (j < nf && !cmp_face4(faces + 6 * (size_t)i, faces + 6 * (size_t)j)) j++;
        if (j - i == 1) nb++;
        i = j;
    }
    int *face_elem = malloc((size_t)(nb ? nb : 1) * sizeof(int));
    unsigned char *face_local = malloc((size_t)(nb ? nb : 1));
    if (!face_elem || !face_local) {
        free(face_elem), free(face_local), free(mat), free(birth), free(death), free(body), free(group), free(fixed), free(src),
            free(fixed_T), free(faces);
        hexmesh_coarsened_free(&H);
        goto oom;
    }
    nb = 0;
    for (int i = 0; i < nf;) {
        int j = i + 1;
        while (j < nf && !cmp_face4(faces + 6 * (size_t)i, faces + 6 * (size_t)j)) j++;
        if (j - i == 1) face_elem[nb] = faces[6 * (size_t)i + 4], face_local[nb] = (unsigned char)faces[6 * (size_t)i + 5], nb++;
        i = j;
    }
    free(faces);
    free(c->xyz), free(c->conn), free(c->elem_mat), free(c->elem_body), free(c->elem_source), free(c->elem_birth),
        free(c->elem_death), free(c->elem_group), free(c->fixed), free(c->fixed_T), free(c->face_elem), free(c->face_local);
    c->xyz = H.xyz, c->conn = H.conn, H.xyz = NULL, H.conn = NULL;
    c->elem_mat = mat, c->elem_body = body, c->elem_source = src, c->elem_birth = birth, c->elem_death = death;
    c->elem_group = group, c->fixed = fixed, c->fixed_T = fixed_T, c->face_elem = face_elem, c->face_local = face_local;
    c->nnodes = c->nmesh_nodes = nno, c->nelems = neo, c->nfaces = nb;
    c->nhang = H.nhang;
    c->hang_node = H.hang_node, c->hang_nmaster = H.hang_nmaster, c->hang_master = H.hang_master;
    c->hang_owner = H.hang_owner, c->hang_weight = H.hang_weight;
    H.hang_node = H.hang_nmaster = H.hang_master = H.hang_owner = NULL, H.hang_weight = NULL;
    hexmesh_coarsened_free(&H);
    lc->part_elements = lc->support_elements = 0;
    for (int e = 0; e < neo; e++)
        lc->part_elements += c->elem_group[e] != 1 && c->elem_group[e] != 5, lc->support_elements += c->elem_group[e] == 1 || c->elem_group[e] == 5;
    return true;
oom:
    issue(errors, NV_ERR_INTERNAL, NULL, "out of memory building the adaptive mesh");
    return false;
}

/* The homogenised properties of every support element, from its depth below the part it carries
 * (docs/contracts/supports.md section 2). Elements in the same depth band (and, for cones, under the same support
 * height) share one unit-cell solve. Fills the elements' stiffness scale, the support volume and contact area, and the
 * bands for the result. Runs on the final mesh (after coarsening, which never merges supports). */
static bool support_properties(ThermalCase *c, const LpbfSettings *s, LpbfCase *lc, JsonValue *errors, JsonValue *warnings) {
    const SupportSpec *sp = &s->support;
    size_t ne = (size_t)c->nelems, nn = (size_t)c->nnodes;
    double h[3] = {c->h[0], c->h[1], c->h[2]}, lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
    for (size_t n = 0; n < nn; n++)
        for (int k = 0; k < 3; k++) lo[k] = fmin(lo[k], c->xyz[3 * n + (size_t)k]), hi[k] = fmax(hi[k], c->xyz[3 * n + (size_t)k]);
    int dim[3];
    for (int k = 0; k < 3; k++) dim[k] = (int)lround((hi[k] - lo[k]) / h[k]);
    size_t ncell = (size_t)dim[0] * (size_t)dim[1] * (size_t)dim[2];
    unsigned char *part = calloc(ncell ? ncell : 1, 1);
    int *band_of = malloc(ne * sizeof(int));
    enum { MAXB = 8192 };
    struct Band { double d0, d1, height; int n; SupportCellProps p; } *band = calloc(MAXB, sizeof *band);
    c->elem_stiff_scale = malloc(ne * sizeof(double));
    free(c->support_top);
    unsigned char *top = c->support_top = calloc(ne ? ne : 1, 1); /* the interface elements (supports.md section 6) */
    if (!part || !band_of || !band || !c->elem_stiff_scale || !top) {
        free(part), free(band_of), free(band);
        issue(errors, NV_ERR_INTERNAL, NULL, "out of memory for the support properties");
        return false;
    }
#define PCELL(i, j, k) part[((size_t)(k) * (size_t)dim[1] + (size_t)(j)) * (size_t)dim[0] + (size_t)(i)]
    double bmin[3], bmax[3];
    for (size_t e = 0; e < ne; e++) {
        c->elem_stiff_scale[e] = 1.0, band_of[e] = -1;
        if (c->elem_group[e] == 1 || c->elem_group[e] == 5) continue;
        for (int k = 0; k < 3; k++) bmin[k] = INFINITY, bmax[k] = -INFINITY;
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++) {
                double x = c->xyz[3 * (size_t)c->conn[8 * e + (size_t)a] + (size_t)k];
                bmin[k] = fmin(bmin[k], x), bmax[k] = fmax(bmax[k], x);
            }
        int i0 = (int)lround((bmin[0] - lo[0]) / h[0]), i1 = (int)lround((bmax[0] - lo[0]) / h[0]);
        int j0 = (int)lround((bmin[1] - lo[1]) / h[1]), j1 = (int)lround((bmax[1] - lo[1]) / h[1]);
        int k0 = (int)lround((bmin[2] - lo[2]) / h[2]), k1 = (int)lround((bmax[2] - lo[2]) / h[2]);
        for (int k = k0; k < k1; k++)
            for (int j = j0; j < j1; j++)
                for (int i = i0; i < i1; i++) PCELL(i, j, k) = 1;
    }
    /* the fraction of the supported face the support touches: its section just below the part */
    double contact = 0, P = support_pitch(sp);
    if (sp->type == SUPPORT_HOMOGENEOUS) contact = s->support_fraction;
    else {
        int m = 256, hit = 0;
        for (int b = 0; b < m; b++)
            for (int a = 0; a < m; a++) hit += support_occupied(sp, (a + 0.5) * P / m, (b + 0.5) * P / m, 1e-9 * P);
        contact = hit / (double)(m * m);
    }
    int nb = 0;
    double tolz = 1e-6 * h[2], footprint = h[0] * h[1], faces_area = 0;
    for (size_t e = 0; e < ne; e++) {
        if (c->elem_group[e] != 1 && c->elem_group[e] != 5) continue;
        for (int k = 0; k < 3; k++) bmin[k] = INFINITY, bmax[k] = -INFINITY;
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++) {
                double x = c->xyz[3 * (size_t)c->conn[8 * e + (size_t)a] + (size_t)k];
                bmin[k] = fmin(bmin[k], x), bmax[k] = fmax(bmax[k], x);
            }
        int i = (int)floor((0.5 * (bmin[0] + bmax[0]) - lo[0]) / h[0]), j = (int)floor((0.5 * (bmin[1] + bmax[1]) - lo[1]) / h[1]);
        int k = (int)lround((bmax[2] - lo[2]) / h[2]);
        while (k < dim[2] && !PCELL(i, j, k)) k++;
        double zf = k < dim[2] ? lo[2] + k * h[2] : bmax[2]; /* the underside of the part this column carries */
        double d0 = fmax(0, zf - bmax[2]), d1 = zf - bmin[2];
        bool bulk = sp->type == SUPPORT_HOMOGENEOUS || sp->type == SUPPORT_LATTICE ||
                    (support_prismatic(sp) && d0 >= sp->tooth_height - tolz);
        double height = sp->type == SUPPORT_CONE ? zf : 0;
        double key0 = bulk ? -1 : d0, key1 = bulk ? -1 : d1;
        int b = 0;
        while (b < nb && !(fabs(band[b].d0 - key0) < tolz && fabs(band[b].d1 - key1) < tolz && fabs(band[b].height - height) < tolz)) b++;
        if (b == nb) {
            if (nb == MAXB) {
                free(part), free(band_of), free(band);
                issue(errors, NV_ERR_UNSUPPORTED, "use fewer layers or a prismatic support type",
                      "the supports need more than %d distinct unit-cell solves", MAXB);
                return false;
            }
            band[nb].d0 = key0, band[nb].d1 = key1, band[nb].height = height, nb++;
        }
        band[b].n++;
        band_of[e] = b;
        if (d0 < tolz) faces_area += footprint, top[e] = 1;
    }
#undef PCELL
    char err[256];
    for (int b = 0; b < nb; b++) {
        SupportSpec one = *sp;
        if (sp->type == SUPPORT_CONE) one.height = band[b].height;
        /* a bulk band is solved below the tooth band, where its section no longer changes */
        double below = sp->tooth_height > 0 ? sp->tooth_height : 0;
        if (!support_cell_solve(&one, band[b].d0 < 0 ? below : band[b].d0, band[b].d1 < 0 ? below + h[2] : band[b].d1, s->nu, 0, &band[b].p, err,
                                sizeof err)) {
            free(part), free(band_of), free(band);
            issue(errors, NV_ERR_PRECONDITION, "check the support parameters", "the %s support's unit cell cannot be solved: %s",
                  support_type_name(sp->type), err);
            return false;
        }
    }
    double rho = sp->type == SUPPORT_HOMOGENEOUS ? 1.0 : sp->relative_density, vol = 0;
    int weak = 0;
    /* the heat model's view of every band: conductivity fractions x y z, capacity and stiffness fraction */
    free(c->support_band_props);
    c->support_band_props = malloc(6 * (size_t)nb * sizeof(double));
    if (!c->support_band_props) {
        free(part), free(band_of), free(band);
        issue(errors, NV_ERR_INTERNAL, NULL, "out of memory for the support bands");
        return false;
    }
    c->support_nbands = nb;
    free(c->support_band_area_z);
    c->support_band_area_z = malloc((size_t)(nb ? nb : 1) * sizeof(double));
    if (!c->support_band_area_z) {
        free(part), free(band_of), free(band);
        issue(errors, NV_ERR_INTERNAL, NULL, "out of memory for the support bands");
        return false;
    }
    for (int b = 0; b < nb; b++) c->support_band_area_z[b] = band[b].p.area_z;
    for (int b = 0; b < nb; b++) {
        const SupportCellProps *pr = &band[b].p;
        double *q = c->support_band_props + 6 * (size_t)b;
        q[0] = fmax(pr->cond_x * rho, 1e-6), q[1] = fmax(pr->cond_y * rho, 1e-6), q[2] = fmax(pr->cond_z * rho, 1e-6);
        q[3] = fmax(pr->solid_fraction * rho, 1e-6), q[4] = fmax(pr->stiff_z * rho, 1e-6), q[5] = pr->surface_per_volume;
    }
    /* typed supports carry their full orthotropic matrix, one per band: E x the cell's matrix x the relative density */
    bool aniso = sp->type != SUPPORT_HOMOGENEOUS;
    if (aniso) {
        c->elem_D_of = malloc(ne * sizeof(int)), c->support_D = malloc(36 * (size_t)nb * sizeof(double));
        if (!c->elem_D_of || !c->support_D) {
            free(part), free(band_of), free(band);
            issue(errors, NV_ERR_INTERNAL, NULL, "out of memory for the support matrices");
            return false;
        }
        c->support_nD = nb;
        for (int b = 0; b < nb; b++) {
            double Diso[6][6];
            isotropic_D(s->E, s->nu, Diso);
            /* the pattern's own matrix plus a millionth of the solid's: parallel walls carry nothing across their gaps
             * and nothing in shear across them, and a singular element matrix has no stiffness to condense */
            for (int a = 0; a < 36; a++)
                c->support_D[36 * (size_t)b + (size_t)a] = s->E * band[b].p.C[a] * rho + 1e-6 * Diso[a / 6][a % 6];
        }
        for (size_t e = 0; e < ne; e++) c->elem_D_of[e] = band_of[e];
    }
    free(c->elem_band);
    c->elem_band = malloc(ne * sizeof(int));
    if (c->elem_band) memcpy(c->elem_band, band_of, ne * sizeof(int));
    for (size_t e = 0; e < ne; e++) {
        if (band_of[e] < 0) continue;
        const SupportCellProps *pr = &band[band_of[e]].p;
        double f = pr->stiff_z * rho;
        if (f < 1e-6) f = 1e-6, weak++; /* a slab whose pieces carry nothing vertically keeps a trace, so no node floats */
        c->elem_stiff_scale[e] = f;
        vol += footprint * h[2] * pr->solid_fraction * rho;
    }
    if (weak)
        json_push(warnings, nv_error_json(NV_ERR_PRECONDITION, NULL,
                                          "%d support elements lie in a band whose unit cell carries no vertical load; they keep "
                                          "1e-6 of the solid's stiffness", weak));
    lc->support_volume = vol;
    lc->support_contact_fraction = contact;
    lc->support_contact_area = faces_area * contact;
    lc->support_bands_total = nb;
    /* the most populated bands for the result */
    lc->support_nband = 0;
    for (int pick = 0; pick < 24 && pick < nb; pick++) {
        int best = -1;
        for (int b = 0; b < nb; b++)
            if (band[b].n > 0 && (best < 0 || band[b].n > band[best].n)) best = b;
        if (best < 0) break;
        lc->support_band[pick].d0 = band[best].d0, lc->support_band[pick].d1 = band[best].d1;
        lc->support_band[pick].height = band[best].height, lc->support_band[pick].elements = band[best].n;
        lc->support_band[pick].index = best;
        lc->support_band[pick].p = band[best].p;
        lc->support_nband++;
        band[best].n = -band[best].n; /* taken */
    }
    free(part), free(band_of), free(band);
    return true;
}

/* The supports of the LPBF generator applied to another voxel case (the FFF print): generation under the overhangs
 * of body with the support fields of s, then homogenisation. stats receives the counts, volume, contact and bands. */
int lpbf_supports_apply(Project *p, ThermalCase *c, const LpbfSettings *s, LpbfCase *stats, JsonValue *errors, JsonValue *warnings) {
    Overhangs ov = {0};
    const Body *body = s->support_rule != 1 ? project_body(p, s->body[0] ? s->body : NULL) : NULL;
    int nsup = add_supports(c, body, s->support_rule != 1 ? s->support_angle : 0, s->support_rule == 2, s->support_offset,
                            &stats->support_columns_offset, &ov);
    stats->support_faces = ov.faces, stats->support_faces_on_part = ov.on_part, stats->support_faces_steep = ov.steep;
    if (nsup < 0) {
        issue(errors, NV_ERR_INTERNAL, NULL, "out of memory generating the supports");
        return -1;
    }
    stats->support_elements = nsup;
    if (nsup > 0 && !support_properties(c, s, stats, errors, warnings)) return -1;
    return nsup;
}

/* ------------------------------------------------------------------------------------------------ the library strain */

/* A library strain used outside what it was fitted on is allowed and said: another material, another simulation layer,
 * another element size, plasticity where it was fitted elastic (docs/contracts/lpbf-build.md section 15) */
static void strain_applicability(const LpbfCase *lc, JsonValue *arr) {
    const JsonValue *en = lc->s.strain_library[0] ? lpbf_strain_entry(lc->s.strain_library) : NULL;
    if (!en) return;
    const char *id = lc->s.strain_library;
    const JsonValue *mids = json_get(en, "material_ids");
    bool same = false;
    for (size_t i = 0; i < json_len(mids); i++) same |= json_str(json_at(mids, i)) && !strcmp(json_str(json_at(mids, i)), lc->material_id);
    const JsonValue *tb = json_get(en, "tested_blind");
    if (!same)
        warn(arr, "LIBRARY_STRAIN_OTHER_MATERIAL", "the library strain '%s' was fitted on %s; the body is '%s'. A strain does not carry "
             "between alloys, machines and layer thicknesses; what this one did on a build it was not fitted to: %s",
             id, json_get_str(en, "alloy", "?"), lc->material_id, json_get_str(tb, "result", "never tested"));
    const JsonValue *fw = json_get(en, "fitted_with");
    double lay = json_get_num(fw, "simulation_layer_mm", NAN), el = json_get_num(fw, "element_size_mm", NAN);
    if (isfinite(lay) && !lc->s.whole_part && fabs(1e3 * lc->s.layer_thickness - lay) > 1e-6 * lay)
        warn(arr, "LIBRARY_STRAIN_OTHER_LAYER", "the library strain '%s' was fitted with a %.4g mm simulation layer; this build lumps %.4g mm. "
             "An inherent strain is fitted together with its layer lumping, so expect a different answer", id, lay, 1e3 * lc->s.layer_thickness);
    if (isfinite(el) && fabs(1e3 * lc->c.h[0] - el) > 1e-6 * el)
        warn(arr, "LIBRARY_STRAIN_OTHER_MESH", "the library strain '%s' was fitted on %.4g mm elements; this mesh has %.4g mm", id, el, 1e3 * lc->c.h[0]);
    if (lc->s.yield_stress > 0 && strstr(json_get_str(fw, "mechanics", ""), "elastic"))
        warn(arr, "LIBRARY_STRAIN_OTHER_MECHANICS", "the library strain '%s' was fitted with an elastic build; this build has plasticity, "
             "so the same strain gives less distortion where the part yields", id);
}

/* ------------------------------------------------------------------------------- the scan strategy (section 21) */

bool lpbf_strain_general(const LpbfSettings *s) { return s->scan_frame || s->angle_given || s->has_shear; }

double lpbf_plate_angle(const LpbfSettings *s) { return s->angle_given ? s->plate_angle : (s->orientation ? 90.0 : 0.0); }

/* the layer of every element, by its centroid height at the layer positions over the simulation layer thickness: the
 * arithmetic lpbf_build_once has always used */
int lpbf_layer_assign(const LpbfCase *lc, int *layer_of) {
    const ThermalCase *c = &lc->c;
    const double *lxyz = lc->layer_xyz ? lc->layer_xyz : c->xyz; /* the positions that decide the layers */
    double zmin = INFINITY;
    for (int n = 0; n < c->nnodes; n++) zmin = fmin(zmin, lxyz[3 * n + 2]);
    int layers = 0;
    for (size_t e = 0; e < (size_t)c->nelems; e++) {
        double zc = 0;
        for (int a = 0; a < 8; a++) zc += lxyz[3 * (size_t)c->conn[8 * e + (size_t)a] + 2] / 8;
        layer_of[e] = lc->s.whole_part ? 0 : (int)floor((zc - zmin) / lc->s.layer_thickness);
        if (layer_of[e] < 0) layer_of[e] = 0;
        if (layer_of[e] + 1 > layers) layers = layer_of[e] + 1;
    }
    return layers;
}

/* the printed layers a part is tall: those whose mid-height zmin + (j + 1/2) tp lies in [zmin, zmax) of its nodes at their
 * layer positions, as item 4 counts them (a double, so that a printed layer far too thin gives a huge or infinite count
 * rather than an overflow); section 21 (e) bounds it by LPBF_SCAN_MAX_PRINTED_LAYERS */
static double printed_layer_total(const LpbfCase *lc) {
    const ThermalCase *c = &lc->c;
    const double *lxyz = lc->layer_xyz ? lc->layer_xyz : c->xyz;
    double zmin = INFINITY, zmax = -INFINITY, tp = lc->s.scan.printed_layer;
    for (int n = 0; n < c->nnodes; n++) zmin = fmin(zmin, lxyz[3 * n + 2]), zmax = fmax(zmax, lxyz[3 * n + 2]);
    if (!(zmax > zmin)) return 0;
    double r = (zmax - zmin) / tp;
    return isfinite(r) ? ceil(r - 0.5 - 1e-9) : INFINITY;
}

bool lpbf_strain_layers(const LpbfCase *lc, const int *layer_of, int layers, double *eps6, long *first, int *count, char *err,
                        size_t errlen) {
    const ThermalCase *c = &lc->c;
    const LpbfSettings *s = &lc->s;
    double phi = lpbf_plate_angle(s);
    for (int k = 0; k < layers; k++) first[k] = -1, count[k] = 0;
    memset(eps6, 0, 6 * (size_t)layers * sizeof(double));
    if (!s->scan_frame) { /* one machine-frame tensor, turned onto the model axes by the plate angle */
        double E[6] = {s->eps[0], s->eps[1], s->eps[2], s->eps_shear[0], s->eps_shear[1], s->eps_shear[2]}, m[6];
        lpbf_rotate_z(E, -phi, m);
        for (int k = 0; k < layers; k++) memcpy(eps6 + 6 * (size_t)k, m, sizeof m);
        return true;
    }
    const double *lxyz = lc->layer_xyz ? lc->layer_xyz : c->xyz;
    double zmin = INFINITY, tp = s->scan.printed_layer;
    double total = printed_layer_total(lc);
    if (!(tp > 0) || !(total <= (double)LPBF_SCAN_MAX_PRINTED_LAYERS)) { /* section 21 (e), before any allocation */
        snprintf(err, errlen, "the part is %.6g printed layers of %.4g mm tall, more than the %ld a build lumps", total, 1e3 * tp,
                 LPBF_SCAN_MAX_PRINTED_LAYERS);
        return false;
    }
    for (int n = 0; n < c->nnodes; n++) zmin = fmin(zmin, lxyz[3 * n + 2]);
    double *lo = malloc((size_t)(layers > 0 ? layers : 1) * sizeof(double)), *hi = malloc((size_t)(layers > 0 ? layers : 1) * sizeof(double));
    if (!lo || !hi) {
        free(lo), free(hi);
        snprintf(err, errlen, "out of memory for the layers' strains");
        return false;
    }
    for (int k = 0; k < layers; k++) lo[k] = INFINITY, hi[k] = -INFINITY;
    for (size_t e = 0; e < (size_t)c->nelems; e++) { /* the height each layer's elements span */
        int k = layer_of[e];
        if (k < 0 || k >= layers) continue;
        for (int a = 0; a < 8; a++) {
            double z = lxyz[3 * (size_t)c->conn[8 * e + (size_t)a] + 2];
            lo[k] = fmin(lo[k], z), hi[k] = fmax(hi[k], z);
        }
    }
    bool ok = true;
    double *theta = NULL;
    long cap = 0;
    for (int k = 0; ok && k < layers; k++) {
        if (!(hi[k] > lo[k])) continue; /* no element in this layer */
        /* the printed layers whose mid-height zmin + (j + 1/2) tp lies in [lo, hi); a mid-height within 1e-9 printed
         * layers of a boundary counts for the upper layer */
        long j0 = (long)ceil((lo[k] - zmin) / tp - 0.5 - 1e-9), j1 = (long)ceil((hi[k] - zmin) / tp - 0.5 - 1e-9);
        if (j0 < 0) j0 = 0;
        if (j1 <= j0) {
            snprintf(err, errlen, "simulation layer %d (z %.4g to %.4g mm) lumps no printed layer of %.4g mm: the printed layer is thicker "
                     "than the layer's elements", k + 1, 1e3 * (lo[k] - zmin), 1e3 * (hi[k] - zmin), 1e3 * tp);
            ok = false;
            break;
        }
        long n = j1 - j0;
        if (n > cap) {
            double *g = realloc(theta, (size_t)n * sizeof(double));
            if (!g) {
                snprintf(err, errlen, "out of memory for the layers' strains");
                ok = false;
                break;
            }
            theta = g, cap = n;
        }
        for (long j = 0; j < n; j++) theta[j] = lpbf_scan_angle(&s->scan, j0 + j);
        lpbf_scan_mean(s->eps[0], s->eps[1], s->eps[2], theta, (int)n, phi, eps6 + 6 * (size_t)k);
        first[k] = j0, count[k] = (int)n;
    }
    free(theta), free(lo), free(hi);
    return ok;
}

/* the tensors of every layer of the case as built, or NULL with err (the caller frees all three) */
static double *strain_table(const LpbfCase *lc, int **layer_of_out, int *layers_out, long **first, int **count, char *err, size_t errlen) {
    size_t ne = (size_t)lc->c.nelems;
    int *layer_of = malloc((ne ? ne : 1) * sizeof(int));
    if (!layer_of) {
        snprintf(err, errlen, "out of memory for the layers' strains");
        return NULL;
    }
    int layers = lpbf_layer_assign(lc, layer_of);
    size_t L = (size_t)(layers > 0 ? layers : 1);
    double *eps6 = malloc(6 * L * sizeof(double));
    long *fi = malloc(L * sizeof(long));
    int *ct = malloc(L * sizeof(int));
    if (!eps6 || !fi || !ct || !lpbf_strain_layers(lc, layer_of, layers, eps6, fi, ct, err, errlen)) {
        if (!eps6 || !fi || !ct) snprintf(err, errlen, "out of memory for the layers' strains");
        free(layer_of), free(eps6), free(fi), free(ct);
        return NULL;
    }
    if (layer_of_out) *layer_of_out = layer_of;
    else free(layer_of);
    *layers_out = layers, *first = fi, *count = ct;
    return eps6;
}

/* the scan strategy's check before any job: the printed layer is not thicker than the elements, the part is at most
 * LPBF_SCAN_MAX_PRINTED_LAYERS printed layers tall, and every layer lumps a printed layer (section 21) */
static bool scan_check(LpbfCase *lc, JsonValue *errors) {
    const LpbfSettings *s = &lc->s;
    if (!s->scan_frame) return true;
    double h = lc->c.h[2];
    if (s->scan.printed_layer > h * (1 + 1e-9)) {
        issue(errors, NV_ERR_PRECONDITION, "mesh with elements at least as tall as the printed layer, or check scan_strategy.printed_layer",
              "the printed layer of %.4g mm is thicker than the elements of %.4g mm: a row of elements could lump no printed layer",
              1e3 * s->scan.printed_layer, 1e3 * h);
        return false;
    }
    double total = printed_layer_total(lc);
    if (!(total <= (double)LPBF_SCAN_MAX_PRINTED_LAYERS)) { /* section 21 (e): before any lump is formed */
        issue(errors, NV_ERR_INVALID_PARAMS, "check scan_strategy.printed_layer.thickness and its unit",
              "scan_strategy.printed_layer.thickness of %.4g mm makes the part %.6g printed layers tall, more than the %ld a build lumps",
              1e3 * s->scan.printed_layer, total, LPBF_SCAN_MAX_PRINTED_LAYERS);
        return false;
    }
    char err[256] = "";
    int layers = 0, *count = NULL;
    long *first = NULL;
    double *eps6 = strain_table(lc, NULL, &layers, &first, &count, err, sizeof err);
    if (!eps6) {
        issue(errors, NV_ERR_PRECONDITION, "check scan_strategy.printed_layer against the mesh", "%s", err);
        return false;
    }
    free(eps6), free(first), free(count);
    return true;
}

/* ------------------------------------------------------------------------------------------------ the material */

/* the provenance words of the material library and of requests, mapped onto the engine's four values; the word itself is
 * what the result reports */
static Provenance prov_from_word(const char *w) {
    if (!strcmp(w, "published") || !strcmp(w, "measured") || !strcmp(w, "user_supplied")) return PROV_USER;
    if (!strcmp(w, "demonstration") || !strcmp(w, "assumed")) return PROV_INFERRED;
    int pv = provenance_from_name(w);
    return pv < 0 ? PROV_INFERRED : (Provenance)pv;
}

/* The material assigned to the body (static_model_build has evaluated its E and nu at 20 degC into m->mat[0]) gives the
 * elastic constants and, when plasticity asks for it, the yield strength and hardening. A value given with the request
 * must agree with it (E within 1e-6 relative, nu within 1e-6), else the build is refused naming both
 * (docs/contracts/lpbf-build.md section 15). */
static bool resolve_material(Project *p, LpbfCase *lc, const StaticModel *m, JsonValue *errors) {
    LpbfSettings *s = &lc->s;
    lc->material_yield = lc->material_hardening = NAN;
    lc->material_yield_along = lc->material_yield_across = NAN;
    lc->material_yield_note[0] = lc->material_yield_dir_source[0] = 0;
    if (m->nmat < 1) {
        issue(errors, NV_ERR_PRECONDITION, "assign a material with material_assign (materials_list shows them)", "the body has no material");
        return false;
    }
    snprintf(lc->material_id, sizeof lc->material_id, "%s", m->mat_id[0]);
    snprintf(lc->material_status, sizeof lc->material_status, "%s", m->mat_status[0]);
    MaterialRecord rec;
    char err[300];
    const JsonValue *ej = NULL, *yj = NULL, *hj = NULL;
    if (material_lookup(p->user_materials, m->mat_id[0], &rec, err, sizeof err)) {
        snprintf(lc->material_name, sizeof lc->material_name, "%s", rec.name);
        lc->material_yield = mat_eval(&rec.prop[MATP_YIELD], 293.15);
        lc->material_hardening = mat_eval(&rec.prop[MATP_HARDENING], 293.15);
        ej = json_get(rec.json, "youngs_modulus_pa"), yj = json_get(rec.json, "yield_strength_pa"), hj = json_get(rec.json, "hardening_modulus_pa");
        snprintf(lc->material_source, sizeof lc->material_source, "%s", json_get_str(ej, "source", json_get_str(rec.json, "provenance", "")));
        snprintf(lc->material_yield_source, sizeof lc->material_yield_source, "%s", json_get_str(yj, "source", ""));
        snprintf(lc->material_yield_note, sizeof lc->material_yield_note, "%s", json_get_str(yj, "note", ""));
        /* the directional pair, used only when the record states both (section 22.2) */
        double ya = mat_eval(&rec.prop[MATP_YIELD_ALONG], 293.15), yc = mat_eval(&rec.prop[MATP_YIELD_ACROSS], 293.15);
        if (isfinite(ya) && ya > 0 && isfinite(yc) && yc > 0) {
            lc->material_yield_along = ya, lc->material_yield_across = yc;
            snprintf(lc->material_yield_dir_source, sizeof lc->material_yield_dir_source, "%s",
                     json_get_str(json_get(rec.json, "yield_strength_across_layers_pa"), "source", ""));
        }
    }
    double Em = m->mat[0].E, num = m->mat[0].nu;
    if (s->material_E_given && fabs(s->E - Em) > 1e-6 * fabs(Em)) {
        issue(errors, NV_ERR_PRECONDITION, "leave material out to build with the assigned material, or assign the material you mean with material_assign",
              "material.youngs_modulus %.6g MPa conflicts with the material '%s' assigned to the body (%.6g MPa at 20 degC)",
              s->E / 1e6, lc->material_id, Em / 1e6);
        return false;
    }
    if (s->material_nu_given && fabs(s->nu - num) > 1e-6) {
        issue(errors, NV_ERR_PRECONDITION, "leave material out to build with the assigned material, or assign the material you mean with material_assign",
              "material.poissons_ratio %.6g conflicts with the material '%s' assigned to the body (%.6g at 20 degC)", s->nu, lc->material_id, num);
        return false;
    }
    if (!s->material_E_given) s->E = Em;
    if (!s->material_nu_given) s->nu = num;
    if (!s->material_E_given && !s->material_nu_given) {
        snprintf(s->prov_text[1], sizeof s->prov_text[1], "%s", json_get_str(ej, "provenance", lc->material_status));
        s->material_provenance = prov_from_word(s->prov_text[1]);
    }
    if (s->yield_from_material) {
        if (!isfinite(lc->material_yield) || !(lc->material_yield > 0)) {
            issue(errors, NV_ERR_PRECONDITION, "give plasticity.yield_strength with its provenance and source, or assign a material that states yield_strength_pa",
                  "plasticity was asked for without a yield strength, and the material '%s' states none", lc->material_id);
            return false;
        }
        s->yield_stress = lc->material_yield;
        if (!s->hardening_given) s->hardening = isfinite(lc->material_hardening) ? lc->material_hardening : 0;
        snprintf(s->plastic_prov_text, sizeof s->plastic_prov_text, "%s", json_get_str(yj, "provenance", lc->material_status));
        s->plastic_provenance = prov_from_word(s->plastic_prov_text);
        snprintf(s->plastic_source, sizeof s->plastic_source, "the material '%s' assigned to the body: yield_strength_pa%s", lc->material_id,
                 s->hardening_given ? "" : (isfinite(lc->material_hardening) ? " and hardening_modulus_pa" : ", no hardening stated (perfectly plastic)"));
        (void)hj;
    }
    return true;
}

static int mark_islands(ThermalCase *c);

/* The refusals of the service stage that the case decides before any solve (docs/contracts/lpbf-build.md section 19):
 * an adaptive mesh, conditions the build's solver cannot take, supports that stay on, a condition on what the cut or the
 * support removal takes away, and no load. The groups are those of the built case (supports 1, the cut 3 and 5); the
 * islands are found as the support removal and the service stage find them, on a copy. */
static bool service_check(LpbfCase *lc, JsonValue *errors) {
    ThermalCase *c = &lc->c;
    const StaticModel *m = &c->mech;
    const LpbfSettings *s = &lc->s;
    if (s->max_element_size > c->h[0] * (1 + 1e-9)) {
        issue(errors, NV_ERR_UNSUPPORTED, "leave adaptive_mesh out to load the part in service",
              "the service stage is not available with adaptive_mesh: it releases the plate's forces and mounts the part on held "
              "components, which the hanging nodes of the adaptive mesh do not take");
        return false;
    }
    for (int b = 0; b < m->nbc; b++) {
        const SaBcInfo *bi = &m->bc[b];
        if (bi->sliding || bi->kind == BC_COUPLED || bi->kind == BC_CYCLIC) {
            issue(errors, NV_ERR_UNSUPPORTED, "hold the part with fixed or displacement conditions of zero, or frictionless supports normal to an axis",
                  "the service stage takes held components only: '%s' is a %s condition%s", bi->name, bc_kind_name(bi->kind),
                  bi->sliding ? " on a surface not normal to x, y or z (held in rotated frames)" : "");
            return false;
        }
    }
    for (int n = 0; n < m->nnodes && m->fixed && m->fixed_value; n++)
        for (int k = 0; k < 3; k++)
            if (m->fixed[3 * (size_t)n + (size_t)k] && m->fixed_value[3 * (size_t)n + (size_t)k] != 0) {
                int b = m->node_bc ? m->node_bc[n] : -1;
                issue(errors, NV_ERR_UNSUPPORTED, "give the load as a force, traction or pressure",
                      "the service stage takes held components only: '%s' prescribes a displacement of %.4g mm",
                      b >= 0 && b < m->nbc ? m->bc[b].name : "a condition", 1e3 * m->fixed_value[3 * (size_t)n + (size_t)k]);
                return false;
            }
    if (s->supports && lc->support_elements > 0 && !s->remove_supports) {
        issue(errors, NV_ERR_PRECONDITION, "give supports.remove true (the default with a cut)",
              "the service stage loads the part without its supports, and supports.remove is false");
        return false;
    }
    /* the elements the part will not have in service: the cut's (3, 5), the supports (1), and what is then not joined to
     * the part across faces (4, found on a copy of the groups exactly as mark_islands finds the islands at the removal) */
    size_t ne = (size_t)c->nelems, nn = (size_t)c->nnodes;
    unsigned char *keep = malloc(ne ? ne : 1), *used = calloc(nn ? nn : 1, 1);
    bool ok = keep && used;
    if (!ok) issue(errors, NV_ERR_INTERNAL, NULL, "out of memory checking the service conditions");
    if (ok) {
        memcpy(keep, c->elem_group, ne);
        if (mark_islands(c) < 0) ok = false, issue(errors, NV_ERR_INTERNAL, NULL, "out of memory checking the service conditions");
    }
    for (size_t e = 0; ok && e < ne; e++)
        if (c->elem_group[e] == 0)
            for (int a = 0; a < 8; a++) used[c->conn[8 * e + (size_t)a]] = 1;
    for (int b = 0; ok && b < m->nbc; b++) {
        const SaBcInfo *bi = &m->bc[b];
        if (!bi->selection[0] || bc_is_thermal(bi->kind) || bi->kind == BC_GRAVITY) continue;
        const SaSet *set = NULL;
        for (int q = 0; q < m->nsets && !set; q++)
            if (!strcmp(m->set[q].name, bi->selection)) set = &m->set[q];
        if (!set) continue; /* the nodes are checked below */
        int bad = 0, why = 0;
        for (int q = 0; q < set->nfaces; q++) {
            int f = set->faces[q], e = f >= 0 && f < m->nfaces ? m->face_elem[f] : -1;
            int g = e >= 0 && e < c->nelems ? c->elem_group[e] : 0;
            if (g != 0) bad++, why = why ? why : g;
        }
        if (bad) {
            const char *what = why == 3 ? "the cut removes (the kerf)"
                             : why == 5 ? "the cut removes (supports in the kerf)"
                             : why == 1 ? "the support removal takes away (an explicit support region)"
                                        : "are not joined to the part once the cut and the support removal have gone (an island, or a stub "
                                          "the cut leaves on the plate)";
            issue(errors, NV_ERR_PRECONDITION, "apply the condition to a selection on the part as it is used",
                  "the service stage cannot apply '%s': %s%d of the %d faces of its selection '%s' belong to elements that %s, a surface the "
                  "part no longer has in service", bi->name, bad == set->nfaces ? "all " : "", bad, set->nfaces, bi->selection, what);
            ok = false;
        }
    }
    for (int n = 0; ok && n < m->nnodes && n < c->nnodes; n++) {
        bool held = m->fixed && (m->fixed[3 * (size_t)n] || m->fixed[3 * (size_t)n + 1] || m->fixed[3 * (size_t)n + 2]);
        bool loaded = m->nodal_force && (m->nodal_force[3 * (size_t)n] != 0 || m->nodal_force[3 * (size_t)n + 1] != 0 || m->nodal_force[3 * (size_t)n + 2] != 0);
        if ((held || loaded) && !used[n]) {
            int b = held && m->node_bc ? m->node_bc[n] : -1;
            issue(errors, NV_ERR_PRECONDITION, "apply the condition to a selection or a point on the part as it is used",
                  "the service stage cannot apply %s%s%s: the %s node at (%.4g, %.4g, %.4g) mm lies on no element the part keeps once the "
                  "cut and the support removal have gone", b >= 0 && b < m->nbc ? "'" : "a load", b >= 0 && b < m->nbc ? m->bc[b].name : "",
                  b >= 0 && b < m->nbc ? "'" : "", held ? "held" : "loaded", 1e3 * c->xyz[3 * (size_t)n], 1e3 * c->xyz[3 * (size_t)n + 1],
                  1e3 * c->xyz[3 * (size_t)n + 2]);
            ok = false;
        }
    }
    if (keep) memcpy(c->elem_group, keep, ne);
    free(keep), free(used);
    if (!ok) return false;
    bool load = m->gravity[0] != 0 || m->gravity[1] != 0 || m->gravity[2] != 0;
    for (size_t i = 0; !load && m->nodal_force && i < 3 * (size_t)m->nnodes; i++) load = m->nodal_force[i] != 0;
    if (!load) {
        issue(errors, NV_ERR_PRECONDITION, "apply a force, traction, pressure or gravity condition with boundary_apply",
              "the service stage needs a load, and the project has none (no force, traction, pressure or gravity)");
        return false;
    }
    return true;
}

bool lpbf_case_build(Project *p, const LpbfSettings *s, LpbfCase **out, JsonValue *errors, JsonValue *warnings) {
    *out = NULL;
    char why[256];
    if (!project_mesh_current(p, why, sizeof why)) {
        issue(errors, NV_ERR_PRECONDITION, "run mesh_generate again, then start the build", "the mesh is stale: %s", why);
        return false;
    }
    if (s->strain_provenance == PROV_COUNT) {
        char ids[512];
        lpbf_strain_ids(ids, sizeof ids);
        issue(errors, NV_ERR_PRECONDITION, ids,
              "no inherent strain with a provenance was given: it is a calibration of one material on one machine, "
              "not a material property. Take one from the library with inherent_strain {\"library\": \"<id>\"} (the "
              "ids are in the hint; each entry says what it was fitted on), give exx, eyy, ezz with a provenance "
              "(user, inferred or calibrated) and a source, or fit one with lpbf_calibrate on a printed and measured "
              "test part");
        return false;
    }
    if ((s->material_E_given || s->material_nu_given) && s->material_provenance == PROV_COUNT) {
        issue(errors, NV_ERR_PRECONDITION, "give material.provenance, or leave material out to use the assigned material",
              "the elastic constants given with the request carry no provenance");
        return false;
    }
    if (s->has_cut && s->cut_provenance == PROV_COUNT) {
        issue(errors, NV_ERR_PRECONDITION, "give cut.provenance; a cut height and kerf that no source states are assumed",
              "the cut carries no provenance");
        return false;
    }
    if (!(s->layer_thickness > 0)) {
        issue(errors, NV_ERR_INVALID_PARAMS, NULL, "layer_thickness_sim must be positive");
        return false;
    }
    LpbfCase *lc = calloc(1, sizeof *lc);
    if (!lc) {
        issue(errors, NV_ERR_INTERNAL, NULL, "out of memory");
        return false;
    }
    lc->s = *s;
    ThermalCase *c = &lc->c;
    StaticSettings sset = {s->formulation, s->solver, s->pcg_tol, 293.15, 0};
    JsonValue *build_errors = json_array();
    if (!static_model_build(p, &sset, &c->mech, build_errors, warnings)) {
        bool only_supports = json_len(build_errors) > 0; /* the plate holds the part; the builder cannot know that */
        for (size_t i = 0; i < json_len(build_errors); i++)
            only_supports &= !strcmp(json_get_str(json_at(build_errors, i), "code", ""), "INSUFFICIENT_CONSTRAINTS");
        if (!only_supports || s->service) {
            /* the service stage holds the part where the project holds it (section 19): without supports, or with supports
             * that leave a rigid-body motion, it cannot run, although the build alone could */
            if (only_supports)
                issue(errors, NV_ERR_INSUFFICIENT_CONSTRAINTS, json_get_str(json_at(build_errors, 0), "hint", NULL),
                      "the service stage needs the part held as it is used, and the project's supports do not hold it: %s",
                      json_get_str(json_at(build_errors, 0), "message", ""));
            for (size_t i = 0; i < json_len(build_errors); i++) json_push(errors, json_clone(json_at(build_errors, i)));
            json_free(build_errors);
            static_model_free(&c->mech);
            free(lc);
            return false;
        }
    }
    json_free(build_errors);
    c->has_mech = true;
    StaticModel *m = &c->mech;
    bool ok = true;
    if (m->nbodies != 1) {
        issue(errors, NV_ERR_UNSUPPORTED, "build one part at a time", "the mesh holds %d bodies; the build model builds one part on the plate", m->nbodies);
        ok = false;
    }
    if (ok && !resolve_material(p, lc, m, errors)) ok = false;
    /* the part must rest on the plate (z = 0) */
    double zmin = INFINITY, zmax = -INFINITY, xmax = -INFINITY, xmin = INFINITY;
    for (int n = 0; n < m->nnodes; n++) {
        zmin = fmin(zmin, m->xyz[3 * n + 2]), zmax = fmax(zmax, m->xyz[3 * n + 2]);
        xmax = fmax(xmax, m->xyz[3 * n]), xmin = fmin(xmin, m->xyz[3 * n]);
    }
    double tol = 1e-6 * fmax(zmax - zmin, 1e-3);
    if (ok && !s->supports && fabs(zmin) > 0.6 * m->h[2] + tol) {
        issue(errors, NV_ERR_PRECONDITION, "place the part on the plate with geometry_place (z_offset 0)",
              "the meshed part starts %.2f mm above the build plate (z = 0): it is not attached to it", 1e3 * zmin);
        ok = false;
    }
    if (!ok) {
        static_model_free(&c->mech);
        free(lc);
        return false;
    }
    size_t nn = (size_t)m->nnodes, ne = (size_t)m->nelems, nf = (size_t)m->nfaces;
    c->nnodes = m->nnodes, c->nelems = m->nelems, c->nfaces = m->nfaces, c->nmesh_nodes = m->nnodes;
    c->no_temperature = true;
    c->xyz = dup_mem(m->xyz, 3 * nn * sizeof(double));
    c->conn = dup_mem(m->conn, 8 * ne * sizeof(int));
    c->elem_mat = dup_mem(m->elem_mat, ne * sizeof(int));
    c->elem_body = dup_mem(m->elem_body, ne);
    c->face_elem = dup_mem(m->face_elem, nf * sizeof(int));
    c->face_local = dup_mem(m->face_local, nf);
    c->fixed = calloc(nn, 1);
    c->fixed_T = calloc(nn, sizeof(double));
    c->elem_source = calloc(ne, sizeof(double));
    c->elem_birth = malloc(ne * sizeof(int));
    c->elem_death = malloc(ne * sizeof(int));
    c->elem_group = calloc(ne, 1);
    if (!c->xyz || !c->conn || !c->elem_mat || !c->elem_body || !c->face_elem || !c->face_local || !c->fixed || !c->fixed_T || !c->elem_source ||
        !c->elem_birth || !c->elem_death || !c->elem_group) {
        issue(errors, NV_ERR_INTERNAL, NULL, "out of memory building the LPBF case");
        thermal_case_free(lc);
        return false;
    }
    for (size_t e = 0; e < ne; e++) c->elem_birth[e] = -1, c->elem_death[e] = -1;
    memcpy(c->h, m->h, sizeof c->h);
    lc->part_elements = (int)ne;
    if (s->supports) {
        if (zmin < -tol) {
            issue(errors, NV_ERR_PRECONDITION, "place the part at or above the plate with geometry_place",
                  "the part reaches %.2f mm below the build plate", -1e3 * zmin);
            thermal_case_free(lc);
            return false;
        }
        if (s->support_height >= 0 && fabs(zmin - s->support_height) > fmax(tol, 1e-3 * c->h[2])) {
            issue(errors, NV_ERR_PRECONDITION, "place the part with geometry_place (z_offset) and run mesh_generate again",
                  "supports.height_above_plate is %.3f mm, and the meshed part stands %.3f mm above the plate",
                  1e3 * s->support_height, 1e3 * zmin);
            thermal_case_free(lc);
            return false;
        }
        Overhangs ov = {0};
        int nsup = 0;
        if (s->support.type == SUPPORT_EXPLICIT) { /* meshed with the part: its elements inside the region */
            const double *R = s->support.region;
            for (size_t e = 0; e < ne; e++) {
                double x[3] = {0, 0, 0};
                for (int a = 0; a < 8; a++)
                    for (int k = 0; k < 3; k++) x[k] += c->xyz[3 * (size_t)c->conn[8 * e + (size_t)a] + (size_t)k] / 8;
                if (x[0] > R[0] && x[0] < R[3] && x[1] > R[1] && x[1] < R[4] && x[2] > R[2] && x[2] < R[5]) c->elem_group[e] = 1, nsup++;
            }
            lc->part_elements = (int)ne - nsup;
        } else {
            const Body *body = s->support_rule != 1 ? project_body(p, s->body[0] ? s->body : NULL) : NULL;
            nsup = add_supports(c, body, s->support_rule != 1 ? s->support_angle : 0, s->support_rule == 2, s->support_offset,
                                &lc->support_columns_offset, &ov);
        }
        lc->support_faces = ov.faces, lc->support_faces_on_part = ov.on_part, lc->support_faces_steep = ov.steep;
        if (nsup < 0) {
            issue(errors, NV_ERR_INTERNAL, NULL, "out of memory generating the supports");
            thermal_case_free(lc);
            return false;
        }
        lc->support_elements = nsup;
        nn = (size_t)c->nnodes, ne = (size_t)c->nelems;
        if (!nsup) json_push(warnings, nv_error_json(NV_ERR_PRECONDITION, NULL,
            "supports were asked for, and the part has no downward-facing surface above empty space: none were generated"));
    }
    /* the plate: z = 0 with supports, the part's own lowest plane without them */
    double zplate = s->supports ? 0.0 : zmin;
    for (size_t n = 0; n < nn; n++) c->fixed[n] = fabs(c->xyz[3 * n + 2] - zplate) < tol;
    c->nbodies = m->nbodies;
    for (int i = 0; i < m->nbodies; i++) snprintf(c->body_name[i], sizeof c->body_name[i], "%s", m->body_name[i]);
    snprintf(c->mesh_hash, sizeof c->mesh_hash, "%s", m->mesh_hash);
    c->nmat = 1;
    snprintf(c->mat_id[0], sizeof c->mat_id[0], "%s", m->nmat > 0 ? m->mat_id[0] : "elastic");
    snprintf(c->mat_status[0], sizeof c->mat_status[0], "%s", m->nmat > 0 ? m->mat_status[0] : "user");
    c->nsets = m->nsets;
    for (int i = 0; i < m->nsets; i++) {
        snprintf(c->set[i].name, sizeof c->set[i].name, "%s", m->set[i].name);
        c->set[i].nnodes = m->set[i].nnodes, c->set[i].nfaces = m->set[i].nfaces;
        c->set[i].nodes = dup_mem(m->set[i].nodes, (size_t)m->set[i].nnodes * sizeof(int));
        c->set[i].faces = dup_mem(m->set[i].faces, (size_t)m->set[i].nfaces * sizeof(int));
    }
    c->settings.mechanical = true;
    c->settings.formulation = s->formulation, c->settings.solver = s->solver, c->settings.pcg_tol = s->pcg_tol;
    c->settings.stepping = THERMAL_STEPPING_FIXED;
    lc->tip_x = xmax;
    /* the strain in the model frame: the mesh always has the part's long axis along x */
    lc->eps_model[0] = s->orientation ? s->eps[1] : s->eps[0];
    lc->eps_model[1] = s->orientation ? s->eps[0] : s->eps[1];
    lc->eps_model[2] = s->eps[2];
    /* the cut: every element whose z extent crosses the kerf band, away from the solid block region (x below the first
     * element column is never cut because the block carries the part; the geometry decides, not this code: the band is
     * horizontal and the block's elements are cut too only if they lie in it) */
    if (s->has_cut) {
        int ncut = 0;
        for (size_t e = 0; e < ne; e++) {
            double z0 = INFINITY, z1 = -INFINITY, xc = 0;
            for (int a = 0; a < 8; a++) {
                double z = c->xyz[3 * (size_t)c->conn[8 * e + (size_t)a] + 2];
                z0 = fmin(z0, z), z1 = fmax(z1, z);
                xc += c->xyz[3 * (size_t)c->conn[8 * e + (size_t)a]] / 8;
            }
            /* the element must overlap the kerf band, not merely touch it: a band whose edges fall exactly on element
             * boundaries (kerf 1 mm on 1 mm elements) otherwise takes the two neighbours as well */
            bool crosses = z1 > s->cut_height - s->cut_kerf / 2 + tol && z0 < s->cut_height + s->cut_kerf / 2 - tol;
            if (crosses && xc > xmin + s->cut_from_x && c->elem_group[e] == 0)
                c->elem_group[e] = 3, ncut++; /* marked here (3 while building), removed by the run, shown as part */
            else if (crosses && xc > xmin + s->cut_from_x && c->elem_group[e] == 1)
                c->elem_group[e] = 5, ncut++; /* a support in the kerf (5): a support while it stands, removed by the cut */
        }
        lc->elements_cut = ncut;
        if (!ncut) {
            issue(errors, NV_ERR_PRECONDITION, "move the cut height into the part, or mesh finer",
                  "the cut at %.2f mm with a kerf of %.2f mm crosses no element (elements are %.2f mm tall)", 1e3 * s->cut_height, 1e3 * s->cut_kerf,
                  1e3 * c->h[2]);
            thermal_case_free(lc);
            return false;
        }
    }
    if (s->service && !service_check(lc, errors)) { /* section 19 */
        thermal_case_free(lc);
        return false;
    }
    lc->uniform_elements = c->nelems;
    if (s->max_element_size > c->h[0] * (1 + 1e-9)) {
        if (fabs(c->h[0] - c->h[1]) > 1e-9 * c->h[0]) {
            issue(errors, NV_ERR_PRECONDITION, "mesh with the same element size in x and y",
                  "the adaptive mesh merges square blocks, so it needs square voxels in x and y");
            thermal_case_free(lc);
            return false;
        }
        if (!coarsen_case(lc, errors)) {
            thermal_case_free(lc);
            return false;
        }
    }
    if (s->supports && lc->support_elements > 0 && !support_properties(&lc->c, &lc->s, lc, errors, warnings)) {
        thermal_case_free(lc);
        return false;
    }
    if (s->scan_frame && !scan_check(lc, errors)) { /* section 21 */
        thermal_case_free(lc);
        return false;
    }
    if (s->thermal.on && !lpbf_thermal_check(lc, p, errors, warnings)) { /* section 23: the material's k, cp and rho, the mesh */
        thermal_case_free(lc);
        return false;
    }
    strain_applicability(lc, warnings);
    *out = lc;
    return true;
}

/* ------------------------------------------------------------------------------------------------ the run */

static void store_time(LpbfCase *lc, LpbfModel *model, double t, int *cap, float *scratch_unused) {
    (void)scratch_unused;
    ThermalCase *c = &lc->c;
    size_t nn = (size_t)c->nnodes, ne = (size_t)c->nelems;
    int i = c->noutputs;
    if (i >= *cap) {
        int grow = *cap ? 2 * *cap : 32;
        c->times = realloc(c->times, (size_t)grow * sizeof(double));
        c->mech_u = realloc(c->mech_u, 3 * (size_t)grow * nn * sizeof(double));
        c->mech_vm = realloc(c->mech_vm, (size_t)grow * nn * sizeof(double));
        c->mech_peak = realloc(c->mech_peak, (size_t)grow * sizeof(double));
        c->mech_umax = realloc(c->mech_umax, (size_t)grow * sizeof(double));
        c->mech_estress = realloc(c->mech_estress, 6 * (size_t)grow * ne * sizeof(double));
        if (lpbf_is_plastic(model)) c->mech_peeq = realloc(c->mech_peeq, (size_t)grow * ne * sizeof(double));
        *cap = grow;
    }
    const double *u = lpbf_u(model);
    const unsigned char *act = lpbf_active(model);
    double *evm = malloc(ne * sizeof(double));
    double *nvm = calloc(nn, sizeof(double)), *nvp = calloc(nn, sizeof(double)); /* nvp: the part's own elements only */
    int *cnt = calloc(nn, sizeof(int)), *cntp = calloc(nn, sizeof(int));
    unsigned char *is_part = malloc(ne), *is_sup = malloc(ne);
    lpbf_von_mises(model, evm);
    for (size_t e = 0; e < ne; e++) {
        int g = c->elem_group[e];
        is_part[e] = g != 1 && g != 4 && g != 5, is_sup[e] = g == 1 || g == 5; /* the same split as part_umax */
        if (!act[e]) continue;
        if (c->elem_birth[e] < 0) c->elem_birth[e] = i;
        for (int a = 0; a < 8; a++) {
            int n = c->conn[8 * e + (size_t)a];
            nvm[n] += evm[e], cnt[n]++;
            if (is_part[e]) nvp[n] += evm[e], cntp[n]++;
        }
    }
    for (size_t e = 0; e < ne; e++) /* an element that was active and is not any more died at this stored time */
        if (!act[e] && c->elem_birth[e] >= 0 && c->elem_death[e] < 0) c->elem_death[e] = i;
    double umax = 0, peak = 0, peak_part = 0;
    for (size_t n = 0; n < nn; n++) {
        c->mech_vm[(size_t)i * nn + n] = cnt[n] ? nvm[n] / cnt[n] : 0.0;
        peak = fmax(peak, c->mech_vm[(size_t)i * nn + n]);
        if (cntp[n]) peak_part = fmax(peak_part, nvp[n] / cntp[n]);
        double mag = sqrt(u[3 * n] * u[3 * n] + u[3 * n + 1] * u[3 * n + 1] + u[3 * n + 2] * u[3 * n + 2]);
        umax = fmax(umax, mag);
        for (int k = 0; k < 3; k++) c->mech_u[3 * ((size_t)i * nn + n) + (size_t)k] = u[3 * n + k];
    }
    c->times[i] = t;
    c->mech_umax[i] = umax, c->mech_peak[i] = peak;
    bool build_stage = lc->store_stage != 3; /* the service stage (section 19) keeps its own peaks, apart from the build's */
    if (build_stage) lc->last_peak_part = peak_part;
    /* the tensor per element and, with plasticity, the plastic strain (section 15); the Gauss-point peak for the yield check */
    lpbf_element_tensors(lpbf_stress(model), act, c->nelems, c->mech_estress + 6 * (size_t)i * ne);
    if (c->mech_peeq) {
        double *al = c->mech_peeq + (size_t)i * ne;
        lpbf_plastic_strain(model, al);
        for (size_t e = 0; e < ne; e++)
            if (!act[e]) al[e] = 0;
    }
    int pe = -1;
    double pg = build_stage ? lpbf_peak_gauss_von_mises(lpbf_stress(model), act, c->nelems, &pe) : 0;
    if (pe >= 0 && (lc->peak_vm_elem < 0 || pg > lc->peak_vm_gauss))
        lc->peak_vm_gauss = pg, lc->peak_vm_time = i, lc->peak_vm_stage = lc->store_stage, lc->peak_vm_elem = pe;
    if (build_stage) {   /* the part apart from its supports, and the supports apart from the part (islands count in neither) */
        LpbfPeak *pk[2] = {&lc->peak_part, &lc->peak_support};
        const unsigned char *keep[2] = {is_part, is_sup};
        for (int k = 0; k < 2; k++) {
            int ke = -1;
            double v = lpbf_peak_gauss_von_mises_in(lpbf_stress(model), act, keep[k], c->nelems, &ke);
            if (ke >= 0 && (pk[k]->elem < 0 || v > pk[k]->value))
                pk[k]->value = v, pk[k]->time = i, pk[k]->stage = lc->store_stage, pk[k]->elem = ke;
        }
    }
    c->noutputs = i + 1;
    free(evm), free(nvm), free(cnt), free(nvp), free(cntp), free(is_part), free(is_sup);
}

/* ------------------------------------------------------------- will the supports fail (docs/contracts/supports.md section 6) */

/* resets the index and decides whether it can be computed and against which strength */
static void sfail_begin(LpbfCase *lc) {
    LpbfSupportFailure *f = &lc->sfail;
    memset(f, 0, sizeof *f);
    f->tension_elem = f->compression_elem = f->first_elem = f->removal_elem = -1;
    f->tension_layer = f->compression_layer = f->first_layer = -1;
    if (lc->support_elements <= 0) return;
    const SupportSpec *sp = &lc->s.support;
    const ThermalCase *c = &lc->c;
    if (sp->type == SUPPORT_HOMOGENEOUS) {
        snprintf(f->why, sizeof f->why, "the homogeneous type has no geometry, so no load-bearing area to estimate a wall stress from "
                                        "(with plasticity its yield is already scaled by the fraction, supports.md section 2)");
        return;
    }
    if (sp->relative_density < 1) {
        snprintf(f->why, sizeof f->why, "relative_density %.3g is below 1, and no source gives the strength of a porous support material",
                 sp->relative_density);
        return;
    }
    if (!c->support_band_area_z || !c->elem_band || c->support_nbands <= 0) {
        snprintf(f->why, sizeof f->why, "the supports' bands are not known");
        return;
    }
    if (isfinite(lc->material_yield_across) && lc->material_yield_across > 0) {
        f->strength = lc->material_yield_across;
        snprintf(f->strength_what, sizeof f->strength_what, "the yield strength across the layers (Z) of the material assigned to the "
                                                            "body, at 20 degC: a support wall carries its load along the build direction");
        snprintf(f->strength_source, sizeof f->strength_source, "%s", lc->material_yield_dir_source);
    } else if (isfinite(lc->material_yield) && lc->material_yield > 0) {
        f->strength = lc->material_yield;
        snprintf(f->strength_what, sizeof f->strength_what, "the yield strength of the material assigned to the body, at 20 degC (it "
                                                            "states no directional values)");
        snprintf(f->strength_source, sizeof f->strength_source, "%s", lc->material_yield_source);
    } else if (lc->s.yield_stress > 0) {
        f->strength = lc->s.yield_stress;
        snprintf(f->strength_what, sizeof f->strength_what, "the plasticity's yield strength (the material assigned to the body states none)");
        snprintf(f->strength_source, sizeof f->strength_source, "%s", lc->s.plastic_source);
    } else {
        snprintf(f->why, sizeof f->why, "no strength is known: the material assigned to the body states no yield strength and plasticity is off");
        return;
    }
    f->computed = true;
    f->nband = lc->support_nband;
}

/* the wall stress estimate of every standing support element after a step during the build: stage 0 a layer (its index),
 * 4 the stress relief, 1 the cut */
static void sfail_state(LpbfCase *lc, const LpbfModel *model, int stage, int layer) {
    LpbfSupportFailure *f = &lc->sfail;
    if (!f->computed) return;
    const ThermalCase *c = &lc->c;
    const unsigned char *act = lpbf_active(model);
    const double *sig = lpbf_stress(model);
    int listed[8192]; /* band -> its place among the listed bands, -1 when not listed (support_properties keeps at most 8192) */
    int nb = c->support_nbands < 8192 ? c->support_nbands : 8192;
    for (int b = 0; b < nb; b++) listed[b] = -1;
    for (int i = 0; i < f->nband; i++)
        if (lc->support_band[i].index >= 0 && lc->support_band[i].index < nb) listed[lc->support_band[i].index] = i;
    double state_max = 0;
    int state_elem = -1;
    for (int e = 0; e < c->nelems; e++) {
        if (!act[e] || (c->elem_group[e] != 1 && c->elem_group[e] != 5)) continue;
        int b = c->elem_band[e];
        if (b < 0 || b >= nb) continue;
        double szz = 0;
        for (int g = 0; g < 8; g++) szz += sig[48 * (size_t)e + 6 * (size_t)g + 2] / 8;
        double w = support_wall_stress(szz, c->support_band_area_z[b]);
        if (!isfinite(w)) continue;
        if (w > f->tension || -w > f->compression) { /* the transverse shear the index leaves out, at the same element and state */
            double tyz = 0, tzx = 0;
            for (int g = 0; g < 8; g++)
                tyz += sig[48 * (size_t)e + 6 * (size_t)g + 4] / 8, tzx += sig[48 * (size_t)e + 6 * (size_t)g + 5] / 8;
            double ts = sqrt(tyz * tyz + tzx * tzx);
            if (w > f->tension) f->tension_shear = ts;
            if (-w > f->compression) f->compression_shear = ts;
        }
        if (w > f->tension) f->tension = w, f->tension_elem = e, f->tension_stage = stage, f->tension_layer = layer;
        if (-w > f->compression) f->compression = -w, f->compression_elem = e, f->compression_stage = stage, f->compression_layer = layer;
        if (listed[b] >= 0) f->band_wall[listed[b]] = fmax(f->band_wall[listed[b]], fabs(w));
        if (fabs(w) > state_max) state_max = fabs(w), state_elem = e;
    }
    if (!f->exceeded && state_max > f->strength)
        f->exceeded = true, f->first_stage = stage, f->first_layer = layer, f->first_elem = state_elem, f->first_index = state_max / f->strength;
    f->states++;
}

/* the tear-off index: the interface elements just before the support removal */
static void sfail_removal(LpbfCase *lc, const LpbfModel *model) {
    LpbfSupportFailure *f = &lc->sfail;
    if (!f->computed || !lc->c.support_top) return;
    const ThermalCase *c = &lc->c;
    const unsigned char *act = lpbf_active(model);
    const double *sig = lpbf_stress(model);
    f->at_removal = true;
    for (int e = 0; e < c->nelems; e++) {
        if (!act[e] || !c->support_top[e] || (c->elem_group[e] != 1 && c->elem_group[e] != 5)) continue;
        int b = c->elem_band[e];
        if (b < 0 || b >= c->support_nbands) continue;
        double szz = 0;
        for (int g = 0; g < 8; g++) szz += sig[48 * (size_t)e + 6 * (size_t)g + 2] / 8;
        double w = support_wall_stress(szz, c->support_band_area_z[b]);
        if (!isfinite(w)) continue;
        f->interface_elements++;
        if (f->removal_elem < 0 || fabs(w) > fabs(f->removal_wall)) f->removal_wall = w, f->removal_elem = e;
    }
}

/* the protocol's quantity: the largest u_z over the nodes at the free end (x = xmax), in mm */
static double tip_uz(const LpbfCase *lc, const double *u) {
    const ThermalCase *c = &lc->c;
    double tol = 1e-6 * fmax(lc->tip_x, 1e-3), best = -INFINITY;
    for (int n = 0; n < c->nnodes; n++)
        if (fabs(c->xyz[3 * n] - lc->tip_x) < tol) best = fmax(best, u[3 * n + 2]);
    return isfinite(best) ? best : 0;
}

/* Mark (group 4) the part elements that are not face-connected, through the part, to its largest piece. A voxel mesh of
 * a complex, not watertight part can hold small islands that only the supports tie to the rest; once the supports are
 * gone they would float, and the stiffness matrix would be singular. They are removed with the supports and counted.
 * Returns the number of island elements, or -1 when memory runs out. */
static int uf_root(int *p, int x) {
    while (p[x] != x) p[x] = p[p[x]], x = p[x];
    return x;
}

static int mark_islands(ThermalCase *c) {
    size_t ne = (size_t)c->nelems;
    double h[3] = {c->h[0], c->h[1], c->h[2]}, lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
    for (int n = 0; n < c->nnodes; n++)
        for (int k = 0; k < 3; k++) lo[k] = fmin(lo[k], c->xyz[3 * (size_t)n + (size_t)k]), hi[k] = fmax(hi[k], c->xyz[3 * (size_t)n + (size_t)k]);
    int dim[3];
    for (int k = 0; k < 3; k++) dim[k] = (int)lround((hi[k] - lo[k]) / h[k]) + 1;
    size_t ncell = (size_t)dim[0] * (size_t)dim[1] * (size_t)dim[2];
    int *at = malloc(ncell * sizeof(int)), *par = malloc(ne * sizeof(int)), *size = calloc(ne, sizeof(int));
    if (!at || !par || !size) {
        free(at), free(par), free(size);
        return -1;
    }
    for (size_t i = 0; i < ncell; i++) at[i] = -1;
    /* every voxel an element covers (an adaptive element covers several), for the part only: supports, the cut and
     * islands already found are not part of it */
    for (size_t e = 0; e < ne; e++) {
        par[e] = (int)e;
        if (c->elem_group[e] != 0) continue;
        double m[3] = {INFINITY, INFINITY, INFINITY}, M[3] = {-INFINITY, -INFINITY, -INFINITY};
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++) {
                double x = c->xyz[3 * (size_t)c->conn[8 * e + (size_t)a] + (size_t)k];
                m[k] = fmin(m[k], x), M[k] = fmax(M[k], x);
            }
        int i0 = (int)lround((m[0] - lo[0]) / h[0]), i1 = (int)lround((M[0] - lo[0]) / h[0]);
        int j0 = (int)lround((m[1] - lo[1]) / h[1]), j1 = (int)lround((M[1] - lo[1]) / h[1]);
        int k0 = (int)lround((m[2] - lo[2]) / h[2]), k1 = (int)lround((M[2] - lo[2]) / h[2]);
        for (int k = k0; k < k1; k++)
            for (int j = j0; j < j1; j++)
                for (int i = i0; i < i1; i++) at[((size_t)k * (size_t)dim[1] + (size_t)j) * (size_t)dim[0] + (size_t)i] = (int)e;
    }
    /* face-neighbouring voxels of two part elements join their pieces */
    for (int k = 0; k < dim[2]; k++)
        for (int j = 0; j < dim[1]; j++)
            for (int i = 0; i < dim[0]; i++) {
                int e = at[((size_t)k * (size_t)dim[1] + (size_t)j) * (size_t)dim[0] + (size_t)i];
                if (e < 0) continue;
                int nb[3] = {i + 1 < dim[0] ? at[((size_t)k * (size_t)dim[1] + (size_t)j) * (size_t)dim[0] + (size_t)i + 1] : -1,
                             j + 1 < dim[1] ? at[((size_t)k * (size_t)dim[1] + (size_t)j + 1) * (size_t)dim[0] + (size_t)i] : -1,
                             k + 1 < dim[2] ? at[((size_t)(k + 1) * (size_t)dim[1] + (size_t)j) * (size_t)dim[0] + (size_t)i] : -1};
                for (int d = 0; d < 3; d++)
                    if (nb[d] >= 0) {
                        int a = uf_root(par, e), b = uf_root(par, nb[d]);
                        if (a != b) par[a] = b;
                    }
            }
    int best = -1;
    for (size_t e = 0; e < ne; e++)
        if (c->elem_group[e] == 0) {
            int r = uf_root(par, (int)e);
            size[r]++;
            if (best < 0 || size[r] > size[best]) best = r;
        }
    int islands = 0;
    for (size_t e = 0; e < ne; e++)
        if (c->elem_group[e] == 0 && uf_root(par, (int)e) != best) c->elem_group[e] = 4, islands++;
    free(at), free(par), free(size);
    return islands;
}

/* the largest total displacement over the nodes of the part (supports and removed elements excluded) */
static double part_umax(const LpbfCase *lc, const LpbfModel *model) {
    const ThermalCase *c = &lc->c;
    const double *u = lpbf_u(model);
    const unsigned char *act = lpbf_active(model);
    double best = 0;
    for (int e = 0; e < c->nelems; e++) {
        if (!act[e] || c->elem_group[e] == 1 || c->elem_group[e] == 4 || c->elem_group[e] == 5) continue;
        for (int a = 0; a < 8; a++) {
            size_t n = (size_t)c->conn[8 * (size_t)e + (size_t)a];
            best = fmax(best, sqrt(u[3 * n] * u[3 * n] + u[3 * n + 1] * u[3 * n + 1] + u[3 * n + 2] * u[3 * n + 2]));
        }
    }
    return best;
}

/* Floating pieces (floating "defer", GOALS.md G19 step 9). A voxel mesh coarser than half a thin wall can build pieces
 * of it that share no face with the part below them while they are built (the 1 mm wall over a spike's channels in
 * 1.5 mm cells); activated with their layer they float, and the stiffness matrix is singular. With the option an
 * element is activated with its layer only if its piece, joined across faces through the elements already active and
 * its own layer's, reaches a node the plate holds; otherwise it waits, and is activated and given its inherent strain
 * with the first layer that joins its piece to the grounded part. Elements are never deactivated during the build, so
 * pieces only grow: a union-find over the elements present so far, with a grounded flag per root, is enough. Faces are
 * found on a voxel map as mark_islands finds them (an adaptive element covers several voxels), over every element,
 * because the supports and the cut stand during the build; the map's z planes are the part's own, so a support layer
 * that ends at the plate thinner than a voxel keeps its place. A piece never joined is never activated: its part
 * elements are marked as islands (group 4) and leave with the supports, every step after the build treats it as
 * absent (lpbf_remove and the tear-off skip what is not active, the hold and mark_islands look at group 0 only), and
 * the result file reads it as never born (elem_birth -1). */
typedef struct Floating {
    int *par, *at, *since, dim[3];
    unsigned char *grounded, *present, *done;
    double lo[3];
} Floating;

static void floating_free(Floating *f) {
    if (!f) return;
    free(f->par), free(f->at), free(f->since), free(f->grounded), free(f->present), free(f->done);
    free(f);
}

/* the voxels an element covers: [b0, b3) x [b1, b4) x [b2, b5); an element is one layer tall */
static void floating_box(const ThermalCase *c, const Floating *f, size_t e, int b[6]) {
    double m[3] = {INFINITY, INFINITY, INFINITY}, M[3] = {-INFINITY, -INFINITY, -INFINITY};
    for (int a = 0; a < 8; a++)
        for (int k = 0; k < 3; k++) {
            double x = c->xyz[3 * (size_t)c->conn[8 * e + (size_t)a] + (size_t)k];
            m[k] = fmin(m[k], x), M[k] = fmax(M[k], x);
        }
    for (int k = 0; k < 2; k++) b[k] = (int)lround((m[k] - f->lo[k]) / c->h[k]), b[3 + k] = (int)lround((M[k] - f->lo[k]) / c->h[k]);
    b[2] = (int)floor((0.5 * (m[2] + M[2]) - f->lo[2]) / c->h[2]), b[5] = b[2] + 1;
}

static Floating *floating_new(const ThermalCase *c) {
    size_t ne = (size_t)c->nelems;
    Floating *f = calloc(1, sizeof *f);
    if (!f) return NULL;
    double hi[3] = {-INFINITY, -INFINITY, -INFINITY};
    for (int k = 0; k < 3; k++) f->lo[k] = INFINITY;
    for (int n = 0; n < c->nnodes; n++)
        for (int k = 0; k < 3; k++)
            f->lo[k] = fmin(f->lo[k], c->xyz[3 * (size_t)n + (size_t)k]), hi[k] = fmax(hi[k], c->xyz[3 * (size_t)n + (size_t)k]);
    f->lo[2] = hi[2] - ceil((hi[2] - f->lo[2]) / c->h[2] - 1e-6) * c->h[2]; /* a plane of the part's grid, at or below the plate */
    for (int k = 0; k < 3; k++) f->dim[k] = (int)lround((hi[k] - f->lo[k]) / c->h[k]) + 1;
    size_t ncell = (size_t)f->dim[0] * (size_t)f->dim[1] * (size_t)f->dim[2];
    f->at = malloc(ncell * sizeof(int)), f->par = malloc(ne * sizeof(int)), f->since = malloc(ne * sizeof(int));
    f->grounded = calloc(ne, 1), f->present = calloc(ne, 1), f->done = calloc(ne, 1);
    if (!f->at || !f->par || !f->since || !f->grounded || !f->present || !f->done) {
        floating_free(f);
        return NULL;
    }
    for (size_t i = 0; i < ncell; i++) f->at[i] = -1;
    for (size_t e = 0; e < ne; e++) {
        int b[6];
        floating_box(c, f, e, b);
        for (int k = b[2]; k < b[5]; k++)
            for (int j = b[1]; j < b[4]; j++)
                for (int i = b[0]; i < b[3]; i++)
                    if (i >= 0 && j >= 0 && k >= 0 && i < f->dim[0] && j < f->dim[1] && k < f->dim[2])
                        f->at[((size_t)k * (size_t)f->dim[1] + (size_t)j) * (size_t)f->dim[0] + (size_t)i] = (int)e;
        f->par[e] = (int)e, f->since[e] = -1;
        for (int a = 0; a < 8 && !f->grounded[e]; a++) f->grounded[e] = c->fixed[c->conn[8 * e + (size_t)a]];
    }
    return f;
}

/* Layer k, whose elements are elems[0..n): they join the pieces they touch across faces. Returns in elems the elements
 * to activate now, its own and the waiting ones it joins, those whose piece reaches the plate (0: none yet). */
static int floating_layer(Floating *f, LpbfCase *lc, int k, int *elems, int n) {
    const ThermalCase *c = &lc->c;
    for (int q = 0; q < n; q++) f->present[elems[q]] = 1, f->since[elems[q]] = k;
    for (int q = 0; q < n; q++) {
        int e = elems[q], b[6];
        floating_box(c, f, (size_t)e, b);
        for (int kk = b[2]; kk < b[5]; kk++)
            for (int j = b[1]; j < b[4]; j++)
                for (int i = b[0]; i < b[3]; i++) {
                    int nb[6][3] = {{i - 1, j, kk}, {i + 1, j, kk}, {i, j - 1, kk}, {i, j + 1, kk}, {i, j, kk - 1}, {i, j, kk + 1}};
                    for (int d = 0; d < 6; d++) {
                        int ii = nb[d][0], jj = nb[d][1], zz = nb[d][2];
                        if (ii < 0 || jj < 0 || zz < 0 || ii >= f->dim[0] || jj >= f->dim[1] || zz >= f->dim[2]) continue;
                        int o = f->at[((size_t)zz * (size_t)f->dim[1] + (size_t)jj) * (size_t)f->dim[0] + (size_t)ii];
                        if (o < 0 || o == e || !f->present[o]) continue;
                        int ra = uf_root(f->par, e), rb = uf_root(f->par, o);
                        if (ra == rb) continue;
                        f->par[ra] = rb;
                        f->grounded[rb] |= f->grounded[ra];
                    }
                }
    }
    int m = 0;
    for (int e = 0; e < c->nelems; e++) {
        if (!f->present[e] || f->done[e] || !f->grounded[uf_root(f->par, e)]) continue;
        f->done[e] = 1, elems[m++] = e;
        if (f->since[e] < k) {
            lc->floating_late++;
            if (k - f->since[e] > lc->floating_most_layers) lc->floating_most_layers = k - f->since[e];
        }
    }
    return m;
}

/* after the last layer: the elements never activated and their pieces; the part's among them become islands */
static void floating_finish(const Floating *f, LpbfCase *lc) {
    ThermalCase *c = &lc->c;
    for (int e = 0; e < c->nelems; e++) {
        if (f->done[e]) continue;
        lc->floating_never++;
        if (f->par[e] == e) lc->floating_never_pieces++;
        if (c->elem_group[e] == 0) c->elem_group[e] = 4, lc->floating_never_part++;
    }
}

/* the distortion of the part as it stands (section 15): the nodes of its existing elements, supports, islands and the
 * support in the kerf excluded, as part_umax counts them */
static void measure_part(const LpbfCase *lc, const LpbfModel *model, LpbfDistortion *d) {
    const ThermalCase *c = &lc->c;
    const unsigned char *act = lpbf_active(model);
    unsigned char *node = calloc((size_t)(c->nnodes ? c->nnodes : 1), 1);
    if (!node) {
        memset(d, 0, sizeof *d);
        return;
    }
    for (int e = 0; e < c->nelems; e++) {
        if (!act[e] || c->elem_group[e] == 1 || c->elem_group[e] == 4 || c->elem_group[e] == 5) continue;
        for (int a = 0; a < 8; a++) node[c->conn[8 * (size_t)e + (size_t)a]] = 1;
    }
    lpbf_distortion_measure(c->nnodes, c->xyz, lpbf_u(model), node, d);
    free(node);
}

/* The 3-2-1 hold on the part's lowest plane (section 12): one node held in x y z (the lowest x), one in y z (the highest
 * x), one in z (the farthest from the line between them), which removes the rigid-body motion and restrains nothing
 * else. hold is 3 * nnodes, zeroed by the caller; false when no three such nodes exist. */
static bool hold_321(const LpbfCase *lc, unsigned char *hold) {
    const ThermalCase *c = &lc->c;
    size_t ne = (size_t)c->nelems;
    /* the lowest plane is found on the nominal mesh when the build runs on a pre-deformed one (lpbf_compensate
     * keeps the nominal positions in layer_xyz): moved by the compensation, the plane's nodes are no longer level
     * within tolz, and a hold chosen on the moved mesh found fewer than three of them (2026-10-29, a nozzle
     * standing on block supports) */
    const double *pxyz = lc->layer_xyz ? lc->layer_xyz : c->xyz;
    double zlow = INFINITY, xlo = INFINITY, xhi = -INFINITY;
    for (size_t e = 0; e < ne; e++) {
        if (c->elem_group[e] != 0) continue;
        for (int a = 0; a < 8; a++) zlow = fmin(zlow, pxyz[3 * (size_t)c->conn[8 * e + (size_t)a] + 2]);
    }
    int n1 = -1, n2 = -1, n3 = -1;
    double tolz = 1e-3 * c->h[2], best3 = -1;
    /* a hanging node of the adaptive mesh carries no equation of its own: it cannot hold the part */
    unsigned char *hanging = calloc((size_t)c->nnodes, 1);
    if (hanging)
        for (int q = 0; q < c->nhang; q++) hanging[c->hang_node[q]] = 1;
    for (size_t e = 0; e < ne; e++) { /* the nodes of the part's lowest plane */
        if (c->elem_group[e] != 0) continue;
        for (int a = 0; a < 8; a++) {
            int nd = c->conn[8 * e + (size_t)a];
            const double *x = pxyz + 3 * (size_t)nd;
            if (fabs(x[2] - zlow) > tolz || (hanging && hanging[nd])) continue;
            if (x[0] < xlo) xlo = x[0], n1 = nd;
            if (x[0] > xhi) xhi = x[0], n2 = nd;
        }
    }
    if (n1 >= 0 && n2 >= 0) /* the third, farthest from the line n1-n2, so the three are well conditioned */
        for (size_t e = 0; e < ne; e++) {
            if (c->elem_group[e] != 0) continue;
            for (int a = 0; a < 8; a++) {
                int nd = c->conn[8 * e + (size_t)a];
                const double *x = pxyz + 3 * (size_t)nd, *p1 = pxyz + 3 * (size_t)n1, *p2 = pxyz + 3 * (size_t)n2;
                if (fabs(x[2] - zlow) > tolz || (hanging && hanging[nd])) continue;
                double dx = p2[0] - p1[0], dy = p2[1] - p1[1], L = hypot(dx, dy);
                double d = L > 0 ? fabs((x[0] - p1[0]) * dy - (x[1] - p1[1]) * dx) / L : 0;
                if (d > best3) best3 = d, n3 = nd;
            }
        }
    free(hanging);
    if (n1 < 0 || n2 < 0 || n3 < 0 || n1 == n2 || best3 <= 0) return false;
    hold[3 * n1] = hold[3 * n1 + 1] = hold[3 * n1 + 2] = 1;
    hold[3 * n2 + 1] = hold[3 * n2 + 2] = 1;
    hold[3 * n3 + 2] = 1;
    return true;
}

bool lpbf_build_once(Job *job, LpbfCase *lc, bool store_times, double plo, double phi,
                     char *code, size_t codelen, char *err, size_t errlen) {
    ThermalCase *c = &lc->c;
    c->noutputs = 0; /* a calibration runs the same case again and again */
    memset(lc->dist, 0, sizeof lc->dist);
    lc->store_stage = 0, lc->peak_vm_gauss = 0, lc->peak_vm_time = lc->peak_vm_stage = 0, lc->peak_vm_elem = -1;
    lc->peak_part = lc->peak_support = (LpbfPeak){0, 0, 0, -1};
    lc->peak_vm_part_before = lc->peak_vm_part_after = lc->last_peak_part = 0;
    sfail_begin(lc); /* supports.md section 6 */
    size_t ne = (size_t)c->nelems;
    double t0 = now_s();
    unsigned char *plate = calloc(3 * (size_t)c->nnodes, 1);
    int *layer_of = malloc(ne * sizeof(int)), *elems = malloc(ne * sizeof(int));
    if (!plate || !layer_of || !elems) {
        free(plate), free(layer_of), free(elems);
        snprintf(code, codelen, "INTERNAL");
        snprintf(err, errlen, "out of memory");
        return false;
    }
    for (int n = 0; n < c->nnodes; n++)
        if (c->fixed[n])
            for (int k = 0; k < 3; k++) plate[3 * n + k] = 1;
    int layers = lpbf_layer_assign(lc, layer_of);
    lc->layers = layers;
    /* a scan frame, an angle on the plate or a shear: every layer its own tensor in model axes (section 21) */
    double *ltab = NULL, *each = NULL;
    long *lfirst = NULL;
    int *lcount = NULL;
    if (lpbf_strain_general(&lc->s)) {
        size_t L = (size_t)(layers > 0 ? layers : 1);
        ltab = malloc(6 * L * sizeof(double)), lfirst = malloc(L * sizeof(long)), lcount = malloc(L * sizeof(int));
        each = malloc(6 * (ne ? ne : 1) * sizeof(double));
        if (!ltab || !lfirst || !lcount || !each || !lpbf_strain_layers(lc, layer_of, layers, ltab, lfirst, lcount, err, errlen)) {
            if (!ltab || !lfirst || !lcount || !each) snprintf(err, errlen, "out of memory for the layers' strains");
            free(ltab), free(lfirst), free(lcount), free(each);
            free(layer_of), free(elems), free(plate);
            snprintf(code, codelen, "PRECONDITION_FAILED");
            return false;
        }
    }
    if (!lpbf_process_begin(lc, layer_of, layers, store_times, err, errlen)) { /* lpbf_layers.c */
        free(layer_of), free(elems), free(plate);
        free(ltab), free(lfirst), free(lcount), free(each);
        snprintf(code, codelen, "PRECONDITION_FAILED");
        return false;
    }
    LpbfMesh mesh = {c->nnodes, c->nelems, c->xyz, c->conn};
    LpbfModel *model = lpbf_new(&mesh, lc->s.E, lc->s.nu, plate, lc->s.formulation, lc->s.solver, lc->s.pcg_tol, err, errlen);
    if (model && lc->s.yield_stress > 0)
        lpbf_set_plasticity(model, lc->s.yield_stress, lc->s.hardening, lc->s.max_newton, lc->s.newton_tol);
    if (model && c->nhang > 0 &&
        !lpbf_set_hanging(model, c->nhang, c->hang_node, c->hang_nmaster, c->hang_master, c->hang_weight, c->hang_owner)) {
        lpbf_free(model);
        model = NULL;
        snprintf(err, errlen, "out of memory for the hanging nodes");
    }
    if (model && lc->support_elements > 0 && c->elem_stiff_scale) /* the homogenised supports: their own fractions */
        lpbf_set_scale(model, c->elem_stiff_scale);
    if (model && lc->support_elements > 0 && c->elem_D_of && !lpbf_set_elem_D(model, c->elem_D_of, c->support_nD, c->support_D)) {
        lpbf_free(model);
        model = NULL;
        snprintf(err, errlen, "out of memory for the support matrices");
    }
    free(plate);
    if (!model) {
        free(layer_of), free(elems);
        free(ltab), free(lfirst), free(lcount), free(each);
        snprintf(code, codelen, "INTERNAL");
        return false;
    }
    int cap = 0;
    bool ok = true;
    /* floating "defer": a piece that does not reach the plate waits for the layer that joins it (floating_layer) */
    lc->floating_late = lc->floating_most_layers = lc->floating_never = lc->floating_never_pieces = lc->floating_never_part = 0;
    Floating *fl = NULL;
    if (lc->s.defer_floating && !(fl = floating_new(c))) {
        ok = false;
        snprintf(code, codelen, "INTERNAL");
        snprintf(err, errlen, "out of memory for the floating pieces");
    }
    for (int k = 0; ok && k < layers; k++) {
        if (job_cancel_requested(job)) {
            snprintf(code, codelen, "CANCELLED");
            snprintf(err, errlen, "cancelled after %d of %d layers", k, layers);
            ok = false;
            break;
        }
        int n = 0;
        for (size_t e = 0; e < ne; e++)
            if (layer_of[e] == k) elems[n++] = (int)e;
        if (!n) continue;
        if (fl && !(n = floating_layer(fl, lc, k, elems, n))) continue; /* nothing of this layer reaches the plate yet */
        lpbf_activate(model, elems, n);
        if (ltab) { /* each element its own layer's tensor, also one that floating "defer" activates late (section 21) */
            for (int i = 0; i < n; i++) memcpy(each + 6 * (size_t)i, ltab + 6 * (size_t)layer_of[elems[i]], 6 * sizeof(double));
            ok = lpbf_strain6_each(model, elems, n, each, err, errlen);
        } else {
            ok = lpbf_strain(model, elems, n, lc->eps_model, err, errlen);
        }
        if (!ok) {
            snprintf(code, codelen, "SOLVER_FAILED");
            break;
        }
        if (store_times) store_time(lc, model, k + 1.0, &cap, NULL);
        sfail_state(lc, model, 0, k); /* the supports' wall stress (supports.md section 6) */
        lpbf_process_layer(lc, model, k, elems, n, err, errlen); /* the per-layer report (lpbf_layers.c) */
        char stage[64];
        snprintf(stage, sizeof stage, "layer %d of %d", k + 1, layers);
        job_progress(job, plo + (phi - plo) * (k + 1.0) / (layers + 1.0), stage);
    }
    if (ok && fl) floating_finish(fl, lc);
    /* stress relief between the build and the cut (lpbf_layers.c), with its own stored time */
    bool treated = ok && lc->s.process.heat_treatment;
    if (treated) {
        job_progress(job, phi, "stress relief");
        ok = lpbf_process_heat_treatment(lc, model, err, errlen);
        if (!ok) snprintf(code, codelen, "SOLVER_FAILED");
        if (ok && store_times) store_time(lc, model, layers + 1.0, &cap, NULL);
        if (ok) sfail_state(lc, model, 4, -1);
    }
    if (ok) {
        lc->tip_before = tip_uz(lc, lpbf_u(model));
        lc->umax_before_cut = part_umax(lc, model);
        measure_part(lc, model, &lc->dist[0]);
        lc->peak_vm_before = c->noutputs ? c->mech_peak[c->noutputs - 1] : 0;
        lc->peak_vm_part_before = c->noutputs ? lc->last_peak_part : 0;
    }
    double t_next = layers + 1.0 + (treated ? 1.0 : 0.0);
    /* A part that stands on supports and is cut off them is freed by the cut: the kerf, the stub below it (an island
     * once the kerf is gone) and the supports leave in one step, and the freed part is held 3-2-1 like a part whose
     * supports were removed. Cutting first would leave it floating for one solve. */
    bool together = ok && lc->s.has_cut && lc->support_elements > 0 && lc->s.remove_supports;
    lc->cut_with_supports = together;
    if (ok && lc->s.has_cut && !together) {
        job_progress(job, phi, "cutting the part off the plate");
        int n = 0;
        for (size_t e = 0; e < ne; e++)
            if (c->elem_group[e] == 3 || c->elem_group[e] == 5) elems[n++] = (int)e;
        ok = lpbf_remove(model, elems, n, err, errlen);
        if (!ok) snprintf(code, codelen, "SOLVER_FAILED");
        lc->store_stage = 1;
        if (ok && store_times) store_time(lc, model, t_next, &cap, NULL);
        if (ok) measure_part(lc, model, &lc->dist[1]);
        if (ok) sfail_state(lc, model, 1, -1);
        t_next += 1.0;
    }
    if (ok) {
        lc->tip_after = lc->s.has_cut ? tip_uz(lc, lpbf_u(model)) : lc->tip_before;
        lc->umax_after_cut = lc->s.has_cut ? part_umax(lc, model) : lc->umax_before_cut;
    }
    lc->tip_after_support_removal = lc->tip_after;
    lc->umax_final = lc->umax_after_cut;
    if (ok && lc->support_elements > 0 && lc->s.remove_supports) {
        job_progress(job, phi, "removing the supports");
        int islands = mark_islands(c);
        lc->island_elements = (islands > 0 ? islands : 0) + lc->floating_never_part;
        int n = 0;
        for (size_t e = 0; e < ne; e++)
            if (c->elem_group[e] == 1 || c->elem_group[e] == 4 || (together && (c->elem_group[e] == 3 || c->elem_group[e] == 5))) elems[n++] = (int)e;
        sfail_removal(lc, model); /* the tear-off index (supports.md section 6) */
        /* the interface tear-off: the forces the leaving elements exert on the part that stays, at the nodes they
         * share with it (docs/contracts/supports.md section 3), and on an adaptive mesh also the forces of the hanging-node
         * constraints that leave with them, the part's nodes including the hanging nodes on its coarse elements' faces
         * (lpbf-build.md section 14): what the part receives when they go */
        {
            size_t nn = (size_t)c->nnodes;
            double *ft = calloc(3 * nn, sizeof(double));
            unsigned char *stay = calloc(nn, 1);
            const unsigned char *act = lpbf_active(model);
            if (ft && stay && lpbf_element_forces(model, elems, n, ft)) {
                for (size_t e = 0; e < ne; e++)
                    if (act[e] && c->elem_group[e] == 0)
                        for (int a = 0; a < 8; a++) stay[c->conn[8 * e + (size_t)a]] = 1;
                for (int q = 0; q < c->nhang; q++) /* a hanging node on a coarse part element's face moves with it */
                    if (act[c->hang_owner[q]] && c->elem_group[c->hang_owner[q]] == 0) stay[c->hang_node[q]] = 1;
                lc->tearoff_max = lc->tearoff_sum = 0;
                for (int k = 0; k < 3; k++) lc->tearoff_resultant[k] = 0;
                for (size_t q = 0; q < nn; q++) {
                    const double *fq = ft + 3 * q; /* zero wherever nothing leaving acts, as at every node of the part but the interface on a conforming mesh */
                    if (!stay[q] || (fq[0] == 0 && fq[1] == 0 && fq[2] == 0)) continue;
                    double m2 = 0;
                    for (int k = 0; k < 3; k++) m2 += fq[k] * fq[k], lc->tearoff_resultant[k] += fq[k];
                    lc->tearoff_max = fmax(lc->tearoff_max, sqrt(m2)), lc->tearoff_sum += sqrt(m2);
                }
            }
            free(ft), free(stay);
        }
        /* A part that stood on its supports only is free once they are gone. It is then held statically determinately
         * (3-2-1 on its lowest plane: one node in x y z, one in y z along x, one in z), which removes the rigid-body
         * motion and does not restrain the springback. A part that still touches the plate stays held by it. */
        bool on_plate = false;
        for (size_t e = 0; e < ne && !on_plate; e++) {
            if (c->elem_group[e] != 0) continue;
            for (int a = 0; a < 8 && !on_plate; a++) on_plate = c->fixed[c->conn[8 * e + (size_t)a]];
        }
        if (!on_plate) {
            unsigned char *hold = calloc(3 * (size_t)c->nnodes, 1);
            if (!hold || !hold_321(lc, hold)) {
                free(hold);
                ok = false;
                snprintf(code, codelen, "SOLVER_FAILED");
                snprintf(err, errlen, "the part stood on its supports only, and no three nodes of its lowest plane could "
                                      "hold it statically determinately once they were removed");
            } else {
                lpbf_set_fixed(model, hold);
                free(hold);
                lc->held_321 = true;
            }
        }
        if (ok) ok = lpbf_remove(model, elems, n, err, errlen);
        if (!ok) snprintf(code, codelen, "SOLVER_FAILED");
        lc->store_stage = 2;
        if (ok && store_times) store_time(lc, model, t_next, &cap, NULL);
        if (ok) measure_part(lc, model, &lc->dist[2]);
        if (ok) lc->tip_after_support_removal = tip_uz(lc, lpbf_u(model)), lc->umax_final = part_umax(lc, model);
        if (ok && together) lc->tip_after = lc->tip_after_support_removal, lc->umax_after_cut = lc->umax_final;
    }
    if (ok) {
        lc->springback = lc->tip_after - lc->tip_before;
        lc->peak_vm_after = c->noutputs ? c->mech_peak[c->noutputs - 1] : 0;
        lc->peak_vm_part_after = c->noutputs ? lc->last_peak_part : 0;
        double r[3];
        lc->plate_reaction = lpbf_plate_reaction(model, r);
        lc->equilibrium_error = lpbf_equilibrium_error(model);
        lc->solves = lpbf_solves(model);
        lc->peak_plastic_strain = lpbf_peak_plastic_strain(model);
        lc->newton_iterations = lpbf_newton_iterations(model);
        lc->last_newton_residual = lpbf_last_newton_residual(model);
        lc->seconds = now_s() - t0;
        lpbf_solver_stats(model, &lc->solver);
    }
    /* the service stage (section 19): after everything the build reports was taken, so that none of it changes */
    memset(&lc->service, 0, sizeof lc->service);
    lc->service.stored_time = lc->service.as_built_time = -1;
    if (ok && lc->s.service) {
        job_progress(job, phi, "the service load");
        double ts = c->noutputs ? c->times[c->noutputs - 1] + 1.0 : layers + 1.0;
        ok = lpbf_service_run(lc, model, store_times, &cap, ts, store_times ? c->noutputs - 1 : -1, code, codelen, err, errlen);
    }
    lpbf_free(model);
    floating_free(fl);
    free(layer_of), free(elems);
    free(ltab), free(lfirst), free(lcount), free(each);
    return ok;
}

/* ------------------------------------------------------------------------------------------------ the service stage */

/* The stage as lpbf_build_once runs it (section 19): the release, then the load; a step that does not converge keeps the
 * build: the build's results stand, nothing is stored for the stage, and results.service says where it stopped. Factored
 * out of lpbf_build_once unchanged on 2026-11-07 (section 22.3), so that the record of a release that does not converge
 * can be checked (V22c). */
bool lpbf_service_run(LpbfCase *lc, LpbfModel *model, bool store_times, int *cap, double ts, int as_built, char *code, size_t codelen,
                      char *err, size_t errlen) {
    bool released = lpbf_service_release(lc, model, code, codelen, err, errlen);
    bool ok = released && lpbf_service_load(lc, model, store_times, cap, ts, code, codelen, err, errlen);
    lc->service.as_built_time = as_built;
    if (!ok && lpbf_last_step_unconverged(model)) {
        LpbfService *sv = &lc->service;
        sv->failed = true, sv->ran = false, sv->stored_time = -1;
        snprintf(sv->stopped_in, sizeof sv->stopped_in, "%s", released ? "load" : "release");
        snprintf(sv->error, sizeof sv->error, "%s", err);
        sv->newton_residual = lpbf_last_newton_residual(model);
        if (codelen) code[0] = 0;
        if (errlen) err[0] = 0;
        ok = true;
    }
    return ok;
}

/* The project's held components and nodal loads (lc->c.mech, as static_model_build maps them for analysis_run) at the
 * case's nodes: the part's nodes come first, the supports' were appended after them (add_supports). */
static void service_expand(const LpbfCase *lc, unsigned char *fix, double *fnodal) {
    const ThermalCase *c = &lc->c;
    const StaticModel *m = &c->mech;
    memset(fix, 0, 3 * (size_t)c->nnodes);
    memset(fnodal, 0, 3 * (size_t)c->nnodes * sizeof(double));
    size_t n = 3 * (size_t)(m->nnodes < c->nnodes ? m->nnodes : c->nnodes);
    for (size_t i = 0; i < n; i++) {
        if (m->fixed) fix[i] = m->fixed[i] != 0;
        if (m->nodal_force) fnodal[i] = m->nodal_force[i];
    }
}

static double service_density(const StaticModel *m, int e) {
    if (m->nmat < 1) return 0;
    int k = m->elem_mat && e < m->nelems ? m->elem_mat[e] : 0;
    return m->mat[k >= 0 && k < m->nmat ? k : 0].density;
}

/* the position of Gauss point g of element e (m) */
static void gauss_xyz(const ThermalCase *c, int e, int g, double x[3]) {
    double N[8], dN[8][3];
    const double G = 1 / sqrt(3.0);
    hex8_shape(HEX8_XI[g][0] * G, HEX8_XI[g][1] * G, HEX8_XI[g][2] * G, N, dN);
    x[0] = x[1] = x[2] = 0;
    for (int a = 0; a < 8; a++)
        for (int k = 0; k < 3; k++) x[k] += N[a] * c->xyz[3 * (size_t)c->conn[8 * (size_t)e + (size_t)a] + (size_t)k];
}

bool lpbf_service_release(LpbfCase *lc, LpbfModel *model, char *code, size_t codelen, char *err, size_t errlen) {
    ThermalCase *c = &lc->c;
    LpbfService *sv = &lc->service;
    memset(sv, 0, sizeof *sv);
    sv->stored_time = -1, sv->peak_elem = sv->peak_service_elem = sv->peak_residual_elem = sv->alpha_added_elem = sv->nominal_elem = -1;
    double t0 = now_s();
    int solves0 = lpbf_solves(model), newton0 = lpbf_newton_iterations(model);
    size_t nn = (size_t)c->nnodes, ne = (size_t)c->nelems;
    bool ok = false;
    int *elems = malloc((ne ? ne : 1) * sizeof(int));
    unsigned char *node = calloc(nn ? nn : 1, 1), *fix = malloc(3 * (nn ? nn : 1)), *hold = NULL;
    double *fnodal = malloc(3 * (nn ? nn : 1) * sizeof(double)), *u_before = NULL, *rel = NULL;
    if (!elems || !node || !fix || !fnodal) goto oom;
    /* 1. what is not joined to the part across faces (the stubs a cut leaves on the plate) leaves with the plate */
    if (mark_islands(c) < 0) goto oom;
    const unsigned char *act = lpbf_active(model);
    int nrem = 0;
    for (size_t e = 0; e < ne; e++) {
        if (!act[e]) continue;
        if (c->elem_group[e] != 0) elems[nrem++] = (int)e;
        else
            for (int a = 0; a < 8; a++) node[c->conn[8 * e + (size_t)a]] = 1;
    }
    service_expand(lc, fix, fnodal);
    /* a held or loaded node on no element of the part as it is used: an element never activated (floating defer) */
    for (size_t n = 0; n < nn; n++) {
        bool held = fix[3 * n] || fix[3 * n + 1] || fix[3 * n + 2];
        bool loaded = fnodal[3 * n] != 0 || fnodal[3 * n + 1] != 0 || fnodal[3 * n + 2] != 0;
        if ((held || loaded) && !node[n]) {
            snprintf(code, codelen, "PRECONDITION_FAILED");
            snprintf(err, errlen, "the service stage cannot run: the %s node at (%.4g, %.4g, %.4g) mm lies on no element of the part as it "
                                  "is used (an element the build never activated, or one the cut or the support removal took away); move the "
                                  "condition onto the part (lpbf-build.md section 19)",
                     held ? "held" : "loaded", 1e3 * c->xyz[3 * n], 1e3 * c->xyz[3 * n + 1], 1e3 * c->xyz[3 * n + 2]);
            goto done;
        }
    }
    if (nrem > 0) {
        if (!lpbf_remove(model, elems, nrem, err, errlen)) {
            snprintf(code, codelen, "SOLVER_FAILED");
            goto done;
        }
        sv->left_on_plate = nrem;
    }
    /* 2. a part that the plate still holds is taken off it: held 3-2-1, the plate's forces released onto it */
    if (!lc->held_321) {
        hold = calloc(3 * (nn ? nn : 1), 1);
        u_before = malloc(3 * (nn ? nn : 1) * sizeof(double)), rel = calloc(3 * (nn ? nn : 1), sizeof(double));
        if (!hold || !u_before || !rel) goto oom;
        if (!hold_321(lc, hold)) {
            snprintf(code, codelen, "SOLVER_FAILED");
            snprintf(err, errlen, "the service stage takes the part off the plate, and no three nodes of its lowest plane could hold it "
                                  "statically determinately");
            goto done;
        }
        memcpy(u_before, lpbf_u(model), 3 * nn * sizeof(double));
        if (!lpbf_release_hold(model, hold, rel, err, errlen)) {
            snprintf(code, codelen, "SOLVER_FAILED");
            goto done;
        }
        sv->released = true;
        const double *u = lpbf_u(model);
        for (size_t n = 0; n < nn; n++) {
            const double *q = rel + 3 * n;
            sv->release_max = fmax(sv->release_max, sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]));
            for (int k = 0; k < 3; k++) sv->release_resultant[k] += q[k];
            if (!node[n]) continue;
            double d[3] = {u[3 * n] - u_before[3 * n], u[3 * n + 1] - u_before[3 * n + 1], u[3 * n + 2] - u_before[3 * n + 2]};
            sv->release_umax_change = fmax(sv->release_umax_change, sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]));
        }
    }
    double r[3];
    sv->hold_after_release = lpbf_plate_reaction(model, r); /* the 3-2-1 hold: round-off once the part is self-equilibrated */
    /* 3. mounted stress-free in the project's fixed selections: they constrain the increments from now on */
    lpbf_set_fixed(model, fix);
    for (size_t n = 0; n < nn; n++) {
        int k = fix[3 * n] + fix[3 * n + 1] + fix[3 * n + 2];
        sv->fixture_components += k, sv->fixture_nodes += k > 0;
    }
    ok = true;
    goto done;
oom:
    snprintf(code, codelen, "INTERNAL");
    snprintf(err, errlen, "out of memory in the service stage");
done:
    sv->solves = lpbf_solves(model) - solves0, sv->newton_iterations = lpbf_newton_iterations(model) - newton0;
    sv->seconds = now_s() - t0;
    free(elems), free(node), free(fix), free(fnodal), free(hold), free(u_before), free(rel);
    return ok;
}

bool lpbf_service_load(LpbfCase *lc, LpbfModel *model, bool store_times, int *cap, double t, char *code, size_t codelen, char *err,
                       size_t errlen) {
    ThermalCase *c = &lc->c;
    const StaticModel *m = &c->mech;
    LpbfService *sv = &lc->service;
    double t0 = now_s();
    int solves0 = lpbf_solves(model), newton0 = lpbf_newton_iterations(model);
    size_t nn = (size_t)c->nnodes, ne = (size_t)c->nelems;
    bool ok = false;
    ThreadPool *pool = NULL;
    SolidResult res;
    memset(&res, 0, sizeof res);
    const unsigned char *act = lpbf_active(model);
    int *map = malloc((ne ? ne : 1) * sizeof(int)), *conn = malloc(8 * (ne ? ne : 1) * sizeof(int)), na = 0;
    unsigned char *node = calloc(nn ? nn : 1, 1), *fix = malloc(3 * (nn ? nn : 1));
    double *u0 = malloc(3 * (nn ? nn : 1) * sizeof(double)), *s0 = malloc(48 * (ne ? ne : 1) * sizeof(double));
    double *fnodal = malloc(3 * (nn ? nn : 1) * sizeof(double)), *f = malloc(3 * (nn ? nn : 1) * sizeof(double));
    double *fint = malloc(3 * (nn ? nn : 1) * sizeof(double));
    const double *ag = lpbf_plastic_strain_gp(model);
    double *a0 = ag ? malloc(8 * (ne ? ne : 1) * sizeof(double)) : NULL;
    if (!map || !conn || !node || !fix || !u0 || !s0 || !fnodal || !f || !fint || (ag && !a0)) {
        snprintf(code, codelen, "INTERNAL");
        snprintf(err, errlen, "out of memory in the service stage");
        goto done;
    }
    for (size_t e = 0; e < ne; e++) {
        if (!act[e] || c->elem_group[e] != 0) continue;
        memcpy(conn + 8 * (size_t)na, c->conn + 8 * e, 8 * sizeof(int));
        map[na++] = (int)e;
        for (int a = 0; a < 8; a++) node[c->conn[8 * e + (size_t)a]] = 1;
    }
    /* the residual state: where the load starts from */
    memcpy(u0, lpbf_u(model), 3 * nn * sizeof(double));
    memcpy(s0, lpbf_stress(model), 48 * ne * sizeof(double));
    if (a0) memcpy(a0, ag, 8 * ne * sizeof(double));
    /* 4. the load: the project's nodal loads, and gravity integrated over the part as solid_solve integrates it */
    service_expand(lc, fix, fnodal);
    memcpy(f, fnodal, 3 * nn * sizeof(double));
    memcpy(sv->gravity, m->gravity, sizeof sv->gravity);
    bool gravity = m->gravity[0] != 0 || m->gravity[1] != 0 || m->gravity[2] != 0;
    double rho = na > 0 ? service_density(m, map[0]) : 0;
    for (int a = 0; gravity && a < na; a++) {
        int e = map[a];
        double X[8][3], fe[24], dens = service_density(m, e), b[3] = {dens * m->gravity[0], dens * m->gravity[1], dens * m->gravity[2]};
        for (int q = 0; q < 8; q++)
            for (int k = 0; k < 3; k++) X[q][k] = c->xyz[3 * (size_t)c->conn[8 * (size_t)e + (size_t)q] + (size_t)k];
        hex8_body_load(X, b, fe);
        for (int q = 0; q < 8; q++)
            for (int k = 0; k < 3; k++) {
                f[3 * (size_t)c->conn[8 * (size_t)e + (size_t)q] + (size_t)k] += fe[3 * q + k];
                sv->weight[k] += fe[3 * q + k];
            }
    }
    for (size_t n = 0; n < nn; n++)
        for (int k = 0; k < 3; k++) sv->nodal_resultant[k] += fnodal[3 * n + (size_t)k], sv->applied[k] += f[3 * n + (size_t)k];
    if (!lpbf_load(model, f, err, errlen)) {
        snprintf(code, codelen, "SOLVER_FAILED");
        goto done;
    }
    /* the record: the largest total von Mises over the part's Gauss points, and its two parts there */
    const double *st = lpbf_stress(model), *u = lpbf_u(model);
    ag = lpbf_plastic_strain_gp(model);
    for (int a = 0; a < na; a++) {
        size_t e = (size_t)map[a];
        for (int g = 0; g < 8; g++) {
            const double *tt = st + 48 * e + 6 * (size_t)g, *rr = s0 + 48 * e + 6 * (size_t)g;
            double ss[6];
            for (int k = 0; k < 6; k++) ss[k] = tt[k] - rr[k];
            double vt = lpbf_von_mises6(tt), vs = lpbf_von_mises6(ss), vr = lpbf_von_mises6(rr);
            if (sv->peak_elem < 0 || vt > sv->peak_total)
                sv->peak_total = vt, sv->peak_service_at = vs, sv->peak_residual_at = vr, sv->peak_elem = (int)e, sv->peak_gp = g;
            if (sv->peak_service_elem < 0 || vs > sv->peak_service) sv->peak_service = vs, sv->peak_service_elem = (int)e;
            if (sv->peak_residual_elem < 0 || vr > sv->peak_residual) sv->peak_residual = vr, sv->peak_residual_elem = (int)e;
            if (ag) {
                double added = ag[8 * e + (size_t)g] - a0[8 * e + (size_t)g];
                if (sv->alpha_added_elem < 0 || added > sv->alpha_added) sv->alpha_added = added, sv->alpha_added_elem = (int)e;
                sv->alpha_total = fmax(sv->alpha_total, ag[8 * e + (size_t)g]);
            }
        }
    }
    if (sv->peak_elem >= 0) gauss_xyz(c, sv->peak_elem, sv->peak_gp, sv->peak_gp_xyz);
    for (size_t n = 0; n < nn; n++) {
        if (!node[n]) continue;
        const double *q = u + 3 * n, *q0 = u0 + 3 * n;
        double d[3] = {q[0] - q0[0], q[1] - q0[1], q[2] - q0[2]};
        sv->umax_total = fmax(sv->umax_total, sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]));
        sv->umax_service = fmax(sv->umax_service, sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]));
    }
    /* the fixture's reactions: the internal force of the total stress minus the load, at the held components */
    lpbf_internal_force(model, fint);
    for (size_t n = 0; n < nn; n++)
        for (int k = 0; k < 3; k++)
            if (node[n] && fix[3 * n + (size_t)k]) sv->reaction[k] += fint[3 * n + (size_t)k] - f[3 * n + (size_t)k];
    sv->equilibrium_error = lpbf_equilibrium_error(model);
    sv->newton_residual = lpbf_last_newton_residual(model);
    /* 6. the nominal static problem: the same elements and conditions, no residual stress, linear elastic */
    {
        SolidMaterial mat = {lc->s.E, lc->s.nu, rho};
        HexModel hm = {(int)nn, na, c->xyz, conn, NULL, 1, &mat, lc->s.formulation, NULL};
        SolidLoads L = {fix, NULL, fnodal, NULL, {m->gravity[0], m->gravity[1], m->gravity[2]}};
        int threads = cpu_perf_count();
        pool = pool_create(threads > 0 ? threads : 1);
        SolidOptions opt = {lc->s.solver, lc->s.pcg_tol, 20000, 0, pool, NULL, NULL};
        char nerr[256] = "";
        sv->nominal_ok = solid_solve(&hm, &L, &opt, &res, nerr, sizeof nerr);
        if (!sv->nominal_ok) snprintf(sv->nominal_error, sizeof sv->nominal_error, "%s", nerr);
        double big = 0, diff = 0;
        for (int a = 0; sv->nominal_ok && a < na; a++) {
            size_t e = (size_t)map[a];
            for (int g = 0; g < 8; g++) {
                const double *sn = res.gp_stress + 48 * (size_t)a + 6 * (size_t)g;
                double v = lpbf_von_mises6(sn);
                if (sv->nominal_elem < 0 || v > sv->nominal_peak) sv->nominal_peak = v, sv->nominal_elem = (int)e;
                for (int k = 0; k < 6; k++) {
                    double ss = st[48 * e + 6 * (size_t)g + (size_t)k] - s0[48 * e + 6 * (size_t)g + (size_t)k];
                    big = fmax(big, fabs(sn[k])), diff = fmax(diff, fabs(ss - sn[k]));
                }
            }
        }
        for (size_t n = 0; sv->nominal_ok && n < nn; n++)
            if (node[n]) {
                const double *q = res.u + 3 * n;
                sv->nominal_umax = fmax(sv->nominal_umax, sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]));
            }
        sv->nominal_diff = big > 0 ? diff / big : diff;
    }
    /* 5. one more stored time, stage 3 */
    if (store_times) {
        lc->store_stage = 3;
        store_time(lc, model, t, cap, NULL);
        sv->stored_time = c->noutputs - 1, sv->time = t;
    }
    sv->ran = true;
    ok = true;
done:
    sv->solves += lpbf_solves(model) - solves0, sv->newton_iterations += lpbf_newton_iterations(model) - newton0;
    sv->seconds += now_s() - t0;
    solid_result_free(&res);
    if (pool) pool_destroy(pool);
    free(map), free(conn), free(node), free(fix), free(u0), free(s0), free(fnodal), free(f), free(fint), free(a0);
    return ok;
}

bool lpbf_job_run(Job *job, void *data, char *code, size_t codelen, char *err, size_t errlen) {
    LpbfCase *lc = data;
    ThermalCase *c = &lc->c;
    bool hist = lc->s.thermal.on;
    if (!lpbf_build_once(job, lc, true, 0.0, hist ? 0.90 : 0.96, code, codelen, err, errlen)) {
        lpbf_process_free(lc);
        return false;
    }
    if (hist) { /* section 23: after the build, on the same mesh; a failed solve keeps the build and says where it stopped */
        job_progress(job, 0.90, "the thermal history");
        char terr[320] = "";
        /* the job is asked for a cancel at every frame of the engine and told the progress per layer (section 23.8, R1) */
        if (!lpbf_thermal_run(lc, job, terr, sizeof terr) && job_cancel_requested(job)) {
            lpbf_process_free(lc), lpbf_thermal_free(lc);
            snprintf(code, codelen, "CANCELLED");
            snprintf(err, errlen, "cancelled during the thermal history");
            return false;
        }
    }
    /* the groups the result file and the application use: 0 part (the cut is part, it dies at the cut), 1 support */
    for (size_t e = 0; e < (size_t)c->nelems; e++)
        if (c->elem_group[e] == 3 || c->elem_group[e] == 4) c->elem_group[e] = 0;
        else if (c->elem_group[e] == 5) c->elem_group[e] = 1; /* a support in the kerf is shown as support */
    json_free(c->summary);
    c->summary = lpbf_summary_json(lc);
    char path[NV_PATH_MAX];
    path_join(path, sizeof path, c->run_dir, "results.nvt");
    job_progress(job, 0.98, "writing the results");
    if (!thermal_results_save(c, path, err, errlen)) {
        snprintf(code, codelen, "IO");
        return false;
    }
    path_join(path, sizeof path, c->run_dir, "summary.json");
    if (!json_write_file(path, c->summary, JSON_PRETTY)) {
        snprintf(code, codelen, "IO");
        snprintf(err, errlen, "cannot write %s", path);
        return false;
    }
    if (!lpbf_process_write(lc, c->run_dir, err, errlen)) { /* layers.csv and layers.json */
        lpbf_process_free(lc), lpbf_thermal_free(lc);
        snprintf(code, codelen, "IO");
        return false;
    }
    if (!lpbf_thermal_write(lc, c->run_dir, err, errlen)) { /* thermal_history.csv and thermal_history.json (section 23) */
        lpbf_process_free(lc), lpbf_thermal_free(lc);
        snprintf(code, codelen, "IO");
        return false;
    }
    lpbf_process_free(lc), lpbf_thermal_free(lc);
    job_set_summary(job, json_clone(c->summary));
    job_progress(job, 1.0, "done");
    return true;
}

/* the plate angle, the schedule and every layer's tensor, for the model description and so for the spec hash (section 21) */
static void scan_model_json(const LpbfCase *lc, JsonValue *o) {
    const LpbfSettings *s = &lc->s;
    json_set_number(o, "plate_angle_deg", lpbf_plate_angle(s));
    json_set_string(o, "plate_angle_note", "the machine angle of the part's model x axis, from machine +X toward +Y: the strain tensor is "
                                           "turned relative to the mesh by it; the mesh, the plate, the supports, the cut and the "
                                           "recoater check stay as meshed (docs/contracts/lpbf-build.md section 21)");
    if (!s->scan_frame) return;
    JsonValue *ss = json_set_object(o, "scan_strategy");
    if (s->scan.nangles > 0) {
        json_set(ss, "angles_deg", json_numbers(s->scan.angles_deg, (size_t)s->scan.nangles));
    } else {
        json_set_number(ss, "start_angle_deg", s->scan.start_deg);
        json_set_number(ss, "rotation_per_layer_deg", s->scan.rotation_deg);
    }
    json_set_number(ss, "printed_layer_mm", 1e3 * s->scan.printed_layer);
    json_set_string(ss, "printed_layer_source", s->printed_layer_source);
    json_set_string(ss, "provenance", s->scan_prov_text[0] ? s->scan_prov_text : provenance_name(s->scan_provenance));
    json_set_string(ss, "source", s->scan_source);
    json_set_string(ss, "angle_definition", "the machine angle of the scan vectors of printed layer j, from machine +X toward +Y; printed "
                                            "layer 0 is the first layer on the plate; a simulation layer lumps the printed layers whose "
                                            "mid-height lies within its elements' height");
    JsonValue *ls = json_set_object(o, "layer_strains");
    char err[256] = "";
    int layers = 0, *count = NULL;
    long *first = NULL;
    double *eps6 = strain_table(lc, NULL, &layers, &first, &count, err, sizeof err);
    if (!eps6) {
        json_set_string(ls, "error", err);
        return;
    }
    json_set_int(ls, "count", layers);
    json_set_string(ls, "components", "per simulation layer: the printed layers it lumps (first and last, 0 the first on the plate) and "
                                      "its tensor xx, yy, zz, xy, yz, zx in the model axes (tensor shear)");
    Sha256 h;
    sha256_init(&h);
    JsonValue *rows = layers <= 60 ? json_set_array(ls, "rows") : NULL;
    for (int k = 0; k < layers; k++) {
        const double *e = eps6 + 6 * (size_t)k;
        char line[256];
        int len = snprintf(line, sizeof line, "%d %ld %d %.17g %.17g %.17g %.17g %.17g %.17g\n", k + 1, first[k], count[k], e[0], e[1], e[2],
                           e[3], e[4], e[5]);
        sha256_update(&h, line, (size_t)(len > 0 ? len : 0));
        if (!rows) continue;
        JsonValue *r = json_object();
        json_set_int(r, "layer", k + 1);
        JsonValue *pl = json_array();
        json_push(pl, json_number((double)first[k])), json_push(pl, json_number((double)(first[k] + count[k] - 1)));
        json_set(r, "printed_layers", count[k] > 0 ? pl : (json_free(pl), json_null()));
        json_set_int(r, "printed_layer_count", count[k]);
        json_set(r, "eps_model_axes", json_numbers(e, 6));
        json_push(rows, r);
    }
    if (!rows) json_set_string(ls, "rows_note", "more than 60 layers: every row is in layers.csv; the hash covers them all");
    unsigned char dg[32];
    char hex[65];
    sha256_final(&h, dg);
    sha256_hex(dg, hex);
    json_set_string(ls, "sha256", hex);
    json_set_string(ls, "sha256_of", "one line per layer: its number, first printed layer, count and the six components, as printf "
                                     "\"%d %ld %d %.17g x 6\\n\"");
    free(eps6), free(first), free(count);
}

JsonValue *lpbf_model_json(const LpbfCase *lc) {
    const ThermalCase *c = &lc->c;
    JsonValue *o = json_object();
    json_set_string(o, "analysis", "lpbf_build");
    json_set_string(o, "mode", lc->s.whole_part ? "whole_part" : "layer_by_layer");
    json_set_int(o, "nodes", c->nnodes);
    json_set_int(o, "elements", c->nelems);
    if (lc->s.max_element_size > 0) {
        json_set_int(o, "uniform_elements", lc->uniform_elements);
        json_set_int(o, "hanging_nodes", c->nhang);
        json_set_int(o, "part_elements", lc->part_elements);
        json_set_int(o, "support_elements", lc->support_elements);
    }
    json_set_string(o, "mesh_hash", c->mesh_hash);
    json_set(o, "element_size_mm", json_vec3(1e3 * c->h[0], 1e3 * c->h[1], 1e3 * c->h[2]));
    json_set_string(o, "body", c->nbodies > 0 ? c->body_name[0] : "");
    json_set_number(o, "layer_thickness_mm", 1e3 * lc->s.layer_thickness);
    if (lc->s.angle_given) json_set_number(o, "build_orientation", lc->s.plate_angle); /* section 21 */
    else json_set_string(o, "build_orientation", lc->s.orientation ? "Y" : "X");
    if (lc->s.defer_floating) json_set_string(o, "floating", "defer"); /* absent: with_layer, as always */
    if (lc->s.yield_all_elements) json_set_string(o, "yield_check_scope", "all_elements"); /* absent: the part */
    bool general = lpbf_strain_general(&lc->s);
    JsonValue *st = json_set_object(o, "inherent_strain");
    if (lc->s.scan_frame) { /* section 21 */
        json_set_number(st, "e_parallel", lc->s.eps[0]), json_set_number(st, "e_perpendicular", lc->s.eps[1]);
        json_set_number(st, "e_zz", lc->s.eps[2]);
        json_set_string(st, "frame", "scan frame: e_parallel along the scan vectors, e_perpendicular across them in the plane, e_zz along "
                                     "the build direction; each printed layer's tensor is turned by its hatch angle minus the plate angle "
                                     "and averaged over the printed layers of its simulation layer (layer_strains)");
    } else {
        json_set_number(st, "exx", lc->s.eps[0]), json_set_number(st, "eyy", lc->s.eps[1]), json_set_number(st, "ezz", lc->s.eps[2]);
        if (lc->s.has_shear) {
            json_set_number(st, "exy", lc->s.eps_shear[0]), json_set_number(st, "eyz", lc->s.eps_shear[1]);
            json_set_number(st, "ezx", lc->s.eps_shear[2]);
        }
        json_set_string(st, "frame", "machine frame, as given");
        if (general) { /* the tensor turned onto the model axes by the plate angle */
            double E[6] = {lc->s.eps[0], lc->s.eps[1], lc->s.eps[2], lc->s.eps_shear[0], lc->s.eps_shear[1], lc->s.eps_shear[2]}, m6[6];
            lpbf_rotate_z(E, -lpbf_plate_angle(&lc->s), m6);
            json_set(st, "applied_to_model_axes", json_numbers(m6, 6));
        } else {
            json_set(st, "applied_to_model_axes", json_vec3(lc->eps_model[0], lc->eps_model[1], lc->eps_model[2]));
        }
    }
    if (general) json_set_string(st, "components", "tensor components xx, yy, zz, xy, yz, zx in the model axes (eps_xy = gamma_xy / 2; the "
                                                   "solver's eigenstrain receives gamma_xy = 2 eps_xy)");
    json_set_string(st, "source", lc->s.strain_source);
    json_set_string(st, "provenance", lc->s.prov_text[0][0] ? lc->s.prov_text[0] : provenance_name(lc->s.strain_provenance));
    if (lc->s.fitted_json[0]) { /* section 22.1: what the fit was made on, as given */
        JsonValue *fv = json_parse(lc->s.fitted_json, strlen(lc->s.fitted_json), NULL, NULL);
        if (fv) json_set(st, "fitted", fv);
    }
    const JsonValue *en = lc->s.strain_library[0] ? lpbf_strain_entry(lc->s.strain_library) : NULL;
    if (en) { /* the library entry, with what it was fitted on and how far it carried (section 15) */
        json_set_string(st, "library", lc->s.strain_library);
        JsonValue *le = json_set_object(st, "library_entry");
        static const char *const KEEP[] = {"title", "alloy", "material_ids", "machine", "printed_layer_um", "fitted_with", "calibration",
                                           "tested_blind", "in_sample_check", "record", "applies_to"};
        for (size_t i = 0; i < sizeof KEEP / sizeof KEEP[0]; i++)
            if (json_get(en, KEEP[i])) json_set(le, KEEP[i], json_clone(json_get(en, KEEP[i])));
        json_set_string(le, "file", "src/ctl/lpbf_strains.json");
    }
    if (general) scan_model_json(lc, o); /* section 21 */
    JsonValue *mt = json_set_object(o, "material");
    json_set_string(mt, "id", lc->material_id);
    if (lc->material_name[0]) json_set_string(mt, "name", lc->material_name);
    json_set_string(mt, "status", lc->material_status);
    json_set_string(mt, "elastic_constants_from", lc->s.material_E_given && lc->s.material_nu_given
        ? "given with the request, and they agree with the material assigned to the body"
        : (lc->s.material_E_given || lc->s.material_nu_given ? "partly given with the request (agreeing with the assigned material), the rest from it"
                                                              : "the material assigned to the body, at 20 degC"));
    if (lc->material_source[0]) json_set_string(mt, "source", lc->material_source);
    if (isfinite(lc->material_yield)) json_set_number(mt, "yield_strength_mpa", lc->material_yield / 1e6);
    json_set_number(mt, "youngs_modulus_mpa", lc->s.E / 1e6);
    json_set_number(mt, "poissons_ratio", lc->s.nu);
    json_set_string(mt, "provenance", lc->s.prov_text[1][0] ? lc->s.prov_text[1] : provenance_name(lc->s.material_provenance));
    json_set_string(mt, "note", "a body loaded only by an eigenstrain has a displacement field that does not depend on the modulus; it sets the stresses");
    lpbf_process_model_json(&lc->s.process, lc->s.layer_thickness, o); /* lpbf_layers.c */
    lpbf_thermal_model_json(&lc->s.thermal, o); /* section 23, only when asked for (lpbf_thermal.c) */
    if (lc->s.service) { /* section 19: the conditions it applies are part of the model, and so of the spec hash */
        const StaticModel *m = &c->mech;
        JsonValue *sv = json_set_object(o, "service");
        json_set_string(sv, "stage", "after the build's last stage: the part taken off the plate if it still stands on it (held 3-2-1 on its "
                                     "lowest plane, the plate's forces released), mounted stress-free in the project's fixed selections and "
                                     "loaded by the project's loads and gravity on the same model (docs/contracts/lpbf-build.md section 19)");
        JsonValue *cd = json_set_array(sv, "conditions");
        for (int b = 0; b < m->nbc; b++) {
            const SaBcInfo *bi = &m->bc[b];
            if (bc_is_thermal(bi->kind)) continue;
            JsonValue *q = json_object();
            json_set_string(q, "name", bi->name);
            json_set_string(q, "kind", bc_kind_name(bi->kind));
            if (bi->selection[0]) json_set_string(q, "selection", bi->selection);
            json_set_int(q, "nodes", bi->nodes);
            if (!bc_is_constraint(bi->kind)) json_set(q, "applied_n", json_vec3(bi->applied[0], bi->applied[1], bi->applied[2]));
            json_push(cd, q);
        }
        if (m->gravity[0] != 0 || m->gravity[1] != 0 || m->gravity[2] != 0)
            json_set(sv, "gravity_m_s2", json_vec3(m->gravity[0], m->gravity[1], m->gravity[2]));
    }
    if (lc->s.has_cut) {
        JsonValue *cut = json_set_object(o, "cut");
        json_set_number(cut, "height_mm", 1e3 * lc->s.cut_height);
        if (lc->cut_with_supports)
            json_set_string(cut, "with_supports", "the cut freed a part standing on supports: the kerf, the stub below it "
                                                  "and the supports were removed in one step, the part then held 3-2-1");
        json_set_number(cut, "kerf_mm", 1e3 * lc->s.cut_kerf);
        json_set_number(cut, "from_x_mm", 1e3 * lc->s.cut_from_x);
        json_set_string(cut, "from_x_measured_from", "the part's own minimum x (its fixed end), not the build frame origin");
        json_set_int(cut, "elements_removed", lc->elements_cut);
        json_set_string(cut, "rule", "every element beyond from_x whose z extent crosses the kerf band is removed; what lies before it keeps the part on the plate");
        json_set_string(cut, "provenance", lc->s.prov_text[2][0] ? lc->s.prov_text[2] : provenance_name(lc->s.cut_provenance));
    }
    return o;
}

static void elem_centroid(const ThermalCase *c, int e, double x[3]);

/* the label of the supports' index, decided by F3 and F5 of supports.md section 6 (their outcome is recorded there):
 * F3 met for section means (the homogenised section-mean wall stress within 4.2 % of explicit walls), F5 not met (an
 * IN718 slab with the library's calibrated bridge strain gave an index of 11.1); amended after the review of 2026-11-07,
 * since the index takes sigma_zz alone and leaves out the transverse shear a wall carries, so it is not a bound */
#define SFAIL_LABEL LPBF_SUPPORT_INDEX_LABEL
#define SFAIL_LABEL_REASON                                                                                                         \
    "the supports are elastic, so no yield caps their stress: on a plausible case (supports.md section 6, F5: an IN718 slab on "  \
    "block supports with the library's calibrated bridge strain) the index came out at 11.1. The index takes sigma_zz alone and " \
    "leaves out the transverse shear (tau_yz, tau_zx, transverse_shear_mpa) and the multiaxial state of a wall, so it is not a "  \
    "bound: below 1 does not show that the walls stay elastic, and above 1 the normal wall stress alone exceeds the strength "    \
    "there, by an amount the number does not give. It is the largest over single support elements: F3 found the homogenised "     \
    "section-mean wall stress within 4.2 % of explicit walls, and the element maximum 35 % above the explicit walls' element "   \
    "maximum on the same slab, at the corners where the walls meet the plate. There it grows as the voxels shrink (F4's slab: "  \
    "0.84, 1.89 and 3.38 at 1, 0.5 and 0.25 mm voxels, the tear-off index likewise), so it is not a converged number"

/* the band of a support element, in an object of supports.failure: its place among the listed bands, its depth below the
 * part and the a_z its wall stress was divided by (supports.md section 6, after the review) */
static void sfail_band(const LpbfCase *lc, JsonValue *q, int e) {
    const ThermalCase *c = &lc->c;
    int b = e >= 0 && c->elem_band ? c->elem_band[e] : -1;
    if (b < 0 || b >= c->support_nbands) return;
    json_set_number(q, "area_fraction_z", c->support_band_area_z[b]);
    for (int i = 0; i < lc->support_nband; i++)
        if (lc->support_band[i].index == b) {
            json_set_int(q, "band", i);
            if (lc->support_band[i].d0 < 0) json_set_string(q, "band_depth", "the whole column below the tooth band");
            else {
                double dd[2] = {1e3 * lc->support_band[i].d0, 1e3 * lc->support_band[i].d1};
                json_set(q, "band_depth_below_part_mm", json_numbers(dd, 2));
            }
            return;
        }
    json_set_string(q, "band", "not among the listed bands (results.supports.homogenised.unit_cells_solved counts them all)");
}

static void sfail_when(const LpbfCase *lc, JsonValue *o, int stage, int layer) {
    char w[64];
    if (stage == 0) snprintf(w, sizeof w, "layer %d of %d", layer + 1, lc->layers);
    else snprintf(w, sizeof w, "%s", stage == 4 ? "the stress relief" : "the cut");
    json_set_string(o, "when", w);
}

/* supports.failure (supports.md section 6) */
static void sfail_json(const LpbfCase *lc, JsonValue *sp) {
    const LpbfSupportFailure *f = &lc->sfail;
    const ThermalCase *c = &lc->c;
    JsonValue *fo = json_set_object(sp, "failure");
    json_set_bool(fo, "computed", f->computed);
    if (!f->computed) {
        json_set_string(fo, "why", f->why[0] ? f->why : "the build did not reach the supports");
        return;
    }
    double x[3], S = f->strength;
    JsonValue *so = json_set_object(fo, "strength");
    json_set_number(so, "value_mpa", S / 1e6);
    json_set_string(so, "what", f->strength_what);
    json_set_string(so, "source", f->strength_source[0] ? f->strength_source : "the material record states no source for it");
    json_set_string(so, "why_yield", "yield, not tensile strength: the index says where the support stops being elastic, and an "
                                     "elastic support stress above it is not a number to trust beyond that point");
    double largest = fmax(f->tension, f->compression) / S;
    json_set_number(fo, "largest_index", largest);
    for (int k = 0; k < 2; k++) {
        JsonValue *q = json_set_object(fo, k ? "compression" : "tension");
        int e = k ? f->compression_elem : f->tension_elem;
        double w = k ? f->compression : f->tension;
        json_set_number(q, "wall_stress_mpa", w / 1e6);
        json_set_number(q, "index", w / S);
        if (e >= 0) {
            elem_centroid(c, e, x);
            json_set_int(q, "element", e);
            json_set(q, "element_centre_mm", json_vec3(1e3 * x[0], 1e3 * x[1], 1e3 * x[2]));
            sfail_band(lc, q, e);
            sfail_when(lc, q, k ? f->compression_stage : f->tension_stage, k ? f->compression_layer : f->tension_layer);
            json_set_number(q, "transverse_shear_mpa", (k ? f->compression_shear : f->tension_shear) / 1e6);
        } else
            json_set_string(q, "note", k ? "no support element was in compression" : "no support element was in tension");
    }
    if (f->exceeded) {
        JsonValue *q = json_set_object(fo, "first_exceeded");
        json_set_number(q, "index", f->first_index);
        elem_centroid(c, f->first_elem, x);
        json_set_int(q, "element", f->first_elem);
        json_set(q, "element_centre_mm", json_vec3(1e3 * x[0], 1e3 * x[1], 1e3 * x[2]));
        sfail_band(lc, q, f->first_elem);
        sfail_when(lc, q, f->first_stage, f->first_layer);
    } else
        json_set_string(fo, "first_exceeded", "never: the index stayed at or below 1 during the build");
    if (f->at_removal) {
        JsonValue *q = json_set_object(fo, "at_removal");
        json_set_number(q, "tear_off_index", fabs(f->removal_wall) / S);
        json_set_number(q, "wall_stress_mpa", f->removal_wall / 1e6);
        json_set_int(q, "interface_elements", f->interface_elements);
        if (f->removal_elem >= 0) {
            elem_centroid(c, f->removal_elem, x);
            json_set_int(q, "element", f->removal_elem);
            json_set(q, "element_centre_mm", json_vec3(1e3 * x[0], 1e3 * x[1], 1e3 * x[2]));
            sfail_band(lc, q, f->removal_elem);
        }
        json_set_string(q, "definition", "over the interface elements (support elements directly below a part element) just before the "
                                         "support removal: the largest |sigma_zz| / a_z over the strength; the forces the supports exert "
                                         "on the part there, the tear-off, are those elements' internal forces");
    } else
        json_set_string(fo, "at_removal", "the supports stay on (supports.remove false): no removal");
    JsonValue *bl = json_set_array(fo, "bands");
    for (int i = 0; i < f->nband; i++) {
        JsonValue *o = json_object();
        if (lc->support_band[i].d0 < 0) json_set_string(o, "depth", "the whole column below the tooth band");
        else {
            double dd[2] = {1e3 * lc->support_band[i].d0, 1e3 * lc->support_band[i].d1};
            json_set(o, "depth_below_part_mm", json_numbers(dd, 2));
        }
        json_set_number(o, "area_fraction_z", lc->support_band[i].p.area_z);
        json_set_number(o, "largest_index", f->band_wall[i] / S);
        json_push(bl, o);
    }
    json_set_int(fo, "states_measured", f->states);
    json_set_string(fo, "label", SFAIL_LABEL);
    json_set_string(fo, "label_reason", SFAIL_LABEL_REASON);
    json_set_string(fo, "definition", "the wall stress estimate of a support element is its macroscopic sigma_zz (the mean of its eight "
                                      "Gauss points) over a_z, its band's load-bearing horizontal area fraction from the unit cell's "
                                      "voxels (area_fraction_z), tension and compression apart; the index is its magnitude over the "
                                      "strength, after every layer, the stress relief and the cut while the supports stand, and the "
                                      "reported values are maxima over single support elements, not section means. The supports are "
                                      "elastic (no yield) and the index takes sigma_zz alone: above 1 the elastic normal wall stress "
                                      "exceeds the strength there; transverse_shear_mpa is the macroscopic transverse shear of the same "
                                      "element at the same state, sqrt(tau_yz^2 + tau_zx^2), which the index leaves out");
    json_set_string(fo, "not_covered", "the transverse shear and the multiaxial state of a wall (the index takes sigma_zz alone); a "
                                       "value independent of the voxel size (the element maximum sits at the corners where the walls "
                                       "meet the plate or the part, and grows as the voxels shrink); stress "
                                       "concentrations below the voxel size (tooth tips, wall crossings); thermal cracking; fatigue "
                                       "under the recoater; buckling of thin walls in compression; a homogenised support's pitch (it "
                                       "cannot show a part overhanging its last wall or bending between walls, supports.md S5b and S10)");
    json_set_string(fo, "verification", "docs/contracts/supports.md section 6, F1 to F5");
}

/* the supports as generated: type, parameters with their sources, what was served, volume, contact, the homogenised
 * bands; after the run also the removal, the tear-off and the hold */
static void supports_fill(const LpbfCase *lc, JsonValue *sp, bool after_run) {
    json_set_int(sp, "elements", lc->support_elements);
    json_set_int(sp, "part_elements", lc->part_elements);
    const SupportSpec *st = &lc->s.support;
    json_set_string(sp, "type", support_type_name(st->type));
    if (st->type == SUPPORT_HOMOGENEOUS) json_set_number(sp, "stiffness_fraction", lc->s.support_fraction);
    JsonValue *pa = json_set_array(sp, "parameters"), *as = json_set_array(sp, "assumed");
    for (int i = 0; i < lc->s.support_nparam; i++) {
        JsonValue *o = json_object();
        json_set_string(o, "name", lc->s.support_param[i].name);
        json_set_number(o, "value", lc->s.support_param[i].value);
        json_set_string(o, "unit", lc->s.support_param[i].unit);
        json_set_string(o, "provenance", lc->s.support_param[i].prov);
        json_set_string(o, "source", lc->s.support_param[i].source);
        json_push(pa, o);
        if (!strcmp(lc->s.support_param[i].prov, "assumed")) json_push(as, json_string(lc->s.support_param[i].name));
    }
    json_set_number(sp, "volume_mm3", 1e9 * lc->support_volume);
    json_set_number(sp, "contact_area_mm2", 1e6 * lc->support_contact_area);
    json_set_number(sp, "contact_fraction", lc->support_contact_fraction);
    json_set_int(sp, "columns_dropped_for_offset", lc->support_columns_offset);
    JsonValue *hm = json_set_object(sp, "homogenised");
    json_set_int(hm, "unit_cells_solved", lc->support_bands_total);
    json_set_string(hm, "applied", lc->s.support.type == SUPPORT_HOMOGENEOUS
        ? "the given fraction scales each support element's isotropic stiffness and, with plasticity, its yield stress"
        : "each support element takes the full orthotropic stiffness matrix of its band, from the periodic unit cell, times "
          "the relative density; supports stay elastic (no yield). The conduction fractions are for the heat model");
    JsonValue *bl = json_set_array(hm, "bands");
    for (int i = 0; i < lc->support_nband; i++) {
        const SupportCellProps *pr = &lc->support_band[i].p;
        JsonValue *o = json_object();
        if (lc->support_band[i].d0 < 0) json_set_string(o, "depth", "the whole column below the tooth band");
        else {
            double dd[2] = {1e3 * lc->support_band[i].d0, 1e3 * lc->support_band[i].d1};
            json_set(o, "depth_below_part_mm", json_numbers(dd, 2));
        }
        if (lc->support_band[i].height > 0) json_set_number(o, "support_height_mm", 1e3 * lc->support_band[i].height);
        json_set_int(o, "elements", lc->support_band[i].elements);
        json_set_number(o, "solid_fraction", pr->solid_fraction);
        json_set_number(o, "stiffness_vertical", pr->stiff_z);
        json_set_number(o, "stiffness_lateral", pr->stiff_x);
        json_set_number(o, "conduction_vertical", pr->cond_z);
        json_set_number(o, "conduction_lateral_x", pr->cond_x);
        json_set_number(o, "conduction_lateral_y", pr->cond_y);
        json_set_number(o, "surface_per_volume_per_mm", 1e-3 * pr->surface_per_volume);
        if (lc->s.support.type != SUPPORT_HOMOGENEOUS) json_set_number(o, "area_fraction_z", pr->area_z); /* supports.md section 6 */
        json_set_int(o, "voxels_per_pitch", pr->voxels_per_pitch);
        json_push(bl, o);
    }
    if (after_run && lc->s.remove_supports) {
        JsonValue *to = json_set_object(sp, "tear_off");
        json_set_number(to, "largest_nodal_force_n", lc->tearoff_max);
        json_set_number(to, "sum_of_nodal_force_magnitudes_n", lc->tearoff_sum);
        json_set(to, "resultant_n", json_vec3(lc->tearoff_resultant[0], lc->tearoff_resultant[1], lc->tearoff_resultant[2]));
        json_set_string(to, "definition", "the forces the removed elements exerted on the part that stays, at the nodes they "
                                          "share with it, just before removal: the load the part releases when they go. On an "
                                          "adaptive mesh it includes the forces of the hanging-node constraints that leave with "
                                          "them, and the part's nodes include the hanging nodes on its coarse elements' faces. "
                                          "The resultant is zero when the part stood on them alone");
    }
    if (after_run) sfail_json(lc, sp); /* supports.md section 6 */
    json_set_string(sp, "source", lc->s.support_source);
    json_set_string(sp, "provenance", lc->s.support_prov_text[0] ? lc->s.support_prov_text
                                                                 : provenance_name(lc->s.support_provenance));
    json_set_bool(sp, "removed", lc->s.remove_supports);
    if (!after_run) goto rule;
    json_set_bool(sp, "held_3_2_1_after_removal", lc->held_321);
    json_set_int(sp, "island_elements_removed_with_them", lc->island_elements);
    if (lc->held_321)
        json_set_string(sp, "reference_after_removal", "the part stood on its supports only, so after their removal "
                        "it is held statically determinately on its lowest plane (3-2-1); displacements after the "
                        "removal are measured in that frame, which does not restrain the springback but does decide "
                        "where the zero of the displacement is");
    if (lc->s.has_cut && lc->s.cut_from_x > 0) /* a cantilever's tip; any part has the distortion states */
        json_set_number(sp, "tip_uz_after_support_removal_mm", 1e3 * lc->tip_after_support_removal);
    json_set_number(sp, "max_displacement_after_support_removal_mm", 1e3 * lc->umax_final);
rule:
    if (lc->s.support_rule != 1) {
        json_set_string(sp, "rule", lc->s.support_rule == 2 ? "overhang_all" : "overhang");
        json_set_number(sp, "critical_angle_deg", lc->s.support_angle * 180.0 / M_PI);
        json_set_string(sp, "critical_angle_source", lc->s.support_angle_source);
        json_set_int(sp, "supported_faces", lc->support_faces);
        json_set_int(sp, lc->s.support_rule == 2 ? "faces_standing_on_the_part_supported_too" : "faces_that_would_stand_on_the_part",
                     lc->support_faces_on_part);
        json_set_int(sp, "downward_faces_steeper_than_the_angle", lc->support_faces_steep);
        json_set_string(sp, "model", lc->s.support_rule == 2
            ? "a sensitivity, not the rule: a downward voxel face gets support where a face of the STL flatter than the "
              "critical angle lies over it, down to the plate or to the part below it, channels included. A homogenised "
              "lattice at this fraction of the solid's stiffness and, with plasticity, of its yield stress, activated with "
              "its layer and strained like the part"
            : "a downward voxel face gets support where a face of the STL flatter than the "
              "critical angle lies over it and the column below reaches the plate through empty "
              "space; a column that would stand on the part, as inside a closed channel, gets "
              "none. The support is of the given type, homogenised from its explicitly solved unit "
              "cell (homogenised.bands), activated with its layer and strained like the part");
    } else {
        json_set_string(sp, "rule", "every_column");
        json_set_string(sp, "model", "every voxel column below a part element, down to the plate at z = 0, that is not "
                                     "part (the wave-4 rule); a homogenised lattice at this fraction of the solid's "
                                     "stiffness and, with plasticity, of its yield stress");
    }
}

JsonValue *lpbf_supports_json(const LpbfCase *lc) {
    JsonValue *sp = json_object();
    supports_fill(lc, sp, false);
    return sp;
}

/* a cantilever-type cut: the part stays on the plate before from_x and its free end is the largest x, so u_z there is
 * the protocol's tip deflection. Any other part has no tip, only the distortion states (section 15) */
static bool is_cantilever(const LpbfCase *lc) { return lc->s.has_cut && lc->s.cut_from_x > 0; }

static const char *stage_text(const LpbfCase *lc, int stage) {
    if (stage == 0) return "a layer of the build";
    if (stage == 1) return "after the cut";
    if (stage == 3) return "service";
    return lc->cut_with_supports ? "after the cut and the support removal (one step)" : "after the support removal";
}

/* the yield strength the check compares with: the plasticity's when it is on, else the material's; NAN when none */
static double yield_for_check(const LpbfCase *lc, const char **from) {
    if (lc->s.yield_stress > 0) {
        *from = "the plasticity's yield strength";
        return lc->s.yield_stress;
    }
    *from = "the yield strength of the assigned material at 20 degC";
    return isfinite(lc->material_yield) && lc->material_yield > 0 ? lc->material_yield : NAN;
}

static void elem_centroid(const ThermalCase *c, int e, double x[3]) {
    x[0] = x[1] = x[2] = 0;
    for (int a = 0; a < 8; a++)
        for (int k = 0; k < 3; k++) x[k] += c->xyz[3 * (size_t)c->conn[8 * (size_t)e + (size_t)a] + (size_t)k] / 8;
}

/* results.service (section 19), and its warning */
void lpbf_service_json(const LpbfCase *lc, JsonValue *r, JsonValue *warnings) {
    const ThermalCase *c = &lc->c;
    const StaticModel *m = &c->mech;
    const LpbfService *sv = &lc->service;
    JsonValue *o = json_set_object(r, "service");
    double x[3];
    json_set_string(o, "stage", "service");
    json_set_int(o, "stage_index", 3);
    json_set_bool(o, "converged", !sv->failed);
    if (sv->stored_time >= 0) json_set_int(o, "stored_time_index", sv->stored_time), json_set_number(o, "stored_time", sv->time);
    if (sv->as_built_time >= 0) {
        json_set_int(o, "as_built_time_index", sv->as_built_time);
        json_set_string(o, "as_built_time_definition", "the build's last stored time, after the cut or the support removal and before the "
                                                       "release and the load. results_query, results_probe, results_render and "
                                                       "results_export default to the last stored time, the service state when there is "
                                                       "one: pass this as time_index for the as-built part");
    }
    json_set_string(o, "label", "model_only");
    json_set_string(o, "label_reason", "the residual stress comes from an inherent strain, a calibrated input fitted to distortion only "
                                       "(lpbf_calibrate: the fit is not evidence about stress); the as-built stresses and the margin are "
                                       "a statement about the model until the residual stress is met by a measurement");
    bool reached_load = !sv->failed || !strcmp(sv->stopped_in, "load"); /* the release converged */
    if (reached_load) {
        JsonValue *rl = json_set_object(o, "release");
        json_set_string(rl, "from", sv->released ? "the build plate: the part was held 3-2-1 on its lowest plane and the plate's forces were "
                                                   "released onto it"
                                                 : "nothing: the part stood 3-2-1 on its lowest plane after its support removal");
        json_set_bool(rl, "released_from_plate", sv->released);
        json_set_int(rl, "elements_left_on_the_plate", sv->left_on_plate);
        json_set_number(rl, "largest_released_nodal_force_n", sv->release_max);
        json_set(rl, "released_resultant_n", json_vec3(sv->release_resultant[0], sv->release_resultant[1], sv->release_resultant[2]));
        json_set_number(rl, "hold_reaction_after_release_n", sv->hold_after_release);
        json_set_number(rl, "max_displacement_change_mm", 1e3 * sv->release_umax_change);
        json_set_string(rl, "definition", "the stubs a cut leaves on the plate (part elements not joined to the part across faces) leave first; then "
                                          "a part that the plate still holds is taken off it: the forces the plate exerted, the internal force of "
                                          "the accumulated stress at its held components, are released onto the part, held 3-2-1, which "
                                          "re-equilibrates. The state after it is the residual state the load starts from");
    }
    JsonValue *fx = json_set_object(o, "fixture");
    JsonValue *ld = json_set_object(o, "loads");
    JsonValue *fc = json_set_array(fx, "conditions"), *lcnd = json_set_array(ld, "conditions");
    for (int b = 0; b < m->nbc; b++) {
        const SaBcInfo *bi = &m->bc[b];
        if (bc_is_thermal(bi->kind)) continue;
        JsonValue *q = json_object();
        json_set_string(q, "name", bi->name);
        json_set_string(q, "kind", bc_kind_name(bi->kind));
        if (bi->selection[0]) json_set_string(q, "selection", bi->selection);
        if (bc_is_constraint(bi->kind)) json_set_int(q, "nodes", bi->nodes), json_push(fc, q);
        else json_set(q, "applied_n", json_vec3(bi->applied[0], bi->applied[1], bi->applied[2])), json_push(lcnd, q);
    }
    if (reached_load) {
        json_set_int(fx, "held_components", sv->fixture_components);
        json_set_int(fx, "held_nodes", sv->fixture_nodes);
    }
    json_set_string(fx, "definition", "the project's fixed selections as analysis_run maps them, mounted stress-free on the residual state: a held "
                                      "component constrains its displacement increment from the mount on, rigid and bonded");
    bool g = sv->gravity[0] != 0 || sv->gravity[1] != 0 || sv->gravity[2] != 0;
    if (reached_load) {
        json_set(ld, "nodal_resultant_n", json_vec3(sv->nodal_resultant[0], sv->nodal_resultant[1], sv->nodal_resultant[2]));
        if (g) {
            json_set(ld, "gravity_m_s2", json_vec3(sv->gravity[0], sv->gravity[1], sv->gravity[2]));
            json_set(ld, "weight_n", json_vec3(sv->weight[0], sv->weight[1], sv->weight[2]));
        } else
            json_set_string(ld, "gravity", "none: the project has no gravity condition");
    }
    if (sv->failed) {
        /* a step of the stage did not converge: the build stands, and nothing is measured on the unconverged state */
        int maxit = lc->s.max_newton > 0 ? lc->s.max_newton : 80;
        double tol = lc->s.newton_tol > 0 ? lc->s.newton_tol : 1e-6;
        json_set_string(o, "stopped_in", sv->stopped_in);
        json_set_string(o, "error", sv->error);
        json_set_int(o, "max_iterations", maxit);
        json_set_number(o, "tolerance", tol);
        json_set_int(o, "newton_iterations", sv->newton_iterations);
        json_set_number(o, "last_newton_residual_n", sv->newton_residual);
        json_set_int(o, "solves", sv->solves);
        json_set_number(o, "seconds", sv->seconds);
        json_set_string(o, "definition", "the stage's modified Newton loop did not converge within max_iterations, so the build's own results "
                                         "stand, no stage 3 is stored and nothing is reported from the unconverged state; "
                                         "docs/contracts/lpbf-build.md section 19");
        warn(warnings, "SERVICE_NOT_CONVERGED",
             "the service stage's %s step did not converge within plasticity.max_iterations %d (tolerance %.1e, residual %.3e N after %d "
             "iterations of the stage), so the build's results stand without the service record; rerun with a larger "
             "plasticity.max_iterations (up to 200) or a looser plasticity.tolerance",
             sv->stopped_in, maxit, tol, sv->newton_residual, sv->newton_iterations);
        return;
    }
    json_set(o, "applied_resultant_n", json_vec3(sv->applied[0], sv->applied[1], sv->applied[2]));
    json_set(o, "reaction_resultant_n", json_vec3(sv->reaction[0], sv->reaction[1], sv->reaction[2]));
    {
        double s2 = 0, a2 = 0;
        for (int k = 0; k < 3; k++) s2 += (sv->applied[k] + sv->reaction[k]) * (sv->applied[k] + sv->reaction[k]), a2 += sv->applied[k] * sv->applied[k];
        json_set_number(o, "balance_relative", a2 > 0 ? sqrt(s2 / a2) : sqrt(s2));
    }
    JsonValue *pk = json_set_object(o, "peak_von_mises");
    json_set_number(pk, "total_mpa", sv->peak_total / 1e6);
    json_set_number(pk, "service_only_mpa", sv->peak_service_at / 1e6);
    json_set_number(pk, "residual_only_mpa", sv->peak_residual_at / 1e6);
    if (sv->peak_elem >= 0) {
        elem_centroid(c, sv->peak_elem, x);
        json_set_int(pk, "element", sv->peak_elem);
        json_set(pk, "element_centre_mm", json_vec3(1e3 * x[0], 1e3 * x[1], 1e3 * x[2]));
        json_set_int(pk, "gauss_point", sv->peak_gp);
        json_set(pk, "gauss_point_mm", json_vec3(1e3 * sv->peak_gp_xyz[0], 1e3 * sv->peak_gp_xyz[1], 1e3 * sv->peak_gp_xyz[2]));
    }
    json_set_string(pk, "definition", "over the Gauss points of the part as it is used: the largest von Mises of the total stress (residual plus "
                                      "load), and at that same Gauss point the von Mises of what the load added (service only: total minus "
                                      "residual) and of the residual state alone. Von Mises does not add, so the two parts need not sum to the total");
    for (int k = 0; k < 2; k++) {
        JsonValue *q = json_set_object(o, k ? "peak_von_mises_residual_only" : "peak_von_mises_service_only");
        int e = k ? sv->peak_residual_elem : sv->peak_service_elem;
        json_set_number(q, "value_mpa", (k ? sv->peak_residual : sv->peak_service) / 1e6);
        if (e >= 0) elem_centroid(c, e, x), json_set(q, "element_centre_mm", json_vec3(1e3 * x[0], 1e3 * x[1], 1e3 * x[2]));
    }
    /* the yield: the assigned material's, sourced (the lower of its two directional values when it states them, section
     * 22.2); else the plasticity's, with its source */
    JsonValue *y = json_set_object(o, "yield");
    double Y = NAN, Yiso = NAN;
    bool dir = false, dir_z = false;
    if (isfinite(lc->material_yield) && lc->material_yield > 0) {
        Y = Yiso = lc->material_yield;
        json_set_string(y, "material", lc->material_id);
        dir = isfinite(lc->material_yield_along) && lc->material_yield_along > 0 && isfinite(lc->material_yield_across) &&
              lc->material_yield_across > 0;
        if (dir) {
            dir_z = lc->material_yield_across <= lc->material_yield_along;
            Y = dir_z ? lc->material_yield_across : lc->material_yield_along;
            json_set_string(y, "from", "the lower of the two directional yield strengths of the material assigned to the body, at 20 degC: von "
                                       "Mises does not say along which direction the stress acts, so every direction the material's source "
                                       "states is relevant and the lowest governs (docs/contracts/lpbf-build.md section 22.2)");
            json_set_string(y, "source", lc->material_yield_dir_source[0] ? lc->material_yield_dir_source
                                                                          : "the material record states no source for it");
        } else {
            json_set_string(y, "from", "the yield strength of the material assigned to the body, at 20 degC");
            json_set_string(y, "source", lc->material_yield_source[0] ? lc->material_yield_source : "the material record states no source for it");
            if (lc->material_yield_note[0]) json_set_string(y, "note", lc->material_yield_note);
        }
    } else if (lc->s.yield_stress > 0) {
        Y = lc->s.yield_stress;
        json_set_string(y, "from", "the plasticity's yield strength (the assigned material states none)");
        json_set_string(y, "source", lc->s.plastic_source);
    }
    if (isfinite(Y)) {
        bool over = sv->peak_total > Y;
        json_set_string(y, "result", over ? "exceeded" : "below");
        json_set_number(y, "yield_strength_mpa", Y / 1e6);
        json_set_number(y, "margin_mpa", (Y - sv->peak_total) / 1e6);
        json_set_number(y, "reserve_factor", sv->peak_total > 0 ? Y / sv->peak_total : INFINITY);
        json_set_string(y, "definition", "margin_mpa: the yield strength minus the largest total Gauss-point von Mises; reserve_factor: their "
                                         "ratio. When the material states its yield along the layers (XY) and across them (Z) the yield "
                                         "strength is the lower of the two (governing_direction), and isotropic keeps the record's single "
                                         "value with its margin; otherwise it is one isotropic number, and note, when the record has one, "
                                         "says what it is");
        if (dir) {
            json_set_string(y, "governing_direction", dir_z ? "across the layers (Z, the build direction)" : "along the layers (XY)");
            JsonValue *dj = json_set_object(y, "directional");
            json_set_number(dj, "along_layers_xy_mpa", lc->material_yield_along / 1e6);
            json_set_number(dj, "across_layers_z_mpa", lc->material_yield_across / 1e6);
            json_set_string(dj, "source", lc->material_yield_dir_source);
            JsonValue *iso = json_set_object(y, "isotropic");
            json_set_number(iso, "yield_strength_mpa", Yiso / 1e6);
            json_set_string(iso, "source", lc->material_yield_source[0] ? lc->material_yield_source : "the material record states no source for it");
            if (lc->material_yield_note[0]) json_set_string(iso, "note", lc->material_yield_note);
            json_set_string(iso, "result", sv->peak_total > Yiso ? "exceeded" : "below");
            json_set_number(iso, "margin_mpa", (Yiso - sv->peak_total) / 1e6);
            json_set_number(iso, "reserve_factor", sv->peak_total > 0 ? Yiso / sv->peak_total : INFINITY);
            json_set_string(iso, "definition", "the record's single yield strength and the margin against it, as the service record gave them "
                                               "before the directional values (section 19): for comparison, not the check");
        }
        if (over) {
            elem_centroid(c, sv->peak_elem, x);
            /* what J2 did, from the plastic strain the load added (section 22.5): the check may take a lower directional yield
             * than the isotropic one J2 runs at */
            char j2[400];
            if (lc->s.yield_stress <= 0)
                snprintf(j2, sizeof j2, ": the build is elastic, so the stress there is not capped; rerun with plasticity {} (a load that "
                                        "yields the part may need plasticity.max_iterations above the default 80, up to 200)");
            else if (sv->alpha_added > 0)
                snprintf(j2, sizeof j2, ": the load yielded the part (results.service.plastic_strain.added_peak %.3g) and J2, at its yield "
                                        "of %.4g MPa, redistributed the stress", sv->alpha_added, lc->s.yield_stress / 1e6);
            else
                snprintf(j2, sizeof j2, ": J2 runs at its yield of %.4g MPa (results.plasticity) and the load added no plastic strain "
                                        "(results.service.plastic_strain.added_peak 0)%s", lc->s.yield_stress / 1e6,
                         lc->s.yield_stress > Y ? ", so nothing capped the stress between the yield checked here and J2's" : "");
            warn(warnings, "SERVICE_YIELD_EXCEEDED",
                 "under its service loads the part's peak von Mises %.4g MPa (residual %.4g MPa and load %.4g MPa at that Gauss point, element "
                 "centre at %.3g %.3g %.3g mm) exceeds the yield strength%s %.4g MPa%s; a model statement (results.service.label)",
                 sv->peak_total / 1e6, sv->peak_residual_at / 1e6, sv->peak_service_at / 1e6, 1e3 * x[0], 1e3 * x[1], 1e3 * x[2],
                 !dir ? "" : dir_z ? " across the layers (Z, the build direction), the lower of the material's two directional values,"
                                   : " along the layers (XY), the lower of the material's two directional values,",
                 Y / 1e6, j2);
        }
    } else {
        json_set_string(y, "result", "not checked");
        json_set_string(y, "why", "no yield strength is known: the material states none and plasticity is off");
    }
    JsonValue *ps = json_set_object(o, "plastic_strain");
    if (lc->s.yield_stress > 0) {
        json_set_number(ps, "added_peak", sv->alpha_added);
        if (sv->alpha_added_elem >= 0) elem_centroid(c, sv->alpha_added_elem, x), json_set(ps, "added_at_mm", json_vec3(1e3 * x[0], 1e3 * x[1], 1e3 * x[2]));
        json_set_number(ps, "total_peak", sv->alpha_total);
        json_set_bool(ps, "load_yielded_the_part", sv->alpha_added > 0);
        json_set_string(ps, "definition", "the equivalent plastic strain at the part's Gauss points: the largest the load added, and the largest after it");
    } else
        json_set_string(ps, "note", "the build is elastic: no plastic strain");
    json_set_number(o, "max_displacement_mm", 1e3 * sv->umax_total);
    json_set_number(o, "max_displacement_service_only_mm", 1e3 * sv->umax_service);
    json_set_string(o, "max_displacement_definition", "largest |u| over the part's nodes: total, from the nominal geometry in the frame of the "
                                                      "hold the part was released into; service only, what the load moved");
    JsonValue *nm = json_set_object(o, "nominal_static");
    if (sv->nominal_ok) {
        json_set_number(nm, "peak_von_mises_gauss_point_mpa", sv->nominal_peak / 1e6);
        if (sv->nominal_elem >= 0) elem_centroid(c, sv->nominal_elem, x), json_set(nm, "element_centre_mm", json_vec3(1e3 * x[0], 1e3 * x[1], 1e3 * x[2]));
        json_set_number(nm, "max_displacement_mm", 1e3 * sv->nominal_umax);
        json_set_number(nm, "service_only_difference_relative", sv->nominal_diff);
    } else
        json_set_string(nm, "failed", sv->nominal_error);
    json_set_string(nm, "solver", lc->s.solver == SOLID_SOLVER_DIRECT ? "direct" : (lc->s.solver == SOLID_SOLVER_PCG ? "iterative" : "auto"));
    json_set_string(nm, "definition", lc->s.yield_stress > 0
        ? "solid_solve on the same elements of the part at the nominal geometry, under the same fixture and loads, with no residual "
          "stress and linear elastic: the part as designed. service_only_difference_relative is the largest difference of a "
          "service-only Gauss-point stress component from it over its largest component; with plasticity it measures the yielding"
        : "solid_solve on the same elements of the part at the nominal geometry, under the same fixture and loads, with no residual "
          "stress and linear elastic: the part as designed. service_only_difference_relative is the largest difference of a "
          "service-only Gauss-point stress component from it over its largest component; in an elastic build it is round-off "
          "(with the iterative solver, of the order of its tolerance)");
    json_set_int(o, "solves", sv->solves);
    if (lc->s.yield_stress > 0) json_set_int(o, "newton_iterations", sv->newton_iterations), json_set_number(o, "last_newton_residual_n", sv->newton_residual);
    json_set_number(o, "equilibrium_error_last_solve", sv->equilibrium_error);
    json_set_number(o, "seconds", sv->seconds);
    json_set_string(o, "not_modelled", "contact with the fixture (a held component is rigid and bonded), preload, a load history beyond one "
                                       "step, temperature in service, fatigue; docs/contracts/lpbf-build.md section 19");
}

JsonValue *lpbf_summary_json(const LpbfCase *lc) {
    const ThermalCase *c = &lc->c;
    JsonValue *o = json_object();
    json_set_string(o, "analysis", "lpbf_build");
    json_set(o, "model", lpbf_model_json(lc));
    json_set_string(o, "temperature", lc->s.thermal.on ? "not modelled in the strain build; a layer-lumped thermal history, model only and "
                                                         "not coupled to the strain, in results.thermal_history (lpbf-build.md section 23)"
                                                       : "not modelled");
    JsonValue *warnings = json_set_array(o, "warnings");
    strain_applicability(lc, warnings);
    JsonValue *r = json_set_object(o, "results");
    if (is_cantilever(lc)) {
        json_set_number(r, "tip_uz_before_cut_mm", 1e3 * lc->tip_before);
        json_set_number(r, "tip_uz_after_cut_mm", 1e3 * lc->tip_after);
        json_set_number(r, "springback_mm", 1e3 * (lc->tip_after - lc->tip_before));
        json_set_string(r, "tip_definition", "max u_z over the nodes at the free end (largest x), +z up");
        json_set_number(r, "free_end_x_mm", 1e3 * lc->tip_x);
    } else {
        json_set_string(r, "tip", "not reported: the part has no cantilever cut (cut.from_x > 0 holds a cantilever's low-x end on "
                                  "the plate and frees the rest, and only then is u_z at the largest x a tip deflection); "
                                  "the distortion states below hold for any part");
    }
    /* the distortion of the part in every state it passed through */
    JsonValue *ds = json_set_array(r, "distortion");
    const char *plate = "the build plate: displacements from the nominal geometry, the plate rigid";
    if (lc->dist[0].valid) json_push(ds, lpbf_distortion_json(&lc->dist[0], "after_build", plate));
    if (lc->dist[1].valid) json_push(ds, lpbf_distortion_json(&lc->dist[1], "after_cut", lc->s.has_cut && lc->s.cut_from_x > 0
        ? "the build plate, which still holds the part before cut.from_x" : "the build plate; the part's remaining elements on it hold it"));
    if (lc->dist[2].valid)
        json_push(ds, lpbf_distortion_json(&lc->dist[2], lc->cut_with_supports ? "after_cut_and_support_removal" : "after_support_removal",
                                           lc->held_321 ? "the part held 3-2-1 on its lowest plane once its supports were gone: rigid-body "
                                                          "motion removed at three nodes; sizes and the change of the box are frame "
                                                          "independent, absolute positions are not"
                                                        : plate));
    json_set_string(r, "distortion_definition", "over the nodes of the part (supports, islands and removed elements excluded): "
                                                "the largest |u| with its nominal position and vector, the extremes of u_x, u_y "
                                                "and u_z with theirs, and the nominal against the deformed bounding box");
    /* these two stay what they were, the nodal-mean peak over every element, supports included; the part's own follow */
    json_set_number(r, "peak_von_mises_before_cut_mpa", lc->peak_vm_before / 1e6);
    json_set_number(r, "peak_von_mises_after_cut_mpa", lc->peak_vm_after / 1e6);
    json_set_number(r, "peak_von_mises_part_before_cut_mpa", lc->peak_vm_part_before / 1e6);
    json_set_number(r, "peak_von_mises_part_after_cut_mpa", lc->peak_vm_part_after / 1e6);
    json_set_string(r, "peak_von_mises_definition", "peak_von_mises_before_cut_mpa and _after_cut_mpa: the largest nodal value of the stored von Mises "
                    "field over every element, supports included (a support's homogenised stiffness meets the part's at the foot, and the "
                    "supports' stress can far exceed the part's); peak_von_mises_part_before_cut_mpa and _after_cut_mpa: the same with each node "
                    "averaged over the part's own elements only, supports and islands left out");
    json_set_string(r, "stress_field_definition", "element mean of eight Gauss-point von Mises values, averaged to the nodes, not a Gauss-point maximum");
    JsonValue *gp = json_set_object(r, "peak_von_mises_gauss_point");
    json_set_number(gp, "value_mpa", lc->peak_vm_gauss / 1e6);
    if (lc->peak_vm_elem >= 0 && lc->peak_vm_elem < c->nelems) {
        double x[3];
        elem_centroid(c, lc->peak_vm_elem, x);
        json_set_int(gp, "time_index", lc->peak_vm_time);
        json_set_string(gp, "stage", stage_text(lc, lc->peak_vm_stage));
        json_set(gp, "element_centre_mm", json_vec3(1e3 * x[0], 1e3 * x[1], 1e3 * x[2]));
    }
    json_set_string(gp, "definition", "the largest von Mises at any Gauss point of any existing element at any stored time: every element, "
                                      "supports included. peak_von_mises_gauss_point_part and _supports split it");
    for (int k = 0; k < 2; k++) { /* the part apart from its supports, and the supports apart from the part */
        const LpbfPeak *pk = k ? &lc->peak_support : &lc->peak_part;
        JsonValue *q = json_set_object(r, k ? "peak_von_mises_gauss_point_supports" : "peak_von_mises_gauss_point_part");
        json_set_number(q, "value_mpa", pk->value / 1e6);
        if (pk->elem >= 0 && pk->elem < c->nelems) {
            double x[3];
            elem_centroid(c, pk->elem, x);
            json_set_int(q, "time_index", pk->time);
            json_set_string(q, "stage", stage_text(lc, pk->stage));
            json_set(q, "element_centre_mm", json_vec3(1e3 * x[0], 1e3 * x[1], 1e3 * x[2]));
        } else
            json_set_string(q, "note", k ? "the build has no support elements" : "no element of the part");
        json_set_string(q, "definition", k ? "the largest Gauss-point von Mises over the support elements (groups support and support in the kerf) "
                                             "at any stored time"
                                           : "the largest Gauss-point von Mises over the part's own elements (supports and islands left out) "
                                             "at any stored time; the yield check takes this one unless yield_check.scope is all_elements");
    }
    JsonValue *sf = json_set_object(r, "stored_fields");
    json_set_string(sf, "displacement", "per node, every stored time (mech_u, m)");
    json_set_string(sf, "von_mises", "per node, every stored time: the mean over the node's elements of their element means (mech_vm, Pa)");
    json_set_string(sf, "stress", "per element, every stored time: the mean of its eight Gauss-point tensors xx yy zz xy yz zx "
                                  "(mech_stress_element, Pa); results_query and results_probe give it and its principal stresses");
    json_set_string(sf, "equivalent_plastic_strain", lc->s.yield_stress > 0 ? "per element, every stored time (mech_peeq)"
                                                                              : "not stored: the build is elastic");
    /* the yield check (section 15) */
    JsonValue *yc = json_set_object(json_set_object(r, "checks"), "yield");
    const char *yfrom = "";
    double Y = yield_for_check(lc, &yfrom);
    if (!isfinite(Y)) {
        json_set_string(yc, "result", "not checked");
        json_set_string(yc, "why", "no yield strength is known: the material states none and plasticity is off");
    } else {
        /* the part's own peak unless the request asked for every element: a support is a homogenised stand-in, its stress is
         * not the part's, and it sat far above anything in the part in the cold-gas nozzle build */
        bool all = lc->s.yield_all_elements;
        const double pv = all ? lc->peak_vm_gauss : lc->peak_part.value;
        const int pt = all ? lc->peak_vm_time : lc->peak_part.time, ps = all ? lc->peak_vm_stage : lc->peak_part.stage;
        const int pel = all ? lc->peak_vm_elem : lc->peak_part.elem;
        bool over = pv > Y;
        json_set_string(yc, "result", over ? "exceeded" : "below");
        json_set_string(yc, "scope", all ? "all_elements" : "part");
        json_set_number(yc, "yield_strength_mpa", Y / 1e6);
        json_set_string(yc, "yield_from", yfrom);
        json_set_number(yc, "peak_von_mises_gauss_point_mpa", pv / 1e6);
        json_set_number(yc, "peak_von_mises_gauss_point_all_elements_mpa", lc->peak_vm_gauss / 1e6);
        if (!all && lc->peak_vm_gauss > Y && lc->peak_vm_gauss > pv)
            json_set_string(yc, "note", "the peak over every element exceeds the yield strength, but it sits outside the part (a support or an island); "
                                        "the check is on the part. Ask for yield_check {\"scope\": \"all_elements\"} to check every element");
        if (over) {
            double x[3] = {0, 0, 0};
            if (pel >= 0) elem_centroid(c, pel, x);
            warn(warnings, "YIELD_EXCEEDED",
                 "the peak von Mises %.4g MPa (%s Gauss point, stored time %d, %s, element centre at %.3g %.3g %.3g mm) exceeds %s, %.4g MPa%s",
                 pv / 1e6, all ? "any element's" : "the part's", pt, stage_text(lc, ps), 1e3 * x[0], 1e3 * x[1], 1e3 * x[2], yfrom, Y / 1e6,
                 lc->s.yield_stress > 0 ? ": the part yielded and the J2 model redistributed the stress (with hardening it can exceed the initial yield)"
                                        : ": the build is elastic, so the stresses there are not capped and the distortion ignores the yielding; "
                                          "rerun with plasticity {} to take the material's yield strength");
        }
    }
    json_set_int(r, "layers", lc->layers);
    json_set_int(r, "stored_times", c->noutputs);
    json_set_int(r, "solves", lc->solves);
    json_set_number(r, "seconds", lc->seconds);
    { /* how the solves went (lpbf-build.md section 18): one factorisation per new operator, the rest reuse it */
        const LpbfSolveStats *ss = &lc->solver;
        JsonValue *so = json_set_object(r, "solver");
        json_set_string(so, "method", ss->fallbacks ? "solid_solve (iterative, or a model the kept direct factor does not take)"
                                                    : "supernodal Cholesky, kept while the operator is unchanged");
        json_set_int(so, "factorisations", ss->factorisations);
        json_set_int(so, "reuses", ss->reuses);
        json_set_int(so, "solid_solve_calls", ss->fallbacks);
        json_set_number(so, "setup_seconds", ss->setup_s);
        json_set_number(so, "factor_seconds", ss->factor_s);
        json_set_number(so, "solve_seconds", ss->solve_s);
        json_set_number(so, "recovery_seconds", ss->recover_s);
        json_set_number(so, "seconds_per_layer", lc->layers > 0 ? lc->seconds / lc->layers : 0);
        json_set_int(so, "equations_last", ss->neq);
        json_set_number(so, "factor_nonzeros_last", (double)ss->factor_nnz);
        json_set_number(so, "factor_gflop_last", ss->factor_flops / 1e9);
        json_set_int(so, "largest_front_last", ss->largest_front);
    }
    json_set_number(r, "equilibrium_error_last_solve", lc->equilibrium_error);
    json_set_string(r, "equilibrium_error_definition", lc->s.yield_stress > 0
        ? "accepted nonlinear free residual norm / (reduced applied/release force norm + individual constrained "
          "incremental reaction norm + initial nonlinear predictor free residual norm); absolute residual in N if scale is zero"
        : "recovered linear free residual norm / (applied nodal load norm + individual constrained reaction norm + "
          "assembled free RHS norm including eigenstrain); absolute residual in N if scale is zero");
    if (lc->s.max_element_size > 0) {
        JsonValue *am = json_set_object(r, "adaptive_mesh");
        json_set_number(am, "surface_element_size_mm", 1e3 * lc->c.h[0]);
        json_set_number(am, "max_element_size_mm", 1e3 * lc->s.max_element_size);
        json_set_int(am, "elements", lc->c.nelems);
        json_set_int(am, "uniform_elements", lc->uniform_elements);
        json_set_int(am, "nodes", lc->c.nnodes);
        json_set_int(am, "hanging_nodes", lc->c.nhang);
        json_set_int(am, "fine_band_voxels", lc->s.fine_band > 0 ? lc->s.fine_band : 2);
        JsonValue *lv = json_set_array(am, "elements_per_level");
        for (int L = 0; L < 8; L++)
            if (lc->coarse_levels[L]) {
                JsonValue *e = json_object();
                json_set_number(e, "size_mm", 1e3 * ldexp(lc->c.h[0], L));
                json_set_int(e, "elements", lc->coarse_levels[L]);
                json_push(lv, e);
            }
        json_set_string(am, "method", "2:1 balanced coarsening in x and y only (an element stays one layer tall), fine at "
                                      "the surface, hanging-node constraints eliminated in assembly");
    }
    json_set_number(r, "max_displacement_before_cut_mm", 1e3 * lc->umax_before_cut);
    json_set_number(r, "max_displacement_after_cut_mm", 1e3 * lc->umax_after_cut);
    json_set_string(r, "max_displacement_definition", "largest total displacement over the nodes of the part "
                                                      "(supports excluded), from the plate's reference");
    if (lc->s.defer_floating) { /* GOALS.md G19 step 9 */
        JsonValue *fo = json_set_object(r, "floating");
        json_set_string(fo, "rule", "defer");
        json_set_int(fo, "elements_activated_late", lc->floating_late);
        json_set_int(fo, "most_layers_waited", lc->floating_most_layers);
        json_set_int(fo, "elements_never_activated", lc->floating_never);
        json_set_int(fo, "pieces_never_joined", lc->floating_never_pieces);
        json_set_int(fo, "part_elements_never_activated", lc->floating_never_part);
        JsonValue *nl = json_set_array(fo, "never_activated_elements"); /* the result file's element indices */
        for (int e = 0; c->noutputs > 0 && e < c->nelems; e++)
            if (c->elem_birth[e] < 0) json_push(nl, json_number(e));
        json_set_string(fo, "definition", "an element is activated with its layer only if its piece, joined across faces "
                        "through the active elements and its layer's own, reaches a node the plate holds; otherwise it waits "
                        "and is activated, and given its inherent strain, with the first layer that joins it to the grounded "
                        "part (elements_activated_late, most_layers_waited); a piece never joined is never activated and never "
                        "born in the result file, and its part elements are counted with the islands the support removal "
                        "takes away (supports.island_elements_removed_with_them)");
    }
    if (lc->support_elements > 0) supports_fill(lc, json_set_object(r, "supports"), true);
    if (lc->support_elements > 0 && lc->sfail.computed && fmax(lc->sfail.tension, lc->sfail.compression) > lc->sfail.strength) {
        const LpbfSupportFailure *f = &lc->sfail;
        bool ten = f->tension >= f->compression;
        double x[3];
        elem_centroid(c, ten ? f->tension_elem : f->compression_elem, x);
        warn(warnings, "SUPPORT_MAY_FAIL",
             "the supports' wall stress estimate reaches %.4g MPa in %s (element centre at %.3g %.3g %.3g mm), %.3g times the strength "
             "%.4g MPa (results.supports.failure): the elastic supports would yield or crack there; a homogenised estimate of the "
             "normal wall stress alone, without the transverse shear, an element maximum that grows as the voxels shrink "
             "(supports.md section 6)",
             (ten ? f->tension : f->compression) / 1e6, ten ? "tension" : "compression", 1e3 * x[0], 1e3 * x[1], 1e3 * x[2],
             fmax(f->tension, f->compression) / f->strength, f->strength / 1e6);
    }
    if (lc->s.yield_stress > 0) {
        JsonValue *pl = json_set_object(r, "plasticity");
        json_set_number(pl, "yield_strength_mpa", lc->s.yield_stress / 1e6);
        json_set_number(pl, "hardening_modulus_mpa", lc->s.hardening / 1e6);
        json_set_string(pl, "model", "J2 (von Mises), isotropic linear hardening, radial return at the Gauss points");
        json_set_number(pl, "peak_equivalent_plastic_strain", lc->peak_plastic_strain);
        json_set_bool(pl, "yielded", lc->peak_plastic_strain > 0);
        json_set_int(pl, "newton_iterations", lc->newton_iterations);
        json_set_number(pl, "last_newton_residual_n", lc->last_newton_residual);
        json_set_string(pl, "source", lc->s.plastic_source);
        if (lc->s.yield_from_material && lc->material_yield_source[0]) json_set_string(pl, "yield_document", lc->material_yield_source);
        json_set_string(pl, "provenance", lc->s.plastic_prov_text[0] ? lc->s.plastic_prov_text
                                                                     : provenance_name(lc->s.plastic_provenance));
        json_set_string(pl, "scope", "rate independent, isothermal, small strain, no kinematic hardening and so no "
                                     "Bauschinger effect, no damage");
    }
    json_set_number(r, "largest_plate_reaction_n", lc->plate_reaction);
    lpbf_process_json(lc, r); /* layer_report, recoater, overheating, heat_treatment (lpbf_layers.c) */
    if (lc->service.ran || lc->service.failed) lpbf_service_json(lc, r, warnings); /* section 19 */
    lpbf_thermal_json(lc, r, warnings); /* section 23, only when asked for: model only, not coupled to the strain (lpbf_thermal.c);
                                         * a failed history warns THERMAL_HISTORY_FAILED (23.8, R4) */
    JsonValue *sc = json_set_object(o, "scope");
    json_set_string(sc, "statement",
                    "inherent-strain process simulation: the strain is a declared process input, not a material property. Predictive use requires "
                    "calibration for the relevant process and geometry; inspect the recorded provenance, which may be inferred demonstration values");
    json_set_bool(sc, "is_forecast", false);
    json_set_string(sc, "method", lc->s.whole_part ? "whole part: every element activated and strained at once (a cross-check, not a build)"
                                                   : "layer-by-layer activation, each layer stress-free on the deformed part, then its eigenstrain, then equilibrium");
    json_set_bool(sc, "plasticity", lc->s.yield_stress > 0);
    json_set_bool(sc, "temperature_field", false);
    json_set_bool(sc, "supports_modelled", lc->support_elements > 0);
    json_set_bool(sc, "compared_with_measurement", false); /* this run */
    /* what this run modelled, from its own settings */
    JsonValue *md = json_set_array(sc, "modelled");
    char line[512];
    if (lc->s.scan_frame) /* section 21 */
        snprintf(line, sizeof line, "an inherent strain in the scan frame (e_parallel %.4g, e_perpendicular %.4g, e_zz %.4g), turned for every "
                 "printed layer by its hatch angle minus the plate angle of %.4g degrees and averaged over the printed layers of %.4g mm each "
                 "simulation layer lumps, applied as an eigenstrain", lc->s.eps[0], lc->s.eps[1], lc->s.eps[2], lpbf_plate_angle(&lc->s),
                 1e3 * lc->s.scan.printed_layer);
    else if (lpbf_strain_general(&lc->s))
        snprintf(line, sizeof line, "an inherent strain (exx %.4g, eyy %.4g, ezz %.4g, exy %.4g, eyz %.4g, ezx %.4g, machine frame) turned onto "
                 "the mesh by the plate angle of %.4g degrees and applied as an eigenstrain%s%s", lc->s.eps[0], lc->s.eps[1], lc->s.eps[2],
                 lc->s.eps_shear[0], lc->s.eps_shear[1], lc->s.eps_shear[2], lpbf_plate_angle(&lc->s),
                 lc->s.strain_library[0] ? ", from the library entry " : "", lc->s.strain_library);
    else
        snprintf(line, sizeof line, "an inherent strain (exx %.4g, eyy %.4g, ezz %.4g, machine frame) applied as an eigenstrain%s%s",
                 lc->s.eps[0], lc->s.eps[1], lc->s.eps[2], lc->s.strain_library[0] ? ", from the library entry " : "", lc->s.strain_library);
    json_push(md, json_string(line));
    if (!lc->s.whole_part) {
        snprintf(line, sizeof line, "%d simulation layers of %.4g mm, each lumping the printed layers it covers, activated stress-free "
                 "on the deformed part below", lc->layers, 1e3 * lc->s.layer_thickness);
        json_push(md, json_string(line));
    }
    json_push(md, json_string(lc->s.supports ? "a rigid build plate at z = 0 under the supports"
                                             : "a rigid build plate holding every node of the part's lowest plane"));
    if (lc->support_elements > 0) {
        snprintf(line, sizeof line, "supports of type %s, %d elements, homogenised, built and strained with their layers%s",
                 support_type_name(lc->s.support.type), lc->support_elements, lc->s.remove_supports ? ", removed after the build" : ", left on");
        json_push(md, json_string(line));
    }
    if (lc->s.has_cut) {
        snprintf(line, sizeof line, "the cut at %.4g mm (kerf %.4g mm) removing %d elements%s", 1e3 * lc->s.cut_height, 1e3 * lc->s.cut_kerf,
                 lc->elements_cut, lc->s.cut_from_x > 0 ? ", beyond cut.from_x only (a cantilever)" : "");
        json_push(md, json_string(line));
    }
    json_push(md, json_string(lc->s.yield_stress > 0 ? "J2 plasticity with isotropic linear hardening, isothermal at room-temperature properties"
                                                     : "linear elastic mechanics"));
    snprintf(line, sizeof line, "the material '%s' (E %.6g MPa, nu %.4g)", lc->material_id, lc->s.E / 1e6, lc->s.nu);
    json_push(md, json_string(line));
    /* the method's own record against a published build, measured blind (GOALS.md G20 step 3); not a statement about this run */
    JsonValue *ma = json_set_object(sc, "measured_accuracy");
    json_set_string(ma, "short", "model blind on NIST's IN718 bridge: shape right, 29 % low");
    json_set_string(ma, "statement", "NIST AM-Bench's 2022 IN718 bridge, its six ridges' deflection after the cut predicted blind with one isotropic "
                                     "inherent strain fitted on the 2018 IN625 bridge's free end: the shape along the part right (ridges 3 to 6 "
                                     "measured 1.20 to 1.43 times the prediction), median error 29 %. A strain calibrated for one alloy, machine "
                                     "and layer thickness does not carry to another");
    json_set_number(ma, "median_absolute_error", 0.294);
    json_set_bool(ma, "criteria_met", false);
    JsonValue *dsets = json_set_array(ma, "datasets");
    json_push(dsets, json_string("NIST AM-Bench AMB2018-01, IN625 bridge, the free-end ridge (calibration)"));
    json_push(dsets, json_string("NIST AM-Bench AMB2022-01, IN718 bridge, six ridges (test)"));
    json_set_string(ma, "record", "GOALS.md G20 step 3");
    JsonValue *nm = json_set_array(sc, "not_modelled");
    static const char *const NOT[] = {"the thermal history and the melt pool: there is no temperature field",
                                      "temperature-dependent properties: the material is taken at 20 degC",
                                      "the build plate's own deformation (the plate is rigid)", "powder conduction and powder support",
                                      "heat treatment (stress relief, HIP) and annealing", "contact after the cut",
                                      "residual stress from the cutting process", "the recoater and its interaction with the part"};
    for (size_t i = 0; i < sizeof NOT / sizeof NOT[0]; i++) json_push(nm, json_string(NOT[i]));
    if (lc->s.yield_stress > 0) json_push(nm, json_string("kinematic hardening (the Bauschinger effect) and damage"));
    else json_push(nm, json_string("plasticity: the build is elastic, so a stress above yield is not capped"));
    if (lc->support_elements == 0)
        json_push(nm, json_string(lc->s.supports ? "supports: asked for, and the part needed none" : "support structures: none were asked for"));
    json_set_string(sc, "use", "compare strategies, orientations and geometries; a number becomes a claim only against a measurement "
                               "under a protocol written before the run");
    return o;
}
