/* results_probe.c - results_probe for static and transient results (GOALS.md G22 item 4)
 *
 * Up to 100 000 points per call, given inline (points_mm) or in a file (points_file: CSV x,y,z in mm, or a .npy float64
 * array of shape (N, 3)). Points are located with a uniform grid over the elements' bounding boxes: a point is tested only
 * against the elements registered in its cell, in increasing element order, so the element found is the lowest-numbered
 * element that contains the point, as a scan of every element would find it, and a point's values never depend on the
 * other points of the call. Points outside the mesh get their nearest node from a grid over the nodes, searched ring by
 * ring with a stopping bound that cannot miss a closer node.
 *
 * Every point gets the displacement, the full stress tensor of the interpolated nodal-average field with its principal
 * stresses and directions, von Mises and Tresca (and the temperature of a transient run), computed once into a
 * ProbeValue and written from there either inline as JSON or as rows of a .npy or .csv file: the two outputs hold the
 * same doubles. */
#include "../core/sha256.h"
#include "../fem/dense.h"
#include "../fem/hex8.h"
#include "../fem/tet.h"
#include "../threads.h"
#include "npz.h"
#include "ops_internal.h"
#include "static_analysis.h"
#include "transient_analysis.h"

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <unistd.h>

enum { PROBE_MAX_POINTS = 100000, PROBE_INLINE_POINTS = 2000, PROBE_INLINE_ROWS = 10000 };

/* Points */

static bool parse_csv_points(char *text, size_t len, double **out, int *n, char *err, size_t errlen) {
    int cap = 1024, cnt = 0;
    double *pts = malloc((size_t)cap * 3 * sizeof(double));
    if (!pts) {
        snprintf(err, errlen, "out of memory reading the points");
        return false;
    }
    bool first = true;
    int line_no = 0;
    char *p = text, *end = text + len;
    while (p < end) {
        char *eol = memchr(p, '\n', (size_t)(end - p));
        if (!eol) eol = end;
        *eol = 0;
        line_no++;
        char *q = p;
        p = eol + 1;
        while (*q == ' ' || *q == '\t' || *q == '\r') q++;
        if (!*q || *q == '#') continue;
        double v[3];
        int k = 0;
        bool bad = false;
        while (*q && k < 4) {
            char *after;
            errno = 0;
            double x = strtod(q, &after);
            if (after == q || errno == ERANGE || !isfinite(x)) {
                bad = true;
                break;
            }
            if (k < 3) v[k] = x;
            k++;
            q = after;
            while (*q == ' ' || *q == '\t' || *q == '\r' || *q == ',' || *q == ';') q++;
        }
        if (bad || k != 3) {
            if (first && cnt == 0 && bad) { /* a header line */
                first = false;
                continue;
            }
            snprintf(err, errlen, "line %d of the points file is not three numbers x,y,z (mm)", line_no);
            free(pts);
            return false;
        }
        first = false;
        if (cnt == PROBE_MAX_POINTS) {
            snprintf(err, errlen, "the points file holds more than %d points", PROBE_MAX_POINTS);
            free(pts);
            return false;
        }
        if (cnt == cap) {
            cap *= 2;
            double *g = realloc(pts, (size_t)cap * 3 * sizeof(double));
            if (!g) {
                free(pts);
                snprintf(err, errlen, "out of memory reading the points");
                return false;
            }
            pts = g;
        }
        memcpy(pts + 3 * (size_t)cnt, v, sizeof v);
        cnt++;
    }
    *out = pts, *n = cnt;
    return true;
}

/* a .npy file of float64, little-endian, C order, shape (N, 3) */
static bool parse_npy_points(const unsigned char *b, size_t len, double **out, int *n, char *err, size_t errlen) {
    if (len < 10 || memcmp(b, "\x93NUMPY", 6) != 0 || b[6] < 1 || b[6] > 3) {
        snprintf(err, errlen, "the points file is not a .npy file");
        return false;
    }
    size_t hl = b[6] == 1 ? (size_t)b[8] | ((size_t)b[9] << 8) : (size_t)b[8] | ((size_t)b[9] << 8) | ((size_t)b[10] << 16) | ((size_t)b[11] << 24);
    size_t start = (b[6] == 1 ? 10 : 12) + hl;
    if (start > len || hl > 65536) {
        snprintf(err, errlen, "the .npy header is truncated");
        return false;
    }
    char *hdr = malloc(hl + 1); /* on the heap: result operations run on threads with small stacks */
    if (!hdr) {
        snprintf(err, errlen, "out of memory reading the points");
        return false;
    }
    memcpy(hdr, b + (b[6] == 1 ? 10 : 12), hl);
    hdr[hl] = 0;
    long long rows = -1, cols = -1;
    const char *sh = strstr(hdr, "'shape'");
    if (sh) sh = strchr(sh, '(');
    if (sh && sscanf(sh, "(%lld, %lld)", &rows, &cols) != 2) rows = cols = -1;
    bool f8 = strstr(hdr, "'descr': '<f8'") || strstr(hdr, "'descr': '=f8'");
    bool c_order = strstr(hdr, "'fortran_order': False") != NULL;
    if (!f8 || !c_order || cols != 3 || rows < 0) {
        snprintf(err, errlen, "the .npy points must be float64 ('<f8'), C order, shape (N, 3); this file says: %.200s", hdr);
        free(hdr);
        return false;
    }
    free(hdr);
    if (rows > PROBE_MAX_POINTS) {
        snprintf(err, errlen, "the points file holds %lld points; at most %d per call", rows, PROBE_MAX_POINTS);
        return false;
    }
    if (len - start != (size_t)rows * 24) {
        snprintf(err, errlen, "the .npy data holds %zu bytes, not the %lld x 3 float64 its header declares", len - start, rows);
        return false;
    }
    double *pts = malloc((size_t)(rows ? rows : 1) * 24);
    if (!pts) {
        snprintf(err, errlen, "out of memory reading the points");
        return false;
    }
    memcpy(pts, b + start, (size_t)rows * 24);
    for (long long i = 0; i < 3 * rows; i++)
        if (!isfinite(pts[i])) {
            free(pts);
            snprintf(err, errlen, "point %lld of the .npy file is not finite", i / 3);
            return false;
        }
    *out = pts, *n = (int)rows;
    return true;
}

static bool ends_with(const char *s, const char *suffix) {
    size_t a = strlen(s), b = strlen(suffix);
    return a >= b && !strcasecmp(s + a - b, suffix);
}

/* the points of the request in mm (3 per point), from points_mm or points_file; NULL after failing the result */
static double *probe_points(Engine *e, const JsonValue *p, int *n, char *source, size_t srccap, OpResult *out) {
    const JsonValue *pts = json_get(p, "points_mm");
    const char *file = json_get_str(p, "points_file", NULL);
    if ((pts != NULL) == (file != NULL)) {
        op_fail(out, NV_ERR_INVALID_PARAMS, "points_mm: [[x, y, z], ...] in mm, or points_file: a CSV (x,y,z mm) or .npy (N x 3 float64) path",
                "give points_mm or points_file, exactly one of them");
        return NULL;
    }
    if (pts) {
        size_t np = json_len(pts);
        double *x = malloc((np ? np : 1) * 3 * sizeof(double));
        if (!x) {
            op_fail(out, NV_ERR_RESOURCE_LIMIT, NULL, "out of memory");
            return NULL;
        }
        for (size_t i = 0; i < np; i++) json_get_numbers(json_at(pts, i), x + 3 * i, 3);
        *n = (int)np;
        snprintf(source, srccap, "points_mm (%zu points)", np);
        return x;
    }
    char path[NV_PATH_MAX], err[600];
    if (!engine_resolve_read_path(e, file, path, sizeof path, err, sizeof err)) {
        op_fail(out, NV_ERR_PERMISSION, "the points file must lie within the server's read roots", "%s", err);
        return NULL;
    }
    size_t len = 0;
    char *text = path_read_file(path, (size_t)64 << 20, &len, err, sizeof err);
    if (!text) {
        op_fail(out, NV_ERR_IO, NULL, "cannot read the points file: %s", err);
        return NULL;
    }
    double *x = NULL;
    bool ok = ends_with(path, ".npy") ? parse_npy_points((const unsigned char *)text, len, &x, n, err, sizeof err)
                                      : parse_csv_points(text, len, &x, n, err, sizeof err);
    free(text);
    if (!ok) {
        op_fail(out, NV_ERR_INVALID_PARAMS, "CSV: one point per line, x,y,z in mm (a header line and # comments are skipped); .npy: float64, shape (N, 3)",
                "%s", err);
        return NULL;
    }
    if (*n < 1) {
        free(x);
        op_fail(out, NV_ERR_INVALID_PARAMS, NULL, "the points file holds no points");
        return NULL;
    }
    snprintf(source, srccap, "%s (%d points)", path, *n);
    return x;
}

/* Point location */

typedef struct {
    int nn, ne, npe, elem_type; /* elem_type: SOLID_ELEM_HEX8, _TET4, _TET10 */
    bool voxel;                 /* hexahedra are axis-aligned boxes: inside = bounding box, natural coordinates from it */
    const double *xyz;
    const int *conn;
} ProbeMesh;

typedef struct {
    ProbeMesh m;
    double lo[3], hi[3], inv[3], cs[3], margin;
    double slack; /* m: how far rounding can put a node across a cell boundary, taken off the nearest-node bound */
    int n[3];
    double *ebox;  /* 6 per element: low and high corner, each widened by the element's tolerance */
    int *estart, *eitem;
    int *nstart, *nitem; /* nodes per cell, built when a point falls outside */
} Locator;

typedef struct {
    int elem;          /* -1 outside */
    double xi[3], L[4];
    int nearest;       /* outside: the nearest node */
    double dist2;      /* m^2 */
} ProbeHit;

static void locator_free(Locator *L) {
    free(L->ebox), free(L->estart), free(L->eitem), free(L->nstart), free(L->nitem);
    memset(L, 0, sizeof *L);
}

static int cell_of(const Locator *L, int k, double x) {
    double f = floor((x - L->lo[k]) * L->inv[k]);
    if (!(f >= 0)) return 0;
    if (f >= L->n[k]) return L->n[k] - 1;
    return (int)f;
}

static bool locator_build(Locator *L, const ProbeMesh *m, char *err, size_t errlen) {
    memset(L, 0, sizeof *L);
    L->m = *m;
    for (int k = 0; k < 3; k++) L->lo[k] = INFINITY, L->hi[k] = -INFINITY;
    for (int i = 0; i < m->nn; i++)
        for (int k = 0; k < 3; k++) L->lo[k] = fmin(L->lo[k], m->xyz[3 * (size_t)i + k]), L->hi[k] = fmax(L->hi[k], m->xyz[3 * (size_t)i + k]);
    L->ebox = malloc((size_t)(m->ne ? m->ne : 1) * 6 * sizeof(double));
    if (!L->ebox) goto oom;
    /* the element tolerance of the scan this replaces: 1e-9 of the element's x extent */
    for (int e = 0; e < m->ne; e++) {
        double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
        for (int a = 0; a < m->npe; a++)
            for (int k = 0; k < 3; k++) {
                double x = m->xyz[3 * (size_t)m->conn[(size_t)m->npe * e + a] + k];
                lo[k] = fmin(lo[k], x), hi[k] = fmax(hi[k], x);
            }
        double tol = 1e-9 * fmax(hi[0] - lo[0], 1e-12);
        L->margin = fmax(L->margin, tol);
        for (int k = 0; k < 3; k++) L->ebox[6 * (size_t)e + k] = lo[k] - tol, L->ebox[6 * (size_t)e + 3 + k] = hi[k] + tol;
    }
    /* about one element per cell */
    double ext[3], vol = 1;
    for (int k = 0; k < 3; k++) ext[k] = L->hi[k] - L->lo[k], vol *= fmax(ext[k], 1e-12);
    double c = cbrt(vol / (m->ne > 0 ? m->ne : 1));
    long long total = 1;
    for (int k = 0; k < 3; k++) {
        double nk = ext[k] > 0 && c > 0 ? ceil(ext[k] / c) : 1;
        L->n[k] = (int)fmin(fmax(nk, 1), 1024);
        total *= L->n[k];
    }
    while (total > 4LL * m->ne + 64) { /* thin parts: keep the grid near the element count */
        int kmax = L->n[0] >= L->n[1] && L->n[0] >= L->n[2] ? 0 : (L->n[1] >= L->n[2] ? 1 : 2);
        L->n[kmax] = (L->n[kmax] + 1) / 2;
        total = (long long)L->n[0] * L->n[1] * L->n[2];
    }
    for (int k = 0; k < 3; k++) {
        L->cs[k] = ext[k] > 0 ? ext[k] / L->n[k] : 1;
        L->inv[k] = 1 / L->cs[k];
        L->slack = fmax(L->slack, 1e-12 * (fmax(fabs(L->lo[k]), fabs(L->hi[k])) + ext[k]));
    }
    size_t ncell = (size_t)total;
    L->estart = calloc(ncell + 1, sizeof(int));
    if (!L->estart) goto oom;
    size_t nitem = 0;
    for (int pass = 0; pass < 2; pass++) {
        for (int e = 0; e < m->ne; e++) {
            const double *b = L->ebox + 6 * (size_t)e;
            int i0[3], i1[3];
            for (int k = 0; k < 3; k++) i0[k] = cell_of(L, k, b[k]), i1[k] = cell_of(L, k, b[3 + k]);
            for (int z = i0[2]; z <= i1[2]; z++)
                for (int y = i0[1]; y <= i1[1]; y++)
                    for (int x = i0[0]; x <= i1[0]; x++) {
                        size_t cidx = ((size_t)z * L->n[1] + y) * L->n[0] + x;
                        if (pass == 0) L->estart[cidx + 1]++;
                        else L->eitem[L->estart[cidx]++] = e;
                    }
        }
        if (pass == 0) {
            for (size_t i = 0; i < ncell; i++) L->estart[i + 1] += L->estart[i];
            nitem = (size_t)L->estart[ncell];
            if (nitem > (size_t)2147483647) goto oom;
            L->eitem = malloc((nitem ? nitem : 1) * sizeof(int));
            if (!L->eitem) goto oom;
        } else {
            /* the fill advanced each start to the next cell's: shift back */
            for (size_t i = ncell; i > 0; i--) L->estart[i] = L->estart[i - 1];
            L->estart[0] = 0;
        }
    }
    return true;
oom:
    locator_free(L);
    snprintf(err, errlen, "out of memory building the point locator for %d elements", m->ne);
    return false;
}

static bool locator_nodes(Locator *L) {
    if (L->nstart) return true;
    size_t ncell = (size_t)L->n[0] * L->n[1] * L->n[2];
    L->nstart = calloc(ncell + 1, sizeof(int));
    L->nitem = malloc((size_t)(L->m.nn ? L->m.nn : 1) * sizeof(int));
    if (!L->nstart || !L->nitem) {
        free(L->nstart), free(L->nitem);
        L->nstart = L->nitem = NULL;
        return false;
    }
    int *cellof = malloc((size_t)(L->m.nn ? L->m.nn : 1) * sizeof(int));
    if (!cellof) {
        free(L->nstart), free(L->nitem);
        L->nstart = L->nitem = NULL;
        return false;
    }
    for (int i = 0; i < L->m.nn; i++) {
        const double *x = L->m.xyz + 3 * (size_t)i;
        size_t c = ((size_t)cell_of(L, 2, x[2]) * L->n[1] + cell_of(L, 1, x[1])) * L->n[0] + cell_of(L, 0, x[0]);
        cellof[i] = (int)c;
        L->nstart[c + 1]++;
    }
    for (size_t i = 0; i < ncell; i++) L->nstart[i + 1] += L->nstart[i];
    for (int i = 0; i < L->m.nn; i++) L->nitem[L->nstart[cellof[i]]++] = i;
    for (size_t i = ncell; i > 0; i--) L->nstart[i] = L->nstart[i - 1];
    L->nstart[0] = 0;
    free(cellof);
    return true;
}

/* nearest node: rings of cells around the cell of q, the point projected onto the grid's box. Every node lies in the box,
 * so |p - node|^2 >= |p - q|^2 + |q - node|^2, and a node in ring r or beyond is at least the distance from q to the
 * faces of the box of rings below r away from q: once the best distance is below that bound no node can do better.
 * Equal distances go to the lower node number, as a scan of every node would choose. */
static int nearest_node(Locator *L, const double x[3], double *dist2) {
    double q[3], d2out = 0;
    int c[3];
    for (int k = 0; k < 3; k++) {
        q[k] = fmin(fmax(x[k], L->lo[k]), L->hi[k]);
        d2out += (x[k] - q[k]) * (x[k] - q[k]);
        c[k] = cell_of(L, k, q[k]);
    }
    int best = -1;
    double bd = INFINITY;
    int rmax = L->n[0] > L->n[1] ? (L->n[0] > L->n[2] ? L->n[0] : L->n[2]) : (L->n[1] > L->n[2] ? L->n[1] : L->n[2]);
    for (int r = 0; r <= rmax; r++) {
        if (r > 0 && best >= 0) {
            double lb = INFINITY;
            for (int k = 0; k < 3; k++) {
                if (c[k] - (r - 1) > 0) lb = fmin(lb, q[k] - (L->lo[k] + (c[k] - (r - 1)) * L->cs[k]));
                if (c[k] + r < L->n[k]) lb = fmin(lb, (L->lo[k] + (c[k] + r) * L->cs[k]) - q[k]);
            }
            if (lb == INFINITY) break; /* every cell has been searched */
            lb = fmax(lb - L->slack, 0);
            if (bd < (d2out + lb * lb) * (1 - 1e-12)) break;
        }
        int z0 = c[2] - r > 0 ? c[2] - r : 0, z1 = c[2] + r < L->n[2] - 1 ? c[2] + r : L->n[2] - 1;
        int y0 = c[1] - r > 0 ? c[1] - r : 0, y1 = c[1] + r < L->n[1] - 1 ? c[1] + r : L->n[1] - 1;
        int x0 = c[0] - r > 0 ? c[0] - r : 0, x1 = c[0] + r < L->n[0] - 1 ? c[0] + r : L->n[0] - 1;
        for (int z = z0; z <= z1; z++)
            for (int y = y0; y <= y1; y++) {
                /* the shell of ring r: whole rows on its z and y faces, else only its two x faces */
                bool face = abs(z - c[2]) == r || abs(y - c[1]) == r;
                int xs[2] = {c[0] - r, c[0] + r}, nx = r > 0 ? 2 : 1;
                for (int i = 0; i < (face ? x1 - x0 + 1 : nx); i++) {
                    int xx = face ? x0 + i : xs[i];
                    if (xx < 0 || xx >= L->n[0]) continue;
                    size_t cell = ((size_t)z * L->n[1] + y) * L->n[0] + xx;
                    for (int t = L->nstart[cell]; t < L->nstart[cell + 1]; t++) {
                        int nd = L->nitem[t];
                        const double *pn = L->m.xyz + 3 * (size_t)nd;
                        double d = (pn[0] - x[0]) * (pn[0] - x[0]) + (pn[1] - x[1]) * (pn[1] - x[1]) + (pn[2] - x[2]) * (pn[2] - x[2]);
                        if (d < bd || (d == bd && nd < best)) bd = d, best = nd;
                    }
                }
            }
    }
    *dist2 = bd;
    return best;
}

static bool hex_natural(const double X[8][3], const double x[3], double xi[3]) {
    xi[0] = xi[1] = xi[2] = 0;
    for (int it = 0; it < 25; it++) {
        double N[8], dN[8][3], J[3][3], dNdx[8][3], f[3] = {0, 0, 0};
        hex8_shape(xi[0], xi[1], xi[2], N, dN);
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++) f[k] += N[a] * X[a][k];
        for (int k = 0; k < 3; k++) f[k] -= x[k];
        hex8_jacobian(X, dN, J, dNdx);
        double Jm[9], Ji[9], det;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) Jm[3 * i + j] = J[i][j];
        if (!inv3(Jm, Ji, &det)) return false;
        double step = 0;
        for (int i = 0; i < 3; i++) {
            double d = -(Ji[3 * i] * f[0] + Ji[3 * i + 1] * f[1] + Ji[3 * i + 2] * f[2]);
            xi[i] += d;
            step = fmax(step, fabs(d));
        }
        if (step < 1e-12) break;
    }
    return fabs(xi[0]) <= 1 + 1e-9 && fabs(xi[1]) <= 1 + 1e-9 && fabs(xi[2]) <= 1 + 1e-9;
}

/* volume coordinates of x in a (possibly curved) tetrahedron, by Newton on (xi, eta, zeta); true when inside */
static bool tet_natural(int type, const double (*X)[3], const double x[3], double L[4]) {
    double xi[3] = {0.25, 0.25, 0.25};
    int n = tet_nodes(type);
    for (int it = 0; it < 25; it++) {
        double N[10], dN[10][3], J[3][3], f[3] = {0, 0, 0};
        L[0] = 1 - xi[0] - xi[1] - xi[2], L[1] = xi[0], L[2] = xi[1], L[3] = xi[2];
        tet_shape(type, L, N, dN);
        for (int a = 0; a < n; a++)
            for (int k = 0; k < 3; k++) f[k] += N[a] * X[a][k];
        for (int k = 0; k < 3; k++) f[k] -= x[k];
        tet_jacobian(type, X, (const double (*)[3])dN, J, NULL);
        double Jm[9], Ji[9], det;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) Jm[3 * i + j] = J[i][j];
        if (!inv3(Jm, Ji, &det)) return false;
        double step = 0;
        for (int i = 0; i < 3; i++) {
            double d = -(Ji[3 * i] * f[0] + Ji[3 * i + 1] * f[1] + Ji[3 * i + 2] * f[2]);
            xi[i] += d;
            step = fmax(step, fabs(d));
        }
        if (step < 1e-13) break;
    }
    L[0] = 1 - xi[0] - xi[1] - xi[2], L[1] = xi[0], L[2] = xi[1], L[3] = xi[2];
    return L[0] >= -1e-9 && L[1] >= -1e-9 && L[2] >= -1e-9 && L[3] >= -1e-9;
}

static void locate(Locator *L, const double x[3], ProbeHit *h) {
    memset(h, 0, sizeof *h);
    h->elem = -1, h->nearest = -1;
    const ProbeMesh *m = &L->m;
    bool near_box = true;
    for (int k = 0; k < 3; k++) near_box = near_box && x[k] >= L->lo[k] - L->margin && x[k] <= L->hi[k] + L->margin;
    if (near_box) {
        size_t cell = ((size_t)cell_of(L, 2, x[2]) * L->n[1] + cell_of(L, 1, x[1])) * L->n[0] + cell_of(L, 0, x[0]);
        for (int t = L->estart[cell]; t < L->estart[cell + 1] && h->elem < 0; t++) {
            int e = L->eitem[t];
            const double *b = L->ebox + 6 * (size_t)e;
            if (x[0] < b[0] || x[0] > b[3] || x[1] < b[1] || x[1] > b[4] || x[2] < b[2] || x[2] > b[5]) continue;
            double X[10][3];
            for (int a = 0; a < m->npe; a++)
                for (int k = 0; k < 3; k++) X[a][k] = m->xyz[3 * (size_t)m->conn[(size_t)m->npe * e + a] + k];
            if (m->voxel) {
                /* an axis-aligned box: its bounding box is the element, and the natural coordinates are linear in x */
                for (int k = 0; k < 3; k++) {
                    double lo = INFINITY, hi = -INFINITY;
                    for (int a = 0; a < 8; a++) lo = fmin(lo, X[a][k]), hi = fmax(hi, X[a][k]);
                    h->xi[k] = hi > lo ? 2 * (x[k] - lo) / (hi - lo) - 1 : 0;
                }
                h->elem = e;
            } else if (m->elem_type ? tet_natural(m->elem_type, (const double (*)[3])X, x, h->L) : hex_natural(X, x, h->xi)) {
                h->elem = e;
            }
        }
    }
}

/* Many points are located and evaluated on the thread pool, each point on its own: the values do not depend on how the
 * points are shared out. The node grid of the nearest-node search is built once, before the outside points are searched. */
enum { PROBE_PARALLEL_POINTS = 4096, PROBE_BLOCK = 8192 };

typedef struct {
    Locator *L;
    const double *pts; /* mm */
    ProbeHit *hits;
} LocateCtx;

static void locate_range(void *vctx, int begin, int end, int tid) {
    (void)tid;
    LocateCtx *c = vctx;
    for (int i = begin; i < end; i++) {
        double x[3] = {1e-3 * c->pts[3 * (size_t)i], 1e-3 * c->pts[3 * (size_t)i + 1], 1e-3 * c->pts[3 * (size_t)i + 2]};
        locate(c->L, x, &c->hits[i]);
    }
}

static void nearest_range(void *vctx, int begin, int end, int tid) {
    (void)tid;
    LocateCtx *c = vctx;
    for (int i = begin; i < end; i++) {
        if (c->hits[i].elem >= 0) continue;
        double x[3] = {1e-3 * c->pts[3 * (size_t)i], 1e-3 * c->pts[3 * (size_t)i + 1], 1e-3 * c->pts[3 * (size_t)i + 2]};
        c->hits[i].nearest = nearest_node(c->L, x, &c->hits[i].dist2);
    }
}

/* every point's element (or, outside, its nearest node); returns how many are inside */
static int locate_all(Locator *L, const double *pts, int n, ProbeHit *hits, ThreadPool *pool) {
    LocateCtx ctx = {L, pts, hits};
    if (pool) pool_for(pool, n, 256, locate_range, &ctx);
    else locate_range(&ctx, 0, n, 0);
    int inside = 0;
    for (int i = 0; i < n; i++) inside += hits[i].elem >= 0;
    if (inside < n && locator_nodes(L)) {
        if (pool) pool_for(pool, n, 256, nearest_range, &ctx);
        else nearest_range(&ctx, 0, n, 0);
    }
    return inside;
}

static void shape_at(const ProbeMesh *m, const ProbeHit *h, double N[10]) {
    double dN[10][3];
    if (m->elem_type) tet_shape(m->elem_type, h->L, N, NULL);
    else hex8_shape(h->xi[0], h->xi[1], h->xi[2], N, dN);
}

/* Values */

typedef struct {
    double x_mm[3];
    int inside, elem, body, nearest;
    double nearest_mm[3], dist_mm;
    int time_index;
    double time_s;
    bool has_T, has_u, has_s, has_vm_only, has_gp;
    double T_c;
    double u_mm[4];          /* x, y, z, magnitude */
    double s_mpa[6], p_mpa[3], dir[3][3];
    int unique;
    double vm_mpa, tresca_mpa;
    double gp_min, gp_max;
    int touches_support;
} ProbeValue;

static const char *const TENSOR_COMP[6] = {"xx", "yy", "zz", "xy", "yz", "zx"};

/* principal values (as results_query reports them), their directions, von Mises and Tresca of a tensor in Pa */
static void stress_values(const double s[6], ProbeValue *v) {
    v->has_s = true;
    for (int k = 0; k < 6; k++) v->s_mpa[k] = 1e-6 * s[k];
    double ev[3];
    sym3_eigenvalues(s, ev);
    for (int k = 0; k < 3; k++) v->p_mpa[k] = 1e-6 * ev[k];
    v->vm_mpa = 1e-6 * von_mises(s);
    v->tresca_mpa = 1e-6 * (ev[0] - ev[2]);
    double A[9] = {s[0], s[3], s[5], s[3], s[1], s[4], s[5], s[4], s[2]}, w[3], V[9];
    if (!dense_sym_eigen(A, 3, w, V)) {
        memset(v->dir, 0, sizeof v->dir);
        v->unique = 0;
        return;
    }
    /* columns of V in ascending order of w: s1 is the last */
    for (int i = 0; i < 2; i++) {
        int col = 2 - i, kmax = 0;
        for (int k = 0; k < 3; k++) v->dir[i][k] = V[3 * k + col];
        for (int k = 1; k < 3; k++)
            if (fabs(v->dir[i][k]) > fabs(v->dir[i][kmax])) kmax = k;
        if (v->dir[i][kmax] < 0)
            for (int k = 0; k < 3; k++) v->dir[i][k] = -v->dir[i][k];
    }
    const double *a = v->dir[0], *b = v->dir[1];
    v->dir[2][0] = a[1] * b[2] - a[2] * b[1], v->dir[2][1] = a[2] * b[0] - a[0] * b[2], v->dir[2][2] = a[0] * b[1] - a[1] * b[0];
    double scale = fmax(fabs(ev[0]), fmax(fabs(ev[1]), fabs(ev[2]))), tol = 1e-9 * scale;
    v->unique = ev[0] - ev[1] > tol && ev[1] - ev[2] > tol;
}

static void outside_values(const ProbeMesh *m, const ProbeHit *h, ProbeValue *v) {
    v->inside = 0, v->elem = -1, v->body = -1;
    v->nearest = h->nearest;
    if (h->nearest >= 0) {
        for (int k = 0; k < 3; k++) v->nearest_mm[k] = 1e3 * m->xyz[3 * (size_t)h->nearest + k];
        v->dist_mm = 1e3 * sqrt(h->dist2);
    } else {
        v->dist_mm = NAN;
    }
}

static bool node_supported(const StaticModel *m, int nd) {
    size_t q = 3 * (size_t)nd;
    return m->fixed[q] || m->fixed[q + 1] || m->fixed[q + 2];
}

static void static_value(const StaticResults *r, const ProbeMesh *pm, const ProbeHit *h, const double x_mm[3], ProbeValue *v) {
    const StaticModel *m = &r->model;
    memset(v, 0, sizeof *v);
    memcpy(v->x_mm, x_mm, sizeof v->x_mm);
    v->time_index = -1;
    if (h->elem < 0) {
        outside_values(pm, h, v);
        return;
    }
    int found = h->elem, npe = sa_npe(m);
    double N[10], u[3] = {0, 0, 0}, s[6] = {0, 0, 0, 0, 0, 0};
    shape_at(pm, h, N);
    for (int a = 0; a < npe; a++) {
        int nd = m->conn[(size_t)npe * found + a];
        for (int k = 0; k < 3; k++) u[k] += N[a] * r->sol.u[3 * (size_t)nd + k];
        for (int k = 0; k < 6; k++) s[k] += N[a] * r->sol.node_stress[6 * (size_t)nd + k];
    }
    v->inside = 1, v->elem = found, v->nearest = -1;
    v->body = m->elem_body[found] >= 0 && m->elem_body[found] < m->nbodies ? m->elem_body[found] : -1;
    v->has_u = true;
    for (int k = 0; k < 3; k++) v->u_mm[k] = 1e3 * u[k];
    v->u_mm[3] = 1e3 * sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
    stress_values(s, v);
    double gmin = INFINITY, gmax = 0;
    int ngp = sa_ngp(m);
    for (int g = 0; g < ngp; g++) {
        double vm = von_mises(r->sol.gp_stress + 6 * ((size_t)ngp * found + (size_t)g));
        gmin = fmin(gmin, vm), gmax = fmax(gmax, vm);
    }
    v->has_gp = true;
    v->gp_min = 1e-6 * gmin, v->gp_max = 1e-6 * gmax;
    for (int a = 0; a < npe; a++) v->touches_support |= node_supported(m, m->conn[(size_t)npe * found + a]);
}

static void transient_value(const ThermalCase *c, const ProbeMesh *pm, const ProbeHit *h, const double x_mm[3], int t, ProbeValue *v) {
    memset(v, 0, sizeof *v);
    memcpy(v->x_mm, x_mm, sizeof v->x_mm);
    v->time_index = t;
    v->time_s = c->times[t];
    if (h->elem < 0) {
        outside_values(pm, h, v);
        return;
    }
    int found = h->elem;
    double N[10];
    shape_at(pm, h, N);
    size_t nn = (size_t)c->nnodes;
    v->inside = 1, v->elem = found, v->nearest = -1;
    v->body = c->elem_body && c->elem_body[found] >= 0 && c->elem_body[found] < c->nbodies ? c->elem_body[found] : -1;
    int npe = pm->npe; /* 8 for voxels, 4 or 10 for tetrahedra */
    const int *en = c->conn + (size_t)npe * (size_t)found;
    if (c->T) { /* lpbf-build: a build stores no temperature field */
        double temp = 0;
        for (int a = 0; a < npe; a++) temp += N[a] * c->T[(size_t)t * nn + (size_t)en[a]];
        v->has_T = true, v->T_c = temp - 273.15;
    }
    if (!c->has_mech) return;
    double u[3] = {0, 0, 0};
    for (int a = 0; a < npe; a++)
        for (int k = 0; k < 3; k++) u[k] += N[a] * c->mech_u[(size_t)t * 3 * nn + 3 * (size_t)en[a] + (size_t)k];
    v->has_u = true;
    for (int k = 0; k < 3; k++) v->u_mm[k] = 1e3 * u[k];
    v->u_mm[3] = 1e3 * sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
    if (c->mech_stress) {
        double s[6] = {0, 0, 0, 0, 0, 0};
        for (int a = 0; a < npe; a++)
            for (int k = 0; k < 6; k++) s[k] += N[a] * c->mech_stress[(size_t)t * 6 * nn + 6 * (size_t)en[a] + (size_t)k];
        stress_values(s, v);
    } else {
        double vm = 0;
        for (int a = 0; a < npe; a++) vm += N[a] * c->mech_vm[(size_t)t * nn + (size_t)en[a]];
        v->has_vm_only = true, v->vm_mpa = 1e-6 * vm;
    }
}

/* Output */

typedef struct {
    const char *name, *unit;
} Column;

typedef struct {
    Column col[48];
    int n;
    bool time, temperature, displacement, stress, vm_only, gauss;
} Layout;

static void add_col(Layout *L, const char *name, const char *unit) { L->col[L->n++] = (Column){name, unit}; }

static void layout_make(Layout *L, bool time, bool temperature, bool displacement, bool stress, bool vm_only, bool gauss) {
    memset(L, 0, sizeof *L);
    L->time = time, L->temperature = temperature, L->displacement = displacement, L->stress = stress, L->vm_only = vm_only, L->gauss = gauss;
    add_col(L, "point", "index"), add_col(L, "x_mm", "mm"), add_col(L, "y_mm", "mm"), add_col(L, "z_mm", "mm");
    add_col(L, "inside", "1 or 0"), add_col(L, "element", "index, -1 outside"), add_col(L, "body", "index into bodies, -1 outside");
    if (time) add_col(L, "time_index", "index"), add_col(L, "time_s", "s");
    if (temperature) add_col(L, "temperature_c", "degC");
    if (displacement) add_col(L, "ux_mm", "mm"), add_col(L, "uy_mm", "mm"), add_col(L, "uz_mm", "mm"), add_col(L, "u_mm", "mm");
    if (stress) {
        add_col(L, "sxx_mpa", "MPa"), add_col(L, "syy_mpa", "MPa"), add_col(L, "szz_mpa", "MPa");
        add_col(L, "sxy_mpa", "MPa"), add_col(L, "syz_mpa", "MPa"), add_col(L, "szx_mpa", "MPa");
        add_col(L, "s1_mpa", "MPa"), add_col(L, "s2_mpa", "MPa"), add_col(L, "s3_mpa", "MPa");
        static const char *const D[9] = {"d1_x", "d1_y", "d1_z", "d2_x", "d2_y", "d2_z", "d3_x", "d3_y", "d3_z"};
        for (int i = 0; i < 9; i++) add_col(L, D[i], "unit vector");
        add_col(L, "directions_unique", "1 or 0");
        add_col(L, "von_mises_mpa", "MPa"), add_col(L, "tresca_mpa", "MPa");
    } else if (vm_only) {
        add_col(L, "von_mises_mpa", "MPa (interpolated nodal values)");
    }
    if (gauss) add_col(L, "element_gp_von_mises_min_mpa", "MPa"), add_col(L, "element_gp_von_mises_max_mpa", "MPa"), add_col(L, "element_touches_support", "1 or 0");
    add_col(L, "nearest_node", "index, outside points only, else -1"), add_col(L, "distance_mm", "mm, outside points only, else 0");
}

static void value_row(const Layout *L, int point, const ProbeValue *v, double *row) {
    int c = 0;
    double nan = NAN;
    bool in = v->inside != 0;
    row[c++] = point;
    for (int k = 0; k < 3; k++) row[c++] = v->x_mm[k];
    row[c++] = v->inside, row[c++] = v->elem, row[c++] = v->body;
    if (L->time) row[c++] = v->time_index, row[c++] = v->time_s;
    if (L->temperature) row[c++] = in && v->has_T ? v->T_c : nan;
    if (L->displacement)
        for (int k = 0; k < 4; k++) row[c++] = in && v->has_u ? v->u_mm[k] : nan;
    if (L->stress) {
        bool s = in && v->has_s;
        for (int k = 0; k < 6; k++) row[c++] = s ? v->s_mpa[k] : nan;
        for (int k = 0; k < 3; k++) row[c++] = s ? v->p_mpa[k] : nan;
        for (int i = 0; i < 3; i++)
            for (int k = 0; k < 3; k++) row[c++] = s ? v->dir[i][k] : nan;
        row[c++] = s ? v->unique : nan;
        row[c++] = s ? v->vm_mpa : nan, row[c++] = s ? v->tresca_mpa : nan;
    } else if (L->vm_only) {
        row[c++] = in && v->has_vm_only ? v->vm_mpa : nan;
    }
    if (L->gauss) {
        row[c++] = in && v->has_gp ? v->gp_min : nan;
        row[c++] = in && v->has_gp ? v->gp_max : nan;
        row[c++] = in ? v->touches_support : nan;
    }
    row[c++] = in ? -1 : v->nearest;
    row[c++] = in ? 0 : v->dist_mm;
}

static void put_stress_json(JsonValue *o, const ProbeValue *v) {
    JsonValue *so = json_set_object(o, "stress_mpa_interpolated_nodal_average");
    for (int k = 0; k < 6; k++) json_set_number(so, TENSOR_COMP[k], v->s_mpa[k]);
    json_set(o, "principal_stress_mpa", json_vec3(v->p_mpa[0], v->p_mpa[1], v->p_mpa[2]));
    JsonValue *dirs = json_set_array(o, "principal_directions");
    for (int i = 0; i < 3; i++) json_push(dirs, json_vec3(v->dir[i][0], v->dir[i][1], v->dir[i][2]));
    json_set_bool(o, "principal_directions_unique", v->unique != 0);
    json_set_number(o, "von_mises_mpa", v->vm_mpa);
    json_set_number(o, "tresca_mpa", v->tresca_mpa);
    json_set_number(o, "max_shear_mpa", 0.5 * v->tresca_mpa);
}

static void put_displacement_json(JsonValue *o, const ProbeValue *v) {
    JsonValue *d = json_set_object(o, "displacement_mm");
    json_set_number(d, "x", v->u_mm[0]);
    json_set_number(d, "y", v->u_mm[1]);
    json_set_number(d, "z", v->u_mm[2]);
    json_set_number(d, "magnitude", v->u_mm[3]);
}

static JsonValue *value_json(const ProbeValue *v, const ProbeHit *h, const char *const *body_names, int nbodies, int elem_type, bool is_static) {
    JsonValue *o = json_object();
    json_set(o, "point_mm", json_vec3(v->x_mm[0], v->x_mm[1], v->x_mm[2]));
    if (!v->inside) {
        json_set_bool(o, "inside", false);
        if (v->nearest >= 0) {
            json_set_int(o, "nearest_node", v->nearest);
            json_set(o, "nearest_node_mm", json_vec3(v->nearest_mm[0], v->nearest_mm[1], v->nearest_mm[2]));
            json_set_number(o, "distance_mm", v->dist_mm);
        }
        json_set_string(o, "note", !is_static ? "the point is outside the meshed volume"
                                   : elem_type ? "the point is outside the meshed volume (the faceted mesh surface differs slightly from the STL "
                                                 "surface, and an edge the mesher did not keep is rounded at the cell scale)"
                                               : "the point is outside the meshed volume (the voxel boundary differs from the STL surface)");
        return o;
    }
    json_set_bool(o, "inside", true);
    json_set_int(o, "element", v->elem);
    if (v->body >= 0 && v->body < nbodies) json_set_string(o, "body", body_names[v->body]);
    if (is_static) {
        if (elem_type) json_set(o, "volume_coordinates", json_numbers(h->L, 4));
        else json_set(o, "natural_coordinates", json_vec3(h->xi[0], h->xi[1], h->xi[2]));
    }
    if (v->has_T) json_set_number(o, "temperature_c", v->T_c);
    if (v->has_u) put_displacement_json(o, v);
    if (v->has_s) put_stress_json(o, v);
    else if (v->has_vm_only) json_set_number(o, "von_mises_mpa", v->vm_mpa);
    if (v->has_gp) {
        JsonValue *gp = json_set_object(o, "element_gauss_point_von_mises_mpa");
        json_set_number(gp, "min", v->gp_min);
        json_set_number(gp, "max", v->gp_max);
        json_set_bool(o, "element_touches_support", v->touches_support != 0);
    }
    return o;
}

static JsonValue *history_row_json(const ProbeValue *v) {
    JsonValue *row = json_object();
    json_set_number(row, "time_s", v->time_s);
    if (v->has_T) json_set_number(row, "temperature_c", v->T_c);
    if (v->has_u) {
        json_set_number(row, "uz_mm", v->u_mm[2]); /* the quantity a build has: the vertical displacement of the point */
        put_displacement_json(row, v);
    }
    if (v->has_s) put_stress_json(row, v);
    else if (v->has_vm_only) json_set_number(row, "von_mises_mpa", v->vm_mpa);
    return row;
}

static JsonValue *conventions_json(bool stress, bool vm_only) {
    JsonValue *c = json_object();
    json_set_string(c, "units", "coordinates and displacements mm, stresses MPa, temperatures degC; the build frame of the undeformed geometry");
    if (stress) {
        json_set_string(c, "stress_components",
                        "tensor components in the Voigt order xx, yy, zz, xy, yz, zx; shear entries are the tensor components sigma_xy, sigma_yz, "
                        "sigma_zx (stress has no factor 2; strains elsewhere in the engine use engineering shear, gamma_ij = 2 epsilon_ij)");
        json_set_string(c, "stress_field",
                        "the nodal-average stress (Gauss-point stresses extrapolated to the nodes and averaged over the elements around each node) "
                        "interpolated with the element's shape functions at the point");
        json_set_string(c, "principal",
                        "principal stresses s1 >= s2 >= s3 of that tensor; principal_directions are the unit vectors of s1, s2, s3 in that order, the "
                        "first two with their largest component positive and the third completing a right-handed set. Where principal stresses "
                        "coincide (within 1e-9 of the largest) the directions are not unique and principal_directions_unique is false");
        json_set_string(c, "von_mises", "sqrt(((s1 - s2)^2 + (s2 - s3)^2 + (s3 - s1)^2) / 2) of the interpolated tensor");
        json_set_string(c, "tresca", "tresca_mpa = s1 - s3, the Tresca equivalent stress; max_shear_mpa = (s1 - s3) / 2");
    } else if (vm_only) {
        json_set_string(c, "von_mises", "nodal von Mises values interpolated at the point (this run stored no stress tensor)");
    }
    return c;
}

/* the default file for an output too large to return inline: <run_dir>/probes/probe_<hash of the request>.npy */
static bool default_output(Engine *e, const char *run_dir, const double *pts, int n, const char *tag, char *path, size_t cap, OpResult *out) {
    if (!run_dir[0]) {
        op_fail(out, NV_ERR_PRECONDITION, "pass output_file (.npy or .csv) within the server's write roots", "the job has no run directory for the output");
        return false;
    }
    Sha256 h;
    unsigned char dg[32];
    char hex[65], dir[NV_PATH_MAX], name[96], err[700];
    sha256_init(&h);
    sha256_update(&h, pts, (size_t)n * 3 * sizeof(double));
    sha256_update(&h, tag, strlen(tag));
    sha256_final(&h, dg);
    sha256_hex(dg, hex);
    hex[16] = 0;
    snprintf(name, sizeof name, "probe_%d_points_%s.npy", n, hex);
    if (!path_join(dir, sizeof dir, run_dir, "probes") || !engine_resolve_write_path(e, NULL, dir, true, true, dir, sizeof dir, err, sizeof err) ||
        !path_join(path, cap, dir, name)) {
        op_fail(out, NV_ERR_PERMISSION, "pass output_file (.npy or .csv) within the server's write roots", "cannot write the probe output next to the run: %s",
                err);
        return false;
    }
    return true;
}

typedef void (*ValueFn)(const void *res, const ProbeMesh *pm, const ProbeHit *h, const double x_mm[3], int t, ProbeValue *v);

static void static_value_fn(const void *res, const ProbeMesh *pm, const ProbeHit *h, const double x_mm[3], int t, ProbeValue *v) {
    (void)t;
    static_value(res, pm, h, x_mm, v);
}

static void transient_value_fn(const void *res, const ProbeMesh *pm, const ProbeHit *h, const double x_mm[3], int t, ProbeValue *v) {
    transient_value(res, pm, h, x_mm, t, v);
}

typedef struct {
    const Layout *lay;
    const void *res;
    ValueFn fn;
    const ProbeMesh *pm;
    const ProbeHit *hits;
    const double *pts;
    int first, t0, nt; /* the block starts at point `first`; nt stored times per point */
    double *rows;
} RowsCtx;

static void rows_range(void *vctx, int begin, int end, int tid) {
    (void)tid;
    RowsCtx *c = vctx;
    for (int k = begin; k < end; k++) {
        int i = c->first + k;
        for (int t = 0; t < c->nt; t++) {
            ProbeValue v;
            c->fn(c->res, c->pm, &c->hits[i], c->pts + 3 * (size_t)i, c->t0 + t, &v);
            value_row(c->lay, i, &v, c->rows + ((size_t)k * c->nt + t) * c->lay->n);
        }
    }
}

/* rows computed a block of points at a time (on the pool when there is one) and written in order: the history of
 * 100 000 points need not be held in memory */
static bool write_rows(const char *path, const Layout *lay, const void *res, ValueFn fn, const ProbeMesh *pm, const ProbeHit *hits, const double *pts, int n,
                       int t0, int t1, ThreadPool *pool, char *err, size_t errlen) {
    bool npy = ends_with(path, ".npy");
    int nt = t1 - t0 + 1;
    size_t rows = (size_t)n * (size_t)nt, shape[2] = {rows, (size_t)lay->n};
    int block = PROBE_BLOCK / nt > 0 ? PROBE_BLOCK / nt : 1;
    double *buf = malloc((size_t)block * nt * lay->n * sizeof(double));
    char tmp[NV_PATH_MAX + 32], hdr[1024];
    snprintf(tmp, sizeof tmp, "%s.tmp%ld", path, (long)getpid());
    if (!buf) {
        snprintf(err, errlen, "out of memory for the probe rows");
        return false;
    }
    FILE *f = fopen(tmp, "wb");
    if (!f) {
        free(buf);
        snprintf(err, errlen, "cannot write %s: %s", tmp, strerror(errno));
        return false;
    }
    bool ok = true;
    if (npy) {
        size_t hl = npy_header(hdr, sizeof hdr, NPY_F8, shape, 2);
        ok = hl && fwrite(hdr, 1, hl, f) == hl;
    } else {
        for (int c = 0; c < lay->n && ok; c++) ok = fprintf(f, "%s%s", c ? "," : "", lay->col[c].name) > 0;
        ok = ok && fputc('\n', f) != EOF;
    }
    for (int first = 0; first < n && ok; first += block) {
        int m = n - first < block ? n - first : block;
        RowsCtx ctx = {lay, res, fn, pm, hits, pts, first, t0, nt, buf};
        if (pool && m > 64) pool_for(pool, m, 64, rows_range, &ctx);
        else rows_range(&ctx, 0, m, 0);
        size_t count = (size_t)m * nt * lay->n;
        if (npy) {
            ok = fwrite(buf, sizeof(double), count, f) == count;
        } else {
            for (size_t r = 0; r < (size_t)m * nt && ok; r++) {
                for (int c = 0; c < lay->n && ok; c++) ok = fprintf(f, "%s%.17g", c ? "," : "", buf[r * lay->n + c]) > 0;
                ok = ok && fputc('\n', f) != EOF;
            }
        }
    }
    free(buf);
    if (fclose(f) != 0) ok = false;
    if (!ok || rename(tmp, path) != 0) {
        remove(tmp);
        snprintf(err, errlen, "cannot write %s (disk full?)", path);
        return false;
    }
    return true;
}

typedef struct {
    const char *id, *run_dir;
    const void *res;
    ValueFn fn;
    ProbeMesh pm;
    bool is_static, history;
    bool steady;               /* a steady_thermal result: its one stored time is the converged state */
    int time, ntimes;          /* transient: the stored time and the number of stored times */
    const double *times;
    const char *const *body_names;
    int nbodies;
    Layout lay;
} ProbeJob;

static void run_probe(Engine *e, const JsonValue *p, OpResult *out, ProbeJob *pj) {
    char source[NV_PATH_MAX + 64], err[700];
    int n = 0;
    double *pts = probe_points(e, p, &n, source, sizeof source, out);
    if (!pts) return;
    if (n > PROBE_MAX_POINTS) {
        free(pts);
        op_fail(out, NV_ERR_RESOURCE_LIMIT, "split the points into several calls", "%d points; at most %d per call", n, PROBE_MAX_POINTS);
        return;
    }
    Locator L;
    ProbeHit *hits = malloc((size_t)(n ? n : 1) * sizeof *hits);
    if (!hits || !locator_build(&L, &pj->pm, err, sizeof err)) {
        free(hits), free(pts);
        op_fail(out, NV_ERR_RESOURCE_LIMIT, "probe fewer points per call", "%s", hits ? err : "out of memory");
        return;
    }
    int threads = cpu_perf_count();
    ThreadPool *pool = n >= PROBE_PARALLEL_POINTS && threads > 1 ? pool_create(threads) : NULL;
    int inside = locate_all(&L, pts, n, hits, pool);
    int t0 = pj->is_static ? 0 : (pj->history ? 0 : pj->time), t1 = pj->is_static ? 0 : (pj->history ? pj->ntimes - 1 : pj->time);
    size_t rows = (size_t)n * (size_t)(t1 - t0 + 1);
    const char *file = json_get_str(p, "output_file", NULL);
    JsonValue *v = json_object();
    json_set_string(v, "job_id", pj->id);
    if (!pj->is_static) {
        json_set_int(v, "time_index", pj->time);
        json_set_number(v, "time_s", pj->times[pj->time]);
        if (pj->steady) json_set_bool(v, "steady_state", true);
    }
    json_set_int(v, "points", n);
    json_set_int(v, "inside", inside);
    json_set_int(v, "outside", n - inside);
    json_set_string(v, "points_from", source);
    json_set(v, "conventions", conventions_json(pj->lay.stress, pj->lay.vm_only));
    if (!file && n <= PROBE_INLINE_POINTS && rows <= PROBE_INLINE_ROWS) {
        JsonValue *arr = json_set_array(v, "probes");
        for (int i = 0; i < n; i++) {
            ProbeValue pv;
            pj->fn(pj->res, &pj->pm, &hits[i], pts + 3 * (size_t)i, pj->time, &pv);
            JsonValue *o = value_json(&pv, &hits[i], pj->body_names, pj->nbodies, pj->pm.elem_type, pj->is_static);
            if (pj->history && pv.inside) {
                JsonValue *hs = json_set_array(o, "history");
                for (int t = 0; t < pj->ntimes; t++) {
                    ProbeValue hv;
                    pj->fn(pj->res, &pj->pm, &hits[i], pts + 3 * (size_t)i, t, &hv);
                    json_push(hs, history_row_json(&hv));
                }
            }
            json_push(arr, o);
        }
    } else {
        char path[NV_PATH_MAX];
        if (file) {
            if (!ends_with(file, ".npy") && !ends_with(file, ".csv")) {
                op_fail(out, NV_ERR_INVALID_PARAMS, "name the output file .npy or .csv", "output_file '%s' is neither .npy nor .csv", file);
                goto done;
            }
            if (!engine_resolve_write_path(e, NULL, file, false, true, path, sizeof path, err, sizeof err)) {
                op_fail(out, NV_ERR_PERMISSION, NULL, "%s", err);
                goto done;
            }
        } else {
            char tag[64];
            snprintf(tag, sizeof tag, "%d %d %d", pj->is_static, t0, t1);
            if (!default_output(e, pj->run_dir, pts, n, tag, path, sizeof path, out)) goto done;
        }
        if (!write_rows(path, &pj->lay, pj->res, pj->fn, &pj->pm, hits, pts, n, t0, t1, pool, err, sizeof err)) {
            op_fail(out, NV_ERR_IO, NULL, "%s", err);
            goto done;
        }
        char hex[65] = "";
        uint64_t bytes = 0;
        sha256_file(path, hex, &bytes);
        JsonValue *fo = json_set_object(v, "output");
        json_set_string(fo, "path", path);
        json_set_string(fo, "format", ends_with(path, ".npy") ? "npy" : "csv");
        json_set_int(fo, "rows", (long long)rows);
        json_set_int(fo, "bytes", (long long)bytes);
        json_set_string(fo, "sha256", hex);
        json_set_string(fo, "layout",
                        ends_with(path, ".npy") ? "a float64 array of shape (rows, columns), C order; one row per point (per point and stored time with "
                                                  "history, the times of a point consecutive); NaN where a value does not exist (outside points)"
                                                : "comma-separated, a header row with the column names, then one row per point (per point and stored "
                                                  "time with history); numbers with 17 significant digits, nan where a value does not exist");
        if (!file)
            json_set_string(fo, "why_a_file", "more points (or points times stored times) than are returned inline; pass output_file to choose the path");
        JsonValue *cols = json_set_array(fo, "columns");
        for (int c = 0; c < pj->lay.n; c++) {
            JsonValue *co = json_object();
            json_set_string(co, "name", pj->lay.col[c].name);
            json_set_string(co, "unit", pj->lay.col[c].unit);
            json_push(cols, co);
        }
        JsonValue *bn = json_set_array(v, "bodies");
        for (int b = 0; b < pj->nbodies; b++) json_push(bn, json_string(pj->body_names[b]));
    }
    free(hits), free(pts);
    locator_free(&L);
    if (pool) pool_destroy(pool);
    op_succeed(out, v);
    return;
done:
    json_free(v);
    free(hits), free(pts);
    locator_free(&L);
    if (pool) pool_destroy(pool);
}

void op_probe_static(Engine *e, const JsonValue *p, OpResult *out, const char *id, const StaticResults *r) {
    const StaticModel *m = &r->model;
    const char *names[MESH_MAX_BODIES];
    for (int b = 0; b < m->nbodies && b < MESH_MAX_BODIES; b++) names[b] = m->body_name[b];
    ProbeJob pj = {.id = id, .run_dir = r->run_dir, .res = r, .fn = static_value_fn, .is_static = true, .body_names = names, .nbodies = m->nbodies};
    pj.pm = (ProbeMesh){m->nnodes, m->nelems, sa_npe(m), m->elem_type, false, m->xyz, m->conn};
    layout_make(&pj.lay, false, false, true, true, false, true);
    run_probe(e, p, out, &pj);
}

void op_probe_transient(Engine *e, const JsonValue *p, OpResult *out, const char *id, const ThermalCase *c, int time) {
    const char *names[MESH_MAX_BODIES];
    for (int b = 0; b < c->nbodies && b < MESH_MAX_BODIES; b++) names[b] = c->body_name[b];
    ProbeJob pj = {.id = id, .run_dir = c->run_dir, .res = c, .fn = transient_value_fn, .is_static = false, .history = json_get_bool(p, "history", false),
                   .time = time, .ntimes = c->noutputs, .times = c->times, .body_names = names, .nbodies = c->nbodies,
                   .steady = c->settings.steady};
    pj.pm = (ProbeMesh){c->nnodes, c->nelems, tc_npe(c), c->elem_type, !c->elem_type, c->xyz, c->conn}; /* voxels or TET4/TET10 */
    layout_make(&pj.lay, true, c->T != NULL, c->has_mech, c->has_mech && c->mech_stress, c->has_mech && !c->mech_stress, false);
    run_probe(e, p, out, &pj);
}
