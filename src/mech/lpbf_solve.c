/* lpbf_solve.c - the linear solves of an LPBF build, with the factorised operator kept (lpbf_solve.h)
 *
 * The system is the one solid_solve assembles (src/fem/solid.c): its equation numbering, its elimination of hanging
 * nodes through their resolved masters, its stiffness-scale and material conventions, its ordering (nested dissection
 * over the node graph of the assembled matrix) and its equilibrium check. The hanging-node resolution and the ordering's
 * node graph are carried over from solid.c line for line (static there), so that the two paths cannot drift apart in
 * what they solve; what differs is how: one supernodal factor kept while the operator is unchanged, and per-shape
 * element operators instead of per-element integration. */
#include "lpbf_solve.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../fem/hex8.h"
#include "../fem/snchol.h"
#include "../fem/sparse.h"

enum { OPS_MAX = 4096, HANG_MAX_RESOLVED = 16, HANG_MAX_DEPTH = 8, AUTO_DIRECT_MAX = 250000 };

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* ---- element operators, one per shape and material --------------------------------------------------------------- */

typedef struct HexOps {
    int64_t key[24];
    double D[36];
    double Ke[576];  /* 24 x 24, row-major, the element stiffness */
    double G0[144];  /* 24 x 6: the nodal forces of a unit eigenstrain component (hex8_initial_strain_load) */
    double Su[1152]; /* 48 x 24: the Gauss-point stresses of a unit nodal displacement (hex8_gauss_strain_stress) */
    double S0[288];  /* 48 x 6: the Gauss-point stresses of a unit eigenstrain component */
} HexOps;

/* the shape key of solid.c: the corners relative to the first, in units of 1e-9 of the element's size */
static bool shape_key(const double X[8][3], int64_t key[24]) {
    double size = 0;
    for (int k = 0; k < 3; k++) size = fmax(size, fabs(X[6][k] - X[0][k]));
    if (!(size > 0)) return false;
    double tol = size * 1e-9;
    for (int a = 0; a < 8; a++)
        for (int k = 0; k < 3; k++) {
            double r = (X[a][k] - X[0][k]) / tol;
            if (!(fabs(r) < 9e15)) return false;
            key[3 * a + k] = llround(r);
        }
    return true;
}

static bool ops_build(HexOps *o, const double X[8][3], const double D[6][6], Hex8Formulation form, double *min_detJ) {
    if (!hex8_stiffness(X, D, form, o->Ke, min_detJ)) return false;
    double e0[6], fe[24], ue[24], eps[8][6], sig[8][6];
    for (int c = 0; c < 6; c++) {
        memset(e0, 0, sizeof e0);
        e0[c] = 1;
        hex8_initial_strain_load(X, D, form, e0, fe);
        for (int i = 0; i < 24; i++) o->G0[6 * i + c] = fe[i];
        memset(ue, 0, sizeof ue);
        hex8_gauss_strain_stress(X, D, form, ue, e0, eps, sig);
        for (int g = 0; g < 8; g++)
            for (int k = 0; k < 6; k++) o->S0[6 * (6 * g + k) + c] = sig[g][k];
    }
    for (int c = 0; c < 24; c++) {
        memset(ue, 0, sizeof ue);
        ue[c] = 1;
        hex8_gauss_strain_stress(X, D, form, ue, NULL, eps, sig);
        for (int g = 0; g < 8; g++)
            for (int k = 0; k < 6; k++) o->Su[24 * (6 * g + k) + c] = sig[g][k];
    }
    return true;
}

/* ---- hanging nodes, as solid.c resolves them --------------------------------------------------------------------- */

typedef struct HangTable {
    int n;
    int *hang_of; /* nnodes: row of the table, or -1 */
    int *rstart;  /* n + 1 */
    int *rnode;   /* resolved masters */
    double *rw;   /* their weights */
    int maxlen;
} HangTable;

static void hang_free(HangTable *h) {
    free(h->hang_of), free(h->rstart), free(h->rnode), free(h->rw);
    memset(h, 0, sizeof *h);
}

static bool hang_resolve(const HexModel *m, const int *row_of, int i, double w, int depth, int *node, double *wt, int *cnt) {
    if (depth > HANG_MAX_DEPTH) return false;
    for (int k = 0; k < m->hang_nmaster[i]; k++) {
        int mn = m->hang_master[4 * i + k];
        double mw = w * m->hang_weight[4 * i + k];
        if (row_of[mn] >= 0) {
            if (!hang_resolve(m, row_of, row_of[mn], mw, depth + 1, node, wt, cnt)) return false;
            continue;
        }
        int j = 0;
        while (j < *cnt && node[j] != mn) j++;
        if (j == *cnt) {
            if (*cnt >= HANG_MAX_RESOLVED) return false;
            node[j] = mn, wt[j] = 0, (*cnt)++;
        }
        wt[j] += mw;
    }
    return true;
}

static bool hang_build(const HexModel *m, int nn, HangTable *h, char *err, size_t errlen) {
    memset(h, 0, sizeof *h);
    if (m->nhang <= 0) return true;
    int *row_of = malloc((size_t)nn * sizeof(int));
    h->hang_of = malloc((size_t)nn * sizeof(int));
    h->rstart = calloc((size_t)m->nhang + 1, sizeof(int));
    h->rnode = malloc((size_t)m->nhang * HANG_MAX_RESOLVED * sizeof(int));
    h->rw = malloc((size_t)m->nhang * HANG_MAX_RESOLVED * sizeof(double));
    if (!row_of || !h->hang_of || !h->rstart || !h->rnode || !h->rw) {
        free(row_of), hang_free(h);
        snprintf(err, errlen, "out of memory for %d hanging nodes", m->nhang);
        return false;
    }
    for (int i = 0; i < nn; i++) row_of[i] = h->hang_of[i] = -1;
    for (int i = 0; i < m->nhang; i++) {
        int nd = m->hang_node[i];
        if (nd < 0 || nd >= nn || (m->hang_nmaster[i] != 2 && m->hang_nmaster[i] != 4)) {
            free(row_of), hang_free(h);
            snprintf(err, errlen, "hanging node %d is not a mid-edge or mid-face node of the mesh", nd);
            return false;
        }
        row_of[nd] = i;
    }
    h->n = m->nhang;
    for (int i = 0; i < m->nhang; i++) {
        int cnt = 0;
        int *node = h->rnode + h->rstart[i];
        double *wt = h->rw + h->rstart[i];
        if (!hang_resolve(m, row_of, i, 1.0, 0, node, wt, &cnt)) {
            free(row_of), hang_free(h);
            snprintf(err, errlen, "hanging node %d does not resolve to free masters (a cycle, or a chain deeper than %d)", m->hang_node[i],
                     HANG_MAX_DEPTH);
            return false;
        }
        h->rstart[i + 1] = h->rstart[i] + cnt;
        if (cnt > h->maxlen) h->maxlen = cnt;
        h->hang_of[m->hang_node[i]] = i;
    }
    free(row_of);
    return true;
}

static int hang_expand(const HangTable *h, const int *eq, int nd, int k, int *q, double *w) {
    int i = h->hang_of ? h->hang_of[nd] : -1;
    if (i < 0) {
        if (eq[3 * nd + k] < 0) return 0;
        q[0] = eq[3 * nd + k], w[0] = 1.0;
        return 1;
    }
    int c = 0;
    for (int r = h->rstart[i]; r < h->rstart[i + 1]; r++)
        if (eq[3 * h->rnode[r] + k] >= 0) q[c] = eq[3 * h->rnode[r] + k], w[c] = h->rw[r], c++;
    return c;
}

/* ---- the solver ---------------------------------------------------------------------------------------------------- */

struct LpbfSolve {
    /* the configuration the kept state belongs to */
    bool have;
    int nn, ne, nmat, nhang, solver;
    const double *xyz;
    Hex8Formulation form;
    int64_t max_factor_nnz;
    int *conn, *elem_mat, *hang_node, *hang_nmaster, *hang_master;
    double *elem_scale, *mat, *mat_D, *hang_weight;
    unsigned char *fixed;
    /* what was built for it */
    bool fallback; /* solid_solve takes this configuration */
    int neq;
    int *eq;
    unsigned char *used;
    HangTable hang;
    int *op_of;    /* ne: the element's operators */
    bool *touches; /* ne: the element uses a hanging node */
    int64_t *xp;   /* 24 ne + 1: per element and local component, the equations and weights it reaches */
    int *xq;
    double *xw;
    SnChol *F;
    /* element operators, kept across configurations */
    HexOps **ops;
    int nops, cap_ops;
    double tfactor; /* seconds of the factorisation in the last setup */
    /* the whole mesh and its node order (lpbf_solve_set_mesh), computed at the first setup */
    int mesh_nn, mesh_ne;
    const double *mesh_xyz;
    const int *mesh_conn;
    int *node_order, norder;
    bool order_failed;
    LpbfSolveStats st;
};

static void built_free(LpbfSolve *s) {
    free(s->eq), free(s->used), free(s->op_of), free(s->touches), free(s->xp), free(s->xq), free(s->xw);
    s->eq = s->op_of = s->xq = NULL, s->used = NULL, s->touches = NULL, s->xp = NULL, s->xw = NULL;
    hang_free(&s->hang);
    snchol_free(s->F);
    s->F = NULL, s->fallback = false, s->neq = 0;
}

static void config_free(LpbfSolve *s) {
    free(s->conn), free(s->elem_mat), free(s->hang_node), free(s->hang_nmaster), free(s->hang_master);
    free(s->elem_scale), free(s->mat), free(s->mat_D), free(s->hang_weight), free(s->fixed);
    s->conn = s->elem_mat = s->hang_node = s->hang_nmaster = s->hang_master = NULL;
    s->elem_scale = s->mat = s->mat_D = s->hang_weight = NULL, s->fixed = NULL;
    s->have = false;
}

LpbfSolve *lpbf_solve_new(void) { return calloc(1, sizeof(LpbfSolve)); }

void lpbf_solve_free(LpbfSolve *s) {
    if (!s) return;
    built_free(s);
    config_free(s);
    for (int i = 0; i < s->nops; i++) free(s->ops[i]);
    free(s->ops);
    free(s->node_order);
    free(s);
}

void lpbf_solve_set_mesh(LpbfSolve *s, int nnodes, int nelems, const double *xyz, const int *conn) {
    s->mesh_nn = nnodes, s->mesh_ne = nelems, s->mesh_xyz = xyz, s->mesh_conn = conn;
    free(s->node_order), s->node_order = NULL, s->norder = 0, s->order_failed = false;
}

/* the whole mesh's node order: its node graph (nodes sharing an element) and one nested dissection by planes */
static bool mesh_order(LpbfSolve *s) {
    if (s->node_order) return true;
    if (s->order_failed || !s->mesh_conn) return false;
    int nn = s->mesh_nn, ne = s->mesh_ne;
    int64_t *adjp = calloc((size_t)nn + 1, sizeof(int64_t));
    int *mark = malloc((size_t)(nn ? nn : 1) * sizeof(int)), *n2e = NULL, *adj = NULL;
    int64_t *n2ep = calloc((size_t)nn + 1, sizeof(int64_t));
    unsigned char *use = calloc((size_t)(nn ? nn : 1), 1);
    s->node_order = malloc((size_t)(nn ? nn : 1) * sizeof(int));
    bool ok = adjp && mark && n2ep && use && s->node_order;
    if (ok) { /* node to elements */
        for (int e = 0; e < ne; e++)
            for (int a = 0; a < 8; a++) n2ep[s->mesh_conn[8 * (size_t)e + (size_t)a] + 1]++, use[s->mesh_conn[8 * (size_t)e + (size_t)a]] = 1;
        for (int v = 0; v < nn; v++) n2ep[v + 1] += n2ep[v];
        n2e = malloc((size_t)(n2ep[nn] ? n2ep[nn] : 1) * sizeof(int));
        int64_t *fill = malloc((size_t)(nn ? nn : 1) * sizeof(int64_t));
        ok = n2e && fill;
        if (ok) {
            memcpy(fill, n2ep, (size_t)nn * sizeof(int64_t));
            for (int e = 0; e < ne; e++)
                for (int a = 0; a < 8; a++) n2e[fill[s->mesh_conn[8 * (size_t)e + (size_t)a]]++] = e;
        }
        free(fill);
    }
    for (int pass = 0; ok && pass < 2; pass++) { /* count, then fill: the other nodes of a node's elements */
        for (int v = 0; v < nn; v++) mark[v] = -1;
        for (int v = 0; v < nn; v++) {
            int64_t w = pass ? adjp[v] : 0;
            for (int64_t q = n2ep[v]; q < n2ep[v + 1]; q++)
                for (int a = 0; a < 8; a++) {
                    int o = s->mesh_conn[8 * (size_t)n2e[q] + (size_t)a];
                    if (o == v || mark[o] == v) continue;
                    mark[o] = v;
                    if (pass) adj[w] = o;
                    w++;
                }
            if (!pass) adjp[v + 1] = w;
        }
        if (!pass) {
            for (int v = 0; v < nn; v++) adjp[v + 1] += adjp[v];
            adj = malloc((size_t)(adjp[nn] ? adjp[nn] : 1) * sizeof(int));
            ok = adj != NULL;
        }
    }
    char err[256];
    ok = ok && snchol_nd_nodes(nn, s->mesh_xyz, adjp, adj, use, s->node_order, &s->norder, err, sizeof err);
    free(adjp), free(mark), free(n2e), free(adj), free(n2ep), free(use);
    if (!ok) {
        free(s->node_order), s->node_order = NULL, s->order_failed = true;
        return false;
    }
    return true;
}

void lpbf_solve_stats(const LpbfSolve *s, LpbfSolveStats *st) { *st = s->st; }

static bool same_ints(const int *a, const int *b, size_t n) { return (!a && !b) || (a && b && !memcmp(a, b, n * sizeof(int))); }
static bool same_doubles(const double *a, const double *b, size_t n) { return (!a && !b) || (a && b && !memcmp(a, b, n * sizeof(double))); }

static bool same_config(const LpbfSolve *s, const HexModel *m, const SolidLoads *L, const SolidOptions *opt) {
    if (!s->have || s->nn != m->nnodes || s->ne != m->nelems || s->xyz != m->xyz || s->form != m->formulation || s->nmat != m->nmat ||
        s->nhang != m->nhang || s->solver != (int)opt->solver || s->max_factor_nnz != opt->max_factor_nnz)
        return false;
    size_t ne = (size_t)m->nelems, nh = (size_t)(m->nhang > 0 ? m->nhang : 0);
    for (int i = 0; i < m->nmat; i++)
        if (s->mat[2 * i] != m->mat[i].E || s->mat[2 * i + 1] != m->mat[i].nu) return false;
    return same_ints(s->conn, m->conn, 8 * ne) && same_ints(s->elem_mat, m->elem_mat, ne) && same_doubles(s->elem_scale, m->elem_scale, ne) &&
           same_doubles(s->mat_D, m->mat_D, 36 * (size_t)m->nmat) && (!nh || (same_ints(s->hang_node, m->hang_node, nh) &&
           same_ints(s->hang_nmaster, m->hang_nmaster, nh) && same_ints(s->hang_master, m->hang_master, 4 * nh) &&
           same_doubles(s->hang_weight, m->hang_weight, 4 * nh))) &&
           !memcmp(s->fixed, L->fixed, 3 * (size_t)m->nnodes);
}

static void *dup(const void *p, size_t bytes) {
    if (!p) return NULL;
    void *q = malloc(bytes ? bytes : 1);
    if (q) memcpy(q, p, bytes);
    return q;
}

static bool config_keep(LpbfSolve *s, const HexModel *m, const SolidLoads *L, const SolidOptions *opt) {
    config_free(s);
    size_t ne = (size_t)m->nelems, nh = (size_t)(m->nhang > 0 ? m->nhang : 0);
    s->nn = m->nnodes, s->ne = m->nelems, s->xyz = m->xyz, s->form = m->formulation, s->nmat = m->nmat, s->nhang = m->nhang;
    s->solver = (int)opt->solver, s->max_factor_nnz = opt->max_factor_nnz;
    s->conn = dup(m->conn, 8 * ne * sizeof(int));
    s->elem_mat = dup(m->elem_mat, ne * sizeof(int));
    s->elem_scale = dup(m->elem_scale, ne * sizeof(double));
    s->mat_D = dup(m->mat_D, 36 * (size_t)m->nmat * sizeof(double));
    s->mat = malloc(2 * (size_t)(m->nmat ? m->nmat : 1) * sizeof(double));
    s->fixed = dup(L->fixed, 3 * (size_t)m->nnodes);
    if (nh) {
        s->hang_node = dup(m->hang_node, nh * sizeof(int)), s->hang_nmaster = dup(m->hang_nmaster, nh * sizeof(int));
        s->hang_master = dup(m->hang_master, 4 * nh * sizeof(int)), s->hang_weight = dup(m->hang_weight, 4 * nh * sizeof(double));
    }
    if (!s->conn || (m->elem_mat && !s->elem_mat) || (m->elem_scale && !s->elem_scale) || (m->mat_D && !s->mat_D) || !s->mat || !s->fixed ||
        (nh && (!s->hang_node || !s->hang_nmaster || !s->hang_master || !s->hang_weight))) {
        config_free(s);
        return false;
    }
    for (int i = 0; i < m->nmat; i++) s->mat[2 * i] = m->mat[i].E, s->mat[2 * i + 1] = m->mat[i].nu;
    s->have = true;
    return true;
}

static int cmp_int_asc(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

static void elem_X(const HexModel *m, int e, double X[8][3]) {
    for (int a = 0; a < 8; a++)
        for (int k = 0; k < 3; k++) X[a][k] = m->xyz[3 * (size_t)m->conn[8 * (size_t)e + (size_t)a] + (size_t)k];
}

/* the operators of element e (shape key and material matrix), built on first use; -1 when it cannot be cached */
static int ops_find(LpbfSolve *s, const HexModel *m, int e, const double D[6][6], int *last, char *err, size_t errlen) {
    double X[8][3];
    int64_t key[24];
    elem_X(m, e, X);
    if (!shape_key(X, key)) {
        snprintf(err, errlen, "element %d is degenerate (no extent)", e);
        return -1;
    }
    if (*last >= 0 && !memcmp(s->ops[*last]->key, key, sizeof key) && !memcmp(s->ops[*last]->D, D, 36 * sizeof(double))) return *last;
    for (int i = s->nops - 1; i >= 0; i--)
        if (!memcmp(s->ops[i]->key, key, sizeof key) && !memcmp(s->ops[i]->D, D, 36 * sizeof(double))) return *last = i;
    if (s->nops >= OPS_MAX) {
        snprintf(err, errlen, "more than %d distinct element shapes", OPS_MAX);
        return -2;
    }
    if (s->nops == s->cap_ops) {
        int cap = s->cap_ops ? 2 * s->cap_ops : 16;
        HexOps **n = realloc(s->ops, (size_t)cap * sizeof *n);
        if (!n) {
            snprintf(err, errlen, "out of memory for the element operators");
            return -1;
        }
        s->ops = n, s->cap_ops = cap;
    }
    HexOps *o = malloc(sizeof *o);
    if (!o) {
        snprintf(err, errlen, "out of memory for the element operators");
        return -1;
    }
    memcpy(o->key, key, sizeof key);
    memcpy(o->D, D, 36 * sizeof(double));
    double mdj = 0;
    if (!ops_build(o, X, D, m->formulation, &mdj)) {
        free(o);
        snprintf(err, errlen, "element %d is inverted or degenerate (Jacobian determinant %.3g)", e, mdj);
        return -1;
    }
    s->ops[s->nops] = o;
    return *last = s->nops++;
}

/* The stiffness of a model without hanging nodes, built by node instead of by element: the rows of a node's components
 * share their columns (the free components of every node it shares an element with), and each entry sums its elements'
 * contributions in increasing element order from zero, as csr_from_elements and csr_add_element would (the same matrix,
 * bit for bit), without a search per entry. */
static bool assemble_by_nodes(const LpbfSolve *s, const HexModel *m, CsrMatrix *K) {
    int nn = m->nnodes, ne = m->nelems, neq = s->neq;
    memset(K, 0, sizeof *K);
    K->n = neq;
    int64_t *np = calloc((size_t)nn + 1, sizeof(int64_t));
    int *inc = malloc(8 * (size_t)(ne ? ne : 1) * sizeof(int)), *mark = malloc((size_t)(neq ? neq : 1) * sizeof(int));
    double *acc = calloc((size_t)(neq ? neq : 1), sizeof(double));
    K->rowptr = calloc((size_t)neq + 1, sizeof(int64_t));
    int cap = 256, *cols = malloc((size_t)cap * sizeof(int));
    bool ok = np && inc && mark && acc && K->rowptr && cols;
    if (ok) {
        for (int e = 0; e < ne; e++)
            for (int a = 0; a < 8; a++) np[m->conn[8 * (size_t)e + (size_t)a] + 1]++;
        for (int v = 0; v < nn; v++) np[v + 1] += np[v];
        int64_t *fill = malloc((size_t)(nn ? nn : 1) * sizeof(int64_t));
        ok = fill != NULL;
        if (ok) {
            memcpy(fill, np, (size_t)nn * sizeof(int64_t));
            for (int e = 0; e < ne; e++) /* ascending element order in every node's list; the local corner in the low bits */
                for (int a = 0; a < 8; a++) inc[fill[m->conn[8 * (size_t)e + (size_t)a]]++] = 8 * e + a;
        }
        free(fill);
    }
    for (int q = 0; q < neq; q++) mark[q] = -1;
    for (int pass = 0; ok && pass < 2; pass++) {
        for (int v = 0; v < nn && ok; v++) {
            int first = -1;
            for (int k = 0; k < 3 && first < 0; k++) first = s->eq[3 * v + k];
            if (first < 0) continue;
            int nc = 0;
            for (int64_t t = np[v]; t < np[v + 1]; t++) {
                int e = inc[t] / 8;
                const int64_t *xp = s->xp + 24 * (size_t)e;
                for (int b = 0; b < 24; b++) {
                    if (xp[b + 1] == xp[b]) continue;
                    int c = s->xq[xp[b]];
                    if (mark[c] == v + nn * pass) continue;
                    mark[c] = v + nn * pass;
                    if (nc == cap) {
                        int *n2 = realloc(cols, 2 * (size_t)cap * sizeof(int));
                        if (!n2) {
                            ok = false;
                            break;
                        }
                        cols = n2, cap *= 2;
                    }
                    cols[nc++] = c;
                }
            }
            if (!ok) break;
            if (pass == 0) {
                for (int k = 0; k < 3; k++)
                    if (s->eq[3 * v + k] >= 0) K->rowptr[s->eq[3 * v + k] + 1] = nc;
                continue;
            }
            qsort(cols, (size_t)nc, sizeof(int), cmp_int_asc);
            for (int k = 0; k < 3; k++) {
                int row = s->eq[3 * v + k];
                if (row < 0) continue;
                for (int64_t t = np[v]; t < np[v + 1]; t++) {
                    int e = inc[t] / 8, a = inc[t] % 8;
                    const double *Ke = s->ops[s->op_of[e]]->Ke + 24 * (3 * a + k);
                    double sc = m->elem_scale ? m->elem_scale[e] : 1.0;
                    const int64_t *xp = s->xp + 24 * (size_t)e;
                    for (int b = 0; b < 24; b++)
                        if (xp[b + 1] > xp[b]) acc[s->xq[xp[b]]] += sc != 1.0 ? sc * Ke[b] : Ke[b];
                }
                int64_t w = K->rowptr[row];
                for (int t = 0; t < nc; t++) K->col[w + t] = cols[t], K->val[w + t] = acc[cols[t]], acc[cols[t]] = 0;
            }
        }
        if (ok && pass == 0) {
            for (int q = 0; q < neq; q++) K->rowptr[q + 1] += K->rowptr[q];
            K->nnz = K->rowptr[neq];
            K->col = malloc((size_t)(K->nnz ? K->nnz : 1) * sizeof(int));
            K->val = malloc((size_t)(K->nnz ? K->nnz : 1) * sizeof(double));
            ok = K->col && K->val;
        }
    }
    free(np), free(inc), free(mark), free(acc), free(cols);
    if (!ok) csr_free(K);
    return ok;
}

/* number, assemble, order, analyse and factorise the configuration just kept; false with a message on failure */
static bool setup(LpbfSolve *s, const HexModel *m, const SolidLoads *L, const SolidOptions *opt, char *err, size_t errlen) {
    built_free(s);
    int nn = m->nnodes, ne = m->nelems;
    bool ok = false;
    double (*D)[6][6] = malloc((size_t)(m->nmat ? m->nmat : 1) * sizeof *D);
    CsrMatrix K = {0};
    int *elem_dofs = NULL, *perm = NULL, *adj = NULL;
    int64_t *adjp = NULL;
    s->eq = malloc((size_t)(nn ? nn : 1) * 3 * sizeof(int));
    s->used = calloc((size_t)(nn ? nn : 1), 1);
    s->op_of = malloc((size_t)(ne ? ne : 1) * sizeof(int));
    s->touches = calloc((size_t)(ne ? ne : 1), sizeof(bool));
    if (!D || !s->eq || !s->used || !s->op_of || !s->touches) goto oom;
    for (int i = 0; i < m->nmat; i++) {
        if (m->mat_D && m->mat_D[36 * (size_t)i] != 0) {
            for (int a = 0; a < 36; a++) D[i][a / 6][a % 6] = m->mat_D[36 * (size_t)i + (size_t)a];
            continue;
        }
        if (!(m->mat[i].E > 0) || !(m->mat[i].nu > -1 && m->mat[i].nu < 0.5)) {
            snprintf(err, errlen, "material %d has invalid elastic constants (E = %g Pa, nu = %g)", i, m->mat[i].E, m->mat[i].nu);
            goto fail;
        }
        isotropic_D(m->mat[i].E, m->mat[i].nu, D[i]);
    }
    for (int e = 0; e < ne; e++)
        for (int a = 0; a < 8; a++) s->used[m->conn[8 * (size_t)e + (size_t)a]] = 1;
    if (m->nhang > 0) {
        if (!hang_build(m, nn, &s->hang, err, errlen)) goto fail;
        for (int nd = 0; nd < nn; nd++) {
            int r = s->hang.hang_of[nd];
            if (r < 0 || !s->used[nd]) continue;
            for (int k = 0; k < 3; k++) {
                if (!L->fixed[3 * (size_t)nd + (size_t)k]) continue;
                for (int q = s->hang.rstart[r]; q < s->hang.rstart[r + 1]; q++)
                    if (!L->fixed[3 * (size_t)s->hang.rnode[q] + (size_t)k]) {
                        snprintf(err, errlen, "node %d is held in component %d but hangs on node %d, which is free in it: hold a "
                                              "node that is not hanging", nd, k, s->hang.rnode[q]);
                        goto fail;
                    }
            }
        }
    }
    int neq = 0;
    for (int nd = 0; nd < nn; nd++)
        for (int k = 0; k < 3; k++)
            s->eq[3 * nd + k] = (s->used[nd] && !L->fixed[3 * (size_t)nd + (size_t)k] && !(s->hang.n && s->hang.hang_of[nd] >= 0)) ? neq++ : -1;
    s->neq = neq;
    if (opt->solver == SOLID_SOLVER_AUTO && (neq > AUTO_DIRECT_MAX || m->nhang > 0)) { /* solid_solve's iterative choice */
        s->fallback = true;
        free(D);
        return true;
    }
    /* element operators and the equations every element component reaches */
    int last = -1;
    for (int e = 0; e < ne; e++) {
        int mi = m->elem_mat ? m->elem_mat[e] : 0;
        int o = ops_find(s, m, e, (const double (*)[6])D[mi], &last, err, errlen);
        if (o == -2) { /* too many shapes for the cache: solid_solve integrates element by element */
            s->fallback = true;
            free(D);
            return true;
        }
        if (o < 0) goto fail;
        s->op_of[e] = o;
        for (int a = 0; a < 8 && s->hang.n; a++) s->touches[e] |= s->hang.hang_of[m->conn[8 * (size_t)e + (size_t)a]] >= 0;
    }
    s->xp = malloc((24 * (size_t)ne + 1) * sizeof(int64_t));
    size_t xcap = 24 * (size_t)ne * (size_t)(s->hang.maxlen > 1 ? s->hang.maxlen : 1);
    s->xq = malloc((xcap ? xcap : 1) * sizeof(int)), s->xw = malloc((xcap ? xcap : 1) * sizeof(double));
    if (!s->xp || !s->xq || !s->xw) goto oom;
    s->xp[0] = 0;
    for (int e = 0; e < ne; e++)
        for (int i = 0; i < 24; i++) {
            int64_t w = s->xp[24 * (size_t)e + (size_t)i];
            int q[HANG_MAX_RESOLVED];
            double wt[HANG_MAX_RESOLVED];
            int nq = hang_expand(&s->hang, s->eq, m->conn[8 * (size_t)e + (size_t)(i / 3)], i % 3, q, wt);
            for (int r = 0; r < nq; r++) s->xq[w + r] = q[r], s->xw[w + r] = wt[r];
            s->xp[24 * (size_t)e + (size_t)i + 1] = w + nq;
        }
    /* the pattern (solid.c's element rows) and the stiffness */
    if (!s->hang.n) {
        if (!assemble_by_nodes(s, m, &K)) goto oom;
        goto assembled;
    }
    int npe = 24 * (s->hang.maxlen > 1 ? s->hang.maxlen : 1);
    elem_dofs = malloc((size_t)(ne ? ne : 1) * (size_t)npe * sizeof(int));
    if (!elem_dofs) goto oom;
    for (int e = 0; e < ne; e++) {
        int *row = elem_dofs + (size_t)npe * (size_t)e, cnt = 0;
        for (int i = 0; i < 24; i++) {
            int64_t b = s->xp[24 * (size_t)e + (size_t)i], t = s->xp[24 * (size_t)e + (size_t)i + 1];
            if (npe == 24) row[i] = t > b ? s->xq[b] : -1;
            else
                for (int64_t r = b; r < t; r++) row[cnt++] = s->xq[r];
        }
        if (npe != 24)
            while (cnt < npe) row[cnt++] = -1;
    }
    if (!csr_from_elements(&K, neq, ne, npe, elem_dofs, err, errlen)) goto fail;
    free(elem_dofs), elem_dofs = NULL;
    for (int e = 0; e < ne; e++) {
        const double *Ke = s->ops[s->op_of[e]]->Ke;
        double Ks[576];
        double sc = m->elem_scale ? m->elem_scale[e] : 1.0;
        if (sc != 1.0) {
            for (int i = 0; i < 576; i++) Ks[i] = sc * Ke[i];
            Ke = Ks;
        }
        const int64_t *xp = s->xp + 24 * (size_t)e;
        if (!s->touches[e]) {
            int dofs[24];
            for (int i = 0; i < 24; i++) dofs[i] = xp[i + 1] > xp[i] ? s->xq[xp[i]] : -1;
            csr_add_element(&K, 24, dofs, Ke);
            continue;
        }
        for (int i = 0; i < 24; i++) /* K += T^T Ke T over the resolved masters, as solid.c */
            for (int64_t ii = xp[i]; ii < xp[i + 1]; ii++)
                for (int j = 0; j < 24; j++)
                    for (int64_t jj = xp[j]; jj < xp[j + 1]; jj++) {
                        int64_t at = csr_find(&K, s->xq[ii], s->xq[jj]);
                        if (at >= 0) K.val[at] += s->xw[ii] * s->xw[jj] * Ke[i * 24 + j];
                    }
    }
assembled:
    perm = malloc((size_t)(neq ? neq : 1) * sizeof(int));
    if (!perm) goto oom;
    bool ordered = false;
    if (neq > 0 && m->xyz == s->mesh_xyz && nn == s->mesh_nn && mesh_order(s)) { /* the whole mesh's order, restricted */
        int w = 0;
        for (int i = 0; i < s->norder; i++)
            for (int k = 0; k < 3; k++) {
                int q = s->eq[3 * s->node_order[i] + k];
                if (q >= 0 && w < neq) perm[w++] = q;
            }
        ordered = w == neq;
    }
    if (neq > 0 && !ordered) {
        /* solid.c's ordering: nested dissection over the node graph of the assembled matrix */
        adjp = calloc((size_t)nn + 1, sizeof(int64_t));
        int *eq_node = malloc((size_t)neq * sizeof(int)), *mark = malloc((size_t)(nn ? nn : 1) * sizeof(int));
        if (!adjp || !eq_node || !mark) {
            free(eq_node), free(mark);
            goto oom;
        }
        for (int nd = 0; nd < nn; nd++)
            for (int k = 0; k < 3; k++)
                if (s->eq[3 * nd + k] >= 0) eq_node[s->eq[3 * nd + k]] = nd;
        for (int i = 0; i < nn; i++) mark[i] = -1;
        for (int q = 0; q < neq; q++) {
            int nd = eq_node[q];
            if (q > 0 && eq_node[q - 1] == nd) continue;
            int64_t cnt = 0;
            for (int64_t k = K.rowptr[q]; k < K.rowptr[q + 1]; k++) {
                int o = eq_node[K.col[k]];
                if (o != nd && mark[o] != nd) mark[o] = nd, cnt++;
            }
            adjp[nd + 1] = cnt;
        }
        for (int i = 0; i < nn; i++) adjp[i + 1] += adjp[i];
        adj = malloc((size_t)(adjp[nn] ? adjp[nn] : 1) * sizeof(int));
        if (!adj) {
            free(eq_node), free(mark);
            goto oom;
        }
        for (int i = 0; i < nn; i++) mark[i] = -1;
        for (int q = 0; q < neq; q++) {
            int nd = eq_node[q];
            if (q > 0 && eq_node[q - 1] == nd) continue;
            int64_t w = adjp[nd];
            for (int64_t k = K.rowptr[q]; k < K.rowptr[q + 1]; k++) {
                int o = eq_node[K.col[k]];
                if (o != nd && mark[o] != nd) mark[o] = nd, adj[w++] = o;
            }
        }
        free(eq_node), free(mark);
        if (!nested_dissection_order(nn, m->xyz, adjp, adj, s->eq, neq, perm, err, errlen)) goto fail;
        free(adjp), free(adj), adjp = NULL, adj = NULL;
    }
    if (neq > 0) {
        s->F = snchol_analyse(&K, perm, err, errlen);
        if (!s->F) goto fail;
        if (snchol_nnz(s->F) > opt->max_factor_nnz) {
            if (opt->solver == SOLID_SOLVER_DIRECT) {
                snprintf(err, errlen, "direct solver needs %lld factor entries (limit %lld); use the iterative solver",
                         (long long)snchol_nnz(s->F), (long long)opt->max_factor_nnz);
                goto fail;
            }
            snchol_free(s->F), s->F = NULL;
            /* solid_solve takes the step under its own guard: since 2026-11-04 the doubles snchol stores in its plane-cut
             * order (snchol_stored, solid.h), not this factor's entries in this order (snchol_nnz). Stored doubles are
             * never fewer than entries in one order, so it goes iterative too unless its order fills less. */
            s->fallback = true;
            ok = true;
            goto done;
        }
        double t0 = now_s();
        int bad = -1;
        bool fok = snchol_factor(s->F, &K, opt->pool, &bad, err, errlen);
        s->tfactor = now_s() - t0;
        s->st.factor_s += s->tfactor;
        if (!fok) {
            if (bad >= 0)
                for (int nd = 0; nd < nn; nd++)
                    for (int k = 0; k < 3; k++)
                        if (s->eq[3 * nd + k] == bad) {
                            size_t l = strlen(err);
                            snprintf(err + l, errlen - l, " [node %d, component %c, at %.4g %.4g %.4g m]", nd, "xyz"[k], m->xyz[3 * nd],
                                     m->xyz[3 * nd + 1], m->xyz[3 * nd + 2]);
                        }
            goto fail;
        }
        s->st.neq = neq, s->st.factor_nnz = snchol_nnz(s->F), s->st.factor_flops = snchol_flops(s->F);
        s->st.largest_front = snchol_largest_front(s->F);
    }
    ok = true;
    goto done;
oom:
    snprintf(err, errlen, "out of memory in the build's solver (%d nodes, %d elements)", nn, ne);
fail:
    built_free(s);
done:
    free(D), free(elem_dofs), free(perm), free(adj), free(adjp);
    csr_free(&K);
    return ok;
}

/* the Gauss-point stresses of a range of elements, and their internal forces sc (Ke ue - G0 eps0), each element alone */
typedef struct {
    const LpbfSolve *s;
    const HexModel *m;
    const SolidLoads *L;
    const double *u;
    double *gp, *fe;
} RecoverCtx;

static void recover_range(void *vctx, int begin, int end, int tid) {
    (void)tid;
    const RecoverCtx *c = vctx;
    for (int e = begin; e < end; e++) {
        const HexOps *o = c->s->ops[c->s->op_of[e]];
        double ue[24], sc = c->m->elem_scale ? c->m->elem_scale[e] : 1.0;
        const int *cn = c->m->conn + 8 * (size_t)e;
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++) ue[3 * a + k] = c->u[3 * (size_t)cn[a] + (size_t)k];
        const double *e0 = c->L->eps0 ? c->L->eps0 + 6 * (size_t)e : NULL;
        if (e0 && !e0[0] && !e0[1] && !e0[2] && !e0[3] && !e0[4] && !e0[5]) e0 = NULL;
        double *sig = c->gp + 48 * (size_t)e;
        for (int r = 0; r < 48; r++) {
            double v = 0;
            for (int q = 0; q < 24; q++) v += o->Su[24 * r + q] * ue[q];
            if (e0)
                for (int q = 0; q < 6; q++) v += o->S0[6 * r + q] * e0[q];
            sig[r] = sc * v;
        }
        for (int i = 0; i < 24; i++) {
            double v = 0;
            for (int j = 0; j < 24; j++) v += o->Ke[24 * i + j] * ue[j];
            if (e0)
                for (int q = 0; q < 6; q++) v -= o->G0[6 * i + q] * e0[q];
            c->fe[24 * (size_t)e + (size_t)i] = sc * v;
        }
    }
}

bool lpbf_solve_step(LpbfSolve *s, const HexModel *m, const SolidLoads *L, const SolidOptions *optp, SolidResult *res, bool recover,
                     char *err, size_t errlen) {
    memset(res, 0, sizeof *res);
    SolidOptions opt = optp ? *optp : (SolidOptions){0};
    if (opt.pcg_tol <= 0) opt.pcg_tol = 1e-10;
    if (opt.pcg_max_iter <= 0) opt.pcg_max_iter = 20000;
    if (opt.max_factor_nnz <= 0) opt.max_factor_nnz = 60000000;
    s->st.solves++;
    bool takes = m->elem_type == SOLID_ELEM_HEX8 && !L->fixed_value && L->gravity[0] == 0 && L->gravity[1] == 0 && L->gravity[2] == 0 &&
                 !opt.u_guess && m->nelems > 0 && (opt.solver == SOLID_SOLVER_DIRECT || (opt.solver == SOLID_SOLVER_AUTO && m->nhang == 0));
    if (takes && !same_config(s, m, L, &opt)) {
        double t0 = now_s();
        s->tfactor = 0;
        bool ok = config_keep(s, m, L, &opt) && setup(s, m, L, &opt, err, errlen);
        s->st.setup_s += now_s() - t0 - s->tfactor;
        if (!ok) {
            if (!err[0]) snprintf(err, errlen, "out of memory in the build's solver");
            config_free(s);
            built_free(s);
            return false;
        }
        if (!s->fallback) s->st.factorisations++;
    } else if (takes && !s->fallback) {
        s->st.reuses++;
    }
    if (!takes || s->fallback) {
        s->st.fallbacks++;
        return solid_solve(m, L, optp, res, err, errlen);
    }
    double t0 = now_s();
    int nn = m->nnodes, ne = m->nelems, neq = s->neq;
    double *f = calloc((size_t)(neq ? neq : 1), sizeof(double)), *x = malloc((size_t)(neq ? neq : 1) * sizeof(double));
    double *fext = recover ? calloc(3 * (size_t)(nn ? nn : 1), sizeof(double)) : NULL;
    res->u = calloc(3 * (size_t)(nn ? nn : 1), sizeof(double));
    if (!f || !x || (recover && !fext) || !res->u) {
        free(f), free(x), free(fext);
        solid_result_free(res);
        snprintf(err, errlen, "out of memory in the build's solver (%d nodes, %d elements)", nn, ne);
        return false;
    }
    for (int e = 0; e < ne && L->eps0; e++) {
        const double *e0 = L->eps0 + 6 * (size_t)e;
        if (!e0[0] && !e0[1] && !e0[2] && !e0[3] && !e0[4] && !e0[5]) continue;
        const HexOps *o = s->ops[s->op_of[e]];
        double sc = m->elem_scale ? m->elem_scale[e] : 1.0;
        const int64_t *xp = s->xp + 24 * (size_t)e;
        for (int i = 0; i < 24; i++) {
            double fl = 0;
            for (int c = 0; c < 6; c++) fl += o->G0[6 * i + c] * e0[c];
            fl *= sc;
            for (int64_t r = xp[i]; r < xp[i + 1]; r++) f[s->xq[r]] += s->xw[r] * fl;
        }
    }
    if (L->nodal_force)
        for (int nd = 0; nd < nn; nd++)
            for (int k = 0; k < 3; k++) {
                double v = L->nodal_force[3 * (size_t)nd + (size_t)k];
                if (v == 0) continue;
                if (fext) fext[3 * (size_t)nd + (size_t)k] += v;
                int q[HANG_MAX_RESOLVED];
                double w[HANG_MAX_RESOLVED];
                int nq = hang_expand(&s->hang, s->eq, nd, k, q, w);
                for (int i = 0; i < nq; i++) f[q[i]] += w[i] * v;
            }
    if (neq > 0 && !snchol_solve(s->F, f, x)) {
        free(f), free(x), free(fext);
        solid_result_free(res);
        snprintf(err, errlen, "out of memory in the triangular solves");
        return false;
    }
    for (int nd = 0; nd < nn; nd++)
        for (int k = 0; k < 3; k++) {
            int q = s->eq[3 * nd + k];
            if (q >= 0) res->u[3 * nd + k] = x[q];
        }
    for (int i = 0; i < s->hang.n; i++) { /* resolved masters are never hanging */
        int nd = m->hang_node[i];
        for (int k = 0; k < 3; k++) {
            double v = 0;
            for (int r = s->hang.rstart[i]; r < s->hang.rstart[i + 1]; r++) v += s->hang.rw[r] * res->u[3 * s->hang.rnode[r] + k];
            res->u[3 * nd + k] = v;
        }
    }
    res->neq = neq;
    snprintf(res->stats.method, sizeof res->stats.method, "supernodal Cholesky (nested dissection)");
    res->stats.converged = true;
    res->stats.factor_nnz = s->F ? snchol_nnz(s->F) : 0;
    res->stats.factor_mb = s->F ? (double)snchol_stored(s->F) * 8.0 / 1048576.0 : 0;
    double t1 = now_s();
    s->st.solve_s += t1 - t0;
    free(x);
    if (!recover) {
        free(f);
        return true;
    }
    /* the Gauss-point stresses and solid_solve's equilibrium check: internal minus applied force at the free components,
     * over applied loads, reactions and the assembled right-hand side */
    res->gp_stress = malloc((size_t)ne * 48 * sizeof(double));
    double *fint = calloc(3 * (size_t)(nn ? nn : 1), sizeof(double));
    if (!res->gp_stress || !fint) {
        free(f), free(fext), free(fint);
        solid_result_free(res);
        snprintf(err, errlen, "out of memory recovering the stresses");
        return false;
    }
    double *fe = malloc(24 * (size_t)ne * sizeof(double));
    if (!fe) {
        free(f), free(fext), free(fint);
        solid_result_free(res);
        snprintf(err, errlen, "out of memory recovering the stresses");
        return false;
    }
    RecoverCtx rc = {s, m, L, res->u, res->gp_stress, fe};
    if (opt.pool && ne > 256) pool_for(opt.pool, ne, 64, recover_range, &rc);
    else recover_range(&rc, 0, ne, 0);
    for (int e = 0; e < ne; e++) /* the internal forces added in element order, as one loop would */
        for (int i = 0; i < 24; i++) fint[3 * (size_t)m->conn[8 * (size_t)e + (size_t)(i / 3)] + (size_t)(i % 3)] += fe[24 * (size_t)e + (size_t)i];
    free(fe);
    for (int i = 0; i < s->hang.n; i++) {
        int nd = m->hang_node[i];
        for (int k = 0; k < 3; k++) {
            for (int r = s->hang.rstart[i]; r < s->hang.rstart[i + 1]; r++) {
                fint[3 * (size_t)s->hang.rnode[r] + (size_t)k] += s->hang.rw[r] * fint[3 * (size_t)nd + (size_t)k];
                fext[3 * (size_t)s->hang.rnode[r] + (size_t)k] += s->hang.rw[r] * fext[3 * (size_t)nd + (size_t)k];
            }
            fint[3 * (size_t)nd + (size_t)k] = fext[3 * (size_t)nd + (size_t)k] = 0;
        }
    }
    double rfree = 0, aload = 0, rsum2 = 0, fnorm = 0;
    for (int nd = 0; nd < nn; nd++)
        for (int k = 0; k < 3; k++) {
            double r = fint[3 * nd + k] - fext[3 * nd + k];
            aload += fext[3 * nd + k] * fext[3 * nd + k];
            if (s->used[nd] && L->fixed[3 * (size_t)nd + (size_t)k]) rsum2 += r * r;
            else if (s->used[nd]) rfree += r * r;
        }
    for (int q = 0; q < neq; q++) fnorm += f[q] * f[q];
    double denom = sqrt(aload) + sqrt(rsum2) + sqrt(fnorm);
    res->equilibrium_error = denom > 0 ? sqrt(rfree) / denom : sqrt(rfree);
    free(f), free(fext), free(fint);
    s->st.recover_s += now_s() - t1;
    return true;
}
