/* cmap.c - linear constraint map (cmap.h): construction, expansion, reduction, pattern and element assembly */
#include "cmap.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- affine values along a constrained direction: c0 + sum gw[i] x[g[i]] (g: shared unknowns) ------------------- */

typedef struct {
    double c0;
    int ng;
    int g[3];
    double gw[3];
} Aff;

static void aff_axpy(Aff *y, double a, const Aff *x) { /* y += a x */
    y->c0 += a * x->c0;
    for (int i = 0; i < x->ng; i++) {
        int k = 0;
        while (k < y->ng && y->g[k] != x->g[i]) k++;
        if (k == y->ng) {
            if (y->ng == 3) continue; /* a node carries at most three directions, so at most three shared unknowns */
            y->g[k] = x->g[i], y->gw[k] = 0, y->ng++;
        }
        y->gw[k] += a * x->gw[i];
    }
}

static double dot3(const double *a, const double *b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

static void cross3(const double *a, const double *b, double *c) {
    c[0] = a[1] * b[2] - a[2] * b[1];
    c[1] = a[2] * b[0] - a[0] * b[2];
    c[2] = a[0] * b[1] - a[1] * b[0];
}

static bool unit3(double *v) {
    double n = sqrt(dot3(v, v));
    if (!(n > 0) || !isfinite(n)) return false;
    v[0] /= n, v[1] /= n, v[2] /= n;
    return true;
}

/* ---- the term pool: rows appended as they are made, compacted at the end ---------------------------------------- */

typedef struct {
    int *q;
    double *w;
    int64_t n, cap;
    int64_t *off; /* per component: start in the pool, -1 not made yet */
    int *cnt;
} Pool;

static bool pool_add(Pool *p, int q, double w) {
    if (p->n == p->cap) {
        int64_t nc = p->cap ? 2 * p->cap : 1024;
        int *nq = realloc(p->q, (size_t)nc * sizeof(int));
        if (nq) p->q = nq;
        double *nw = realloc(p->w, (size_t)nc * sizeof(double));
        if (nw) p->w = nw;
        if (!nq || !nw) return false;
        p->cap = nc;
    }
    p->q[p->n] = q, p->w[p->n] = w, p->n++;
    return true;
}

/* adds a * (row idx) to the merge buffer (q, w, *n); false when it would exceed CMAP_MAX_TERMS */
static bool merge_row(const Pool *p, int64_t idx, double a, int *q, double *w, int *n) {
    for (int64_t t = p->off[idx]; t < p->off[idx] + p->cnt[idx]; t++) {
        int k = 0;
        while (k < *n && q[k] != p->q[t]) k++;
        if (k == *n) {
            if (*n == CMAP_MAX_TERMS) return false;
            q[k] = p->q[t], w[k] = 0, (*n)++;
        }
        w[k] += a * p->w[t];
    }
    return true;
}

typedef struct {
    Cmap *c;
    const CmapSet *set;
    Pool pool;
    int *tie_of;           /* node -> tie index, -1 */
    unsigned char *state;  /* 0 not tied or done, 1 tied and pending, 2 being resolved */
    int *order;            /* tied nodes in the order they were resolved */
    int norder;
    char *err;
    size_t errlen;
} Build;

static bool resolve(Build *b, int n, int depth) {
    if (b->state[n] == 0) return true;
    if (b->state[n] == 2 || depth > CMAP_MAX_DEPTH) {
        snprintf(b->err, b->errlen, "node %d is tied in a cycle or in a chain deeper than %d ties", n, CMAP_MAX_DEPTH);
        return false;
    }
    b->state[n] = 2;
    const CmapTie *t = &b->set->tie[b->tie_of[n]];
    for (int j = 0; j < t->nmaster; j++)
        if (!resolve(b, t->master[j], depth + 1)) return false;
    Cmap *c = b->c;
    int nc = c->ncomp;
    bool ident = true;
    for (int i = 0; i < 9; i++) ident &= t->R[i] == 0;
    for (int k = 0; k < nc; k++) {
        int q[CMAP_MAX_TERMS], cnt = 0;
        double w[CMAP_MAX_TERMS], g = 0;
        for (int j = 0; j < t->nmaster; j++)
            for (int l = 0; l < nc; l++) {
                double r = nc == 1 || ident ? (k == l) : t->R[3 * k + l];
                if (r == 0) continue;
                double a = t->w[j] * r;
                int64_t idx = (int64_t)nc * t->master[j] + l;
                if (!merge_row(&b->pool, idx, a, q, w, &cnt)) {
                    snprintf(b->err, b->errlen, "the tie of node %d expands to more than %d terms", n, CMAP_MAX_TERMS);
                    return false;
                }
                g += a * c->g[idx];
            }
        int64_t idx = (int64_t)nc * n + k;
        b->pool.off[idx] = b->pool.n;
        b->pool.cnt[idx] = 0;
        for (int i = 0; i < cnt; i++) {
            if (fabs(w[i]) <= 1e-15) continue; /* exact cancellations of a rotation or an interpolation on a face edge */
            if (!pool_add(&b->pool, q[i], w[i])) {
                snprintf(b->err, b->errlen, "out of memory for the constraint map");
                return false;
            }
            b->pool.cnt[idx]++;
        }
        c->g[idx] = g;
    }
    b->state[n] = 0;
    b->order[b->norder++] = n;
    return true;
}

/* does direction dir of node n, with value v, hold for the resolved rows? (a tied node's own conditions) */
static bool tied_direction_holds(const Build *b, int n, const double *dir, const Aff *v) {
    const Cmap *c = b->c;
    int q[CMAP_MAX_TERMS * 3], cnt = 0;
    double w[CMAP_MAX_TERMS * 3], g = 0, scale = fabs(v->c0);
    for (int k = 0; k < c->ncomp; k++) {
        double a = c->ncomp == 1 ? 1 : dir[k];
        if (a == 0) continue;
        int64_t idx = (int64_t)c->ncomp * n + k;
        for (int64_t t = b->pool.off[idx]; t < b->pool.off[idx] + b->pool.cnt[idx]; t++) {
            int i = 0;
            while (i < cnt && q[i] != b->pool.q[t]) i++;
            if (i == cnt) q[i] = b->pool.q[t], w[i] = 0, cnt++;
            w[i] += a * b->pool.w[t];
        }
        g += a * c->g[idx];
        scale = fmax(scale, fabs(c->g[idx]));
    }
    if (fabs(g - v->c0) > 1e-12 + 1e-9 * scale) return false;
    for (int i = 0; i < cnt; i++) {
        double want = 0;
        for (int s = 0; s < v->ng; s++)
            if (v->g[s] == q[i]) want = v->gw[s];
        if (fabs(w[i] - want) > 1e-9) return false;
    }
    for (int s = 0; s < v->ng; s++) { /* a shared unknown the tie does not reach */
        bool found = fabs(v->gw[s]) <= 1e-9;
        for (int i = 0; i < cnt && !found; i++) found = q[i] == v->g[s];
        if (!found) return false;
    }
    return true;
}

void cmap_free(Cmap *c) {
    free(c->rstart), free(c->rq), free(c->rw), free(c->g), free(c->eq_node), free(c->plain_eq), free(c->node_plain);
    free(c->couple_eq), free(c->couple_force), free(c->tie_order);
    memset(c, 0, sizeof *c);
}

bool cmap_is_plain(const Cmap *c) { return c->ntied == 0 && c->nframed == 0; }

bool cmap_build(Cmap *c, int nn, int nc, const unsigned char *used, const unsigned char *fixed, const double *fixed_value, const CmapSet *set,
                char *err, size_t errlen) {
    memset(c, 0, sizeof *c);
    static const CmapSet none = {0};
    if (!set) set = &none;
    c->nnodes = nn, c->ncomp = nc;
    if (nc != 1 && nc != 3) {
        snprintf(err, errlen, "a constraint map needs 1 or 3 components per node, not %d", nc);
        return false;
    }
    if (nc == 1 && (set->nslide > 0 || set->ncouple > 0)) {
        snprintf(err, errlen, "sliding and coupled conditions act on displacements, not on a scalar field");
        return false;
    }
    int64_t ncv = (int64_t)nc * nn;
    Build b = {.c = c, .set = set, .err = err, .errlen = errlen};
    int *sl_start = NULL, *sl_list = NULL, *cp_start = NULL, *cp_list = NULL;
    bool ok = false;
    c->g = calloc((size_t)(ncv ? ncv : 1), sizeof(double));
    c->node_plain = malloc((size_t)(nn ? nn : 1));
    b.pool.off = malloc((size_t)(ncv ? ncv : 1) * sizeof(int64_t));
    b.pool.cnt = calloc((size_t)(ncv ? ncv : 1), sizeof(int));
    b.tie_of = malloc((size_t)(nn ? nn : 1) * sizeof(int));
    b.state = calloc((size_t)(nn ? nn : 1), 1);
    b.order = malloc((size_t)(set->ntie > 0 ? set->ntie : 1) * sizeof(int));
    sl_start = calloc((size_t)nn + 1, sizeof(int));
    cp_start = calloc((size_t)nn + 1, sizeof(int));
    if (!c->g || !c->node_plain || !b.pool.off || !b.pool.cnt || !b.tie_of || !b.state || !b.order || !sl_start || !cp_start) goto oom;
    for (int i = 0; i < nn; i++) b.tie_of[i] = -1;
    for (int64_t i = 0; i < ncv; i++) b.pool.off[i] = -1;

    /* validate the conditions and index them by node */
    for (int s = 0; s < set->nslide; s++) {
        const CmapSlide *sl = &set->slide[s];
        double n[3] = {sl->n[0], sl->n[1], sl->n[2]};
        if (sl->node < 0 || sl->node >= nn || !unit3(n)) {
            snprintf(err, errlen, "sliding condition %d: node %d out of range or a zero normal", s, sl->node);
            goto fail;
        }
        sl_start[sl->node + 1]++;
    }
    for (int k = 0; k < set->ncouple; k++) {
        const CmapCouple *cp = &set->couple[k];
        double d[3] = {cp->d[0], cp->d[1], cp->d[2]};
        if (cp->nnodes < 1 || !cp->nodes || !unit3(d) || !isfinite(cp->force)) {
            snprintf(err, errlen, "coupling %d needs nodes, a non-zero direction and a finite force", k);
            goto fail;
        }
        for (int i = 0; i < cp->nnodes; i++) {
            if (cp->nodes[i] < 0 || cp->nodes[i] >= nn) {
                snprintf(err, errlen, "coupling %d refers to node %d outside 0..%d", k, cp->nodes[i], nn - 1);
                goto fail;
            }
            cp_start[cp->nodes[i] + 1]++;
        }
    }
    for (int t = 0; t < set->ntie; t++) {
        const CmapTie *tie = &set->tie[t];
        if (tie->node < 0 || tie->node >= nn || tie->nmaster < 1 || tie->nmaster > CMAP_TIE_MAX) {
            snprintf(err, errlen, "tie %d: node %d out of range or %d masters (1 to %d)", t, tie->node, tie->nmaster, CMAP_TIE_MAX);
            goto fail;
        }
        if (b.tie_of[tie->node] >= 0) {
            snprintf(err, errlen, "node %d is tied twice", tie->node);
            goto fail;
        }
        for (int j = 0; j < tie->nmaster; j++)
            if (tie->master[j] < 0 || tie->master[j] >= nn || tie->master[j] == tie->node || !isfinite(tie->w[j])) {
                snprintf(err, errlen, "tie of node %d: master %d is out of range, the node itself, or has a non-finite weight", tie->node,
                         tie->master[j]);
                goto fail;
            }
        for (int i = 0; i < 9; i++)
            if (!isfinite(tie->R[i])) {
                snprintf(err, errlen, "tie of node %d has a non-finite rotation", tie->node);
                goto fail;
            }
        b.tie_of[tie->node] = t;
        b.state[tie->node] = 1; /* resolved even when no element uses it: a force placed on it still reaches its masters */
    }
    for (int i = 0; i < nn; i++) sl_start[i + 1] += sl_start[i], cp_start[i + 1] += cp_start[i];
    sl_list = malloc((size_t)(sl_start[nn] ? sl_start[nn] : 1) * sizeof(int));
    cp_list = malloc((size_t)(cp_start[nn] ? cp_start[nn] : 1) * sizeof(int));
    if (!sl_list || !cp_list) goto oom;
    {
        int *fs = malloc((size_t)(nn ? nn : 1) * sizeof(int)), *fc = malloc((size_t)(nn ? nn : 1) * sizeof(int));
        if (!fs || !fc) {
            free(fs), free(fc);
            goto oom;
        }
        memcpy(fs, sl_start, (size_t)nn * sizeof(int));
        memcpy(fc, cp_start, (size_t)nn * sizeof(int));
        for (int s = 0; s < set->nslide; s++) sl_list[fs[set->slide[s].node]++] = s;
        for (int k = 0; k < set->ncouple; k++)
            for (int i = 0; i < set->couple[k].nnodes; i++) {
                int nd = set->couple[k].nodes[i];
                bool dup = false; /* a node listed twice in one group counts once */
                for (int j = cp_start[nd]; j < fc[nd] && !dup; j++) dup = cp_list[j] == k;
                if (!dup) cp_list[fc[nd]++] = k;
            }
        for (int nd = 0; nd < nn; nd++) cp_start[nd + 1] = cp_start[nd + 1]; /* (counts kept; duplicates leave -1 slots) */
        for (int nd = 0; nd < nn; nd++)
            for (int j = fc[nd]; j < cp_start[nd + 1]; j++) cp_list[j] = -1;
        free(fs), free(fc);
    }

    /* unknowns of the nodes that are not tied, node by node; shared unknowns are numbered -(1 + k) until the end */
    c->ncouple = set->ncouple;
    c->couple_eq = malloc((size_t)(set->ncouple > 0 ? set->ncouple : 1) * sizeof(int));
    c->couple_force = malloc((size_t)(set->ncouple > 0 ? set->ncouple : 1) * sizeof(double));
    if (!c->couple_eq || !c->couple_force) goto oom;
    int neq = 0;
    for (int nd = 0; nd < nn; nd++) {
        c->node_plain[nd] = 1;
        bool tied = b.tie_of[nd] >= 0;
        bool framed = nc == 3 && !tied && (sl_start[nd + 1] > sl_start[nd] || cp_start[nd + 1] > cp_start[nd]);
        if (tied) {
            c->node_plain[nd] = 0, c->ntied++;
            continue; /* made by its tie below */
        }
        if ((used && !used[nd]) || !framed) {
            for (int k = 0; k < nc; k++) {
                int64_t idx = (int64_t)nc * nd + k;
                bool fx = fixed && fixed[idx];
                c->g[idx] = fx && fixed_value ? fixed_value[idx] : 0;
                b.pool.off[idx] = b.pool.n, b.pool.cnt[idx] = 0;
                if (fx || (used && !used[nd])) continue;
                if (!pool_add(&b.pool, neq++, 1.0)) goto oom;
                b.pool.cnt[idx] = 1;
            }
            continue;
        }
        /* a rotated frame: prescribed components, then sliding normals, then coupled directions, orthonormalised */
        c->node_plain[nd] = 0, c->nframed++;
        double Q[3][3];
        Aff V[3];
        int m = 0;
        int ndir = 0;
        double dirs[3 + 64][3];
        Aff vals[3 + 64];
        for (int k = 0; k < 3; k++)
            if (fixed && fixed[3 * (size_t)nd + k]) {
                double e[3] = {k == 0, k == 1, k == 2};
                memcpy(dirs[ndir], e, sizeof e);
                vals[ndir] = (Aff){fixed_value ? fixed_value[3 * (size_t)nd + k] : 0, 0, {0}, {0}};
                ndir++;
            }
        for (int j = sl_start[nd]; j < sl_start[nd + 1] && ndir < 3 + 64; j++) {
            double n[3];
            memcpy(n, set->slide[sl_list[j]].n, sizeof n);
            unit3(n);
            memcpy(dirs[ndir], n, sizeof n);
            vals[ndir++] = (Aff){0, 0, {0}, {0}};
        }
        for (int j = cp_start[nd]; j < cp_start[nd + 1] && ndir < 3 + 64; j++) {
            int k = cp_list[j];
            if (k < 0) continue;
            double d[3];
            memcpy(d, set->couple[k].d, sizeof d);
            unit3(d);
            memcpy(dirs[ndir], d, sizeof d);
            vals[ndir++] = (Aff){0, 1, {-(1 + k)}, {1.0}};
        }
        for (int i = 0; i < ndir; i++) {
            double cp[3] = {dirs[i][0], dirs[i][1], dirs[i][2]};
            Aff vp = vals[i];
            double scale = fabs(vp.c0);
            for (int j = 0; j < m; j++) {
                double a = dot3(dirs[i], Q[j]);
                for (int k = 0; k < 3; k++) cp[k] -= a * Q[j][k];
                aff_axpy(&vp, -a, &V[j]);
                scale = fmax(scale, fabs(a * V[j].c0));
            }
            double nrm = sqrt(dot3(cp, cp));
            if (nrm < 1e-6 || m == 3) { /* repeats earlier directions: it must agree with them */
                bool agrees = fabs(vp.c0) <= 1e-12 + 1e-9 * scale;
                for (int s = 0; s < vp.ng; s++) agrees &= fabs(vp.gw[s]) <= 1e-9;
                if (!agrees) {
                    snprintf(err, errlen, "node %d is %s along a direction that another condition already holds differently: remove one "
                                          "of the conditions where they meet",
                             nd, vals[i].ng ? "coupled" : "held");
                    goto fail;
                }
                continue;
            }
            for (int k = 0; k < 3; k++) Q[m][k] = cp[k] / nrm;
            V[m] = (Aff){0, 0, {0}, {0}};
            aff_axpy(&V[m], 1.0 / nrm, &vp);
            m++;
        }
        double T[3][3];
        int nt = 3 - m;
        if (m == 1) {
            int a = 0;
            for (int k = 1; k < 3; k++)
                if (fabs(Q[0][k]) < fabs(Q[0][a])) a = k;
            double e[3] = {a == 0, a == 1, a == 2}, t1[3];
            double s = dot3(e, Q[0]);
            for (int k = 0; k < 3; k++) t1[k] = e[k] - s * Q[0][k];
            unit3(t1);
            memcpy(T[0], t1, sizeof t1);
            cross3(Q[0], T[0], T[1]);
        } else if (m == 2) {
            cross3(Q[0], Q[1], T[0]);
            unit3(T[0]);
        }
        int first = neq;
        neq += nt;
        for (int k = 0; k < 3; k++) {
            int64_t idx = 3 * (int64_t)nd + k;
            b.pool.off[idx] = b.pool.n, b.pool.cnt[idx] = 0;
            double g = 0;
            int q[6];
            double w[6];
            int cnt = 0;
            for (int i = 0; i < m; i++) {
                g += Q[i][k] * V[i].c0;
                for (int s = 0; s < V[i].ng; s++) {
                    double a = Q[i][k] * V[i].gw[s];
                    int j = 0;
                    while (j < cnt && q[j] != V[i].g[s]) j++;
                    if (j == cnt) q[j] = V[i].g[s], w[j] = 0, cnt++;
                    w[j] += a;
                }
            }
            for (int j = 0; j < nt; j++) q[cnt] = first + j, w[cnt] = T[j][k], cnt++;
            c->g[idx] = g;
            for (int j = 0; j < cnt; j++) {
                if (fabs(w[j]) <= 1e-15) continue;
                if (!pool_add(&b.pool, q[j], w[j])) goto oom;
                b.pool.cnt[idx]++;
            }
        }
    }
    c->neq_nodal = neq;
    for (int k = 0; k < set->ncouple; k++) c->couple_eq[k] = neq + k, c->couple_force[k] = set->couple[k].force;
    neq += set->ncouple;
    c->neq = neq;
    for (int64_t t = 0; t < b.pool.n; t++)
        if (b.pool.q[t] < 0) b.pool.q[t] = c->couple_eq[-b.pool.q[t] - 1];

    /* ties, masters first */
    for (int nd = 0; nd < nn; nd++)
        if (b.state[nd] == 1 && !resolve(&b, nd, 0)) goto fail;
    for (int nd = 0; nd < nn; nd++) /* a tied node outside every element */
        for (int k = 0; k < nc && b.tie_of[nd] >= 0 && b.pool.off[(int64_t)nc * nd + k] < 0; k++) {
            int64_t idx = (int64_t)nc * nd + k;
            b.pool.off[idx] = b.pool.n, b.pool.cnt[idx] = 0;
            c->g[idx] = fixed && fixed[idx] && fixed_value ? fixed_value[idx] : 0;
        }

    /* a tied node's own conditions must follow from its tie */
    for (int nd = 0; nd < nn; nd++) {
        if (b.tie_of[nd] < 0 || (used && !used[nd])) continue;
        for (int k = 0; k < nc; k++) {
            if (!fixed || !fixed[(int64_t)nc * nd + k]) continue;
            double e[3] = {k == 0, k == 1, k == 2};
            Aff v = {fixed_value ? fixed_value[(int64_t)nc * nd + k] : 0, 0, {0}, {0}};
            if (!tied_direction_holds(&b, nd, e, &v)) {
                snprintf(err, errlen, "node %d is held in component %d but is tied to nodes that are free in it: hold the nodes it is tied to instead",
                         nd, k);
                goto fail;
            }
        }
        for (int j = sl_start[nd]; j < sl_start[nd + 1]; j++) {
            double n[3];
            memcpy(n, set->slide[sl_list[j]].n, sizeof n);
            unit3(n);
            Aff v = {0, 0, {0}, {0}};
            if (!tied_direction_holds(&b, nd, n, &v)) {
                snprintf(err, errlen, "node %d slides on a support but is tied to nodes that do not: a tied surface may not also carry the support",
                         nd);
                goto fail;
            }
        }
        for (int j = cp_start[nd]; j < cp_start[nd + 1]; j++) {
            int k = cp_list[j];
            if (k < 0) continue;
            double d[3];
            memcpy(d, set->couple[k].d, sizeof d);
            unit3(d);
            Aff v = {0, 1, {c->couple_eq[k]}, {1.0}};
            if (!tied_direction_holds(&b, nd, d, &v)) {
                snprintf(err, errlen, "node %d is coupled (condition %d) but is tied to nodes that are not coupled the same way", nd, k);
                goto fail;
            }
        }
    }

    /* compact the rows into component order */
    c->rstart = malloc((size_t)(ncv + 1) * sizeof(int64_t));
    if (!c->rstart) goto oom;
    c->rstart[0] = 0;
    for (int64_t i = 0; i < ncv; i++) c->rstart[i + 1] = c->rstart[i] + (b.pool.off[i] >= 0 ? b.pool.cnt[i] : 0);
    c->rq = malloc((size_t)(c->rstart[ncv] ? c->rstart[ncv] : 1) * sizeof(int));
    c->rw = malloc((size_t)(c->rstart[ncv] ? c->rstart[ncv] : 1) * sizeof(double));
    c->eq_node = malloc((size_t)(neq ? neq : 1) * sizeof(int));
    c->plain_eq = malloc((size_t)(ncv ? ncv : 1) * sizeof(int));
    if (!c->rq || !c->rw || !c->eq_node || !c->plain_eq) goto oom;
    for (int q = 0; q < neq; q++) c->eq_node[q] = -1;
    for (int64_t i = 0; i < ncv; i++) {
        int cnt = b.pool.off[i] >= 0 ? b.pool.cnt[i] : 0;
        if (cnt) {
            memcpy(c->rq + c->rstart[i], b.pool.q + b.pool.off[i], (size_t)cnt * sizeof(int));
            memcpy(c->rw + c->rstart[i], b.pool.w + b.pool.off[i], (size_t)cnt * sizeof(double));
        }
        if (cnt > c->maxterms) c->maxterms = cnt;
        int nd = (int)(i / nc);
        c->plain_eq[i] = -1;
        if (c->node_plain[nd] && cnt == 1) c->plain_eq[i] = c->rq[c->rstart[i]];
        if (b.tie_of[nd] < 0)
            for (int t = 0; t < cnt; t++)
                if (c->rq[c->rstart[i] + t] < c->neq_nodal) c->eq_node[c->rq[c->rstart[i] + t]] = nd;
    }
    c->tie_order = b.order, c->ntie_order = b.norder;
    b.order = NULL;
    ok = true;
    goto done;
oom:
    snprintf(err, errlen, "out of memory for the constraint map (%d nodes)", nn);
fail:
    cmap_free(c);
done:
    free(b.pool.q), free(b.pool.w), free(b.pool.off), free(b.pool.cnt), free(b.tie_of), free(b.state), free(b.order);
    free(sl_start), free(sl_list), free(cp_start), free(cp_list);
    return ok;
}

void cmap_expand(const Cmap *c, const double *x, double *u) {
    int64_t ncv = (int64_t)c->ncomp * c->nnodes;
    for (int64_t i = 0; i < ncv; i++) {
        double v = c->g[i];
        for (int64_t t = c->rstart[i]; t < c->rstart[i + 1]; t++) v += c->rw[t] * x[c->rq[t]];
        u[i] = v;
    }
}

void cmap_reduce(const Cmap *c, const double *f, double *fr) {
    int64_t ncv = (int64_t)c->ncomp * c->nnodes;
    for (int64_t i = 0; i < ncv; i++) {
        if (f[i] == 0) continue;
        for (int64_t t = c->rstart[i]; t < c->rstart[i + 1]; t++) fr[c->rq[t]] += c->rw[t] * f[i];
    }
}

bool cmap_elem_general(const Cmap *c, int npe, const int *nodes) {
    for (int a = 0; a < npe; a++)
        if (!c->node_plain[nodes[a]]) return true;
    return false;
}

int cmap_elem_keys(const Cmap *c, int npe, const int *nodes, int *keys, int cap) {
    /* an element writes to the per-node arrays of its own nodes (loads, residuals) and to the rows of every unknown its
     * terms reach: the node that unknown belongs to, or nnodes + k for shared unknown k */
    int n = 0;
    for (int a = 0; a < npe; a++) {
        bool dup = false;
        for (int j = 0; j < n && !dup; j++) dup = keys[j] == nodes[a];
        if (!dup && n < cap) keys[n++] = nodes[a];
    }
    for (int a = 0; a < npe; a++)
        for (int k = 0; k < c->ncomp; k++) {
            int64_t i = (int64_t)c->ncomp * nodes[a] + k;
            for (int64_t t = c->rstart[i]; t < c->rstart[i + 1]; t++) {
                int q = c->rq[t], key = q < c->neq_nodal ? c->eq_node[q] : c->nnodes + (q - c->neq_nodal);
                bool dup = false;
                for (int j = 0; j < n && !dup; j++) dup = keys[j] == key;
                if (!dup && n < cap) keys[n++] = key;
            }
        }
    return n;
}

static int cmp_int(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    return x < y ? -1 : (x > y);
}

bool cmap_pattern(const Cmap *c, CsrMatrix *A, int nelem, int npe, const int *conn, char *err, size_t errlen) {
    memset(A, 0, sizeof *A);
    int n = c->neq, nc = c->ncomp;
    int64_t *ls = malloc(((size_t)nelem + 1) * sizeof(int64_t));
    int *buf = malloc((size_t)(npe * nc * (c->maxterms > 1 ? c->maxterms : 1)) * sizeof(int));
    int *le = NULL, *inc = NULL, *mark = NULL;
    int64_t *ip = NULL, *fill = NULL;
    if (!ls || !buf) goto oom;
    /* element unknown lists, each sorted and unique */
    ls[0] = 0;
    int64_t cap = (int64_t)nelem * npe * nc + 16;
    le = malloc((size_t)cap * sizeof(int));
    if (!le) goto oom;
    for (int e = 0; e < nelem; e++) {
        const int *nodes = conn + (size_t)npe * e;
        int cnt = 0;
        for (int a = 0; a < npe; a++)
            for (int k = 0; k < nc; k++) {
                int64_t i = (int64_t)nc * nodes[a] + k;
                for (int64_t t = c->rstart[i]; t < c->rstart[i + 1]; t++) buf[cnt++] = c->rq[t];
            }
        qsort(buf, (size_t)cnt, sizeof(int), cmp_int);
        int u = 0;
        for (int i = 0; i < cnt; i++)
            if (!u || buf[i] != buf[u - 1]) buf[u++] = buf[i];
        if (ls[e] + u > cap) {
            int64_t ncap = 2 * cap + u;
            int *nl = realloc(le, (size_t)ncap * sizeof(int));
            if (!nl) goto oom;
            le = nl, cap = ncap;
        }
        memcpy(le + ls[e], buf, (size_t)u * sizeof(int));
        ls[e + 1] = ls[e] + u;
    }
    /* unknown -> element incidence, then rows by marking */
    ip = calloc((size_t)n + 1, sizeof(int64_t));
    if (!ip) goto oom;
    for (int64_t t = 0; t < ls[nelem]; t++) ip[le[t] + 1]++;
    for (int i = 0; i < n; i++) ip[i + 1] += ip[i];
    inc = malloc((size_t)(ip[n] ? ip[n] : 1) * sizeof(int));
    fill = malloc((size_t)(n ? n : 1) * sizeof(int64_t));
    mark = malloc((size_t)(n ? n : 1) * sizeof(int));
    if (!inc || !fill || !mark) goto oom;
    memcpy(fill, ip, (size_t)n * sizeof(int64_t));
    for (int e = 0; e < nelem; e++)
        for (int64_t t = ls[e]; t < ls[e + 1]; t++) inc[fill[le[t]]++] = e;
    A->n = n;
    A->rowptr = calloc((size_t)n + 1, sizeof(int64_t));
    if (!A->rowptr) goto oom;
    for (int i = 0; i < n; i++) mark[i] = -1;
    for (int i = 0; i < n; i++) {
        int64_t cnt = 0;
        for (int64_t k = ip[i]; k < ip[i + 1]; k++) {
            int e = inc[k];
            for (int64_t t = ls[e]; t < ls[e + 1]; t++)
                if (mark[le[t]] != i) mark[le[t]] = i, cnt++;
        }
        A->rowptr[i + 1] = A->rowptr[i] + cnt;
    }
    A->nnz = A->rowptr[n];
    A->col = malloc((size_t)(A->nnz ? A->nnz : 1) * sizeof(int));
    A->val = calloc((size_t)(A->nnz ? A->nnz : 1), sizeof(double));
    if (!A->col || !A->val) goto oom;
    for (int i = 0; i < n; i++) mark[i] = -1;
    for (int i = 0; i < n; i++) {
        int64_t w = A->rowptr[i];
        for (int64_t k = ip[i]; k < ip[i + 1]; k++) {
            int e = inc[k];
            for (int64_t t = ls[e]; t < ls[e + 1]; t++)
                if (mark[le[t]] != i) mark[le[t]] = i, A->col[w++] = le[t];
        }
        qsort(A->col + A->rowptr[i], (size_t)(A->rowptr[i + 1] - A->rowptr[i]), sizeof(int), cmp_int);
    }
    free(ls), free(buf), free(le), free(inc), free(mark), free(ip), free(fill);
    return true;
oom:
    snprintf(err, errlen, "out of memory building the constrained matrix pattern (%d unknowns)", n);
    free(ls), free(buf), free(le), free(inc), free(mark), free(ip), free(fill);
    csr_free(A);
    return false;
}

void cmap_assemble(const Cmap *c, CsrMatrix *K, double *f, int npe, const int *nodes, const double *Ke, const double *fe) {
    int nc = c->ncomp, nd = nc * npe;
    const int *q[30];
    const double *w[30];
    int nq[30];
    double rhs[30];
    for (int i = 0; i < nd; i++) nq[i] = cmap_row(c, nodes[i / nc], i % nc, &q[i], &w[i]);
    for (int i = 0; i < nd; i++) {
        double s = fe ? fe[i] : 0;
        for (int j = 0; j < nd; j++) {
            double gj = c->g[(int64_t)nc * nodes[j / nc] + j % nc];
            if (gj != 0) s -= Ke[i * nd + j] * gj;
        }
        rhs[i] = s;
    }
    for (int i = 0; i < nd; i++)
        for (int ii = 0; ii < nq[i]; ii++) {
            int qi = q[i][ii];
            double wi = w[i][ii];
            if (f) f[qi] += wi * rhs[i];
            for (int j = 0; j < nd; j++) {
                double kij = wi * Ke[i * nd + j];
                if (kij == 0) continue;
                for (int jj = 0; jj < nq[j]; jj++) {
                    int64_t at = csr_find(K, qi, q[j][jj]);
                    if (at >= 0) K->val[at] += kij * w[j][jj];
                }
            }
        }
}

/* ---- rigid-body motions against the constraints ------------------------------------------------------------------ */

/* the six rigid motions at a point: column i of M is the displacement of unit motion i (translations, then rotations
 * e_i x d with d = (x - cen) / L) */
static void rigid_at(const double *x, const double cen[3], double L, double M[3][6]) {
    double d[3] = {(x[0] - cen[0]) / L, (x[1] - cen[1]) / L, (x[2] - cen[2]) / L};
    for (int r = 0; r < 3; r++)
        for (int i = 0; i < 3; i++) M[r][i] = r == i;
    double e[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    for (int i = 0; i < 3; i++) {
        double v[3];
        cross3(e[i], d, v);
        for (int r = 0; r < 3; r++) M[r][3 + i] = v[r];
    }
}

static void gram_add_row(double G[36], const double row[6], double scale) {
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++) G[i * 6 + j] += scale * row[i] * row[j];
}

void cmap_rigid_gram(const CmapSet *set, const unsigned char *fixed, const double *xyz, int nnodes, const int *region_of_node, int region,
                     const double cen[3], double L, double G[36]) {
    (void)fixed;
    if (!set) return;
    double M[3][6];
    for (int s = 0; s < set->nslide; s++) {
        int nd = set->slide[s].node;
        if (nd < 0 || nd >= nnodes || region_of_node[nd] != region) continue;
        double n[3];
        memcpy(n, set->slide[s].n, sizeof n);
        if (!unit3(n)) continue;
        rigid_at(xyz + 3 * (size_t)nd, cen, L, M);
        double row[6];
        for (int i = 0; i < 6; i++) row[i] = n[0] * M[0][i] + n[1] * M[1][i] + n[2] * M[2][i];
        gram_add_row(G, row, 1.0);
    }
    for (int k = 0; k < set->ncouple; k++) { /* a coupled group admits motions that move all its nodes equally along d */
        const CmapCouple *cp = &set->couple[k];
        double d[3];
        memcpy(d, cp->d, sizeof d);
        if (!unit3(d)) continue;
        double mean[6] = {0}, cnt = 0;
        for (int pass = 0; pass < 2; pass++)
            for (int i = 0; i < cp->nnodes; i++) {
                int nd = cp->nodes[i];
                if (nd < 0 || nd >= nnodes || region_of_node[nd] != region) continue;
                rigid_at(xyz + 3 * (size_t)nd, cen, L, M);
                double row[6];
                for (int j = 0; j < 6; j++) row[j] = d[0] * M[0][j] + d[1] * M[1][j] + d[2] * M[2][j];
                if (!pass) {
                    for (int j = 0; j < 6; j++) mean[j] += row[j];
                    cnt++;
                } else {
                    for (int j = 0; j < 6; j++) row[j] -= mean[j] / cnt;
                    gram_add_row(G, row, 1.0);
                }
            }
    }
    for (int t = 0; t < set->ntie; t++) {
        const CmapTie *tie = &set->tie[t];
        int nd = tie->node;
        if (nd < 0 || nd >= nnodes || region_of_node[nd] != region) continue;
        bool ident = true;
        for (int i = 0; i < 9; i++) ident &= tie->R[i] == 0;
        double V[3][6];
        rigid_at(xyz + 3 * (size_t)nd, cen, L, V);
        if (tie->has_image) { /* V = M(x_s) - R M(image): zero for the motions the periodicity admits */
            rigid_at(tie->image, cen, L, M);
            for (int r = 0; r < 3; r++)
                for (int i = 0; i < 6; i++) {
                    double v = 0;
                    for (int l = 0; l < 3; l++) v += (ident ? (r == l) : tie->R[3 * r + l]) * M[l][i];
                    V[r][i] -= v;
                }
            for (int r = 0; r < 3; r++) gram_add_row(G, V[r], 1.0);
            continue;
        }
        for (int j = 0; j < tie->nmaster; j++) {
            int mn = tie->master[j];
            if (mn < 0 || mn >= nnodes) continue;
            rigid_at(xyz + 3 * (size_t)mn, cen, L, M);
            for (int r = 0; r < 3; r++)
                for (int i = 0; i < 6; i++) {
                    double v = 0;
                    for (int l = 0; l < 3; l++) v += (ident ? (r == l) : tie->R[3 * r + l]) * M[l][i];
                    V[r][i] -= tie->w[j] * v;
                }
        }
        for (int r = 0; r < 3; r++) gram_add_row(G, V[r], 1.0);
    }
}

/* ---- helpers shared by the solvers ------------------------------------------------------------------------------ */

int *cmap_node_eqs(const Cmap *c) {
    int nc = c->ncomp;
    int *ne = malloc((size_t)(c->nnodes ? c->nnodes : 1) * (size_t)nc * sizeof(int));
    if (!ne) return NULL;
    for (int64_t i = 0; i < (int64_t)nc * c->nnodes; i++) ne[i] = -1;
    for (int q = 0; q < c->neq_nodal; q++) {
        int nd = c->eq_node[q];
        if (nd < 0) continue;
        for (int k = 0; k < nc; k++)
            if (ne[(int64_t)nc * nd + k] < 0 || ne[(int64_t)nc * nd + k] == q) {
                ne[(int64_t)nc * nd + k] = q;
                break;
            }
    }
    return ne;
}

void cmap_blocks(const Cmap *c, int *block_of) {
    int nb = 0, last = -2;
    for (int q = 0; q < c->neq; q++) {
        int nd = q < c->neq_nodal ? c->eq_node[q] : -1;
        if (nd < 0 || nd != last) nb++;
        block_of[q] = nb - 1;
        last = nd;
    }
}

void cmap_reactions(const Cmap *c, const CmapSet *set, const unsigned char *fixed, double *r, unsigned char *reported, double *rr) {
    int nc = c->ncomp, nn = c->nnodes;
    int64_t ncv = (int64_t)nc * nn;
    for (int64_t i = 0; i < ncv; i++) reported[i] = (fixed && fixed[i]) || !c->node_plain[i / nc];
    if (set && set->ntie > 0) {
        int *tie_of = malloc((size_t)(nn ? nn : 1) * sizeof(int));
        if (tie_of) {
            for (int i = 0; i < nn; i++) tie_of[i] = -1;
            for (int t = 0; t < set->ntie; t++) tie_of[set->tie[t].node] = t;
            for (int o = c->ntie_order - 1; o >= 0; o--) { /* slaves before the masters they are tied to */
                int s = c->tie_order[o];
                const CmapTie *t = &set->tie[tie_of[s]];
                if (!t->internal) {
                    for (int j = 0; j < t->nmaster; j++)
                        for (int k = 0; k < nc; k++) reported[(int64_t)nc * t->master[j] + k] = 1;
                    continue;
                }
                bool ident = true;
                for (int i = 0; i < 9; i++) ident &= t->R[i] == 0;
                for (int j = 0; j < t->nmaster; j++)
                    for (int l = 0; l < nc; l++) {
                        double v = 0; /* the master's share: w R^T r_s */
                        for (int k = 0; k < nc; k++) v += (nc == 1 || ident ? (k == l) : t->R[3 * k + l]) * r[(int64_t)nc * s + k];
                        r[(int64_t)nc * t->master[j] + l] += t->w[j] * v;
                    }
                for (int k = 0; k < nc; k++) r[(int64_t)nc * s + k] = 0, reported[(int64_t)nc * s + k] = (fixed && fixed[(int64_t)nc * s + k]);
            }
            free(tie_of);
        }
    }
    if (rr) {
        memset(rr, 0, (size_t)(c->neq ? c->neq : 1) * sizeof(double));
        cmap_reduce(c, r, rr);
    }
}

double *cmap_rigid_modes(const Cmap *c, const double *xyz) {
    int neq = c->neq, nn = c->nnodes;
    double *B = calloc((size_t)(neq ? neq : 1) * 6, sizeof(double)), *wsum = calloc((size_t)(neq ? neq : 1), sizeof(double));
    if (!B || !wsum || c->ncomp != 3) {
        free(B), free(wsum);
        return NULL;
    }
    double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
    for (int v = 0; v < nn; v++) {
        if (c->rstart[3 * (int64_t)v + 3] == c->rstart[3 * (int64_t)v]) continue; /* no term on any component */
        for (int k = 0; k < 3; k++) lo[k] = fmin(lo[k], xyz[3 * (size_t)v + k]), hi[k] = fmax(hi[k], xyz[3 * (size_t)v + k]);
    }
    double cen[3], L = 0;
    for (int k = 0; k < 3; k++) cen[k] = isfinite(lo[k]) ? 0.5 * (lo[k] + hi[k]) : 0, L = fmax(L, isfinite(lo[k]) ? hi[k] - lo[k] : 0);
    if (!(L > 0)) L = 1;
    for (int v = 0; v < nn; v++) {
        double M[3][6];
        rigid_at(xyz + 3 * (size_t)v, cen, L, M);
        for (int k = 0; k < 3; k++) {
            int64_t i = 3 * (int64_t)v + k;
            for (int64_t t = c->rstart[i]; t < c->rstart[i + 1]; t++) {
                int q = c->rq[t];
                double w = c->rw[t];
                for (int j = 0; j < 6; j++) B[(size_t)j * (size_t)neq + (size_t)q] += w * M[k][j];
                wsum[q] += w * w;
            }
        }
    }
    for (int q = 0; q < neq; q++)
        if (wsum[q] > 0)
            for (int j = 0; j < 6; j++) B[(size_t)j * (size_t)neq + (size_t)q] /= wsum[q];
    free(wsum);
    return B;
}
