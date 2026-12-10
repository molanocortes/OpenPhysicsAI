/* cyclic.c - ties of cyclic periodicity between two cut surfaces (cyclic.h) */
#include "cyclic.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void cyclic_rotation(const double a[3], double t, double R[9]) {
    double c = cos(t), s = sin(t), C = 1 - c;
    double r[9] = {c + a[0] * a[0] * C,        a[0] * a[1] * C - a[2] * s, a[0] * a[2] * C + a[1] * s,
                   a[1] * a[0] * C + a[2] * s, c + a[1] * a[1] * C,        a[1] * a[2] * C - a[0] * s,
                   a[2] * a[0] * C - a[1] * s, a[2] * a[1] * C + a[0] * s, c + a[2] * a[2] * C};
    memcpy(R, r, sizeof r);
}

static double dot3(const double *a, const double *b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

double cyclic_angle(const double o[3], const double a[3], const double pa[3], const double pb[3]) {
    double va[3], vb[3];
    for (int k = 0; k < 3; k++) va[k] = pa[k] - o[k], vb[k] = pb[k] - o[k];
    double sa = dot3(va, a), sb = dot3(vb, a);
    for (int k = 0; k < 3; k++) va[k] -= sa * a[k], vb[k] -= sb * a[k];
    double c[3] = {va[1] * vb[2] - va[2] * vb[1], va[2] * vb[0] - va[0] * vb[2], va[0] * vb[1] - va[1] * vb[0]};
    return atan2(dot3(c, a), dot3(va, vb));
}

/* shape functions of a face at local coordinates (s, t): a bilinear quadrilateral on [0, 1]^2 with its nodes in
 * cyclic order, or a quadratic triangle in barycentric coordinates (l1 = s, l2 = t, l0 = 1 - s - t); derivatives along
 * s and t */
static void face_shape(int npf, double s, double t, double *N, double *Ns, double *Nt) {
    if (npf == 4) {
        N[0] = (1 - s) * (1 - t), N[1] = s * (1 - t), N[2] = s * t, N[3] = (1 - s) * t;
        Ns[0] = -(1 - t), Ns[1] = 1 - t, Ns[2] = t, Ns[3] = -t;
        Nt[0] = -(1 - s), Nt[1] = -s, Nt[2] = s, Nt[3] = 1 - s;
        return;
    }
    double l0 = 1 - s - t, l1 = s, l2 = t;
    N[0] = l0 * (2 * l0 - 1), N[1] = l1 * (2 * l1 - 1), N[2] = l2 * (2 * l2 - 1);
    N[3] = 4 * l0 * l1, N[4] = 4 * l1 * l2, N[5] = 4 * l2 * l0;
    Ns[0] = -(4 * l0 - 1), Ns[1] = 4 * l1 - 1, Ns[2] = 0, Ns[3] = 4 * (l0 - l1), Ns[4] = 4 * l2, Ns[5] = -4 * l2;
    Nt[0] = -(4 * l0 - 1), Nt[1] = 0, Nt[2] = 4 * l2 - 1, Nt[3] = -4 * l1, Nt[4] = 4 * l1, Nt[5] = 4 * (l0 - l2);
}

static void clamp_local(int npf, double *s, double *t) {
    if (npf == 4) {
        *s = fmin(1, fmax(0, *s)), *t = fmin(1, fmax(0, *t));
        return;
    }
    if (*s < 0) *s = 0;
    if (*t < 0) *t = 0;
    double sum = *s + *t;
    if (sum > 1) *s /= sum, *t /= sum;
}

/* nearest point of a face to y: local coordinates and the distance */
static double face_project(const double *xyz, const int *fn, int npf, const double y[3], double *ss, double *tt) {
    double s = npf == 4 ? 0.5 : 1.0 / 3, t = s, N[6], Ns[6], Nt[6];
    for (int it = 0; it < 12; it++) {
        face_shape(npf, s, t, N, Ns, Nt);
        double x[3] = {0, 0, 0}, xs[3] = {0, 0, 0}, xt[3] = {0, 0, 0};
        for (int j = 0; j < npf; j++)
            for (int k = 0; k < 3; k++) {
                double p = xyz[3 * (size_t)fn[j] + k];
                x[k] += N[j] * p, xs[k] += Ns[j] * p, xt[k] += Nt[j] * p;
            }
        double r[3] = {y[0] - x[0], y[1] - x[1], y[2] - x[2]};
        double a11 = dot3(xs, xs), a12 = dot3(xs, xt), a22 = dot3(xt, xt), b1 = dot3(xs, r), b2 = dot3(xt, r);
        double det = a11 * a22 - a12 * a12;
        if (!(fabs(det) > 1e-300)) break;
        double ds = (a22 * b1 - a12 * b2) / det, dt = (a11 * b2 - a12 * b1) / det;
        double s0 = s, t0 = t;
        s += ds, t += dt;
        clamp_local(npf, &s, &t);
        if (fabs(s - s0) + fabs(t - t0) < 1e-14) break;
    }
    face_shape(npf, s, t, N, Ns, Nt);
    double x[3] = {0, 0, 0};
    for (int j = 0; j < npf; j++)
        for (int k = 0; k < 3; k++) x[k] += N[j] * xyz[3 * (size_t)fn[j] + k];
    *ss = s, *tt = t;
    return sqrt((y[0] - x[0]) * (y[0] - x[0]) + (y[1] - x[1]) * (y[1] - x[1]) + (y[2] - x[2]) * (y[2] - x[2]));
}

/* a uniform grid of cells holding the faces whose bounding boxes overlap them */
typedef struct {
    double lo[3], cell;
    int n[3];
    int *start, *list;
} Grid;

static int64_t cell_of(const Grid *g, int i, int j, int k) { return ((int64_t)k * g->n[1] + j) * g->n[0] + i; }

static bool grid_build(Grid *g, const double *xyz, const CyclicFaces *A) {
    memset(g, 0, sizeof *g);
    double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY}, ext = 0;
    for (int f = 0; f < A->nfaces; f++) {
        double fl[3] = {INFINITY, INFINITY, INFINITY}, fh[3] = {-INFINITY, -INFINITY, -INFINITY};
        for (int j = 0; j < A->npf; j++)
            for (int k = 0; k < 3; k++) {
                double v = xyz[3 * (size_t)A->nodes[(size_t)A->npf * f + j] + k];
                fl[k] = fmin(fl[k], v), fh[k] = fmax(fh[k], v);
            }
        for (int k = 0; k < 3; k++) lo[k] = fmin(lo[k], fl[k]), hi[k] = fmax(hi[k], fh[k]), ext = fmax(ext, fh[k] - fl[k]);
    }
    if (!(ext > 0)) ext = 1e-6;
    g->cell = ext;
    int64_t total = 1;
    for (int k = 0; k < 3; k++) {
        g->lo[k] = lo[k] - ext;
        g->n[k] = (int)((hi[k] - lo[k]) / ext) + 3;
        total *= g->n[k];
    }
    if (total > (int64_t)16 << 20) { /* very elongated or very fine: coarser cells */
        double f = cbrt((double)total / (double)(16 << 20)) * 1.01;
        g->cell = ext * f;
        total = 1;
        for (int k = 0; k < 3; k++) {
            g->n[k] = (int)((hi[k] - lo[k]) / g->cell) + 3;
            total *= g->n[k];
        }
    }
    g->start = calloc((size_t)total + 1, sizeof(int));
    if (!g->start) return false;
    for (int pass = 0; pass < 2; pass++) {
        for (int f = 0; f < A->nfaces; f++) {
            int c0[3], c1[3];
            for (int k = 0; k < 3; k++) {
                double fl = INFINITY, fh = -INFINITY;
                for (int j = 0; j < A->npf; j++) {
                    double v = xyz[3 * (size_t)A->nodes[(size_t)A->npf * f + j] + k];
                    fl = fmin(fl, v), fh = fmax(fh, v);
                }
                c0[k] = (int)floor((fl - g->lo[k]) / g->cell), c1[k] = (int)floor((fh - g->lo[k]) / g->cell);
                c0[k] = c0[k] < 0 ? 0 : (c0[k] >= g->n[k] ? g->n[k] - 1 : c0[k]);
                c1[k] = c1[k] < 0 ? 0 : (c1[k] >= g->n[k] ? g->n[k] - 1 : c1[k]);
            }
            for (int k = c0[2]; k <= c1[2]; k++)
                for (int j = c0[1]; j <= c1[1]; j++)
                    for (int i = c0[0]; i <= c1[0]; i++) {
                        int64_t c = cell_of(g, i, j, k);
                        if (!pass) g->start[c + 1]++;
                        else g->list[g->start[c]++] = f;
                    }
        }
        if (!pass) {
            for (int64_t c = 0; c < total; c++) g->start[c + 1] += g->start[c];
            g->list = malloc((size_t)(g->start[total] ? g->start[total] : 1) * sizeof(int));
            if (!g->list) return false;
        } else {
            for (int64_t c = total; c > 0; c--) g->start[c] = g->start[c - 1];
            g->start[0] = 0;
        }
    }
    return true;
}

static void grid_free(Grid *g) { free(g->start), free(g->list), memset(g, 0, sizeof *g); }

bool cyclic_ties(const double *xyz, const CyclicFaces *A, const int *b_nodes, int nb, const double o[3], const double ax[3], double angle,
                 bool displacement, double max_gap, CmapTie *ties, int *ntie, int *axis_nodes, int *naxis, CyclicStats *st, char *err,
                 size_t errlen) {
    memset(st, 0, sizeof *st);
    *ntie = 0, *naxis = 0;
    st->angle = angle;
    if (A->nfaces <= 0 || (A->npf != 4 && A->npf != 6)) {
        snprintf(err, errlen, "the cyclic side A has no mesh faces");
        return false;
    }
    double a[3] = {ax[0], ax[1], ax[2]}, an = sqrt(dot3(a, a));
    if (!(an > 0)) {
        snprintf(err, errlen, "the cyclic axis has no direction");
        return false;
    }
    for (int k = 0; k < 3; k++) a[k] /= an;
    double R[9];
    cyclic_rotation(a, angle, R);
    Grid g;
    if (!grid_build(&g, xyz, A)) {
        grid_free(&g);
        snprintf(err, errlen, "out of memory for the cyclic search grid");
        return false;
    }
    int rings = (int)ceil(max_gap / g.cell) + 1;
    if (rings < 1) rings = 1;
    if (rings > 64) rings = 64;
    double size = g.cell * (g.n[0] + g.n[1] + g.n[2]);
    double gap_sum = 0;
    bool ok = true;
    for (int i = 0; i < nb && ok; i++) {
        int s = b_nodes[i];
        const double *x = xyz + 3 * (size_t)s;
        double d[3] = {x[0] - o[0], x[1] - o[1], x[2] - o[2]}, along = dot3(d, a);
        double perp[3] = {d[0] - along * a[0], d[1] - along * a[1], d[2] - along * a[2]};
        if (sqrt(dot3(perp, perp)) <= 1e-9 * size) { /* on the axis: it turns onto itself */
            axis_nodes[(*naxis)++] = s;
            continue;
        }
        /* turned back onto A: y = R^T (x - o) + o */
        double y[3];
        for (int k = 0; k < 3; k++) y[k] = R[k] * d[0] + R[3 + k] * d[1] + R[6 + k] * d[2] + o[k];
        int ci[3];
        for (int k = 0; k < 3; k++) ci[k] = (int)floor((y[k] - g.lo[k]) / g.cell);
        int best = -1;
        double bd = INFINITY, bs = 0, bt = 0;
        for (int ring = 1; ring <= rings; ring++) {
            for (int dk = -ring; dk <= ring; dk++)
                for (int dj = -ring; dj <= ring; dj++)
                    for (int di = -ring; di <= ring; di++) {
                        if (ring > 1 && abs(di) < ring && abs(dj) < ring && abs(dk) < ring) continue; /* inner rings done */
                        int cx = ci[0] + di, cy = ci[1] + dj, cz = ci[2] + dk;
                        if (cx < 0 || cy < 0 || cz < 0 || cx >= g.n[0] || cy >= g.n[1] || cz >= g.n[2]) continue;
                        int64_t c = cell_of(&g, cx, cy, cz);
                        for (int q = g.start[c]; q < g.start[c + 1]; q++) {
                            int f = g.list[q];
                            double fs, ft, dist = face_project(xyz, A->nodes + (size_t)A->npf * f, A->npf, y, &fs, &ft);
                            if (dist < bd) bd = dist, best = f, bs = fs, bt = ft;
                        }
                    }
            if (best >= 0 && bd <= (ring - 0.5) * g.cell) break; /* nothing nearer can lie in an outer ring */
        }
        if (best < 0 || bd > max_gap) {
            snprintf(err, errlen, "node %d of the cyclic side B, turned back by %.4g degrees, lies %.4g mm from the nearest face of side A (limit %.4g mm): "
                                  "check the axis, the angle and that the selections are the two cuts of one sector",
                     s, angle * 180 / 3.14159265358979323846, best < 0 ? INFINITY : 1e3 * bd, 1e3 * max_gap);
            ok = false;
            break;
        }
        double N[6], Ns[6], Nt[6];
        face_shape(A->npf, bs, bt, N, Ns, Nt);
        CmapTie *t = &ties[(*ntie)++];
        memset(t, 0, sizeof *t);
        t->node = s;
        double wsum = 0;
        for (int j = 0; j < A->npf; j++) {
            if (fabs(N[j]) <= 1e-12) continue; /* a node a face edge or corner has no weight on */
            int mn = A->nodes[(size_t)A->npf * best + j], k = 0;
            while (k < t->nmaster && t->master[k] != mn) k++;
            if (k == t->nmaster) t->master[t->nmaster++] = mn, t->w[k] = 0;
            t->w[k] += N[j];
            wsum += N[j];
        }
        for (int k = 0; k < t->nmaster; k++) t->w[k] /= wsum;
        if (displacement) memcpy(t->R, R, sizeof R);
        t->has_image = 1;
        memcpy(t->image, y, sizeof y);
        st->gap_max = fmax(st->gap_max, bd);
        gap_sum += bd;
    }
    grid_free(&g);
    st->ties = *ntie, st->on_axis = *naxis;
    st->gap_mean = *ntie ? gap_sum / *ntie : 0;
    return ok;
}
