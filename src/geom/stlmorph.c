#include "stlmorph.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void morph_grid_free(MorphGrid *g) {
    if (!g) return;
    free(g->xyz), free(g->conn), free(g->prefer), free(g->box), free(g->cell);
    memset(g, 0, sizeof *g);
}

bool morph_grid_init(MorphGrid *g, int nnodes, int nelems, const double *xyz, const int *conn, const unsigned char *use,
                     const unsigned char *prefer) {
    memset(g, 0, sizeof *g);
    g->nnodes = nnodes, g->nelems = nelems;
    g->xyz = malloc(3 * (size_t)nnodes * sizeof(double));
    g->conn = malloc(8 * (size_t)nelems * sizeof(int));
    g->box = malloc(6 * (size_t)nelems * sizeof(double));
    if (prefer) g->prefer = malloc((size_t)nelems);
    if (!g->xyz || !g->conn || !g->box || (prefer && !g->prefer)) {
        morph_grid_free(g);
        return false;
    }
    memcpy(g->xyz, xyz, 3 * (size_t)nnodes * sizeof(double));
    memcpy(g->conn, conn, 8 * (size_t)nelems * sizeof(int));
    if (prefer) memcpy(g->prefer, prefer, (size_t)nelems);
    double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
    double h[3] = {INFINITY, INFINITY, INFINITY};
    int used = 0;
    for (int e = 0; e < nelems; e++) {
        double *b = g->box + 6 * (size_t)e;
        for (int k = 0; k < 3; k++) b[k] = INFINITY, b[3 + k] = -INFINITY;
        if (use && !use[e]) continue;
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++) {
                double x = xyz[3 * (size_t)conn[8 * (size_t)e + (size_t)a] + (size_t)k];
                b[k] = fmin(b[k], x), b[3 + k] = fmax(b[3 + k], x);
            }
        for (int k = 0; k < 3; k++) {
            lo[k] = fmin(lo[k], b[k]), hi[k] = fmax(hi[k], b[3 + k]);
            if (b[3 + k] - b[k] > 0) h[k] = fmin(h[k], b[3 + k] - b[k]);
        }
        used++;
    }
    if (!used || !isfinite(h[0]) || !isfinite(h[1]) || !isfinite(h[2])) {
        morph_grid_free(g);
        return false;
    }
    size_t ncell = 1;
    for (int k = 0; k < 3; k++) {
        g->lo[k] = lo[k], g->h[k] = h[k];
        g->dim[k] = (int)lround((hi[k] - lo[k]) / h[k]);
        if (g->dim[k] < 1) g->dim[k] = 1;
        ncell *= (size_t)g->dim[k];
    }
    g->cell = malloc(ncell * sizeof(int));
    if (!g->cell) {
        morph_grid_free(g);
        return false;
    }
    for (size_t i = 0; i < ncell; i++) g->cell[i] = -1;
    for (int e = 0; e < nelems; e++) {
        const double *b = g->box + 6 * (size_t)e;
        if (b[0] > b[3]) continue;
        int i0[3], i1[3];
        for (int k = 0; k < 3; k++) {
            i0[k] = (int)lround((b[k] - lo[k]) / h[k]), i1[k] = (int)lround((b[3 + k] - lo[k]) / h[k]);
            if (i0[k] < 0) i0[k] = 0;
            if (i1[k] > g->dim[k]) i1[k] = g->dim[k];
        }
        for (int k = i0[2]; k < i1[2]; k++)
            for (int j = i0[1]; j < i1[1]; j++)
                for (int i = i0[0]; i < i1[0]; i++) g->cell[((size_t)k * (size_t)g->dim[1] + (size_t)j) * (size_t)g->dim[0] + (size_t)i] = e;
    }
    return true;
}

/* distance from p to the box of e, and the clamped trilinear weights */
static double box_weights(const MorphGrid *g, int e, const double p[3], double w[8]) {
    const double *b = g->box + 6 * (size_t)e;
    double t[3], d2 = 0;
    for (int k = 0; k < 3; k++) {
        double q = fmin(b[3 + k], fmax(b[k], p[k]));
        d2 += (p[k] - q) * (p[k] - q);
        double L = b[3 + k] - b[k];
        t[k] = L > 0 ? (q - b[k]) / L : 0.5;
    }
    if (w)
        for (int a = 0; a < 8; a++) {
            const double *x = g->xyz + 3 * (size_t)g->conn[8 * (size_t)e + (size_t)a];
            double wa = 1;
            for (int k = 0; k < 3; k++) wa *= x[k] > 0.5 * (b[k] + b[3 + k]) ? t[k] : 1 - t[k];
            w[a] = wa;
        }
    return sqrt(d2);
}

static int cell_at(const MorphGrid *g, int i, int j, int k) {
    if (i < 0 || j < 0 || k < 0 || i >= g->dim[0] || j >= g->dim[1] || k >= g->dim[2]) return -1;
    return g->cell[((size_t)k * (size_t)g->dim[1] + (size_t)j) * (size_t)g->dim[0] + (size_t)i];
}

bool morph_locate(const MorphGrid *g, const double p[3], int max_shell, MorphPoint *mp) {
    mp->elem = -1, mp->dist = INFINITY;
    int c[3];
    for (int k = 0; k < 3; k++) {
        double f = floor((p[k] - g->lo[k]) / g->h[k]);
        c[k] = f < -1e9 ? -1000000000 : f > 1e9 ? 1000000000 : (int)f;
    }
    double hmin = fmin(g->h[0], fmin(g->h[1], g->h[2]));
    double tie = 1e-9 * hmin;
    int best = -1;
    double bestd = INFINITY;
    bool bestpref = false;
    for (int r = 0; r <= max_shell + 1; r++) {
        /* a point on a cell boundary belongs to the cells on both sides: shell 1 is always looked at */
        for (int dk = -r; dk <= r; dk++)
            for (int dj = -r; dj <= r; dj++)
                for (int di = -r; di <= r; di++) {
                    if (abs(di) != r && abs(dj) != r && abs(dk) != r) continue; /* only the shell itself */
                    int e = cell_at(g, c[0] + di, c[1] + dj, c[2] + dk);
                    if (e < 0) continue;
                    double d = box_weights(g, e, p, NULL);
                    bool pref = g->prefer && g->prefer[e];
                    if (best < 0 || d < bestd - tie || (fabs(d - bestd) <= tie && pref && !bestpref))
                        best = e, bestd = d, bestpref = pref;
                }
        /* every cell of shell r + 1 lies at least r cells from p */
        if (best >= 0 && r >= 1 && bestd <= r * hmin - tie) break;
    }
    if (best < 0) return false;
    mp->elem = best;
    mp->dist = box_weights(g, best, p, mp->w);
    if (mp->dist <= tie) mp->dist = 0;
    return true;
}

void morph_eval(const MorphGrid *g, const MorphPoint *mp, const double *field, int ncomp, double *out) {
    for (int k = 0; k < ncomp; k++) out[k] = 0;
    if (mp->elem < 0) return;
    for (int a = 0; a < 8; a++) {
        size_t n = (size_t)g->conn[8 * (size_t)mp->elem + (size_t)a];
        for (int k = 0; k < ncomp; k++) out[k] += mp->w[a] * field[(size_t)ncomp * n + (size_t)k];
    }
}

/* ------------------------------------------------------------------------------------------- the surface */

bool stl_soup_from_mesh(const Mesh *m, StlSoup *s) {
    s->ntri = m->tri_count;
    s->v = malloc(9 * (s->ntri ? s->ntri : 1) * sizeof(double));
    if (!s->v) return false;
    for (size_t i = 0; i < 3 * s->ntri; i++) {
        s->v[3 * i] = m->pos[i].x, s->v[3 * i + 1] = m->pos[i].y, s->v[3 * i + 2] = m->pos[i].z;
    }
    return true;
}

void stl_soup_free(StlSoup *s) {
    if (!s) return;
    free(s->v);
    s->v = NULL, s->ntri = 0;
}

bool stl_soup_write(const char *path, const StlSoup *s, const char *header, char *err, size_t errlen) {
    FILE *f = fopen(path, "wb");
    if (!f) {
        snprintf(err, errlen, "cannot write %s", path);
        return false;
    }
    char head[80];
    memset(head, ' ', sizeof head);
    if (header) memcpy(head, header, strlen(header) < sizeof head ? strlen(header) : sizeof head);
    uint32_t n = (uint32_t)s->ntri;
    bool ok = fwrite(head, 1, 80, f) == 80 && fwrite(&n, 4, 1, f) == 1;
    for (size_t t = 0; ok && t < s->ntri; t++) {
        const double *a = s->v + 9 * t, *b = a + 3, *c = a + 6;
        double u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]}, w[3] = {c[0] - a[0], c[1] - a[1], c[2] - a[2]};
        double nrm[3] = {u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]};
        double ln = sqrt(nrm[0] * nrm[0] + nrm[1] * nrm[1] + nrm[2] * nrm[2]);
        float rec[12];
        for (int k = 0; k < 3; k++) rec[k] = (float)(ln > 0 ? nrm[k] / ln : 0);
        for (int k = 0; k < 9; k++) rec[3 + k] = (float)a[k];
        uint16_t attr = 0;
        ok = fwrite(rec, sizeof(float), 12, f) == 12 && fwrite(&attr, 2, 1, f) == 1;
    }
    if (fclose(f) != 0) ok = false;
    if (!ok) snprintf(err, errlen, "cannot write %s", path);
    return ok;
}

static double dist2(const double *a, const double *b) {
    double dx = a[0] - b[0], dy = a[1] - b[1], dz = a[2] - b[2];
    return dx * dx + dy * dy + dz * dz;
}

static void put_tri(double *o, const double *a, const double *b, const double *c) {
    memcpy(o, a, 3 * sizeof(double)), memcpy(o + 3, b, 3 * sizeof(double)), memcpy(o + 6, c, 3 * sizeof(double));
}

bool stl_soup_refine(StlSoup *s, double max_edge, size_t max_tri) {
    if (!(max_edge > 0)) return true;
    double lim2 = max_edge * max_edge;
    for (int pass = 0; pass < 64; pass++) {
        size_t need = 0;
        for (size_t t = 0; t < s->ntri; t++) {
            const double *v = s->v + 9 * t;
            int nsplit = (dist2(v, v + 3) > lim2) + (dist2(v + 3, v + 6) > lim2) + (dist2(v + 6, v) > lim2);
            need += (size_t)nsplit + 1;
        }
        if (need == s->ntri) return true;
        if (need > max_tri) return false;
        double *o = malloc(9 * need * sizeof(double));
        if (!o) return false;
        size_t k = 0;
        for (size_t t = 0; t < s->ntri; t++) {
            const double *P[3] = {s->v + 9 * t, s->v + 9 * t + 3, s->v + 9 * t + 6};
            double M[3][3];
            bool sp[3];
            for (int e = 0; e < 3; e++) {
                const double *a = P[e], *b = P[(e + 1) % 3];
                sp[e] = dist2(a, b) > lim2;
                for (int q = 0; q < 3; q++) M[e][q] = (a[q] + b[q]) * 0.5;
            }
            int n = sp[0] + sp[1] + sp[2];
            if (n == 0) {
                put_tri(o + 9 * k++, P[0], P[1], P[2]);
            } else if (n == 3) {
                put_tri(o + 9 * k++, P[0], M[0], M[2]);
                put_tri(o + 9 * k++, M[0], P[1], M[1]);
                put_tri(o + 9 * k++, M[2], M[1], P[2]);
                put_tri(o + 9 * k++, M[0], M[1], M[2]);
            } else if (n == 1) {
                int e = sp[0] ? 0 : sp[1] ? 1 : 2; /* the long edge P[e] -> P[e+1], the opposite corner P[e+2] */
                put_tri(o + 9 * k++, P[e], M[e], P[(e + 2) % 3]);
                put_tri(o + 9 * k++, M[e], P[(e + 1) % 3], P[(e + 2) % 3]);
            } else {
                int e = !sp[0] ? 0 : !sp[1] ? 1 : 2; /* the short edge P[e] -> P[e+1]; the two long ones meet at P[e+2] */
                const double *a = P[e], *b = P[(e + 1) % 3], *c = P[(e + 2) % 3];
                const double *mbc = M[(e + 1) % 3], *mca = M[(e + 2) % 3];
                put_tri(o + 9 * k++, mca, mbc, c);
                put_tri(o + 9 * k++, a, b, mbc);
                put_tri(o + 9 * k++, a, mbc, mca);
            }
        }
        free(s->v);
        s->v = o, s->ntri = k;
    }
    return true;
}

static int cmp3(const double *a, const double *b) {
    for (int k = 0; k < 3; k++)
        if (a[k] != b[k]) return a[k] < b[k] ? -1 : 1;
    return 0;
}

int stl_soup_weld(const StlSoup *s, double **verts, int **corner) {
    size_t nc = 3 * s->ntri;
    *verts = NULL, *corner = NULL;
    int *idx = malloc((nc ? nc : 1) * sizeof(int)), *tmp = malloc((nc ? nc : 1) * sizeof(int));
    int *cv = malloc((nc ? nc : 1) * sizeof(int));
    double *v = malloc(3 * (nc ? nc : 1) * sizeof(double));
    if (!idx || !tmp || !cv || !v) {
        free(idx), free(tmp), free(cv), free(v);
        return -1;
    }
    for (size_t i = 0; i < nc; i++) idx[i] = (int)i;
    /* bottom-up merge sort of the corners by position (stable, no global state, so jobs may weld in parallel) */
    for (size_t w = 1; w < nc; w *= 2) {
        for (size_t lo = 0; lo < nc; lo += 2 * w) {
            size_t mid = lo + w < nc ? lo + w : nc, hi = lo + 2 * w < nc ? lo + 2 * w : nc, i = lo, j = mid, o = lo;
            while (i < mid && j < hi) tmp[o++] = cmp3(s->v + 3 * (size_t)idx[j], s->v + 3 * (size_t)idx[i]) < 0 ? idx[j++] : idx[i++];
            while (i < mid) tmp[o++] = idx[i++];
            while (j < hi) tmp[o++] = idx[j++];
        }
        int *sw = idx;
        idx = tmp, tmp = sw;
    }
    int nv = 0;
    for (size_t i = 0; i < nc; i++) {
        const double *p = s->v + 3 * (size_t)idx[i];
        if (i == 0 || cmp3(p, s->v + 3 * (size_t)idx[i - 1]) != 0) {
            memcpy(v + 3 * (size_t)nv, p, 3 * sizeof(double));
            nv++;
        }
        cv[idx[i]] = nv - 1;
    }
    free(idx), free(tmp);
    *verts = v, *corner = cv;
    return nv;
}

void stl_point_to_build(const double R[9], const double t[3], double scale, const double x[3], double b[3]) {
    for (int k = 0; k < 3; k++) b[k] = scale * (R[3 * k] * x[0] + R[3 * k + 1] * x[1] + R[3 * k + 2] * x[2]) + t[k];
}

void stl_vector_to_file(const double R[9], double scale, const double vb[3], double vf[3]) {
    for (int k = 0; k < 3; k++) vf[k] = (R[k] * vb[0] + R[3 + k] * vb[1] + R[6 + k] * vb[2]) / scale;
}
