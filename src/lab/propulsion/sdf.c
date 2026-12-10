/* sdf.c - implicit solids and their watertight mesh (see sdf.h). */
#include "sdf.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../threads.h"

typedef enum { N_REVOLVE, N_TUBE, N_CHANNEL, N_CYL, N_BOX, N_SPHERE, N_GYROID, N_PRISM, N_HALF, N_UNION, N_DIFF, N_INTER, N_SUNION } Kind;

typedef struct RevAccel {
    double x0, r0, cw, ch; /* grid origin and cell size in (x, r) */
    int nx, nr;
    int *cstart, *clist;   /* edges per cell (CSR) */
    int *bstart, *blist;   /* edges per r band (for the crossing test) */
} RevAccel;

/* how far a tube's or channel's box reaches past its section: several of the coarsest cells the flagship and its
 * coupons are meshed at (0.8 mm), so that a neighbouring surface never meets the box's lower bound */
#define SDF_TUBE_PAD 3e-3

typedef struct TubeAccel {
    double lo[3], cs;
    int n[3];
    int *cstart, *clist;   /* segments per cell (CSR) */
} TubeAccel;

struct SdfNode {
    Kind kind;
    SdfNode *a, *b;
    double k;
    int n;
    double *xr;            /* revolve: 2n */
    RevAccel ra;
    double *p, *rad;       /* tube; a channel's p, and rad = its half-diagonal for the buckets */
    double *up, *wid, *hgt; /* channel */
    int sec;
    TubeAccel ta;
    double rmax;
    double c[3], d[3], r;  /* cylinder a=c, b=d; sphere c, r */
    double lo[3], hi[3];   /* box, or bounds */
    double cell, thick;    /* gyroid */
    double safety;         /* how far the value may overstate the distance (1 for exact primitives) */
    int tag;               /* surface tag of a primitive (0: none), see sdf_eval_tag */
    double pad;            /* tube, channel: how far the box reaches past the swept section (SDF_TUBE_PAD) */
    int *etag;             /* revolve: a tag per profile edge (n), 0 taking the node's tag; NULL: none */
};

static SdfNode *node(Kind k)
{
    SdfNode *n = calloc(1, sizeof *n);
    if (n) n->kind = k, n->safety = 1.0;
    return n;
}

/* ---- the revolved profile ---- */

static double seg2(double px, double py, double ax, double ay, double bx, double by)
{
    double ex = bx - ax, ey = by - ay, wx = px - ax, wy = py - ay, l2 = ex * ex + ey * ey;
    double t = l2 > 0 ? (wx * ex + wy * ey) / l2 : 0;
    if (t < 0) t = 0;
    if (t > 1) t = 1;
    double dx = wx - t * ex, dy = wy - t * ey;
    return dx * dx + dy * dy;
}

static void csr_build(int ncell, int nitems, int (*range)(void *, int, int *, int *), void *ctx, int **start, int **list,
                      int maxper)
{
    int *cnt = calloc((size_t)ncell + 1, sizeof(int)), *tmp = malloc(sizeof(int) * (size_t)maxper);
    for (int e = 0; e < nitems; e++) {
        int m = range(ctx, e, tmp, NULL);
        for (int q = 0; q < m; q++) cnt[tmp[q] + 1]++;
    }
    for (int c = 0; c < ncell; c++) cnt[c + 1] += cnt[c];
    int *lst = malloc(sizeof(int) * (size_t)(cnt[ncell] > 0 ? cnt[ncell] : 1)), *fill = calloc((size_t)ncell, sizeof(int));
    for (int e = 0; e < nitems; e++) {
        int m = range(ctx, e, tmp, NULL);
        for (int q = 0; q < m; q++) lst[cnt[tmp[q]] + fill[tmp[q]]++] = e;
    }
    free(fill);
    free(tmp);
    *start = cnt, *list = lst;
}

typedef struct { const SdfNode *n; } RevCtx;

static int rev_cells(void *ctx, int e, int *out, int *unused)
{
    (void)unused;
    const SdfNode *n = ((RevCtx *)ctx)->n;
    const RevAccel *a = &n->ra;
    int f = (e + 1) % n->n;
    double x0 = fmin(n->xr[2 * e], n->xr[2 * f]), x1 = fmax(n->xr[2 * e], n->xr[2 * f]);
    double r0 = fmin(n->xr[2 * e + 1], n->xr[2 * f + 1]), r1 = fmax(n->xr[2 * e + 1], n->xr[2 * f + 1]);
    int i0 = (int)floor((x0 - a->x0) / a->cw), i1 = (int)floor((x1 - a->x0) / a->cw);
    int j0 = (int)floor((r0 - a->r0) / a->ch), j1 = (int)floor((r1 - a->r0) / a->ch);
    if (i0 < 0) i0 = 0;
    if (j0 < 0) j0 = 0;
    if (i1 >= a->nx) i1 = a->nx - 1;
    if (j1 >= a->nr) j1 = a->nr - 1;
    int m = 0;
    for (int j = j0; j <= j1; j++)
        for (int i = i0; i <= i1; i++) out[m++] = j * a->nx + i;
    return m;
}

static int rev_bands(void *ctx, int e, int *out, int *unused)
{
    (void)unused;
    const SdfNode *n = ((RevCtx *)ctx)->n;
    const RevAccel *a = &n->ra;
    int f = (e + 1) % n->n;
    double r0 = fmin(n->xr[2 * e + 1], n->xr[2 * f + 1]), r1 = fmax(n->xr[2 * e + 1], n->xr[2 * f + 1]);
    int j0 = (int)floor((r0 - a->r0) / a->ch), j1 = (int)floor((r1 - a->r0) / a->ch);
    if (j0 < 0) j0 = 0;
    if (j1 >= a->nr) j1 = a->nr - 1;
    int m = 0;
    for (int j = j0; j <= j1; j++) out[m++] = j;
    return m;
}

SdfNode *sdf_revolve(const double *xr, int n)
{
    if (n < 3) return NULL;
    SdfNode *s = node(N_REVOLVE);
    s->n = n;
    s->xr = malloc(sizeof(double) * 2 * (size_t)n);
    memcpy(s->xr, xr, sizeof(double) * 2 * (size_t)n);
    double x0 = INFINITY, x1 = -INFINITY, r0 = INFINITY, r1 = -INFINITY;
    for (int i = 0; i < n; i++) {
        x0 = fmin(x0, xr[2 * i]), x1 = fmax(x1, xr[2 * i]);
        r0 = fmin(r0, xr[2 * i + 1]), r1 = fmax(r1, xr[2 * i + 1]);
    }
    RevAccel *a = &s->ra;
    int g = (int)ceil(2.0 * sqrt((double)n));
    if (g < 4) g = 4;
    if (g > 512) g = 512;
    double w = x1 - x0, h = r1 - r0, sz = fmax(w, h) / g;
    a->nx = (int)ceil(w / sz) + 1, a->nr = (int)ceil(h / sz) + 1;
    a->cw = a->ch = sz, a->x0 = x0 - 0.5 * sz, a->r0 = r0 - 0.5 * sz;
    RevCtx ctx = {s};
    csr_build(a->nx * a->nr, n, rev_cells, &ctx, &a->cstart, &a->clist, (a->nx + 1) * (a->nr + 1));
    csr_build(a->nr, n, rev_bands, &ctx, &a->bstart, &a->blist, a->nr + 1);
    s->lo[0] = x0, s->hi[0] = x1;
    s->lo[1] = s->lo[2] = -r1, s->hi[1] = s->hi[2] = r1;
    return s;
}

static double rev_eval_edge(const SdfNode *s, double x, double r, int *edge, double t);
static double rev_eval(const SdfNode *s, double x, double r) { return rev_eval_edge(s, x, r, NULL, INFINITY); }

/* the signed distance to the revolved profile where it is below t (t where it is not), and the profile edge nearest to
 * (x, r); the search stops as soon as the answer is known to be t (outside and every edge left farther than t, or
 * inside with an edge nearer than -t) */
static double rev_eval_edge(const SdfNode *s, double x, double r, int *edge, double t)
{
    const RevAccel *a = &s->ra;
    /* sign: crossings of the ray toward +x with the edges of r's band */
    bool inside = false;
    int j = (int)floor((r - a->r0) / a->ch);
    if (j >= 0 && j < a->nr)
        for (int q = a->bstart[j]; q < a->bstart[j + 1]; q++) {
            int e = a->blist[q], f = (e + 1) % s->n;
            double xi = s->xr[2 * e], ri = s->xr[2 * e + 1], xf = s->xr[2 * f], rf = s->xr[2 * f + 1];
            if ((ri > r) != (rf > r) && x < (xf - xi) * (r - ri) / (rf - ri) + xi) inside = !inside;
        }
    if (!inside && t <= 0) { /* a distance is never negative */
        if (edge) *edge = -1;
        return t;
    }
    /* distance: rings of cells around the (clamped) point; an edge in a ring beyond k lies at least k cells away */
    int ci = (int)floor((x - a->x0) / a->cw), cj = j;
    if (ci < 0) ci = 0;
    if (ci >= a->nx) ci = a->nx - 1;
    if (cj < 0) cj = 0;
    if (cj >= a->nr) cj = a->nr - 1;
    double best = INFINITY;
    int beste = -1;
    int maxk = a->nx > a->nr ? a->nx : a->nr;
    for (int k = 0; k <= maxk; k++) {
        for (int jj = cj - k; jj <= cj + k; jj++) {
            if (jj < 0 || jj >= a->nr) continue;
            for (int ii = ci - k; ii <= ci + k; ii++) {
                if (ii < 0 || ii >= a->nx) continue;
                if (abs(ii - ci) != k && abs(jj - cj) != k) continue;
                int c = jj * a->nx + ii;
                for (int q = a->cstart[c]; q < a->cstart[c + 1]; q++) {
                    int e = a->clist[q], f = (e + 1) % s->n;
                    double d2 = seg2(x, r, s->xr[2 * e], s->xr[2 * e + 1], s->xr[2 * f], s->xr[2 * f + 1]);
                    if (d2 < best) best = d2, beste = e;
                }
            }
        }
        if (best < INFINITY && sqrt(best) <= k * a->cw) break;
        if (inside ? best < INFINITY && sqrt(best) <= -t : k * a->cw - 1e-9 >= t && sqrt(best) >= t) {
            if (edge) *edge = beste;
            return t;
        }
    }
    double d = sqrt(best);
    if (edge) *edge = beste;
    double v = inside ? -d : d;
    return v < t ? v : t;
}

/* ---- tubes ---- */

typedef struct { const SdfNode *n; } TubeCtx;

static int tube_cells(void *ctx, int e, int *out, int *unused)
{
    (void)unused;
    const SdfNode *s = ((TubeCtx *)ctx)->n;
    const TubeAccel *a = &s->ta;
    const double *p0 = s->p + 3 * e, *p1 = s->p + 3 * (e + 1);
    double rr = fmax(s->rad[e], s->rad[e + 1]);
    int lo[3], hi[3];
    for (int d = 0; d < 3; d++) {
        double l = fmin(p0[d], p1[d]) - rr, h = fmax(p0[d], p1[d]) + rr;
        lo[d] = (int)floor((l - a->lo[d]) / a->cs), hi[d] = (int)floor((h - a->lo[d]) / a->cs);
        if (lo[d] < 0) lo[d] = 0;
        if (hi[d] >= a->n[d]) hi[d] = a->n[d] - 1;
    }
    int m = 0;
    for (int k = lo[2]; k <= hi[2]; k++)
        for (int j = lo[1]; j <= hi[1]; j++)
            for (int i = lo[0]; i <= hi[0]; i++) out[m++] = (k * a->n[1] + j) * a->n[0] + i;
    return m;
}

SdfNode *sdf_tube(const double *p, const double *radius, int n)
{
    if (n < 2) return NULL;
    SdfNode *s = node(N_TUBE);
    s->n = n;
    s->p = malloc(sizeof(double) * 3 * (size_t)n);
    s->rad = malloc(sizeof(double) * (size_t)n);
    memcpy(s->p, p, sizeof(double) * 3 * (size_t)n);
    memcpy(s->rad, radius, sizeof(double) * (size_t)n);
    double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY}, rmax = 0, len = 0;
    for (int i = 0; i < n; i++) {
        rmax = fmax(rmax, radius[i]);
        for (int d = 0; d < 3; d++) lo[d] = fmin(lo[d], p[3 * i + d]), hi[d] = fmax(hi[d], p[3 * i + d]);
        if (i) len += sqrt(pow(p[3 * i] - p[3 * i - 3], 2) + pow(p[3 * i + 1] - p[3 * i - 2], 2) + pow(p[3 * i + 2] - p[3 * i - 1], 2));
    }
    s->rmax = rmax;
    TubeAccel *a = &s->ta;
    double ext = 0;
    for (int d = 0; d < 3; d++) {
        a->lo[d] = lo[d] - rmax, ext = fmax(ext, hi[d] - lo[d] + 2 * rmax);
        s->lo[d] = lo[d] - rmax, s->hi[d] = hi[d] + rmax;
    }
    /* cells of about four radii, at most 96 per side and about len / n segment lengths */
    a->cs = fmax(4.0 * rmax, ext / 96.0);
    for (int d = 0; d < 3; d++) a->n[d] = (int)ceil((s->hi[d] - s->lo[d]) / a->cs) + 1;
    TubeCtx ctx = {s};
    int maxper = 1;
    for (int e = 0; e + 1 < n; e++) {
        int m = 1;
        for (int d = 0; d < 3; d++) m *= (int)(fabs(p[3 * (e + 1) + d] - p[3 * e + d]) / a->cs) + 3;
        if (m > maxper) maxper = m;
    }
    csr_build(a->n[0] * a->n[1] * a->n[2], n - 1, tube_cells, &ctx, &a->cstart, &a->clist, maxper + 27);
    /* outside its box the tube answers only the box's distance, a lower bound that near the box's faces and edges
     * can be far below the true distance and so pull a neighbouring surface (or its own, on a coarse mesh) toward
     * the box: the box reaches SDF_TUBE_PAD past the section, inside which the cells' search gives the true
     * distance (to one cell), and outside it the answer is the box's distance plus the pad, never below the pad */
    s->pad = SDF_TUBE_PAD;
    for (int d = 0; d < 3; d++) s->lo[d] -= s->pad, s->hi[d] += s->pad;
    (void)len;
    return s;
}

SdfNode *sdf_channel(const double *p, const double *up, const double *width, const double *height, int n, SdfSection kind)
{
    if (n < 2) return NULL;
    double *rad = malloc(sizeof(double) * (size_t)n);
    for (int i = 0; i < n; i++) rad[i] = 0.5 * hypot(width[i], height[i]) + 1e-9;
    SdfNode *s = sdf_tube(p, rad, n);
    free(rad);
    s->kind = N_CHANNEL;
    s->sec = kind;
    s->up = malloc(sizeof(double) * 3 * (size_t)n), s->wid = malloc(sizeof(double) * (size_t)n), s->hgt = malloc(sizeof(double) * (size_t)n);
    memcpy(s->up, up, sizeof(double) * 3 * (size_t)n);
    memcpy(s->wid, width, sizeof(double) * (size_t)n);
    memcpy(s->hgt, height, sizeof(double) * (size_t)n);
    return s;
}

/* 2D section distances, u across, v up, centred on the section's centre */
static double sec_rect(double u, double v, double w, double h)
{
    double dx = fabs(u) - 0.5 * w, dy = fabs(v) - 0.5 * h;
    double ox = fmax(dx, 0), oy = fmax(dy, 0);
    return sqrt(ox * ox + oy * oy) + fmin(fmax(dx, dy), 0);
}

static double sec_diamond(double u, double v, double w, double h)
{
    /* rhombus with half-diagonals a = w/2 (across) and b = h/2 (up): the exact distance (Quilez) */
    double a = 0.5 * w, b = 0.5 * h, px = fabs(u), py = fabs(v);
    double l2 = a * a + b * b;
    double hh = ((a - 2 * px) * a - (b - 2 * py) * b) / l2;
    if (hh < -1) hh = -1;
    if (hh > 1) hh = 1;
    double qx = px - 0.5 * a * (1 - hh), qy = py - 0.5 * b * (1 + hh);
    double d = sqrt(qx * qx + qy * qy);
    return (px * b + py * a - a * b) > 0 ? d : -d;
}

static double sec_teardrop(double u, double v, double w, double h)
{
    /* the convex hull of a circle of radius r = w/2 resting on the bottom and the tip h above the bottom (an uneven
     * capsule with radii r and 0, Quilez's exact distance); h = r (1 + sqrt 2) gives a 90 degree tip */
    double r = 0.5 * w, cy = -0.5 * h + r, L = h - r; /* circle centre, centre-to-tip */
    double px = fabs(u), py = v - cy;
    if (!(L > r)) return hypot(px, py) - r;
    double b = r / L, a = sqrt(1.0 - b * b);
    double k = -b * px + a * py;
    if (k < 0.0) return hypot(px, py) - r;
    if (k > a * L) return hypot(px, py - L);
    return a * px + b * py - r;
}

static double channel_eval(const SdfNode *s, double x, double y, double z)
{
    const TubeAccel *a = &s->ta;
    double q[3] = {x, y, z};
    int c[3];
    double out = 0;
    for (int d = 0; d < 3; d++) {
        if (q[d] < s->lo[d]) out = fmax(out, s->lo[d] - q[d]);
        if (q[d] > s->hi[d]) out = fmax(out, q[d] - s->hi[d]);
        c[d] = (int)floor((q[d] - a->lo[d]) / a->cs);
    }
    if (out > 0) return out + s->pad;
    double best = INFINITY, bestd2 = INFINITY;
    for (int dk = -1; dk <= 1; dk++)
        for (int dj = -1; dj <= 1; dj++)
            for (int di = -1; di <= 1; di++) {
                int i = c[0] + di, j = c[1] + dj, k = c[2] + dk;
                if (i < 0 || j < 0 || k < 0 || i >= a->n[0] || j >= a->n[1] || k >= a->n[2]) continue;
                int cell = (k * a->n[1] + j) * a->n[0] + i;
                for (int m = a->cstart[cell]; m < a->cstart[cell + 1]; m++) {
                    int e = a->clist[m];
                    const double *p0 = s->p + 3 * e, *p1 = s->p + 3 * (e + 1);
                    double ex = p1[0] - p0[0], ey = p1[1] - p0[1], ez = p1[2] - p0[2];
                    double l2 = ex * ex + ey * ey + ez * ez, L = sqrt(l2);
                    double wx = x - p0[0], wy = y - p0[1], wz = z - p0[2];
                    double t = l2 > 0 ? (wx * ex + wy * ey + wz * ez) / l2 : 0, tc = t < 0 ? 0 : t > 1 ? 1 : t;
                    double rx = wx - tc * ex, ry = wy - tc * ey, rz = wz - tc * ez;
                    double d2 = rx * rx + ry * ry + rz * rz;
                    /* section frame: T along the segment, N the up vector made normal to T, B = T x N */
                    double Tx = ex / L, Ty = ey / L, Tz = ez / L;
                    const double *u0 = s->up + 3 * e, *u1 = s->up + 3 * (e + 1);
                    double Ux = u0[0] + tc * (u1[0] - u0[0]), Uy = u0[1] + tc * (u1[1] - u0[1]), Uz = u0[2] + tc * (u1[2] - u0[2]);
                    double ud = Ux * Tx + Uy * Ty + Uz * Tz;
                    double Nx = Ux - ud * Tx, Ny = Uy - ud * Ty, Nz = Uz - ud * Tz, nl = sqrt(Nx * Nx + Ny * Ny + Nz * Nz);
                    if (!(nl > 1e-12)) continue;
                    Nx /= nl, Ny /= nl, Nz /= nl;
                    double Bx = Ty * Nz - Tz * Ny, By = Tz * Nx - Tx * Nz, Bz = Tx * Ny - Ty * Nx;
                    double wq = wx - t * ex, wqy = wy - t * ey, wqz = wz - t * ez; /* in the section plane at t */
                    double u = wq * Bx + wqy * By + wqz * Bz, v = wq * Nx + wqy * Ny + wqz * Nz;
                    double W = s->wid[e] + tc * (s->wid[e + 1] - s->wid[e]), H = s->hgt[e] + tc * (s->hgt[e + 1] - s->hgt[e]);
                    double ds = s->sec == SDF_DIAMOND ? sec_diamond(u, v, W, H) : s->sec == SDF_TEARDROP ? sec_teardrop(u, v, W, H)
                                                                                                : sec_rect(u, v, W, H);
                    /* flat ends at the polyline's first and last points */
                    double along = 0;
                    if (e == 0 && t < 0) along = -t * L;
                    if (e == s->n - 2 && t > 1) along = (t - 1) * L;
                    double d = along > 0 ? (ds > 0 ? hypot(ds, along) : along) : ds;
                    /* the nearest segment decides (by distance to its axis), not the smallest value */
                    if (d2 < bestd2 - 1e-24 || (fabs(d2 - bestd2) <= 1e-24 && d < best)) bestd2 = d2, best = d;
                }
            }
    double bound = a->cs;
    return best < bound ? best : bound;
}

static double tube_eval(const SdfNode *s, double x, double y, double z)
{
    const TubeAccel *a = &s->ta;
    double q[3] = {x, y, z};
    int c[3];
    double out = 0;
    for (int d = 0; d < 3; d++) {
        double lo = s->lo[d], hi = s->hi[d];
        if (q[d] < lo) out = fmax(out, lo - q[d]);
        if (q[d] > hi) out = fmax(out, q[d] - hi);
        c[d] = (int)floor((q[d] - a->lo[d]) / a->cs);
    }
    if (out > 0) return out + s->pad; /* outside the padded box: still a lower bound, never below the pad */
    double best = INFINITY;
    for (int dk = -1; dk <= 1; dk++)
        for (int dj = -1; dj <= 1; dj++)
            for (int di = -1; di <= 1; di++) {
                int i = c[0] + di, j = c[1] + dj, k = c[2] + dk;
                if (i < 0 || j < 0 || k < 0 || i >= a->n[0] || j >= a->n[1] || k >= a->n[2]) continue;
                int cell = (k * a->n[1] + j) * a->n[0] + i;
                for (int m = a->cstart[cell]; m < a->cstart[cell + 1]; m++) {
                    int e = a->clist[m];
                    const double *p0 = s->p + 3 * e, *p1 = s->p + 3 * (e + 1);
                    double ex = p1[0] - p0[0], ey = p1[1] - p0[1], ez = p1[2] - p0[2];
                    double wx = x - p0[0], wy = y - p0[1], wz = z - p0[2], l2 = ex * ex + ey * ey + ez * ez;
                    double t = l2 > 0 ? (wx * ex + wy * ey + wz * ez) / l2 : 0;
                    if (t < 0) t = 0;
                    if (t > 1) t = 1;
                    double dx = wx - t * ex, dy = wy - t * ey, dz = wz - t * ez;
                    double d = sqrt(dx * dx + dy * dy + dz * dz) - (s->rad[e] + t * (s->rad[e + 1] - s->rad[e]));
                    if (d < best) best = d;
                }
            }
    double bound = a->cs; /* anything farther than one cell lies outside the 27 searched */
    return best < bound ? best : bound;
}

/* ---- other primitives ---- */

SdfNode *sdf_cylinder(const double a[3], const double b[3], double radius)
{
    SdfNode *s = node(N_CYL);
    memcpy(s->c, a, sizeof s->c), memcpy(s->d, b, sizeof s->d), s->r = radius;
    for (int d = 0; d < 3; d++) s->lo[d] = fmin(a[d], b[d]) - radius, s->hi[d] = fmax(a[d], b[d]) + radius;
    return s;
}

static double cyl_eval(const SdfNode *s, double x, double y, double z)
{
    double ax = s->d[0] - s->c[0], ay = s->d[1] - s->c[1], az = s->d[2] - s->c[2];
    double L = sqrt(ax * ax + ay * ay + az * az);
    ax /= L, ay /= L, az /= L;
    double wx = x - s->c[0], wy = y - s->c[1], wz = z - s->c[2];
    double t = wx * ax + wy * ay + wz * az;
    double px = wx - t * ax, py = wy - t * ay, pz = wz - t * az;
    double radial = sqrt(px * px + py * py + pz * pz) - s->r, axial = fabs(t - 0.5 * L) - 0.5 * L;
    double ox = fmax(radial, 0), oy = fmax(axial, 0);
    return fmin(fmax(radial, axial), 0) + sqrt(ox * ox + oy * oy);
}

SdfNode *sdf_box(const double lo[3], const double hi[3])
{
    SdfNode *s = node(N_BOX);
    memcpy(s->lo, lo, sizeof s->lo), memcpy(s->hi, hi, sizeof s->hi);
    return s;
}

static double box_eval(const SdfNode *s, double x, double y, double z)
{
    double q[3] = {x, y, z}, o = 0, in = -INFINITY;
    for (int d = 0; d < 3; d++) {
        double c = 0.5 * (s->lo[d] + s->hi[d]), h = 0.5 * (s->hi[d] - s->lo[d]), v = fabs(q[d] - c) - h;
        if (v > 0) o += v * v;
        in = fmax(in, v);
    }
    return sqrt(o) + fmin(in, 0);
}

SdfNode *sdf_prism(const double *xz, int n, double y0, double y1)
{
    SdfNode *s = node(N_PRISM);
    s->xr = malloc(sizeof(double) * 2 * n);
    memcpy(s->xr, xz, sizeof(double) * 2 * n);
    s->n = n;
    s->lo[0] = s->lo[2] = INFINITY, s->hi[0] = s->hi[2] = -INFINITY;
    for (int k = 0; k < n; k++) {
        s->lo[0] = fmin(s->lo[0], xz[2 * k]), s->hi[0] = fmax(s->hi[0], xz[2 * k]);
        s->lo[2] = fmin(s->lo[2], xz[2 * k + 1]), s->hi[2] = fmax(s->hi[2], xz[2 * k + 1]);
    }
    s->lo[1] = fmin(y0, y1), s->hi[1] = fmax(y0, y1);
    return s;
}

/* exact: the polygon's signed distance in (x, z) combined with the slab in y as for a box */
static double prism_eval(const SdfNode *s, double x, double y, double z)
{
    double d = INFINITY;
    bool inside = false;
    for (int k = 0, j = s->n - 1; k < s->n; j = k++) {
        double ax = s->xr[2 * j], az = s->xr[2 * j + 1], bx = s->xr[2 * k], bz = s->xr[2 * k + 1];
        d = fmin(d, seg2(x, z, ax, az, bx, bz));
        if ((az > z) != (bz > z) && x < ax + (z - az) * (bx - ax) / (bz - az)) inside = !inside;
    }
    d = sqrt(d); /* seg2 gives squared distances */
    double d2 = inside ? -d : d;
    double dy = fabs(y - 0.5 * (s->lo[1] + s->hi[1])) - 0.5 * (s->hi[1] - s->lo[1]);
    double ox = fmax(d2, 0), oy = fmax(dy, 0);
    return sqrt(ox * ox + oy * oy) + fmin(fmax(d2, dy), 0);
}

SdfNode *sdf_halfspace(const double n[3], double offset)
{
    SdfNode *s = node(N_HALF);
    double L = sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    for (int d = 0; d < 3; d++) s->c[d] = n[d] / L;
    s->r = offset / L;
    for (int d = 0; d < 3; d++) s->lo[d] = -1e3, s->hi[d] = 1e3; /* unbounded: intersect it with a bounded solid */
    return s;
}

SdfNode *sdf_sphere(const double c[3], double radius)
{
    SdfNode *s = node(N_SPHERE);
    memcpy(s->c, c, sizeof s->c), s->r = radius;
    for (int d = 0; d < 3; d++) s->lo[d] = c[d] - radius, s->hi[d] = c[d] + radius;
    return s;
}

SdfNode *sdf_gyroid(double cell, double thickness, SdfNode *bound)
{
    SdfNode *s = node(N_GYROID);
    s->cell = cell, s->thick = thickness, s->a = bound, s->safety = 3.0;
    memcpy(s->lo, bound->lo, sizeof s->lo), memcpy(s->hi, bound->hi, sizeof s->hi);
    return s;
}

static SdfNode *combine(Kind k, SdfNode *a, SdfNode *b, double kk)
{
    if (!a || !b) return NULL;
    SdfNode *s = node(k);
    s->a = a, s->b = b, s->k = kk;
    s->safety = fmax(a->safety, b->safety);
    for (int d = 0; d < 3; d++) {
        if (k == N_DIFF) s->lo[d] = a->lo[d], s->hi[d] = a->hi[d];
        else if (k == N_INTER) s->lo[d] = fmax(a->lo[d], b->lo[d]), s->hi[d] = fmin(a->hi[d], b->hi[d]);
        else s->lo[d] = fmin(a->lo[d], b->lo[d]) - kk, s->hi[d] = fmax(a->hi[d], b->hi[d]) + kk;
    }
    return s;
}

SdfNode *sdf_union(SdfNode *a, SdfNode *b) { return combine(N_UNION, a, b, 0); }
SdfNode *sdf_diff(SdfNode *a, SdfNode *b) { return combine(N_DIFF, a, b, 0); }
SdfNode *sdf_inter(SdfNode *a, SdfNode *b) { return combine(N_INTER, a, b, 0); }
SdfNode *sdf_smooth_union(SdfNode *a, SdfNode *b, double k) { return combine(N_SUNION, a, b, k); }

void sdf_free(SdfNode *n)
{
    if (!n) return;
    sdf_free(n->a);
    sdf_free(n->b);
    free(n->xr), free(n->p), free(n->rad), free(n->up), free(n->wid), free(n->hgt), free(n->etag);
    free(n->ra.cstart), free(n->ra.clist), free(n->ra.bstart), free(n->ra.blist);
    free(n->ta.cstart), free(n->ta.clist);
    free(n);
}

/* every node computed: the reference that sdf_eval's skipping is checked against, bit for bit (tools/sdftest.c) */
double sdf_eval_all(const SdfNode *n, double x, double y, double z)
{
    switch (n->kind) {
    case N_REVOLVE: return rev_eval(n, x, sqrt(y * y + z * z));
    case N_TUBE: return tube_eval(n, x, y, z);
    case N_CHANNEL: return channel_eval(n, x, y, z);
    case N_CYL: return cyl_eval(n, x, y, z);
    case N_BOX: return box_eval(n, x, y, z);
    case N_PRISM: return prism_eval(n, x, y, z);
    case N_HALF: return n->c[0] * x + n->c[1] * y + n->c[2] * z - n->r;
    case N_SPHERE: return sqrt(pow(x - n->c[0], 2) + pow(y - n->c[1], 2) + pow(z - n->c[2], 2)) - n->r;
    case N_GYROID: {
        double k = 2 * M_PI / n->cell;
        double f = sin(k * x) * cos(k * y) + sin(k * y) * cos(k * z) + sin(k * z) * cos(k * x);
        double g = fabs(f) / (1.5 * k) - 0.5 * n->thick;
        return fmax(g, sdf_eval_all(n->a, x, y, z));
    }
    case N_UNION: return fmin(sdf_eval_all(n->a, x, y, z), sdf_eval_all(n->b, x, y, z));
    case N_DIFF: return fmax(sdf_eval_all(n->a, x, y, z), -sdf_eval_all(n->b, x, y, z));
    case N_INTER: return fmax(sdf_eval_all(n->a, x, y, z), sdf_eval_all(n->b, x, y, z));
    case N_SUNION: {
        double a = sdf_eval_all(n->a, x, y, z), b = sdf_eval_all(n->b, x, y, z);
        double h = 0.5 + 0.5 * (b - a) / n->k;
        if (h < 0) h = 0;
        if (h > 1) h = 1;
        return b + (a - b) * h - n->k * h * (1 - h);
    }
    }
    return INFINITY;
}

/* The field where it is below t, and t where it is not: min(t, sdf_eval_all). A node's value is never below the distance
 * to its box measured on the largest of the three axes' gaps (a primitive's exact distance is at least that; a channel
 * or a tube returns just that outside its box; a union's box holds its operands', a difference's is its base's, and
 * on that measure an intersection's box is exactly as far as the farther of its operands'), so a node whose box lies
 * farther than t, by more than 1 nm for the primitives' rounding, is skipped: a union's operands go against the running
 * minimum, a difference's cuts against the depth below its base, an intersection's second operand against t. Equal
 * to the reference for every scene whose primitives return numbers (GOALS.md G19 step 9). */
static double eval_below(const SdfNode *n, double x, double y, double z, double t)
{
    double q[3] = {x, y, z}, out = 0;
    for (int d = 0; d < 3; d++) {
        if (q[d] < n->lo[d]) out = fmax(out, n->lo[d] - q[d]);
        if (q[d] > n->hi[d]) out = fmax(out, q[d] - n->hi[d]);
    }
    if (out > 0 && out - 1e-9 >= t) return t; /* inside its box a node may take any value */
    switch (n->kind) {
    case N_UNION: return eval_below(n->b, x, y, z, eval_below(n->a, x, y, z, t));
    case N_DIFF: {
        double a = eval_below(n->a, x, y, z, t);
        if (!(a < t)) return t;
        double v = -eval_below(n->b, x, y, z, -a); /* max(a, -b) */
        return v < t ? v : t;
    }
    case N_INTER: {
        double a = eval_below(n->a, x, y, z, t);
        if (!(a < t)) return t;
        double b = eval_below(n->b, x, y, z, t);
        return a > b ? a : b;
    }
    default: {
        double v = n->kind == N_REVOLVE ? rev_eval_edge(n, x, sqrt(y * y + z * z), NULL, t) : sdf_eval_all(n, x, y, z);
        return v < t ? v : t;
    }
    }
}

double sdf_eval(const SdfNode *n, double x, double y, double z) { return eval_below(n, x, y, z, INFINITY); }

/* ---- surface tags ---- */

void sdf_set_tag(SdfNode *n, int tag)
{
    if (n) n->tag = tag;
}

bool sdf_set_edge_tags(SdfNode *n, const int *tags)
{
    if (!n || n->kind != N_REVOLVE || !tags) return false;
    free(n->etag);
    n->etag = malloc(sizeof(int) * (size_t)n->n);
    if (!n->etag) return false;
    memcpy(n->etag, tags, sizeof(int) * (size_t)n->n);
    return true;
}

/* The value and the tag of the leaf that decides it: a union takes the nearer operand, an intersection and a difference
 * the operand that bounds the result (for a - b where -b wins, the surface is b's: a channel's wall belongs to the
 * channel), a gyroid its sheet or its bound, a revolve the tag of its nearest profile edge (or its own). A node with a
 * tag of its own lends it to every leaf below that has none. */
double sdf_eval_tag(const SdfNode *n, double x, double y, double z, int *tag)
{
    int ta = 0, tb = 0;
    double v;
    switch (n->kind) {
    case N_REVOLVE: {
        int e = -1;
        v = rev_eval_edge(n, x, sqrt(y * y + z * z), &e, INFINITY);
        *tag = n->etag && e >= 0 && n->etag[e] ? n->etag[e] : n->tag;
        return v;
    }
    case N_GYROID: {
        double k = 2 * M_PI / n->cell;
        double f = sin(k * x) * cos(k * y) + sin(k * y) * cos(k * z) + sin(k * z) * cos(k * x);
        double g = fabs(f) / (1.5 * k) - 0.5 * n->thick, b = sdf_eval_tag(n->a, x, y, z, &tb);
        *tag = g >= b ? n->tag : (tb ? tb : n->tag);
        return fmax(g, b);
    }
    case N_UNION:
    case N_SUNION: {
        double a = sdf_eval_tag(n->a, x, y, z, &ta), b = sdf_eval_tag(n->b, x, y, z, &tb);
        *tag = a <= b ? ta : tb;
        if (n->kind == N_UNION) v = fmin(a, b);
        else {
            double h = 0.5 + 0.5 * (b - a) / n->k;
            if (h < 0) h = 0;
            if (h > 1) h = 1;
            v = b + (a - b) * h - n->k * h * (1 - h);
        }
        break;
    }
    case N_DIFF: {
        double a = sdf_eval_tag(n->a, x, y, z, &ta), b = sdf_eval_tag(n->b, x, y, z, &tb);
        *tag = a >= -b ? ta : tb;
        v = fmax(a, -b);
        break;
    }
    case N_INTER: {
        double a = sdf_eval_tag(n->a, x, y, z, &ta), b = sdf_eval_tag(n->b, x, y, z, &tb);
        *tag = a >= b ? ta : tb;
        v = fmax(a, b);
        break;
    }
    default:
        *tag = n->tag;
        return sdf_eval(n, x, y, z);
    }
    if (!*tag) *tag = n->tag;
    return v;
}

bool sdf_mesh_tags(const SdfNode *n, SdfMesh *m)
{
    free(m->tag);
    m->tag = malloc(sizeof(unsigned short) * (m->nt ? m->nt : 1));
    if (!m->tag) return false;
    for (size_t t = 0; t < m->nt; t++) {
        double c[3] = {0, 0, 0};
        for (int a = 0; a < 3; a++)
            for (int d = 0; d < 3; d++) c[d] += m->v[3 * m->t[3 * t + a] + d] / 3.0;
        int tag = 0;
        sdf_eval_tag(n, c[0], c[1], c[2], &tag);
        m->tag[t] = (unsigned short)(tag > 0 && tag < 65536 ? tag : 0);
    }
    return true;
}

void sdf_bounds(const SdfNode *n, double lo[3], double hi[3])
{
    memcpy(lo, n->lo, 3 * sizeof(double));
    memcpy(hi, n->hi, 3 * sizeof(double));
}

/* ---- marching tetrahedra on sparse blocks ---- */

#define MB 16 /* cells per block side */

typedef struct Tri {
    uint64_t key[3];
    float pos[3][3];
} Tri;

typedef struct MeshJob {
    const SdfNode *n;
    double lo[3], h;
    int ncell[3], nblk[3];
    Tri **tris;      /* per thread */
    size_t *ntri, *cap;
} MeshJob;

/* Freudenthal's six tetrahedra of a cube (corner index = x + 2y + 4z), each listed in positive orientation
 * (det(P1 - P0, P2 - P0, P3 - P0) > 0), so that the triangles' orientation follows from the table alone */
static const int TET[6][4] = {{0, 1, 3, 7}, {0, 5, 1, 7}, {0, 3, 2, 7}, {0, 2, 6, 7}, {0, 4, 5, 7}, {0, 6, 4, 7}};
/* even permutations of a tetrahedron's four positions that start with position p */
static const int EVEN[4][4] = {{0, 1, 2, 3}, {1, 0, 3, 2}, {2, 0, 1, 3}, {3, 0, 2, 1}};

static int parity4(const int q[4])
{
    int inv = 0;
    for (int a = 0; a < 4; a++)
        for (int b = a + 1; b < 4; b++) inv += q[a] > q[b];
    return inv & 1;
}

static void push_tri(MeshJob *J, int tid, const uint64_t k[3], const double p[3][3])
{
    if (J->ntri[tid] == J->cap[tid]) {
        J->cap[tid] = J->cap[tid] ? 2 * J->cap[tid] : 4096;
        J->tris[tid] = realloc(J->tris[tid], J->cap[tid] * sizeof(Tri));
    }
    Tri *t = &J->tris[tid][J->ntri[tid]++];
    for (int a = 0; a < 3; a++) {
        t->key[a] = k[a];
        for (int d = 0; d < 3; d++) t->pos[a][d] = (float)p[a][d];
    }
}

static void block_fn(void *ctx, int begin, int end, int tid)
{
    MeshJob *J = ctx;
    enum { S = MB + 1 };
    double *val = malloc(sizeof(double) * S * S * S);
    for (int b = begin; b < end; b++) {
        int bi = b % J->nblk[0], bj = (b / J->nblk[0]) % J->nblk[1], bk = b / (J->nblk[0] * J->nblk[1]);
        int i0 = bi * MB, j0 = bj * MB, k0 = bk * MB;
        double c[3] = {J->lo[0] + (i0 + 0.5 * MB) * J->h, J->lo[1] + (j0 + 0.5 * MB) * J->h, J->lo[2] + (k0 + 0.5 * MB) * J->h};
        double half = 0.5 * sqrt(3.0) * MB * J->h;
        if (fabs(sdf_eval(J->n, c[0], c[1], c[2])) > J->n->safety * half * 1.05) continue;
        for (int k = 0; k < S; k++)
            for (int j = 0; j < S; j++)
                for (int i = 0; i < S; i++) {
                    double v = sdf_eval(J->n, J->lo[0] + (i0 + i) * J->h, J->lo[1] + (j0 + j) * J->h, J->lo[2] + (k0 + k) * J->h);
                    /* keep the zero level at least 1 % of a cell from every grid point: no vertex on a corner, no
                     * sliver of zero area (the surface moves by at most 0.01 h) */
                    if (fabs(v) < 0.01 * J->h) v = v < 0 ? -0.01 * J->h : 0.01 * J->h;
                    val[(k * S + j) * S + i] = v;
                }
        for (int k = 0; k < MB && k0 + k < J->ncell[2]; k++)
            for (int j = 0; j < MB && j0 + j < J->ncell[1]; j++)
                for (int i = 0; i < MB && i0 + i < J->ncell[0]; i++) {
                    double cv[8], cp[8][3];
                    uint64_t gid[8];
                    int nin = 0;
                    for (int q = 0; q < 8; q++) {
                        int dx = q & 1, dy = (q >> 1) & 1, dz = (q >> 2) & 1;
                        cv[q] = val[((k + dz) * S + (j + dy)) * S + (i + dx)];
                        nin += cv[q] < 0;
                        int gi = i0 + i + dx, gj = j0 + j + dy, gk = k0 + k + dz;
                        cp[q][0] = J->lo[0] + gi * J->h, cp[q][1] = J->lo[1] + gj * J->h, cp[q][2] = J->lo[2] + gk * J->h;
                        gid[q] = ((uint64_t)gk * (uint64_t)(J->ncell[1] + 1) + (uint64_t)gj) * (uint64_t)(J->ncell[0] + 1) + (uint64_t)gi;
                    }
                    if (nin == 0 || nin == 8) continue;
                    for (int t = 0; t < 6; t++) {
                        const int *v = TET[t]; /* corners of the tetrahedron, positively oriented */
                        int nin_t = 0, inpos[4], outpos[4], ni = 0, no = 0;
                        for (int q = 0; q < 4; q++) {
                            if (cv[v[q]] < 0) inpos[ni++] = q;
                            else outpos[no++] = q;
                        }
                        nin_t = ni;
                        if (nin_t == 0 || nin_t == 4) continue;
                        /* the zero crossing between tetrahedron positions qa and qb */
#define EDGE(qa, qb, key, pos)                                                                                         \
    do {                                                                                                               \
        int ca_ = v[qa], cb_ = v[qb];                                                                                  \
        int lo_ = ca_ < cb_ ? ca_ : cb_, hi_ = ca_ < cb_ ? cb_ : ca_;                                                  \
        double ta = cv[lo_] / (cv[lo_] - cv[hi_]);                                                                     \
        for (int d_ = 0; d_ < 3; d_++) pos[d_] = cp[lo_][d_] + ta * (cp[hi_][d_] - cp[lo_][d_]);                       \
        key = gid[lo_] * 8u + (uint64_t)(hi_ ^ lo_);                                                                   \
    } while (0)
                        double p[4][3];
                        uint64_t kk[4];
                        int np;
                        if (ni == 1 || ni == 3) {
                            /* the lone vertex i first in an even permutation (i, a, b, c): triangle (ia, ib, ic) faces
                             * away from i when i is inside, toward it (reversed) when i is outside */
                            int i = ni == 1 ? inpos[0] : outpos[0];
                            const int *e = EVEN[i];
                            EDGE(e[0], e[1], kk[0], p[0]);
                            if (ni == 1) {
                                EDGE(e[0], e[2], kk[1], p[1]);
                                EDGE(e[0], e[3], kk[2], p[2]);
                            } else {
                                EDGE(e[0], e[3], kk[1], p[1]);
                                EDGE(e[0], e[2], kk[2], p[2]);
                            }
                            np = 3;
                        } else {
                            /* inside i, j, outside k, l with (i, j, k, l) even: quad (ik, il, jl, jk) faces outward */
                            int q4[4] = {inpos[0], inpos[1], outpos[0], outpos[1]};
                            if (parity4(q4)) {
                                int tmp = q4[2];
                                q4[2] = q4[3], q4[3] = tmp;
                            }
                            EDGE(q4[0], q4[2], kk[0], p[0]);
                            EDGE(q4[0], q4[3], kk[1], p[1]);
                            EDGE(q4[1], q4[3], kk[2], p[2]);
                            EDGE(q4[1], q4[2], kk[3], p[3]);
                            np = 4;
                        }
#undef EDGE
                        for (int tr = 0; tr < np - 2; tr++) {
                            uint64_t key3[3] = {kk[0], kk[tr + 1], kk[tr + 2]};
                            double pp[3][3];
                            memcpy(pp[0], p[0], sizeof pp[0]);
                            memcpy(pp[1], p[tr + 1], sizeof pp[1]);
                            memcpy(pp[2], p[tr + 2], sizeof pp[2]);
                            push_tri(J, tid, key3, pp);
                        }
                    }
                }
    }
    free(val);
}

/* open-addressing hash from edge key to vertex index */
typedef struct KeyMap {
    uint64_t *keys;
    unsigned *vals;
    size_t cap;
} KeyMap;

static size_t hash64(uint64_t k)
{
    k ^= k >> 33, k *= 0xff51afd7ed558ccdULL, k ^= k >> 33, k *= 0xc4ceb9fe1a85ec53ULL, k ^= k >> 33;
    return (size_t)k;
}

bool sdf_mesh(const SdfNode *n, const double lo[3], const double hi[3], double h, SdfMesh *out, char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    MeshJob J;
    memset(&J, 0, sizeof J);
    J.n = n, J.h = h;
    long total = 1;
    for (int d = 0; d < 3; d++) {
        J.lo[d] = lo[d] - 2 * h;
        J.ncell[d] = (int)ceil((hi[d] - lo[d]) / h) + 4;
        J.nblk[d] = (J.ncell[d] + MB - 1) / MB;
        total *= J.nblk[d];
    }
    if (total > 50000000L) {
        if (err) snprintf(err, errlen, "sdf_mesh: %ld blocks is too many (coarsen h)", total);
        return false;
    }
    ThreadPool *pool = pool_create(cpu_perf_count());
    int nt = pool_size(pool);
    J.tris = calloc((size_t)nt, sizeof(Tri *));
    J.ntri = calloc((size_t)nt, sizeof(size_t));
    J.cap = calloc((size_t)nt, sizeof(size_t));
    pool_for(pool, (int)total, 8, block_fn, &J);
    pool_destroy(pool);
    size_t ntri = 0;
    for (int t = 0; t < nt; t++) ntri += J.ntri[t];
    KeyMap km;
    km.cap = 1;
    while (km.cap < 4 * ntri + 16) km.cap <<= 1;
    km.keys = malloc(km.cap * sizeof(uint64_t));
    km.vals = malloc(km.cap * sizeof(unsigned));
    memset(km.keys, 0xff, km.cap * sizeof(uint64_t));
    out->t = malloc(sizeof(unsigned) * 3 * (ntri ? ntri : 1));
    out->v = malloc(sizeof(float) * 3 * (3 * ntri + 1));
    size_t nv = 0, it = 0;
    for (int t = 0; t < nt; t++) {
        for (size_t m = 0; m < J.ntri[t]; m++) {
            const Tri *tr = &J.tris[t][m];
            for (int a = 0; a < 3; a++) {
                size_t slot = hash64(tr->key[a]) & (km.cap - 1);
                while (km.keys[slot] != UINT64_MAX && km.keys[slot] != tr->key[a]) slot = (slot + 1) & (km.cap - 1);
                if (km.keys[slot] == UINT64_MAX) {
                    km.keys[slot] = tr->key[a];
                    km.vals[slot] = (unsigned)nv;
                    memcpy(&out->v[3 * nv], tr->pos[a], 3 * sizeof(float));
                    nv++;
                }
                out->t[3 * it + a] = km.vals[slot];
            }
            it++;
        }
        free(J.tris[t]);
    }
    free(J.tris), free(J.ntri), free(J.cap), free(km.keys), free(km.vals);
    out->nv = nv, out->nt = it;
    return true;
}

void sdf_mesh_free(SdfMesh *m)
{
    free(m->v), free(m->t), free(m->tag);
    memset(m, 0, sizeof *m);
}

static unsigned uf_find(unsigned *p, unsigned a)
{
    while (p[a] != a) p[a] = p[p[a]], a = p[a];
    return a;
}

void sdf_mesh_check(const SdfMesh *m, size_t *bad_edges, int *shells, double *volume)
{
    /* every directed edge must appear once and its reverse once */
    size_t cap = 1;
    while (cap < 8 * m->nt + 16) cap <<= 1;
    uint64_t *keys = malloc(cap * sizeof(uint64_t));
    int *cnt = calloc(cap, sizeof(int));
    memset(keys, 0xff, cap * sizeof(uint64_t));
    for (size_t t = 0; t < m->nt; t++)
        for (int a = 0; a < 3; a++) {
            uint64_t u = m->t[3 * t + a], v = m->t[3 * t + (a + 1) % 3];
            uint64_t key = (u << 32) | v;
            size_t s = hash64(key) & (cap - 1);
            while (keys[s] != UINT64_MAX && keys[s] != key) s = (s + 1) & (cap - 1);
            keys[s] = key;
            cnt[s]++;
        }
    size_t bad = 0;
    for (size_t s = 0; s < cap; s++) {
        if (keys[s] == UINT64_MAX) continue;
        uint64_t u = keys[s] >> 32, v = keys[s] & 0xffffffffu, rk = (v << 32) | u;
        size_t r = hash64(rk) & (cap - 1);
        while (keys[r] != UINT64_MAX && keys[r] != rk) r = (r + 1) & (cap - 1);
        if (cnt[s] != 1 || keys[r] != rk || cnt[r] != 1) bad++;
    }
    free(keys), free(cnt);
    unsigned *par = malloc(sizeof(unsigned) * (m->nv ? m->nv : 1));
    for (size_t i = 0; i < m->nv; i++) par[i] = (unsigned)i;
    double vol = 0;
    for (size_t t = 0; t < m->nt; t++) {
        unsigned a = m->t[3 * t], b = m->t[3 * t + 1], c = m->t[3 * t + 2];
        unsigned ra = uf_find(par, a), rb = uf_find(par, b), rc = uf_find(par, c);
        par[rb] = ra;
        par[uf_find(par, rc)] = uf_find(par, ra);
        const float *p = &m->v[3 * a], *q = &m->v[3 * b], *r = &m->v[3 * c];
        vol += ((double)p[0] * ((double)q[1] * r[2] - (double)q[2] * r[1]) - (double)p[1] * ((double)q[0] * r[2] - (double)q[2] * r[0]) +
                (double)p[2] * ((double)q[0] * r[1] - (double)q[1] * r[0])) / 6.0;
    }
    int ns = 0;
    char *used = calloc(m->nv ? m->nv : 1, 1);
    for (size_t t = 0; t < m->nt; t++) used[m->t[3 * t]] = 1;
    for (size_t i = 0; i < m->nv; i++)
        if (used[i] && uf_find(par, (unsigned)i) == i) ns++;
    free(used), free(par);
    *bad_edges = bad / 2 + bad % 2;
    *shells = ns;
    *volume = vol;
}

int sdf_mesh_shells(const SdfMesh *m, SdfShell *out, int max)
{
    unsigned *par = malloc(sizeof(unsigned) * (m->nv ? m->nv : 1));
    for (size_t i = 0; i < m->nv; i++) par[i] = (unsigned)i;
    for (size_t t = 0; t < m->nt; t++) {
        unsigned a = m->t[3 * t], b = m->t[3 * t + 1], c = m->t[3 * t + 2];
        unsigned ra = uf_find(par, a), rb = uf_find(par, b);
        par[rb] = ra;
        par[uf_find(par, c)] = uf_find(par, ra);
    }
    /* per root: signed volume, area-weighted centre, triangles */
    int *slot = malloc(sizeof(int) * (m->nv ? m->nv : 1));
    for (size_t i = 0; i < m->nv; i++) slot[i] = -1;
    int ns = 0, cap = 64;
    SdfShell *all = calloc((size_t)cap, sizeof *all);
    for (size_t t = 0; t < m->nt; t++) {
        unsigned r = uf_find(par, m->t[3 * t]);
        if (slot[r] < 0) {
            if (ns == cap) {
                cap *= 2;
                all = realloc(all, sizeof *all * (size_t)cap);
                memset(all + ns, 0, sizeof *all * (size_t)(cap - ns));
            }
            slot[r] = ns++;
        }
        SdfShell *sh = &all[slot[r]];
        const float *p = &m->v[3 * m->t[3 * t]], *q = &m->v[3 * m->t[3 * t + 1]], *w = &m->v[3 * m->t[3 * t + 2]];
        sh->volume += ((double)p[0] * ((double)q[1] * w[2] - (double)q[2] * w[1]) - (double)p[1] * ((double)q[0] * w[2] - (double)q[2] * w[0]) +
                       (double)p[2] * ((double)q[0] * w[1] - (double)q[1] * w[0])) / 6.0;
        for (int d = 0; d < 3; d++) sh->centre[d] += (p[d] + q[d] + w[d]) / 3.0;
        sh->triangles++;
    }
    for (int k = 0; k < ns; k++)
        for (int d = 0; d < 3; d++) all[k].centre[d] /= (double)all[k].triangles;
    /* largest magnitude first */
    for (int a = 1; a < ns; a++) {
        SdfShell v = all[a];
        int b = a - 1;
        while (b >= 0 && fabs(all[b].volume) < fabs(v.volume)) all[b + 1] = all[b], b--;
        all[b + 1] = v;
    }
    int n = ns < max ? ns : max;
    memcpy(out, all, sizeof *out * (size_t)n);
    free(all), free(slot), free(par);
    return ns;
}

bool sdf_write_stl(const SdfMesh *m, const char *path, const char *header, char *err, size_t errlen)
{
    FILE *f = fopen(path, "wb");
    if (!f) {
        if (err) snprintf(err, errlen, "cannot write %s", path);
        return false;
    }
    char hdr[80];
    memset(hdr, 0, sizeof hdr);
    snprintf(hdr, sizeof hdr, "%s", header ? header : "OpenPhysicsAI sdf mesh, mm");
    fwrite(hdr, 1, 80, f);
    uint32_t n = (uint32_t)m->nt;
    fwrite(&n, 4, 1, f);
    for (size_t t = 0; t < m->nt; t++) {
        float v[3][3], nrm[3];
        for (int a = 0; a < 3; a++)
            for (int d = 0; d < 3; d++) v[a][d] = m->v[3 * m->t[3 * t + a] + d] * 1000.0f;
        float e1[3] = {v[1][0] - v[0][0], v[1][1] - v[0][1], v[1][2] - v[0][2]};
        float e2[3] = {v[2][0] - v[0][0], v[2][1] - v[0][1], v[2][2] - v[0][2]};
        nrm[0] = e1[1] * e2[2] - e1[2] * e2[1], nrm[1] = e1[2] * e2[0] - e1[0] * e2[2], nrm[2] = e1[0] * e2[1] - e1[1] * e2[0];
        float l = sqrtf(nrm[0] * nrm[0] + nrm[1] * nrm[1] + nrm[2] * nrm[2]);
        if (l > 0) nrm[0] /= l, nrm[1] /= l, nrm[2] /= l;
        fwrite(nrm, 4, 3, f);
        fwrite(v, 4, 9, f);
        uint16_t attr = m->tag ? m->tag[t] : 0; /* the surface tag (docs/contracts/stl-tags.md), 0 untagged */
        fwrite(&attr, 2, 1, f);
    }
    bool ok = fclose(f) == 0;
    if (!ok && err) snprintf(err, errlen, "write error on %s", path);
    return ok;
}
