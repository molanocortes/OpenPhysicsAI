/* printcheck.c - printability of an implicit solid for powder bed fusion (see printcheck.h for the rules and methods). */
#include "printcheck.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../threads.h"

static void seterr(char *err, size_t n, const char *msg)
{
    if (err && n) snprintf(err, n, "%s", msg);
}

double pc_min_wall_rule(double size)
{
    static const double S[5] = {5e-3, 10e-3, 50e-3, 100e-3, 200e-3}, W[5] = {1.0e-3, 1.2e-3, 1.5e-3, 2.0e-3, 2.5e-3};
    if (size <= S[0]) return W[0];
    for (int k = 0; k < 4; k++)
        if (size <= S[k + 1]) return W[k] + (W[k + 1] - W[k]) * (size - S[k]) / (S[k + 1] - S[k]);
    return W[4];
}

void pc_report_free(PcReport *rep)
{
    if (!rep) return;
    free(rep->flags), free(rep->thickness), free(rep->gap);
    rep->flags = NULL, rep->thickness = NULL, rep->gap = NULL;
}

/* ---- tracing the distance field along a ray ---- */

/* distance from p along d until the field's sign changes from its sign at p (inside: until it leaves the solid;
 * outside: until it meets it again); INFINITY past smax. Steps of the field's magnitude (a lower bound of the distance,
 * so never past a surface), at least hmin, the crossing refined by bisection. */
static double trace(const SdfNode *n, const double p[3], const double d[3], bool inside, double smax, double hmin)
{
    double s = 0.0, prev = 0.0;
    for (int it = 0; it < 100000 && s < smax; it++) {
        double f = sdf_eval(n, p[0] + s * d[0], p[1] + s * d[1], p[2] + s * d[2]);
        bool crossed = inside ? f > 0.0 : f < 0.0;
        if (crossed) {
            double a = prev, b = s;
            for (int k = 0; k < 40; k++) {
                double m = 0.5 * (a + b), fm = sdf_eval(n, p[0] + m * d[0], p[1] + m * d[1], p[2] + m * d[2]);
                if (inside ? fm > 0.0 : fm < 0.0) b = m;
                else a = m;
            }
            return 0.5 * (a + b);
        }
        prev = s;
        s += fmax(fabs(f), hmin);
    }
    return INFINITY;
}

/* the thickness (inside) or gap (outside) at a surface point c with outward normal nn: the trace starts one mesh cell
 * (delta) off the surface on its side; where that point is on the wrong side (sharp edges of the mesh) a quarter cell
 * is tried, and a feature thinner than that counts as half of it; NAN when neither start works */
static double measure(const SdfNode *n, const double c[3], const double nn[3], bool inside, double delta, double smax)
{
    double dir[3] = {inside ? -nn[0] : nn[0], inside ? -nn[1] : nn[1], inside ? -nn[2] : nn[2]};
    for (int k = 0; k < 2; k++) {
        double dl = k == 0 ? delta : 0.25 * delta;
        double p[3] = {c[0] + dl * dir[0], c[1] + dl * dir[1], c[2] + dl * dir[2]};
        double f = sdf_eval(n, p[0], p[1], p[2]);
        if (inside ? f < 0.0 : f > 0.0) {
            double t = trace(n, p, dir, inside, smax, 1e-5);
            return isinf(t) ? INFINITY : dl + t;
        }
    }
    double p[3] = {c[0] + 0.25 * delta * dir[0], c[1] + 0.25 * delta * dir[1], c[2] + 0.25 * delta * dir[2]};
    double f0 = sdf_eval(n, c[0], c[1], c[2]), f1 = sdf_eval(n, p[0], p[1], p[2]);
    /* the quarter-cell point is past the feature while the surface point is on our side: thinner than a quarter cell */
    if (inside ? (f0 < 0.0 && f1 > 0.0) : (f0 > 0.0 && f1 < 0.0)) return 0.125 * delta;
    return NAN;
}

/* ---- voxels ---- */

typedef struct Grid {
    int nx, ny, nz;
    double lo[3], h;
    float *f;          /* the field at the voxel centres */
} Grid;

typedef struct FieldJob {
    const SdfNode *n;
    Grid *g;
} FieldJob;

static void field_fn(void *ctx, int begin, int end, int tid)
{
    (void)tid;
    FieldJob *J = ctx;
    Grid *g = J->g;
    for (int k = begin; k < end; k++) /* one z-slice per index */
        for (int j = 0; j < g->ny; j++)
            for (int i = 0; i < g->nx; i++)
                g->f[((size_t)k * g->ny + j) * g->nx + i] = (float)sdf_eval(J->n, g->lo[0] + (i + 0.5) * g->h,
                                                                           g->lo[1] + (j + 0.5) * g->h,
                                                                           g->lo[2] + (k + 0.5) * g->h);
}

/* Felzenszwalb and Huttenlocher's squared distance transform of a sampled function along one line */
static void edt_line(const float *f, int n, float *d, int *v, float *z)
{
    int k = 0;
    v[0] = 0, z[0] = -1e30f, z[1] = 1e30f;
    for (int q = 1; q < n; q++) {
        float sq;
        for (;;) {
            int r = v[k];
            sq = ((f[q] + (float)q * q) - (f[r] + (float)r * r)) / (2.0f * (q - r));
            if (sq <= z[k] && k > 0) k--;
            else break;
        }
        if (sq <= z[k]) { /* k == 0: replace */
            v[0] = q, z[0] = -1e30f, z[1] = 1e30f;
            continue;
        }
        k++;
        v[k] = q, z[k] = sq, z[k + 1] = 1e30f;
    }
    k = 0;
    for (int q = 0; q < n; q++) {
        while (z[k + 1] < q) k++;
        d[q] = (float)(q - v[k]) * (q - v[k]) + f[v[k]];
    }
}

/* replace the field's size in the void by the exact distance to the voxelised solid (the field's sign is exact, its
 * size only a lower bound near removed volume): the distance between voxel centres less half a voxel */
static bool redistance(Grid *g)
{
    int nmax = g->nx > g->ny ? (g->nx > g->nz ? g->nx : g->nz) : (g->ny > g->nz ? g->ny : g->nz);
    size_t nvox = (size_t)g->nx * g->ny * g->nz;
    float *d2 = malloc(sizeof(float) * nvox), *fl = malloc(sizeof(float) * nmax), *dl = malloc(sizeof(float) * nmax);
    float *z = malloc(sizeof(float) * (nmax + 1));
    int *v = malloc(sizeof(int) * nmax);
    if (!d2 || !fl || !dl || !z || !v) {
        free(d2), free(fl), free(dl), free(z), free(v);
        return false;
    }
    for (size_t i = 0; i < nvox; i++) d2[i] = g->f[i] <= 0.0f ? 0.0f : 1e20f;
    int dims[3] = {g->nx, g->ny, g->nz};
    size_t stride[3] = {1, (size_t)g->nx, (size_t)g->nx * g->ny};
    for (int ax = 0; ax < 3; ax++) {
        int a1 = (ax + 1) % 3, a2 = (ax + 2) % 3;
        for (int j = 0; j < dims[a1]; j++)
            for (int k = 0; k < dims[a2]; k++) {
                size_t base = j * stride[a1] + k * stride[a2];
                for (int q = 0; q < dims[ax]; q++) fl[q] = d2[base + q * stride[ax]];
                edt_line(fl, dims[ax], dl, v, z);
                for (int q = 0; q < dims[ax]; q++) d2[base + q * stride[ax]] = dl[q];
            }
    }
    for (size_t i = 0; i < nvox; i++)
        if (g->f[i] > 0.0f) g->f[i] = (float)((sqrt((double)d2[i]) - 0.5) * g->h);
    free(d2), free(fl), free(dl), free(z), free(v);
    return true;
}

/* flood from the grid's boundary through voxels whose field is at least clear: mark 1 */
static void flood_outside(const Grid *g, double clear, uint8_t *mark, int *queue)
{
    size_t nvox = (size_t)g->nx * g->ny * g->nz;
    memset(mark, 0, nvox);
    size_t qh = 0, qt = 0;
    for (int k = 0; k < g->nz; k++)
        for (int j = 0; j < g->ny; j++)
            for (int i = 0; i < g->nx; i++) {
                if (!(i == 0 || j == 0 || k == 0 || i == g->nx - 1 || j == g->ny - 1 || k == g->nz - 1)) continue;
                size_t v = ((size_t)k * g->ny + j) * g->nx + i;
                if (g->f[v] >= clear && !mark[v]) mark[v] = 1, queue[qt++] = (int)v;
            }
    while (qh < qt) {
        size_t v = (size_t)queue[qh++];
        int i = (int)(v % g->nx), j = (int)((v / g->nx) % g->ny), k = (int)(v / ((size_t)g->nx * g->ny));
        const int di[6] = {1, -1, 0, 0, 0, 0}, dj[6] = {0, 0, 1, -1, 0, 0}, dk[6] = {0, 0, 0, 0, 1, -1};
        for (int q = 0; q < 6; q++) {
            int a = i + di[q], b = j + dj[q], c = k + dk[q];
            if (a < 0 || b < 0 || c < 0 || a >= g->nx || b >= g->ny || c >= g->nz) continue;
            size_t w = ((size_t)c * g->ny + b) * g->nx + a;
            if (!mark[w] && g->f[w] >= clear) mark[w] = 1, queue[qt++] = (int)w;
        }
    }
}

static size_t voxel_of(const Grid *g, const double p[3])
{
    int i = (int)floor((p[0] - g->lo[0]) / g->h), j = (int)floor((p[1] - g->lo[1]) / g->h),
        k = (int)floor((p[2] - g->lo[2]) / g->h);
    if (i < 0) i = 0;
    if (j < 0) j = 0;
    if (k < 0) k = 0;
    if (i >= g->nx) i = g->nx - 1;
    if (j >= g->ny) j = g->ny - 1;
    if (k >= g->nz) k = g->nz - 1;
    return ((size_t)k * g->ny + j) * g->nx + i;
}

/* ---- the triangles ---- */

typedef struct TriJob {
    const SdfNode *n;
    const SdfMesh *m;
    const PcRules *r;
    double up[3], zmin, size, wall, smax;
    const Grid *g;
    const uint8_t *access;
    unsigned char *flags;
    float *thick, *gap;
    double *area;     /* per triangle */
    double *alpha;    /* per triangle, degrees from the plate for down-facing (90 otherwise) */
} TriJob;

static void tri_fn(void *ctx, int begin, int end, int tid)
{
    (void)tid;
    TriJob *J = ctx;
    const SdfMesh *m = J->m;
    for (int t = begin; t < end; t++) {
        const unsigned *ix = &m->t[3 * (size_t)t];
        double a[3], b[3], c[3], e1[3], e2[3], nn[3], cen[3];
        for (int q = 0; q < 3; q++) {
            a[q] = m->v[3 * ix[0] + q], b[q] = m->v[3 * ix[1] + q], c[q] = m->v[3 * ix[2] + q];
            e1[q] = b[q] - a[q], e2[q] = c[q] - a[q], cen[q] = (a[q] + b[q] + c[q]) / 3.0;
        }
        nn[0] = e1[1] * e2[2] - e1[2] * e2[1];
        nn[1] = e1[2] * e2[0] - e1[0] * e2[2];
        nn[2] = e1[0] * e2[1] - e1[1] * e2[0];
        double len = sqrt(nn[0] * nn[0] + nn[1] * nn[1] + nn[2] * nn[2]);
        unsigned char fl = 0;
        J->area[t] = 0.5 * len;
        J->alpha[t] = 90.0;
        if (len <= 0.0) {
            J->flags[t] = 0, J->thick[t] = INFINITY, J->gap[t] = INFINITY;
            continue;
        }
        for (int q = 0; q < 3; q++) nn[q] /= len;
        double delta = 0.0;
        for (int q = 0; q < 3; q++) {
            const double *u = q == 0 ? a : q == 1 ? b : c, *w = q == 0 ? b : q == 1 ? c : a;
            delta = fmax(delta, sqrt((u[0] - w[0]) * (u[0] - w[0]) + (u[1] - w[1]) * (u[1] - w[1]) + (u[2] - w[2]) * (u[2] - w[2])));
        }
        double th = measure(J->n, cen, nn, true, delta, J->smax);
        double gp = measure(J->n, cen, nn, false, delta, J->smax);
        /* the solid's own normal: the field's gradient by central differences (on a constructive solid the normal of
         * one of its faces, free of the mesh's staircase normals along sharp edges) */
        double gr[3], eps = 1e-6;
        for (int q = 0; q < 3; q++) {
            double pp[3] = {cen[0], cen[1], cen[2]}, pm[3] = {cen[0], cen[1], cen[2]};
            pp[q] += eps, pm[q] -= eps;
            gr[q] = sdf_eval(J->n, pp[0], pp[1], pp[2]) - sdf_eval(J->n, pm[0], pm[1], pm[2]);
        }
        double gl = sqrt(gr[0] * gr[0] + gr[1] * gr[1] + gr[2] * gr[2]);
        const double *sn = nn;
        if (gl > 0.0) {
            for (int q = 0; q < 3; q++) gr[q] /= gl;
            sn = gr;
        }
        double cu = -(sn[0] * J->up[0] + sn[1] * J->up[1] + sn[2] * J->up[2]); /* cos of the angle to straight down */
        if (cu > 0.0) {
            double alpha = acos(fmin(1.0, cu)) * 180.0 / M_PI;
            J->alpha[t] = alpha;
            double hcen = cen[0] * J->up[0] + cen[1] * J->up[1] + cen[2] * J->up[2];
            double tolp = 0.5 * J->r->voxel;
            if (alpha < 1.0 && hcen < J->zmin + tolp) {
                fl |= PC_PLATE;
            } else if (alpha < J->r->overhang_deg && !(!J->r->disable_passage_exemption && !isnan(gp) && gp < J->r->free_passage)) {
                fl |= PC_OVERHANG;
                if (alpha < J->r->overhang_hard_deg) fl |= PC_HARD;
                /* internal: a ball of the access radius tangent here (its centre two voxels further out, clear of
                 * the voxels' rounding) is not in the outside-connected clear void */
                double off = J->r->access + 2.0 * J->r->voxel;
                double q[3] = {cen[0] + off * sn[0], cen[1] + off * sn[1], cen[2] + off * sn[2]};
                if (!J->access[voxel_of(J->g, q)]) fl |= PC_INTERNAL;
            }
        }
        if (!isnan(th) && th < J->wall) fl |= PC_THIN;
        if (!isnan(gp) && gp < J->r->min_passage) fl |= PC_NARROW;
        J->flags[t] = fl, J->thick[t] = (float)th, J->gap[t] = (float)gp;
    }
}

bool pc_check(const SdfNode *solid, const SdfMesh *mesh, const PcRules *rules, PcReport *rep, char *err, size_t errlen)
{
    memset(rep, 0, sizeof *rep);
    PcRules r = *rules;
    if (r.up[0] == 0.0 && r.up[1] == 0.0 && r.up[2] == 0.0) r.up[2] = 1.0;
    double ul = sqrt(r.up[0] * r.up[0] + r.up[1] * r.up[1] + r.up[2] * r.up[2]);
    for (int q = 0; q < 3; q++) r.up[q] /= ul;
    if (r.overhang_deg <= 0) r.overhang_deg = 45.0;
    if (r.overhang_hard_deg <= 0) r.overhang_hard_deg = 30.0;
    if (r.min_passage <= 0) r.min_passage = 2e-3;
    if (r.free_passage <= 0) r.free_passage = 6e-3;
    if (r.access <= 0) r.access = 3e-3;
    if (r.voxel <= 0) r.voxel = 5e-4;
    /* the part's extent from the mesh */
    double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY}, zmin = INFINITY;
    for (size_t k = 0; k < mesh->nv; k++) {
        double h = 0.0;
        for (int q = 0; q < 3; q++) {
            double x = mesh->v[3 * k + q];
            lo[q] = fmin(lo[q], x), hi[q] = fmax(hi[q], x);
            h += x * r.up[q];
        }
        zmin = fmin(zmin, h);
    }
    rep->size = fmax(hi[0] - lo[0], fmax(hi[1] - lo[1], hi[2] - lo[2]));
    rep->min_wall = r.min_wall > 0 ? r.min_wall : pc_min_wall_rule(rep->size);
    /* voxels over the part with a margin of four voxels */
    Grid g;
    g.h = r.voxel;
    for (int q = 0; q < 3; q++) g.lo[q] = lo[q] - 4.0 * g.h;
    g.nx = (int)ceil((hi[0] - lo[0]) / g.h) + 8, g.ny = (int)ceil((hi[1] - lo[1]) / g.h) + 8,
    g.nz = (int)ceil((hi[2] - lo[2]) / g.h) + 8;
    size_t nvox = (size_t)g.nx * g.ny * g.nz;
    if (nvox > 400000000u) {
        seterr(err, errlen, "too many voxels: coarsen the voxel size");
        return false;
    }
    g.f = malloc(sizeof(float) * nvox);
    uint8_t *pass = malloc(nvox), *access = malloc(nvox);
    int *queue = malloc(sizeof(int) * nvox);
    rep->nt = mesh->nt;
    rep->flags = calloc(mesh->nt, 1);
    rep->thickness = malloc(sizeof(float) * mesh->nt), rep->gap = malloc(sizeof(float) * mesh->nt);
    double *area = malloc(sizeof(double) * mesh->nt), *alpha = malloc(sizeof(double) * mesh->nt);
    bool ok = false;
    if (!g.f || !pass || !access || !queue || !rep->flags || !rep->thickness || !rep->gap || !area || !alpha) {
        seterr(err, errlen, "out of memory");
        goto done;
    }
    ThreadPool *pool = pool_create(cpu_perf_count());
    FieldJob FJ = {solid, &g};
    pool_for(pool, g.nz, 1, field_fn, &FJ);
    if (!redistance(&g)) {
        seterr(err, errlen, "out of memory");
        pool_destroy(pool);
        goto done;
    }
    /* powder: clear of half the minimum passage and connected to the outside */
    flood_outside(&g, 0.5 * r.min_passage, pass, queue);
    flood_outside(&g, r.access, access, queue);
    /* trapped cavities: (a) voids with no opening at all; (b) clear regions (field >= half the passage) whose void
     * opens only through necks narrower than the passage rule */
    {
        uint8_t *open = malloc(nvox), *seen = calloc(nvox, 1);
        int *q2 = malloc(sizeof(int) * nvox), *depth = malloc(sizeof(int) * nvox);
        if (!open || !seen || !q2 || !depth) {
            free(open), free(seen), free(q2), free(depth);
            seterr(err, errlen, "out of memory");
            pool_destroy(pool);
            goto done;
        }
        flood_outside(&g, 1e-12, open, queue);
        float clear = (float)(0.5 * r.min_passage);
        int reach = (int)ceil(clear / g.h) + 1;
        const int di[6] = {1, -1, 0, 0, 0, 0}, dj[6] = {0, 0, 1, -1, 0, 0}, dk[6] = {0, 0, 0, 0, 1, -1};
        for (int pass_kind = 0; pass_kind < 2; pass_kind++)
            for (size_t v0 = 0; v0 < nvox; v0++) {
                if (seen[v0] || g.f[v0] <= 0.0f) continue;
                bool closed_void = !open[v0];
                if (pass_kind == 0 && !closed_void) continue;                      /* (a) */
                if (pass_kind == 1 && (closed_void || pass[v0] || g.f[v0] < clear)) continue; /* (b) */
                size_t qh = 0, qt = 0, count = 0;
                double cx = 0, cy = 0, cz = 0;
                queue[qt++] = (int)v0, seen[v0] = 1;
                /* (a): the whole closed void; (b): the clear group first */
                while (qh < qt) {
                    size_t v = (size_t)queue[qh++];
                    int i = (int)(v % g.nx), j = (int)((v / g.nx) % g.ny), k = (int)(v / ((size_t)g.nx * g.ny));
                    count++;
                    cx += g.lo[0] + (i + 0.5) * g.h, cy += g.lo[1] + (j + 0.5) * g.h, cz += g.lo[2] + (k + 0.5) * g.h;
                    for (int d = 0; d < 6; d++) {
                        int a = i + di[d], b = j + dj[d], c = k + dk[d];
                        if (a < 0 || b < 0 || c < 0 || a >= g.nx || b >= g.ny || c >= g.nz) continue;
                        size_t w = ((size_t)c * g.ny + b) * g.nx + a;
                        if (seen[w] || g.f[w] <= 0.0f) continue;
                        if (pass_kind == 1 && (g.f[w] < clear || pass[w])) continue;
                        seen[w] = 1, queue[qt++] = (int)w;
                    }
                }
                if (pass_kind == 1) {
                    /* the void within reach of the clear group (its walls' neighbourhood), not leaking out of a neck */
                    size_t h2 = 0, t2 = 0;
                    for (size_t q = 0; q < qt; q++) q2[t2++] = queue[q], depth[q] = 0;
                    while (h2 < t2) {
                        size_t v = (size_t)q2[h2];
                        int dv = depth[h2++];
                        if (dv >= reach) continue;
                        int i = (int)(v % g.nx), j = (int)((v / g.nx) % g.ny), k = (int)(v / ((size_t)g.nx * g.ny));
                        for (int d = 0; d < 6; d++) {
                            int a = i + di[d], b = j + dj[d], c = k + dk[d];
                            if (a < 0 || b < 0 || c < 0 || a >= g.nx || b >= g.ny || c >= g.nz) continue;
                            size_t w = ((size_t)c * g.ny + b) * g.nx + a;
                            if (seen[w] || g.f[w] <= 0.0f || pass[w]) continue;
                            seen[w] = 1, depth[t2] = dv + 1, q2[t2++] = (int)w;
                            count++;
                            cx += g.lo[0] + (a + 0.5) * g.h, cy += g.lo[1] + (b + 0.5) * g.h, cz += g.lo[2] + (c + 0.5) * g.h;
                        }
                    }
                }
                if (rep->ncav < 64) {
                    PcCavity *cv = &rep->cav[rep->ncav++];
                    cv->volume = (double)count * g.h * g.h * g.h;
                    cv->centroid[0] = cx / count, cv->centroid[1] = cy / count, cv->centroid[2] = cz / count;
                    cv->closed = closed_void;
                }
                rep->trapped_volume += (double)count * g.h * g.h * g.h;
            }
        free(open), free(seen), free(q2), free(depth);
    }
    /* the triangles */
    TriJob TJ = {solid, mesh, &r, {r.up[0], r.up[1], r.up[2]}, zmin, rep->size, rep->min_wall, 2.0 * rep->size + 1e-3,
                 &g, access, rep->flags, rep->thickness, rep->gap, area, alpha};
    pool_for(pool, (int)mesh->nt, 256, tri_fn, &TJ);
    pool_destroy(pool);
    rep->worst_overhang_deg = 90.0, rep->min_thickness = INFINITY, rep->min_gap = INFINITY;
    for (size_t t = 0; t < mesh->nt; t++) {
        unsigned char fl = rep->flags[t];
        if (fl & PC_OVERHANG) {
            rep->overhang_area += area[t];
            if (fl & PC_HARD) rep->hard_area += area[t];
            if (fl & PC_INTERNAL) rep->internal_area += area[t];
            rep->worst_overhang_deg = fmin(rep->worst_overhang_deg, alpha[t]);
        }
        if (fl & PC_THIN) rep->thin_area += area[t];
        if (fl & PC_NARROW) rep->narrow_area += area[t];
        if (!isnan(rep->thickness[t])) rep->min_thickness = fmin(rep->min_thickness, rep->thickness[t]);
        if (!isnan(rep->gap[t])) rep->min_gap = fmin(rep->min_gap, rep->gap[t]);
    }
    ok = true;
done:
    free(g.f), free(pass), free(access), free(queue), free(area), free(alpha);
    if (!ok) pc_report_free(rep);
    return ok;
}
