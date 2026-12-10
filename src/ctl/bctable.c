/* bctable.c - boundary values tabulated along the part: parsing, evaluation at a point, exact integrals over triangles,
 * and the true position of a mesh point on a selection's STL triangles (bctable.h) */
#include "bctable.h"
#include "../core/units.h"
#include "selection.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void bctable_free(BcTable *t) {
    if (!t) return;
    free(t->poly), free(t->arc), free(t->at), free(t->v);
    memset(t, 0, sizeof *t);
}

static bool read_point_mm(const JsonValue *v, double out[3]) {
    double p[3];
    if (!json_get_numbers(v, p, 3)) return false;
    for (int k = 0; k < 3; k++) {
        if (!isfinite(p[k])) return false;
        out[k] = 1e-3 * p[k];
    }
    return true;
}

bool bctable_parse(const JsonValue *spec, int dim, BcTable *t, char *err, size_t errlen) {
    memset(t, 0, sizeof *t);
    t->R[0] = t->R[4] = t->R[8] = 1;
    const JsonValue *tab = json_get(spec, "table");
    const char *unit = json_get_str(spec, "unit", NULL);
    if (!spec || spec->type != JSON_OBJECT || !tab || tab->type != JSON_OBJECT) {
        snprintf(err, errlen, "a value that varies along the part is {\"table\": {\"along\": ..., \"at_mm\": [...], \"values\": [...]}, \"unit\": \"...\"}");
        return false;
    }
    double si;
    char uerr[200];
    if (!unit || !unit[0]) {
        snprintf(err, errlen, "a table states the unit of its values (\"unit\": \"%s\")", dimension_si_unit((Dimension)dim));
        return false;
    }
    if (!unit_to_si(1.0, unit, (Dimension)dim, &si, uerr, sizeof uerr)) {
        snprintf(err, errlen, "the table's unit \"%s\" is not a %s: %s", unit, dimension_name((Dimension)dim), uerr);
        return false;
    }
    snprintf(t->unit, sizeof t->unit, "%s", unit);
    t->dim = dim;
    /* the coordinate */
    const JsonValue *al = json_get(tab, "along");
    if (!al || al->type != JSON_OBJECT) {
        snprintf(err, errlen, "the table needs \"along\": {\"axis\": \"x\"}, {\"direction\": [..], \"origin_mm\": [..]} or {\"polyline_mm\": [[..], ..]}");
        return false;
    }
    const char *frame = json_get_str(al, "frame", "build");
    if (strcmp(frame, "build") && strcmp(frame, "body")) {
        snprintf(err, errlen, "along.frame is \"build\" (build-frame coordinates) or \"body\" (the STL's own coordinates in mm), not \"%s\"", frame);
        return false;
    }
    t->body_frame = !strcmp(frame, "body");
    const JsonValue *ax = json_get(al, "axis"), *dir = json_get(al, "direction"), *org = json_get(al, "origin_mm"), *pl = json_get(al, "polyline_mm");
    int forms = (ax != NULL) + (dir != NULL) + (pl != NULL);
    if (forms != 1) {
        snprintf(err, errlen, "\"along\" takes exactly one of axis, direction (with origin_mm) and polyline_mm (got %d)", forms);
        return false;
    }
    if (org && !dir) {
        snprintf(err, errlen, "origin_mm belongs with direction");
        return false;
    }
    if (ax) {
        const char *a = json_str(ax);
        if (!a || strlen(a) != 1 || a[0] < 'x' || a[0] > 'z') {
            snprintf(err, errlen, "along.axis is \"x\", \"y\" or \"z\"");
            return false;
        }
        t->along = BCT_AXIS, t->axis = a[0] - 'x';
    } else if (dir) {
        char derr[200];
        if (!direction_from_json(dir, t->dir, derr, sizeof derr)) {
            snprintf(err, errlen, "along.direction: %s", derr);
            return false;
        }
        if (!org || !read_point_mm(org, t->origin)) {
            snprintf(err, errlen, "along.direction needs origin_mm [x, y, z]: the point where the coordinate is 0 (never assumed)");
            return false;
        }
        t->along = BCT_DIRECTION;
    } else {
        size_t np = json_len(pl);
        if (!pl || pl->type != JSON_ARRAY || np < 2 || np > BCT_MAX_POINTS) {
            snprintf(err, errlen, "along.polyline_mm needs 2 to %d vertices [x, y, z] in mm", BCT_MAX_POINTS);
            return false;
        }
        t->along = BCT_POLYLINE;
        t->npoly = (int)np;
        t->poly = malloc(3 * np * sizeof *t->poly), t->arc = malloc(np * sizeof *t->arc);
        if (!t->poly || !t->arc) {
            bctable_free(t);
            snprintf(err, errlen, "out of memory");
            return false;
        }
        for (size_t i = 0; i < np; i++) {
            if (!read_point_mm(json_at(pl, i), t->poly + 3 * i)) {
                bctable_free(t);
                snprintf(err, errlen, "polyline_mm[%zu] is not a finite point [x, y, z]", i);
                return false;
            }
            if (i == 0) {
                t->arc[0] = 0;
                continue;
            }
            const double *p = t->poly + 3 * (i - 1), *q = t->poly + 3 * i;
            double L = sqrt((q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1]) + (q[2] - p[2]) * (q[2] - p[2]));
            if (!(L > 1e-12)) {
                bctable_free(t);
                snprintf(err, errlen, "polyline_mm[%zu] repeats the vertex before it: every segment needs a length", i);
                return false;
            }
            t->arc[i] = t->arc[i - 1] + L;
        }
    }
    /* the points */
    const JsonValue *at = json_get(tab, "at_mm"), *vals = json_get(tab, "values");
    size_t n = json_len(at);
    if (!at || at->type != JSON_ARRAY || !vals || vals->type != JSON_ARRAY || n < 2 || n > BCT_MAX_POINTS || json_len(vals) != n) {
        bctable_free(t);
        snprintf(err, errlen, "a table needs at_mm and values of the same length, 2 to %d points (got %zu and %zu)", BCT_MAX_POINTS, json_len(at),
                 json_len(vals));
        return false;
    }
    t->n = (int)n;
    t->at = malloc(n * sizeof *t->at), t->v = malloc(n * sizeof *t->v);
    if (!t->at || !t->v) {
        bctable_free(t);
        snprintf(err, errlen, "out of memory");
        return false;
    }
    for (size_t i = 0; i < n; i++) {
        const JsonValue *a = json_at(at, i), *w = json_at(vals, i);
        if (!a || a->type != JSON_NUMBER || !isfinite(a->u.number) || !w || w->type != JSON_NUMBER || !isfinite(w->u.number)) {
            bctable_free(t);
            snprintf(err, errlen, "table point %zu is not a pair of finite numbers", i);
            return false;
        }
        t->at[i] = 1e-3 * a->u.number;
        if (i > 0 && !(t->at[i] > t->at[i - 1])) {
            bctable_free(t);
            snprintf(err, errlen, "at_mm must increase strictly (%g mm follows %g mm)", a->u.number, 1e3 * t->at[i - 1]);
            return false;
        }
        if (!unit_to_si(w->u.number, unit, (Dimension)dim, &t->v[i], uerr, sizeof uerr)) {
            bctable_free(t);
            snprintf(err, errlen, "table value %zu: %s", i, uerr);
            return false;
        }
    }
    return true;
}

void bctable_bind(BcTable *t, const Body *b) {
    if (!t->body_frame || !b) return;
    memcpy(t->R, b->place.R, sizeof t->R);
    memcpy(t->t, b->place.t, sizeof t->t);
}

static void to_frame(const BcTable *t, const double x[3], double y[3]) {
    if (!t->body_frame) {
        memcpy(y, x, 3 * sizeof(double));
        return;
    }
    double d[3] = {x[0] - t->t[0], x[1] - t->t[1], x[2] - t->t[2]};
    for (int k = 0; k < 3; k++) y[k] = t->R[k] * d[0] + t->R[3 + k] * d[1] + t->R[6 + k] * d[2]; /* R^T d */
}

/* the squared distance from y to segment j of the polyline; *u the coordinate along the segment's line, *uc it clamped
 * to the segment */
static double segment_d2(const BcTable *t, int j, const double y[3], double *u_out, double *uc_out) {
    const double *p = t->poly + 3 * j, *q = t->poly + 3 * (j + 1);
    double L = t->arc[j + 1] - t->arc[j], d[3] = {(q[0] - p[0]) / L, (q[1] - p[1]) / L, (q[2] - p[2]) / L};
    double u = (y[0] - p[0]) * d[0] + (y[1] - p[1]) * d[1] + (y[2] - p[2]) * d[2];
    double uc = u < 0 ? 0 : (u > L ? L : u);
    double e[3] = {y[0] - p[0] - uc * d[0], y[1] - p[1] - uc * d[1], y[2] - p[2] - uc * d[2]};
    if (u_out) *u_out = u;
    if (uc_out) *uc_out = uc;
    return e[0] * e[0] + e[1] * e[1] + e[2] * e[2];
}

/* the polyline coordinate and the region it lies in: 2 j for the linear region of segment j (its slab, and before the
 * first or beyond the last vertex the continuation of the end segment), 2 k + 1 where vertex k is the closest point.
 * cand: the segments that can be closest, in increasing order (ncand of them; the candidates of a triangle being
 * integrated, which always hold the closest segment and its ties, so the answer is the full search's bit for bit);
 * NULL: every segment. */
static double polyline_s_among(const BcTable *t, const double y[3], int *region, const int *cand, int ncand) {
    int best = 0, count = cand ? ncand : t->npoly - 1;
    double best_d2 = INFINITY, best_u = 0, best_uc = 0;
    for (int c = 0; c < count; c++) {
        int j = cand ? cand[c] : c;
        double u, uc, d2 = segment_d2(t, j, y, &u, &uc);
        if (d2 < best_d2) best_d2 = d2, best = j, best_u = u, best_uc = uc; /* ties keep the lower segment */
    }
    int last = t->npoly - 2;
    double L = t->arc[best + 1] - t->arc[best];
    if (best == 0 && best_u < 0) {
        if (region) *region = 0;
        return best_u;
    }
    if (best == last && best_u > L) {
        if (region) *region = 2 * last;
        return t->arc[best] + best_u;
    }
    if (best_uc <= 0) {
        if (region) *region = 2 * best + 1;
        return t->arc[best];
    }
    if (best_uc >= L) {
        if (region) *region = 2 * (best + 1) + 1;
        return t->arc[best + 1];
    }
    if (region) *region = 2 * best;
    return t->arc[best] + best_u;
}

static double coordinate_among(const BcTable *t, const double x[3], int *region, const int *cand, int ncand) {
    double y[3];
    to_frame(t, x, y);
    if (region) *region = 0;
    if (t->along == BCT_AXIS) return y[t->axis];
    if (t->along == BCT_DIRECTION)
        return (y[0] - t->origin[0]) * t->dir[0] + (y[1] - t->origin[1]) * t->dir[1] + (y[2] - t->origin[2]) * t->dir[2];
    return polyline_s_among(t, y, region, cand, ncand);
}

static double coordinate(const BcTable *t, const double x[3], int *region) { return coordinate_among(t, x, region, NULL, 0); }

double bctable_coordinate(const BcTable *t, const double x[3]) { return coordinate(t, x, NULL); }

/* the value at s; false outside the range. *interval (optional) the table interval s lies in */
static bool value_at(const BcTable *t, double s, double *v, int *interval) {
    int n = t->n;
    double tol = 1e-9 * (t->at[n - 1] - t->at[0]);
    if (!(s >= t->at[0] - tol && s <= t->at[n - 1] + tol)) return false;
    if (s <= t->at[0]) {
        *v = t->v[0];
        if (interval) *interval = 0;
        return true;
    }
    if (s >= t->at[n - 1]) {
        *v = t->v[n - 1];
        if (interval) *interval = n - 2;
        return true;
    }
    int lo = 0, hi = n - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (t->at[mid] <= s) lo = mid;
        else hi = mid;
    }
    double w = (s - t->at[lo]) / (t->at[hi] - t->at[lo]);
    *v = t->v[lo] + w * (t->v[hi] - t->v[lo]);
    if (interval) *interval = lo;
    return true;
}

bool bctable_eval(const BcTable *t, const double x[3], double *v, double *s_out) {
    double s = coordinate(t, x, NULL);
    if (s_out) *s_out = s;
    return value_at(t, s, v, NULL);
}

JsonValue *bctable_json(const BcTable *t) {
    JsonValue *o = json_object();
    JsonValue *al = json_set_object(o, "along");
    if (t->along == BCT_AXIS) {
        char a[2] = {(char)('x' + t->axis), 0};
        json_set_string(al, "axis", a);
    } else if (t->along == BCT_DIRECTION) {
        json_set(al, "direction", json_vec3(t->dir[0], t->dir[1], t->dir[2]));
        json_set(al, "origin_mm", json_vec3(1e3 * t->origin[0], 1e3 * t->origin[1], 1e3 * t->origin[2]));
    } else {
        json_set_int(al, "polyline_vertices", t->npoly);
        json_set_number(al, "polyline_length_mm", 1e3 * t->arc[t->npoly - 1]);
    }
    json_set_string(al, "frame", t->body_frame ? "body" : "build");
    json_set_int(o, "points", t->n);
    double r[2] = {1e3 * t->at[0], 1e3 * t->at[t->n - 1]};
    json_set(o, "range_mm", json_numbers(r, 2));
    double lo = INFINITY, hi = -INFINITY;
    for (int i = 0; i < t->n; i++) {
        double u;
        char e[64];
        if (unit_from_si(t->v[i], t->unit, (Dimension)t->dim, &u, e, sizeof e)) lo = fmin(lo, u), hi = fmax(hi, u);
    }
    double vr[2] = {lo, hi};
    json_set(o, "value_range", json_numbers(vr, 2));
    json_set_string(o, "unit", t->unit);
    json_set_string(o, "between_points", "linear");
    json_set_string(o, "outside_the_range", "refused, never extrapolated");
    return o;
}

/* ---- integrals over triangles ------------------------------------------------------------------------------------ */

enum { POLY_MAX = 16, SUBDIVIDE_LEVELS = 7 };

typedef struct {
    double p[POLY_MAX][3];
    int n;
} Poly;

/* s(x) = g . x + g0 for a table whose coordinate is linear in the build frame (axis, direction) */
static void linear_coefficients(const BcTable *t, double g[3], double *g0) {
    double d[3] = {0, 0, 0}, off = 0;
    if (t->along == BCT_AXIS) d[t->axis] = 1;
    else {
        memcpy(d, t->dir, sizeof d);
        off = -(t->origin[0] * d[0] + t->origin[1] * d[1] + t->origin[2] * d[2]);
    }
    if (!t->body_frame) {
        memcpy(g, d, sizeof d);
        *g0 = off;
        return;
    }
    /* y = R^T (x - t): d . y = (R d) . x - (R d) . t */
    for (int k = 0; k < 3; k++) g[k] = t->R[3 * k] * d[0] + t->R[3 * k + 1] * d[1] + t->R[3 * k + 2] * d[2];
    *g0 = off - (g[0] * t->t[0] + g[1] * t->t[1] + g[2] * t->t[2]);
}

/* splits a convex polygon at s = level into its parts s <= level and s >= level (a part may be empty) */
static bool split_poly(const Poly *in, const double g[3], double g0, double level, Poly *lo, Poly *hi) {
    lo->n = hi->n = 0;
    for (int i = 0; i < in->n; i++) {
        const double *a = in->p[i], *b = in->p[(i + 1) % in->n];
        double sa = g[0] * a[0] + g[1] * a[1] + g[2] * a[2] + g0 - level, sb = g[0] * b[0] + g[1] * b[1] + g[2] * b[2] + g0 - level;
        if (lo->n >= POLY_MAX - 1 || hi->n >= POLY_MAX - 1) return false;
        if (sa <= 0) memcpy(lo->p[lo->n++], a, 3 * sizeof(double));
        if (sa >= 0) memcpy(hi->p[hi->n++], a, 3 * sizeof(double));
        if ((sa < 0 && sb > 0) || (sa > 0 && sb < 0)) {
            double w = sa / (sa - sb), x[3];
            for (int k = 0; k < 3; k++) x[k] = a[k] + w * (b[k] - a[k]);
            memcpy(lo->p[lo->n++], x, sizeof x);
            memcpy(hi->p[hi->n++], x, sizeof x);
        }
    }
    if (lo->n < 3) lo->n = 0;
    if (hi->n < 3) hi->n = 0;
    return true;
}

typedef struct {
    const BcTable *t[2];
    double c[2];
    double *out;
    double unresolved;
    bool failed;
    char *err;
    size_t errlen;
    const int *cand[2]; /* a polyline table's segments that can be closest to the triangle being integrated, NULL: all */
    int ncand[2];
} IntCtx;

static bool weight_at(IntCtx *c, int k, const double x[3], double *w) {
    if (!c->t[k]) {
        *w = c->c[k];
        return true;
    }
    double s = coordinate_among(c->t[k], x, NULL, c->cand[k], c->ncand[k]);
    if (value_at(c->t[k], s, w, NULL)) return true;
    if (!c->failed)
        snprintf(c->err, c->errlen, "the point (%.6g, %.6g, %.6g) mm of the surface lies at %.6g mm along the table, outside its range [%.6g, %.6g] mm",
                 1e3 * x[0], 1e3 * x[1], 1e3 * x[2], 1e3 * s, 1e3 * c->t[k]->at[0], 1e3 * c->t[k]->at[c->t[k]->n - 1]);
    c->failed = true;
    return false;
}

/* the edge-midpoint rule: exact for quadratics on a triangle, and every integrand here is at most quadratic on a piece */
static void midpoint_rule(IntCtx *c, const double *a, const double *b, const double *p) {
    double u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]}, v[3] = {p[0] - a[0], p[1] - a[1], p[2] - a[2]};
    double n[3] = {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
    double A = 0.5 * sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    if (!(A > 0)) return;
    const double *V[3] = {a, b, p};
    for (int e = 0; e < 3; e++) {
        double m[3], w1, w2;
        for (int k = 0; k < 3; k++) m[k] = 0.5 * (V[e][k] + V[(e + 1) % 3][k]);
        if (!weight_at(c, 0, m, &w1) || !weight_at(c, 1, m, &w2)) return;
        c->out[0] += A / 3 * w1;
        c->out[1] += A / 3 * w1 * w2;
        for (int k = 0; k < 3; k++) c->out[2 + k] += A / 3 * w1 * m[k];
    }
}

/* the region and the table interval of a point along each polyline table, folded into one signature */
static long long signature(IntCtx *c, const double x[3]) {
    long long sig = 0;
    for (int k = 0; k < 2; k++) {
        const BcTable *t = c->t[k];
        if (!t || t->along != BCT_POLYLINE) continue;
        int region = 0, interval = 0;
        double s = coordinate_among(t, x, &region, c->cand[k], c->ncand[k]), v;
        if (!value_at(t, s, &v, &interval)) {
            weight_at(c, k, x, &v); /* records the refusal */
            return -1;
        }
        sig = sig * 1000003LL + (long long)region * 8192 + interval;
    }
    return sig;
}

static void subdivide(IntCtx *c, const double *a, const double *b, const double *p, int level) {
    if (c->failed) return;
    double mab[3], mbc[3], mca[3];
    for (int k = 0; k < 3; k++) mab[k] = 0.5 * (a[k] + b[k]), mbc[k] = 0.5 * (b[k] + p[k]), mca[k] = 0.5 * (p[k] + a[k]);
    const double *pts[6] = {a, b, p, mab, mbc, mca};
    long long s0 = signature(c, a);
    bool same = s0 >= 0;
    for (int i = 1; i < 6 && same; i++) same = signature(c, pts[i]) == s0;
    if (c->failed) return;
    if (same || level >= SUBDIVIDE_LEVELS) {
        if (!same) {
            double u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]}, v[3] = {p[0] - a[0], p[1] - a[1], p[2] - a[2]};
            double n[3] = {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
            c->unresolved += 0.5 * sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        }
        midpoint_rule(c, a, b, p);
        return;
    }
    subdivide(c, a, mab, mca, level + 1);
    subdivide(c, mab, b, mbc, level + 1);
    subdivide(c, mca, mbc, p, level + 1);
    subdivide(c, mab, mbc, mca, level + 1);
}

bool bctable_integrate_triangle(const BcTable *t1, double c1, const BcTable *t2, double c2, const double a[3], const double b[3],
                                const double c[3], double out[5], double *unresolved_area, char *err, size_t errlen) {
    for (int k = 0; k < 5; k++) out[k] = 0;
    IntCtx ctx = {{t1, t2}, {c1, c2}, out, 0, false, err, errlen, {NULL, NULL}, {0, 0}};
    /* A polyline table's candidates for this triangle: a point x of it lies within rho of its centroid y0 (the largest
     * distance to a vertex), so its closest segment j satisfies |x - seg_j| <= d* + rho with d* = min_j |y0 - seg_j|, and
     * |y0 - seg_j| <= d* + 2 rho; every segment within that bound is kept, which holds the closest one and its ties. */
    int *candbuf[2] = {NULL, NULL};
    for (int k = 0; k < 2; k++) {
        const BcTable *t = ctx.t[k];
        if (!t || t->along != BCT_POLYLINE) continue;
        candbuf[k] = malloc((size_t)(t->npoly > 1 ? t->npoly - 1 : 1) * sizeof(int));
        if (!candbuf[k]) {
            free(candbuf[0]);
            snprintf(err, errlen, "out of memory");
            return false;
        }
        double y[3][3], y0[3] = {0, 0, 0}, rho = 0, dmin = INFINITY;
        to_frame(t, a, y[0]), to_frame(t, b, y[1]), to_frame(t, c, y[2]);
        for (int q = 0; q < 3; q++)
            for (int i = 0; i < 3; i++) y0[i] += y[q][i] / 3;
        for (int q = 0; q < 3; q++)
            rho = fmax(rho, sqrt((y[q][0] - y0[0]) * (y[q][0] - y0[0]) + (y[q][1] - y0[1]) * (y[q][1] - y0[1]) + (y[q][2] - y0[2]) * (y[q][2] - y0[2])));
        for (int j = 0; j + 1 < t->npoly; j++) dmin = fmin(dmin, sqrt(segment_d2(t, j, y0, NULL, NULL)));
        double lim = dmin + 2 * rho;
        lim += 1e-9 * (lim + t->arc[t->npoly - 1]); /* round-off */
        int nc = 0;
        for (int j = 0; j + 1 < t->npoly; j++)
            if (sqrt(segment_d2(t, j, y0, NULL, NULL)) <= lim) candbuf[k][nc++] = j;
        ctx.cand[k] = candbuf[k], ctx.ncand[k] = nc;
    }
    /* the pieces between the table points of the tables whose coordinate is linear */
    Poly *pieces = malloc(sizeof(Poly) * 64), *work = NULL;
    int npieces = 1, cap = 64;
    if (!pieces) {
        free(candbuf[0]), free(candbuf[1]);
        snprintf(err, errlen, "out of memory");
        return false;
    }
    pieces[0].n = 3;
    memcpy(pieces[0].p[0], a, 3 * sizeof(double)), memcpy(pieces[0].p[1], b, 3 * sizeof(double)), memcpy(pieces[0].p[2], c, 3 * sizeof(double));
    for (int k = 0; k < 2; k++) {
        const BcTable *t = ctx.t[k];
        if (!t || t->along == BCT_POLYLINE) continue;
        double g[3], g0;
        linear_coefficients(t, g, &g0);
        for (int q = 0; q < 3; q++) { /* a vertex outside the range: the triangle is not covered (it is convex) */
            const double *x = q == 0 ? a : (q == 1 ? b : c);
            double w;
            if (!weight_at(&ctx, k, x, &w)) {
                free(pieces), free(candbuf[0]), free(candbuf[1]);
                return false;
            }
        }
        int nnew = 0, wcap = cap;
        work = malloc(sizeof(Poly) * (size_t)wcap);
        if (!work) {
            free(pieces), free(candbuf[0]), free(candbuf[1]);
            snprintf(err, errlen, "out of memory");
            return false;
        }
        for (int i = 0; i < npieces; i++) {
            Poly rest = pieces[i];
            double smin = INFINITY, smax = -INFINITY;
            for (int q = 0; q < rest.n; q++) {
                double s = g[0] * rest.p[q][0] + g[1] * rest.p[q][1] + g[2] * rest.p[q][2] + g0;
                smin = fmin(smin, s), smax = fmax(smax, s);
            }
            for (int j = 0; j <= t->n; j++) {
                bool last = j == t->n;
                if (!last && !(t->at[j] > smin && t->at[j] < smax)) continue;
                Poly lo, hi;
                if (last) lo = rest, hi.n = 0;
                else if (!split_poly(&rest, g, g0, t->at[j], &lo, &hi)) {
                    free(pieces), free(work), free(candbuf[0]), free(candbuf[1]);
                    snprintf(err, errlen, "internal error: a table piece has too many corners");
                    return false;
                }
                if (lo.n >= 3) {
                    if (nnew == wcap) {
                        wcap *= 2;
                        Poly *nw = realloc(work, sizeof(Poly) * (size_t)wcap);
                        if (!nw) {
                            free(pieces), free(work), free(candbuf[0]), free(candbuf[1]);
                            snprintf(err, errlen, "out of memory");
                            return false;
                        }
                        work = nw;
                    }
                    work[nnew++] = lo;
                }
                rest = hi;
                if (rest.n < 3) break;
            }
        }
        free(pieces);
        pieces = work, npieces = nnew, cap = wcap;
        work = NULL;
    }
    bool poly_table = (t1 && t1->along == BCT_POLYLINE) || (t2 && t2->along == BCT_POLYLINE);
    for (int i = 0; i < npieces && !ctx.failed; i++)
        for (int q = 1; q + 1 < pieces[i].n && !ctx.failed; q++) {
            if (poly_table) subdivide(&ctx, pieces[i].p[0], pieces[i].p[q], pieces[i].p[q + 1], 0);
            else midpoint_rule(&ctx, pieces[i].p[0], pieces[i].p[q], pieces[i].p[q + 1]);
        }
    free(pieces), free(candbuf[0]), free(candbuf[1]);
    if (unresolved_area) *unresolved_area = ctx.unresolved;
    return !ctx.failed;
}

/* ---- the selection's STL triangles ------------------------------------------------------------------------------- */

bool bcsurface_build(BcSurface *s, const Body *b, const Selection *sel) {
    memset(s, 0, sizeof *s);
    if (!b || !sel || sel->ntri <= 0) return false;
    s->tri = malloc(3 * (size_t)sel->ntri * sizeof *s->tri);
    if (!s->tri) return false;
    for (int i = 0; i < sel->ntri; i++)
        for (int k = 0; k < 3; k++) s->tri[3 * (size_t)i + k] = b->surf.tri[3 * (size_t)sel->tris[i] + k];
    s->ntri = sel->ntri;
    s->body_tri = sel->tris;
    if (!bvh_build(&s->bvh, b->build_v, s->tri, s->ntri)) {
        free(s->tri);
        memset(s, 0, sizeof *s);
        return false;
    }
    s->ready = true;
    return true;
}

void bcsurface_free(BcSurface *s) {
    if (!s) return;
    if (s->ready) bvh_free(&s->bvh);
    free(s->tri);
    memset(s, 0, sizeof *s);
}

void bcsurface_project(const BcSurface *s, const double x[3], double q[3], int *tri) {
    int local = -1;
    double d;
    if (!s->ready || !bvh_closest(&s->bvh, x, INFINITY, &local, q, &d)) {
        memcpy(q, x, 3 * sizeof(double));
        if (tri) *tri = -1;
        return;
    }
    if (tri) *tri = local >= 0 ? s->body_tri[local] : -1;
}

void bctable_selection_range(const BcTable *t, const Body *b, const Selection *sel, double *smin, double *smax) {
    *smin = INFINITY, *smax = -INFINITY;
    for (int i = 0; i < sel->ntri; i++)
        for (int k = 0; k < 3; k++) {
            double s = bctable_coordinate(t, b->build_v + 3 * (size_t)b->surf.tri[3 * (size_t)sel->tris[i] + k]);
            *smin = fmin(*smin, s), *smax = fmax(*smax, s);
        }
}

/* ---- a condition's tables ---------------------------------------------------------------------------------------- */

int bc_table_dimension(BcKind kind, int slot) {
    if (slot == 1) return DIM_TEMPERATURE;
    return kind == BC_PRESSURE ? DIM_PRESSURE : (kind == BC_HEAT_FLUX ? DIM_HEAT_FLUX : DIM_HEAT_TRANSFER_COEFFICIENT);
}

bool bc_tables_load(const BoundaryCondition *bc, const Body *b, BcTable t[2], bool has[2], char *err, size_t errlen) {
    has[0] = has[1] = false;
    memset(t, 0, 2 * sizeof *t);
    for (int k = 0; k < 2; k++) {
        if (!bc->table[k]) continue;
        char terr[300];
        if (!bctable_parse(bc->table[k], bc_table_dimension(bc->kind, k), &t[k], terr, sizeof terr)) {
            snprintf(err, errlen, "the %s table of '%s': %s", k ? "ambient" : "value", bc->name, terr);
            bc_tables_free(t, has);
            return false;
        }
        bctable_bind(&t[k], b);
        has[k] = true;
    }
    return true;
}

void bc_tables_free(BcTable t[2], bool has[2]) {
    for (int k = 0; k < 2; k++) {
        if (has[k]) bctable_free(&t[k]);
        has[k] = false;
    }
}

bool bc_stl_integrals(const BoundaryCondition *bc, const Body *b, const Selection *sel, BcStlIntegrals *r, char *err, size_t errlen) {
    memset(r, 0, sizeof *r);
    BcTable t[2];
    bool has[2];
    if (!bc_tables_load(bc, b, t, has, err, errlen)) return false;
    double c1 = bc->magnitude, c2 = bc->kind == BC_CONVECTION ? bc->ambient : 1;
    bool ok = true;
    for (int i = 0; i < sel->ntri && ok; i++) {
        int tri = sel->tris[i];
        const double *a = b->build_v + 3 * (size_t)b->surf.tri[3 * (size_t)tri], *bb = b->build_v + 3 * (size_t)b->surf.tri[3 * (size_t)tri + 1],
                     *c = b->build_v + 3 * (size_t)b->surf.tri[3 * (size_t)tri + 2];
        double out[5], un = 0;
        char terr[300];
        if (!bctable_integrate_triangle(has[0] ? &t[0] : NULL, c1, has[1] ? &t[1] : NULL, c2, a, bb, c, out, &un, terr, sizeof terr)) {
            snprintf(err, errlen, "'%s' on selection '%s': %s", bc->name, sel->name, terr);
            ok = false;
            break;
        }
        r->w1 += out[0];
        r->w1w2 += out[1];
        r->area += b->build_area[tri];
        r->unresolved += un;
        const double *n = b->build_normal + 3 * (size_t)tri;
        for (int k = 0; k < 3; k++) r->force[k] -= out[0] * n[k];
        r->moment[0] -= out[3] * n[2] - out[4] * n[1];
        r->moment[1] -= out[4] * n[0] - out[2] * n[2];
        r->moment[2] -= out[2] * n[1] - out[3] * n[0];
    }
    bc_tables_free(t, has);
    return ok;
}

bool bc_table_in_build_frame(const BoundaryCondition *bc) {
    for (int k = 0; k < 2; k++)
        if (bc->table[k] && !strcmp(json_get_str(json_get(json_get(bc->table[k], "table"), "along"), "frame", "build"), "build")) return true;
    return false;
}
