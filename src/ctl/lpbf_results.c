/* lpbf_results.c - the inherent-strain library, element tensors, principal stresses and distortion metrics of an LPBF
 * build, and the best-fit alignment of its distortion (see lpbf_results.h, docs/contracts/lpbf-build.md sections 15 and 20) */
#include "lpbf_results.h"

#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <string.h>

#include "../fem/dense.h"

extern const char OPENPHYSICS_LPBF_STRAINS[];
extern const size_t OPENPHYSICS_LPBF_STRAINS_len;

static JsonValue *g_lib;
static char g_lib_err[300];
static pthread_once_t g_once = PTHREAD_ONCE_INIT;

static void lib_init(void) {
    JsonError je;
    g_lib = json_parse(OPENPHYSICS_LPBF_STRAINS, OPENPHYSICS_LPBF_STRAINS_len, NULL, &je);
    if (!g_lib) {
        snprintf(g_lib_err, sizeof g_lib_err, "lpbf_strains.json: %s (line %d, column %d)", je.message, je.line, je.column);
        return;
    }
    const JsonValue *st = json_get(g_lib, "strains");
    if (!st || st->type != JSON_ARRAY) {
        snprintf(g_lib_err, sizeof g_lib_err, "lpbf_strains.json has no \"strains\" array");
        json_free(g_lib), g_lib = NULL;
        return;
    }
    /* every entry carries three numbers, a provenance, a source record and where it applies */
    for (size_t i = 0; i < json_len(st); i++) {
        const JsonValue *e = json_at(st, i);
        const char *need[] = {"id", "provenance", "record", "applies_to"};
        for (size_t k = 0; k < sizeof need / sizeof need[0]; k++)
            if (!json_get_str(e, need[k], NULL)) {
                snprintf(g_lib_err, sizeof g_lib_err, "lpbf_strains.json entry %zu lacks %s", i, need[k]);
                json_free(g_lib), g_lib = NULL;
                return;
            }
        const char *comp[] = {"exx", "eyy", "ezz"};
        for (int k = 0; k < 3; k++) {
            const JsonValue *v = json_get(e, comp[k]);
            if (!v || v->type != JSON_NUMBER) {
                snprintf(g_lib_err, sizeof g_lib_err, "lpbf_strains.json entry %zu lacks the number %s", i, comp[k]);
                json_free(g_lib), g_lib = NULL;
                return;
            }
        }
    }
}

const JsonValue *lpbf_strain_library(char *err, size_t errlen) {
    pthread_once(&g_once, lib_init);
    if (!g_lib && err) snprintf(err, errlen, "%s", g_lib_err);
    return g_lib;
}

const JsonValue *lpbf_strain_entry(const char *id) {
    const JsonValue *lib = lpbf_strain_library(NULL, 0);
    const JsonValue *st = json_get(lib, "strains");
    for (size_t i = 0; id && i < json_len(st); i++)
        if (!strcmp(json_get_str(json_at(st, i), "id", ""), id)) return json_at(st, i);
    return NULL;
}

void lpbf_strain_ids(char *out, size_t outlen) {
    if (!outlen) return;
    out[0] = 0;
    const JsonValue *st = json_get(lpbf_strain_library(NULL, 0), "strains");
    size_t used = 0;
    for (size_t i = 0; i < json_len(st) && used < outlen; i++) {
        int n = snprintf(out + used, outlen - used, "%s%s", i ? ", " : "", json_get_str(json_at(st, i), "id", ""));
        if (n < 0) break;
        used += (size_t)n;
    }
}

/* ------------------------------------------------------------------------------------------------ tensors */

void lpbf_principal(const double t[6], double s[3], double dir[9]) {
    double A[9] = {t[0], t[3], t[5], t[3], t[1], t[4], t[5], t[4], t[2]}, w[3], V[9];
    if (!dense_sym_eigen(A, 3, w, V)) { /* n = 3 cannot fail; keep the values defined anyway */
        sym3_eigenvalues(t, s);
        if (dir) memset(dir, 0, 9 * sizeof(double)), dir[0] = dir[4] = dir[8] = 1;
        return;
    }
    /* w ascending, V's columns the vectors: descending order, vectors as rows */
    for (int i = 0; i < 3; i++) {
        s[i] = w[2 - i];
        if (!dir) continue;
        double *r = dir + 3 * i;
        for (int k = 0; k < 3; k++) r[k] = V[3 * k + (2 - i)];
    }
    if (!dir) return;
    for (int i = 0; i < 2; i++) { /* the largest component positive, so the answer does not flip between runs */
        double *r = dir + 3 * i;
        int big = 0;
        for (int k = 1; k < 3; k++)
            if (fabs(r[k]) > fabs(r[big])) big = k;
        if (r[big] < 0)
            for (int k = 0; k < 3; k++) r[k] = -r[k];
    }
    dir[6] = dir[1] * dir[5] - dir[2] * dir[4]; /* right-handed */
    dir[7] = dir[2] * dir[3] - dir[0] * dir[5];
    dir[8] = dir[0] * dir[4] - dir[1] * dir[3];
}

double lpbf_von_mises6(const double t[6]) {
    double a = t[0] - t[1], b = t[1] - t[2], c = t[2] - t[0];
    return sqrt(0.5 * (a * a + b * b + c * c) + 3.0 * (t[3] * t[3] + t[4] * t[4] + t[5] * t[5]));
}

void lpbf_element_tensors(const double *gp, const unsigned char *act, int nelems, double *out6) {
    for (int e = 0; e < nelems; e++) {
        double *o = out6 + 6 * (size_t)e;
        for (int k = 0; k < 6; k++) o[k] = 0;
        if (act && !act[e]) continue;
        for (int g = 0; g < 8; g++)
            for (int k = 0; k < 6; k++) o[k] += gp[48 * (size_t)e + 6 * (size_t)g + (size_t)k] / 8;
    }
}

double lpbf_peak_gauss_von_mises(const double *gp, const unsigned char *act, int nelems, int *elem) {
    return lpbf_peak_gauss_von_mises_in(gp, act, NULL, nelems, elem);
}

double lpbf_peak_gauss_von_mises_in(const double *gp, const unsigned char *act, const unsigned char *keep, int nelems, int *elem) {
    double best = -1;
    int at = -1;
    for (int e = 0; e < nelems; e++) {
        if (act && !act[e]) continue;
        if (keep && !keep[e]) continue;
        for (int g = 0; g < 8; g++) {
            double v = lpbf_von_mises6(gp + 48 * (size_t)e + 6 * (size_t)g);
            if (v > best) best = v, at = e;
        }
    }
    if (elem) *elem = at;
    return at < 0 ? 0 : best;
}

/* ------------------------------------------------------------------------------------------------ distortion */

void lpbf_distortion_measure(int nnodes, const double *xyz, const double *u, const unsigned char *node, LpbfDistortion *d) {
    memset(d, 0, sizeof *d);
    for (int k = 0; k < 3; k++) {
        d->cmin[k] = d->box0[k] = d->box1[k] = INFINITY;
        d->cmax[k] = d->box0[3 + k] = d->box1[3 + k] = -INFINITY;
    }
    d->umax = -1;
    for (int n = 0; n < nnodes; n++) {
        if (node && !node[n]) continue;
        const double *x = xyz + 3 * (size_t)n, *un = u + 3 * (size_t)n;
        d->nodes++;
        double m = sqrt(un[0] * un[0] + un[1] * un[1] + un[2] * un[2]);
        if (m > d->umax) {
            d->umax = m;
            for (int k = 0; k < 3; k++) d->umax_at[k] = x[k], d->umax_vec[k] = un[k];
        }
        for (int k = 0; k < 3; k++) {
            if (un[k] < d->cmin[k]) {
                d->cmin[k] = un[k];
                for (int j = 0; j < 3; j++) d->cmin_at[k][j] = x[j];
            }
            if (un[k] > d->cmax[k]) {
                d->cmax[k] = un[k];
                for (int j = 0; j < 3; j++) d->cmax_at[k][j] = x[j];
            }
            d->box0[k] = fmin(d->box0[k], x[k]), d->box0[3 + k] = fmax(d->box0[3 + k], x[k]);
            d->box1[k] = fmin(d->box1[k], x[k] + un[k]), d->box1[3 + k] = fmax(d->box1[3 + k], x[k] + un[k]);
        }
    }
    d->valid = d->nodes > 0;
    if (!d->valid) d->umax = 0;
    lpbf_best_fit(nnodes, xyz, u, node, &d->fit);
}

static JsonValue *mm3(const double v[3]) { return json_vec3(1e3 * v[0], 1e3 * v[1], 1e3 * v[2]); }

/* ------------------------------------------------------------------------------------------------ best fit */

/* Cyclic Jacobi rotations on a symmetric 4 x 4 matrix, run until no off-diagonal entry is left that would change its two
 * diagonal entries (the test of Numerical Recipes' jacobi), so the vectors carry full precision. A is destroyed; w gets
 * the eigenvalues in no particular order and the columns of V the unit vectors. */
static void jacobi4(double A[4][4], double w[4], double V[4][4]) {
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) V[i][j] = i == j;
    for (int sweep = 0; sweep < 64; sweep++) {
        double off = 0;
        for (int p = 0; p < 3; p++)
            for (int q = p + 1; q < 4; q++) off += fabs(A[p][q]);
        if (off == 0) break;
        for (int p = 0; p < 3; p++)
            for (int q = p + 1; q < 4; q++) {
                double apq = A[p][q], g = 100 * fabs(apq);
                if (apq == 0) continue;
                if (sweep > 3 && fabs(A[p][p]) + g == fabs(A[p][p]) && fabs(A[q][q]) + g == fabs(A[q][q])) {
                    A[p][q] = A[q][p] = 0;
                    continue;
                }
                double h = A[q][q] - A[p][p], t;
                if (fabs(h) + g == fabs(h)) t = apq / h;
                else {
                    double theta = 0.5 * h / apq;
                    t = 1 / (fabs(theta) + sqrt(1 + theta * theta));
                    if (theta < 0) t = -t;
                }
                double c = 1 / sqrt(1 + t * t), s = t * c;
                for (int k = 0; k < 4; k++) { /* A J */
                    double akp = A[k][p], akq = A[k][q];
                    A[k][p] = c * akp - s * akq, A[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < 4; k++) { /* J^T (A J) */
                    double apk = A[p][k], aqk = A[q][k];
                    A[p][k] = c * apk - s * aqk, A[q][k] = s * apk + c * aqk;
                }
                A[p][q] = A[q][p] = 0;
                for (int k = 0; k < 4; k++) {
                    double vkp = V[k][p], vkq = V[k][q];
                    V[k][p] = c * vkp - s * vkq, V[k][q] = s * vkp + c * vkq;
                }
            }
    }
    for (int i = 0; i < 4; i++) w[i] = A[i][i];
}

static void fit_void(LpbfBestFit *f) {
    double nan = NAN;
    f->angle = f->emax = f->erms = nan;
    for (int k = 0; k < 4; k++) f->q[k] = nan;
    for (int k = 0; k < 9; k++) f->R[k] = f->RmI[k] = nan;
    for (int k = 0; k < 3; k++) f->axis[k] = f->ubar[k] = f->emax_at[k] = f->emax_vec[k] = nan;
}

bool lpbf_best_fit(int n, const double *xyz, const double *u, const unsigned char *mask, LpbfBestFit *f) {
    memset(f, 0, sizeof *f);
    /* the centroids, then the second moments and the cross term about them (two passes: no large sums cancel) */
    double sx[3] = {0, 0, 0}, su[3] = {0, 0, 0}, uu = 0;
    for (int i = 0; i < n; i++) {
        if (mask && !mask[i]) continue;
        f->points++;
        for (int k = 0; k < 3; k++) sx[k] += xyz[3 * (size_t)i + (size_t)k], su[k] += u[3 * (size_t)i + (size_t)k];
    }
    if (f->points == 0) {
        for (int k = 0; k < 3; k++) f->xbar[k] = NAN;
        f->rms0 = NAN;
        fit_void(f);
        return false;
    }
    for (int k = 0; k < 3; k++) f->xbar[k] = sx[k] / f->points, f->ubar[k] = su[k] / f->points;
    double S[3][3] = {{0}}, K[3][3] = {{0}}; /* S = sum a a^T, K = sum a (u - ubar)^T */
    for (int i = 0; i < n; i++) {
        if (mask && !mask[i]) continue;
        double a[3], du[3];
        for (int k = 0; k < 3; k++) {
            a[k] = xyz[3 * (size_t)i + (size_t)k] - f->xbar[k];
            du[k] = u[3 * (size_t)i + (size_t)k] - f->ubar[k];
            uu += u[3 * (size_t)i + (size_t)k] * u[3 * (size_t)i + (size_t)k];
        }
        for (int r = 0; r < 3; r++)
            for (int c = 0; c < 3; c++) S[r][c] += a[r] * a[c], K[r][c] += a[r] * du[c];
    }
    f->rms0 = sqrt(uu / f->points);
    /* Horn's matrix of M = S + K, M[j][k] = sum a_j b_k with b = a + u - ubar; S is symmetric, so the antisymmetric
     * entries come from K alone */
    double M[3][3];
    for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++) M[r][c] = S[r][c] + K[r][c];
    double N[4][4] = {
        {M[0][0] + M[1][1] + M[2][2], K[1][2] - K[2][1], K[2][0] - K[0][2], K[0][1] - K[1][0]},
        {K[1][2] - K[2][1], M[0][0] - M[1][1] - M[2][2], M[0][1] + M[1][0], M[2][0] + M[0][2]},
        {K[2][0] - K[0][2], M[0][1] + M[1][0], -M[0][0] + M[1][1] - M[2][2], M[1][2] + M[2][1]},
        {K[0][1] - K[1][0], M[2][0] + M[0][2], M[1][2] + M[2][1], -M[0][0] - M[1][1] + M[2][2]},
    };
    double w[4], V[4][4];
    jacobi4(N, w, V);
    int i1 = 0;
    for (int k = 1; k < 4; k++)
        if (w[k] > w[i1]) i1 = k;
    double l2 = -INFINITY;
    for (int k = 0; k < 4; k++)
        if (k != i1 && w[k] > l2) l2 = w[k];
    f->gap = w[i1] > 0 ? (w[i1] - l2) / w[i1] : 0;
    f->conditioned = f->points >= 3 && f->gap >= LPBF_BEST_FIT_GAP_MIN;
    if (!f->conditioned) {
        fit_void(f);
        return false;
    }
    double q[4], nq = 0;
    for (int k = 0; k < 4; k++) q[k] = V[k][i1], nq += q[k] * q[k];
    nq = sqrt(nq);
    if (q[0] < 0) nq = -nq; /* w >= 0: the rotation by at most pi */
    for (int k = 0; k < 4; k++) f->q[k] = q[k] / nq;
    const double qw = f->q[0], *v = f->q + 1;
    /* R - I = 2 ([v]x^2 + w [v]x), with [v]x^2 = v v^T - |v|^2 I */
    double vv = v[0] * v[0] + v[1] * v[1] + v[2] * v[2], X[9] = {0, -v[2], v[1], v[2], 0, -v[0], -v[1], v[0], 0};
    for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++) {
            f->RmI[3 * r + c] = 2 * (v[r] * v[c] - (r == c ? vv : 0) + qw * X[3 * r + c]);
            f->R[3 * r + c] = (r == c) + f->RmI[3 * r + c];
        }
    double nv = sqrt(vv);
    f->angle = 2 * atan2(nv, qw);
    for (int k = 0; k < 3; k++) f->axis[k] = nv > 0 ? v[k] / nv : 0;
    /* what remains */
    double e2 = 0;
    f->emax = -1;
    for (int i = 0; i < n; i++) {
        if (mask && !mask[i]) continue;
        double e[3];
        lpbf_best_fit_form(f, xyz + 3 * (size_t)i, u + 3 * (size_t)i, e);
        double m2 = e[0] * e[0] + e[1] * e[1] + e[2] * e[2];
        e2 += m2;
        if (sqrt(m2) > f->emax) {
            f->emax = sqrt(m2);
            for (int k = 0; k < 3; k++) f->emax_at[k] = xyz[3 * (size_t)i + (size_t)k], f->emax_vec[k] = e[k];
        }
    }
    f->erms = sqrt(e2 / f->points);
    return true;
}

void lpbf_best_fit_form(const LpbfBestFit *f, const double x[3], const double u[3], double e[3]) {
    /* r = u - ubar - (R - I)(x - xbar), the measured point minus the fitted one; e = R^T r = r + (R - I)^T r */
    double a[3] = {x[0] - f->xbar[0], x[1] - f->xbar[1], x[2] - f->xbar[2]}, r[3];
    for (int k = 0; k < 3; k++) r[k] = u[k] - f->ubar[k] - (f->RmI[3 * k] * a[0] + f->RmI[3 * k + 1] * a[1] + f->RmI[3 * k + 2] * a[2]);
    for (int k = 0; k < 3; k++) e[k] = r[k] + (f->RmI[k] * r[0] + f->RmI[3 + k] * r[1] + f->RmI[6 + k] * r[2]);
}

void lpbf_best_fit_why(const LpbfBestFit *f, char *out, size_t outlen) {
    if (f->points < 3)
        snprintf(out, outlen, "the best-fit rotation is undetermined: %d point%s fix no rotation (three or more are needed)", f->points,
                 f->points == 1 ? "" : "s");
    else
        snprintf(out, outlen, "the best-fit rotation is ill-conditioned: the relative eigenvalue gap of Horn's matrix is %.3g, below "
                 "the threshold 1e-6 (the %d points lie within about %.2g of their length of a straight line, about which the "
                 "rotation is undetermined)", f->gap, f->points, 0.5 * sqrt(f->gap > 0 ? f->gap : 0));
}

JsonValue *lpbf_best_fit_json(const LpbfBestFit *f, const char *count_key) {
    JsonValue *o = json_object();
    json_set_bool(o, "conditioned", f->conditioned);
    json_set_int(o, count_key ? count_key : "points", f->points);
    if (f->conditioned) {
        json_set_number(o, "max_deviation_mm", 1e3 * f->emax);
        json_set(o, "max_at_mm", mm3(f->emax_at));
        json_set(o, "max_vector_mm", mm3(f->emax_vec));
        json_set_number(o, "rms_deviation_mm", 1e3 * f->erms);
        json_set_number(o, "rms_before_alignment_mm", 1e3 * f->rms0);
        json_set_number(o, "rotation_angle_rad", f->angle);
        json_set(o, "rotation_axis", json_vec3(f->axis[0], f->axis[1], f->axis[2]));
        json_set(o, "about_mm", mm3(f->xbar));
        json_set(o, "centroid_translation_mm", mm3(f->ubar));
    } else {
        char why[300];
        lpbf_best_fit_why(f, why, sizeof why);
        json_set_string(o, "note", why);
        if (f->points > 0) json_set_number(o, "rms_before_alignment_mm", 1e3 * f->rms0);
    }
    json_set_number(o, "eigenvalue_gap_relative", f->gap);
    json_set_number(o, "eigenvalue_gap_threshold", LPBF_BEST_FIT_GAP_MIN);
    json_set_string(o, "definition", "the least-squares rigid motion (Horn's quaternion method, every point weighted alike) of these points "
                                     "onto their displaced positions; max_ and rms_deviation_mm are what remains after it, the form "
                                     "deviation, in the design frame; the rotation turns about about_mm, the centroid, in the frame of "
                                     "the raw numbers, and centroid_translation_mm is the centroid's displacement; below the eigenvalue "
                                     "gap threshold the rotation is ill-conditioned and none is given (docs/contracts/lpbf-build.md "
                                     "section 20)");
    return o;
}

JsonValue *lpbf_distortion_json(const LpbfDistortion *d, const char *state, const char *frame) {
    JsonValue *o = json_object();
    json_set_string(o, "state", state);
    json_set_string(o, "frame", frame);
    json_set_int(o, "nodes", d->nodes);
    if (!d->valid) return o;
    JsonValue *mx = json_set_object(o, "max_displacement");
    json_set_number(mx, "magnitude_mm", 1e3 * d->umax);
    json_set(mx, "at_mm", mm3(d->umax_at));
    json_set(mx, "vector_mm", mm3(d->umax_vec));
    static const char *const AX[3] = {"x", "y", "z"};
    JsonValue *ax = json_set_object(o, "per_axis");
    for (int k = 0; k < 3; k++) {
        JsonValue *a = json_set_object(ax, AX[k]);
        json_set_number(a, "min_mm", 1e3 * d->cmin[k]);
        json_set(a, "min_at_mm", mm3(d->cmin_at[k]));
        json_set_number(a, "max_mm", 1e3 * d->cmax[k]);
        json_set(a, "max_at_mm", mm3(d->cmax_at[k]));
    }
    JsonValue *bb = json_set_object(o, "bounding_box");
    json_set(bb, "nominal_min_mm", mm3(d->box0));
    json_set(bb, "nominal_max_mm", mm3(d->box0 + 3));
    json_set(bb, "deformed_min_mm", mm3(d->box1));
    json_set(bb, "deformed_max_mm", mm3(d->box1 + 3));
    double ch[3];
    for (int k = 0; k < 3; k++) ch[k] = (d->box1[3 + k] - d->box1[k]) - (d->box0[3 + k] - d->box0[k]);
    json_set(bb, "extent_change_mm", mm3(ch));
    json_set_string(bb, "definition", "the box of the part's nodes at their nominal positions, and at their positions "
                                      "plus the displacement; the change of each extent does not depend on the frame");
    json_set(o, "best_fit", lpbf_best_fit_json(&d->fit, "nodes"));
    return o;
}
