/* shapesens.c - shape sensitivity of linear statics on TET4 and TET10 by the discrete adjoint (shapesens.h) */
#include "shapesens.h"

#include "../common.h"
#include "hex8.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void cross3(const double a[3], const double b[3], double c[3]) {
    double r[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    c[0] = r[0], c[1] = r[1], c[2] = r[2];
}

static double dot3(const double a[3], const double b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

/* ---- element terms ---- */

void tet_stiffness_shape_grad(int type, const double (*X)[3], const double D[6][6], const double *ue, const double *le, double scale, double *g) {
    int n = tet_nodes(type), ng = tet_gauss_count(type);
    double L[TET_MAX_GP][4], w[TET_MAX_GP], dN[TET_MAX_NODES][3], G[TET_MAX_NODES][3], J[3][3];
    tet_gauss_points(type, L, w);
    for (int q = 0; q < ng; q++) {
        tet_shape(type, L[q], NULL, dN);
        double det = tet_jacobian(type, X, (const double (*)[3])dN, J, G);
        /* displacement gradients Gu[i][k] = du_i/dx_k and Gl of the adjoint */
        double Gu[3][3] = {{0}}, Gl[3][3] = {{0}};
        for (int a = 0; a < n; a++)
            for (int i = 0; i < 3; i++)
                for (int k = 0; k < 3; k++) Gu[i][k] += ue[3 * a + i] * G[a][k], Gl[i][k] += le[3 * a + i] * G[a][k];
        /* Voigt strains (engineering shear) and stresses sigma = D eps */
        double eu[6] = {Gu[0][0], Gu[1][1], Gu[2][2], Gu[0][1] + Gu[1][0], Gu[1][2] + Gu[2][1], Gu[2][0] + Gu[0][2]};
        double el[6] = {Gl[0][0], Gl[1][1], Gl[2][2], Gl[0][1] + Gl[1][0], Gl[1][2] + Gl[2][1], Gl[2][0] + Gl[0][2]};
        double su[6], sl[6], W = 0;
        for (int i = 0; i < 6; i++) {
            su[i] = sl[i] = 0;
            for (int j = 0; j < 6; j++) su[i] += D[i][j] * eu[j], sl[i] += D[i][j] * el[j];
        }
        for (int i = 0; i < 6; i++) W += su[i] * el[i];
        double Su[3][3] = {{su[0], su[3], su[5]}, {su[3], su[1], su[4]}, {su[5], su[4], su[2]}};
        double Sl[3][3] = {{sl[0], sl[3], sl[5]}, {sl[3], sl[1], sl[4]}, {sl[5], sl[4], sl[2]}};
        /* E[m][k] = W delta_mk - sigma(u)_im dlambda_i/dx_k - sigma(lambda)_im du_i/dx_k */
        double E[3][3];
        for (int m = 0; m < 3; m++)
            for (int k = 0; k < 3; k++) {
                double s = m == k ? W : 0;
                for (int i = 0; i < 3; i++) s -= Su[i][m] * Gl[i][k] + Sl[i][m] * Gu[i][k];
                E[m][k] = s;
            }
        double f = scale * det * w[q];
        for (int a = 0; a < n; a++)
            for (int k = 0; k < 3; k++) g[3 * a + k] += f * (G[a][0] * E[0][k] + G[a][1] * E[1][k] + G[a][2] * E[2][k]);
    }
}

void tet_body_load_shape_grad(int type, const double (*X)[3], const double b[3], const double *le, double *g) {
    int n = tet_nodes(type), ng = tet_gauss_count(type);
    double L[TET_MAX_GP][4], w[TET_MAX_GP], N[TET_MAX_NODES], dN[TET_MAX_NODES][3], G[TET_MAX_NODES][3], J[3][3];
    tet_gauss_points(type, L, w);
    for (int q = 0; q < ng; q++) {
        tet_shape(type, L[q], N, dN);
        double det = tet_jacobian(type, X, (const double (*)[3])dN, J, G), bl = 0;
        for (int a = 0; a < n; a++) bl += N[a] * (b[0] * le[3 * a] + b[1] * le[3 * a + 1] + b[2] * le[3 * a + 2]);
        double f = det * w[q] * bl;
        for (int a = 0; a < n; a++)
            for (int k = 0; k < 3; k++) g[3 * a + k] += f * G[a][k];
    }
}

/* the face triangle at barycentrics s: shape functions, their derivatives along s1 and s2, the tangents and the area
 * vector, by the formulas of tet_face_shape */
static void face_eval(int nfn, const double (*F)[3], const double s[3], double *N, double *d1, double *d2, double t1[3], double t2[3], double nda[3]) {
    if (nfn == 3) {
        N[0] = s[0], N[1] = s[1], N[2] = s[2];
        d1[0] = -1, d1[1] = 1, d1[2] = 0;
        d2[0] = -1, d2[1] = 0, d2[2] = 1;
    } else {
        for (int i = 0; i < 3; i++) N[i] = s[i] * (2 * s[i] - 1);
        N[3] = 4 * s[0] * s[1], N[4] = 4 * s[1] * s[2], N[5] = 4 * s[2] * s[0];
        d1[0] = -(4 * s[0] - 1), d1[1] = 4 * s[1] - 1, d1[2] = 0, d1[3] = 4 * (s[0] - s[1]), d1[4] = 4 * s[2], d1[5] = -4 * s[2];
        d2[0] = -(4 * s[0] - 1), d2[1] = 0, d2[2] = 4 * s[2] - 1, d2[3] = -4 * s[1], d2[4] = 4 * s[1], d2[5] = 4 * (s[0] - s[2]);
    }
    for (int k = 0; k < 3; k++) t1[k] = t2[k] = 0;
    for (int a = 0; a < nfn; a++)
        for (int k = 0; k < 3; k++) t1[k] += d1[a] * F[a][k], t2[k] += d2[a] * F[a][k];
    cross3(t1, t2, nda);
}

static int face_coords(int type, const double (*X)[3], int face, int *idx, double F[6][3]) {
    int nfn = tet_face_nodes(type, face, idx);
    for (int a = 0; a < nfn; a++) memcpy(F[a], X[idx[a]], sizeof F[a]);
    return nfn;
}

/* d/dX of sum_q w_q phi_q |nda_q|, phi_q = t . lambda(s_q) (or 1 without t) */
void tet_face_traction_shape_grad(int type, const double (*X)[3], int face, const double t[3], const double *le, double *g) {
    int idx[6];
    double F[6][3];
    int nfn = face_coords(type, X, face, idx, F);
    const double (*rule)[4];
    int nq = tet_face_rule(&rule);
    for (int q = 0; q < nq; q++) {
        double N[6], d1[6], d2[6], t1[3], t2[3], nda[3];
        face_eval(nfn, (const double (*)[3])F, rule[q], N, d1, d2, t1, t2, nda);
        double dA = sqrt(dot3(nda, nda)), w = 0.5 * rule[q][3], phi = 1;
        if (!(dA > 0)) continue;
        if (t && le) {
            phi = 0;
            for (int c = 0; c < nfn; c++) phi += N[c] * (t[0] * le[3 * idx[c]] + t[1] * le[3 * idx[c] + 1] + t[2] * le[3 * idx[c] + 2]);
        }
        double nh[3] = {nda[0] / dA, nda[1] / dA, nda[2] / dA}, a[3], b[3];
        cross3(t2, nh, a); /* d|nda|/dF_c = d1_c (t2 x n) + d2_c (n x t1) */
        cross3(nh, t1, b);
        for (int c = 0; c < nfn; c++)
            for (int k = 0; k < 3; k++) g[3 * idx[c] + k] += w * phi * (d1[c] * a[k] + d2[c] * b[k]);
    }
}

double tet_face_area_shape_grad(int type, const double (*X)[3], int face, double *g) {
    int idx[6];
    double F[6][3];
    int nfn = face_coords(type, X, face, idx, F);
    const double (*rule)[4];
    int nq = tet_face_rule(&rule);
    double A = 0;
    for (int q = 0; q < nq; q++) {
        double N[6], d1[6], d2[6], t1[3], t2[3], nda[3];
        face_eval(nfn, (const double (*)[3])F, rule[q], N, d1, d2, t1, t2, nda);
        A += 0.5 * rule[q][3] * sqrt(dot3(nda, nda));
    }
    if (g) tet_face_traction_shape_grad(type, X, face, NULL, NULL, g);
    return A;
}

void tet_face_pressure_shape_grad(int type, const double (*X)[3], int face, double p, const double *le, double *g) {
    int idx[6];
    double F[6][3];
    int nfn = face_coords(type, X, face, idx, F);
    const double (*rule)[4];
    int nq = tet_face_rule(&rule);
    for (int q = 0; q < nq; q++) {
        double N[6], d1[6], d2[6], t1[3], t2[3], nda[3], lq[3] = {0, 0, 0};
        face_eval(nfn, (const double (*)[3])F, rule[q], N, d1, d2, t1, t2, nda);
        double w = 0.5 * rule[q][3];
        for (int c = 0; c < nfn; c++)
            for (int k = 0; k < 3; k++) lq[k] += N[c] * le[3 * idx[c] + k];
        /* lambda . (e_k x t2) = e_k . (t2 x lambda); lambda . (t1 x e_k) = e_k . (lambda x t1) */
        double a[3], b[3];
        cross3(t2, lq, a);
        cross3(lq, t1, b);
        for (int c = 0; c < nfn; c++)
            for (int k = 0; k < 3; k++) g[3 * idx[c] + k] += -p * w * (d1[c] * a[k] + d2[c] * b[k]);
    }
}

void tet_face_turned_pressure(int type, const double (*X)[3], const double (*X0)[3], int face, double p, const double d[3], double *fe) {
    int idx[6], idx0[6];
    double F[6][3], F0[6][3];
    int nfn = face_coords(type, X, face, idx, F);
    face_coords(type, X0, face, idx0, F0);
    memset(fe, 0, 3 * (size_t)tet_nodes(type) * sizeof(double));
    const double (*rule)[4];
    int nq = tet_face_rule(&rule);
    for (int q = 0; q < nq; q++) {
        double N[6], d1[6], d2[6], t1[3], t2[3], nda[3], nda0[3];
        face_eval(nfn, (const double (*)[3])F0, rule[q], N, d1, d2, t1, t2, nda0);
        face_eval(nfn, (const double (*)[3])F, rule[q], N, d1, d2, t1, t2, nda);
        double dA = sqrt(dot3(nda, nda)), dA0 = sqrt(dot3(nda0, nda0)), w = 0.5 * rule[q][3];
        /* t dA = -p ((d - n0) dA + n dA) */
        for (int k = 0; k < 3; k++) {
            double n0 = dA0 > 0 ? nda0[k] / dA0 : 0, tk = -p * ((d[k] - n0) * dA + nda[k]);
            for (int c = 0; c < nfn; c++) fe[3 * idx[c] + k] += N[c] * w * tk;
        }
    }
}

void tet_face_turned_pressure_shape_grad(int type, const double (*X)[3], int face, double p, const double d[3], const double *le, double *g) {
    tet_face_pressure_shape_grad(type, X, face, p, le, g);
    int idx[6];
    double F[6][3];
    int nfn = face_coords(type, X, face, idx, F);
    const double (*rule)[4];
    int nq = tet_face_rule(&rule);
    for (int q = 0; q < nq; q++) { /* the fixed difference -p (d - n0) times the moving area element */
        double N[6], d1[6], d2[6], t1[3], t2[3], nda[3];
        face_eval(nfn, (const double (*)[3])F, rule[q], N, d1, d2, t1, t2, nda);
        double dA = sqrt(dot3(nda, nda)), w = 0.5 * rule[q][3];
        if (!(dA > 0)) continue;
        double nh[3] = {nda[0] / dA, nda[1] / dA, nda[2] / dA}, tq[3], phi = 0, a[3], b[3];
        for (int k = 0; k < 3; k++) tq[k] = -p * (d[k] - nh[k]);
        for (int c = 0; c < nfn; c++) phi += N[c] * (tq[0] * le[3 * idx[c]] + tq[1] * le[3 * idx[c] + 1] + tq[2] * le[3 * idx[c] + 2]);
        cross3(t2, nh, a); /* d|nda|/dF_c = d1_c (t2 x n) + d2_c (n x t1) */
        cross3(nh, t1, b);
        for (int c = 0; c < nfn; c++)
            for (int k = 0; k < 3; k++) g[3 * idx[c] + k] += w * phi * (d1[c] * a[k] + d2[c] * b[k]);
    }
}

double tet_face_flat_area_grad(int type, const double (*X)[3], int face, double *g) {
    int i0 = TET_FACE[face][0], i1 = TET_FACE[face][1], i2 = TET_FACE[face][2];
    double e1[3], e2[3], c[3];
    for (int k = 0; k < 3; k++) e1[k] = X[i1][k] - X[i0][k], e2[k] = X[i2][k] - X[i0][k];
    cross3(e1, e2, c);
    double len = sqrt(dot3(c, c)), A = 0.5 * len;
    (void)type;
    if (g && len > 0) {
        double nh[3] = {c[0] / len, c[1] / len, c[2] / len}, gb[3], gc[3];
        cross3(e2, nh, gb); /* dA/dx1 = (x2 - x0) x n / 2 */
        cross3(nh, e1, gc); /* dA/dx2 = n x (x1 - x0) / 2 */
        for (int k = 0; k < 3; k++) {
            g[3 * i1 + k] += 0.5 * gb[k];
            g[3 * i2 + k] += 0.5 * gc[k];
            g[3 * i0 + k] -= 0.5 * (gb[k] + gc[k]);
        }
    }
    return A;
}

/* ---- the problem ---- */

static void elem_coords(const HexModel *m, const double *xyz, int e, double (*X)[3]) {
    int n = tet_nodes(m->elem_type);
    for (int a = 0; a < n; a++) memcpy(X[a], xyz + 3 * (size_t)m->conn[(size_t)n * e + a], 3 * sizeof(double));
}

static void elem_gather(const HexModel *m, int e, const double *v, double *ve) {
    int n = tet_nodes(m->elem_type);
    for (int a = 0; a < n; a++) memcpy(ve + 3 * a, v + 3 * (size_t)m->conn[(size_t)n * e + a], 3 * sizeof(double));
}

static void elem_scatter(const HexModel *m, int e, const double *ve, double s, double *v) {
    int n = tet_nodes(m->elem_type);
    for (int a = 0; a < n; a++)
        for (int k = 0; k < 3; k++) v[3 * (size_t)m->conn[(size_t)n * e + a] + k] += s * ve[3 * a + k];
}

static void material_D(const HexModel *m, int mi, double D[6][6]) {
    isotropic_D(m->mat[mi].E, m->mat[mi].nu, D);
    if (m->mat_D && m->mat_D[36 * (size_t)mi] != 0)
        for (int a = 0; a < 6; a++)
            for (int b = 0; b < 6; b++) D[a][b] = m->mat_D[36 * (size_t)mi + 6 * (size_t)a + (size_t)b];
}

static bool has_gravity(const ShapeProblem *p) { return p->gravity[0] != 0 || p->gravity[1] != 0 || p->gravity[2] != 0; }

static double load_area(const ShapeProblem *p, const ShapeLoad *ld, const double *xyz, double *g) {
    const HexModel *m = p->m;
    double A = 0, X[TET_MAX_NODES][3], ge[30];
    int n = tet_nodes(m->elem_type);
    for (int f = 0; f < ld->nfaces; f++) {
        elem_coords(m, xyz, ld->elem[f], X);
        if (g) memset(ge, 0, sizeof ge);
        A += tet_face_area_shape_grad(m->elem_type, (const double (*)[3])X, ld->local[f], g ? ge : NULL);
        if (g) elem_scatter(m, ld->elem[f], ge, 1, g);
    }
    (void)n;
    return A;
}

void shape_assemble_loads(const ShapeProblem *p, const double *xyz, double *f, double *split[3]) {
    const HexModel *m = p->m;
    if (!xyz) xyz = m->xyz;
    int type = m->elem_type;
    size_t nn3 = 3 * (size_t)m->nnodes;
    memset(f, 0, nn3 * sizeof(double));
    for (int s = 0; split && s < 3; s++)
        if (split[s]) memset(split[s], 0, nn3 * sizeof(double));
    double X[TET_MAX_NODES][3], X0[TET_MAX_NODES][3], fe[30], area, nrm[3];
    if (has_gravity(p))
        for (int e = 0; e < m->nelems; e++) {
            int mi = m->elem_mat ? m->elem_mat[e] : 0;
            double rho = m->mat[mi].density, b[3] = {rho * p->gravity[0], rho * p->gravity[1], rho * p->gravity[2]};
            elem_coords(m, xyz, e, X);
            tet_body_load(type, (const double (*)[3])X, b, fe);
            elem_scatter(m, e, fe, 1, f);
            if (split && split[2]) elem_scatter(m, e, fe, 1, split[2]);
        }
    for (int l = 0; l < p->nloads; l++) {
        const ShapeLoad *ld = &p->loads[l];
        double t[3] = {ld->value[0], ld->value[1], ld->value[2]};
        if (ld->kind == SHAPE_LOAD_FORCE) {
            double A = load_area(p, ld, xyz, NULL);
            for (int k = 0; k < 3; k++) t[k] = A > 0 ? ld->value[k] / A : 0;
        }
        double *part = split ? split[ld->kind == SHAPE_LOAD_FORCE ? 1 : 0] : NULL;
        for (int q = 0; q < ld->nfaces; q++) {
            elem_coords(m, xyz, ld->elem[q], X);
            if (ld->kind == SHAPE_LOAD_PRESSURE && ld->dir) { /* applied along dir at the model's coordinates, turning with the face */
                elem_coords(m, m->xyz, ld->elem[q], X0);
                tet_face_turned_pressure(type, (const double (*)[3])X, (const double (*)[3])X0, ld->local[q], ld->value[0], ld->dir + 3 * (size_t)q, fe);
            } else if (ld->kind == SHAPE_LOAD_PRESSURE) {
                tet_face_pressure(type, (const double (*)[3])X, ld->local[q], ld->value[0], fe, &area);
            } else {
                tet_face_load(type, (const double (*)[3])X, ld->local[q], t, fe, &area, nrm);
            }
            elem_scatter(m, ld->elem[q], fe, 1, f);
            if (part) elem_scatter(m, ld->elem[q], fe, 1, part);
        }
    }
}

bool shape_load_grad(const ShapeProblem *p, const double *lam, double *g) {
    const HexModel *m = p->m;
    int type = m->elem_type;
    size_t nn3 = 3 * (size_t)m->nnodes;
    double X[TET_MAX_NODES][3], le[30], ge[30], fe[30], area, nrm[3];
    if (has_gravity(p))
        for (int e = 0; e < m->nelems; e++) {
            int mi = m->elem_mat ? m->elem_mat[e] : 0;
            double rho = m->mat[mi].density, b[3] = {rho * p->gravity[0], rho * p->gravity[1], rho * p->gravity[2]};
            elem_coords(m, m->xyz, e, X);
            elem_gather(m, e, lam, le);
            memset(ge, 0, sizeof ge);
            tet_body_load_shape_grad(type, (const double (*)[3])X, b, le, ge);
            elem_scatter(m, e, ge, 1, g);
        }
    for (int l = 0; l < p->nloads; l++) {
        const ShapeLoad *ld = &p->loads[l];
        if (ld->kind == SHAPE_LOAD_FORCE) {
            /* lam^T f = S / A: S = sum of the faces' integrals of F . lambda, A their area; d(S/A) = dS / A - S dA / A^2 */
            double *dA = calloc(nn3, sizeof(double)), *dS = calloc(nn3, sizeof(double)), S = 0;
            if (!dA || !dS) {
                free(dA), free(dS);
                return false;
            }
            double A = load_area(p, ld, m->xyz, dA);
            for (int q = 0; q < ld->nfaces; q++) {
                elem_coords(m, m->xyz, ld->elem[q], X);
                elem_gather(m, ld->elem[q], lam, le);
                tet_face_load(type, (const double (*)[3])X, ld->local[q], ld->value, fe, &area, nrm);
                for (int i = 0; i < 3 * tet_nodes(type); i++) S += le[i] * fe[i];
                memset(ge, 0, sizeof ge);
                tet_face_traction_shape_grad(type, (const double (*)[3])X, ld->local[q], ld->value, le, ge);
                elem_scatter(m, ld->elem[q], ge, 1, dS);
            }
            if (A > 0)
                for (size_t i = 0; i < nn3; i++) g[i] += dS[i] / A - S * dA[i] / (A * A);
            free(dA), free(dS);
            continue;
        }
        for (int q = 0; q < ld->nfaces; q++) {
            elem_coords(m, m->xyz, ld->elem[q], X);
            elem_gather(m, ld->elem[q], lam, le);
            memset(ge, 0, sizeof ge);
            if (ld->kind == SHAPE_LOAD_PRESSURE && ld->dir)
                tet_face_turned_pressure_shape_grad(type, (const double (*)[3])X, ld->local[q], ld->value[0], ld->dir + 3 * (size_t)q, le, ge);
            else if (ld->kind == SHAPE_LOAD_PRESSURE)
                tet_face_pressure_shape_grad(type, (const double (*)[3])X, ld->local[q], ld->value[0], le, ge);
            else
                tet_face_traction_shape_grad(type, (const double (*)[3])X, ld->local[q], ld->value, le, ge);
            elem_scatter(m, ld->elem[q], ge, 1, g);
        }
    }
    return true;
}

void shape_stiffness_grad(const ShapeProblem *p, const double *u, const double *lam, double scale, double *g) {
    const HexModel *m = p->m;
    int type = m->elem_type;
    double X[TET_MAX_NODES][3], ue[30], le[30], ge[30], D[6][6];
    int dmat = -1;
    for (int e = 0; e < m->nelems; e++) {
        int mi = m->elem_mat ? m->elem_mat[e] : 0;
        if (mi != dmat) material_D(m, mi, D), dmat = mi;
        elem_coords(m, m->xyz, e, X);
        elem_gather(m, e, u, ue);
        elem_gather(m, e, lam, le);
        memset(ge, 0, sizeof ge);
        double sc = m->elem_scale ? m->elem_scale[e] : 1.0;
        tet_stiffness_shape_grad(type, (const double (*)[3])X, (const double (*)[6])D, ue, le, scale * sc, ge);
        elem_scatter(m, e, ge, 1, g);
    }
}

double shape_region_mean(const ShapeProblem *p, const ShapeRegion *r, const double *xyz, const double *u, double *q, double *g) {
    const HexModel *m = p->m;
    if (!xyz) xyz = m->xyz;
    int type = m->elem_type, n = tet_nodes(type);
    double X[TET_MAX_NODES][3], A = 0, S = 0;
    if (q) memset(q, 0, 3 * (size_t)m->nnodes * sizeof(double));
    /* the mean of the face's displacement: corners at 1/3 (TET4), mid-edge nodes at 1/3 (TET10, the corners integrate to 0) */
    for (int pass = 0; pass < 2; pass++) {
        double J = A > 0 ? S / A : 0;
        for (int f = 0; f < r->nfaces; f++) {
            int e = r->elem[f], idx[6], nfn = tet_face_nodes(type, r->local[f], idx);
            elem_coords(m, xyz, e, X);
            double ge[30];
            if (pass) memset(ge, 0, sizeof ge);
            double Af = tet_face_flat_area_grad(type, (const double (*)[3])X, r->local[f], pass && g ? ge : NULL), ub = 0;
            for (int c = 0; c < nfn; c++) {
                double wc = nfn == 3 ? 1.0 / 3 : (c < 3 ? 0 : 1.0 / 3);
                if (wc == 0) continue;
                const double *un = u + 3 * (size_t)m->conn[(size_t)n * e + idx[c]];
                ub += wc * dot3(un, r->dir);
                if (pass && q)
                    for (int k = 0; k < 3; k++) q[3 * (size_t)m->conn[(size_t)n * e + idx[c]] + k] += Af * wc * r->dir[k];
            }
            if (!pass) {
                A += Af, S += Af * ub;
            } else if (g && A > 0) {
                elem_scatter(m, e, ge, (ub - J) / A, g);
            }
        }
        if (pass && q && A > 0)
            for (size_t i = 0; i < 3 * (size_t)m->nnodes; i++) q[i] /= A;
    }
    return A > 0 ? S / A : 0;
}

void shape_result_free(ShapeResult *r) {
    if (!r) return;
    free(r->grad), free(r->lambda);
    r->grad = r->lambda = NULL;
}

bool shape_sensitivity(const ShapeProblem *p, const SolidLoads *L, const SolidOptions *opt, const SolidResult *primary, ShapeObjective obj,
                       const ShapeRegion *region, ShapeResult *out, char *err, size_t errlen) {
    memset(out, 0, sizeof *out);
    const HexModel *m = p->m;
    if (m->elem_type != SOLID_ELEM_TET4 && m->elem_type != SOLID_ELEM_TET10) {
        snprintf(err, errlen, "the shape sensitivity is derived for tetrahedral meshes (TET4, TET10) only");
        return false;
    }
    if (L->eps0 || L->eps0_gp) {
        snprintf(err, errlen, "the shape sensitivity does not derive thermal or initial strains");
        return false;
    }
    if (L->constraints && (L->constraints->nslide || L->constraints->ncouple || L->constraints->ntie)) {
        snprintf(err, errlen, "the shape sensitivity does not derive sliding, coupled or tied conditions");
        return false;
    }
    if (m->nhang) {
        snprintf(err, errlen, "the shape sensitivity does not derive hanging nodes");
        return false;
    }
    size_t nn3 = 3 * (size_t)m->nnodes;
    for (size_t i = 0; L->fixed_value && i < nn3; i++)
        if (L->fixed[i] && L->fixed_value[i] != 0) {
            snprintf(err, errlen, "the shape sensitivity is derived with prescribed displacements of zero only (node %zu has %g m)", i / 3, L->fixed_value[i]);
            return false;
        }
    for (int k = 0; k < 3; k++)
        if (L->gravity[k] != p->gravity[k]) {
            snprintf(err, errlen, "the problem's gravity differs from the solve's");
            return false;
        }
    if (obj == SHAPE_OBJ_DISPLACEMENT && (!region || region->nfaces <= 0)) {
        snprintf(err, errlen, "the displacement objective needs a selection with mesh faces");
        return false;
    }
    double *f = malloc(nn3 * sizeof(double)), *sp[3] = {malloc(nn3 * sizeof(double)), malloc(nn3 * sizeof(double)), malloc(nn3 * sizeof(double))};
    double *gl = calloc(nn3, sizeof(double)), *q = NULL;
    out->grad = calloc(nn3, sizeof(double));
    out->lambda = malloc(nn3 * sizeof(double));
    bool ok = f && sp[0] && sp[1] && sp[2] && gl && out->grad && out->lambda;
    if (!ok) snprintf(err, errlen, "out of memory for the shape sensitivity");
    const double *u = primary->u;
    if (ok) {
        shape_assemble_loads(p, NULL, f, sp);
        /* the definitions against the loads the solve applied (gravity is applied by the solver itself) */
        double dmax = 0, fmax_ = 0;
        for (size_t i = 0; i < nn3; i++) {
            double given = L->nodal_force ? L->nodal_force[i] : 0;
            dmax = fmax(dmax, fabs(sp[0][i] + sp[1][i] - given));
            fmax_ = fmax(fmax_, fabs(given));
        }
        out->load_deviation = fmax_ > 0 ? dmax / fmax_ : dmax;
    }
    double t0 = now_seconds();
    if (ok && obj == SHAPE_OBJ_COMPLIANCE) {
        double J = 0;
        for (size_t i = 0; i < nn3; i++) J += f[i] * u[i];
        out->J = J;
        memcpy(out->lambda, u, nn3 * sizeof(double));
        out->seconds_adjoint = 0;
        t0 = now_seconds();
        ok = shape_load_grad(p, u, gl);
        if (!ok) snprintf(err, errlen, "out of memory for the shape sensitivity");
        if (ok) {
            for (size_t i = 0; i < nn3; i++) out->grad[i] = 2 * gl[i];
            shape_stiffness_grad(p, u, u, -1, out->grad);
        }
    } else if (ok) {
        q = malloc(nn3 * sizeof(double));
        ok = q != NULL;
        if (!ok) snprintf(err, errlen, "out of memory for the shape sensitivity");
        if (ok) {
            out->J = shape_region_mean(p, region, NULL, u, q, out->grad);
            SolidLoads La = {L->fixed, NULL, q, NULL, {0, 0, 0}, NULL};
            SolidResult ar;
            memset(&ar, 0, sizeof ar);
            double ts = now_seconds();
            ok = solid_solve(m, &La, opt, &ar, err, errlen);
            out->seconds_adjoint = now_seconds() - ts;
            out->adjoint_solved = true;
            out->adjoint_stats = ar.stats;
            if (ok && !ar.stats.converged) {
                snprintf(err, errlen, "the adjoint solve did not converge: relative residual %.3g after %d iterations", ar.stats.rel_residual, ar.stats.iterations);
                ok = false;
            }
            if (ok) memcpy(out->lambda, ar.u, nn3 * sizeof(double));
            solid_result_free(&ar);
        }
        t0 = now_seconds();
        if (ok) {
            ok = shape_load_grad(p, out->lambda, out->grad);
            if (!ok) snprintf(err, errlen, "out of memory for the shape sensitivity");
        }
        if (ok) shape_stiffness_grad(p, u, out->lambda, -1, out->grad);
    }
    if (ok) {
        out->seconds_gradient = now_seconds() - t0;
        /* the self-checks: a translation leaves J alone; a dilation about X0 scales it by the closed form of S3 */
        for (int s = 0; s < 3; s++) {
            double v = 0;
            for (size_t i = 0; i < nn3; i++) v += sp[s][i] * out->lambda[i];
            out->parts[s] = v;
        }
        double x0[3] = {0, 0, 0};
        for (int nd = 0; nd < m->nnodes; nd++)
            for (int k = 0; k < 3; k++) x0[k] += m->xyz[3 * (size_t)nd + k] / m->nnodes;
        double act = 0, tr = 0;
        for (int k = 0; k < 3; k++) {
            double s = 0, sa = 0;
            for (int nd = 0; nd < m->nnodes; nd++) {
                double gk = out->grad[3 * (size_t)nd + k];
                act += gk * (m->xyz[3 * (size_t)nd + k] - x0[k]);
                s += gk, sa += fabs(gk);
            }
            tr = fmax(tr, sa > 0 ? fabs(s) / sa : 0);
        }
        const double *P = out->parts;
        double scale = fabs(P[0]) + fabs(P[1]) + fabs(P[2]);
        out->dilation_expected = obj == SHAPE_OBJ_COMPLIANCE ? -(P[0] + P[1] + P[2]) + 2 * (2 * P[0] + 3 * P[2]) : P[0] - P[1] + 2 * P[2];
        out->dilation_actual = act;
        out->dilation_error = scale > 0 ? fabs(act - out->dilation_expected) / scale : fabs(act);
        out->translation_error = tr;
    }
    free(f), free(sp[0]), free(sp[1]), free(sp[2]), free(gl), free(q);
    if (!ok) shape_result_free(out);
    return ok;
}

/* ---- on the surface ---- */

/* barycentrics of the face nodes: corners, then mid-edge nodes between corners 0-1, 1-2, 2-0 */
static const double FACE_NODE_S[6][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {0.5, 0.5, 0}, {0, 0.5, 0.5}, {0.5, 0, 0.5}};

static void unit(double v[3]) {
    double l = sqrt(dot3(v, v));
    if (l > 0) v[0] /= l, v[1] /= l, v[2] /= l;
}

void shape_face_set_normals(const HexModel *m, int nfaces, const int *face_elem, const unsigned char *face_local, double *normal) {
    int type = m->elem_type, n = tet_nodes(type);
    memset(normal, 0, 3 * (size_t)m->nnodes * sizeof(double));
    for (int f = 0; f < nfaces; f++) {
        double X[TET_MAX_NODES][3], F[6][3];
        int idx[6], e = face_elem[f];
        elem_coords(m, m->xyz, e, X);
        int nfn = face_coords(type, (const double (*)[3])X, face_local[f], idx, F);
        double Af = tet_face_flat_area_grad(type, (const double (*)[3])X, face_local[f], NULL);
        for (int c = 0; c < nfn; c++) {
            double N[6], d1[6], d2[6], t1[3], t2[3], nda[3];
            face_eval(nfn, (const double (*)[3])F, FACE_NODE_S[c], N, d1, d2, t1, t2, nda);
            unit(nda);
            int nd = m->conn[(size_t)n * e + idx[c]];
            for (int k = 0; k < 3; k++) normal[3 * (size_t)nd + k] += Af * nda[k];
        }
    }
    for (int nd = 0; nd < m->nnodes; nd++) unit(normal + 3 * (size_t)nd);
}

void shape_surface_free(ShapeSurface *s) {
    if (!s) return;
    free(s->density), free(s->normal), free(s->kind), free(s->face_density);
    s->density = s->normal = s->face_density = NULL, s->kind = NULL;
}

/* The density on each boundary face, from the nodal gradient alone and locally: a face f takes from each of its nodes c
 * the share A_f / W of the gradient's component along the normal of f's patch at c, where the patch at c is the faces at
 * c whose normals there lie within 30 degrees of f's, W the sum of their areas and n_P their area-weighted mean normal:
 * s_f = sum_c g_c . n_P(c) / W(c, f). A uniform density s0 on flat faces gives back s0 on every face exactly (its
 * consistent nodal vector puts s0 A/3 per face on the corners of TET4 faces and on the mid-edge nodes of TET10 faces,
 * nothing on TET10 corners). Across an edge at right angles the gradient of one patch has no component along another's
 * normal; across a shallower edge the projection takes in a share, the cosine of the angle (S5 (c) records it on a
 * 45-degree line). A node is of kind 2 where two of its faces' normals there lie more than 30 degrees apart, the
 * pairwise test of the patches (amended 2026-11-08: it compared each face with the node's mean normal, which for two
 * faces of like area flags only angles above about 60 degrees). A node's value is the area-weighted mean of its faces'
 * values; on an edge (kind 2) that mixes the patches. */
bool shape_surface_density(const HexModel *m, int nfaces, const int *face_elem, const unsigned char *face_local, const double *g, ShapeSurface *out,
                           char *err, size_t errlen) {
    memset(out, 0, sizeof *out);
    int type = m->elem_type, n = tet_nodes(type), nfn0 = type == SOLID_ELEM_TET10 ? 6 : 3;
    size_t nn = (size_t)m->nnodes, nf = (size_t)(nfaces > 0 ? nfaces : 1);
    out->nnodes = m->nnodes;
    out->nfaces = nfaces;
    out->density = malloc(nn * sizeof(double));
    out->normal = malloc(3 * nn * sizeof(double));
    out->kind = calloc(nn, 1);
    out->face_density = malloc(nf * sizeof(double));
    double *area = malloc(nf * sizeof(double)), *fn = malloc(nf * 18 * sizeof(double)), *wsum = calloc(nn, sizeof(double));
    int *fnode = malloc(nf * 6 * sizeof(int)), *start = calloc(nn + 1, sizeof(int)), *adj = malloc(nf * 6 * sizeof(int)), *fill = NULL;
    bool ok = out->density && out->normal && out->kind && out->face_density && area && fn && wsum && fnode && start && adj;
    if (!ok) {
        snprintf(err, errlen, "out of memory for the surface density");
        goto done;
    }
    shape_face_set_normals(m, nfaces, face_elem, face_local, out->normal);
    const double cedge = cos(30.0 * 3.14159265358979323846 / 180.0);
    for (int f = 0; f < nfaces; f++) {
        double X[TET_MAX_NODES][3], F[6][3];
        int idx[6], e = face_elem[f];
        elem_coords(m, m->xyz, e, X);
        int nfn = face_coords(type, (const double (*)[3])X, face_local[f], idx, F);
        area[f] = tet_face_area_shape_grad(type, (const double (*)[3])X, face_local[f], NULL);
        for (int c = 0; c < nfn; c++) {
            double N[6], d1[6], d2[6], t1[3], t2[3], nda[3];
            face_eval(nfn, (const double (*)[3])F, FACE_NODE_S[c], N, d1, d2, t1, t2, nda);
            unit(nda);
            memcpy(fn + 18 * (size_t)f + 3 * c, nda, sizeof nda);
            int nd = m->conn[(size_t)n * e + idx[c]];
            fnode[6 * f + c] = nd;
            start[nd + 1]++;
        }
    }
    for (size_t i = 0; i < nn; i++) start[i + 1] += start[i];
    fill = malloc((nn + 1) * sizeof(int));
    if (!fill) {
        ok = false;
        snprintf(err, errlen, "out of memory for the surface density");
        goto done;
    }
    memcpy(fill, start, (nn + 1) * sizeof(int));
    for (int f = 0; f < nfaces; f++)
        for (int c = 0; c < nfn0; c++) adj[fill[fnode[6 * f + c]]++] = 6 * f + c; /* face and its local node */
    double integ = 0, psum = 0;
    for (int f = 0; f < nfaces; f++) {
        double sf = 0;
        for (int c = 0; c < nfn0; c++) {
            int nd = fnode[6 * f + c];
            const double *nf_ = fn + 18 * (size_t)f + 3 * c;
            double W = 0, nP[3] = {0, 0, 0};
            for (int q = start[nd]; q < start[nd + 1]; q++) {
                int f2 = adj[q] / 6, c2 = adj[q] % 6;
                const double *n2 = fn + 18 * (size_t)f2 + 3 * c2;
                if (dot3(n2, nf_) < cedge) { /* another patch: two faces at the node more than 30 degrees apart, an edge */
                    out->kind[nd] = 2;
                    continue;
                }
                W += area[f2];
                for (int k = 0; k < 3; k++) nP[k] += area[f2] * n2[k];
            }
            unit(nP);
            if (W > 0) {
                double gn = dot3(g + 3 * (size_t)nd, nP);
                sf += gn / W;
                psum += area[f] * gn / W;
            }
        }
        out->face_density[f] = sf;
        integ += sf * area[f];
    }
    out->integral = integ, out->gn_sum = psum;
    /* nodal values: the area-weighted mean of the faces at the node */
    for (size_t i = 0; i < nn; i++) out->density[i] = 0;
    for (int f = 0; f < nfaces; f++)
        for (int c = 0; c < nfn0; c++) {
            int nd = fnode[6 * f + c];
            out->density[nd] += area[f] * out->face_density[f], wsum[nd] += area[f];
        }
    double inorm = 0, snorm = 0;
    for (size_t i = 0; i < nn; i++) {
        double g2 = dot3(g + 3 * i, g + 3 * i);
        if (wsum[i] > 0) {
            out->density[i] /= wsum[i];
            out->nsurface++;
            if (out->kind[i] != 2) out->kind[i] = 1;
            out->nedge += out->kind[i] == 2;
            snorm += g2;
        } else {
            out->density[i] = NAN;
            inorm += g2;
        }
    }
    out->interior_norm = sqrt(inorm), out->surface_norm = sqrt(snorm);
done:
    free(area), free(fn), free(wsum), free(fnode), free(start), free(adj), free(fill);
    if (!ok) shape_surface_free(out);
    return ok;
}
