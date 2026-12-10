/* lpbf_heat.c - the overheating indicator and the stress relief of the LPBF build (see lpbf_heat.h) */
#include "lpbf_heat.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../fem/dense.h"
#include "../fem/hex8.h"
#include "../fem/thermal.h"

/* The solve runs at a plate temperature of T_PLATE with q = Q_UNIT and k = 1, so that a conduction length of a few
 * millimetres is a rise of a few kelvin above a temperature far from 0 K (the thermal solver refuses negative absolute
 * temperatures, and round-off around 0 K could produce one); (T - T_PLATE) k / q is the conduction length in metres. */
#define T_PLATE 300.0
#define Q_UNIT 1000.0

struct LpbfHeat {
    int nn, ne;
    const double *xyz;
    const int *conn;
    int nmat;
    ThermalMaterial *mat;
    double *mat_vals; /* 3 per material, the constant conductivities the tables point at */
    double one;       /* cp and rho tables point at it: steady, so they never enter */
    double tref;      /* the temperature every constant table is given at */
    int *elem_mat;
    unsigned char *fixed;
    double *fixed_T, *T0, *T;
    ThermalSolver *solver;
    ThermalModel model;
    ThermalFace *faces;
    int cap_faces;
};

void lpbf_heat_free(LpbfHeat *h) {
    if (!h) return;
    if (h->solver) thermal_free(h->solver);
    free(h->mat), free(h->mat_vals), free(h->elem_mat), free(h->fixed), free(h->fixed_T), free(h->T0), free(h->T), free(h->faces);
    free(h);
}

int lpbf_hex_face(const double *xyz, const int *conn, int e, int dir) {
    int best = 0;
    double bz = -INFINITY;
    for (int f = 0; f < 6; f++) {
        double z = 0;
        for (int a = 0; a < 4; a++) z += xyz[3 * (size_t)conn[8 * (size_t)e + (size_t)HEX8_FACE_NODES[f][a]] + 2] / 4;
        if (dir < 0) z = -z;
        if (z > bz) bz = z, best = f;
    }
    return best;
}

LpbfHeat *lpbf_heat_new(int nnodes, int nelems, const double *xyz, const int *conn, const double *cond, const unsigned char *fixed,
                        char *err, size_t errlen) {
    LpbfHeat *h = calloc(1, sizeof *h);
    if (!h) goto oom;
    size_t nn = (size_t)nnodes, ne = (size_t)nelems;
    h->nn = nnodes, h->ne = nelems, h->xyz = xyz, h->conn = conn, h->one = 1.0, h->tref = T_PLATE;
    h->elem_mat = malloc((ne ? ne : 1) * sizeof(int));
    h->mat_vals = malloc(3 * (ne + 1) * sizeof(double));
    h->fixed = calloc(nn ? nn : 1, 1);
    h->fixed_T = malloc((nn ? nn : 1) * sizeof(double));
    h->T0 = malloc((nn ? nn : 1) * sizeof(double)), h->T = malloc((nn ? nn : 1) * sizeof(double));
    if (!h->elem_mat || !h->mat_vals || !h->fixed || !h->fixed_T || !h->T0 || !h->T) goto oom;
    for (size_t n = 0; n < nn; n++) h->fixed[n] = fixed && fixed[n], h->fixed_T[n] = T_PLATE, h->T0[n] = h->T[n] = T_PLATE;
    /* one material per distinct triple of conductivity fractions: the part, and each support band */
    h->mat_vals[0] = h->mat_vals[1] = h->mat_vals[2] = 1.0, h->nmat = 1;
    for (size_t e = 0; e < ne; e++) {
        double k[3] = {1, 1, 1};
        if (cond)
            for (int d = 0; d < 3; d++) k[d] = cond[3 * e + (size_t)d];
        if (!(k[0] > 0 && k[1] > 0 && k[2] > 0)) {
            snprintf(err, errlen, "element %zu has a conductivity fraction that is not positive", e);
            lpbf_heat_free(h);
            return NULL;
        }
        int m = -1;
        for (int i = 0; i < h->nmat && m < 0; i++)
            if (h->mat_vals[3 * i] == k[0] && h->mat_vals[3 * i + 1] == k[1] && h->mat_vals[3 * i + 2] == k[2]) m = i;
        if (m < 0) {
            m = h->nmat++;
            for (int d = 0; d < 3; d++) h->mat_vals[3 * m + d] = k[d];
        }
        h->elem_mat[e] = m;
    }
    h->mat = calloc((size_t)h->nmat, sizeof *h->mat);
    if (!h->mat) goto oom;
    for (int i = 0; i < h->nmat; i++) {
        ThermalMaterial *mt = &h->mat[i];
        mt->k = (ThermalTable){1, &h->tref, &h->mat_vals[3 * i]};
        mt->cp = (ThermalTable){1, &h->tref, &h->one};
        mt->rho = (ThermalTable){1, &h->tref, &h->one};
        if (h->mat_vals[3 * i + 1] != h->mat_vals[3 * i] || h->mat_vals[3 * i + 2] != h->mat_vals[3 * i]) {
            mt->k2 = (ThermalTable){1, &h->tref, &h->mat_vals[3 * i + 1]};
            mt->k3 = (ThermalTable){1, &h->tref, &h->mat_vals[3 * i + 2]};
            mt->axes[0] = mt->axes[4] = mt->axes[8] = 1; /* principal directions x, y, z */
        }
    }
    ThermalModel *M = &h->model;
    memset(M, 0, sizeof *M);
    M->nnodes = nnodes, M->nelems = nelems, M->xyz = xyz, M->conn = conn, M->elem_mat = h->elem_mat;
    M->nmat = h->nmat, M->mat = h->mat, M->fixed = h->fixed, M->fixed_T = h->fixed_T;
    ThermalOptions opt;
    memset(&opt, 0, sizeof opt);
    opt.pcg_tol = 1e-12, opt.pcg_max_iter = 100000;
    h->solver = thermal_create(M, &opt, err, errlen);
    if (!h->solver) {
        lpbf_heat_free(h);
        return NULL;
    }
    return h;
oom:
    snprintf(err, errlen, "out of memory for the heat-conduction check of %d elements", nelems);
    lpbf_heat_free(h);
    return NULL;
}

bool lpbf_heat_solve(LpbfHeat *h, const unsigned char *active, int n, const int *elem, const unsigned char *face, double *face_T,
                     double *face_area, char *err, size_t errlen) {
    if (n <= 0) {
        snprintf(err, errlen, "no heated face");
        return false;
    }
    if (n > h->cap_faces) {
        ThermalFace *f = realloc(h->faces, (size_t)n * sizeof *f);
        if (!f) {
            snprintf(err, errlen, "out of memory for the heated faces");
            return false;
        }
        h->faces = f, h->cap_faces = n;
    }
    for (int i = 0; i < n; i++) {
        h->faces[i] = (ThermalFace){elem[i], face[i], THERMAL_FLUX, Q_UNIT, T_PLATE};
    }
    ThermalModel M = h->model;
    M.active = active, M.nfaces = n, M.faces = h->faces;
    for (int i = 0; i < h->nn; i++) h->T0[i] = T_PLATE;
    ThermalStepStats st;
    if (!thermal_step(h->solver, &M, h->T0, h->T, 0.0, 0.0, &st, err, errlen)) return false;
    for (int i = 0; i < n; i++) {
        const int *cn = h->conn + 8 * (size_t)elem[i];
        if (face_T) {
            double t = 0;
            for (int a = 0; a < 4; a++) t += h->T[cn[HEX8_FACE_NODES[face[i]][a]]] / 4;
            face_T[i] = (t - T_PLATE) / Q_UNIT; /* k = 1: the conduction length in metres */
        }
        if (face_area) {
            double X[8][3], fe[24], nrm[3], t0[3] = {0, 0, 0};
            for (int a = 0; a < 8; a++)
                for (int k = 0; k < 3; k++) X[a][k] = h->xyz[3 * (size_t)cn[a] + (size_t)k];
            hex8_face_load(X, face[i], t0, fe, &face_area[i], nrm);
        }
    }
    /* the nodal field as conduction lengths too */
    for (int i = 0; i < h->nn; i++) h->T[i] = (h->T[i] - T_PLATE) / Q_UNIT;
    return true;
}

const double *lpbf_heat_T(const LpbfHeat *h) { return h->T; }

double lpbf_relief_cap(double yield_at_T, double E, double E_at_T) {
    return E_at_T > 0 ? yield_at_T * E / E_at_T : yield_at_T;
}

static double gauss_vm_max(const LpbfModel *m, const LpbfMesh *mesh, const unsigned char *count) {
    const double *s = lpbf_stress(m);
    const unsigned char *act = lpbf_active(m);
    double peak = 0;
    for (int e = 0; e < mesh->nelems; e++) {
        if (!act[e] || (count && !count[e])) continue;
        for (int g = 0; g < 8; g++) peak = fmax(peak, von_mises(s + 48 * (size_t)e + 6 * (size_t)g));
    }
    return peak;
}

bool lpbf_stress_relief(LpbfModel *m, const LpbfMesh *mesh, double cap, double build_yield, double build_hardening, int build_max_newton,
                        double build_tol, int max_newton, double tol, const unsigned char *count, LpbfReliefStats *st,
                        char *err, size_t errlen) {
    memset(st, 0, sizeof *st);
    st->cap = cap;
    if (!(cap > 0)) {
        snprintf(err, errlen, "the stress-relief cap must be a positive stress");
        return false;
    }
    size_t nn = (size_t)mesh->nnodes, ne = (size_t)mesh->nelems;
    double *u0 = malloc(3 * (nn ? nn : 1) * sizeof(double)), *a0 = malloc((ne ? ne : 1) * sizeof(double)),
           *a1 = malloc((ne ? ne : 1) * sizeof(double));
    if (!u0 || !a0 || !a1) {
        free(u0), free(a0), free(a1);
        snprintf(err, errlen, "out of memory for the stress relief");
        return false;
    }
    memcpy(u0, lpbf_u(m), 3 * nn * sizeof(double));
    st->peak_vm_before = gauss_vm_max(m, mesh, count);
    int it0 = lpbf_newton_iterations(m);
    /* perfectly plastic at the cap: the hardening is zero, so the plastic strain the build carries does not move the
     * cap; the treatment's own flow is the difference of the equivalent plastic strain before and after */
    lpbf_set_plasticity(m, cap, 0.0, max_newton, tol);
    lpbf_plastic_strain(m, a0);
    bool ok = lpbf_strain(m, NULL, 0, (const double[3]){0, 0, 0}, err, errlen);
    if (ok) {
        lpbf_plastic_strain(m, a1);
        st->peak_vm_after = gauss_vm_max(m, mesh, count);
        st->newton_iterations = lpbf_newton_iterations(m) - it0;
        st->equilibrium_error = lpbf_equilibrium_error(m);
        const unsigned char *act = lpbf_active(m);
        const double *u = lpbf_u(m);
        double vol = 0, vflow = 0;
        for (size_t e = 0; e < ne; e++) {
            if (!act[e] || (count && !count[e])) continue;
            double X[8][3];
            for (int a = 0; a < 8; a++)
                for (int k = 0; k < 3; k++) X[a][k] = mesh->xyz[3 * (size_t)mesh->conn[8 * e + (size_t)a] + (size_t)k];
            double v = hex8_volume(X), d = a1[e] - a0[e];
            vol += v;
            if (d > 0) vflow += v;
            st->peak_relaxation_strain = fmax(st->peak_relaxation_strain, d);
            for (int a = 0; a < 8; a++) {
                size_t q = (size_t)mesh->conn[8 * e + (size_t)a];
                double dx = u[3 * q] - u0[3 * q], dy = u[3 * q + 1] - u0[3 * q + 1], dz = u[3 * q + 2] - u0[3 * q + 2];
                st->max_du = fmax(st->max_du, sqrt(dx * dx + dy * dy + dz * dz));
            }
        }
        st->relaxed_volume_fraction = vol > 0 ? vflow / vol : 0;
    }
    /* the build's own plasticity again (elastic when it had none) for the cut and the support removal */
    lpbf_set_plasticity(m, build_yield > 0 ? build_yield : 0.0, build_hardening, build_max_newton, build_tol);
    free(u0), free(a0), free(a1);
    return ok;
}
