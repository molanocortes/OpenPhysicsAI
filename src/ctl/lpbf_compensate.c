#include "lpbf_compensate.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../core/paths.h"
#include "../core/sha256.h"
#include "../fem/hex8.h"
#include "../render/swrender.h"
#include "transient_analysis.h"

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* ------------------------------------------------------------------------------------------- the moved mesh */

/* the smallest ratio, over every element and its eight corners, of the Jacobian determinant of the moved element to that
 * of the nominal one: 1 for a translation, <= 0 for a folded element */
static double min_jacobian_ratio(const ThermalCase *c, const double *xyz0, int *where) {
    double worst = INFINITY;
    *where = -1;
    for (int e = 0; e < c->nelems; e++) {
        double X0[8][3], X[8][3], dN[8][3], J[3][3], dNdx[8][3];
        bool moved = false;
        for (int a = 0; a < 8; a++) {
            size_t n = (size_t)c->conn[8 * (size_t)e + (size_t)a];
            for (int k = 0; k < 3; k++) {
                X0[a][k] = xyz0[3 * n + (size_t)k], X[a][k] = c->xyz[3 * n + (size_t)k];
                moved |= X[a][k] != X0[a][k];
            }
        }
        if (!moved) continue;
        for (int a = 0; a < 8; a++) {
            hex8_shape(HEX8_XI[a][0], HEX8_XI[a][1], HEX8_XI[a][2], NULL, dN);
            double d0 = hex8_jacobian(X0, dN, J, dNdx), d = hex8_jacobian(X, dN, J, dNdx);
            if (d0 > 0 && d / d0 < worst) worst = d / d0, *where = e;
        }
    }
    return isfinite(worst) ? worst : 1.0;
}

/* The pre-deformation off the part: the supports, the kerf and the stub below a cut are not part of the surface, but
 * they are built and their elements share nodes with the part, so they must follow it. A node off the part takes, in its
 * own voxel column, the linear interpolation between the nearest part nodes below and above it; with none below, the part
 * node above it ramped to zero at the plate; with none above, the one below it; in a column without the part, nothing. */
typedef struct Columns {
    int *pnode;      /* the part's nodes sorted by column, then z */
    long long *key;  /* column of each sorted part node */
    int np;
    long long *nodekey; /* column of every node */
} Columns;

/* part node i before j: by column, then by height (a stable merge sort, so no global state under a concurrent job) */
static bool col_before(const Columns *col, const double *xyz0, int i, int j) {
    if (col->nodekey[i] != col->nodekey[j]) return col->nodekey[i] < col->nodekey[j];
    return xyz0[3 * (size_t)i + 2] < xyz0[3 * (size_t)j + 2];
}

static bool columns_build(Columns *col, const ThermalCase *c, const double *xyz0, const unsigned char *is_part) {
    memset(col, 0, sizeof *col);
    size_t nn = (size_t)c->nnodes;
    double lo[2] = {INFINITY, INFINITY};
    for (size_t n = 0; n < nn; n++) lo[0] = fmin(lo[0], xyz0[3 * n]), lo[1] = fmin(lo[1], xyz0[3 * n + 1]);
    col->nodekey = malloc(nn * sizeof(long long));
    col->pnode = malloc(nn * sizeof(int));
    col->key = malloc(nn * sizeof(long long));
    if (!col->nodekey || !col->pnode || !col->key) return false;
    for (size_t n = 0; n < nn; n++) {
        long long i = llround((xyz0[3 * n] - lo[0]) / c->h[0]), j = llround((xyz0[3 * n + 1] - lo[1]) / c->h[1]);
        col->nodekey[n] = i * 4194304LL + j;
        if (is_part[n]) col->pnode[col->np++] = (int)n;
    }
    int *tmp = malloc((col->np ? (size_t)col->np : 1) * sizeof(int)), *src = col->pnode;
    if (!tmp) return false;
    for (int w = 1; w < col->np; w *= 2) {
        for (int s0 = 0; s0 < col->np; s0 += 2 * w) {
            int mid = s0 + w < col->np ? s0 + w : col->np, hi = s0 + 2 * w < col->np ? s0 + 2 * w : col->np, i = s0, j = mid, o = s0;
            while (i < mid && j < hi) tmp[o++] = col_before(col, xyz0, src[j], src[i]) ? src[j++] : src[i++];
            while (i < mid) tmp[o++] = src[i++];
            while (j < hi) tmp[o++] = src[j++];
        }
        int *sw = src;
        src = tmp, tmp = sw;
    }
    col->pnode = src;
    free(tmp);
    for (int i = 0; i < col->np; i++) col->key[i] = col->nodekey[col->pnode[i]];
    return true;
}

static void columns_free(Columns *col) {
    free(col->pnode), free(col->key), free(col->nodekey);
    memset(col, 0, sizeof *col);
}

static void extend_off_part(const ThermalCase *c, const double *xyz0, const unsigned char *is_part, const Columns *col,
                            double zplate, double *m) {
    for (int n = 0; n < c->nnodes; n++) {
        if (is_part[n]) continue;
        double *mn = m + 3 * (size_t)n, z = xyz0[3 * (size_t)n + 2];
        mn[0] = mn[1] = mn[2] = 0;
        long long key = col->nodekey[n];
        int a = 0, b = col->np; /* first part node of the column */
        while (a < b) {
            int mid = (a + b) / 2;
            if (col->key[mid] < key) a = mid + 1;
            else b = mid;
        }
        if (a >= col->np || col->key[a] != key) continue;
        int below = -1, above = -1;
        for (int i = a; i < col->np && col->key[i] == key; i++) {
            int q = col->pnode[i];
            if (xyz0[3 * (size_t)q + 2] <= z) below = q;
            else if (above < 0) above = q;
        }
        if (below >= 0 && above >= 0) {
            double zb = xyz0[3 * (size_t)below + 2], za = xyz0[3 * (size_t)above + 2], t = za > zb ? (z - zb) / (za - zb) : 0;
            for (int k = 0; k < 3; k++) mn[k] = (1 - t) * m[3 * (size_t)below + (size_t)k] + t * m[3 * (size_t)above + (size_t)k];
        } else if (above >= 0) {
            double za = xyz0[3 * (size_t)above + 2], t = za > zplate ? fmax(0.0, (z - zplate) / (za - zplate)) : 0;
            for (int k = 0; k < 3; k++) mn[k] = t * m[3 * (size_t)above + (size_t)k];
        } else if (below >= 0) {
            for (int k = 0; k < 3; k++) mn[k] = m[3 * (size_t)below + (size_t)k];
        }
    }
    /* a hanging node of an adaptive mesh sits on its masters' face and must stay there */
    for (int q = 0; q < c->nhang; q++) {
        double v[3] = {0, 0, 0};
        for (int r = 0; r < c->hang_nmaster[q]; r++)
            for (int k = 0; k < 3; k++) v[k] += c->hang_weight[4 * q + r] * m[3 * (size_t)c->hang_master[4 * q + r] + (size_t)k];
        for (int k = 0; k < 3; k++) m[3 * (size_t)c->hang_node[q] + (size_t)k] = v[k];
    }
}

/* ------------------------------------------------------------------------------------------- pictures */

static bool write_png(const SwImage *im, const char *path) {
    unsigned char *png = NULL;
    size_t len = 0;
    if (!sw_png(im, &png, &len)) return false;
    FILE *f = fopen(path, "wb");
    bool ok = f && fwrite(png, 1, len, f) == len;
    if (f && fclose(f) != 0) ok = false;
    free(png);
    return ok;
}

/* The surface at pos (3 per corner, build frame), coloured by val (per corner, mm) where part[corner] and grey where
 * not, one isometric view, a colour bar and two lines of text. */
static bool render_surface(const StlSoup *s, const double *pos, const double *val, const unsigned char *part, double hi,
                           const char *title, const char *line2, const char *legend, const char *path) {
    enum { W = 1120, H = 700 };
    static const unsigned char BG_TOP[3] = {70, 76, 90}, BG_BOTTOM[3] = {108, 114, 128}, INK[3] = {232, 236, 244};
    static const float GREY[3] = {0.62f, 0.64f, 0.68f};
    double bmin[3] = {INFINITY, INFINITY, INFINITY}, bmax[3] = {-INFINITY, -INFINITY, -INFINITY};
    for (size_t i = 0; i < 3 * s->ntri; i++)
        for (int k = 0; k < 3; k++) bmin[k] = fmin(bmin[k], pos[3 * i + (size_t)k]), bmax[k] = fmax(bmax[k], pos[3 * i + (size_t)k]);
    SwImage big = {0}, img = {0};
    SwCamera cam;
    if (!sw_image_init(&big, 2 * W, 2 * H)) return false;
    sw_clear(&big, BG_TOP, BG_BOTTOM);
    sw_camera_preset(&cam, "iso", bmin, bmax, 30.0, 2 * W, 2 * H);
    if (!(hi > 0)) hi = 1e-6;
    for (size_t t = 0; t < s->ntri; t++) {
        const double *p0 = pos + 9 * t, *p1 = p0 + 3, *p2 = p0 + 6;
        if (part[3 * t] && part[3 * t + 1] && part[3 * t + 2])
            sw_triangle_scalar(&big, &cam, p0, p1, p2, val[3 * t], val[3 * t + 1], val[3 * t + 2], 0.0, hi, SW_CMAP_LAB, true, 1);
        else
            sw_triangle(&big, &cam, p0, p1, p2, GREY, GREY, GREY, true, 2);
    }
    bool ok = sw_image_init(&img, W, H) && sw_downsample(&big, &img);
    sw_image_free(&big);
    if (ok) {
        sw_colorbar(&img, W - 70, 90, 16, H - 180, SW_CMAP_LAB, 0.0, hi, legend, "mm");
        sw_text(&img, 24, 22, 2, title, INK);
        sw_text(&img, 24, 52, 1, line2, INK);
        sw_axes(&img, &cam, 60, H - 60, 36);
        ok = write_png(&img, path);
    }
    sw_image_free(&img);
    return ok;
}

/* The shapes are drawn exaggerated, by a round factor (1, 2 or 5 times a power of ten) that makes the nominal build's
 * largest deviation about 4 % of the part's diagonal, so that a bend of a tenth of a millimetre shows; 1 when it already
 * does. The factor is written on the picture. */
static double exaggeration(const double *B, int nv, double dmax) {
    double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
    for (int v = 0; v < nv; v++)
        for (int k = 0; k < 3; k++) lo[k] = fmin(lo[k], B[3 * (size_t)v + (size_t)k]), hi[k] = fmax(hi[k], B[3 * (size_t)v + (size_t)k]);
    double diag = sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
    if (!(dmax > 0) || !(diag > 0) || 0.04 * diag <= dmax) return 1.0;
    double want = 0.04 * diag / dmax, p = pow(10.0, floor(log10(want))), f = p;
    if (5 * p <= want) f = 5 * p;
    else if (2 * p <= want) f = 2 * p;
    return f;
}

/* ------------------------------------------------------------------------------------------- the loop */

typedef struct Stats {
    double max, rms, max_dz, max_morph; /* m */
    int counted;
} Stats;

LpbfFitGate lpbf_compensate_fit_gate(bool best_fit, const LpbfBestFit *fit, int build, char *code, size_t codelen, char *msg,
                                     size_t msglen) {
    if (msglen) msg[0] = 0;
    if (!best_fit || fit->conditioned) return LPBF_FIT_GO;
    char why[300];
    lpbf_best_fit_why(fit, why, sizeof why);
    if (build == 0) { /* the counted vertices are known only once the first build has found the part's elements */
        if (codelen) snprintf(code, codelen, "PRECONDITION_FAILED");
        snprintf(msg, msglen, "alignment best_fit is refused: %s, over the %d vertices of the part's surface; use alignment "
                 "build_frame (lpbf-build.md section 20)", why, fit->points);
        return LPBF_FIT_REFUSE;
    }
    snprintf(msg, msglen, "the best-fit alignment became ill-conditioned at build %d: %s", build + 1, why);
    return LPBF_FIT_STOP;
}

bool lpbf_compensate_job_run(Job *job, void *data, char *code, size_t codelen, char *err, size_t errlen) {
    LpbfCompensation *cp = data;
    LpbfCase *lc = cp->c;
    ThermalCase *c = &lc->c;
    size_t nn = (size_t)c->nnodes, ne = (size_t)c->nelems;
    double t0 = now_s();
    cp->history = json_array();
    cp->best = -1, cp->builds = 0, cp->converged = false;
    double *xyz0 = malloc(3 * nn * sizeof(double)), *m = calloc(3 * nn, sizeof(double)), *d = calloc(3 * nn, sizeof(double));
    double *m_best = calloc(3 * nn, sizeof(double)), *V = NULL, *B = NULL, *corner_pos = NULL, *corner_val = NULL;
    double *e = calloc(3 * nn, sizeof(double)), *P = NULL, *DV = NULL; /* the form deviation at the nodes; per vertex its
                                                                            * nominal position and deviation (section 20) */
    int *corner = NULL;
    unsigned char *is_part = calloc(nn, 1), *elem_part = calloc(ne, 1), *vpart = NULL, *corner_part = NULL;
    MorphPoint *vloc = NULL, lloc[LPBF_COMP_MAX_LOCATIONS];
    MorphGrid grid = {0};
    Columns col = {0};
    bool ok = xyz0 && m && d && m_best && is_part && elem_part && e;
    cp->triangles_imported = cp->surf.ntri;
    if (ok && cp->refine > 0 && !stl_soup_refine(&cp->surf, cp->refine / cp->scale, 4000000)) {
        snprintf(code, codelen, "RESOURCE_LIMIT");
        snprintf(err, errlen, "refining the STL to %.4g mm edges would take more than four million triangles: give a larger "
                 "compensation.refine_to, or 0 to keep the STL as imported", 1e3 * cp->refine);
        ok = false;
        goto done;
    }
    int nv = ok ? stl_soup_weld(&cp->surf, &V, &corner) : -1;
    if (nv < 0) ok = false;
    if (ok) {
        B = malloc(3 * (size_t)nv * sizeof(double));
        vloc = calloc((size_t)nv, sizeof(MorphPoint));
        vpart = calloc((size_t)nv, 1);
        corner_pos = malloc(9 * cp->surf.ntri * sizeof(double));
        corner_val = malloc(3 * cp->surf.ntri * sizeof(double));
        corner_part = malloc(3 * cp->surf.ntri);
        P = calloc(3 * (size_t)nv, sizeof(double));
        DV = calloc(3 * (size_t)nv, sizeof(double));
        ok = B && vloc && vpart && corner_pos && corner_val && corner_part && P && DV;
    }
    if (!ok) {
        snprintf(code, codelen, "INTERNAL");
        snprintf(err, errlen, "out of memory");
        goto done;
    }
    memcpy(xyz0, c->xyz, 3 * nn * sizeof(double));
    /* The layers of the nominal part. A pre-deformation of more than about half an element moves some element centroids
     * into the next simulation layer, which then builds them a whole lumped layer earlier or later; that makes the map
     * from geometry to distortion jump, and the iteration stalls (lpbf-build.md section 17, the sensitivity runs). */
    lc->layer_xyz = cp->moved_layers ? NULL : xyz0;
    for (int v = 0; v < nv; v++) stl_point_to_build(cp->R, cp->t, cp->scale, V + 3 * (size_t)v, B + 3 * (size_t)v);
    double zplate = INFINITY;
    for (size_t n = 0; n < nn; n++) zplate = fmin(zplate, xyz0[3 * n + 2]);
    bool islands_rule = lc->support_elements > 0 && lc->s.remove_supports;
    double first_max = 0, exag = 1, first_aligned = 0, best_aligned = INFINITY;
    double span = 0.95 / (cp->iterations + 1.0);
    snprintf(cp->stopped, sizeof cp->stopped, "the iteration limit");
    for (int k = 0; k <= cp->iterations; k++) {
        if (job_cancel_requested(job)) {
            snprintf(code, codelen, "CANCELLED");
            snprintf(err, errlen, "cancelled after %d builds", cp->builds);
            ok = false;
            break;
        }
        /* the mesh of the pre-deformed part */
        for (size_t i = 0; i < 3 * nn; i++) c->xyz[i] = xyz0[i] + m[i];
        int worst_elem = -1;
        double jratio = k ? min_jacobian_ratio(c, xyz0, &worst_elem) : 1.0, mfrac = 0;
        for (size_t n = 0; n < nn; n++)
            for (int q = 0; q < 3; q++) mfrac = fmax(mfrac, fabs(m[3 * n + (size_t)q]) / c->h[q]);
        if (jratio < 0.2) {
            int g = worst_elem >= 0 ? c->elem_group[worst_elem] : 0;
            snprintf(cp->stopped, sizeof cp->stopped, "the next pre-deformation would distort an element %s to %.3g of its "
                     "volume at a corner (the limit is 0.2): the part would have to move further than the %s allows",
                     g == 1 ? "of the supports" : g == 3 || g == 5 ? "of the cut" : "of the part", jratio,
                     g == 1 ? "support below it" : g == 3 || g == 5 ? "kerf below it (the stub and the part would overlap)" : "element size");
            break;
        }
        if (islands_rule && mfrac >= 0.45) {
            snprintf(cp->stopped, sizeof cp->stopped, "the next pre-deformation moves a node by %.2f of an element, and the "
                     "support removal finds the part's pieces on the voxel grid, which allows less than 0.45", mfrac);
            break;
        }
        char stage[96];
        snprintf(stage, sizeof stage, k ? "build %d: the part pre-deformed by update %d" : "build %d: the nominal part", k + 1, k);
        job_progress(job, span * k, stage);
        if (!lpbf_build_once(job, lc, true, span * k, span * (k + 1), code, codelen, err, errlen)) {
            ok = false;
            break;
        }
        cp->builds++;
        if (c->noutputs < 1) {
            snprintf(code, codelen, "INTERNAL");
            snprintf(err, errlen, "the build stored no state");
            ok = false;
            break;
        }
        const double *u = c->mech_u + 3 * nn * (size_t)(c->noutputs - 1);
        if (k == 0) {
            /* the part as it leaves the build: its elements (the cut, the supports and the islands are gone), its nodes,
             * where every vertex of its surface and every named location lies in it */
            for (size_t e = 0; e < ne; e++)
                if (c->elem_group[e] == 0) {
                    elem_part[e] = 1;
                    for (int a = 0; a < 8; a++) is_part[c->conn[8 * e + (size_t)a]] = 1;
                }
            if (!morph_grid_init(&grid, c->nnodes, c->nelems, xyz0, c->conn, NULL, elem_part) || !columns_build(&col, c, xyz0, is_part)) {
                snprintf(code, codelen, "INTERNAL");
                snprintf(err, errlen, "out of memory for the vertex search");
                ok = false;
                break;
            }
            for (int v = 0; v < nv; v++) {
                if (!morph_locate(&grid, B + 3 * (size_t)v, 4, &vloc[v])) {
                    snprintf(code, codelen, "PRECONDITION_FAILED");
                    snprintf(err, errlen, "a vertex of the STL lies more than four elements from the mesh: the STL and the "
                             "mesh are not of the same placement");
                    ok = false;
                    break;
                }
                vpart[v] = elem_part[vloc[v].elem];
            }
            for (int l = 0; ok && l < cp->nloc; l++)
                if (!morph_locate(&grid, cp->loc[l].p, 4, &lloc[l])) lloc[l].elem = -1;
            if (!ok) break;
        }
        for (size_t i = 0; i < 3 * nn; i++) d[i] = m[i] + u[i];
        /* the deviation over the part's surface */
        Stats st = {0};
        double sum2 = 0;
        for (int v = 0; v < nv; v++) {
            if (!vpart[v]) continue;
            double *dv = DV + 3 * (size_t)v, mv[3];
            morph_eval(&grid, &vloc[v], d, 3, dv);
            morph_eval(&grid, &vloc[v], m, 3, mv);
            morph_eval(&grid, &vloc[v], xyz0, 3, P + 3 * (size_t)v);
            double mag = sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
            st.max = fmax(st.max, mag), st.max_dz = fmax(st.max_dz, fabs(dv[2]));
            st.max_morph = fmax(st.max_morph, sqrt(mv[0] * mv[0] + mv[1] * mv[1] + mv[2] * mv[2]));
            sum2 += mag * mag, st.counted++;
        }
        st.rms = st.counted ? sqrt(sum2 / st.counted) : 0;
        /* the same deviation after the least-squares rigid alignment of the counted vertices (section 20): what remains, the
         * form deviation, at every node (an affine function of the node plus R^T d, so it interpolates to each vertex as
         * that vertex's own) */
        LpbfBestFit fit;
        bool aligned = lpbf_best_fit(nv, P, DV, vpart, &fit);
        if (aligned)
            for (size_t n = 0; n < nn; n++) lpbf_best_fit_form(&fit, xyz0 + 3 * n, d + 3 * n, e + 3 * n);
        char gate_msg[1024];
        LpbfFitGate gate = lpbf_compensate_fit_gate(cp->best_fit, &fit, k, code, codelen, gate_msg, sizeof gate_msg);
        if (gate == LPBF_FIT_REFUSE) {
            snprintf(err, errlen, "%s", gate_msg);
            ok = false;
            break;
        }
        if (k == 0) {
            first_max = st.max, first_aligned = aligned ? fit.emax : 0;
            exag = exaggeration(B, nv, cp->best_fit ? fit.emax : st.max);
        }
        JsonValue *h = json_object();
        json_set_int(h, "iteration", k);
        json_set_string(h, "geometry", k ? "pre-deformed" : "nominal");
        json_set_number(h, "max_deviation_mm", 1e3 * st.max);
        json_set_number(h, "rms_deviation_mm", 1e3 * st.rms);
        json_set_number(h, "max_abs_deviation_z_mm", 1e3 * st.max_dz);
        json_set_number(h, "relative_to_nominal", first_max > 0 ? st.max / first_max : 0);
        json_set_number(h, "largest_predeformation_mm", 1e3 * st.max_morph);
        json_set_number(h, "largest_node_move_over_element", mfrac);
        json_set_number(h, "smallest_jacobian_ratio", jratio);
        json_set_number(h, "build_seconds", lc->seconds);
        json_set_int(h, "layers", lc->layers);
        if (aligned) {
            json_set_number(h, "aligned_max_deviation_mm", 1e3 * fit.emax);
            json_set_number(h, "aligned_rms_deviation_mm", 1e3 * fit.erms);
            json_set_number(h, "aligned_relative_to_nominal", first_aligned > 0 ? fit.emax / first_aligned : 0);
        }
        json_set(h, "best_fit", lpbf_best_fit_json(&fit, "vertices"));
        JsonValue *la = json_set_array(h, "locations");
        for (int l = 0; l < cp->nloc; l++) {
            JsonValue *o = json_object();
            json_set_string(o, "name", cp->loc[l].name);
            json_set(o, "point_mm", json_vec3(1e3 * cp->loc[l].p[0], 1e3 * cp->loc[l].p[1], 1e3 * cp->loc[l].p[2]));
            if (lloc[l].elem < 0) {
                json_set_string(o, "error", "more than four elements from the mesh");
            } else {
                double dv[3];
                morph_eval(&grid, &lloc[l], d, 3, dv);
                json_set(o, "deviation_mm", json_vec3(1e3 * dv[0], 1e3 * dv[1], 1e3 * dv[2]));
                json_set_number(o, "magnitude_mm", 1e3 * sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]));
                json_set_number(o, "outside_mesh_mm", 1e3 * lloc[l].dist);
                if (aligned) {
                    double ev[3];
                    morph_eval(&grid, &lloc[l], e, 3, ev);
                    json_set(o, "aligned_deviation_mm", json_vec3(1e3 * ev[0], 1e3 * ev[1], 1e3 * ev[2]));
                    json_set_number(o, "aligned_magnitude_mm", 1e3 * sqrt(ev[0] * ev[0] + ev[1] * ev[1] + ev[2] * ev[2]));
                }
                if (!elem_part[lloc[l].elem]) json_set_string(o, "warning", "the point lies in an element that leaves the build (cut, supports or an island)");
            }
            json_push(la, o);
        }
        if (cp->renders) {
            for (size_t i = 0; i < 3 * cp->surf.ntri; i++) {
                int v = corner[i];
                double dv[3];
                morph_eval(&grid, &vloc[v], cp->best_fit ? e : d, 3, dv); /* best_fit: the surface aligned onto the design */
                for (int q = 0; q < 3; q++) corner_pos[3 * i + (size_t)q] = B[3 * (size_t)v + (size_t)q] + exag * dv[q];
                corner_val[i] = 1e3 * sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
                corner_part[i] = vpart[v];
            }
            char name[64], path[NV_PATH_MAX], title[160], line2[200];
            snprintf(name, sizeof name, "compensate_%02d.png", k);
            path_join(path, sizeof path, c->run_dir, name);
            snprintf(title, sizeof title, k ? "%s: build %d, pre-deformed %d time%s" : "%s: build 1, the nominal part", cp->body,
                     k + 1, k, k == 1 ? "" : "s");
            if (cp->best_fit)
                snprintf(line2, sizeof line2, "predicted as built, best-fit aligned onto the design: largest form deviation %.4f mm, RMS "
                         "%.4f mm (%.1f %% of the nominal build's); shape drawn %g times exaggerated", 1e3 * fit.emax, 1e3 * fit.erms,
                         first_aligned > 0 ? 100.0 * fit.emax / first_aligned : 0.0, exag);
            else
                snprintf(line2, sizeof line2, "predicted as built against the design: largest %.4f mm, RMS %.4f mm (%.1f %% of the nominal "
                         "build's largest); shape drawn %g times exaggerated", 1e3 * st.max, 1e3 * st.rms,
                         first_max > 0 ? 100.0 * st.max / first_max : 0.0, exag);
            if (render_surface(&cp->surf, corner_pos, corner_val, corner_part, 1e3 * (cp->best_fit ? first_aligned : first_max), title,
                               line2, cp->best_fit ? "form deviation" : "deviation", path))
                json_set_string(h, "render", path);
        }
        json_push(cp->history, h);
        if (cp->best_fit) {
            /* the shape, not the placement: the choice of the best build and the tolerance on the form deviation */
            if (gate == LPBF_FIT_STOP) {
                snprintf(cp->stopped, sizeof cp->stopped, "%s", gate_msg);
                break;
            }
            if (cp->best < 0 || fit.emax < best_aligned) {
                cp->best = k, best_aligned = fit.emax;
                memcpy(m_best, m, 3 * nn * sizeof(double));
            }
            if (fit.emax <= cp->tol) {
                cp->converged = true;
                snprintf(cp->stopped, sizeof cp->stopped, "the largest form deviation after the best-fit alignment reached the tolerance");
                break;
            }
        } else {
            if (cp->best < 0 || st.max < json_get_num(json_at(cp->history, (size_t)cp->best), "max_deviation_mm", INFINITY) / 1e3) {
                cp->best = k;
                memcpy(m_best, m, 3 * nn * sizeof(double));
            }
            if (st.max <= cp->tol) {
                cp->converged = true;
                snprintf(cp->stopped, sizeof cp->stopped, "the largest deviation reached the tolerance");
                break;
            }
        }
        if (k == cp->iterations) break;
        /* the update on the part (by the deviation, or with best_fit by the form deviation), then off it */
        const double *corr = cp->best_fit ? e : d;
        for (size_t n = 0; n < nn; n++)
            if (is_part[n])
                for (int q = 0; q < 3; q++) m[3 * n + (size_t)q] -= cp->alpha * corr[3 * n + (size_t)q];
        extend_off_part(c, xyz0, is_part, &col, zplate, m);
    }
    memcpy(c->xyz, xyz0, 3 * nn * sizeof(double));
    lc->layer_xyz = NULL;
    if (!ok) goto done;
    /* the compensated STL: the best build's geometry, in the file's own frame and units */
    JsonValue *summary = json_object();
    json_set_string(summary, "analysis", "lpbf_compensate");
    json_set_string(summary, "body", cp->body);
    json_set_bool(summary, "converged", cp->converged);
    json_set_string(summary, "stopped_by", cp->stopped);
    json_set_int(summary, "builds", cp->builds);
    json_set_int(summary, "best_iteration", cp->best);
    JsonValue *hist = json_clone(cp->history);
    double best_max = json_get_num(json_at(hist, (size_t)cp->best), "max_deviation_mm", 0) / 1e3;
    json_set_number(summary, "max_deviation_nominal_mm", 1e3 * first_max);
    json_set_number(summary, "max_deviation_best_mm", 1e3 * best_max);
    json_set_number(summary, "residual_fraction", first_max > 0 ? best_max / first_max : 0);
    json_set_string(summary, "alignment", cp->best_fit ? "best_fit" : "build_frame");
    json_set_string(summary, "selected_by", cp->best_fit ? "the smallest largest form deviation after the best-fit alignment "
                                                           "(aligned_max_deviation_mm); the tolerance applies to it"
                                                         : "the smallest largest deviation in the build frame (max_deviation_mm); the "
                                                           "tolerance applies to it");
    const JsonValue *h0 = json_at(hist, 0), *hb = json_at(hist, (size_t)cp->best);
    if (json_get(h0, "aligned_max_deviation_mm") && json_get(hb, "aligned_max_deviation_mm")) {
        double a0 = json_get_num(h0, "aligned_max_deviation_mm", 0), ab = json_get_num(hb, "aligned_max_deviation_mm", 0);
        json_set_number(summary, "aligned_max_deviation_nominal_mm", a0);
        json_set_number(summary, "aligned_max_deviation_best_mm", ab);
        json_set_number(summary, "aligned_residual_fraction", a0 > 0 ? ab / a0 : 0);
    }
    JsonValue *out = json_set_object(summary, "compensated_stl");
    if (cp->best > 0) {
        StlSoup comp = {cp->surf.ntri, malloc(9 * (cp->surf.ntri ? cp->surf.ntri : 1) * sizeof(double))};
        if (!comp.v) {
            json_free(summary), json_free(hist);
            snprintf(code, codelen, "INTERNAL");
            snprintf(err, errlen, "out of memory");
            ok = false;
            goto done;
        }
        for (size_t i = 0; i < 3 * cp->surf.ntri; i++) {
            double mb[3], mf[3];
            morph_eval(&grid, &vloc[corner[i]], m_best, 3, mb);
            stl_vector_to_file(cp->R, cp->scale, mb, mf);
            for (int q = 0; q < 3; q++) comp.v[3 * i + (size_t)q] = cp->surf.v[3 * i + (size_t)q] + mf[q];
            for (int q = 0; q < 3; q++) corner_pos[3 * i + (size_t)q] = B[3 * (size_t)corner[i] + (size_t)q] + exag * mb[q];
            corner_val[i] = 1e3 * sqrt(mb[0] * mb[0] + mb[1] * mb[1] + mb[2] * mb[2]);
            corner_part[i] = 1;
        }
        char path[NV_PATH_MAX], sha[65];
        uint64_t bytes = 0;
        path_join(path, sizeof path, c->run_dir, "compensated.stl");
        bool written = stl_soup_write(path, &comp, "OpenPhysicsAI lpbf_compensate: pre-deformed against the predicted distortion", err, errlen);
        if (written && sha256_file(path, sha, &bytes)) {
            json_set_string(out, "path", path);
            json_set_string(out, "sha256", sha);
            json_set_int(out, "triangles", (long long)comp.ntri);
            json_set_string(out, "units", cp->file_units);
            json_set_string(out, "frame", "the body's file frame and units, as imported: geometry_import it in place of the nominal STL with the same placement");
            json_set_int(out, "from_iteration", cp->best);
            if (cp->renders) {
                double mmax = 0;
                for (size_t i = 0; i < 3 * cp->surf.ntri; i++) mmax = fmax(mmax, corner_val[i]);
                char line2[200];
                snprintf(line2, sizeof line2, "how far every point was moved against the distortion: largest %.4f mm; shape drawn "
                         "%g times exaggerated", mmax, exag);
                path_join(path, sizeof path, c->run_dir, "compensated.png");
                if (render_surface(&comp, corner_pos, corner_val, corner_part, mmax, "the compensated geometry", line2, "moved", path))
                    json_set_string(out, "render", path);
            }
        } else {
            json_set_string(out, "error", err);
        }
        stl_soup_free(&comp);
    } else {
        json_set_string(out, "note", "no pre-deformed build deviated less than the nominal one, so no compensated STL was written");
    }
    json_set(summary, "history", hist);
    JsonValue *sf = json_set_object(summary, "surface");
    int counted = 0, outside = 0;
    double far = 0;
    for (int v = 0; v < nv; v++) {
        counted += vpart[v];
        if (vloc[v].dist > 0) outside++, far = fmax(far, vloc[v].dist);
    }
    json_set_int(sf, "triangles_imported", (long long)cp->triangles_imported);
    json_set_int(sf, "triangles", (long long)cp->surf.ntri);
    json_set_number(sf, "refined_to_mm", 1e3 * cp->refine);
    json_set_string(sf, "refinement", "every edge longer than refined_to_mm split at its midpoint (the surface does not move), so "
                                      "that flat faces can take the pre-deformation; the compensated STL carries these triangles");
    json_set_int(sf, "vertices", nv);
    json_set_int(sf, "vertices_on_the_part", counted);
    json_set_int(sf, "vertices_outside_the_voxel_mesh", outside);
    json_set_number(sf, "largest_distance_outside_mm", 1e3 * far);
    json_set_string(sf, "statistics_over", "the distinct vertices of the STL that lie in (or nearest to) an element of the part as it leaves "
                                           "the build; vertices in the cut, the supports or an island are moved but not counted");
    JsonValue *me = json_set_object(summary, "method");
    json_set_number(me, "alpha", cp->alpha);
    json_set_int(me, "iterations_allowed", cp->iterations);
    json_set_number(me, "tolerance_mm", 1e3 * cp->tol);
    json_set_string(me, "deviation", "d_k = m_k + u_k: the predicted as-built position minus the nominal one, at the end of the build "
                                      "(after the cut and the support removal), in the frame the build leaves the part in");
    json_set_string(me, "update", cp->best_fit ? "m_{k+1} = m_k - alpha e_k on the part's nodes, e_k the form deviation of d_k after the "
                                                 "best-fit alignment; off the part (supports, kerf, stub) interpolated in each voxel "
                                                 "column and ramped to zero at the plate"
                                               : "m_{k+1} = m_k - alpha d_k on the part's nodes; off the part (supports, kerf, stub) "
                                                 "interpolated in each voxel column and ramped to zero at the plate");
    json_set_string(me, "geometry", "each build runs on the nominal voxel mesh with its nodes moved by m_k; the STL is moved by the same "
                                    "field, interpolated trilinearly in the nominal mesh");
    json_set_string(me, "layers", cp->moved_layers ? "moved: every element is built in the simulation layer of its moved centroid"
                                                   : "nominal: every element is built in the simulation layer it has in the nominal part");
    json_set_string(me, "alignment", cp->best_fit
        ? "best_fit: d_k over the counted vertices is fitted by a least-squares rigid motion (Horn's quaternion method, every vertex "
          "alike); the loop corrects, selects the best build by and stops on what remains, the form deviation, and leaves the placement "
          "as the build makes it (lpbf-build.md section 20)"
        : "build_frame: none; the plate's frame, or the 3-2-1 hold's when the part left the plate on its supports; the aligned numbers "
          "are reported beside the raw ones (lpbf-build.md section 20)");
    json_set(summary, "model", lpbf_model_json(lc));
    JsonValue *sc = json_set_object(summary, "scope");
    json_set_string(sc, "what", "the compensation makes the MODEL's prediction land on the design; it is exactly as good as the inherent "
                                "strain, the supports and the cut it was run with, and it was not compared with a printed part");
    json_set_bool(sc, "compared_with_measurement", false);
    json_set_string(sc, "supports", "the supports and the cut are those of the nominal part, moved with it; a new support layout for the "
                                    "pre-deformed part is not generated");
    cp->seconds = now_s() - t0;
    json_set_number(summary, "seconds", cp->seconds);
    char path[NV_PATH_MAX];
    path_join(path, sizeof path, c->run_dir, "summary.json");
    if (!json_write_file(path, summary, JSON_PRETTY)) {
        json_free(summary);
        snprintf(code, codelen, "IO");
        snprintf(err, errlen, "cannot write %s", path);
        ok = false;
        goto done;
    }
    job_set_summary(job, summary);
    job_progress(job, 1.0, cp->converged ? "done: within the tolerance" : "done");
done:
    lc->layer_xyz = NULL;
    morph_grid_free(&grid);
    columns_free(&col);
    free(xyz0), free(m), free(d), free(m_best), free(V), free(B), free(corner_pos), free(corner_val), free(corner);
    free(e), free(P), free(DV);
    free(is_part), free(elem_part), free(vpart), free(corner_part), free(vloc);
    return ok;
}

void lpbf_compensation_free(void *data) {
    LpbfCompensation *cp = data;
    if (!cp) return;
    thermal_case_free(cp->c);
    stl_soup_free(&cp->surf);
    json_free(cp->history);
    free(cp);
}
