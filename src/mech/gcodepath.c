/* gcodepath.c - the slicer's path times per element (see gcodepath.h) */
#include "gcodepath.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct Seg {
    double x0, y0, x1, y1, z; /* mm */
    double t0, dt;            /* s */
    double cx, cy, r, a0, da; /* an arc: centre, radius, start angle, swept angle (r = 0: a line) */
    unsigned char kind;       /* 0 part, 1 support, 2 skirt, brim, wipe or other */
} Seg;

/* "1d 2h 3m 4s" (any of them) in seconds; -1 when none is found */
static double duration_s(const char *p) {
    double total = 0;
    bool any = false;
    while (*p) {
        while (*p && !isdigit((unsigned char)*p)) p++;
        if (!*p) break;
        char *end;
        double v = strtod(p, &end);
        while (*end == ' ') end++;
        double unit = *end == 'd' ? 86400 : *end == 'h' ? 3600 : *end == 'm' ? 60 : *end == 's' ? 1 : 0;
        if (unit == 0) break;
        total += v * unit, any = true;
        p = end + 1;
    }
    return any ? total : -1;
}

static int classify(const char *feature) {
    char low[96];
    size_t n = 0;
    for (; feature[n] && n < sizeof low - 1; n++) low[n] = (char)tolower((unsigned char)feature[n]);
    low[n] = 0;
    if (strstr(low, "support")) return 1;
    if (strstr(low, "skirt") || strstr(low, "brim") || strstr(low, "wipe") || strstr(low, "prime") || strstr(low, "custom")) return 2;
    return 0;
}

/* a word's number after letter c on a G-code line (no comment), true when present */
static bool word(const char *line, char c, double *v) {
    for (const char *p = line; *p; p++)
        if (toupper((unsigned char)*p) == c && (p == line || p[-1] == ' ' || p[-1] == '\t')) {
            char *end;
            double x = strtod(p + 1, &end);
            if (end != p + 1) {
                *v = x;
                return true;
            }
        }
    return false;
}

bool gcode_path_times(const char *gcode, int nnodes, const double *xyz, int nelems, const int *conn, const unsigned char *is_support,
                      double layer_height, double *path_time, GcodePathStats *st, char *err, size_t errlen) {
    memset(st, 0, sizeof *st);
    st->elements = nelems, st->time_scale = 1;
    FILE *f = fopen(gcode, "r");
    if (!f) {
        snprintf(err, errlen, "cannot read the G-code %s", gcode);
        return false;
    }
    size_t cap = 1 << 16, nseg = 0;
    Seg *seg = malloc(cap * sizeof *seg);
    if (!seg) {
        fclose(f);
        snprintf(err, errlen, "out of memory reading the G-code");
        return false;
    }
    char line[4096], feature[96] = "";
    double x = 0, y = 0, z = 0, e = 0, F = 0, t = 0, lh_file = 0, est = -1;
    bool abs_xyz = true, abs_e = true;
    while (fgets(line, sizeof line, f)) {
        char *c = strchr(line, ';');
        if (c) { /* comments: the feature of the moves that follow, settings, the slicer's estimate */
            const char *k = c + 1;
            while (*k == ' ') k++;
            if (!strncmp(k, "TYPE:", 5) || !strncmp(k, "FEATURE:", 8)) {
                const char *v = strchr(k, ':') + 1;
                while (*v == ' ') v++;
                snprintf(feature, sizeof feature, "%s", v);
                feature[strcspn(feature, "\r\n")] = 0;
            } else if (!strncmp(k, "layer_height = ", 15)) {
                lh_file = atof(k + 15);
            } else if (!strncmp(k, "estimated printing time (normal mode) = ", 40)) {
                est = duration_s(k + 40);
            } else if (est < 0 && (strstr(k, "total estimated time:") || strstr(k, "estimated printing time"))) {
                const char *v = strstr(k, "total estimated time:");
                est = duration_s(v ? v + 21 : strchr(k, '=') ? strchr(k, '=') + 1 : k);
            }
            *c = 0;
        }
        char *p = line;
        while (*p == ' ' || *p == '\t') p++;
        if (toupper((unsigned char)p[0]) == 'M') {
            int m = atoi(p + 1);
            if (m == 82) abs_e = true;
            if (m == 83) abs_e = false;
            continue;
        }
        if (toupper((unsigned char)p[0]) != 'G') continue;
        int g = atoi(p + 1);
        double v;
        if (g == 90) abs_xyz = true, abs_e = true;
        if (g == 91) abs_xyz = false, abs_e = false;
        if (g == 92) {
            if (word(p, 'E', &v)) e = v;
            if (word(p, 'X', &v)) x = v;
            if (word(p, 'Y', &v)) y = v;
            if (word(p, 'Z', &v)) z = v;
            continue;
        }
        if (g != 0 && g != 1 && g != 2 && g != 3) continue;
        if (word(p, 'F', &v) && v > 0) F = v;
        double nx = x, ny = y, nz = z, ne = e;
        if (word(p, 'X', &v)) nx = abs_xyz ? v : x + v;
        if (word(p, 'Y', &v)) ny = abs_xyz ? v : y + v;
        if (word(p, 'Z', &v)) nz = abs_xyz ? v : z + v;
        if (word(p, 'E', &v)) ne = abs_e ? v : e + v;
        double len, cx = 0, cy = 0, r = 0, a0 = 0, da = 0;
        if (g == 2 || g == 3) {
            double I = 0, J = 0;
            word(p, 'I', &I), word(p, 'J', &J);
            cx = x + I, cy = y + J, r = hypot(x - cx, y - cy);
            a0 = atan2(y - cy, x - cx);
            double a1 = atan2(ny - cy, nx - cx);
            da = a1 - a0;
            if (g == 2 && da >= 0) da -= 2 * M_PI;
            if (g == 3 && da <= 0) da += 2 * M_PI;
            len = r * fabs(da);
        } else {
            len = sqrt((nx - x) * (nx - x) + (ny - y) * (ny - y) + (nz - z) * (nz - z));
        }
        double dt = F > 0 ? len / (F / 60.0) : 0;
        st->moves++;
        if (ne - e > 1e-9 && len > 1e-9 && (nx != x || ny != y)) {
            if (nseg == cap) {
                cap *= 2;
                Seg *s2 = realloc(seg, cap * sizeof *seg);
                if (!s2) {
                    free(seg), fclose(f);
                    snprintf(err, errlen, "out of memory reading the G-code");
                    return false;
                }
                seg = s2;
            }
            Seg s = {x, y, nx, ny, nz, t, dt, cx, cy, r, a0, da, (unsigned char)classify(feature)};
            seg[nseg++] = s;
            st->extruding_moves++;
        }
        t += dt, x = nx, y = ny, z = nz, e = ne;
    }
    fclose(f);
    if (!nseg) {
        free(seg);
        snprintf(err, errlen, "the G-code %s extrudes nothing", gcode);
        return false;
    }
    st->path_time = t;
    if (est > 0 && t > 0) st->slicer_time = est, st->time_scale = est / t;
    double lh = layer_height > 0 ? layer_height : lh_file > 0 ? 1e-3 * lh_file : 2e-4;
    st->layer_height = lh;
    /* the mesh: its voxel size, its part's box and a dense index of its elements */
    double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY}, h[3];
    for (int n = 0; n < nnodes; n++)
        for (int k = 0; k < 3; k++) lo[k] = fmin(lo[k], xyz[3 * (size_t)n + k]), hi[k] = fmax(hi[k], xyz[3 * (size_t)n + k]);
    for (int k = 0; k < 3; k++) {
        double a = INFINITY, b = -INFINITY;
        for (int q = 0; q < 8; q++) a = fmin(a, xyz[3 * (size_t)conn[q] + k]), b = fmax(b, xyz[3 * (size_t)conn[q] + k]);
        h[k] = b - a;
    }
    for (int k = 0; k < 3; k++) st->mesh_box[0][k] = INFINITY, st->mesh_box[1][k] = -INFINITY, st->path_box[0][k] = INFINITY, st->path_box[1][k] = -INFINITY;
    int dim[3];
    for (int k = 0; k < 3; k++) dim[k] = (int)lround((hi[k] - lo[k]) / h[k]);
    size_t ncell = (size_t)dim[0] * (size_t)dim[1] * (size_t)dim[2];
    if (!(h[0] > 0 && h[1] > 0 && h[2] > 0) || ncell > (size_t)64 << 20) {
        free(seg);
        snprintf(err, errlen, "the mesh is not a voxel mesh this reader can index (%d x %d x %d cells)", dim[0], dim[1], dim[2]);
        return false;
    }
    int *at = malloc(ncell * sizeof(int));
    if (!at) {
        free(seg);
        snprintf(err, errlen, "out of memory indexing the mesh");
        return false;
    }
    for (size_t i = 0; i < ncell; i++) at[i] = -1;
    for (int el = 0; el < nelems; el++) {
        double m[3] = {INFINITY, INFINITY, INFINITY}, M[3] = {-INFINITY, -INFINITY, -INFINITY};
        for (int q = 0; q < 8; q++)
            for (int k = 0; k < 3; k++) m[k] = fmin(m[k], xyz[3 * (size_t)conn[8 * (size_t)el + q] + k]), M[k] = fmax(M[k], xyz[3 * (size_t)conn[8 * (size_t)el + q] + k]);
        int i = (int)lround((m[0] - lo[0]) / h[0]), j = (int)lround((m[1] - lo[1]) / h[1]), kk = (int)lround((m[2] - lo[2]) / h[2]);
        if (i >= 0 && j >= 0 && kk >= 0 && i < dim[0] && j < dim[1] && kk < dim[2]) at[((size_t)kk * (size_t)dim[1] + (size_t)j) * (size_t)dim[0] + (size_t)i] = el;
        if (!is_support || !is_support[el])
            for (int k = 0; k < 3; k++) st->mesh_box[0][k] = fmin(st->mesh_box[0][k], m[k]), st->mesh_box[1][k] = fmax(st->mesh_box[1][k], M[k]);
        path_time[el] = -1;
    }
    /* placement: the part's extruded path centred over the mesh's part in x and y; heights from the bed */
    double pb[2][2] = {{INFINITY, INFINITY}, {-INFINITY, -INFINITY}}, zt[2] = {INFINITY, -INFINITY}, t_first = INFINITY;
    for (size_t s = 0; s < nseg; s++) {
        if (seg[s].kind == 0) {
            const double px[2] = {seg[s].x0, seg[s].x1}, py[2] = {seg[s].y0, seg[s].y1};
            for (int q = 0; q < 2; q++) pb[0][0] = fmin(pb[0][0], px[q]), pb[1][0] = fmax(pb[1][0], px[q]), pb[0][1] = fmin(pb[0][1], py[q]), pb[1][1] = fmax(pb[1][1], py[q]);
            zt[0] = fmin(zt[0], seg[s].z), zt[1] = fmax(zt[1], seg[s].z);
        }
        if (seg[s].kind != 2) t_first = fmin(t_first, seg[s].t0);
    }
    if (!isfinite(pb[0][0])) {
        free(seg), free(at);
        snprintf(err, errlen, "the G-code has no extruded path of the part (only skirt, brim or supports)");
        return false;
    }
    for (int k = 0; k < 2; k++) st->shift[k] = 0.5 * (st->mesh_box[0][k] + st->mesh_box[1][k]) - 0.5e-3 * (pb[0][k] + pb[1][k]);
    for (int k = 0; k < 2; k++) st->path_box[0][k] = 1e-3 * pb[0][k] + st->shift[k], st->path_box[1][k] = 1e-3 * pb[1][k] + st->shift[k];
    st->path_box[0][2] = lo[2] + 1e-3 * zt[0] - lh, st->path_box[1][2] = lo[2] + 1e-3 * zt[1];
    double ds = 0.5 * fmin(h[0], h[1]); /* m between samples */
    for (size_t s = 0; s < nseg; s++) {
        const Seg *g = &seg[s];
        if (g->kind == 2) continue;
        double len = g->r > 0 ? 1e-3 * g->r * fabs(g->da) : 1e-3 * hypot(g->x1 - g->x0, g->y1 - g->y0);
        int n = (int)ceil(len / ds);
        if (n < 1) n = 1;
        double zz = lo[2] + 1e-3 * g->z - 0.5 * lh;
        for (int i = 0; i <= n; i++) {
            double fr = (double)i / n, px, py;
            if (g->r > 0) {
                double a = g->a0 + fr * g->da;
                px = g->cx + g->r * cos(a), py = g->cy + g->r * sin(a);
            } else {
                px = g->x0 + fr * (g->x1 - g->x0), py = g->y0 + fr * (g->y1 - g->y0);
            }
            double mx = 1e-3 * px + st->shift[0], my = 1e-3 * py + st->shift[1];
            double tt = (g->t0 + fr * g->dt - t_first) * st->time_scale;
            st->samples++;
            int ii = (int)floor((mx - lo[0]) / h[0]), jj = (int)floor((my - lo[1]) / h[1]), kk = (int)floor((zz - lo[2]) / h[2]);
            if (ii < 0 || jj < 0 || kk < 0 || ii >= dim[0] || jj >= dim[1] || kk >= dim[2]) {
                st->samples_outside++;
                continue;
            }
            int el = at[((size_t)kk * (size_t)dim[1] + (size_t)jj) * (size_t)dim[0] + (size_t)ii];
            if (el < 0) {
                st->samples_outside++;
                continue;
            }
            if (path_time[el] < 0 || tt < path_time[el]) path_time[el] = tt;
        }
    }
    for (int el = 0; el < nelems; el++) st->elements_reached += path_time[el] >= 0;
    free(seg), free(at);
    return true;
}
