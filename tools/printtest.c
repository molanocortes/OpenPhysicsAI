/* printtest.c - the printability checker (src/lab/propulsion/printcheck) on a test part with known defects (GOALS.md G19
 * step 7; criteria written there before the first run).
 * The part, built upward (+z), millimetres: a block 100 x 40 x 30; a closed spherical cavity of radius 3 at (15, 20,
 * 15); a pocket from the top (x 30 to 50, y 1.5 to 30, z from 10) leaving a 1.5 mm wall at y = 0; a control pocket
 * (x 60 to 80, y 2.5 to 30) leaving 2.5 mm; a ledge on the x = 0 end whose underside rises at 30 degrees from the plate
 * (x 0 to -10, from z 20); a control ledge on the x = 100 end at 50 degrees (x 100 to 110, from z 15); an open round
 * channel of 3 mm diameter along x at y = 20, z = 5.
 *   P1  exactly one trapped cavity, closed, its volume within 10 % of 4/3 pi 3^3
 *   P2  the thin-wall area flagged on the 1.5 mm wall (both faces, 2 x 20 x 20 mm^2) within 10 %, none on the 2.5 mm one
 *   P3  the overhang area flagged on the 30 degree face (40 x 10 / cos 30 mm^2) within 5 %, none on the 50 degree face
 *   P4  the channel neither trapped nor narrow (no surface faces a passage narrower than 2 mm)
 * Usage: printtest [mesh_cell_mm] */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "../src/lab/propulsion/printcheck.h"
#include "../src/lab/propulsion/sdf.h"

static int failures = 0;

static void check(const char *name, bool ok, const char *what, double a, double b)
{
    printf("%s %-3s %s: %.4e (limit %.1e)\n", ok ? "PASS" : "FAIL", name, what, a, b);
    if (!ok) failures++;
}

int main(int argc, char **argv)
{
    const double mm = 1e-3, cell = (argc > 1 ? atof(argv[1]) : 0.25) * mm;
    double blo[3] = {0, 0, 0}, bhi[3] = {100 * mm, 40 * mm, 30 * mm};
    SdfNode *part = sdf_box(blo, bhi);
    const double t30 = tan(30.0 * M_PI / 180.0), t50 = tan(50.0 * M_PI / 180.0);
    double l30[8] = {1 * mm, (20 - t30) * mm, -10 * mm, (20 + 10 * t30) * mm, -10 * mm, 30 * mm, 1 * mm, 30 * mm};
    double l50[8] = {99 * mm, (15 - t50) * mm, 110 * mm, (15 + 10 * t50) * mm, 110 * mm, 30 * mm, 99 * mm, 30 * mm};
    part = sdf_union(part, sdf_prism(l30, 4, 0, 40 * mm));
    part = sdf_union(part, sdf_prism(l50, 4, 0, 40 * mm));
    double p1lo[3] = {30 * mm, 1.5 * mm, 10 * mm}, p1hi[3] = {50 * mm, 30 * mm, 31 * mm};
    double p2lo[3] = {60 * mm, 2.5 * mm, 10 * mm}, p2hi[3] = {80 * mm, 30 * mm, 31 * mm};
    part = sdf_diff(part, sdf_box(p1lo, p1hi));
    part = sdf_diff(part, sdf_box(p2lo, p2hi));
    double sc[3] = {15 * mm, 20 * mm, 15 * mm};
    part = sdf_diff(part, sdf_sphere(sc, 3 * mm));
    double ca[3] = {-12 * mm, 20 * mm, 5 * mm}, cb[3] = {112 * mm, 20 * mm, 5 * mm};
    part = sdf_diff(part, sdf_cylinder(ca, cb, 1.5 * mm));
    double lo[3], hi[3];
    sdf_bounds(part, lo, hi);
    for (int d = 0; d < 3; d++) lo[d] -= 1 * mm, hi[d] += 1 * mm;
    SdfMesh m;
    char err[200];
    clock_t c0 = clock();
    if (!sdf_mesh(part, lo, hi, cell, &m, err, sizeof err)) {
        printf("FAIL mesh: %s\n", err);
        return 1;
    }
    size_t bad;
    int shells;
    double vol;
    sdf_mesh_check(&m, &bad, &shells, &vol);
    printf("     mesh at %.2f mm: %zu triangles, %d shells, bad edges %zu, volume %.1f mm^3\n", cell / mm, m.nt, shells, bad,
           vol / (mm * mm * mm));
    PcRules r = {.voxel = 0.5 * mm};
    PcReport rep;
    if (!pc_check(part, &m, &r, &rep, err, sizeof err)) {
        printf("FAIL check: %s\n", err);
        return 1;
    }
    printf("     checked in %.1f s of CPU: part size %.1f mm, wall rule %.2f mm; overhang %.1f mm^2 (flatter than 30 deg "
           "%.1f, internal %.1f, flattest %.1f deg); thin %.1f mm^2 (thinnest %.3f mm); narrow %.1f mm^2 (narrowest "
           "%.3f mm); %d trapped cavities, %.2f mm^3\n",
           (double)(clock() - c0) / CLOCKS_PER_SEC, rep.size / mm, rep.min_wall / mm, rep.overhang_area / (mm * mm),
           rep.hard_area / (mm * mm), rep.internal_area / (mm * mm), rep.worst_overhang_deg, rep.thin_area / (mm * mm),
           rep.min_thickness / mm, rep.narrow_area / (mm * mm), rep.min_gap / mm, rep.ncav, rep.trapped_volume / (mm * mm * mm));
    for (int k = 0; k < rep.ncav; k++)
        printf("     cavity %d: %s, %.2f mm^3 at (%.2f, %.2f, %.2f) mm\n", k, rep.cav[k].closed ? "closed" : "narrow opening",
               rep.cav[k].volume / (mm * mm * mm), rep.cav[k].centroid[0] / mm, rep.cav[k].centroid[1] / mm,
               rep.cav[k].centroid[2] / mm);
    /* per-region sums from the triangles' flags */
    double thin_w15 = 0, thin_w25 = 0, thin_other = 0, oh30 = 0, oh50 = 0, oh_other = 0;
    for (size_t t = 0; t < m.nt; t++) {
        const unsigned *ix = &m.t[3 * t];
        double c[3], e1[3], e2[3];
        for (int q = 0; q < 3; q++) {
            c[q] = (m.v[3 * ix[0] + q] + m.v[3 * ix[1] + q] + m.v[3 * ix[2] + q]) / 3.0;
            e1[q] = m.v[3 * ix[1] + q] - m.v[3 * ix[0] + q], e2[q] = m.v[3 * ix[2] + q] - m.v[3 * ix[0] + q];
        }
        double nx = e1[1] * e2[2] - e1[2] * e2[1], ny = e1[2] * e2[0] - e1[0] * e2[2], nz = e1[0] * e2[1] - e1[1] * e2[0];
        double area = 0.5 * sqrt(nx * nx + ny * ny + nz * nz);
        unsigned char f = rep.flags[t];
        double x = c[0] / mm, y = c[1] / mm;
        if (f & PC_THIN) {
            if (x > 30 && x < 50 && y < 1.6) thin_w15 += area;
            else if (x > 60 && x < 80 && y < 2.6) thin_w25 += area;
            else thin_other += area;
        }
        if (f & PC_OVERHANG) {
            if (x < 0) oh30 += area;
            else if (x > 100) oh50 += area;
            else oh_other += area;
            if (getenv("PCDIAG") && x >= 0) {
                double ln = 2.0 * area;
                printf("     diag overhang at (%.3f, %.3f, %.3f) mm, normal (%.3f, %.3f, %.3f), area %.4f mm^2, gap %.3f mm\n",
                       x, y, c[2] / mm, nx / ln, ny / ln, nz / ln, area / (mm * mm), rep.gap[t] / mm);
            }
        }
    }
    const double mm2 = mm * mm;
    printf("     thin: 1.5 mm wall %.1f mm^2, 2.5 mm wall %.1f, elsewhere %.1f; overhang: 30 deg face %.1f mm^2, 50 deg face "
           "%.1f, elsewhere %.1f\n", thin_w15 / mm2, thin_w25 / mm2, thin_other / mm2, oh30 / mm2, oh50 / mm2, oh_other / mm2);
    double vexact = 4.0 / 3.0 * M_PI * 27.0;
    bool one = rep.ncav == 1 && rep.cav[0].closed;
    double verr = rep.ncav >= 1 ? fabs(rep.cav[0].volume / (mm * mm * mm) / vexact - 1.0) : 1.0;
    check("P1", one && verr < 0.10, "one closed cavity, volume against 4/3 pi 27 mm^3, relative", verr, 0.10);
    double werr = fabs(thin_w15 / mm2 / 800.0 - 1.0);
    check("P2", werr < 0.10 && thin_w25 == 0.0, "1.5 mm wall's flagged area against 800 mm^2 (and 0 on the 2.5 mm wall)",
          werr + thin_w25 / mm2, 0.10);
    double a30 = 40.0 * 10.0 / cos(30.0 * M_PI / 180.0), oerr = fabs(oh30 / mm2 / a30 - 1.0);
    check("P3", oerr < 0.05 && oh50 == 0.0, "30 degree face's overhang area against 461.9 mm^2 (and 0 on the 50 degree face)",
          oerr + oh50 / mm2, 0.05);
    bool chan_ok = rep.narrow_area == 0.0;
    for (int k = 0; k < rep.ncav; k++)
        if (fabs(rep.cav[k].centroid[2] / mm - 5.0) < 2.0 && fabs(rep.cav[k].centroid[1] / mm - 20.0) < 2.0) chan_ok = false;
    check("P4", chan_ok, "the channel: narrow area (mm^2) and no trapped cavity on it", rep.narrow_area / mm2, 0.0);
    pc_report_free(&rep);
    sdf_mesh_free(&m);
    sdf_free(part);
    printf("printtest: %s\n", failures ? "FAILED" : "all checks passed");
    return failures ? 1 : 0;
}
