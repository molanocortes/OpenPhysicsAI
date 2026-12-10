/* sdftest.c - the implicit geometry kernel and its printable mesh (GOALS.md G19 step 6; criteria written there before
 * the first run). The part: an annulus (inner radius 5 mm, outer 10 mm, 20 mm long) with a closed helical channel
 * inside it (radius 1 mm, helix radius 7.5 mm, pitch 5 mm, three turns, rounded ends), sampled at 0.1 mm.
 *   S1  the mesh's volume equals the analytic one, pi (R2^2 - R1^2) L - pi a^2 L_helix - 4/3 pi a^3, within 0.2 %
 *   S2  every edge is shared by exactly two triangles with opposite orientations; two shells (the part, the channel)
 *   S3  every vertex lies within half a cell (0.05 mm) of the zero level of the solid's distance
 *   S4  the engine reads the STL back (mesh_load_stl): watertight, the same volume within 1e-6 (the channel kept)
 *   S5  (added before its first run, 2026-10-08) straight channels of rectangular, diamond and teardrop section
 *       (90 degree tip), 2 mm wide, 20 mm long: their volumes W H L, W H L / 2 and r^2 (1 + 3 pi / 4) L within 0.5 %
 *   S6  (added before its first run, 2026-10-09) sdf_eval, which skips operands by their boxes, equals sdf_eval_all,
 *       which computes every node, bit for bit at 100 000 points spread over a composite solid's box and 100 000
 *       within 1 mm of its surface; the solid uses every primitive and every operation
 *   S7  (added before its first run, 2026-10-09) where one void's box ends near another void's surface, the field is
 *       still the scene's exact distance: a 10 x 6 x 6 mm block minus two capsules, A (radius 1 mm, along x through the
 *       block) and B (radius 0.6 mm, along y from A's axis out through the block's top), B's box ending inside A's
 *       void; at 200 000 points within 0.5 mm of the surface, |field - exact| <= 1e-12 m, the exact distance
 *       max(block, -min(A, B)) from the capsules' closed forms
 * Usage: sdftest [out.stl] */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../src/geom/mesh.h"
#include "../src/lab/propulsion/sdf.h"

static int failures = 0;

static void check(const char *name, bool ok, const char *what, double a, double b)
{
    printf("%s %-3s %s: %.4e (limit %.1e)\n", ok ? "PASS" : "FAIL", name, what, a, b);
    if (!ok) failures++;
}

int main(int argc, char **argv)
{
    const double R1 = 5e-3, R2 = 10e-3, L = 20e-3, a = 1e-3, Rh = 7.5e-3, P = 5e-3, turns = 3.0, x0 = 2.5e-3, h = 1e-4;
    double prof[8] = {0.0, R1, L, R1, L, R2, 0.0, R2};
    SdfNode *ring = sdf_revolve(prof, 4);
    enum { NP = 3001 };
    double *pts = malloc(sizeof(double) * 3 * NP), *rad = malloc(sizeof(double) * NP);
    for (int i = 0; i < NP; i++) {
        double t = turns * 2 * M_PI * i / (NP - 1);
        pts[3 * i] = x0 + P * t / (2 * M_PI), pts[3 * i + 1] = Rh * cos(t), pts[3 * i + 2] = Rh * sin(t), rad[i] = a;
    }
    SdfNode *tube = sdf_tube(pts, rad, NP);
    SdfNode *part = sdf_diff(ring, tube);
    double lo[3], hi[3];
    sdf_bounds(part, lo, hi);
    char err[256];
    SdfMesh m;
    clock_t c0 = clock();
    if (!sdf_mesh(part, lo, hi, h, &m, err, sizeof err)) {
        printf("FAIL mesh: %s\n", err);
        return 1;
    }
    double secs = (double)(clock() - c0) / CLOCKS_PER_SEC;
    size_t bad;
    int shells;
    double vol;
    sdf_mesh_check(&m, &bad, &shells, &vol);
    double Lh = turns * sqrt(pow(2 * M_PI * Rh, 2) + P * P);
    double exact = M_PI * (R2 * R2 - R1 * R1) * L - M_PI * a * a * Lh - 4.0 / 3.0 * M_PI * a * a * a;
    printf("     %zu vertices, %zu triangles, %.1f s of CPU; volume %.6e m^3, analytic %.6e\n", m.nv, m.nt, secs, vol, exact);
    check("S1", fabs(vol / exact - 1) < 2e-3, "volume against the analytic", fabs(vol / exact - 1), 2e-3);
    check("S2", bad == 0 && shells == 2, "edges not shared by exactly two opposite triangles (shells must be 2)", (double)bad, 0);
    printf("     shells: %d\n", shells);
    double worst = 0;
    for (size_t i = 0; i < m.nv; i++) {
        double d = fabs(sdf_eval(part, m.v[3 * i], m.v[3 * i + 1], m.v[3 * i + 2]));
        if (d > worst) worst = d;
    }
    check("S3", worst <= 0.5 * h, "largest distance of a vertex from the surface (m)", worst, 0.5 * h);
    const char *path = argc > 1 ? argv[1] : "/tmp/sdftest.stl";
    if (!sdf_write_stl(&m, path, "sdftest: annulus with a helical channel, mm", err, sizeof err)) {
        printf("FAIL S4 %s\n", err);
        failures++;
    } else {
        Mesh em;
        mesh_init(&em);
        if (!mesh_load_stl(path, &em, err, sizeof err)) {
            printf("FAIL S4 %s\n", err);
            failures++;
        } else {
            MeshStats st;
            mesh_compute_stats(&em, &st);
            double ev = st.volume * 1e-9; /* mm^3 to m^3 */
            check("S4", st.watertight && fabs(ev / vol - 1) < 1e-6, "the engine's reading: volume against ours (watertight required)",
                  fabs(ev / vol - 1), 1e-6);
            printf("     engine: %u triangles, open edges %u, non-manifold %u, volume %.6e m^3\n", st.triangles, st.open_edges,
                   st.nonmanifold_edges, ev);
            mesh_free(&em);
        }
        if (argc <= 1) remove(path);
    }
    sdf_mesh_free(&m);
    sdf_free(part);
    /* S5 */
    {
        double W = 2e-3, H = 1.5e-3, Lc = 20e-3, worst5 = 0;
        for (int kind = 0; kind < 3; kind++) {
            double Hk = kind == SDF_TEARDROP ? 0.5 * W * (1 + sqrt(2.0)) : H;
            double pp[6] = {0, 0, 0, Lc, 0, 0}, up[6] = {0, 0, 1, 0, 0, 1}, ww[2] = {W, W}, hh[2] = {Hk, Hk};
            SdfNode *ch = sdf_channel(pp, up, ww, hh, 2, (SdfSection)kind);
            double l5[3], h5[3];
            sdf_bounds(ch, l5, h5);
            SdfMesh m5;
            if (!sdf_mesh(ch, l5, h5, 5e-5, &m5, err, sizeof err)) {
                printf("FAIL S5 %s\n", err);
                failures++;
                sdf_free(ch);
                continue;
            }
            size_t b5;
            int s5;
            double v5;
            sdf_mesh_check(&m5, &b5, &s5, &v5);
            double r = 0.5 * W;
            double ex5 = kind == SDF_RECT ? W * Hk * Lc : kind == SDF_DIAMOND ? 0.5 * W * Hk * Lc : r * r * (1 + 0.75 * M_PI) * Lc;
            double e = fabs(v5 / ex5 - 1) + (b5 ? 1.0 : 0.0);
            printf("     section %d: volume %.6e, analytic %.6e, bad edges %zu\n", kind, v5, ex5, b5);
            if (e > worst5) worst5 = e;
            sdf_mesh_free(&m5);
            sdf_free(ch);
        }
        check("S5", worst5 < 5e-3, "straight channel sections, worst volume error (watertight required)", worst5, 5e-3);
    }
    /* S6 */
    {
        SdfNode *ring6 = sdf_revolve(prof, 4);
        double blo[3] = {0.012, -0.004, -0.004}, bhi[3] = {0.026, 0.004, 0.004}, glo[3] = {0.012, -0.004, -0.004},
               ghi[3] = {0.02, 0.004, 0.004}, s1[3] = {0.026, 0, 0}, s2[3] = {0.03, 0.004, 0};
        SdfNode *blob = sdf_smooth_union(sdf_sphere(s1, 0.005), sdf_sphere(s2, 0.003), 0.002);
        SdfNode *gyr = sdf_gyroid(0.002, 0.0004, sdf_box(glo, ghi));
        double cp[6] = {-0.002, 0, 0, 0.034, 0, 0}, cu[6] = {0, 0, 1, 0, 0, 1}, cw[2] = {0.0015, 0.0015}, chh[2] = {0.001, 0.001};
        double ca[3] = {0.005, -0.012, 0}, cb[3] = {0.005, 0.012, 0}, tri[6] = {0.014, -0.003, 0.022, -0.003, 0.018, 0.003};
        double hn[3] = {0, 0, 1};
        SdfNode *body = sdf_union(sdf_union(sdf_union(ring6, sdf_box(blo, bhi)), blob), gyr);
        SdfNode *cuts = sdf_union(sdf_union(sdf_union(sdf_tube(pts, rad, NP), sdf_channel(cp, cu, cw, chh, 2, SDF_RECT)),
                                            sdf_cylinder(ca, cb, 0.0012)),
                                  sdf_prism(tri, 3, -0.012, 0.012));
        SdfNode *solid6 = sdf_inter(sdf_diff(body, cuts), sdf_halfspace(hn, 0.008));
        double l6[3], h6[3];
        sdf_bounds(solid6, l6, h6);
        for (int q = 0; q < 3; q++) l6[q] -= 1e-3, h6[q] += 1e-3;
        SdfMesh m6;
        size_t differ = 0, nan6 = 0, v6 = 0;
        if (!sdf_mesh(solid6, l6, h6, 5e-4, &m6, err, sizeof err) || m6.nv == 0) {
            printf("FAIL S6 %s\n", m6.nv == 0 ? "no surface" : err);
            failures++;
        } else {
            unsigned long long s = 12345;
            for (int i = 0; i < 200000; i++) {
                double p[3];
                if (i >= 100000) { /* a surface vertex, moved by up to 1 mm on each axis */
                    s = s * 6364136223846793005ull + 1442695040888963407ull;
                    v6 = (size_t)((double)(s >> 11) * 0x1.0p-53 * (double)m6.nv) % m6.nv;
                }
                for (int q = 0; q < 3; q++) {
                    s = s * 6364136223846793005ull + 1442695040888963407ull;
                    double u = (double)(s >> 11) * 0x1.0p-53;
                    p[q] = i < 100000 ? l6[q] + (h6[q] - l6[q]) * u : m6.v[3 * v6 + q] + 1e-3 * (2.0 * u - 1.0);
                }
                double va = sdf_eval_all(solid6, p[0], p[1], p[2]), vs = sdf_eval(solid6, p[0], p[1], p[2]);
                if (isnan(va)) nan6++;
                if (memcmp(&va, &vs, sizeof va) != 0) differ++;
            }
            printf("     composite solid: %zu triangles, %zu NaN in the reference\n", m6.nt, nan6);
            sdf_mesh_free(&m6);
            check("S6", differ == 0, "points where the skipping field differs from every node computed, of 200 000", (double)differ, 0);
        }
        sdf_free(solid6);
    }
    /* S7 */
    {
        double blo[3] = {0, -3e-3, -3e-3}, bhi[3] = {10e-3, 3e-3, 3e-3};
        double pa[6] = {-1e-3, 0, 0, 11e-3, 0, 0}, ra[2] = {1e-3, 1e-3}, pb[6] = {5e-3, 0, 0, 5e-3, 4e-3, 0}, rb[2] = {0.6e-3, 0.6e-3};
        SdfNode *scene = sdf_diff(sdf_box(blo, bhi), sdf_union(sdf_tube(pa, ra, 2), sdf_tube(pb, rb, 2)));
        unsigned long long s = 777;
        size_t kept = 0, tries = 0;
        double worst7 = 0, wp[3] = {0, 0, 0};
        while (kept < 200000 && tries < 50000000) {
            double p[3];
            for (int q = 0; q < 3; q++) {
                s = s * 6364136223846793005ull + 1442695040888963407ull;
                double u = (double)(s >> 11) * 0x1.0p-53;
                p[q] = blo[q] - 1e-3 + (bhi[q] - blo[q] + 2e-3) * u;
            }
            tries++;
            /* the exact distance: the block's and the two capsules' closed forms */
            double dbox, o = 0, in = -INFINITY;
            for (int q = 0; q < 3; q++) {
                double c = 0.5 * (blo[q] + bhi[q]), h = 0.5 * (bhi[q] - blo[q]), v = fabs(p[q] - c) - h;
                if (v > 0) o += v * v;
                in = fmax(in, v);
            }
            dbox = sqrt(o) + fmin(in, 0);
            double cap[2];
            for (int k = 0; k < 2; k++) {
                const double *a = k ? pb : pa, *b = a + 3;
                double r = k ? rb[0] : ra[0], e[3], w[3], ee = 0, we = 0;
                for (int q = 0; q < 3; q++) e[q] = b[q] - a[q], w[q] = p[q] - a[q], ee += e[q] * e[q], we += w[q] * e[q];
                double t = fmin(1, fmax(0, we / ee)), d2 = 0;
                for (int q = 0; q < 3; q++) d2 += (w[q] - t * e[q]) * (w[q] - t * e[q]);
                cap[k] = sqrt(d2) - r;
            }
            double exact = fmax(dbox, -fmin(cap[0], cap[1]));
            if (fabs(exact) > 0.5e-3) continue;
            kept++;
            double err7 = fabs(sdf_eval(scene, p[0], p[1], p[2]) - exact);
            if (err7 > worst7) worst7 = err7, memcpy(wp, p, sizeof wp);
        }
        printf("     two capsules: %zu points near the surface, worst at (%.3f, %.3f, %.3f) mm\n", kept, 1e3 * wp[0], 1e3 * wp[1], 1e3 * wp[2]);
        check("S7", kept == 200000 && worst7 <= 1e-12, "largest |field - exact distance| near the surface (m)", worst7, 1e-12);
        sdf_free(scene);
    }
    free(pts), free(rad);
    printf("sdftest: %s\n", failures ? "FAILED" : "all checks passed");
    return failures ? 1 : 0;
}
