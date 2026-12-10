/* cmaptest.c - verification of the linear constraint map (src/fem/cmap.h) in the structural solver (GOALS.md G22 item 2)
 *
 * Criteria written 2026-10-08 before the first run. The meshes here are mapped (structured) HEX8 meshes and TET10 meshes
 * made from them, so that a sector and the full body share exactly the same discretisation: wherever the full body's
 * solution has the symmetry, the constrained sector must reproduce it to round-off, which tests the map itself; the
 * comparisons with closed forms then bound the discretisation, not the map. The voxel and STL pipeline is checked by
 * tools/symmetryflow.py against the criteria of docs/platform/README.md.
 *
 *  C1 map algebra: a plain model keeps the numbering of the solver before the map (node by node, free components);
 *     a sliding node's rows satisfy n . u = 0 for every value of its unknowns (weights within 1e-15) and its two
 *     tangents are orthonormal; a prescribed component repeated by a sliding normal along it is accepted when the values
 *     agree and refused when they do not; a coupling along a held direction is refused; a tie chain resolves to the
 *     product of its weights; a tie cycle is refused; a tied node held where its master is free is refused.
 *  C2 patch test, sliding planes at angles: a block whose faces are turned away from every grid axis (rotation of 30
 *     degrees about (1, 2, 3)), held only by sliding on the three faces through its corner, loaded by a uniform traction
 *     on the opposite face: every Gauss point's stress equals the uniaxial stress within 1e-8 relative (HEX8 with
 *     incompatible modes and TET10), strain energy equals half the external work within 1e-10, equilibrium error below
 *     1e-10, and the reaction summed over the loaded face's opposite plane equals minus the applied force within 1e-8.
 *  C3 cyclic, pressure: a ring (radii 80 and 87 mm, 6 mm high) under 6 MPa inside, held axially at its base and by one
 *     sliding node against turning: a 30 degree sector with cyclic ties equals the full ring on the same mesh within
 *     1e-9 relative (max over nodes); inner radial displacement within 1 % of Lame (plane stress, free ends: exact in
 *     3-D) at every inner node (HEX8 and TET10); the force across each cut equals p a h (the hoop resultant of the
 *     sector) within 1 %.
 *  C4 cyclic, torsion: a tube (radii 20 and 25 mm, 30 mm long) held at its base and twisted by a torque on its top: a
 *     45 degree sector with cyclic ties equals the full tube within 1e-9 relative, and the shear stress at mid-height
 *     and mid-wall within 2 % of T r / J. A tie that copied u instead of turning it would fail the first test.
 *  C5 coupled end: a 90 degree sector of the hollow cylinder (radii 80 and 87 mm, 6 mm high), turned 20 degrees off
 *     the axes and held by sliding on its cut planes, base held axially, top coupled axially with no force, under the
 *     steady radial log temperature from 200 degC inside to 50 degC outside (stress free at 20 degC; E 70 GPa, nu 0.33,
 *     alpha 21e-6 /K): the shared axial displacement within 0.5 % of the closed form alpha L 2/(b^2 - a^2) int dT r dr,
 *     the axial force on the coupled face below 1e-9 E alpha dT A, and element-mean sigma_r, sigma_theta, sigma_z at
 *     mid-height within 2 % of the largest closed-form stress (Timoshenko and Goodier, free ends) (HEX8, element
 *     temperatures at the centroids). A bar with a coupled end loaded by a resultant F extends by F L / (E A) within
 *     1e-8 relative. (After the first run, 2026-10-08: an element's temperature and its closed-form stresses are taken
 *     at the mean radius of its corners. The first run took them at the radius of the corners' mean point, which lies
 *     inside the arc by 0.05 % of the radius, so the mean temperature came out 0.9 % high and the shared displacement
 *     with it; the criterion is unchanged.)
 *  C6 rigid motion seen through the map: the cyclic sector of C3 held only axially is refused with one free motion, a
 *     rotation about the z axis through the origin (within 1e-6 of the mode's length scale).
 *  C7 cyclic temperatures (written 2026-10-08 before its first run): the ring of C3 heated by twelve equal sources (the
 *     elements within 5 degrees of the middle of every 30 degree span, 2e8 W/m^3) and cooled outside by a film (2000
 *     W/(m^2 K) at 300 K), steady (src/fem/thermal.c with ThermalModel.ties): a 30 degree sector with cyclic ties equals
 *     the full ring at every node within 1e-9 of the temperature rise (HEX8 and TET10), and the sector's heat balance
 *     (sources against the film) closes within 1e-10 relative.
 *  C8 thermal strain beside the map (written 2026-10-08 before its first run, after tools/symmetryflow.py's generalized
 *     plane strain case found the elements beside a sliding plane or a coupled face solved without their thermal strain
 *     on TET10: the map's assembly took the strain per element only, the thermomechanical path gives it per quadrature
 *     point): the block of C2 under a uniform thermal strain alpha dT = 1e-3, held by sliding on its three corner faces,
 *     its far face coupled along e1' with no force. The free expansion u = alpha dT x is the exact solution: every Gauss
 *     point's stress below 1e-9 of E alpha dT and every node's displacement within 1e-9 of alpha dT L of alpha dT x
 *     (HEX8 with a strain per element; TET10 with a strain per element and with one per quadrature point).
 *  C9 multigrid with a coupled face (written 2026-10-08 before its first run, after a steady thermomechanical job on a
 *     TET10 tube with a coupled end sat 25 minutes in the multigrid setup: the face's shared unknown, a dense row and
 *     column, filled every coarse level through the smoothed prolongator): the sector of C5 on a finer mesh (16 x 48 x 8
 *     cells, 833 nodes on the coupled face) solved with smoothed-aggregation multigrid, the shared unknown marked dense
 *     (AmgOptions.dense), equals the direct solution within 1e-8 of the largest displacement, with an operator
 *     complexity below 2 (HEX8 and TET10). (Amended at the first run, 2026-10-08: TET10 on 8 x 24 x 4 cells, since the
 *     direct reference of the 16 x 48 x 8 TET10 mesh needs 349 million factor entries. Measured besides: without the
 *     dense marking the TET10 hierarchy's operator complexity is 2.92 against 1.57, and HEX8 takes 182 iterations
 *     against 101.)
 *  C10 the voxel multigrid beside the map (written 2026-10-29 before its first run, when the G22 platform met the
 *     topology optimiser's SOLID_SOLVER_MG, src/fem/vmg.h): a block of 16 x 16 x 16 cubes of 0.625 mm along the axes
 *     (about 14 000 unknowns, so that multigrid builds coarse levels), its base held in all three components, its top
 *     corner pulled by 100 N along (1, 2, 3): (a) with plain held components only, MG solves it and equals the direct
 *     solution within 1e-7 of the largest displacement; (b) the same block with one node of the top face sliding on
 *     the plane of normal (1, 1, 0) is refused by MG, the reason naming the multigrid solver and the sliding, coupled
 *     or tied conditions, while the direct solver solves it; (c) the TET10 mesh of a 4 x 4 x 4 block of the same size
 *     is refused by MG, the reason naming the voxel mesh.
 *
 * Usage: ./build/cmaptest */
#include "../src/fem/cmap.h"
#include "../src/fem/solid.h"
#include "../src/fem/thermal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int npass, nfail;
#define CHECK(cond, ...)                                                                                                                             \
    do {                                                                                                                                             \
        if (cond) npass++;                                                                                                                           \
        else nfail++;                                                                                                                                \
        printf("  %s ", (cond) ? "pass" : "FAIL");                                                                                                   \
        printf(__VA_ARGS__);                                                                                                                         \
        printf("\n");                                                                                                                                \
    } while (0)

static const double PI = 3.14159265358979323846;

/* ---- meshes ---------------------------------------------------------------------------------------------------- */

typedef struct {
    int nn, ne, npe, elem_type;
    double *xyz;
    int *conn;
} Mesh;

static void mesh_free(Mesh *m) { free(m->xyz), free(m->conn), memset(m, 0, sizeof *m); }

/* mapped HEX8 mesh of an annular sector (radii a..b, angles t0..t1, height 0..H); full: t1 = t0 + 2 pi, periodic */
static Mesh ring_hex(double a, double b, double t0, double t1, double H, int nr, int nt, int nz, bool full) {
    Mesh m = {0};
    int ntn = full ? nt : nt + 1;
    m.nn = (nr + 1) * ntn * (nz + 1), m.ne = nr * nt * nz, m.npe = 8, m.elem_type = SOLID_ELEM_HEX8;
    m.xyz = malloc(3 * (size_t)m.nn * sizeof(double));
    m.conn = malloc(8 * (size_t)m.ne * sizeof(int));
#define NID(i, j, k) (((k) * ntn + ((j) % ntn)) * (nr + 1) + (i))
    for (int k = 0; k <= nz; k++)
        for (int j = 0; j < ntn; j++)
            for (int i = 0; i <= nr; i++) {
                double r = a + (b - a) * i / nr, t = t0 + (t1 - t0) * j / nt, z = H * k / nz;
                double *x = m.xyz + 3 * (size_t)NID(i, j, k);
                x[0] = r * cos(t), x[1] = r * sin(t), x[2] = z;
            }
    int e = 0;
    for (int k = 0; k < nz; k++)
        for (int j = 0; j < nt; j++)
            for (int i = 0; i < nr; i++) {
                int *c = m.conn + 8 * (size_t)e++;
                c[0] = NID(i, j, k), c[1] = NID(i + 1, j, k), c[2] = NID(i + 1, j + 1, k), c[3] = NID(i, j + 1, k);
                c[4] = NID(i, j, k + 1), c[5] = NID(i + 1, j, k + 1), c[6] = NID(i + 1, j + 1, k + 1), c[7] = NID(i, j + 1, k + 1);
            }
#undef NID
    return m;
}

/* a block [0, L]^3 of n^3 cubes turned by Q (row-major), corner at the origin */
static Mesh block_hex(double L, int n, const double Q[9]) {
    Mesh m = {0};
    m.nn = (n + 1) * (n + 1) * (n + 1), m.ne = n * n * n, m.npe = 8, m.elem_type = SOLID_ELEM_HEX8;
    m.xyz = malloc(3 * (size_t)m.nn * sizeof(double));
    m.conn = malloc(8 * (size_t)m.ne * sizeof(int));
#define BID(i, j, k) (((k) * (n + 1) + (j)) * (n + 1) + (i))
    for (int k = 0; k <= n; k++)
        for (int j = 0; j <= n; j++)
            for (int i = 0; i <= n; i++) {
                double p[3] = {L * i / n, L * j / n, L * k / n}, *x = m.xyz + 3 * (size_t)BID(i, j, k);
                for (int r = 0; r < 3; r++) x[r] = Q[3 * r] * p[0] + Q[3 * r + 1] * p[1] + Q[3 * r + 2] * p[2];
            }
    int e = 0;
    for (int k = 0; k < n; k++)
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++) {
                int *c = m.conn + 8 * (size_t)e++;
                c[0] = BID(i, j, k), c[1] = BID(i + 1, j, k), c[2] = BID(i + 1, j + 1, k), c[3] = BID(i, j + 1, k);
                c[4] = BID(i, j, k + 1), c[5] = BID(i + 1, j, k + 1), c[6] = BID(i + 1, j + 1, k + 1), c[7] = BID(i, j + 1, k + 1);
            }
#undef BID
    return m;
}

static double tet_signed_volume(const double *a, const double *b, const double *c, const double *d) {
    double u[3], v[3], w[3];
    for (int k = 0; k < 3; k++) u[k] = b[k] - a[k], v[k] = c[k] - a[k], w[k] = d[k] - a[k];
    return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + u[2] * (v[0] * w[1] - v[1] * w[0])) / 6;
}

/* TET10 from a HEX8 mesh: six tetrahedra around the diagonal 0-6 of every hexahedron (conforming on a structured mesh),
 * mid-edge nodes at the middle of straight edges */
static Mesh hex_to_tet10(const Mesh *h) {
    static const int SPLIT[6][4] = {{0, 1, 2, 6}, {0, 2, 3, 6}, {0, 3, 7, 6}, {0, 7, 4, 6}, {0, 4, 5, 6}, {0, 5, 1, 6}};
    Mesh m = {0};
    m.ne = 6 * h->ne, m.npe = 10, m.elem_type = SOLID_ELEM_TET10;
    int cap = h->nn + 19 * h->ne + 64; /* twelve edges, six face diagonals and one body diagonal per hexahedron at most */
    m.xyz = malloc(3 * (size_t)cap * sizeof(double));
    m.conn = malloc(10 * (size_t)m.ne * sizeof(int));
    memcpy(m.xyz, h->xyz, 3 * (size_t)h->nn * sizeof(double));
    m.nn = h->nn;
    /* edge -> mid node, open addressing on (min, max) */
    size_t hcap = 1;
    while (hcap < (size_t)16 * (size_t)h->ne) hcap <<= 1;
    long long *hk = malloc(hcap * sizeof(long long));
    int *hv = malloc(hcap * sizeof(int));
    for (size_t i = 0; i < hcap; i++) hk[i] = -1;
    int e = 0;
    for (int he = 0; he < h->ne; he++)
        for (int t = 0; t < 6; t++) {
            int *c = m.conn + 10 * (size_t)e++;
            for (int q = 0; q < 4; q++) c[q] = h->conn[8 * (size_t)he + SPLIT[t][q]];
            if (tet_signed_volume(m.xyz + 3 * (size_t)c[0], m.xyz + 3 * (size_t)c[1], m.xyz + 3 * (size_t)c[2], m.xyz + 3 * (size_t)c[3]) < 0) {
                int s = c[1];
                c[1] = c[2], c[2] = s;
            }
            for (int q = 0; q < 6; q++) {
                int a = c[TET_EDGE[q][0]], b = c[TET_EDGE[q][1]], lo = a < b ? a : b, hi = a < b ? b : a;
                long long key = (long long)lo * 4000000LL + hi;
                size_t slot = (size_t)(key * 0x9E3779B97F4A7C15ULL >> 20) & (hcap - 1);
                while (hk[slot] != -1 && hk[slot] != key) slot = (slot + 1) & (hcap - 1);
                if (hk[slot] == -1) {
                    hk[slot] = key, hv[slot] = m.nn;
                    for (int k = 0; k < 3; k++) m.xyz[3 * (size_t)m.nn + k] = 0.5 * (m.xyz[3 * (size_t)a + k] + m.xyz[3 * (size_t)b + k]);
                    m.nn++;
                }
                c[4 + q] = hv[slot];
            }
        }
    free(hk), free(hv);
    return m;
}

/* ---- loads and solves --------------------------------------------------------------------------------------------- */

static void elem_X(const Mesh *m, int e, double (*X)[3]) {
    for (int a = 0; a < m->npe; a++) memcpy(X[a], m->xyz + 3 * (size_t)m->conn[(size_t)m->npe * e + a], 3 * sizeof(double));
}

/* consistent nodal forces of a traction field on the boundary faces whose nodes all satisfy pick(); traction(x, n, t) */
typedef bool (*PickFn)(const double *x, void *ctx);
typedef void (*TractFn)(const double *x, const double *n, double *t, void *ctx);

static void add_face_loads(const Mesh *m, PickFn pick, void *pctx, TractFn tr, void *tctx, double *force) {
    double X[10][3], fe[30], area, nrm[3], zero[3] = {0, 0, 0};
    for (int e = 0; e < m->ne; e++) {
        elem_X(m, e, X);
        int nfaces = m->elem_type ? 4 : 6;
        for (int f = 0; f < nfaces; f++) {
            int idx[6], nf = m->elem_type ? tet_face_nodes(m->elem_type, f, idx) : 4; /* TET10: corners, then mid-edge nodes */
            if (!m->elem_type)
                for (int q = 0; q < 4; q++) idx[q] = HEX8_FACE_NODES[f][q];
            /* picked by its corners (a mid-edge node of a TET10 face on a polygonal circle lies inside it) */
            bool all = true;
            double c[3] = {0, 0, 0};
            int ncorner = m->elem_type ? 3 : 4;
            for (int q = 0; q < nf; q++) {
                const double *x = X[idx[q]];
                if (q < ncorner) {
                    all &= pick(x, pctx);
                    for (int k = 0; k < 3; k++) c[k] += x[k] / ncorner;
                }
            }
            if (!all) continue;
            if (m->elem_type) tet_face_load(m->elem_type, (const double (*)[3])X, f, zero, fe, &area, nrm);
            else hex8_face_load(X, f, zero, fe, &area, nrm);
            double t[3];
            tr(c, nrm, t, tctx);
            if (m->elem_type) tet_face_load(m->elem_type, (const double (*)[3])X, f, t, fe, &area, nrm);
            else hex8_face_load(X, f, t, fe, &area, nrm);
            for (int a = 0; a < m->npe; a++)
                for (int k = 0; k < 3; k++) force[3 * (size_t)m->conn[(size_t)m->npe * e + a] + k] += fe[3 * a + k];
        }
    }
}

static const SolidMaterial ALSI = {70e9, 0.33, 2670};

static bool solve(const Mesh *m, const unsigned char *fixed, const double *force, const double *eps0, const CmapSet *set, SolidResult *res) {
    HexModel hm = {.nnodes = m->nn, .nelems = m->ne, .xyz = m->xyz, .conn = m->conn, .nmat = 1, .mat = &ALSI, .formulation = HEX8_INCOMPATIBLE,
                   .elem_type = m->elem_type};
    SolidLoads L = {fixed, NULL, force, eps0, {0, 0, 0}, set};
    SolidOptions o = {.solver = SOLID_SOLVER_DIRECT};
    char err[512] = "";
    bool ok = solid_solve(&hm, &L, &o, res, err, sizeof err);
    if (!ok) printf("    solve failed: %s\n", err);
    return ok;
}

static void rotz(double t, double R[9]) {
    double c = cos(t), s = sin(t);
    double r[9] = {c, -s, 0, s, c, 0, 0, 0, 1};
    memcpy(R, r, sizeof r);
}

/* ---- C1 map algebra -------------------------------------------------------------------------------------------- */

static void c1_algebra(void) {
    printf("== C1 constraint map algebra\n");
    char err[512];
    /* plain: the classic numbering */
    unsigned char used[4] = {1, 1, 1, 1}, fx[12] = {0};
    fx[1] = fx[5] = 1;
    Cmap c;
    bool ok = cmap_build(&c, 4, 3, used, fx, NULL, NULL, err, sizeof err);
    int expect = 0, same = 1;
    for (int i = 0; i < 12; i++) {
        int want = fx[i] ? -1 : expect++;
        same &= c.plain_eq[i] == want;
    }
    CHECK(ok && cmap_is_plain(&c) && same && c.neq == 10, "a plain model keeps the classic numbering (10 unknowns, held components -1)");
    cmap_free(&c);
    /* sliding node */
    CmapSlide sl = {2, {1, 2, 2}};
    CmapSet set = {.nslide = 1, .slide = &sl};
    ok = cmap_build(&c, 4, 3, used, NULL, NULL, &set, err, sizeof err);
    double nn[3] = {1 / 3.0, 2 / 3.0, 2 / 3.0}, worst = 0, ortho = 0;
    if (ok) {
        /* rows as columns of the 3x2 matrix of node 2's unknowns */
        int first = -1;
        for (int k = 0; k < 3; k++) {
            const int *q;
            const double *w;
            int n = cmap_row(&c, 2, k, &q, &w);
            for (int i = 0; i < n; i++) first = first < 0 || q[i] < first ? q[i] : first;
        }
        double T[3][2] = {{0}};
        for (int k = 0; k < 3; k++) {
            const int *q;
            const double *w;
            int n = cmap_row(&c, 2, k, &q, &w);
            for (int i = 0; i < n; i++) T[k][q[i] - first] = w[i];
        }
        for (int j = 0; j < 2; j++) worst = fmax(worst, fabs(nn[0] * T[0][j] + nn[1] * T[1][j] + nn[2] * T[2][j]));
        ortho = fabs(T[0][0] * T[0][1] + T[1][0] * T[1][1] + T[2][0] * T[2][1]);
        for (int j = 0; j < 2; j++) ortho = fmax(ortho, fabs(T[0][j] * T[0][j] + T[1][j] * T[1][j] + T[2][j] * T[2][j] - 1));
    }
    CHECK(ok && !c.node_plain[2] && c.neq == 11 && worst < 1e-15 && ortho < 1e-15,
          "a sliding node keeps two orthonormal tangential unknowns (n.u residual %.1e, orthonormality %.1e)", worst, ortho);
    cmap_free(&c);
    /* repeated direction: agreeing and disagreeing */
    unsigned char fx2[12] = {0};
    double val[12] = {0};
    fx2[3 * 1 + 0] = 1;
    CmapSlide s2 = {1, {1, 0, 0}};
    CmapSet set2 = {.nslide = 1, .slide = &s2};
    ok = cmap_build(&c, 4, 3, used, fx2, val, &set2, err, sizeof err);
    CHECK(ok, "a sliding normal along a held component with the same value is accepted");
    cmap_free(&c);
    val[3] = 1e-3;
    ok = cmap_build(&c, 4, 3, used, fx2, val, &set2, err, sizeof err);
    CHECK(!ok, "a sliding normal along a component held at 1 mm is refused (%s)", ok ? "" : err);
    cmap_free(&c);
    /* coupling along a held direction */
    int cn[2] = {1, 3};
    CmapCouple cp = {2, cn, {1, 0, 0}, 0};
    CmapSet set3 = {.ncouple = 1, .couple = &cp};
    val[3] = 0;
    ok = cmap_build(&c, 4, 3, used, fx2, val, &set3, err, sizeof err);
    CHECK(!ok, "a coupling along a held direction is refused (%s)", ok ? "" : err);
    cmap_free(&c);
    /* tie chain and cycle */
    CmapTie ties[2] = {{.node = 3, .nmaster = 1, .master = {2}, .w = {0.5}}, {.node = 2, .nmaster = 2, .master = {0, 1}, .w = {0.25, 0.75}}};
    CmapSet set4 = {.ntie = 2, .tie = ties};
    ok = cmap_build(&c, 4, 1, used, NULL, NULL, &set4, err, sizeof err);
    double w0 = 0, w1 = 0;
    if (ok) {
        const int *q;
        const double *w;
        int n = cmap_row(&c, 3, 0, &q, &w);
        for (int i = 0; i < n; i++) {
            if (q[i] == c.plain_eq[0]) w0 = w[i];
            if (q[i] == c.plain_eq[1]) w1 = w[i];
        }
    }
    CHECK(ok && fabs(w0 - 0.125) < 1e-15 && fabs(w1 - 0.375) < 1e-15, "a tie chain resolves to the product of its weights (%.4g, %.4g)", w0, w1);
    cmap_free(&c);
    CmapTie cyc[2] = {{.node = 3, .nmaster = 1, .master = {2}, .w = {1}}, {.node = 2, .nmaster = 1, .master = {3}, .w = {1}}};
    CmapSet set5 = {.ntie = 2, .tie = cyc};
    ok = cmap_build(&c, 4, 1, used, NULL, NULL, &set5, err, sizeof err);
    CHECK(!ok, "a tie cycle is refused (%s)", ok ? "" : err);
    cmap_free(&c);
    unsigned char fx3[4] = {0, 0, 0, 1};
    CmapTie t1 = {.node = 3, .nmaster = 1, .master = {0}, .w = {1}};
    CmapSet set6 = {.ntie = 1, .tie = &t1};
    ok = cmap_build(&c, 4, 1, used, fx3, NULL, &set6, err, sizeof err);
    CHECK(!ok, "a tied node held where its master is free is refused (%s)", ok ? "" : err);
    cmap_free(&c);
}

/* ---- C2 patch test --------------------------------------------------------------------------------------------- */

typedef struct {
    double Q[9];
    double L, s0;
} PatchCtx;

static bool on_far_face(const double *x, void *v) { /* local coordinate x' = Q^T x equals L */
    PatchCtx *p = v;
    double xl = p->Q[0] * x[0] + p->Q[3] * x[1] + p->Q[6] * x[2];
    return fabs(xl - p->L) < 1e-9 * p->L;
}

static void uniform_tension(const double *x, const double *n, double *t, void *v) {
    PatchCtx *p = v;
    for (int k = 0; k < 3; k++) t[k] = p->s0 * p->Q[3 * k]; /* sigma n with sigma = s0 e1' e1'^T and n = e1' */
}

static void axis_angle(const double ax[3], double ang, double Q[9]) {
    double a[3] = {ax[0], ax[1], ax[2]}, n = sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
    for (int k = 0; k < 3; k++) a[k] /= n;
    double c = cos(ang), s = sin(ang), C = 1 - c;
    double q[9] = {c + a[0] * a[0] * C,        a[0] * a[1] * C - a[2] * s, a[0] * a[2] * C + a[1] * s,
                   a[1] * a[0] * C + a[2] * s, c + a[1] * a[1] * C,        a[1] * a[2] * C - a[0] * s,
                   a[2] * a[0] * C - a[1] * s, a[2] * a[1] * C + a[0] * s, c + a[2] * a[2] * C};
    memcpy(Q, q, sizeof q);
}

static void c2_patch(int tets) {
    printf("== C2 patch test with three sliding planes turned off every axis (%s)\n", tets ? "TET10" : "HEX8");
    PatchCtx p = {.L = 0.01, .s0 = 50e6};
    double ax[3] = {1, 2, 3};
    axis_angle(ax, 30 * PI / 180, p.Q);
    Mesh h = block_hex(p.L, 3, p.Q), m = tets ? hex_to_tet10(&h) : h;
    if (tets) mesh_free(&h);
    double *force = calloc(3 * (size_t)m.nn, sizeof(double));
    add_face_loads(&m, on_far_face, &p, uniform_tension, &p, force);
    /* sliding on the faces x' = 0, y' = 0, z' = 0 */
    CmapSlide *sl = malloc(3 * (size_t)m.nn * sizeof *sl);
    int ns = 0;
    for (int i = 0; i < m.nn; i++) {
        const double *x = m.xyz + 3 * (size_t)i;
        for (int d = 0; d < 3; d++) {
            double xl = p.Q[d] * x[0] + p.Q[3 + d] * x[1] + p.Q[6 + d] * x[2];
            if (fabs(xl) < 1e-12) sl[ns++] = (CmapSlide){i, {p.Q[d], p.Q[3 + d], p.Q[6 + d]}};
        }
    }
    CmapSet set = {.nslide = ns, .slide = sl};
    unsigned char *fixed = calloc(3 * (size_t)m.nn, 1);
    SolidResult r;
    bool ok = solve(&m, fixed, force, NULL, &set, &r);
    double worst = 0;
    if (ok) {
        /* exact stress: s0 e1' e1'^T in global coordinates, Voigt xx yy zz xy yz zx */
        double e1[3] = {p.Q[0], p.Q[3], p.Q[6]};
        double ex[6] = {p.s0 * e1[0] * e1[0], p.s0 * e1[1] * e1[1], p.s0 * e1[2] * e1[2], p.s0 * e1[0] * e1[1], p.s0 * e1[1] * e1[2],
                        p.s0 * e1[2] * e1[0]};
        int ng = r.gp_per_elem ? r.gp_per_elem : 8;
        for (int e = 0; e < m.ne; e++)
            for (int g = 0; g < ng; g++)
                for (int k = 0; k < 6; k++) worst = fmax(worst, fabs(r.gp_stress[(size_t)6 * (ng * (size_t)e + g) + k] - ex[k]) / p.s0);
    }
    double en = ok ? fabs(r.strain_energy - 0.5 * r.external_work) / fabs(r.strain_energy) : 1;
    /* reaction on the plane x' = 0 against the applied force along e1' */
    double react = 0, applied = 0;
    if (ok)
        for (int i = 0; i < m.nn; i++) {
            const double *x = m.xyz + 3 * (size_t)i;
            double xl = p.Q[0] * x[0] + p.Q[3] * x[1] + p.Q[6] * x[2];
            double e1r = p.Q[0] * r.reaction[3 * i] + p.Q[3] * r.reaction[3 * i + 1] + p.Q[6] * r.reaction[3 * i + 2];
            double e1f = p.Q[0] * force[3 * i] + p.Q[3] * force[3 * i + 1] + p.Q[6] * force[3 * i + 2];
            if (fabs(xl) < 1e-12) react += e1r;
            applied += e1f;
        }
    CHECK(ok && worst < 1e-8, "every Gauss point carries the uniaxial stress (largest deviation %.2e of the stress)", worst);
    CHECK(ok && en < 1e-10 && r.equilibrium_error < 1e-10, "energy %.2e, equilibrium %.2e", en, ok ? r.equilibrium_error : 1.0);
    CHECK(ok && fabs(react + applied) < 1e-8 * fabs(applied), "the plane x' = 0 carries the applied force: %.6g N against %.6g N", react, applied);
    if (ok) solid_result_free(&r);
    free(force), free(sl), free(fixed);
    mesh_free(&m);
}

/* ---- C3 cyclic ring under pressure -------------------------------------------------------------------------- */

typedef struct {
    double a, b, p;
} RingCtx;

static bool on_inner(const double *x, void *v) {
    RingCtx *c = v;
    return fabs(hypot(x[0], x[1]) - c->a) < 1e-9;
}

static void pressure_tr(const double *x, const double *n, double *t, void *v) {
    RingCtx *c = v;
    for (int k = 0; k < 3; k++) t[k] = -c->p * n[k];
}

/* cyclic ties: every node on the cut at angle t1 tied to the node on the cut at t0 that it turns back onto */
static int cyclic_ties(const Mesh *m, double t0, double t1, CmapTie *ties) {
    double R[9];
    rotz(t1 - t0, R);
    int nt = 0;
    for (int i = 0; i < m->nn; i++) {
        const double *x = m->xyz + 3 * (size_t)i;
        double r = hypot(x[0], x[1]);
        if (r < 1e-12 || fabs(atan2(x[1], x[0]) - t1) > 1e-9) continue;
        /* the image on cut A */
        double y[3] = {R[0] * x[0] + R[3] * x[1], R[1] * x[0] + R[4] * x[1], x[2]}; /* R^T x */
        int best = -1;
        double bd = INFINITY;
        for (int j = 0; j < m->nn; j++) {
            const double *z = m->xyz + 3 * (size_t)j;
            double d = (z[0] - y[0]) * (z[0] - y[0]) + (z[1] - y[1]) * (z[1] - y[1]) + (z[2] - y[2]) * (z[2] - y[2]);
            if (d < bd) bd = d, best = j;
        }
        if (bd > 1e-18) continue;
        CmapTie *t = &ties[nt++];
        memset(t, 0, sizeof *t);
        t->node = i, t->nmaster = 1, t->master[0] = best, t->w[0] = 1;
        memcpy(t->R, R, sizeof R);
    }
    return nt;
}

static double lame_ur(double a, double b, double p, double E, double nu, double r) {
    double A = p * a * a / (b * b - a * a), B = p * a * a * b * b / (b * b - a * a);
    return r / E * ((1 - nu) * A + (1 + nu) * B / (r * r));
}

static void c3_cyclic_pressure(int tets) {
    printf("== C3 cyclic ring under pressure, 30 degree sector against the full ring (%s)\n", tets ? "TET10" : "HEX8");
    RingCtx rc = {0.080, 0.087, 6e6};
    double H = 0.006, phi = 30 * PI / 180;
    int nr = 3, nz = 2, ntf = 72, nts = 6;
    Mesh hf = ring_hex(rc.a, rc.b, 0, 2 * PI, H, nr, ntf, nz, true), hs = ring_hex(rc.a, rc.b, 0, phi, H, nr, nts, nz, false);
    Mesh mf = tets ? hex_to_tet10(&hf) : hf, ms = tets ? hex_to_tet10(&hs) : hs;
    if (tets) mesh_free(&hf), mesh_free(&hs);
    Mesh *ms_p[2] = {&mf, &ms};
    SolidResult res[2];
    bool ok[2];
    CmapTie *ties = NULL;
    int ntie = 0;
    for (int w = 0; w < 2; w++) {
        Mesh *m = ms_p[w];
        double *force = calloc(3 * (size_t)m->nn, sizeof(double));
        add_face_loads(m, on_inner, &rc, pressure_tr, &rc, force);
        unsigned char *fixed = calloc(3 * (size_t)m->nn, 1);
        for (int i = 0; i < m->nn; i++)
            if (fabs(m->xyz[3 * (size_t)i + 2]) < 1e-12) fixed[3 * (size_t)i + 2] = 1;
        /* against turning: one node at the base of the inner surface, mid-sector, slides normal to the circumference */
        double tm = w ? 0.5 * phi : 0;
        int hold = -1;
        double bd = INFINITY;
        for (int i = 0; i < m->nn; i++) {
            const double *x = m->xyz + 3 * (size_t)i;
            double d = hypot(x[0] - rc.a * cos(tm), x[1] - rc.a * sin(tm)) + fabs(x[2]);
            if (d < bd) bd = d, hold = i;
        }
        const double *xh = m->xyz + 3 * (size_t)hold;
        double th = atan2(xh[1], xh[0]);
        CmapSlide sl[3] = {{hold, {-sin(th), cos(th), 0}}};
        int nsl = 1;
        if (!w) { /* the full ring also needs its in-plane translation held: two more nodes at 90 and 180 degrees */
            for (int q = 1; q <= 2; q++) {
                double tq = q * PI / 2;
                int hq = -1;
                double bq = INFINITY;
                for (int i = 0; i < m->nn; i++) {
                    const double *x = m->xyz + 3 * (size_t)i;
                    double d = hypot(x[0] - rc.a * cos(tq), x[1] - rc.a * sin(tq)) + fabs(x[2]);
                    if (d < bq) bq = d, hq = i;
                }
                sl[nsl++] = (CmapSlide){hq, {-sin(tq), cos(tq), 0}};
            }
        }
        CmapSet set = {.nslide = nsl, .slide = sl};
        if (w) {
            ties = malloc((size_t)m->nn * sizeof *ties);
            ntie = cyclic_ties(m, 0, phi, ties);
            set.ntie = ntie, set.tie = ties;
        }
        ok[w] = solve(m, fixed, force, NULL, &set, &res[w]);
        if (w && ok[w]) {
            /* C6: the same sector held only axially turns about its axis */
            HexModel hm = {.nnodes = m->nn, .nelems = m->ne, .xyz = m->xyz, .conn = m->conn, .nmat = 1, .mat = &ALSI, .elem_type = m->elem_type};
            CmapSet only_ties = {.ntie = ntie, .tie = ties};
            ConstraintReport rep;
            bool fine = solid_check_constraints_set(&hm, fixed, &only_ties, &rep);
            double off = INFINITY;
            char text[1024] = "";
            if (!fine && rep.nissues == 1 && rep.issue[0].free_modes == 1) {
                const ConstraintIssue *is = &rep.issue[0];
                const double *v = is->modes[0];
                double rr = sqrt(v[3] * v[3] + v[4] * v[4] + v[5] * v[5]);
                /* the axis point p = c + L (r x t) / |r|^2 must lie on the z axis */
                double px = is->centroid[0] + is->scale * (v[4] * v[2] - v[5] * v[1]) / (rr * rr);
                double py = is->centroid[1] + is->scale * (v[5] * v[0] - v[3] * v[2]) / (rr * rr);
                off = hypot(px, py) / is->scale + hypot(v[3], v[4]) / rr;
                constraint_issue_text(is, text, sizeof text);
            }
            if (!tets) CHECK(!fine && off < 1e-6, "C6: the sector held only axially is refused, free to turn about the z axis (%s)", text);
            HexModel hm2 = hm;
            CmapSet full = set;
            fine = solid_check_constraints_set(&hm2, fixed, &full, &rep);
            if (!tets) CHECK(fine, "C6: with the sliding node it is held");
        }
        free(force), free(fixed);
    }
    if (ok[0] && ok[1]) {
        /* sector nodes against the full ring's node at the same position */
        double dmax = 0, umax = 0, lame = 0, ur_mean = 0, ur_min = INFINITY, ur_max = -INFINITY;
        int ninner = 0;
        for (int i = 0; i < ms.nn; i++) {
            const double *x = ms.xyz + 3 * (size_t)i;
            int best = -1;
            double bd = INFINITY;
            for (int j = 0; j < mf.nn; j++) {
                const double *z = mf.xyz + 3 * (size_t)j;
                double d = fabs(z[0] - x[0]) + fabs(z[1] - x[1]) + fabs(z[2] - x[2]);
                if (d < bd) bd = d, best = j;
            }
            for (int k = 0; k < 3; k++) {
                dmax = fmax(dmax, fabs(res[1].u[3 * i + k] - res[0].u[3 * (size_t)best + k]));
                umax = fmax(umax, fabs(res[0].u[3 * (size_t)best + k]));
            }
            double r = hypot(x[0], x[1]);
            if (fabs(r - rc.a) < 1e-9) {
                double ur = (res[1].u[3 * i] * x[0] + res[1].u[3 * i + 1] * x[1]) / r;
                double ex = lame_ur(rc.a, rc.b, rc.p, ALSI.E, ALSI.nu, rc.a);
                lame = fmax(lame, fabs(ur - ex) / ex);
                ur_mean += ur, ninner++, ur_min = fmin(ur_min, ur), ur_max = fmax(ur_max, ur);
            }
        }
        ur_mean /= ninner > 0 ? ninner : 1;
        CHECK(dmax < 1e-9 * umax, "the sector equals the full ring: largest difference %.2e of the largest displacement", dmax / umax);
        CHECK(lame < 0.01, "inner radial displacement within %.3f %% of Lame (%.5f mm mean, %.5f mm exact)", 100 * lame, 1e3 * ur_mean,
              1e3 * lame_ur(rc.a, rc.b, rc.p, ALSI.E, ALSI.nu, rc.a));
        /* the force across cut B (theta = phi), along the hoop direction there: the hoop resultant of the sector */
        double fb = 0, fa = 0;
        for (int i = 0; i < ms.nn; i++) {
            const double *x = ms.xyz + 3 * (size_t)i;
            double t = atan2(x[1], x[0]);
            if (fabs(t - phi) < 1e-9) fb += -sin(phi) * res[1].reaction[3 * i] + cos(phi) * res[1].reaction[3 * i + 1];
            if (fabs(t) < 1e-9) fa += res[1].reaction[3 * i + 1];
        }
        double hoop = rc.p * rc.a * H; /* integral of sigma_theta over the cut: p a h for a thick ring (equilibrium of a half) */
        CHECK(fabs(fabs(fb) - hoop) < 0.01 * hoop && fabs(fabs(fa) - hoop) < 0.01 * hoop, "the force across each cut is the hoop resultant: %.5g N and %.5g N against %.5g N",
              fabs(fb), fabs(fa), hoop);
        CHECK(fabs(res[1].strain_energy - 0.5 * res[1].external_work) < 1e-8 * res[1].strain_energy && res[1].equilibrium_error < 1e-8,
              "sector energy %.2e, equilibrium %.2e", fabs(res[1].strain_energy - 0.5 * res[1].external_work) / res[1].strain_energy,
              res[1].equilibrium_error);
    } else {
        CHECK(false, "both solves ran");
    }
    for (int w = 0; w < 2; w++)
        if (ok[w]) solid_result_free(&res[w]);
    free(ties);
    mesh_free(&mf), mesh_free(&ms);
}

/* ---- C4 cyclic torsion ----------------------------------------------------------------------------------------- */

typedef struct {
    double a, b, H, T, J;
} TubeCtx;

static bool on_top(const double *x, void *v) { return fabs(x[2] - ((TubeCtx *)v)->H) < 1e-9; }

static void torsion_tr(const double *x, const double *n, double *t, void *v) {
    TubeCtx *c = v;
    double r = hypot(x[0], x[1]), tau = c->T * r / c->J;
    t[0] = -tau * x[1] / r, t[1] = tau * x[0] / r, t[2] = 0;
}

static void c4_cyclic_torsion(int tets) {
    printf("== C4 cyclic torsion of a tube, 45 degree sector against the full tube (%s)\n", tets ? "TET10" : "HEX8");
    TubeCtx tc = {0.020, 0.025, 0.030, 200.0, 0};
    tc.J = PI / 2 * (pow(tc.b, 4) - pow(tc.a, 4));
    double phi = 45 * PI / 180;
    int nr = 3, nz = 8;
    Mesh hf = ring_hex(tc.a, tc.b, 0, 2 * PI, tc.H, nr, 48, nz, true), hs = ring_hex(tc.a, tc.b, 0, phi, tc.H, nr, 6, nz, false);
    Mesh mf = tets ? hex_to_tet10(&hf) : hf, ms = tets ? hex_to_tet10(&hs) : hs;
    if (tets) mesh_free(&hf), mesh_free(&hs);
    Mesh *mm[2] = {&mf, &ms};
    SolidResult res[2];
    bool ok[2];
    CmapTie *ties = NULL;
    for (int w = 0; w < 2; w++) {
        Mesh *m = mm[w];
        double *force = calloc(3 * (size_t)m->nn, sizeof(double));
        add_face_loads(m, on_top, &tc, torsion_tr, &tc, force);
        unsigned char *fixed = calloc(3 * (size_t)m->nn, 1);
        for (int i = 0; i < m->nn; i++)
            if (fabs(m->xyz[3 * (size_t)i + 2]) < 1e-12) memset(fixed + 3 * (size_t)i, 1, 3);
        CmapSet set = {0};
        if (w) {
            ties = malloc((size_t)m->nn * sizeof *ties);
            set.ntie = cyclic_ties(m, 0, phi, ties), set.tie = ties;
        }
        ok[w] = solve(m, fixed, force, NULL, &set, &res[w]);
        free(force), free(fixed);
    }
    if (ok[0] && ok[1]) {
        double dmax = 0, umax = 0;
        for (int i = 0; i < ms.nn; i++) {
            const double *x = ms.xyz + 3 * (size_t)i;
            int best = -1;
            double bd = INFINITY;
            for (int j = 0; j < mf.nn; j++) {
                const double *z = mf.xyz + 3 * (size_t)j;
                double d = fabs(z[0] - x[0]) + fabs(z[1] - x[1]) + fabs(z[2] - x[2]);
                if (d < bd) bd = d, best = j;
            }
            for (int k = 0; k < 3; k++) {
                dmax = fmax(dmax, fabs(res[1].u[3 * i + k] - res[0].u[3 * (size_t)best + k]));
                umax = fmax(umax, fabs(res[0].u[3 * (size_t)best + k]));
            }
        }
        CHECK(dmax < 1e-9 * umax, "the sector equals the full tube: largest difference %.2e of the largest displacement", dmax / umax);
        /* shear stress tau_theta_z at the Gauss points of elements at mid-height, against T r / J */
        double worst = 0;
        int ng = res[1].gp_per_elem ? res[1].gp_per_elem : 8, cnt = 0;
        for (int e = 0; e < ms.ne; e++) {
            double X[10][3], c[3] = {0, 0, 0};
            elem_X(&ms, e, X);
            int nc = tets ? 4 : 8;
            for (int a = 0; a < nc; a++)
                for (int k = 0; k < 3; k++) c[k] += X[a][k] / nc;
            if (fabs(c[2] - 0.5 * tc.H) > 0.6 * tc.H / nz) continue;
            /* element mean of tau_theta_z = -sin t tau_zx + cos t tau_yz, at the element centroid */
            double t = atan2(c[1], c[0]), r = hypot(c[0], c[1]), mean = 0;
            for (int g = 0; g < ng; g++) {
                const double *s = res[1].gp_stress + (size_t)6 * (ng * (size_t)e + g);
                mean += (-sin(t) * s[5] + cos(t) * s[4]) / ng;
            }
            double ex = tc.T * r / tc.J;
            worst = fmax(worst, fabs(mean - ex) / (tc.T * tc.b / tc.J));
            cnt++;
        }
        CHECK(cnt > 0 && worst < 0.02, "shear stress at mid-height within %.2f %% of T r / J (%d elements, element means)", 100 * worst, cnt);
    } else {
        CHECK(false, "both solves ran");
    }
    for (int w = 0; w < 2; w++)
        if (ok[w]) solid_result_free(&res[w]);
    free(ties);
    mesh_free(&mf), mesh_free(&ms);
}

/* ---- C5 coupled end ------------------------------------------------------------------------------------------------ */

typedef struct {
    double a, b, Ta, Tb, T0, alpha, E, nu;
} ThermCyl;

static double dT_at(const ThermCyl *c, double r) { return c->Ta + (c->Tb - c->Ta) * log(r / c->a) / log(c->b / c->a) - c->T0; }

static double int_dT_r(const ThermCyl *c, double r) { /* integral from a to r of dT(s) s ds */
    double c0 = c->Ta - c->T0, c1 = (c->Tb - c->Ta) / log(c->b / c->a);
    return c0 * (r * r - c->a * c->a) / 2 + c1 * (r * r / 2 * log(r / c->a) - r * r / 4 + c->a * c->a / 4);
}

static void tg_stress(const ThermCyl *c, double r, double s[3]) { /* sigma_r, sigma_theta, sigma_z with free ends */
    double k = c->alpha * c->E / (1 - c->nu), Ib = int_dT_r(c, c->b), Ir = int_dT_r(c, r), d = c->b * c->b - c->a * c->a;
    s[0] = k / (r * r) * ((r * r - c->a * c->a) / d * Ib - Ir);
    s[1] = k / (r * r) * ((r * r + c->a * c->a) / d * Ib + Ir - dT_at(c, r) * r * r);
    s[2] = k * (2 / d * Ib - dT_at(c, r));
}

static double mean_corner_radius(const double (*X)[3], int nc) {
    double r = 0;
    for (int a = 0; a < nc; a++) r += hypot(X[a][0], X[a][1]) / nc;
    return r;
}

static void c5_coupled(void) {
    printf("== C5 coupled end: generalized plane strain of a hollow cylinder (HEX8)\n");
    ThermCyl tcyl = {0.080, 0.087, 473.15, 323.15, 293.15, 21e-6, ALSI.E, ALSI.nu};
    double H = 0.006, t0 = 20 * PI / 180, t1 = t0 + PI / 2;
    int nr = 16, nt = 24, nz = 2;
    Mesh m = ring_hex(tcyl.a, tcyl.b, t0, t1, H, nr, nt, nz, false);
    double *eps0 = calloc(6 * (size_t)m.ne, sizeof(double));
    for (int e = 0; e < m.ne; e++) {
        double X[8][3], c[3] = {0, 0, 0};
        elem_X(&m, e, X);
        for (int a = 0; a < 8; a++)
            for (int k = 0; k < 3; k++) c[k] += X[a][k] / 8;
        double th = tcyl.alpha * dT_at(&tcyl, mean_corner_radius((const double (*)[3])X, 8));
        eps0[6 * (size_t)e] = eps0[6 * (size_t)e + 1] = eps0[6 * (size_t)e + 2] = th;
    }
    unsigned char *fixed = calloc(3 * (size_t)m.nn, 1);
    CmapSlide *sl = malloc((size_t)m.nn * 2 * sizeof *sl);
    int ns = 0, *top = malloc((size_t)m.nn * sizeof(int)), ntop = 0;
    for (int i = 0; i < m.nn; i++) {
        const double *x = m.xyz + 3 * (size_t)i;
        double t = atan2(x[1], x[0]);
        if (fabs(x[2]) < 1e-12) fixed[3 * (size_t)i + 2] = 1;
        if (fabs(x[2] - H) < 1e-12) top[ntop++] = i;
        if (fabs(t - t0) < 1e-9) sl[ns++] = (CmapSlide){i, {-sin(t0), cos(t0), 0}};
        if (fabs(t - t1) < 1e-9) sl[ns++] = (CmapSlide){i, {-sin(t1), cos(t1), 0}};
    }
    CmapCouple cp = {ntop, top, {0, 0, 1}, 0};
    CmapSet set = {.nslide = ns, .slide = sl, .ncouple = 1, .couple = &cp};
    SolidResult r;
    bool ok = solve(&m, fixed, NULL, eps0, &set, &r);
    if (ok) {
        double d = tcyl.b * tcyl.b - tcyl.a * tcyl.a, ez = tcyl.alpha * 2 / d * int_dT_r(&tcyl, tcyl.b);
        double w_ex = ez * H, w = r.couple_w[0];
        CHECK(fabs(w - w_ex) < 0.005 * fabs(w_ex), "the shared axial displacement %.6g mm against %.6g mm (alpha L mean dT)", 1e3 * w, 1e3 * w_ex);
        double fz = 0, Aend = PI / 4 * d;
        for (int i = 0; i < ntop; i++) fz += r.reaction[3 * (size_t)top[i] + 2];
        double scale = ALSI.E * tcyl.alpha * 150 * Aend;
        CHECK(fabs(fz) < 1e-9 * scale, "the coupled face carries no axial force: %.3g N (scale %.3g N)", fz, scale);
        double smax = 0, worst[3] = {0, 0, 0};
        for (int e = 0; e < m.ne; e++) {
            double X[8][3], c[3] = {0, 0, 0};
            elem_X(&m, e, X);
            for (int a = 0; a < 8; a++)
                for (int k = 0; k < 3; k++) c[k] += X[a][k] / 8;
            double rr = mean_corner_radius((const double (*)[3])X, 8), ex[3];
            tg_stress(&tcyl, rr, ex);
            for (int k = 0; k < 3; k++) smax = fmax(smax, fabs(ex[k]));
        }
        for (int e = 0; e < m.ne; e++) {
            double X[8][3], c[3] = {0, 0, 0};
            elem_X(&m, e, X);
            for (int a = 0; a < 8; a++)
                for (int k = 0; k < 3; k++) c[k] += X[a][k] / 8;
            if (fabs(c[2] - 0.5 * H) > 0.6 * H / nz) continue;
            double rr = mean_corner_radius((const double (*)[3])X, 8), t = atan2(c[1], c[0]), ex[3], s[6] = {0};
            tg_stress(&tcyl, rr, ex);
            for (int g = 0; g < 8; g++)
                for (int k = 0; k < 6; k++) s[k] += r.gp_stress[48 * (size_t)e + 6 * g + k] / 8;
            double cs = cos(t), sn = sin(t);
            double sr = cs * cs * s[0] + sn * sn * s[1] + 2 * sn * cs * s[3], st = sn * sn * s[0] + cs * cs * s[1] - 2 * sn * cs * s[3];
            worst[0] = fmax(worst[0], fabs(sr - ex[0]) / smax);
            worst[1] = fmax(worst[1], fabs(st - ex[1]) / smax);
            worst[2] = fmax(worst[2], fabs(s[2] - ex[2]) / smax);
        }
        CHECK(worst[0] < 0.02 && worst[1] < 0.02 && worst[2] < 0.02,
              "element-mean stresses at mid-height within %.2f %%, %.2f %%, %.2f %% (r, theta, z) of the largest closed-form stress %.1f MPa",
              100 * worst[0], 100 * worst[1], 100 * worst[2], 1e-6 * smax);
        CHECK(r.equilibrium_error < 1e-8, "equilibrium error %.2e", r.equilibrium_error);
        solid_result_free(&r);
    } else {
        CHECK(false, "the coupled solve ran");
    }
    free(eps0), free(fixed), free(sl), free(top);
    mesh_free(&m);
    /* a bar with a coupled end and a resultant */
    double I9[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, L = 0.02;
    Mesh b = block_hex(L, 4, I9);
    unsigned char *fx = calloc(3 * (size_t)b.nn, 1);
    int *end = malloc((size_t)b.nn * sizeof(int)), nend = 0;
    CmapSlide *bs = malloc((size_t)b.nn * sizeof *bs);
    int nbs = 0;
    for (int i = 0; i < b.nn; i++) {
        const double *x = b.xyz + 3 * (size_t)i;
        if (fabs(x[2]) < 1e-12) fx[3 * (size_t)i + 2] = 1;
        if (fabs(x[2] - L) < 1e-12) end[nend++] = i;
        if (fabs(x[0]) < 1e-12) bs[nbs++] = (CmapSlide){i, {1, 0, 0}};
        if (fabs(x[1]) < 1e-12) bs[nbs++] = (CmapSlide){i, {0, 1, 0}};
    }
    double F = 1000;
    CmapCouple bc = {nend, end, {0, 0, 1}, F};
    CmapSet bset = {.nslide = nbs, .slide = bs, .ncouple = 1, .couple = &bc};
    SolidResult br;
    ok = solve(&b, fx, NULL, NULL, &bset, &br);
    double ex = F * L / (ALSI.E * L * L);
    CHECK(ok && fabs(br.couple_w[0] - ex) < 1e-8 * ex, "a coupled end under %.0f N extends by %.8g um against F L / (E A) = %.8g um", F,
          ok ? 1e6 * br.couple_w[0] : 0.0, 1e6 * ex);
    if (ok) solid_result_free(&br);
    free(fx), free(end), free(bs);
    mesh_free(&b);
}

/* ---- C7 cyclic temperatures ---------------------------------------------------------------------------------- */

static bool heated(const Mesh *m, int e, double t0) { /* within 5 degrees of the middle of a 30 degree span measured from t0 */
    double c[2] = {0, 0};
    int nc = m->elem_type ? 4 : 8;
    for (int a = 0; a < nc; a++)
        for (int k = 0; k < 2; k++) c[k] += m->xyz[3 * (size_t)m->conn[(size_t)m->npe * e + a] + k] / nc;
    double t = atan2(c[1], c[0]) - t0, span = 30 * PI / 180;
    t = fmod(fmod(t, span) + span, span);
    return fabs(t - 0.5 * span) < 5 * PI / 180;
}

static bool c7_solve(const Mesh *m, double b, double t0, const CmapTie *ties, int ntie, double *T, double *bal) {
    static const double kk = 110, cp = 900, rho = 2670, tref = 300; /* constants: one-point tables */
    ThermalMaterial mat = {.k = {1, &tref, &kk}, .cp = {1, &tref, &cp}, .rho = {1, &tref, &rho}};
    double *src = calloc((size_t)m->ne, sizeof(double));
    ThermalFace *faces = malloc(6 * (size_t)m->ne * sizeof *faces);
    int nf = 0;
    for (int e = 0; e < m->ne; e++) {
        src[e] = heated(m, e, t0) ? 2e8 : 0;
        int nlf = m->elem_type ? 4 : 6;
        for (int f = 0; f < nlf; f++) { /* the faces on the outer radius */
            int idx[6], nfn = m->elem_type ? tet_face_nodes(m->elem_type, f, idx) : 4, ncorner = m->elem_type ? 3 : 4;
            if (!m->elem_type)
                for (int q = 0; q < 4; q++) idx[q] = HEX8_FACE_NODES[f][q];
            (void)nfn;
            bool out = true;
            for (int q = 0; q < ncorner && out; q++) {
                const double *x = m->xyz + 3 * (size_t)m->conn[(size_t)m->npe * e + idx[q]];
                out = fabs(hypot(x[0], x[1]) - b) < 1e-9;
            }
            if (out) faces[nf++] = (ThermalFace){e, (unsigned char)f, THERMAL_CONVECTION, 2000, 300, NULL};
        }
    }
    ThermalModel tm = {.nnodes = m->nn, .nelems = m->ne, .xyz = m->xyz, .conn = m->conn, .nmat = 1, .mat = &mat, .elem_source = src, .nfaces = nf,
                       .faces = faces, .elem_type = m->elem_type, .ntie = ntie, .ties = ties};
    ThermalOptions o = {.pcg_tol = 1e-13};
    char err[512] = "";
    ThermalSolver *sv = thermal_create(&tm, &o, err, sizeof err);
    bool ok = sv != NULL;
    double *T0 = malloc((size_t)m->nn * sizeof(double));
    for (int i = 0; i < m->nn; i++) T0[i] = 300;
    ThermalStepStats st;
    if (ok) ok = thermal_step(sv, &tm, T0, T, 0, 0, &st, err, sizeof err);
    if (!ok) printf("    thermal solve failed: %s\n", err);
    else *bal = st.balance_error;
    thermal_free(sv);
    free(src), free(faces), free(T0);
    return ok;
}

static void c7_cyclic_heat(int tets) {
    printf("== C7 cyclic temperatures: a ring heated by twelve sources, 30 degree sector against the full ring (%s)\n", tets ? "TET10" : "HEX8");
    double a = 0.080, b = 0.087, H = 0.006, phi = 30 * PI / 180, t0 = 0;
    int nr = 3, nz = 2;
    Mesh hf = ring_hex(a, b, 0, 2 * PI, H, nr, 72, nz, true), hs = ring_hex(a, b, 0, phi, H, nr, 6, nz, false);
    Mesh mf = tets ? hex_to_tet10(&hf) : hf, ms = tets ? hex_to_tet10(&hs) : hs;
    if (tets) mesh_free(&hf), mesh_free(&hs);
    double *Tf = malloc((size_t)mf.nn * sizeof(double)), *Ts = malloc((size_t)ms.nn * sizeof(double)), balf = 1, bals = 1;
    CmapTie *ties = malloc((size_t)ms.nn * sizeof *ties);
    int nt = cyclic_ties(&ms, 0, phi, ties);
    for (int i = 0; i < nt; i++) memset(ties[i].R, 0, sizeof ties[i].R); /* scalar ties: R is ignored */
    bool okf = c7_solve(&mf, b, t0, NULL, 0, Tf, &balf), oks = c7_solve(&ms, b, t0, ties, nt, Ts, &bals);
    if (okf && oks) {
        double dmax = 0, tmin = INFINITY, tmax = -INFINITY;
        for (int j = 0; j < mf.nn; j++) tmin = fmin(tmin, Tf[j]), tmax = fmax(tmax, Tf[j]);
        for (int i = 0; i < ms.nn; i++) {
            const double *x = ms.xyz + 3 * (size_t)i;
            int best = -1;
            double bd = INFINITY;
            for (int j = 0; j < mf.nn; j++) {
                const double *z = mf.xyz + 3 * (size_t)j;
                double d = fabs(z[0] - x[0]) + fabs(z[1] - x[1]) + fabs(z[2] - x[2]);
                if (d < bd) bd = d, best = j;
            }
            dmax = fmax(dmax, fabs(Ts[i] - Tf[best]));
        }
        double rise = tmax - 300;
        CHECK(dmax < 1e-9 * rise, "the sector equals the full ring: largest difference %.2e K of a %.1f K rise (%d ties)", dmax, rise, nt);
        CHECK(bals < 1e-10, "the sector's heat balance closes to %.2e (the full ring's %.2e)", bals, balf);
    } else {
        CHECK(false, "both thermal solves ran");
    }
    free(Tf), free(Ts), free(ties);
    mesh_free(&mf), mesh_free(&ms);
}

/* ---- C9 multigrid with a coupled face ------------------------------------------------------------------------ */

static void c9_amg_coupled(int tets) {
    printf("== C9 multigrid against the direct solver with a coupled face (%s)\n", tets ? "TET10" : "HEX8");
    ThermCyl tcyl = {0.080, 0.087, 473.15, 323.15, 293.15, 21e-6, ALSI.E, ALSI.nu};
    double H = 0.006, t0 = 20 * PI / 180, t1 = t0 + PI / 2;
    /* TET10 on half the cells in every direction: its direct reference on 16 x 48 x 8 needs 349 million factor entries */
    Mesh h = tets ? ring_hex(tcyl.a, tcyl.b, t0, t1, H, 8, 24, 4, false) : ring_hex(tcyl.a, tcyl.b, t0, t1, H, 16, 48, 8, false);
    Mesh m = tets ? hex_to_tet10(&h) : h;
    double *eps0 = calloc(6 * (size_t)m.ne, sizeof(double));
    for (int e = 0; e < m.ne; e++) {
        double X[10][3];
        elem_X(&m, e, X);
        double th = tcyl.alpha * dT_at(&tcyl, mean_corner_radius((const double (*)[3])X, tets ? 4 : 8));
        eps0[6 * (size_t)e] = eps0[6 * (size_t)e + 1] = eps0[6 * (size_t)e + 2] = th;
    }
    unsigned char *fixed = calloc(3 * (size_t)m.nn, 1);
    CmapSlide *sl = malloc((size_t)m.nn * 2 * sizeof *sl);
    int ns = 0, *top = malloc((size_t)m.nn * sizeof(int)), ntop = 0;
    for (int i = 0; i < m.nn; i++) {
        const double *x = m.xyz + 3 * (size_t)i;
        double t = atan2(x[1], x[0]);
        if (fabs(x[2]) < 1e-12) fixed[3 * (size_t)i + 2] = 1;
        if (fabs(x[2] - H) < 1e-12) top[ntop++] = i;
        if (fabs(t - t0) < 1e-9) sl[ns++] = (CmapSlide){i, {-sin(t0), cos(t0), 0}};
        if (fabs(t - t1) < 1e-9) sl[ns++] = (CmapSlide){i, {-sin(t1), cos(t1), 0}};
    }
    CmapCouple cp = {ntop, top, {0, 0, 1}, 0};
    CmapSet set = {.nslide = ns, .slide = sl, .ncouple = 1, .couple = &cp};
    HexModel hm = {.nnodes = m.nn, .nelems = m.ne, .xyz = m.xyz, .conn = m.conn, .nmat = 1, .mat = &ALSI, .formulation = HEX8_INCOMPATIBLE,
                   .elem_type = m.elem_type};
    SolidLoads L = {fixed, NULL, NULL, eps0, {0, 0, 0}, &set};
    char err[512] = "";
    SolidResult rd, ra;
    SolidOptions od = {.solver = SOLID_SOLVER_DIRECT}, oa = {.solver = SOLID_SOLVER_PCG_AMG, .pcg_tol = 1e-12};
    bool okd = solid_solve(&hm, &L, &od, &rd, err, sizeof err);
    if (!okd) printf("    direct solve failed: %s\n", err);
    bool oka = okd && solid_solve(&hm, &L, &oa, &ra, err, sizeof err);
    if (okd && !oka) printf("    multigrid solve failed: %s\n", err);
    double umax = 0, du = 0;
    for (size_t q = 0; oka && q < 3 * (size_t)m.nn; q++) umax = fmax(umax, fabs(rd.u[q])), du = fmax(du, fabs(ra.u[q] - rd.u[q]));
    double oc = oka ? ra.stats.amg_operator_complexity : 0;
    CHECK(oka && du <= 1e-8 * umax, "multigrid equals the direct solution within %.2e of the largest displacement (%d nodes on the coupled face)",
          umax > 0 ? du / umax : 1.0, ntop);
    CHECK(oka && oc > 0 && oc < 2, "operator complexity %.3f over %d levels, %d iterations", oc, oka ? ra.stats.amg_levels : 0, oka ? ra.stats.iterations : 0);
    if (okd) solid_result_free(&rd);
    if (oka) solid_result_free(&ra);
    free(eps0), free(fixed), free(sl), free(top);
    if (tets) mesh_free(&h);
    mesh_free(&m);
}

/* ---- C8 thermal strain beside the map ------------------------------------------------------------------------ */

static void c8_thermal_strain(int tets, bool per_point) {
    printf("== C8 a free thermal expansion held by three sliding planes and a coupled face (%s, strain per %s)\n", tets ? "TET10" : "HEX8",
           per_point ? "quadrature point" : "element");
    PatchCtx p = {.L = 0.01, .s0 = 0};
    double ax[3] = {1, 2, 3}, e0 = 1e-3;
    axis_angle(ax, 30 * PI / 180, p.Q);
    Mesh h = block_hex(p.L, 3, p.Q), m = tets ? hex_to_tet10(&h) : h;
    if (tets) mesh_free(&h);
    CmapSlide *sl = malloc(3 * (size_t)m.nn * sizeof *sl);
    int ns = 0, *top = malloc((size_t)m.nn * sizeof(int)), ntop = 0;
    for (int i = 0; i < m.nn; i++) {
        const double *x = m.xyz + 3 * (size_t)i;
        for (int d = 0; d < 3; d++) {
            double xl = p.Q[d] * x[0] + p.Q[3 + d] * x[1] + p.Q[6 + d] * x[2];
            if (fabs(xl) < 1e-12) sl[ns++] = (CmapSlide){i, {p.Q[d], p.Q[3 + d], p.Q[6 + d]}};
            if (d == 0 && fabs(xl - p.L) < 1e-12) top[ntop++] = i;
        }
    }
    CmapCouple cp = {ntop, top, {p.Q[0], p.Q[3], p.Q[6]}, 0};
    CmapSet set = {.nslide = ns, .slide = sl, .ncouple = 1, .couple = &cp};
    int ng = tets ? tet_gauss_count(m.elem_type) : 8;
    double *eps = calloc(6 * (size_t)m.ne * (per_point ? (size_t)ng : 1), sizeof(double));
    for (size_t q = 0; q < (size_t)m.ne * (per_point ? (size_t)ng : 1); q++) eps[6 * q] = eps[6 * q + 1] = eps[6 * q + 2] = e0;
    unsigned char *fixed = calloc(3 * (size_t)m.nn, 1);
    HexModel hm = {.nnodes = m.nn, .nelems = m.ne, .xyz = m.xyz, .conn = m.conn, .nmat = 1, .mat = &ALSI, .formulation = HEX8_INCOMPATIBLE,
                   .elem_type = m.elem_type};
    SolidLoads L = {fixed, NULL, NULL, per_point ? NULL : eps, {0, 0, 0}, &set, .eps0_gp = per_point ? eps : NULL};
    SolidOptions o = {.solver = SOLID_SOLVER_DIRECT};
    char err[512] = "";
    SolidResult r;
    bool ok = solid_solve(&hm, &L, &o, &r, err, sizeof err);
    if (!ok) printf("    solve failed: %s\n", err);
    double ws = 0, wu = 0;
    if (ok) {
        int g = r.gp_per_elem ? r.gp_per_elem : 8;
        for (size_t q = 0; q < 6 * (size_t)g * (size_t)m.ne; q++) ws = fmax(ws, fabs(r.gp_stress[q]));
        for (int i = 0; i < m.nn; i++)
            for (int k = 0; k < 3; k++) wu = fmax(wu, fabs(r.u[3 * (size_t)i + k] - e0 * m.xyz[3 * (size_t)i + k]));
    }
    double sref = ALSI.E * e0, uref = e0 * p.L;
    CHECK(ok && ws < 1e-9 * sref, "stress free: largest Gauss-point stress %.2e of E alpha dT", ws / sref);
    CHECK(ok && wu < 1e-9 * uref, "u = alpha dT x at every node within %.2e of alpha dT L", wu / uref);
    if (ok) solid_result_free(&r);
    free(sl), free(top), free(eps), free(fixed);
    mesh_free(&m);
}

/* ---- C10: the voxel multigrid refuses what its levels do not know ----------------------------------------------- */

static bool solve_with(const Mesh *m, const unsigned char *fixed, const double *force, const CmapSet *set, SolidSolver sv, SolidResult *res,
                       char *err, size_t errlen) {
    HexModel hm = {.nnodes = m->nn, .nelems = m->ne, .xyz = m->xyz, .conn = m->conn, .nmat = 1, .mat = &ALSI, .formulation = HEX8_INCOMPATIBLE,
                   .elem_type = m->elem_type};
    SolidLoads L = {fixed, NULL, force, NULL, {0, 0, 0}, set};
    SolidOptions o = {.solver = sv, .pcg_tol = 1e-12};
    err[0] = 0;
    return solid_solve(&hm, &L, &o, res, err, errlen);
}

static void c10_voxel_multigrid(void) {
    printf("== C10 the voxel multigrid (SOLID_SOLVER_MG) beside the constraint map\n");
    const double I3[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, L = 0.01;
    Mesh h = block_hex(L, 16, I3);
    unsigned char *fixed = calloc(3 * (size_t)h.nn, 1);
    double *force = calloc(3 * (size_t)h.nn, sizeof(double));
    int corner = -1;
    for (int i = 0; i < h.nn; i++) {
        const double *x = h.xyz + 3 * (size_t)i;
        if (fabs(x[2]) < 1e-12) fixed[3 * i] = fixed[3 * i + 1] = fixed[3 * i + 2] = 1;
        if (fabs(x[0] - L) < 1e-12 && fabs(x[1] - L) < 1e-12 && fabs(x[2] - L) < 1e-12) corner = i;
    }
    double d = sqrt(14.0);
    force[3 * corner] = 100 / d, force[3 * corner + 1] = 200 / d, force[3 * corner + 2] = 300 / d;
    char err[512];
    SolidResult rd, rm;
    bool okd = solve_with(&h, fixed, force, NULL, SOLID_SOLVER_DIRECT, &rd, err, sizeof err);
    bool okm = solve_with(&h, fixed, force, NULL, SOLID_SOLVER_MG, &rm, err, sizeof err);
    double dmax = 0, umax = 0;
    if (okd && okm)
        for (int q = 0; q < 3 * h.nn; q++) dmax = fmax(dmax, fabs(rm.u[q] - rd.u[q])), umax = fmax(umax, fabs(rd.u[q]));
    CHECK(okd && okm && umax > 0 && dmax < 1e-7 * umax, "(a) plain held components: multigrid equals the direct solution within %.2e of the largest displacement%s%s",
          umax > 0 ? dmax / umax : 1.0, okm ? "" : "; multigrid failed: ", okm ? "" : err);
    if (okd) solid_result_free(&rd);
    if (okm) solid_result_free(&rm);
    /* (b) one node of the top face slides on the plane of normal (1, 1, 0) */
    int top = -1;
    for (int i = 0; i < h.nn && top < 0; i++)
        if (fabs(h.xyz[3 * (size_t)i + 2] - L) < 1e-12 && i != corner) top = i;
    CmapSlide sl = {top, {1 / sqrt(2.0), 1 / sqrt(2.0), 0}};
    CmapSet set = {.nslide = 1, .slide = &sl};
    okd = solve_with(&h, fixed, force, &set, SOLID_SOLVER_DIRECT, &rd, err, sizeof err);
    CHECK(okd, "(b) the direct solver solves the block with a sliding node");
    if (okd) solid_result_free(&rd);
    okm = solve_with(&h, fixed, force, &set, SOLID_SOLVER_MG, &rm, err, sizeof err);
    CHECK(!okm && strstr(err, "multigrid") && strstr(err, "sliding or coupled"), "(b) multigrid refuses it (%s)", okm ? "solved" : err);
    if (okm) solid_result_free(&rm);
    /* (c) the block's TET10 mesh */
    Mesh h4 = block_hex(L, 4, I3), t = hex_to_tet10(&h4);
    mesh_free(&h4);
    unsigned char *tfixed = calloc(3 * (size_t)t.nn, 1);
    double *tforce = calloc(3 * (size_t)t.nn, sizeof(double));
    for (int i = 0; i < t.nn; i++) {
        const double *x = t.xyz + 3 * (size_t)i;
        if (fabs(x[2]) < 1e-12) tfixed[3 * i] = tfixed[3 * i + 1] = tfixed[3 * i + 2] = 1;
        if (fabs(x[0] - L) < 1e-12 && fabs(x[1] - L) < 1e-12 && fabs(x[2] - L) < 1e-12) tforce[3 * i + 2] = 100;
    }
    okm = solve_with(&t, tfixed, tforce, NULL, SOLID_SOLVER_MG, &rm, err, sizeof err);
    CHECK(!okm && strstr(err, "voxel mesh"), "(c) multigrid refuses the TET10 mesh (%s)", okm ? "solved" : err);
    if (okm) solid_result_free(&rm);
    free(fixed), free(force), free(tfixed), free(tforce);
    mesh_free(&h), mesh_free(&t);
}

int main(void) {
    c1_algebra();
    c2_patch(0);
    c2_patch(1);
    c3_cyclic_pressure(0);
    c3_cyclic_pressure(1);
    c4_cyclic_torsion(0);
    c4_cyclic_torsion(1);
    c5_coupled();
    c7_cyclic_heat(0);
    c7_cyclic_heat(1);
    c8_thermal_strain(0, false);
    c8_thermal_strain(1, false);
    c8_thermal_strain(1, true);
    c9_amg_coupled(0);
    c9_amg_coupled(1);
    c10_voxel_multigrid();
    printf("\ncmaptest: %d passed, %d failed\n", npass, nfail);
    return nfail ? 1 : 0;
}
