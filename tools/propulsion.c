/* propulsion.c - the propulsion library from the command line, JSON on stdout (GOALS.md G19).
 *
 *   propulsion rocket PC_BAR OF FUEL[:T[:MASS_FRACTION_OF_FUEL]]... --ox OX[:T] [--ae A,B,...] [--frozen]
 *       the rocket problem (src/lab/propulsion/thermo): chamber, throat and exits at the area ratios
 *       e.g. propulsion rocket 20 1.3 "C2H5OH(L):298.15:0.75" "H2O(L):298.15:0.25" --ox "O2(L):90.17" --ae 4,8
 *   propulsion bell GAMMA ME RC N [LENGTH_FRACTION]
 *       the ideal (or truncated ideal) bell by the method of characteristics; lengths in throat radii
 *   propulsion spike GAMMA ME N [TRUNCATION] [planar]
 *       Angelino's plug (spike) nozzle; lengths in lip radii (lip at radius 1, x from the lip plane)
 *   propulsion base GAMMA ME TRUNCATION PB_P0 [THETA_BL [BL_SCALE]]
 *       the planar plug's flow behind the base edge at a given base pressure (src/lab/propulsion/basep): the result
 *       and the characteristic net (wall, inner jet boundary, every tenth lip characteristic); lengths in lip heights
 *   propulsion basesolve GAMMA ME TRUNCATION N THETA_BL BL_SCALE BLEED
 *       the closed-wake base pressure for Nash's N, the boundary layer (momentum thickness in lip heights and the
 *       factor on its virtual origin) and a bleed fraction of the primary flow
 *   propulsion baselayer GAMMA ME TRUNCATION P0_PA T0_K RGAS MU_REF T_REF SUTHERLAND_S LIP_M
 *       the momentum thickness (lip heights) of the boundary layer arriving at the planar plug's base edge
 *   propulsion solid SCENE.json OUT.stl
 *       an implicit solid (src/lab/propulsion/sdf) from a JSON tree of primitives (revolve, tube, channel, cylinder,
 *       box, sphere, prism, gyroid) and operations (union, diff, inter, smooth_union), metres; meshed at the scene's
 *       cell_m, written as binary STL in mm, checked for watertightness and, with "check", for printability
 *       (src/lab/propulsion/printcheck); prints a JSON report
 *   propulsion sdfcompare SCENE.json [N [BAND_M [SEED]]]
 *       the field as sdf_eval gives it (operands skipped by their boxes) against sdf_eval_all (every node computed),
 *       bit for bit, at N points spread over the solid's box and N within BAND_M of its surface (a coarse mesh's
 *       vertices moved at random), both timed on one thread (GOALS.md G19 step 9)
 *   propulsion regen SPEC.json
 *       one cooling circuit (src/lab/propulsion/regen) from a JSON spec: propellants (fuel list, oxidiser, mixture
 *       ratio, chamber pressure, c* efficiency), the hot-gas model and its lengths, coolant, channels, the wall's
 *       conductivity, and the stations (x, r, area ratio, supersonic, s, channel b h w t d, hot model); prints the
 *       march station by station and its totals
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../src/core/json.h"
#include "../src/lab/propulsion/basep.h"
#include "../src/lab/propulsion/regen.h"
#include "../src/lab/propulsion/moc.h"
#include "../src/lab/propulsion/nozzle_design.h"
#include "../src/lab/propulsion/printcheck.h"
#include "../src/lab/propulsion/sdf.h"
#include "../src/lab/propulsion/thermo.h"
#include "../src/lab/propulsion/thermo_data.h"

static void usage(void)
{
    fprintf(stderr, "usage: propulsion rocket PC_BAR OF FUEL[:T[:FRACTION]]... --ox OX[:T] [--ae A,B] [--frozen]\n"
                    "       propulsion bell GAMMA ME RC N [LENGTH_FRACTION]\n"
                    "       propulsion spike GAMMA ME N [TRUNCATION] [planar]\n"
                    "       propulsion base GAMMA ME TRUNCATION PB_P0 [THETA_BL [BL_SCALE]]\n"
                    "       propulsion basesolve GAMMA ME TRUNCATION N THETA_BL BL_SCALE BLEED\n"
                    "       propulsion baselayer GAMMA ME TRUNCATION P0_PA T0_K RGAS MU_REF T_REF SUTHERLAND_S LIP_M\n"
                    "       propulsion design REQUEST.json   (a nozzle design record; - reads stdin; docs/lab/nozzle-design.md)\n"
                    "       propulsion regen SPEC.json\n"
                    "       propulsion solid SCENE.json OUT.stl\n"
                    "       propulsion sdfcompare SCENE.json [N [BAND_M [SEED]]]\n");
    exit(2);
}

static void print_contour(const MocContour *c)
{
    printf("\"x\":[");
    for (int k = 0; k < c->n; k++) printf("%s%.9g", k ? "," : "", c->x[k]);
    printf("],\"y\":[");
    for (int k = 0; k < c->n; k++) printf("%s%.9g", k ? "," : "", c->y[k]);
    printf("]");
}

static void print_point(const char *name, const ThRocketPoint *p, const ThSystem *sys)
{
    const ThState *s = &p->st;
    printf("\"%s\":{\"T_K\":%.6g,\"p_pa\":%.8g,\"rho_kg_m3\":%.8g,\"M_kg_mol\":%.8g,\"gamma_s\":%.8g,\"gamma_fr\":%.8g,"
           "\"cp_eq_j_kgk\":%.8g,\"cp_fr_j_kgk\":%.8g,\"mu_pa_s\":%.8g,\"k_fr_w_mk\":%.8g,\"pr_fr\":%.8g,"
           "\"u_m_s\":%.8g,\"mach\":%.8g,\"ae_at\":%.8g,\"cf\":%.8g,\"isp_m_s\":%.8g,\"isp_vac_m_s\":%.8g,\"x\":{",
           name, s->T, s->P, s->rho, s->M, s->gamma_s, s->gamma_fr, s->cp_eq, s->cp_fr, s->mu, s->k_fr, s->pr_fr, p->u,
           p->mach, p->ae_at, p->cf, p->isp, p->isp_vac);
    int first = 1;
    for (int j = 0; j < sys->ns; j++) {
        double x = s->n[j] / s->ntot;
        if (x < 1e-6) continue;
        printf("%s\"%s\":%.6g", first ? "" : ",", th_species_data[sys->sp[j]].name, x);
        first = 0;
    }
    printf("}}");
}

/* ---- implicit solids from JSON ---- */

static double num_or(const JsonValue *v, int i, double def)
{
    if (!v) return def;
    if (v->type == JSON_NUMBER) return v->u.number;
    if (v->type == JSON_ARRAY && (size_t)i < json_len(v)) return json_at(v, (size_t)i)->u.number;
    return def;
}

static bool vec3(const JsonValue *v, double out[3])
{
    if (!v || v->type != JSON_ARRAY || json_len(v) < 3) return false;
    for (int k = 0; k < 3; k++) out[k] = json_at(v, (size_t)k)->u.number;
    return true;
}

/* surface tag names, id = index + 1, in the order they first appear in the scene (docs/contracts/stl-tags.md) */
enum { TAG_MAX = 1024 };
static char *g_tag_name[TAG_MAX];
static int g_ntag;

static int tag_id(const char *name)
{
    if (!name || !name[0]) return 0;
    for (int i = 0; i < g_ntag; i++)
        if (strcmp(g_tag_name[i], name) == 0) return i + 1;
    if (g_ntag == TAG_MAX) return 0;
    g_tag_name[g_ntag] = strdup(name);
    return ++g_ntag;
}

static SdfNode *scene_node_raw(const JsonValue *n, char *err, size_t errlen);

/* a node, with its tag: "tag" inside an object-valued primitive, or the wrapper {"tagged": {"tag": name, "edge_tags":
 * [name or null per profile edge of a revolve], "node": {...}}} for any subtree */
static SdfNode *scene_node(const JsonValue *n, char *err, size_t errlen)
{
    if (n && n->type == JSON_OBJECT && n->u.object.len == 1 && strcmp(n->u.object.keys[0], "tagged") == 0) {
        const JsonValue *v = n->u.object.values[0];
        SdfNode *r = scene_node(json_get(v, "node"), err, errlen);
        if (!r) return NULL;
        sdf_set_tag(r, tag_id(json_get_str(v, "tag", "")));
        const JsonValue *et = json_get(v, "edge_tags");
        if (et && et->type == JSON_ARRAY) {
            int ne = (int)json_len(et);
            int *ids = calloc((size_t)(ne ? ne : 1), sizeof(int));
            for (int i = 0; i < ne; i++) {
                const JsonValue *e = json_at(et, (size_t)i);
                ids[i] = e && e->type == JSON_STRING ? tag_id(e->u.string.ptr) : 0;
            }
            if (!sdf_set_edge_tags(r, ids)) {
                free(ids);
                snprintf(err, errlen, "tagged: edge_tags belong to a revolve node, one per profile point");
                sdf_free(r);
                return NULL;
            }
            free(ids);
        }
        return r;
    }
    SdfNode *r = scene_node_raw(n, err, errlen);
    if (r && n->u.object.values[0]->type == JSON_OBJECT) sdf_set_tag(r, tag_id(json_get_str(n->u.object.values[0], "tag", "")));
    return r;
}

static SdfNode *scene_node_raw(const JsonValue *n, char *err, size_t errlen)
{
    if (!n || n->type != JSON_OBJECT || n->u.object.len != 1) {
        snprintf(err, errlen, "a node must be an object with one key");
        return NULL;
    }
    const char *k = n->u.object.keys[0];
    const JsonValue *v = n->u.object.values[0];
    if (strcmp(k, "revolve") == 0) {
        int np = (int)json_len(v);
        double *xr = malloc(sizeof(double) * 2 * (size_t)np);
        for (int i = 0; i < np; i++) xr[2 * i] = num_or(json_at(v, (size_t)i), 0, 0), xr[2 * i + 1] = num_or(json_at(v, (size_t)i), 1, 0);
        SdfNode *r = sdf_revolve(xr, np);
        free(xr);
        return r;
    }
    if (strcmp(k, "tube") == 0 || strcmp(k, "channel") == 0) {
        const JsonValue *pts = json_get(v, "points");
        int np = (int)json_len(pts);
        if (np < 2) {
            snprintf(err, errlen, "%s: at least two points", k);
            return NULL;
        }
        double *p = malloc(sizeof(double) * 3 * (size_t)np), *ra = malloc(sizeof(double) * (size_t)np);
        double *up = malloc(sizeof(double) * 3 * (size_t)np), *wi = malloc(sizeof(double) * (size_t)np), *he = malloc(sizeof(double) * (size_t)np);
        const JsonValue *rv = json_get(v, "radius"), *uv = json_get(v, "up"), *wv = json_get(v, "width"), *hv = json_get(v, "height");
        bool up_list = uv && uv->type == JSON_ARRAY && json_len(uv) > 0 && json_at(uv, 0)->type == JSON_ARRAY;
        for (int i = 0; i < np; i++) {
            vec3(json_at(pts, (size_t)i), &p[3 * i]);
            ra[i] = num_or(rv, i, 1e-3), wi[i] = num_or(wv, i, 2e-3), he[i] = num_or(hv, i, 2e-3);
            double u[3] = {0, 0, 1};
            if (up_list) vec3(json_at(uv, (size_t)i), u);
            else if (uv) vec3(uv, u);
            memcpy(&up[3 * i], u, sizeof u);
        }
        SdfNode *r;
        if (strcmp(k, "tube") == 0) {
            r = sdf_tube(p, ra, np);
        } else {
            const char *sec = json_get_str(v, "section", "rect");
            SdfSection kind = strcmp(sec, "diamond") == 0 ? SDF_DIAMOND : strcmp(sec, "teardrop") == 0 ? SDF_TEARDROP : SDF_RECT;
            r = sdf_channel(p, up, wi, he, np, kind);
        }
        free(p), free(ra), free(up), free(wi), free(he);
        return r;
    }
    if (strcmp(k, "cylinder") == 0) {
        double a[3], b[3];
        if (!vec3(json_get(v, "a"), a) || !vec3(json_get(v, "b"), b)) {
            snprintf(err, errlen, "cylinder: a and b");
            return NULL;
        }
        return sdf_cylinder(a, b, json_get_num(v, "radius", 1e-3));
    }
    if (strcmp(k, "box") == 0) {
        double lo[3], hi[3];
        if (!vec3(json_get(v, "lo"), lo) || !vec3(json_get(v, "hi"), hi)) {
            snprintf(err, errlen, "box: lo and hi");
            return NULL;
        }
        return sdf_box(lo, hi);
    }
    if (strcmp(k, "sphere") == 0) {
        double c[3];
        if (!vec3(json_get(v, "c"), c)) {
            snprintf(err, errlen, "sphere: c");
            return NULL;
        }
        return sdf_sphere(c, json_get_num(v, "radius", 1e-3));
    }
    if (strcmp(k, "prism") == 0) {
        const JsonValue *xz = json_get(v, "xz");
        int np = (int)json_len(xz);
        double *q = malloc(sizeof(double) * 2 * (size_t)np);
        for (int i = 0; i < np; i++) q[2 * i] = num_or(json_at(xz, (size_t)i), 0, 0), q[2 * i + 1] = num_or(json_at(xz, (size_t)i), 1, 0);
        SdfNode *r = sdf_prism(q, np, json_get_num(v, "y0", 0), json_get_num(v, "y1", 1e-3));
        free(q);
        return r;
    }
    if (strcmp(k, "halfspace") == 0) {
        double nn[3];
        if (!vec3(json_get(v, "normal"), nn)) {
            snprintf(err, errlen, "halfspace: normal");
            return NULL;
        }
        return sdf_halfspace(nn, json_get_num(v, "offset", 0.0));
    }
    if (strcmp(k, "gyroid") == 0) {
        SdfNode *b = scene_node(json_get(v, "bound"), err, errlen);
        return b ? sdf_gyroid(json_get_num(v, "cell", 5e-3), json_get_num(v, "thickness", 0.5e-3), b) : NULL;
    }
    if (strcmp(k, "union") == 0 || strcmp(k, "diff") == 0 || strcmp(k, "inter") == 0 || strcmp(k, "smooth_union") == 0) {
        const JsonValue *list = strcmp(k, "smooth_union") == 0 ? json_get(v, "nodes") : v;
        double kk = strcmp(k, "smooth_union") == 0 ? json_get_num(v, "k", 1e-3) : 0;
        int nn = (int)json_len(list);
        if (nn < 1) {
            snprintf(err, errlen, "%s: no operands", k);
            return NULL;
        }
        SdfNode *acc = scene_node(json_at(list, 0), err, errlen);
        if (!acc) return NULL;
        SdfNode *rest = NULL; /* for diff: the union of the others */
        for (int i = 1; i < nn; i++) {
            SdfNode *b = scene_node(json_at(list, (size_t)i), err, errlen);
            if (!b) return NULL;
            if (strcmp(k, "diff") == 0) rest = rest ? sdf_union(rest, b) : b;
            else if (strcmp(k, "inter") == 0) acc = sdf_inter(acc, b);
            else if (kk > 0) acc = sdf_smooth_union(acc, b, kk);
            else acc = sdf_union(acc, b);
        }
        if (rest) acc = sdf_diff(acc, rest);
        return acc;
    }
    snprintf(err, errlen, "unknown node %s", k);
    return NULL;
}

/* sdfcompare's points: splitmix64, uniform in [0, 1) */
static double u01(uint64_t *s)
{
    uint64_t z = (*s += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return (double)((z ^ (z >> 31)) >> 11) * 0x1.0p-53;
}

static double thread_seconds(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

int main(int argc, char **argv)
{
    if (argc < 2) usage();
    char err[256];
    if (strcmp(argv[1], "design") == 0) { /* the nozzle_design tool of openphysics-mcp: one JSON record on stdout */
        if (argc < 3) usage();
        JsonError je;
        JsonValue *rq = NULL;
        if (strcmp(argv[2], "-") == 0) {
            static char buf[1 << 20];
            size_t n = fread(buf, 1, sizeof buf - 1, stdin);
            rq = json_parse(buf, n, NULL, &je);
        } else
            rq = json_read_file(argv[2], 1 << 20, &je);
        JsonValue *rec = rq ? nd_design(rq, err, sizeof err) : NULL;
        if (!rec) {
            rec = json_object();
            json_set_bool(rec, "ok", false);
            JsonValue *e = json_set_object(rec, "error");
            json_set_string(e, "message", rq ? err : je.message);
        }
        char *txt = json_dump(rec, 0, NULL, NULL);
        printf("%s\n", txt);
        free(txt);
        bool ok = json_get_bool(rec, "ok", false);
        json_free(rec);
        json_free(rq);
        return ok ? 0 : 1;
    }
    if (strcmp(argv[1], "rocket") == 0) {
        if (argc < 5) usage();
        double pc = atof(argv[2]) * 1e5, of = atof(argv[3]);
        ThReactant r[TH_MAXR];
        char names[TH_MAXR][32];
        int nr = 0;
        double ae[TH_MAXX];
        int nae = 0;
        bool frozen = false;
        char ox[32] = "";
        double tox = 0.0;
        for (int i = 4; i < argc; i++) {
            if (strcmp(argv[i], "--frozen") == 0) {
                frozen = true;
            } else if (strcmp(argv[i], "--ae") == 0 && i + 1 < argc) {
                char *s = argv[++i];
                while (*s && nae < TH_MAXX) {
                    ae[nae++] = strtod(s, &s);
                    if (*s == ',') s++;
                }
            } else if (strcmp(argv[i], "--ox") == 0 && i + 1 < argc) {
                char buf[64];
                snprintf(buf, sizeof buf, "%s", argv[++i]);
                char *c = strchr(buf, ':');
                if (c) {
                    *c = 0;
                    tox = atof(c + 1);
                }
                snprintf(ox, sizeof ox, "%s", buf);
            } else if (nr < TH_MAXR - 1) {
                char buf[64];
                snprintf(buf, sizeof buf, "%s", argv[i]);
                double T = 298.15, frac = 1.0;
                char *c = strchr(buf, ':');
                if (c) {
                    *c = 0;
                    char *d = strchr(c + 1, ':');
                    if (d) {
                        *d = 0;
                        frac = atof(d + 1);
                    }
                    T = atof(c + 1);
                }
                snprintf(names[nr], sizeof names[nr], "%s", buf);
                r[nr] = (ThReactant){names[nr], frac, T};
                nr++;
            }
        }
        if (!ox[0] || nr == 0) usage();
        int idx = th_find(ox);
        if (idx < 0) {
            fprintf(stderr, "unknown oxidiser %s\n", ox);
            return 1;
        }
        if (tox == 0.0) tox = th_species_data[idx].nint == 0 ? th_species_data[idx].tfixed : 298.15;
        double fsum = 0.0;
        for (int k = 0; k < nr; k++) fsum += r[k].mass_fraction;
        for (int k = 0; k < nr; k++) r[k].mass_fraction = r[k].mass_fraction / fsum / (1.0 + of);
        r[nr++] = (ThReactant){ox, of / (1.0 + of), tox};
        ThSystem sys;
        if (!th_system_init(&sys, r, nr, NULL, 0, err, sizeof err)) {
            fprintf(stderr, "%s\n", err);
            return 1;
        }
        ThRocket rk;
        if (!th_rocket(&sys, pc, frozen, ae, nae, NULL, 0, &rk, err, sizeof err)) {
            fprintf(stderr, "%s\n", err);
            return 1;
        }
        printf("{\"pc_pa\":%.8g,\"of\":%.8g,\"frozen\":%s,\"cstar_m_s\":%.8g,", pc, of, frozen ? "true" : "false",
               rk.cstar);
        print_point("chamber", &rk.chamber, &sys);
        printf(",");
        print_point("throat", &rk.throat, &sys);
        printf(",\"exits\":[");
        for (int k = 0; k < rk.nexit; k++) {
            printf("%s{", k ? "," : "");
            print_point("exit", &rk.exit[k], &sys);
            printf("}");
        }
        printf("]}\n");
        return 0;
    }
    if (strcmp(argv[1], "bell") == 0) {
        if (argc < 6) usage();
        MocBellSpec sp = {atof(argv[2]), atof(argv[3]), atof(argv[4]), atoi(argv[5]), argc > 6 ? atof(argv[6]) : 1.0};
        MocContour c;
        MocBellReport rep;
        if (!moc_ideal_bell(&sp, &c, &rep, err, sizeof err)) {
            fprintf(stderr, "%s\n", err);
            return 1;
        }
        printf("{\"kind\":\"ideal_bell\",\"gamma\":%.8g,\"me\":%.8g,\"rc\":%.8g,\"cd\":%.8g,\"area_ratio\":%.8g,"
               "\"length\":%.8g,\"x_attach\":%.8g,\"theta_attach_deg\":%.8g,\"full_length\":%.8g,",
               sp.g, sp.Me, sp.rc, rep.cd, rep.area_ratio, rep.length, rep.xA, rep.thA * 57.29577951308232, rep.xF);
        print_contour(&c);
        printf("}\n");
        moc_contour_free(&c);
        return 0;
    }
    if (strcmp(argv[1], "spike") == 0) {
        if (argc < 5) usage();
        MocSpike sp = {!(argc > 6 && strcmp(argv[6], "planar") == 0), atof(argv[2]), atof(argv[3]), atoi(argv[4]),
                       argc > 5 ? atof(argv[5]) : 1.0};
        MocSpikeResult r;
        if (!moc_angelino(&sp, &r, err, sizeof err)) {
            fprintf(stderr, "%s\n", err);
            return 1;
        }
        printf("{\"kind\":\"angelino_spike\",\"axisymmetric\":%s,\"gamma\":%.8g,\"me\":%.8g,\"area_ratio\":%.8g,"
               "\"ideal_length\":%.8g,\"base_radius\":%.8g,\"throat_angle_deg\":%.8g,\"cf_design\":%.8g,\"mach\":[",
               sp.axisymmetric ? "true" : "false", sp.g, sp.Me, r.area_ratio, r.ideal_length, r.base_y,
               r.throat_angle * 57.29577951308232, r.cf_design);
        for (int k = 0; k < r.spike.n; k++) printf("%s%.8g", k ? "," : "", r.mach[k]);
        printf("],");
        print_contour(&r.spike);
        printf("}\n");
        moc_spike_free(&r);
        return 0;
    }
    if (strcmp(argv[1], "base") == 0) {
        if (argc < 6) usage();
        BpSpec bs = {.g = atof(argv[2]), .Me = atof(argv[3]), .truncation = atof(argv[4]), .nlip = 400, .nfan = 100};
        if (argc > 6) bs.theta_bl = atof(argv[6]);
        if (argc > 7) bs.bl_scale = atof(argv[7]);
        BpResult r;
        BpTrace t;
        char err[200];
        if (!bp_evaluate_trace(&bs, atof(argv[5]), &r, &t, 10, err, sizeof err)) {
            fprintf(stderr, "propulsion: %s\n", err);
            return 1;
        }
        printf("{\"pb\":%.9g,\"Mj\":%.9g,\"theta_r_deg\":%.9g,\"M_star\":%.9g,\"npr_closure\":%.9g,\"pr\":%.9g,"
               "\"phi_d\":%.9g,\"p0d\":%.9g,\"L\":%.9g,\"x0\":%.9g,\"xr\":%.9g,\"edge\":[%.9g,%.9g],\"edge_M\":%.9g,"
               "\"ideal_length\":%.9g,\"mass_error\":%.3g,",
               r.pb, r.Mj, r.theta_r * 57.29577951308232, r.M_star, r.npr_closure, r.pr, r.phi_d, r.p0d, r.L, r.x0, r.xr,
               r.edge_x, r.edge_y, r.edge_M, r.ideal_length, r.mass_error);
        printf("\"wall\":[");
        for (int k = 0; k < t.nwall; k++) printf("%s[%.7g,%.7g]", k ? "," : "", t.wx[k], t.wy[k]);
        printf("],\"boundary\":[");
        for (int k = 0; k < t.nb; k++) printf("%s[%.7g,%.7g]", k ? "," : "", t.bx[k], t.by[k]);
        printf("],\"lines\":[");
        for (int q = 0; q < t.nlines; q++) {
            printf("%s[", q ? "," : "");
            for (int k = 0; k < t.len[q]; k++) printf("%s[%.6g,%.6g]", k ? "," : "", t.lx[q][k], t.ly[q][k]);
            printf("]");
        }
        printf("]}\n");
        bp_trace_free(&t);
        return 0;
    }
    if (strcmp(argv[1], "basesolve") == 0) {
        if (argc < 9) usage();
        BpSpec bs = {.g = atof(argv[2]), .Me = atof(argv[3]), .truncation = atof(argv[4]), .N = atof(argv[5]),
                     .theta_bl = atof(argv[6]), .bl_scale = atof(argv[7]), .bleed = atof(argv[8]), .nlip = 400, .nfan = 100};
        BpResult r;
        char err[200];
        if (!bp_solve(&bs, &r, err, sizeof err)) {
            printf("{\"error\":\"%s\"}\n", err);
            return 1;
        }
        printf("{\"pb\":%.9g,\"Mj\":%.9g,\"theta_r_deg\":%.9g,\"M_star\":%.9g,\"npr_closure\":%.9g,\"pr\":%.9g,"
               "\"phi_d\":%.9g,\"L\":%.9g,\"x0\":%.9g,\"xr\":%.9g,\"edge\":[%.9g,%.9g],\"edge_p\":%.9g}\n",
               r.pb, r.Mj, r.theta_r * 57.29577951308232, r.M_star, r.npr_closure, r.pr, r.phi_d, r.L, r.x0, r.xr,
               r.edge_x, r.edge_y, r.edge_p);
        return 0;
    }
    if (strcmp(argv[1], "baselayer") == 0) {
        if (argc < 12) usage();
        BpSpec bs = {.g = atof(argv[2]), .Me = atof(argv[3]), .truncation = atof(argv[4])};
        double th = bp_plug_boundary_layer(&bs, atof(argv[5]), atof(argv[6]), atof(argv[7]), atof(argv[8]), atof(argv[9]),
                                           atof(argv[10]), atof(argv[11]));
        printf("{\"theta_lip\":%.9g,\"theta_m\":%.9g}\n", th, th * atof(argv[11]));
        return 0;
    }
    if (strcmp(argv[1], "solid") == 0) {
        if (argc < 4) usage();
        JsonError je;
        JsonValue *J = json_read_file(argv[2], 1 << 28, &je);
        if (!J) {
            fprintf(stderr, "propulsion: %s: %s\n", argv[2], je.message);
            return 1;
        }
        SdfNode *solid = scene_node(json_get(J, "solid"), err, sizeof err);
        if (!solid) {
            fprintf(stderr, "propulsion: %s\n", err);
            return 1;
        }
        double lo[3], hi[3], h = json_get_num(J, "cell_m", 2e-4), pad = 2.0 * h;
        sdf_bounds(solid, lo, hi);
        const JsonValue *ur = json_get(J, "unroll");
        if (ur && ur->type == JSON_OBJECT) {
            /* the solid on a surface of revolution, developed: a meridian polyline (x, r) sampled at n_s points along
             * its length and n_theta angles round the axis; an 8-bit PGM, rows the angle, columns the length, 0 inside
             * the solid and 255 in the void (the channel map of a cooled wall at the channels' mid-depth) */
            const JsonValue *pl = json_get(ur, "path_m");
            int np = (int)json_len(pl), ns = (int)json_get_num(ur, "n_s", 1200), nt = (int)json_get_num(ur, "n_theta", 1440);
            if (np < 2 || ns < 2 || nt < 2) {
                fprintf(stderr, "propulsion: unroll needs path_m (2 or more points), n_s and n_theta\n");
                return 1;
            }
            double *px = malloc(sizeof(double) * (size_t)np), *pr = malloc(sizeof(double) * (size_t)np), *cs = malloc(sizeof(double) * (size_t)np);
            cs[0] = 0;
            for (int i = 0; i < np; i++) {
                px[i] = num_or(json_at(pl, (size_t)i), 0, 0), pr[i] = num_or(json_at(pl, (size_t)i), 1, 0);
                if (i) cs[i] = cs[i - 1] + hypot(px[i] - px[i - 1], pr[i] - pr[i - 1]);
            }
            char path[4200];
            snprintf(path, sizeof path, "%s.pgm", argv[3]);
            FILE *f = fopen(path, "wb");
            if (!f) {
                fprintf(stderr, "propulsion: cannot write %s\n", path);
                return 1;
            }
            fprintf(f, "P5\n%d %d\n255\n", ns, nt);
            unsigned char *row = malloc((size_t)ns);
            for (int j = 0; j < nt; j++) {
                double th = 2 * M_PI * j / nt;
                int seg = 0;
                for (int i = 0; i < ns; i++) {
                    double sq = cs[np - 1] * i / (ns - 1);
                    while (seg < np - 2 && cs[seg + 1] < sq) seg++;
                    double L = cs[seg + 1] - cs[seg], w = L > 0 ? (sq - cs[seg]) / L : 0;
                    double x = px[seg] + w * (px[seg + 1] - px[seg]), r = pr[seg] + w * (pr[seg + 1] - pr[seg]);
                    row[i] = sdf_eval(solid, x, r * cos(th), r * sin(th)) < 0.0 ? 0 : 255;
                }
                fwrite(row, 1, (size_t)ns, f);
            }
            free(row), fclose(f), free(px), free(pr), free(cs);
            printf("{\"unroll\":\"%s\",\"n_s\":%d,\"n_theta\":%d}\n", path, ns, nt);
            sdf_free(solid);
            json_free(J);
            return 0;
        }
        const JsonValue *sl = json_get(J, "slice");
        if (sl && sl->type == JSON_OBJECT) {
            /* the solid's section in the plane z = value (x along the axis, y across): an 8-bit PGM, 0 inside the solid,
             * 255 in the void, with the pixel size and origin in a JSON header beside it */
            double res = json_get_num(sl, "res_m", 2e-4), zv = json_get_num(sl, "z_m", 0.0);
            int nx = (int)ceil((hi[0] - lo[0]) / res) + 1, ny = (int)ceil((hi[1] - lo[1]) / res) + 1;
            char path[4200];
            snprintf(path, sizeof path, "%s.pgm", argv[3]);
            FILE *f = fopen(path, "wb");
            if (!f) {
                fprintf(stderr, "propulsion: cannot write %s\n", path);
                return 1;
            }
            fprintf(f, "P5\n%d %d\n255\n", nx, ny);
            unsigned char *row = malloc((size_t)nx);
            for (int j = ny - 1; j >= 0; j--) {
                for (int i = 0; i < nx; i++)
                    row[i] = sdf_eval(solid, lo[0] + i * res, lo[1] + j * res, zv) < 0.0 ? 0 : 255;
                fwrite(row, 1, (size_t)nx, f);
            }
            free(row);
            fclose(f);
            printf("{\"slice\":\"%s\",\"nx\":%d,\"ny\":%d,\"x0_m\":%.6g,\"y0_m\":%.6g,\"res_m\":%.6g,\"z_m\":%.6g}\n", path,
                   nx, ny, lo[0], lo[1], res, zv);
            sdf_free(solid);
            json_free(J);
            return 0;
        }
        for (int q = 0; q < 3; q++) lo[q] -= pad, hi[q] += pad;
        SdfMesh m;
        if (!sdf_mesh(solid, lo, hi, h, &m, err, sizeof err)) {
            fprintf(stderr, "propulsion: %s\n", err);
            return 1;
        }
        size_t bad;
        int shells;
        double vol;
        sdf_mesh_check(&m, &bad, &shells, &vol);
        /* surface tags: each triangle takes the tag of the primitive (or profile edge) active at its centroid, written in
         * the STL's attribute field with a sidecar naming them (docs/contracts/stl-tags.md) */
        bool tagged = g_ntag > 0 && sdf_mesh_tags(solid, &m);
        bool ok = sdf_write_stl(&m, argv[3], json_get_str(J, "header", "OpenPhysicsAI implicit solid, mm"), err, sizeof err);
        if (ok && tagged) {
            char side[4200];
            snprintf(side, sizeof side, "%s.tags.json", argv[3]);
            FILE *tf = fopen(side, "w");
            if (!tf) ok = false;
            else {
                fprintf(tf, "{\"format\": \"openphysicsai-stl-tags/1\", \"tags\": {");
                for (int i = 0; i < g_ntag; i++) {
                    fprintf(tf, "%s\"%d\": \"", i ? ", " : "", i + 1);
                    for (const char *c = g_tag_name[i]; *c; c++) /* names are plain identifiers; escape quotes and backslashes anyway */
                        fprintf(tf, (*c == '"' || *c == '\\') ? "\\%c" : "%c", *c);
                    fprintf(tf, "\"");
                }
                fprintf(tf, "}}\n");
                ok = fclose(tf) == 0;
            }
        }
        printf("{\"stl\":\"%s\",\"written\":%s,\"triangles\":%zu,\"vertices\":%zu,\"bad_edges\":%zu,\"shells\":%d,"
               "\"volume_m3\":%.9g,\"bounds_m\":[[%.6g,%.6g,%.6g],[%.6g,%.6g,%.6g]]", argv[3], ok ? "true" : "false", m.nt, m.nv,
               bad, shells, vol, lo[0] + pad, lo[1] + pad, lo[2] + pad, hi[0] - pad, hi[1] - pad, hi[2] - pad);
        if (tagged) { /* area of each tag (m^2), and of untagged triangles under id 0 */
            double *ta = calloc((size_t)g_ntag + 1, sizeof(double));
            for (size_t t = 0; t < m.nt && ta; t++) {
                const float *p0 = m.v + 3 * m.t[3 * t], *p1 = m.v + 3 * m.t[3 * t + 1], *p2 = m.v + 3 * m.t[3 * t + 2];
                double e1[3] = {p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]}, e2[3] = {p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]};
                double cx = e1[1] * e2[2] - e1[2] * e2[1], cy = e1[2] * e2[0] - e1[0] * e2[2], cz = e1[0] * e2[1] - e1[1] * e2[0];
                ta[m.tag[t]] += 0.5 * sqrt(cx * cx + cy * cy + cz * cz);
            }
            printf(",\"tags\":{\"untagged_m2\":%.6g", ta ? ta[0] : 0.0);
            for (int i = 0; i < g_ntag && ta; i++) printf(",\"%s\":%.6g", g_tag_name[i], ta[i + 1]);
            printf("}");
            free(ta);
        }
        if (shells > 1) {
            SdfShell sh[64];
            int nsh = sdf_mesh_shells(&m, sh, 64);
            printf(",\"shell_list\":[");
            for (int k = 0; k < nsh && k < 64; k++)
                printf("%s{\"volume_m3\":%.6g,\"centre_m\":[%.5g,%.5g,%.5g],\"triangles\":%zu}", k ? "," : "", sh[k].volume,
                       sh[k].centre[0], sh[k].centre[1], sh[k].centre[2], sh[k].triangles);
            printf("]");
        }
        const JsonValue *ck = json_get(J, "check");
        if (ck && ck->type == JSON_OBJECT) {
            PcRules r = {0};
            double up[3];
            if (vec3(json_get(ck, "up"), up)) memcpy(r.up, up, sizeof up);
            r.overhang_deg = json_get_num(ck, "overhang_deg", 0), r.min_wall = json_get_num(ck, "min_wall_m", 0);
            r.min_passage = json_get_num(ck, "min_passage_m", 0), r.voxel = json_get_num(ck, "voxel_m", 0);
            r.disable_passage_exemption = json_get_bool(ck, "disable_passage_exemption", false);
            PcReport rep;
            if (pc_check(solid, &m, &r, &rep, err, sizeof err)) {
                printf(",\"print\":{\"size_m\":%.6g,\"min_wall_rule_m\":%.6g,\"overhang_m2\":%.6g,\"hard_m2\":%.6g,"
                       "\"internal_m2\":%.6g,\"flattest_deg\":%.4g,\"thin_m2\":%.6g,\"thinnest_m\":%.6g,\"narrow_m2\":%.6g,"
                       "\"narrowest_m\":%.6g,\"trapped\":%d,\"trapped_m3\":%.6g,\"cavities\":[",
                       rep.size, rep.min_wall, rep.overhang_area, rep.hard_area, rep.internal_area, rep.worst_overhang_deg,
                       rep.thin_area, isinf(rep.min_thickness) ? -1.0 : rep.min_thickness, rep.narrow_area,
                       isinf(rep.min_gap) ? -1.0 : rep.min_gap, rep.ncav, rep.trapped_volume);
                for (int c = 0; c < rep.ncav; c++)
                    printf("%s{\"closed\":%s,\"volume_m3\":%.6g,\"at\":[%.6g,%.6g,%.6g]}", c ? "," : "", rep.cav[c].closed ? "true" : "false",
                           rep.cav[c].volume, rep.cav[c].centroid[0], rep.cav[c].centroid[1], rep.cav[c].centroid[2]);
                printf("],\"disable_passage_exemption\":%s}", r.disable_passage_exemption ? "true" : "false");
                /* the per-triangle verdicts beside the STL, for a report by feature (GOALS.md G19 step 9): "PCF1", the
                 * triangle count (uint64), then per triangle its PC_* flags (uint8), traced thickness and gap (float32, m;
                 * gap INFINITY when the ray leaves the part), in the STL's triangle order */
                const char *fo = json_get_str(ck, "flags_out", NULL);
                if (fo && *fo) {
                    FILE *ff = fopen(fo, "wb");
                    uint64_t nt64 = rep.nt;
                    bool wrote = ff && fwrite("PCF1", 1, 4, ff) == 4 && fwrite(&nt64, sizeof nt64, 1, ff) == 1 &&
                                 fwrite(rep.flags, 1, rep.nt, ff) == rep.nt &&
                                 fwrite(rep.thickness, sizeof(float), rep.nt, ff) == rep.nt &&
                                 fwrite(rep.gap, sizeof(float), rep.nt, ff) == rep.nt;
                    if (ff) wrote = (fclose(ff) == 0) && wrote;
                    printf(",\"print_flags\":{\"path\":\"%s\",\"written\":%s}", fo, wrote ? "true" : "false");
                }
                pc_report_free(&rep);
            } else {
                printf(",\"print\":{\"error\":\"%s\"}", err);
            }
        }
        printf("}\n");
        sdf_mesh_free(&m);
        sdf_free(solid);
        json_free(J);
        return ok ? 0 : 1;
    }
    if (strcmp(argv[1], "sdfcompare") == 0) {
        if (argc < 3) usage();
        JsonError je;
        JsonValue *J = json_read_file(argv[2], 1 << 28, &je);
        if (!J) {
            fprintf(stderr, "propulsion: %s: %s\n", argv[2], je.message);
            return 1;
        }
        SdfNode *solid = scene_node(json_get(J, "solid"), err, sizeof err);
        if (!solid) {
            fprintf(stderr, "propulsion: %s\n", err);
            return 1;
        }
        long n = argc > 3 ? atol(argv[3]) : 1000000;
        double band = argc > 4 ? atof(argv[4]) : 2e-3;
        uint64_t seed = argc > 5 ? strtoull(argv[5], NULL, 10) : 1;
        if (n < 1 || !(band > 0)) usage();
        double lo[3], hi[3], mlo[3], mhi[3];
        sdf_bounds(solid, lo, hi);
        for (int q = 0; q < 3; q++) mlo[q] = lo[q] - 2.0 * band, mhi[q] = hi[q] + 2.0 * band;
        SdfMesh m; /* the surface's points, from a coarse mesh */
        if (!sdf_mesh(solid, mlo, mhi, 2e-3, &m, err, sizeof err) || m.nv == 0) {
            fprintf(stderr, "propulsion: %s\n", m.nv == 0 ? "the solid has no surface in its box" : err);
            return 1;
        }
        size_t np = 2 * (size_t)n;
        double *P = malloc(sizeof(double) * 3 * np), *ref = malloc(sizeof(double) * np), *got = malloc(sizeof(double) * np);
        if (!P || !ref || !got) {
            fprintf(stderr, "propulsion: out of memory\n");
            return 1;
        }
        uint64_t s = seed;
        for (size_t i = 0; i < np; i++) {
            double *p = P + 3 * i;
            if (i < (size_t)n) /* spread over the box, a band wider */
                for (int q = 0; q < 3; q++) p[q] = lo[q] - band + (hi[q] - lo[q] + 2.0 * band) * u01(&s);
            else { /* within band of a surface vertex */
                size_t v = (size_t)(u01(&s) * (double)m.nv);
                if (v >= m.nv) v = m.nv - 1;
                for (int q = 0; q < 3; q++) p[q] = m.v[3 * v + q] + band * (2.0 * u01(&s) - 1.0);
            }
        }
        double t0 = thread_seconds();
        for (size_t i = 0; i < np; i++) ref[i] = sdf_eval_all(solid, P[3 * i], P[3 * i + 1], P[3 * i + 2]);
        double t1 = thread_seconds();
        for (size_t i = 0; i < np; i++) got[i] = sdf_eval(solid, P[3 * i], P[3 * i + 1], P[3 * i + 2]);
        double t2 = thread_seconds();
        size_t bad[2] = {0, 0}, nan_ref = 0, first = SIZE_MAX;
        for (size_t i = 0; i < np; i++) {
            if (isnan(ref[i])) nan_ref++;
            if (memcmp(&ref[i], &got[i], sizeof(double)) != 0) {
                bad[i >= (size_t)n]++;
                if (first == SIZE_MAX) first = i;
            }
        }
        printf("{\"scene\":\"%s\",\"points_box\":%ld,\"points_surface\":%ld,\"band_m\":%.6g,\"seed\":%llu,"
               "\"differ_box\":%zu,\"differ_surface\":%zu,\"nan_reference\":%zu,\"seconds_all\":%.3f,\"seconds_skipping\":%.3f,"
               "\"us_per_eval_all\":%.4g,\"us_per_eval_skipping\":%.4g,\"speedup\":%.4g",
               argv[2], n, n, band, (unsigned long long)seed, bad[0], bad[1], nan_ref, t1 - t0, t2 - t1, 1e6 * (t1 - t0) / (double)np,
               1e6 * (t2 - t1) / (double)np, (t1 - t0) / fmax(t2 - t1, 1e-12));
        if (first != SIZE_MAX)
            printf(",\"first_difference\":{\"at_m\":[%.17g,%.17g,%.17g],\"all\":%.17g,\"skipping\":%.17g}", P[3 * first],
                   P[3 * first + 1], P[3 * first + 2], ref[first], got[first]);
        printf("}\n");
        free(P), free(ref), free(got);
        sdf_mesh_free(&m);
        sdf_free(solid);
        json_free(J);
        return bad[0] + bad[1] == 0 ? 0 : 1;
    }
    if (strcmp(argv[1], "regen") == 0) {
        if (argc < 3) usage();
        JsonError je;
        JsonValue *J = json_read_file(argv[2], 1 << 24, &je);
        if (!J) {
            fprintf(stderr, "propulsion: %s: %s\n", argv[2], je.message);
            return 1;
        }
        /* propellants */
        ThReactant r[TH_MAXR];
        char names[TH_MAXR][32];
        int nr = 0;
        double of = json_get_num(J, "of", 0);
        const JsonValue *fu = json_get(J, "fuel");
        double fsum = 0;
        for (size_t k = 0; k < json_len(fu) && nr < TH_MAXR - 1; k++) {
            const JsonValue *f = json_at(fu, k);
            snprintf(names[nr], sizeof names[nr], "%s", json_get_str(f, "name", ""));
            r[nr] = (ThReactant){names[nr], json_get_num(f, "fraction", 1.0), json_get_num(f, "T", 298.15)};
            fsum += r[nr].mass_fraction;
            nr++;
        }
        for (int k = 0; k < nr; k++) r[k].mass_fraction = r[k].mass_fraction / fsum / (1.0 + of);
        const JsonValue *oxv = json_get(J, "ox");
        snprintf(names[nr], sizeof names[nr], "%s", json_get_str(oxv, "name", "O2(L)"));
        r[nr] = (ThReactant){names[nr], of / (1.0 + of), json_get_num(oxv, "T", 90.17)};
        nr++;
        ThSystem sys;
        double pc = json_get_num(J, "pc_pa", 1e6);
        if (!th_system_init(&sys, r, nr, NULL, 0, err, sizeof err)) {
            fprintf(stderr, "propulsion: %s\n", err);
            return 1;
        }
        double eta = json_get_num(J, "eta_cstar", 1.0);
        if (eta < 1.0 && !rg_match_cstar(&sys, pc, eta, err, sizeof err)) {
            fprintf(stderr, "propulsion: %s\n", err);
            return 1;
        }
        static RgGasPath gp;
        if (!rg_gas_path(&sys, pc, json_get_num(J, "sub_max", 8.0), json_get_num(J, "sup_max", 40.0), &gp, err, sizeof err)) {
            fprintf(stderr, "propulsion: %s\n", err);
            return 1;
        }
        /* stations */
        const JsonValue *sv = json_get(J, "stations");
        int n = (int)json_len(sv);
        RgStation *st = calloc((size_t)n, sizeof *st);
        RgStationOut *out = calloc((size_t)n, sizeof *out);
        const JsonValue *wall = json_get(J, "wall");
        const JsonValue *kt = json_get(wall, "k_table");
        for (int i = 0; i < n; i++) {
            const JsonValue *q = json_at(sv, (size_t)i);
            st[i].x = json_get_num(q, "x", 0), st[i].r = json_get_num(q, "r", 0), st[i].s = json_get_num(q, "s", 0);
            st[i].sbl = json_get_num(q, "sbl", 0);
            st[i].nch = (int)json_get_int(q, "nch", 0);
            st[i].area_ratio = json_get_num(q, "area_ratio", 1), st[i].supersonic = json_get_bool(q, "supersonic", false);
            const char *hot = json_get_str(q, "hot", "");
            st[i].hot = strcmp(hot, "bartz") == 0 ? 1 + RG_BARTZ : strcmp(hot, "flatplate") == 0 ? 1 + RG_FLAT_PLATE
                        : strcmp(hot, "nu") == 0 ? 1 + RG_NU_CORRELATION : 0;
            RgSection *sec = &st[i].sec;
            sec->b = json_get_num(q, "b", 2e-3), sec->h = json_get_num(q, "h", 2e-3), sec->w = json_get_num(q, "w", 2e-3);
            sec->t = json_get_num(q, "t", 1e-3), sec->d = json_get_num(q, "d", 2e-3), sec->cell = json_get_num(q, "cell", 0);
            sec->k = json_get_num(wall, "k", 100.0);
            sec->nkt = 0;
            for (size_t k = 0; k < json_len(kt) && k < 32; k++) {
                sec->kt_T[k] = json_at(json_at(kt, k), 0)->u.number, sec->kt_k[k] = json_at(json_at(kt, k), 1)->u.number;
                sec->nkt = (int)k + 1;
            }
        }
        RgSpec sp = {0};
        sp.n = n, sp.st = st, sp.nch = (int)json_get_int(J, "channels", 20), sp.gas = &gp;
        const char *model = json_get_str(J, "model", "bartz");
        sp.model = strcmp(model, "flatplate") == 0 ? RG_FLAT_PLATE : strcmp(model, "nu") == 0 ? RG_NU_CORRELATION : RG_BARTZ;
        sp.C = json_get_num(J, "C", 0.031), sp.Dt = json_get_num(J, "Dt_m", 0.02), sp.rc_throat = json_get_num(J, "rc_throat_m", 0.02);
        sp.x_origin = json_get_num(J, "x_origin_m", 0.0), sp.mdot_gas = json_get_num(J, "mdot_gas_kg_s", 1.0);
        const JsonValue *co = json_get(J, "coolant");
        const char *ck = json_get_str(co, "kind", "water");
        sp.coolant = strcmp(ck, "methanol") == 0 ? RG_METHANOL : strcmp(ck, "dodecane") == 0 ? RG_DODECANE
                     : strcmp(ck, "test") == 0 ? RG_TESTFLUID : RG_WATER;
        sp.mdot_cool = json_get_num(co, "mdot_kg_s", 0.1), sp.tin = json_get_num(co, "tin_k", 300);
        sp.pin = json_get_num(co, "pin_pa", 3e6), sp.counterflow = json_get_bool(co, "counterflow", true);
        /* the coolant side (src/lab/propulsion/regen.h; options of the AI loop's third pass, GOALS.md G19 step 9,
         * 2026-10-08, each defaulting to the earlier rule): ks_m the heat-transfer roughness (Dipprey and Sabersky) and,
         * unless ks_friction_m is given, the friction's; ks_friction_m the friction's own roughness in Colebrook (pressure
         * drop, Norris's f/f0); coolant_nu 0 Dipprey and Sabersky, 1 Norris capped at f/f0 = 4, 2 smooth Gnielinski. The
         * spec's eta_cstar above is the hot gas's c* efficiency for the heat only: this tool computes no specific impulse
         * (a design model passes its eta_cstar for the heat here and keeps its own for the performance). */
        sp.ks = json_get_num(J, "ks_m", 2e-5), sp.coolant_nu = (int)json_get_int(J, "coolant_nu", 0);
        sp.ks_friction = json_get_num(J, "ks_friction_m", 0.0);
        sp.clamp_boiling = json_get_bool(J, "clamp_boiling", false);
        sp.nu_factor = json_get_num(J, "coolant_nu_factor", 0.0); /* the fourth pass's factor on the coolant's Nu (0: none) */
        double twg_fixed = json_get_num(J, "gas_only_twg_k", 0.0);
        if (twg_fixed > 0.0) {
            /* the hot gas alone at a fixed wall temperature: h, Taw and the heat flux at each station, and the heat
             * per unit of wall area integrated along the stations (W per radian of circumference: r q ds) */
            printf("{\"ok\":true,\"Tc_k\":%.6g,\"cstar_m_s\":%.6g,\"gamma0\":%.6g,\"stations\":[", gp.Tc, gp.cstar, gp.gamma0);
            double Qrad = 0.0, qprev = 0.0;
            for (int i = 0; i < n; i++) {
                RgGasPoint pt;
                rg_gas_at(&gp, st[i].area_ratio, st[i].supersonic, &pt);
                double taw = rg_taw(&gp, &pt);
                RgHotModel m = st[i].hot > 0 ? (RgHotModel)(st[i].hot - 1) : sp.model;
                double hg = m == RG_BARTZ ? rg_h_bartz(&gp, sp.Dt, sp.rc_throat, &pt, twg_fixed)
                            : m == RG_FLAT_PLATE ? rg_h_flatplate(&pt, sp.x_origin + (st[i].sbl > 0 ? st[i].sbl : st[i].s), twg_fixed, taw)
                                                 : rg_h_nu(sp.C, sp.mdot_gas, 2.0 * st[i].r, &pt);
                double q = hg * (taw - twg_fixed);
                if (i > 0) {
                    double ds = hypot(st[i].x - st[i - 1].x, st[i].r - st[i - 1].r);
                    Qrad += 0.5 * (q * st[i].r + qprev * st[i - 1].r) * ds;
                }
                qprev = q;
                printf("%s{\"x\":%.6g,\"r\":%.6g,\"hg\":%.6g,\"taw\":%.6g,\"q\":%.6g}", i ? "," : "", st[i].x, st[i].r, hg, taw, q);
            }
            printf("],\"Q_w\":%.6g}\n", 2.0 * M_PI * Qrad);
            free(st), free(out);
            json_free(J);
            return 0;
        }
        RgResult res;
        bool ok = rg_march(&sp, out, &res, err, sizeof err);
        if (ok && !(isfinite(res.dT) && isfinite(res.dp) && isfinite(res.Q) && isfinite(res.twg_max))) {
            ok = false;
            snprintf(err, sizeof err, "the march produced a non-finite state");
        }
        printf("{\"ok\":%s,", ok ? "true" : "false");
        if (!ok) printf("\"error\":\"%s\",", err);
        printf("\"Tc_k\":%.6g,\"cstar_m_s\":%.6g,\"gamma0\":%.6g,", gp.Tc, gp.cstar, gp.gamma0);
        if (ok)
            printf("\"dT_k\":%.6g,\"dp_pa\":%.6g,\"Q_w\":%.6g,\"twg_max_k\":%.6g,\"twc_max_k\":%.6g,\"q_max_w_m2\":%.6g,"
                   "\"boil_margin_k\":%.6g,", res.dT, res.dp, res.Q, res.twg_max, res.twc_max, res.q_max, res.boil_margin);
        printf("\"stations\":[");
        for (int i = 0; i < n && ok; i++) {
            double v[11] = {out[i].tc, out[i].pc, out[i].vel, out[i].re, out[i].hc, out[i].hg, out[i].taw, out[i].q,
                            out[i].twg, out[i].twc, isinf(out[i].tsat) ? 1e9 : out[i].tsat};
            for (int k = 0; k < 11; k++)
                if (!isfinite(v[k])) v[k] = -1.0; /* never NaN in JSON */
            printf("%s{\"x\":%.6g,\"tc\":%.6g,\"pc\":%.6g,\"vel\":%.5g,\"re\":%.5g,\"hc\":%.5g,\"hg\":%.5g,\"taw\":%.6g,"
                   "\"q\":%.6g,\"twg\":%.6g,\"twc\":%.6g,\"tsat\":%.6g}", i ? "," : "", st[i].x, v[0], v[1], v[2], v[3], v[4],
                   v[5], v[6], v[7], v[8], v[9], v[10]);
        }
        printf("]}\n");
        free(st), free(out);
        json_free(J);
        return ok ? 0 : 1;
    }
    usage();
    return 2;
}
