/* queue_estimate.c - peak memory and wall time of a finite-element analysis on this machine (queue.h, docs/queue.md)
 *
 * The model of one class of analysis (analysis kind, element, solver after "auto" is resolved) is a power law over a
 * floor, y = y0 + a (N / 1e5)^p, N the unknowns. Its sources, in order:
 *   1. the queue's own history (<state>/history.jsonl): every job submitted with its features ("fem") that succeeded
 *      adds its wall time and its peak memory;
 *   2. for the time only, run records: <root>/<project>/runs/<job>/summary.json (the solver's seconds, its method, the
 *      free degrees of freedom) with spec.json (the mesh method and order), plus the default overhead, times 1.25 for
 *      assembly, stress recovery and writing, which the solver's seconds leave out;
 *   3. the default model below, measured on the development laptop.
 * The fit is weighted least squares of log(y - y0) on log N over the 40 newest points, y0 the default's floor or 0.9 of
 * the smallest point, whichever is lower. Only points whose variable part is at least half of them (y - y0 >= y / 2)
 * say anything about the law: points near the floor are noise of start-up and sampling (the first run of criterion (d),
 * 2026-10-08, extrapolated a slope through two of them to a factor 2 in memory). The exponent is fitted when two such
 * points span a factor 1.5 in N, within [0.5, 2.5]; otherwise it is the default's. The amplitude comes from those
 * points, or from the default when there is none. */
#define _XOPEN_SOURCE 700
#define _DARWIN_C_SOURCE
#include "queue_internal.h"

#include "../core/paths.h"

#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* ---- the default model ------------------------------------------------------------------------------------------------
 * Measured on the development laptop (MacBook Air M2, 8 GB, 4 performance and 4 efficiency cores) on 2026-10-08, while
 * other sessions held its load average between 17 and 75: 15 static_structural runs of tools/queuetest.py --fem-job
 * (a voxel or tetrahedral block, held at one end and loaded at the other, through openphysics-mcp from project creation to
 * the end of the job) submitted through the queue, the fit of this file applied to them. Memory is the job's peak (the
 * largest of the kernel's peaks and the sampled sum of its processes); time its wall time divided by max(1, mean load /
 * 8), as on an idle machine. docs/queue.md lists the runs. */
typedef struct DefaultModel {
    const char *analysis, *element, *solver;
    double m0, ma, mp; /* MB */
    double t0, ta, tp; /* s, on an idle machine */
    const char *note;
} DefaultModel;

static const DefaultModel DEFAULTS[] = {
    {"static_structural", "hex8", "direct", 15, 1360, 1.34, 0.1, 74, 1.88, "measured: 8 runs, 1 800 to 25 000 unknowns"},
    {"static_structural", "hex8", "iterative", 15, 165, 1.16, 0.1, 4.0, 1.12, "measured: 3 runs, 4 100 to 25 000 unknowns"},
    {"static_structural", "tet10", "direct", 15, 1485, 1.30, 0.1, 790, 2.5, "measured: 2 runs, 17 000 and 39 000 unknowns"},
    {"static_structural", "tet10", "iterative", 15, 180, 1.04, 0.1, 4.1, 1.0, "measured: 2 runs, 39 000 and 77 000 unknowns, time exponent taken as 1"},
    {"static_structural", "tet4", "direct", 15, 1360, 1.34, 0.1, 74, 1.88, "not measured: taken as hex8"},
    {"static_structural", "tet4", "iterative", 15, 165, 1.16, 0.1, 4.0, 1.12, "not measured: taken as hex8"},
    /* every other analysis: twice the hex8 iterative model per step, not measured (to be replaced by the history the
     * queue gathers) */
    {"*", "*", "*", 30, 330, 1.16, 0.2, 8.0, 1.12, "not measured: twice the hex8 iterative model per step"},
};

static const DefaultModel *default_model(const char *analysis, const char *element, const char *solver) {
    size_t n = sizeof DEFAULTS / sizeof DEFAULTS[0];
    for (size_t i = 0; i + 1 < n; i++)
        if (!strcmp(DEFAULTS[i].analysis, analysis) && !strcmp(DEFAULTS[i].element, element) && !strcmp(DEFAULTS[i].solver, solver)) return &DEFAULTS[i];
    return &DEFAULTS[n - 1];
}

/* ---- features ---------------------------------------------------------------------------------------------------------- */

static bool structural(const char *analysis) { return !strcmp(analysis, "static_structural") || !strcmp(analysis, "thermomechanical"); }

static const char *resolve_solver(const QueueFem *f) {
    if (!strcmp(f->solver, "direct")) return "direct";
    if (!strcmp(f->solver, "iterative") || !strcmp(f->solver, "pcg")) return "iterative";
    /* auto, as the solvers decide it (src/fem/solid.c, src/fem/tet.c): a direct factor up to 250 000 equations */
    if (structural(f->analysis)) return f->unknowns <= 250000 ? "direct" : "iterative";
    return "iterative";
}

bool queue_fem_from_json(const JsonValue *o, QueueFem *f, char *err, size_t errlen) {
    memset(f, 0, sizeof *f);
    if (!o || o->type != JSON_OBJECT) {
        snprintf(err, errlen, "the features of an analysis are an object: analysis, element, solver, elements, unknowns, steps");
        return false;
    }
    static const char *const KEYS[] = {"analysis", "element", "solver", "solver_resolved", "elements", "unknowns", "steps", "cores", NULL};
    for (size_t i = 0; i < json_len(o); i++) {
        const char *k = json_key_at(o, i);
        bool ok = false;
        for (int a = 0; KEYS[a] && !ok; a++) ok = !strcmp(k, KEYS[a]);
        if (!ok) {
            snprintf(err, errlen, "unknown feature '%s' (analysis, element, solver, elements, unknowns, steps, cores)", k);
            return false;
        }
    }
    snprintf(f->analysis, sizeof f->analysis, "%s", json_get_str(o, "analysis", "static_structural"));
    snprintf(f->element, sizeof f->element, "%s", json_get_str(o, "element", "hex8"));
    snprintf(f->solver, sizeof f->solver, "%s", json_get_str(o, "solver", "auto"));
    static const char *const ANALYSES[] = {"static_structural", "thermomechanical", "transient_thermal", "conjugate_heat_transfer", NULL};
    bool known = false;
    for (int a = 0; ANALYSES[a] && !known; a++) known = !strcmp(f->analysis, ANALYSES[a]);
    if (!known) {
        snprintf(err, errlen, "analysis '%s' is not one of static_structural, thermomechanical, transient_thermal, conjugate_heat_transfer", f->analysis);
        return false;
    }
    if (strcmp(f->element, "hex8") && strcmp(f->element, "tet10") && strcmp(f->element, "tet4")) {
        snprintf(err, errlen, "element '%s' is not hex8, tet10 or tet4", f->element);
        return false;
    }
    if (strcmp(f->solver, "auto") && strcmp(f->solver, "direct") && strcmp(f->solver, "iterative") && strcmp(f->solver, "pcg")) {
        snprintf(err, errlen, "solver '%s' is not auto, direct or iterative", f->solver);
        return false;
    }
    f->elements = json_get_num(o, "elements", 0);
    f->unknowns = json_get_num(o, "unknowns", 0);
    f->steps = json_get_num(o, "steps", 1);
    f->cores = json_get_num(o, "cores", 0);
    if (!(f->elements >= 0) || !(f->unknowns >= 0) || !(f->steps >= 1) || !(f->cores >= 0) || f->elements > 1e9 || f->unknowns > 3e9 || f->steps > 1e7 ||
        f->cores > 1024) {
        snprintf(err, errlen, "elements and unknowns must be counts (0 or more), steps at least 1, cores from 1 to 1024");
        return false;
    }
    if (f->unknowns <= 0 && f->elements <= 0) {
        snprintf(err, errlen, "an estimate needs the unknowns (degrees of freedom) or the elements of the mesh");
        return false;
    }
    if (f->unknowns <= 0) { /* nodes per element of a compact mesh: hex8 1.15, tet10 1.45, tet4 0.2 */
        double npe = !strcmp(f->element, "tet10") ? 1.45 : (!strcmp(f->element, "tet4") ? 0.2 : 1.15);
        f->unknowns = round(f->elements * npe * (structural(f->analysis) ? 3 : 1));
    }
    return true;
}

JsonValue *queue_fem_json(const QueueFem *f) {
    JsonValue *o = json_object();
    json_set_string(o, "analysis", f->analysis);
    json_set_string(o, "element", f->element);
    json_set_string(o, "solver", f->solver);
    json_set_string(o, "solver_resolved", resolve_solver(f));
    if (f->elements > 0) json_set_number(o, "elements", f->elements);
    json_set_number(o, "unknowns", f->unknowns);
    if (f->steps > 1) json_set_number(o, "steps", f->steps);
    if (f->cores > 0) json_set_number(o, "cores", f->cores);
    return o;
}

/* ---- the history ------------------------------------------------------------------------------------------------------- */

bool queue_history_append(const char *state_dir, const JsonValue *record, char *err, size_t errlen) {
    char path[NV_PATH_MAX];
    queue_dir_file(path, sizeof path, state_dir, "history.jsonl");
    size_t n;
    char *t = json_dump(record, 0, &n, NULL);
    char *line = t ? realloc(t, n + 1) : NULL;
    if (!line) {
        free(t);
        snprintf(err, errlen, "out of memory");
        return false;
    }
    line[n] = '\n';
    int fd = open(path, O_WRONLY | O_CREAT | O_APPEND | O_CLOEXEC, 0600);
    bool ok = fd >= 0 && write(fd, line, n + 1) == (ssize_t)(n + 1) && fsync(fd) == 0;
    if (!ok) snprintf(err, errlen, "cannot append to %s: %s", path, strerror(errno));
    if (fd >= 0) close(fd);
    free(line);
    return ok;
}

typedef struct Pt {
    double n, y;
} Pt;

typedef struct Points {
    Pt *v;
    int k, cap;
} Points;

static void pts_add(Points *p, double n, double y) {
    if (!(n > 0) || !(y > 0) || !isfinite(n) || !isfinite(y)) return;
    if (p->k == p->cap) {
        int nc = p->cap ? 2 * p->cap : 32;
        Pt *nv = realloc(p->v, (size_t)nc * sizeof *nv);
        if (!nv) return;
        p->v = nv, p->cap = nc;
    }
    p->v[p->k++] = (Pt){n, y};
}

/* the queue's own points of one class, oldest first */
static void history_points(const char *state_dir, const char *analysis, const char *element, const char *solver, Points *mem, Points *wall) {
    char path[NV_PATH_MAX], err[200];
    queue_dir_file(path, sizeof path, state_dir, "history.jsonl");
    size_t len = 0;
    char *text = path_read_file(path, (size_t)64 << 20, &len, err, sizeof err);
    if (!text) return;
    double *seen = NULL; /* job and finish time of the lines taken: a daemon that died between the history and the journal
                          * finalizes a job again on restart, and its line must count once */
    size_t nseen = 0, capseen = 0;
    for (char *line = text; line && *line;) {
        char *nl = strchr(line, '\n');
        size_t L = nl ? (size_t)(nl - line) : strlen(line);
        JsonError je;
        JsonValue *o = L ? json_parse(line, L, NULL, &je) : NULL; /* a torn last line is skipped */
        bool dup = false;
        double jid = json_get_num(o, "job", -1), fin = json_get_num(o, "finished_epoch", -1);
        for (size_t k = 0; o && k < nseen && !dup; k++) dup = seen[2 * k] == jid && seen[2 * k + 1] == fin;
        if (o && !dup && nseen == capseen) {
            capseen = capseen ? 2 * capseen : 64;
            double *ns = realloc(seen, 2 * capseen * sizeof *ns);
            if (ns) seen = ns;
            else capseen = nseen;
        }
        if (o && !dup && nseen < capseen) seen[2 * nseen] = jid, seen[2 * nseen + 1] = fin, nseen++;
        if (o && !dup && !strcmp(json_get_str(o, "analysis", ""), analysis) && !strcmp(json_get_str(o, "element", ""), element) &&
            !strcmp(json_get_str(o, "solver_resolved", ""), solver)) {
            double n = json_get_num(o, "unknowns", 0), steps = json_get_num(o, "steps", 1);
            double ncpu = (double)json_get_int(o, "machine_cores", queue_machine_cores()), slow = fmax(1, json_get_num(o, "load_mean", 0) / (ncpu > 0 ? ncpu : 1));
            pts_add(mem, n, json_get_num(o, "peak_memory_mb", 0));
            pts_add(wall, n, json_get_num(o, "wall_s", 0) / (steps > 1 ? steps : 1) / slow); /* time per step on an idle machine */
        }
        json_free(o);
        line = nl ? nl + 1 : NULL;
    }
    free(seen);
    free(text);
}

/* the solve times of run records under the roots (two levels: projects, then their runs) */
static void run_record_points(const char *const *roots, int nroots, const char *analysis, const char *element, const char *solver, Points *solve) {
    for (int r = 0; r < nroots; r++) {
        if (!roots[r] || !roots[r][0]) continue;
        DIR *pd = opendir(roots[r]);
        struct dirent *pe;
        while (pd && (pe = readdir(pd))) {
            if (pe->d_name[0] == '.') continue;
            char runs[NV_PATH_MAX];
            snprintf(runs, sizeof runs, "%s/%s/runs", roots[r], pe->d_name);
            DIR *rd = opendir(runs);
            struct dirent *re;
            while (rd && (re = readdir(rd))) {
                if (strncmp(re->d_name, "job-", 4) != 0) continue;
                char sp[NV_PATH_MAX], pp[NV_PATH_MAX];
                snprintf(sp, sizeof sp, "%s/%s/summary.json", runs, re->d_name);
                snprintf(pp, sizeof pp, "%s/%s/spec.json", runs, re->d_name);
                JsonValue *s = queue_read_json(sp);
                if (!s || strcmp(json_get_str(s, "analysis", ""), analysis) != 0) {
                    json_free(s);
                    continue;
                }
                const JsonValue *sv = json_get(s, "solver"), *m = json_get(s, "model");
                const char *method = json_get_str(sv, "method", "");
                const char *rsolver = strstr(method, "Cholesky") || strstr(method, "direct") ? "direct" : (strstr(method, "pcg") ? "iterative" : "");
                /* the element from the mesh settings the run recorded (the summary's own element field says hex8 for
                 * every mesh) */
                JsonValue *spec = queue_read_json(pp);
                const JsonValue *mesh = json_get(json_get(spec, "project"), "mesh");
                const char *mm = json_get_str(mesh, "method", "");
                const char *relem = !strcmp(mm, "tet") ? (json_get_int(mesh, "order", 2) == 1 ? "tet4" : "tet10") : (strstr(mm, "hex8") || !strcmp(mm, "voxel") ? "hex8" : "");
                if (!strcmp(rsolver, solver) && !strcmp(relem, element) && json_get_bool(sv, "converged", true))
                    pts_add(solve, json_get_num(m, "free_dofs", 0), json_get_num(sv, "seconds", 0));
                json_free(spec);
                json_free(s);
            }
            if (rd) closedir(rd);
        }
        if (pd) closedir(pd);
    }
}

/* ---- the fit ----------------------------------------------------------------------------------------------------------- */

typedef struct Fit {
    double y0, a, p;
    int used;
    double nmin, nmax, error_factor;
    bool slope_fitted;
} Fit;

/* y = y0 + a (n / 1e5)^p over the newest 40 points; false when there is no point. a_default is used when no point
 * stands clear of the floor */
static bool fit_points(const Points *pts, double y0_default, double a_default, double p_default, Fit *f) {
    int from = pts->k > 40 ? pts->k - 40 : 0;
    double ymin = INFINITY;
    for (int i = from; i < pts->k; i++) ymin = fmin(ymin, pts->v[i].y);
    if (!isfinite(ymin)) return false;
    f->y0 = fmin(y0_default, 0.9 * ymin);
    double sw = 0, sx = 0, sz = 0, sxx = 0, sxz = 0;
    f->used = 0, f->nmin = INFINITY, f->nmax = 0;
    for (int i = from; i < pts->k; i++) {
        double y = pts->v[i].y, n = pts->v[i].n;
        if (y - f->y0 < 0.5 * y) continue; /* near the floor: start-up and sampling noise, not the law */
        double w = (y - f->y0) / y, x = log(n / 1e5), z = log(y - f->y0);
        w *= w;
        sw += w, sx += w * x, sz += w * z, sxx += w * x * x, sxz += w * x * z;
        f->used++, f->nmin = fmin(f->nmin, n), f->nmax = fmax(f->nmax, n);
    }
    double p = p_default;
    if (f->used == 0) { /* every point sits on the floor: the floor is the history's, the law the default's */
        f->p = p_default, f->a = a_default, f->slope_fitted = false;
        f->nmin = INFINITY, f->nmax = 0;
        for (int i = from; i < pts->k; i++) f->nmin = fmin(f->nmin, pts->v[i].n), f->nmax = fmax(f->nmax, pts->v[i].n);
        f->error_factor = 1;
        for (int i = from; i < pts->k; i++) {
            double r = (f->y0 + f->a * pow(pts->v[i].n / 1e5, f->p)) / pts->v[i].y;
            f->error_factor = fmax(f->error_factor, r > 1 ? r : 1 / r);
        }
        return true;
    }
    f->slope_fitted = false;
    if (f->used >= 2 && f->nmax / f->nmin >= 1.5) {
        double var = sxx - sx * sx / sw;
        if (var > 1e-12) p = (sxz - sx * sz / sw) / var, f->slope_fitted = true;
    }
    if (p < 0.5) p = 0.5;
    if (p > 2.5) p = 2.5;
    f->p = p;
    f->a = exp((sz - p * sx) / sw);
    f->error_factor = 1;
    for (int i = from; i < pts->k; i++) {
        double pred = f->y0 + f->a * pow(pts->v[i].n / 1e5, f->p), r = pred / pts->v[i].y;
        f->error_factor = fmax(f->error_factor, r > 1 ? r : 1 / r);
    }
    return true;
}

static JsonValue *model_json(const char *source, double y0, double a, double p, const Fit *fit) {
    JsonValue *o = json_object();
    json_set_string(o, "form", "y0 + a (N / 1e5)^p, N the unknowns");
    json_set_string(o, "source", source);
    json_set_number(o, "y0", round(y0 * 1000) / 1000);
    json_set_number(o, "a", round(a * 1000) / 1000);
    json_set_number(o, "p", round(p * 1000) / 1000);
    if (fit) {
        json_set_int(o, "points", fit->used);
        json_set_number(o, "unknowns_min", fit->nmin);
        json_set_number(o, "unknowns_max", fit->nmax);
        json_set_bool(o, "exponent_fitted", fit->slope_fitted);
        json_set_number(o, "largest_error_factor_on_its_points", round(fit->error_factor * 1000) / 1000);
    }
    return o;
}

JsonValue *queue_estimate(const char *state_dir, const QueueFem *fin, const char *const *roots, int nroots, char *err, size_t errlen) {
    QueueFem f = *fin;
    if (f.unknowns <= 0) {
        JsonValue *tmp = queue_fem_json(&f);
        bool ok = queue_fem_from_json(tmp, &f, err, errlen);
        json_free(tmp);
        if (!ok) return NULL;
    }
    const char *solver = resolve_solver(&f);
    const DefaultModel *dm = default_model(f.analysis, f.element, solver);
    double x = f.unknowns / 1e5, steps = f.steps > 1 ? f.steps : 1;
    Points mem = {0}, wall = {0}, solve = {0};
    if (state_dir && state_dir[0]) history_points(state_dir, f.analysis, f.element, solver, &mem, &wall);
    JsonValue *o = json_object();
    json_set(o, "features", queue_fem_json(&f));
    char basis[600];
    Fit fm, ft;
    double memory, per_step;
    const char *msrc, *tsrc;
    if (fit_points(&mem, dm->m0, dm->ma, dm->mp, &fm)) {
        memory = fm.y0 + fm.a * pow(x, fm.p);
        json_set(o, "memory_model", model_json(fm.used ? "the queue's history" : "the queue's history for the floor, the default model for the law", fm.y0, fm.a, fm.p, &fm));
        msrc = "history";
    } else {
        memory = dm->m0 + dm->ma * pow(x, dm->mp);
        json_set(o, "memory_model", model_json("default model", dm->m0, dm->ma, dm->mp, NULL));
        msrc = "default";
    }
    if (fit_points(&wall, dm->t0, dm->ta, dm->tp, &ft)) {
        per_step = ft.y0 + ft.a * pow(x, ft.p);
        json_set(o, "time_model", model_json(ft.used ? "the queue's history" : "the queue's history for the floor, the default model for the law", ft.y0, ft.a, ft.p, &ft));
        tsrc = "history";
    } else {
        run_record_points(roots, nroots, f.analysis, f.element, solver, &solve);
        Fit fs;
        if (fit_points(&solve, 0.05, dm->ta / 1.25, dm->tp, &fs)) { /* solve seconds: the floor is the solver's, near nothing */
            per_step = dm->t0 + 1.25 * (fs.y0 + fs.a * pow(x, fs.p));
            JsonValue *tm = model_json("run records' solve times, times 1.25, plus the default overhead y0", dm->t0, 1.25 * fs.a, fs.p, &fs);
            json_push(json_set_array(tm, "assumptions"), json_string("assembly, stress recovery and writing add a quarter to the solver's seconds"));
            json_set(o, "time_model", tm);
            tsrc = "run records";
        } else {
            per_step = dm->t0 + dm->ta * pow(x, dm->tp);
            json_set(o, "time_model", model_json("default model", dm->t0, dm->ta, dm->tp, NULL));
            tsrc = "default";
        }
    }
    double idle_s = steps > 1 ? per_step * steps : per_step, la[1] = {0};
    int ncpu = queue_machine_cores();
    double threads = f.cores > 0 ? f.cores : 4, load = getloadavg(la, 1) == 1 ? la[0] : 0, slowdown = fmax(1, (load + threads) / ncpu);
    double wall_s = idle_s * slowdown;
    json_set_number(o, "memory_mb", round(memory));
    json_set_number(o, "wall_s", round(wall_s * 10) / 10);
    json_set_number(o, "wall_idle_s", round(idle_s * 10) / 10);
    JsonValue *mo = json_set_object(o, "machine");
    json_set_number(mo, "load_average_1min", round(load * 100) / 100);
    json_set_int(mo, "logical_cores", ncpu);
    json_set_number(mo, "job_threads", threads);
    json_set_number(mo, "slowdown", round(slowdown * 1000) / 1000);
    json_set_string(mo, "rule", "slowdown = max(1, (load average + the job's threads) / logical cores); history times are divided by max(1, their mean load / cores)");
    snprintf(basis, sizeof basis, "%s %s %s, %.0f unknowns: memory from %s, time from %s%s%s", f.analysis, f.element, solver, f.unknowns,
             !strcmp(msrc, "history") ? "the queue's history" : "the default model", !strcmp(tsrc, "history") ? "the queue's history" : (!strcmp(tsrc, "run records") ? "run records" : "the default model"),
             (!strcmp(msrc, "default") || !strcmp(tsrc, "default")) ? " (default model: " : "", (!strcmp(msrc, "default") || !strcmp(tsrc, "default")) ? dm->note : "");
    if (!strcmp(msrc, "default") || !strcmp(tsrc, "default")) strncat(basis, ")", sizeof basis - strlen(basis) - 1);
    json_set_string(o, "basis", basis);
    if ((!strcmp(msrc, "history") && (f.unknowns > 2 * fm.nmax || f.unknowns < fm.nmin / 2)) || (!strcmp(tsrc, "history") && (f.unknowns > 2 * ft.nmax || f.unknowns < ft.nmin / 2)))
        json_set_string(o, "warning", "the unknowns lie more than a factor 2 outside the history's range: an extrapolation");
    free(mem.v), free(wall.v), free(solve.v);
    return o;
}
