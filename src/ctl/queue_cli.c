/* queue_cli.c - openphysics-ctl queue: the command line of openphysics-queue (queue.h, docs/queue.md). Every command is one
 * request on the queue's socket, the same JSON-RPC a script or an MCP tool sends; only estimate also works without a
 * daemon, from the state directory's history. */
#define _XOPEN_SOURCE 700
#define _DARWIN_C_SOURCE
#include "queue_internal.h"

#include "../core/paths.h"
#include "../net/ctlclient.h"
#include "../net/netutil.h"

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

extern char **environ;

static void usage(FILE *f) {
    fprintf(f,
            "usage: openphysics-ctl queue [--queue-socket PATH] [--state-dir DIR] COMMAND\n"
            "  submit [--name N] [--priority interactive|session|overnight] [--cores N] [--memory-mb M] [--estimate-s S]\n"
            "         [--timeout-s S] [--grace-s S] [--cwd DIR] [--log FILE] [--env NAME=VALUE]... [--clean-env] [--fem JSON]\n"
            "         [--idempotency-key K] [--client LABEL] [--json] [--wait] -- COMMAND [ARG...]\n"
            "         prints the job's id; with --wait, waits and exits as wait does\n"
            "  status [--json] [--all] [ID]       the jobs of every client, the budget and its use\n"
            "  cancel ID [--grace-s S] [--wait]  SIGTERM to every process of the job, SIGKILL after the grace period\n"
            "  wait ID [--timeout-s S] [--json]   waits for the end and exits with the job's status: its exit code, 128+N after\n"
            "                                     signal N, 124 when it timed out, 125 when it has none (lost, cancelled before it\n"
            "                                     ran); 3 when --timeout-s passes first\n"
            "  budget [--cores N] [--memory-mb M] [--window HH:MM-HH:MM|none] [--json]\n"
            "  estimate (--unknowns N | --elements N) [--element hex8|tet10|tet4] [--analysis KIND] [--solver auto|direct|iterative]\n"
            "           [--steps K] [--cores N] [--json]   peak memory and wall time of an analysis on this machine as loaded now\n"
            "The socket: --queue-socket, else $OPENPHYSICS_QUEUE_SOCKET, else <state>/queue.sock, the state directory being --state-dir,\n"
            "else $OPENPHYSICS_QUEUE_STATE, else ~/.openphysicsai/queue. submit sends this shell's whole environment and working\n"
            "directory unless told otherwise (--clean-env: only the --env variables, over the daemon's own environment).\n"
            "exit codes: 0 success, 1 the queue refused the request, 2 usage or no daemon, 3 still running after wait's timeout.\n");
}

static void print_json(const JsonValue *v) {
    char *t = json_dump(v, JSON_PRETTY, NULL, NULL);
    if (t) printf("%s\n", t);
    free(t);
}

/* one request; the result (caller frees), or NULL with *code 1 (refused, the error printed) or 2 (no daemon) */
static JsonValue *call(const char *sock, const char *method, JsonValue *params, double timeout_s, int *code, bool quiet_transport) {
    char err[700];
    CtlClient *c = ctl_connect_unix(sock, err, sizeof err);
    if (!c) {
        if (!quiet_transport) fprintf(stderr, "openphysics-ctl: no openphysics-queue answers at %s (%s); start one with openphysics-queue (docs/queue.md)\n", sock, err);
        json_free(params);
        *code = 2;
        return NULL;
    }
    JsonValue *r = ctl_request(c, method, params, (int)(timeout_s * 1000), err, sizeof err);
    json_free(params);
    ctl_close(c);
    if (!r) {
        if (!quiet_transport) fprintf(stderr, "openphysics-ctl: %s\n", err);
        *code = 2;
        return NULL;
    }
    const JsonValue *e = json_get(r, "error");
    if (e) {
        const JsonValue *data = json_get(e, "data");
        fprintf(stderr, "openphysics-ctl: %s: %s (%s)%s%s\n", method, json_get_str(e, "message", "refused"), json_get_str(data, "error_code", "?"),
                json_get_str(data, "hint", NULL) ? "; " : "", json_get_str(data, "hint", ""));
        json_free(r);
        *code = 1;
        return NULL;
    }
    JsonValue *res = json_take(r, "result");
    json_free(r);
    *code = 0;
    return res;
}

static void fmt_dur(double s, char *out, size_t cap) {
    if (!(s >= 0) || !isfinite(s)) snprintf(out, cap, "-");
    else if (s < 100) snprintf(out, cap, "%.1fs", s);
    else if (s < 6000) snprintf(out, cap, "%.0fm", s / 60);
    else snprintf(out, cap, "%.1fh", s / 3600);
}

/* the status a waiting shell gets from a finished job */
static int job_status_code(const JsonValue *job) {
    const char *st = json_get_str(job, "state", "");
    if (!strcmp(st, "succeeded")) return 0;
    if (!strcmp(st, "timed_out")) return 124;
    if (!strcmp(st, "failed") || !strcmp(st, "cancelled")) {
        long long sig = json_get_int(job, "signal", 0);
        if (sig > 0) return 128 + (int)sig;
        const JsonValue *ec = json_get(job, "exit_code");
        if (json_is_integer(ec)) return (int)ec->u.number;
    }
    return 125;
}

static void job_line(const JsonValue *j) {
    char est[16], el[16];
    fmt_dur(json_get_num(j, "estimate_s", NAN), est, sizeof est);
    const char *st = json_get_str(j, "state", "");
    double t = !strcmp(st, "queued") ? json_get_num(j, "waited_s", NAN) : (json_get(j, "wall_s") ? json_get_num(j, "wall_s", NAN) : json_get_num(j, "elapsed_s", NAN));
    fmt_dur(t, el, sizeof el);
    printf("%5lld  %-10s %-12s %5lld %8.0f %9s %9s  %-24.24s %s", json_get_int(j, "id", 0), st, json_get_str(j, "priority", ""), json_get_int(j, "cores", 0),
           json_get_num(j, "memory_mb", 0), est, el, json_get_str(j, "name", ""), json_get_str(j, "client", ""));
    if (json_get(j, "waiting")) printf("  [%s]", json_get_str(j, "waiting", ""));
    if (!strcmp(st, "succeeded") || !strcmp(st, "failed") || !strcmp(st, "cancelled") || !strcmp(st, "timed_out"))
        printf("  [status %d, peak %.0f MB]", job_status_code(j), json_get_num(j, "peak_memory_mb", 0));
    if (!strcmp(st, "lost")) printf("  [%s]", json_get_str(j, "note", ""));
    printf("\n");
}

static void budget_line(const JsonValue *r) {
    const JsonValue *b = json_get(r, "budget"), *u = json_get(r, "usage");
    printf("budget %lld cores and %.0f MB (machine: %lld cores, %.0f MB); in use %lld cores and %.0f MB by %lld jobs, %lld waiting; overnight window %s (%s)\n",
           json_get_int(b, "cores", 0), json_get_num(b, "memory_mb", 0), json_get_int(b, "machine_cores", 0), json_get_num(b, "machine_memory_mb", 0), json_get_int(u, "cores", 0),
           json_get_num(u, "memory_mb", 0), json_get_int(u, "running", 0), json_get_int(u, "queued", 0), json_get_str(b, "overnight_window", ""),
           json_get_bool(b, "window_open", false) ? "open" : "closed");
}

static bool parse_ll(const char *s, long long *out) {
    char *end;
    errno = 0;
    long long v = strtoll(s, &end, 10);
    if (errno || end == s || *end) return false;
    *out = v;
    return true;
}

static bool parse_num(const char *s, double *out) {
    char *end;
    double v = strtod(s, &end);
    if (end == s || *end || !isfinite(v)) return false;
    *out = v;
    return true;
}

/* waits in slices of at most five minutes; a daemon that restarts meanwhile is waited for (up to two minutes) */
static int wait_for(const char *sock, long long id, double timeout_s, bool as_json) {
    double deadline = timeout_s > 0 ? queue_monotonic() + timeout_s : INFINITY, gone_since = -1;
    for (;;) {
        double left = deadline - queue_monotonic(), slice = fmin(fmax(left, 0), 300);
        JsonValue *p = json_object();
        json_set_int(p, "id", id);
        json_set_number(p, "timeout_s", round(slice * 1000) / 1000);
        int code;
        JsonValue *r = call(sock, "queue.wait", p, slice + 30, &code, true);
        if (!r && code == 2) {
            if (gone_since < 0) gone_since = queue_monotonic();
            if (queue_monotonic() - gone_since > 120) {
                fprintf(stderr, "openphysics-ctl: no openphysics-queue has answered at %s for two minutes\n", sock);
                return 2;
            }
            usleep(500000);
            continue;
        }
        if (!r) return code;
        gone_since = -1;
        const JsonValue *job = json_get(r, "job");
        if (json_get_bool(r, "done", false)) {
            int status = job_status_code(job);
            if (as_json) print_json(job);
            else
                fprintf(stderr, "openphysics-ctl: job %lld %s (status %d) after %.1f s, peak memory %.0f MB%s%s\n", id, json_get_str(job, "state", ""), status, json_get_num(job, "wall_s", 0),
                        json_get_num(job, "peak_memory_mb", 0), json_get(job, "note") ? ": " : "", json_get_str(job, "note", ""));
            json_free(r);
            return status;
        }
        if (queue_monotonic() >= deadline) {
            if (as_json) print_json(job);
            else fprintf(stderr, "openphysics-ctl: job %lld is still %s\n", id, json_get_str(job, "state", ""));
            json_free(r);
            return 3;
        }
        json_free(r);
    }
}

static int submit(const char *sock, int argc, char **argv, int i) {
    JsonValue *p = json_object(), *add = json_object(), *fem = NULL;
    bool clean = false, as_json = false, wait = false;
    const char *cwd = NULL, *log = NULL, *client = NULL;
    for (; i < argc && strcmp(argv[i], "--") != 0; i++) {
        const char *o = argv[i], *v = i + 1 < argc ? argv[i + 1] : NULL;
        double x;
        long long n;
        if (!strcmp(o, "--clean-env")) clean = true;
        else if (!strcmp(o, "--json")) as_json = true;
        else if (!strcmp(o, "--wait")) wait = true;
        else if (!v) goto bad;
        else if (!strcmp(o, "--name")) json_set_string(p, "name", v), i++;
        else if (!strcmp(o, "--priority")) json_set_string(p, "priority", v), i++;
        else if (!strcmp(o, "--idempotency-key")) json_set_string(p, "idempotency_key", v), i++;
        else if (!strcmp(o, "--client")) client = v, i++;
        else if (!strcmp(o, "--cwd")) cwd = v, i++;
        else if (!strcmp(o, "--log")) log = v, i++;
        else if (!strcmp(o, "--cores") && parse_ll(v, &n)) json_set_int(p, "cores", n), i++;
        else if ((!strcmp(o, "--memory-mb") || !strcmp(o, "--estimate-s") || !strcmp(o, "--timeout-s") || !strcmp(o, "--grace-s")) && parse_num(v, &x)) {
            char key[32];
            snprintf(key, sizeof key, "%s", o + 2);
            for (char *c = key; *c; c++)
                if (*c == '-') *c = '_';
            json_set_number(p, key, x), i++;
        } else if (!strcmp(o, "--env") && strchr(v, '=') && v[0] != '=') {
            const char *eq = strchr(v, '=');
            char name[256];
            snprintf(name, sizeof name, "%.*s", (int)(eq - v), v);
            json_set_string(add, name, eq + 1), i++;
        } else if (!strcmp(o, "--fem")) {
            JsonError je;
            json_free(fem);
            fem = json_parse(v, strlen(v), NULL, &je);
            if (!fem) {
                fprintf(stderr, "openphysics-ctl: --fem is not JSON: %s\n", je.message);
                goto fail;
            }
            i++;
        } else goto bad;
    }
    if (i >= argc || i + 1 >= argc) {
        fprintf(stderr, "openphysics-ctl: queue submit: the command follows --, e.g. queue submit --cores 2 -- python3 run.py\n");
        goto fail;
    }
    i++;
    JsonValue *av = json_set_array(p, "argv");
    for (; i < argc; i++) json_push(av, json_string(argv[i]));
    char path[NV_PATH_MAX];
    if (cwd) {
        if (!path_expand(cwd, path, sizeof path)) {
            fprintf(stderr, "openphysics-ctl: queue submit: --cwd %s cannot be made absolute\n", cwd);
            goto fail;
        }
        json_set_string(p, "cwd", path);
    } else if (getcwd(path, sizeof path)) json_set_string(p, "cwd", path);
    if (log) {
        if (!path_expand(log, path, sizeof path)) {
            fprintf(stderr, "openphysics-ctl: queue submit: --log %s cannot be made absolute\n", log);
            goto fail;
        }
        json_set_string(p, "log", path);
    }
    JsonValue *env = add;
    add = NULL;
    if (!clean) { /* this shell's environment, then the --env variables */
        JsonValue *all = json_object();
        for (char **e = environ; e && *e; e++) {
            const char *eq = strchr(*e, '=');
            if (!eq || eq == *e) continue;
            char name[512];
            snprintf(name, sizeof name, "%.*s", (int)(eq - *e), *e);
            if (strcmp(name, "OPENPHYSICS_QUEUE_JOB") && strcmp(name, "NAVIER_QUEUE_JOB")) json_set_string(all, name, eq + 1); /* the job gets its own marker */
        }
        for (size_t k = 0; k < json_len(env); k++) json_set(all, json_key_at(env, k), json_clone(json_value_at(env, k)));
        json_free(env);
        env = all;
        json_set_string(p, "env_mode", "replace");
    }
    if (json_len(env)) json_set(p, "env", env);
    else json_free(env);
    if (fem) json_set(p, "fem", fem), fem = NULL;
    char label[160];
    const char *envlabel = op_getenv("QUEUE_CLIENT");
    if (client) snprintf(label, sizeof label, "%s", client);
    else if (envlabel && *envlabel) snprintf(label, sizeof label, "%s", envlabel);
    else snprintf(label, sizeof label, "openphysics-ctl pid %ld (parent %ld)", (long)getpid(), (long)getppid());
    json_set_string(p, "client", label);
    int code;
    JsonValue *r = call(sock, "queue.submit", p, 60, &code, false);
    if (!r) return code;
    const JsonValue *job = json_get(r, "job");
    long long id = json_get_int(job, "id", 0);
    if (as_json && !wait) print_json(r);
    else if (!wait) printf("%lld\n", id);
    else fprintf(stderr, "openphysics-ctl: job %lld %s\n", id, json_get_str(job, "state", ""));
    json_free(r);
    return wait ? wait_for(sock, id, 0, as_json) : 0;
bad:
    fprintf(stderr, "openphysics-ctl: queue submit: bad or incomplete option %s\n", argv[i]);
fail:
    json_free(p), json_free(add), json_free(fem);
    return 2;
}

static int status(const char *sock, int argc, char **argv, int i) {
    bool as_json = false, all = false;
    long long id = 0;
    for (; i < argc; i++) {
        if (!strcmp(argv[i], "--json")) as_json = true;
        else if (!strcmp(argv[i], "--all")) all = true;
        else if (!parse_ll(argv[i], &id) || id <= 0) {
            usage(stderr);
            return 2;
        }
    }
    JsonValue *p = json_object();
    if (id > 0) json_set_int(p, "id", id);
    if (all) json_set_bool(p, "all", true);
    int code;
    JsonValue *r = call(sock, "queue.status", p, 30, &code, false);
    if (!r) return code;
    if (as_json) print_json(r);
    else {
        budget_line(r);
        printf("%5s  %-10s %-12s %5s %8s %9s %9s  %-24s %s\n", "ID", "STATE", "CLASS", "CORES", "MEM MB", "ESTIMATE", "TIME", "NAME", "CLIENT");
        if (json_get(r, "job")) job_line(json_get(r, "job"));
        const JsonValue *jobs = json_get(r, "jobs");
        for (size_t k = 0; k < json_len(jobs); k++) job_line(json_at(jobs, k));
        if (json_get_int(r, "finished_not_listed", 0) > 0) printf("(%lld older finished jobs not listed: --all)\n", json_get_int(r, "finished_not_listed", 0));
    }
    json_free(r);
    return 0;
}

static int estimate(const char *sock, const char *state, int argc, char **argv, int i) {
    JsonValue *p = json_object();
    bool as_json = false;
    for (; i < argc; i++) {
        const char *o = argv[i], *v = i + 1 < argc ? argv[i + 1] : NULL;
        double x;
        if (!strcmp(o, "--json")) as_json = true;
        else if (v && (!strcmp(o, "--unknowns") || !strcmp(o, "--elements") || !strcmp(o, "--steps") || !strcmp(o, "--cores")) && parse_num(v, &x)) json_set_number(p, o + 2, x), i++;
        else if (v && (!strcmp(o, "--element") || !strcmp(o, "--analysis") || !strcmp(o, "--solver"))) json_set_string(p, o + 2, v), i++;
        else {
            json_free(p);
            usage(stderr);
            return 2;
        }
    }
    int code;
    JsonValue *r = call(sock, "queue.estimate", json_clone(p), 30, &code, true);
    if (!r && code == 1) {
        json_free(p);
        return 1;
    }
    if (!r) { /* no daemon: the same model from the state directory */
        QueueFem f;
        char err[300];
        if (!queue_fem_from_json(p, &f, err, sizeof err)) {
            fprintf(stderr, "openphysics-ctl: queue estimate: %s\n", err);
            json_free(p);
            return 1;
        }
        QueueConfig c;
        queue_config_default(&c);
        const char *roots[4];
        for (int k = 0; k < c.nhistory_roots; k++) roots[k] = c.history_roots[k];
        r = queue_estimate(state, &f, roots, c.nhistory_roots, err, sizeof err);
        if (!r) {
            fprintf(stderr, "openphysics-ctl: queue estimate: %s\n", err);
            json_free(p);
            return 1;
        }
        json_set_string(r, "computed_by", "openphysics-ctl (no daemon answered; the state directory's history was read directly)");
    }
    json_free(p);
    if (as_json) print_json(r);
    else printf("peak memory %.0f MB, wall time %.1f s (%.1f s on an idle machine; load average %.1f now) (%s)%s%s\n", json_get_num(r, "memory_mb", 0),
                json_get_num(r, "wall_s", 0), json_get_num(r, "wall_idle_s", 0), json_get_num(json_get(r, "machine"), "load_average_1min", 0), json_get_str(r, "basis", ""),
                json_get(r, "warning") ? "\nwarning: " : "", json_get_str(r, "warning", ""));
    json_free(r);
    return 0;
}

int queue_cli_main(int argc, char **argv, int i) {
    const char *sock_opt = NULL, *state_opt = NULL;
    for (; i < argc && argv[i][0] == '-'; i++) {
        if (!strcmp(argv[i], "--queue-socket") && i + 1 < argc) sock_opt = argv[++i];
        else if (!strcmp(argv[i], "--state-dir") && i + 1 < argc) state_opt = argv[++i];
        else if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) {
            usage(stdout);
            return 0;
        } else {
            usage(stderr);
            return 2;
        }
    }
    if (i >= argc) {
        usage(stderr);
        return 2;
    }
    char state[NV_PATH_MAX], sock[NV_PATH_MAX];
    if (!queue_state_dir(state_opt, state, sizeof state) || !queue_socket_path(sock_opt, state, sock, sizeof sock)) {
        fprintf(stderr, "openphysics-ctl: cannot work out the queue's state directory (HOME unset?)\n");
        return 2;
    }
    const char *cmd = argv[i++];
    if (!strcmp(cmd, "submit")) return submit(sock, argc, argv, i);
    if (!strcmp(cmd, "status")) return status(sock, argc, argv, i);
    if (!strcmp(cmd, "estimate")) return estimate(sock, state, argc, argv, i);
    if (!strcmp(cmd, "wait") || !strcmp(cmd, "cancel")) {
        long long id = 0;
        double t = 0, grace = -1;
        bool as_json = false, wait = !strcmp(cmd, "wait");
        if (i >= argc || !parse_ll(argv[i++], &id) || id <= 0) {
            usage(stderr);
            return 2;
        }
        for (; i < argc; i++) {
            if (!strcmp(argv[i], "--json")) as_json = true;
            else if (!strcmp(argv[i], "--wait") && !strcmp(cmd, "cancel")) wait = true;
            else if (!strcmp(argv[i], "--timeout-s") && i + 1 < argc && parse_num(argv[i + 1], &t) && t >= 0) i++;
            else if (!strcmp(argv[i], "--grace-s") && i + 1 < argc && parse_num(argv[i + 1], &grace) && grace >= 0) i++;
            else {
                usage(stderr);
                return 2;
            }
        }
        if (!strcmp(cmd, "cancel")) {
            JsonValue *p = json_object();
            json_set_int(p, "id", id);
            if (grace >= 0) json_set_number(p, "grace_s", grace);
            int code;
            JsonValue *r = call(sock, "queue.cancel", p, 30, &code, false);
            if (!r) return code;
            if (as_json && !wait) print_json(r);
            else if (!wait) fprintf(stderr, "openphysics-ctl: job %lld %s%s\n", id, json_get_str(json_get(r, "job"), "state", ""),
                                    json_get_bool(json_get(r, "job"), "cancel_requested", false) ? ", ending" : "");
            json_free(r);
            if (!wait) return 0;
        }
        return wait_for(sock, id, t, as_json);
    }
    if (!strcmp(cmd, "budget")) {
        JsonValue *p = json_object();
        bool as_json = false;
        for (; i < argc; i++) {
            long long n;
            double x;
            if (!strcmp(argv[i], "--json")) as_json = true;
            else if (!strcmp(argv[i], "--cores") && i + 1 < argc && parse_ll(argv[i + 1], &n)) json_set_int(p, "cores", n), i++;
            else if (!strcmp(argv[i], "--memory-mb") && i + 1 < argc && parse_num(argv[i + 1], &x)) json_set_number(p, "memory_mb", x), i++;
            else if (!strcmp(argv[i], "--window") && i + 1 < argc) json_set_string(p, "overnight_window", argv[++i]);
            else {
                json_free(p);
                usage(stderr);
                return 2;
            }
        }
        int code;
        JsonValue *r = call(sock, "queue.budget", p, 30, &code, false);
        if (!r) return code;
        if (as_json) print_json(r);
        else {
            budget_line(r);
            if (json_get(r, "note")) printf("note: %s\n", json_get_str(r, "note", ""));
        }
        json_free(r);
        return 0;
    }
    fprintf(stderr, "openphysics-ctl: unknown queue command %s\n", cmd);
    usage(stderr);
    return 2;
}
