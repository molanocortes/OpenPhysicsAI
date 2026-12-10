/* openphysics_queue.c - openphysics-queue, the machine-wide job queue: one daemon per user that runs submitted commands within a
 * budget of cores and memory, by priority class (src/ctl/queue.h, docs/queue.md). It always runs in the foreground; a
 * LaunchAgent (tools/queue/) or nohup keeps it alive. */
#include "../core/paths.h"
#include "../ctl/queue.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void usage(FILE *f) {
    fprintf(f,
            "usage: openphysics-queue [--state-dir DIR] [--socket PATH] [--cores N] [--memory-mb M] [--window HH:MM-HH:MM|none]\n"
            "                    [--grace-s S] [--default-estimate-s S] [--history-root DIR]... [--keep-finished N]\n"
            "       openphysics-queue --supervise JOB_DIR      (internal: the supervisor of one job, started by the daemon)\n"
            "       openphysics-queue --version\n"
            "The state directory (journal, jobs, logs, history; default $OPENPHYSICS_QUEUE_STATE or ~/.openphysicsai/queue) belongs to\n"
            "one daemon at a time. The socket defaults to $OPENPHYSICS_QUEUE_SOCKET or <state>/queue.sock. A budget given here replaces\n"
            "the journal's (default: 6 cores or fewer, 60 %% of physical memory, overnight window 22:00-07:00). Clients:\n"
            "openphysics-ctl queue submit|status|cancel|wait|budget|estimate, or JSON-RPC lines on the socket (docs/queue.md).\n");
}

static bool number(const char *s, double lo, double hi, double *out) {
    char *end;
    double v = strtod(s, &end);
    if (end == s || *end || !isfinite(v) || v < lo || v > hi) return false;
    *out = v;
    return true;
}

int main(int argc, char **argv) {
    if (argc == 3 && !strcmp(argv[1], "--supervise")) return queue_supervise_main(argv[2]);
    QueueConfig c;
    queue_config_default(&c);
    const char *state = NULL, *sock = NULL;
    bool roots_given = false;
    for (int i = 1; i < argc; i++) {
        const char *o = argv[i], *v = i + 1 < argc ? argv[i + 1] : NULL;
        double x;
        if (!strcmp(o, "--help") || !strcmp(o, "-h")) {
            usage(stdout);
            return 0;
        } else if (!strcmp(o, "--version")) {
            printf("openphysics-queue %s, protocol %s/%d\n", QUEUE_VERSION, QUEUE_PROTOCOL_NAME, QUEUE_PROTOCOL_VERSION);
            return 0;
        } else if (!v) {
            fprintf(stderr, "openphysics-queue: %s needs a value\n", o);
            return 2;
        } else if (!strcmp(o, "--state-dir")) state = v, i++;
        else if (!strcmp(o, "--socket")) sock = v, i++;
        else if (!strcmp(o, "--cores") && number(v, 1, 1024, &x) && x == floor(x)) c.budget.cores = (int)x, c.set_cores = true, i++;
        else if (!strcmp(o, "--memory-mb") && number(v, 1, 1e8, &x)) c.budget.memory_mb = x, c.set_memory = true, i++;
        else if (!strcmp(o, "--window") && queue_window_parse(v, &c.budget.window_from, &c.budget.window_to)) c.set_window = true, i++;
        else if (!strcmp(o, "--grace-s") && number(v, 0, 3600, &x)) c.grace_s = x, i++;
        else if (!strcmp(o, "--default-estimate-s") && number(v, 1, 1e7, &x)) c.default_estimate_s = x, i++;
        else if (!strcmp(o, "--keep-finished") && number(v, 1, 100000, &x)) c.keep_finished = (int)x, i++;
        else if (!strcmp(o, "--history-root")) {
            if (!roots_given) c.nhistory_roots = 0, roots_given = true;
            if (c.nhistory_roots == 4) {
                fprintf(stderr, "openphysics-queue: at most four --history-root\n");
                return 2;
            }
            if (!path_expand(v, c.history_roots[c.nhistory_roots], sizeof c.history_roots[0])) return 2;
            c.nhistory_roots++, i++;
        } else {
            fprintf(stderr, "openphysics-queue: unknown or invalid option %s %s\n", o, v);
            usage(stderr);
            return 2;
        }
    }
    if (!queue_state_dir(state, c.state_dir, sizeof c.state_dir) || !queue_socket_path(sock, c.state_dir, c.socket_path, sizeof c.socket_path)) {
        fprintf(stderr, "openphysics-queue: cannot work out the state directory (HOME unset?)\n");
        return 2;
    }
    if (!queue_self_exe(c.self_exe, sizeof c.self_exe)) {
        fprintf(stderr, "openphysics-queue: cannot find this executable's own path (needed to start the supervisors)\n");
        return 2;
    }
    return queue_daemon_main(&c);
}
