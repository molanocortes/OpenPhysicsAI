/* labrun.c - run a physics-lab scenario from its JSON description and write the result (src/lab/labio.h).
 *
 *   build/labrun SCENARIO.json OUT.lab [--quiet] [--frames N]
 *
 * The scenario's "domain" key picks the solver. Progress goes to stderr; the last line on stdout is a JSON record of
 * the run (scenario hash, frames, steps, wall time, the solver's own diagnostics), which run records and flags keep.
 * --frames N is the start check (tools/examples_check.py): the run stops once N frames are written (frame 0 is the
 * initial state, so 2 includes the first output interval of the solver), exit 0, "stopped_at_frame_limit":true. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../src/core/json.h"
#include "../src/core/sha256.h"
#include "../src/lab/labio.h"
#include "../src/lab/lab_domains.h"

static double wall(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: labrun SCENARIO.json OUT.lab [--quiet] [--frames N]\n");
        return 2;
    }
    bool quiet = false;
    int frame_limit = 0;
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "--quiet")) quiet = true;
        else if (!strcmp(argv[i], "--frames") && i + 1 < argc && atoi(argv[i + 1]) > 0) frame_limit = atoi(argv[++i]);
        else {
            fprintf(stderr, "labrun: unknown or incomplete option %s\nusage: labrun SCENARIO.json OUT.lab [--quiet] [--frames N]\n", argv[i]);
            return 2;
        }
    }
    lab_set_frame_limit(frame_limit);
    JsonError je;
    JsonValue *root = json_read_file(argv[1], 16u << 20, &je);
    if (!root) {
        fprintf(stderr, "labrun: %s: line %d: %s\n", argv[1], je.line, je.message);
        return 1;
    }
    /* the scenario's identity: SHA-256 of its canonical form */
    size_t len;
    char *canon = json_dump(root, JSON_SORTED, &len, NULL);
    char hex[65] = {0};
    sha256_hex_of(canon, len, hex);
    free(canon);
    const char *domain = json_get_str(root, "domain", "");
    LabRunInfo info = {0};
    char err[512] = {0};
    double t0 = wall();
    bool ok = lab_run_domain(domain, root, argv[2], quiet, &info, err, sizeof err);
    double secs = wall() - t0;
    bool stopped = !ok && lab_frame_limit_hit(); /* the solver took the refusal of the next frame as a stop, as asked */
    if (stopped) ok = true, info.frames = frame_limit, info.diagnostics[0] = 0;
    if (!ok) {
        fprintf(stderr, "labrun: %s\n", err);
        json_free(root);
        return 1;
    }
    printf("{\"scenario\":\"%s\",\"scenario_sha256\":\"%s\",\"domain\":\"%s\",\"result\":\"%s\",\"frames\":%d,\"steps\":%ld,\"wall_s\":%.2f,"
           "%s\"diagnostics\":%s}\n",
           argv[1], hex, domain, argv[2], info.frames, info.steps, secs, stopped ? "\"stopped_at_frame_limit\":true," : "",
           info.diagnostics[0] ? info.diagnostics : "{}");
    json_free(root);
    return 0;
}
