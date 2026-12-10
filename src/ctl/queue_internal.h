/* queue_internal.h - what the files of openphysics-queue share and nothing else uses (the interface is queue.h)
 *
 * A job attempt's directory, <state>/jobs/<id>-<attempt>/, holds:
 *   spec.json     what to run (written by the daemon before it starts the supervisor)
 *   claim         "supervisor PID START" or "daemon PID": created once with link(2); whoever creates it owns the attempt
 *   started.json  the job's process id, group and start time (written by the supervisor after the fork)
 *   cancel        a cancel request with its grace period (written by the daemon; the supervisor polls for it)
 *   result.json   exit status, wall time, user and system time, peak memory, processes ended (the supervisor's last act)
 *   supervisor.log the supervisor's own messages (the job's output goes to the job's log) */
#pragma once

#include "queue.h"

#include <stdarg.h>

#define QUEUE_SPEC "spec.json"
#define QUEUE_CLAIM "claim"
#define QUEUE_STARTED "started.json"
#define QUEUE_CANCEL "cancel"
#define QUEUE_RESULT "result.json"
#define QUEUE_SUPERVISOR_LOG "supervisor.log"

typedef enum { QUEUE_CLAIM_WON = 0, QUEUE_CLAIM_TAKEN, QUEUE_CLAIM_ERROR } QueueClaim;

/* creates <dir>/claim holding text (written and synced under a temporary name first, then link(2), which fails when
 * the claim exists, so exactly one caller ever wins) */
QueueClaim queue_claim(const char *dir, const char *text, char *err, size_t errlen);
/* reads the claim: who is "supervisor" or "daemon"; false when there is none or it cannot be read */
bool queue_read_claim(const char *dir, char *who, size_t cap, pid_t *pid, uint64_t *start);
/* a small JSON file, NULL when missing or unreadable */
JsonValue *queue_read_json(const char *path);
bool queue_dir_file(char *out, size_t cap, const char *dir, const char *name);
/* "2026-10-08 10:00:00 openphysics-queue: ..." on stderr */
void queue_logf(const char *fmt, ...) __attribute__((format(printf, 1, 2)));
double queue_monotonic(void);
