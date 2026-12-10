/* queue.h - openphysics-queue, the machine-wide job queue (docs/queue.md)
 *
 * One daemon per user (src/bin/openphysics_queue.c) owns a state directory (default ~/.openphysicsai/queue, or
 * $OPENPHYSICS_QUEUE_STATE) holding its journal, one directory per job attempt, the history of finished analyses and a
 * Unix socket (default <state>/queue.sock, or $OPENPHYSICS_QUEUE_SOCKET). It speaks the framing of the control protocol
 * (docs/control-protocol.md): one JSON-RPC 2.0 object per line. Every submitted command runs under a supervisor
 * process of its own (openphysics-queue --supervise DIR) in a process group of its own, within a budget of cores and
 * memory, by priority class (interactive, session, overnight) and in submission order within a class. A later job is
 * started early (backfilled) only when it cannot delay the planned start of the first waiting job of any class.
 *
 * Guarantees, each checked by tools/queuetest.c (the scheduler) or tools/queuetest.py (the real binaries):
 * - the cores and the memory declared by the running jobs never exceed the budget;
 * - an acknowledged submission is on disk: the journal is replaced atomically (temporary file, fsync, rename, fsync of
 *   the directory) before the reply is sent;
 * - no job runs twice: a job is journalled as starting before its supervisor exists, and the supervisor and a
 *   restarted daemon race for one claim file created with link(2), which only one of them can win;
 * - a restarted daemon re-adopts every job whose supervisor is still alive (process id and start time, not the id
 *   alone) and marks the others lost; a job whose start was interrupted before any supervisor claimed it is queued
 *   again, which is safe because the daemon then holds its claim;
 * - when a job ends, times out or is cancelled, every process of it is ended: its process group, every descendant
 *   the supervisor saw (sampled every 100 ms), and every process still carrying the job's marker in its environment
 *   (SIGTERM, then SIGKILL after a grace period). */
#pragma once

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <sys/types.h>

#include "../core/json.h"

#define QUEUE_PROTOCOL_NAME "openphysics-queue"
#define QUEUE_PROTOCOL_VERSION 1
#define QUEUE_VERSION "1.0"
#define QUEUE_JOURNAL_FORMAT "openphysicsai-queue-journal/1"

typedef enum { QUEUE_INTERACTIVE = 0, QUEUE_SESSION = 1, QUEUE_OVERNIGHT = 2, QUEUE_NCLASSES = 3 } QueueClass;
const char *queue_class_name(int cls);
int queue_class_parse(const char *s); /* -1 when unknown */

/* ---- locations ------------------------------------------------------------------------------------------------- */

/* opt when given, else $OPENPHYSICS_QUEUE_STATE (or the older $NAVIER_QUEUE_STATE), else ~/.openphysicsai/queue */
bool queue_state_dir(const char *opt, char *out, size_t cap);
/* opt when given, else $OPENPHYSICS_QUEUE_SOCKET (or the older $NAVIER_QUEUE_SOCKET), else <state>/queue.sock */
bool queue_socket_path(const char *opt, const char *state_dir, char *out, size_t cap);

/* ---- the budget -------------------------------------------------------------------------------------------------- */

typedef struct QueueBudget {
    int cores;
    double memory_mb;
    int window_from, window_to; /* the overnight window in minutes after local midnight; -1 when there is none */
} QueueBudget;

/* six of the machine's logical cores (fewer on a smaller machine), 60 % of its physical memory, 22:00-07:00 */
void queue_budget_default(QueueBudget *b);
int queue_machine_cores(void);
double queue_machine_memory_mb(void);
/* "22:00-07:00" (it may wrap past midnight) or "none" */
bool queue_window_parse(const char *s, int *from, int *to);
void queue_window_format(int from, int to, char *out, size_t cap);
bool queue_window_open(int from, int to, double now_epoch);

/* ---- the scheduler: which waiting jobs start now (pure, no processes; tools/queuetest.c) -------------------------- */

enum { QUEUE_START_NO = 0, QUEUE_START_IN_ORDER, QUEUE_START_BACKFILL };
enum { QUEUE_WAIT_NONE = 0, QUEUE_WAIT_RESOURCES, QUEUE_WAIT_RESERVATION, QUEUE_WAIT_WINDOW, QUEUE_WAIT_OVER_BUDGET };

typedef struct QueueSchedJob {
    /* in */
    int cls;            /* QueueClass */
    long long seq;      /* submission order */
    int cores;
    double memory_mb;
    double estimate_s;  /* wall time; <= 0 when unknown */
    bool running;       /* a running (or starting) job holds its resources until started_at + estimate_s */
    double started_at;  /* epoch seconds, running jobs only */
    /* out, for waiting jobs */
    int decision;       /* QUEUE_START_* */
    int why;            /* QUEUE_WAIT_* when it does not start */
    double reserved_at; /* the planned start of the first waiting job of its class when it cannot start now; NAN otherwise */
} QueueSchedJob;

typedef struct QueueSchedParams {
    QueueBudget budget;
    double now;                /* epoch seconds */
    bool window_open;          /* the overnight window is open now */
    double default_estimate_s; /* planned duration of a running job without an estimate */
    double overdue_s;          /* a running job past its estimate is planned to end this long after now */
} QueueSchedParams;

/* Decides, for every waiting job, whether it starts now, by conservative backfilling with one reservation per class:
 * the waiting jobs are taken by class, then by submission order; one that fits the free resources over its whole
 * estimated run, given the running jobs and the reservations already made, starts (in order when no earlier job is
 * still waiting, otherwise as a backfill); the first one of each class that does not fit gets a reservation at the
 * earliest time it fits. A job without an estimate is planned to run for ever, so it never starts ahead of a
 * reservation it could delay. An overnight job waits outside the window while a job of another class waits; a job
 * larger than the whole budget never starts and blocks nobody. Returns the number of jobs that start. */
int queue_schedule(const QueueSchedParams *p, QueueSchedJob *jobs, int n);

/* ---- processes (queue_proc.c) ------------------------------------------------------------------------------------ */

/* start-time token of a live process (microseconds since the epoch on macOS, clock ticks since boot on Linux); 0 when
 * there is no such process or it is a zombie. Two processes with one pid never share a token. */
uint64_t queue_proc_start(pid_t pid);
bool queue_proc_alive(pid_t pid, uint64_t start);
/* the supervisor of one job attempt: openphysics-queue --supervise DIR (returns the exit status of the supervisor) */
int queue_supervise_main(const char *job_dir);
/* ends every process of a job whose supervisor died: its process group while the group's first process still lives
 * with leader_start as its start time, and every process carrying its marker; SIGTERM, then SIGKILL after grace_s.
 * Returns how many processes there were. */
int queue_sweep_job(pid_t pgid, uint64_t leader_start, const char *marker, double grace_s);
/* this executable's absolute path */
bool queue_self_exe(char *out, size_t cap);

/* ---- estimates (queue_estimate.c) -------------------------------------------------------------------------------- */

typedef struct QueueFem {
    char analysis[40]; /* static_structural (default), thermomechanical, transient_thermal, conjugate_heat_transfer */
    char element[12];  /* hex8 (default), tet10, tet4 */
    char solver[16];   /* auto (default), direct, iterative */
    double elements;
    double unknowns;   /* degrees of freedom: 3 per node structural, 1 per node thermal; from the elements when 0 */
    double steps;      /* time steps of a transient analysis (default 1) */
    double cores;      /* threads the job runs (default 4, the engine's solver threads on this laptop); sets its slowdown */
} QueueFem;

bool queue_fem_from_json(const JsonValue *o, QueueFem *f, char *err, size_t errlen);
JsonValue *queue_fem_json(const QueueFem *f);
/* Peak memory (MB) and wall time (s) of a job running this analysis on this machine: the power law of the analysis's
 * class (analysis, element, solver) fitted to the queue's own history of finished jobs, else to the solve times of
 * run records (summary.json under roots), else the documented default model. Times are fitted as on an idle machine
 * (each finished job's wall time divided by its slowdown, max(1, mean load average / logical cores)) and predicted for
 * the machine as it is (times max(1, (load average now + the job's threads) / logical cores)). The object carries the
 * numbers, the model, the points it rests on and its basis in words. NULL with err when the features are unusable. */
JsonValue *queue_estimate(const char *state_dir, const QueueFem *f, const char *const *roots, int nroots, char *err, size_t errlen);
/* appends one finished analysis to <state>/history.jsonl (one JSON object per line, synced) */
bool queue_history_append(const char *state_dir, const JsonValue *record, char *err, size_t errlen);

/* ---- the daemon (queue.c) ---------------------------------------------------------------------------------------- */

typedef struct QueueConfig {
    char state_dir[1024];
    char socket_path[512];
    char self_exe[1024];        /* this executable, started with --supervise for every job */
    QueueBudget budget;
    bool set_cores, set_memory, set_window; /* given on the command line: they replace the journal's budget */
    double grace_s;             /* SIGTERM to SIGKILL when a job is cancelled or ends (default 10 s) */
    double default_estimate_s;  /* planned duration of a running job without an estimate (default 3600 s) */
    char history_roots[4][1024];/* workspaces whose run records (PROJECT/runs/JOB/summary.json) give solve times
                                 * (default ~/OpenPhysicsAI-Projects, or ~/NAVIER-Projects while only that exists) */
    int nhistory_roots;
    int keep_finished;          /* finished jobs kept in the journal (default 500) */
} QueueConfig;

void queue_config_default(QueueConfig *c);
/* runs the daemon in the foreground until SIGTERM or SIGINT; the jobs keep running under their supervisors */
int queue_daemon_main(const QueueConfig *c);

/* ---- small shared helpers (queue.c) ------------------------------------------------------------------------------ */

double queue_now(void);                      /* epoch seconds */
void queue_iso_time(double epoch, char *out, size_t cap); /* local time with its offset */
/* writes a temporary file, syncs it (F_FULLFSYNC on macOS when full), renames it over path and syncs the directory */
bool queue_write_durable(const char *path, const char *data, size_t n, bool full, char *err, size_t errlen);
bool queue_write_json(const char *path, const JsonValue *v, bool full, char *err, size_t errlen);

/* ---- the client (queue_cli.c): openphysics-ctl queue ... ----------------------------------------------------------------- */

int queue_cli_main(int argc, char **argv, int i);
