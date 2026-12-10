/* queue.c - openphysics-queue: the budget, the scheduler, the journal, the protocol and the daemon's loop (queue.h,
 * docs/queue.md). The daemon is one thread around poll(2). It waits on nothing but its clients (a reply that a client
 * does not take within 2 s closes that client) and runs every job under a supervisor process of its own
 * (queue_proc.c), so a daemon that dies, is killed or is restarted never takes a running job with it. */
#define _XOPEN_SOURCE 700
#define _DARWIN_C_SOURCE
#include "queue_internal.h"

#include "../core/errors.h"
#include "../core/paths.h"
#include "../net/netutil.h"

#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <math.h>
#include <poll.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/socket.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/un.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>
#ifdef __APPLE__
#include <sys/sysctl.h>
#endif

#define QEPS 1e-9

/* ---- small shared helpers ---------------------------------------------------------------------------------------- */

double queue_now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_REALTIME, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

double queue_monotonic(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

void queue_iso_time(double epoch, char *out, size_t cap) {
    out[0] = 0;
    if (!(epoch > 0)) return;
    time_t t = (time_t)epoch;
    struct tm tm;
    localtime_r(&t, &tm);
    strftime(out, cap, "%Y-%m-%dT%H:%M:%S%z", &tm);
}

void queue_logf(const char *fmt, ...) {
    char ts[32], msg[2048];
    time_t t = time(NULL);
    struct tm tm;
    localtime_r(&t, &tm);
    strftime(ts, sizeof ts, "%Y-%m-%d %H:%M:%S", &tm);
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof msg, fmt, ap);
    va_end(ap);
    fprintf(stderr, "%s openphysics-queue[%ld]: %s\n", ts, (long)getpid(), msg);
    fflush(stderr);
}

bool queue_dir_file(char *out, size_t cap, const char *dir, const char *name) {
    int n = snprintf(out, cap, "%s/%s", dir, name);
    return n > 0 && (size_t)n < cap;
}

/* the directory entry of a renamed file reaches the disk only with its directory (best effort: some file systems
 * refuse fsync on a directory, and the rename is still atomic for every reader) */
static void sync_parent(const char *path) {
    char dir[NV_PATH_MAX];
    snprintf(dir, sizeof dir, "%s", path);
    char *s = strrchr(dir, '/');
    if (!s) snprintf(dir, sizeof dir, ".");
    else if (s == dir) s[1] = 0;
    else *s = 0;
    int fd = open(dir, O_RDONLY | O_CLOEXEC);
    if (fd < 0) return;
    (void)fsync(fd);
    close(fd);
}

bool queue_write_durable(const char *path, const char *data, size_t n, bool full, char *err, size_t errlen) {
    char tmp[NV_PATH_MAX];
    int w = snprintf(tmp, sizeof tmp, "%s.tmp.%ld", path, (long)getpid());
    if (w < 0 || (size_t)w >= sizeof tmp) {
        snprintf(err, errlen, "path too long: %s", path);
        return false;
    }
    int fd = open(tmp, O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0600);
    if (fd < 0) {
        snprintf(err, errlen, "cannot create %s: %s", tmp, strerror(errno));
        return false;
    }
    size_t off = 0;
    bool ok = true;
    int saved = 0;
    while (off < n) {
        ssize_t k = write(fd, data + off, n - off);
        if (k < 0) {
            if (errno == EINTR) continue;
            ok = false, saved = errno;
            break;
        }
        off += (size_t)k;
    }
    if (ok && fsync(fd) != 0) ok = false, saved = errno;
#ifdef F_FULLFSYNC
    if (ok && full) (void)fcntl(fd, F_FULLFSYNC); /* through the drive's own cache too: on macOS fsync stops at the drive */
#else
    (void)full;
#endif
    if (close(fd) != 0 && ok) ok = false, saved = errno;
    if (ok && rename(tmp, path) != 0) ok = false, saved = errno;
    if (!ok) {
        snprintf(err, errlen, "cannot write %s: %s", path, strerror(saved));
        unlink(tmp);
        return false;
    }
    sync_parent(path);
    return true;
}

bool queue_write_json(const char *path, const JsonValue *v, bool full, char *err, size_t errlen) {
    size_t n;
    char *t = json_dump(v, 0, &n, NULL);
    char *line = t ? realloc(t, n + 2) : NULL;
    if (!line) {
        free(t);
        snprintf(err, errlen, "out of memory");
        return false;
    }
    line[n] = '\n';
    line[n + 1] = 0;
    bool ok = queue_write_durable(path, line, n + 1, full, err, errlen);
    free(line);
    return ok;
}

JsonValue *queue_read_json(const char *path) {
    JsonError je;
    return json_read_file(path, (size_t)64 << 20, &je);
}

/* ---- classes, locations, machine, window --------------------------------------------------------------------------- */

static const char *CLASS_NAMES[QUEUE_NCLASSES] = {"interactive", "session", "overnight"};

const char *queue_class_name(int cls) { return cls >= 0 && cls < QUEUE_NCLASSES ? CLASS_NAMES[cls] : "unknown"; }

int queue_class_parse(const char *s) {
    for (int i = 0; s && i < QUEUE_NCLASSES; i++)
        if (!strcmp(s, CLASS_NAMES[i])) return i;
    return -1;
}

bool queue_state_dir(const char *opt, char *out, size_t cap) {
    const char *env = op_getenv("QUEUE_STATE"); /* $OPENPHYSICS_QUEUE_STATE, else $NAVIER_QUEUE_STATE (paths.h) */
    const char *src = opt && *opt ? opt : (env && *env ? env : NULL);
    if (src) return path_expand(src, out, cap);
    const char *home = getenv("HOME");
    if (!home || !*home) return false;
    int n = snprintf(out, cap, "%s/.openphysicsai/queue", home);
    return n > 0 && (size_t)n < cap;
}

bool queue_socket_path(const char *opt, const char *state_dir, char *out, size_t cap) {
    const char *env = op_getenv("QUEUE_SOCKET");
    const char *src = opt && *opt ? opt : (env && *env ? env : NULL);
    if (src) return path_expand(src, out, cap);
    int n = snprintf(out, cap, "%s/queue.sock", state_dir);
    return n > 0 && (size_t)n < cap;
}

int queue_machine_cores(void) {
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    return n > 0 ? (int)n : 1;
}

double queue_machine_memory_mb(void) {
#ifdef __APPLE__
    uint64_t mem = 0;
    size_t len = sizeof mem;
    if (sysctlbyname("hw.memsize", &mem, &len, NULL, 0) == 0 && mem > 0) return (double)mem / 1048576.0;
#endif
    long pages = sysconf(_SC_PHYS_PAGES), psize = sysconf(_SC_PAGESIZE);
    return pages > 0 && psize > 0 ? (double)pages * (double)psize / 1048576.0 : 4096.0;
}

void queue_budget_default(QueueBudget *b) {
    int nc = queue_machine_cores();
    b->cores = nc < 6 ? nc : 6;
    b->memory_mb = floor(0.6 * queue_machine_memory_mb());
    b->window_from = 22 * 60;
    b->window_to = 7 * 60;
}

bool queue_window_parse(const char *s, int *from, int *to) {
    if (!s) return false;
    if (!*s || !strcmp(s, "none")) {
        *from = *to = -1;
        return true;
    }
    int h1, m1, h2, m2;
    char tail;
    if (sscanf(s, "%d:%d-%d:%d%c", &h1, &m1, &h2, &m2, &tail) != 4) return false;
    if (h1 < 0 || h1 > 23 || m1 < 0 || m1 > 59 || h2 < 0 || h2 > 24 || m2 < 0 || m2 > 59 || (h2 == 24 && m2 != 0)) return false;
    *from = h1 * 60 + m1;
    *to = h2 * 60 + m2;
    return true;
}

void queue_window_format(int from, int to, char *out, size_t cap) {
    if (from < 0 || to < 0) snprintf(out, cap, "none");
    else snprintf(out, cap, "%02d:%02d-%02d:%02d", from / 60, from % 60, to / 60, to % 60);
}

bool queue_window_open(int from, int to, double now_epoch) {
    if (from < 0 || to < 0) return false;
    time_t t = (time_t)now_epoch;
    struct tm tm;
    localtime_r(&t, &tm);
    int m = tm.tm_hour * 60 + tm.tm_min;
    if (from < to) return m >= from && m < to;
    if (from > to) return m >= from || m < to; /* across midnight */
    return false;                              /* an empty window */
}

/* ---- the scheduler --------------------------------------------------------------------------------------------------
 * The plan is a profile of free cores and memory over time: the budget less the running jobs, given back at their
 * planned ends, less the jobs started in this pass and the reservations made in it. Changes at one instant are applied
 * together before the profile is read, so a release and a start at the same time never look like a shortage. */

typedef struct Step {
    double t, dc, dm;
} Step;

typedef struct Profile {
    double c0, m0; /* free at the start of time */
    Step *s;
    int n, cap;
    bool failed;
} Profile;

static void prof_add(Profile *p, double t, double dc, double dm) {
    if (!isfinite(t)) return; /* what is given back at infinity is never given back */
    if (p->n == p->cap) {
        int ncap = p->cap ? 2 * p->cap : 32;
        Step *ns = realloc(p->s, (size_t)ncap * sizeof *ns);
        if (!ns) {
            p->failed = true;
            return;
        }
        p->s = ns, p->cap = ncap;
    }
    int k = p->n;
    while (k > 0 && p->s[k - 1].t > t) p->s[k] = p->s[k - 1], k--;
    p->s[k] = (Step){t, dc, dm};
    p->n++;
}

/* the least free cores and memory at any instant of [t0, t0 + dur) */
static void prof_min_free(const Profile *p, double t0, double dur, double *fc, double *fm) {
    double c = p->c0, m = p->m0, t1 = t0 + dur;
    int k = 0;
    while (k < p->n && p->s[k].t <= t0) c += p->s[k].dc, m += p->s[k].dm, k++;
    double minc = c, minm = m;
    while (k < p->n && p->s[k].t < t1) {
        double t = p->s[k].t;
        while (k < p->n && p->s[k].t == t) c += p->s[k].dc, m += p->s[k].dm, k++;
        if (c < minc) minc = c;
        if (m < minm) minm = m;
    }
    *fc = minc, *fm = minm;
}

static bool prof_fits(const Profile *p, double t0, double dur, int cores, double mem) {
    double fc, fm;
    prof_min_free(p, t0, dur, &fc, &fm);
    return fc >= cores - QEPS && fm >= mem - QEPS;
}

/* the earliest start at or after now at which [start, start + dur) fits; resources come back only at the instants of
 * the profile, so those and now are the only candidates */
static double prof_earliest(const Profile *p, double now, double dur, int cores, double mem) {
    if (prof_fits(p, now, dur, cores, mem)) return now;
    for (int k = 0; k < p->n; k++) {
        double t = p->s[k].t;
        if (t <= now || (k > 0 && p->s[k - 1].t == t)) continue;
        if (prof_fits(p, t, dur, cores, mem)) return t;
    }
    return INFINITY;
}

int queue_schedule(const QueueSchedParams *p, QueueSchedJob *J, int n) {
    Profile P = {(double)p->budget.cores, p->budget.memory_mb, NULL, 0, 0, false};
    int *order = malloc((size_t)(n > 0 ? n : 1) * sizeof *order), nq = 0;
    if (!order) return 0;
    for (int i = 0; i < n; i++) {
        J[i].decision = QUEUE_START_NO;
        J[i].why = QUEUE_WAIT_NONE;
        J[i].reserved_at = NAN;
        if (!J[i].running) {
            order[nq++] = i;
            continue;
        }
        P.c0 -= J[i].cores, P.m0 -= J[i].memory_mb;
        double end = J[i].started_at + (J[i].estimate_s > 0 ? J[i].estimate_s : p->default_estimate_s);
        if (end <= p->now) end = p->now + p->overdue_s; /* past its estimate: planned to end soon */
        prof_add(&P, end, J[i].cores, J[i].memory_mb);
    }
    for (int a = 1; a < nq; a++) { /* by class, then by submission */
        int v = order[a], b = a;
        while (b > 0 && (J[order[b - 1]].cls > J[v].cls || (J[order[b - 1]].cls == J[v].cls && J[order[b - 1]].seq > J[v].seq))) order[b] = order[b - 1], b--;
        order[b] = v;
    }
    bool others_waiting = false, head_seen[QUEUE_NCLASSES] = {false, false, false}, earlier_waiting = false;
    for (int k = 0; k < nq; k++) { /* a job larger than the budget never runs, so it holds no overnight job back */
        const QueueSchedJob *j = &J[order[k]];
        others_waiting |= j->cls != QUEUE_OVERNIGHT && j->cores <= p->budget.cores && j->memory_mb <= p->budget.memory_mb + QEPS;
    }
    int started = 0;
    for (int k = 0; k < nq; k++) {
        QueueSchedJob *j = &J[order[k]];
        int cls = j->cls >= 0 && j->cls < QUEUE_NCLASSES ? j->cls : QUEUE_OVERNIGHT;
        if (j->cores > p->budget.cores || j->memory_mb > p->budget.memory_mb + QEPS) {
            j->why = QUEUE_WAIT_OVER_BUDGET; /* never fits: it plans nothing and blocks nobody */
            continue;
        }
        if (cls == QUEUE_OVERNIGHT && !p->window_open && others_waiting) {
            j->why = QUEUE_WAIT_WINDOW;
            continue;
        }
        double dur = j->estimate_s > 0 ? j->estimate_s : INFINITY;
        if (prof_fits(&P, p->now, dur, j->cores, j->memory_mb)) {
            prof_add(&P, p->now, -j->cores, -j->memory_mb);
            prof_add(&P, p->now + dur, j->cores, j->memory_mb);
            j->decision = earlier_waiting ? QUEUE_START_BACKFILL : QUEUE_START_IN_ORDER;
            started++;
            continue;
        }
        double fc, fm;
        prof_min_free(&P, p->now, 0, &fc, &fm);
        j->why = fc >= j->cores - QEPS && fm >= j->memory_mb - QEPS ? QUEUE_WAIT_RESERVATION : QUEUE_WAIT_RESOURCES;
        earlier_waiting = true;
        if (!head_seen[cls]) {
            head_seen[cls] = true;
            double t = prof_earliest(&P, p->now, dur, j->cores, j->memory_mb);
            if (isfinite(t)) {
                prof_add(&P, t, -j->cores, -j->memory_mb);
                prof_add(&P, t + dur, j->cores, j->memory_mb);
                j->reserved_at = t;
            }
        }
    }
    if (P.failed) { /* out of memory while planning: start nothing rather than something unplanned */
        for (int i = 0; i < n; i++) J[i].decision = QUEUE_START_NO;
        started = 0;
    }
    free(P.s);
    free(order);
    return started;
}

/* ---- jobs ------------------------------------------------------------------------------------------------------------- */

typedef enum { QS_QUEUED = 0, QS_STARTING, QS_RUNNING, QS_SUCCEEDED, QS_FAILED, QS_CANCELLED, QS_TIMED_OUT, QS_LOST, QS_COUNT } QState;
static const char *STATE_NAMES[QS_COUNT] = {"queued", "starting", "running", "succeeded", "failed", "cancelled", "timed_out", "lost"};

static bool state_active(int s) { return s == QS_STARTING || s == QS_RUNNING; }
static bool state_final(int s) { return s >= QS_SUCCEEDED; }

static int state_parse(const char *s) {
    for (int i = 0; s && i < QS_COUNT; i++)
        if (!strcmp(s, STATE_NAMES[i])) return i;
    return -1;
}

typedef struct QJob {
    long long id, seq, start_index;
    int attempt, cls, state;
    char name[128], client[160], idem[128], marker[40];
    JsonValue *argv, *env, *fem; /* owned; env is dropped once the job is final */
    bool env_replace, default_log;
    char cwd[NV_PATH_MAX], log[NV_PATH_MAX];
    int cores;
    double memory_mb, estimate_s, timeout_s, grace_s;
    char basis[300];
    double submitted_at, started_at, finished_at;
    char start_reason[200];
    pid_t sup_pid, pid, pgid;
    uint64_t sup_start, job_start;
    bool readopted, forked_here, cancel_requested;
    double cancel_requested_at;
    int exit_code, signal_no; /* -1 when not applicable */
    double wall_s, user_s, sys_s, peak_rss_mb, peak_footprint_mb, peak_sampled_mb, peak_memory_mb, load_mean;
    int leftovers;
    int start_failures; /* attempts whose supervisor never claimed them; the third makes the job lost */
    char note[400];
    /* not journalled */
    int sup_status; /* the supervisor's exit status once this daemon reaped it, -1 before */
    pid_t sweep_pid; /* a helper ending what a lost job left behind; the job's resources stay charged until it exits */
    int why;
    double reserved_at;
} QJob;

typedef struct QClient {
    int fd;
    LineReader rd;
    double last; /* monotonic time of its last message */
} QClient;

typedef struct QWaiter {
    int fd;
    JsonValue *rid;
    long long job;
    double deadline;
} QWaiter;

enum { QMAX_CLIENTS = 64, QMAX_WAITERS = 256 };

typedef struct Daemon {
    QueueConfig cfg;
    QueueBudget budget;
    QJob *jobs;
    int njobs, capjobs;
    long long next_id, next_seq, next_start;
    int lock_fd, listen_fd;
    QClient cl[QMAX_CLIENTS];
    int ncl;
    QWaiter w[QMAX_WAITERS];
    int nw;
    bool dirty, resched;
    double last_sched, last_journal_try;
    char journal[NV_PATH_MAX], jobs_dir[NV_PATH_MAX], logs_dir[NV_PATH_MAX];
    const char *roots[4];
    int nroots;
} Daemon;

static volatile sig_atomic_t g_stop;

static void on_stop(int sig) {
    (void)sig;
    g_stop = 1;
}

static void job_free(QJob *j) {
    json_free(j->argv), json_free(j->env), json_free(j->fem);
    j->argv = j->env = j->fem = NULL;
}

static QJob *find_job(Daemon *d, long long id) {
    for (int i = 0; i < d->njobs; i++)
        if (d->jobs[i].id == id) return &d->jobs[i];
    return NULL;
}

static bool job_dir(const Daemon *d, const QJob *j, int attempt, char *out, size_t cap) {
    int n = snprintf(out, cap, "%s/%lld-%d", d->jobs_dir, j->id, attempt);
    return n > 0 && (size_t)n < cap;
}

static void set_time(JsonValue *o, const char *key, double epoch) {
    if (!(epoch > 0)) return;
    char iso[40], k2[64];
    queue_iso_time(epoch, iso, sizeof iso);
    json_set_string(o, key, iso);
    snprintf(k2, sizeof k2, "%s_epoch", key);
    json_set_number(o, k2, round(epoch * 1000) / 1000);
}

static const char *why_text(const QJob *j, const Daemon *d, char *buf, size_t cap) {
    switch (j->why) {
    case QUEUE_WAIT_RESOURCES: snprintf(buf, cap, "waiting for %d cores and %.0f MB to be free", j->cores, j->memory_mb); break;
    case QUEUE_WAIT_RESERVATION: snprintf(buf, cap, "it fits now but would delay the planned start of a job ahead of it"); break;
    case QUEUE_WAIT_WINDOW: {
        char w[32];
        queue_window_format(d->budget.window_from, d->budget.window_to, w, sizeof w);
        snprintf(buf, cap, "overnight: waits for its window (%s) while jobs of other classes wait", w);
        break;
    }
    case QUEUE_WAIT_OVER_BUDGET: snprintf(buf, cap, "it asks for more than the whole budget (%d cores, %.0f MB)", d->budget.cores, d->budget.memory_mb); break;
    default: buf[0] = 0;
    }
    return buf;
}

/* journal: everything needed to recover; otherwise the view a client sees */
static JsonValue *job_json(const Daemon *d, const QJob *j, bool journal) {
    JsonValue *o = json_object();
    json_set_int(o, "id", j->id);
    json_set_string(o, "name", j->name);
    json_set_string(o, "state", STATE_NAMES[j->state]);
    json_set_string(o, "priority", queue_class_name(j->cls));
    json_set_int(o, "cores", j->cores);
    json_set_number(o, "memory_mb", j->memory_mb);
    if (j->estimate_s > 0) json_set_number(o, "estimate_s", j->estimate_s);
    else json_set(o, "estimate_s", json_null());
    if (j->timeout_s > 0) json_set_number(o, "timeout_s", j->timeout_s);
    if (j->basis[0]) json_set_string(o, "estimate_basis", j->basis);
    json_set(o, "argv", json_clone(j->argv));
    json_set_string(o, "cwd", j->cwd);
    json_set_string(o, "log", j->log);
    json_set_string(o, "client", j->client);
    if (j->fem) json_set(o, "fem", json_clone(j->fem));
    set_time(o, "submitted", j->submitted_at);
    set_time(o, "started", j->started_at);
    set_time(o, "finished", j->finished_at);
    if (j->start_index > 0) json_set_int(o, "start_index", j->start_index);
    if (j->start_reason[0]) json_set_string(o, "start_reason", j->start_reason);
    if (j->sup_pid > 0) json_set_int(o, "supervisor_pid", j->sup_pid);
    if (j->pid > 0) json_set_int(o, "pid", j->pid), json_set_int(o, "pgid", j->pgid);
    if (j->readopted) json_set_bool(o, "readopted", true);
    if (j->cancel_requested) json_set_bool(o, "cancel_requested", true);
    if (j->attempt > 1) json_set_int(o, "attempt", j->attempt);
    if (state_final(j->state) && j->state != QS_LOST) {
        if (j->exit_code >= 0) json_set_int(o, "exit_code", j->exit_code);
        else json_set(o, "exit_code", json_null());
        if (j->signal_no > 0) json_set_int(o, "signal", j->signal_no);
    }
    if (j->wall_s > 0) {
        json_set_number(o, "wall_s", round(j->wall_s * 1000) / 1000);
        json_set_number(o, "user_s", round(j->user_s * 1000) / 1000);
        json_set_number(o, "sys_s", round(j->sys_s * 1000) / 1000);
        json_set_number(o, "peak_rss_mb", round(j->peak_rss_mb * 10) / 10);
        if (j->peak_footprint_mb > 0) json_set_number(o, "peak_footprint_mb", round(j->peak_footprint_mb * 10) / 10);
        json_set_number(o, "peak_sampled_mb", round(j->peak_sampled_mb * 10) / 10);
        json_set_number(o, "peak_memory_mb", round(j->peak_memory_mb * 10) / 10);
        if (j->peak_memory_mb > j->memory_mb) json_set_bool(o, "over_declared_memory", true); /* reported: nothing on macOS enforces it */
        json_set_int(o, "leftover_processes_ended", j->leftovers);
        if (j->load_mean > 0) json_set_number(o, "load_mean", j->load_mean);
    }
    if (j->note[0]) json_set_string(o, "note", j->note);
    if (journal) {
        json_set_int(o, "seq", j->seq);
        json_set_int(o, "attempt", j->attempt);
        json_set_string(o, "marker", j->marker);
        json_set_number(o, "grace_s", j->grace_s);
        json_set_bool(o, "default_log", j->default_log);
        if (j->idem[0]) json_set_string(o, "idempotency_key", j->idem);
        if (j->env && (j->state == QS_QUEUED || j->state == QS_STARTING)) json_set(o, "env", json_clone(j->env));
        json_set_string(o, "env_mode", j->env_replace ? "replace" : "add");
        if (j->sup_pid > 0) json_set_number(o, "supervisor_start", (double)j->sup_start);
        if (j->pid > 0) json_set_number(o, "job_start", (double)j->job_start);
        if (j->cancel_requested) json_set_number(o, "cancel_requested_epoch", j->cancel_requested_at);
        json_set_number(o, "peak_footprint_mb", j->peak_footprint_mb);
        json_set_int(o, "signal", j->signal_no);
        json_set_int(o, "exit_code", j->exit_code);
        if (j->start_failures) json_set_int(o, "start_failures", j->start_failures);
    } else {
        double now = queue_now();
        if (state_active(j->state) && j->started_at > 0) json_set_number(o, "elapsed_s", round((now - j->started_at) * 10) / 10);
        if (j->state == QS_QUEUED) {
            char buf[300];
            json_set_number(o, "waited_s", round((now - j->submitted_at) * 10) / 10);
            if (j->why) json_set_string(o, "waiting", why_text(j, d, buf, sizeof buf));
            if (isfinite(j->reserved_at)) set_time(o, "reserved", j->reserved_at);
        }
    }
    return o;
}

static bool job_from_json(const JsonValue *o, QJob *j, char *err, size_t errlen) {
    memset(j, 0, sizeof *j);
    j->id = json_get_int(o, "id", 0);
    j->seq = json_get_int(o, "seq", j->id);
    j->attempt = (int)json_get_int(o, "attempt", 1);
    j->cls = queue_class_parse(json_get_str(o, "priority", ""));
    j->state = state_parse(json_get_str(o, "state", ""));
    const JsonValue *argv = json_get(o, "argv");
    if (j->id <= 0 || j->cls < 0 || j->state < 0 || !argv || argv->type != JSON_ARRAY || json_len(argv) == 0) {
        snprintf(err, errlen, "a job record of the journal is incomplete (id %lld)", j->id);
        return false;
    }
    snprintf(j->name, sizeof j->name, "%s", json_get_str(o, "name", ""));
    snprintf(j->client, sizeof j->client, "%s", json_get_str(o, "client", ""));
    snprintf(j->idem, sizeof j->idem, "%s", json_get_str(o, "idempotency_key", ""));
    snprintf(j->marker, sizeof j->marker, "%s", json_get_str(o, "marker", ""));
    snprintf(j->cwd, sizeof j->cwd, "%s", json_get_str(o, "cwd", "/"));
    snprintf(j->log, sizeof j->log, "%s", json_get_str(o, "log", ""));
    snprintf(j->basis, sizeof j->basis, "%s", json_get_str(o, "estimate_basis", ""));
    snprintf(j->start_reason, sizeof j->start_reason, "%s", json_get_str(o, "start_reason", ""));
    snprintf(j->note, sizeof j->note, "%s", json_get_str(o, "note", ""));
    j->argv = json_clone(argv);
    j->env = json_get(o, "env") ? json_clone(json_get(o, "env")) : NULL;
    j->fem = json_get(o, "fem") ? json_clone(json_get(o, "fem")) : NULL;
    j->env_replace = !strcmp(json_get_str(o, "env_mode", "add"), "replace");
    j->default_log = json_get_bool(o, "default_log", false);
    j->cores = (int)json_get_int(o, "cores", 1);
    j->memory_mb = json_get_num(o, "memory_mb", 0);
    j->estimate_s = json_get_num(o, "estimate_s", 0);
    j->timeout_s = json_get_num(o, "timeout_s", 0);
    j->grace_s = json_get_num(o, "grace_s", 10);
    j->submitted_at = json_get_num(o, "submitted_epoch", 0);
    j->started_at = json_get_num(o, "started_epoch", 0);
    j->finished_at = json_get_num(o, "finished_epoch", 0);
    j->start_index = json_get_int(o, "start_index", 0);
    j->sup_pid = (pid_t)json_get_int(o, "supervisor_pid", 0);
    j->sup_start = (uint64_t)json_get_num(o, "supervisor_start", 0);
    j->pid = (pid_t)json_get_int(o, "pid", 0);
    j->pgid = (pid_t)json_get_int(o, "pgid", 0);
    j->job_start = (uint64_t)json_get_num(o, "job_start", 0);
    j->readopted = json_get_bool(o, "readopted", false);
    j->cancel_requested = json_get_bool(o, "cancel_requested", false);
    j->cancel_requested_at = json_get_num(o, "cancel_requested_epoch", 0);
    j->exit_code = (int)json_get_int(o, "exit_code", -1);
    j->signal_no = (int)json_get_int(o, "signal", 0);
    j->wall_s = json_get_num(o, "wall_s", 0);
    j->user_s = json_get_num(o, "user_s", 0);
    j->sys_s = json_get_num(o, "sys_s", 0);
    j->peak_rss_mb = json_get_num(o, "peak_rss_mb", 0);
    j->peak_footprint_mb = json_get_num(o, "peak_footprint_mb", 0);
    j->peak_sampled_mb = json_get_num(o, "peak_sampled_mb", 0);
    j->peak_memory_mb = json_get_num(o, "peak_memory_mb", 0);
    j->load_mean = json_get_num(o, "load_mean", 0);
    j->leftovers = (int)json_get_int(o, "leftover_processes_ended", 0);
    j->start_failures = (int)json_get_int(o, "start_failures", 0);
    j->sup_status = -1;
    j->reserved_at = NAN;
    return true;
}

static void usage_now(const Daemon *d, int *cores, double *mem, int *running, int *queued) {
    *cores = 0, *mem = 0, *running = 0, *queued = 0;
    for (int i = 0; i < d->njobs; i++) {
        const QJob *j = &d->jobs[i];
        if (state_active(j->state) || j->sweep_pid > 0) *cores += j->cores, *mem += j->memory_mb;
        if (state_active(j->state)) (*running)++;
        if (j->state == QS_QUEUED) (*queued)++;
    }
}

static JsonValue *budget_json(const Daemon *d) {
    JsonValue *b = json_object();
    char w[32];
    json_set_int(b, "cores", d->budget.cores);
    json_set_number(b, "memory_mb", d->budget.memory_mb);
    queue_window_format(d->budget.window_from, d->budget.window_to, w, sizeof w);
    json_set_string(b, "overnight_window", w);
    json_set_bool(b, "window_open", queue_window_open(d->budget.window_from, d->budget.window_to, queue_now()));
    json_set_int(b, "machine_cores", queue_machine_cores());
    json_set_number(b, "machine_memory_mb", round(queue_machine_memory_mb()));
    return b;
}

static JsonValue *usage_json(const Daemon *d) {
    int c, r, q;
    double m;
    usage_now(d, &c, &m, &r, &q);
    JsonValue *u = json_object();
    json_set_int(u, "cores", c);
    json_set_number(u, "memory_mb", m);
    json_set_int(u, "running", r);
    json_set_int(u, "queued", q);
    return u;
}

/* ---- the journal ------------------------------------------------------------------------------------------------------ */

static bool journal_write(Daemon *d, char *err, size_t errlen) {
    JsonValue *o = json_object();
    char now[40], w[32];
    queue_iso_time(queue_now(), now, sizeof now);
    json_set_string(o, "format", QUEUE_JOURNAL_FORMAT);
    json_set_string(o, "written", now);
    json_set_int(o, "daemon_pid", getpid());
    json_set_int(o, "next_id", d->next_id);
    json_set_int(o, "next_seq", d->next_seq);
    json_set_int(o, "next_start", d->next_start);
    JsonValue *b = json_set_object(o, "budget");
    json_set_int(b, "cores", d->budget.cores);
    json_set_number(b, "memory_mb", d->budget.memory_mb);
    queue_window_format(d->budget.window_from, d->budget.window_to, w, sizeof w);
    json_set_string(b, "overnight_window", w);
    JsonValue *arr = json_set_array(o, "jobs");
    for (int i = 0; i < d->njobs; i++) json_push(arr, job_json(d, &d->jobs[i], true));
    bool ok = queue_write_json(d->journal, o, true, err, errlen);
    json_free(o);
    d->last_journal_try = queue_monotonic();
    if (ok) d->dirty = false;
    return ok;
}

static bool add_job(Daemon *d, const QJob *j) {
    if (d->njobs == d->capjobs) {
        int ncap = d->capjobs ? 2 * d->capjobs : 64;
        QJob *nj = realloc(d->jobs, (size_t)ncap * sizeof *nj);
        if (!nj) return false;
        d->jobs = nj, d->capjobs = ncap;
    }
    d->jobs[d->njobs++] = *j;
    return true;
}

static bool journal_load(Daemon *d, char *err, size_t errlen) {
    if (!path_exists(d->journal)) return true;
    JsonError je;
    JsonValue *o = json_read_file(d->journal, (size_t)256 << 20, &je);
    if (!o || strcmp(json_get_str(o, "format", ""), QUEUE_JOURNAL_FORMAT) != 0) {
        snprintf(err, errlen, "the journal %s cannot be read (%s); it is left untouched: move it aside to start empty, or repair it", d->journal,
                 o ? "unknown format" : je.message);
        json_free(o);
        return false;
    }
    d->next_id = json_get_int(o, "next_id", 1);
    d->next_seq = json_get_int(o, "next_seq", 1);
    d->next_start = json_get_int(o, "next_start", 0);
    const JsonValue *b = json_get(o, "budget");
    if (b && !d->cfg.set_cores) d->budget.cores = (int)json_get_int(b, "cores", d->budget.cores);
    if (b && !d->cfg.set_memory) d->budget.memory_mb = json_get_num(b, "memory_mb", d->budget.memory_mb);
    if (b && !d->cfg.set_window) queue_window_parse(json_get_str(b, "overnight_window", "22:00-07:00"), &d->budget.window_from, &d->budget.window_to);
    const JsonValue *arr = json_get(o, "jobs");
    for (size_t i = 0; i < json_len(arr); i++) {
        QJob j;
        if (!job_from_json(json_at(arr, i), &j, err, errlen) || !add_job(d, &j)) {
            job_free(&j);
            json_free(o);
            return false;
        }
        if (j.id >= d->next_id) d->next_id = j.id + 1;
        if (j.seq >= d->next_seq) d->next_seq = j.seq + 1;
        if (j.start_index > d->next_start) d->next_start = j.start_index;
    }
    json_free(o);
    return true;
}

/* ---- finishing, losing and queueing again ---------------------------------------------------------------------------- */

static void remove_tree_files(const char *dir) {
    DIR *dd = opendir(dir);
    struct dirent *e;
    char p[NV_PATH_MAX];
    while (dd && (e = readdir(dd))) {
        if (!strcmp(e->d_name, ".") || !strcmp(e->d_name, "..")) continue;
        if (queue_dir_file(p, sizeof p, dir, e->d_name)) unlink(p);
    }
    if (dd) closedir(dd);
    rmdir(dir);
}

/* keeps the newest cfg.keep_finished finished jobs; older ones leave the journal with their directories and default logs */
static void prune(Daemon *d) {
    int nfinal = 0;
    for (int i = 0; i < d->njobs; i++) nfinal += state_final(d->jobs[i].state) && d->jobs[i].sweep_pid <= 0;
    while (nfinal > d->cfg.keep_finished) {
        int oldest = -1;
        for (int i = 0; i < d->njobs; i++)
            if (state_final(d->jobs[i].state) && d->jobs[i].sweep_pid <= 0 && (oldest < 0 || d->jobs[i].finished_at < d->jobs[oldest].finished_at)) oldest = i;
        if (oldest < 0) break;
        QJob *j = &d->jobs[oldest];
        char dir[NV_PATH_MAX];
        for (int a = 1; a <= j->attempt; a++)
            if (job_dir(d, j, a, dir, sizeof dir)) remove_tree_files(dir);
        if (j->default_log) unlink(j->log);
        for (int k = 0; k < d->nw; k++) /* a waiter of a pruned job is answered with what it would have seen */
            if (d->w[k].job == j->id) d->w[k].deadline = 0;
        job_free(j);
        d->jobs[oldest] = d->jobs[--d->njobs];
        nfinal--;
        d->dirty = true;
    }
}

static void finalize(Daemon *d, QJob *j, const JsonValue *res) {
    bool cancelled = json_get_bool(res, "cancelled", false), timed_out = json_get_bool(res, "timed_out", false);
    j->exit_code = json_get(res, "exit_code") && json_is_integer(json_get(res, "exit_code")) ? (int)json_get_int(res, "exit_code", -1) : -1;
    j->signal_no = (int)json_get_int(res, "signal", 0);
    j->wall_s = json_get_num(res, "wall_s", 0);
    j->user_s = json_get_num(res, "user_s", 0);
    j->sys_s = json_get_num(res, "sys_s", 0);
    j->peak_rss_mb = json_get_num(res, "peak_rss_mb", 0);
    j->peak_footprint_mb = json_get_num(res, "peak_footprint_mb", 0);
    j->peak_sampled_mb = json_get_num(res, "peak_sampled_mb", 0);
    j->peak_memory_mb = json_get_num(res, "peak_memory_mb", 0);
    j->leftovers = (int)json_get_int(res, "leftover_processes_ended", 0);
    j->load_mean = json_get_num(res, "load_mean", 0);
    j->finished_at = json_get_num(res, "finished_epoch", queue_now());
    const char *note = json_get_str(res, "note", "");
    if (note[0]) snprintf(j->note, sizeof j->note, "%s", note);
    if (timed_out) j->state = QS_TIMED_OUT;
    else if (cancelled) j->state = QS_CANCELLED;
    else j->state = j->exit_code == 0 && j->signal_no == 0 ? QS_SUCCEEDED : QS_FAILED;
    if (j->state == QS_SUCCEEDED && j->fem) { /* the history the estimates are fitted to */
        JsonValue *h = json_clone(j->fem);
        char err[300];
        json_set_int(h, "job", j->id);
        set_time(h, "finished", j->finished_at);
        json_set_number(h, "wall_s", j->wall_s);
        json_set_number(h, "peak_memory_mb", j->peak_memory_mb);
        json_set_number(h, "peak_rss_mb", j->peak_rss_mb);
        json_set_number(h, "load_mean", j->load_mean);
        json_set_int(h, "machine_cores", json_get_int(res, "machine_cores", queue_machine_cores()));
        json_set_int(h, "cores", j->cores);
        json_set_string(h, "source", "queue");
        if (!queue_history_append(d->cfg.state_dir, h, err, sizeof err)) queue_logf("job %lld: the history was not written: %s", j->id, err);
        json_free(h);
    }
    json_free(j->env), j->env = NULL;
    queue_logf("job %lld (%s) %s: exit %d, signal %d, %.1f s, peak %.0f MB, %d leftover processes ended", j->id, j->name, STATE_NAMES[j->state], j->exit_code,
               j->signal_no, j->wall_s, j->peak_memory_mb, j->leftovers);
    d->dirty = true;
    d->resched = true;
}

/* a helper process ends what a job without supervisor left behind; its resources stay charged until the helper exits */
static void sweep_lost(Daemon *d, QJob *j) {
    if (j->pgid <= 0 && !j->marker[0]) return;
    pid_t pid = fork();
    if (pid == 0) {
        for (int fd = 3; fd < 4096; fd++) close(fd); /* the daemon's socket and lock must not live on in this helper */
        _exit(queue_sweep_job(j->pgid, j->job_start, j->marker, j->grace_s) >= 0 ? 0 : 1);
    }
    if (pid > 0) j->sweep_pid = pid;
}

static void mark_lost(Daemon *d, QJob *j, const char *why) {
    j->state = QS_LOST;
    j->finished_at = queue_now();
    snprintf(j->note, sizeof j->note, "%s", why);
    json_free(j->env), j->env = NULL;
    queue_logf("job %lld (%s) lost: %s", j->id, j->name, why);
    sweep_lost(d, j);
    d->dirty = true;
    d->resched = true;
}

/* the attempt provably never ran (the daemon holds its claim): the job takes its place in its class again, unless its
 * supervisor has now failed to start three times (then something is wrong with the executable or the state directory) */
static void requeue(Daemon *d, QJob *j, const char *why) {
    if (++j->start_failures >= 3 && !j->cancel_requested) {
        char msg[400];
        snprintf(msg, sizeof msg, "it never ran: %s, for the third time (see the supervisor.log of its attempts)", why);
        mark_lost(d, j, msg);
        return;
    }
    if (j->cancel_requested) {
        j->state = QS_CANCELLED;
        j->finished_at = queue_now();
        snprintf(j->note, sizeof j->note, "cancelled before it started (%s)", why);
    } else {
        j->state = QS_QUEUED;
        snprintf(j->note, sizeof j->note, "queued again: %s", why);
    }
    j->attempt++;
    j->sup_pid = j->pid = j->pgid = 0;
    j->sup_start = j->job_start = 0;
    j->started_at = 0;
    j->start_index = 0;
    j->start_reason[0] = 0;
    j->forked_here = false;
    queue_logf("job %lld (%s): %s", j->id, j->name, j->note);
    d->dirty = true;
    d->resched = true;
}

/* a job attempt whose supervisor is gone or was never seen: the claim decides what happened */
static void resolve_without_supervisor(Daemon *d, QJob *j, const char *dir, const char *why) {
    char who[32], text[96], err[300];
    pid_t cp = 0;
    uint64_t cs = 0;
    if (!queue_read_claim(dir, who, sizeof who, &cp, &cs)) {
        snprintf(text, sizeof text, "daemon %ld\n", (long)getpid());
        QueueClaim r = queue_claim(dir, text, err, sizeof err);
        if (r == QUEUE_CLAIM_WON) {
            requeue(d, j, "its start was interrupted before a supervisor claimed it");
            return;
        }
        if (r == QUEUE_CLAIM_ERROR || !queue_read_claim(dir, who, sizeof who, &cp, &cs)) {
            char msg[400];
            snprintf(msg, sizeof msg, "%s; its claim cannot be settled: %s", why, err);
            mark_lost(d, j, msg);
            return;
        }
    }
    if (!strcmp(who, "daemon")) {
        requeue(d, j, "its start was interrupted before a supervisor claimed it");
        return;
    }
    if (queue_proc_alive(cp, cs)) { /* the supervisor that claimed it lives: adopt it */
        j->sup_pid = cp, j->sup_start = cs;
        j->forked_here = false;
        return;
    }
    JsonValue *st = NULL;
    char p[NV_PATH_MAX];
    if (j->pgid <= 0 && queue_dir_file(p, sizeof p, dir, QUEUE_STARTED) && (st = queue_read_json(p))) {
        j->pid = (pid_t)json_get_int(st, "pid", 0);
        j->pgid = (pid_t)json_get_int(st, "pgid", 0);
        j->job_start = (uint64_t)json_get_num(st, "start", 0);
        json_free(st);
    }
    mark_lost(d, j, why);
}

static void supervise(Daemon *d) {
    for (int i = 0; i < d->njobs; i++) {
        QJob *j = &d->jobs[i];
        if (!state_active(j->state)) continue;
        char dir[NV_PATH_MAX], p[NV_PATH_MAX];
        if (!job_dir(d, j, j->attempt, dir, sizeof dir)) continue;
        JsonValue *res = queue_dir_file(p, sizeof p, dir, QUEUE_RESULT) ? queue_read_json(p) : NULL;
        if (res) {
            finalize(d, j, res);
            json_free(res);
            continue;
        }
        if (j->pid <= 0) {
            JsonValue *st = queue_dir_file(p, sizeof p, dir, QUEUE_STARTED) ? queue_read_json(p) : NULL;
            if (st) {
                j->pid = (pid_t)json_get_int(st, "pid", 0);
                j->pgid = (pid_t)json_get_int(st, "pgid", 0);
                j->job_start = (uint64_t)json_get_num(st, "start", 0);
                if (j->state == QS_STARTING) j->state = QS_RUNNING;
                json_free(j->env), j->env = NULL; /* claimed, so never started again: its environment leaves the disk */
                d->dirty = true;
                json_free(st);
            }
        }
        if (j->sup_pid > 0 && queue_proc_alive(j->sup_pid, j->sup_start)) continue;
        if (j->sup_pid <= 0 && j->started_at > 0 && queue_now() - j->started_at < 10) continue; /* identity not known yet */
        res = queue_dir_file(p, sizeof p, dir, QUEUE_RESULT) ? queue_read_json(p) : NULL; /* it may have written and exited since */
        if (res) {
            finalize(d, j, res);
            json_free(res);
            continue;
        }
        char why[300];
        if (j->sup_status >= 0)
            snprintf(why, sizeof why, "its supervisor (pid %ld) exited with status %d without a result", (long)j->sup_pid,
                     WIFEXITED(j->sup_status) ? WEXITSTATUS(j->sup_status) : 128 + WTERMSIG(j->sup_status));
        else snprintf(why, sizeof why, "its supervisor (pid %ld) ended without a result", (long)j->sup_pid);
        pid_t before = j->sup_pid;
        resolve_without_supervisor(d, j, dir, why);
        if (state_active(j->state) && j->sup_pid != before) d->dirty = true;
    }
}

static void reap(Daemon *d) {
    int st;
    pid_t p;
    while ((p = waitpid(-1, &st, WNOHANG)) > 0) {
        for (int i = 0; i < d->njobs; i++) {
            QJob *j = &d->jobs[i];
            if (j->forked_here && j->sup_pid == p) j->sup_status = st;
            if (j->sweep_pid == p) j->sweep_pid = 0, d->resched = true;
        }
    }
}

/* after a restart: every job the journal had starting or running is adopted, finished, queued again or lost */
static void recover(Daemon *d) {
    for (int i = 0; i < d->njobs; i++) {
        QJob *j = &d->jobs[i];
        j->forked_here = false;
        if (!state_active(j->state)) continue;
        char dir[NV_PATH_MAX], p[NV_PATH_MAX];
        if (!job_dir(d, j, j->attempt, dir, sizeof dir)) continue;
        JsonValue *res = queue_dir_file(p, sizeof p, dir, QUEUE_RESULT) ? queue_read_json(p) : NULL;
        if (res) {
            finalize(d, j, res);
            json_free(res);
            continue;
        }
        char who[32];
        pid_t cp = 0;
        uint64_t cs = 0;
        if (queue_read_claim(dir, who, sizeof who, &cp, &cs) && !strcmp(who, "supervisor") && queue_proc_alive(cp, cs)) {
            j->sup_pid = cp, j->sup_start = cs;
            j->readopted = true;
            JsonValue *st = queue_dir_file(p, sizeof p, dir, QUEUE_STARTED) ? queue_read_json(p) : NULL;
            if (st) {
                j->pid = (pid_t)json_get_int(st, "pid", 0);
                j->pgid = (pid_t)json_get_int(st, "pgid", 0);
                j->job_start = (uint64_t)json_get_num(st, "start", 0);
                j->state = QS_RUNNING;
                json_free(st);
            }
            queue_logf("job %lld (%s) re-adopted: supervisor pid %ld is alive (start time checked)", j->id, j->name, (long)cp);
            d->dirty = true;
            continue;
        }
        char why[300];
        snprintf(why, sizeof why, "the daemon restarted and its supervisor (pid %ld) was no longer alive, without a result", (long)(cp > 0 ? cp : j->sup_pid));
        resolve_without_supervisor(d, j, dir, why);
        if (state_active(j->state)) j->readopted = true; /* adopted through the claim */
        d->dirty = true;
    }
}

/* ---- starting a job ------------------------------------------------------------------------------------------------ */

static bool start_job(Daemon *d, QJob *j, int decision) {
    char dir[NV_PATH_MAX], spec_path[NV_PATH_MAX], slog[NV_PATH_MAX], err[400];
    for (int tries = 0;; tries++) { /* an attempt directory is never reused */
        if (!job_dir(d, j, j->attempt, dir, sizeof dir) || tries > 1000) return false;
        if (mkdir(dir, 0700) == 0) break;
        if (errno != EEXIST) {
            queue_logf("job %lld: cannot create %s: %s", j->id, dir, strerror(errno));
            return false;
        }
        j->attempt++;
    }
    JsonValue *spec = json_object();
    json_set_int(spec, "id", j->id);
    json_set_int(spec, "attempt", j->attempt);
    json_set_string(spec, "name", j->name);
    json_set(spec, "argv", json_clone(j->argv));
    json_set_string(spec, "cwd", j->cwd);
    if (j->env) json_set(spec, "env", json_clone(j->env));
    json_set_string(spec, "env_mode", j->env_replace ? "replace" : "add");
    json_set_string(spec, "log", j->log);
    json_set_string(spec, "marker", j->marker);
    json_set_int(spec, "cores", j->cores);
    json_set_number(spec, "grace_s", j->grace_s);
    if (j->timeout_s > 0) json_set_number(spec, "timeout_s", j->timeout_s);
    bool ok = queue_dir_file(spec_path, sizeof spec_path, dir, QUEUE_SPEC) && queue_write_json(spec_path, spec, false, err, sizeof err);
    json_free(spec);
    if (!ok) {
        queue_logf("job %lld: %s", j->id, err);
        remove_tree_files(dir);
        return false;
    }
    /* write-ahead: the journal says starting before any supervisor exists */
    QJob before = *j;
    j->state = QS_STARTING;
    j->started_at = queue_now();
    j->start_index = ++d->next_start;
    j->sup_pid = j->pid = j->pgid = 0;
    j->sup_start = j->job_start = 0;
    j->sup_status = -1;
    if (decision == QUEUE_START_BACKFILL) snprintf(j->start_reason, sizeof j->start_reason, "backfill: it cannot delay the planned start of any job ahead of it");
    else snprintf(j->start_reason, sizeof j->start_reason, "in order");
    if (!journal_write(d, err, sizeof err)) {
        queue_logf("job %lld not started: %s", j->id, err);
        *j = before;
        d->next_start--;
        remove_tree_files(dir);
        d->dirty = true;
        return false;
    }
    char *args[] = {d->cfg.self_exe, "--supervise", dir, NULL};
    queue_dir_file(slog, sizeof slog, dir, QUEUE_SUPERVISOR_LOG);
    pid_t pid = fork();
    if (pid == 0) { /* only async-signal-safe calls until exec */
        setsid();
        signal(SIGPIPE, SIG_DFL);
        sigset_t none;
        sigemptyset(&none);
        sigprocmask(SIG_SETMASK, &none, NULL);
        int nul = open("/dev/null", O_RDONLY);
        if (nul >= 0 && nul != 0) dup2(nul, 0), close(nul);
        int lf = open(slog, O_WRONLY | O_CREAT | O_APPEND, 0600);
        if (lf >= 0) {
            dup2(lf, 1), dup2(lf, 2);
            if (lf > 2) close(lf);
        }
        execv(args[0], args);
        _exit(127);
    }
    if (pid < 0) { /* no supervisor exists, so nothing can have run: back to the queue */
        queue_logf("job %lld not started: fork: %s", j->id, strerror(errno));
        *j = before;
        j->attempt++;
        d->dirty = true;
        return false;
    }
    j->sup_pid = pid;
    j->sup_start = queue_proc_start(pid);
    j->forked_here = true;
    d->dirty = true;
    queue_logf("job %lld (%s, %s, %d cores, %.0f MB, estimate %.0f s) started %s, supervisor pid %ld", j->id, j->name, queue_class_name(j->cls), j->cores,
               j->memory_mb, j->estimate_s, j->start_reason, (long)pid);
    return true;
}

static void schedule(Daemon *d) {
    int n = d->njobs;
    QueueSchedJob *sj = calloc((size_t)(n > 0 ? n : 1), sizeof *sj);
    int *map = calloc((size_t)(n > 0 ? n : 1), sizeof *map), m = 0;
    if (!sj || !map) {
        free(sj), free(map);
        return;
    }
    double now = queue_now();
    for (int i = 0; i < n; i++) {
        QJob *j = &d->jobs[i];
        bool charged = state_active(j->state) || j->sweep_pid > 0;
        if (!charged && j->state != QS_QUEUED) continue;
        sj[m] = (QueueSchedJob){j->cls, j->seq, j->cores, j->memory_mb, j->estimate_s, charged, j->started_at > 0 ? j->started_at : now, 0, 0, NAN};
        if (j->sweep_pid > 0) sj[m].estimate_s = j->grace_s + 5, sj[m].started_at = j->finished_at;
        map[m++] = i;
    }
    QueueSchedParams p = {d->budget, now, queue_window_open(d->budget.window_from, d->budget.window_to, now), d->cfg.default_estimate_s, 60};
    queue_schedule(&p, sj, m);
    for (int k = 0; k < m; k++) {
        QJob *j = &d->jobs[map[k]];
        if (j->state == QS_QUEUED) j->why = sj[k].why, j->reserved_at = sj[k].reserved_at;
    }
    /* start in the order of the plan: by class, then by submission */
    for (;;) {
        int best = -1;
        for (int k = 0; k < m; k++) {
            if (sj[k].decision == QUEUE_START_NO) continue;
            if (best < 0 || sj[k].cls < sj[best].cls || (sj[k].cls == sj[best].cls && sj[k].seq < sj[best].seq)) best = k;
        }
        if (best < 0) break;
        int decision = sj[best].decision;
        sj[best].decision = QUEUE_START_NO;
        QJob *j = &d->jobs[map[best]];
        j->why = QUEUE_WAIT_NONE;
        j->reserved_at = NAN;
        if (!start_job(d, j, decision)) break; /* the rest waits for the next pass */
    }
    free(sj), free(map);
    d->last_sched = queue_monotonic();
    d->resched = false;
}

/* ---- the protocol ------------------------------------------------------------------------------------------------- */

static JsonValue *rpc_error(const JsonValue *id, NvErr code, const char *hint, const char *fmt, ...) __attribute__((format(printf, 4, 5)));
static JsonValue *rpc_error(const JsonValue *id, NvErr code, const char *hint, const char *fmt, ...) {
    char msg[800];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof msg, fmt, ap);
    va_end(ap);
    JsonValue *r = json_object();
    json_set_string(r, "jsonrpc", "2.0");
    json_set(r, "id", id ? json_clone(id) : json_null());
    JsonValue *e = json_set_object(r, "error");
    json_set_int(e, "code", nv_err_rpc_code(code));
    json_set_string(e, "message", msg);
    JsonValue *data = json_set_object(e, "data");
    json_set_string(data, "error_code", nv_err_name(code));
    if (hint) json_set_string(data, "hint", hint);
    return r;
}

static JsonValue *rpc_result(const JsonValue *id, JsonValue *result) {
    JsonValue *r = json_object();
    json_set_string(r, "jsonrpc", "2.0");
    json_set(r, "id", json_clone(id));
    json_set(r, "result", result ? result : json_object());
    return r;
}

/* NULL when every key of params is allowed, else the first that is not */
static const char *unknown_key(const JsonValue *params, const char *const *allowed) {
    for (size_t i = 0; i < json_len(params); i++) {
        const char *k = json_key_at(params, i);
        bool ok = false;
        for (int a = 0; allowed[a] && !ok; a++) ok = !strcmp(k, allowed[a]);
        if (!ok) return k;
    }
    return NULL;
}

/* a positive number at key (absent: def); false when present and not a number in (lo, hi] */
static bool get_positive(const JsonValue *p, const char *key, double lo, double hi, double *out) {
    const JsonValue *v = json_get(p, key);
    if (!v || v->type == JSON_NULL) return true;
    if (v->type != JSON_NUMBER || !(v->u.number > lo) || v->u.number > hi) return false;
    *out = v->u.number;
    return true;
}

static JsonValue *hello(const Daemon *d, const JsonValue *id) {
    JsonValue *o = json_object();
    json_set_string(o, "protocol", QUEUE_PROTOCOL_NAME);
    json_set_int(o, "protocol_version", QUEUE_PROTOCOL_VERSION);
    json_set_string(o, "server", "openphysics-queue");
    json_set_string(o, "server_version", QUEUE_VERSION);
    json_set_int(o, "pid", getpid());
    json_set_string(o, "state_dir", d->cfg.state_dir);
    json_set_string(o, "socket", d->cfg.socket_path);
    json_set(o, "budget", budget_json(d));
    JsonValue *m = json_set_array(o, "methods");
    static const char *METHODS[] = {"hello", "ping", "queue.submit", "queue.status", "queue.cancel", "queue.wait", "queue.budget", "queue.estimate", NULL};
    for (int i = 0; METHODS[i]; i++) json_push(m, json_string(METHODS[i]));
    return rpc_result(id, o);
}

static bool valid_env(const JsonValue *env, char *err, size_t errlen) {
    if (env->type != JSON_OBJECT) {
        snprintf(err, errlen, "env must be an object of strings");
        return false;
    }
    for (size_t i = 0; i < json_len(env); i++) {
        const char *k = json_key_at(env, i);
        if (!k[0] || strchr(k, '=') || json_value_at(env, i)->type != JSON_STRING) {
            snprintf(err, errlen, "env entry '%s': a name without '=' and a string value are needed", k);
            return false;
        }
    }
    return true;
}

static JsonValue *submit(Daemon *d, const JsonValue *id, const JsonValue *p) {
    static const char *const KEYS[] = {"argv", "name", "cwd", "env", "env_mode", "log", "cores", "memory_mb", "estimate_s", "timeout_s", "grace_s", "priority", "client", "fem",
                                       "idempotency_key", NULL};
    const char *bad = unknown_key(p, KEYS);
    if (bad) return rpc_error(id, NV_ERR_INVALID_PARAMS, "queue.submit takes argv, name, cwd, env, env_mode, log, cores, memory_mb, estimate_s, timeout_s, grace_s, priority, client, fem, idempotency_key", "unknown parameter '%s'", bad);
    const char *idem = json_get_str(p, "idempotency_key", NULL);
    if (idem && (!idem[0] || strlen(idem) >= sizeof ((QJob *)0)->idem)) return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "idempotency_key must hold 1 to 127 characters");
    for (int i = 0; idem && i < d->njobs; i++)
        if (!strcmp(d->jobs[i].idem, idem)) {
            JsonValue *r = json_object();
            json_set(r, "job", job_json(d, &d->jobs[i], false));
            json_set_bool(r, "replayed", true);
            return rpc_result(id, r);
        }
    const JsonValue *argv = json_get(p, "argv");
    if (!argv || argv->type != JSON_ARRAY || json_len(argv) == 0 || json_len(argv) > 4096)
        return rpc_error(id, NV_ERR_INVALID_PARAMS, "argv is the command and its arguments, e.g. [\"python3\", \"run.py\"]", "argv must be an array of 1 to 4096 strings");
    for (size_t i = 0; i < json_len(argv); i++)
        if (json_at(argv, i)->type != JSON_STRING || (i == 0 && !json_str(json_at(argv, 0))[0]))
            return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "argv[%zu] must be a string (argv[0] not empty)", i);
    int cls = QUEUE_SESSION;
    if (json_get(p, "priority") && (cls = queue_class_parse(json_get_str(p, "priority", ""))) < 0)
        return rpc_error(id, NV_ERR_INVALID_PARAMS, "interactive, session or overnight", "unknown priority class '%s'", json_get_str(p, "priority", "?"));
    const JsonValue *cv = json_get(p, "cores");
    long long cores = 1;
    if (cv && (!json_is_integer(cv) || (cores = (long long)cv->u.number) < 1 || cores > 1024))
        return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "cores must be an integer from 1 to 1024");
    double mem = 0, est = 0, tmo = 0, grace = d->cfg.grace_s;
    if (!get_positive(p, "memory_mb", 0, 1e8, &mem)) return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "memory_mb must be a positive number of megabytes");
    if (!get_positive(p, "estimate_s", 0, 1e8, &est)) return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "estimate_s must be a positive number of seconds");
    if (!get_positive(p, "timeout_s", 0, 1e8, &tmo)) return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "timeout_s must be a positive number of seconds");
    const JsonValue *gv = json_get(p, "grace_s");
    if (gv && (gv->type != JSON_NUMBER || gv->u.number < 0 || gv->u.number > 3600)) return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "grace_s must be from 0 to 3600 seconds");
    if (gv) grace = gv->u.number;
    char basis[300] = "";
    QJob j;
    memset(&j, 0, sizeof j);
    const JsonValue *fem = json_get(p, "fem");
    if (fem) {
        QueueFem f;
        char err[300];
        if (!queue_fem_from_json(fem, &f, err, sizeof err)) return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "fem: %s", err);
        j.fem = queue_fem_json(&f);
        if (mem <= 0 || est <= 0) {
            if (!(f.cores > 0)) f.cores = (double)cores; /* the threads it will run, for the slowdown of a crowded machine */
            JsonValue *e = queue_estimate(d->cfg.state_dir, &f, d->roots, d->nroots, err, sizeof err);
            if (!e) {
                json_free(j.fem);
                return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "fem: %s", err);
            }
            if (mem <= 0) mem = ceil(1.2 * json_get_num(e, "memory_mb", 1024)); /* a fifth more than the estimate: estimates are within a factor */
            if (est <= 0) est = json_get_num(e, "wall_s", 0);
            snprintf(basis, sizeof basis, "memory 1.2 x %.0f MB and time %.0f s estimated: %s", json_get_num(e, "memory_mb", 0), json_get_num(e, "wall_s", 0),
                     json_get_str(e, "basis", ""));
            json_free(e);
        }
    }
    if (mem <= 0) {
        mem = 1024;
        snprintf(basis + strlen(basis), sizeof basis - strlen(basis), "%smemory not declared: 1024 MB assumed", basis[0] ? "; " : "");
    }
    if (cores > d->budget.cores || mem > d->budget.memory_mb + QEPS) {
        json_free(j.fem);
        return rpc_error(id, NV_ERR_RESOURCE_LIMIT, "declare less, or raise the budget with queue.budget", "the job asks for %lld cores and %.0f MB; the whole budget is %d cores and %.0f MB",
                         cores, mem, d->budget.cores, d->budget.memory_mb);
    }
    const char *cwd = json_get_str(p, "cwd", getenv("HOME") ? getenv("HOME") : "/");
    if (cwd[0] != '/' || !path_is_dir(cwd) || strlen(cwd) >= sizeof j.cwd) {
        json_free(j.fem);
        return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "cwd must be an existing directory given by its absolute path ('%s')", cwd);
    }
    const JsonValue *env = json_get(p, "env");
    char err[300];
    if (env && !valid_env(env, err, sizeof err)) {
        json_free(j.fem);
        return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "%s", err);
    }
    const char *mode = json_get_str(p, "env_mode", "add");
    if (strcmp(mode, "add") != 0 && strcmp(mode, "replace") != 0) {
        json_free(j.fem);
        return rpc_error(id, NV_ERR_INVALID_PARAMS, "add: these variables over the daemon's environment; replace: exactly these", "env_mode must be add or replace");
    }
    const char *log = json_get_str(p, "log", NULL);
    if (log && (log[0] != '/' || strlen(log) >= sizeof j.log)) {
        json_free(j.fem);
        return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "log must be an absolute path");
    }
    const char *name = json_get_str(p, "name", NULL);
    j.id = d->next_id;
    j.seq = d->next_seq;
    j.attempt = 1;
    j.cls = cls;
    j.state = QS_QUEUED;
    snprintf(j.name, sizeof j.name, "%s", name && name[0] ? name : path_basename(json_str(json_at(argv, 0))));
    snprintf(j.client, sizeof j.client, "%s", json_get_str(p, "client", "unnamed client"));
    if (idem) snprintf(j.idem, sizeof j.idem, "%s", idem);
    net_random_hex(j.marker, 16);
    j.argv = json_clone(argv);
    j.env = env ? json_clone(env) : NULL;
    j.env_replace = !strcmp(mode, "replace");
    snprintf(j.cwd, sizeof j.cwd, "%s", cwd);
    if (log) snprintf(j.log, sizeof j.log, "%s", log);
    else snprintf(j.log, sizeof j.log, "%s/%lld.log", d->logs_dir, j.id), j.default_log = true;
    j.cores = (int)cores;
    j.memory_mb = mem;
    j.estimate_s = est;
    j.timeout_s = tmo;
    j.grace_s = grace;
    snprintf(j.basis, sizeof j.basis, "%s", basis);
    j.submitted_at = queue_now();
    j.exit_code = -1;
    j.sup_status = -1;
    j.reserved_at = NAN;
    if (!add_job(d, &j)) {
        job_free(&j);
        return rpc_error(id, NV_ERR_RESOURCE_LIMIT, NULL, "out of memory");
    }
    d->next_id++, d->next_seq++;
    if (!journal_write(d, err, sizeof err)) { /* not on disk, not accepted */
        job_free(&d->jobs[--d->njobs]);
        d->next_id--, d->next_seq--;
        return rpc_error(id, NV_ERR_IO, "check the disk and the state directory", "the job was not accepted: %s", err);
    }
    QJob *nj = &d->jobs[d->njobs - 1];
    queue_logf("job %lld (%s) submitted by %s: %s, %d cores, %.0f MB, estimate %.0f s", nj->id, nj->name, nj->client, queue_class_name(nj->cls), nj->cores, nj->memory_mb,
               nj->estimate_s);
    d->resched = true;
    schedule(d); /* a job that can start, starts before the reply */
    JsonValue *r = json_object();
    json_set(r, "job", job_json(d, find_job(d, j.id), false));
    return rpc_result(id, r);
}

static JsonValue *status(Daemon *d, const JsonValue *id, const JsonValue *p) {
    static const char *const KEYS[] = {"id", "all", "limit", NULL};
    const char *bad = unknown_key(p, KEYS);
    if (bad) return rpc_error(id, NV_ERR_INVALID_PARAMS, "queue.status takes id, all, limit", "unknown parameter '%s'", bad);
    JsonValue *r = json_object();
    json_set(r, "budget", budget_json(d));
    json_set(r, "usage", usage_json(d));
    set_time(r, "now", queue_now());
    const JsonValue *jid = json_get(p, "id");
    if (jid) {
        QJob *j = json_is_integer(jid) ? find_job(d, (long long)jid->u.number) : NULL;
        if (!j) {
            json_free(r);
            return rpc_error(id, NV_ERR_NOT_FOUND, "queue.status without id lists the jobs", "no job %s", json_is_integer(jid) ? "with that id" : "(id must be an integer)");
        }
        json_set(r, "job", job_json(d, j, false));
        return rpc_result(id, r);
    }
    bool all = json_get_bool(p, "all", false);
    long long limit = json_get_int(p, "limit", 20);
    /* waiting and running jobs, then the most recently finished ones */
    JsonValue *arr = json_set_array(r, "jobs");
    for (int i = 0; i < d->njobs; i++)
        if (!state_final(d->jobs[i].state)) json_push(arr, job_json(d, &d->jobs[i], false));
    int nfinal = 0;
    for (int i = 0; i < d->njobs; i++) nfinal += state_final(d->jobs[i].state);
    double cut = -INFINITY;
    if (!all && nfinal > limit) { /* the finish time of the limit-th newest */
        double *t = malloc((size_t)nfinal * sizeof *t);
        int k = 0;
        for (int i = 0; t && i < d->njobs; i++)
            if (state_final(d->jobs[i].state)) t[k++] = d->jobs[i].finished_at;
        for (int a = 1; t && a < k; a++) {
            double v = t[a];
            int b = a;
            while (b > 0 && t[b - 1] < v) t[b] = t[b - 1], b--;
            t[b] = v;
        }
        cut = t && limit > 0 ? t[limit - 1] : INFINITY;
        free(t);
    }
    for (int i = 0; i < d->njobs; i++)
        if (state_final(d->jobs[i].state) && d->jobs[i].finished_at >= cut) json_push(arr, job_json(d, &d->jobs[i], false));
    json_set_int(r, "finished_not_listed", all || nfinal <= limit ? 0 : nfinal - limit);
    return rpc_result(id, r);
}

static JsonValue *cancel(Daemon *d, const JsonValue *id, const JsonValue *p) {
    static const char *const KEYS[] = {"id", "grace_s", NULL};
    const char *bad = unknown_key(p, KEYS);
    if (bad) return rpc_error(id, NV_ERR_INVALID_PARAMS, "queue.cancel takes id and grace_s", "unknown parameter '%s'", bad);
    const JsonValue *jid = json_get(p, "id");
    QJob *j = json_is_integer(jid) ? find_job(d, (long long)jid->u.number) : NULL;
    if (!j) return rpc_error(id, NV_ERR_NOT_FOUND, NULL, "no such job");
    const JsonValue *gv = json_get(p, "grace_s");
    if (gv && (gv->type != JSON_NUMBER || gv->u.number < 0 || gv->u.number > 3600)) return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "grace_s must be from 0 to 3600 seconds");
    double grace = gv ? gv->u.number : j->grace_s;
    char err[400];
    if (j->state == QS_QUEUED) {
        QJob before = *j;
        j->state = QS_CANCELLED;
        j->finished_at = queue_now();
        snprintf(j->note, sizeof j->note, "cancelled before it started");
        if (!journal_write(d, err, sizeof err)) {
            *j = before;
            return rpc_error(id, NV_ERR_IO, NULL, "the cancellation was not recorded: %s", err);
        }
        json_free(j->env), j->env = NULL;
        d->resched = true;
        queue_logf("job %lld (%s) cancelled before it started", j->id, j->name);
    } else if (state_active(j->state) && !j->cancel_requested) {
        char dir[NV_PATH_MAX], path[NV_PATH_MAX];
        JsonValue *c = json_object();
        json_set_number(c, "grace_s", grace);
        set_time(c, "requested", queue_now());
        bool ok = job_dir(d, j, j->attempt, dir, sizeof dir) && queue_dir_file(path, sizeof path, dir, QUEUE_CANCEL) && queue_write_json(path, c, false, err, sizeof err);
        json_free(c);
        if (!ok) return rpc_error(id, NV_ERR_IO, NULL, "the cancellation was not delivered: %s", err);
        j->cancel_requested = true;
        j->cancel_requested_at = queue_now();
        if (j->sup_pid > 0 && queue_proc_alive(j->sup_pid, j->sup_start)) kill(j->sup_pid, SIGUSR1); /* wakes it; it polls the file anyway */
        d->dirty = true;
        queue_logf("job %lld (%s): cancel requested, grace %.1f s", j->id, j->name, grace);
    }
    JsonValue *r = json_object();
    json_set(r, "job", job_json(d, j, false));
    return rpc_result(id, r);
}

static JsonValue *budget(Daemon *d, const JsonValue *id, const JsonValue *p) {
    static const char *const KEYS[] = {"cores", "memory_mb", "overnight_window", NULL};
    const char *bad = unknown_key(p, KEYS);
    if (bad) return rpc_error(id, NV_ERR_INVALID_PARAMS, "queue.budget takes cores, memory_mb, overnight_window", "unknown parameter '%s'", bad);
    QueueBudget b = d->budget;
    const JsonValue *cv = json_get(p, "cores");
    if (cv && (!json_is_integer(cv) || cv->u.number < 1 || cv->u.number > 1024)) return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "cores must be an integer from 1 to 1024");
    if (cv) b.cores = (int)cv->u.number;
    if (!get_positive(p, "memory_mb", 0, 1e8, &b.memory_mb)) return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "memory_mb must be a positive number of megabytes");
    const char *w = json_get_str(p, "overnight_window", NULL);
    if (json_get(p, "overnight_window") && (!w || !queue_window_parse(w, &b.window_from, &b.window_to)))
        return rpc_error(id, NV_ERR_INVALID_PARAMS, "for example \"22:00-07:00\", or \"none\"", "overnight_window must be HH:MM-HH:MM or none");
    if (json_len(p) > 0) {
        QueueBudget before = d->budget;
        char err[400];
        d->budget = b;
        if (!journal_write(d, err, sizeof err)) {
            d->budget = before;
            return rpc_error(id, NV_ERR_IO, NULL, "the budget was not recorded: %s", err);
        }
        char wt[32];
        queue_window_format(b.window_from, b.window_to, wt, sizeof wt);
        queue_logf("budget set: %d cores, %.0f MB, overnight window %s", b.cores, b.memory_mb, wt);
        d->resched = true;
        schedule(d);
    }
    JsonValue *r = json_object();
    json_set(r, "budget", budget_json(d));
    json_set(r, "usage", usage_json(d));
    int c, rn, q;
    double m;
    usage_now(d, &c, &m, &rn, &q);
    if (c > d->budget.cores || m > d->budget.memory_mb + QEPS)
        json_set_string(r, "note", "the running jobs hold more than the new budget: they keep running, and nothing starts until their use falls under it");
    return rpc_result(id, r);
}

static JsonValue *estimate(Daemon *d, const JsonValue *id, const JsonValue *p) {
    QueueFem f;
    char err[300];
    if (!queue_fem_from_json(p, &f, err, sizeof err)) return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "%s", err);
    JsonValue *e = queue_estimate(d->cfg.state_dir, &f, d->roots, d->nroots, err, sizeof err);
    if (!e) return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "%s", err);
    return rpc_result(id, e);
}

static JsonValue *wait_reply(const Daemon *d, const JsonValue *rid, const QJob *j) {
    JsonValue *r = json_object();
    json_set(r, "job", job_json(d, j, false));
    json_set_bool(r, "done", state_final(j->state));
    return rpc_result(rid, r);
}

static bool send_line(int fd, const JsonValue *v) {
    size_t n;
    char *t = json_dump(v, 0, &n, NULL);
    char *line = t ? realloc(t, n + 1) : NULL;
    if (!line) {
        free(t);
        return false;
    }
    line[n] = '\n';
    bool ok = net_write_all(fd, line, n + 1, 2000);
    free(line);
    return ok;
}

/* the reply, or NULL when it is deferred (queue.wait) or there is none (a notification) */
static JsonValue *handle(Daemon *d, int fd, const JsonValue *msg) {
    if (msg->type != JSON_OBJECT) return rpc_error(NULL, NV_ERR_INVALID_REQUEST, "send one JSON object per line", "a message must be a JSON object");
    const JsonValue *id = json_get(msg, "id");
    if (id && !(id->type == JSON_STRING || json_is_integer(id))) return rpc_error(NULL, NV_ERR_INVALID_REQUEST, NULL, "id must be a string or an integer");
    if (strcmp(json_get_str(msg, "jsonrpc", ""), "2.0") != 0) return rpc_error(id, NV_ERR_INVALID_REQUEST, NULL, "jsonrpc must be \"2.0\"");
    const char *method = json_get_str(msg, "method", NULL);
    if (!method) return json_get(msg, "result") || json_get(msg, "error") ? NULL : rpc_error(id, NV_ERR_INVALID_REQUEST, NULL, "missing method");
    if (!id) return NULL;
    const JsonValue *params = json_get(msg, "params");
    JsonValue *empty = NULL;
    if (params && params->type == JSON_NULL) params = NULL;
    if (params && params->type != JSON_OBJECT) return rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "params must be an object");
    if (!params) params = empty = json_object();
    JsonValue *r = NULL;
    if (!strcmp(method, "hello")) r = hello(d, id);
    else if (!strcmp(method, "ping")) r = rpc_result(id, json_object());
    else if (!strcmp(method, "queue.submit")) r = submit(d, id, params);
    else if (!strcmp(method, "queue.status")) r = status(d, id, params);
    else if (!strcmp(method, "queue.cancel")) r = cancel(d, id, params);
    else if (!strcmp(method, "queue.budget")) r = budget(d, id, params);
    else if (!strcmp(method, "queue.estimate")) r = estimate(d, id, params);
    else if (!strcmp(method, "queue.wait")) {
        static const char *const KEYS[] = {"id", "timeout_s", NULL};
        const char *bad = unknown_key(params, KEYS);
        const JsonValue *jid = json_get(params, "id"), *tv = json_get(params, "timeout_s");
        QJob *j = json_is_integer(jid) ? find_job(d, (long long)jid->u.number) : NULL;
        double tmo = tv && tv->type == JSON_NUMBER ? tv->u.number : 30;
        if (bad) r = rpc_error(id, NV_ERR_INVALID_PARAMS, "queue.wait takes id and timeout_s", "unknown parameter '%s'", bad);
        else if (!j) r = rpc_error(id, NV_ERR_NOT_FOUND, NULL, "no such job");
        else if ((tv && tv->type != JSON_NUMBER) || tmo < 0 || tmo > 3600) r = rpc_error(id, NV_ERR_INVALID_PARAMS, NULL, "timeout_s must be from 0 to 3600 seconds");
        else if (state_final(j->state) || tmo == 0) r = wait_reply(d, id, j);
        else if (d->nw == QMAX_WAITERS) r = rpc_error(id, NV_ERR_BUSY, "retry in a moment", "too many waiting clients");
        else d->w[d->nw++] = (QWaiter){fd, json_clone(id), j->id, queue_monotonic() + tmo};
    } else r = rpc_error(id, NV_ERR_UNKNOWN_OPERATION, "hello lists the methods", "method not found: %s", method);
    json_free(empty);
    return r;
}

static void drop_client(Daemon *d, int k) {
    int fd = d->cl[k].fd;
    for (int i = 0; i < d->nw;)
        if (d->w[i].fd == fd) json_free(d->w[i].rid), d->w[i] = d->w[--d->nw];
        else i++;
    close(fd);
    line_reader_free(&d->cl[k].rd);
    d->cl[k] = d->cl[--d->ncl];
}

static void serve_waiters(Daemon *d) {
    double now = queue_monotonic();
    for (int i = 0; i < d->nw;) {
        QWaiter *w = &d->w[i];
        QJob *j = find_job(d, w->job);
        if (j && !state_final(j->state) && now < w->deadline) {
            i++;
            continue;
        }
        JsonValue *r = j ? wait_reply(d, w->rid, j) : rpc_error(w->rid, NV_ERR_NOT_FOUND, NULL, "the job left the journal while it was awaited");
        int fd = w->fd;
        json_free(w->rid);
        d->w[i] = d->w[--d->nw];
        bool ok = send_line(fd, r);
        json_free(r);
        if (!ok)
            for (int k = 0; k < d->ncl; k++)
                if (d->cl[k].fd == fd) {
                    drop_client(d, k);
                    break;
                }
    }
}

/* returns false when the client must be dropped */
static bool read_client(Daemon *d, int k) {
    QClient *c = &d->cl[k];
    c->last = queue_monotonic();
    for (;;) {
        char *line;
        size_t n;
        int r = line_reader_next(&c->rd, 0, &line, &n);
        if (r == 0) return true;
        if (r == -1) return false;
        JsonValue *resp;
        if (r == -2) {
            resp = rpc_error(NULL, NV_ERR_RESOURCE_LIMIT, NULL, "message larger than 1 MiB; closing the connection");
            send_line(c->fd, resp);
            json_free(resp);
            return false;
        }
        size_t i = 0;
        while (i < n && (line[i] == ' ' || line[i] == '\t')) i++;
        if (i == n) continue;
        JsonLimits lim = {32, (size_t)1 << 20, 4096, (size_t)1 << 16};
        JsonError je;
        JsonValue *msg = json_parse(line, n, &lim, &je);
        if (!msg) resp = rpc_error(NULL, NV_ERR_INVALID_REQUEST, "send exactly one UTF-8 JSON object per line", "parse error: %s (byte %zu)", je.message, je.offset);
        else {
            resp = handle(d, c->fd, msg);
            json_free(msg);
        }
        if (resp) {
            bool ok = send_line(c->fd, resp);
            json_free(resp);
            if (!ok) return false;
        }
    }
}

/* ---- the listening socket (the same safety as the control socket: an owner-only directory, mode 0600, the peer's uid
 * checked, a regular file never replaced, a stale socket removed only when nothing answers on it) --------------------- */

static int listen_unix(const char *path, char *err, size_t errlen) {
    struct sockaddr_un addr;
    memset(&addr, 0, sizeof addr);
    addr.sun_family = AF_UNIX;
    if (strlen(path) >= sizeof addr.sun_path) {
        snprintf(err, errlen, "socket path too long (%zu bytes, limit %zu): %s", strlen(path), sizeof addr.sun_path - 1, path);
        return -1;
    }
    char dir[NV_PATH_MAX];
    snprintf(dir, sizeof dir, "%s", path);
    char *slash = strrchr(dir, '/');
    if (slash && slash != dir) {
        *slash = 0;
        if (!path_mkdirs(dir)) {
            snprintf(err, errlen, "cannot create %s: %s", dir, strerror(errno));
            return -1;
        }
        struct stat st;
        if (stat(dir, &st) != 0 || st.st_uid != getuid() || (st.st_mode & 022)) {
            snprintf(err, errlen, "refusing to listen in %s: it must be owned by you and not writable by group or others", dir);
            return -1;
        }
    }
    memcpy(addr.sun_path, path, strlen(path) + 1);
    struct stat st;
    if (lstat(path, &st) == 0) {
        if (!S_ISSOCK(st.st_mode)) {
            snprintf(err, errlen, "%s exists and is not a socket; refusing to replace it", path);
            return -1;
        }
        int probe = socket(AF_UNIX, SOCK_STREAM, 0);
        bool live = probe >= 0 && connect(probe, (struct sockaddr *)&addr, sizeof addr) == 0;
        if (probe >= 0) close(probe);
        if (live) {
            snprintf(err, errlen, "another openphysics-queue is already listening on %s", path);
            return -1;
        }
        unlink(path);
    }
    int fd = socket(AF_UNIX, SOCK_STREAM, 0);
    if (fd < 0) {
        snprintf(err, errlen, "socket: %s", strerror(errno));
        return -1;
    }
    net_set_cloexec(fd);
    mode_t old = umask(0177);
    int b = bind(fd, (struct sockaddr *)&addr, sizeof addr);
    umask(old);
    if (b != 0 || chmod(path, 0600) != 0 || listen(fd, 32) != 0) {
        snprintf(err, errlen, "cannot listen on %s: %s", path, strerror(errno));
        close(fd);
        return -1;
    }
    int fl = fcntl(fd, F_GETFL);
    if (fl >= 0) fcntl(fd, F_SETFL, fl | O_NONBLOCK);
    return fd;
}

static void accept_clients(Daemon *d) {
    for (;;) {
        int fd = accept(d->listen_fd, NULL, NULL);
        if (fd < 0) return;
        net_socket_setup(fd);
        if (!net_peer_is_same_user(fd)) {
            close(fd);
            continue;
        }
        if (d->ncl == QMAX_CLIENTS) {
            JsonValue *r = rpc_error(NULL, NV_ERR_BUSY, "close an idle connection and retry", "too many connections");
            send_line(fd, r);
            json_free(r);
            close(fd);
            continue;
        }
        d->cl[d->ncl].fd = fd;
        d->cl[d->ncl].last = queue_monotonic();
        line_reader_init(&d->cl[d->ncl].rd, fd, (size_t)1 << 20);
        d->ncl++;
    }
}

/* ---- the daemon ----------------------------------------------------------------------------------------------------- */

void queue_config_default(QueueConfig *c) {
    memset(c, 0, sizeof *c);
    queue_state_dir(NULL, c->state_dir, sizeof c->state_dir);
    queue_socket_path(NULL, c->state_dir, c->socket_path, sizeof c->socket_path);
    queue_budget_default(&c->budget);
    c->grace_s = 10;
    c->default_estimate_s = 3600;
    c->keep_finished = 300;
    /* the projects folder: ~/OpenPhysicsAI-Projects, or ~/NAVIER-Projects while only that one exists (paths.h) */
    if (op_projects_dir(c->history_roots[c->nhistory_roots], sizeof c->history_roots[0], NULL)) c->nhistory_roots++;
}

static bool private_dir(const char *dir, char *err, size_t errlen) {
    if (!path_mkdirs(dir)) {
        snprintf(err, errlen, "cannot create %s: %s", dir, strerror(errno));
        return false;
    }
    struct stat st;
    if (stat(dir, &st) != 0 || !S_ISDIR(st.st_mode) || st.st_uid != getuid()) {
        snprintf(err, errlen, "%s must be a directory owned by you", dir);
        return false;
    }
    if ((st.st_mode & 077) && chmod(dir, 0700) != 0) {
        snprintf(err, errlen, "cannot make %s private: %s", dir, strerror(errno));
        return false;
    }
    return true;
}

/* one daemon per state directory: a write lock that the kernel releases when the process ends, however it ends */
static int take_lock(const char *state_dir, char *err, size_t errlen) {
    char path[NV_PATH_MAX];
    queue_dir_file(path, sizeof path, state_dir, "daemon.lock");
    int fd = open(path, O_RDWR | O_CREAT | O_CLOEXEC, 0600);
    if (fd < 0) {
        snprintf(err, errlen, "cannot open %s: %s", path, strerror(errno));
        return -1;
    }
    struct flock fl;
    memset(&fl, 0, sizeof fl);
    fl.l_type = F_WRLCK;
    fl.l_whence = SEEK_SET;
    if (fcntl(fd, F_SETLK, &fl) != 0) {
        char held[32] = "";
        ssize_t k = pread(fd, held, sizeof held - 1, 0);
        if (k > 0) held[k] = 0, held[strcspn(held, "\n")] = 0;
        snprintf(err, errlen, "another openphysics-queue (pid %s) owns %s", held[0] ? held : "?", state_dir);
        close(fd);
        return -1;
    }
    char me[32];
    int n = snprintf(me, sizeof me, "%ld\n", (long)getpid());
    if (ftruncate(fd, 0) != 0 || pwrite(fd, me, (size_t)n, 0) != n) { /* only informative */
    }
    return fd;
}

int queue_daemon_main(const QueueConfig *cfg) {
    Daemon *d = calloc(1, sizeof *d);
    if (!d) return 1;
    d->cfg = *cfg;
    d->budget = cfg->budget;
    d->next_id = d->next_seq = 1;
    d->lock_fd = d->listen_fd = -1;
    for (int i = 0; i < cfg->nhistory_roots && i < 4; i++) d->roots[d->nroots++] = d->cfg.history_roots[i];
    char err[600];
    int code = 1;
    struct sigaction sa;
    memset(&sa, 0, sizeof sa);
    sa.sa_handler = on_stop;
    sigemptyset(&sa.sa_mask);
    sigaction(SIGTERM, &sa, NULL);
    sigaction(SIGINT, &sa, NULL);
    sigaction(SIGHUP, &sa, NULL);
    signal(SIGPIPE, SIG_IGN);
    queue_dir_file(d->journal, sizeof d->journal, d->cfg.state_dir, "journal.json");
    queue_dir_file(d->jobs_dir, sizeof d->jobs_dir, d->cfg.state_dir, "jobs");
    queue_dir_file(d->logs_dir, sizeof d->logs_dir, d->cfg.state_dir, "logs");
    if (!private_dir(d->cfg.state_dir, err, sizeof err) || !private_dir(d->jobs_dir, err, sizeof err) || !private_dir(d->logs_dir, err, sizeof err)) {
        queue_logf("%s", err);
        goto out;
    }
    if ((d->lock_fd = take_lock(d->cfg.state_dir, err, sizeof err)) < 0) {
        queue_logf("%s", err);
        code = 3;
        goto out;
    }
    if (!journal_load(d, err, sizeof err)) {
        queue_logf("%s", err);
        goto out;
    }
    if (d->budget.cores < 1 || !(d->budget.memory_mb > 0)) queue_budget_default(&d->budget);
    recover(d);
    if (!journal_write(d, err, sizeof err)) {
        queue_logf("%s", err);
        goto out;
    }
    if ((d->listen_fd = listen_unix(d->cfg.socket_path, err, sizeof err)) < 0) {
        queue_logf("%s", err);
        goto out;
    }
    {
        int c, r, q;
        double m;
        char w[32];
        usage_now(d, &c, &m, &r, &q);
        queue_window_format(d->budget.window_from, d->budget.window_to, w, sizeof w);
        queue_logf("openphysics-queue %s ready on %s (state %s): budget %d cores and %.0f MB, overnight window %s; %d running, %d queued", QUEUE_VERSION, d->cfg.socket_path,
                   d->cfg.state_dir, d->budget.cores, d->budget.memory_mb, w, r, q);
    }
    d->resched = true;
    while (!g_stop) {
        struct pollfd pf[1 + QMAX_CLIENTS];
        int np = 0;
        pf[np++] = (struct pollfd){d->listen_fd, POLLIN, 0};
        for (int k = 0; k < d->ncl; k++) pf[np++] = (struct pollfd){d->cl[k].fd, POLLIN, 0};
        int pr = poll(pf, (nfds_t)np, 100);
        if (pr > 0) {
            int ncl = d->ncl; /* clients accepted below are read in the next round */
            for (int k = ncl - 1; k >= 0; k--) {
                short re = pf[1 + k].revents;
                if (!re) continue;
                if ((re & (POLLIN | POLLHUP)) ? !read_client(d, k) : (re & (POLLERR | POLLNVAL)) != 0) drop_client(d, k);
            }
            if (pf[0].revents & POLLIN) accept_clients(d);
        }
        for (int k = d->ncl - 1; k >= 0; k--) { /* a silent client without a pending wait leaves after ten minutes */
            bool waiting = false;
            for (int i = 0; i < d->nw && !waiting; i++) waiting = d->w[i].fd == d->cl[k].fd;
            if (!waiting && queue_monotonic() - d->cl[k].last > 600) drop_client(d, k);
        }
        reap(d);
        supervise(d);
        if (d->resched || queue_monotonic() - d->last_sched >= 1.0) schedule(d);
        if (d->njobs) prune(d);
        serve_waiters(d);
        if (d->dirty && queue_monotonic() - d->last_journal_try >= 0.5 && !journal_write(d, err, sizeof err)) queue_logf("journal not written (retrying): %s", err);
    }
    queue_logf("stopping: the running jobs go on under their supervisors and are re-adopted at the next start");
    code = 0;
    for (int tries = 0; d->dirty && tries < 3; tries++)
        if (!journal_write(d, err, sizeof err)) queue_logf("journal not written: %s", err);
out:
    while (d->ncl) drop_client(d, d->ncl - 1);
    if (d->listen_fd >= 0) close(d->listen_fd), unlink(d->cfg.socket_path);
    if (d->lock_fd >= 0) close(d->lock_fd);
    for (int i = 0; i < d->njobs; i++) job_free(&d->jobs[i]);
    free(d->jobs);
    free(d);
    return code;
}
