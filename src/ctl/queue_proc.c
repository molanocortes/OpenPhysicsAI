/* queue_proc.c - openphysics-queue's processes (queue.h): who a process is (its id and its start time), the user's processes
 * at one instant, every process of one job, its memory, ending all of them, and the supervisor of one job attempt.
 *
 * A job's processes are found three ways, because each misses something: its process group (a process may leave it
 * with setsid or setpgid), the descendants the supervisor has seen, sampled every 100 ms (a process whose parent exits
 * is reparented to launchd and keeps nothing that names the job, unless it was seen before), and its marker in the
 * environment, OPENPHYSICS_QUEUE_JOB=<32 hex digits> (macOS does not show the environment of its own signed programs, such
 * as /bin/sleep). On Linux the supervisor is also a child subreaper, so orphans come back to it. */
#define _XOPEN_SOURCE 700
#define _DARWIN_C_SOURCE
#include "queue_internal.h"

#include "../core/paths.h"

#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <math.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>
#ifdef __APPLE__
#include <libproc.h>
#include <mach-o/dyld.h>
#include <sys/event.h>
#include <sys/proc_info.h>
#include <sys/sysctl.h>
#endif
#ifdef __linux__
#include <sys/prctl.h>
#endif

extern char **environ;

#define MB 1048576.0

/* ---- identity ----------------------------------------------------------------------------------------------------- */

#ifdef __linux__
/* fields of /proc/PID/stat after the command name: state, ppid, pgrp and starttime (field 22) */
static bool linux_stat(pid_t pid, char *state, pid_t *ppid, pid_t *pgrp, uint64_t *start) {
    char path[64], buf[1024];
    snprintf(path, sizeof path, "/proc/%ld/stat", (long)pid);
    int fd = open(path, O_RDONLY | O_CLOEXEC);
    if (fd < 0) return false;
    ssize_t n = read(fd, buf, sizeof buf - 1);
    close(fd);
    if (n <= 0) return false;
    buf[n] = 0;
    char *p = strrchr(buf, ')');
    if (!p) return false;
    long pp = 0, pg = 0;
    unsigned long long st = 0;
    char s = 0;
    /* ) state ppid pgrp session tty tpgid flags minflt cminflt majflt cmajflt utime stime cutime cstime priority nice
     * threads itrealvalue starttime */
    if (sscanf(p + 1, " %c %ld %ld %*d %*d %*d %*u %*u %*u %*u %*u %*u %*u %*d %*d %*d %*d %*d %*d %llu", &s, &pp, &pg, &st) != 4) return false;
    if (state) *state = s;
    if (ppid) *ppid = (pid_t)pp;
    if (pgrp) *pgrp = (pid_t)pg;
    if (start) *start = st + 1; /* never 0 */
    return true;
}
#endif

uint64_t queue_proc_start(pid_t pid) {
    if (pid <= 0) return 0;
#ifdef __APPLE__
    struct proc_bsdinfo bi; /* fails for a zombie */
    if (proc_pidinfo(pid, PROC_PIDTBSDINFO, 0, &bi, sizeof bi) != (int)sizeof bi || bi.pbi_status == SZOMB) return 0;
    return (uint64_t)bi.pbi_start_tvsec * 1000000u + (uint64_t)bi.pbi_start_tvusec;
#elif defined(__linux__)
    char s;
    uint64_t st;
    if (!linux_stat(pid, &s, NULL, NULL, &st) || s == 'Z' || s == 'X') return 0;
    return st;
#else
    return kill(pid, 0) == 0 || errno == EPERM ? 1 : 0; /* no start time here: the identity is the pid alone */
#endif
}

bool queue_proc_alive(pid_t pid, uint64_t start) { return pid > 0 && start != 0 && queue_proc_start(pid) == start; }

bool queue_self_exe(char *out, size_t cap) {
#ifdef __APPLE__
    char tmp[NV_PATH_MAX];
    uint32_t size = sizeof tmp;
    if (_NSGetExecutablePath(tmp, &size) != 0) return false;
    return path_real(tmp, out, cap);
#elif defined(__linux__)
    ssize_t n = readlink("/proc/self/exe", out, cap - 1);
    if (n <= 0) return false;
    out[n] = 0;
    return true;
#else
    (void)out, (void)cap;
    return false;
#endif
}

/* ---- the user's processes at one instant ---------------------------------------------------------------------------- */

typedef struct QProc {
    pid_t pid, ppid, pgid;
    uint64_t start;
} QProc;

/* every live (not zombie) process of this user; the number, or -1 */
static int snapshot(QProc **out) {
    *out = NULL;
#ifdef __APPLE__
    int mib[4] = {CTL_KERN, KERN_PROC, KERN_PROC_UID, (int)geteuid()};
    for (int tries = 0; tries < 8; tries++) {
        size_t len = 0;
        if (sysctl(mib, 4, NULL, &len, NULL, 0) != 0) return -1;
        len += 64 * sizeof(struct kinfo_proc);
        struct kinfo_proc *kp = malloc(len);
        if (!kp) return -1;
        size_t got = len;
        if (sysctl(mib, 4, kp, &got, NULL, 0) != 0) {
            free(kp);
            if (errno == ENOMEM) continue; /* more processes since the size was asked */
            return -1;
        }
        int n = (int)(got / sizeof *kp), m = 0;
        QProc *p = malloc((size_t)(n > 0 ? n : 1) * sizeof *p);
        for (int i = 0; p && i < n; i++) {
            if (kp[i].kp_proc.p_stat == SZOMB) continue;
            p[m].pid = kp[i].kp_proc.p_pid;
            p[m].ppid = kp[i].kp_eproc.e_ppid;
            p[m].pgid = kp[i].kp_eproc.e_pgid;
            p[m].start = (uint64_t)kp[i].kp_proc.p_starttime.tv_sec * 1000000u + (uint64_t)kp[i].kp_proc.p_starttime.tv_usec;
            m++;
        }
        free(kp);
        if (!p) return -1;
        *out = p;
        return m;
    }
    return -1;
#elif defined(__linux__)
    DIR *d = opendir("/proc");
    if (!d) return -1;
    int cap = 256, m = 0;
    QProc *p = malloc((size_t)cap * sizeof *p);
    struct dirent *e;
    uid_t me = geteuid();
    while (p && (e = readdir(d))) {
        char *end;
        long pid = strtol(e->d_name, &end, 10);
        if (*end || pid <= 0) continue;
        char path[64];
        struct stat st;
        snprintf(path, sizeof path, "/proc/%ld", pid);
        if (stat(path, &st) != 0 || st.st_uid != me) continue;
        char s;
        QProc q = {(pid_t)pid, 0, 0, 0};
        if (!linux_stat((pid_t)pid, &s, &q.ppid, &q.pgid, &q.start) || s == 'Z' || s == 'X') continue;
        if (m == cap) {
            QProc *np = realloc(p, (size_t)(cap *= 2) * sizeof *p);
            if (!np) break;
            p = np;
        }
        p[m++] = q;
    }
    closedir(d);
    if (!p) return -1;
    *out = p;
    return m;
#else
    return -1;
#endif
}

/* whether pid's environment holds the string needle ("OPENPHYSICS_QUEUE_JOB=..."); buf is scratch space */
static bool env_has(pid_t pid, const char *needle, char *buf, size_t cap) {
#ifdef __APPLE__
    int mib[3] = {CTL_KERN, KERN_PROCARGS2, (int)pid};
    size_t n = cap;
    if (sysctl(mib, 3, buf, &n, NULL, 0) != 0 || n <= sizeof(int)) return false;
    int argc;
    memcpy(&argc, buf, sizeof argc);
    char *p = buf + sizeof(int), *end = buf + n;
    while (p < end && *p) p++; /* the executable's path */
    while (p < end && !*p) p++; /* its padding */
    for (int i = 0; i < argc && p < end; i++) p += strnlen(p, (size_t)(end - p)) + 1;
    while (p < end && *p) {
        size_t L = strnlen(p, (size_t)(end - p));
        if (L == strlen(needle) && !memcmp(p, needle, L)) return true;
        p += L + 1;
    }
    return false;
#elif defined(__linux__)
    char path[64];
    snprintf(path, sizeof path, "/proc/%ld/environ", (long)pid);
    int fd = open(path, O_RDONLY | O_CLOEXEC);
    if (fd < 0) return false;
    ssize_t n = read(fd, buf, cap - 1);
    close(fd);
    if (n <= 0) return false;
    buf[n] = 0;
    for (char *p = buf; p < buf + n; p += strlen(p) + 1)
        if (!strcmp(p, needle)) return true;
    return false;
#else
    (void)pid, (void)needle, (void)buf, (void)cap;
    return false;
#endif
}

/* ---- one job's processes --------------------------------------------------------------------------------------------- */

static void sleep_s(double s) {
    struct timespec ts = {(time_t)s, (long)((s - floor(s)) * 1e9)};
    nanosleep(&ts, NULL);
}

typedef struct Tracked {
    pid_t pid, pgid;
    uint64_t start;
} Tracked;

typedef struct Track {
    Tracked *v;
    int n, cap;
    pid_t pgid;          /* the job's process group (the job's first process); 0 when it cannot be proven the job's */
    char needle[64];     /* OPENPHYSICS_QUEUE_JOB=<marker>, "" for none */
    char *envbuf;        /* scratch for env_has */
    size_t envcap;
    int kq;              /* macOS: a kqueue told of every fork and exit of a tracked process, -1 elsewhere */
    double exit_peak_mb; /* the largest lifetime footprint read from a job process at its exit (macOS) */
} Track;

static bool tracked(const Track *t, pid_t pid, uint64_t start) {
    for (int i = 0; i < t->n; i++)
        if (t->v[i].pid == pid && t->v[i].start == start) return true;
    return false;
}

static bool tracked_pid(const Track *t, pid_t pid) {
    for (int i = 0; i < t->n; i++)
        if (t->v[i].pid == pid) return true;
    return false;
}

static void track_add(Track *t, pid_t pid, uint64_t start, pid_t pgid) {
    for (int i = 0; i < t->n; i++)
        if (t->v[i].pid == pid && t->v[i].start == start) {
            t->v[i].pgid = pgid;
            return;
        }
    if (t->n == t->cap) {
        int nc = t->cap ? 2 * t->cap : 64;
        Tracked *nv = realloc(t->v, (size_t)nc * sizeof *nv);
        if (!nv) return;
        t->v = nv, t->cap = nc;
    }
    t->v[t->n++] = (Tracked){pid, pgid, start};
#ifdef __APPLE__
    if (t->kq >= 0) { /* the next fork of this process wakes the supervisor at once, before a parent can exit and orphan its child */
        struct kevent ev;
        EV_SET(&ev, (uintptr_t)pid, EVFILT_PROC, EV_ADD | EV_CLEAR, NOTE_FORK | NOTE_EXIT, 0, NULL);
        (void)kevent(t->kq, &ev, 1, NULL, 0, NULL);
    }
#endif
}

/* brings the tracked set up to date with a snapshot: drops the processes that are gone, adds the group's members, the
 * children of tracked processes (to a fixed point) and, with markers, every process carrying the job's marker */
static void track_update(Track *t, const QProc *s, int n, bool markers) {
    int k = 0;
    for (int i = 0; i < t->n; i++) {
        int live = -1;
        for (int q = 0; q < n && live < 0; q++)
            if (s[q].pid == t->v[i].pid && s[q].start == t->v[i].start) live = q;
        if (live >= 0) t->v[i].pgid = s[live].pgid, t->v[k++] = t->v[i];
    }
    t->n = k;
    pid_t self = getpid();
    for (int q = 0; q < n; q++)
        if (t->pgid > 0 && s[q].pgid == t->pgid && s[q].pid != self) track_add(t, s[q].pid, s[q].start, s[q].pgid);
    for (bool grew = true; grew;) {
        grew = false;
        for (int q = 0; q < n; q++)
            if (s[q].pid != self && tracked_pid(t, s[q].ppid) && !tracked(t, s[q].pid, s[q].start)) track_add(t, s[q].pid, s[q].start, s[q].pgid), grew = true;
    }
    if (!markers || !t->needle[0]) return;
    if (!t->envbuf) {
        t->envcap = 1 << 20;
#ifdef __APPLE__
        int argmax = 0;
        size_t len = sizeof argmax;
        int mib[2] = {CTL_KERN, KERN_ARGMAX};
        if (sysctl(mib, 2, &argmax, &len, NULL, 0) == 0 && argmax > 0) t->envcap = (size_t)argmax;
#endif
        t->envbuf = malloc(t->envcap);
        if (!t->envbuf) return;
    }
    for (int q = 0; q < n; q++)
        if (s[q].pid != self && !tracked(t, s[q].pid, s[q].start) && env_has(s[q].pid, t->needle, t->envbuf, t->envcap)) track_add(t, s[q].pid, s[q].start, s[q].pgid);
    for (bool grew = true; grew;) { /* and the children of what the markers found */
        grew = false;
        for (int q = 0; q < n; q++)
            if (s[q].pid != self && tracked_pid(t, s[q].ppid) && !tracked(t, s[q].pid, s[q].start)) track_add(t, s[q].pid, s[q].start, s[q].pgid), grew = true;
    }
}

/* refreshes the set; returns how many of the job's processes are alive */
static int track_refresh(Track *t, bool markers) {
    QProc *s;
    int n = snapshot(&s);
    if (n < 0) return t->n;
    track_update(t, s, n, markers);
    free(s);
    return t->n;
}

/* the job's group still holds a process the job owns, so its id cannot have been given to another group */
static bool group_alive(const Track *t) {
    for (int i = 0; t->pgid > 0 && i < t->n; i++)
        if (t->v[i].pgid == t->pgid) return true;
    return false;
}

/* signals every process of the job (the group at once, then each tracked process checked by its start time);
 * returns how many were signalled */
static int track_signal(Track *t, int sig, bool markers) {
    int alive = track_refresh(t, markers);
    if (alive == 0) return 0;
    for (int pass = 0; pass < (sig == SIGTERM ? 2 : 1); pass++) { /* a stopped process acts on SIGTERM once continued */
        int s = pass ? SIGCONT : sig;
        if (group_alive(t)) killpg(t->pgid, s);
        for (int i = 0; i < t->n; i++)
            if (queue_proc_start(t->v[i].pid) == t->v[i].start) kill(t->v[i].pid, s);
    }
    return alive;
}

static void reap_any(void) {
    while (waitpid(-1, NULL, WNOHANG) > 0) { /* the adopted orphans of a Linux subreaper */
    }
}

/* SIGTERM to every process of the job, SIGKILL to those still alive after grace_s, then waits up to 3 s for them to
 * be gone; returns how many processes there were */
static int track_end(Track *t, double grace_s) {
    int first = track_signal(t, SIGTERM, true);
    if (first == 0) return 0;
    double deadline = queue_monotonic() + grace_s;
    while (queue_monotonic() < deadline) {
        sleep_s(0.05);
        reap_any();
        if (track_refresh(t, false) == 0) break;
    }
    if (track_refresh(t, true) > 0) {
        track_signal(t, SIGKILL, true);
        double until = queue_monotonic() + 3;
        while (queue_monotonic() < until && track_refresh(t, false) > 0) sleep_s(0.05), reap_any();
    }
    return first;
}

static void track_init(Track *t, pid_t pgid, const char *marker, bool watch) {
    memset(t, 0, sizeof *t);
    t->pgid = pgid;
    t->kq = -1;
    if (marker && marker[0]) snprintf(t->needle, sizeof t->needle, "OPENPHYSICS_QUEUE_JOB=%s", marker);
#ifdef __APPLE__
    if (watch) t->kq = kqueue();
#else
    (void)watch;
#endif
}

/* sleeps up to s seconds, less when a tracked process forks or exits (macOS) */
static void track_wait(Track *t, double s) {
#ifdef __APPLE__
    if (t->kq >= 0) {
        struct kevent ev[32];
        struct timespec ts = {(time_t)s, (long)((s - floor(s)) * 1e9)};
        int n = kevent(t->kq, NULL, 0, ev, 32, &ts);
        for (int i = 0; i < n; i++) { /* an exited process is a zombie until its parent reaps it: its lifetime peak is still there */
            struct rusage_info_v4 ri;
            if ((ev[i].fflags & NOTE_EXIT) && proc_pid_rusage((int)ev[i].ident, RUSAGE_INFO_V4, (rusage_info_t *)&ri) == 0)
                t->exit_peak_mb = fmax(t->exit_peak_mb, (double)ri.ri_lifetime_max_phys_footprint / MB);
        }
        if (n > 0) sleep_s(0.002); /* a burst of forks becomes one refresh */
        return;
    }
#endif
    sleep_s(s);
}

static void track_free(Track *t) {
    free(t->v);
    free(t->envbuf);
#ifdef __APPLE__
    if (t->kq >= 0) close(t->kq);
#endif
    memset(t, 0, sizeof *t);
    t->kq = -1;
}

int queue_sweep_job(pid_t pgid, uint64_t leader_start, const char *marker, double grace_s) {
    Track t;
    /* a group id is the job's only while its first process lives with its recorded start time: after a reboot the same
     * number may name a stranger's group, so otherwise only the marker identifies the job's processes */
    track_init(&t, queue_proc_alive(pgid, leader_start) ? pgid : 0, marker, false);
    int n = track_end(&t, grace_s);
    track_free(&t);
    return n;
}

/* memory of the job now: the sum of its processes' footprints (macOS: physical footprint, compressed pages included;
 * Linux: resident size) and the largest lifetime peak of any one of them */
static void track_memory(const Track *t, double *sum_mb, double *proc_peak_mb) {
    double sum = 0, peak = 0;
    for (int i = 0; i < t->n; i++) {
#ifdef __APPLE__
        struct rusage_info_v4 ri;
        if (proc_pid_rusage(t->v[i].pid, RUSAGE_INFO_V4, (rusage_info_t *)&ri) != 0) continue;
        sum += (double)ri.ri_phys_footprint;
        if ((double)ri.ri_lifetime_max_phys_footprint > peak) peak = (double)ri.ri_lifetime_max_phys_footprint;
#elif defined(__linux__)
        char path[64], line[256];
        snprintf(path, sizeof path, "/proc/%ld/status", (long)t->v[i].pid);
        FILE *f = fopen(path, "r");
        if (!f) continue;
        while (fgets(line, sizeof line, f)) {
            double kb;
            if (sscanf(line, "VmRSS: %lf", &kb) == 1) sum += kb * 1024;
            if (sscanf(line, "VmHWM: %lf", &kb) == 1 && kb * 1024 > peak) peak = kb * 1024;
        }
        fclose(f);
#endif
    }
    *sum_mb = sum / MB;
    *proc_peak_mb = peak / MB;
}

/* ---- the claim -------------------------------------------------------------------------------------------------------- */

QueueClaim queue_claim(const char *dir, const char *text, char *err, size_t errlen) {
    char tmp[NV_PATH_MAX], claim[NV_PATH_MAX];
    snprintf(tmp, sizeof tmp, "%s/claim.tmp.%ld", dir, (long)getpid());
    queue_dir_file(claim, sizeof claim, dir, QUEUE_CLAIM);
    int fd = open(tmp, O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0600);
    if (fd < 0) {
        snprintf(err, errlen, "cannot create %s: %s", tmp, strerror(errno));
        return QUEUE_CLAIM_ERROR;
    }
    size_t n = strlen(text);
    bool ok = write(fd, text, n) == (ssize_t)n && fsync(fd) == 0;
#ifdef F_FULLFSYNC
    if (ok) (void)fcntl(fd, F_FULLFSYNC);
#endif
    close(fd);
    if (!ok) {
        snprintf(err, errlen, "cannot write %s", tmp);
        unlink(tmp);
        return QUEUE_CLAIM_ERROR;
    }
    int r = link(tmp, claim), e = errno;
    unlink(tmp);
    if (r == 0) {
        int dfd = open(dir, O_RDONLY | O_CLOEXEC);
        if (dfd >= 0) (void)fsync(dfd), close(dfd);
        return QUEUE_CLAIM_WON;
    }
    if (e == EEXIST) return QUEUE_CLAIM_TAKEN;
    snprintf(err, errlen, "cannot create %s: %s", claim, strerror(e));
    return QUEUE_CLAIM_ERROR;
}

bool queue_read_claim(const char *dir, char *who, size_t cap, pid_t *pid, uint64_t *start) {
    char path[NV_PATH_MAX], buf[160];
    queue_dir_file(path, sizeof path, dir, QUEUE_CLAIM);
    int fd = open(path, O_RDONLY | O_CLOEXEC);
    if (fd < 0) return false;
    ssize_t n = read(fd, buf, sizeof buf - 1);
    close(fd);
    if (n <= 0) return false;
    buf[n] = 0;
    char w[32];
    long p = 0;
    unsigned long long s = 0;
    int got = sscanf(buf, "%31s %ld %llu", w, &p, &s);
    if (got < 2) return false;
    snprintf(who, cap, "%s", w);
    *pid = (pid_t)p;
    *start = got >= 3 ? (uint64_t)s : 0;
    return true;
}

/* ---- the supervisor --------------------------------------------------------------------------------------------------- */

static volatile sig_atomic_t g_term, g_wake;
static void on_term(int sig) {
    (void)sig;
    g_term = 1;
}
static void on_wake(int sig) {
    (void)sig;
    g_wake = 1;
}

/* name=value strings for the job: the daemon's environment (env_mode add) or none (replace), then the job's own
 * variables, then the queue's: OPENPHYSICS_QUEUE_JOB (the marker), OPENPHYSICS_QUEUE_ID, OPENPHYSICS_QUEUE_CORES, and
 * OMP_NUM_THREADS when the job did not set it */
static char **build_env(const JsonValue *spec) {
    const JsonValue *env = json_get(spec, "env");
    bool replace = !strcmp(json_get_str(spec, "env_mode", "add"), "replace");
    size_t base = 0;
    if (!replace)
        while (environ[base]) base++;
    size_t cap = base + json_len(env) + 8, n = 0;
    char **out = calloc(cap, sizeof *out);
    if (!out) return NULL;
    for (size_t i = 0; i < base; i++) out[n++] = strdup(environ[i]);
    char kv[4096];
    for (size_t i = 0; i < json_len(env); i++) {
        const char *k = json_key_at(env, i), *v = json_str(json_value_at(env, i));
        size_t kl = strlen(k);
        for (size_t q = 0; q < n; q++) /* replaces the same name */
            if (out[q] && !strncmp(out[q], k, kl) && out[q][kl] == '=') {
                free(out[q]);
                out[q] = out[--n];
                out[n] = NULL;
                break;
            }
        size_t L = kl + strlen(v ? v : "") + 2;
        char *s = malloc(L);
        if (s) snprintf(s, L, "%s=%s", k, v ? v : "");
        out[n++] = s;
    }
    char cores[32];
    snprintf(cores, sizeof cores, "%lld", json_get_int(spec, "cores", 1));
    const char *set[][2] = {{"OPENPHYSICS_QUEUE_JOB", json_get_str(spec, "marker", "")}, {"OPENPHYSICS_QUEUE_ID", NULL}, {"OPENPHYSICS_QUEUE_CORES", cores}, {"OMP_NUM_THREADS", cores}};
    char idtext[32];
    snprintf(idtext, sizeof idtext, "%lld", json_get_int(spec, "id", 0));
    set[1][1] = idtext;
    for (int s = 0; s < 4; s++) {
        size_t kl = strlen(set[s][0]);
        bool present = false;
        for (size_t q = 0; q < n; q++)
            if (out[q] && !strncmp(out[q], set[s][0], kl) && out[q][kl] == '=') {
                if (s == 3) present = true; /* the job's own OMP_NUM_THREADS wins */
                else {
                    free(out[q]);
                    out[q] = out[--n];
                    out[n] = NULL;
                }
                break;
            }
        if (present) continue;
        snprintf(kv, sizeof kv, "%s=%s", set[s][0], set[s][1]);
        out[n++] = strdup(kv);
    }
    out[n] = NULL;
    for (size_t q = 0; q < n; q++)
        if (!out[q]) return NULL; /* an allocation failed */
    return out;
}

static const char *env_get(char **envp, const char *name) {
    size_t L = strlen(name);
    for (int i = 0; envp && envp[i]; i++)
        if (!strncmp(envp[i], name, L) && envp[i][L] == '=') return envp[i] + L + 1;
    return NULL;
}

/* the program to execute: argv0 itself when it holds a slash (relative to cwd), else the first executable of the job's PATH */
static bool resolve_exe(const char *argv0, const char *cwd, char **envp, char *out, size_t cap) {
    if (strchr(argv0, '/')) {
        if (argv0[0] == '/') snprintf(out, cap, "%s", argv0);
        else snprintf(out, cap, "%s/%s", cwd, argv0);
        return true;
    }
    const char *path = env_get(envp, "PATH");
    if (!path || !*path) path = "/usr/bin:/bin:/usr/sbin:/sbin";
    while (*path) {
        size_t L = strcspn(path, ":");
        char cand[NV_PATH_MAX];
        if (L == 0) snprintf(cand, sizeof cand, "%s/%s", cwd, argv0);
        else if (path[0] == '/') snprintf(cand, sizeof cand, "%.*s/%s", (int)L, path, argv0);
        else snprintf(cand, sizeof cand, "%s/%.*s/%s", cwd, (int)L, path, argv0);
        struct stat st;
        if (stat(cand, &st) == 0 && S_ISREG(st.st_mode) && access(cand, X_OK) == 0) {
            snprintf(out, cap, "%s", cand);
            return true;
        }
        path += L;
        if (*path == ':') path++;
    }
    return false;
}

static bool write_result(const char *dir, JsonValue *r) {
    char path[NV_PATH_MAX], err[400];
    queue_dir_file(path, sizeof path, dir, QUEUE_RESULT);
    json_set_number(r, "finished_epoch", round(queue_now() * 1000) / 1000);
    for (int tries = 0; tries < 20; tries++) { /* a full disk may clear; the daemon reads nothing until this exists */
        if (queue_write_json(path, r, true, err, sizeof err)) return true;
        fprintf(stderr, "openphysics-queue supervisor: %s\n", err);
        sleep_s(1);
    }
    return false;
}

static int finish_without_run(const char *dir, const char *note, bool cancelled, int exit_code) {
    JsonValue *r = json_object();
    if (exit_code >= 0) json_set_int(r, "exit_code", exit_code);
    else json_set(r, "exit_code", json_null());
    json_set_bool(r, "cancelled", cancelled);
    json_set_string(r, "note", note);
    bool ok = write_result(dir, r);
    json_free(r);
    return ok ? 0 : 1;
}

int queue_supervise_main(const char *dir) {
    char path[NV_PATH_MAX], err[400];
    queue_dir_file(path, sizeof path, dir, QUEUE_SPEC);
    JsonValue *spec = queue_read_json(path);
    if (!spec) {
        fprintf(stderr, "openphysics-queue supervisor: cannot read %s\n", path);
        return 2;
    }
    uint64_t me = queue_proc_start(getpid());
    char text[96];
    snprintf(text, sizeof text, "supervisor %ld %llu\n", (long)getpid(), (unsigned long long)me);
    QueueClaim c = queue_claim(dir, text, err, sizeof err);
    if (c != QUEUE_CLAIM_WON) {
        fprintf(stderr, "openphysics-queue supervisor: %s\n", c == QUEUE_CLAIM_TAKEN ? "this attempt was claimed already; it does not run" : err);
        json_free(spec);
        return 3;
    }
    struct sigaction sa;
    memset(&sa, 0, sizeof sa);
    sigemptyset(&sa.sa_mask);
    sa.sa_handler = on_term; /* no SA_RESTART: a signal ends the sleep at once */
    sigaction(SIGTERM, &sa, NULL);
    sigaction(SIGINT, &sa, NULL);
    sigaction(SIGHUP, &sa, NULL);
    sa.sa_handler = on_wake;
    sigaction(SIGUSR1, &sa, NULL);
    signal(SIGPIPE, SIG_IGN);
#ifdef __linux__
    prctl(PR_SET_CHILD_SUBREAPER, 1, 0, 0, 0);
#endif
    char cancel_path[NV_PATH_MAX];
    queue_dir_file(cancel_path, sizeof cancel_path, dir, QUEUE_CANCEL);
    if (path_exists(cancel_path)) {
        json_free(spec);
        return finish_without_run(dir, "cancelled before it started", true, -1);
    }
    const char *log = json_get_str(spec, "log", "/dev/null"), *cwd = json_get_str(spec, "cwd", "/");
    char logdir[NV_PATH_MAX];
    snprintf(logdir, sizeof logdir, "%s", log);
    char *slash = strrchr(logdir, '/');
    if (slash && slash != logdir) *slash = 0, path_mkdirs(logdir);
    int lfd = open(log, O_WRONLY | O_CREAT | O_APPEND | O_CLOEXEC, 0644);
    if (lfd < 0) {
        char note[NV_PATH_MAX + 100];
        snprintf(note, sizeof note, "the job did not start: cannot open its log %s: %s", log, strerror(errno));
        json_free(spec);
        return finish_without_run(dir, note, false, 126);
    }
    const JsonValue *jargv = json_get(spec, "argv");
    size_t argc = json_len(jargv);
    char **argv = calloc(argc + 1, sizeof *argv);
    char **envp = build_env(spec);
    if (!argv || !envp || argc == 0) {
        json_free(spec);
        return finish_without_run(dir, "the job did not start: out of memory or an empty command", false, 126);
    }
    for (size_t i = 0; i < argc; i++) argv[i] = (char *)json_str(json_at(jargv, i));
    char exe[NV_PATH_MAX];
    bool found = resolve_exe(argv[0], cwd, envp, exe, sizeof exe);
    double grace = json_get_num(spec, "grace_s", 10), timeout = json_get_num(spec, "timeout_s", 0);
    Track t;
    track_init(&t, 0, json_get_str(spec, "marker", ""), true);
    double t0 = queue_monotonic();
    pid_t child = fork();
    if (child == 0) {
        sigset_t none;
        sigemptyset(&none);
        sigprocmask(SIG_SETMASK, &none, NULL);
        for (int s = 1; s < 32; s++)
            if (s != SIGKILL && s != SIGSTOP) signal(s, SIG_DFL);
        setpgid(0, 0);
        int nul = open("/dev/null", O_RDONLY);
        if (nul >= 0 && nul != 0) dup2(nul, 0), close(nul);
        dup2(lfd, 1), dup2(lfd, 2);
        if (chdir(cwd) != 0) {
            dprintf(2, "openphysics-queue: cannot enter %s: %s\n", cwd, strerror(errno));
            _exit(126);
        }
        if (!found) {
            dprintf(2, "openphysics-queue: %s: command not found in the job's PATH\n", argv[0]);
            _exit(127);
        }
        execve(exe, argv, envp);
        dprintf(2, "openphysics-queue: cannot run %s: %s\n", exe, strerror(errno));
        _exit(errno == ENOENT ? 127 : 126);
    }
    if (child < 0) {
        snprintf(err, sizeof err, "the job did not start: fork: %s", strerror(errno));
        json_free(spec);
        return finish_without_run(dir, err, false, 126);
    }
    setpgid(child, child); /* also done in the child: whichever runs first */
    close(lfd);
    t.pgid = child;
    uint64_t cstart = queue_proc_start(child);
    track_add(&t, child, cstart, child);
    JsonValue *st = json_object();
    json_set_int(st, "supervisor_pid", getpid());
    json_set_number(st, "supervisor_start", (double)me);
    json_set_int(st, "pid", child);
    json_set_int(st, "pgid", child);
    json_set_number(st, "start", (double)cstart);
    json_set_number(st, "started_epoch", round(queue_now() * 1000) / 1000);
    queue_dir_file(path, sizeof path, dir, QUEUE_STARTED);
    if (!queue_write_json(path, st, false, err, sizeof err)) fprintf(stderr, "openphysics-queue supervisor: %s\n", err);
    json_free(st);
    if (json_get(spec, "env")) { /* the job has its environment now; it does not stay on disk (it may hold secrets) */
        JsonValue *lean = json_clone(spec);
        json_remove(lean, "env");
        json_set_bool(lean, "env_removed_after_start", true);
        queue_dir_file(path, sizeof path, dir, QUEUE_SPEC);
        if (!queue_write_json(path, lean, false, err, sizeof err)) fprintf(stderr, "openphysics-queue supervisor: %s\n", err);
        json_free(lean);
    }

    bool terminating = false, killed = false, cancelled = false, timed_out = false;
    double term_deadline = 0, next_load = 0, peak_sum = 0, peak_proc = 0, top_peak = 0, load_sum = 0;
    int load_n = 0;
    int status = 0;
    struct rusage ru;
    memset(&ru, 0, sizeof ru);
    for (;;) {
        siginfo_t si;
        memset(&si, 0, sizeof si);
        if (waitid(P_PID, (id_t)child, &si, WEXITED | WNOHANG | WNOWAIT) == 0 && si.si_pid == child) {
#ifdef __APPLE__
            struct rusage_info_v4 ri; /* the zombie still answers: its own lifetime peak before it is reaped */
            if (proc_pid_rusage(child, RUSAGE_INFO_V4, (rusage_info_t *)&ri) == 0) top_peak = (double)ri.ri_lifetime_max_phys_footprint / MB;
#endif
            while (wait4(child, &status, 0, &ru) < 0 && errno == EINTR) {
            }
            break;
        }
        double now = queue_monotonic(), sum, proc;
        track_refresh(&t, false);
        track_memory(&t, &sum, &proc); /* every 100 ms, so that a short job's peak is not missed */
        if (sum > peak_sum) peak_sum = sum;
        if (proc > peak_proc) peak_proc = proc;
        if (now >= next_load) {
            double la[1];
            if (getloadavg(la, 1) == 1) load_sum += la[0], load_n++; /* how crowded the machine was while it ran */
            next_load = now + 0.5;
        }
        if (!terminating) {
            bool cancel_file = path_exists(cancel_path);
            if (g_term || cancel_file || (timeout > 0 && now - t0 > timeout)) {
                terminating = true;
                cancelled = g_term || cancel_file;
                timed_out = !cancelled;
                if (cancel_file) {
                    JsonValue *cj = queue_read_json(cancel_path);
                    if (cj) grace = json_get_num(cj, "grace_s", grace), json_free(cj);
                }
                term_deadline = now + grace;
                track_signal(&t, SIGTERM, true);
            }
        } else if (!killed && now >= term_deadline) {
            track_signal(&t, SIGKILL, true);
            killed = true;
        }
        g_wake = 0;
        track_wait(&t, 0.1);
    }
    double wall = queue_monotonic() - t0;
    /* what the job's first process left behind ends with it (the rest of a cancel's grace, else the job's grace) */
    double left_grace = terminating ? fmax(0, term_deadline - queue_monotonic()) : grace;
    int leftovers = track_end(&t, killed ? 0 : left_grace);
    double exit_peak = t.exit_peak_mb;
    track_free(&t);
    reap_any();
    JsonValue *r = json_object();
    if (WIFEXITED(status)) json_set_int(r, "exit_code", WEXITSTATUS(status));
    else json_set(r, "exit_code", json_null());
    if (WIFSIGNALED(status)) json_set_int(r, "signal", WTERMSIG(status));
    double rss = (double)ru.ru_maxrss;
#ifdef __APPLE__
    rss /= MB; /* bytes on macOS */
#else
    rss /= 1024.0; /* kilobytes elsewhere */
#endif
    double footprint = fmax(top_peak, fmax(peak_proc, exit_peak));
    json_set_number(r, "wall_s", wall);
    json_set_number(r, "user_s", (double)ru.ru_utime.tv_sec + 1e-6 * (double)ru.ru_utime.tv_usec);
    json_set_number(r, "sys_s", (double)ru.ru_stime.tv_sec + 1e-6 * (double)ru.ru_stime.tv_usec);
    json_set_number(r, "peak_rss_mb", rss);
    json_set_number(r, "peak_footprint_mb", footprint);
    json_set_number(r, "peak_sampled_mb", peak_sum);
    json_set_number(r, "peak_memory_mb", fmax(rss, fmax(footprint, peak_sum)));
    json_set_int(r, "leftover_processes_ended", leftovers);
    if (load_n > 0) json_set_number(r, "load_mean", round(100 * load_sum / load_n) / 100);
    json_set_int(r, "machine_cores", queue_machine_cores());
    json_set_bool(r, "cancelled", cancelled);
    json_set_bool(r, "timed_out", timed_out);
    if (timed_out) json_set_string(r, "note", "ended at its timeout");
    else if (cancelled && g_term) json_set_string(r, "note", "its supervisor was asked to stop (SIGTERM, SIGINT or SIGHUP)");
    else if (cancelled) json_set_string(r, "note", "cancelled");
    else if (!found) json_set_string(r, "note", "command not found in the job's PATH");
    bool ok = write_result(dir, r);
    json_free(r);
    json_free(spec);
    return ok ? 0 : 1;
}
