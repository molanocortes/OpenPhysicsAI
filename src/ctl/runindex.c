/* runindex.c - job records, run directory locks and the index of run directories on disk (runindex.h) */
#include "runindex.h"

#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

static bool final_state(const char *s) {
    return !strcmp(s, "succeeded") || !strcmp(s, "failed") || !strcmp(s, "cancelled") || !strcmp(s, "paused");
}

static bool active_state(const char *s) { return !strcmp(s, "queued") || !strcmp(s, "running"); }

/* analyses whose results the core result operations read, and the file that holds them */
static const char *results_name_for(const char *kind) {
    if (!strcmp(kind, "static_structural")) return "results.nvr";
    static const char *const T[] = {"transient_thermal", "thermomechanical", "conjugate_heat_transfer", "fff_print", "lpbf_build", NULL};
    for (int i = 0; T[i]; i++)
        if (!strcmp(kind, T[i])) return "results.nvt";
    return NULL;
}

bool job_id_valid(const char *id) {
    if (!id || strncmp(id, "job-", 4) != 0 || strlen(id) > 63) return false;
    for (const char *c = id; *c; c++)
        if (!((*c >= 'a' && *c <= 'z') || (*c >= 'A' && *c <= 'Z') || (*c >= '0' && *c <= '9') || *c == '-')) return false;
    return true;
}

/* job-YYYYMMDD-HHMMSS-PID-N, parsed without scanf (the index sorts thousands of names). Fields are offsets into the
 * name, so a key stays valid when the name is moved with it. */
typedef struct {
    bool ok;
    int off[3], len[3]; /* date, time, process */
    unsigned long long counter;
} IdKey;

static IdKey id_key(const char *s) {
    IdKey k = {0};
    if (strncmp(s, "job-", 4)) return k;
    const char *p = s + 4;
    for (int i = 0; i < 3; i++) {
        const char *q = p;
        while (*q && *q != '-') q++;
        if (*q != '-' || q == p) return k;
        k.off[i] = (int)(p - s), k.len[i] = (int)(q - p);
        p = q + 1;
    }
    if (!*p) return k;
    for (const char *q = p; *q; q++)
        if (*q < '0' || *q > '9') return k;
    k.counter = strtoull(p, NULL, 10);
    k.ok = true;
    return k;
}

/* fixed-width fields compare as text; a field of another width orders by its width (deterministic) */
static int seg_cmp(const char *a, int la, const char *b, int lb) {
    if (la != lb) return la < lb ? -1 : 1;
    int c = memcmp(a, b, (size_t)la);
    return c < 0 ? -1 : (c > 0 ? 1 : 0);
}

static int key_cmp(const IdKey *x, const IdKey *y, const char *a, const char *b) {
    if (x->ok && y->ok) {
        int c = 0;
        for (int i = 0; i < 3 && !c; i++) c = seg_cmp(a + x->off[i], x->len[i], b + y->off[i], y->len[i]);
        if (!c && x->counter != y->counter) c = x->counter < y->counter ? -1 : 1;
        return c ? c : strcmp(a, b);
    }
    if (x->ok != y->ok) return x->ok ? 1 : -1;
    return strcmp(a, b);
}

int job_id_compare(const char *a, const char *b) {
    IdKey x = id_key(a), y = id_key(b);
    return key_cmp(&x, &y, a, b);
}

/* The record and the lock */

bool runrec_is_job_dir(const char *run_dir, const char *job_id) {
    if (!run_dir || !run_dir[0] || !job_id_valid(job_id)) return false;
    size_t n = strlen(run_dir);
    while (n > 1 && run_dir[n - 1] == '/') n--;
    size_t k = strlen(job_id);
    return n > k && run_dir[n - k - 1] == '/' && !strncmp(run_dir + n - k, job_id, k);
}

static void sleep_ms(int ms) {
    struct timespec ts = {ms / 1000, (long)(ms % 1000) * 1000000L};
    nanosleep(&ts, NULL);
}

int runrec_lock(const char *run_dir, bool *elsewhere, char *err, size_t errlen) {
    *elsewhere = false;
    char path[NV_PATH_MAX];
    if (!path_join(path, sizeof path, run_dir, RUN_LOCK_FILE)) {
        snprintf(err, errlen, "run directory path too long");
        return -1;
    }
    int fd = open(path, O_RDWR | O_CREAT | O_CLOEXEC, 0644);
    if (fd < 0) {
        snprintf(err, errlen, "cannot open %s: %s", path, strerror(errno));
        return -1;
    }
    /* a reader probes the lock for a moment (runrec_locked): wait it out instead of refusing the job */
    int e = 0;
    for (int attempt = 0; attempt < 200; attempt++) {
        if (flock(fd, LOCK_EX | LOCK_NB) == 0) return fd;
        e = errno; /* before the sleep, which may change errno */
        if (e != EWOULDBLOCK && e != EINTR) break;
        sleep_ms(5);
    }
    close(fd);
    *elsewhere = e == EWOULDBLOCK;
    if (e == EWOULDBLOCK) snprintf(err, errlen, "another live process holds the run directory %s (the job is queued or running there)", run_dir);
    else snprintf(err, errlen, "cannot lock %s: %s", run_dir, strerror(e));
    return -1;
}

void runrec_unlock(int fd) {
    if (fd < 0) return;
    flock(fd, LOCK_UN);
    close(fd);
}

bool runrec_locked(const char *run_dir) {
    char path[NV_PATH_MAX];
    if (!path_join(path, sizeof path, run_dir, RUN_LOCK_FILE)) return false;
    int fd = open(path, O_RDONLY | O_CLOEXEC);
    if (fd < 0) return false;
    bool held = false;
    for (;;) {
        if (flock(fd, LOCK_SH | LOCK_NB) == 0) {
            flock(fd, LOCK_UN);
            break;
        }
        if (errno == EINTR) continue;
        held = errno == EWOULDBLOCK;
        break;
    }
    close(fd);
    return held;
}

bool runrec_write(const char *run_dir, const JsonValue *record) {
    char path[NV_PATH_MAX];
    return path_join(path, sizeof path, run_dir, RUN_RECORD_FILE) && json_write_file(path, record, JSON_PRETTY | JSON_SORTED);
}

/* One run directory */

static size_t arr_type_size(const char *t) { return t[0] == 'd' ? 8 : (t[0] == 'i' ? 4 : 1); }

bool results_file_check(const char *path, char *err, size_t errlen) {
    FILE *f = fopen(path, "rb");
    if (!f) {
        snprintf(err, errlen, "%s cannot be opened: %s", path_basename(path), strerror(errno));
        return false;
    }
    char magic[8];
    uint64_t hl = 0;
    bool ok = fread(magic, 1, 8, f) == 8 && (!memcmp(magic, "NVRES001", 8) || !memcmp(magic, "NVTHR001", 8)) && fread(&hl, 8, 1, f) == 1 && hl > 0 &&
              hl <= (64u << 20);
    if (!ok) {
        fclose(f);
        snprintf(err, errlen, "%s is not a results file (bad magic or header length)", path_basename(path));
        return false;
    }
    char *text = malloc((size_t)hl);
    JsonError je;
    JsonValue *h = text && fread(text, 1, (size_t)hl, f) == hl ? json_parse(text, (size_t)hl, NULL, &je) : NULL;
    free(text);
    struct stat st;
    bool have_size = fstat(fileno(f), &st) == 0;
    fclose(f);
    if (!h) {
        snprintf(err, errlen, "%s has an unreadable header (truncated or damaged)", path_basename(path));
        return false;
    }
    const JsonValue *arrs = json_get(h, "arrays");
    uint64_t want = 16 + hl;
    bool sane = arrs && arrs->type == JSON_ARRAY;
    for (size_t i = 0; sane && i < json_len(arrs); i++) {
        long long cnt = json_get_int(json_at(arrs, i), "count", -1);
        const char *t = json_get_str(json_at(arrs, i), "type", "");
        if (cnt < 0 || !t[0]) sane = false;
        else want += (uint64_t)cnt * arr_type_size(t);
    }
    json_free(h);
    if (!sane) {
        snprintf(err, errlen, "%s has no valid array table", path_basename(path));
        return false;
    }
    if (!have_size || (uint64_t)st.st_size != want) {
        snprintf(err, errlen, "%s holds %lld bytes but its header describes %llu (truncated or damaged)", path_basename(path),
                 have_size ? (long long)st.st_size : -1LL, (unsigned long long)want);
        return false;
    }
    return true;
}

static void set_unreadable(RunEntry *e, const char *fmt, const char *a, const char *b) {
    snprintf(e->state, sizeof e->state, "unreadable");
    snprintf(e->reason, sizeof e->reason, fmt, a ? a : "", b ? b : "");
}

static void copy_str(char *dst, size_t cap, const char *src) { snprintf(dst, cap, "%s", src ? src : ""); }

static void fill_from_record(RunEntry *e, const JsonValue *r) {
    copy_str(e->kind, sizeof e->kind, json_get_str(r, "kind", ""));
    copy_str(e->label, sizeof e->label, json_get_str(r, "label", ""));
    copy_str(e->state, sizeof e->state, json_get_str(r, "state", ""));
    copy_str(e->spec_hash, sizeof e->spec_hash, json_get_str(r, "spec_hash", ""));
    const JsonValue *pr = json_get(r, "project");
    copy_str(e->project_id, sizeof e->project_id, json_get_str(pr, "id", ""));
    copy_str(e->project_name, sizeof e->project_name, json_get_str(pr, "name", ""));
    e->project_revision = json_get_int(pr, "revision", 0);
    copy_str(e->created, sizeof e->created, json_get_str(r, "created", ""));
    copy_str(e->started, sizeof e->started, json_get_str(r, "started", ""));
    copy_str(e->finished, sizeof e->finished, json_get_str(r, "finished", ""));
    const JsonValue *er = json_get(r, "error");
    copy_str(e->error_code, sizeof e->error_code, json_get_str(er, "code", ""));
    copy_str(e->error, sizeof e->error, json_get_str(er, "message", ""));
    e->pid = (long)json_get_int(r, "pid", 0);
}

/* reads job.json; NULL with a reason when it is damaged or names another job */
static JsonValue *read_record(const char *path, const char *id, char *why, size_t cap) {
    JsonError je;
    memset(&je, 0, sizeof je);
    JsonValue *r = json_read_file(path, (size_t)1 << 20, &je);
    if (!r || r->type != JSON_OBJECT) {
        snprintf(why, cap, "job.json is damaged (%s)", r ? "not a JSON object" : (je.message[0] ? je.message : "unreadable"));
        json_free(r);
        return NULL;
    }
    if (strcmp(json_get_str(r, "job_id", ""), id)) {
        snprintf(why, cap, "job.json names job '%s', not this directory's", json_get_str(r, "job_id", ""));
        json_free(r);
        return NULL;
    }
    return r;
}

static void file_in(char *out, size_t cap, const char *dir, const char *name) {
    if (!path_join(out, cap, dir, name)) out[0] = 0;
}

static bool has_file(const char *dir, const char *name) {
    char p[NV_PATH_MAX];
    return path_join(p, sizeof p, dir, name) && path_is_file(p);
}

/* the results file present, if any */
static void find_results(const char *dir, RunEntry *e) {
    e->results_file[0] = 0;
    if (has_file(dir, "results.nvr")) copy_str(e->results_file, sizeof e->results_file, "results.nvr");
    else if (has_file(dir, "results.nvt")) copy_str(e->results_file, sizeof e->results_file, "results.nvt");
}

void runentry_read(const char *dir, const char *id, RunEntry *e) {
    memset(e, 0, sizeof *e);
    copy_str(e->id, sizeof e->id, id);
    copy_str(e->run_dir, sizeof e->run_dir, dir);
    char rec[NV_PATH_MAX], sum[NV_PATH_MAX], spec[NV_PATH_MAX];
    file_in(rec, sizeof rec, dir, RUN_RECORD_FILE);
    file_in(sum, sizeof sum, dir, "summary.json");
    file_in(spec, sizeof spec, dir, "spec.json");
    e->has_record = path_is_file(rec);
    e->has_summary = path_is_file(sum);
    e->has_checkpoint = has_file(dir, "checkpoint.nvc") || has_file(dir, "checkpoint.prev.nvc");
    find_results(dir, e);
    char why[600];
    if (e->has_record) {
        JsonValue *r = read_record(rec, id, why, sizeof why);
        if (!r) {
            set_unreadable(e, "%s%s", why, NULL);
            return;
        }
        fill_from_record(e, r);
        json_free(r);
        if (!final_state(e->state) && !active_state(e->state)) {
            set_unreadable(e, "job.json holds an unknown state '%s'%s", e->state, NULL);
            return;
        }
        if (active_state(e->state)) {
            if (runrec_locked(dir)) {
                e->elsewhere = true;
                snprintf(e->reason, sizeof e->reason,
                         "%s in another live process (pid %ld), which holds the run directory's lock: not finished, whatever files it has written so far",
                         e->state, e->pid);
                return;
            }
            /* the owner writes its final record before it releases the lock: read the record again */
            JsonValue *r2 = read_record(rec, id, why, sizeof why);
            if (r2 && final_state(json_get_str(r2, "state", ""))) {
                fill_from_record(e, r2);
                e->has_summary = path_is_file(sum);
                find_results(dir, e);
            } else {
                snprintf(e->reason, sizeof e->reason,
                         "the record says %s, but no live process holds the run directory: the process that ran it (pid %ld) ended before the job "
                         "finished (killed, crashed or shut down)",
                         e->state, e->pid);
                snprintf(e->state, sizeof e->state, "interrupted");
                json_free(r2);
                return;
            }
            json_free(r2);
        }
        if (strcmp(e->state, "succeeded")) {
            snprintf(e->reason, sizeof e->reason, "the job record (job.json) says %s", e->state);
            return;
        }
        snprintf(e->reason, sizeof e->reason, "the job record (job.json) says succeeded");
    } else {
        /* runs written before job records existed: summary.json is written last, after the results file */
        JsonError je;
        JsonValue *sp = path_is_file(spec) ? json_read_file(spec, (size_t)64 << 20, &je) : NULL;
        if (sp) {
            copy_str(e->kind, sizeof e->kind, json_get_str(sp, "analysis", ""));
            copy_str(e->spec_hash, sizeof e->spec_hash, json_get_str(sp, "spec_hash", ""));
            copy_str(e->created, sizeof e->created, json_get_str(sp, "created", ""));
            copy_str(e->label, sizeof e->label, json_get_str(json_get(sp, "request"), "label", ""));
            const JsonValue *pj = json_get(sp, "project");
            copy_str(e->project_id, sizeof e->project_id, json_get_str(pj, "id", ""));
            copy_str(e->project_name, sizeof e->project_name, json_get_str(pj, "name", ""));
            e->project_revision = json_get_int(sp, "project_revision", 0);
            json_free(sp);
        }
        if (!e->kind[0] && e->results_file[0]) copy_str(e->kind, sizeof e->kind, !strcmp(e->results_file, "results.nvr") ? "static_structural" : "transient_thermal");
        if (!e->has_summary) {
            if (!path_is_file(spec) && !e->results_file[0] && !e->has_checkpoint) {
                set_unreadable(e, "the run directory holds no job record, specification, summary or results (an empty or partly created run directory)%s%s",
                               NULL, NULL);
                return;
            }
            snprintf(e->state, sizeof e->state, "unknown");
            snprintf(e->reason, sizeof e->reason,
                     "no job record and no summary.json: the run did not finish here, and it may still be running in a process that keeps no record "
                     "(written before 2026-10-08)%s",
                     e->has_checkpoint ? "; a checkpoint exists" : "");
            return;
        }
        snprintf(e->state, sizeof e->state, "succeeded");
        snprintf(e->reason, sizeof e->reason, "no job record (written before 2026-10-08); summary.json, which is written last, is present");
    }
    /* a success must be readable: its summary and, for the analyses the result operations read, its results file */
    JsonError je;
    JsonValue *sj = e->has_summary ? json_read_file(sum, (size_t)64 << 20, &je) : NULL;
    const char *want = results_name_for(e->kind);
    if (e->has_summary && !sj) {
        set_unreadable(e, "summary.json is damaged (%s)%s", je.message, NULL);
        return;
    }
    json_free(sj);
    if (want && !e->has_summary) {
        set_unreadable(e, "the job succeeded but summary.json is missing%s%s", NULL, NULL);
        return;
    }
    if (want) {
        char path[NV_PATH_MAX], err[400];
        file_in(path, sizeof path, dir, want);
        if (!path_is_file(path)) {
            set_unreadable(e, "the job succeeded but %s is missing%s", want, NULL);
            return;
        }
        if (!results_file_check(path, err, sizeof err)) {
            set_unreadable(e, "%s%s", err, NULL);
            return;
        }
        copy_str(e->results_file, sizeof e->results_file, want);
    }
}

JsonValue *runentry_json(const RunEntry *e, bool full) {
    JsonValue *o = json_object();
    json_set_string(o, "job_id", e->id);
    json_set_string(o, "kind", e->kind);
    if (e->label[0]) json_set_string(o, "label", e->label);
    json_set_string(o, "state", e->state);
    if (!strcmp(e->state, "succeeded")) json_set_number(o, "progress", 1);
    if (e->created[0]) json_set_string(o, "created", e->created);
    if (e->started[0]) json_set_string(o, "started", e->started);
    if (e->finished[0]) json_set_string(o, "finished", e->finished);
    if (e->spec_hash[0]) json_set_string(o, "spec_hash", e->spec_hash);
    json_set_string(o, "run_directory", e->run_dir);
    json_set_string(o, "source", e->elsewhere ? "run directory: the job is queued or running in another process"
                                              : "run directory: the job ran in an earlier session or another process");
    if (e->project_id[0] || e->project_name[0]) {
        JsonValue *pr = json_set_object(o, "project");
        json_set_string(pr, "id", e->project_id);
        json_set_string(pr, "name", e->project_name);
        json_set_int(pr, "revision", e->project_revision);
    }
    if (!strcmp(e->state, "unreadable")) json_set_string(o, "unreadable_reason", e->reason);
    if (!full) return o;
    json_set_string(o, "state_basis", e->reason);
    json_set_bool(o, "job_record", e->has_record);
    if (e->pid > 0) json_set_int(o, "pid", e->pid);
    if (e->error_code[0] || e->error[0]) {
        JsonValue *er = json_set_object(o, "error");
        json_set_string(er, "code", e->error_code);
        json_set_string(er, "message", e->error);
    }
    json_set_bool(o, "results_available", !strcmp(e->state, "succeeded") && e->results_file[0]);
    if (e->results_file[0]) json_set_string(o, "results_file", e->results_file);
    return o;
}

/* The index */

typedef struct {
    long long size;
    long long mtime_ns;
} FileSig;

enum { SIG_FILES = 7 };
static const char *const SIG_NAMES[SIG_FILES] = {RUN_RECORD_FILE, "summary.json", "spec.json", "results.nvr", "results.nvt", "checkpoint.nvc",
                                                 "checkpoint.prev.nvc"};

typedef struct {
    char id[64];
    char *dir;
    FileSig sig[SIG_FILES];
    RunEntry *entry;
} Slot;

struct RunIndex {
    pthread_mutex_t mtx;
    Slot *slots;
    int n, cap;
};

RunIndex *runindex_create(void) {
    RunIndex *ri = calloc(1, sizeof *ri);
    if (ri) pthread_mutex_init(&ri->mtx, NULL);
    return ri;
}

void runindex_free(RunIndex *ri) {
    if (!ri) return;
    for (int i = 0; i < ri->n; i++) free(ri->slots[i].dir), free(ri->slots[i].entry);
    free(ri->slots);
    pthread_mutex_destroy(&ri->mtx);
    free(ri);
}

static void signature(const char *dir, FileSig *sig) {
    for (int i = 0; i < SIG_FILES; i++) {
        char p[NV_PATH_MAX];
        struct stat st;
        sig[i].size = -1, sig[i].mtime_ns = 0;
        if (path_join(p, sizeof p, dir, SIG_NAMES[i]) && stat(p, &st) == 0) {
            sig[i].size = (long long)st.st_size;
#ifdef __APPLE__
            sig[i].mtime_ns = (long long)st.st_mtimespec.tv_sec * 1000000000LL + st.st_mtimespec.tv_nsec;
#else
            sig[i].mtime_ns = (long long)st.st_mtim.tv_sec * 1000000000LL + st.st_mtim.tv_nsec;
#endif
        }
    }
}

typedef struct {
    IdKey key;
    int folder;
    RunRef ref;
} ScanItem;

/* newest first; of two folders holding the same job id the one given first comes first (a total order, so qsort is
 * deterministic) */
static int cmp_scan(const void *a, const void *b) {
    const ScanItem *x = a, *y = b;
    int c = key_cmp(&y->key, &x->key, y->ref.id, x->ref.id);
    if (c) return c;
    return x->folder < y->folder ? -1 : (x->folder > y->folder);
}

int runindex_scan(const char *const *runs, int nruns, RunRef **refs) {
    ScanItem *it = NULL;
    int n = 0, cap = 0;
    for (int f = 0; f < nruns; f++) {
        if (!runs[f] || !runs[f][0]) continue;
        DIR *d = opendir(runs[f]);
        if (!d) continue;
        struct dirent *de;
        while ((de = readdir(d))) {
            if (!job_id_valid(de->d_name)) continue;
            char p[NV_PATH_MAX];
            if (!path_join(p, sizeof p, runs[f], de->d_name) || !path_is_dir(p)) continue;
            if (n == cap) {
                int nc = cap ? 2 * cap : 64;
                ScanItem *g = realloc(it, (size_t)nc * sizeof *g);
                if (!g) break;
                it = g, cap = nc;
            }
            snprintf(it[n].ref.id, sizeof it[n].ref.id, "%s", de->d_name);
            it[n].ref.dir = strdup(p);
            it[n].folder = f;
            if (it[n].ref.dir) n++;
        }
        closedir(d);
    }
    for (int i = 0; i < n; i++) it[i].key = id_key(it[i].ref.id);
    if (n > 1) qsort(it, (size_t)n, sizeof *it, cmp_scan);
    RunRef *out = malloc((size_t)(n ? n : 1) * sizeof *out);
    int u = 0;
    for (int i = 0; i < n; i++) {
        if (!out || (u && !strcmp(out[u - 1].id, it[i].ref.id))) {
            free(it[i].ref.dir);
            continue;
        }
        out[u++] = it[i].ref;
    }
    free(it);
    *refs = out;
    return out ? u : 0;
}

void runrefs_free(RunRef *refs, int n) {
    for (int i = 0; i < n; i++) free(refs[i].dir);
    free(refs);
}

void runindex_get(RunIndex *ri, const char *id, const char *dir, RunEntry *out) {
    FileSig sig[SIG_FILES];
    signature(dir, sig);
    pthread_mutex_lock(&ri->mtx);
    Slot *s = NULL;
    for (int i = 0; i < ri->n && !s; i++)
        if (!strcmp(ri->slots[i].id, id) && !strcmp(ri->slots[i].dir, dir)) s = &ri->slots[i];
    /* queued and running depend on the lock as well as the files: probe it again */
    bool fresh = s && s->entry && !memcmp(s->sig, sig, sizeof sig) && !active_state(s->entry->state);
    if (fresh) {
        *out = *s->entry;
        pthread_mutex_unlock(&ri->mtx);
        return;
    }
    pthread_mutex_unlock(&ri->mtx);
    /* read outside the lock: a slow file system must not stall other lookups */
    RunEntry *e = malloc(sizeof *e);
    RunEntry local;
    RunEntry *use = e ? e : &local;
    runentry_read(dir, id, use);
    *out = *use;
    if (!e) return;
    pthread_mutex_lock(&ri->mtx);
    s = NULL;
    for (int i = 0; i < ri->n && !s; i++)
        if (!strcmp(ri->slots[i].id, id) && !strcmp(ri->slots[i].dir, dir)) s = &ri->slots[i];
    if (!s && ri->n == ri->cap) {
        int nc = ri->cap ? 2 * ri->cap : 64;
        Slot *g = realloc(ri->slots, (size_t)nc * sizeof *g);
        if (g) ri->slots = g, ri->cap = nc;
    }
    if (!s && ri->n < ri->cap) {
        s = &ri->slots[ri->n];
        memset(s, 0, sizeof *s);
        snprintf(s->id, sizeof s->id, "%s", id);
        s->dir = strdup(dir);
        if (s->dir) ri->n++;
        else s = NULL;
    }
    if (s) {
        free(s->entry);
        s->entry = e;
        memcpy(s->sig, sig, sizeof sig);
    } else {
        free(e);
    }
    pthread_mutex_unlock(&ri->mtx);
}

bool runindex_find(RunIndex *ri, const char *const *runs, int nruns, const char *id, RunEntry *out) {
    if (!job_id_valid(id)) return false;
    for (int f = 0; f < nruns; f++) {
        char p[NV_PATH_MAX];
        if (!runs[f] || !runs[f][0] || !path_join(p, sizeof p, runs[f], id) || !path_is_dir(p)) continue;
        runindex_get(ri, id, p, out);
        return true;
    }
    return false;
}
