/* runindex.h - jobs on disk: the record every run directory keeps of its job (job.json), the lock the process that owns a
 * queued or running job holds on its run directory (job.lock), and an index of the run directories of the open project
 * and of every project in the workspace, so that job_list, job_status and the result operations find the jobs of earlier
 * sessions and of other processes.
 *
 * A run directory is a folder named after its job id (<project>/runs/<job_id>). Only such folders carry a record and a
 * lock; a comparison study's directory is not one.
 *
 * What a run directory says about its job, in this order:
 *   job.json in a final state (succeeded, failed, cancelled, paused)  that state; a success also needs summary.json and
 *                                                                     an intact results file, else the run is unreadable
 *   job.json queued or running, lock held                             running (or queued) in another live process: not
 *                                                                     finished, whatever files it has written so far
 *   job.json queued or running, lock free                             interrupted: the process that ran it ended first
 *   no job.json (runs written before 2026-10-08) with summary.json     succeeded (summary.json is written last)
 *   no job.json and no summary.json                                   unknown: it did not finish here, and may still be
 *                                                                     running in a process that keeps no record
 *   nothing readable, or a damaged record, summary or results file    unreadable, with the reason
 * The lock is an advisory flock(2) lock, released by the kernel when its process ends however it ends, so a killed
 * server never leaves a job that looks alive. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../core/json.h"
#include "../core/paths.h"

#define RUN_RECORD_FILE "job.json"
#define RUN_LOCK_FILE "job.lock"

typedef struct RunEntry {
    char id[64];
    char run_dir[NV_PATH_MAX];
    char kind[32], label[128];
    char state[16];        /* queued, running, succeeded, failed, cancelled, paused, interrupted, unknown, unreadable */
    char spec_hash[65];
    char project_id[40], project_name[64];
    long long project_revision;
    char created[32], started[32], finished[32];
    char error_code[48], error[1024];
    char reason[700];      /* unreadable: why; otherwise how the state was established */
    bool has_record;       /* job.json present */
    bool elsewhere;        /* queued or running in another live process (it holds the lock) */
    long pid;              /* the process named by the record, 0 when unknown */
    char results_file[16]; /* "results.nvr" or "results.nvt" when present, else "" */
    bool has_summary, has_checkpoint;
} RunEntry;

/* The record and the lock (written by jobs.c) */

/* a folder named after its job: the kind of run directory that carries a record and a lock */
bool runrec_is_job_dir(const char *run_dir, const char *job_id);
/* takes the exclusive lock of a run directory; the descriptor, or -1 with a message, *elsewhere true when another live
 * process holds it (retried briefly, so that a reader probing the lock does not make a submission fail) and false when
 * the lock file cannot be opened at all */
int runrec_lock(const char *run_dir, bool *elsewhere, char *err, size_t errlen);
void runrec_unlock(int fd);
/* true when some open file description holds the lock: a live process owns the job */
bool runrec_locked(const char *run_dir);
/* job.json, written atomically */
bool runrec_write(const char *run_dir, const JsonValue *record);

/* One run directory */

/* reads what a run directory says about job `id` (no cache). Never fails: a damaged directory is an entry in the state
 * "unreadable" with the reason. */
void runentry_read(const char *dir, const char *id, RunEntry *out);
/* the entry as job_list (full = false) or job_status (full = true) report it; summary and checkpoint are added by the
 * caller */
JsonValue *runentry_json(const RunEntry *e, bool full);
/* checks a results file without loading its arrays: magic, header, array table against the file size */
bool results_file_check(const char *path, char *err, size_t errlen);

/* The index */

typedef struct RunIndex RunIndex;
typedef struct RunRef {
    char id[64];
    char *dir; /* owned by the array (runrefs_free) */
} RunRef;

RunIndex *runindex_create(void);
void runindex_free(RunIndex *ri);
/* the run directories in the runs folders given (one directory listing each), newest first by job id; a job id found in
 * two folders (a copied project) is taken from the first folder. Returns the count; free with runrefs_free. */
int runindex_scan(const char *const *runs, int nruns, RunRef **refs);
void runrefs_free(RunRef *refs, int n);
/* the entry of one run directory, read when one of its files changed (size or modification time) since the last read,
 * and the lock probed again while the record says queued or running */
void runindex_get(RunIndex *ri, const char *id, const char *dir, RunEntry *out);
/* looks for runs/<id> in each folder in order; false when none has it */
bool runindex_find(RunIndex *ri, const char *const *runs, int nruns, const char *id, RunEntry *out);

/* job ids in creation order: job-YYYYMMDD-HHMMSS-PID-N compares by time, process and counter (numerically); other
 * names compare as strings after them. Negative when a was created before b. */
int job_id_compare(const char *a, const char *b);
bool job_id_valid(const char *id);
