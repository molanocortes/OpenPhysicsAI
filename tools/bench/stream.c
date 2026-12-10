/* stream.c - memory bandwidth by STREAM's triad, on one thread and on all of them (tools/bench/RESULTS.md).
 *
 *   clang -O3 -march=native (x86-64) | -mcpu=native (arm64) -pthread stream.c -o stream
 *   ./stream THREADS [ELEMENTS] [PASSES]
 *
 * The kernel and the rules are John D. McCalpin's STREAM ("Memory Bandwidth and Machine Balance in Current High
 * Performance Computers", IEEE TCCA Newsletter, December 1995; https://www.cs.virginia.edu/stream/): the triad
 * a[j] = b[j] + q*c[j] over arrays of double, counted as 3 x 8 bytes per element (two loads and one store; the cache
 * line a store first reads is not counted), each array at least four times the size of all the caches together, the
 * best (shortest) pass kept and the first pass not counted. This is our own code after that definition, not
 * McCalpin's stream.c, so its numbers are "STREAM-like triad" results. Default: 20,000,000 elements per array
 * (160 MB each, 480 MB in all: 5.7 times the 28 MB of caches of an Apple M2, 20 times the 8 MB L3 of an i7-7740X,
 * 13 times the 12 MB L3 of an i7-11370H), 20 passes.
 *
 * Threads share each pass in blocks of 32768 elements taken from a counter, as the engine's own thread pool shares
 * its loops (src/threads.c), so that fast and slow cores each take what they can. Each pass uses its own q; after the
 * last pass every element must equal b[j] + q_last*c[j] (relative error under 1e-13, STREAM's own tolerance), which
 * proves the last pass wrote the whole array. Output: one JSON line, {"summary": ...}. */
#define _GNU_SOURCE
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef __APPLE__
#include <pthread/qos.h>
#endif

#define BLOCK 32768L

static double *A, *B, *C;
static long n;
static atomic_long next_block;
static atomic_int phase, done;
static double q_pass;

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static void triad(long lo, long hi, double q) {
    double *restrict a = A;
    const double *restrict b = B, *restrict c = C;
    for (long j = lo; j < hi; j++) a[j] = b[j] + q * c[j];
}

static void share(double q) {
    for (;;) {
        long lo = atomic_fetch_add_explicit(&next_block, BLOCK, memory_order_relaxed);
        if (lo >= n) break;
        triad(lo, lo + BLOCK < n ? lo + BLOCK : n, q);
    }
}

static void *worker(void *arg) {
    (void)arg;
#ifdef __APPLE__
    pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);
#endif
    int seen = 0;
    for (;;) {
        int p;
        while ((p = atomic_load_explicit(&phase, memory_order_acquire)) == seen) {
        }
        if (p < 0) return NULL;
        seen = p;
        share(q_pass);
        atomic_fetch_add_explicit(&done, 1, memory_order_acq_rel);
    }
}

static int cmp(const void *p, const void *q) {
    double a = *(const double *)p, b = *(const double *)q;
    return (a > b) - (a < b);
}

int main(int argc, char **argv) {
    int threads = argc > 1 ? atoi(argv[1]) : 1;
    n = argc > 2 ? atol(argv[2]) : 20000000L;
    int passes = argc > 3 ? atoi(argv[3]) : 20;
    if (threads < 1 || threads > 1024 || n < 1000000 || passes < 3 || passes > 1000) {
        fprintf(stderr, "usage: stream THREADS [ELEMENTS >= 1e6] [PASSES >= 3]\n");
        return 2;
    }
#ifdef __APPLE__
    pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);
#endif
    size_t bytes = (size_t)n * sizeof(double);
    if (posix_memalign((void **)&A, 4096, bytes) || posix_memalign((void **)&B, 4096, bytes) ||
        posix_memalign((void **)&C, 4096, bytes)) {
        fprintf(stderr, "stream: cannot allocate 3 x %zu bytes\n", bytes);
        return 1;
    }
    for (long j = 0; j < n; j++) { /* every page touched before timing; exact binary fractions */
        A[j] = -1.0;
        B[j] = 2.0 + 0.25 * (double)(j % 13);
        C[j] = 0.5 + 0.125 * (double)(j % 7);
    }
    pthread_t *th = malloc(sizeof(pthread_t) * (size_t)threads);
    atomic_store(&phase, 0);
    for (int t = 1; t < threads; t++) pthread_create(&th[t], NULL, worker, NULL);
    double *secs = malloc(sizeof(double) * (size_t)passes), q = 0;
    for (int k = 0; k < passes; k++) {
        q = 3.0 + 0.5 * k;
        q_pass = q;
        atomic_store(&next_block, 0);
        atomic_store(&done, 0);
        double t0 = now();
        atomic_store_explicit(&phase, k + 1, memory_order_release);
        share(q); /* this thread is one of the workers */
        while (atomic_load_explicit(&done, memory_order_acquire) < threads - 1) {
        }
        secs[k] = now() - t0;
    }
    atomic_store_explicit(&phase, -1, memory_order_release);
    for (int t = 1; t < threads; t++) pthread_join(th[t], NULL);
    double worst = 0;
    long bad = 0;
    for (long j = 0; j < n; j++) {
        double e = B[j] + q * C[j], r = fabs(A[j] - e) / fabs(e);
        if (r > worst) worst = r;
        if (!(r <= 1e-13)) bad++;
    }
    /* the first pass is not counted (STREAM's rule); the best is the shortest of the others */
    qsort(secs + 1, (size_t)(passes - 1), sizeof(double), cmp);
    int m = passes - 1;
    double best = secs[1], median = m % 2 ? secs[1 + m / 2] : 0.5 * (secs[m / 2] + secs[1 + m / 2]), worstt = secs[passes - 1];
    double moved = 3.0 * (double)bytes;
    printf("{\"summary\":{\"test\":\"stream-triad\",\"threads\":%d,\"elements\":%ld,\"array_mb\":%.1f,\"passes\":%d,"
           "\"best_gbs\":%.3f,\"median_gbs\":%.3f,\"worst_gbs\":%.3f,\"spread_pct\":%.2f,\"max_rel_error\":%.3e,"
           "\"compiler\":\"%s\",\"check\":\"%s\"}}\n",
           threads, n, bytes / 1e6, passes, moved / best / 1e9, moved / median / 1e9, moved / worstt / 1e9,
           100.0 * (moved / best - moved / worstt) / (moved / median), worst, __VERSION__, bad ? "FAIL" : "pass");
    free(secs);
    free(th);
    free(A);
    free(B);
    free(C);
    return bad ? 1 : 0;
}
