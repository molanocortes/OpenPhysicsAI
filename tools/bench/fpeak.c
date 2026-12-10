/* fpeak.c - the peak double-precision floating-point rate of this machine, on one thread and on all of them, in a
 * burst of seconds or sustained for minutes (tools/bench/RESULTS.md). One portable C source; the compiler vectorises
 * it for the machine it builds on:
 *
 *   x86-64: clang -O3 -march=native -pthread fpeak.c -o fpeak -lm
 *   arm64:  clang -O3 -mcpu=native  -pthread fpeak.c -o fpeak -lm
 *   ./fpeak THREADS SECONDS REPEATS [INTERVAL]
 *
 * Each thread updates NACC independent accumulators, x[k] = fma(a, b, x[k]) = a*b + x[k] rounded once: fused
 * multiply-adds, two operations each, held in registers (the accumulator is the addend, so that every machine's FMA
 * instruction, which adds into its destination, takes it as it is: no register copies in the loop). Each accumulator
 * is a chain whose next step waits for the last (an FMA takes about 4 cycles), so NACC is chosen above the
 * processor's FMA pipes x latency x vector width, and the pipes never wait:
 *   AVX2 (16 vector registers):    48 = 12 vectors of 4, against 2 pipes x 4 cycles = 8 needed;
 *   AVX-512 (32 vector registers): 64 = 16 vectors of 4 (or 8 of 8), against 8 (or 4) needed;
 *   AArch64 NEON (32 registers):   48 = 24 vectors of 2, against 4 pipes x 4 cycles = 16 needed.
 * a and b are read at run time (a = b = 1), so after n rounds every accumulator must hold exactly x0[k] + n: the
 * program checks this for every accumulator of every thread. That closed form proves the counted operations were done
 * (no compiler shortcut, no lost round); the count is 2 x NACC x rounds per thread. Each thread runs in chunks until a
 * shared stop flag, so that fast and slow cores (Apple's performance and efficiency cores) are each counted for what
 * they did; the machine's rate is the sum of the threads' rates. Never build this with -ffast-math.
 *
 * Each thread also reads its own CPU time (CLOCK_THREAD_CPUTIME_ID): operations per second of CPU time received is
 * what the thread does while it holds a core, so on a machine shared with other work the sum over the threads of
 * operations / CPU time ("cpu_gflops") estimates the quiet machine's rate. It is an estimate, labelled as such: it
 * assumes that a thread holding a core runs at the speed it would on a quiet machine.
 *
 * With INTERVAL > 0 (one long repeat), the rate of every INTERVAL seconds is printed as it goes: a sustained run, to
 * see a fanless machine slow down as it warms.
 *
 * Output: one JSON line per repeat (and per interval), then a summary line {"summary": ...}. */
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

#ifndef NACC
#if defined(__AVX512F__)
#define NACC 64
#elif defined(__AVX__)
#define NACC 48
#elif defined(__aarch64__)
#define NACC 48
#else
#define NACC 32
#endif
#endif
#define CHUNK 100000L /* rounds between two looks at the stop flag (well under a millisecond) */

#if defined(__AVX512F__)
#define ISA "x86-64 AVX-512"
#elif defined(__AVX2__) && defined(__FMA__)
#define ISA "x86-64 AVX2+FMA"
#elif defined(__aarch64__)
#define ISA "AArch64 NEON"
#else
#define ISA "generic"
#endif

static volatile double va = 1.0, vb = 1.0; /* read at run time: the compiler cannot fold them */
static atomic_int ready, go, stop;

typedef struct {
    _Alignas(128) double x[NACC]; /* a cache line of its own (Apple's lines are 128 bytes) */
    double x0[NACC];
    atomic_long done; /* rounds so far, published after every chunk for the interval rates */
    long rounds;
    double t0, t1, c0, c1;
} Worker;

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static double cpu_now(void) {
    struct timespec t;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static __attribute__((noinline)) void burn(double *restrict x, long n, double a, double b) {
    double v[NACC];
    for (int k = 0; k < NACC; k++) v[k] = x[k];
    for (long i = 0; i < n; i++)
        for (int k = 0; k < NACC; k++) v[k] = fma(a, b, v[k]);
    for (int k = 0; k < NACC; k++) x[k] = v[k];
}

static void *work(void *arg) {
    Worker *w = arg;
#ifdef __APPLE__
    pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);
#endif
    const double a = va, b = vb;
    atomic_fetch_add(&ready, 1);
    while (!atomic_load_explicit(&go, memory_order_acquire)) {
    }
    w->t0 = now();
    w->c0 = cpu_now();
    long r = 0;
    do {
        burn(w->x, CHUNK, a, b);
        r += CHUNK;
        atomic_store_explicit(&w->done, r, memory_order_relaxed);
    } while (!atomic_load_explicit(&stop, memory_order_relaxed));
    w->t1 = now();
    w->c1 = cpu_now();
    w->rounds = r;
    return NULL;
}

static int cmp(const void *p, const void *q) {
    double a = *(const double *)p, b = *(const double *)q;
    return (a > b) - (a < b);
}

static void pause_for(double s) {
    struct timespec ts = {(time_t)s, (long)((s - (double)(time_t)s) * 1e9)};
    nanosleep(&ts, NULL);
}

int main(int argc, char **argv) {
    int threads = argc > 1 ? atoi(argv[1]) : 1;
    double seconds = argc > 2 ? atof(argv[2]) : 3.0;
    int repeats = argc > 3 ? atoi(argv[3]) : 5;
    double interval = argc > 4 ? atof(argv[4]) : 0;
    if (threads < 1 || threads > 1024 || seconds <= 0 || repeats < 1 || repeats > 100 || interval < 0) {
        fprintf(stderr, "usage: fpeak THREADS SECONDS REPEATS [INTERVAL]\n");
        return 2;
    }
    Worker *w = aligned_alloc(128, sizeof(Worker) * (size_t)threads);
    pthread_t *th = malloc(sizeof(pthread_t) * (size_t)threads);
    double *rate = malloc(sizeof(double) * (size_t)repeats), *cpurate = malloc(sizeof(double) * (size_t)repeats);
    long bad = 0;
    for (int r = 0; r < repeats; r++) {
        memset(w, 0, sizeof(Worker) * (size_t)threads);
        for (int t = 0; t < threads; t++)
            for (int k = 0; k < NACC; k++) w[t].x[k] = w[t].x0[k] = (double)(k + 1000 * t);
        atomic_store(&ready, 0);
        atomic_store(&go, 0);
        atomic_store(&stop, 0);
        for (int t = 0; t < threads; t++) pthread_create(&th[t], NULL, work, &w[t]);
        while (atomic_load(&ready) < threads) {
        }
        atomic_store_explicit(&go, 1, memory_order_release);
        if (interval > 0) { /* the rate of each interval, from the rounds the threads have published */
            double t0 = now(), tl = t0;
            long last = 0;
            for (int k = 1; now() - t0 < seconds; k++) {
                double left = seconds - (now() - t0);
                pause_for(left < interval ? left : interval);
                long sum = 0;
                for (int t = 0; t < threads; t++) sum += atomic_load_explicit(&w[t].done, memory_order_relaxed);
                double tn = now();
                printf("{\"interval\":%d,\"t\":%.2f,\"gflops\":%.3f}\n", k, tn - t0, 2.0 * NACC * (double)(sum - last) / (tn - tl) / 1e9);
                fflush(stdout);
                last = sum, tl = tn;
            }
        } else {
            pause_for(seconds);
        }
        atomic_store_explicit(&stop, 1, memory_order_relaxed);
        double total = 0, cputotal = 0, flops = 0, slowest = 1e300, fastest = 0, held = 0;
        for (int t = 0; t < threads; t++) {
            pthread_join(th[t], NULL);
            double f = 2.0 * NACC * (double)w[t].rounds, rt = f / (w[t].t1 - w[t].t0), cpu = w[t].c1 - w[t].c0;
            total += rt;
            cputotal += cpu > 0 ? f / cpu : rt;
            held += cpu / (w[t].t1 - w[t].t0);
            flops += f;
            if (rt < slowest) slowest = rt;
            if (rt > fastest) fastest = rt;
            for (int k = 0; k < NACC; k++) /* the closed form: x0 + rounds * a * b, exactly (a * b = 1) */
                if (w[t].x[k] != w[t].x0[k] + (double)w[t].rounds * (va * vb)) bad++;
        }
        rate[r] = total;
        cpurate[r] = cputotal;
        printf("{\"repeat\":%d,\"threads\":%d,\"gflops\":%.3f,\"cpu_gflops\":%.3f,\"cores_held\":%.3f,\"operations\":%.6e,"
               "\"thread_gflops_min\":%.3f,\"thread_gflops_max\":%.3f,\"check\":\"%s\"}\n",
               r + 1, threads, total / 1e9, cputotal / 1e9, held, flops, slowest / 1e9, fastest / 1e9, bad ? "FAIL" : "exact");
        fflush(stdout);
    }
    double best = 0, bestcpu = 0;
    for (int r = 0; r < repeats; r++) {
        if (rate[r] > best) best = rate[r];
        if (cpurate[r] > bestcpu) bestcpu = cpurate[r];
    }
    qsort(rate, (size_t)repeats, sizeof(double), cmp);
    double median = repeats % 2 ? rate[repeats / 2] : 0.5 * (rate[repeats / 2 - 1] + rate[repeats / 2]);
    printf("{\"summary\":{\"test\":\"fp-peak\",\"threads\":%d,\"seconds\":%.2f,\"repeats\":%d,\"best_gflops\":%.3f,"
           "\"median_gflops\":%.3f,\"spread_pct\":%.2f,\"best_cpu_gflops\":%.3f,\"nacc\":%d,\"isa\":\"%s\",\"compiler\":\"%s\","
           "\"check\":\"%s\"}}\n",
           threads, seconds, repeats, best / 1e9, median / 1e9, 100.0 * (rate[repeats - 1] - rate[0]) / median, bestcpu / 1e9,
           NACC, ISA, __VERSION__, bad ? "FAIL" : "pass");
    free(cpurate);
    free(rate);
    free(th);
    free(w);
    return bad ? 1 : 0;
}
