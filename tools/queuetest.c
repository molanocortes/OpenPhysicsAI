/* queuetest.c - the scheduler of openphysics-queue (queue_schedule in src/ctl/queue.c), checked without processes: random
 * simulations in simulated time, an independent check of every plan, and cases by hand. The daemon, its clients and its
 * supervisors are checked as real processes by tools/queuetest.py.
 *
 * Criteria, written on 2026-10-08 before the first run (docs/platform/README.md section 5, "A queue that owns the
 * machine"):
 *  S1 budget: in 3000 random simulations (one to three classes, 1 to 30 jobs arriving over time, cores, memory and
 *     estimates drawn at random, a fifth of the jobs without an estimate, actual run times from 0.3 to 2 times the
 *     estimate, budgets of 2 to 8 cores), the cores and the memory of the running jobs never exceed the budget, exactly
 *     (1e-9).
 *  S2 order: a job started in order has no earlier eligible job (by class, then submission) still waiting at that pass;
 *     with jobs of one size, all present at the start, no job starts as a backfill and the start order is exactly
 *     class, then submission.
 *  S3 plan: at every pass, the plan is feasible when recomputed independently of the profile code: the running jobs
 *     until their planned ends, the jobs started for their estimates and the reservations for their estimates never
 *     together exceed the budget at any instant.
 *  S4 no delay: with one class, exact estimates and every job present at the start, a job that becomes the first
 *     waiting job starts no later than the reservation it was given at that moment.
 *  S5 overnight: outside its window an overnight job never starts while a job of another class that fits the budget
 *     waits. Changed on 2026-10-08 after the first run, which found that the scheduler then counted a job larger than
 *     the whole budget (possible only after the budget is lowered) as waiting, so that overnight jobs waited for ever
 *     behind a job that can never start (the random simulations' liveness check caught it). Such a job now holds back
 *     no one (S7). The text before the run: "outside its window an overnight job never starts while a job of another
 *     class waits".
 *  S6 liveness: when nothing runs and an eligible job waits, a job starts.
 *  S7 cases by hand: a backfill that ends before the head's reservation starts; one that would end after it does not;
 *     a job without an estimate never starts ahead of a reservation it could delay, but does when it fits beside it; a
 *     job larger than the budget never starts and blocks nobody; with the window closed an overnight job waits for the
 *     other classes, and starts when none waits.
 *
 *   make build/queuetest && ./build/queuetest
 */
#include "../src/ctl/queue.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_pass, g_fail;

#define CHECK(cond, ...)                                                                                                         \
    do {                                                                                                                     \
        if (cond) g_pass++;                                                                                                  \
        else {                                                                                                               \
            if (g_fail < 25) {                                                                                               \
                printf("  FAIL %s:%d: ", __FILE__, __LINE__);                                                                \
                printf(__VA_ARGS__);                                                                                         \
                printf("\n");                                                                                                \
            }                                                                                                                \
            g_fail++;                                                                                                        \
        }                                                                                                                    \
    } while (0)

static unsigned long long g_rng = 0x9E3779B97F4A7C15ull;
static double urand(void) { /* xorshift64*, reproducible */
    g_rng ^= g_rng >> 12, g_rng ^= g_rng << 25, g_rng ^= g_rng >> 27;
    return (double)((g_rng * 2685821657736338717ull) >> 11) * (1.0 / 9007199254740992.0);
}
static int irand(int lo, int hi) { return lo + (int)(urand() * (hi - lo + 1)); }

typedef struct SimJob {
    int cls;
    int cores;
    double mem, est, actual, arrive;
    bool started, done;
    double start, end;
    double first_reservation; /* S4: when it first became the first waiting job */
    bool was_head;
} SimJob;

enum { MAXJ = 40 };

/* S3: usage of the plan at instant t by an independent sum over intervals [a, b) */
static void plan_usage(double t, const double *a, const double *b, const int *c, const double *m, int n, double *uc, double *um) {
    *uc = 0, *um = 0;
    for (int i = 0; i < n; i++)
        if (a[i] <= t && t < b[i]) *uc += c[i], *um += m[i];
}

typedef struct SimOpts {
    int nclasses;
    bool exact;          /* actual run time = estimate, every estimate known */
    bool all_at_start;   /* every job arrives at t = 0 */
    bool equal_size;
    bool allow_huge;     /* some jobs larger than the budget */
    bool window_toggles; /* the overnight window opens for t in [30, 60) */
} SimOpts;

static void simulate(const SimOpts *o, int sim) {
    QueueBudget b = {irand(2, 8), 1000.0 * irand(1, 8), -1, -1};
    int n = irand(1, 30);
    SimJob J[MAXJ];
    int ec = irand(1, b.cores);
    double em = 100.0 * irand(1, (int)(b.memory_mb / 100));
    for (int i = 0; i < n; i++) {
        SimJob *j = &J[i];
        memset(j, 0, sizeof *j);
        j->cls = irand(0, o->nclasses - 1);
        j->cores = o->equal_size ? ec : irand(1, b.cores);
        j->mem = o->equal_size ? em : 50.0 * irand(1, (int)(b.memory_mb / 50));
        if (o->allow_huge && urand() < 0.08) j->cores = b.cores + 1;
        if (o->allow_huge && urand() < 0.08) j->mem = b.memory_mb + 1;
        j->est = (!o->exact && urand() < 0.2) ? 0 : 1 + floor(urand() * 100);
        j->actual = o->exact ? j->est : (j->est > 0 ? j->est * (0.3 + 1.7 * urand()) : 1 + urand() * 100);
        j->arrive = o->all_at_start ? 0 : floor(urand() * 60);
        j->first_reservation = NAN;
    }
    QueueSchedParams p = {b, 0, true, 60, 5};
    double t = 0;
    int started_order[MAXJ], nstarted = 0;
    for (int iter = 0; iter < 10000; iter++) {
        for (int i = 0; i < n; i++)
            if (J[i].started && !J[i].done && J[i].end <= t) J[i].done = true;
        p.now = t;
        p.window_open = o->window_toggles ? (t >= 30 && t < 60) : true;
        QueueSchedJob sj[MAXJ];
        int map[MAXJ], m = 0;
        for (int i = 0; i < n; i++) {
            if (J[i].done || J[i].arrive > t) continue;
            sj[m] = (QueueSchedJob){J[i].cls, i, J[i].cores, J[i].mem, J[i].est, J[i].started, J[i].start, 0, 0, NAN};
            map[m++] = i;
        }
        int nrun_before = 0;
        for (int k = 0; k < m; k++) nrun_before += sj[k].running;
        int st = queue_schedule(&p, sj, m);
        /* S2: in order means no earlier eligible job still waits */
        bool other_waiting = false;
        for (int k = 0; k < m; k++) other_waiting |= !sj[k].running && sj[k].cls != QUEUE_OVERNIGHT && sj[k].cores <= b.cores && sj[k].memory_mb <= b.memory_mb;
        for (int k = 0; k < m; k++) {
            if (sj[k].decision != QUEUE_START_IN_ORDER) continue;
            for (int q = 0; q < m; q++) {
                if (sj[q].running || sj[q].decision != QUEUE_START_NO) continue;
                bool earlier = sj[q].cls < sj[k].cls || (sj[q].cls == sj[k].cls && sj[q].seq < sj[k].seq);
                bool eligible = sj[q].why != QUEUE_WAIT_OVER_BUDGET && sj[q].why != QUEUE_WAIT_WINDOW;
                CHECK(!(earlier && eligible), "sim %d t %.1f: job %lld started in order while earlier job %lld waits", sim, t, sj[k].seq, sj[q].seq);
            }
        }
        /* S5 */
        if (!p.window_open)
            for (int k = 0; k < m; k++)
                if (sj[k].decision != QUEUE_START_NO && sj[k].cls == QUEUE_OVERNIGHT) CHECK(!other_waiting, "sim %d t %.1f: overnight job started outside its window", sim, t);
        /* S3: the plan, independently */
        double a[3 * MAXJ], bb[3 * MAXJ], mm[3 * MAXJ];
        int cc[3 * MAXJ], np = 0;
        for (int k = 0; k < m; k++) {
            const SimJob *j = &J[map[k]];
            if (sj[k].running) {
                double end = j->start + (j->est > 0 ? j->est : p.default_estimate_s);
                if (end <= t) end = t + p.overdue_s;
                a[np] = t, bb[np] = end, cc[np] = j->cores, mm[np++] = j->mem;
            } else if (sj[k].decision != QUEUE_START_NO) {
                a[np] = t, bb[np] = j->est > 0 ? t + j->est : INFINITY, cc[np] = j->cores, mm[np++] = j->mem;
            } else if (isfinite(sj[k].reserved_at)) {
                a[np] = sj[k].reserved_at, bb[np] = j->est > 0 ? sj[k].reserved_at + j->est : INFINITY, cc[np] = j->cores, mm[np++] = j->mem;
            }
        }
        for (int q = 0; q < np; q++) {
            double uc, um;
            plan_usage(a[q], a, bb, cc, mm, np, &uc, &um);
            CHECK(uc <= b.cores + 1e-9 && um <= b.memory_mb + 1e-9, "sim %d t %.1f: the plan holds %.0f cores, %.0f MB at %.2f (budget %d, %.0f)", sim, t, uc, um, a[q], b.cores,
                  b.memory_mb);
        }
        /* S6 */
        bool eligible_waiting = false;
        for (int k = 0; k < m; k++) eligible_waiting |= !sj[k].running && sj[k].why != QUEUE_WAIT_OVER_BUDGET && sj[k].why != QUEUE_WAIT_WINDOW;
        if (nrun_before == 0 && (eligible_waiting || st > 0)) CHECK(st > 0, "sim %d t %.1f: nothing runs, a job waits, nothing starts", sim, t);
        /* apply, in plan order */
        for (int k = 0; k < m; k++) {
            SimJob *j = &J[map[k]];
            if (!sj[k].running && sj[k].decision == QUEUE_START_NO && isfinite(sj[k].reserved_at) && !j->was_head) {
                /* S4 counts the reservation a job gets when it first is the first waiting job of its class */
                bool first = true;
                for (int q = 0; q < m; q++)
                    if (!sj[q].running && sj[q].decision == QUEUE_START_NO && sj[q].cls == sj[k].cls && sj[q].seq < sj[k].seq) first = false;
                if (first) j->was_head = true, j->first_reservation = sj[k].reserved_at;
            }
        }
        for (int pass = 0; pass < m; pass++) { /* by class then submission, as the daemon does */
            int best = -1;
            for (int k = 0; k < m; k++)
                if (sj[k].decision != QUEUE_START_NO && (best < 0 || sj[k].cls < sj[best].cls || (sj[k].cls == sj[best].cls && sj[k].seq < sj[best].seq))) best = k;
            if (best < 0) break;
            SimJob *j = &J[map[best]];
            if (o->equal_size && o->all_at_start) CHECK(sj[best].decision == QUEUE_START_IN_ORDER, "sim %d: a job of one size started as a backfill", sim);
            sj[best].decision = QUEUE_START_NO;
            j->started = true, j->start = t, j->end = t + j->actual;
            started_order[nstarted++] = map[best];
        }
        /* S1 */
        double uc = 0, um = 0;
        for (int i = 0; i < n; i++)
            if (J[i].started && !J[i].done) uc += J[i].cores, um += J[i].mem;
        CHECK(uc <= b.cores + 1e-9 && um <= b.memory_mb + 1e-9, "sim %d t %.1f: running jobs hold %.0f cores and %.0f MB (budget %d, %.0f)", sim, t, uc, um, b.cores,
              b.memory_mb);
        /* the next event */
        double next = INFINITY;
        for (int i = 0; i < n; i++) {
            if (J[i].started && !J[i].done) next = fmin(next, J[i].end);
            if (J[i].arrive > t) next = fmin(next, J[i].arrive);
        }
        if (o->window_toggles) {
            if (t < 30) next = fmin(next, 30);
            if (t < 60) next = fmin(next, 60);
        }
        if (!isfinite(next)) break;
        t = next;
    }
    /* S4 */
    if (o->exact && o->all_at_start && o->nclasses == 1)
        for (int i = 0; i < n; i++)
            if (J[i].was_head && J[i].started) CHECK(J[i].start <= J[i].first_reservation + 1e-9, "sim %d: job %d started at %.2f after its reservation %.2f", sim, i, J[i].start, J[i].first_reservation);
    /* S2, one size: exactly class then submission */
    if (o->equal_size && o->all_at_start) {
        for (int k = 1; k < nstarted; k++) {
            const SimJob *x = &J[started_order[k - 1]], *y = &J[started_order[k]];
            CHECK(x->cls < y->cls || (x->cls == y->cls && started_order[k - 1] < started_order[k]), "sim %d: start order broken at %d", sim, k);
        }
    }
    /* every job within the budget eventually runs */
    for (int i = 0; i < n; i++)
        if (J[i].cores <= b.cores && J[i].mem <= b.memory_mb) CHECK(J[i].started, "sim %d: job %d within the budget never started", sim, i);
}

static QueueSchedJob mk(int cls, long long seq, int cores, double mem, double est, bool running, double started_at) {
    return (QueueSchedJob){cls, seq, cores, mem, est, running, started_at, 0, 0, NAN};
}

static void by_hand(void) {
    QueueSchedParams p = {{4, 4000, -1, -1}, 100, true, 3600, 60};
    /* a 2-core job runs until 110; the head needs 4 cores (reserved at 110); a 2-core job of 5 s fits before it, one of 20 s does not */
    QueueSchedJob a[] = {mk(1, 1, 2, 100, 10, true, 100), mk(1, 2, 4, 100, 30, false, 0), mk(1, 3, 2, 100, 5, false, 0)};
    queue_schedule(&p, a, 3);
    CHECK(a[1].decision == QUEUE_START_NO && fabs(a[1].reserved_at - 110) < 1e-9, "the head is reserved at 110 (got %g)", a[1].reserved_at);
    CHECK(a[2].decision == QUEUE_START_BACKFILL, "a job ending before the reservation is backfilled");
    QueueSchedJob a2[] = {mk(1, 1, 2, 100, 10, true, 100), mk(1, 2, 4, 100, 30, false, 0), mk(1, 4, 2, 100, 20, false, 0)};
    queue_schedule(&p, a2, 3);
    CHECK(a2[2].decision == QUEUE_START_NO && a2[2].why == QUEUE_WAIT_RESERVATION, "a job ending after the reservation waits (why %d)", a2[2].why);
    /* without an estimate it never starts ahead of the reservation it could delay */
    QueueSchedJob b[] = {mk(1, 1, 2, 100, 10, true, 100), mk(1, 2, 4, 100, 30, false, 0), mk(1, 3, 1, 100, 0, false, 0)};
    queue_schedule(&p, b, 3);
    CHECK(b[2].decision == QUEUE_START_NO, "a job without an estimate does not backfill into a reservation");
    /* but it starts when it fits beside the reservation for ever (the head needs 2 of the 4 cores) */
    QueueSchedJob c[] = {mk(1, 1, 3, 100, 10, true, 100), mk(1, 2, 2, 100, 30, false, 0), mk(1, 3, 1, 100, 0, false, 0)};
    queue_schedule(&p, c, 3);
    CHECK(c[1].decision == QUEUE_START_NO && c[2].decision == QUEUE_START_BACKFILL, "a job without an estimate that fits beside the reservation starts (%d %d)", c[1].decision,
          c[2].decision);
    /* a job larger than the budget never starts and blocks nobody */
    QueueSchedJob d[] = {mk(0, 1, 5, 100, 10, false, 0), mk(1, 2, 1, 100, 0, false, 0)};
    queue_schedule(&p, d, 2);
    CHECK(d[0].decision == QUEUE_START_NO && d[0].why == QUEUE_WAIT_OVER_BUDGET && d[1].decision == QUEUE_START_IN_ORDER, "a job over the budget blocks nobody");
    /* the window: closed, an overnight job waits while a session job waits, starts when none waits */
    p.window_open = false;
    QueueSchedJob e[] = {mk(1, 1, 4, 100, 10, true, 100), mk(2, 2, 1, 100, 5, false, 0), mk(1, 3, 4, 100, 5, false, 0)};
    queue_schedule(&p, e, 3);
    CHECK(e[1].decision == QUEUE_START_NO && e[1].why == QUEUE_WAIT_WINDOW, "overnight waits outside its window while a session job waits");
    QueueSchedJob f[] = {mk(1, 1, 2, 100, 10, true, 100), mk(2, 2, 1, 100, 5, false, 0)};
    queue_schedule(&p, f, 2);
    CHECK(f[1].decision == QUEUE_START_IN_ORDER, "overnight starts outside its window when no other class waits");
    QueueSchedJob f2[] = {mk(0, 1, 9, 100, 10, false, 0), mk(2, 2, 1, 100, 5, false, 0)};
    queue_schedule(&p, f2, 2);
    CHECK(f2[0].why == QUEUE_WAIT_OVER_BUDGET && f2[1].decision == QUEUE_START_IN_ORDER, "a job larger than the budget holds no overnight job back");
    p.window_open = true;
    QueueSchedJob g[] = {mk(1, 1, 3, 100, 10, true, 100), mk(2, 2, 1, 100, 5, false, 0), mk(1, 3, 4, 100, 5, false, 0)};
    queue_schedule(&p, g, 3);
    CHECK(g[1].decision == QUEUE_START_BACKFILL, "inside its window an overnight job may backfill like any other");
    /* classes before submission: an interactive job submitted last starts first */
    QueueSchedJob h[] = {mk(2, 1, 2, 100, 5, false, 0), mk(1, 2, 2, 100, 5, false, 0), mk(0, 3, 2, 100, 5, false, 0)};
    p.budget.cores = 2;
    queue_schedule(&p, h, 3);
    CHECK(h[2].decision == QUEUE_START_IN_ORDER && h[0].decision == QUEUE_START_NO && h[1].decision == QUEUE_START_NO, "the interactive job starts first");
    /* memory binds as cores do */
    p.budget.cores = 8;
    p.budget.memory_mb = 1000;
    QueueSchedJob k[] = {mk(1, 1, 1, 700, 10, true, 100), mk(1, 2, 1, 400, 5, false, 0), mk(1, 3, 1, 300, 5, false, 0)};
    queue_schedule(&p, k, 3);
    CHECK(k[1].decision == QUEUE_START_NO && k[1].why == QUEUE_WAIT_RESOURCES && k[2].decision == QUEUE_START_BACKFILL, "memory binds; a smaller job backfills (%d %d)", k[1].decision,
          k[2].decision);
}

int main(void) {
    printf("== the scheduler by hand (S7)\n");
    by_hand();
    printf("== random simulations: budget, order, plan, overnight, liveness (S1, S2, S3, S5, S6)\n");
    for (int s = 0; s < 3000; s++) {
        SimOpts o = {irand(1, 3), false, urand() < 0.3, false, true, urand() < 0.5};
        simulate(&o, s);
    }
    printf("== one size, all present: no backfill, exact class-then-submission order (S2)\n");
    for (int s = 0; s < 500; s++) {
        SimOpts o = {irand(1, 3), urand() < 0.5, true, true, false, false};
        simulate(&o, 10000 + s);
    }
    printf("== one class, exact estimates: no first waiting job starts after its reservation (S4)\n");
    for (int s = 0; s < 1500; s++) {
        SimOpts o = {1, true, true, false, false, false};
        simulate(&o, 20000 + s);
    }
    printf("\nQUEUE SCHEDULER: %d passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
