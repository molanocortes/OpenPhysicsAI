/* macsoc.c - what an Apple silicon Mac's processor and GPU are doing, once a second, without administrator rights
 * (tools/bench/RESULTS.md): the clock and the busy cores of each CPU cluster, the CPU, GPU and memory power, the GPU's
 * busy share, clock and temperature. bench.py runs it beside every test on the Mac, so that a number measured on a
 * shared, fanless machine carries the conditions it was measured in (a hot chassis lowers the clock; other work takes
 * the cores).
 *
 *   clang -O2 macsoc.c -o macsoc -framework CoreFoundation -framework IOKit -lIOReport
 *   ./macsoc [INTERVAL_MS] [SECONDS]        one JSON line per interval, until SECONDS (0: until stopped)
 *
 * The figures come from IOReport, the counters Activity Monitor and powermetrics read: per core, the time spent in each
 * performance state ("CPU Stats", "CPU Core Performance States"), whose clocks are the machine's own table in its
 * device tree (pmgr's voltage-states, matched to a cluster by their number); the energy counters ("Energy Model", in
 * mJ or nJ); the GPU's performance states and temperature sensors ("GPU Stats"). libIOReport is a private interface of
 * macOS: its declarations below are the ones open-source monitors use (MIT-licensed macmon, for one), not Apple's. */
#include <CoreFoundation/CoreFoundation.h>
#include <IOKit/IOKitLib.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

typedef struct __IOReportSubscriptionCF *IOReportSubscriptionRef;
extern CFMutableDictionaryRef IOReportCopyChannelsInGroup(CFStringRef, CFStringRef, uint64_t, uint64_t, uint64_t);
extern void IOReportMergeChannels(CFMutableDictionaryRef, CFMutableDictionaryRef, CFTypeRef);
extern IOReportSubscriptionRef IOReportCreateSubscription(void *, CFMutableDictionaryRef, CFMutableDictionaryRef *, uint64_t,
                                                          CFTypeRef);
extern CFDictionaryRef IOReportCreateSamples(IOReportSubscriptionRef, CFMutableDictionaryRef, CFTypeRef);
extern CFDictionaryRef IOReportCreateSamplesDelta(CFDictionaryRef, CFDictionaryRef, CFTypeRef);
extern CFStringRef IOReportChannelGetGroup(CFDictionaryRef);
extern CFStringRef IOReportChannelGetSubGroup(CFDictionaryRef);
extern CFStringRef IOReportChannelGetChannelName(CFDictionaryRef);
extern CFStringRef IOReportChannelGetUnitLabel(CFDictionaryRef);
extern int32_t IOReportStateGetCount(CFDictionaryRef);
extern CFStringRef IOReportStateGetNameForIndex(CFDictionaryRef, int32_t);
extern int64_t IOReportStateGetResidency(CFDictionaryRef, int32_t);
extern int64_t IOReportSimpleGetIntegerValue(CFDictionaryRef, int32_t);

#define MAXF 32
typedef struct {
    int n;
    double mhz[MAXF];
} Table;
static Table tables[16];
static int ntables;
static volatile sig_atomic_t quit;

static void on_signal(int s) {
    (void)s;
    quit = 1;
}

static void str(CFStringRef c, char *b, size_t n) {
    b[0] = 0;
    if (c) CFStringGetCString(c, b, (CFIndex)n, kCFStringEncodingUTF8);
}

/* pmgr's voltage-states*-sram: pairs of little-endian 32-bit (frequency in Hz, voltage) */
static void read_tables(void) {
    io_iterator_t it;
    if (IOServiceGetMatchingServices(0, IOServiceMatching("AppleARMIODevice"), &it) != KERN_SUCCESS) return;
    io_object_t e;
    while ((e = IOIteratorNext(it))) {
        io_name_t name;
        if (IORegistryEntryGetName(e, name) == KERN_SUCCESS && !strcmp(name, "pmgr")) {
            for (int k = 0; k < 16 && ntables < 16; k++) {
                char key[64];
                snprintf(key, sizeof key, "voltage-states%d-sram", k);
                CFStringRef ck = CFStringCreateWithCString(NULL, key, kCFStringEncodingUTF8);
                CFTypeRef v = IORegistryEntryCreateCFProperty(e, ck, kCFAllocatorDefault, 0);
                CFRelease(ck);
                if (!v) continue;
                if (CFGetTypeID(v) == CFDataGetTypeID()) {
                    const uint8_t *p = CFDataGetBytePtr(v);
                    CFIndex len = CFDataGetLength(v);
                    Table t = {0};
                    for (CFIndex i = 0; i + 8 <= len && t.n < MAXF; i += 8) {
                        uint32_t hz = (uint32_t)p[i] | (uint32_t)p[i + 1] << 8 | (uint32_t)p[i + 2] << 16 | (uint32_t)p[i + 3] << 24;
                        if (hz) t.mhz[t.n++] = hz / 1e6;
                    }
                    if (t.n) tables[ntables++] = t;
                }
                CFRelease(v);
            }
        }
        IOObjectRelease(e);
    }
    IOObjectRelease(it);
}

/* the table with as many clocks as the cluster has active states (the highest such table when two match) */
static const Table *table_for(int states) {
    const Table *best = NULL;
    for (int i = 0; i < ntables; i++)
        if (tables[i].n == states && (!best || tables[i].mhz[tables[i].n - 1] > best->mhz[best->n - 1])) best = &tables[i];
    return best;
}

typedef struct {
    double busy, active_mhz_res, active_res;
} Cluster;

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

int main(int argc, char **argv) {
    int interval_ms = argc > 1 ? atoi(argv[1]) : 1000;
    double seconds = argc > 2 ? atof(argv[2]) : 0;
    if (interval_ms < 50) interval_ms = 50;
    signal(SIGTERM, on_signal);
    signal(SIGINT, on_signal);
    read_tables();
    CFMutableDictionaryRef ch = IOReportCopyChannelsInGroup(CFSTR("CPU Stats"), CFSTR("CPU Core Performance States"), 0, 0, 0);
    CFMutableDictionaryRef en = IOReportCopyChannelsInGroup(CFSTR("Energy Model"), NULL, 0, 0, 0);
    CFMutableDictionaryRef gp = IOReportCopyChannelsInGroup(CFSTR("GPU Stats"), NULL, 0, 0, 0);
    if (!ch || !en || !gp) {
        fprintf(stderr, "macsoc: IOReport has no CPU, energy or GPU channels here\n");
        return 1;
    }
    IOReportMergeChannels(ch, en, NULL);
    IOReportMergeChannels(ch, gp, NULL);
    CFMutableDictionaryRef subbed = NULL;
    IOReportSubscriptionRef sub = IOReportCreateSubscription(NULL, ch, &subbed, 0, NULL);
    if (!sub) {
        fprintf(stderr, "macsoc: no IOReport subscription\n");
        return 1;
    }
    double t0 = now(), tp = t0;
    CFDictionaryRef prev = IOReportCreateSamples(sub, subbed, NULL);
    printf("{\"tables_mhz\":[");
    for (int i = 0; i < ntables; i++) printf("%s[%.0f,%.0f,%d]", i ? "," : "", tables[i].mhz[0], tables[i].mhz[tables[i].n - 1], tables[i].n);
    printf("]}\n");
    fflush(stdout);
    while (!quit && (seconds <= 0 || now() - t0 < seconds)) {
        usleep((useconds_t)interval_ms * 1000);
        CFDictionaryRef cur = IOReportCreateSamples(sub, subbed, NULL);
        double tn = now(), dt = tn - tp;
        CFDictionaryRef d = IOReportCreateSamplesDelta(prev, cur, NULL);
        CFRelease(prev);
        prev = cur;
        tp = tn;
        if (!d) continue;
        Cluster P = {0}, E = {0};
        double cpu_mj = 0, p_mj = 0, e_mj = 0, gpu_nj = 0, dram_mj = 0, gpu_res = 0, gpu_on = 0, gpu_mhz_res = 0, gpu_c = 0;
        int gpu_known = 1;
        CFArrayRef arr = CFDictionaryGetValue(d, CFSTR("IOReportChannels"));
        for (CFIndex i = 0; arr && i < CFArrayGetCount(arr); i++) {
            CFDictionaryRef c = CFArrayGetValueAtIndex(arr, i);
            char gr[64], sg[96], nm[96], un[16];
            str(IOReportChannelGetGroup(c), gr, sizeof gr);
            str(IOReportChannelGetSubGroup(c), sg, sizeof sg);
            str(IOReportChannelGetChannelName(c), nm, sizeof nm);
            if (!strcmp(gr, "CPU Stats") && !strcmp(sg, "CPU Core Performance States")) {
                Cluster *cl = !strncmp(nm, "PCPU", 4) ? &P : !strncmp(nm, "ECPU", 4) ? &E : NULL;
                if (!cl) continue;
                int n = IOReportStateGetCount(c), active = 0;
                for (int k = 0; k < n; k++) {
                    char st[32];
                    str(IOReportStateGetNameForIndex(c, k), st, sizeof st);
                    if (strcmp(st, "IDLE") && strcmp(st, "DOWN") && strcmp(st, "OFF")) active++;
                }
                const Table *tb = table_for(active);
                double total = 0, act = 0;
                int a = 0;
                for (int k = 0; k < n; k++) {
                    char st[32];
                    str(IOReportStateGetNameForIndex(c, k), st, sizeof st);
                    double r = (double)IOReportStateGetResidency(c, k);
                    total += r;
                    if (strcmp(st, "IDLE") && strcmp(st, "DOWN") && strcmp(st, "OFF")) {
                        act += r;
                        if (tb) cl->active_mhz_res += r * tb->mhz[a];
                        a++;
                    }
                }
                if (total > 0) cl->busy += act / total;
                cl->active_res += act;
            } else if (!strcmp(gr, "Energy Model")) {
                str(IOReportChannelGetUnitLabel(c), un, sizeof un);
                double v = (double)IOReportSimpleGetIntegerValue(c, 0);
                double mj = !strcmp(un, "nJ") ? v / 1e6 : !strcmp(un, "uJ") ? v / 1e3 : v;
                if (!strcmp(nm, "CPU Energy")) cpu_mj = mj;
                else if (!strcmp(nm, "PCPU")) p_mj = mj;
                else if (!strcmp(nm, "ECPU")) e_mj = mj;
                else if (!strcmp(nm, "GPU Energy")) gpu_nj = mj * 1e6;
                else if (!strcmp(nm, "DRAM")) dram_mj = mj;
            } else if (!strcmp(gr, "GPU Stats") && !strcmp(sg, "GPU Performance States") && !strcmp(nm, "GPUPH")) {
                int n = IOReportStateGetCount(c);
                const Table *tb = NULL;
                for (int i2 = 0; i2 < ntables; i2++) /* the GPU's table: the one whose top clock is under 2 GHz */
                    if (tables[i2].mhz[tables[i2].n - 1] < 2000 && (!tb || tables[i2].n > tb->n)) tb = &tables[i2];
                for (int k = 0; k < n; k++) {
                    double r = (double)IOReportStateGetResidency(c, k);
                    gpu_res += r;
                    if (k > 0) { /* state 0 is OFF; P1, P2 ... in the order of the table's clocks */
                        gpu_on += r;
                        if (tb && k - 1 < tb->n) gpu_mhz_res += r * tb->mhz[k - 1];
                        else if (r > 0) gpu_known = 0;
                    }
                }
            } else if (!strcmp(gr, "GPU Stats") && !strcmp(sg, "Temperature")) {
                size_t L = strlen(nm);
                if (L > 7 && !strcmp(nm + L - 7, " Latest")) {
                    double v = (double)IOReportSimpleGetIntegerValue(c, 0);
                    if (v > gpu_c) gpu_c = v;
                }
            }
        }
        CFRelease(d);
        printf("{\"t\":%.2f,\"p_busy\":%.3f,\"p_ghz\":%.3f,\"e_busy\":%.3f,\"e_ghz\":%.3f,\"cpu_w\":%.3f,\"p_w\":%.3f,"
               "\"e_w\":%.3f,\"gpu_w\":%.3f,\"dram_w\":%.3f,\"gpu_busy\":%.3f,\"gpu_mhz\":%.0f,\"gpu_c\":%.0f}\n",
               tn - t0, P.busy, P.active_res > 0 ? P.active_mhz_res / P.active_res / 1000 : 0, E.busy,
               E.active_res > 0 ? E.active_mhz_res / E.active_res / 1000 : 0, cpu_mj / 1000 / dt, p_mj / 1000 / dt,
               e_mj / 1000 / dt, gpu_nj / 1e9 / dt, dram_mj / 1000 / dt, gpu_res > 0 ? gpu_on / gpu_res : 0,
               gpu_on > 0 && gpu_known ? gpu_mhz_res / gpu_on : 0, gpu_c);
        fflush(stdout);
    }
    return 0;
}
