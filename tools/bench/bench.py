#!/usr/bin/env python3
"""bench.py - one fair, repeatable comparison of the computers that run OpenPhysicsAI's simulations.

Run on each machine from a checkout of the repository; on a compute node as a detached job of tools/remote.py, so
that it outlives the connection (docs/compute-nodes.md). The methods, the criteria for a valid result (written before
the first run) and the results are in tools/bench/RESULTS.md.

    python3 tools/bench/bench.py run --machine NAME [--tests ID,...] [--out FILE] [--scratch DIR] [--now]
    python3 tools/bench/bench.py background [SECONDS]          what else this machine is doing, as the tests record it
    python3 tools/bench/bench.py follow --out FILE [--hours H]  (on the Mac) keep the compute monitor's samples of the nodes
    python3 tools/bench/bench.py merge --out BENCH.json [--monitor FILE] RESULT.json...   the monitor page's bench.json

Tests: fp-peak-1, fp-peak-all (fpeak.c, bursts of 3 s), stream-1, stream-all (stream.c), fp-sustained-all (fpeak.c for
4 minutes), build (make -jN headless from clean), lab (build/labrun tools/bench/lab_dmr.json), lbm-cpu and lbm-gpu
(build/labrun tools/bench/lbm_sphere_*.json; the GPU one is the Mac's Metal engine), fe (navier-ctl study run
examples/bracket_comparison/study.json).

Every run records the machine's other load: other_cpus, the logical CPUs kept busy by work that is not the test's,
averaged over the run (machine-wide CPU time from /proc/stat or the Mach host statistics, minus the CPU time of the
test's own processes), with the load average and the swap in use. On Linux it also splits that load by scheduling
class: work at idle priority (SCHED_IDLE) yields to the test by its own design; any other work is protected: a run
starts only after 20 s in which no other work outside the idle class ran, and stops at once (its result discarded
and the run repeated later) when such work wants the processors, so that the benchmark never slows another job. On
the Mac, macsoc.c records the clusters' clocks and the CPU and GPU power beside every run.
"""
import argparse
import collections
import ctypes
import ctypes.util
import hashlib
import json
import os
import platform
import re
import resource
import select
import shutil
import signal
import statistics
import subprocess
import sys
import threading
import time
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
LINUX = sys.platform.startswith("linux")
MAC = sys.platform == "darwin"
NCPU = os.cpu_count() or 1
ME = os.getpid()

# ---------------------------------------------------------------- the criteria (RESULTS.md, written before the first run)
OTHER_MAX = 0.5        # a run is valid when other work kept at most half a logical CPU busy, averaged over the run
SPREAD_MAX = 5.0       # per cent: (largest - smallest) / median of the kept runs or repeats
GATE_QUIET = 0.3       # a node's run starts after GATE_WINDOW seconds with less than this much other work
GATE_WINDOW = 20
ABORT_WAITING = 1.0    # Linux: other threads (not idle priority) waiting to run, on average over 3 s: stop the run
ABORT_BUSY = 0.5       # Linux: other work (not idle priority) using this many CPUs, on average over 3 s: stop the run
MAC_IDLE_S = 600       # the Mac, before a long test: the owner idle at least ten minutes (HIDIdleTime) ...
MAC_FREE_PCT = 40      # ... and memory_pressure reporting over 40 % free
REST_S = 30            # rest between two runs of a long test, as in tools/monitor/powertest.sh (the desktop's supply)
WINDOW_S = 60          # the first and the last minute of a long run, for burst against sustained
SCHED_IDLE = 5


def T(id, title, unit, higher, kind, threads, long_, method, mac_only=False):
    return dict(id=id, title=title, unit=unit, higher=higher, kind=kind, threads=threads, long=long_, method=method,
                mac_only=mac_only)


TESTS = collections.OrderedDict((t["id"], t) for t in [
    T("fp-peak-1", "Peak floating point (FP64), one core", "GFLOP/s", True, "best", 1, False,
      "fpeak.c: fused multiply-adds held in registers, double precision, vectorised by the machine's clang -O3 "
      "(-march=native / -mcpu=native), 48 to 64 independent accumulators, every count checked exactly against its "
      "closed form; best of 5 bursts of 3 s on one thread"),
    T("fp-peak-all", "Peak floating point (FP64), all cores", "GFLOP/s", True, "best", 0, False,
      "fpeak.c as above on every logical CPU, the threads' rates over the same 3 s summed; best of 5 bursts"),
    T("stream-1", "Memory bandwidth, STREAM triad, one thread", "GB/s", True, "best", 1, False,
      "stream.c: McCalpin's STREAM triad a = b + q c (3 x 8 bytes counted per element), arrays of 20 million "
      "doubles (480 MB, over 4 x every machine's caches), best of 19 timed passes, every element checked; one thread"),
    T("stream-all", "Memory bandwidth, STREAM triad, all threads", "GB/s", True, "best", 0, False,
      "stream.c as above, every logical CPU sharing each pass in blocks of 32768 elements"),
    T("fp-sustained-all", "Sustained floating point (FP64), all cores, last of 4 minutes", "GFLOP/s", True,
      "sustained", 0, True,
      "fpeak.c on every logical CPU for 240 s without a pause, its rate printed every 10 s; the result is the mean "
      "of the last minute, beside the first minute's: how much a machine slows as it warms"),
    T("build", "Engine build from clean, make -jN headless", "s", False, "median3", 0, True,
      "make -jN headless with N = logical CPUs, from clean, in a fresh copy of the same tree (Makefile, src/, "
      "tools/ of one commit, hashed on every machine), the machine's own clang; median of 3 runs"),
    T("lab", "Lab simulation: double Mach reflection, 2D AMR (fixed size)", "s", False, "median3", 0, True,
      "build/labrun tools/bench/lab_dmr.json: examples/lab/double_mach_reflection.json (Woodward and Colella's "
      "Mach 10 shock on a 30 degree wedge, Euler with HLLC on block AMR with cut cells, double precision) with its "
      "size fixed (AMR level 2, end time 0.25, 20 frames); the engine's own thread count (4 performance cores on the "
      "Mac, 8 threads on Linux); median of 3 runs, the rate of the first and the last minute in cell updates"),
    T("lbm-cpu", "Lab flow: 3D lattice Boltzmann on the CPU, FP64", "MLUPS", True, "median3", 0, True,
      "build/labrun tools/bench/lbm_sphere_cpu.json: examples/lab/sphere_wake_3d.json (D3Q19, 192 x 96 x 96 = 1.77 "
      "million cells, a sphere at Re 300) for 2289 steps on the double-precision CPU engine, the engine's own thread "
      "count; million lattice-cell updates per second as the solver reports them; median of 3 runs"),
    T("lbm-gpu", "Lab flow: 3D lattice Boltzmann on the GPU (Metal, FP32)", "MLUPS", True, "median3", 0, True,
      "the same scenario and steps on the engine's Metal GPU path (single precision, populations stored shifted; "
      "agrees with the CPU engine's drag to 5e-6, docs/lab/flow.md); the Mac only: the engine has no GPU path on "
      "Linux; median of 3 runs", mac_only=True),
    T("fe", "Finite elements: bracket comparison study (navier-ctl)", "s", False, "median3", 0, True,
      "navier-ctl study run examples/bracket_comparison/study.json: 16 static structural analyses of two brackets "
      "on voxel meshes of 4, 2 and 1 mm (the largest about 53,000 elements), sparse Cholesky, the engine's own thread "
      "count; every displacement checked against expected_output; median of 3 runs"),
])
SHORT = [t for t, v in TESTS.items() if not v["long"]]
# the tests whose work is fixed and the same on every machine, done by one process that never spins while it waits:
# the operations they count on a node, over the instructions the Mac retires for them, give the M2's FLOP per instruction
RATIO_TESTS = ("stream-1", "lab", "lbm-cpu", "fe")


def log(msg):
    print("%s %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg), flush=True)


# ---------------------------------------------------------------- what the machine is doing (CPU time, by class)

class MacHost:
    """the Mach host's CPU ticks (user, system, idle, nice), summed over the CPUs"""

    def __init__(self):
        self.lib = ctypes.CDLL(ctypes.util.find_library("c"))
        self.lib.mach_host_self.restype = ctypes.c_uint
        self.host = self.lib.mach_host_self()

    def ticks(self):
        info = (ctypes.c_uint * 4)()
        count = ctypes.c_uint(4)
        if self.lib.host_statistics(self.host, 3, ctypes.byref(info), ctypes.byref(count)) != 0:  # HOST_CPU_LOAD_INFO
            raise OSError("host_statistics failed")
        user, system, idle, nice = info
        return dict(normal=user + system, nice=nice, idle=idle, steal=0, total=user + system + idle + nice)


MACHOST = MacHost() if MAC else None


def cpu_ticks():
    if MAC:
        return MACHOST.ticks()
    with open("/proc/stat") as f:
        v = [int(x) for x in f.readline().split()[1:9]]
    v += [0] * (8 - len(v))
    user, nice, system, idle, iowait, irq, softirq, steal = v
    return dict(normal=user + system + irq + softirq, nice=nice, idle=idle + iowait, steal=steal, total=sum(v))


def busy_cpus(a, b, key=("normal", "nice")):
    """logical CPUs busy on average between two tick readings"""
    total = b["total"] - a["total"]
    return NCPU * sum(b[k] - a[k] for k in key) / total if total > 0 else 0.0


HZ = os.sysconf("SC_CLK_TCK") if LINUX else 100


def scan():
    """Linux: every process (session, policy, its own CPU ticks; not its children's, which a parent collects in one
    jump when a child ends) and every runnable thread"""
    procs, waiting = {}, []
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        try:
            with open("/proc/%s/stat" % d) as f:
                s = f.read()
            r = s[s.rindex(")") + 2:].split()
            procs[(int(d), r[19])] = (int(r[3]), int(r[38]), int(r[11]) + int(r[12]))
            for t in os.listdir("/proc/%s/task" % d):
                with open("/proc/%s/task/%s/stat" % (d, t)) as f:
                    ts = f.read()
                tr = ts[ts.rindex(")") + 2:].split()
                if tr[0] == "R":
                    waiting.append((int(d), int(tr[3]), int(tr[38])))
        except (OSError, ValueError, IndexError):
            continue
    return procs, waiting


def others(prev, cur, mine_sid):
    """CPU seconds, between two scans, of the processes that are not the test's, this script's or the kernel's:
    (those of idle priority, SCHED_IDLE; all the others)"""
    idle = other = 0
    for key, (sid, policy, ticks) in cur.items():
        if key[0] == ME or sid == mine_sid or sid == 0:
            continue
        d = max(0, ticks - (prev[key][2] if key in prev else 0))
        if policy == SCHED_IDLE:
            idle += d
        else:
            other += d
    return idle / HZ, other / HZ


def others_waiting(waiting, mine_sid):
    """runnable threads that are not the test's, not this script's, not the kernel's and not of idle priority"""
    return sum(1 for pid, sid, policy in waiting if pid != ME and sid != mine_sid and sid != 0 and policy != SCHED_IDLE)


def loadavg():
    if MAC:
        out = subprocess.run(["sysctl", "-n", "vm.loadavg"], capture_output=True, text=True).stdout
        return [float(x) for x in out.strip("{} \n").split()[:3]]
    with open("/proc/loadavg") as f:
        return [float(x) for x in f.read().split()[:3]]


def memory():
    """swap in use and memory available, in GB"""
    if MAC:
        out = subprocess.run(["sysctl", "-n", "vm.swapusage"], capture_output=True, text=True).stdout
        m = re.search(r"used = ([\d.]+)M", out)
        return dict(swap_used_gb=round(float(m.group(1)) / 1024, 2) if m else None)
    info = {}
    with open("/proc/meminfo") as f:
        for line in f:
            k, v = line.split(":", 1)
            info[k] = int(v.split()[0])
    return dict(swap_used_gb=round((info.get("SwapTotal", 0) - info.get("SwapFree", 0)) / 2 ** 20, 2),
                available_gb=round(info.get("MemAvailable", 0) / 2 ** 20, 2))


def mac_owner_idle_s():
    out = subprocess.run(["ioreg", "-c", "IOHIDSystem"], capture_output=True, text=True).stdout
    m = re.search(r'"HIDIdleTime"\s*=\s*(\d+)', out)
    return int(m.group(1)) / 1e9 if m else None


def mac_memory_free_pct():
    out = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout
    m = re.search(r"free percentage:\s*(\d+)%", out)
    return int(m.group(1)) if m else None


def conditions():
    """the conditions a run starts in: load average, swap, and on the Mac the owner and memory_pressure"""
    c = dict(loadavg=loadavg(), **memory())
    if MAC:
        c.update(owner_idle_s=mac_owner_idle_s(), memory_free_pct=mac_memory_free_pct())
    return c


def sample_background(seconds, mine_sid=None, every=1.0):
    """the other load over the next SECONDS, while nothing of the benchmark runs (processes scanned EVERY seconds)"""
    a, ta = cpu_ticks(), time.time()
    ru0 = resource.getrusage(resource.RUSAGE_SELF)
    out = {}
    if LINUX:
        prev, _ = scan()
        idle = 0.0
        wait = []
        end = time.time() + seconds
        while time.time() < end:
            time.sleep(every)
            cur, waiting = scan()
            idle += others(prev, cur, mine_sid)[0]
            wait.append(others_waiting(waiting, mine_sid))
            prev = cur
    else:
        time.sleep(seconds)
    b, tb = cpu_ticks(), time.time()
    ru1 = resource.getrusage(resource.RUSAGE_SELF)
    selfcpu = (ru1.ru_utime + ru1.ru_stime - ru0.ru_utime - ru0.ru_stime) / max(tb - ta, 1e-9)
    other = max(0.0, busy_cpus(a, b) - selfcpu)
    out["other_cpus"] = round(other, 3)
    if LINUX:
        out["idle_class_cpus"] = round(idle / (tb - ta), 3)
        out["other_not_idle_cpus"] = round(max(0.0, other - out["idle_class_cpus"]), 3)
        out["others_waiting_mean"] = round(sum(wait) / len(wait), 2) if wait else 0.0
        out["steal_cpus"] = round(busy_cpus(a, b, ("steal",)), 3)
    out.update(conditions())
    return out


# ---------------------------------------------------------------- counting the work: FLOPs on a node, instructions on the Mac

# On a node the operations come from the compute monitor's recorder (tools/monitor/node_sampler.py), which counts
# FP_ARITH_INST_RETIRED and instructions on every CPU every two seconds: over a run's minutes, on a node where nothing
# else outside the idle class may run, they are the run's own (the merge reads them; see monitor_view). A per-process
# counter of our own cannot count beside it: the recorder's events take every counter of the processor.

LIBPROC = ctypes.CDLL("/usr/lib/libproc.dylib") if MAC else None


def mac_counts(pid):
    """the Mac: a process's own retired instructions and cycles, all cores and the performance cores, and its energy
    (proc_pid_rusage, RUSAGE_INFO_V6; it also answers for a process that has ended and is not yet reaped)"""
    buf = (ctypes.c_uint64 * 64)()
    if LIBPROC.proc_pid_rusage(ctypes.c_int(pid), ctypes.c_int(6), ctypes.byref(buf)) != 0:
        return dict(error="proc_pid_rusage failed")
    return dict(instructions=buf[31], cycles=buf[32], p_instructions=buf[40], p_cycles=buf[41],
                energy_j=round(buf[42] / 1e9, 3), p_energy_j=round(buf[43] / 1e9, 3))


def wait_exit(p, timeout):
    """the Mac: wait until the process has ended without reaping it, so that its counts can still be read"""
    kq = select.kqueue()
    try:
        ev = select.kevent(p.pid, filter=select.KQ_FILTER_PROC, flags=select.KQ_EV_ADD | select.KQ_EV_ONESHOT,
                           fflags=select.KQ_NOTE_EXIT)
        try:
            got = kq.control([ev], 1, timeout)
        except ProcessLookupError:  # it has already ended
            return True
        return bool(got)
    finally:
        kq.close()


# ---------------------------------------------------------------- the Mac's own telemetry (macsoc.c)

SOC_KEYS = ("p_busy", "p_ghz", "e_busy", "e_ghz", "cpu_w", "p_w", "e_w", "gpu_w", "dram_w", "gpu_busy", "gpu_mhz")


class Soc:
    """macsoc beside a run: one sample a second of the clusters' clocks and the power"""

    def __init__(self, exe):
        self.samples = []
        self.start = time.monotonic()
        self.p = subprocess.Popen([exe, "1000"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        self.t = threading.Thread(target=self.read, daemon=True)
        self.t.start()

    def read(self):
        for line in self.p.stdout:
            try:
                r = json.loads(line)
            except ValueError:
                continue
            if "t" in r:
                self.samples.append({k: r.get(k) for k in ("t",) + SOC_KEYS})

    def stop(self):
        self.p.terminate()
        try:
            self.p.wait(timeout=5)
        except subprocess.TimeoutExpired:
            self.p.kill()
        self.t.join(timeout=5)
        return self.samples


def soc_summary(samples, t0, t1):
    """the mean of each telemetry figure over [t0, t1] (seconds from the start of the run); the clocks are weighted by
    how busy the cluster was"""
    s = [x for x in samples if t0 <= x["t"] <= t1 + 1.0]
    if not s:
        return None
    out = {}
    for k in SOC_KEYS:
        if k in ("p_ghz", "e_ghz"):
            w = [(x[k], x[k[0] + "_busy"]) for x in s if x[k]]
            out[k] = round(sum(a * b for a, b in w) / sum(b for a, b in w), 3) if w and sum(b for a, b in w) > 0 else None
        elif k == "gpu_mhz":
            w = [(x[k], x["gpu_busy"]) for x in s if x[k]]
            out[k] = round(sum(a * b for a, b in w) / sum(b for a, b in w)) if w and sum(b for a, b in w) > 0 else None
        else:
            out[k] = round(sum(x[k] or 0 for x in s) / len(s), 3)
    out["samples"] = len(s)
    return out


def windows(total):
    """the first and the last minute of a run of TOTAL seconds (a third of it each when it is shorter than 3 minutes)"""
    w = min(WINDOW_S, total / 3.0)
    return (0.0, w), (total - w, total)


# ---------------------------------------------------------------- running one measured process

class Measured:
    """a command run in its own session, its output lines timed as they arrive, with the machine's other load measured
    around it; on Linux a watcher stops it when another job (outside the idle class) wants the processors"""

    def __init__(self, cmd, cwd, logpath, timeout=None, soc=None):
        self.cmd, self.cwd, self.logpath, self.timeout, self.soc_exe = cmd, cwd, logpath, timeout, soc
        self.aborted = None
        self.lines = []

    def watch(self, sid, stop):
        prev, _ = scan()
        tprev = time.monotonic()
        window = collections.deque(maxlen=3)
        self.idle_class = 0.0
        self.waiting_max = 0
        while not stop.wait(1.0):
            cur, waiting = scan()
            now = time.monotonic()
            idle, other = others(prev, cur, sid)
            self.idle_class += idle
            prev, dt, tprev = cur, now - tprev, now
            n = others_waiting(waiting, sid)
            self.waiting_max = max(self.waiting_max, n)
            window.append((other / dt, n))
            if len(window) == 3 and not self.aborted:
                busy, wait = sum(x[0] for x in window) / 3.0, sum(x[1] for x in window) / 3.0
                if busy >= ABORT_BUSY or wait >= ABORT_WAITING:
                    self.aborted = ("another job outside the idle class ran or waited: %.2f CPUs busy and %.2f "
                                    "threads waiting on average over 3 s" % (busy, wait))
                    try:
                        os.killpg(sid, signal.SIGTERM)
                        time.sleep(3)
                        os.killpg(sid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass

    def reader(self, p, logf, m0):
        for line in p.stdout:
            t = time.monotonic() - m0
            self.lines.append((round(t, 3), line.rstrip("\n")))
            logf.write("[%9.3f] %s" % (t, line))
        logf.flush()

    def run(self):
        bg0 = conditions()
        soc = Soc(self.soc_exe) if self.soc_exe else None
        a = cpu_ticks()
        r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
        s0 = resource.getrusage(resource.RUSAGE_SELF)
        t0 = time.time()
        m0 = time.monotonic()
        with open(self.logpath, "a") as logf:
            logf.write("\n$ %s\n" % " ".join(self.cmd))
            logf.flush()
            p = subprocess.Popen(self.cmd, cwd=self.cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                 bufsize=1, start_new_session=True)
            rd = threading.Thread(target=self.reader, args=(p, logf, m0), daemon=True)
            rd.start()
            stop = threading.Event()
            w = None
            if LINUX:
                w = threading.Thread(target=self.watch, args=(p.pid, stop), daemon=True)
                w.start()
            counts = None
            if MAC:  # the counts of the ended process, read before it is reaped
                if not wait_exit(p, self.timeout):
                    os.killpg(p.pid, signal.SIGKILL)
                    wait_exit(p, 30)
                    self.aborted = "timed out after %d s" % self.timeout
                seconds = time.monotonic() - m0
                counts = mac_counts(p.pid)
                code = p.wait()
            else:
                try:
                    code = p.wait(timeout=self.timeout)
                except subprocess.TimeoutExpired:
                    os.killpg(p.pid, signal.SIGKILL)
                    code = p.wait()
                    self.aborted = "timed out after %d s" % self.timeout
                seconds = time.monotonic() - m0
            stop.set()
            if w:
                w.join()
            rd.join(timeout=10)
        socs = soc.stop() if soc else None  # reaped before the counts below: its own CPU time is ours, not other work
        t1 = time.time()
        b = cpu_ticks()
        r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
        s1 = resource.getrusage(resource.RUSAGE_SELF)
        mine = (r1.ru_utime + r1.ru_stime - r0.ru_utime - r0.ru_stime + s1.ru_utime + s1.ru_stime - s0.ru_utime -
                s0.ru_stime) / seconds
        other = max(0.0, busy_cpus(a, b) - mine)
        bg = dict(other_cpus=round(other, 3), mine_cpus=round(mine, 3), loadavg_start=bg0["loadavg"],
                  loadavg_end=loadavg(), swap_used_gb_start=bg0.get("swap_used_gb"),
                  swap_used_gb_end=memory().get("swap_used_gb"))
        if LINUX:
            idle = self.idle_class / seconds
            bg.update(idle_class_cpus=round(idle, 3), other_not_idle_cpus=round(max(0.0, other - idle), 3),
                      others_waiting_max=self.waiting_max, steal_cpus=round(busy_cpus(a, b, ("steal",)), 3),
                      available_gb_start=bg0.get("available_gb"))
        if MAC:
            bg.update(owner_idle_s=bg0["owner_idle_s"], memory_free_pct=bg0["memory_free_pct"])
        out = dict(code=code, seconds=seconds, start=t0, end=t1, background=bg, aborted=self.aborted, counts=counts)
        if socs is not None:
            first, last = windows(seconds)
            shift = soc.start - m0  # macsoc's t counts from its own start, a moment before the run's
            ss = [dict(x, t=round(x["t"] + shift, 2)) for x in socs]
            out["soc"] = dict(run=soc_summary(ss, 0, seconds), first=soc_summary(ss, *first),
                              last=soc_summary(ss, *last), windows=[first, last],
                              samples=[[x["t"]] + [x[k] for k in SOC_KEYS] for x in ss if 0 <= x["t"] <= seconds + 1])
        return out, self.lines


# ---------------------------------------------------------------- waiting for the right moment

def gate(test, max_wait, quiet_window, cpu_patience):
    """wait until the machine may run TEST. Returns (go, quiet, what was seen, seconds waited).
    A node (Linux): no other work outside the idle class, and for a one-thread test none at all; after MAX_WAIT a run
    still starts over idle-priority work (it yields by design, and the run records it), never over other work.
    The Mac: a short test (seconds) starts when other work keeps under half a CPU busy; a long test needs the owner
    away for ten minutes and memory over 40 % free (the owner's rule), and little other work, or else the owner away
    for CPU_PATIENCE more (the run then states the background). Nothing on the Mac starts past MAX_WAIT."""
    start = time.time()
    single = test["threads"] == 1
    while True:
        bg = sample_background(quiet_window, every=5.0)
        waited = time.time() - start
        if LINUX:
            protected = bg["other_not_idle_cpus"] < GATE_QUIET and bg["others_waiting_mean"] < GATE_QUIET
            quiet = protected and (not single or bg["other_cpus"] < GATE_QUIET)
            if quiet or (protected and waited >= max_wait):
                return True, quiet, bg, waited
        else:
            quiet = bg["other_cpus"] < OTHER_MAX
            idle, free = bg.get("owner_idle_s") or 0, bg.get("memory_free_pct") or 0
            owner = idle >= MAC_IDLE_S and free > MAC_FREE_PCT
            bg["owner_rule_met"] = owner
            if not test["long"] and (quiet or (owner and idle >= MAC_IDLE_S + cpu_patience)):
                return True, quiet, bg, waited
            if test["long"] and owner and (quiet or idle >= MAC_IDLE_S + cpu_patience):
                return True, quiet, bg, waited
        if waited >= max_wait:
            return False, False, bg, waited
        time.sleep(60)  # a busy machine is looked at once a minute (each look costs a few milliseconds)


# ---------------------------------------------------------------- the tests' tools and checks

def compile_flags():
    return ["-mcpu=native"] if platform.machine() in ("arm64", "aarch64") else ["-march=native"]


def compiler_version():
    try:
        return subprocess.run(["clang", "--version"], capture_output=True, text=True).stdout.splitlines()[0]
    except (OSError, IndexError):
        return "?"


def build_tools(scratch):
    """fpeak and stream built for this machine, and on the Mac macsoc"""
    out = {}
    for name in ("fpeak", "stream"):
        exe = os.path.join(scratch, name)
        cmd = ["clang", "-O3"] + compile_flags() + ["-Wall", "-Wextra", "-pthread", os.path.join(HERE, name + ".c"),
                                                     "-o", exe, "-lm"]
        subprocess.run(cmd, check=True)
        out[name] = (exe, " ".join(cmd[:3]))
    if MAC:
        exe = os.path.join(scratch, "macsoc")
        subprocess.run(["clang", "-O2", os.path.join(HERE, "macsoc.c"), "-o", exe, "-framework", "CoreFoundation",
                        "-framework", "IOKit", "-lIOReport"], check=True)
        out["macsoc"] = (exe, "clang -O2")
    return out


def tree_files():
    """the files of the build tree: Makefile, src/ and tools/ as the checkout holds them (no caches), without
    tools/bench itself, which the build does not use (so that this suite's own files never change the tree)"""
    files = ["Makefile"]
    for top in ("src", "tools"):
        for d, dirs, names in os.walk(os.path.join(REPO, top)):
            dirs[:] = sorted(x for x in dirs if x != "__pycache__" and os.path.join(d, x) != HERE)
            files += [os.path.relpath(os.path.join(d, n), REPO) for n in sorted(names)
                      if not n.endswith((".pyc", ".o", ".d")) and n != ".DS_Store"]
    return sorted(files)


def copy_tree(dest):
    if os.path.exists(dest):
        shutil.rmtree(dest)
    h = hashlib.sha256()
    files = tree_files()
    for rel in files:
        src, dst = os.path.join(REPO, rel), os.path.join(dest, rel)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.copy2(src, dst)
        with open(src, "rb") as f:
            data = f.read()
        h.update(rel.encode() + b"\0" + hashlib.sha256(data).digest())
    return h.hexdigest(), len(files)


def clean_tree(tree):
    for rel in ("build", "navier-ctl", "navier-mcp", "navier-server"):
        p = os.path.join(tree, rel)
        if os.path.isdir(p):
            shutil.rmtree(p)
        elif os.path.exists(p):
            os.remove(p)


def last_json(lines, key):
    """the last JSON object among the output lines that holds KEY"""
    found = None
    for _, line in lines:
        line = line.strip()
        if line.startswith("{") and key in line:
            try:
                v = json.loads(line)
            except ValueError:
                continue
            if key in v:
                found = v
    return found


def fe_check(rundir):
    """every load-region displacement of the study against expected_output: the largest relative difference"""
    exp = json.load(open(os.path.join(REPO, "examples", "bracket_comparison", "expected_output", "evidence.json")))
    got = json.load(open(os.path.join(rundir, "evidence.json")))
    worst, n = 0.0, 0
    for de, dg in zip(exp["designs"], got["designs"]):
        for le, lg in zip(de["levels"], dg["levels"]):
            ve = le["quantities"]["load_region_displacement_mm"]
            vg = lg["quantities"]["load_region_displacement_mm"]
            worst = max(worst, abs(vg - ve) / abs(ve))
            n += 1
    return worst, n


def mean_counts(cs):
    """the mean of each count over the runs that have it (the same work counts the same; the spread says how well)"""
    cs = [c for c in cs if c and not c.get("error")]
    if not cs:
        return None
    out = {}
    for k in cs[0]:
        v = [c[k] for c in cs if isinstance(c.get(k), (int, float))]
        if v:
            out[k] = sum(v) / len(v)
            if k in ("flops", "instructions") and len(v) > 1 and out[k]:
                out[k + "_spread_pct"] = round(100.0 * (max(v) - min(v)) / out[k], 3)
    out["runs"] = len(cs)
    return out


def window_rate(points):
    """progress points (t, cumulative work), from the solver's first report to its last -> the work rate over the
    first and the last window of that span (a minute each, or a third of a shorter span), by interpolation"""
    pts = sorted(points)
    if len(pts) < 3 or pts[-1][0] - pts[0][0] <= 0:
        return None

    def at(t):
        for (ta, wa), (tb, wb) in zip(pts, pts[1:]):
            if ta <= t <= tb:
                return wa + (wb - wa) * (t - ta) / (tb - ta) if tb > ta else wb
        return pts[-1][1] if t > pts[-1][0] else pts[0][1]
    span = pts[-1][0] - pts[0][0]
    (f0, f1), (l0, l1) = windows(span)
    f0, f1, l0, l1 = (x + pts[0][0] for x in (f0, f1, l0, l1))
    return dict(first=(at(f1) - at(f0)) / (f1 - f0), last=(at(l1) - at(l0)) / (l1 - l0), window_s=round(f1 - f0, 1),
                span_s=round(span, 1))


def lab_progress(lines):
    """the gas solver's frame lines -> cumulative cell updates (steps x cells, the cells averaged between frames)"""
    pts, work, last = [], 0.0, None
    for t, line in lines:
        m = re.search(r"frame\s+\d+/\d+\s+t\s+\S+\s+s\s+steps\s+(\d+)\s+leaves\s+\d+\s+cells\s+(\d+)", line)
        if m:
            steps, cells = int(m.group(1)), int(m.group(2))
            if last:
                work += (steps - last[0]) * 0.5 * (cells + last[1])
            pts.append((t, work))
            last = (steps, cells)
    return pts


def lbm_progress(lines, cells):
    """the flow solver's progress lines -> cumulative cell updates"""
    pts = []
    for t, line in lines:
        m = re.search(r"step (\d+)/\d+", line)
        if m and "MLUPS" in line:
            pts.append((t, int(m.group(1)) * cells))
    return pts


class Bench:
    def __init__(self, args):
        self.args = args
        self.scratch = os.path.abspath(args.scratch)
        os.makedirs(self.scratch, exist_ok=True)
        self.logpath = os.path.join(self.scratch, "commands.log")
        self.tree = os.path.join(self.scratch, "tree")
        self.started = time.time()
        self.result = dict(version=1, machine=args.machine, label=args.label, host=os.uname().nodename,
                           started=self.started, system=self.system(),
                           criteria=dict(other_max_cpus=OTHER_MAX, spread_max_pct=SPREAD_MAX, gate_quiet_cpus=GATE_QUIET,
                                         gate_window_s=GATE_WINDOW, abort_waiting=ABORT_WAITING, abort_busy=ABORT_BUSY,
                                         mac_idle_s=MAC_IDLE_S, mac_free_pct=MAC_FREE_PCT, rest_s=REST_S),
                           tests={})
        self.quiet_window = GATE_WINDOW
        self.tools = {}
        self.count_mode = False
        self.count_failed = set()

    def system(self):
        info = dict(os=platform.platform(), threads=NCPU, compiler=compiler_version(), python=platform.python_version())
        if MAC:
            sc = lambda k: subprocess.run(["sysctl", "-n", k], capture_output=True, text=True).stdout.strip()
            info.update(cpu=sc("machdep.cpu.brand_string"), memory_gb=round(int(sc("hw.memsize")) / 2 ** 30, 1),
                        cores="%s performance + %s efficiency" % (sc("hw.perflevel0.physicalcpu"),
                                                                    sc("hw.perflevel1.physicalcpu")))
        else:
            txt = open("/proc/cpuinfo").read()
            model = re.search(r"model name\s*:\s*(.*)", txt)
            cores = {(m.group(1), m.group(2)) for m in re.finditer(
                r"physical id\s*:\s*(\d+).*?core id\s*:\s*(\d+)", txt, re.S)}
            mem = int(re.search(r"MemTotal:\s*(\d+)", open("/proc/meminfo").read()).group(1))
            info.update(cpu=model.group(1).strip() if model else "?", memory_gb=round(mem / 2 ** 20, 1),
                        cores="%d cores / %d threads" % (len(cores) or NCPU, NCPU))
        return info

    def save(self):
        tmp = self.args.out + ".tmp"
        with open(tmp, "w") as f:
            json.dump(self.result, f, indent=1)
        os.replace(tmp, self.args.out)

    def left(self):
        return self.started + self.args.deadline * 3600 - time.time()

    def attempts(self, test, cmd, cwd, timeout, prepare=None):
        """runs of one test until one is valid or the attempts are used: each waits for its moment, runs, is judged"""
        for attempt in range(1, self.args.attempts + 1):
            if self.count_mode:  # the Mac, counting instructions only: at background priority, its efficiency cores
                go, quiet, seen, waited = True, False, dict(sample_background(5), count_only=True), 0.0
                cmd = ["taskpolicy", "-b"] + [c for c in cmd if c not in ("taskpolicy", "-b")]
            elif self.args.now:
                go, quiet, seen, waited = True, False, dict(sample_background(5), now=True), 0.0
            else:
                limit = self.args.short_wait if (MAC and not test["long"]) else self.args.max_wait
                go, quiet, seen, waited = gate(test, max(0.0, min(limit, self.left())), self.quiet_window,
                                               self.args.cpu_patience)
            if not go:
                log("%s: not run, no moment for it in %.0f s (%s)" % (test["id"], waited, seen))
                yield dict(code=None, seconds=None, valid=False, aborted=None, attempt=attempt, not_run=True,
                           why=["not run: no moment for it in %.0f s" % waited], gate=dict(quiet=False, seen=seen),
                           background=seen)
                return
            if prepare:
                prepare()
            r, lines = Measured(cmd, cwd, self.logpath, timeout=timeout, soc=self.tools.get("macsoc", (None,))[0]).run()
            r.update(attempt=attempt, gate=dict(quiet=quiet, waited_s=round(waited), seen=seen))
            why = []
            if r["aborted"]:
                why.append("stopped: " + r["aborted"])
                self.quiet_window = min(600, self.quiet_window * 3)  # the other job comes and goes: wait longer
            elif r["code"] != 0:
                why.append("exit code %d" % r["code"])
            if r["background"]["other_cpus"] > OTHER_MAX:
                why.append("other work %.2f CPUs > %.1f" % (r["background"]["other_cpus"], OTHER_MAX))
            if seen.get("count_only"):
                why.append("instructions counted only, at background priority: not a timing")
            elif MAC and test["long"] and not seen.get("owner_rule_met"):
                why.append("started without the owner's rule (away ten minutes, memory over %d %% free)" % MAC_FREE_PCT)
            r["valid"] = not why
            r["why"] = why
            log("%s attempt %d: %.2f s, other %.2f CPUs, load %.1f, swap %s GB: %s" % (
                test["id"], attempt, r["seconds"], r["background"]["other_cpus"], r["background"]["loadavg_start"][0],
                r["background"].get("swap_used_gb_start"), "valid" if not why else "; ".join(why)))
            yield r, lines
            if r["valid"] or (r["code"] != 0 and not r["aborted"]):
                return
            if self.args.now or self.count_mode or (MAC and not quiet):
                return  # measured as it is (busy), with its background stated: not repeated for ever

    # ---- fp and stream bursts: one invocation does its own repeats; the best kept (STREAM's rule)
    def run_best(self, test, exe, extra):
        threads = 1 if test["threads"] == 1 else NCPU
        runs = []
        for item in self.attempts(test, [exe, str(threads)] + extra, self.scratch, timeout=600):
            r, lines = item if isinstance(item, tuple) else (item, [])
            s = last_json(lines, "summary") if r.get("code") == 0 else None
            r["summary"] = s["summary"] if s else None
            if r["summary"] and test["id"].startswith("fp-peak") and r.get("soc"):
                r["estimate"] = self.fp_estimate(test, r)
            runs.append(r)
            self.result["tests"][test["id"]] = self.summarise_best(test, runs)
            self.save()

    def fp_estimate(self, test, r):
        """the Mac: operations per clock cycle measured while the threads held their cores (cpu_gflops over the
        clusters' clocks), times the top clocks of the Mac's own table: an estimate of the quiet machine, labelled"""
        soc = r["soc"]["run"] or {}
        s = r["summary"]
        tables = self.result["system"].get("clock_tables_mhz") or []
        ptop = max((t[1] for t in tables), default=None)
        etop = sorted({t[1] for t in tables})[-2] if len(tables) >= 2 else None
        out = dict(note="an estimate, not a measurement: operations per cycle measured here x the top clock of the "
                        "Mac's own DVFS table, as if the cores ran at it")
        if test["threads"] == 1 and soc.get("p_ghz"):
            fpc = s["best_cpu_gflops"] / soc["p_ghz"]
            out.update(flops_per_cycle=round(fpc, 2), at_ghz=round(soc["p_ghz"], 3), top_ghz=ptop / 1000 if ptop else None)
            if ptop and 14 <= fpc <= 17:  # a performance core (16 per cycle); anything else: no estimate
                out["quiet_gflops"] = round(fpc * ptop / 1000, 1)
            else:
                out["note"] += "; not made: the thread was not on a performance core the whole time"
        elif soc.get("p_ghz") and ptop and etop:
            out.update(per_cycle=dict(p=16, e=8), top_ghz=dict(p=ptop / 1000, e=etop / 1000),
                       peak_at_top_clocks=round(4 * 16 * ptop / 1000 + 4 * 8 * etop / 1000, 1),
                       note="a theoretical peak, not a measurement: 16 operations per cycle on each performance core "
                            "and 8 on each efficiency core (both measured here), at the top clocks of the Mac's own "
                            "clock table; four busy performance cores and a warm fanless case hold lower clocks")
        return out

    def summarise_best(self, test, runs):
        valid = [r for r in runs if r["valid"] and r.get("summary")]
        done = [r for r in runs if r.get("summary")]
        use = valid[-1] if valid else (done[-1] if done else None)
        out = dict(id=test["id"], runs=runs, threads=1 if test["threads"] == 1 else NCPU)
        if use:
            s = use["summary"]
            out.update(value=s.get("best_gflops", s.get("best_gbs")), median=s.get("median_gflops", s.get("median_gbs")),
                       spread_pct=s["spread_pct"], check=s["check"], background=use["background"],
                       soc=dict(run=(use.get("soc") or {}).get("run")), estimate=use.get("estimate"),
                       counts=use.get("counts"),
                       valid=bool(valid) and s["spread_pct"] <= SPREAD_MAX and s["check"] == "pass",
                       why=[] if valid else use["why"])
            if valid and s["spread_pct"] > SPREAD_MAX:
                out["why"] = ["spread %.1f %% > %.0f %%" % (s["spread_pct"], SPREAD_MAX)]
            if s["check"] != "pass":
                out["why"] = out.get("why", []) + ["check failed"]
        else:
            out.update(value=None, valid=False, why=runs[-1]["why"] if runs else ["not run"])
        return out

    # ---- the sustained run
    def run_sustained(self, test, exe):
        runs = []
        for item in self.attempts(test, [exe, str(NCPU), str(self.args.sustained), "1", "10"], self.scratch, timeout=900):
            r, lines = item if isinstance(item, tuple) else (item, [])
            if r.get("code") == 0:
                iv = [json.loads(l) for _, l in lines if l.startswith('{"interval"')]
                s = last_json(lines, "summary")
                r["intervals"] = [[x["t"], x["gflops"]] for x in iv]
                if iv:
                    end = iv[-1]["t"]
                    (f0, f1), (l0, l1) = windows(end)
                    first = [x["gflops"] for x in iv if x["t"] <= f1 + 0.5]
                    last = [x["gflops"] for x in iv if x["t"] > l0 + 0.5]
                    r["first_minute"] = round(sum(first) / len(first), 2)
                    r["last_minute"] = round(sum(last) / len(last), 2)
                    r["check"] = s["summary"]["check"] if s else "?"
                    if r["check"] != "pass":
                        r["valid"] = False
                        r["why"].append("check failed")
            runs.append(r)
            ok = [x for x in runs if x.get("last_minute") is not None]
            use = ([x for x in ok if x["valid"]] or ok or [None])[-1]
            out = dict(id=test["id"], runs=runs, threads=NCPU, valid=bool(use and use["valid"]),
                       why=(use or runs[-1])["why"])
            if use:
                sc = use.get("soc") or {}
                out.update(value=use["last_minute"], first_minute=use["first_minute"], last_minute=use["last_minute"],
                           slowdown_pct=round(100 * (1 - use["last_minute"] / use["first_minute"]), 1),
                           background=use["background"], soc=dict(run=sc.get("run"), first=sc.get("first"),
                                                                  last=sc.get("last")), counts=use.get("counts"))
            else:
                out["value"] = None
            self.result["tests"][test["id"]] = out
            self.save()

    # ---- the timed tests: three runs, the median kept and the spread reported
    def run_median3(self, test, make_cmd, metric, check=None, prepare=None, timeout=3600):
        runs = []
        need = 1 if self.count_mode else 3
        while sum(1 for r in runs if r.get("kept")) < need and len(runs) < 3 * self.args.attempts:
            if runs:
                time.sleep(REST_S)
            cmd, cwd = make_cmd()
            stop = False
            for item in self.attempts(test, cmd, cwd, timeout=timeout, prepare=prepare):
                if not isinstance(item, tuple):  # not run
                    runs.append(item)
                    stop = True
                    break
                r, lines = item
                if r["code"] == 0 and not r["aborted"]:
                    try:
                        r["check"] = check(r, lines) if check else dict(ok=True)
                    except Exception as e:  # noqa: BLE001 - a failed check makes the run invalid, with its reason
                        r["check"] = dict(ok=False, error=str(e))
                    if not r["check"].get("ok"):
                        r["valid"] = False
                        r["why"].append("check failed: %s" % r["check"])
                    else:
                        r["metric"] = metric(r)
                        # kept: a complete, checked run; valid ones first, a busy one when the Mac had no better moment
                        r["kept"] = r["valid"] or self.args.now or self.count_mode or (MAC and not r["gate"]["quiet"])
                runs.append(r)
                self.result["tests"][test["id"]] = self.summarise_median(test, runs)
                self.save()
                if r["code"] not in (0, None) and not r["aborted"]:
                    stop = True  # the command itself failed: nothing to repeat
            if stop:
                break
        self.result["tests"][test["id"]] = self.summarise_median(test, runs)
        self.save()

    def summarise_median(self, test, runs):
        kept = [r for r in runs if r.get("kept")][-3:]
        out = dict(id=test["id"], runs=runs, threads=NCPU)
        if not kept:
            out.update(value=None, valid=False, why=runs[-1]["why"] if runs else ["not run"])
            return out
        v = [r["metric"] for r in kept]
        med = statistics.median(v)
        spread = 100.0 * (max(v) - min(v)) / med if med else 0.0
        others_ = [r["background"]["other_cpus"] for r in kept]
        out.update(value=round(med, 3 if med < 100 else 1), values=[round(x, 3) for x in v], spread_pct=round(spread, 2),
                   seconds=[round(r["seconds"], 2) for r in kept],
                   background=dict(other_cpus_max=max(others_), other_cpus_mean=round(sum(others_) / len(others_), 3),
                                   loadavg_start=kept[0]["background"]["loadavg_start"],
                                   swap_used_gb_start=kept[0]["background"].get("swap_used_gb_start"),
                                   idle_class_cpus_max=max(r["background"].get("idle_class_cpus", 0) for r in kept),
                                   owner_idle_s=kept[0]["background"].get("owner_idle_s"),
                                   memory_free_pct=kept[0]["background"].get("memory_free_pct")),
                   windows=[r.get("rates") for r in kept], counts=mean_counts([r.get("counts") for r in kept]),
                   soc=dict(run=(kept[0].get("soc") or {}).get("run"), first=(kept[0].get("soc") or {}).get("first"),
                            last=(kept[0].get("soc") or {}).get("last")))
        valid = [r for r in kept if r["valid"]]
        out["valid"] = len(valid) == 3 and spread <= SPREAD_MAX
        out["why"] = []
        if len(valid) < 3:
            out["why"].append("%d of 3 runs valid: %s" % (len(valid), "; ".join(sorted({w for r in kept for w in r["why"]}))))
        if spread > SPREAD_MAX:
            out["why"].append("spread %.1f %% > %.0f %%" % (spread, SPREAD_MAX))
        return out

    # ---- the tests themselves
    def t_build(self, test):
        tree_hash, nfiles = copy_tree(self.tree)
        self.result["tree"] = dict(sha256=tree_hash, files=nfiles)
        log("build tree: %d files, sha256 %s" % (nfiles, tree_hash))

        def check(r, lines):
            return dict(ok=all(os.path.exists(os.path.join(self.tree, p)) for p in ("navier-ctl", "build/labrun")))
        self.run_median3(test, lambda: (["make", "-j%d" % NCPU, "headless"], self.tree), metric=lambda r: r["seconds"],
                         prepare=lambda: clean_tree(self.tree), check=check, timeout=3600)

    def ensure_engine(self):
        if all(os.path.exists(os.path.join(self.tree, p)) for p in ("navier-ctl", "build/labrun")):
            return
        if not os.path.exists(os.path.join(self.tree, "Makefile")):
            tree_hash, nfiles = copy_tree(self.tree)
            self.result["tree"] = dict(sha256=tree_hash, files=nfiles)
        log("building the engine (not timed)")
        quiet = (["taskpolicy", "-b"] if MAC else ["nice", "-n", "19"]) if self.args.background_build else []
        with open(self.logpath, "a") as logf:  # on the Mac at background priority: its efficiency cores only
            subprocess.run(quiet + ["make", "-j%d" % NCPU, "headless"], cwd=self.tree, check=True, stdout=logf,
                           stderr=subprocess.STDOUT)

    def t_lab(self, test):
        self.ensure_engine()
        out = os.path.join(self.scratch, "lab.lab")
        scenario = os.path.join(HERE, "lab_dmr.json")

        def check(r, lines):
            rec = last_json(lines, "scenario_sha256")
            if os.path.exists(out):
                os.remove(out)
            if not rec:
                return dict(ok=False, error="no run record")
            pts = lab_progress(lines)
            rates = window_rate(pts)
            r["rates"] = rates and dict(unit="million cell updates per second", first=round(rates["first"] / 1e6, 2),
                                        last=round(rates["last"] / 1e6, 2), window_s=rates["window_s"],
                                        cell_updates=round(pts[-1][1]))
            return dict(ok=rec["frames"] >= 21, frames=rec["frames"], steps=rec["steps"], solver_wall_s=rec["wall_s"],
                        scenario_sha256=rec["scenario_sha256"], diagnostics=rec.get("diagnostics"))
        self.run_median3(test, lambda: ([os.path.join(self.tree, "build", "labrun"), scenario, out], self.scratch),
                         metric=lambda r: r["seconds"], check=check, timeout=3600)

    def t_lbm(self, test, engine):
        self.ensure_engine()
        out = os.path.join(self.scratch, "lbm.lab")
        scenario = os.path.join(HERE, "lbm_sphere_%s.json" % engine)

        def check(r, lines):
            rec = last_json(lines, "scenario_sha256")
            if os.path.exists(out):
                os.remove(out)
            if not rec:
                return dict(ok=False, error="no run record")
            d = rec.get("diagnostics") or {}
            cells = 1
            for c in d.get("cells", [0]):
                cells *= c
            pts = lbm_progress(lines, cells)
            rates = window_rate(pts)
            r["rates"] = rates and dict(unit="MLUPS", first=round(rates["first"] / 1e6, 1), last=round(rates["last"] / 1e6, 1),
                                        window_s=rates["window_s"])
            r["mlups"] = d.get("mlups")
            want = "CPU" if engine == "cpu" else ""
            steps_ok = rec["steps"] == 2289 if engine == "cpu" else rec["steps"] == 2300  # the GPU runs batches of 100
            ok = steps_ok and d.get("mlups") and (d.get("engine", "").startswith(want) if want else
                                                  not d.get("engine", "").startswith("CPU"))
            return dict(ok=bool(ok), steps=rec["steps"], frames=rec["frames"], engine=d.get("engine"),
                        mlups=d.get("mlups"), solver_wall_s=d.get("wall_s"), cx_mean=d.get("cx_mean"),
                        scenario_sha256=rec["scenario_sha256"])
        self.run_median3(test, lambda: ([os.path.join(self.tree, "build", "labrun"), scenario, out], self.scratch),
                         metric=lambda r: r["mlups"], check=check, timeout=3600)

    def t_fe(self, test):
        self.ensure_engine()
        study = os.path.join(REPO, "examples", "bracket_comparison", "study.json")
        rundir = os.path.join(self.scratch, "fe-run")

        def prepare():
            if os.path.exists(rundir):
                shutil.rmtree(rundir)

        def check(r, lines):
            worst, n = fe_check(rundir)
            shutil.rmtree(rundir, ignore_errors=True)
            return dict(ok=worst <= 1e-6 and n == 6, displacements=n, max_rel_difference=worst)
        self.run_median3(test, lambda: ([os.path.join(self.tree, "navier-ctl"), "--allow-read", REPO, "--allow-write",
                                         self.scratch, "study", "run", study, "--dir", rundir], self.scratch),
                         metric=lambda r: r["seconds"], check=check, prepare=prepare, timeout=3600)

    def one(self, tid):
        test = TESTS[tid]
        if test["mac_only"] and not MAC:
            self.result["tests"][tid] = dict(id=tid, value=None, valid=False, runs=[],
                                             why=["not available: the engine's GPU path is Metal, on macOS only"])
            self.save()
            return
        log("test %s: %s" % (tid, test["title"]))
        if tid.startswith("fp-peak"):
            self.run_best(test, self.tools["fpeak"][0], self.args.fp.split(","))
        elif tid.startswith("stream"):
            self.run_best(test, self.tools["stream"][0], self.args.stream.split(","))
        elif tid == "fp-sustained-all":
            self.run_sustained(test, self.tools["fpeak"][0])
        elif tid == "build":
            self.t_build(test)
        elif tid == "lab":
            self.t_lab(test)
        elif tid == "lbm-cpu":
            self.t_lbm(test, "cpu")
        elif tid == "lbm-gpu":
            self.t_lbm(test, "gpu")
        elif tid == "fe":
            self.t_fe(test)
        t = self.result["tests"].get(tid, {})
        log("test %s: %s %s (%s)" % (tid, t.get("value"), test["unit"],
                                      "valid" if t.get("valid") else "; ".join(t.get("why") or ["not run"])))

    def counted(self, tid):
        """has the Mac the instructions of this fixed-work test, from a timed run or a counting run?"""
        for t in (self.result["tests"].get(tid), (self.result.get("counts_only") or {}).get(tid)):
            if t and (t.get("counts") or {}).get("instructions"):
                return True
        return False

    def count_one(self, tid):
        """the Mac: one run of a fixed-work test at background priority (the efficiency cores, yielding to everything)
        to count the instructions it takes; its time is not a result"""
        log("test %s: counting its instructions at background priority" % tid)
        kept = self.result["tests"].get(tid)
        self.count_mode = True
        try:
            self.one(tid)
        finally:
            self.count_mode = False
        counted = self.result["tests"].pop(tid, None)
        self.result.setdefault("counts_only", {})[tid] = counted
        if kept is not None:
            self.result["tests"][tid] = kept
        self.save()

    def count_missing(self):
        for tid in RATIO_TESTS:
            if not self.counted(tid):
                self.count_one(tid)

    def opportunistic(self, wanted):
        """the Mac: each minute, whatever the moment allows: a long test when the owner is away (and little other work,
        or the owner away long enough), a short one when other work is light; until the deadline"""
        pending = list(wanted)
        while pending and self.left() > 0:
            bg = sample_background(GATE_WINDOW, every=5.0)
            idle, free = bg.get("owner_idle_s") or 0, bg.get("memory_free_pct") or 0
            owner, quiet = idle >= MAC_IDLE_S and free > MAC_FREE_PCT, bg["other_cpus"] < OTHER_MAX
            longs = [t for t in pending if TESTS[t]["long"]]
            shorts = [t for t in pending if not TESTS[t]["long"]]
            counts = [t for t in RATIO_TESTS if self.args.count_missing and not self.counted(t) and
                      t not in self.count_failed]
            pick = None
            if longs and owner and (quiet or idle >= MAC_IDLE_S + self.args.cpu_patience):
                pick = longs[0]
            elif shorts and (quiet or (owner and idle >= MAC_IDLE_S + self.args.cpu_patience)):
                pick = shorts[0]  # the owner long away: a short test too runs over other sessions' work, stated
            elif counts and free >= 30:  # nothing timed can run now: count instructions meanwhile, at background priority
                self.count_one(counts[0])
                if not self.counted(counts[0]):
                    self.count_failed.add(counts[0])
                continue
            if not pick:
                time.sleep(60)
                continue
            self.one(pick)
            t = self.result["tests"].get(pick) or {}
            if t.get("value") is not None or not TESTS[pick]["long"] or self.left() <= 0:
                pending.remove(pick)  # a long test the moment slipped away from is tried again in a later one
            time.sleep(REST_S)
        for tid in pending:
            if tid not in self.result["tests"]:
                self.result["tests"][tid] = dict(id=tid, value=None, valid=False, runs=[],
                                                 why=["not run: no moment for it before the deadline"])
        self.save()

    def go(self):
        self.tools = build_tools(self.scratch)
        self.result["system"]["fpeak_build"] = self.tools["fpeak"][1]
        if MAC:
            out = subprocess.run([self.tools["macsoc"][0], "1000", "1"], capture_output=True, text=True).stdout
            try:
                self.result["system"]["clock_tables_mhz"] = json.loads(out.splitlines()[0])["tables_mhz"]
            except (ValueError, IndexError, KeyError):
                pass
        wanted = self.args.tests.split(",") if self.args.tests else list(TESTS)
        if MAC and self.args.opportunistic and not self.args.now:
            self.opportunistic(wanted)
        else:
            for tid in wanted:
                self.one(tid)
                time.sleep(0 if self.args.now else REST_S)
        # a short test the Mac found no quiet moment for is tried again at the end, while time is left
        again = [tid for tid in wanted if MAC and not self.args.now and not self.args.opportunistic and tid in SHORT and
                 not self.result["tests"].get(tid, {}).get("valid") and self.left() > 0]
        for tid in again:
            log("test %s: trying again for a quiet moment" % tid)
            before = self.result["tests"].get(tid)
            self.one(tid)
            if before and before.get("value") is not None and self.result["tests"][tid].get("value") is None:
                self.result["tests"][tid] = before  # nothing better came: keep what was measured
        if MAC and self.args.count_missing:
            self.count_missing()
        self.result["ended"] = time.time()
        self.save()
        if not self.args.keep:
            for p in (self.tree, os.path.join(self.scratch, "fe-run"), os.path.join(self.scratch, "lab.lab"),
                      os.path.join(self.scratch, "lbm.lab")):
                if os.path.isdir(p):
                    shutil.rmtree(p, ignore_errors=True)
                elif os.path.exists(p):
                    os.remove(p)
        log("done: %s" % self.args.out)


# ---------------------------------------------------------------- the compute monitor's view, and the merge

MONITOR = "http://127.0.0.1:8795"


def cmd_follow(args):
    """keep every two-second sample and the job list of each node from the compute monitor, until stopped"""
    seen = {}
    end = time.time() + args.hours * 3600
    with open(args.out, "a") as f:
        while time.time() < end:
            try:
                state = json.load(urllib.request.urlopen(MONITOR + "/api/state", timeout=20))
            except (OSError, ValueError) as e:
                log("monitor: %s" % e)
                time.sleep(60)
                continue
            for n in state.get("nodes", []):
                name = n["name"]
                for s in n.get("samples") or []:
                    if s["t"] > seen.get(name, 0):
                        f.write(json.dumps(dict(node=name, kind="sample", s=s)) + "\n")
                        seen[name] = s["t"]
                jobs = [dict(id=j.get("id"), lane=j.get("lane"), state=j.get("state"), started=j.get("started"),
                             ended=j.get("ended")) for j in n.get("jobs") or []]
                rec = dict(node=name, kind="jobs", t=state["now"], jobs=jobs,
                           info=dict(cpu=(n.get("info") or {}).get("cpu"), threads=n.get("threads")))
                f.write(json.dumps(rec) + "\n")
            f.flush()
            time.sleep(args.interval)


def monitor_view(path, node, t0, t1, lane):
    """what the compute monitor saw on NODE between t0 and t1: busy share, counted operations, clock (also in the
    first and the last minute), the other lanes' jobs that ran"""
    samples, jobs, seen_t = [], {}, set()
    with open(path) as f:
        for line in f:
            r = json.loads(line)
            if r["node"] != node:
                continue
            if r["kind"] == "sample" and t0 - 1 <= r["s"]["t"] <= t1 + 2 and r["s"]["t"] not in seen_t:
                seen_t.add(r["s"]["t"])
                samples.append(r["s"])
            elif r["kind"] == "jobs":
                for j in r["jobs"]:
                    jobs[j["id"]] = j

    def summ(ss):
        if not ss:
            return None
        dt = sum(s["dt"] for s in ss)
        busy = sum(s["util"] * len(s["cpu"]) * s["dt"] for s in ss)
        return dict(samples=len(ss), util=round(sum(s["util"] * s["dt"] for s in ss) / dt, 3),
                    counted_gflops=round(sum(s.get("flops") or 0 for s in ss) / dt / 1e9, 2),
                    ghz=round(sum(s.get("cyc") or 0 for s in ss) / busy / 1e9, 2) if busy else None,
                    steal=round(max(s.get("steal") or 0 for s in ss), 3))
    out = dict(run=summ(samples))
    (f0, f1), (l0, l1) = windows(t1 - t0)
    out["first"] = summ([s for s in samples if t0 + f0 <= s["t"] <= t0 + f1 + 2])
    out["last"] = summ([s for s in samples if t0 + l0 <= s["t"] <= t0 + l1 + 2])
    out["other_lanes_running"] = sorted({j["lane"] for j in jobs.values() if j.get("lane") != lane and j.get("started")
                                         and j["started"] <= t1 and (j.get("ended") or (
                                             time.time() if j.get("state") == "running" else 0)) >= t0})
    return out


def load_samples(path):
    """the compute monitor's two-second samples of every node, as the follower kept them"""
    out = collections.defaultdict(dict)
    if path and os.path.exists(path):
        with open(path) as f:
            for line in f:
                r = json.loads(line)
                if r["kind"] == "sample":
                    out[r["node"]][r["s"]["t"]] = r["s"]  # a restarted follower writes some samples twice
    return {n: [v[t] for t in sorted(v)] for n, v in out.items()}


def monitor_counts(samples, t0, t1):
    """the floating-point operations and instructions the node's processor counted between t0 and t1 (each sample
    covers the dt seconds before its t; a sample cut by the window counts in proportion), and how much of the window
    the samples cover"""
    flops = ins = covered = 0.0
    for s in samples:
        a, b = s["t"] - s["dt"], s["t"]
        o = max(0.0, min(b, t1) - max(a, t0))
        if o > 0 and s["dt"] > 0:
            f = o / s["dt"]
            flops += f * (s.get("flops") or 0)
            ins += f * (s.get("ins") or 0)
            covered += o
    return dict(flops=flops, instructions=ins, covered=round(covered / (t1 - t0), 3) if t1 > t0 else 0)


def node_counts(t, samples):
    """a node's counts of one test: the mean over its complete runs (the same work every run)"""
    runs = [r for r in t.get("runs", []) if r.get("kept") or (r.get("valid") and r.get("summary"))]
    got = [monitor_counts(samples, r["start"], r["end"]) for r in runs if r.get("start") and r.get("end")]
    got = [g for g in got if g["covered"] > 0.97 and g["flops"] > 0]
    return mean_counts(got)


def flop_per_instruction(res, samples):
    """the M2's floating-point operations per retired instruction, test by test: the operations a node's processor
    counted for the test over the instructions the Mac retired for the same test (same source, same input)"""
    by = {}
    for tid in RATIO_TESTS:
        # the Mac's instructions for the test: the median over its complete runs on the performance cores (a timed run,
        # busy or not); a run at background priority only when there is no other (waiting and the kernel's page work
        # under memory pressure add instructions there: lbm-cpu +8 %, stream-1 +150 % on this Mac)
        timed, counted = [], []
        for r in res.get("mac", []):
            for src, t in (("timed", r["tests"].get(tid)), ("counted", (r.get("counts_only") or {}).get(tid))):
                for run in (t or {}).get("runs", []):
                    c = run.get("counts") or {}
                    if run.get("code") == 0 and not run.get("aborted") and c.get("instructions"):
                        (timed if src == "timed" and not ((run.get("gate") or {}).get("seen") or {}).get("count_only") else counted).append(c)
        use = timed or counted
        mac = None
        if use:
            mid = sorted(use, key=lambda c: c["instructions"])[len(use) // 2]
            mac = dict(mid, source="timed runs" if timed else "a counting run at background priority", runs=len(use),
                       spread_pct=round(100 * (max(c["instructions"] for c in use) - min(c["instructions"] for c in use)) /
                                        mid["instructions"], 2))
        nodes = {}
        for name in ("desktop", "surface"):
            for r in res.get(name, []):
                t = r["tests"].get(tid)
                if t and samples.get(name):
                    c = node_counts(t, samples[name])
                    if c:
                        nodes[name] = c
        if mac and nodes:
            fl = sum(c["flops"] for c in nodes.values()) / len(nodes)
            by[tid] = dict(ratio=round(fl / mac["instructions"], 4), node_gflop=round(fl / 1e9, 3),
                           mac_ginstructions=round(mac["instructions"] / 1e9, 3), mac_source=mac["source"],
                           mac_runs=mac["runs"], mac_spread_pct=mac["spread_pct"],
                           nodes={n: dict(gflop=round(c["flops"] / 1e9, 3),
                                          flop_per_instruction=round(c["flops"] / c["instructions"], 4)
                                          if c.get("instructions") else None, runs=c.get("runs"))
                                  for n, c in nodes.items()})
            if len(nodes) == 2:
                a, b = (nodes[n]["flops"] for n in ("desktop", "surface"))
                by[tid]["nodes_agree_pct"] = round(100 * abs(a - b) / max(a, b), 2)
    return by


MACHINE_TEXT = {  # what each machine is, as the owner describes it (the task) and its own report confirms
    "mac": dict(cpu="Apple M2", cores="4 performance + 4 efficiency cores, 8-core GPU, fanless", memory_gb=8),
    "desktop": dict(cpu="Intel Core i7-7740X", cores="4 cores / 8 threads, capped at 80 %", memory_gb=50),
    "surface": dict(cpu="Intel Core i7-11370H", cores="4 cores / 8 threads, RTX 3050 Ti (unused by the engine), lid closed",
                    memory_gb=24),
}


def pick(cands):
    """of several results of one test on one machine: a valid one first, else the one with the least other work"""
    have = [c for c in cands if c.get("value") is not None]
    if not have:
        return None
    other = lambda c: (c.get("background") or {}).get("other_cpus", (c.get("background") or {}).get("other_cpus_max", 99))
    return sorted(have, key=lambda c: (not c.get("valid"), other(c), -c.get("_ended", 0)))[0]


def fmt(v):
    return "-" if v is None else ("%.0f" % v if v >= 100 else "%.1f" % v if v >= 10 else "%.2f" % v)


def mac_label(t):
    """how a Mac result was measured: quiet (valid), with the owner away but other sessions working, or busy"""
    if t.get("valid"):
        return "quiet"
    idle = (t.get("background") or {}).get("owner_idle_s") or 0
    return "with the owner away, other sessions working" if idle >= MAC_IDLE_S else "busy, the owner at work"


def describe(machine, tid, t, ncpu, view, alts):
    """the background text of one result: what else ran, the conditions, the Mac's clocks, burst and sustained"""
    test = TESTS[tid]
    bg = t.get("background") or {}
    parts = []
    if machine == "mac":
        parts.append("measured %s" % mac_label(t))
    if "other_cpus" in bg:
        parts.append("other work %.2f of %d threads busy" % (bg["other_cpus"], ncpu))
    elif "other_cpus_max" in bg:
        parts.append("other work up to %.2f of %d threads busy" % (bg["other_cpus_max"], ncpu))
    if bg.get("idle_class_cpus") or bg.get("idle_class_cpus_max"):
        parts.append("idle-priority work %.2f" % (bg.get("idle_class_cpus") or bg.get("idle_class_cpus_max")))
    la = bg.get("loadavg_start")
    if la:
        parts.append("load average %.1f" % la[0])
    if bg.get("swap_used_gb_start") is not None:
        parts.append("swap in use %.1f GB" % bg["swap_used_gb_start"])
    if bg.get("owner_idle_s") is not None:
        parts.append("owner idle %d min, memory %s %% free" % (bg["owner_idle_s"] // 60, bg.get("memory_free_pct")))
    soc = t.get("soc") or {}
    run = soc.get("run") if isinstance(soc, dict) and "run" in soc else soc
    if run and run.get("p_ghz"):
        parts.append("performance cores at %.2f GHz (%.1f of 4 busy), efficiency cores at %.2f GHz, CPU %.1f W%s" % (
            run["p_ghz"], run["p_busy"], run.get("e_ghz") or 0, run["cpu_w"],
            ", GPU %.1f W at %s MHz" % (run["gpu_w"], run.get("gpu_mhz")) if tid == "lbm-gpu" else ""))
    if view and view.get("run"):
        v = view["run"]
        parts.append("clock %.2f GHz by the monitor's counters%s" % (v["ghz"] or 0, ", %.0f GFLOP/s counted" % v["counted_gflops"]
                                                                    if tid.startswith("fp") else ""))
    if view is not None:
        lanes = view.get("other_lanes_running") or []
        parts.append("other lanes' jobs: %s" % (", ".join(lanes) if lanes else "none"))
    if tid == "fp-sustained-all" and t.get("first_minute"):
        parts.append("first minute %s, last minute %s GFLOP/s (%+.0f %%)" % (fmt(t["first_minute"]), fmt(t["last_minute"]),
                                                                           -t.get("slowdown_pct", 0)))
    w = (t.get("windows") or [None])[0]
    if w:
        span = "minute" if w["window_s"] >= 59 else "%.0f s" % w["window_s"]
        parts.append("first %s %s, last %s %s %s (first run)" % (span, fmt(w["first"]), span, fmt(w["last"]), w["unit"]))
    if test["long"] and isinstance(soc, dict) and soc.get("first") and soc.get("last") and soc["first"].get("p_ghz"):
        parts.append("performance-core clock %.2f GHz at the start, %.2f at the end" % (
            soc["first"]["p_ghz"], soc["last"]["p_ghz"] or 0))
    if view and view.get("first") and view.get("last") and test["long"]:
        parts.append("clock %.2f GHz at the start, %.2f at the end" % (view["first"]["ghz"] or 0, view["last"]["ghz"] or 0))
    est = t.get("estimate") or {}
    if est.get("quiet_gflops"):
        parts.append("quiet estimate %s GFLOP/s (%s)" % (fmt(est["quiet_gflops"]), est["note"]))
    if est.get("peak_at_top_clocks"):
        parts.append("%s GFLOP/s at the top clocks (%s)" % (fmt(est["peak_at_top_clocks"]), est["note"]))
    if machine == "mac" and tid.startswith("stream") and t.get("median"):
        parts.append("median pass %s GB/s" % fmt(t["median"]))
    for a in alts:
        parts.append("also measured %s: %s %s" % (mac_label(a) if machine == "mac" else "quiet" if a.get("valid")
                                                  else "busy", fmt(a["value"]), test["unit"]))
    if t.get("spread_pct") is not None:
        parts.append("spread %.1f %%" % t["spread_pct"])
    parts.append("valid" if t.get("valid") else "not valid: " + "; ".join(t.get("why") or ["?"]))
    return "; ".join(parts)


def cmd_merge(args):
    res = collections.defaultdict(list)
    for path in args.results:
        r = json.load(open(path))
        for t in r["tests"].values():
            t["_ended"] = r.get("ended") or r.get("started")
        res[r["machine"]].append(r)
    for name in [x for x in args.pending.split(",") if x and x not in res]:
        res[name] = []  # a machine whose run has not finished yet: listed, its results empty
    machines = {}
    for name, rs in res.items():
        m = dict(MACHINE_TEXT.get(name, {}))
        for k in ("cpu", "cores", "memory_gb"):
            if rs:
                m.setdefault(k, rs[0]["system"].get(k))
        machines[name] = m
    samples = load_samples(args.monitor)
    fpi = flop_per_instruction(res, samples)
    if "mac" in machines and fpi:
        machines["mac"]["flop_per_instruction_min"] = min(v["ratio"] for v in fpi.values())
        machines["mac"]["flop_per_instruction_by_test"] = {k: v["ratio"] for k, v in fpi.items()}
        machines["mac"]["flop_per_instruction_note"] = (
            "floating-point operations a node's processor counted for a test (FP_ARITH_INST_RETIRED, the compute "
            "monitor's recorder) over the instructions the M2 retired for the same test (proc_pid_rusage); the "
            "smallest over the tests, for a conservative estimate of the M2's FLOP/s from its instruction rate")
        print("M2 FLOP per instruction:", json.dumps(fpi, indent=1))
    tests = []
    for tid, test in TESTS.items():
        entry = dict(id=tid, title=test["title"], unit=test["unit"], higher_is_better=test["higher"], results={},
                     background={}, method=test["method"])
        for name, rs in res.items():
            cands = [r["tests"][tid] for r in rs if tid in r["tests"]]
            t = pick(cands)
            if not t:
                why = next((c.get("why") for c in cands if c.get("why")), None)
                entry["results"][name] = None
                entry["background"][name] = "; ".join(why) if why else (
                    "not run yet: the node's own run waits until no other lane's job is running" if not rs else "not run")
                continue
            ncpu = rs[0]["system"]["threads"]
            view = None
            if args.monitor and name != "mac":
                runs = [x for x in t["runs"] if x.get("valid") and x.get("start")] or [x for x in t["runs"] if x.get("start")]
                if runs:
                    view = monitor_view(args.monitor, name, min(x["start"] for x in runs), max(x["end"] for x in runs),
                                        args.lane)
            alts = [c for c in cands if c is not t and c.get("value") is not None]
            entry["results"][name] = t["value"]
            entry["background"][name] = describe(name, tid, t, ncpu, view, alts)
        tests.append(entry)
    out = dict(version=1, date=time.strftime("%Y-%m-%d"), machines=machines, tests=tests)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    tmp = args.out + ".tmp"
    with open(tmp, "w") as f:
        json.dump(out, f, indent=1)
    os.replace(tmp, args.out)
    order = ["mac", "desktop", "surface"]
    names = sorted(res, key=lambda n: order.index(n) if n in order else 99)
    lines = ["| Test | Unit | " + " | ".join(names) + " | Best |", "|---|---|" + "---:|" * len(names) + "---|"]
    for e in tests:
        have = {n: v for n, v in e["results"].items() if v is not None}
        best = (max if e["higher_is_better"] else min)(have, key=have.get) if len(have) > 1 else ""
        lines.append("| %s | %s%s | %s | %s |" % (e["title"], e["unit"], "" if e["higher_is_better"] else ", lower is better",
                                                 " | ".join(fmt(e["results"].get(n)) for n in names), best))
    lines += ["", "| Test | " + " | ".join(names) + " |", "|---|" + "---|" * len(names)]
    for e in tests:
        cells = []
        for n in names:
            b = e["background"].get(n, "")
            v = "valid" if b.endswith("; valid") else (("not available" if b.startswith("not available") else "not run")
                                                         if e["results"].get(n) is None else "not valid")
            why = b.split("not valid: ", 1)[1] if "not valid: " in b else ""
            others = [float(x) for x in re.findall(r"other work ([\d.]+) CPUs > 0\.5", why)]
            if others:  # one range for the runs' other work, then the other reasons once each
                rest = [w.strip() for w in re.sub(r"\d+ of 3 runs valid: ", "", why).split(";")
                        if w.strip() and not w.strip().startswith("other work")]
                lo, hi = "%.2f" % min(others), "%.2f" % max(others)
                why = "; ".join(["other work %s CPUs > 0.5" % (lo if lo == hi else "%s to %s" % (lo, hi))] + rest)
            cells.append(v + (": " + why if why else ""))
        lines.append("| %s | %s |" % (e["id"], " | ".join(c.replace("|", "/") for c in cells)))
    print("\n".join(lines))
    flop = ["| Test | Operations counted on the nodes (GFLOP) | Instructions retired by the M2 (billions) | FLOP per instruction |",
            "|---|---|---:|---:|"]
    for tid, v in fpi.items():
        nodes = ", ".join("%s %.1f (%d runs)" % (n, x["gflop"], x["runs"] or 0) for n, x in sorted(v["nodes"].items()))
        flop.append("| %s | %s%s | %.1f (%d runs, spread %.2f %%) | %.3f |" % (
            tid, nodes, ", agreeing within %.1f %%" % v["nodes_agree_pct"] if "nodes_agree_pct" in v else "",
            v["mac_ginstructions"], v["mac_runs"], v["mac_spread_pct"], v["ratio"]))
    if args.markdown:
        with open(args.markdown, "w") as f:
            f.write("\n".join(lines) + "\n<!-- flop -->\n" + "\n".join(flop) + "\n")
    if args.fill:  # the generated tables into RESULTS.md, between their markers
        text = open(args.fill).read()
        text = re.sub(r"(<!-- tables: written by bench.py merge --markdown -->\n).*?(<!-- /tables -->)",
                      lambda m: m.group(1) + "\n".join(lines) + "\n" + m.group(2), text, flags=re.S)
        text = re.sub(r"(<!-- flop-table -->\n).*?(<!-- /flop-table -->)",
                      lambda m: m.group(1) + "\n".join(flop) + "\n" + m.group(2), text, flags=re.S)
        if "mac" in machines and machines["mac"].get("flop_per_instruction_min") is not None:
            text = re.sub(r"The smallest, [^,]*, is `machines.mac.flop_per_instruction_min`",
                          "The smallest, %s, is `machines.mac.flop_per_instruction_min`" %
                          machines["mac"]["flop_per_instruction_min"], text)
        open(args.fill, "w").write(text)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--machine", required=True)
    r.add_argument("--label", default="", help="a word for this run's file, for example busy")
    r.add_argument("--tests", default="")
    r.add_argument("--out", default="")
    r.add_argument("--scratch", default=os.path.join(os.environ.get("TMPDIR", "/tmp"), "opai-bench"))
    r.add_argument("--now", action="store_true", help="run at once, as the machine is (its background stated)")
    r.add_argument("--count-missing", action="store_true",
                   help="the Mac: at the end, count the instructions of a fixed-work test that found no moment to run")
    r.add_argument("--opportunistic", action="store_true",
                   help="the Mac: run whichever test the moment allows, each minute, until the deadline")
    r.add_argument("--max-wait", type=float, default=8 * 3600, help="seconds a run may wait for its moment")
    r.add_argument("--short-wait", type=float, default=1200, help="the Mac: seconds a short test waits for a quiet moment")
    r.add_argument("--cpu-patience", type=float, default=1800,
                   help="the Mac: seconds of the owner's absence after which a long test runs over other sessions' work")
    r.add_argument("--attempts", type=int, default=4, help="attempts per run before giving up")
    r.add_argument("--deadline", type=float, default=16, help="hours after the start: no run waits beyond it")
    r.add_argument("--keep", action="store_true", help="keep the build tree and outputs")
    r.add_argument("--background-build", action="store_true",
                   help="an untimed build of the engine (for a test that needs it) at the lowest priority")
    r.add_argument("--fp", default="3,5", help="fpeak seconds,repeats")
    r.add_argument("--sustained", type=int, default=240, help="seconds of the sustained run")
    r.add_argument("--stream", default="20000000,20", help="stream elements,passes")
    b = sub.add_parser("background")
    b.add_argument("seconds", nargs="?", type=float, default=10)
    f = sub.add_parser("follow")
    f.add_argument("--out", required=True)
    f.add_argument("--hours", type=float, default=12)
    f.add_argument("--interval", type=float, default=60)
    m = sub.add_parser("merge")
    m.add_argument("--out", required=True)
    m.add_argument("--monitor", default="")
    m.add_argument("--lane", default="bench")
    m.add_argument("--pending", default="", help="machines to list whose results are still to come")
    m.add_argument("--markdown", default="", help="also write the tables to this file")
    m.add_argument("--fill", default="", help="put the tables into this RESULTS.md between their markers")
    m.add_argument("results", nargs="+")
    args = ap.parse_args()
    if args.cmd == "run":
        tag = args.machine + ("-" + args.label if args.label else "")
        args.out = os.path.abspath(args.out or os.path.join(args.scratch, "result-%s.json" % tag))
        os.makedirs(os.path.dirname(args.out), exist_ok=True)
        Bench(args).go()
    elif args.cmd == "background":
        print(json.dumps(sample_background(args.seconds)))
    elif args.cmd == "follow":
        cmd_follow(args)
    elif args.cmd == "merge":
        cmd_merge(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
