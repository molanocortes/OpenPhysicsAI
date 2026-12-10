#!/usr/bin/env python3
"""queuetest.py - openphysics-queue as real processes: daemons in the foreground on temporary sockets and state directories,
openphysics-ctl and raw JSON-RPC clients, and jobs that burn CPU, hold memory and fork process trees (docs/queue.md). The
scheduler alone is checked by tools/queuetest.c.

Criteria, written on 2026-10-08 before the first run (docs/platform/README.md section 5, "A queue that owns the
machine"):
 (a) Ten jobs that declare 2 cores and 1200 MB each (five burn two cores, five hold 250 MB), submitted at once by two
     client processes while a blocker holds the whole budget (4 cores, 3000 MB), never exceed the budget: a monitor
     samples the daemon's state (queue.status) and the processes (ps; since 2026-10-08 11:17 the process table through
     libproc, because a run on the swapping laptop could not sample every 100 ms with ps, median 158 ms, and failed
     that check) every 100 ms, and in no sample do the declared
     cores or memory of the running jobs exceed the budget, by the daemon's account or by the job processes alive; no
     job's resident memory exceeds what it declared. The jobs start in priority order (interactive, session,
     overnight) and in submission order within a class, all of them "in order" (one size: nothing to backfill).
 (b) The daemon killed with SIGKILL while a job runs and another waits, and started again on the same state directory:
     the running job and its supervisor live on, the job is re-adopted (supervisor pid and start time) and its exit
     status (7) is recorded when it ends; the waiting job is kept and runs afterwards; every job runs exactly once (each
     appends a line to a file of its own). A job whose supervisor and processes die while the daemon is down is marked
     lost and not run again. A forged journal naming a live stranger's pid with another start time is not adopted (the
     job is lost) and the stranger is left alive; a job journalled as starting that no supervisor ever claimed is queued
     again, runs once, and its first attempt's claim is the daemon's.
 (c) Cancel ends the whole process tree: a job whose first process starts a sleep in its group, a child that ignores
     SIGTERM, a Python grandchild that leaves the group with setsid and is orphaned, and a sleep started in a session of
     its own whose parent exits after 0.5 s; cancelled with a grace period of 1 s, none of these processes is alive
     afterwards (pid and command checked). A job whose first process exits while two such children run leaves none
     behind, and reports them as leftover processes ended. Reported, not a pass condition: a sleep in a session of its
     own whose parent exits at once (macOS hides the environment of its own programs, so only the fork watch finds it).
 (e) queue status, asked by a third process, lists the jobs of both clients with their client labels, and the same
     request as a raw JSON-RPC line from Python lists the same jobs; the protocol refuses an unknown method, an unknown
     parameter and a job larger than the budget with its stable error codes, and replays an idempotency key.
 The test takes under a minute on the development laptop and leaves nothing behind: its daemons are stopped, every
 process its jobs started is checked, and its /tmp/openphysics-queue-* workspace is deleted when it passes.

 (d) is separate and takes minutes (run it detached, rule 8 of AGENTS.md):
    python3 tools/queuetest.py --estimates > build/queue-estimates.log 2>&1 &
 Criterion (d), written on 2026-10-08 before the first run: five sizes of a static_structural job, one block refined
 (voxels of 1 mm, 24 x 8 x 6 to 64 x 20 x 15 mm, 4 725 to 65 520 unknowns; held at one end and loaded at the other;
 through openphysics-mcp from project creation to the end of the run; the direct solver, as "auto" chooses it), each
 submitted to a fresh daemon with its features after two smaller calibration jobs of the same family: the estimate the
 queue gives just before each run (from the history so far, and the machine's load) is within a factor 1.5 of the
 measured peak memory (peak_memory_mb: the largest of the kernel's peaks and the sampled sum of the job's processes)
 and within a factor 2 of the measured wall time. The default model's estimates are reported beside them.
 Run 1 (2026-10-08 10:46) failed at the two smallest sizes (memory 1.97 and 0.60, time 0.28) and passed the three
 larger; the criterion is unchanged, the estimator and the measurement were changed before run 2 (docs/queue.md,
 Verification, gives both runs and the changes).

    make openphysics-queue openphysics-ctl && python3 tools/queuetest.py
"""
import json
import os
import random
import shutil
import signal
import socket
import struct
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
QUEUE, CTL, MCP = ROOT / "openphysics-queue", ROOT / "openphysics-ctl", ROOT / "openphysics-mcp"
ME = str(Path(__file__).resolve())
PY = sys.executable
RUN = "qt%06d" % random.randrange(10 ** 6)  # this run's token: in the command line of every job it starts
PASS = FAIL = 0
PIDFILES = []  # files where jobs recorded the processes they started, read by the cleanup


def check(cond, what):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print("  FAIL: " + what, flush=True)


# ---------------------------------------------------------------------------------------------------------------------
# the jobs, run by the queue's supervisors: python3 queuetest.py --job KIND --key value ...

IGNORER = "import signal, sys, time\nsignal.signal(signal.SIGTERM, signal.SIG_IGN)\ntime.sleep(3600)\n"
ESCAPER = ("import os, sys, time\npf, tag = sys.argv[1], sys.argv[2]\nif os.fork() == 0:\n    os.setsid()\n"
           "    open(pf, 'a').write('%d %s\\n' % (os.getpid(), tag))\n    time.sleep(3600)\n    os._exit(0)\ntime.sleep(0.5)\n")
ORPHANER = ("import subprocess, sys, time\npf, secs, n = sys.argv[1], float(sys.argv[2]), sys.argv[3]\n"
            "p = subprocess.Popen(['sleep', n], start_new_session=True)\nopen(pf, 'a').write('%d sleep %s\\n' % (p.pid, n))\n"
            "time.sleep(secs)\n")


def record(pf, pid, what):
    with open(pf, "a") as f:
        f.write("%d %s\n" % (pid, what))


def job(args):
    kind, opt = args[0], dict(zip(args[1::2], args[2::2]))
    if kind == "block":  # holds its place until the test lets it go
        while not os.path.exists(opt["--go"]):
            time.sleep(0.02)
        return 0
    if kind == "burn":  # --cores N busy processes for --seconds
        n, secs, kids = int(opt["--cores"]), float(opt["--seconds"]), []
        for _ in range(n - 1):
            pid = os.fork()
            if pid == 0:
                t = time.time() + secs
                while time.time() < t:
                    pass
                os._exit(0)
            kids.append(pid)
        t = time.time() + secs
        while time.time() < t:
            pass
        for k in kids:
            os.waitpid(k, 0)
        return 0
    if kind == "hold":  # --mb touched megabytes for --seconds
        buf = bytearray(int(float(opt["--mb"]) * 1048576))
        for i in range(0, len(buf), 4096):
            buf[i] = 1
        time.sleep(float(opt["--seconds"]))
        return 0
    if kind == "mark":  # one line per run, then --seconds, then --exit
        with open(opt["--file"], "a") as f:
            f.write("ran %d %.3f\n" % (os.getpid(), time.time()))
        time.sleep(float(opt["--seconds"]))
        return int(opt.get("--exit", "0"))
    if kind == "tree":  # criterion (c)
        pf, tag = opt["--pids"], opt["--tag"]
        record(pf, os.getpid(), tag)
        p = subprocess.Popen(["sleep", "4713"])
        record(pf, p.pid, "sleep 4713")
        p = subprocess.Popen([PY, "-c", IGNORER, tag + "-ignorer"])
        record(pf, p.pid, tag + "-ignorer")
        subprocess.Popen([PY, "-c", ESCAPER, pf, tag + "-escaper"])
        subprocess.Popen([PY, "-c", ORPHANER, pf, "0.5", "4714"])
        subprocess.Popen([PY, "-c", ORPHANER, pf, "0", "4715"])  # reported only
        time.sleep(3600)
        return 0
    if kind == "leave":  # its first process exits while two children run
        pf, tag = opt["--pids"], opt["--tag"]
        p = subprocess.Popen(["sleep", "4716"])
        record(pf, p.pid, "sleep 4716")
        subprocess.Popen([PY, "-c", ESCAPER, pf, tag + "-escaper"])
        time.sleep(1.0)
        return 0
    if kind == "client":  # one of the two clients of (a): submits its jobs one after the other
        spec = json.loads(opt["--spec"])
        for j in spec["jobs"]:
            subprocess.run([str(CTL), "queue", "submit", "--name", j["name"], "--priority", j["priority"], "--cores", "2", "--memory-mb", "1200",
                            "--estimate-s", "2", "--client", spec["client"], "--", PY, ME, "--job", *j["argv"]], check=True, capture_output=True)
        return 0
    print("unknown job kind " + kind)
    return 2


# ---------------------------------------------------------------------------------------------------------------------
# the harness

def rpc(sock, method, params=None, timeout=30, rid=1):
    s = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
    s.settimeout(timeout)
    s.connect(str(sock))
    msg = {"jsonrpc": "2.0", "id": rid, "method": method}
    if params is not None:
        msg["params"] = params
    s.sendall((json.dumps(msg) + "\n").encode())
    buf = b""
    while b"\n" not in buf:
        chunk = s.recv(1 << 16)
        if not chunk:
            break
        buf += chunk
    s.close()
    return json.loads(buf.split(b"\n", 1)[0])


class Daemon:
    def __init__(self, tmp, name, *opts, state=None):
        self.state, self.sock, self.log, self.opts, self.proc = state or tmp / name, tmp / (name + ".sock"), tmp / (name + ".log"), opts, None

    def env(self):
        return {**os.environ, "OPENPHYSICS_QUEUE_SOCKET": str(self.sock), "OPENPHYSICS_QUEUE_STATE": str(self.state)}

    def start(self):
        logf = open(self.log, "a")
        self.proc = subprocess.Popen([str(QUEUE), "--state-dir", str(self.state), "--socket", str(self.sock), *self.opts], stdout=logf, stderr=logf)
        logf.close()
        t = time.time()
        while time.time() - t < 15:
            try:
                if rpc(self.sock, "ping", timeout=2).get("result") == {}:
                    return True
            except OSError:
                pass
            if self.proc.poll() is not None:
                break
            time.sleep(0.05)
        print("  daemon did not start:\n" + self.log.read_text()[-2000:])
        return False

    def kill9(self):
        os.kill(self.proc.pid, signal.SIGKILL)
        self.proc.wait()

    def stop(self):
        if self.proc and self.proc.poll() is None:
            self.proc.terminate()
            try:
                self.proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                self.proc.kill()
                self.proc.wait()

    def ctl(self, *args, timeout=120):
        return subprocess.run([str(CTL), "queue", *[str(a) for a in args]], env=self.env(), capture_output=True, text=True, timeout=timeout)

    def submit(self, name, prio, cores, mem, jobargs, est=None, client="queuetest", extra=()):
        a = ["submit", "--json", "--name", name, "--priority", prio, "--cores", cores, "--memory-mb", mem, "--client", client, *extra]
        if est:
            a += ["--estimate-s", est]
        r = self.ctl(*a, "--", PY, ME, "--job", *[str(x) for x in jobargs])
        if r.returncode != 0:
            print("  submit failed: " + r.stderr)
            return None
        return json.loads(r.stdout)["job"]["id"]

    def job(self, jid):
        return rpc(self.sock, "queue.status", {"id": jid})["result"]["job"]

    def wait_state(self, jid, states, timeout=30):
        t = time.time()
        while time.time() - t < timeout:
            j = self.job(jid)
            if j["state"] in states:
                return j
            time.sleep(0.05)
        return self.job(jid)


def lines(path):
    return len(Path(path).read_text().splitlines()) if Path(path).exists() else 0


def alive(pid, what):
    """the process lives and is still the one recorded (its command holds what was recorded)"""
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return False
    out = subprocess.run(["ps", "-o", "stat=,command=", "-p", str(pid)], capture_output=True, text=True).stdout.strip()
    return bool(out) and not out.startswith("Z") and what.split()[-1] in out


class ProcTable:
    """the processes of this machine, read through libproc on macOS (microseconds a process, where spawning ps and
    reading every process's arguments takes 30 to 150 ms on the loaded laptop); ps elsewhere"""

    def __init__(self):
        import ctypes
        import ctypes.util
        self.ct = ctypes
        self.lib = ctypes.CDLL(ctypes.util.find_library("c"), use_errno=True) if sys.platform == "darwin" else None
        if self.lib:
            u32 = ctypes.c_uint32

            class BSDInfo(ctypes.Structure):  # struct proc_bsdinfo, <sys/proc_info.h>
                _fields_ = [("flags", u32), ("status", u32), ("xstatus", u32), ("pid", u32), ("ppid", u32), ("uid", u32), ("gid", u32),
                            ("ruid", u32), ("rgid", u32), ("svuid", u32), ("svgid", u32), ("rfu", u32), ("comm", ctypes.c_char * 16),
                            ("name", ctypes.c_char * 32), ("nfiles", u32), ("pgid", u32), ("pjobc", u32), ("tdev", u32), ("tpgid", u32),
                            ("nice", ctypes.c_int32), ("start_sec", ctypes.c_uint64), ("start_usec", ctypes.c_uint64)]

            class TaskInfo(ctypes.Structure):  # struct proc_taskinfo
                _fields_ = [("virtual", ctypes.c_uint64), ("resident", ctypes.c_uint64)] + [("q%d" % i, ctypes.c_uint64) for i in range(4)] + \
                           [("i%d" % i, ctypes.c_int32) for i in range(12)]
            self.BSDInfo, self.TaskInfo = BSDInfo, TaskInfo
            self.pids = (ctypes.c_int * 8192)()

    def snapshot(self):
        """[(pid, ppid, pgid, comm)] of every live process (zombies left out)"""
        if not self.lib:
            out = subprocess.run(["ps", "-axo", "pid=,ppid=,pgid=,stat=,comm="], capture_output=True, text=True).stdout
            return [(int(a), int(b), int(c), e) for a, b, c, d, e in (ln.split(None, 4) for ln in out.splitlines() if ln.strip()) if not d.startswith("Z")]
        n = self.lib.proc_listallpids(self.pids, self.ct.sizeof(self.pids)) or 0
        info, res = self.BSDInfo(), []
        for k in range(max(0, n)):
            pid = self.pids[k]
            if pid > 0 and self.lib.proc_pidinfo(pid, 3, 0, self.ct.byref(info), self.ct.sizeof(info)) == self.ct.sizeof(info) and info.status != 5:
                res.append((pid, info.ppid, info.pgid, info.comm.decode(errors="replace")))
        return res

    def resident_mb(self, pid):
        if not self.lib:
            out = subprocess.run(["ps", "-o", "rss=", "-p", str(pid)], capture_output=True, text=True).stdout.strip()
            return int(out) / 1024.0 if out else 0.0
        t = self.TaskInfo()
        return t.resident / 1048576.0 if self.lib.proc_pidinfo(pid, 4, 0, self.ct.byref(t), self.ct.sizeof(t)) == self.ct.sizeof(t) else 0.0

    def args(self, pid):
        out = subprocess.run(["ps", "-o", "command=", "-p", str(pid)], capture_output=True, text=True).stdout
        return out.strip()


class Monitor(threading.Thread):
    """samples the daemon's account and the job processes alive every 100 ms. The processes are found from the process
    table alone: the daemon's children are the supervisors, a supervisor's child is a job's first process, and the job
    is that process's group with every descendant; what a job declared is read from its first process's arguments."""

    def __init__(self, d, cores, mem):
        super().__init__(daemon=True)
        self.d, self.cores, self.mem = d, cores, mem
        self.halt, self.samples, self.violations, self.rss_over, self.gaps = False, 0, [], [], []
        self.max_daemon, self.max_procs = [0, 0], [0, 0]
        self.table, self.tags = ProcTable(), {}  # tags: (pid of a job's first process) -> its tag

    def run(self):
        last = None
        while not self.halt:
            t0 = time.monotonic()
            try:
                r = rpc(self.d.sock, "queue.status", {"limit": 0}, timeout=5)["result"]
                act = [j for j in r["jobs"] if j["state"] in ("starting", "running")]
                c, m = sum(j["cores"] for j in act), sum(j["memory_mb"] for j in act)
                self.max_daemon = [max(self.max_daemon[0], c), max(self.max_daemon[1], m)]
                if c > self.cores or m > self.mem + 1e-6:
                    self.violations.append("daemon's account: %d cores, %.0f MB" % (c, m))
            except (OSError, ValueError, KeyError) as e:
                self.violations.append("status failed: %s" % e)
            procs = self.table.snapshot()
            sup = {p for p, pp, g, c in procs if pp == self.d.proc.pid}
            firsts = {p for p, pp, g, c in procs if pp in sup}
            jobs, members = {}, {}
            for p, pp, g, c in procs:  # the job's group, then its descendants
                if g in firsts:
                    members[p] = g
            for _ in range(8):
                for p, pp, g, c in procs:
                    if p not in members and pp in members:
                        members[p] = members[pp]
            for p, first in members.items():
                if first not in self.tags:
                    words = self.table.args(first).split()
                    self.tags[first] = next((w for w in words if w.startswith(RUN + ":")), "")
                tag = self.tags[first]
                if not tag:
                    continue
                f = tag.split(":")  # RUN:name:cCORES:mMB
                e = jobs.setdefault(f[1], [int(f[2][1:]), float(f[3][1:]), 0.0])
                e[2] += self.table.resident_mb(p)
            pc, pm = sum(v[0] for v in jobs.values()), sum(v[1] for v in jobs.values())
            self.max_procs = [max(self.max_procs[0], pc), max(self.max_procs[1], pm)]
            if pc > self.cores or pm > self.mem + 1e-6:
                self.violations.append("processes alive: %d cores, %.0f MB declared (%s)" % (pc, pm, sorted(jobs)))
            for name, v in jobs.items():
                if v[2] > v[1]:
                    self.rss_over.append("%s: %.0f MB resident, %.0f declared" % (name, v[2], v[1]))
            self.samples += 1
            now = time.monotonic()
            if last is not None:
                self.gaps.append(now - last)
            last = now
            time.sleep(max(0.0, 0.1 - (time.monotonic() - t0)))


CLASS_RANK = {"interactive": 0, "session": 1, "overnight": 2}


def part_a(tmp, daemons):
    print("== (a) ten jobs from two clients within a budget of 4 cores and 3000 MB, sampled every 100 ms; (e) status of all clients")
    d = Daemon(tmp, "a", "--cores", "4", "--memory-mb", "3000", "--window", "none", "--grace-s", "2")
    daemons.append(d)
    if not d.start():
        check(False, "(a) daemon starts")
        return
    go = tmp / "a-go"
    blocker = d.submit("blocker", "interactive", 4, 100, ["block", "--go", go, "--tag", "%s:blocker:c4:m100" % RUN], client="queuetest-main")
    d.wait_state(blocker, ("running",), 10)
    mon = Monitor(d, 4, 3000)
    mon.start()
    specs = {"client-A": ["session", "overnight", "interactive", "session", "overnight"],
             "client-B": ["interactive", "session", "overnight", "session", "interactive"]}
    procs = []
    for client, prios in specs.items():
        jobs = []
        for k, prio in enumerate(prios):
            name = "%s%d" % (client[-1], k + 1)
            tag = "%s:%s:c2:m1200" % (RUN, name)
            argv = ["burn", "--cores", "2", "--seconds", "0.8", "--tag", tag] if k % 2 == 0 else ["hold", "--mb", "250", "--seconds", "0.8", "--tag", tag]
            jobs.append({"name": name, "priority": prio, "argv": argv})
        procs.append(subprocess.Popen([PY, ME, "--job", "client", "--spec", json.dumps({"client": client, "jobs": jobs})], env=d.env()))
    for p in procs:
        check(p.wait(timeout=60) == 0, "(a) a client process submitted its five jobs")
    go.write_text("go\n")
    t = time.time()
    while time.time() - t < 60:
        r = rpc(d.sock, "queue.status", {"all": True})["result"]
        if all(j["state"] not in ("queued", "starting", "running") for j in r["jobs"]):
            break
        time.sleep(0.2)
    mon.halt = True
    mon.join(5)
    jobs = [j for j in rpc(d.sock, "queue.status", {"all": True})["result"]["jobs"] if j["name"] != "blocker"]
    check(len(jobs) == 10 and all(j["state"] == "succeeded" for j in jobs), "(a) the ten jobs succeeded: %s" % [(j["name"], j["state"]) for j in jobs])
    gaps = sorted(mon.gaps)
    med = gaps[len(gaps) // 2] if gaps else float("nan")
    print("  monitor: %d samples, median interval %.0f ms, largest %.0f ms; most held: daemon %d cores %.0f MB, processes %d cores %.0f MB" % (
        mon.samples, 1000 * med, 1000 * (gaps[-1] if gaps else float("nan")), mon.max_daemon[0], mon.max_daemon[1], mon.max_procs[0], mon.max_procs[1]))
    check(mon.samples >= 30 and med <= 0.15, "(a) the monitor sampled every 100 ms (%d samples, median %.0f ms)" % (mon.samples, 1000 * med))
    check(not mon.violations, "(a) never over the budget: %s" % mon.violations[:5])
    check(mon.max_procs[0] == 4, "(a) the budget was used: two jobs ran at once (%d cores at most)" % mon.max_procs[0])
    check(not mon.rss_over, "(a) no job resident above its declaration: %s" % mon.rss_over[:3])
    by_start = sorted(jobs, key=lambda j: j.get("start_index", 1 << 60))
    expected = sorted(jobs, key=lambda j: (CLASS_RANK[j["priority"]], j["id"]))
    print("  started: " + " ".join("%s(%s)" % (j["name"], j["priority"][0]) for j in by_start))
    check([j["id"] for j in by_start] == [j["id"] for j in expected], "(a) priority order, then submission order within a class")
    check(all(j.get("start_reason") == "in order" for j in jobs), "(a) every start was in order: %s" % sorted({j.get('start_reason') for j in jobs}))
    # (e)
    r = d.ctl("status", "--json", "--all")
    st = json.loads(r.stdout) if r.returncode == 0 else {"jobs": []}
    clients = {}
    for j in st["jobs"]:
        clients[j["client"]] = clients.get(j["client"], 0) + 1
    check(r.returncode == 0 and clients.get("client-A") == 5 and clients.get("client-B") == 5, "(e) status from a third process lists both clients' jobs: %s" % clients)
    raw = rpc(d.sock, "queue.status", {"all": True}, rid="e-raw")
    check(raw.get("id") == "e-raw" and sorted(j["id"] for j in raw["result"]["jobs"]) == sorted(j["id"] for j in st["jobs"]), "(e) a raw JSON-RPC client sees the same jobs")
    table = d.ctl("status")
    check(table.returncode == 0 and "client-A" in table.stdout and "client-B" in table.stdout, "(e) the table lists both clients")
    # the protocol's refusals and its replay
    h = rpc(d.sock, "hello")["result"]
    check(h.get("protocol") == "openphysics-queue" and "queue.submit" in h.get("methods", []), "(e) hello names the protocol and its methods")
    e = rpc(d.sock, "queue.nothing")
    check(e.get("error", {}).get("data", {}).get("error_code") == "UNKNOWN_OPERATION", "(e) an unknown method is refused: %s" % e)
    e = rpc(d.sock, "queue.submit", {"argv": ["true"], "colour": "red"})
    check(e.get("error", {}).get("data", {}).get("error_code") == "INVALID_PARAMS", "(e) an unknown parameter is refused")
    e = rpc(d.sock, "queue.submit", {"argv": ["true"], "cores": 5, "cwd": str(tmp)})
    check(e.get("error", {}).get("data", {}).get("error_code") == "RESOURCE_LIMIT", "(e) a job larger than the budget is refused")
    p = {"argv": ["true"], "cwd": str(tmp), "memory_mb": 10, "idempotency_key": RUN + "-once", "client": "raw"}
    first, again = rpc(d.sock, "queue.submit", p)["result"], rpc(d.sock, "queue.submit", p)["result"]
    check(first["job"]["id"] == again["job"]["id"] and again.get("replayed") is True, "(e) an idempotency key is replayed, not run twice")
    d.wait_state(first["job"]["id"], ("succeeded", "failed"), 20)
    d.stop()


def part_b(tmp, daemons):
    print("== (b) SIGKILL of the daemon and restart: re-adoption, the queue kept, nothing run twice")
    d = Daemon(tmp, "b", "--cores", "2", "--memory-mb", "1000", "--window", "none", "--grace-s", "2")
    daemons.append(d)
    if not d.start():
        check(False, "(b) daemon starts")
        return
    f1, f2, f3, f4 = (tmp / ("b-ran-%d" % k) for k in range(1, 5))
    r1 = d.submit("R1", "session", 2, 100, ["mark", "--file", f1, "--seconds", "3", "--exit", "7", "--tag", RUN + ":R1:c2:m100"], est=3)
    q1 = d.submit("Q1", "session", 2, 100, ["mark", "--file", f2, "--seconds", "0.3", "--exit", "0", "--tag", RUN + ":Q1:c2:m100"], est=1)
    j = d.wait_state(r1, ("running",), 15)
    t = time.time()
    while lines(f1) == 0 and time.time() - t < 10:
        time.sleep(0.05)
    sup, pid = j.get("supervisor_pid", 0), j.get("pid", 0)
    d.kill9()
    time.sleep(0.3)
    check(sup > 0 and alive(sup, "--supervise") and pid > 0 and alive(pid, RUN + ":R1"), "(b) the job and its supervisor outlive the daemon's SIGKILL")
    check(d.start(), "(b) the daemon starts again on the same state directory")
    j1, jq = d.job(r1), d.job(q1)
    check(j1["state"] == "running" and j1.get("readopted") is True and j1.get("supervisor_pid") == sup, "(b) the running job is re-adopted: %s" % {k: j1.get(k) for k in ("state", "readopted", "supervisor_pid")})
    check(jq["state"] == "queued", "(b) the waiting job is still queued (%s)" % jq["state"])
    r = d.ctl("wait", q1, "--timeout-s", "60")
    j1 = d.job(r1)
    check(r.returncode == 0, "(b) the waiting job ran afterwards (wait exit %d)" % r.returncode)
    check(j1["state"] == "failed" and j1.get("exit_code") == 7, "(b) the re-adopted job's exit status crossed the restart: %s %s" % (j1["state"], j1.get("exit_code")))
    check(d.ctl("wait", r1).returncode == 7, "(b) queue wait exits with the job's own status (7)")
    check(lines(f1) == 1 and lines(f2) == 1, "(b) each job ran exactly once (%d, %d)" % (lines(f1), lines(f2)))
    # a job whose supervisor and processes die while the daemon is down
    r2 = d.submit("R2", "session", 2, 100, ["mark", "--file", f3, "--seconds", "30", "--tag", RUN + ":R2:c2:m100"], est=30)
    j = d.wait_state(r2, ("running",), 15)
    t = time.time()
    while lines(f3) == 0 and time.time() - t < 30:
        time.sleep(0.05)
    d.kill9()
    os.kill(j["supervisor_pid"], signal.SIGKILL)
    os.killpg(j["pgid"], signal.SIGKILL)
    time.sleep(0.3)
    check(d.start(), "(b) the daemon starts after its job's supervisor died too")
    j2 = d.job(r2)
    check(j2["state"] == "lost" and "supervisor" in j2.get("note", ""), "(b) that job is marked lost: %s, %s" % (j2["state"], j2.get("note")))
    q2 = d.submit("Q2", "session", 2, 100, ["mark", "--file", f4, "--seconds", "0.1", "--tag", RUN + ":Q2:c2:m100"], est=1)
    check(d.ctl("wait", q2, "--timeout-s", "60").returncode == 0, "(b) the queue goes on after a lost job")
    time.sleep(0.5)
    check(lines(f3) == 1 and d.job(r2)["state"] == "lost", "(b) the lost job did not run again (%d runs)" % lines(f3))
    d.stop()

    print("== (b) forged journals: a live stranger with another start time; a start no supervisor claimed")
    state = tmp / "forged"
    (state / "jobs" / "1-1").mkdir(parents=True)
    (state / "jobs" / "2-1").mkdir(parents=True)
    (state / "logs").mkdir()
    for p in (state, state / "jobs", state / "logs"):
        os.chmod(p, 0o700)
    stranger = subprocess.Popen(["sleep", "4717"], start_new_session=True)
    (state / "jobs" / "1-1" / "claim").write_text("supervisor %d 12345\n" % stranger.pid)
    (state / "jobs" / "1-1" / "started.json").write_text(json.dumps({"pid": stranger.pid, "pgid": stranger.pid, "start": 12345}))
    f5 = tmp / "b-ran-5"
    argv5 = [PY, ME, "--job", "mark", "--file", str(f5), "--seconds", "0.1", "--tag", RUN + ":F2:c1:m100"]
    base = {"priority": "session", "cores": 1, "memory_mb": 100, "estimate_s": 5, "cwd": str(tmp), "client": "forged", "grace_s": 2, "env_mode": "add",
            "submitted_epoch": time.time() - 60, "started_epoch": time.time() - 30, "exit_code": -1}
    jobs = [dict(base, id=1, seq=1, attempt=1, name="stranger", state="running", argv=["sleep", "4717"], log=str(tmp / "f1.log"), marker="0" * 32,
                 supervisor_pid=stranger.pid, supervisor_start=12345, pid=stranger.pid, pgid=stranger.pid, job_start=12345, start_index=1),
            dict(base, id=2, seq=2, attempt=1, name="unclaimed", state="starting", argv=argv5, log=str(tmp / "f2.log"), marker="1" * 32, start_index=2)]
    spec2 = {"id": 2, "attempt": 1, "name": "unclaimed", "argv": argv5, "cwd": str(tmp), "env_mode": "add", "log": str(tmp / "f2.log"), "marker": "1" * 32,
             "cores": 1, "grace_s": 2}
    (state / "jobs" / "2-1" / "spec.json").write_text(json.dumps(spec2))
    (state / "journal.json").write_text(json.dumps({"format": "openphysicsai-queue-journal/1", "next_id": 3, "next_seq": 3, "next_start": 2,
                                                    "budget": {"cores": 2, "memory_mb": 1000, "overnight_window": "none"}, "jobs": jobs}))
    d = Daemon(tmp, "forged", "--grace-s", "1", state=state)
    daemons.append(d)
    if d.start():
        j1 = d.job(1)
        check(j1["state"] == "lost" and not j1.get("readopted"), "(b) a live pid with another start time is not adopted: %s" % j1["state"])
        r = d.ctl("wait", 2, "--timeout-s", "60")
        j2 = d.job(2)
        claim = (state / "jobs" / "2-1" / "claim").read_text() if (state / "jobs" / "2-1" / "claim").exists() else ""
        check(r.returncode == 0 and j2["state"] == "succeeded" and j2.get("attempt") == 2, "(b) an unclaimed start is queued again and runs: %s, attempt %s" % (j2["state"], j2.get("attempt")))
        check(claim.startswith("daemon "), "(b) the first attempt's claim is the daemon's, so no late supervisor can run it (%r)" % claim)
        check(lines(f5) == 1, "(b) it ran exactly once (%d)" % lines(f5))
        time.sleep(1.5)  # the lost job's sweep has its grace period to act, if it wrongly would
        check(stranger.poll() is None, "(b) the stranger is left alive")
    else:
        check(False, "(b) the daemon starts on a forged journal")
    stranger.kill()
    stranger.wait()
    d.stop()


def part_c(tmp, daemons):
    print("== (c) cancel ends the whole process tree; a job's leftovers end with it")
    d = Daemon(tmp, "c", "--cores", "4", "--memory-mb", "2000", "--window", "none", "--grace-s", "1")
    daemons.append(d)
    if not d.start():
        check(False, "(c) daemon starts")
        return
    pf = tmp / "c-pids"
    PIDFILES.append(pf)
    tag = RUN + ":tree:c1:m200"
    jid = d.submit("tree", "session", 1, 200, ["tree", "--pids", pf, "--tag", tag], est=60)
    t = time.time()
    while time.time() - t < 20 and (lines(pf) < 6 or time.time() - t < 1.5):
        time.sleep(0.05)
    recs = [ln.split(" ", 1) for ln in pf.read_text().splitlines()]
    recs = [(int(a), b) for a, b in recs]
    check(len(recs) == 6, "(c) the tree recorded its six processes (%d)" % len(recs))
    before = [(p, w) for p, w in recs if alive(p, w)]
    check(len(before) == 6, "(c) all six live before the cancel (%d)" % len(before))
    t0 = time.time()
    r = d.ctl("cancel", jid, "--grace-s", "1", "--wait")
    took = time.time() - t0
    j = d.job(jid)
    time.sleep(0.2)
    left = [(p, w) for p, w in recs if alive(p, w)]
    reported = [(p, w) for p, w in left if "4715" in w]
    gone = [(p, w) for p, w in left if "4715" not in w]
    print("  cancel took %.1f s; state %s, status %d, %s leftover processes ended" % (took, j["state"], r.returncode, j.get("leftover_processes_ended")))
    check(j["state"] == "cancelled", "(c) the job is cancelled (%s)" % j["state"])
    check(not gone, "(c) no process of the tree is alive after cancel: %s" % gone)
    print("  reported: a sleep in a session of its own, orphaned at once: %s" % ("ended" if not reported else "STILL ALIVE (pid %d)" % reported[0][0]))
    pf2 = tmp / "c-pids-2"
    PIDFILES.append(pf2)
    jid2 = d.submit("leave", "session", 1, 200, ["leave", "--pids", pf2, "--tag", RUN + ":leave:c1:m200"], est=5)
    r = d.ctl("wait", jid2, "--timeout-s", "60")
    j2 = d.job(jid2)
    recs2 = [(int(a), b) for a, b in (ln.split(" ", 1) for ln in pf2.read_text().splitlines())] if pf2.exists() else []
    left2 = [(p, w) for p, w in recs2 if alive(p, w)]
    check(r.returncode == 0 and j2["state"] == "succeeded", "(c) the job whose first process exits early succeeded (%s)" % j2["state"])
    check(len(recs2) == 2 and not left2, "(c) its two children did not outlive it: %s of %s" % (left2, recs2))
    check(j2.get("leftover_processes_ended", 0) >= 2, "(c) they are reported as leftover processes ended (%s)" % j2.get("leftover_processes_ended"))
    d.stop()


def cleanup(daemons):
    for d in daemons:
        if d.proc and d.proc.poll() is None:
            d.proc.kill()
            d.proc.wait()
    killed = 0
    for d in daemons:  # every job group the supervisors recorded whose leader is still this run's, and the supervisors
        for st in Path(d.state).glob("jobs/*/started.json"):
            try:
                s = json.loads(st.read_text())
                if s.get("pgid") and alive(s["pgid"], RUN):
                    os.killpg(s["pgid"], signal.SIGKILL)
                    killed += 1
                if s.get("supervisor_pid") and alive(s["supervisor_pid"], str(st.parent)):
                    os.kill(s["supervisor_pid"], signal.SIGKILL)
                    killed += 1
            except (OSError, ValueError):
                pass
    for pf in PIDFILES:
        if pf.exists():
            for ln in pf.read_text().splitlines():
                pid, what = ln.split(" ", 1)
                if alive(int(pid), what):
                    os.kill(int(pid), signal.SIGKILL)
                    killed += 1
    out = subprocess.run(["ps", "-axo", "pid=,command="], capture_output=True, text=True).stdout
    for line in out.splitlines():
        pid, _, cmd = line.strip().partition(" ")
        if RUN in cmd and int(pid) != os.getpid():
            try:
                os.kill(int(pid), signal.SIGKILL)
                killed += 1
            except OSError:
                pass
    return killed


# ---------------------------------------------------------------------------------------------------------------------
# (d) the estimates against measured static_structural jobs

def box_stl(path, sx, sy, sz):
    p = [(x, y, z) for z in (0, sz) for y in (0, sy) for x in (0, sx)]
    quads = [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)]
    with open(path, "wb") as f:
        f.write(b"queuetest block".ljust(80, b" "))
        f.write(struct.pack("<I", 12))
        for a, b, c, dd in quads:
            for tri in ((p[a], p[b], p[c]), (p[a], p[c], p[dd])):
                f.write(struct.pack("<3f", 0, 0, 0))
                for v in tri:
                    f.write(struct.pack("<3f", *v))
                f.write(b"\0\0")


def fem_job(args):
    """one static_structural analysis of an nx x ny x nz mm block through openphysics-mcp, from project creation to the end
    of the job (voxel cells of 1 mm, or with --element tet10|tet4 a tetrahedral mesh of --size mm at the surface);
    prints the model's counts and the solver's seconds as one JSON line"""
    sys.path.insert(0, str(ROOT / "tools"))
    from mcptest import Client
    opt = dict(zip(args[0::2], args[1::2]))
    nx, ny, nz = int(opt["--nx"]), int(opt["--ny"]), int(opt["--nz"])
    work = Path(tempfile.mkdtemp(prefix="openphysics-queue-fem-", dir="/tmp"))
    signal.signal(signal.SIGTERM, lambda *a: (shutil.rmtree(work, ignore_errors=True), os._exit(143)))  # a cancel cleans up too
    stl = work / "block.stl"
    box_stl(stl, float(nx), float(ny), float(nz))
    c = Client(["--embedded", "--workspace", str(work / "ws"), "--allow-read", str(work)])
    c.initialize()

    def call(op, a):
        r = c.call(op, a)["result"]["structuredContent"]
        if not r.get("ok"):
            raise SystemExit("%s: %s" % (op, json.dumps(r.get("error"))[:400]))
        return r.get("value", {})

    call("project_create", {"name": "block"})
    body = call("geometry_import", {"path": str(stl), "units": "mm", "name": "block"})["body"]
    tr = body["placement"]["translation_mm"]
    call("material_define", {"material": {"id": "steel_q", "name": "steel, test values", "family": "metal", "status": "user_supplied", "provenance": "queuetest.py",
                                          "youngs_modulus_pa": {"value": 200e9}, "poisson_ratio": {"value": 0.3}, "density_kg_m3": {"value": 7850}}})
    call("material_assign", {"body": "block", "material": "steel_q", "source": "user"})
    if opt.get("--element", "hex8") == "hex8":
        mesh = call("mesh_generate", {"element_size": "1 mm"})
    else:  # a tetrahedral mesh of the block: TET10 (order 2) or TET4, cells of --size mm at the surface
        mesh = call("mesh_generate", {"method": "tet", "surface_size": "%s mm" % opt.get("--size", "1"), "order": 2 if opt["--element"] == "tet10" else 1,
                                      "max_elements": 2000000})
    call("selection_create", {"name": "root", "query": {"plane": {"axis": "x", "at": tr[0]}}, "source": "user"})
    call("selection_create", {"name": "tip", "query": {"plane": {"axis": "x", "at": tr[0] + nx}}, "source": "user"})
    call("boundary_apply", {"name": "held", "kind": "fixed", "selection": "root", "source": "user"})
    call("boundary_apply", {"name": "load", "kind": "force", "selection": "tip", "force": ["0 N", "0 N", "-100 N"], "source": "user"})
    jid = call("analysis_run", {"label": "queuetest block", "solver": opt.get("--solver", "auto")})["job_id"]
    st = {}
    for _ in range(2000):
        st = call("job_status", {"job_id": jid, "wait_seconds": 10})
        if st.get("state") not in ("queued", "running"):
            break
    summ = st.get("summary") or {}
    model, solver = summ.get("model", {}), summ.get("solver", {})
    print(json.dumps({"state": st.get("state"), "elements": model.get("elements"), "nodes": model.get("nodes"), "free_dofs": model.get("free_dofs"),
                      "method": solver.get("method"), "solver_seconds": solver.get("seconds"), "mesh": mesh.get("mesh", {}).get("elements")}))
    c.close()
    shutil.rmtree(work)
    return 0 if st.get("state") == "succeeded" else 1


def estimates_check():
    tmp = Path(tempfile.mkdtemp(prefix="openphysics-queue-est-", dir="/tmp"))
    d = Daemon(tmp, "est", "--cores", "4", "--memory-mb", "4000", "--window", "none", "--history-root", str(tmp / "none"))
    daemons = [d]
    rows = []
    try:
        if not d.start():
            return 2
        # (nx, ny, nz) blocks of 1 mm voxels: two calibration sizes, then the five sizes the criterion judges
        calibration = [(16, 6, 4), (20, 7, 5)]
        sizes = [(24, 8, 6), (32, 10, 8), (40, 13, 10), (52, 16, 12), (64, 20, 15)]
        for k, (nx, ny, nz) in enumerate(calibration + sizes):
            elements = nx * ny * nz
            unknowns = 3 * (nx + 1) * (ny + 1) * (nz + 1)
            fem = {"analysis": "static_structural", "element": "hex8", "solver": "auto", "elements": elements, "unknowns": unknowns}
            est = rpc(d.sock, "queue.estimate", fem)["result"]
            default = json.loads(subprocess.run([str(CTL), "queue", "--state-dir", str(tmp / "empty"), "--queue-socket", str(tmp / "no.sock"), "estimate", "--json",
                                                 "--unknowns", str(unknowns), "--elements", str(elements)], capture_output=True, text=True,
                                                env={**os.environ, "HOME": str(tmp)}).stdout)  # no history, no run records: the default model
            log = tmp / ("fem-%d.log" % k)
            r = d.ctl("submit", "--json", "--name", "block-%d" % unknowns, "--cores", "4", "--fem", json.dumps(fem), "--log", log, "--", PY, ME, "--fem-job",
                      "--nx", nx, "--ny", ny, "--nz", nz)
            jid = json.loads(r.stdout)["job"]["id"]
            w = d.ctl("wait", jid, timeout=3600)
            j = d.job(jid)
            out = [ln for ln in log.read_text().splitlines() if ln.startswith("{")]
            info = json.loads(out[-1]) if out else {}
            row = {"kind": "calibration" if k < len(calibration) else "judged", "nx_ny_nz": [nx, ny, nz], "unknowns": unknowns, "elements": elements,
                   "state": j["state"], "measured_memory_mb": j.get("peak_memory_mb"), "measured_wall_s": j.get("wall_s"), "peak_rss_mb": j.get("peak_rss_mb"),
                   "peak_footprint_mb": j.get("peak_footprint_mb"), "peak_sampled_mb": j.get("peak_sampled_mb"), "estimate_memory_mb": est["memory_mb"],
                   "estimate_wall_s": est["wall_s"], "estimate_basis": est["basis"], "default_memory_mb": default.get("memory_mb"), "default_wall_s": default.get("wall_s"),
                   "estimate_load": est["machine"]["load_average_1min"], "estimate_slowdown": est["machine"]["slowdown"], "estimate_wall_idle_s": est["wall_idle_s"],
                   "job_load_mean": j.get("load_mean"), "measured_wall_idle_s": (j.get("wall_s") or 0) / max(1.0, (j.get("load_mean") or 0) / os.cpu_count()),
                   "model": info, "wait_exit": w.returncode}
            rows.append(row)
            print(json.dumps(row), flush=True)
        judged = [r for r in rows if r["kind"] == "judged"]
        ok = True
        print("\n%9s %9s %10s %10s %7s %9s %9s %7s %10s %9s %13s %13s" % ("unknowns", "solver", "mem est", "mem meas", "ratio", "wall est", "wall meas", "ratio", "mem dflt",
                                                                            "wall dflt", "load at est", "load in job"))
        for r in rows:
            mr = r["estimate_memory_mb"] / r["measured_memory_mb"] if r["measured_memory_mb"] else float("nan")
            tr_ = r["estimate_wall_s"] / r["measured_wall_s"] if r["measured_wall_s"] else float("nan")
            good = r["state"] == "succeeded" and 1 / 1.5 <= mr <= 1.5 and 0.5 <= tr_ <= 2
            if r in judged:
                ok &= good
            print("%9d %9s %10.0f %10.0f %7.2f %9.1f %9.1f %7.2f %10.0f %9.1f %13.1f %13.1f  %s%s" % (r["unknowns"], (r["model"].get("method") or "?")[:9], r["estimate_memory_mb"],
                  r["measured_memory_mb"] or 0, mr, r["estimate_wall_s"], r["measured_wall_s"] or 0, tr_, r["default_memory_mb"] or 0, r["default_wall_s"] or 0,
                  r["estimate_load"], r["job_load_mean"] or 0, r["kind"], "" if r["kind"] == "calibration" else (" pass" if good else " FAIL")))
        (ROOT / "build").mkdir(exist_ok=True)
        (ROOT / "build" / "queue-estimates.json").write_text(json.dumps(rows, indent=1))
        print("\nQUEUE ESTIMATES (d): %s; the rows are in build/queue-estimates.json" % ("pass" if ok else "FAIL"))
        return 0 if ok else 1
    finally:
        for dd in daemons:
            dd.stop()
        cleanup(daemons)
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    if "--job" in sys.argv:
        return job(sys.argv[sys.argv.index("--job") + 1:])
    if "--fem-job" in sys.argv:
        return fem_job(sys.argv[sys.argv.index("--fem-job") + 1:])
    for b in (QUEUE, CTL):
        if not b.exists():
            print("%s not built (make openphysics-queue openphysics-ctl)" % b.name)
            return 2
    if "--estimates" in sys.argv:
        return estimates_check()
    t0 = time.time()
    tmp = Path(tempfile.mkdtemp(prefix="openphysics-queue-", dir="/tmp"))
    daemons = []
    try:
        part_a(tmp, daemons)
        part_b(tmp, daemons)
        part_c(tmp, daemons)
    finally:
        stray = cleanup(daemons)
    took = time.time() - t0
    check(stray == 0, "nothing of the test was left running (%d processes had to be killed)" % stray)
    check(took < 60, "the test took under a minute (%.1f s)" % took)
    print("\nQUEUE: %d passed, %d failed (%.1f s)" % (PASS, FAIL, took))
    if FAIL == 0:
        shutil.rmtree(tmp, ignore_errors=True)
    else:
        print("workspace kept: %s" % tmp)
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
