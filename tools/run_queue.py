#!/usr/bin/env python3
"""run_queue.py - run the long jobs of a jobs file one after the other, unattended (rule 8 of AGENTS.md).

    nohup python3 tools/run_queue.py validation/queue.jobs --hours 10 > build/overnight/runner.log 2>&1 &

A jobs file has one job per line:   name | expected minutes | timeout minutes | shell command
Lines starting with # are comments. Each job runs in its own process group with its own log
(build/overnight/<name>.log, also in $JOB_LOG for the command itself); a job that passes its timeout is killed with
its children and the queue goes on. A job is skipped when its expected time no longer fits before the deadline, or
when less than 3 GB of disk is free. The machine is kept awake while the runner lives (caffeinate, mains power).
build/overnight/SUMMARY.md is rewritten after every job; build/overnight/DONE appears at the end. To stop after the
current job: touch build/overnight/STOP.

With --via-queue [--queue-socket PATH] each job goes through openphysics-queue (docs/queue.md) as the overnight class
instead of being started here: same jobs file, same order, logs, timeouts, skips, STOP file and summary, but the queue
starts the job only within its budget and its overnight window (or when no other class waits), and ends it with every
process it started at its timeout. Each job declares the whole budget (they ran one at a time before), unless
--queue-cores N and --queue-memory-mb M declare less. A job still waiting in the queue when its expected minutes no
longer fit before the deadline, or when the STOP file appears, is cancelled before it starts.
"""
import json, os, shutil, signal, subprocess, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "build" / "overnight"
CTL = ROOT / "openphysics-ctl"


def arg(name, default=None):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


def queue_ctl(*args, timeout=600):
    """openphysics-ctl queue ...; the parsed --json output (None when it printed none) and the exit code"""
    sock = arg("--queue-socket")
    cmd = [str(CTL), "queue", *(["--queue-socket", sock] if sock else []), *[str(a) for a in args]]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    try:
        return json.loads(r.stdout), r.returncode
    except ValueError:
        return None, r.returncode


def run_via_queue(name, exp, tmo, cmd, log, deadline):
    """one job through openphysics-queue as the overnight class; returns the outcome for the summary"""
    budget, rc = queue_ctl("budget", "--json")
    if not budget:
        return "not started: no openphysics-queue answers (start it, or run without --via-queue)"
    cores = arg("--queue-cores", budget["budget"]["cores"])
    mem = arg("--queue-memory-mb", budget["budget"]["memory_mb"])
    sub, rc = queue_ctl("submit", "--json", "--name", name, "--priority", "overnight", "--cores", cores, "--memory-mb", mem,
                        "--estimate-s", exp * 60, "--timeout-s", tmo * 60, "--cwd", ROOT, "--log", log, "--env", "JOB_LOG=%s" % log,
                        "--env", "PYTHONUNBUFFERED=1", "--client", "run_queue.py pid %d" % os.getpid(),
                        "--idempotency-key", "run_queue-%d-%s" % (os.getpid(), name), "--", "/bin/bash", "-c", cmd)
    if not sub:
        return "not started: the queue refused it (exit %d)" % rc
    jid = sub["job"]["id"]
    while True:
        job, rc = queue_ctl("wait", jid, "--timeout-s", 60, "--json")
        if job is None:  # the daemon is restarting: it keeps the job; wait for it again
            time.sleep(5)
            continue
        if job["state"] == "queued" and (OUT / "STOP").exists():
            queue_ctl("cancel", jid, "--json")
            return "not started: still waiting in the queue when the STOP file appeared"
        if job["state"] == "queued" and time.time() + exp * 60 > deadline:
            queue_ctl("cancel", jid, "--json")
            return "skipped: still waiting in the queue when its %.0f expected minutes no longer fit before the deadline" % exp
        if job["state"] in ("succeeded", "failed", "cancelled", "timed_out", "lost"):
            break
    if job["state"] == "timed_out":
        return "KILLED at its %.0f minute timeout (queue job %d)" % (tmo, jid)
    if job["state"] == "lost":
        return "lost by the queue (job %d): %s" % (jid, job.get("note", ""))
    if job.get("signal"):
        return "finished, signal %d (queue job %d)" % (job["signal"], jid)
    return "finished, exit %s (queue job %d)" % (job.get("exit_code"), jid)


def main():
    jobs_file = Path(sys.argv[1])
    hours = float(sys.argv[sys.argv.index("--hours") + 1]) if "--hours" in sys.argv else 10.0
    only = sys.argv[sys.argv.index("--only") + 1].split(",") if "--only" in sys.argv else None
    OUT.mkdir(parents=True, exist_ok=True)
    for f in ("DONE", "STOP"):
        (OUT / f).unlink(missing_ok=True)
    jobs = []
    for ln in jobs_file.read_text().splitlines():
        if not ln.strip() or ln.lstrip().startswith("#"):
            continue
        name, exp, tmo, cmd = [p.strip() for p in ln.split("|", 3)]
        if only is None or name in only:
            jobs.append((name, float(exp), float(tmo), cmd))
    via_queue = "--via-queue" in sys.argv
    awake = subprocess.Popen(["caffeinate", "-i", "-m", "-s", "-w", str(os.getpid())])
    t_start, deadline, rows = time.time(), time.time() + hours * 3600, []

    def write_summary(final=False):
        head = (f"# Overnight queue, started {time.strftime('%Y-%m-%d %H:%M', time.localtime(t_start))}, "
                f"commit {subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=ROOT, capture_output=True, text=True).stdout.strip()}"
                f"{' (finished ' + time.strftime('%H:%M') + ')' if final else ' (running)'}\n\n"
                "| job | outcome | wall | log |\n|---|---|---|---|\n")
        (OUT / "SUMMARY.md").write_text(head + "\n".join(rows) + "\n")

    for name, exp, tmo, cmd in jobs:
        log = OUT / f"{name}.log"
        if (OUT / "STOP").exists():
            rows.append(f"| {name} | not started: STOP file | | |")
            continue
        if time.time() + exp * 60 > deadline:
            rows.append(f"| {name} | skipped: its {exp:.0f} expected minutes no longer fit before the deadline | | |")
            write_summary()
            continue
        free_gb = shutil.disk_usage(ROOT).free / 1e9
        if free_gb < 3.0:
            rows.append(f"| {name} | skipped: only {free_gb:.1f} GB of disk free | | |")
            write_summary()
            continue
        t0 = time.time()
        rows.append(f"| {name} | running since {time.strftime('%H:%M')} (expected {exp:.0f} min, killed at {tmo:.0f}) | | {log.name} |")
        write_summary()
        if via_queue:
            log.write_text(f"$ {cmd}\n\n")
            try:
                outcome = run_via_queue(name, exp, tmo, cmd, log, deadline)
            except Exception as e:  # one job's trouble is never the queue's
                outcome = f"runner error: {type(e).__name__}: {e}"
            rows[-1] = f"| {name} | {outcome} | {(time.time() - t0) / 60:.1f} min | {log.name} |"
            write_summary()
            continue
        with open(log, "w") as lf:
            lf.write(f"$ {cmd}\n\n")
            lf.flush()
            p = subprocess.Popen(["/bin/bash", "-c", cmd], cwd=ROOT, stdout=lf, stderr=subprocess.STDOUT,
                                 start_new_session=True, env={**os.environ, "JOB_LOG": str(log), "PYTHONUNBUFFERED": "1"})
            try:
                rc = p.wait(timeout=tmo * 60)
                outcome = "finished, exit 0" if rc == 0 else f"finished, exit {rc}"
            except subprocess.TimeoutExpired:
                # the whole group, politely and then not; a group that is already gone answers with an OSError
                # (EPERM on macOS, ESRCH elsewhere), which must never take the queue down with it
                for sig in (signal.SIGTERM, signal.SIGKILL):
                    try:
                        os.killpg(p.pid, sig)
                    except OSError:
                        break
                    try:
                        p.wait(timeout=8)
                        break
                    except subprocess.TimeoutExpired:
                        continue
                outcome = f"KILLED at its {tmo:.0f} minute timeout"
            except Exception as e:  # one job's trouble is never the queue's
                outcome = f"runner error: {type(e).__name__}: {e}"
        wall = time.time() - t0
        rows[-1] = f"| {name} | {outcome} | {wall / 60:.1f} min | {log.name} |"
        write_summary()
    write_summary(final=True)
    (OUT / "DONE").write_text(time.strftime("%Y-%m-%d %H:%M\n"))
    awake.terminate()


if __name__ == "__main__":
    main()
