# openphysics-queue: one queue for the machine's long runs

A nozzle study (G19) chained its long runs with `nohup` and `pgrep` loops. Runs from different sessions collided
(a load average above 20 on 8 cores), and nothing knew how much memory or time a job would take. `openphysics-queue` is the
fix (GOALS.md G22, item 5; the design and the criteria are in [platform/README.md](platform/README.md#5-compute-that-knows-the-machine)):
one small daemon per user that runs the commands it is given within a budget of cores and memory, by priority class,
and keeps a journal so that neither a crash of the daemon nor a restart loses or repeats a job.

Code: [src/ctl/queue.h](../src/ctl/queue.h) (the interface), `queue.c` (budget, scheduler, journal, protocol, the
daemon's loop), `queue_proc.c` (processes and the supervisor), `queue_estimate.c` (estimates), `queue_cli.c`
(`openphysics-ctl queue`), [src/bin/openphysics_queue.c](../src/bin/openphysics_queue.c). Tests: `tools/queuetest.c` (the scheduler)
and `tools/queuetest.py` (the real binaries), both in `make test-queue` and `make test-fast`.

## What it guarantees

- **The budget.** The cores and the memory that the running jobs declared never exceed the budget (default: 6 of the
  machine's logical cores, or all of them on a smaller machine, and 60 % of its physical memory). A job that asks for
  more than the whole budget is refused at submission.
- **Order.** Jobs start by class, then in submission order within a class: `interactive` (someone waits at the
  keyboard), `session` (the default: a working session's runs), `overnight` (long runs; they start inside the overnight
  window, 22:00 to 07:00 by default, or at any time when no job of another class is waiting). A later job starts early
  (a backfill) only if it fits now and cannot delay the planned start of the first waiting job of any class: the
  scheduler keeps one reservation per class, at the earliest time its first waiting job fits given the running jobs'
  estimates, and a later job must end before that reservation, by its own estimate, or fit beside it. A job without an
  estimate is planned to run for ever, so it never starts ahead of a reservation it could delay.
- **Nothing lost, nothing twice.** A submission is acknowledged only once it is in the journal, which is replaced
  atomically (a temporary file, `fsync` and `F_FULLFSYNC`, `rename`, `fsync` of the directory). Every job runs under a
  supervisor process of its own, in a session of its own, so the daemon can die, be killed or be restarted while jobs
  run. A job is journalled as starting before its supervisor exists; the supervisor and a restarted daemon then race for
  one claim file created with `link(2)`, which only one of them can win. A restarted daemon re-adopts every job whose
  supervisor is alive (its process id and its start time, never the id alone), takes the result of every job that ended
  meanwhile, queues again a job whose start was interrupted before any supervisor claimed it (safe: the daemon then holds
  its claim), and marks every other job lost. A job is never started again once a supervisor has claimed it.
- **Ending a job ends all of it.** When a job's first process ends, when it is cancelled or when it reaches its
  timeout, every process of the job is ended: SIGTERM (and SIGCONT, for a stopped one), then SIGKILL after the grace
  period (10 s by default). The job's processes are its process group, every descendant the supervisor has seen (a
  snapshot every 100 ms, and at once whenever a job process forks, through kqueue on macOS), and every process that
  still carries the job's marker `OPENPHYSICS_QUEUE_JOB=<32 hex digits>` in its environment. On Linux the supervisor is also a
  child subreaper, so orphans come back to it.
- **What was measured.** Each job's record keeps its exit status (or signal), wall time, user and system time, the peak
  resident size from `wait4` (the largest single process that was waited for), the largest lifetime peak of the physical
  footprint of any of its processes (macOS: read every 100 ms while they run, and from each one's zombie as it exits),
  the largest sum of its processes' memory sampled every 100 ms, the mean load average while it ran, its log, and how
  many leftover processes had to be ended. Its peak memory is the largest of these.

## Run it

By hand, in the foreground (a terminal, or `nohup ... &` with a log):

```bash
make openphysics-queue openphysics-ctl
./openphysics-queue                 # state in ~/.openphysicsai/queue, socket ~/.openphysicsai/queue/queue.sock
./openphysics-queue --cores 4 --memory-mb 4000 --window 22:00-07:00 --state-dir /tmp/q --socket /tmp/q/q.sock
```

Options: `--state-dir` (or `$OPENPHYSICS_QUEUE_STATE`), `--socket` (or `$OPENPHYSICS_QUEUE_SOCKET`; the older
`NAVIER_QUEUE_*` names are read too, for one release), `--cores`, `--memory-mb`,
`--window HH:MM-HH:MM|none` (a budget given here replaces the one in the journal; otherwise the journal's is kept),
`--grace-s`, `--default-estimate-s` (the planned duration of a running job without an estimate, 3600 s),
`--history-root DIR` (workspaces whose run records feed the estimates; default `~/OpenPhysicsAI-Projects`, or
`~/NAVIER-Projects` while only that one exists),
`--keep-finished N` (finished jobs kept in the journal, 300). One daemon owns a state directory at a time (a lock the
kernel releases however the daemon ends). SIGTERM or SIGINT stops it; running jobs go on and are re-adopted at the next
start.

### As a LaunchAgent (the owner installs it)

```bash
make openphysics-queue openphysics-ctl
tools/queue/install.sh --dry-run    # prints the property list and the commands; changes nothing
tools/queue/install.sh              # copies the daemon to ~/.openphysicsai/queue/bin, loads com.openphysicsai.queue
tools/queue/uninstall.sh            # stops and removes the agent; keeps the journal, logs and history (--purge removes them)
```

The template is [tools/queue/com.openphysicsai.queue.plist](../tools/queue/com.openphysicsai.queue.plist): started at
login, restarted when it dies (not after a clean stop), `AbandonProcessGroup` so that launchd never touches a job, and
`ProcessType Standard` (Background would throttle the jobs). Its log is `~/.openphysicsai/queue/daemon.log`. Under a
LaunchAgent, macOS asks before a background process reads `~/Downloads`, `~/Documents` or `~/Desktop`: a job working
there that fails with "Operation not permitted" needs the installed `openphysics-queue` allowed in System Settings, Privacy &
Security, Files and Folders.

## Submit and follow jobs

```bash
openphysics-ctl queue submit --name refine-3 --cores 4 --memory-mb 2000 --estimate-s 600 -- python3 study.py --level 3
openphysics-ctl queue submit --priority overnight --timeout-s 7200 --log build/fire.log -- make build/firetest
openphysics-ctl queue submit --cores 4 --fem '{"analysis":"static_structural","element":"tet10","unknowns":480000}' -- python3 run.py
openphysics-ctl queue status       # the jobs of every client, the budget and its use (--json, --all, or one ID)
openphysics-ctl queue wait 12      # exits with the job's status
openphysics-ctl queue cancel 12 --grace-s 5 --wait
openphysics-ctl queue budget --cores 4 --memory-mb 4000 --window none
openphysics-ctl queue estimate --unknowns 300000 --element hex8 --cores 4
```

- `submit` prints the job's id (`--json`: the whole record; `--wait`: waits and exits as `wait` does). It sends this
  shell's working directory and its whole environment, so the job runs as if started here (`--clean-env`: only the
  `--env NAME=VALUE` variables, over the daemon's own environment). The environment may hold secrets: it is kept on
  disk (files of mode 0600 in the private state directory) only until the job has started, then removed from the
  journal and from the attempt's `spec.json`. The command's output and errors go to `--log`
  (default `<state>/logs/<id>.log`); its input is `/dev/null`.
- Declare what the job will use: `--cores` (default 1) and `--memory-mb` (default 1024 MB, or 1.2 times the estimate
  when `--fem` gives the analysis's features). The engine's solvers run one thread per performance core (4 on the
  development laptop): declare 4 for an analysis. The job sees `OPENPHYSICS_QUEUE_ID`, `OPENPHYSICS_QUEUE_CORES`, its marker,
  and `OMP_NUM_THREADS` set to its cores unless it set that itself.
- `--estimate-s` lets the scheduler plan around the job (backfill needs it); `--fem` fills it in from the estimate.
  `--timeout-s` ends the job at that wall time (state `timed_out`). `--idempotency-key` makes a retried submission
  return the first one's job instead of a second job. `--client` labels the submitter in `status` (default: openphysics-ctl's
  pid and its parent's, or `$OPENPHYSICS_QUEUE_CLIENT`).
- `wait` exits with the job's status: its exit code; 128+N after signal N; 124 when it timed out; 125 when it has none
  (lost, or cancelled before it ran); 3 when `--timeout-s` passes first. A daemon that restarts during a `wait` is
  waited for, for up to two minutes.
- Job states: `queued`, `starting`, `running`, then `succeeded`, `failed`, `cancelled`, `timed_out` or `lost`.

## The protocol (scripts and MCP tools)

The socket speaks the framing of the control protocol ([control-protocol.md](control-protocol.md)): one JSON-RPC 2.0
object per line, in a directory and a socket only the user can open (the peer's uid is checked). Errors carry
`data.error_code` from `src/core/errors.h` (`INVALID_PARAMS`, `NOT_FOUND`, `RESOURCE_LIMIT`, `UNKNOWN_OPERATION`,
`IO_ERROR`, `BUSY`).

| Method | Params | Result |
|---|---|---|
| `hello` | none | protocol `openphysics-queue` 1, server version, pid, state directory, socket, budget, methods |
| `ping` | none | `{}` |
| `queue.submit` | `argv` (required), `name`, `cwd` (absolute; default `$HOME`), `env` (object), `env_mode` (`add` over the daemon's environment, or `replace`), `log`, `cores`, `memory_mb`, `estimate_s`, `timeout_s`, `grace_s`, `priority`, `client`, `fem`, `idempotency_key` | `{"job": {...}}` (and `"replayed": true` for a repeated key) |
| `queue.status` | `id`, or `all` / `limit` (finished jobs listed, 20) | `budget`, `usage`, `jobs` (each waiting job says why it waits and, for the first of its class, its reservation) |
| `queue.cancel` | `id`, `grace_s` | `{"job": {...}}`; a waiting job is cancelled at once, a running one is ended by its supervisor |
| `queue.wait` | `id`, `timeout_s` (30, at most 3600) | `{"job": {...}, "done": bool}` when the job ends or the time passes |
| `queue.budget` | `cores`, `memory_mb`, `overnight_window` (all optional) | `budget`, `usage`; a lower budget stops new starts but ends no running job |
| `queue.estimate` | `analysis`, `element`, `solver`, `elements`, `unknowns`, `steps`, `cores` | `memory_mb`, `wall_s`, `wall_idle_s`, the models, the machine's load, the basis |

```python
import json, os, socket
s = socket.socket(socket.AF_UNIX); s.connect(os.path.expanduser("~/.openphysicsai/queue/queue.sock"))
s.sendall(json.dumps({"jsonrpc": "2.0", "id": 1, "method": "queue.submit", "params": {
    "argv": ["python3", "run.py"], "cwd": os.getcwd(), "cores": 4, "memory_mb": 2000, "estimate_s": 300}}).encode() + b"\n")
print(json.loads(s.makefile().readline())["result"]["job"]["id"])
```

## Estimates

`openphysics-ctl queue estimate` (or `queue.estimate`, or `--fem` on a submission) gives the peak memory and the wall time of
a finite-element analysis from its unknowns (degrees of freedom: 3 per node structural, 1 thermal; from the elements
when only those are given), its element type (`hex8`, `tet10`, `tet4`), its kind (`static_structural`,
`thermomechanical`, `transient_thermal`, `conjugate_heat_transfer`), its solver (`auto` is resolved as the solvers do:
a direct factor up to 250 000 equations, else the iterative solver) and, for transient analyses, its steps. It works
without a daemon too, from the state directory's history.

The model of each class (kind, element, solver) is a power law over a floor, `y = y0 + a (N / 1e5)^p`, fitted by
weighted least squares in logarithms to the 40 newest points:

1. the queue's own history (`<state>/history.jsonl`): every job submitted with `--fem` that succeeded adds its peak
   memory and its wall time;
2. for the time only, when the queue has no history of the class, run records: `PROJECT/runs/JOB/summary.json` under
   the history roots (the solver's seconds and method, the free degrees of freedom) with `spec.json` (the mesh method
   and order, because the summary's own `element` field says `hex8` for every mesh), times 1.25 for assembly, stress
   recovery and writing, plus the default overhead;
3. the default model below.

Times depend on how crowded the laptop is as much as on the analysis. Every finished job's time is therefore stored
with the mean 1-minute load average while it ran, fitted as on an idle machine (divided by `max(1, load / logical
cores)`), and predicted for the machine as it is now (times `max(1, (load now + the job's threads) / logical cores)`).
The estimate reports the idle time, the load and the slowdown it used.

The default model (`src/ctl/queue_estimate.c`) was measured on the development laptop on 2026-10-08, while other
sessions held its load average between 17 and 75: 15 runs of `tools/queuetest.py --fem-job` (a block of voxels or
tetrahedra, held at one end and loaded at the other, through `openphysics-mcp` from project creation to the end of the
job) submitted through the queue, with N the unknowns:

| Class (static_structural) | Memory, MB: y0, a, p | Time on an idle machine, s: y0, a, p | Runs |
|---|---|---|---|
| hex8, direct | 15, 1360, 1.34 | 0.1, 74, 1.88 | 8, from 1 785 to 25 245 unknowns (cubes and slender blocks) |
| hex8, iterative | 15, 165, 1.16 | 0.1, 4.0, 1.12 | 3, from 4 131 to 25 245 |
| tet10, direct | 15, 1485, 1.30 | 0.1, 790, 2.5 | 2, 16 737 and 38 991 |
| tet10, iterative | 15, 180, 1.04 | 0.1, 4.1, 1.0 | 2, 38 991 and 76 533 (the time exponent is taken as 1) |
| tet4 | as hex8 | as hex8 | none |
| any other analysis | 30, 330, 1.16 | 0.2, 8.0, 1.12 per step | none |

At 100 000 unknowns this says about 1.4 GB and 74 s (idle) for a voxel model with the direct factor, 180 MB and 4 s
with the iterative solver. The runs also showed what `auto` costs on a tetrahedral mesh: at 38 991 unknowns of TET10 it
chose the direct factor, which took 293 s and 453 MB against 6.3 s and 82 MB for the iterative solver.

## The overnight queue through the daemon

[validation/QUEUE.md](../validation/QUEUE.md) and `tools/run_queue.py` keep their format and behaviour. With
`--via-queue` the runner hands each job of `validation/queue.jobs` to the daemon as the overnight class instead of
starting it itself, one after the other, each declaring the whole budget (they always ran alone):

```bash
nohup python3 tools/run_queue.py validation/queue.jobs --hours 10 --via-queue > build/overnight/runner.log 2>&1 &
```

The logs, the timeouts (now enforced by the job's supervisor, process tree included), the skips, the STOP file and
`build/overnight/SUMMARY.md` are as before; a job still waiting in the queue when its expected time no longer fits
before the deadline, or when the STOP file appears, is cancelled before it starts.

## Files in the state directory

| File | What it is |
|---|---|
| `journal.json` | every waiting, running and recently finished job, the budget and the counters (format `openphysicsai-queue-journal/1`) |
| `queue.sock` | the socket (mode 0600 in a 0700 directory) |
| `daemon.lock` | the lock that keeps a second daemon away; holds the owner's pid |
| `jobs/ID-ATTEMPT/` | one attempt of a job: `spec.json`, `claim`, `started.json`, `cancel`, `result.json`, `supervisor.log` (`src/ctl/queue_internal.h`) |
| `logs/ID.log` | the output of a job that named no log |
| `history.jsonl` | one line per finished analysis with its features, wall time, peak memory and load |
| `daemon.log` | the daemon's log under the LaunchAgent |

## Limits

- Cores and memory are declarations. macOS enforces no memory limit on a process tree; a job whose measured peak passes
  its declaration is flagged (`over_declared_memory`) and still runs. The engine's solvers choose their own thread
  count; the queue sets `OMP_NUM_THREADS` and `OPENPHYSICS_QUEUE_CORES` for programs that read them.
- No preemption: a running job is never paused or ended to make room. Lowering the budget only stops new starts.
- Processes started outside the queue are not counted: until every session submits its long runs here, the laptop can
  still be crowded (the load-aware estimate accounts for that in time, not in memory).
- On macOS one escape is still possible: a program signed by Apple (its environment is not shown, so the marker cannot
  be read) that leaves the job's process group and loses its parent within the few milliseconds between a fork and the
  supervisor's look at it (the shells and `sleep` are such programs). Any other program (the engine, a compiled tool,
  Python from python.org) carries the marker wherever it goes, unless it clears its own environment.
- Time estimates rest on the 1-minute load average, which lags the machine by about a minute: a load that changes
  fast makes them less accurate.

## Verification

What was run on 2026-10-08 on the development laptop, while other sessions held its load average between 17 and 80.

**The scheduler** (`./build/queuetest`; criteria S1 to S7 in the header of `tools/queuetest.c`, written before its first
run): 5 000 random simulations in simulated time and the cases by hand, 1 059 236 checks, 0 failed, in 0.1 s. Its first
run found a real defect: a job of another class that is larger than the whole budget (possible only after the budget is
lowered) counted as waiting, so overnight jobs waited for ever outside their window behind a job that can never start.
`queue_schedule` was fixed, and criterion S5 was changed in the open (the reason and the old text are beside it).

**The real processes** (`python3 tools/queuetest.py`; criteria (a), (b), (c) and (e) in its header, written before its
first run): 43 checks, 0 failed, in nine runs of 17 to 21 s at load averages from 23 to 75. One run between them failed
one check: its monitor, which then spawned `ps` for every sample, reached a median interval of 158 ms (the largest gap
1.1 s) while the laptop was swapping. The monitor now reads the process table through libproc (3 ms for every process
of the user) and held a median of 103 to 104 ms (the largest gap 188 ms) in the three runs since.

- (a) 48 to 68 samples per run, the median interval 103 to 117 ms (the largest gap 583 ms with `ps`, 188 ms since). The budget
  (4 cores, 3 000 MB) was never exceeded, by the daemon's account or by the job processes alive; at most 4 cores and
  2 400 MB were held (two jobs of 2 cores and 1 200 MB at once, as the budget allows); no job was resident above its
  declaration. Start order: B1, A3, B5 (interactive), A1, B2, B4, A4 (session), A2, B3, A5 (overnight), all in order.
- (b) The job and its supervisor lived through the daemon's SIGKILL; the restarted daemon re-adopted the job (its
  supervisor's pid and start time), recorded its exit status 7 when it ended (and `queue wait` returned 7), kept the
  waiting job and ran it once. A job whose supervisor and processes were killed while the daemon was down was marked
  lost and not run again. A forged journal naming a live stranger's pid with another start time was not adopted (lost),
  and the stranger was left alive; a job journalled as starting that no supervisor had claimed was queued again, ran
  once, and its first attempt's claim was the daemon's.
- (c) A cancel with a grace period of 1 s took 1.1 to 1.3 s and left none of the tree's six processes alive: a sleep in
  the job's group, a child ignoring SIGTERM, a Python grandchild that left the group with setsid and was orphaned, and
  sleeps started in sessions of their own whose parents exited. The reported case (such a sleep orphaned at once, which
  only the fork watch can see) was ended in every run. A job whose first process exited while two children ran left
  neither behind and reported them.
- (e) `openphysics-ctl queue status`, from a third process, listed the five jobs of each client with its label; a raw
  JSON-RPC client saw the same jobs; an unknown method, an unknown parameter and a job larger than the budget were
  refused with `UNKNOWN_OPERATION`, `INVALID_PARAMS` and `RESOURCE_LIMIT`; a repeated idempotency key was replayed.

**The estimates** (criterion (d); `python3 tools/queuetest.py --estimates`, three detached runs of about ten minutes;
the estimate over the measurement, memory then time; the criterion asks memory within 1.5 and time within 2):

| Unknowns | Run 1 (10:46) | Run 2 (10:51) | Run 3 (11:01) |
|---|---|---|---|
| 4 725 | 1.97, 1.32 | 0.97, 1.84 | 0.95, **2.47** |
| 9 801 | **0.60, 0.28** | 1.08, 0.99 | 1.09, 0.61 |
| 18 942 | 1.11, 0.89 | 1.00, 1.80 | 0.98, 1.22 |
| 35 139 | 0.97, 1.40 | 0.87, 0.60 | 0.86, 1.05 |
| 65 520 | 1.06, 1.08 | 0.98, **0.32** | 0.97, 0.63 |

- Run 1 failed at the two smallest sizes. The law's slope had been fitted through the two calibration points, which sat
  on the floor of start-up memory, and clamped at 2.5; and memory was sampled every 0.5 s, which missed a one-second
  job's peak (the same job measured 29 MB, then 39 MB). Changed before run 2, the criterion unchanged: a point closer
  than a factor 2 to the floor no longer sets the law; memory is sampled every 100 ms, and each exiting process's
  lifetime peak is read from its zombie as soon as kqueue reports the exit.
- **Memory: met** in runs 2 and 3, at every size (0.86 to 1.09). Identical jobs measured the same peak in every run
  (723 to 724 MB at 65 520 unknowns).
- **Time: not met.** One size missed in run 2 (65 520 unknowns: 138 s estimated, 434 s measured) and one in run 3 (4 725:
  1.4 s estimated, 0.57 s measured). The jobs themselves were not reproducible to that precision: identical jobs took
  0.57 to 1.50 s at 4 725 unknowns and 133, 434 and 611 s at 65 520 during the day, a factor 2.7 and 4.6, while other
  sessions held the load average between 25 and 75 and pushed memory into compression. Two effects lie outside the
  load model: a short job gets the scheduler's priority boost and barely slows down under load, and a long one slows
  down beyond the load average once its memory is compressed. The criterion for time stays open; it is in the overnight
  queue (`queue_estimates` in [validation/queue.jobs](../validation/queue.jobs)), to be judged on a machine no session
  is loading.

**The suites the task asked for**, after the queue joined the core objects: `./build/coretest` 199 passed,
`./build/opstest` 279, `./build/ctltest` 47, `python3 tools/mcptest.py` 518, none failed.

**Also run:** `tools/run_queue.py --via-queue` on a three-job file against a test daemon (the quick job and a piped
command succeeded, the slow one was ended at its timeout as `timed_out`, the summary and the logs as before); the
installer's `--dry-run` and `plutil -lint` of the property list it renders.

**Not run:** the LaunchAgent was neither installed nor loaded (the owner's decision); nothing was compiled or run on
Linux (its paths, `/proc` and the child subreaper, are written but untried).
