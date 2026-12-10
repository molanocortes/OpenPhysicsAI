# Overnight queue: long runs that are not worth a session's waiting time

Rule 8 of [AGENTS.md](../AGENTS.md): no run over ten minutes inside a working session. Runs that belong here are
launched by the owner when the machine is free, one at a time, with the command below, and their outcome is written
back into the row. A run is added only when the model it exercises has passed its cheap verification cases; the
column "answers" says which single number or figure the run exists for.

## How the queue is run

`nohup python3 tools/run_queue.py validation/queue.jobs --hours 10 > build/overnight/runner.log 2>&1 &` runs the jobs
of [queue.jobs](queue.jobs) one after the other without anyone watching: each in its own process group with its own
log and its own timeout (a job that hangs is killed with its children and the queue goes on), the laptop kept awake
while it runs, a job skipped when it no longer fits before the deadline or when the disk is nearly full.
`build/overnight/SUMMARY.md` is rewritten after every job; `touch build/overnight/STOP` ends the queue after the
current job. A row below becomes a line of `queue.jobs` once its command exists; studies run with `--no-write`, so the
queue never makes a leaderboard entry by itself. First run: the night of 2026-09-20, eleven jobs, about nine and a
half hours expected.

| Added | Run | Command | Expected time | Answers | Outcome |
|---|---|---|---|---|---|
| 2026-09-20 | Hertz on a mesh graded at the pole (D12 of docs/contracts/dynamics.md) | a ball mesh refined toward the contact pole (four levels, target element at the pole about a fifth of the Hertz patch radius, roughly 25 000 elements), pressed to 1.5 mm at penalty scale 50, run as a new case of `tools/dyntest.c` behind `D12_FINE=1` | about 40 min on this laptop (the 1 728 element ball took 89 s and the step falls with the smallest element) | whether the contact radius and the peak pressure meet Hertz to 5 per cent once the patch is several elements across, which is what D12 asks and no uniform mesh here can answer | not run: the case behind `D12_FINE=1` is not in `tools/dyntest.c` yet |
| 2026-09-27 | The methane fire's plume averaged over two minutes instead of 30 s | `fire_plume_long_average` in `queue.jobs` (`FIRE_T_END=128 ./build/firetest`) | about 80 min (the 38 s test takes about 25) | whether the plume's shift since the room engine (rise at 2.0 m -18 % to -40 %, velocity -20 % to -56 %, against +15 % to +37 % before) is real or an unconverged average: the block scatter falls with the longer average, and V2 and V3 are read again ([docs/lab/fire.md](../docs/lab/fire.md)) | not run yet |
| 2026-10-08 | openphysics-queue's estimates of memory and time on a quiet machine | `queue_estimates` in `queue.jobs` (`python3 tools/queuetest.py --estimates`) | about 10 min | whether the time estimate meets criterion (d) of [docs/platform/README.md](../docs/platform/README.md#5-compute-that-knows-the-machine) (a factor 2 at five sizes) when no other session loads the laptop; by day, under other sessions' load, memory met it and time missed at one of the five sizes in each run ([docs/queue.md](../docs/queue.md#verification)) | not run yet |
| 2026-11-05 | O3 of the structural verification: the finest hex8 and TET10 meshes of the order-of-accuracy cases solved directly as well as iteratively | `structural_order_o3` in `queue.jobs` (`make test-order-full`: `femtest --order` and `tettest --order` with `--factor-limit 400000000`) | not measured: estimated 20 to 60 min from the 32.6 million entry factor of the CalculiX cross-check (84 to 145 s), with factors of 99 to 184 million entries (94 to 144 million stored doubles since the supernodal solver, measured 2026-11-05 on the merged tree); needs about 3 GB free, so only when no other session runs | whether the direct and the iterative solutions agree to 1e-8 of the largest displacement on hex8 at n = 32 (standard and incompatible modes) and TET10 at n = 16, criterion O3 of [docs/release/REFERENCE_CASES.md](../docs/release/REFERENCE_CASES.md#structural-verification-observed-order-of-accuracy-and-calculix-element-for-element-on-tetrahedra); TET4 met it on 2026-11-04 | not run yet |
| 2026-11-07 | GOALS.md G20 step 12's thermography plate, all 20 layers, with 2 cells through each printed layer (a diagnostic, never the step's score) | `make build/g20fffthermal && nohup python3 tools/g20_fff_thermal.py run 2 --cells 30,25,2 > build/g20-run2-2cells.log 2>&1 &`; it reads the curator's calibration file in `~/.openphysicsai/g20/fff-process/`, which is on this Mac and not on the node | not measured: about 6 h at background priority (run 2 with one cell took 2 h 2 min, and its first layer took 44 s with 2 cells against 10 s with one); run 1's inputs, with radiation, take about twice as long | whether the point histories of layers 10 and 20 move by more than a few K with 2 cells through each printed layer, as layer 1's do not (0.2 to 10 K between 1 and 8 cells, at most 0.6 K between 4 and 8; GOALS.md G20 step 12); at the scored runs' 16 substeps, so that it compares with run 2 at one time step, whose own error is the row of 2026-11-08 | not run yet; not in `queue.jobs` |
| 2026-11-07 | GOALS.md G20 step 12's thermography plate, all 20 layers, with 2 cells across each road (a diagnostic, never the step's score; added on review) | `make build/g20fffthermal && nohup python3 tools/g20_fff_thermal.py run 2 --cells 30,50,1 > build/g20-run2-2across.log 2>&1 &`; the print is unchanged (25 roads, 25 chunks per layer, the path's time filled across each road, S6); it reads the curator's calibration file in `~/.openphysicsai/g20/fff-process/`, which is on this Mac and not on the node | not measured: about 5 to 6 h at background priority (run 2 with one cell took 2 h 2 min, and its first layer took 25 s with 2 cells across against 9 s with one); run 1's inputs, with radiation, take about twice as long; 2 across and 2 through together (`--cells 30,50,2`) took 56 s on the first layer, for the node | whether the inner roads of layers 10 and 20 move as layer 1's did with 2 cells across (the first-step artefact gone, 4 to 16 K warmer at x2 = 29.6 and 44 mm, the agreement within 5 of 268 samples for run 2's inputs; GOALS.md G20 step 12); at the scored runs' 16 substeps, so that it compares with run 2 at one time step, whose own error is the row of 2026-11-08 | not run yet; not in `queue.jobs` |
| 2026-11-08 | GOALS.md G20 step 12's runs 1 and 2, all 20 layers, at 256 thermal substeps per chunk, the time step its rule chose (diagnostics beside the step's runs and never in their place; added on the second review) | `make build/g20fffthermal && nohup python3 tools/g20_fff_thermal.py run 1 --substeps 256 > build/g20-run1-s256.log 2>&1 &`, then `run 2` the same way; it reads the curator's calibration file in `~/.openphysicsai/g20/fff-process/`, which is on this Mac and not on the node | not measured: the first layer took 8.3 (run 1) and 7.7 (run 2) times as long at 256 substeps as at 16, and the plate has 16 times as many heat steps, so 8 to 16 times the scored runs' 3 h 33 min and 2 h 2 min: about 1 to 2.5 days for run 1 and 16 to 33 h for run 2, for the node once the calibration file is there | whether layers 10 and 20 move by the first layer's time error or more: on the first layer 256 substeps put each point's mean 1.7 to 3.5 K cooler than the scored runs' 16 and every crossing of 65 C 0.09 to 0.11 s earlier, and 1024 moves them by at most 0.4 K and 0.7 % more (S7 and its diagnostics, GOALS.md G20 step 12) | not run yet; not in `queue.jobs` |

## Through openphysics-queue (2026-10-08)

The same jobs file can go through the machine-wide queue ([docs/queue.md](../docs/queue.md)) instead of being started
by the runner itself, with `openphysics-queue` running (by hand, or as the owner's LaunchAgent):
`nohup python3 tools/run_queue.py validation/queue.jobs --hours 10 --via-queue > build/overnight/runner.log 2>&1 &`.
Each job then becomes an overnight job that declares the whole budget, so it starts inside the overnight window (or
earlier when no session's job waits) and never beside another session's run; the queue enforces its timeout on its
whole process tree; the logs, the skips, the STOP file and `SUMMARY.md` are as before, and a job still waiting in the
queue when its time no longer fits or the STOP file appears is cancelled before it starts. The format of `queue.jobs`
is unchanged, and without `--via-queue` the runner behaves exactly as before.

## The first night, 2026-09-20 (commit 16e5ba9, 7 h 40 min, logs in `build/overnight/`)

Eleven jobs, ten finished, one killed at its timeout. The rows and findings of that night that used the LPBF
validation data were removed with that data on 2026-09-27 (docs/map/HISTORY.md). On an idle machine: `make test-fast` and `make test` green,
`make test-ui` 133 + 53 + 11 + 15 with no failure, the Simple, build, structural and tetrahedral walkthroughs green.
The stop walkthrough failed 4 of 13 that night and the
cause was a defect in the application, fixed the next morning (a simulation that was still ending was adopted again
every frame after "start over").
