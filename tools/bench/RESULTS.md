# Benchmarks: the three computers that run OpenPhysicsAI

Up: [docs/compute-nodes.md](../../docs/compute-nodes.md) · code: [bench.py](bench.py), [fpeak.c](fpeak.c),
[stream.c](stream.c), [macsoc.c](macsoc.c), [lab_dmr.json](lab_dmr.json), [lbm_sphere_cpu.json](lbm_sphere_cpu.json),
[lbm_sphere_gpu.json](lbm_sphere_gpu.json) · the monitor page reads `~/.openphysicsai/monitor/bench.json`

One fair, repeatable comparison of the machines the lab runs on: the development Mac and the two compute nodes. The
same suite, from the same commit, on each machine; every run records what else the machine was doing.

| Machine | Processor | Memory | Notes |
|---|---|---|---|
| mac | Apple M2: 4 performance + 4 efficiency cores, 8-core GPU | 8 GB, shared by CPU and GPU | fanless MacBook Air, shared with the owner's work and many sessions |
| desktop | Intel Core i7-7740X: 4 cores / 8 threads | 50 GB in its WSL Linux | processor capped at 80 % by the owner after two power cuts |
| surface | Intel Core i7-11370H: 4 cores / 8 threads, NVIDIA RTX 3050 Ti | 24 GB in its WSL Linux | the owner's Surface Laptop Studio, lid closed, on mains |

The desktop node was retired on 2026-10-28 (returned with its disks); its numbers below are kept as measured on
2026-10-10, and the surface is the only node now.

## The tests

| Id | What | Unit | Kept |
|---|---|---|---|
| `fp-peak-1` | peak floating point, double precision, one thread | GFLOP/s | best of 5 bursts of 3 s |
| `fp-peak-all` | the same on every logical CPU | GFLOP/s | best of 5 bursts of 3 s |
| `stream-1` | memory bandwidth, STREAM triad, one thread | GB/s | best of 19 passes |
| `stream-all` | the same on every logical CPU | GB/s | best of 19 passes |
| `fp-sustained-all` | `fp-peak-all` without a pause for 4 minutes | GFLOP/s | the last minute's mean, beside the first's |
| `build` | the engine built from clean: `make -jN headless`, N = logical CPUs | s | median of 3 runs |
| `lab` | one fixed lab simulation: [lab_dmr.json](lab_dmr.json) through `build/labrun` | s | median of 3 runs |
| `lbm-cpu` | the lab's 3D flow solver on the CPU, double precision: [lbm_sphere_cpu.json](lbm_sphere_cpu.json) | MLUPS | median of 3 runs |
| `lbm-gpu` | the same on the Mac's GPU through Metal, single precision: [lbm_sphere_gpu.json](lbm_sphere_gpu.json) | MLUPS | median of 3 runs |
| `fe` | one fixed finite-element job: `navier-ctl study run examples/bracket_comparison/study.json` | s | median of 3 runs |

- **Peak floating point** ([fpeak.c](fpeak.c)). One portable C source, built on each machine by its own clang with
  `-O3 -march=native` (x86-64) or `-mcpu=native` (arm64), never with fast-math. Each thread updates 48 (AVX2, NEON) or
  64 (AVX-512) independent accumulators with `fma(a, b, x)`, held in registers: more independent chains than the
  processor's FMA pipes times their latency (4 cycles), so that the pipes never wait. The compiled loops were read on
  each machine: 24 `fmla.2d` per round on the M2, 24 `vfmadd231pd ymm` per two rounds on the i7-7740X, 16
  `vfmadd231pd ymm` (registers ymm16 and up, AVX-512VL) on the i7-11370H; nothing else in the loop but its counter.
  a and b are read at run time (a = b = 1), so after n rounds every accumulator must hold exactly x0 + n: the program
  checks this for every accumulator of every thread, which proves the counted 2 x accumulators x n operations were
  done. Threads run until a common stop flag and the machine's rate is the sum of the threads' rates, so that fast
  and slow cores each count for what they did. Each thread also reads its own CPU time, so that a busy machine's
  run also says what a thread did while it held a core.
- **Memory bandwidth** ([stream.c](stream.c)): John D. McCalpin's STREAM triad, `a[j] = b[j] + q*c[j]`, counted as
  3 x 8 bytes per element, after his definition and rules ("Memory Bandwidth and Machine Balance in Current High
  Performance Computers", IEEE TCCA Newsletter, December 1995; <https://www.cs.virginia.edu/stream/>): arrays of
  20,000,000 doubles (160 MB each, 480 MB in all, more than four times the caches of every machine: 28 MB on the M2,
  8 MB L3 on the i7-7740X, 12 MB L3 on the i7-11370H), 20 passes, the first not counted, the best kept. It is our
  own code, so these are STREAM-like triad results, not results of McCalpin's `stream.c`. Threads share each pass in
  blocks of 32768 elements, as the engine's thread pool shares its loops. Each pass has its own q, and after the last
  pass every element is checked (relative error under 1e-13).
- **Sustained floating point**: the all-core FMA load for 240 s without a pause, its rate printed every 10 s; the
  first minute against the last shows how far a machine slows as it warms (the Mac has no fan).
- **The build**: a fresh copy of `Makefile`, `src/` and `tools/` of one commit (without `tools/bench`, which the
  build does not use; each machine hashes the files and their contents, and the hashes must agree), cleaned before
  each run, then `make -j8 headless` with the machine's own
  clang. On the Mac the target also compiles the two Objective-C files of the Metal flow engine; the rest is the same.
- **The lab simulation**: [lab_dmr.json](lab_dmr.json) is `examples/lab/double_mach_reflection.json` (Woodward and
  Colella's Mach 10 shock on a 30 degree wedge: 2D Euler, HLLC, block AMR with cut cells, double precision) with its
  size fixed: AMR level 2 instead of 3 (finest cell 1/320 of the unit length, 1024 x 640 effective cells), the same
  end time 0.25, 20 frames instead of 50, so that the run is computation, not output, and its progress can be timed.
  Threads: the engine's own choice, which is its performance cores on a Mac (4) and every logical CPU on Linux (8)
  (`cpu_perf_count()` in `src/threads.c`). Its rate in the first and the last minute is counted in cell updates
  (steps x cells between frames), since the work per step grows as the mesh refines.
- **The lab's 3D flow solver**: [lbm_sphere_cpu.json](lbm_sphere_cpu.json) is `examples/lab/sphere_wake_3d.json` (a
  sphere at Reynolds number 300; D3Q19 lattice Boltzmann, 192 x 96 x 96 = 1,769,472 cells) for 0.6 s of flow, 2289
  steps, on the engine's double-precision CPU engine; [lbm_sphere_gpu.json](lbm_sphere_gpu.json) the same on its
  Metal GPU engine (single precision; it runs whole batches of 100 steps, so 2300), which exists on the Mac only. The
  result is the solver's own count of million lattice-cell updates per second (MLUPS).
- **The finite-element job**: the repository's release example, two versions of a wall bracket compared through
  `navier-ctl study run`: 16 static structural analyses on voxel meshes of 4, 2 and 1 mm (the largest about 53,000
  elements), sparse Cholesky. The engine's own thread count, as above.
- **The Mac's own telemetry** ([macsoc.c](macsoc.c)): beside every run on the Mac, once a second, the clock and busy
  cores of each CPU cluster, the CPU, GPU and memory power, the GPU's busy share and clock, read without
  administrator rights from IOReport (the counters Activity Monitor and powermetrics read), the clocks taken from the
  Mac's own table in its device tree (performance cores 660 to 3504 MHz, efficiency cores 600 to 2424 MHz, GPU 444 to
  1398 MHz on this M2). On the nodes the compute monitor's counters give the clock (cycles per busy second).

## Criteria for a valid result

Written on 2026-10-09 at 00:55 CEST, before the first measured run, and not changed after it. (The smoke tests before
it checked the programs with tiny sizes on the busy Mac; their numbers are not results.) The Mac's part was extended
at the owner's request at the same time, also before any measured run.

1. **The same work everywhere.** One commit; the build tree's hash equal on the three machines; each scenario's
   SHA-256 (printed by `labrun`) equal; the same study file.
2. **Right answers.** fpeak: every accumulator equal to its closed form x0 + n, exactly. stream: every element within
   1e-13 of b + q c. The build: exit 0 and `navier-ctl` and `build/labrun` produced. The lab simulation: exit 0, its
   21 frames (the start and 20) written, and its number of time steps within 1 % on every machine (the same work).
   The flow solver: exit 0, 2289 steps on the CPU (2300 on the GPU). The study: exit 0, and its six load-region
   displacements within 1e-6 (relative) of `examples/bracket_comparison/expected_output/evidence.json`.
3. **Background.** Other work, the logical CPUs kept busy by anything that is not the test (machine-wide CPU time
   from `/proc/stat` or the Mach host statistics, minus the CPU time of the test's own processes), at most 0.5 CPU
   on average over each run. Recorded with every run, with the load average and the swap in use before and after;
   on the Mac also the clusters' clocks and power; for the nodes also the compute monitor's view of the same minutes
   (`/api/state`: other lanes' jobs, busy share, counted floating-point operations, clock).
4. **Repeatability.** (largest - smallest) / median at most 5 % over the three timed runs of `build`, `lab`, `lbm-*`
   and `fe`, and over the repeats of `fp-peak` (5) and the passes of `stream` (19).
5. **The machines' own rules.** The Mac: a long test (minutes) starts only with the owner idle at least ten minutes
   (HIDIdleTime) and `memory_pressure` reporting over 40 % free; if other sessions keep the processors busy, it
   waits up to 30 more minutes of the owner's absence for them, then runs with the background stated. A short test
   (seconds) runs in the first moment when other work keeps under half a CPU busy. On the owner's request the short
   tests and the GPU flow test are also measured at once, on the busy Mac, with their conditions: those results are
   labelled "measured busy" and do not meet criterion 3. The nodes: a run starts only after 20 s in which other work
   outside the idle-priority class (SCHED_IDLE, which yields to the test by its own design) kept less than 0.3 CPU
   busy and had fewer than 0.3 threads waiting (for one-thread tests: less than 0.3 CPU of other work of any class);
   a run is stopped, and later repeated, as soon as other work outside the idle class uses half a CPU or more, or has
   one thread or more waiting to run, on average over 3 s, so that the benchmark never slows another lane's job. The desktop: its 80 %
   processor cap in place (its clock in the monitor's counters no higher than about 3.5 GHz), no run longer than the
   15-minute sustained phase of the owner's power test ([tools/monitor/powertest.sh](../monitor/powertest.sh)), and
   30 s of rest between runs, as in that test.
6. **Measured, estimated, datasheet.** A measurement is what a test timed. An estimate is labelled as one and says
   how it was made; the only one here is the Mac's quiet single-core estimate: operations per clock cycle measured
   while the thread held a performance core, times the top clock of the Mac's own clock table, made only when the
   measured operations per cycle show a performance core (14 to 17 of its 16). A theoretical peak (operations per
   cycle x top clock x cores) is called that and never shown as a measurement.
7. **Reporting.** A result that misses a criterion is still reported, with the criterion it misses.

## Results

Measured on 2026-10-09 between 00:54 and 10:51 (Mac) and 04:30 and 05:10 (surface), from commit e5cc903 of
`improve/bench` for the build tree and the scenarios (the later commits change only the suite's own Python and this
page). `~/.openphysicsai/monitor/bench.json` holds the same numbers with each one's conditions. **The desktop has no
result yet**: from 00:53 to past 12:30 another lane's research jobs kept it busy, and its run
(job `20261009-090353-bench2` in lane `bench`) waits for them, as criterion 5 requires; when it has run, `bench.py
merge ... --fill tools/bench/RESULTS.md` puts its column into the tables below and into bench.json. The surface's two
one-thread tests wait the same way for the showcase runner's idle-priority work.

<!-- tables: written by bench.py merge --markdown -->
| Test | Unit | mac | desktop | surface | Best |
|---|---|---:|---:|---:|---|
| Peak floating point (FP64), one core | GFLOP/s | 54.5 | 54.7 | - | desktop |
| Peak floating point (FP64), all cores | GFLOP/s | 272 | 216 | 259 | mac |
| Memory bandwidth, STREAM triad, one thread | GB/s | 71.2 | - | - |  |
| Memory bandwidth, STREAM triad, all threads | GB/s | 59.3 | 22.1 | 49.0 | mac |
| Sustained floating point (FP64), all cores, last of 4 minutes | GFLOP/s | 259 | 215 | 250 | mac |
| Engine build from clean, make -jN headless | s, lower is better | 9.09 | 18.5 | 14.8 | mac |
| Lab simulation: double Mach reflection, 2D AMR (fixed size) | s, lower is better | 69.8 | 147 | 109 | mac |
| Lab flow: 3D lattice Boltzmann on the CPU, FP64 | MLUPS | 27.0 | 23.5 | 25.5 | mac |
| Lab flow: 3D lattice Boltzmann on the GPU (Metal, FP32) | MLUPS | 239 | - | - |  |
| Finite elements: bracket comparison study (navier-ctl) | s, lower is better | 54.8 | 110 | 69.4 | mac |

| Test | mac | desktop | surface |
|---|---|---|---|
| fp-peak-1 | valid | valid | not run |
| fp-peak-all | valid | not valid: spread 9.0 % > 5 % | valid |
| stream-1 | not valid: other work 1.61 CPUs > 0.5 | not run | not run |
| stream-all | not valid: spread 40.0 % > 5 % | not valid: spread 14.3 % > 5 % | not valid: spread 8.1 % > 5 % |
| fp-sustained-all | not valid: other work 0.78 CPUs > 0.5 | valid | valid |
| build | not valid: other work 1.23 to 1.31 CPUs > 0.5 | valid | valid |
| lab | not valid: other work 1.33 to 1.34 CPUs > 0.5 | valid | valid |
| lbm-cpu | not valid: other work 1.22 to 1.33 CPUs > 0.5 | valid | valid |
| lbm-gpu | not valid: other work 0.74 to 0.79 CPUs > 0.5 | not available | not available |
| fe | not valid: other work 0.51 CPUs > 0.5 | valid | valid |
<!-- /tables -->

Every result was right (criterion 2): every fpeak accumulator matched its closed form exactly, every STREAM element its
expected value; the build produced its binaries; the double Mach reflection took 6044 steps and wrote 21 frames on
every machine; the flow solver 2289 steps on the CPU and 2300 on the GPU; the bracket study's six displacements
equal `expected_output` to the last bit on the M2 and on the Intel machines alike (relative difference 0.0). The same
work everywhere (criterion 1): the build tree's hash was `708dc165...` on every machine (639 files), the scenarios'
SHA-256 `a7e3de5e...` (lab) and `c730f19f...` (flow, CPU) on every machine. On the nodes the processor's own counter
agreed with fpeak's closed-form count: over the surface's four-minute sustained run FP_ARITH_INST_RETIRED counted
59,977 GFLOP for the whole machine, fpeak 60,188 for its own threads (0.35 % apart).

### The Mac, busy, hot and cool

The Mac was never fully quiet in this session (the Claude app and the window server alone keep about half a thread
busy), and for most of the night other sessions kept 2 to 8 of its 8 threads busy with 4 to 7 GB in swap. So the
Mac's numbers are measurements with their conditions, in three sets:

| Test | Busy: the owner at work, other sessions working (00:54 to 01:14) | Hot: the owner away, other sessions working (02:12 to 03:01) | Cool: the owner away, other work under about one thread (07:07 to 10:51) |
|---|---:|---:|---:|
| Peak FP64, one core (GFLOP/s) | 13.0 | 42.9 | **54.5** (valid) |
| Peak FP64, all cores (GFLOP/s) | 70.3 | 186 | **272** (valid) |
| STREAM triad, one thread (GB/s) | 45.0 (median pass 16) | 44.4 (median pass 40) | **71.2** (median pass 69) |
| STREAM triad, all threads (GB/s) | 42.1 (median pass 10) | 54.8 (median pass 39) | **59.3** (median pass 48) |
| Sustained FP64, all cores, last minute (GFLOP/s) | | 143 (first minute 143) | **259** (first minute 255) |
| Engine build from clean (s) | | 14.2 | **9.09** |
| Lab: double Mach reflection (s) | | 116 | **69.8** |
| Lab flow on the CPU, FP64 (MLUPS) | | 14.8 | **27.0** |
| Lab flow on the GPU, Metal FP32 (MLUPS) | 120 | 212 | **239** |
| Finite elements: bracket study (s) | | 82.0 | **54.8** (2 of 3 runs valid) |
| Load average at the start | 21 to 29 | 4 to 12 | 1.6 to 5.1 |
| Swap in use (GB) | 4.6 to 7.1 | 4.4 to 4.7 | 4.0 to 4.1 |
| Other work (threads busy, average) | 5.6 to 7.6 | 2.0 to 4.1 | 0.0 to 1.3 (STREAM: up to 1.9 over its half second) |
| Performance cores' clock (top 3.504 GHz) | 1.2 to 2.2 GHz | 2.0 to 2.9 GHz | 3.50 GHz (the CPU flow: 3.35 falling to 2.94) |
| CPU power (macsoc) | 5 to 6 W | 6.5 to 9 W | 13 to 19 W |

- **Measured busy, the M2 does a quarter to a half of what it does cool**: 13 against 54.5 GFLOP/s on one core,
  70 against 272 on all, 120 against 239 MLUPS on its GPU. The busy numbers are what a job started now on the shared
  Mac gets; the cool ones what the chip does.
- **The quiet single-core estimate held.** Made in the hot set (a thread that held a performance core did 15.8
  operations per cycle at 2.805 GHz; at the top clock of the Mac's own table, 3.504 GHz: 55.3 GFLOP/s, labelled as an
  estimate), it was then measured cool: 54.5 GFLOP/s, 15.6 per cycle at 3.504 GHz. The efficiency cores do 7.6 per
  cycle (18.3 GFLOP/s at 2.424 GHz at background priority, which keeps a thread on them): the M2's four and two
  128-bit FMA pipes per core, 16 and 8 double-precision operations per cycle.
- **Theoretical peak, all cores: 302 GFLOP/s, not a measurement** (4 x 16 x 3.504 + 4 x 8 x 2.424). Measured cool:
  272 in 3-second bursts (90 %), 259 held for four minutes.
- **Burst against sustained.** Cool, four minutes of all-core FMA kept the performance cores at 3.50 GHz on 13.5 W
  (255 GFLOP/s in the first minute, 259 in the last); the memory-heavy CPU flow, at 19 W, lost 12 % of its clock in
  two and a half minutes (3.35 to 2.94 GHz; 28.2 to 26.1 MLUPS). Hot, after hours under the other sessions' load, the
  same cores ran at 1.2 to 2.9 GHz on 5 to 9 W and every long test lost 10 to 15 % between its first and last minute
  (the double Mach reflection 7.3 to 6.2 million cell updates per second, the CPU flow 16.0 to 14.0 MLUPS, the GPU flow
  223 to 200 MLUPS within 20 s). The fanless Air holds its top clock for minutes when it starts cool, and about 2 GHz
  when it has been kept warm.
- **The GPU path.** The lab's flow solver ran 8.8 times faster on the M2's GPU (239 MLUPS, Metal, single precision,
  the GPU at its top 1390 to 1398 MHz, 5.0 W) than on its own CPU (27.0 MLUPS, double precision, the 4 performance
  cores), and for about a twentieth of the energy per cell update: about 22 nJ on the GPU (5.1 W for 17.3 s) against
  500 nJ for the CPU process (its own 2026 J per run by `proc_pid_rusage`). Its single precision agrees with the CPU
  engine's drag to 5e-6 (docs/lab/flow.md, check L4).
- **Memory.** 8 GB for CPU, GPU and every session: memory_pressure reported 31 to 63 % free and swap never fell
  below 4 GB. Busy, the median STREAM pass fell to 10 to 16 GB/s while the best was still 45.

### The M2's floating-point operations per instruction

For a conservative estimate of the M2's GFLOP/s from its instruction rate (the monitor reads instructions per
process on the Mac, `proc_pid_rusage`, and floating-point operations on the nodes): for each test with fixed work, the
same source and input, done by one process that never spins while it waits, the operations a node's processor counted
(FP_ARITH_INST_RETIRED, read by the compute monitor's recorder over the run's minutes, on a node where nothing else ran)
over the instructions the M2 retired for the same test (the median of its foreground runs, hot and cool alike; they
agreed within 0.4 %):

<!-- flop-table -->
| Test | Operations counted on the nodes (GFLOP) | Instructions retired by the M2 (billions) | FLOP per instruction |
|---|---|---:|---:|
| lab | desktop 735.5 (3 runs), surface 735.4 (3 runs), agreeing within 0.0 % | 2058.1 (6 runs, spread 0.37 %) | 0.357 |
| lbm-cpu | desktop 2198.7 (3 runs), surface 2212.1 (3 runs), agreeing within 0.6 % | 6302.8 (6 runs, spread 0.38 %) | 0.350 |
| fe | desktop 372.6 (3 runs), surface 394.1 (3 runs), agreeing within 5.5 % | 1349.5 (6 runs, spread 0.25 %) | 0.284 |
<!-- /flop-table -->

The smallest, 0.2841, is `machines.mac.flop_per_instruction_min` in bench.json, with the per-test ratios beside it.
The x86 builds need more instructions for the same operations (FLOP per instruction on the surface: 0.25 lab,
0.29 flow, 0.34 study) partly because the engine is built for generic x86-64 there (below). Instruction counts on the
Mac include the kernel's work for the process: a run at background priority under memory pressure took 8 % (flow)
to 150 % (STREAM) more, so the ratio uses foreground runs, and a busy machine's instruction rate overstates its
floating-point work a little: the conservative side.

### What is fastest at what, and why

Measured so far against the surface (the desktop's run is still waiting, see below):

- **Floating point: the M2 and the i7-11370H are level, and the reasons differ.** The M2 has 8 cores of two kinds: four
  performance cores with four 128-bit FMA pipes each (16 double-precision operations per cycle, measured 15.6) at up to
  3.504 GHz, four efficiency cores with two (8 per cycle, measured 7.6) at up to 2.424 GHz: 302 GFLOP/s at those clocks,
  272 measured cool. The i7-11370H (Intel ARK: 4 cores, 8 threads, up to 4.8 GHz, AVX-512; Willow Cove cores with two
  256-bit FMA ports, 16 operations per cycle) did 259 on all threads, which means about 4.05 GHz on all four cores.
  Held for four minutes: M2 259 (cool), surface 250 (2 % below its first minute), both well inside their cooling.
- **Memory bandwidth: the M2.** 71 GB/s from one thread and 59 from all, against the surface's 49 (all threads). Apple
  gives the M2 100 GB/s of LPDDR5 (Apple Newsroom, 6 June 2022); the Surface Laptop Studio has LPDDR4x (Microsoft's
  specifications), which the i7-11370H runs at up to 4267 MT/s (Intel ARK): 68 GB/s on a 128-bit bus, by arithmetic.
- **The engine's own work: the M2 when it is cool.** Build 9.1 s against 14.8; the double Mach reflection 69.8 s
  against 109; the CPU flow solver 27.0 against 25.5 MLUPS; the bracket study 54.8 against 69.4 s. Four performance
  cores at 3.5 GHz, a wide core and the engine compiled for it (`-mcpu=native`) against eight threads on four
  cores built for generic x86-64 (SSE2, see below). Hot, the M2 falls behind: 116 s, 14.8 MLUPS, 82 s.
- **The GPU: only the Mac's is used.** The engine's GPU paths are Metal (macOS); 239 MLUPS on the M2's 8-core GPU, 9.4
  times the surface's CPU and 8.8 times the M2's own. The surface's NVIDIA RTX 3050 Ti is not used by the engine.
- **The desktop** (i7-7740X: 4 cores, 8 threads, 4.3 to 4.5 GHz by Intel ARK, two 256-bit FMA ports per core, two
  DDR4-2666 channels, capped at 80 %): its run waits until no other lane's job runs. The owner's power test measured
  212 GFLOP/s on all threads at the cap (docs/compute-nodes.md; a measurement of that test, not of this suite).

### Which runs belong where

- **The Mac: short checks, the app, and 3D flow on its GPU.** Cool it is the fastest machine here for the engine's
  work, but it is shared: a job started while sessions run on it gets a quarter to a half of that (busy set), and a
  warm Air holds about 2 GHz instead of 3.5. With 8 GB for everything and 4 GB already in swap, anything whose working
  set passes 1 or 2 GB belongs on a node. Its GPU is the only one the engine uses: 3D lattice Boltzmann flow ran 9
  times faster there than on the Mac's or the surface's CPU, in single precision (the water scenarios have a Metal path too, not
  measured here).
- **The surface: long CPU runs of medium size.** It held 250 GFLOP/s for four minutes (2 % below its first minute),
  and its clock fell at most 7 % within a run (3.2 to 3.8 GHz by the monitor's counters), with 24 GB in its Linux:
  lid closed on mains, it keeps its pace where the warm Air loses half of it.
- **The desktop (retired 2026-10-28; this advice is history): the largest runs.** 50 GB in its Linux, twice the surface's and six times the Mac's: the big meshes,
  3D AMR and the long validations; its speed per run follows when its own run is done.
- **Everything long or unattended: a node**, as AGENTS.md rule 8 says; the measurements here add that the Mac cannot be
  relied on for a sustained rate while other sessions keep it warm.
- **What would make the Mac faster for this work** (recommendations, nothing changed): keep the long and parallel jobs
  of other sessions on the nodes, so that it stays cool (2 GHz hot against 3.5 cool is a factor of 1.7 on every core)
  and out of swap; run 3D flow on its GPU (`"engine": "gpu"`, the default); start a heavy run on a cool Mac rather
  than after a long one; and leave its efficiency cores to the system (the engine already uses only the performance
  cores, and the measured split is 16 against 8 operations per cycle at 3.5 against 2.4 GHz).

### Found on the way

- **The engine is built for generic x86-64 on the nodes.** The Makefile asks clang for `-mcpu=native`; clang on x86
  refuses it, the probe fails, and the engine compiles for `x86-64` with SSE2 only (`-target-cpu x86-64`), without
  the nodes' AVX2 or the surface's AVX-512. On the Mac `-mcpu=native` works. `-march=native` on x86 would let the
  compiler use 256-bit (512-bit) vectors; with `-ffp-contract=off` and no fast-math the results should not change,
  which `make test-fast` on a node would have to confirm. A recommendation, not changed here: it touches every build.
- **On the surface the showcase runner's work at idle priority** (`labrun`, `labfilm`, SCHED_IDLE) yields to every
  test by design and was starved during the all-thread ones (0.00 to 0.32 of a thread), but it kept the one-thread
  tests waiting: they start only on a node with nothing else running (criterion 5). One CPU flow run there was
  stopped by the watcher (a thread outside the idle class waited 3 s) and repeated.
- **Deviation, recorded openly.** At 07:01, after the criteria were written and runs made, the Mac's gated run was let
  start a short test too when the owner had been away for 40 minutes, over other sessions' work, as the long tests
  already did. The Mac's cool STREAM results came that way (other work up to 1.9 threads over their half second);
  they are labelled and do not meet criterion 3.

### How to run it again

```bash
python3 tools/bench/bench.py run --machine mac --opportunistic --count-missing --background-build --scratch DIR  # detached
python3 tools/remote.py run NODE --name bench -- 'python3 tools/bench/bench.py run --machine NODE --out build/bench/result-NODE.json'
#   (this session used the lanes of improve/node-lanes: remote.py --checkout THIS_CHECKOUT --lane bench run ...)
python3 tools/bench/bench.py follow --out FOLLOW.jsonl &         # on the Mac, while the nodes run
python3 tools/bench/bench.py merge --out ~/.openphysicsai/monitor/bench.json --monitor FOLLOW.jsonl RESULT.json...
```
