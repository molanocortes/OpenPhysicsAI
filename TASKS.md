# Open tasks, written for agents and people

Each task is a self-contained prompt with an acceptance test. Take one, work on a branch in a worktree, and open a
pull request that shows the acceptance test passing. Rules: [CONTRIBUTING.md](CONTRIBUTING.md). Map of the code:
[AGENTS.md](AGENTS.md). Tasks marked *reserved* are being done by the core sessions; the others are free.

| Task | Size | State |
|---|---|---|
| T1 Linux headless build | medium | done 2026-09-19 (architect): the engine, servers and all 21 suites pass on Ubuntu in CI (.github/workflows/linux.yml) |
| T2 Plasticity in the solid solver | large | reserved (solver session) |
| T3 Support structures for the LPBF build | large | reserved (solver session) |
| T4 Simple, Advanced and Agent modes in the app | large | reserved (app session) |
| T5 Measurement uncertainty carried into the score | medium | done 2026-09-19 (architect): scatter.json next to the measurements, within-scatter verdicts, tied ranks |
| T6 A second measured data set | any | free, needs a printer |
| T7 Streamable HTTP transport for the MCP server | medium | free |
| T8 Pieces below N elements dropped from a voxel mesh, counted and shown | small | free |
| T9 Strip absolute home paths from tracked files | small | done 2026-09-27: stage F of `tools/check.sh` reports none and has no exemptions |
| T11 Import the first NIST AM-Bench challenge | medium | free |
| T12 Adaptive voxel mesh (fine at the surface, coarse inside) | large | reserved (solver session) |
| T13 The physical measurement kit run on a second machine | any | free, needs a printer |
| T14 Materials library, batch 1: AM metals with sources | medium | reserved (app session, wave 9) |
| T15 Materials library, batches 2 to 5 (polymers, engineering metals, fluids, elements) | medium each | free after T14 |
| T16 Support structures as first-class physics with agent-controlled parameters | large | done 2026-09-19 (typed supports, `lpbf_supports_generate`); the homogenised tooth model is T23 |
| T17 Conforming tetrahedral mesh and TET4/TET10 elements (roadmap phase A) | large | done 2026-09-19, verified (`tools/tettest.c`, 91 checks) |
| T18 Large deformation and explicit dynamics with contact (phase B) | large | steps 1 to 3 done 2026-09-20 (`tools/dyntest.c`); open: the crush tube, the energy account once material yields, Hertz on a graded mesh |
| T19 Compressible flow with shocks (phase C) | large | free after T18 |
| T20 Assemblies and frictional contact in the FEM (phase D) | large | free after T19 |
| T21 Topology optimisation on the voxel grid (phase E) | medium | done 2026-09-20, verified (`tools/topotest.c`) |
| T22 Presentation: transparency, ambient occlusion, edges, exploded assemblies, mechanism demo (phase F) | medium | done 2026-09-20 except the mechanism demo in the app |
| T24 The print build on the conforming tetrahedral mesh: voxels cut thin walls into loose pieces (a drone frame: 35 at 2 mm), so its distortion cannot be compared | large | free |
| T25 Why the cantilever's build converges slowly and differently in X and Y: mesh and layer refined separately, a fourth level, then a remedy | medium | free |
| T23 Homogenised supports that hold for a comb a few pitches tall | medium | free |
| T26 The campaign recorder classifies a file by its real path, so campaigntest C9 passes where TMPDIR is a symbolic link (macOS) | small | done 2026-11-05 by the wave's integration (improve/wave-int): the three roots and each file by their real paths, checked by campaigntest C12 on a link the test makes, so on Linux too |
| T27 ctltest's framing checks fail at background priority on macOS (pipelined responses, notifications, duplicate ids) | small | done 2026-11-05 by the test-gates package: the test's own sleeps, coalesced by macOS, outlasted the server's 400 ms limit; src/net unchanged ([docs/release/GATES.md](docs/release/GATES.md) (k)) |
| T28 Tracked files carry absolute home paths again: stage F of `make check` fails on 14 files added since T9 | small | done 2026-11-07 by the gates-2 package: stage F passes with no exemption ([docs/release/GATES.md](docs/release/GATES.md) criterion (n)) |

## T1 Linux headless build

Prompt: The engine (`make headless`) is written to build without the macOS frameworks but has never been built on
Linux. On Ubuntu 22.04 or 24.04 with gcc or clang, make `make headless` and `make test` pass. Fix only what the
platform needs (a `src/platform_linux.c` for what `platform_macos.c` provides to the headless targets, byte-order
and `sysctl` calls, threads, timers). No new dependencies. Do not touch the GUI targets. Acceptance: `make headless`
and `make test` exit 0 on Linux; paste the final lines of every suite; the macOS build is unchanged (`make && make
test` still pass there). Add a `.github/workflows/linux.yml` that runs `make headless && make test` on ubuntu-latest.

## T5 Measurement uncertainty carried into the score

Prompt: A measurement set may carry no stated scatter. Add to
`validation/RESULT_FORMAT.md` an optional `uncertainty` block per result (a stated interval and its source) and to
the measurement CSV format an optional column for it; make `tools/leaderboard.py` report an
error as "within scatter" when both the prediction interval and the measurement interval are given and overlap,
and never rank two entries whose scores differ by less than the measurement scatter. Acceptance: a synthetic
result set with declared scatter produces the expected verdicts in a new test in `tools/`; existing outputs unchanged
when no uncertainty is declared.

## T6 A second measured data set

Prompt: Print the standard calibration cantilever (`samples/cantilever.stl`, from the open-access paper cited in
`samples/samples.json`) on any LPBF machine, in X and Y, cut it as the source describes, and measure the tip
deflection with a stated instrument. Submit it through `validation/contrib/`. Acceptance: a pull request with the
measurement file, the process record (machine, material, powder, layer thickness, laser power, scan speed, hatch,
scan strategy, cut height and tool), the instrument and its resolution, and photographs. This is the most valuable
contribution the project can receive.

## T7 Streamable HTTP transport for the MCP server

Prompt: `openphysics-mcp` speaks MCP over stdio. Add the Streamable HTTP transport (MCP 2025 specification) on a loopback
address with token authentication, reusing `src/net/` (the control socket already has loopback TCP with a token).
No new dependencies: HTTP/1.1 parsing by hand, no TLS (loopback only, say so). Acceptance: `tools/mcptest.py`
extended to run its protocol suite over HTTP as well as stdio, all passing; refusals for a missing or wrong token
and for non-loopback binds tested.

## T8 Pieces below N elements dropped

Prompt: A voxel mesh of a thin-walled part can fall into several face-connected pieces. Add to `mesh_generate` an
optional `drop_pieces_below` (element count, with provenance) that removes pieces smaller than that, reports every
removed piece (elements, volume, bounding box) in the mesh report and the app's verdict line, and refuses if the
largest piece would be removed. Acceptance: opstest cases for a two-piece synthetic body; a thin-walled part that the
voxel mesh splits into several pieces reports every piece and, with the option, keeps the main body; nothing is silent.

## T9 Strip absolute home paths

Prompt: `bash tools/check.sh F` lists tracked files that contain an absolute home-folder path. Make them relative or
symbolic, keep every document readable, and bring the baseline in `tools/check.sh` to zero. Done 2026-09-27. Acceptance: stage F
reports 0 files; linkcheck passes.

## T11 Import the first NIST AM-Bench challenge

Prompt: Follow `challenges/nist-am-bench/CHALLENGE.md` exactly: read NIST's terms of use for the AM-Bench data and record
them with the access date; import only what may be redistributed, otherwise fetch instructions and hashes; write
`challenge.json` for one measured quantity our solver predicts today (distortion after the cut of the bridge part), with
geometry, process record, measurements with their stated uncertainty, the calibration split and the scoring rule,
pre-registered before any run; generate the geometry from the published dimensions into a parameter file with a source
per dimension; run the reference entry and let `make leaderboard` score it. Nothing from memory. Acceptance: `make
leaderboard` lists the new challenge with at least one entry; every number in the challenge files has a URL and access date.

## T13 The kit on a second machine

Prompt: Run `kit/README.md` on any LPBF machine, and submit the campaign
through `validation/contrib/`. Acceptance: a pull request with the campaign file complete, photographs, and the
instrument stated; the maintainers calibrate the reference solver on it and add the profile with your name.

## T14 and T15 Materials library batches

Prompt: Follow `materials/README.md`. For every material of the batch, add a record to `src/ctl/materials.json` in the
form of the published records (for example `alsi7mg_lpbf`): every property object with `value`, `provenance` and a `source` that a reader can
open (URL with access date, or a document in this repository with page or table). Prefer open sources in the order
the README lists; facts cited, tables never copied wholesale; nothing from memory. Where a source gives a range, record
the range in `note` and the value you chose and why. Temperature tables where the source gives them. Replace the
demonstration record of the same material and rename anything a test depends on to `*_demo`. Acceptance:
`python3 tools/matcheck.py` exit 0 with the new count; `make test` unchanged or its baselines updated with a stated
reason; a table in the pull request: material, properties, sources, licence of each source.

## T16 Support structures as first-class physics

Prompt: reserved for the solver session; see its wave-5 brief and `VISION.md`. In short: support types (block, wall,
cone, tree, lattice) with geometry-derived homogenised stiffness and conductivity, verified against explicit fine
models of a unit cell; overhang angle, spacing, wall thickness, interface teeth and removal as typed inputs with
provenance; supports in both the thermal and the mechanical build; every parameter reachable through MCP.

## T17 to T22 The solver roadmap

Prompt: see `docs/design/ROADMAP-SOLVERS.md` for each phase's scope and first verification cases. Each phase starts
with a contract in `docs/contracts/` (criteria before code), keeps every existing suite green, adds its own suite,
reaches the app through the existing operation and result-file machinery, and ends with a README status row.

## T23 Homogenised supports that hold for a comb a few pitches tall

Wave 5 (S10, `docs/contracts/supports.md`) measured the homogenised support model against the cantilever's own comb
teeth meshed explicitly. It is off by **+74 to +108 per cent**
when the homogenised cell is given the comb's own wall pattern, and by **-79 to -82 per cent** with block supports.
The unit cell says why, and the finding is worth more than the failure:

* A lattice of parallel walls has **no shear stiffness across the gaps**. Homogenisation replaces the teeth with a
  continuum that carries shear the real teeth cannot, or (with the block cell) with one far too soft in the
  direction that matters.
* A real tooth is **clamped at both ends** and is only about three pitches tall. Its stiffness comes from its ends,
  which is a boundary effect, and homogenisation is the operation that removes boundary effects. The model assumes a
  separation of scales that a support a few pitches tall does not have.

**Acceptance:** the cantilever's comb, represented as homogenised supports, predicts the build's deflection within
**10 per cent** of the same build with the teeth meshed explicitly, on the same mesh and the same protocol
(`docs/contracts/supports.md`). Until then the cantilever pipeline keeps explicit teeth, and no result may be quoted from
a homogenised support of that size. Candidate routes, none verified: a cell that carries the end clamping as a
boundary layer, a beam-lattice support element instead of a continuum, or a rule that refuses homogenisation below a
stated number of pitches (the honest short answer, and the one to implement first).

## T26 The campaign recorder classifies a file by its real path

Found on 2026-11-04 by `make test-quick` on the development laptop ([docs/release/GATES.md](docs/release/GATES.md),
criterion (h)). `python3 tools/campaigntest.py` fails one check, with or without build/propulsion:
`C9: event 1 file /private/var/folders/.../ws/nozzle/project.json (root None) is recorded in the form its place
implies`. `recorded_path` in `src/bin/mcp_campaign.c` decides whether a file lies under the campaign folder, the lab's
results folder or the engine's workspace by comparing the path strings (`under_root`). The test gives the workspace as
`tempfile.mkdtemp()` returns it, under macOS's default TMPDIR `/var/folders/...`, and the result names the project's
file under the resolved `/private/var/folders/...`, so a file inside the workspace is recorded as absolute with no
root. The test classifies by `os.path.realpath`. On Linux, where the temporary folder is not a symbolic link, C9
passes.

Prompt: make the recorder compare real paths (resolve the three roots once with `realpath` when they are set, and each
file's path before `under_root`), keeping the recorded path relative to the root as given, so that a moved campaign
still finds its files (C9's move checks). Acceptance: `python3 tools/campaigntest.py` passes every check on macOS with
the default TMPDIR and on Linux, and `make test-quick` passes its campaigntest step on the Mac. This file belongs to the
mcp-profile-and-background-runs package of the 2026-11-04 wave, which should take it or land before it is taken.

Done 2026-11-05, in two steps. The mcp-profile-and-background-runs package (its commit 55048c4) made the recorder try
the real paths of the results folder and the workspace when the file matched neither as named, which made C9 pass on
the Mac: after the seven packages of the wave were merged (improve/wave-int), `make test-quick` passed all 33 steps with
the default TMPDIR, campaigntest 401 of 401. That still left the campaign folder compared by its name only and the file
by the name the result gives, so criterion C12 was written into tools/campaigntest.py and committed before the rest of
the fix: the test makes its own symbolic link (so it runs on Linux as well) and gives the server its roots through it,
or the files through it. On the merged recorder C12 failed twice (415 passed, 2 failed): an STL in the campaign folder,
named by its real path, was recorded absolute. `recorded_path` now resolves the three roots with `realpath` when each is
set (or when first needed, if it did not exist yet) and the file's path, takes a root when the file lies under it as
named or by the real paths, chooses the deeper of the results folder and the workspace by their real paths, and keeps
the recorded path relative to the root as campaign.json names it. campaigntest then passed 418 of 418 on the Mac with
the default TMPDIR. Not yet run on Linux (the node is offline), where C12 is the check that matters.
Of C12's three parts, only (a) and (c) failed on the merged recorder before the fix (build/campaigntest-c12-prefix.log
of the integration worktree); (b), the two files named through the link, passed there as well, because geometry_import
resolves the path it is given (`path_real` in src/ctl/ops_geometry.c) and its result names the file by its real path,
so the recorder never sees the link form. (b) stays as a safeguard for a result that names a file through a link; it
is not a regression check of this defect (noted 2026-11-05 after review; the criterion is unchanged).

## T27 ctltest's framing checks fail at background priority

Found on 2026-11-04 by a second `make test-quick` on the development laptop ([docs/release/GATES.md](docs/release/GATES.md),
criterion (h)). `./build/ctltest` reports 44 passed, 6 failed in its "framing" group (tools/ctltest.c:216, 221 and 226:
the three pipelined responses in order, notifications get no response, duplicate ids each get a response) when it runs
under `taskpolicy -b` (macOS background QoS, the wave's limiter runs every test that way): 7 of 8 runs failed, each in
about 4 s, so the 2 s receive timeouts are not what runs out. Under `nice -n 19` alone it passed 2 of 2, and in the
first test-quick of the day, also at background priority, it passed. Nothing in this package touched src/net or
tools/ctltest.c.

Prompt: find whether the client (`ctl_read_message`, src/net) or the server loses or reorders a message when several
arrive in one read, or when the server's writes are delayed, and fix that at its source; do not widen a timeout or
retry to hide it. Acceptance: `taskpolicy -b nice -n 19 ./build/ctltest` passes 20 runs out of 20 on the Mac while
other work loads it, and at normal priority as before.

Done 2026-11-05 ([docs/release/GATES.md](docs/release/GATES.md), criterion (k)). Neither the client nor the server
loses or reorders a message. The test gives an incomplete message 400 ms and sends its split request in three writes
with `usleep(30000)` between them. Under macOS background QoS those two sleeps took 363 to 435 ms on average (up to
465 ms), because timers are coalesced. The server then answers TIMEOUT and closes the connection, as specified, and
the five checks after the split one fail on the closed connection. A scratch copy with the writes spread over 465 ms on
purpose gave the same 44 passed, 6 failed, three runs out of three. The pauses are now waits on the monotonic clock,
and the split check prints how long its writes took when it fails. Afterwards: 40 runs out of 40 passed at background
priority, and 5 out of 5 under `nice -n 19` alone. The old binary also passed 25 runs out of 25 on that day, so the
race (the server's own 200 ms poll timeout has to land after 400 ms and before the third write) did not occur then.

## T28 Tracked files carry absolute home paths again

Found on 2026-11-05 by stage F of `make check` (`bash tools/check.sh f`) on app/integrated as of 7b7b111. T9 brought
the count to zero on 2026-09-27. Since then 14 tracked files have been added or changed with an absolute home path in
them (last changed 2026-10-08 to 2026-10-29): seven pages and five records of the held-back nozzle studies (not in
the public tree), tools/nodes/com.openphysics.nodewatch.plist, tools/release/private/never-public.txt and
tools/showcase/com.openphysics.showcase-mac.plist. Two are LaunchAgent property lists, which macOS reads with absolute paths.

Prompt: make each path relative to the repository or symbolic (`~`, `$HOME`, `REPO`), keeping every document readable
and every record's meaning. For the LaunchAgent lists, generate the installed copy from a template at install time
rather than keeping a machine's path in the tracked file. Do not add exemptions to stage F. Acceptance: `bash
tools/check.sh f` reports PASS with no exemption, and the held-back studies' records still load in the tools that
read them.

Done on 2026-11-07 (branch improve/gates-2, GATES.md criterion (n)). The nine JSON records write the home folder as
`~` and differ from before in those strings only; the outline evidence's provenance.json carries the new hashes and the
old ones, which reversing the substitution gives back. The two LaunchAgent lists are templates (`@HOME@`, `@REPO@`)
that `install_runner.py mac-install` and `nodewatch.py --agent` fill in; filled with the old machine's values they give
back the old files byte for byte. never-public.txt writes its home pattern as `/User[s]/...`, which matches where the
plain path did. The held-back study's tools that wrote the paths (family.py, family_faults.py, defer_check.py) now
write `~`. `bash tools/check.sh f`: PASS, `(none)`.
