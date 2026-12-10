# The local gates: make check, test-quick and the tiers

What each local gate checks, how it reads its lists from the build, and the record of the work of 2026-11-04 that made
them cover the code that exists today (the `test-gates` package of the improvement wave). Up:
[AGENTS.md](../../AGENTS.md) (Build, test, run; rule 8), [docs/map/GEMS.md](../map/GEMS.md).

The continuous-integration workflows in `.github/workflows` are not changed here: a change there takes effect only
once pushed, which is the owner's decision.

## The gates

| Gate | Command | What it covers |
|---|---|---|
| quality gate | `make check` (`tools/check.sh`) | A warnings, B address and undefined-behaviour sanitizers, C `make test`, D links and flag boards, E operation and tool coverage by tests, F home paths, G commit attribution, H materials sources |
| session tier | `make test-quick` (`tools/quick.sh`) | the suites that take seconds, after every step (AGENTS.md rule 8) |
| tiers | `make test-fast`, `make test`, `make test-printing`, `make test-propulsion`, `make test-lab-validation` and the other `test-*` targets | see the Makefile, `src/mech/mech.mk` and `src/lab/lab.mk` |
| tier registry | `python3 tools/states_check.py` (S8) | every test that `docs/map/states.json` cites as verification runs in a named tier, or says why not (node, manual, detached) |

## Acceptance criteria of 2026-11-04, written before the first run

These are the package's criteria, made precise where the package left a choice. They were committed before any of the
code they judge. A criterion is never amended silently: an amendment is added below its criterion with its date and
reason.

**(a) Lists from the build.** `tools/check.sh` reads every list of files, suites and binaries from the build itself
through a new Makefile target `make -s print-VAR` (CORE_SRC, SRC, MFEM_ONLY_C, TESTS, MECH_TESTS, LAB_TESTS,
LAB3D_TESTS, QUICK_BINS and the compile and link flags), or from make's own database for a target's prerequisites. No
list is grepped out of the Makefile's text. Stage B's suite list contains no make token (`TESTS`, `+=`, `:=`).
Checked by reading stage B's log (its suites line) and `grep -n "grep '^TESTS'" tools/check.sh` (no hit).

**(b) The sanitizer stage links what the suites link.** Stage B compiles the headless core as the Makefile has it
today (CORE_SRC, so src/core, ctl, net, fem, render, mech, the lab and geom/tetmesh, repair and stlmorph, plus the
generated sources ops_schema, materials_data, mech_ops_schema and lpbf_strains_data, common.c, threads.c and the IEEE
build of lbm.c) under `-fsanitize=address,undefined`. It leaves out the C++ and MFEM-only files and links the
Objective-C Metal objects unsanitized, and says in its log which files it left out and why. Each suite is linked with
the objects its own Makefile rule names (read from make's database). The command

    CHECK_SUITES='coretest surftest meshtest femtest thermtest opstest ctltest tettest mechtest lpbfresultstest printstrengthtest' JOBS=2 taskpolicy -b nice -n 19 bash tools/check.sh b

reports 0 LINK FAILED and `built and ran N suites`, with N = 10 + the number of modes mechtest's `main()` dispatches
on. Those modes are read from tools/mechtest.c (`!strcmp(argv[1], "--...")`), five today (`--orthotropic`,
`--lpbf-process`, `--support-failure`, `--compensate`, `--printing`), so N = 15 (four and N = 14 until 2026-11-07, when
the supports' wall-stress index of supports.md section 6 added `--support-failure`; the rule is unchanged).

**(c) The sanitizer is live.** `bash tools/check.sh b --selftest` builds `tools/asan_selftest.c` (a one-element heap
overflow and a signed integer overflow) under stage B's flags. It reports exactly 2 findings, one
`AddressSanitizer: heap-buffer-overflow` and one UBSan `signed integer overflow`, and check.sh exits 1 with stage B
FAIL. A normal stage B run starts with the same program and fails if the program does not give exactly those two
findings. In a normal run, those planted findings are not counted as findings of the code.

**(d) Stage A sees every C file the build compiles, and stage E sees every tool.**
- Stage A's count of compiled C files equals the size of the union of the Makefile's C sources (SRC, CORE_SRC,
  MFEM_ONLY_C and the `.c` prerequisites of the AM_BINS programs) and tools/*.c. Each file is compiled with the flags
  the Makefile gives it (the `-include build/gen/lab_backends.h` of kn_scenario.c and mg_scenario.c; spdirect.c and
  kn_lu.c without the two suppressions). The named exclusions are the C files under src/ that the Makefile does not
  build (src/web/*.c, which tools/web_build.py builds with emcc), the Objective-C `.m` files and the C files in
  tools/<folder>/ (built by their own scripts). They are listed with their count. A C file under src/ that is
  neither compiled nor a named exclusion makes the stage fail.
- Warnings in src/lab/<domain>/ that stage A has never seen before are listed in its log, not suppressed. Under the
  project's own flags they fail the stage like any other.
- The C++ files are compiled with the flags the Makefile gives them (MFEM_CXXFLAGS, CAD_CXXFLAGS) where their headers
  exist. Their warnings are listed. A group whose headers are missing is reported UNAVAILABLE with the path it looked
  for, and that does not fail the stage.
- Stage E reads the operations of src/ctl/ops_schema.json and src/mech/mech_ops_schema.json and the local tools of
  src/bin (the LEAN_TOOLS and LOCAL_TOOLS tables of openphysics_mcp.c, CAMPAIGN_TOOLS of mcp_campaign.c and
  LABVIEW_TOOLS of mcp_labview.c). The names nothing exercises at its first run are written into a KNOWN_UNEXERCISED
  baseline in tools/check.sh and recorded below. Stage E exits 2 (WARN) when only baseline names are unexercised and
  1 when any other name is. A baseline name that a test now exercises, or that no longer exists, is listed for
  removal, so the baseline can only shrink.

**(e) The full sanitizer set.** `CHECK_SUITES=all` (every C suite of TESTS, MECH_TESTS and LAB_TESTS that is not C++,
plus lpbfresultstest, printstrengthtest and breaktest, each run with the arguments the test-fast recipe gives it, and
mechtest once per mode and once without a flag) is launched detached at background priority with a log. Every real
finding is recorded below with its stack. It is fixed at its source if the file belongs to no other package of this
wave; otherwise it is opened as a task in TASKS.md. There is no suppression file, and no sanitizer option hides a
finding.

*How (e) is carried out, added 2026-11-05 before the resumed run; the criterion above is unchanged.* The first launch
(2026-11-04 22:41, `build/asan_all.log`) stopped when the session that started it ended, after 18 of the 67 suites (first written as 66, a miscount, corrected the same day from the two logs' lists),
while cmaptest ran. A new variable `CHECK_FROM=SUITE` starts an `all` run at that suite of the same list, with the same
flags, arguments, time limit and objects, and says in its log where it started and which suites it leaves to an
earlier log. The full set is the first log's 18 finished suites plus the resumed log from cmaptest on. A suite stopped
at the 600 s limit (SUITE_TIMEOUT's default) counts as having no finding up to the limit, not as having run, and is
listed with that time. The three suites of the printing path that stopped at the limit in (b) (tettest,
`mechtest --printing`, printstrengthtest) run again as a named list with `SUITE_TIMEOUT=5400` into `CHECK_RUN_DIR=build/asan-long`.
Every run is detached, at background priority, through the wave's limiter, with its log in build/.

**(f) S8, every verified test in a tier.** `tools/states_check.py` gets a check S8. Every entry of a family's
`verified.tests` must be run by the recipe of a named tier (a make target named `test` or `test-*`, following its
prerequisites and its `$(MAKE) target` sub-calls, and the suite table of tools/quick.sh for test-quick). Otherwise the
family's `verified.run` must name it with `detached: make TARGET` (a target whose recipe runs it), `node: COMMAND`
or `manual: REASON`. The parser tells a build rule (`build/x: tools/x.c`) from a run line (`./build/x`). S8 is run on
today's registry before any wiring, and its gap list is recorded below first. After the wiring and the annotations
it reports 0. `--selftest` catches a planted S8 break: a cited test that no tier runs, and a test that has only a
build rule.

**(g) The printing path, no silent skips.** campaigntest.py run without build/propulsion exits non-zero and names
build/propulsion (it did so for build/labprobe already). `mechtest --printing` also runs test_print_results,
test_adaptive_mesh and test_support_cells, in the order of the full run. Its passed count rises by exactly the number
of checks those three groups pass when they run on their own (counted by a scratch program that includes
tools/mechtest.c and calls only them), and it still reports 0 failed.

**(h) The quick tier, admitted by time.** QUICK_BINS gains build/labprobe and build/propulsion (campaigntest needs
both), and each candidate row is built. Each candidate row (`mechtest --lpbf-process`, `mechtest --compensate`,
`tettest`, `printstrengthtest`, `breaktest`, `nozzleflowtest.py quick`) is timed alone on this Mac at background
priority (`taskpolicy -b nice -n 19`, through the wave's limiter), with the load average written beside the time.
A row is admitted only at 30 s or less. Rows not admitted are listed in tools/quick.sh's header with their measured
time. The whole of `make test-quick` with QUICK_JOBS=2 totals at most 150 s for its steps (its own last line), and
every step passes.

**(i) The slow tiers.** `make -n test-fast` shows the ten propulsion tests (test-fast calls `$(MAKE)
test-propulsion`). Each propulsion test is run alone on this Mac and passes, and its time is recorded. Whether the
propulsion tests and the sources they need are in the public tree is checked against `.release-exclude` and recorded.
nozzleflowtest.py's full run gets a detached target of its own, which no session tier (test-quick, test-fast,
test) calls. AGENTS.md rule 8 and the quick line of docs/map/GEMS.md give the new step count and the measured times.

**(j) A speed check is not a sanitizer check (added 2026-11-05, before the change it judges).** labxrtest's check that
a 3D frame of a result on this computer converts to GLB in under 2.0 s (tools/labxrtest.c, `check_real`) makes stage
B's default set FAIL on the laptop with no sanitizer finding (below, 2.65 s), because the sanitizers slow the code.
In the normal build the check stays exactly as it is. In a build under AddressSanitizer (clang's
`__has_feature(address_sanitizer)`, gcc's `__SANITIZE_ADDRESS__`) labxrtest still converts and checks every frame
and prints the slowest time, does not count a frame slower than 2.0 s as a failure, and says in its last line that the
2.0 s limit was not applied because the build is sanitized. Checked by: the normal labxrtest reports the same passed
count before and after the change and its last line still names the slowest frame; labxrtest under stage B
(`CHECK_SUITES=labxrtest bash tools/check.sh b`) exits 0 with 0 findings and that line; the default set of stage B is
run again and its result recorded as it comes, whatever it is.
*Correction of 2026-11-05, made before the change was built or run:* labxrtest counts only failures and has no passed
count, and its results line is not its last line. "The same passed count" is therefore read as: 0 failures and the
same final PASS line, before and after. "Its last line" is read as its line `labxrtest: N results on this computer`,
which names the slowest frame and, in a sanitized build, says that the limit was not applied.

**(k) ctltest at background priority, TASKS.md T27 (added 2026-11-05, before the change it judges).** The cause was
measured first. ctltest's server gives an incomplete message 400 ms (`message_timeout_ms`, tools/ctltest.c). The first
check of its framing group sends one request in three writes with `usleep(30000)` between them. Under macOS background
QoS (`taskpolicy -b`, as the wave's limiter runs every test) timers are coalesced. A scratch probe timed two
`usleep(30000)` 40 times at load 13.8: 362.9 ms on average, 454.0 ms at worst, 16 of 40 over 400 ms. Under `nice -n 19`
alone the same probe gave 71.1 ms on average and 0 of 40 over. When the three writes span more than 400 ms, the server
answers TIMEOUT and closes the connection, as specified, and every later check of the group then fails on the closed
connection. So neither the client nor the server loses or reorders a message, and src/net is not changed. The change:
the two pauses become waits on the monotonic clock that do not sleep on a timer. When the split check fails, it prints
the measured span of the three writes. Nothing else in the test changes, no timeout is widened and no check is
retried. Acceptance, as T27 states it: `taskpolicy -b nice -n 19 ./build/ctltest`, through the wave's limiter while
other work loads the Mac, passes 20 runs out of 20, and 5 runs out of 5 pass under `nice -n 19` alone (about 4 s each).
Before the change, the old binary is run the same way and its failing checks are recorded.

**(l) Two defects of stage B found in review (added 2026-11-05, before the change it judges).** Neither changes a
criterion above; both make the code do what (a), (b) and (e) already say.
- Stage B kept only the first argument list that `make -n test-fast` gives a suite. test-fast runs euler3dtest twice,
  as `./build/euler3dtest --sod-only` and as `./build/euler3dtest` (the Makefile's test-fast recipe), so
  `CHECK_SUITES=all` ran only the first, although (e) asks for each suite "with the arguments the test-fast recipe
  gives it". After the change a suite runs once per distinct argument list of `make -n test-fast`, in the recipe's
  order, and the count line names the suites that run more than once. Checked by:
  `CHECK_SUITES=euler3dtest bash tools/check.sh b` runs `euler3dtest --sod-only` and `euler3dtest`, says
  `built and ran 2 suites`, and its findings are recorded as they come. The subset of (b) keeps its N = 14, because no
  suite of it has two argument lists in `make -n test-fast` (read from that output, not rerun). The resumed run of (e)
  was launched with the old code, so euler3dtest's full run is this check's run, recorded under (e).
- Stage B called make with no target when the chosen suites link no generated source and no Objective-C object
  (`CHECK_SUITES=queuetest`: queuetest links build/obj/ctl, core and net objects only), and make with no target builds
  its default goal, `all` (the whole app on macOS). Stage A had the same call for the generated headers. After the
  change neither calls make with an empty list, and stage B says in its log that there was nothing for make to build.
  Checked by: `CHECK_SUITES=queuetest bash tools/check.sh b` passes with that line in its log, and `make -q` with no
  target (what the old call asked make about) is shown to name the default goal.

## Every MCP tool exercised: criteria of 2026-11-07, written before the first run

Package mcp-agent-tools of the improvement wave (survey candidate verification-tests-mcp-tool-coverage, with the
skeptic's corrections). On its base, stage E's KNOWN_UNEXERCISED held `mech_component_remove`, `lab_scenarios`,
`lab_scenario_get` and `approve`; `lab_run` was named only in campaigntest's P1_BASELINE, which calls nothing
(`tools/xr/change_test.py` drives `lab_change` and `lab_run_status` with a real labrun, in `make test-xr` only);
`nozzle_design`'s numbers through MCP were compared with nothing; and `engine_ops`, `engine_op` and `engine_call` are
exercised since the compact-schemas package (K5 of tools/mcptest.py), so that half of the survey's L5 is done on the base
and not repeated. The approve plan is corrected as the skeptic said: the server names the request file when it is
called, so the test watches the approvals folder for the new `.req` and then writes the matching `.ans`.

A new `tools/mcplabtest.py` drives `openphysics-mcp --embedded --lab REPO` over stdio against a temporary lab results
folder, workspace, campaigns folder and approvals folder (it also holds R1 to R5 of
[docs/lab/nozzle-flow.md](../lab/nozzle-flow.md) and I5 of [docs/mcp-clients.md](../mcp-clients.md)):

- **L1** `lab_scenarios`: the names under `scenarios` are exactly the stems of `examples/lab/*.json`, each with its
  file's title and domain; `made_here` is empty in the new folder and, after L3, names exactly the run made.
- **L2** `lab_scenario_get` of every example answers a `scenario` deep-equal to the file and `path` the example's; when
  `docs/lab/DOMAIN.md` exists, `documentation` equal to its first 60 000 bytes; an unknown name `NOT_FOUND`.
- **L3** `lab_run {name: "mcplab_heat", scenario: heat_volume's file, wait_seconds: 120}` ends within its wait
  (`running` false, `exit_code` 0) with a record whose `frames` equals that of `build/labrun` on the same file, run by
  the test into another folder; `build/labdiff` of the two results says `largest_relative_difference` 0.
- **L4** `lab_run` under an example's own name (`heat_volume`) and under names that break the pattern (`Heat`, `../x`,
  the empty name) is refused `INVALID_ARGUMENT` and writes nothing into the lab results folder; `lab_run_status
  {name: "mcplab_heat"}` answers L3's record, deep-equal.
- **L5** `mech_component_remove`: in a project with a mechanism of one body on a joint to the world, an actuator and a
  sensor defined, removing the sensor leaves `mech_assembly_inspect` listing the actuator and no longer the sensor, and
  removing it again is refused.
- **L6** `approve` and `setup_confirm` through the approvals folder (`--approvals DIR`): the new `.req` names the tool
  and holds its input; the answer `allow` gives the raw text `{"behavior":"allow","updatedInput": the input}`, `deny` and
  `maybe later` give behavior `deny`; `setup_confirm` with `allow` answers `confirmed` true and with `deny` false; each
  answers within 5 s of its `.ans` being written, and the `.req` and `.ans` are gone afterwards.
- **L7** `nozzle_design {name: "mcplab_con", gas: N2, p0_Pa: 500000, T0_K: 293.15, pa_Pa: 101325, thrust_N: 10,
  expansion: optimal, contour: conical, 15 degrees}` answers a value equal to `build/propulsion design`'s record on the
  same request (ok removed, folder added), and the design.json it keeps equals that record with ok removed.
- **E0** with KNOWN_UNEXERCISED emptied, `bash tools/check.sh e` exits 0: every operation of both schemas and every
  tool of src/bin's tables, `campaign_report` among them, is named in a test.
- **S9** `tools/states_check.py` fails when a tool that a family lists under `mcp` is named as a quoted string in no
  test under tools/ (any depth; `.c`, `.py`, `.sh`); `--selftest` removes the only naming of one such tool from a copy
  of the test texts and expects S9 to catch it.
- **T** mcplabtest.py runs in `make test`, and joins `make test-quick` only if it takes 30 s or less alone at background
  priority (criterion (h)); its time is recorded either way. `make test-quick` passes all its steps.

## Acceptance criteria of 2026-11-07 (the gates-2 package), written before the first run

The second gates package of the improvement wave, on branch improve/gates-2 from app/integrated at af54646. It takes
the survey's candidate `verification-tests-start-check-all-scenarios` with the skeptic's four corrections, TASKS.md
T28, and four follow-ups the first package left: quick.sh's job count under the Mac's make, the line counts of
docs/map/PHYSICS.md, INSTALL.md's test-quick row and the time of test-quick. These criteria were committed before any
of the code they judge. A criterion is never amended silently: an amendment is added below its criterion with its date
and reason.

Checked against af54646 before writing: none of the six is done there. tools/examples_check.py starts only
examples/lab and reads no result; stage F lists the 14 files of T28; quick.sh reads `-jN` from MAKEFLAGS only; 15 of
the 46 lengths PHYSICS.md states differ from the files; INSTALL.md gives 298 to 435 s, the times of the branch before
the merge, when one step still failed.

**(m) Every tracked lab scenario starts, and its first frames are finite.**
- *Discovery.* `python3 tools/examples_check.py --all-tracked --list` prints every file that `git ls-files '*.json'`
  names and that parses as a JSON object with a top-level string `domain` and a `run` or `materials` key. At af54646
  that is 104 files: the 78 of examples/lab and these 26, no more and no fewer: docs/media/research/
  agent-application-trials/source/fuel_rod_final.json and fuel_rod_tet.json, examples/nozzle_v001/scenario.json and
  scenario-3d.json, showcase/flagship/lpbf_layer.json, lpbf_layer_trial.json, village_flood.json, wine_glass.json and
  wolfrom_hd.json, showcase/scenarios/crossflow_fan.json, tools/bench/lab_dmr.json, lbm_sphere_cpu.json and
  lbm_sphere_gpu.json, and the 13 tracked scenarios in the held-back study's folder under validation/ (one of the
  folders .release-exclude lists): flow_15km_L1.json, flow_design_L1.json and flow_sl_L1.json in each of its folders
  flow_pass2/ and flow_pass4_robust/ (six files), sweep_scenario_L1.json and sweep_scenario_L2.json, and in its v2v/
  folder v2v_L1.json, v2v_L1_jumps.json, v2v_L1_outflow.json, v2v_L2.json and v2v_L3.json.
  *Amended 2026-11-07 at the first `--list`, before any scenario was started.* The rule as written (a `run` or
  `materials` key, the survey's) gives 102, not 104: examples/lab/induction_gear.json (domain magnet, an `induction`
  block) and examples/lab/lisle_tooth_root.json (domain mechanism, a `model`) have neither key, and labrun runs both.
  The rule becomes: a JSON object whose top-level `domain` is one of the domains labrun knows, read from
  `lab_domain_list()` in src/lab/lab_domains.c (the list labrun prints when a scenario names another). It gives the
  104 files named above, no more and no fewer; the count and the list are unchanged.
  *Amended 2026-11-08 (the second review of the package), in wording only.* The list above named the held-back
  study's folder by its path, which the export's privacy check (tools/release/private/never-public.txt) refuses in a
  public file such as this one. It now describes the folder and keeps every file name in it; the 104 files, the rule
  and the count are unchanged. The same change is made under (n) and in the record of 2026-11-07 below.
- *Names.* Under `--all-tracked` each result file in the work folder is named after the scenario's path relative to
  the repository, and the table prints that path, so the two flow_sl_L1.json (and the two other pairs of the same
  name) get two results that cannot overwrite each other. The default run over examples/lab prints the names it
  printed before.
- *Outcomes.* Every scenario ends as `stepped`, `running`, `platform`, `allowed` or `FAIL`. `allowed` is given only to
  a scenario named in the new tools/examples_allow.json with a non-empty `reason` and a `message` that is a substring
  of the refusal it gives on this run; any other refusal of that scenario is FAIL. An entry that names no discovered
  scenario fails the run. An entry whose scenario stepped or ran on this run is printed as allowed but not refused
  here, and does not fail (a refusal may belong to one platform). The entries are learned from the first run, each
  with the refusal seen and the reason found by reading the scenario and its solver; the list's size is not guessed in
  advance. The allowlist is for scenarios that cannot start by design (a file outside the repository, a compute node,
  paused work); a refusal that is a defect is fixed where its file belongs to no other package, or opened as a task,
  and only then listed, with the task named in its reason.
  *Amended 2026-11-07, after the first run and before the allowlist was used by any run.* The one entry the first run
  called for (below) names a file under docs/media/research/, which .release-exclude keeps out of the public tree,
  where test-fast also runs `make test-scenarios` every night. There the entry would name no scenario and fail the
  run. So an entry may carry `"held_back": true`: in a tree that has no .release-exclude (the public tree) and lacks
  the entry's file, the entry is skipped with a note; in this tree the mark must agree with .release-exclude, or the
  run fails. Everywhere else the rule above is unchanged, and the self-test checks both sides.
- *Finite frames.* After every run that wrote a frame (stepped or running), each complete frame of its result file is
  read by `build/labprobe RESULT --finite`, a new mode of tools/labprobe.c. It scans every value of every field and
  every coordinate (the nodes of point and cell parts, the origin and spacing of every block) of every frame, prints
  one line per field (or geometry) that holds a NaN or an infinity, with frame, part, name and count, and exits 1 when
  any value is not finite, 0 when all are, 2 when it cannot read the file. A result with a value that is not finite
  is FAIL with that line. examples_check.py exits 2, naming the program, when build/labprobe is missing, as it does
  for build/labrun.
- *Self-test.* `python3 tools/examples_check.py --selftest` writes, in a temporary folder and with campaigntest.py's
  `write_lab` helper (imported, not copied), a two-frame result with one NaN in frame 1, one with +Inf in frame 0, and
  the same result without either. `labprobe --finite` must exit 1 on the first two, naming frame 1 and frame 0, the
  field and the count 1, and exit 0 on the third. The self-test also checks the names of two scenarios of the same
  name in different folders. It is run by test-quick's examples row, before the examples.
- *Tier and time.* `--all-tracked` runs in `make test-scenarios`, which test-fast calls; it is not added to
  test-quick, which is already over its 150 s. The added wall time of `--all-tracked` over the examples/lab run, both
  with `--jobs 2 --budget 3` through the limiter, is measured and recorded with the load average. The finite check
  runs in test-quick on examples/lab, and the examples row's time is recorded before and after it.
- *First run.* The first `--all-tracked` run and the first finite check are recorded below as they come, every FAIL
  with its message.
- *Added 2026-11-07 in the evening (the resumed run of the package), before the code it judges; the criteria above are
  unchanged.* Reading the tables of the day's runs showed that a result holding its header and no complete frame (a
  run stopped at its budget before its first frame) gets `finite: 0 frames ... all finite` from `labprobe --finite`,
  and examples_check.py counted it among the results whose frames were read. So: (1) the summary line counts as read
  only the results with at least one complete frame, and gives the number of frames read; a result with none says
  `stopped before its first frame` in its row and is not counted; (2) `--selftest` writes such a header-only result
  with write_lab and checks that labprobe exits 0 on it with 0 frames and that examples_check.py does not count it as
  read; (3) an allowlist entry is looked up by the scenario's path relative to the repository in both modes, so that
  the default run over examples/lab and `--all-tracked` give one scenario the same outcome (the default run named
  scenarios by their stem, which no entry can match). The record's statements that 69 results of the first run had
  their frames read are corrected below with the numbers of its table, not rewritten.
- *Added 2026-11-07, late evening (the review of the package), before the code it judges; the criteria above are
  unchanged.* The review found four gaps, each reproduced here before this was written. (1) The self-test's
  allowlist cases read the real .release-exclude and a file under docs/media/research/, both of which the public tree
  lacks, so `--selftest` fails there, and with it test-quick's examples row and `make test-scenarios`, which stops
  test-fast. The allowlist cases now run on a scratch git repository in the self-test's temporary folder, with its
  own scenarios and its own .release-exclude, once with that file and once without it, so that the self-test does not
  depend on the tree it runs in. It is run in a copy made by tools/release/export_public.sh, before the change (where
  it must fail as the review says) and after it (where it must pass), and both runs are recorded. (2) "The mark must
  agree with .release-exclude" is checked both ways: an entry for a scenario that .release-exclude keeps out of the
  public tree and that carries no `held_back` mark fails in this tree, since in the public tree it would name no
  scenario. (3) `labprobe --finite` exits 3, not 2, when a frame the file indexes cannot be parsed: lab_open indexes a
  frame only when all its bytes are in the file, so such a frame is a writer's defect and never a run stopped at its
  budget. It still prints the line of every field that is not finite in the frames before it, then a summary of the
  frames it read. examples_check.py fails such a result whatever the run's outcome; exit 2 (no file, or no complete
  header) stays a budget stop for a running example only, and fails a stepped one. (4) A stepped example whose result
  holds fewer complete frames than labrun's record says it wrote (`"frames"` on its last line of standard output), or
  that left no result file, fails. The self-test adds a result with a NaN in frame 0 and a malformed frame 1 (exit 3,
  the NaN's line printed, FAIL for a running and for a stepped row) and a stepped row whose record says 2 frames over
  a result that holds 1 (FAIL). `--only` also takes a scenario's file name with `.json`, as the package's report wrote
  it.

**(n) No home paths in tracked files (TASKS.md T28).**
- `bash tools/check.sh f` reports PASS. stage_f is not changed and gets no exemption.
- Each of the nine JSON files among the 14 still parses, and compared as a JSON tree with its version at af54646 it
  differs only in string values whose old text, with the home folder written as `~`, is the new text. No key, number
  or hash in them changes (checked by a script over the nine).
- The outline evidence's provenance record (provenance.json in the evidence folder of the second nozzle lane, held
  back by .release-exclude) gets the new SHA-256 of each evidence file rewritten, and a note with the date, the
  substitution and the old SHA-256 of each; reversing the substitution on each rewritten file gives back its old
  SHA-256 (checked).
- The two LaunchAgent property lists become templates holding `@HOME@` (and `@REPO@` for the showcase runner), which
  the code that installs them fills in: `install_runner.py mac-install` for the showcase runner, and a new
  `nodewatch.py --agent` that prints nodewatch's list. Filled with the values of the machine they came from, each
  template gives back the old tracked file byte for byte, and `plutil -lint` passes on it. The installed agents in
  ~/Library/LaunchAgents are not touched.
- tools/release/private/never-public.txt writes its home-folder pattern as an equivalent regular expression without
  the literal path. Over the old text of the 14 files and a list of case variants, the old and the new pattern match
  at exactly the same places.
- The writers that put those paths into the held-back study's records (family.py, family_faults.py and
  defer_check.py, in the study's folder under tools/) write the home folder as `~` from now on. They compile
  (`python3 -m py_compile`) and are not run: G19 is paused, and their runs need the family's results on the node.
- In the two Markdown files the paths become symbolic with the same meaning.
- *Amended 2026-11-08 (the second review of the package), in wording only.* The two items above named the folders of
  the held-back study and of the second nozzle lane by their paths, which the export's privacy check refuses in a
  public file. They now describe them; the files, the checks and every criterion are unchanged (as under (m)).

**(o) quick.sh reads the job count under the Mac's make.** Measured before this criterion was written: with GNU Make
3.81 (the Mac's), a recipe of `make -j2`, `make -j 5` and `make --jobs=4` alike sees MAKEFLAGS
`--jobserver-fds=3,4 -j`, with no number, so quick.sh fell back to 3 (and `make -j` alone gives MAKEFLAGS `j`).
- `bash tools/quick.sh --print-jobs` prints the number of suites at a time it would use: QUICK_JOBS when it is set;
  else the N of a `-jN` in MAKEFLAGS (make 4.2 and later); else the job count on the command line of the nearest
  make among its ancestor processes that has one (`-jN`, `-j N`, `--jobs=N`, `--jobs N`, `-kjN`), passing over a make
  without one only when MAKEFLAGS shows a job server (a recursive make); else 3. `-j` without a number gives 3.
- `bash tools/quick_jobs_test.sh` checks every case through the real make with a scratch Makefile, after clearing
  MAKEFLAGS, MFLAGS and MAKELEVEL: `make -j2` 2, `make -j 5` 5, `make --jobs=4` 4, `make --jobs 6` 6, `make -kj7` 7,
  `make` 3, `make -j` 3, `QUICK_JOBS=1 make -j4` 1, a recursive `make -j3 outer` whose recipe runs `$(MAKE) inner` 3,
  and, with no make at all, MAKEFLAGS `-j8 --jobserver-auth=3,4` 8. The quick.sh of af54646, given the same cases,
  is recorded (it gives 3 for `make -j2`). The test is a row of test-quick (`quick-jobs`) and takes under 5 s.

*Amended 2026-11-07, late evening (the review of the package), before the test is changed.* The recursive case as
written, `make -j3 outer` giving 3, cannot tell a walk that passes over the inner make from one that stops there and
falls back to 3: the quick.sh of af54646, which has no walk, gives 3 for it as well (build/quickjobs-old.log). The case
becomes `make -j5 outer`, whose recipe runs `$(MAKE) inner`, giving 5; the quick.sh of af54646 is given it too and its
answer recorded. The other nine cases are unchanged.

**(p) The lengths PHYSICS.md states are the files' lengths.**
- `python3 tools/maplines.py` reads every length docs/map/PHYSICS.md states for a linked file (a link followed by
  `(N)`, or by `(N lines)`), resolves each path from docs/map, and compares N with the file's line count (its
  newline characters, as `wc -l` counts them). It exits 0 with the number of lengths checked when all match, and 1
  listing each drift (path, stated, actual) and each linked file that does not exist. No tolerance.
- At af54646 it reports 46 lengths and these 15 drifts: src/lab/labio.h 98 (105), src/lab/water/water.h 96 (97),
  src/lab/gas/gas.h 118 (199), src/lab/gas/euler3d.h 48 (51), src/lab/propulsion/thermo.h 150 (114),
  src/lab/propulsion/moc.h 150 (130), src/lab/propulsion/basep.h 90 (93), src/lab/melt/melt.h 74 (91),
  src/fem/thermal.h 293 (365), src/fem/solid.h 117 (165), src/fem/topopt.h 57 (91), src/lab/mechanism/mtrain.h 119
  (145), src/lab/mechanism/mgearpair.h 87 (89), src/mech/fffprint.h 161 (250) and src/fem/amg.h 116 (122), the
  actual count in brackets. `--fix` rewrites those numbers only: afterwards it exits 0, and `git diff` of PHYSICS.md
  shows those 15 numbers changed and nothing else.
- `--selftest` builds a small page and two files in a temporary folder, plants a wrong length and a link to a file
  that does not exist, checks that both are reported, that `--fix` corrects the length, and that a correct page
  passes.
- Stage D of `make check` runs it, so a drift fails the quality gate.

*Amended 2026-11-07 at the first run, before `--fix`; the rule is unchanged.* The list of 15 above was counted before
the criterion was written with a scratch script that counted text lines, and so counted src/lab/water/water.h's last
line, which ends without a newline. By the rule this criterion states (newline characters, as `wc -l` counts them)
water.h has 96 lines and its stated 96 matches. The first run therefore reports 14 drifts, the 15 above without
water.h. *Changed in wording only, the same day:* the link pattern above was first written as Markdown inside a code
span, which tools/linkcheck.py read as a dead link; it is now described in words.

**(q) INSTALL.md's test-quick row** gives the current number of steps and the times measured on the merged tree since
2026-11-05 (AGENTS.md rule 8, the record below) and by this package, each with its date, load average and number of
suites at a time, instead of the 298 to 435 s of the branch before the merge.

**(r) test-quick toward 150 s, without weakening a step.**
- *Allowed:* the order of the steps, running independent steps in the same pool, starting the examples before the
  last suite ends, computing once a result that two steps compute identically, and running beside the pool a step
  that was measured to spend most of its wall time waiting rather than computing (its CPU time, user and system,
  under a quarter of its wall time, measured alone). Such steps are named in quick.sh's header with their measured
  share, and `QUICK_LANE=0` restores the single pool.
- *Not allowed:* dropping a step, changing a suite's arguments or criteria, the examples' budget, or QUICK_JOBS.
  Every step's last line (its own count of checks) is the same before and after. The examples' budget is wall-clock
  time, so at most QUICK_JOBS computing steps run at once in any arrangement, and the counts of stepped and running
  examples are recorded before and after.
- *Measured:* `QUICK_JOBS=2 make -j2 test-quick` through the limiter, with the load average at its start and end, on
  the scripts of af54646 and on this package's, alternately, at least twice each; build and steps timed apart. The
  time of a make with nothing to rebuild is measured too, for the caching of the build.
- *Reported as measured,* whether or not 150 s is reached. The 150 s of (h) is not amended.

## Record

Filled in as the work runs, with the commands and their numbers.

### (f) S8 on today's registry, before any wiring (2026-11-04)

`python3 tools/states_check.py` at the commit that adds S8, with docs/map/states.json, the Makefile, the three `.mk`
files and tools/quick.sh as they were at 7b7b111: 47 families, 7 failures, all S8. These seven verified tests ran in no
tier, and the registry did not say why:

| Family | Test | Why no tier ran it |
|---|---|---|
| print.strength | tools/printmesh_study.py | a mesh study over openphysics-mcp, run by hand (GOALS.md G17 step 4) |
| print.strength | tools/printhole.py | a mesh study of a plate with a hole, run by hand (G17 steps 8 and 9) |
| setup.geometry | tools/geomtest.c | `build/geomtest` has a build rule (`make tools`) and no run line; it links Cocoa |
| propulsion.nozzle_flow | tools/nozzleflowtest.py | no target ran it |
| engine.moose | tools/moosetest.py | MOOSE runs on the compute node |
| engine.foam | tools/foamtest.py | OpenFOAM runs on the compute node |
| engine.additive | tools/additivetest.py | AdditiveFOAM runs on the compute node |

The other 68 test entries are each run by at least one `test` or `test-*` target (`python3 tools/states_check.py
--tiers` lists which). Some of those targets are themselves run by nothing larger. test-propulsion, test-lab3d (through
test-lab), test-cad, test-engines and test-print-fast are tiers by name that no nightly or session tier calls. S8 counts
them as tiers, which is what criterion (f) asks for. Wiring test-propulsion into test-fast is criterion (i).

### (d) Stage E's first run on both schemas and the local tools (2026-11-04)

`bash tools/check.sh e` at the first run of the new stage, before the baseline was written: 50 operations in
src/ctl/ops_schema.json, 26 in src/mech/mech_ops_schema.json, and 33 local tools (CAMPAIGN_TOOLS 3, LABVIEW_TOOLS 2,
LEAN_TOOLS 3, LOCAL_TOOLS 25), 109 names in all. 101 are named in a test under tools/, 1 is reached only through
another operation (selection_preview, src/ctl/study_design.c:450), and 7 are exercised by nothing:
mech_component_remove, engine_ops, engine_op, engine_call, lab_scenarios, lab_scenario_get and approve. With the empty
baseline the stage exited 1 (FAIL, every gap new). With these 7 written into KNOWN_UNEXERCISED it exits 2 (WARN, known
gaps only). The old stage read only ops_schema.json's 50 operations and tools/ without its folders.

2026-11-07 (package mcp-compact-schemas, [mcp-clients.md](../mcp-clients.md#compact-schemas-2026-11-07)): `engine_ops`,
`engine_op` and `engine_call` are now called by tools/mcptest.py (K5) and left KNOWN_UNEXERCISED. `bash tools/check.sh e`
then counts 110 names, 108 named in a test, and still exits 2 (WARN): mech_component_remove and approve are exercised by
nothing, and lab_scenarios and lab_scenario_get are reported for removal only because tools/campaigntest.py's
P1_BASELINE lists them by name, which calls neither, so they stay in the set.

### What was run, and what it gave (2026-11-04, on the development laptop)

Every command below ran through the wave's limiter (`taskpolicy -b nice -n 19`, at most three heavy commands across
all agents) while other sessions kept the load average between 7 and 13. Times are wall times under that load.

**(a) met.** `grep -n "grep '^TESTS'" tools/check.sh` finds nothing. Stage B's suite list in the run of (b) is
`coretest surftest meshtest femtest thermtest opstest ctltest tettest mechtest lpbfresultstest printstrengthtest`,
with no `TESTS`, `+=` or `:=` in it. Stages A and B read SRC, CORE_SRC, CORE_OBJ, OBJ, MFEM_ONLY_C, AM_BINS,
LINK_CFLAGS, MFEM_DIR, OCCT_DIR, MANIFOLD_DIR, TESTS, MECH_TESTS, LAB_TESTS, PRINT_TESTS (new in src/mech/mech.mk:
lpbfresultstest, printstrengthtest, breaktest), LAB3D_TESTS and QUICK_BINS through `make -s print-VAR`. They read
each target's prerequisites from `make -pq` and each file's compile flags and each suite's libraries from `make -n -B`.

**(b) met as written, and the stage FAILS on three time limits.** The command of (b), 3746 s in all: 219 sanitized
objects compiled in 1395 s, 0 LINK FAILED, `built and ran 14 suites under address+undefined sanitizers (11 programs;
mechtest once per mode)`, 0 sanitizer findings. coretest 2.5 s, surftest 2.2, meshtest 20.6, femtest 124.4, thermtest
88.7, opstest 5.5, ctltest 4.9, mechtest --orthotropic 8.5, --lpbf-process 63.3, --compensate 2.1 and lpbfresultstest
3.4 s ran to the end, ok. tettest, mechtest --printing and printstrengthtest were stopped at SUITE_TIMEOUT (600 s)
with no finding up to then. Unsanitized at the same priority and load they take 224 s, 1156 s and 894 s, so under
the sanitizers they need a longer limit (the full set of (e)). Left out, as the log says: kernel.o, kexpr.o, mag3d.o,
eddy3d.o (C++), kn_lu.o, spdirect.o, motor3d.o, induct3d.o (C that is linked only with MFEM) and MFEM's library;
lbm3d_metal.o and water_metal.o linked unsanitized; build/asan/gen/lab_backends.h says OPENPHYSICS_HAS_MFEM 0.

**(c) met.** `bash tools/check.sh b --selftest`: `asan_selftest FINDINGS 2`, one `AddressSanitizer:
heap-buffer-overflow` (READ of size 4, tools/asan_selftest.c:24) and one `runtime error: signed integer overflow:
2147483647 + 1` (line 19); stage B FAIL, check.sh exit 1, 6 s. The run of (b) began with `sanitizers live:
tools/asan_selftest.c gave exactly its 2 planted findings` and did not count them.

**(d) stage A met.** `JOBS=2 bash tools/check.sh a`, PASS in 581 s: 337 C files (SRC 36, CORE_SRC 212, MFEM_ONLY_C 4,
the AM_BINS programs' 6, tools/*.c 87, union 337; the same union counted again with `make print-VAR` and `ls`, 337),
78 of them in src/lab/<domain>/; 338 units (src/lbm.c twice, as the app's fast-math object and the headless IEEE
one). 275 warnings under the strict flags, 0 errors, 0 under the project's own flags. The lab's domains, compiled by
this stage for the first time: 31 strict warnings in 11 files (acoustic, battery/dfn, em, fire, fracture/peri,
gas/euler3d, impact, magnet/motor3d, melt, mg/mg3d, sheet), every one an unused parameter or a missing field
initializer that the Makefile suppresses for the whole core, 0 under the project's flags. C++: 17 files compiled with
MFEM_CXXFLAGS or CAD_CXXFLAGS, 0 warnings, 0 errors (MFEM through build/third_party, Open CASCADE and Manifold from
~/.openphysicsai/third_party). Named exclusions: src/web/labweb.c and threads_serial.c (emcc), the two `.m` files, and
14 C files in tools/bench, monitor and render and in the held-back nozzle studies' tools. No orphan. The first run of the new stage
(745 s) failed on src/app.c alone: it includes build/gen/app_commit.h, which the build generates before it compiles.
The stage now generates every build/gen header its targets list as a prerequisite, by the Makefile's own rule
(commit a7f5d74), and the second run passed. With the CAD libraries pointed at a folder that does not exist (`CAD_TP=/nonexistent-cad-libraries bash
tools/check.sh --run-stage a`), the stage compiled the 8 MFEM C++ files and passed, and said `C++ UNAVAILABLE
(CAD_CXXFLAGS): 9 files need /nonexistent-cad-libraries/occt-7.9.3/include/opencascade/Standard.hxx, which is not
there`, naming the nine.

**(g) met.** `mechtest --printing` before the change (build/mechtest of 7b7b111): 100 passed, 0 failed, 204.5 s.
The three groups alone (a scratch program including tools/mechtest.c, calling test_print_results,
test_adaptive_mesh and test_support_cells): 17 passed, 0 failed, 963.2 s. After the change: 117 passed, 0 failed,
1156.0 s. 117 = 100 + 17. The support cell's refinement checks (S3 at twice the voxels) take most of the added
time, so `make test-printing` is about 16 minutes longer at this load. campaigntest.py with build/propulsion moved
away: exit 1, `FAIL: the nozzle_design stage (C3) needs build/propulsion`.

**(h) admitted rows met; the total and the all-pass are NOT met.** The candidate rows, each alone: breaktest 3.9 s
(load 10.6), printstrengthtest 894.1 s (10.5), mechtest --compensate 0.4 s (13.0), mechtest --lpbf-process 12.9 s
(13.0), tettest 223.8 s (12.9), nozzleflowtest.py quick 1.5 s (10.4). Admitted: breaktest, both mechtest modes and
nozzleflowtest quick. tettest and printstrengthtest are not admitted, and quick.sh's header lists them with their
times. `QUICK_JOBS=2 make test-quick` (load 10.5, with this package's own sanitizer run of (b) on the machine): 33
steps, 298 s for the steps (302 s with the build), 32 passed and 1 FAILED. That is over the 150 s of the criterion.
The four new rows took 11, 3, 0 and 2 s of it; orchtest took 71 s, campaign_report 76 s and the examples 106 s, which
is the load. The failure is campaigntest's C9, not a check this package touched:
`C9: event 1 file /private/var/folders/.../ws/nozzle/project.json (root None) is recorded in the form its place
implies`. The campaign recorder (src/bin/mcp_campaign.c, recorded_path) compares the workspace folder it was given
(`/var/folders/...`, macOS's default TMPDIR) with the engine's resolved path (`/private/var/...`) as text, so a file
inside the workspace is recorded as absolute. The test classifies by real paths. It fails with or without
build/propulsion (2 failed without, 1 with), so it is older than this package. The file belongs to the
mcp-profile-and-background-runs package of this wave, so it is opened as task T26 in TASKS.md and not fixed here.

**(i) met.** `make -n test-fast` prints `./build/thermotest`, `moctest`, `nozzletest`, `regentest`, `sdftest`,
`basetest`, `printtest`, `channel_split_test`, `print_policy_test` and `nozzledesigntest`, through `$(MAKE)
test-propulsion`. Each, alone at background priority (load 7 to 10), exit 0: thermotest 0.9 s, moctest 61.4 s,
nozzletest 1.7 s, regentest 22.8 s (its verification passes; its comparison with measurements fails, as GOALS.md G19
step 5 records), sdftest 465.7 s, basetest 616.3 s (verification passes; the comparison with Sieder-Katzmann fails, as
G19 step 4 records), printtest 122.8 s, channel_split_test 0.6 s, print_policy_test 2.3 s, nozzledesigntest 231.3 s:
1527 s in all, so test-fast grows by about 25 minutes on this laptop. The public tree: none of the ten test sources,
none of the headers they include (`clang -MM`) and none of the data files they name (validation/propulsion/
cea_reference.json, fagherazzi2023.json, nist_coolant_check.json) is on `.release-exclude`, read as
tools/linkcheck.py reads it. The one CORE_SRC file on the list is src/lab/gas/nozzle3d_scenario.c, which the public
build leaves out by design. So the nightly test-fast of linux.yml on public main will run them once this lands there.
nozzleflowtest.py's full run is `make test-nozzle-flow` (src/lab/lab.mk); `make -n` of test-quick, test-fast and test
names it 0 times. Its quick part (W1 to W4) is a row of test-quick.

A second `QUICK_JOBS=2 make test-quick` at 22:34 (load 6.1 at the start, 10.0 at the end, with the full sanitizer set
of (e) running beside it): 33 steps in 223 s, still over 150 s, and 31 passed. campaigntest failed on C9 again (T26).
ctltest failed 6 of its 50 checks, all in its framing group, which it had passed at 21:38. Run alone it fails
under `taskpolicy -b` in 7 of 8 runs and passes under `nice -n 19` alone (2 of 2). That is a timing
defect of the control socket's test or its client, older than this package, and it is opened as task T27. So (h)'s
total is not met at this machine's load. Its every-step-passes clause fails on two defects outside this package.

**Stage B's default set (no CHECK_SUITES), as `make check` runs it.** After (b), the default set was made to run
mechtest in the modes tools/quick.sh runs it (orthotropic, LPBF process, compensation, commit 1718e18). A named list
and the full set still run every mode, as (b) and (e) ask. `JOBS=2 bash tools/check.sh b` then took 1215 s with the
219 objects reused: `built and ran 23 suites under address+undefined sanitizers (21 programs)`, 0 LINK FAILED, 0
sanitizer findings. 22 runs were ok; orchtest took 389.5 s, the longest. labxrtest exited 1 on its own speed check
(`dt < 2.0: rubber_sheet.lab frame 0 took 2.65 s`), which the sanitizers' slowdown breaks, with no finding. The stage
therefore reports FAIL on the laptop until that check allows for a sanitized build. That is a property of the test,
written down here and not changed. (On 2026-11-05 criterion (j) changed it for sanitized builds only; see below.)

### 2026-11-05: the interrupted runs, (j) and (k)

The session of 2026-11-04 ended while two detached runs were going, and both stopped with it: the full set of (e)
(`build/asan_all.log`) and the printing suites at a longer limit (`build/asan_long.log`, which had finished
`mechtest --orthotropic` 10.2 s, `--lpbf-process` 53.2 s and `--compensate` 1.5 s, all ok with 0 findings, and was in
`--printing`). This session resumed them as (e)'s added paragraph says. The load average stayed between 4 and 14 from
the other agents of the wave.

**(e), first part (2026-11-04 22:41 to 23:30, `build/asan_all.log`).** The sanitizers were live (the self-test's 2
planted findings, not counted). 18 suites finished, all with 0 sanitizer findings: ok were coretest 1.9 s, surftest
1.9, meshtest 19.3, femtest 118.2, rendertest 4.1, opstest 6.1, ctltest 5.8, thermtest 132.7, orchtest 351.0, evaltest
2.0, resultstest 82.7, amgtest 477.8 and steadytest 25.3; amtest, tsteptest, advtest, tettest and topotest stopped at
the 600 s limit with no finding up to then. cmaptest was running when the run stopped; it is run again in the second
part.

**(j) met.** The normal labxrtest, before the change (the binary of 2026-11-04 built from the unchanged source) and
after it, both exit 0 with 0 failures and the same PASS line, and both say `18 results on this computer: 39 3D frames
converted and checked, 5 planar results drawn as pictures`, slowest 1.58 s before and 2.01 s after at load 12 (the
2.01 s frame is a planar picture, to which the limit never applied). Under the sanitizers
(`CHECK_SUITES=labxrtest CHECK_RUN_DIR=build/asan-j JOBS=2 bash tools/check.sh b`, 0 of 219 objects recompiled):
labxrtest ok in 78.0 s, 0 findings, stage B PASS, and its line ends `slowest 5.99 s; the 2.0 s limit per 3D frame is not
applied in a sanitized build (8 frames over it)`.

**(h), a third test-quick (10:50 to 10:57, load 14.0 at the start and 11.9 at the end, with no sanitizer run of this
package beside it).** `QUICK_JOBS=2 make test-quick` through the limiter, after the labxrtest change and before the
ctltest change: 33 steps, 384 s for the steps (391 s with the build), 32 passed. The four rows this package added took
22 s (`mechtest --lpbf-process`), 4 s (breaktest), 0 s (`mechtest --compensate`) and 2 s (nozzleflowtest quick).
orchtest took 133 s, the examples 110 s, campaign_report 78 s and femtest 67 s, which is the load. ctltest passed.
campaigntest failed with 326 passed and 1 failed. Run alone straight after, it failed on C9 again (`event 1 file
/private/var/folders/.../ws/nozzle/project.json (root None)`), which is T26, a file of another package. So the 150 s
total is still not met at this machine's load, and the every-step-passes clause fails on T26 alone.

**(k) met as T27 states it; the old failure did not reproduce on this day.** After the change, `taskpolicy -b nice
-n 19 ./build/ctltest` through the limiter passed 20 runs out of 20 (10:59 to 11:00, load 9.2 to 9.3). It passed 20
out of 20 again interleaved with the old binary (11:01 to 11:03, load 9.4 to 8.4), and 5 out of 5 under `nice -n 19`
alone (11:17, load 9.4). The old binary (built from the unchanged source) also passed every run that day: 5 out of 5,
then 20 out of 20. That was while the probe showed the sleeps stretched (two `usleep(30000)` at 421.5 and 434.6 ms on
average, 31 and 35 of 40 pairs over 400 ms, at 11:00, on battery). The failure needs a race: the server checks the
400 ms only when its own 200 ms poll times out while a partial message waits, so its timeout has to land after 400 ms
and before the third write. The mechanism was checked directly. A scratch copy of the new ctltest.c whose pauses are
230 ms (writes spread over 465 ms) failed three runs out of three with exactly `44 passed, 6 failed`: the split check
(`they took 465 ms; the server allows an incomplete message 400 ms`), pipelined responses 1, 2 and 3, notifications
and duplicate ids. Those are the counts and the checks of 2026-11-04. With the clock waits the three writes span about
60 ms whatever the timers do. T27 is marked done in TASKS.md.

**The cheap stages, run again on 2026-11-05 (`bash tools/check.sh d e f g h`, 9 s).** D PASS (links, reachability,
flag boards). E WARN (only the 7 baseline names are unexercised). G PASS (no AI attribution on this branch). H PASS
(matcheck). F FAILS on 14 tracked files with an absolute home path. None of them is changed by this package; they were
last changed on app/integrated between 2026-10-08 and 2026-10-29, after T9 had brought stage F to zero on 2026-09-27.
This is opened as TASKS.md T28 and not fixed here (the files belong to the held-back nozzle studies and to the node
and showcase work). states_check: 47 families, 0 failures.

**The last test-quick of the package (11:18 to 11:26, load 12.0 at the start and 16.2 at the end, with stage B's
default set of the chain beside it).** `QUICK_JOBS=2 make test-quick` through the limiter at commit ace564f, with
every change of this package in it: 33 steps, 435 s for the steps (443 s with the build), 32 passed. ctltest passed in
3 s. The package's rows took 16 s (`mechtest --lpbf-process`), 14 s (breaktest), 0 s (`mechtest --compensate`) and 3 s
(nozzleflowtest quick). campaigntest failed with 326 passed and 1 failed, the C9 of T26. Criterion (h)'s 150 s total
and its every-step-passes clause are therefore NOT met on this laptop at this load; the one failing step is T26.

**Stage B's default set again, with (j) in (chain step 1, 11:16 to 11:41, load 7.8 at the start and 6.1 at the
end).** `JOBS=2 bash tools/check.sh b`, 0 of 219 objects recompiled: `built and ran 23 suites under
address+undefined sanitizers (21 programs; mechtest once per mode, the modes tools/quick.sh runs)`, all 23 ok, 0
sanitizer findings, stage B PASS in 1460 s, peak 356 MB. labxrtest was ok in 34.1 s. The longest runs were orchtest
426.9 s, thermtest 232.5 s and femtest 215.6 s. So the stage that failed on 2026-11-04 on labxrtest's speed check now
passes on the laptop. check.sh's summary still said FAILED, for a reason outside the stage: its guard saw the working
tree change during the run, because this session committed docs/release/GATES.md while the stage ran. That is the
guard working as meant, not a defect of a check.

**(e), second part, launched detached.** `build/chain_e.sh` (scratch, not tracked) started at 11:16 in its own
process session, so that it outlives the session that started it. It runs three steps in turn, each through the
limiter: stage B's default set again (`build/gate_b_default2.log`), the full set from cmaptest (`CHECK_SUITES=all
CHECK_FROM=cmaptest`, `build/asan_all2.log`), and the printing suites at 5400 s (`build/asan_long2.log`). Then it
removes the sanitized programs and their `.dSYM` folders, which are rebuilt by linking, and keeps the logs and the
objects. Its own log is `build/chain_e.log`.

**(e) is NOT finished at the end of this session (2026-11-05 11:52).** Step 1 passed (above). Step 2 started at 11:41
and printed `CHECK_FROM=cmaptest: this run starts at suite 19 of 67; the 18 before it are left to an earlier log`, the
same 67 suites as the first log, 0 of 219 objects recompiled. The sanitizers were live. Its first result is cmaptest,
stopped at the 600 s limit with 0 findings; tetthermtest was running. The remaining 47 suites, most of which will run
to the limit, and step 3 (about two hours more) will take several hours on this laptop. Their results are in
`build/asan_all2.log` and `build/asan_long2.log` of this worktree, not in this record. Whoever reads them next writes
here every finding with its stack, or that there was none, with the list of suites stopped at the limit. Up to now,
across the logs of (b), (e), (j) and the two default sets, the sanitizers have given 0 findings on 34 distinct suites
and mechtest modes. 26 of them ran to the end, and 8 stopped at the 600 s limit with no finding: amtest, tsteptest,
advtest, tettest, topotest, cmaptest, `mechtest --printing` and printstrengthtest. Of the 67 suites of the full set,
31 have run and 36 have not yet: tetthermtest, queuetest, dyntest, the ten propulsion tests, nozzle3dtest, the lab
suites from firetest to geartest that the quick tier does not run, gastest, actest and the long statistical ones
(melttest, hftest, mgtest, rttest, wtest, geartest).

### 2026-11-05, afternoon: the review's findings, checked one by one

Two reviewers read the branch at 43e6c18. Each finding was checked here first; every run below went through the
wave's limiter at a load average of 3 to 7.

**Stage B ran euler3dtest only with `--sod-only` (real, fixed by (l)).** `make -n test-fast` prints
`./build/euler3dtest --sod-only` and `./build/euler3dtest`. It is the only suite with two argument lists there (the
other program it prints more than once, build/embed, is the code generator of build/gen, not a suite). Commit 0a3eea4
runs each distinct list. `CHECK_SUITES=euler3dtest CHECK_RUN_DIR=build/asan-e3d JOBS=2 bash tools/check.sh
--run-stage b` (the stage alone, without check.sh's working-tree guard, so that this record could be written while it
ran; 12:10 to 12:20): `built and ran 2 suites under address+undefined sanitizers (1 programs; mechtest once per mode;
euler3dtest once per argument list of the test-fast recipe)`. `euler3dtest --sod-only` ok in 9.7 s, 0 findings.
`euler3dtest` stopped at the 600 s limit with 0 findings: its E1 (Sod's shock tube) passed and E2, E3 (Mach 3 onto a
sphere) were running. So euler3dtest's full run counts under (e) as stopped at the limit with no finding up to then,
like the eight others. The subset of (b) keeps N = 14: read from the same `make -n test-fast` output, its ten suites
other than mechtest have one argument list each.

**make with no target (real, fixed by (l)).** `make -pq` gives `.DEFAULT_GOAL := all` and `build/queuetest:
tools/queuetest.c build/obj/ctl/queue.o build/obj/ctl/queue_proc.o build/obj/ctl/queue_estimate.o
build/obj/core/json.o build/obj/core/sbuf.o build/obj/core/paths.o build/obj/core/errors.o build/obj/net/netutil.o`,
and `make -q` with no target exits 1 in this worktree, so the old call would have built the default goal. After
0a3eea4, `CHECK_SUITES=queuetest CHECK_RUN_DIR=build/asan-q JOBS=2 bash tools/check.sh b`: stage B PASS in 16 s,
121 MB, its log says `nothing for make to build: these suites link no generated source and no Objective-C object`,
queuetest ok in 1.3 s with 0 findings. Stage A, whose call for the generated headers got the same guard, was run
again whole (`JOBS=2 bash tools/check.sh --run-stage a`, 12:20 to 12:25, exit 0): 337 C files, 275 warnings under
the strict flags, 0 errors, 0 under the project's own flags, 17 C++ files with 0 warnings, as on 2026-11-04.

**The comment over PRINT_TESTS was wrong (real, fixed).** `make -n` of each tier and tools/quick.sh's rows show
lpbfresultstest in test-lpbf-results (so test-mech and `make test`) and test-quick, printstrengthtest in
test-print-fast only, and breaktest in test-quick only; none in test-printing or test-fast. src/mech/mech.mk now says
that.

**INSTALL.md's table of tiers was stale (real, fixed).** Its rows for test-quick, test-fast and test-printing now give
the changes of 2026-11-04 with the times measured on the laptop (33 steps in 298 to 435 s; the propulsion tests'
1527 s; `mechtest --printing` from 204.5 s to 1156.0 s) and say that none is timed on Linux yet. test-printing is now
longer than a session's ten minutes, so INSTALL.md and AGENTS.md say to run it detached.

**(e) is not finished (real; it stays open).** No criterion changed. Status at 12:26: the chain's step 2 has added
cmaptest (stopped at 600.1 s), tetthermtest (ok, 412.0 s), queuetest (ok, 3.5 s), `mechtest --orthotropic`,
`--lpbf-process` and `--compensate` (ok, 10.5, 84.2 and 1.9 s), `mechtest --printing` and mechtest without a flag (both
stopped at 600.1 s), every one with 0 findings, and dyntest is running. Its euler3dtest will be `--sod-only` only,
because the run was started before (l); the full run is the one above. Across every log so far the sanitizers have
given 0 findings on 39 distinct suites and modes: 29 ran to the end and 10 stopped at the 600 s limit (amtest,
tsteptest, advtest, tettest, topotest, cmaptest, `mechtest --printing`, mechtest without a flag, euler3dtest and
printstrengthtest). Of the 67 suites, 34 have run and 33 have not yet: dyntest, the ten propulsion tests,
nozzle3dtest, firetest, roomtest, battest, fsitest, melttest, sheettest, peritest, lbm3dtest, gas3dtest, flow3dtest,
gastest, actest, imptest, emtest, flowtest, sphtest, hftest, mgtest, rttest, wtest and geartest; then step 3 reruns
tettest, mechtest and printstrengthtest at 5400 s. Their results land in `build/asan_all2.log` and
`build/asan_long2.log`, and whoever reads them next records them here as (e) asks.

**(h) is not met (real; it stays open).** The 150 s is not amended. The every-step-passes clause fails on T26, which
is in src/bin/mcp_campaign.c of the mcp-profile-and-background-runs package, so it is not fixed on this branch. A fair
timing needs an unloaded machine or the node (below). (Added 2026-11-05, evening: since the wave was merged, the
every-step-passes clause is met; only the 150 s stays open. See "The merged tree" below.)

**The propulsion tests have not run on Linux (real; added to the list below).**

**After the fixes (12:26 to 12:31, at 72421b1).** `bash tools/check.sh d e f g h`: D PASS, E WARN (the 7 baseline
names only), F FAIL on the same 14 older files of T28, G PASS, H PASS; states_check 47 families, 0 failures. None of
the review's changes is in code that test-quick runs (check.sh is not one of its steps, and the change to
src/mech/mech.mk is a comment), and it was run once more at the lowest load of the day, with the chain's dyntest
beside it: `QUICK_JOBS=2 make test-quick` through the limiter, load 3.6 at the start and 6.2 at the end, 33 steps in
224 s, 32 passed (ctltest, breaktest, both mechtest rows and nozzleflowtest quick among them). The one failure is
campaigntest, which run alone straight after failed on C9 again (326 passed, 1 failed), T26. The examples took 104 s,
orchtest 46 s and campaign_report 44 s. So (h)'s 150 s is not met at a load of 4 to 6 either.

**Disk.** The sanitized programs and `.dSYM` folders of stage B's default set, of (j)'s labxrtest run and of the
interrupted printing run of 2026-11-04 were removed at 12:01, all but the mechtest that the chain was running, and the
two checks above removed theirs when they ended: build/ went from 1355 MB to 481 MB. They are rebuilt by linking on the
next stage B run (`build/asan/obj` is kept). Every log is kept. The chain's last step skips what is already gone.

### 2026-11-05, evening: the merged tree (improve/wave-int)

The records above, the run at 72421b1 among them, were made on this package's branch before the merge, where
campaigntest still failed C9 (T26). With the seven packages of the wave merged, the mcp-profile package's change to the
recorder among them, `make -j2 test-quick` through the limiter with the default TMPDIR passed all 33 steps in 195 s
(campaigntest 401 of 401, C9 included; quick.sh ran 3 suites at a time, since it did not read the -j2). So the
every-step-passes clause of (h) is met on the Mac; the 150 s is still not, and is not amended. T26 was then finished
in the recorder with criterion C12 (TASKS.md T26), and `QUICK_JOBS=2 make -j2 test-quick` through the limiter at
c24de43, default TMPDIR, load average 8 to 10, passed all 33 steps in 252 s (campaigntest 429 of 429, campaign_report
191 of 191 in 51 s, the 78 examples in 108 s). After the review of the merged tree, whose changes are to documents
only, the same run on c24de43 with those changes, load average 5 to 8, passed all 33 steps in 261 s (campaigntest 429
of 429, campaign_report 191 of 191 in 47 s, the 78 examples in 103 s; build/test-quick-review-fix.log).

With the LPBF lane merged on top (improve/lpbf-service-load, section 19 of lpbf-build.md, and
improve/lpbf-scan-strategy-strain, section 21; no conflicts), the same run at 32a8e3f, load average 4 to 9, passed all
33 steps in 245 s after the build, 287 s with it (mechtest `--lpbf-process` 35 of 35, lpbfresultstest 41 of 41,
ctltest 50 of 50, campaigntest 429 of 429, campaign_report 191 of 191 in 47 s, the 78 examples in 104 s;
build/lpbf-int-test-quick.log).

On improve/lpbf-followups (2026-11-07, from af54646: lpbf-build.md section 22 and supports.md section 6), the same run
through the limiter, `QUICK_JOBS=2 make -j2 test-quick`, load average 8 to 9, passed all 33 steps in 292 s after the
build, 366 s with it (mechtest `--lpbf-process` 38 of 38 with V22c, lpbfresultstest 41 of 41, matcheck, campaigntest
418 of 418, campaign_report 191 of 191 in 112 s, the 78 examples in 107 s; build/testquick.log of that worktree). The
supports' index (`mechtest --support-failure`, about nine minutes on this Mac) is not a quick row; it runs in
`--printing` and in the full mechtest.

Since that package the full `mechtest` (no flag), which `make test-fast` runs, also runs `--support-failure`: F1 to F3
and F5 of supports.md section 6, about nine minutes on this Mac (F3's explicit walls 219 to 232 s, F5 215 to 262 s).
So the nightly Linux run of test-fast carries them, and its recorded time (4 h 34 min on surface, 2026-10-22, AGENTS.md
rule 8) does not include them. They have run only on this Mac; their first Linux run will be that nightly job, unless
the node runs `mechtest --support-failure` first (recorded 2026-11-07 after the package's review).

After that review (lpbf-build.md section 22.5, supports.md section 6), on the review's code (76862d7) with its
records, `QUICK_JOBS=2 make -j2 test-quick` through the limiter on 2026-11-08, load average 7 to 11, passed all 33 steps
in 267 s after the build, 309 s with it (mechtest `--lpbf-process` 38 of 38, lpbfresultstest 41 of 41, matcheck,
campaigntest 418 of 418, campaign_report 191 of 191 in 54 s, the 78 examples in 106 s; build/fx_testquick.log of that
worktree).

On improve/lpbf-lumped-thermal (2026-11-08, from 904a91d: lpbf-build.md section 23, the build's layer-lumped thermal
history), a 34th row is admitted by (h): `mechtest --lpbf-thermal` (V23a to V23e), timed alone through the limiter at
background priority, load average 3.9, in 11.0 s (build/quick_row_timing.log of that worktree), under the 30 s. Then
`QUICK_JOBS=2 make -j2 test-quick` through the limiter, load average 4 to 7, passed all 34 steps in 254 s after the
build, 289 s with it (mechtest `--lpbf-process` 38 of 38, `--lpbf-thermal` 14 of 14 in 13 s, lpbfresultstest 41 of
41, campaigntest 418 of 418, campaign_report 191 of 191 in 44 s, the 78 examples in 104 s; build/testquick.log of that
worktree). The 150 s of (h) is still not met on the loaded laptop. `mechtest --printing` and the full mechtest run
`--lpbf-thermal` too (`--printing` 163 checks in 1118 s on this Mac).

The review of that package (lpbf-build.md 23.8) adds V23h to the same row: `mechtest --lpbf-thermal` 23 of 23, timed
alone through the limiter in 11.0 s (build/fix_mt_thermal_run2.log), still under the 30 s of (h). Then
`QUICK_JOBS=2 make -j2 test-quick`, load average 4 to 7, passed all 34 steps in 231 s after the build
(`--lpbf-thermal` 23 of 23 in 13 s, campaigntest 418 of 418, campaign_report 191 of 191 in 44 s, the 78 examples in
105 s; build/fix_testquick2.log of that worktree). `--printing` now runs 172 checks, in 932 s on this Mac.

### 2026-11-07 and 2026-11-08: every MCP tool exercised (package mcp-agent-tools)

On the development Mac at background priority through the wave's limiter, on improve/mcp-agent-tools (the lane's
base, improve/mcp-compact-schemas, merged in at aa7a94c; its last commit changed no C source):

- L1 to L7 met on the first run of `python3 tools/mcplabtest.py` (2026-11-07, 48 of 52 checks passed; the four
  failures were R1 and R3 of nozzle-flow.md, see there: R1 amended with its date and reason, R3 a fault of the test) and
  again on 2026-11-08 (52 of 52, 27.5 s at a load average of 8; 22.0 s at 5 to 6). L1 the 78 examples listed with their
  titles and domains; L2 each read back deep-equal with its documentation; L3 `lab_run` of heat_volume ended within its
  wait with labrun's frame count and labdiff 0 against `build/labrun` on the same file; L4 the four names refused,
  nothing written; L5 the sensor removed, the actuator kept, a second removal refused; L6 `approve` allow, deny and
  "maybe later", `setup_confirm` allow and deny, each within 5 s of its `.ans`, both files gone; L7 `nozzle_design`'s
  answer equal to `build/propulsion design`'s record with `folder` added, design.json equal to the record.
- E0 met: `bash tools/check.sh e` with KNOWN_UNEXERCISED empty exits 0; 111 names (76 operations, 26 local tools, 4
  campaign tools with `campaign_report`, 2 lab view tools, 3 lean tools), all named in a test under tools/, none only
  indirect. As stage E says, that shows each is sent by a test, not that each answer is asserted.
- S9 met: `python3 tools/states_check.py` 0 failures (every tool of the 42 families with mcp is named in a test), and
  `--selftest` caught S9 when every naming of `interface_define` (named only in tools/contactflow.py) was removed from
  a copy of the test texts, with S1 to S8 still caught.
- T met: mcplabtest.py runs in `make test` (after mcptest.py; `make -n test` shows it) and, at 27.5 s and 22.0 s alone,
  joined `make test-quick` under (h). `QUICK_JOBS=2 make -j2 test-quick` through the limiter, default TMPDIR, load
  average 5 to 7: all 34 steps passed in 286 s after the build (mcptest 590, campaigntest 434, campaign_report 203 in
  95 s, mcplabtest 52 in 26 s, the 78 examples in 107 s; build/test-quick-mcp-agent-tools.log in the package's
  worktree). campaign_report took 47 s in the run of 32a8e3f above: its Q checks call `campaign_report` four times and
  each draws the dossier again (about 7 s alone), so the tier is about 75 s longer with mcplabtest, and C9's 120 s for
  campaigntest_report.py held at 95 s with less room than before. The 150 s of (h) is not met, as before.
- After the package's review (2026-11-08), which judged that room too small for the loads of 9 to 14 recorded above:
  campaigntest_report.py draws three dossiers in its Q checks instead of four (Q3 shares its call with Q5's copy with a
  changed picture), starts Q3 and Q5 beside C10 and C11, and raster.py's decoder reverses filters 1, 2 and 4 per
  channel with the same bytes out (C3b, docs/campaign.md); no criterion changed, and Q7 and Q8 were added. The same
  run of `make test-quick`, load average 4 to 6: all 34 steps passed in 255 s after the build (mcptest 590,
  campaigntest 435, campaign_report 219 in 60 s, mcplabtest 52 in 21 s, the 78 examples in 103 s;
  build/test-quick-fix.log in the package's worktree). Back to back at a load of 5 to 6 the report test took 46.7 and
  52.8 s at its base and 77.4 and 58.4 s with the Q checks, which now add about 18 s on average instead of about 40 s.
- Also run: `python3 tools/design/sweeptest.py --no-cad` 30 checks passed, 0 failed (33 with D11 since the review; the
  nested sessions now with `--no-inline-pictures`); `python3 tools/linkcheck.py` all links resolve.

### 2026-11-07: the gates-2 package (criteria (m) to (r))

Every command below ran on the development laptop through the wave's limiter (`taskpolicy -b nice -n 19`, at most
three heavy commands across all agents) while four other agents of the wave kept the load average between 7 and 12.
Times are wall times under that load. The build of af54646's test-quick binaries in this worktree took 379 s at `-j2`.

**(p) met.** The first run of `python3 tools/maplines.py` reported 46 lengths and 14 drifts (the amendment under (p)
says why not 15). `--fix` rewrote those 14 numbers; `git diff` of PHYSICS.md changed 12 lines, two of which hold two
numbers each, and nothing else; the second run reported all 46 matching. `--selftest` passed (a correct page, a
planted drift and a missing file, the drift fixed and the missing file still reported). Stage D now runs it and
passed in 0.38 s. The link checker read the first wording of (p), a link written inside a code span, as a dead link;
the wording is changed (the amendment says so).

**(o) met.** The quick.sh of af54646, given the cases through GNU Make 3.81: 3 for `make -j2`, `make -j 5`,
`make --jobs=4`, `make --jobs 6`, `make -kj7`, `make`, `make -j` and the recursive `make -j3 outer`, 1 with
QUICK_JOBS=1 and 8 for the MAKEFLAGS of make 4.2 (build/quickjobs-old.log). The new one: 10 of 10 in 0.2 s, and 10 of
10 again when the test itself runs inside a recipe of `make -j2`, where `quick.sh --print-jobs` printed 2. The first
test-quick with the new row (after1 below) failed it, 2 of 10: test-quick ran with QUICK_JOBS=2, which the cases
inherited, so every case printed 2. The test now clears QUICK_JOBS as well as MAKEFLAGS, MFLAGS and MAKELEVEL before
each case (the QUICK_JOBS=1 case sets it itself), which is what the cases mean; it passed 10 of 10 in every run
after, with QUICK_JOBS=2 set and with MAKEFLAGS of a job server set.

**(n) met.** `bash tools/check.sh f`: PASS, `(none)`; stage_f is unchanged. build/t28_verify.py over the nine JSON
records: 61 path strings changed (3, 2, 3 and 2 in the four outline evidence files; 1, 1, 1, 32 and 16 in the five
records of the held-back study), 0 other changes; in the four evidence files and four of those records the reversed
bytes are the old bytes exactly. family_diagnostics_L0.json already wrote `~/` in another field, so it is checked leaf
by leaf only; it has no hash on record. provenance.json's hashes of all eleven evidence files match the files after the
change, and its new note holds the four old hashes. The two LaunchAgent templates, filled with the old machine's values,
are byte-identical to the old files (`cmp`), and `plutil -lint` says OK for both; filled from this worktree, the
showcase agent names this checkout. build/t28_pattern.py: the old and the new home pattern of never-public.txt match at
the same 78 places over 26 texts, with and without IGNORECASE. The held-back study's three writers compile. The
installed agents in ~/Library/LaunchAgents were not touched. The remaining stages of the gate: D PASS, E WARN (the 7
baseline names), G PASS, H PASS.

**(m), the first `--all-tracked` run (16:04 to 16:07, load 8.0 to 8.2, `--jobs 2 --budget 3`).** 104 tracked scenarios
in 145 s: 13 stepped, 90 running, 1 FAIL. Every examples/lab scenario stepped (13) or ran (65); of the 26 outside it, 25
ran past their set-up for the whole budget, among them the 13 scenarios of the held-back study, the five flagship
showcases, crossflow_fan, the three benches (lbm_sphere_gpu on Metal) and examples/nozzle_v001. The FAIL was
docs/media/research/agent-application-trials/source/fuel_rod_tet.json: `kernel: mesh.stl: cannot open 'cylinder.stl'`.
The scenario reads an STL that its folder's make_stl.py writes into the folder it is run from, and the STL is not
tracked; generated first in a scratch folder, the scenario starts and is still computing after 5 s. That is a refusal by
design, so it is the allowlist's one entry, with its message and reason. 69 results had written a frame before the run
ended (34 running ones were stopped before their first frame) and all 69 were finite. The first finite check of
examples/lab inside test-quick (after1) read 49 results, all finite; after2 read 48, all finite. So no solver of the lab
writes a NaN or an infinity into the first frames of its examples or of the tracked scenarios.

**(r), the profile (16:08 to 16:13, load 7 to 12).** Each test-quick suite alone, one after another, with
`/usr/bin/time -p` (build/profile.log). The largest: orchtest 44.1 s of wall time and 30.0 s of processor time,
campaign_report 51.9 s and 34.2 s, mechtest `--lpbf-process` 29.4 s and 12.8 s, heat3dtest 22.9 s and 11.9 s,
thermtest 21.1 s and 12.0 s, and campaigntest 59.7 s and 3.8 s (6 %): its stub tools sleep 8 s by design, and it
waits on them. ctltest
(6 %, 2.5 s) and mcptest (22 %, 3.0 s) are the only other steps under a quarter. A make of the test-quick binaries
with nothing to rebuild takes 0.2 s, so the build is already cached by make and there is nothing to gain there.

What changed in quick.sh: the suites are ordered by their measured time, campaigntest runs in a lane beside the
pool, and every row gives its processor time. Nothing else: the same 32 suite commands with the same arguments, the
examples with the same budget and QUICK_JOBS runs at once, after the pool. The two new steps are the job-count test
and the examples' self-test, which runs in the examples row before them.

| Run | Scripts | Start, end | Load average | Steps | Steps' time | Pool of suites | Examples |
|---|---|---|---|---|---|---|---|
| base1 | af54646 | 15:58 to 16:03 | 8.9 to 8.0 | 33, all passed | 280 s | 175 s | 105 s (65 running, 13 stepped) |
| after1 | gates-2 | 16:14 to 16:21 | 7.7 to 11.3 | 34, 33 passed (quick-jobs, above) | 284 s | 164 s | 120 s (70 running, 8 stepped) |
| base2 | af54646 | 16:21 to 16:26 | 11.3 to 11.1 | 33, all passed | 306 s | 194 s | 112 s (66 running, 12 stepped) |
| after2 | gates-2 | 16:26 to 16:31 | 11.1 to 12.0 | 34, all passed | 278 s | 158 s | 120 s (67 running, 11 stepped) |

The 32 suites common to both give the same last line before and after in every pair (build/compare_steps.py, on the
first 100 characters, with times and temporary paths taken out). The pool of suites is 11 to 36 s shorter with the
lane at the same load; the examples row is 8 to 15 s longer, with the self-test and the finite reading of about 48
results in it, and with the share of examples that run to the budget, which moves with the load.

### 2026-11-07, evening: the resumed run of the gates-2 package

The package's session was cut off by a usage limit after 0bc6ed8, while its last chain of runs (build/chain2.sh)
was still going; that chain finished unrecorded. Its runs are recorded here as they came, then what reading their
tables found, and the last test-quick. Every command ran through the wave's limiter.

**(m), the second `--all-tracked` run and the examples alone, on the code of 0bc6ed8 (17:55 to 17:59, load 8.0 to
9.2, `--jobs 2 --budget 3`).** `--all-tracked`: 104 scenarios in 145 s, 13 stepped, 90 running, 1 allowed
(fuel_rod_tet.json, with its message), no FAIL and no problem in the allowlist (build/allt-second.log and .json). The
examples of examples/lab alone, started right after it: 78 in 106 s, 12 stepped, 66 running (build/allt-exonly.log
and .json). So `--all-tracked` adds 39 s of wall time at 2 at a time, what its 26 more scenarios cost when they run
to the 3 s budget (26 times 3 s over 2). The wall time the second log gives, 5187 s, includes the wait for a slot of
the limiter; the run itself printed 145 s.

**A correction of the record above: the counts of results read.** The summary line counted every result that
`labprobe --finite` read, also those holding only their header, of which it reads 0 frames and says all finite. From
the tables of the three runs that wrote one: the first `--all-tracked` run read the frames of 52 results, not 69 (15
with two frames, 37 with one), and 17 held their header alone; the second read 50 (13 and 37), not 67, with 17 header
alone; the examples alone 40 (14 and 26), not 53, with 13 header alone. The 49 and 48 of after1 and after2 counted
header-only results too, and test-quick writes no table, so the number with frames is not known for them. Every frame
read in every run was finite, so the conclusion above stands for what was read: the first frames of 50 to 52 of the
104 tracked scenarios and of 40 of the 78 examples. The others are checked only to start: at a budget of 3 s they
write no frame. examples_check.py now counts only results with at least one complete frame and gives the number of
frames read (the addition under (m), committed before its code, 84db123 and 2ec12ac). Its self-test passed with the
header-only case; three examples and two tracked scenarios gave `frames of 1 results read (2 frames), 1 of them
finite` and `frames of 0 results read (0 frames)`, fuel_rod_tet.json still allowed (build/resume-subset.log).

**The allowlist in the default run.** The default run over examples/lab named its scenarios by their stem and looked
the allowlist up by that name, which no entry (a path) can match: an entry for an example in examples/lab would have
been allowed under `--all-tracked` and FAIL in test-quick. Both runs now look an entry up by the scenario's path in
the repository, and the self-test checks the key of an examples/lab file. The one entry lies outside examples/lab, so
no outcome of any run changes.

**(r), the third pair (17:59 to 18:08).**

| Run | Scripts | Start, end | Load average | Steps | Steps' time | Pool of suites | Examples |
|---|---|---|---|---|---|---|---|
| base3 | af54646, QUICK_JOBS=2 | 17:59 to 18:04 | 9.2 to 8.7 | 33, all passed | 260 s | 155 s | 105 s (65 running, 13 stepped) |
| after3 | 0bc6ed8, `make -j2 test-quick`, QUICK_JOBS unset | 18:04 to 18:08 | 8.7 to 8.8 | 34, all passed | 254 s | 145 s | 109 s (65 running, 13 stepped) |

after3 printed `2 at a time`: quick.sh took the 2 from make's command line under GNU Make 3.81, where the scripts of
af54646 would have run 3 at a time, so criterion (o) holds end to end and not only in its test. The 32 suites common
to both gave the same last line (build/compare_steps.py: 32 the same, 0 different).

**Why 150 s stays out of reach at 2 at a time (the arithmetic of after3).** The 31 suites of the pool took 279 s of
wall time summed and 167 s of processor time, so about 140 s at 2 at a time at that load (the pool took 145 s). The
examples' 65 runs to the 3 s budget take 65 times 3 s over 2, 98 s, whatever the machine does, since the budget is
wall-clock time; with the self-test and the 13 short runs the row took 109 s. At that load the floor of the
arrangement is about 238 s, against 254 s measured. Run alone one after another (the profile above), the suites took
147 s of processor time on the efficiency cores, 74 s at two at a time if nothing else ran: with the examples' 98 s,
about 172 s is the floor at background priority even on an idle laptop (an estimate from those two measurements, not
a run). 150 s at QUICK_JOBS=2 would need a shorter budget for the examples, fewer of them in the tier, or more runs at
once; (r) allows none of these, and they are the owner's to decide. What (r) allows was measured or done: the build is
already cached by make (0.2 s with nothing to rebuild); the lane takes campaigntest's waiting out of the pool; the
order puts the long suites first, so that the tail of short ones leaves one slot idle for a few seconds at most; the
one result two steps compute identically, the full run of apophis_flyby in labrun-frames and labdiff, is a part of
two steps that took 5.3 s together alone, too little to be worth sharing state between them.

**The last test-quick, on 2ec12ac (21:30 to 21:35, load 9.6 to 10.5).** `QUICK_JOBS=2 make -j2 test-quick` through
the limiter, while the limiter's two other slots held another agent's test-quick and a long mechanics test: all 34
steps passed in 296 s (build/tq-final.log). The 32 suites common with base3 gave the same last line. The examples row
took 108 s: 64 running, 14 stepped, the frames of 40 results read (56 frames), all finite, counted the new way. Steps
that wait on files and sockets stretched under that load (labdiff 32 s for 3 s of processor time, mcptest 17 s for
under 1 s), which is why this run is 42 s longer than after3. make check's stages D and F passed on 84db123
(build/check/), with tools/maplines.py reading all 46 lengths matching, linkcheck all 1851 links resolving, and
states_check 47 families with 0 failures. docs/map/states.json is unchanged: the package adds checks of the tools and
no capability, so no family's state moves.

### 2026-11-07, late evening: the review's findings, checked one by one

A review of the package raised two major findings (one defect, reported twice) and five minor ones. Each was
reproduced before anything was changed; the additions under (m) and (o) were committed before the code (ffcc541, then
01691896 and 502812f). Every command ran through the wave's limiter.

**The self-test failed in the public tree (major).** Reproduced in the copy that `tools/release/export_public.sh`
made of 328f942 (no .release-exclude, no docs/media/research), with this worktree's labrun and labprobe:
`examples_check selftest: FAILED`, exit 1. The allowlist case refused fuel_rod_tet.json as not tracked and kept the
held-back apophis_flyby entry, and the held-back case found no problem where it expected one (build/fixchain.log).
So test-quick's examples row, `make test-examples` and `make test-scenarios` would fail there, and the nightly
test-fast, which has no `-k`, would stop at test-scenarios. The allowlist cases now run on a scratch git repository
in the self-test's folder, with its own scenarios and its own .release-exclude, once with that file and once without
it. In the copy of 01691896: `examples_check selftest: passed`, exit 0; in this tree too. test-fast now calls
test-scenarios last, after the MCP checks, so that a failure there on another platform skips nothing that ran
before the package. Reading the copy also showed that the self-test's check of result names spelt the folder of a
held-back study, one of the export's privacy patterns; it now uses two neutral paths (the export's privacy hits went
from 32 to 30; the rest are in text, below).

**The held_back mark is checked both ways** (found while rewriting the cases): an entry for a scenario that
.release-exclude keeps out, without the mark, now fails in this tree. The one real entry carries the mark; no
outcome changes.

**A malformed frame passed as running (minor, real).** Reproduced with write_lab: a NaN in frame 0 and a part of kind
99 in frame 1 gave `labprobe --finite` exit 2 and the row `running ... stopped before its result file could be read`.
labprobe now exits 3 for a frame the file indexes that does not parse, after the line of the NaN and the summary
`finite: 1 frames read before frame 1, which cannot be read`; examples_check.py fails it as running and as stepped.
A stepped example whose result holds fewer complete frames than labrun's record says, or no result file, fails; the
self-test checks a one-frame result against records of 2 (FAIL) and 1 (stepped) and a missing file (FAIL). A stepped
run that ended by itself now says so: `kernel_cantilever` (a steady solve) printed "two frames written" for its one
frame, and now prints `the run ended by itself after 1 frame`.

**The recursive case of quick_jobs_test.sh could not fail (minor, real).** The quick.sh of af54646 gives 3 for
`make -j5 outer` as it did for `make -j3 outer` (build/quickjobs-old.log, the line added tonight); the new one gives
5. quick_jobs_test.sh: 10 of 10 (build/fix-selftest.log).

**The map overstated the finite check (minor, real).** AGENTS.md, INSTALL.md and GEMS.md now say that the frames
written inside the 3 s budget are checked, about half the scenarios, and that 104 is this tree's count.

**mac-install changed its target (minor, real).** Filled from the checkout that ran it, the agent would have run the
showcase from the main checkout. mac-install now writes it for ~/Downloads/navier-work/showcase, as the tracked list
did, unless `--repo` names another checkout, and refuses a checkout without tools/showcase/queue_runner.py.
`install_runner.py mac-plist` with no argument now gives af54646's tracked file byte for byte (`cmp`), and `plutil
-lint` says OK. The refusals and the `--repo` path were checked with launchctl stubbed and the agent written to the
scratchpad; nothing was loaded, and ~/Library/LaunchAgents was not touched.

**A command of the package's report did not reproduce (minor, real).** `--only fuel_rod_tet.json wine_glass.json`
matched nothing; `--only` now takes a stem, a file name or a path, and that command gives `1 allowed, 1 running`,
exit 0.

**The runs after the fixes (22:40 to 22:48, load 7.4 to 9.7, `--jobs 2 --budget 3`).** In this tree,
`--all-tracked`: 104 scenarios in 143 s, 14 stepped, 89 running, 1 allowed, no FAIL; the frames of 52 results read
(69 frames), all finite (build/allt-review.json). In the public copy of 01691896, `--all-tracked --list` printed 80
scenarios (the 104 less five flagship showcases, crossflow_fan, the 13 records of the held-back study, the two fuel rod
trials, the two nozzle_v001 scenarios and nozzle_interactive_preview.json) and the run gave 13 stepped, 66 running, 1
FAIL, with the note that fuel_rod_tet.json's entry is skipped there (build/allt-public.json). The FAIL was
kernel_heated_ring.json, which reads MFEM's toroid-hex.mesh from build/third_party, a folder the copy lacked because
its labrun was built in this worktree; with build/third_party linked into the copy, as `make mfem` leaves it in any
macOS clone that can run the kernel, it ran (build/pub-heated-ring.log). A clone without MFEM gets `build MFEM first`,
a platform outcome, and Linux `needs macOS`.

**What is left in text.** The export's privacy check fails at af54646 already, with 19 hits (TASKS.md 6,
docs/lab/nozzle-flow.md 7, this file 3, tools/site_films_check.mjs 2, validation/propulsion/cea_reference.json 1;
build/pub-base-export.log), and finds 32 in the copy of 328f942 and 30 in that of 01691896. So this package's text adds
11: ten in this file, where the list of (m), the paths of (n) and the record of 2026-11-07 name files of the held-back
study and of the second nozzle lane, and one in T28 of TASKS.md. The criteria's text is not rewritten, and this
evening's text adds none; they are for the export before publication (docs/release/LAUNCH.md). (Superseded on
2026-11-08: the second review below removed those 11, in wording only.)

**The last test-quick, on 502812f (22:48 to 22:52, load 7.7 to 11.2).** `QUICK_JOBS=2 make -j2 test-quick` through the
limiter: all 34 steps passed in 233 s (build/tq-review.log). The 32 suites common with base3 gave the same last line
(build/compare_steps.py: 32 the same, 0 different). The examples row: 78 in 110 s, 67 running, 11 stepped, the frames
of 41 results read (56 frames), all finite, with the self-test's new cases before it. `tools/maplines.py` 46 lengths
matching, linkcheck 1851 links resolving, states_check 47 families and 0 failures, stage F PASS, after the last edits.

### 2026-11-08: the second review of the package

A second review raised four minor findings: two report one defect (the package's text named held-back work in two
public files), one says that `make test-scenarios` ran a command that was never measured, and one that the package's
report described an older head than the branch's. Each was checked before anything was changed. Every command ran
through the wave's limiter.

**Names of held-back work in public text (two findings, one defect, real).** The lines the diff from af54646 adds to
this file and to TASKS.md, scanned against tools/release/private/never-public.txt, named the folders of the held-back
study and of the second nozzle lane on eight lines here (the list of (m), two items of (n), three sentences of the
record of 2026-11-07) and on one line of T28. Those lines now describe the folders; every file name of (m)'s list is
kept, and dated amendments under (m) and (n) say that the change is in wording only (the 104 files, the rules and the
checks are unchanged; 8f3263a). The export of that commit (`REF=8f3263a2 bash tools/release/export_public.sh`, 16:27
to 16:29): privacy 19 hits, the same files and patterns as the 19 of af54646 with line numbers set aside (TASKS.md 6,
docs/lab/nozzle-flow.md 7, this file 3, tools/site_films_check.mjs 2, validation/propulsion/cea_reference.json 1;
build/pub-fix2-export.log), and left out, home paths, secrets and links PASS as at af54646. So the package adds no
hit; the 19 that predate it are still for the export before publication. This section names neither folder.

**make test-scenarios ran three at a time (real).** The target asked for `--jobs 3`, where every measurement of (m)
ran 2 at a time, and the 3 s budget is wall-clock time, so the number of runs at once moves both the time and which
scenarios reach a frame. It now asks for `--jobs 2`, the command that was measured. `make -j2 test-scenarios`
(16:24 to 16:27, load 6.9 to 11.9): the self-test passed, then 104 scenarios in 148 s, 13 stepped, 90 running, 1
allowed (fuel_rod_tet.json, with its message), no FAIL; the frames of 47 results read (61 frames), all finite; 152 s
for the target (build/scen-fix2.log). The 47 is below the 50 to 52 of the earlier runs at the same budget, at a load
that rose to 11.9 during the run: the share that writes a frame inside 3 s moves with the load. Its time at 3 at a
time, or on the node, has not been measured.

**The report did not describe the branch (real, in the report only).** The report of the resumed run gave 328f942
and nine commits; the branch held four more (ffcc541 to 17381bb), which the section above records. No file changes;
the fixer's report is written from the branch's head.

**The last test-quick, on 8f3263a (16:29 to 16:34, load 6.3 to 11.5).** `QUICK_JOBS=2 make -j2 test-quick` through
the limiter: all 34 steps passed in 277 s (build/tq-fix2.log). The 32 suites common with base3 gave the same last line
(build/compare_steps.py: 32 the same, 0 different). The examples row: 78 in 106 s, 65 running, 13 stepped, the frames
of 41 results read (56 frames), and the row passed, so all were finite. linkcheck 1851 links resolving, states_check
47 families and 0 failures, `tools/maplines.py` 46 lengths matching, stage F PASS (build/checks-fix2.log).

### 2026-11-07: a 34th step, the Python client (improve/python-client)

The package python/openphysicsai (docs/python.md) adds `pyclienttest|python3 tools/pyclienttest.py` to tools/quick.sh,
admitted by (h)'s rule: alone through the limiter at background priority it took 8.4 s at a load average of 10.4 (42
checks: P1, P3 and P4 of docs/python.md). `QUICK_JOBS=2 make -j2 test-quick` through the limiter on that branch (at
a2287390 with one line of the test's result record changed after it), load average 7.4 at the start and 9.3 at the
end, passed all 34 steps in 306 s after a build of about 70 s (mcptest 545 of 545, mcp_http_test 198, campaigntest
418 of 418, campaign_report 191 of 191 in 40 s, pyclienttest 42 of 42 in 19 s, the 78 examples in 92 s;
build/test-quick.log of that worktree). campaigntest gave 418 there both with this branch's tools and with af54646's
(a tree of af54646's tools/ linked to the same build), so its count is the build's, not the change's; the 429 above
was counted in the main checkout. The 150 s of (h) is still not met, and is not amended. The last run of the
package, at d87663e (the head with these records), load average 8.1 at the start and 10.4 at the end, passed all 34
steps in 259 s (pyclienttest 42 of 42 in 10 s; build/test-quick-final.log).

After the package's review the same day (docs/python.md, "Review corrections": job_wait on jobs of a run directory,
P1m against a stubbed load, P3a skipped without NumPy), pyclienttest was timed again alone through the limiter: 17.5 s
at a load average of 5.1 to 5.6 (45 checks), still admitted by (h)'s 30 s. It no longer needs NumPy: under
`/usr/bin/python3` 3.9.6, which has none, it passes 43 with P3a reported as skipped. `QUICK_JOBS=2 make -j2 test-quick`
through the limiter at dbb6522, load average 7.3 at the start and the end, passed all 34 steps in 263 s (mcptest 545
of 545, campaigntest 418 of 418, campaign_report 191 of 191 in 58 s, pyclienttest 45 of 45 in 17 s, the 78 examples
in 89 s; build/test-quick-fix.log of that worktree). The 150 s of (h) is still not met, and is not amended.

After the package's second review (2026-11-08, docs/python.md, "Second review corrections": job_wait stops on any
state but queued and running, P1k3), pyclienttest took 17.8 s alone through the limiter at a load average of 9 to 10
(47 checks), still admitted by (h)'s 30 s. `QUICK_JOBS=2 make -j2 test-quick` through the limiter at d8aad8b, load
average 9.0 at the start and 7.6 at the end, passed all 34 steps in 244 s after the build (mcptest 545 of 545,
campaigntest 418 of 418, campaign_report 191 of 191 in 50 s, pyclienttest 47 of 47 in 19 s, the 78 examples in 89 s;
build/test-quick-fix2.log of that worktree). The 150 s of (h) is still not met, and is not amended.

### 2026-11-08: the merged tree of the third wave (improve/wave3-int)

The nine packages of the wave, merged into improve/wave3-int from app/integrated at af54646 in this order:
lpbf-followups, lpbf-lumped-thermal, mcp-compact-schemas, mcp-agent-tools, kernel-portable-solver, adjoint-sensitivity,
fff-thermal-ir, gates-2, python-client. Every run below was on the development Mac through the wave's limiter, at
background priority; the logs are build/w3_*.log of that worktree.

- `make -j2 headless`: built in 3 min 19 s with no compiler warning.
- `QUICK_JOBS=2 make -j2 test-quick`, load average 6.4 at the start and 6.3 at the end: all 37 steps passed in 270 s
  after the build, 274 s in all. Each of four packages had added a row and counted 34 steps on its own tree; with the
  33 of af54646 they make 37: `mechtest --lpbf-thermal` (23 of 23 in 11 s), `mcplabtest` (52 of 52 in 25 s),
  `quick-jobs` (10 of 10) and `pyclienttest` (47 of 47 in 17 s). The order by time of criterion (r) is kept, the three
  rows of the other packages are placed in it by their own test-quick times (tools/quick.sh says so), and
  campaign_report appears once, where (r) put it. Other counts: mechtest `--lpbf-process` 38, lpbfresultstest 41,
  mcptest 590, mcp_http_test 200, opstest 408, ctltest 50, campaigntest 434 (I4 needs build/base, which this tree does
  not hold), campaign_report 219 in 91 s (C9's 120 s held), the 78 examples in 106 s (64 running, 14 stepped, the
  frames of 41 results finite). The 150 s of (h) is still not met.
- The LPBF lane: the full `tools/lpbfflow.py` with `LPBFFLOW_SLOW=4` and a record, 942 passed, 0 failed, in 8 min 53 s;
  its `--compare` against the last record of the lpbf-lumped-thermal package gives 77 of 77 jobs identical apart from
  wall-clock timings, and against the last record of lpbf-followups 73 of 73, the four thermal builds only in the new
  record. `./build/mechtest --printing`: 172 passed, 0 failed, in 19 min 12 s, every line equal to the
  lpbf-lumped-thermal package's run apart from seconds. `tools/matcheck.py --selftest`: 4 of 4 broken copies caught.
- The MCP lane: `tools/schemaverdicts.py --grammar-may-differ` with the six request logs of the compact-schemas package:
  besides `served`, the grammar differs from af54646 in seven operations (analysis_run, results_query and
  results_render from adjoint-sensitivity; lpbf_build_run and its three siblings from the LPBF lane), and each of the
  1 163 distinct recorded requests gets the same verdict and message from the server on af54646's schema files and on
  the merged ones, none narrowed. `tools/mcpsizes.py --full`: the design profile 212 593 characters of tools/list,
  188 211 shown to a model, 1 789 under P1's 190 000 (campaigntest passes); the default 311 546 and 278 532 (80 tools),
  `--lab` 361 115 and 317 416 (106 tools), `--lean` 57 397 and 43 892 (33 tools); with `--full-schemas` 252 814,
  384 130 and 433 699, so that compact schemas still serve 40 221, 72 584 and 72 584 characters fewer than the full
  ones on the same tree. The growth since the compact-schemas package comes from analysis_run, results_query and
  results_render (the shape sensitivity), the lpbf tools (sections 22 and 23 of lpbf-build.md), the nozzle chain by
  reference and campaign_report. `bash tools/check.sh e` passed. `tools/design/sweeptest.py --no-cad` failed (f2) once,
  1 evaluation in 1.3 s where a 1 s budget must allow at least 3 of a 0.1 s stub, while lpbfflow and mechtest
  `--printing` ran beside it at a load of 6 to 8, and passed every check when run again at a load of 3 to 5 (f2: 3 in
  1.1 s); sweep.py and sweeptest.py are the mcp-agent-tools package's files unchanged.
- The kernel: `./build/kerneltest` on Accelerate passed in 233 s, its 25 verdicts those of the package's review run
  (K14's rms 2.509e-06); K14 with `OPENPHYSICS_SPARSE=builtin` refused by name before its mesh; `./build/spdirecttest`
  passed; `tools/spdirect_noaccel.py` 5 of 5; `tools/kernel_backends.py --only kernel_cantilever kernel_fuel_rod
  kernel_ball_on_block` passed (S4 and S5; S6 needs a base build, not run here).
- The shape sensitivity: `./build/shapesenstest` 105 passed, 0 failed, in 121 s. femtest, ctltest and tettest print
  what af54646's print apart from timings and paths (the masks of the package's S8), opstest apart from its total (408
  against 402, compact schemas' K3a), and resultstest's 90 of 90 lines equal the package's.
- The FFF thermal record: `python3 tools/g20_fff_thermal.py selftest` 22 passed, 0 failed.
- The gates: `make -j2 test-scenarios` passed (104 tracked scenarios in 146 s, 1 allowed, 90 running, 13 stepped, the
  frames of 47 results finite). `tools/maplines.py` found five lengths wrong on the merged tree (solid.h, topopt.h,
  mtrain.h, mgearpair.h and amg.h, in rows whose conflict was resolved on the other side), and `--fix` set them; 48
  lengths match. `bash tools/check.sh f` passed. `tools/release/export_public.sh` of the merged commit: left out, home
  paths, secrets and links pass; privacy 19 hits, the same files and patterns as af54646's 19.
- The Python client: `tools/pyclienttest.py --fake-only` 36 passed; under `/usr/bin/python3` 3.9.6 45 passed and 1
  skipped (P3a, no NumPy); `--fake-only --ports af54646` 44 passed.
- `tools/linkcheck.py`: every link resolves and every page is reachable. `tools/states_check.py`: 50 families, 0
  failures; its self-test passed.

### Waiting for the node or for Linux

- `make test-scenarios` and `examples_check.py --all-tracked` on Linux: the platform rules for the kernel and Metal
  scenarios. The public tree's side (no .release-exclude, the held-back entry skipped) was run on this Mac, in the
  copy export_public.sh makes, on 2026-11-07 late evening (above).
- tools/quick_jobs_test.sh under GNU make 4.2 and later (Linux), where MAKEFLAGS carries `-jN` itself. Run only with
  the Mac's 3.81.
- `make test-propulsion` on Linux (the node or CI). test-fast runs it every night on Linux since this package, and its
  ten tests have passed only on this Mac (criterion (i)).
- LeakSanitizer: stage B with `detect_leaks=1` needs Linux; macOS arm64 does not support it.
- A fair timing of test-quick against the 150 s of (h), on an unloaded machine or the node; every Mac run of this
  package was at a load average of 6 to 16 from the wave's other agents.
- The time of `make test-printing` on Linux after (g).
- `mechtest --support-failure` on Linux (supports.md section 6): F1 to F3 and F5 have run only on this Mac, and the
  full mechtest of the nightly test-fast now runs them.
- `tools/mcplabtest.py` and `campaign_report` on Linux (package mcp-agent-tools): both ran only on this Mac. CI's
  `make test` on Linux now runs mcplabtest.py, so a pull request will be its first Linux run; the whole of `make test`
  was not run for that package (the long tier, for the node or CI).
- The merged tree of the third wave (improve/wave3-int) on Linux: `make headless`, `make test` and `make test-fast`,
  which now also run spdirecttest, shapesenstest, mcplabtest and test-scenarios; and S7 of docs/lab/kernel.md, the
  kernel built with `make PHYSICS_KERNEL=1`. None of it has run off this Mac.
