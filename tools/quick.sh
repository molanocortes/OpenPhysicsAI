#!/usr/bin/env bash
# quick.sh - make test-quick: the tier a session can afford after every step, a few minutes on three cores.
#
# It runs only suites that finish in seconds, with PASS or FAIL, the seconds and the suite's own last line for each:
#
#   core, json, units, sha, zlib   build/coretest                 the strict JSON library, units, hashing, PNG/zlib
#   surface, mesh                  build/surftest, build/meshtest
#   fem                            build/femtest, thermtest, orchtest, evaltest   (small closed-form and benchmark cases)
#   ctl, ops, materials            build/opstest, build/ctltest, tools/matcheck.py
#   mech                           build/mechtest --orthotropic   (the printed-material elements and strength criteria)
#   metal printing                 build/mechtest --lpbf-process (V13 to V17, V18a to V18d, V19a to V19c, V19e, V22c) and
#                                  --compensate (the STL morph of lpbf_compensate), build/breaktest (the break
#                                  estimate, B1 to B6), --lpbf-thermal (the build's layer-lumped thermal history, V23a
#                                  to V23e and V23h of lpbf-build.md section 23)
#   labio and lab views            build/labtest, labscenetest, labxrtest, labvoltest, labwatertest
#   lab solvers, smallest cases    build/poissontest, orbtest, heat3dtest
#   render                         build/rendertest and tools/pngcheck.py on its pictures
#   mcp                            tools/mcptest.py (the protocol an AI client uses) and tools/mcp_http_test.py
#   labrun --frames                the start-check mode of tools/labrun.c, against an orbit scenario of 91 frames
#   labdiff                        tools/labdiff.c: a result against itself, and against one of another shape
#   examples                       tools/examples_check.py: every example in examples/lab is accepted and starts, and the
#                                  frames it writes hold no NaN or infinity (build/labprobe --finite); its --selftest first
#   lpbf results                   build/lpbfresultstest (the strain library, element tensors, principal stresses, distortion)
#   nozzle wall loads              tools/nozzleflowtest.py quick (the proof scale of nozzle_wall_loads, W1 to W4)
#   states registry                tools/states_check.py and its --selftest (docs/map/states.json against PHYSICS.md)
#   campaign                       tools/campaigntest.py (the MCP campaign recorder) and tools/campaigntest_report.py (a
#                                  recorded campaign through openphysics-mcp, its report, dossier and check; about 30 s)
#   mcp lab tools                  tools/mcplabtest.py (the tools no other test called: the lab's, approve, setup_confirm,
#                                  mech_component_remove, nozzle_design against build/propulsion; the nozzle chain by
#                                  name on a stub flow; a compensation job's picture)
#   quick-jobs                     tools/quick_jobs_test.sh: this script finds make's -j with the make of this machine
#   python client                  tools/pyclienttest.py (docs/python.md P1, P3, P4: the package python/openphysicsai on
#                                  a scripted server and a cantilever through the built engine, stdio and HTTP)
#
# How the steps share the machine (docs/release/GATES.md criterion (r), 2026-11-07). QUICK_JOBS steps compute at once,
# taken from the list below longest first, and the examples run after them with the same number of runs at once,
# because their budget is wall-clock time. One step runs in a lane of its own beside them: campaigntest, which spends
# most of its time waiting for the stub tools it starts (they sleep 8 s by design): alone at background priority it took
# 59.7 s of wall time and 3.8 s of processor time (6 %). That is the rule: a step whose processor time is under a
# quarter of its wall time, measured alone, may wait beside the pool. mcptest (22 %, 3.0 s) and ctltest (6 %, 2.5 s)
# also meet it but stay in the pool, since they would save 3 s each and ctltest's framing checks are timed.
# QUICK_LANE=0 runs every step in the pool as before. Each row also gives the step's processor time (user and system,
# its children included), so that the rule can be checked on any run.
#
# Criteria for the two checks of the tools this tier adds, written 2026-10-29 before their first run:
#   labrun --frames 2 on examples/lab/apophis_flyby.json exits 0 and its record says frames 2 and
#   "stopped_at_frame_limit":true, its result file holds exactly 2 frames; the same scenario without the option holds
#   more than 2 frames (the record says 91) and does not carry the flag.
#   labdiff of that full result against itself exits 0 and says largest_relative_difference 0 over 91 frames; against
#   examples/lab/apophis_2029.json's result (61 frames) it exits 1 and names the frame count.
#
# Rows admitted on 2026-11-04 by their time alone on the development laptop at background priority (taskpolicy -b
# nice -n 19, load average 10 to 13 from other sessions), at 30 s or less (docs/release/GATES.md criterion (h)):
# breaktest 3.9 s, mechtest --compensate 0.4 s, mechtest --lpbf-process 12.9 s, nozzleflowtest.py quick 1.5 s.
# Admitted on 2026-11-08 the same way (the lpbf-lumped-thermal package, load average 3.9): mechtest --lpbf-thermal 11.0 s.
# Not admitted, measured the same way: tettest 223.8 s and printstrengthtest 894.1 s. They stay in make test and
# test-fast (tettest) and in test-print-fast (printstrengthtest).
# Admitted on 2026-11-08 the same way (GATES.md, "Every MCP tool exercised", T): mcplabtest.py 27.5 s at a load average
# of 8, 22.0 s at 5 to 6; it is in make test too.
# Admitted on 2026-11-07 the same way (docs/python.md): pyclienttest.py 8.4 s alone through the limiter at a load
# average of 10.4 (42 checks), 18.7 s as a row of test-quick two at a time at a load of 7 to 9. Timed again after the
# review's fixes the same day (job_wait's pacing, P1m against a stubbed load): 17.5 s alone at a load of 5.1 to 5.6
# (45 checks), still within the 30 s. It does not need NumPy: without it P3a is reported as skipped. After the second
# review (2026-11-08, P1k3): 17.8 s alone at a load of 9 to 10 (47 checks).
#
# What this tier does not do: it does not run the slow suites (make test-fast, which took 4 h 34 min on 2026-10-22; make
# test, the engineering workflows; make test-lab-validation), the physics flow scripts, or doctor. A pass here means the
# core builds, the contracts hold and every example starts; it does not mean the physics is validated.
#
#   bash tools/quick.sh            (make test-quick builds what it needs first, so that its -j applies to the build)
#   QUICK_JOBS=2 bash tools/quick.sh   suites at a time (default: the -j of make, else 3; see quick_jobs below)
#   bash tools/quick.sh --print-jobs   the number of suites at a time this call would use
# Exit 1 when any step fails, 0 when all pass.
set -u
cd "$(dirname "$0")/.." || exit 1

# The number of suites at a time (docs/release/GATES.md criterion (o)): QUICK_JOBS when set; else the N of a -jN in
# MAKEFLAGS (GNU make 4.2 and later); else the job count on the command line of the nearest make among this script's
# ancestor processes, because GNU Make 3.81 (the Mac's), 4.0 and 4.1 give a recipe MAKEFLAGS "--jobserver-fds=3,4 -j"
# with no number. A make without -j is passed over only when MAKEFLAGS shows a job server (a recursive make). Else 3,
# and -j with no number (no limit) gives 3 too. tools/quick_jobs_test.sh checks every case through the real make.
make_j() {  # the -j of one make command line, given as its words after the program: a number, "nolimit" or nothing
    local a=("$@") i w next rest
    for ((i = 0; i < ${#a[@]}; i++)); do
        w=${a[$i]}; next=${a[$((i + 1))]:-}
        case "$w" in
            --jobs=*) echo "${w#--jobs=}"; return ;;
            --jobs) case "$next" in ''|*[!0-9]*) echo nolimit ;; *) echo "$next" ;; esac; return ;;
            --*) continue ;;
        esac
        # a word of one-letter flags (-j2, -kj7, -j): the letters before j take no argument, and j takes the rest of
        # the word, or the next word when that is a number
        case "${w%%j*}" in -|-[BbdeiknpqrRsStvw]|-[BbdeiknpqrRsStvw][BbdeiknpqrRsStvw]) ;; *) continue ;; esac
        [ "$w" != "${w%%j*}" ] || continue
        rest=${w#*j}
        case "$rest" in
            '') case "$next" in ''|*[!0-9]*) echo nolimit ;; *) echo "$next" ;; esac; return ;;
            *[!0-9]*) ;;
            *) echo "$rest"; return ;;
        esac
    done
}
quick_jobs() {
    local j pid args words
    if [ -n "${QUICK_JOBS:-}" ]; then echo "$QUICK_JOBS"; return; fi
    j=$(printf '%s' " ${MAKEFLAGS:-} " | sed -n -E 's/.* -?j([0-9]+).*/\1/p')
    if [ -n "$j" ]; then echo "$j"; return; fi
    pid=$$
    for _ in 1 2 3 4 5 6 7 8 9 10 11 12; do
        pid=$(ps -o ppid= -p "$pid" 2>/dev/null | tr -d ' ')
        case "$pid" in ''|0|1) break ;; esac
        args=$(ps -ww -o args= -p "$pid" 2>/dev/null) || break
        set -f; read -r -a words <<< "$args"; set +f
        [ "${#words[@]}" -gt 0 ] || continue
        case "${words[0]##*/}" in make|gmake|gnumake) ;; *) continue ;; esac
        j=$(make_j "${words[@]:1}")
        case "$j" in nolimit) echo 3; return ;; '') ;; *) echo "$j"; return ;; esac
        case " ${MAKEFLAGS:-} " in *jobserver*) continue ;; esac
        break
    done
    echo 3
}
if [ "${1:-}" = "--print-jobs" ]; then
    quick_jobs
    exit 0
fi

if [ "${1:-}" = "--labrun-frames" ]; then
    S=examples/lab/apophis_flyby.json
    W=$(mktemp -d "${TMPDIR:-/tmp}/openphysics-quick-lr-XXXXXX"); trap 'rm -rf "$W"' EXIT
    cut_rec=$(./build/labrun "$S" "$W/cut.lab" --quiet --frames 2) || { echo "labrun --frames 2 failed"; exit 1; }
    full_rec=$(./build/labrun "$S" "$W/full.lab" --quiet) || { echo "labrun failed"; exit 1; }
    python3 - "$cut_rec" "$full_rec" "$W/cut.lab" "$W/full.lab" <<'PY'
import json, re, subprocess, sys
cut, full = json.loads(sys.argv[1]), json.loads(sys.argv[2])
def frames(path):
    out = subprocess.run(["./build/labdiff", path, path], capture_output=True, text=True).stdout  # its last line counts the frames
    m = re.search(r'"frames":(\d+)', out)
    return int(m.group(1)) if m else -1
ok = (cut["frames"] == 2 and cut.get("stopped_at_frame_limit") is True and frames(sys.argv[3]) == 2
      and full["frames"] > 2 and "stopped_at_frame_limit" not in full and frames(sys.argv[4]) == full["frames"])
print("--frames 2: %d frames in the record, %d in the file, flag %s; without: %d frames in the record, %d in the file"
      % (cut["frames"], frames(sys.argv[3]), cut.get("stopped_at_frame_limit"), full["frames"], frames(sys.argv[4])))
sys.exit(0 if ok else 1)
PY
    exit $?
fi

if [ "${1:-}" = "--labdiff" ]; then
    W=$(mktemp -d "${TMPDIR:-/tmp}/openphysics-quick-ld-XXXXXX"); trap 'rm -rf "$W"' EXIT
    ./build/labrun examples/lab/apophis_flyby.json "$W/a.lab" --quiet > /dev/null || exit 1
    ./build/labrun examples/lab/apophis_2029.json "$W/b.lab" --quiet > /dev/null || exit 1
    same=$(./build/labdiff "$W/a.lab" "$W/a.lab" | tail -n 1)
    other=$(./build/labdiff "$W/a.lab" "$W/b.lab" 2>&1); rc_other=$?
    echo "against itself: $same; against another shape: exit $rc_other, $(printf '%s' "$other" | tail -n 1)"
    [ "$same" = '{"frames":91,"fields":3,"largest_relative_difference":0}' ] && [ "$rc_other" -eq 1 ] \
        && printf '%s' "$other" | grep -q "91 frames against 61" && exit 0
    exit 1
fi

J=$(quick_jobs)
T=$(mktemp -d "${TMPDIR:-/tmp}/openphysics-quick-XXXXXX") || exit 1
trap 'rm -rf "$T"' EXIT
export T
start_all=$(date +%s)

# the suites: "name|command", the longest first so that the last ones fill the gaps (the order of their times in
# QUICK_JOBS=2 runs of 2026-11-07 at background priority; mechtest-lpbf-thermal, mcplabtest and pyclienttest, from
# packages merged beside that one, placed on improve/wave3-int by their own test-quick times, 13 s, 21 to 26 s and 19 s)
cat > "$T/suites.txt" <<'EOF'
orchtest|./build/orchtest
campaign_report|python3 tools/campaigntest_report.py
heat3dtest|./build/heat3dtest
thermtest|./build/thermtest
mcplabtest|python3 tools/mcplabtest.py
mechtest-lpbf-process|./build/mechtest --lpbf-process
pyclienttest|python3 tools/pyclienttest.py
labxrtest|./build/labxrtest
mechtest-lpbf-thermal|./build/mechtest --lpbf-thermal
poissontest|./build/poissontest
femtest|./build/femtest
meshtest|./build/meshtest
orbtest|./build/orbtest
labdiff|bash tools/quick.sh --labdiff
rendertest|./build/rendertest $T/render_out && python3 tools/pngcheck.py $T/render_out
mcptest|python3 tools/mcptest.py
breaktest|./build/breaktest
mcp_http_test|python3 tools/mcp_http_test.py
ctltest|./build/ctltest
opstest|./build/opstest
labrun-frames|bash tools/quick.sh --labrun-frames
mechtest-orthotropic|./build/mechtest --orthotropic
labvoltest|./build/labvoltest
labwatertest|./build/labwatertest
coretest|./build/coretest
surftest|./build/surftest
evaltest|./build/evaltest
labtest|./build/labtest
labscenetest|./build/labscenetest
matcheck|python3 tools/matcheck.py
lpbfresultstest|./build/lpbfresultstest
mechtest-compensate|./build/mechtest --compensate
nozzleflowtest-quick|python3 tools/nozzleflowtest.py quick
states_check|python3 tools/states_check.py && python3 tools/states_check.py --selftest
quick-jobs|bash tools/quick_jobs_test.sh
campaigntest|python3 tools/campaigntest.py
EOF
# the steps that wait beside the pool (see the header); QUICK_LANE=0 puts them back into it
LANE="campaigntest"

# one suite: runs it with its output in a log, writes "PASS|FAIL seconds cpu-seconds" beside it
run_one() {
    local name=${1%%|*} cmd=${1#*|} s r cpu TIMEFORMAT='%U %S'
    s=$(date +%s)
    if { time bash -c "$cmd" > "$T/$name.log" 2>&1; } 2> "$T/$name.cpu"; then r=PASS; else r=FAIL; fi
    cpu=$(awk '{printf "%d", $1 + $2 + 0.5}' "$T/$name.cpu" 2>/dev/null)
    echo "$r $(( $(date +%s) - s )) ${cpu:-0}" > "$T/$name.res"
}
export -f run_one

fails=0
if [ "${QUICK_LANE:-1}" = 0 ]; then LANE=""; fi
if [ -n "$LANE" ]; then
    lane_re="^($(printf '%s' "$LANE" | tr ' ' '|'))[|]"
    grep -E "$lane_re" "$T/suites.txt" > "$T/lane.txt"
    grep -vE "$lane_re" "$T/suites.txt" > "$T/pool.txt"
else
    : > "$T/lane.txt"
    cp "$T/suites.txt" "$T/pool.txt"
fi
echo "make test-quick: OpenPhysicsAI's session tier on $(uname -s) $(uname -m), $J at a time${LANE:+, $LANE waiting beside them}"
( while IFS= read -r line; do run_one "$line"; done < "$T/lane.txt" ) &
lane_pid=$!
tr '\n' '\0' < "$T/pool.txt" | xargs -0 -n 1 -P "$J" bash -c 'run_one "$0"'

# the examples after the pool, QUICK_JOBS runs at once, because their budget is wall-clock time and must not compete
# with more computing steps than that (the lane may still be waiting beside them); the self-test of the finite check first
run_one "examples|python3 tools/examples_check.py --selftest && python3 tools/examples_check.py --jobs $J --budget 3"
wait "$lane_pid"

while IFS='|' read -r name cmd; do
    read -r r secs cpu < "$T/$name.res" 2>/dev/null || { r=FAIL; secs=0; cpu=0; }
    detail=$(tail -n 1 "$T/$name.log" 2>/dev/null | cut -c1-100)
    printf '%s  %-22s %4d s %4d cpu  %s\n' "$r" "$name" "$secs" "${cpu:-0}" "$detail"
    if [ "$r" = FAIL ]; then
        fails=$((fails + 1))
        if [ "$name" = examples ]; then grep "FAIL" "$T/$name.log" | head -n 12; else tail -n 8 "$T/$name.log"; fi | sed 's/^/        /'
    fi
done < <(cat "$T/suites.txt"; echo "examples|")

total=$(( $(date +%s) - start_all ))
n=$(( $(wc -l < "$T/suites.txt") + 1 ))
if [ "$fails" -eq 0 ]; then
    echo "test-quick: all $n steps passed in $total s (the suites and the examples, after the build)"
    exit 0
fi
echo "test-quick: $fails of $n steps FAILED, $total s"
exit 1
