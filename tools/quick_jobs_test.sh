#!/usr/bin/env bash
# quick_jobs_test.sh - tools/quick.sh finds the number of suites at a time that make was asked for, with the make this
# machine has (docs/release/GATES.md criterion (o)).
#
# GNU Make 3.81, the Mac's make, gives a recipe MAKEFLAGS "--jobserver-fds=3,4 -j" for make -j2, make -j 5 and
# make --jobs=4 alike, with no number, so quick.sh used 3 suites at a time whatever -j said. Each case below runs
# `quick.sh --print-jobs` from the recipe of a scratch Makefile through the real make, with the caller's MAKEFLAGS,
# MFLAGS, MAKELEVEL and QUICK_JOBS cleared first (this test itself runs inside make test-quick, often with QUICK_JOBS
# set), and compares the number printed.
#
#   bash tools/quick_jobs_test.sh      exit 0 when every case gives its number, 1 otherwise
set -u
cd "$(dirname "$0")/.." || exit 1
Q="$PWD/tools/quick.sh"
command -v make > /dev/null || { echo "quick_jobs_test: no make on PATH"; exit 1; }
W=$(mktemp -d "${TMPDIR:-/tmp}/openphysics-quickjobs-XXXXXX") || exit 1
trap 'rm -rf "$W"' EXIT
# recipes start with a tab
printf 'all:\n\t@bash "%s" --print-jobs\nouter:\n\t@$(MAKE) -s --no-print-directory -f "%s/Makefile" inner\ninner:\n\t@bash "%s" --print-jobs\n' \
    "$Q" "$W" "$Q" > "$W/Makefile"

pass=0 fail=0
case_() {  # NAME WANT COMMAND...
    local name=$1 want=$2 got
    shift 2
    got=$(cd "$W" && env -u MAKEFLAGS -u MFLAGS -u MAKELEVEL -u QUICK_JOBS "$@" 2>&1 | tail -n 1)
    if [ "$got" = "$want" ]; then
        pass=$((pass + 1)); printf 'PASS  %-34s %s\n' "$name" "$got"
    else
        fail=$((fail + 1)); printf 'FAIL  %-34s got %s, want %s\n' "$name" "$got" "$want"
    fi
}
case_ "make -j2"                    2 make -s -j2 all
case_ "make -j 5"                   5 make -s -j 5 all
case_ "make --jobs=4"               4 make -s --jobs=4 all
case_ "make --jobs 6"               6 make -s --jobs 6 all
case_ "make -kj7"                   7 make -s -kj7 all
case_ "make (no -j)"                3 make -s all
case_ "make -j (no limit)"          3 make -s -j all
case_ "QUICK_JOBS=1 make -j4"       1 env QUICK_JOBS=1 make -s -j4 all
# the recursive case asks for a number other than the fallback 3, so that a walk stopping at the inner make shows
case_ "make -j5 outer, \$(MAKE) inner" 5 make -s -j5 outer
case_ "MAKEFLAGS of make 4.2, no make" 8 env "MAKEFLAGS= -j8 --jobserver-auth=3,4" bash "$Q" --print-jobs
echo "quick_jobs_test: $pass passed, $fail failed ($(make --version 2>/dev/null | head -n 1))"
[ "$fail" -eq 0 ]
