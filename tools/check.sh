#!/usr/bin/env bash
# check.sh - the quality gate. One command, eight stages, a table at the end, non-zero exit when something is wrong.
#
#     make check            # or: bash tools/check.sh
#     bash tools/check.sh d e f g      # only the cheap stages, by letter (a to h, upper or lower case)
#     bash tools/check.sh b --selftest # stage B on its planted defects only: must report exactly 2 and FAIL
#
# Stages
#   A  every C translation unit the build compiles, and tools/*.c, compiled with the flags the Makefile gives it and
#      again without its -Wno- suppressions, warnings counted per file; the C++ files where their headers exist
#   B  the headless core rebuilt with -fsanitize=address,undefined into build/asan, each suite linked as its own rule
#      links it and run under the sanitizers (CHECK_SUITES: unset or quick, all, or a list of suite names)
#   C  make test (the project's own suite: 13 C suites, 8 Python workflows, openphysics-ctl doctor)
#   D  tools/linkcheck.py (dead links, reachability from AGENTS.md, undescribed modules), the flag boards
#      (tools/flags.py board --check: every drawn board, card and front-page table agrees with the attempts) and the
#      lengths docs/map/PHYSICS.md states for the files it links (tools/maplines.py, GATES.md criterion (p))
#   E  every operation of both schemas and every local MCP tool is exercised by a test
#   F  no tracked file carries an absolute home path
#   G  no commit message on this branch carries AI attribution
#   H  tools/matcheck.py: the materials library carries a source on every value a record claims
#
# Every list of files, suites and flags comes from the build itself: `make -s print-VAR` (the Makefile's print-%
# target) and make's own database (`make -pq`) and commands (`make -n -B`), never from a copy kept here or a grep of
# the Makefile's text (docs/release/GATES.md, criterion (a)).
#
# Each stage reports its wall time and the peak resident memory of its largest process. A stage that cannot run on
# this machine says so and is marked UNAVAILABLE; nothing is skipped silently.
#
# Exit: 0 when every stage passed, 1 when any stage failed. WARN and UNAVAILABLE do not fail the gate but are printed.
# Logs: build/check/stage_<letter>.log (full output of every stage, kept after the run).
#
# Environment: JOBS (compiles at a time, default 3), CHECK_SUITES (stage B's suites: unset or "quick" for the suites of
# the quick tier, run as it runs them; "all" for every C suite, run as test-fast runs them, and mechtest in every mode;
# or names separated by spaces or commas, mechtest in every mode), SUITE_TIMEOUT (seconds per suite
# run, default 600), CHECK_CLEAN=1 (rebuild every sanitized object), CHECK_KEEP=1 (keep the sanitized binaries of an
# "all" run, which are otherwise removed with their .dSYM after their run to spare the disk), CHECK_RUN_DIR (where stage B writes its
# binaries and logs, default build/asan; the sanitized objects stay in build/asan/obj), CHECK_FROM (with
# CHECK_SUITES=all: start at this suite of the list, to resume a run that stopped; the log names the suites it leaves out).

set -u
cd "$(dirname "$0")/.." || exit 1
SELF="tools/check.sh"
LOGDIR="build/check"
CC=${CC:-clang}
JOBS=${JOBS:-3}          # fanless 8 GB M2: three compiles at a time, one heavy stage at a time
SUITE_TIMEOUT=${SUITE_TIMEOUT:-600}
# the Makefile's probe: -mcpu=native where clang takes it (Apple silicon), else -march=native (x86-64); none with PORTABLE=1
if [ "${PORTABLE:-}" = 1 ]; then CPUFLAG=""
elif $CC -mcpu=native -E -x c /dev/null >/dev/null 2>&1; then CPUFLAG=-mcpu=native
elif $CC -march=native -E -x c /dev/null >/dev/null 2>&1; then CPUFLAG=-march=native
else CPUFLAG=""; fi
# the Makefile builds with -D_GNU_SOURCE on Linux (usleep, M_PI and the like under -std=c11); the stages do the same
PLATFORM_DEFS=""; [ "$(uname -s)" = Linux ] && PLATFORM_DEFS="-D_GNU_SOURCE"
export CC JOBS SUITE_TIMEOUT CPUFLAG PLATFORM_DEFS LOGDIR
export PYTHONUNBUFFERED=1   # the stages written in Python show their progress in the log as they go

# exit codes a stage may return
PASS=0; FAIL=1; WARN=2; UNAVAIL=3

# ---------------------------------------------------------------- helpers

hr() { printf '%s\n' "----------------------------------------------------------------------"; }

# The build's own lists, rules and commands, for stages A and B (Python, prepended to each stage's program).
#   var(NAME)        the value of a make variable, through the Makefile's print-% target
#   database()       {target: [prerequisites]} of every explicit rule in make's database (make -pq)
#   commands(T)      [(compiler, [sources], [compile flags], target or None)] of every compiler line `make -n -B T...`
#                    prints, the flags with the output, dependency, link and library options taken out
BUILD_PY=$(cat <<'PY'
import json, os, re, shlex, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

def make(*args):
    env = dict(os.environ)
    env.pop("MAKEFLAGS", None); env.pop("MFLAGS", None); env.pop("MAKELEVEL", None)
    return subprocess.run(["make", "--no-print-directory", *args], capture_output=True, text=True, env=env)

def var(name):
    return make("-s", "print-" + name).stdout.split()

def database():
    rules, in_files = {}, False
    for line in make("-pq").stdout.splitlines():
        if line.startswith("# Files"):
            in_files = True
            continue
        if line.startswith(("# VPATH", "# Finished Make data base")):
            in_files = False
        if not in_files or not line or line[0] in "#\t ":
            continue
        m = re.match(r"^([^:=]+?):(?![=:])\s*(.*)$", line)
        if not m or "%" in m.group(1):
            continue
        for t in m.group(1).split():
            ps = rules.setdefault(t, [])
            for p in m.group(2).split("|")[0].split():
                if p not in ps:
                    ps.append(p)
    return rules

COMPILERS = {"clang", "clang++", "cc", "c++", "gcc", "g++"}
SRC_EXT = (".c", ".cpp", ".m", ".mm")
PAIR_KEEP = {"-include", "-I", "-isystem", "-iquote", "-D", "-U", "-arch"}
PAIR_DROP = {"-o", "-framework", "-Xlinker", "-L", "-MF", "-MT", "-MQ", "-install_name"}
DROP = {"-c", "-MMD", "-MP", "-MD", "-dynamiclib", "-shared"}

def parse_command(line):
    try:
        tok = shlex.split(line)
    except ValueError:
        return None
    if not tok or os.path.basename(tok[0]) not in COMPILERS:
        return None
    srcs = [t for t in tok[1:] if t.endswith(SRC_EXT) and not t.startswith("-") and os.path.isfile(t)]
    if not srcs:
        return None
    flags, libs, out, i = [], [], None, 1
    while i < len(tok):
        t = tok[i]
        if t in PAIR_KEEP and i + 1 < len(tok):
            flags += [t, tok[i + 1]]; i += 2; continue
        if t == "-o" and i + 1 < len(tok):
            out = tok[i + 1]; i += 2; continue
        if t == "-framework" and i + 1 < len(tok):
            libs += [t, tok[i + 1]]; i += 2; continue
        if t in PAIR_DROP:
            i += 2; continue
        if t.startswith(("-l", "-L")) or t.endswith((".a", ".dylib")):
            libs.append(t); i += 1; continue
        if t in DROP or t.startswith("-Wl,"):
            i += 1; continue
        if t.startswith("-"):
            flags.append(t)
        i += 1
    return os.path.basename(tok[0]), srcs, flags, out, libs

def commands(targets):
    got = []
    for k in range(0, len(targets), 400):
        for line in make("-n", "-B", "-k", *targets[k:k + 400]).stdout.splitlines():
            c = parse_command(line)
            if c:
                got.append(c)
    return got

WARN_RE = re.compile(r"warning:")
ERR_RE = re.compile(r"error:")
PY
)

# ---------------------------------------------------------------- A: compiler warnings

stage_a() {
  { printf '%s\n' "$BUILD_PY"; cat <<'PY'
JOBS = int(os.environ.get("JOBS", "3"))
LOG = Path(os.environ.get("LOGDIR", "build/check")) / "warn"
LOG.mkdir(parents=True, exist_ok=True)
for p in LOG.glob("*.log"):
    p.unlink()
db = database()
src_re = re.compile(r"^(src|tools)/.+\.(c|cpp|m|mm)$")
targets = sorted({t for t, ps in db.items() if any(src_re.match(p) for p in ps) and not t.startswith("build/third_party")})
targets += var("CORE_OBJ") + var("OBJ")
# the headers the build generates before it compiles (the lab's backend switch, the app's commit), by their own rules
gen_h = sorted({p for t in targets for p in db.get(t, []) if p.startswith("build/gen/") and p.endswith(".h")})
if gen_h:   # make with no target would build its default goal (all: the whole app on macOS)
    make("-s", *gen_h)
cmds = commands(targets)
units = {}   # source -> [(compiler, flags)], each distinct flag set the build compiles it with
for cc, srcs, flags, out, libs in cmds:
    for s in srcs:
        u = units.setdefault(s, [])
        if (cc, flags) not in u:
            u.append((cc, flags))

# the files stage A counts (criterion (d)): the Makefile's C sources and tools/*.c
lists = {"SRC": var("SRC"), "CORE_SRC": var("CORE_SRC"), "MFEM_ONLY_C": var("MFEM_ONLY_C")}
bins = []
for b in var("AM_BINS"):
    bins += [p for p in db.get(b, []) if p.endswith(".c")]
lists["AM_BINS sources"] = bins
lists["tools/*.c"] = sorted(str(p) for p in Path("tools").glob("*.c"))
counted = sorted({f for v in lists.values() for f in v if f.endswith(".c")})
link_cflags = var("LINK_CFLAGS")
norule = [f for f in counted if f not in units]
for f in norule:
    units[f] = [(os.environ.get("CC", "clang"), link_cflags)]

# what is under src/ and tools/ and not counted: named exclusions, or a file nothing compiles (a failure)
excluded, orphans = [], []
for p in sorted(Path("src").rglob("*.c")):
    f = str(p)
    if f in counted:
        continue
    if f.startswith("src/web/"):
        excluded.append((f, "WebAssembly only: tools/web_build.py builds it with emcc"))
    else:
        orphans.append(f)
for p in sorted(list(Path("src").rglob("*.m")) + list(Path("src").rglob("*.mm"))):
    excluded.append((str(p), "Objective-C, compiled by its own rule in src/lab/lab.mk and linked unsanitized"))
sub_tools = sorted(str(p) for p in Path("tools").glob("*/**/*.c"))
cxx = sorted({s for s in units if s.endswith(".cpp")})
for p in sorted(list(Path("src").rglob("*.cpp")) + list(Path("tools").glob("*.cpp"))):
    if str(p) not in units:
        orphans.append(str(p))

print("the files, from the build (make -s print-VAR, make -pq, make -n -B):")
for k, v in lists.items():
    print(f"  {k:16s} {len([f for f in v if f.endswith('.c')]):4d} C files")
lab_dom = [f for f in counted if re.match(r"^src/lab/[^/]+/", f)]
print(f"  counted: {len(counted)} C files (the union), of which {len(lab_dom)} in src/lab/<domain>/")
print(f"  compiled by no Makefile rule, so with LINK_CFLAGS: {' '.join(norule) or '(none)'}")
print(f"  named exclusions, not compiled here ({len(excluded)} under src/, {len(sub_tools)} in tools/<folder>/):")
for f, why in excluded:
    print(f"    {f}: {why}")
print(f"    tools/<folder>/*.c, {len(sub_tools)} files: built by their own scripts, not by the Makefile "
      f"({', '.join(sorted({str(Path(s).parts[1]) for s in sub_tools}))})")

def compile_one(job):
    src, k, cc, flags, strict = job
    use = [f for f in flags if not f.startswith("-Wno-")] if strict else flags
    log = LOG / (src.replace("/", "_") + f".{k}.{'strict' if strict else 'own'}.log")
    r = subprocess.run([cc, *use, "-c", "-o", "/dev/null", src], capture_output=True, text=True)
    text = r.stdout + r.stderr + ("" if r.returncode == 0 else "\nCOMPILE FAILED\n")
    log.write_text(text)
    w = len([l for l in text.splitlines() if WARN_RE.search(l)])
    e = len([l for l in text.splitlines() if ERR_RE.search(l)]) + (r.returncode != 0)
    return src, k, strict, w, e, text

mfem_dir, occt_dir, manifold_dir = (var("MFEM_DIR") or [""])[0], (var("OCCT_DIR") or [""])[0], (var("MANIFOLD_DIR") or [""])[0]
groups = {"mfem": (Path(mfem_dir) / "mfem.hpp", "MFEM_CXXFLAGS"),
          "cad": (Path(occt_dir) / "include/opencascade/Standard.hxx", "CAD_CXXFLAGS")}
def group_of(flags):
    j = " ".join(flags)
    if mfem_dir and mfem_dir in j:
        return "mfem"
    if (occt_dir and occt_dir in j) or (manifold_dir and manifold_dir in j):
        return "cad"
    return "other"

c_jobs = [(s, k, cc, fl, True) for s in counted for k, (cc, fl) in enumerate(units[s])]
cxx_by_group = {}
for s in cxx:
    for k, (cc, fl) in enumerate(units[s]):
        cxx_by_group.setdefault(group_of(fl), []).append((s, k, cc, fl, False))
cxx_jobs, unavailable = [], []
for g, js in sorted(cxx_by_group.items()):
    hdr = groups.get(g, (None, ""))[0]
    if hdr is not None and not hdr.exists():
        unavailable.append((g, hdr, sorted({j[0] for j in js})))
    else:
        cxx_jobs += js
print(f"compiling {len(c_jobs)} C units ({len(counted)} files; a file the build compiles twice, with different flags, "
      f"is compiled both ways) and {len(cxx_jobs)} C++ units, {JOBS} at a time, to /dev/null")
t0 = time.time()
with ThreadPoolExecutor(JOBS) as ex:
    res = list(ex.map(compile_one, c_jobs + cxx_jobs))
strict_res = {(r[0], r[1]): r for r in res if r[2]}
cxx_res = [r for r in res if not r[2]]

# the gate is the project's own flags: a strict warning the Makefile suppresses on purpose is not a defect
own_jobs = [(s, k, units[s][k][0], units[s][k][1], False) for (s, k), r in strict_res.items() if r[3] or r[4]]
with ThreadPoolExecutor(JOBS) as ex:
    own = {(r[0], r[1]): r for r in ex.map(compile_one, own_jobs)}
print(f"compiled in {time.time() - t0:.0f} s")

print("-" * 70)
print(f"{'file':52s} {'strict w':>8s} {'own w':>6s} {'errors':>6s}")
n_w = n_e = gate = 0
rows = []
for s in counted:
    sw = sum(strict_res[(s, k)][3] for k in range(len(units[s])))
    se = sum(strict_res[(s, k)][4] for k in range(len(units[s])))
    ow = sum(own[(s, k)][3] for k in range(len(units[s])) if (s, k) in own)
    oe = sum(own[(s, k)][4] for k in range(len(units[s])) if (s, k) in own)
    n_w += sw; n_e += se
    if sw or se:
        print(f"{s:52s} {sw:8d} {ow:6d} {max(se, oe):6d}")
        rows.append((s, sw, ow, max(se, oe)))
if not rows:
    print("(none)")
print("-" * 70)
print(f"{len(counted)} C files, {n_w} warnings, {n_e} errors under the strict flags (the build's own without its -Wno-)")
lab_warn = [(s, sw, ow) for s, sw, ow, e in rows if s in lab_dom]
print(f"src/lab/<domain>/ (never compiled by this stage before 2026-11-04): {len(lab_dom)} files, "
      f"{sum(r[1] for r in lab_warn)} strict warnings in {len(lab_warn)} files, {sum(r[2] for r in lab_warn)} under the "
      f"project's own flags")
for s, sw, ow, e in rows:
    for k in range(len(units[s])):
        r = own.get((s, k))
        if r and (r[3] or r[4]):
            gate += 1
            what = "FAILS TO COMPILE" if r[4] else "STILL WARNS"
            print(f"{what} under the flags the build compiles it with: {s}" + (f" (variant {k + 1})" if len(units[s]) > 1 else ""))
            print("    flags: " + " ".join(units[s][k][1]))
            for l in r[5].splitlines():
                if WARN_RE.search(l) or ERR_RE.search(l) or "COMPILE FAILED" in l:
                    print("    " + l)
        elif (s, k) in strict_res and strict_res[(s, k)][3]:
            sup = " ".join(f for f in units[s][k][1] if f.startswith("-Wno-"))
            print(f"suppressed by the flags the build compiles it with ({sup}): {s} ({strict_res[(s, k)][3]} strict warnings)")
            for l in [l for l in strict_res[(s, k)][5].splitlines() if WARN_RE.search(l)][:12]:
                print("    " + l)

print("-" * 70)
cxx_files = sorted({r[0] for r in cxx_res})
cw = sum(r[3] for r in cxx_res); ce = sum(r[4] for r in cxx_res)
print(f"C++: {len(cxx_files)} files compiled with the build's own flags (MFEM_CXXFLAGS, CAD_CXXFLAGS): {cw} warnings, {ce} errors")
for g, hdr, files in unavailable:
    print(f"C++ UNAVAILABLE ({groups[g][1]}): {len(files)} files need {hdr}, which is not there: {' '.join(files)}")
cxx_gate = 0
for r in sorted(cxx_res):
    if r[3] or r[4]:
        own_lines = [l for l in r[5].splitlines() if (WARN_RE.search(l) or ERR_RE.search(l))]
        ours = [l for l in own_lines if l.startswith(("src/", "tools/"))]
        if ours or r[4]:
            cxx_gate += 1
        print(f"{'WARNS' if ours or r[4] else 'warns in third-party headers only'}: {r[0]}")
        for l in own_lines[:12]:
            print("    " + l)
if orphans:
    print(f"NOT COMPILED and not a named exclusion ({len(orphans)}): a source the build no longer compiles, or a list "
          f"this stage does not know:")
    for f in orphans:
        print("    " + f)
fail = False
if n_e:
    print("a translation unit failed to compile under the strict flags"); fail = True
if gate:
    print(f"{gate} unit(s) warn under the flags the project actually builds with: that is the gate"); fail = True
if cxx_gate:
    print(f"{cxx_gate} C++ file(s) warn in the project's own code or fail to compile"); fail = True
if orphans:
    fail = True
if not fail:
    print(f"0 warnings under the project's own flags ({n_w} under the strict ones, every category suppressed on purpose)")
sys.exit(1 if fail else 0)
PY
  } | python3 -
}

# ---------------------------------------------------------------- B: AddressSanitizer + UndefinedBehaviorSanitizer

stage_b() {
  export ASAN_OPTIONS="detect_leaks=0:abort_on_error=0:halt_on_error=0:symbolize=1"
  export UBSAN_OPTIONS="print_stacktrace=1:halt_on_error=0"
  export MallocNanoZone=0   # macOS: keeps the allocator quiet under ASan
  { printf '%s\n' "$BUILD_PY"; cat <<'PY'
CC = os.environ.get("CC", "clang")
JOBS = int(os.environ.get("JOBS", "3"))
TIMEOUT = int(os.environ.get("SUITE_TIMEOUT", "600"))
AFLAGS = (f"-std=c11 -O1 -g -fno-omit-frame-pointer {os.environ.get('CPUFLAG', '')} {os.environ.get('PLATFORM_DEFS', '')} "
          "-ffp-contract=off -pthread -Wno-unused-parameter -Wno-missing-field-initializers "
          "-fsanitize=address,undefined").split()
FIND = re.compile(r"runtime error:|ERROR: AddressSanitizer|ERROR: LeakSanitizer")
# the sanitized objects are shared; the binaries and logs of a run go to CHECK_RUN_DIR (default build/asan), so that two
# runs (a detached full set and a session subset) do not write over each other
ASAN, OBJ = Path(os.environ.get("CHECK_RUN_DIR") or "build/asan"), Path("build/asan/obj")
GEN = Path("build/asan/gen")
ASAN.mkdir(parents=True, exist_ok=True)
OBJ.mkdir(parents=True, exist_ok=True)
GEN.mkdir(parents=True, exist_ok=True)

print("flags: " + " ".join(AFLAGS))
print("note: LeakSanitizer is not supported on macOS arm64 (checked: detect_leaks=1 aborts with")
print("      'detect_leaks is not supported on this platform'), so this stage finds memory errors and")
print("      undefined behaviour, NOT leaks. Leak checking needs a Linux run and is not done here.")

def run(exe, args, log):
    t0 = time.time()
    with open(log, "w") as fh:
        p = subprocess.Popen([exe, *args], stdout=fh, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            rc = p.wait(timeout=TIMEOUT)
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, 9); p.wait(); rc = 124
    text = Path(log).read_text(errors="replace")
    return rc, time.time() - t0, text

def findings(text):
    return [l for l in text.splitlines() if FIND.search(l)]

def stacks(text):
    out, left = [], 0
    for l in text.splitlines():
        if FIND.search(l):
            left = 14
        if left > 0:
            out.append("    " + l); left -= 1
    return out

# the planted defects first: the stage means nothing unless the sanitizers report them (criterion (c))
selftest = os.environ.get("CHECK_SELFTEST") == "1"
exe = ASAN / "asan_selftest"
r = subprocess.run([CC, *AFLAGS, "tools/asan_selftest.c", "-o", str(exe)], capture_output=True, text=True)
if r.returncode != 0:
    print("could not build tools/asan_selftest.c under the sanitizers:\n" + r.stdout + r.stderr)
    sys.exit(1)
rc, secs, text = run(str(exe), [], ASAN / "asan_selftest.log")
fs = findings(text)
kinds = (sum("AddressSanitizer: heap-buffer-overflow" in l for l in fs), sum("signed integer overflow" in l for l in fs))
live = len(fs) == 2 and kinds == (1, 1)
if selftest:
    print("-" * 70)
    print(f"{'suite':28s} {'result':10s} {'seconds':>8s}  sanitizer findings")
    print(f"{'asan_selftest':28s} {'FINDINGS' if fs else 'ok':10s} {secs:8.1f}  {len(fs)}")
    print("-" * 70)
    print(f"selftest: {len(fs)} findings, {kinds[0]} AddressSanitizer heap-buffer-overflow and {kinds[1]} UBSan signed "
          f"integer overflow (exit {rc}); the planted defects of tools/asan_selftest.c, counted as findings")
    print("sanitizer findings, with their stacks:\n=== asan_selftest ===")
    print("\n".join(stacks(text)))
    sys.exit(1 if fs else 0)
if not live:
    print(f"THE SANITIZERS ARE NOT LIVE: tools/asan_selftest.c gave {len(fs)} findings ({kinds[0]} heap-buffer-overflow, "
          f"{kinds[1]} signed integer overflow), not exactly the two planted; see {ASAN / 'asan_selftest.log'}")
    sys.exit(1)
print(f"sanitizers live: tools/asan_selftest.c gave exactly its 2 planted findings (heap-buffer-overflow, signed integer "
      f"overflow); they are not counted below")

# the suites (criterion (a)): every list from the build
lists = {n: [Path(b).name for b in var(n)] for n in ("TESTS", "MECH_TESTS", "LAB_TESTS", "PRINT_TESTS", "LAB3D_TESTS", "QUICK_BINS")}
known = []
for n in ("TESTS", "MECH_TESTS", "LAB_TESTS", "PRINT_TESTS"):
    known += [s for s in lists[n] if s not in known]
cxx_tests = {s for s in known if Path(f"tools/{s}.cpp").exists()}
known = [s for s in known if s not in lists["LAB3D_TESTS"] and s not in cxx_tests]
want = os.environ.get("CHECK_SUITES", "").replace(",", " ").split()
mode = "quick" if want in ([], ["quick"]) else ("all" if want == ["all"] else "list")
if mode == "quick":
    suites = [s for s in lists["QUICK_BINS"] if s in known]
elif mode == "all":
    suites = known
else:
    bad = [s for s in want if s not in known]
    if bad:
        print(f"CHECK_SUITES names {' '.join(bad)}, which is no C suite of TESTS, MECH_TESTS, LAB_TESTS or PRINT_TESTS")
        sys.exit(1)
    suites = list(dict.fromkeys(want))
print(f"suites ({'CHECK_SUITES=' + ' '.join(want) if want else 'CHECK_SUITES unset: quick'}; from make print-TESTS, "
      f"MECH_TESTS, LAB_TESTS, PRINT_TESTS{', QUICK_BINS' if mode == 'quick' else ''}): {' '.join(suites)}")
# CHECK_FROM: an "all" run that resumes one that stopped, at a suite of the same list (docs/release/GATES.md, (e))
start = os.environ.get("CHECK_FROM", "").strip()
if start:
    if mode != "all" or start not in suites:
        print(f"CHECK_FROM={start} needs CHECK_SUITES=all and one of its suites")
        sys.exit(1)
    i = suites.index(start)
    print(f"CHECK_FROM={start}: this run starts at suite {i + 1} of {len(suites)}; the {i} before it are left to an earlier "
          f"log: {' '.join(suites[:i]) or '(none)'}")
    suites = suites[i:]
if lists["LAB3D_TESTS"] or cxx_tests:
    print(f"left out: {' '.join(sorted(set(lists['LAB3D_TESTS']) | cxx_tests))} (they need MFEM, which is C++ and is not "
          f"built under the sanitizers)")

# the runs: each suite as the test-fast recipe runs it, once per distinct argument list the recipe gives it, in its
# order (euler3dtest runs as --sod-only and in full; docs/release/GATES.md, (l)); mechtest once per mode its main()
# dispatches on
fast_args = {}
for line in make("-n", "test-fast").stdout.splitlines():
    m = re.match(r"^\./build/([A-Za-z0-9_+-]+)\s*(.*)$", line.strip())
    if m:
        a = fast_args.setdefault(m.group(1), [])
        if m.group(2).split() not in a:
            a.append(m.group(2).split())
MODE_SUITES = ["mechtest"]
runs = []
for s in suites:
    if s in MODE_SUITES:
        main = Path(f"tools/{s}.c").read_text(errors="replace")
        main = main[main.rindex("int main("):]
        modes = list(dict.fromkeys(re.findall(r'strcmp\(argv\[1\],\s*"(--[A-Za-z0-9-]+)"\)', main)))
        if mode == "quick":   # the quick set runs it as the quick tier does: the modes tools/quick.sh's rows give it
            rows = [l for l in Path("tools/quick.sh").read_text().splitlines() if not l.lstrip().startswith("#")]
            modes = [m for m in modes if any(re.search(rf"\./build/{s}\s+{re.escape(m)}(\s|$)", l) for l in rows)]
        runs += [(s, [m]) for m in modes] + ([(s, [])] if mode == "all" else [])
    else:
        for fa in fast_args.get(s) or [[]]:
            args = [str(ASAN / a[6:]) if a.startswith("build/") and not os.path.isfile(a) else a
                    for a in fa]   # an output folder of the tier's run goes under build/asan
            runs.append((s, args))
multi = [s for s in suites if s not in MODE_SUITES and len(fast_args.get(s) or [[]]) > 1]

# what the suites link: each suite's own rule, from make's database; objects mapped to their sanitized build
db = database()
mfem_only = set(var("MFEM_ONLY_C"))
need, raw, skipped = {}, set(), {}
link = {}
for s in suites:
    objs, srcs = [], []
    for p in db.get("build/" + s, []):
        if p.endswith(".h") or p.endswith(".hpp"):
            continue
        if p.endswith((".c", ".cpp")) and p.startswith(("tools/", "src/bin/")):
            srcs.append(p); continue
        if p.endswith((".a", ".dylib")):
            skipped[p] = "MFEM's library (C++), not built under the sanitizers"; continue
        m = re.match(r"^build/obj/(.+)\.o$", p)
        if not m:
            continue
        stem = m.group(1)
        if stem.startswith("gen/"):
            src = f"build/gen/{stem[4:]}.c"
        elif stem == "headless/lbm":
            src = "src/lbm.c"
        elif Path(f"src/{stem}.c").exists():
            src = f"src/{stem}.c"
        elif Path(f"src/{stem}.m").exists():
            raw.add(p); objs.append(p); continue
        else:
            skipped[p] = "C++, not built under the sanitizers"; continue
        if src in mfem_only:
            skipped[p] = "C, but linked only with MFEM (it calls the C++ backends)"; continue
        o = OBJ / (src.replace("/", "_") + ".o")
        need[str(o)] = (src, p)
        objs.append(str(o))
    link[s] = (srcs, objs)

# the flags each object's own rule adds (an -include, -I, -D, a -Wno-), with the backend switch set to no MFEM
own = {}
for cc, srcs, flags, out, libs in commands(sorted({p for _, p in need.values()})):
    extra, i = [], 0
    while i < len(flags):
        f = flags[i]
        if f in ("-include", "-I", "-isystem", "-D") and i + 1 < len(flags):
            v = flags[i + 1]
            if v.endswith("build/gen/lab_backends.h"):
                v = str(GEN / "lab_backends.h")
            extra += [f, v]; i += 2; continue
        if f.startswith(("-I", "-D", "-Wno-")):
            extra.append(f)
        i += 1
    for sname in srcs:
        own[sname] = extra
lb = GEN / "lab_backends.h"
if not lb.exists() or lb.read_text() != "#define OPENPHYSICS_HAS_MFEM 0\n":
    lb.write_text("#define OPENPHYSICS_HAS_MFEM 0\n")
gens = sorted({src for src, _ in need.values() if src.startswith("build/gen/")})
if gens or raw:
    r = make(*gens, *sorted(raw))
    if r.returncode != 0:
        print("the generated sources or the unsanitized objects failed to build:\n" + r.stdout[-2000:] + r.stderr[-2000:])
        sys.exit(1)
else:   # make with no target would build its default goal (all: the whole app on macOS), so it is not called
    print("nothing for make to build: these suites link no generated source and no Objective-C object")
print(f"left out of the sanitized build: {len(skipped)} objects and libraries")
for p, why in sorted(skipped.items()):
    print(f"    {p}: {why}")
print("    with them out, the backend switch build/asan/gen/lab_backends.h says OPENPHYSICS_HAS_MFEM 0, as a build without MFEM does")
print(f"linked unsanitized: {' '.join(sorted(raw)) or '(none)'} (Objective-C and Metal, the Makefile's own rule)")

# compile: an object is reused when it is newer than its source and every header, and was built with the same flags
stamp = OBJ / ".flags"
if os.environ.get("CHECK_CLEAN") == "1" or not stamp.exists() or stamp.read_text() != " ".join(AFLAGS):
    for o in OBJ.glob("*.o"):
        o.unlink()
    stamp.write_text(" ".join(AFLAGS))
newest = max([p.stat().st_mtime for p in Path("src").rglob("*.h")] + [lb.stat().st_mtime])
todo = [(o, src) for o, (src, _) in need.items()
        if not (os.path.exists(o) and os.path.getmtime(o) > max(os.path.getmtime(src), newest))]
print(f"compiling {len(todo)} of {len(need)} sanitized objects, {JOBS} at a time (the rest are newer than their sources "
      f"and every header, with the same flags; CHECK_CLEAN=1 rebuilds them all)")
def build(job):
    o, src = job
    extra = own.get(src, [])
    r = subprocess.run([CC, *AFLAGS, *extra, "-c", src, "-o", o], capture_output=True, text=True)
    return src, r.returncode, r.stdout + r.stderr
t0 = time.time()
with ThreadPoolExecutor(JOBS) as ex:
    built = list(ex.map(build, todo))
bad = [(s, t) for s, rc, t in built if rc != 0]
Path(ASAN / "compile.log").write_text("".join(f"=== {s}\n{t}" for s, rc, t in built if t.strip()))
print(f"compiled in {time.time() - t0:.0f} s")
if bad:
    print(f"{len(bad)} sources failed to compile under the sanitizers:")
    for s, t in bad:
        print(f"    {s}\n" + "\n".join("        " + l for l in t.splitlines()[:6]))
    sys.exit(1)

# each suite's libraries, from its own link command, without MFEM's
libs_of = {}
for cc, srcs, flags, out, libs in commands(["build/" + s for s in suites]):
    if out and out.startswith("build/"):
        keep, i = [], 0
        while i < len(libs):
            if libs[i] == "-framework":
                keep += libs[i:i + 2]; i += 2; continue
            if not (libs[i].endswith((".a", ".dylib")) or libs[i] == "-lc++"):
                keep.append(libs[i])
            i += 1
        libs_of[Path(out).name] = keep + (["-pthread"] if "-pthread" in flags else [])

print("-" * 70)
print(f"{'suite':28s} {'result':10s} {'seconds':>8s}  sanitizer findings")
n_runs = n_findings = failed = 0
programs = set()
logs = []
keep = os.environ.get("CHECK_KEEP") == "1" or mode != "all"
for s in suites:
    srcs, objs = link[s]
    exe = ASAN / s
    r = subprocess.run([CC, *AFLAGS, *srcs, *objs, "-o", str(exe), *libs_of.get(s, ["-lm"])], capture_output=True, text=True)
    (ASAN / f"{s}.link.log").write_text(r.stdout + r.stderr)
    if r.returncode != 0:
        print(f"LINK FAILED: {s} (see {ASAN}/{s}.link.log)")
        print("\n".join("    " + l for l in (r.stdout + r.stderr).splitlines()[:8]))
        failed += 1
        continue
    programs.add(s)
    for name, args in [(n, a) for n, a in runs if n == s]:
        label = " ".join([s, *args])
        log = ASAN / (re.sub(r"[^A-Za-z0-9_.-]+", "_", label) + ".log")
        for a in args:
            if a.startswith(str(ASAN) + "/"):
                Path(a).mkdir(parents=True, exist_ok=True)
        rc, secs, text = run(str(exe), args, log)
        fs = findings(text)
        n_runs += 1; n_findings += len(fs)
        verdict = "ok"
        if rc == 124:
            verdict = "TIMEOUT"; failed += 1
        elif rc != 0:
            verdict = f"EXIT {rc}"; failed += 1
        elif fs:
            verdict = "FINDINGS"
        print(f"{label[:28]:28s} {verdict:10s} {secs:8.1f}  {len(fs)}", flush=True)
        if fs or rc not in (0,):
            logs.append((label, log, text, rc))
    if not keep:   # the program and its debug symbols (macOS writes NAME.dSYM beside it); its log stays
        exe.unlink(missing_ok=True)
        subprocess.run(["rm", "-rf", str(exe) + ".dSYM"])
print("-" * 70)
print(f"built and ran {n_runs} suites under address+undefined sanitizers ({len(programs)} programs; "
      f"{' and '.join(MODE_SUITES)} once per mode{' and once without a flag' if mode == 'all' else ''}"
      f"{', the modes tools/quick.sh runs' if mode == 'quick' else ''}"
      f"{'; ' + ' '.join(multi) + ' once per argument list of the test-fast recipe' if multi else ''})")
if n_findings:
    print("sanitizer findings, with their stacks:")
    for label, log, text, rc in logs:
        if findings(text):
            print(f"=== {label} ({log}) ===")
            print("\n".join(stacks(text)))
for label, log, text, rc in logs:
    if rc != 0 and not findings(text):
        print(f"=== {label}: exit {rc}, no sanitizer finding; its last lines ({log}) ===")
        print("\n".join("    " + l for l in text.splitlines()[-8:]))
sys.exit(1 if failed or n_findings else 0)
PY
  } | python3 -
}

# ---------------------------------------------------------------- C: the project's own suite

stage_c() {
  echo "make -j$JOBS test"
  make -j"$JOBS" test 2>&1
  local rc=$?
  [ "$rc" = 0 ] || { echo "make test exited $rc"; return $FAIL; }
  return $PASS
}

# ---------------------------------------------------------------- D: the map is true

stage_d() {
  python3 tools/linkcheck.py && python3 tools/flags.py board --check && python3 tools/maplines.py
}

# ---------------------------------------------------------------- E: every operation and local tool is exercised

stage_e() {
  python3 - <<'PY'
import json, pathlib, re, sys

root = pathlib.Path('.')
# the names an MCP client can call: the operations of both schemas and the local tools of src/bin's tables
names = {}
for schema in ('src/ctl/ops_schema.json', 'src/mech/mech_ops_schema.json'):
    s = json.loads((root / schema).read_text())
    for o in s['operations']:
        names.setdefault(o['name'], f"{schema} (contract {s.get('contract_version', '?')})")
tables = {}
for src in sorted(root.glob('src/bin/*.c')):
    text = src.read_text(errors='replace')
    for m in re.finditer(r'\b([A-Z_]*TOOLS)\[[A-Z_]*\]\[4\]\s*=\s*\{', text):
        block = text[m.end():]
        block = block[:block.index('\n};')]
        got = re.findall(r'^\s*\{"([a-z_0-9]+)",', block, re.M)
        tables[f'{src} {m.group(1)}'] = got
        for n in got:
            names.setdefault(n, f'{src} {m.group(1)}')

# How this is determined, and what it does not prove:
#   direct   - the name appears as a quoted string in a test source under tools/ (a C suite, a Python workflow or a
#              shell script, in tools/ or a folder of it). That is evidence the name is sent, not that the result is
#              asserted.
#   indirect - the name appears in a src/ file at a call site that is not the dispatch table (study_op(...),
#              ops_invoke(...)), so it runs whenever a test drives that workflow.
#   none     - nothing names it anywhere but its own registration. Nothing exercises it.
test_files = sorted(p for p in (root / 'tools').rglob('*') if p.suffix in ('.c', '.py', '.sh') and p.is_file())
test_text = {p: p.read_text(errors='replace') for p in test_files}
src_files = sorted(root.glob('src/**/*.c'))
src_lines = [(p, i + 1, ln) for p in src_files for i, ln in enumerate(p.read_text(errors='replace').splitlines())]

direct, indirect, missing = {}, {}, []
for op in names:
    q = f'"{op}"'
    hits = [p.name for p, t in test_text.items() if q in t]
    if hits:
        direct[op] = hits
        continue
    calls = [(p, n, ln.strip()) for p, n, ln in src_lines
             if q in ln and re.search(r'(study_op|ops_invoke|op_call|invoke)\s*\(', ln)]
    if calls:
        indirect[op] = calls
    else:
        missing.append(op)

for schema in ('src/ctl/ops_schema.json', 'src/mech/mech_ops_schema.json'):
    print(f'{sum(1 for v in names.values() if v.startswith(schema)):4d} operations in {schema}')
for t, got in tables.items():
    print(f'{len(got):4d} local tools in {t}')
print(f'{len(names):4d} names in all')
print(f'  named in a tools/ test:            {len(direct)}')
print(f'  only reached through another op:   {len(indirect)}')
print(f'  exercised by nothing:              {len(missing)}')
print('method: the name is searched for as a quoted string in tools/**/*.{c,py,sh}; if absent, in src/**/*.c at a')
print('        call site (study_op/ops_invoke), which is weaker evidence: the call runs, the result is asserted')
print('        by whatever test drives that workflow, not by a test of this operation.')
for op, calls in sorted(indirect.items()):
    p, n, ln = calls[0]
    print(f'  indirect: {op:24s} {p}:{n}')
# The names no test exercised when this stage first read both schemas and the local tools (2026-11-04,
# docs/release/GATES.md criterion (d)). This baseline may only shrink: a name that falls off a test and is NOT on it
# fails the gate, and a name on it that a test now exercises, or that no longer exists, is listed for removal.
# 2026-11-07: engine_ops, engine_op and engine_call are exercised by tools/mcptest.py (compact schemas, K5) and left the set.
# 2026-11-08: mech_component_remove, lab_scenarios, lab_scenario_get and approve are exercised by tools/mcplabtest.py
# (package mcp-agent-tools, GATES.md E0) and left the set, which is now empty: every name must be named by a test.
KNOWN_UNEXERCISED = set()
for op in missing:
    tag = 'known, must reach zero' if op in KNOWN_UNEXERCISED else 'NEW - a test was lost or never written'
    print(f'  NOT EXERCISED: {op:24s} {tag}  ({names[op]})')
stale = sorted(KNOWN_UNEXERCISED - set(missing))
for op in stale:
    why = 'no longer exists' if op not in names else 'now exercised'
    print(f'  {why}, remove from KNOWN_UNEXERCISED in tools/check.sh: {op}')
new_gaps = [op for op in missing if op not in KNOWN_UNEXERCISED]
sys.exit(1 if new_gaps else (2 if missing or stale else 0))
PY
}

# ---------------------------------------------------------------- F: no absolute home path leaves the workspace

stage_f() {
  local u=Users pat found
  pat="/$u/"
  # no exemptions: the repository is published as it stands, so one absolute home path in any tracked file fails
  found=$(git grep -I -l -F -e "$pat" || true)
  echo "tracked files containing an absolute home path:"
  if [ -z "$found" ]; then
    echo "  (none)"
    return $PASS
  fi
  printf '%s\n' "$found" | sed 's/^/  /'
  return $FAIL
}

# ---------------------------------------------------------------- G: the history carries no AI attribution

stage_g() {
  local n hits
  n=$(git rev-list --count HEAD)
  hits=$(git log --format='%H %s%n%b' | grep -niE 'co-authored-by|generated with \[|generated with claude|noreply@anthropic\.com|🤖' || true)
  echo "$n commits reachable from HEAD scanned (subject and body)"
  echo "patterns: co-authored-by, 'generated with [', 'generated with claude', noreply@anthropic.com, robot emoji"
  if [ -n "$hits" ]; then
    echo "attribution found:"; printf '%s\n' "$hits" | sed 's/^/  /'
    return $FAIL
  fi
  echo "no attribution found"
  return $PASS
}

# ---------------------------------------------------------------- H: the materials library is sourced

stage_h() {
  python3 tools/matcheck.py
}

# ---------------------------------------------------------------- stage runner

if [ "${1:-}" = "--run-stage" ]; then
  case "$(printf '%s' "${2:-}" | tr 'A-H' 'a-h')" in
    a) stage_a ;; b) stage_b ;; c) stage_c ;; d) stage_d ;; e) stage_e ;; f) stage_f ;; g) stage_g ;; h) stage_h ;;
    *) echo "unknown stage $2"; exit 1 ;;
  esac
  exit $?
fi

TITLE_a="compiler warnings (-Wall -Wextra)"
TITLE_b="address + undefined sanitizers"
TITLE_c="make test"
TITLE_d="links, flag boards, map lengths"
TITLE_e="operation and tool coverage by tests"
TITLE_f="absolute home paths in tracked files"
TITLE_g="AI attribution in commit messages"
TITLE_h="materials library sourced (matcheck)"

letters=""
for arg in "$@"; do
  case "$arg" in
    --selftest) export CHECK_SELFTEST=1 ;;   # stage B on tools/asan_selftest.c alone (criterion (c))
    -*) echo "check.sh: no option '$arg' (the only one is --selftest)"; exit 1 ;;
    *) letters="$letters $arg" ;;
  esac
done
[ "${CHECK_SELFTEST:-0}" = 1 ] && [ -z "$letters" ] && letters="b"
[ -n "$letters" ] || letters="a b c d e f g h"
want=$(printf '%s' "$letters" | tr 'A-H' 'a-h')
for letter in $want; do
  case "$letter" in
    a|b|c|d|e|f|g|h) ;;
    *) echo "check.sh: no stage '$letter'; the stages are a to h (see the top of tools/check.sh)"; exit 1 ;;
  esac
done
mkdir -p "$LOGDIR"
tree_before=$(git status --porcelain | sort)
started=$(date +%s)
rows=""; failures=0; warnings=0

for letter in $want; do
  eval "title=\$TITLE_$letter"
  echo ""
  hr
  echo "stage $(echo "$letter" | tr a-z A-Z): $title"
  hr
  log="$LOGDIR/stage_$letter.log"; tm="$LOGDIR/stage_$letter.time"
  # wall time and peak memory: BSD time (macOS) takes -l and counts bytes, GNU time (Linux) takes -f and counts KB;
  # without either, the wall time alone
  t0=$(date +%s); unit=1
  if /usr/bin/time -l true >/dev/null 2>&1; then
    /usr/bin/time -l sh -c 'bash "$0" --run-stage "$1" >"$2" 2>&1' "$SELF" "$letter" "$log" 2>"$tm"
  elif /usr/bin/time -f '%M' true >/dev/null 2>&1; then
    unit=1024
    /usr/bin/time -f '%e real s
%M maximum resident set size' sh -c 'bash "$0" --run-stage "$1" >"$2" 2>&1' "$SELF" "$letter" "$log" 2>"$tm"
  else
    sh -c 'bash "$0" --run-stage "$1" >"$2" 2>&1' "$SELF" "$letter" "$log"; rc=$?
    echo "$(( $(date +%s) - t0 )) real s" > "$tm"; (exit $rc)
  fi
  rc=$?
  cat "$log"
  wall=$(awk '/ real /{print $1; exit}' "$tm")
  rss=$(awk '/maximum resident set size/{print $1; exit}' "$tm")
  rssmb=$(awk -v b="${rss:-0}" -v u="$unit" 'BEGIN{printf "%.0f", b * u / 1048576}')
  case $rc in
    0) status=PASS ;;
    2) status=WARN; warnings=$((warnings + 1)) ;;
    3) status=UNAVAILABLE ;;
    *) status=FAIL; failures=$((failures + 1)) ;;
  esac
  rows="$rows$(printf '%-2s %-40s %-12s %9s %8s MB' "$(echo "$letter" | tr a-z A-Z)" "$title" "$status" "${wall:-?}" "$rssmb")
"
done

tree_after=$(git status --porcelain | sort)
elapsed=$(( $(date +%s) - started ))

echo ""
hr
echo "SUMMARY   $(date '+%Y-%m-%d %H:%M')   $(git rev-parse --abbrev-ref HEAD) $(git rev-parse --short HEAD)"
hr
printf '%-2s %-40s %-12s %9s %11s\n' "" "stage" "status" "wall (s)" "peak memory"
printf '%s' "$rows"
hr
printf 'total wall time %s s. Peak memory is the largest single process in the stage, not the sum.\n' "$elapsed"

if [ "$tree_before" != "$tree_after" ]; then
  echo "WORKING TREE CHANGED during the run (a check must not modify the repository):"
  diff <(printf '%s\n' "$tree_before") <(printf '%s\n' "$tree_after") | sed 's/^/  /'
  failures=$((failures + 1))
fi

if [ "$failures" != 0 ]; then
  echo "RESULT: FAILED ($failures stage(s)). Logs in $LOGDIR/."
  exit 1
fi
if [ "$warnings" != 0 ]; then
  echo "RESULT: passed, with $warnings stage(s) reporting a known gap. Logs in $LOGDIR/."
else
  echo "RESULT: passed. Logs in $LOGDIR/."
fi
exit 0
