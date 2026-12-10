#!/usr/bin/env python3
"""Start check of every example in examples/lab (or of every tracked lab scenario): each file is accepted by its solver
and starts to run, and the frames it writes hold finite numbers.

    python3 tools/examples_check.py [--labrun build/labrun] [--labprobe build/labprobe] [--dir examples/lab] [--jobs 3]
                                    [--budget 4] [--only NAME ...] [--json FILE]
    python3 tools/examples_check.py --all-tracked [--list]   every tracked lab scenario instead of examples/lab
    python3 tools/examples_check.py --selftest               the finite check and the result names on planted files

Each example runs `labrun --frames 2` (tools/labrun.c stops the run once two frames are written: frame 0, the initial
state, and frame 1, the first output interval of the solver) for at most --budget seconds, with these outcomes:
  stepped   two frames were written inside the budget: the scenario was accepted and the solver advanced one interval
  running   the budget ran out while the solver was computing, with no error until then: accepted, and past its set-up
  platform  a refusal documented for this platform (below)
  allowed   a refusal listed in tools/examples_allow.json with its reason and the message it gives
  FAIL      labrun refused the scenario, the solver stopped with an error, a frame holds a NaN or an infinity, a
            frame the result indexes cannot be parsed, or a stepped run's result holds fewer complete frames than
            labrun's record says it wrote
Scenario validation happens when a solver reads its scenario, before the heavy work, so a refusal shows within a second or
two; one that a solver raises only after more than the budget of set-up is not seen here (the full runs find it). The
check says that a person who copies an example gets a run and not a refusal, which nothing checked before (crossflow_fan
and seat_climate were refused on every system from 2026-09-27 to 2026-10-29).

Since 2026-11-07 (docs/release/GATES.md criterion (m)) every complete frame a stepped or running example wrote is read by
`build/labprobe RESULT --finite`, which scans every value of every field and every coordinate: a NaN or an infinity in
the initial state or the first interval fails the example, where before a solver that wrote NaN still counted as
stepped. A result is counted as read only when it holds at least one complete frame: a run stopped at its budget before
its first frame leaves its header alone, and says so in its row. labprobe's exit 2 (no file, or no complete header yet)
is a budget stop for a running example and a failure for a stepped one; its exit 3 (a frame the file indexes, all of
whose bytes are there, does not parse) is a writer's defect and fails either. A stepped run must leave as many complete
frames as the "frames" of labrun's record. That is the only judgement of a result made here: numerical criteria live in
the verification suites.

--all-tracked starts every file `git ls-files '*.json'` names that is a JSON object whose top-level "domain" is one of
the domains labrun knows (lab_domain_list() in src/lab/lab_domains.c): examples/lab and the scenarios elsewhere (showcase, validation, tools/bench, docs/media,
examples/nozzle_v001) that nothing started before. Results are then named after the scenario's path in the repository,
since several folders hold files of the same name. A scenario that cannot start by design (a file outside the
repository, a compute node, paused work) is listed in tools/examples_allow.json with its reason and a substring of the
refusal it gives; it is still started, and any other refusal fails. `make test-scenarios` runs it (test-fast calls it).

Platform limits that are documented (docs/release/INSTALL.md, docs/TROUBLESHOOTING.md) are listed as "platform" and do not
fail the check on the platform they are documented for: on Linux 3D magnetics and the kernel's convecting fields (they
need Apple's Accelerate for now), the 3D flow examples that need Metal (a sheet in the flow, or the default GPU engine),
and the kernel examples in a build without the kernel (since 2026-11-07 the kernel is set up to build on Linux with
MFEM, on the built-in sparse solver, and since 2026-11-08 it links there only with `make PHYSICS_KERNEL=1` until its run
there has passed); on macOS the kernel and 3D magnetics examples in a clone that has not yet run `make mfem`. Any other
refusal fails.

Exit status 0 when no example failed, 1 otherwise, 2 when labrun or labprobe is missing. `--json FILE` writes the table.
`--only` takes a scenario's stem, its file name or (with --all-tracked) its path in the repository.
"""
import argparse
import concurrent.futures
import fnmatch
import json
import math
import pathlib
import platform
import re
import struct
import subprocess
import sys
import tempfile
import time

ROOT = pathlib.Path(__file__).resolve().parent.parent
ALLOW = ROOT / "tools" / "examples_allow.json"

# refusal messages that are known and documented, per platform (substring of labrun's last stderr line)
PLATFORM_LIMITS = {
    "Linux": [
        "needs macOS",  # 3D magnetics and the kernel's convecting fields (Accelerate)
        "build MFEM first",  # the physics kernel in a build without it: no make mfem, or no PHYSICS_KERNEL=1 (2026-11-08)
        "needs Metal",  # the 3D flow engine that defaults to the GPU; "engine": "cpu" runs it on Linux
        "GPU engine needs Metal",  # a sheet in the flow lives on the GPU engine
    ],
    # macOS has no list of its own except a clone that has not run `make mfem` yet: the kernel and 3D magnetics then say so
    "Darwin": ["build MFEM first"],
}


def lab_domains():
    """the domains labrun knows, from lab_domain_list() in src/lab/lab_domains.c (the list labrun prints when a
    scenario names another)"""
    text = (ROOT / "src" / "lab" / "lab_domains.c").read_text(encoding="utf-8")
    m = re.search(r'lab_domain_list\(void\)\s*\{\s*return\s*"([^"]+)"', text)
    if not m:
        raise SystemExit("examples_check: no lab_domain_list() in src/lab/lab_domains.c")
    return {d.strip() for d in m.group(1).split(",") if d.strip()}


DOMAINS = lab_domains()


def is_scenario(path):
    """a lab scenario as labrun reads it: a JSON object whose top-level "domain" names one of labrun's solvers"""
    try:
        d = json.loads(pathlib.Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError, UnicodeDecodeError):
        return False
    return isinstance(d, dict) and d.get("domain") in DOMAINS


def tracked_scenarios():
    """every tracked lab scenario, as paths relative to the repository, sorted"""
    out = subprocess.run(["git", "ls-files", "-z", "*.json"], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    return sorted(p for p in out.split("\0") if p and is_scenario(ROOT / p))


def result_name(rel):
    """the result file's name for a scenario path relative to the repository: unique per path"""
    return (rel[:-5] if rel.endswith(".json") else rel).replace("/", "__")


def run_labrun(labrun, scenario, out, frames, limit):
    t0 = time.time()
    try:
        p = subprocess.run([str(labrun), str(scenario), str(out), "--quiet", "--frames", str(frames)], capture_output=True, text=True,
                           timeout=limit)
    except subprocess.TimeoutExpired:
        return {"status": "timeout", "seconds": time.time() - t0, "message": ""}
    msg = (p.stderr or "").strip().splitlines()
    last = p.stdout.strip().splitlines()[-1] if p.stdout.strip() else ""
    try:  # labrun's record of the run, its last line on stdout: the frames it wrote, and whether --frames stopped it
        rec = json.loads(last)
    except ValueError:
        rec = {}
    rec = rec if isinstance(rec, dict) else {}
    frames = rec.get("frames") if isinstance(rec.get("frames"), int) else None
    return {"status": "ok" if p.returncode == 0 else "refused", "seconds": time.time() - t0,
            "message": msg[-1] if msg else "", "stdout": last, "frames": frames,
            "stopped": rec.get("stopped_at_frame_limit") is True}


def finite(labprobe, result):
    """(exit code, detail, frames) of labprobe --finite on every complete frame of a result: 0 all finite, 1 not, 2
    no file or no complete header, 3 a frame the file indexes does not parse; frames is the number of complete frames
    it read (its summary line), None when it printed none"""
    p = subprocess.run([str(labprobe), str(result), "--finite"], capture_output=True, text=True)
    lines = (p.stdout + p.stderr).strip().splitlines()
    m = next((re.match(r"finite: (\d+) frames", ln) for ln in lines if ln.startswith("finite: ")), None)
    frames = int(m.group(1)) if m else None
    if p.returncode == 0:
        return 0, lines[-1] if lines else "", frames
    bad = [ln for ln in lines if "not finite" in ln or ln.startswith("labprobe:")]
    return (p.returncode, "%s (labprobe --finite exit %d)" % ("; ".join(bad[:3]) or (lines[-1] if lines else "no output"),
                                                             p.returncode), frames)


def judge_frames(labprobe, out, status, row, reported=None):
    """reads every complete frame of a stepped ("ok") or running ("timeout") result with labprobe --finite and updates
    its row. A result is counted as read only when it holds at least one complete frame: a run stopped at its budget
    before its first frame leaves a header alone, of which labprobe reads 0 frames (GATES.md (m), the addition of the
    resumed run of 2026-11-07). `reported` is the number of frames labrun's record says a stepped run wrote: a result
    that holds fewer, or no result file, fails (the addition of the review, the same day)"""
    if not out.exists():
        if status == "ok" and reported:
            row["result"], row["detail"] = "FAIL", "labrun's record says %d frames, but it left no result file" % reported
        return
    rc, detail, frames = finite(labprobe, out)
    if rc == 2 and status == "timeout":
        # stopped at the budget before its header reached the file: there is no complete frame to read
        row["detail"] += "; stopped before its result file could be read"
    elif rc == 0 and not frames:
        if status == "timeout":
            row["detail"] += "; stopped before its first frame"
        elif reported:
            row["result"], row["detail"] = "FAIL", "its result holds no complete frame, labrun's record says %d" % reported
        else:
            row["detail"] += "; its result holds no complete frame"
    else:
        row["finite"], row["finite_ok"], row["frames_read"] = detail, rc == 0, frames or 0
        if rc != 0:
            why = {1: "not finite: ", 2: "result unreadable: "}.get(rc, "a frame the result indexes cannot be read: ")
            row["result"], row["detail"] = "FAIL", why + detail
        elif status == "ok" and reported and frames < reported:
            row["result"], row["detail"] = "FAIL", "its result holds %d complete frames, labrun's record says %d" % (
                frames, reported)


def repo_path(path):
    """a scenario's path relative to the repository (the key of tools/examples_allow.json), or the path as given"""
    try:
        return pathlib.Path(path).resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def check_one(labrun, labprobe, item, work, budget, allow):
    name, path = item
    out = work / (result_name(name) + ".lab")
    r = run_labrun(labrun, path, out, 2, budget)
    row = {"example": name, "seconds": round(r["seconds"], 1)}
    entry = allow.get(repo_path(path))
    if r["status"] in ("ok", "timeout"):
        if r["status"] == "ok":
            row["result"] = "stepped"
            if r["stopped"] or r["frames"] is None:
                row["detail"] = "two frames written"
            else:  # the run ended by itself inside the budget (a steady solve writes one frame)
                row["detail"] = "the run ended by itself after %d frame%s" % (r["frames"], "" if r["frames"] == 1 else "s")
        else:
            row["result"], row["detail"] = "running", "no error in the first %g s" % budget
        judge_frames(labprobe, out, r["status"], row, r.get("frames"))
        if entry:
            row["detail"] += "; allowed, but not refused here"
    else:
        limits = PLATFORM_LIMITS.get(platform.system(), [])
        if any(x in r["message"] for x in limits):
            row["result"] = "platform"
        elif entry and entry["message"] in r["message"]:
            row["result"] = "allowed"
        else:
            row["result"] = "FAIL"
        row["detail"] = r["message"] + ("  [allowed: %s]" % entry["reason"] if row["result"] == "allowed" else "")
    out.unlink(missing_ok=True)
    return row


def held_back(rel, exclude=ROOT / ".release-exclude"):
    """whether .release-exclude keeps a path out of the public tree (a folder line ending in /, or a glob); None when this
    tree has no .release-exclude (the public tree itself)"""
    if not exclude.exists():
        return None
    for line in exclude.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if (line.endswith("/") and rel.startswith(line)) or fnmatch.fnmatchcase(rel, line.replace("**", "*")):
            return True
    return False


def load_allow(path, exclude=ROOT / ".release-exclude", root=ROOT):
    """the allowlist as {scenario path: entry}, its problems (an entry without a reason or a message, or one naming a file
    that is not a tracked lab scenario) and its notes. An entry marked "held_back" names a scenario that .release-exclude
    keeps out of the public tree: where that file is absent and this tree has no .release-exclude (the public tree), the
    entry is skipped with a note; in the private tree the mark must agree with .release-exclude both ways (an entry for a
    held-back scenario without the mark would name no scenario in the public tree). `root` is the repository the
    entries are read against (the self-test passes a scratch one)."""
    if not path.exists():
        return {}, [], []
    data = json.loads(path.read_text(encoding="utf-8"))
    entries, problems, notes = {}, [], []
    names = [e.get("scenario", "") for e in data.get("entries", [])]
    tracked = set(subprocess.run(["git", "ls-files", "-z", "--"] + names, cwd=root, capture_output=True, text=True).stdout.split("\0"))
    for e in data.get("entries", []):
        s = e.get("scenario", "")
        hb = held_back(s, exclude) if s else None
        if not str(e.get("reason", "")).strip() or not str(e.get("message", "")).strip():
            problems.append("%s: an entry needs a reason and the message of its refusal" % (s or "(no scenario)"))
        elif e.get("held_back") and hb is False:
            problems.append("%s: the entry says held_back, but .release-exclude does not keep it out of the public tree" % s)
        elif not e.get("held_back") and hb:
            problems.append("%s: .release-exclude keeps it out of the public tree, and the entry does not say held_back" % s)
        elif s not in tracked or not is_scenario(root / s):
            if e.get("held_back") and hb is None and not (root / s).exists():
                notes.append("%s: held back from this tree, its entry skipped" % s)
            else:
                problems.append("%s: the entry names no tracked lab scenario" % (s or "(no scenario)"))
        else:
            entries[s] = e
    return entries, problems, notes


def selftest(labprobe):
    """the finite check on write_lab results with a planted NaN and infinity, and the result names (criterion (m))"""
    sys.path.insert(0, str(ROOT / "tools"))
    from campaigntest import write_lab  # writes a two-frame OPLAB01 result: one part of two blocks, fields p and g

    def frame_start(path, frame):
        """byte offset of a frame's time, the first of its bytes after FRAM and its size (src/lab/labio.h)"""
        b = pathlib.Path(path).read_bytes()
        pos = 8 + 4 + struct.unpack_from("<I", b, 8)[0]
        for _ in range(frame):
            assert b[pos:pos + 4] == b"FRAM"
            pos += 12 + struct.unpack_from("<Q", b, pos + 4)[0]
        assert b[pos:pos + 4] == b"FRAM"
        return pos + 12

    def field_offset(path, frame, field):
        """byte offset of the first value of a field in a frame, walking the layout of src/lab/labio.h"""
        b = pathlib.Path(path).read_bytes()
        pos = 8 + 4 + struct.unpack_from("<I", b, 8)[0]
        for _ in range(frame + 1):
            assert b[pos:pos + 4] == b"FRAM"
            size = struct.unpack_from("<Q", b, pos + 4)[0]
            start, pos = pos + 12, pos + 12 + size
        i = b.index(b"FELD" + field.encode().ljust(48, b"\0"), start, pos)
        return i + 4 + 48 + 4 + 8

    ok = True
    with tempfile.TemporaryDirectory(prefix="examples_check_selftest_") as w:
        w = pathlib.Path(w)
        for name, frame, value in (("nan_in_frame_1.lab", 1, float("nan")), ("inf_in_frame_0.lab", 0, float("inf")),
                                   ("clean.lab", None, None)):
            f = w / name
            write_lab(f, [0.0, 0.5])
            if frame is not None:
                data = bytearray(f.read_bytes())
                struct.pack_into("<f", data, field_offset(f, frame, "p") + 4 * 7, value)
                f.write_bytes(bytes(data))
            p = subprocess.run([str(labprobe), str(f), "--finite"], capture_output=True, text=True)
            lines = p.stdout.strip().splitlines() or [""]
            if frame is None:
                good = p.returncode == 0 and lines[-1].startswith("finite: 2 frames") and lines[-1].endswith("all finite")
            else:
                kind = "(1 NaN, 0 infinite)" if math.isnan(value) else "(0 NaN, 1 infinite)"
                good = (p.returncode == 1 and sum("not finite" in ln for ln in lines) == 1
                        and any(ln.startswith("frame %d part flow field p: 1 of " % frame) and ln.endswith(kind) for ln in lines))
            ok = ok and good
            print("%-20s labprobe --finite exit %d: %s  %s" % (name, p.returncode, " | ".join(lines), "PASS" if good else "FAIL"))
        # a run stopped before its first frame leaves its header alone: labprobe reads 0 frames of it and exits 0, and
        # the row of a running example does not count it as read; the clean result above is counted with its 2 frames
        head_only = w / "header_only.lab"
        write_lab(head_only, [])
        p = subprocess.run([str(labprobe), str(head_only), "--finite"], capture_output=True, text=True)
        lines = p.stdout.strip().splitlines() or [""]
        rows = [{"detail": "no error in the first 3 s"}, {"detail": "two frames written"}]
        judge_frames(labprobe, head_only, "timeout", rows[0])
        judge_frames(labprobe, w / "clean.lab", "ok", rows[1])
        good = (p.returncode == 0 and lines[-1].startswith("finite: 0 frames") and "finite" not in rows[0]
                and rows[0]["detail"].endswith("; stopped before its first frame")
                and rows[1].get("finite_ok") is True and rows[1].get("frames_read") == 2)
        ok = ok and good
        print("%-20s labprobe --finite exit %d: %s; not counted as read (%s), the clean result counted with %s frames  %s"
              % (head_only.name, p.returncode, lines[-1], rows[0]["detail"], rows[1].get("frames_read"),
                 "PASS" if good else "FAIL"))
        a, b = "validation/study_a/pass2/flow_L1.json", "validation/study_a/pass4/flow_L1.json"
        good = result_name(a) != result_name(b) and "/" not in result_name(a) + result_name(b)
        ok = ok and good
        print("two scenarios of one name in two folders give the results %s.lab and %s.lab  %s" % (
            result_name(a), result_name(b), "PASS" if good else "FAIL"))
        # the allowlist's key of an example of the default run (named by its stem there) is its path in the repository
        key = repo_path(ROOT / "examples" / "lab" / ".." / "lab" / "apophis_flyby.json")
        good = key == "examples/lab/apophis_flyby.json"
        ok = ok and good
        print("the allowlist key of examples/lab/apophis_flyby.json in the default run: %s  %s" % (key, "PASS" if good else "FAIL"))
        # an indexed frame that does not parse (part kind 99 in frame 1) after a NaN in frame 0: labprobe exits 3,
        # still names the NaN, and the result fails whether the run was stepped or running (the review's addition)
        broken = w / "nan_then_malformed.lab"
        write_lab(broken, [0.0, 0.5])
        data = bytearray(broken.read_bytes())
        struct.pack_into("<f", data, field_offset(broken, 0, "p") + 4 * 7, float("nan"))
        struct.pack_into("<i", data, frame_start(broken, 1) + 8 + 4, 99)
        broken.write_bytes(bytes(data))
        p = subprocess.run([str(labprobe), str(broken), "--finite"], capture_output=True, text=True)
        lines = (p.stdout + p.stderr).strip().splitlines() or [""]
        rows = [{"result": "running", "detail": "no error in the first 3 s"}, {"result": "stepped", "detail": "two frames written"}]
        judge_frames(labprobe, broken, "timeout", rows[0])
        judge_frames(labprobe, broken, "ok", rows[1], 2)
        good = (p.returncode == 3 and any(ln.startswith("frame 0 part flow field p: 1 of ") and ln.endswith("(1 NaN, 0 infinite)")
                                          for ln in lines)
                and any(ln.startswith("labprobe: frame 1:") for ln in lines)
                and any(ln.startswith("finite: 1 frames read before frame 1") for ln in lines)
                and all(r["result"] == "FAIL" and "cannot be read" in r["detail"] for r in rows))
        ok = ok and good
        print("%-20s labprobe --finite exit %d: %s; running %s, stepped %s  %s" % (
            broken.name, p.returncode, " | ".join(lines), rows[0]["result"], rows[1]["result"], "PASS" if good else "FAIL"))
        # a stepped run's result must hold the frames labrun's record says it wrote
        one = w / "one_frame.lab"
        write_lab(one, [0.0])
        rows = [{"result": "stepped", "detail": "two frames written"} for _ in range(3)]
        judge_frames(labprobe, one, "ok", rows[0], 2)
        judge_frames(labprobe, one, "ok", rows[1], 1)
        judge_frames(labprobe, w / "no_such_result.lab", "ok", rows[2], 2)
        good = (rows[0]["result"] == "FAIL" and "holds 1 complete frames, labrun's record says 2" in rows[0]["detail"]
                and rows[1]["result"] == "stepped" and rows[1].get("frames_read") == 1
                and rows[2]["result"] == "FAIL" and "no result file" in rows[2]["detail"])
        ok = ok and good
        print("the frames labrun's record says: 1 frame for 2 %s, 1 for 1 %s, no file for 2 %s  %s" % (
            rows[0]["result"], rows[1]["result"], rows[2]["result"], "PASS" if good else "FAIL"))
        # the allowlist's own rules, on a scratch repository with its own .release-exclude, so that they do not depend on
        # the tree the self-test runs in (the public tree has no .release-exclude and no docs/media/research)
        repo = w / "repo"
        (repo / "lab").mkdir(parents=True)
        (repo / "held").mkdir()
        domain = sorted(DOMAINS)[0]
        (repo / "lab" / "ok.json").write_text(json.dumps({"domain": domain}))
        (repo / "lab" / "notes.json").write_text(json.dumps({"title": "not a scenario"}))
        (repo / "held" / "x.json").write_text(json.dumps({"domain": domain}))
        git = subprocess.run(["git", "init", "-q"], cwd=repo, capture_output=True, text=True)
        git = git.returncode == 0 and subprocess.run(["git", "add", "lab", "held"], cwd=repo, capture_output=True).returncode == 0
        ex, no_ex = repo / ".release-exclude", repo / "no-release-exclude"
        ex.write_text("# the self-test's own list\nheld/\ngone/\n")

        def entry(scenario, reason="y", **kw):
            return dict({"scenario": scenario, "message": "x", "reason": reason}, **kw)

        kept = [entry("lab/ok.json"), entry("held/x.json", held_back=True)]
        bad = [entry("lab/ok.json", reason=" "), entry("lab/no_such.json"), entry("lab/notes.json"),
               entry("lab/ok.json", held_back=True), entry("held/x.json"), entry("gone/y.json", held_back=True)]
        (w / "allow.json").write_text(json.dumps({"entries": kept + bad}))
        entries, problems, notes = load_allow(w / "allow.json", exclude=ex, root=repo)
        good = git and sorted(entries) == ["held/x.json", "lab/ok.json"] and len(problems) == 6 and not notes
        ok = ok and good
        print("allowlist with a .release-exclude: %d entries kept, %d refused (%s)  %s" % (
            len(entries), len(problems), "; ".join(problems), "PASS" if good else "FAIL"))
        # without a .release-exclude (the public tree) a held-back entry whose file is absent is skipped, one present is
        # kept, and an entry without the mark that names no scenario still fails
        (w / "allow2.json").write_text(json.dumps({"entries": [entry("gone/y.json", held_back=True),
                                                                entry("held/x.json", held_back=True), entry("lab/missing.json")]}))
        entries, problems, notes = load_allow(w / "allow2.json", exclude=no_ex, root=repo)
        good = git and list(entries) == ["held/x.json"] and len(problems) == 1 and len(notes) == 1
        ok = ok and good
        print("allowlist without a .release-exclude: %d kept, skipped (%s), refused (%s)  %s" % (
            len(entries), "; ".join(notes), "; ".join(problems), "PASS" if good else "FAIL"))
    print("examples_check selftest: %s" % ("passed" if ok else "FAILED"))
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--labrun", default=str(ROOT / "build" / "labrun"))
    ap.add_argument("--labprobe", default=str(ROOT / "build" / "labprobe"))
    ap.add_argument("--dir", default=str(ROOT / "examples" / "lab"))
    ap.add_argument("--all-tracked", action="store_true", help="every tracked lab scenario instead of --dir")
    ap.add_argument("--list", action="store_true", help="print the scenarios that would be started, and stop")
    ap.add_argument("--selftest", action="store_true", help="the finite check and the result names on planted files")
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--budget", type=float, default=4.0, help="seconds an example may compute before it counts as running")
    ap.add_argument("--only", nargs="*", default=[], help="a scenario's stem or file name; with --all-tracked also its path")
    ap.add_argument("--json", help="write the table here")
    a = ap.parse_args()
    labrun, labprobe = pathlib.Path(a.labrun), pathlib.Path(a.labprobe)
    if a.all_tracked:
        items = [(rel, ROOT / rel) for rel in tracked_scenarios()]
        if a.only:
            items = [it for it in items if {it[0], it[1].stem, it[1].name} & set(a.only)]
    else:
        items = [(f.stem, f) for f in sorted(pathlib.Path(a.dir).glob("*.json"))]
        if a.only:
            items = [it for it in items if {it[1].stem, it[1].name} & set(a.only)]
    if a.list:
        for name, _ in items:
            print(name)
        print("examples_check: %d scenarios" % len(items))
        return 0
    for prog, what in ((labrun, "build/labrun"), (labprobe, "build/labprobe")):
        if not prog.exists():
            print("examples_check: %s is not built (make %s)" % (prog, what), file=sys.stderr)
            return 2
    if a.selftest:
        return selftest(labprobe)
    if not items:
        print("examples_check: no examples in %s" % ("the tracked files" if a.all_tracked else a.dir), file=sys.stderr)
        return 2
    allow, allow_problems, allow_notes = load_allow(ALLOW)
    t0 = time.time()
    with tempfile.TemporaryDirectory(prefix="examples_check_") as w:
        work = pathlib.Path(w)
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, a.jobs)) as ex:
            rows = list(ex.map(lambda it: check_one(labrun, labprobe, it, work, a.budget, allow), items))
    width = max(len(r["example"]) for r in rows)
    for r in rows:
        print("%-*s  %-8s  %5.1f s  %s" % (width, r["example"], r["result"], r["seconds"], r["detail"][:150]))
    for p in allow_problems:
        print("FAIL  tools/examples_allow.json: " + p)
    for p in allow_notes:
        print("note  tools/examples_allow.json: " + p)
    counts = {}
    for r in rows:
        counts[r["result"]] = counts.get(r["result"], 0) + 1
    read = [r for r in rows if "finite" in r]  # the results with at least one complete frame (judge_frames)
    print("examples_check: %d %s in %.0f s (%s): %s; frames of %d results read (%d frames), %d of them finite" % (
        len(rows), "tracked scenarios" if a.all_tracked else "examples", time.time() - t0, platform.system(),
        ", ".join("%d %s" % (n, k) for k, n in sorted(counts.items())), len(read),
        sum(r["frames_read"] for r in read), sum(1 for r in read if r["finite_ok"])))
    if a.json:
        pathlib.Path(a.json).write_text(json.dumps(rows, indent=1) + "\n")
    return 1 if counts.get("FAIL") or allow_problems else 0


if __name__ == "__main__":
    sys.exit(main())
