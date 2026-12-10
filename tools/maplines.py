#!/usr/bin/env python3
"""The lengths docs/map/PHYSICS.md states for the files it links are the files' lengths.

    python3 tools/maplines.py [PAGE.md ...]   check (default: docs/map/PHYSICS.md)
    python3 tools/maplines.py --fix [PAGE]    rewrite every stated length that drifted, and nothing else
    python3 tools/maplines.py --selftest      a planted drift and a missing file are caught, --fix corrects the drift

PHYSICS.md tells an agent what reading a solver costs: each "Read first" link carries the file's length in lines,
written `[amg.h](../../src/fem/amg.h) (122)` or `(122 lines)`. A length is checked against the file's line count, its
newline characters, as `wc -l` counts them, with no tolerance: a stale count misleads exactly the reader the page is
for (amg.h was stated at 116 lines when it had 122). Stage D of `make check` (tools/check.sh) runs this check;
docs/release/GATES.md criterion (p).

Exit 0 when every stated length matches, 1 when any drifted or names a file that does not exist, 2 on usage errors.
"""
import os
import pathlib
import re
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
DEFAULT = ROOT / "docs" / "map" / "PHYSICS.md"
# a Markdown link to a file, then its length in brackets: [name](path) (N) or [name](path) (N lines)
STATED = re.compile(r"\[(?P<name>[^\]]+)\]\((?P<path>[^)\s]+)\)(?P<gap>\s*)\((?P<n>\d+)(?P<unit>\s+lines)?\)")


def line_count(path):
    with open(path, "rb") as f:
        return f.read().count(b"\n")


def statements(page):
    """(match, resolved path) for every stated length on the page"""
    text = page.read_text(encoding="utf-8")
    out = []
    for m in STATED.finditer(text):
        target = m.group("path").split("#", 1)[0]
        if "://" in target or not target:
            continue
        out.append((m, (page.parent / target).resolve()))
    return text, out


def check(page, fix=False, quiet=False):
    """returns (number checked, list of problems); with fix, rewrites the drifted numbers in place"""
    text, found = statements(page)
    problems, edits = [], []
    for m, path in found:
        shown = os.path.relpath(path, ROOT) if str(path).startswith(str(ROOT)) else str(path)
        if not path.is_file():
            problems.append("%s: links %s, which does not exist (stated %s)" % (page.name, shown, m.group("n")))
            continue
        actual = line_count(path)
        if actual != int(m.group("n")):
            problems.append("%s: %s stated %s lines, has %d" % (page.name, shown, m.group("n"), actual))
            edits.append((m.start("n"), m.end("n"), str(actual)))
    if fix and edits:
        for a, b, new in sorted(edits, reverse=True):
            text = text[:a] + new + text[b:]
        page.write_text(text, encoding="utf-8")
    return len(found), problems, len(edits)


def selftest():
    with tempfile.TemporaryDirectory(prefix="maplines_selftest_") as d:
        d = pathlib.Path(d)
        (d / "src").mkdir()
        (d / "src" / "a.h").write_text("one\ntwo\nthree\n")
        (d / "src" / "b.c").write_text("x\n" * 10)
        page = d / "page.md"
        good = "Read [a.h](src/a.h) (3) and [b.c](src/b.c) (10 lines); [web](https://example.org/x.h) (5) is skipped.\n"
        page.write_text(good)
        n, probs, _ = check(page)
        ok = n == 2 and not probs
        print("a correct page: %d lengths, %d problems %s" % (n, len(probs), "PASS" if ok else "FAIL"))
        page.write_text(good.replace("(3)", "(4)") + "Also [gone.h](src/gone.h) (7).\n")
        n, probs, _ = check(page)
        caught = (n == 3 and len(probs) == 2 and any("a.h stated 4 lines, has 3" in p for p in probs)
                  and any("gone.h, which does not exist" in p for p in probs))
        print("a planted drift and a missing file: %s %s" % (probs, "PASS" if caught else "FAIL"))
        check(page, fix=True)
        fixed_text = page.read_text()
        n, probs, _ = check(page)
        fixed = ("[a.h](src/a.h) (3)" in fixed_text and "(10 lines)" in fixed_text and len(probs) == 1
                 and "gone.h" in probs[0])
        print("after --fix: the length is 3 again, the missing file still reported %s" % ("PASS" if fixed else "FAIL"))
        if ok and caught and fixed:
            print("maplines selftest: passed")
            return 0
        print("maplines selftest: FAILED")
        return 1


def main(argv):
    if "--selftest" in argv:
        return selftest()
    fix = "--fix" in argv
    pages = [pathlib.Path(a) for a in argv if not a.startswith("--")] or [DEFAULT]
    bad = [a for a in argv if a.startswith("--") and a != "--fix"]
    if bad:
        print("maplines: unknown option %s" % bad[0], file=sys.stderr)
        return 2
    total, problems, fixed = 0, [], 0
    for page in pages:
        n, probs, nfix = check(page, fix=fix)
        total += n
        problems += probs
        fixed += nfix
    for p in problems:
        print("  " + p)
    if fix and fixed:
        print("maplines: rewrote %d stated length(s)" % fixed)
        problems = [p for p in problems if "does not exist" in p]
    if problems:
        print("maplines: %d lengths stated, %d wrong or missing" % (total, len(problems)))
        return 1
    print("maplines: %d lengths stated, all match the files" % total)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
