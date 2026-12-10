#!/usr/bin/env python3
"""logcompare.py - every number of a test log against the same test's log from other code, line by line.

The "same numbers" criteria (docs/contracts/lpbf-build.md section 18 C2, docs/analysis.md "The direct solver" S2) ask
that every number a suite prints agrees with a run of the code before a change within a relative tolerance. This reads
two logs, pairs their lines (lines whose text without the numbers is the same, in order, through difflib), and compares
the numbers of each pair: |a - b| / max(|a|, |b|), zero when both are zero.

    python3 tools/logcompare.py BEFORE.log AFTER.log [--tol 1e-9] [--ignore REGEX]...

It prints how many numbers it compared, every line with a number beyond the tolerance (before and after), and the lines
that have no partner. It decides nothing about why a number moved: a wall-clock second, a solver's own diagnostics or a
round-off quantity is for the reader to name, as the criteria say. Exit 0 when nothing differs beyond the tolerance and
every line has its partner, 1 otherwise.
"""
import argparse
import difflib
import re
import sys

NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?|[-+]?(?:inf|nan)\b")


def skeleton(line):
    return NUM.sub("#", line.rstrip("\n"))


def numbers(line):
    out = []
    for m in NUM.finditer(line):
        try:
            out.append(float(m.group(0)))
        except ValueError:
            pass
    return out


def rel(a, b):
    if a == b:
        return 0.0
    if a != a or b != b:  # nan
        return float("inf")
    s = max(abs(a), abs(b))
    return abs(a - b) / s if s > 0 else 0.0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("before")
    ap.add_argument("after")
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--ignore", action="append", default=[], help="skip lines matching this regular expression (both logs)")
    a = ap.parse_args()
    ign = [re.compile(r) for r in a.ignore]

    def load(p):
        with open(p, errors="replace") as f:
            return [l.rstrip("\n") for l in f if not any(r.search(l) for r in ign)]

    A, B = load(a.before), load(a.after)
    sa, sb = [skeleton(l) for l in A], [skeleton(l) for l in B]
    sm = difflib.SequenceMatcher(None, sa, sb, autojunk=False)
    compared = differ = 0
    unmatched = []
    rows = []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal" or (tag == "replace" and i2 - i1 == j2 - j1):
            for i, j in zip(range(i1, i2), range(j1, j2)):
                na, nb = numbers(A[i]), numbers(B[j])
                if len(na) != len(nb):
                    unmatched.append(("count", A[i], B[j]))
                    continue
                worst = 0.0
                for x, y in zip(na, nb):
                    compared += 1
                    r = rel(x, y)
                    if r > a.tol:
                        differ += 1
                    worst = max(worst, r)
                if worst > a.tol:
                    rows.append((worst, A[i], B[j]))
        else:
            for i in range(i1, i2):
                unmatched.append(("before only", A[i], ""))
            for j in range(j1, j2):
                unmatched.append(("after only", "", B[j]))
    print(f"{compared} numbers compared in {len(A)} and {len(B)} lines; {differ} beyond {a.tol:g} relative, on {len(rows)} lines; "
          f"{len(unmatched)} lines without a partner")
    for w, x, y in rows:
        print(f"  {w:.2e}\n    before: {x.strip()}\n    after:  {y.strip()}")
    for kind, x, y in unmatched:
        print(f"  ({kind})\n    before: {x.strip()}\n    after:  {y.strip()}")
    return 0 if not rows and not unmatched else 1


if __name__ == "__main__":
    sys.exit(main())
