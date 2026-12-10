#!/usr/bin/env python3
"""The physics kernel's examples on both sparse backends, compared (docs/lab/kernel.md, "Without Accelerate", S4 to S6).

    python3 tools/kernel_backends.py [--labrun build/labrun] [--base-labrun OLD/labrun] [--work DIR] [--json FILE]
                                     [--only kernel_cantilever ...] [--keep]

Each examples/lab/kernel_*.json runs at full length through labrun twice: on the default backend (Accelerate on macOS)
and with OPENPHYSICS_SPARSE=builtin (the engine's supernodal Cholesky). With --base-labrun, a third time on that labrun
(a build of an earlier commit) on its default backend. Criteria, written on 2026-11-07 before the first run:
  S4  every number of OUT.lab.kernel.json agrees, |a - b| <= 1e-8 max(|a|, M), M the largest magnitude of the same key
      in the first record (1e-6 for kernel_ball_on_block, contact); times (keys ending _s, seconds), factor_mb and
      sparse_solver left out, and the places of extremes (keys ending _at_m), judged through their values; every other
      count equal, except a loop stopped by a tolerance (the fixed point's solver.iterations_max), which may take one
      more or one fewer, and the contact's Newton and multiplier counts (results.contact.newton_iterations and
      multiplier_updates), which may differ; the contact's factorizations are judged equal (the fix of 2026-11-08). The fixed point's last update (last_change,
      last_relative_change) is printed and not judged (the note of 2026-11-07 in docs/lab/kernel.md). Amended after its
      first run (the second note of 2026-11-07): frames within 2^-23 of each field's largest magnitude (one step of
      single precision, 1e-6 for contact), and reaction_n and force_n judged against at least their boundary's area times
      the body's largest von Mises stress. Narrowed at the review (the review's note of 2026-11-07), as written and as
      amended: M is the largest magnitude at the same place in the record, list indices taken together
      (series.*.integral.T), not under the same last name; and the floor of a reaction applies only where that
      boundary's largest component in the first record is below 1e-6 of its area times the largest von Mises stress.
      Both verdicts are printed; the exit status follows the amended ones. labdiff of the two results within 1e-8 of each field's
      largest magnitude (1e-6 for contact). An example that convects is refused on the built-in backend, by name.
  S5  the built-in factor (factor_mb) at most 3 times Accelerate's.
  S6  the default backend against --base-labrun: every number equal but times; a number in which two runs of the base
      build differ is judged by S4's tolerance instead (pass --base-labrun twice the same to see that spread). Amended
      after its first run (the third note of 2026-11-07): Accelerate does not repeat itself bit for bit, so every number
      is judged by S4's (amended) tolerance, and the base build's own run-to-run difference is printed beside it.
On a system without Accelerate both runs are the built-in backend and S4 compares it with itself.
Exit 0 when every criterion holds."""
import argparse
import json
import math
import os
import pathlib
import re
import subprocess
import sys
import tempfile
import time

ROOT = pathlib.Path(__file__).resolve().parent.parent
TIMES = ("seconds",)                                  # and every key ending _s
NOT_JUDGED = ("last_change", "last_relative_change")  # the fixed point's last update (the note of 2026-11-07)
# S4 as written: the fixed point's iterations (solver.iterations_max, the most any step took) may take one more or one
# fewer, and the contact's Newton and multiplier counts may differ; every other count is equal, the contact's
# factorizations among them (the fix of 2026-11-08: the first runs also excused results.contact.factorizations and any
# key named iterations, wider than S4, with no verdict changed by it)
TOL_ITERATIONS = (("solver", "iterations_max"), ("solver", "iterations"))
CONTACT_COUNTS = (("results", "contact", "newton_iterations"), ("results", "contact", "multiplier_updates"))


def leaves(v, path=()):
    if isinstance(v, dict):
        for k, x in v.items():
            yield from leaves(x, path + (k,))
    elif isinstance(v, list):
        for i, x in enumerate(v):
            yield from leaves(x, path + (str(i),))
    else:
        yield path, v


def last_key(path):
    for p in reversed(path):
        if not p.isdigit():
            return p
    return ""


def place(path):
    """the place of a number in the record, its list indices taken together ('series.*.integral.T'): the scale M of
    S4 is the largest magnitude at the same place (the review's note of 2026-11-07; the first run took the last name)"""
    return tuple("*" if q.isdigit() else q for q in path)


FRAME_STEP = 2.0 ** -23  # one step of single precision, in which the frames are stored (the amendment of 2026-11-07)


ROUNDOFF_REACTION = 1e-6  # below this share of area times peak stress a reaction is round-off (the review's note)


def force_floor(rec, p):
    """the amendment of 2026-11-07: a reaction or contact force is judged against at least its boundary's area times the
    body's largest von Mises stress (0 where the record has neither)"""
    if len(p) < 2 or p[0] != "boundaries":
        return 0.0
    area = (rec.get("boundaries", {}).get(p[1]) or {}).get("area_m2") or 0.0
    vm = (rec.get("results") or {}).get("max_von_mises_pa") or 0.0
    return abs(area * vm)


def compare(a, b, tol, contact, exact=False, spread=(), amended=False):
    """S4's comparison of two records (S6's with exact: every number equal but times, sparse_solver new, except the
    paths in spread, where two runs of the base build differ, judged by S4's tolerance tol);
    returns (worst relative difference, failures, numbers printed and not judged)"""
    A, B = dict(leaves(a)), dict(leaves(b))
    M = {}  # the largest magnitude at each place of the first record (the review's note of 2026-11-07)
    for p, v in A.items():
        if isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v):
            M[place(p)] = max(M.get(place(p), 0.0), abs(v))
    worst, bad, shown = 0.0, [], []
    for p in sorted(set(A) | set(B)):
        k, name = last_key(p), ".".join(p)
        if p[:1] == ("scenario",) or k in TIMES or k.endswith("_s") or k == "sparse_solver":
            continue
        s4 = not exact or p in spread  # S4's rules: also for S6's numbers that differ among the base build's own runs
        if s4 and (k == "factor_mb" or any(q.endswith("_at_m") for q in p)):
            continue
        if p not in A or p not in B:
            bad.append("%s only in one record" % name)
            continue
        x, y = A[p], B[p]
        if s4 and k in NOT_JUDGED:
            shown.append("%s: %.6g against %.6g" % (name, x, y))
            continue
        if isinstance(x, (bool, str)) or x is None or isinstance(y, (bool, str)) or y is None:
            if x != y:
                bad.append("%s: %r against %r" % (name, x, y))
            continue
        if not exact and contact and p in CONTACT_COUNTS:
            shown.append("%s: %g against %g" % (name, x, y))
            continue
        if not exact and p in TOL_ITERATIONS:
            if abs(x - y) > 1:
                bad.append("%s: %g against %g" % (name, x, y))
            elif x != y:
                shown.append("%s: %g against %g" % (name, x, y))
            continue
        if not (math.isfinite(x) and math.isfinite(y)):
            if not (x == y or (math.isnan(x) and math.isnan(y))):
                bad.append("%s: %r against %r" % (name, x, y))
            continue
        scale = max(abs(x), M.get(place(p), 0.0))
        if amended and k in ("reaction_n", "force_n"):
            fl = force_floor(a, p)  # the floor only where the boundary's reaction is itself round-off (the review)
            if M.get(place(p), 0.0) < ROUNDOFF_REACTION * fl:
                scale = max(scale, fl)
        d = abs(x - y) / scale if scale > 0 else abs(x - y)
        worst = max(worst, d)
        if d > (tol if not exact or p in spread else 0.0):
            bad.append("%s: %.17g against %.17g (%.2e)" % (name, x, y, d))
    return worst, bad, shown


def run(labrun, scenario, out, env_extra, reuse=False):
    rec = pathlib.Path(str(out) + ".kernel.json")
    if reuse and rec.exists() and pathlib.Path(out).exists():  # a result kept by an earlier --keep run
        r = json.loads(rec.read_text())
        return {"ok": True, "seconds": r.get("results", {}).get("wall_s", 0.0), "message": "(kept)", "record": r}
    if reuse and pathlib.Path(str(out) + ".refused").exists():
        return {"ok": False, "seconds": 0.0, "message": pathlib.Path(str(out) + ".refused").read_text(), "record": None}
    env = dict(os.environ)
    env.pop("OPENPHYSICS_SPARSE", None)
    env.update(env_extra)
    t = time.time()
    p = subprocess.run([str(labrun), str(scenario), str(out), "--quiet"], capture_output=True, text=True, env=env, cwd=ROOT)
    msg = (p.stderr or "").strip().splitlines()
    if p.returncode != 0:
        pathlib.Path(str(out) + ".refused").write_text(msg[-1] if msg else "")
    return {"ok": p.returncode == 0, "seconds": time.time() - t, "message": msg[-1] if msg else "",
            "record": json.loads(rec.read_text()) if p.returncode == 0 and rec.exists() else None}


def labdiff(a, b):
    p = subprocess.run([str(ROOT / "build" / "labdiff"), str(a), str(b)], capture_output=True, text=True)
    lines = p.stdout.strip().splitlines()
    try:
        last = json.loads(lines[-1])
    except (IndexError, ValueError):
        return None, p.stderr.strip()
    return last.get("largest_relative_difference"), "; ".join(l.strip() for l in lines[:-1])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--labrun", default=str(ROOT / "build" / "labrun"))
    ap.add_argument("--base-labrun", action="append", default=[])
    ap.add_argument("--work")
    ap.add_argument("--json")
    ap.add_argument("--only", nargs="*", default=[])
    ap.add_argument("--keep", action="store_true", help="keep the results in --work")
    ap.add_argument("--reuse", action="store_true", help="judge the results kept in --work instead of running again")
    a = ap.parse_args()
    files = sorted((ROOT / "examples" / "lab").glob("kernel_*.json"))
    if a.only:
        files = [f for f in files if f.stem in a.only]
    work = pathlib.Path(a.work) if a.work else pathlib.Path(tempfile.mkdtemp(prefix="kernel_backends_"))
    work.mkdir(parents=True, exist_ok=True)
    rows, failures, written_failures = [], 0, 0
    for f in files:
        sc = json.loads(f.read_text())
        convects = any("convection" in (v or {}) for v in (sc.get("fields") or {}).values())
        contact = "contact" in f.read_text()
        tol = 1e-6 if contact else 1e-8
        row = {"example": f.stem, "convects": convects, "contact": contact, "tolerance": tol}
        A = run(a.labrun, f, work / (f.stem + ".acc.lab"), {}, a.reuse)
        B = run(a.labrun, f, work / (f.stem + ".bi.lab"), {"OPENPHYSICS_SPARSE": "builtin"}, a.reuse)
        row["default"] = {k: A[k] for k in ("ok", "seconds", "message")}
        row["builtin"] = {k: B[k] for k in ("ok", "seconds", "message")}
        verdicts, written = {}, {}  # written: S4 as written before its first run, printed beside the amended verdicts
        if convects and A["record"] and A["record"]["results"].get("sparse_solver", "").startswith("Accelerate"):
            verdicts["S4 refused by name on the built-in backend"] = not B["ok"] and "not symmetric" in B["message"]
        elif not A["ok"] or not B["ok"]:
            verdicts["S4 both ran"] = False
        else:
            ra, rb = A["record"], B["record"]
            worst, bad, shown = compare(ra, rb, tol, contact)
            row["s4_worst_relative"], row["s4_failures"], row["s4_not_judged"] = worst, bad[:20], shown
            written["S4 records within %g, as written" % tol] = not bad
            worst2, bad2, _ = compare(ra, rb, tol, contact, amended=True)
            row["s4_amended_worst_relative"], row["s4_amended_failures"] = worst2, bad2[:20]
            verdicts["S4 records within %g, amended" % tol] = not bad2
            ld, detail = labdiff(work / (f.stem + ".acc.lab"), work / (f.stem + ".bi.lab"))
            row["labdiff"], row["labdiff_fields"] = ld, detail
            written["S4 frames within %g (labdiff), as written" % tol] = ld is not None and ld <= tol
            verdicts["S4 frames within %.2g (labdiff), amended" % max(tol, FRAME_STEP)] = ld is not None and ld <= max(tol, FRAME_STEP)
            fa, fb = ra["results"].get("factor_mb", 0), rb["results"].get("factor_mb", 0)
            row["factor_mb"] = {"default": fa, "builtin": fb, "ratio": fb / fa if fa else None}
            row["solve_s"] = {"default": ra["results"].get("solve_s"), "builtin": rb["results"].get("solve_s")}
            row["sparse_solver"] = {"default": ra["results"].get("sparse_solver"), "builtin": rb["results"].get("sparse_solver")}
            if ra["results"].get("sparse_solver", "").startswith("Accelerate"):
                verdicts["S5 built-in factor at most 3 times Accelerate's"] = fa > 0 and fb <= 3 * fa
        bases = [run(base, f, work / (f.stem + ".base%d.lab" % i), {}, a.reuse) for i, base in enumerate(a.base_labrun)]
        row["base"] = [{k: C[k] for k in ("ok", "seconds", "message")} for C in bases]
        spread, frames_spread = set(), False
        good = [i for i, C in enumerate(bases) if C["ok"]]
        for i in good[1:]:  # where the base build's own runs differ (Accelerate does not repeat itself bit for bit)
            CA, CB = dict(leaves(bases[good[0]]["record"])), dict(leaves(bases[i]["record"]))
            spread |= {p for p in CA if p in CB and CA[p] != CB[p]}
            ld0, _ = labdiff(work / (f.stem + ".base%d.lab" % good[0]), work / (f.stem + ".base%d.lab" % i))
            frames_spread = frames_spread or (ld0 or 0) > 0
        if len(good) > 1:
            row["base_spread"] = {"numbers": len(spread), "frames": frames_spread}
        for i, C in enumerate(bases):
            if A["ok"] and C["ok"]:
                worst, bad, _ = compare(C["record"], A["record"], tol, False, exact=True, spread=spread, amended=True)
                row["base"][i]["worst_relative"], row["base"][i]["failures"] = worst, bad[:20]
                ld, _ = labdiff(work / (f.stem + ".base%d.lab" % i), work / (f.stem + ".acc.lab"))
                row["base"][i]["labdiff"] = ld
                written["S6 equal to base run %d (base spread by S4), as written" % i] = not bad and ld is not None and ld <= (max(tol, FRAME_STEP) if frames_spread else 0.0)
                w2, bad2, _ = compare(C["record"], A["record"], tol, False, amended=True)  # the third note of 2026-11-07
                row["base"][i]["s4_worst_relative"], row["base"][i]["s4_failures"] = w2, bad2[:20]
                verdicts["S6 within S4's tolerance of base run %d, amended" % i] = not bad2 and ld is not None and ld <= max(tol, FRAME_STEP)
            else:
                verdicts["S6 base run %d ran as the default did" % i] = A["ok"] == C["ok"]
        if len(good) > 1:  # the base build's own run-to-run difference, by S4's rules, for comparison
            row["base_spread"]["s4_worst_relative"] = compare(bases[good[0]]["record"], bases[good[1]]["record"], 1.0, False, amended=True)[0]
        row["verdicts"], row["verdicts_as_written"] = verdicts, written
        for name, ok in written.items():
            print("%-28s %-52s %s" % (f.stem, name, "pass" if ok else "fail (the note of 2026-11-07)"))
            written_failures += not ok
        for name, ok in verdicts.items():
            print("%-28s %-52s %s" % (f.stem, name, "pass" if ok else "FAIL"))
            failures += not ok
        if "s4_worst_relative" in row:
            print("%-28s worst %.2e, labdiff %s, factor %.1f / %.1f MB, solve %.2f / %.2f s (default / built-in)" % (
                f.stem, row["s4_worst_relative"], row["labdiff"], row["factor_mb"]["default"], row["factor_mb"]["builtin"],
                row["solve_s"]["default"] or 0, row["solve_s"]["builtin"] or 0))
        for b in row.get("s4_failures", []):
            print("    " + b)
        for b in row.get("s4_not_judged", []):
            print("    (not judged) " + b)
        if "base_spread" in row:
            print("    the base build's runs differ among themselves in %d numbers%s (worst %.2e by S4's rules)" % (
                row["base_spread"]["numbers"], " and in the frames" if row["base_spread"]["frames"] else "",
                row["base_spread"].get("s4_worst_relative", float("nan"))))
        for i, c in enumerate(row.get("base", [])):
            if "worst_relative" in c:
                print("    base run %d against the default: worst %.2e by S4's rules, labdiff %s" % (i, c.get("s4_worst_relative", float("nan")), c.get("labdiff")))
            for b in c.get("failures", []):
                print("    base %d, as written: %s" % (i, b))
        if not B["ok"]:
            print("    built-in: " + B["message"][:300])
        sys.stdout.flush()
        rows.append(row)
        if not a.keep:
            for p in work.glob(f.stem + ".*"):
                p.unlink()
    if a.json:
        pathlib.Path(a.json).write_text(json.dumps(rows, indent=1) + "\n")
    if not a.keep and not a.work:
        try:
            work.rmdir()
        except OSError:
            pass
    print("kernel_backends: %s (%d failures, %d examples; S4 and S6 as written before their first run: %d failures, the notes of 2026-11-07)" % (
        "FAIL" if failures else "pass", failures, len(rows), written_failures))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
