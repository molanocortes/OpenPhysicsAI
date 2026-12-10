#!/usr/bin/env python3
"""The other systems' branch of the kernel's sparse solve, run on a Mac (docs/lab/kernel.md, "Without Accelerate", S7).

    python3 tools/spdirect_noaccel.py [--work build/noacc] [--json FILE]

What a Linux build compiles of src/lab/magnet/spdirect.c and src/lab/kernel/kn_lu.c is their branch without Accelerate;
SPDIRECT_NO_ACCELERATE selects it on macOS. This compiles the two files that way, links build/spdirecttest and
build/labrun again with those two objects in place of the usual ones (the link lines `make -n` prints), and checks:
  (1) neither object refers to a symbol of Accelerate's sparse solvers (nm: no name with "Sparse");
  (2) that spdirecttest passes and says it has no Accelerate (S1 and S2 on the built-in backend alone);
  (3) kernel_cantilever (elasticity) and kernel_fuel_rod (the scenario's own fields, in time) run through that labrun,
      and their records and frames are the same in every number but times as build/labrun's with
      OPENPHYSICS_SPARSE=builtin, which runs the same code chosen at run time;
  (4) a field that convects (kerneltest's K14) is refused before its mesh, naming its field, saying it is not
      symmetric and that it needs macOS for now, with no result file.
3D magnetics is not checked: its gate is the system (__APPLE__ in mg_scenario.c), which this switch does not change.
This is not the Linux run of S7, which waits for the compute node or CI. Needs macOS, MFEM (make mfem) and
build/labrun, build/labdiff and build/spdirecttest built. Exit 0 when every check holds, 1 when one fails, 2 when it
cannot run. Added 2026-11-07; its expectation, identical numbers, was first seen in an exploratory run that day."""
import argparse
import json
import os
import pathlib
import platform
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
SWAP = {"build/obj/lab/magnet/spdirect.o": "spdirect.o", "build/obj/lab/kernel/kn_lu.o": "kn_lu.o"}
EXAMPLES = ("kernel_cantilever", "kernel_fuel_rod")
K14 = ('{"domain":"kernel","title":"K14","mesh":{"box":{"size_m":[1,0.1,0.1],"cells":[80,1,1]}},"order":2,'
       '"fields":{"u":{"diffusion":0.1,"convection":[1,0,0]}},'
       '"boundaries":[{"name":"in","where":{"plane":["x",0]},"value":{"u":0}},'
       '{"name":"out","where":{"plane":["x",1]},"value":{"u":1}}],"run":{"frames":false}}')


def leaves(v, path=""):
    if isinstance(v, dict):
        for k, x in v.items():
            yield from leaves(x, path + "." + k)
    elif isinstance(v, list):
        for i, x in enumerate(v):
            yield from leaves(x, "%s[%d]" % (path, i))
    else:
        yield path, v


def is_time(key):
    last = key.rsplit(".", 1)[-1]
    return last.endswith("_s") or "seconds" in last or last in ("created", "date", "started", "finished")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--work", default=str(ROOT / "build" / "noacc"))
    ap.add_argument("--json")
    a = ap.parse_args()
    if platform.system() != "Darwin":
        print("spdirect_noaccel: on this system the usual build is already the one without Accelerate; run build/spdirecttest "
              "and build/kerneltest instead")
        return 2
    need = [ROOT / "build" / t for t in ("labrun", "labdiff", "spdirecttest")] + [ROOT / "build/third_party/mfem-4.8/libmfem.a"]
    missing = [str(p.relative_to(ROOT)) for p in need if not p.exists()]
    if missing:
        print("spdirect_noaccel: build first (make mfem, then make build/labrun build/labdiff build/spdirecttest): missing "
              + ", ".join(missing))
        return 2
    work = pathlib.Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    checks, failures = [], 0

    def verdict(ok, what, detail=""):
        nonlocal failures
        failures += not ok
        checks.append({"check": what, "pass": bool(ok), "detail": detail})
        print("  %s: %s%s" % (what, "pass" if ok else "FAIL", "  (" + detail + ")" if detail else ""))

    flags = ["clang", "-std=c11", "-O2", "-ffp-contract=off", "-Wall", "-Wextra", "-DSPDIRECT_NO_ACCELERATE"]
    for src, obj in (("src/lab/magnet/spdirect.c", "spdirect.o"), ("src/lab/kernel/kn_lu.c", "kn_lu.o")):
        p = subprocess.run(flags + ["-c", src, "-o", str(work / obj)], cwd=ROOT, capture_output=True, text=True)
        if p.returncode != 0 or p.stderr.strip():
            verdict(False, "compile " + src + " without Accelerate", (p.stderr.strip() or "exit %d" % p.returncode)[:300])
    nm = subprocess.run(["nm", str(work / "spdirect.o"), str(work / "kn_lu.o")], capture_output=True, text=True).stdout
    sparse = sorted({l.split()[-1] for l in nm.splitlines() if "Sparse" in l})
    verdict(not sparse, "(1) no symbol of Accelerate's sparse solvers", ", ".join(sparse[:5]) or "none")
    for t in ("spdirecttest", "labrun"):
        lines = subprocess.run(["make", "-n", "build/" + t], cwd=ROOT, capture_output=True, text=True).stdout.splitlines()
        line = next((l for l in lines if ("tools/%s.c" % t) in l and " -o build/" + t in l), None)
        if not line:
            verdict(False, "link " + t, "no link line from make -n build/" + t)
            continue
        words = [str(work / SWAP[w]) if w in SWAP else w for w in line.split()]
        words[words.index("build/" + t)] = str(work / t)
        p = subprocess.run(words, cwd=ROOT, capture_output=True, text=True)
        if p.returncode != 0:
            verdict(False, "link " + t, p.stderr.strip()[-300:])
    if failures:
        print("spdirect_noaccel: %d failure(s) before the runs" % failures)
        return 1
    p = subprocess.run([str(work / "spdirecttest")], cwd=ROOT, capture_output=True, text=True)
    (work / "spdirecttest.log").write_text(p.stdout + p.stderr)
    last = (p.stdout.strip().splitlines() or [""])[-1]
    verdict(p.returncode == 0 and "no Accelerate here" in p.stdout, "(2) spdirecttest passes without Accelerate", last)
    for e in EXAMPLES:
        sc = ROOT / "examples" / "lab" / (e + ".json")
        env = dict(os.environ, OPENPHYSICS_SPARSE="builtin")
        r1 = subprocess.run([str(ROOT / "build" / "labrun"), str(sc), str(work / (e + ".bi.lab")), "--quiet"], cwd=ROOT,
                            capture_output=True, text=True, env=env)
        env.pop("OPENPHYSICS_SPARSE")
        r2 = subprocess.run([str(work / "labrun"), str(sc), str(work / (e + ".lab")), "--quiet"], cwd=ROOT, capture_output=True,
                            text=True, env=env)
        if r1.returncode or r2.returncode:
            verdict(False, "(3) " + e + " runs both ways", (r1.stderr + r2.stderr).strip()[-300:])
            continue
        x = dict(leaves(json.loads((work / (e + ".bi.lab.kernel.json")).read_text())))
        y = dict(leaves(json.loads((work / (e + ".lab.kernel.json")).read_text())))
        keys = [k for k in x if not is_time(k)]
        nums = [k for k in keys if isinstance(x[k], (int, float)) and not isinstance(x[k], bool)]
        differ = [k for k in keys if x[k] != y.get(k)] + [k for k in y if k not in x and not is_time(k)]
        d = subprocess.run([str(ROOT / "build" / "labdiff"), str(work / (e + ".bi.lab")), str(work / (e + ".lab"))],
                           capture_output=True, text=True).stdout.strip().splitlines()
        try:
            fr = json.loads(d[-1])
        except (IndexError, ValueError):
            fr = {}
        ok = not differ and fr.get("largest_relative_difference") == 0
        verdict(ok, "(3) " + e + " the same as OPENPHYSICS_SPARSE=builtin",
                "%d numbers, %d differ (%s); frames %s, largest relative difference %s; %s" %
                (len(nums), len(differ), ", ".join(differ[:3]) or "none", fr.get("frames"), fr.get("largest_relative_difference"),
                 y.get(".results.sparse_solver", "?")[:40]))
    k14 = work / "k14.json"
    k14.write_text(K14)
    out = work / "k14.lab"
    for f in (out, pathlib.Path(str(out) + ".kernel.json")):
        if f.exists():
            f.unlink()
    p = subprocess.run([str(work / "labrun"), str(k14), str(out), "--quiet"], cwd=ROOT, capture_output=True, text=True)
    msg = (p.stderr.strip().splitlines() or [""])[-1]
    verdict(p.returncode != 0 and not out.exists() and "field u" in msg and "not symmetric" in msg and "needs macOS for now" in msg,
            "(4) a convecting field refused before its mesh", msg)
    print("spdirect_noaccel: %s (%d of %d checks passed)" % ("pass" if not failures else "FAIL", len(checks) - failures, len(checks)))
    if a.json:
        pathlib.Path(a.json).write_text(json.dumps({"checks": checks, "failures": failures}, indent=1) + "\n")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
