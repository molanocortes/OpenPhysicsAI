#!/usr/bin/env python3
"""states_check.py - checks docs/map/states.json, the machine-readable registry of the five verification states of
AGENTS.md rule 4 (implemented, verified, integrated, reachable through MCP, validated by measurement) per capability
family, against the repository itself.

It fails when:
  S1 the file is not the documented shape (version, the five state names, families with a unique id, a name, a
     physics_row, code paths, all five states each with a boolean value);
  S2 a cited path does not exist: code, a test, an evidence file, a lab scenario (examples/lab/NAME.json);
  S3 a state claims more than its evidence: implemented without code; verified without a test; integrated without how
     and evidence; mcp without tools; validated without a record whose criterion was met;
  S4 an MCP tool is not one the server offers (src/ctl/ops_schema.json, src/mech/mech_ops_schema.json and the local
     tools of src/bin/openphysics_mcp.c);
  S5 a validated record names a GOALS.md step ("GOALS.md G20 step 2") that GOALS.md does not mark done ([x]);
  S6 the states contradict each other: verified, integrated or mcp without implemented, mcp without integrated,
     validated without verified;
  S7 the registry and docs/map/PHYSICS.md disagree: a table row of PHYSICS.md that no family covers, or that two
     cover, a family whose physics_row is not a row there, or a family's test whose file name the row's "Verified by"
     cell does not mention;
  S8 a verified test runs in no tier (added 2026-11-04, docs/release/GATES.md criterion (f)). Every entry of a
     family's verified.tests must be run by the recipe of a named tier: a make target called test or test-* in the
     Makefile or src/*/*.mk, following its literal prerequisites, its $(MAKE) sub-calls and the shell scripts its
     lines run (so the suite table of tools/quick.sh counts for test-quick). A run is ./build/NAME for tools/NAME.c or
     tools/NAME.cpp, and tools/PATH.py or .sh after python3 or bash; a build rule (build/NAME: tools/NAME.c) is not
     one. Otherwise verified.run maps the test to how it is run: "detached: make TARGET ..." (a target that exists
     and runs it), "node: COMMAND ..." or "manual: REASON".
  S9 a tool a family lists under mcp is called by no test (added 2026-11-08, docs/release/GATES.md, "Every MCP tool
     exercised"): its name, as a quoted string ("lab_run"), is in no .c, .py or .sh file under tools/ (any depth). That
     shows the tool is sent by a test, not that its answer is asserted.
--selftest breaks a copy of the registry in one way for each of S1 to S8 and passes when each is caught; for S8 it
also hands the recipe parser a build rule with no run line and a run line, and expects only the second to count; for S9
it removes every naming of the least-named such tool from a copy of the test texts and expects S9 to catch it.
--tiers prints, for every verified test, the tiers that run it, or its verified.run reason.

Usage: python3 tools/states_check.py [docs/map/states.json] [--selftest] [--tiers]
"""
import copy
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
STATES = ["implemented", "verified", "integrated", "mcp", "validated"]


def physics_rows(text):
    """{first cell: 'Verified by' cell} of every table row of PHYSICS.md"""
    rows = {}
    head = None
    for line in text.splitlines():
        if not line.startswith("|"):
            head = None
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if head is None:
            head = cells
            continue
        if set(line.replace("|", "").strip()) <= set("-: "):
            continue
        if "You need" in head and "Verified by" in head:
            rows[cells[0]] = cells[head.index("Verified by")] if len(cells) > head.index("Verified by") else ""
    return rows


def mcp_tools(root):
    names = set()
    for p in ("src/ctl/ops_schema.json", "src/mech/mech_ops_schema.json"):
        try:
            s = json.loads((root / p).read_text())
            names |= {o["name"] for o in s.get("operations", [])}
        except (OSError, ValueError, KeyError):
            pass
    try:
        src = (root / "src/bin/openphysics_mcp.c").read_text()
        block = src[src.index("LOCAL_TOOLS[][4] = {"):]
        block = block[:block.index("\n};")]
        names |= set(re.findall(r'^\s*\{"([a-z_0-9]+)",', block, re.M))
    except (OSError, ValueError):
        pass
    return names


MAKE_FILES = ["Makefile", "src/mech/mech.mk", "src/lab/lab.mk", "src/cad/cad.mk"]
RULE = re.compile(r"^([^\s:=#][^:=]*?)\s*:(?![=:])\s*(.*)$")
DIRECTIVES = ("ifeq", "ifneq", "ifdef", "ifndef", "else", "endif", "-include", "include", "define", "endef", "export")
RUN_BIN = re.compile(r"(?:^|[\s;&|(,'\"@])\./build/([A-Za-z0-9_+-]+)")
RUN_SCRIPT = re.compile(r"(?:python3?|bash|sh)\s+(?:-[A-Za-z]+\s+)*(tools/[A-Za-z0-9_./-]+\.(?:py|sh))")
SUBMAKE = re.compile(r"\$[({]MAKE[)}]\s+(?:-[A-Za-z]+\s+)*([A-Za-z0-9_.-]+)")


def parse_recipes(texts):
    """{target: {"prereqs": [...], "lines": [...]}} from the text of make files: a rule is a line at column 0 with a
    colon that is not part of := or ::, its recipe the tab-indented lines after it (blank and comment lines between
    them allowed). Variables are not expanded, so a prerequisite written as a variable is not followed: those are
    binaries, whose rules link and run nothing."""
    rules = {}
    for text in texts:
        cur = []
        for line in text.splitlines():
            if line.startswith("\t"):
                for t in cur:
                    rules[t]["lines"].append(line.strip())
                continue
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            m = RULE.match(line)
            if not m or line.startswith(DIRECTIVES):
                cur = []
                continue
            body = m.group(2)
            cur = [t for t in m.group(1).split() if not t.startswith(".")]
            for t in cur:
                r = rules.setdefault(t, {"prereqs": [], "lines": []})
                r["prereqs"] += body.split(";")[0].split("|")[0].split()
                if ";" in body:
                    r["lines"].append(body.split(";", 1)[1].strip())
    return rules


def line_runs(line):
    """what one recipe or script line runs: build/NAME for ./build/NAME, tools/X.py for python3 tools/X.py"""
    return {"build/" + b for b in RUN_BIN.findall(line)} | set(RUN_SCRIPT.findall(line))


def script_runs(root, path, seen):
    """the runs of a shell script that a recipe runs, comment lines left out, and of the scripts it runs in turn"""
    if path in seen or not path.endswith(".sh") or not (root / path).is_file():
        return set()
    seen.add(path)
    found = set()
    for line in (root / path).read_text(errors="replace").splitlines():
        if line.lstrip().startswith("#"):
            continue
        found |= line_runs(line)
        for s in RUN_SCRIPT.findall(line):
            found |= script_runs(root, s, seen)
    return found


def target_runs(rules, target, root=ROOT, seen=None):
    """every run reachable from a target: its recipe lines, the scripts they run, its $(MAKE) sub-calls and its
    literal prerequisites that are targets"""
    seen = set() if seen is None else seen
    if target in seen or target not in rules:
        return set()
    seen.add(target)
    found = set()
    for line in rules[target]["lines"]:
        found |= line_runs(line)
        for s in RUN_SCRIPT.findall(line):
            found |= script_runs(root, s, set())
        for sub in SUBMAKE.findall(line):
            found |= target_runs(rules, sub, root, seen)
    for p in rules[target]["prereqs"]:
        if "$" not in p:
            found |= target_runs(rules, p, root, seen)
    return found


def is_tier(target):
    return target == "test" or target.startswith("test-")


def load_tiers(root=ROOT):
    """(rules, {tier: runs}) of the repository's make files"""
    rules = parse_recipes([(root / p).read_text(errors="replace") for p in MAKE_FILES if (root / p).exists()])
    return rules, {t: target_runs(rules, t, root) for t in rules if is_tier(t)}


def test_ref(path):
    """the run that runs a verified test: build/NAME for tools/NAME.c or .cpp, the path itself for a script"""
    p = Path(path)
    return "build/" + p.stem if p.suffix in (".c", ".cpp") else path


def check_tiers(reg, rules, tiers, root=ROOT):
    """S8 (see the module's docstring)"""
    errs = []
    for f in reg.get("families", []):
        ver = (f.get("states") or {}).get("verified") or {}
        if not ver.get("value"):
            continue
        where = f"family {f.get('id')}"
        run = ver.get("run", {})
        if not isinstance(run, dict):
            errs.append(f"S8 {where}: verified.run must map each test to how it is run")
            continue
        for t in run:
            if t not in ver.get("tests", []):
                errs.append(f"S8 {where}: verified.run names {t}, which is not one of its tests")
        for t in ver.get("tests", []):
            ref = test_ref(t)
            why = run.get(t)
            if why is None:
                if not any(ref in v for v in tiers.values()):
                    errs.append(f"S8 {where}: {t} runs in no tier ({ref} is in no recipe of a test or test-* target) "
                                f"and verified.run does not say how it is run")
                continue
            m = re.match(r"^(detached|node|manual):\s*(\S.*)$", str(why))
            if not m:
                errs.append(f"S8 {where}: verified.run of {t} must be 'detached: make TARGET', 'node: COMMAND' or "
                            f"'manual: REASON' ({why!r})")
            elif m.group(1) == "detached":
                tm = re.match(r"make\s+([A-Za-z0-9_.-]+)", m.group(2))
                if not tm or tm.group(1) not in rules:
                    errs.append(f"S8 {where}: verified.run of {t} names no make target that exists ({why!r})")
                elif ref not in target_runs(rules, tm.group(1), root):
                    errs.append(f"S8 {where}: make {tm.group(1)} does not run {t} ({ref})")
    return errs


def tiers_report(reg, tiers):
    """one line per verified test: the tiers that run it, or its verified.run reason"""
    out = []
    for f in reg.get("families", []):
        ver = (f.get("states") or {}).get("verified") or {}
        if not ver.get("value"):
            continue
        for t in ver.get("tests", []):
            by = sorted(k for k, v in tiers.items() if test_ref(t) in v)
            why = (ver.get("run") or {}).get(t)
            out.append(f"{f['id']:24s} {t:34s} {', '.join(by) if by else '(no tier)'}" + (f"; run: {why}" if why else ""))
    return out


_TEXTS = {}


def test_texts(root=ROOT):
    """{path: text} of every test source under tools/ (any depth; .c, .py, .sh), read once per root"""
    if root not in _TEXTS:
        _TEXTS[root] = {str(q.relative_to(root)): q.read_text(errors="replace") for q in sorted((root / "tools").rglob("*"))
                        if q.suffix in (".c", ".py", ".sh") and q.is_file()}
    return _TEXTS[root]


def check_named(reg, texts):
    """S9 (see the module's docstring)"""
    errs = []
    for f in reg.get("families", []):
        for t in (((f.get("states") or {}).get("mcp") or {}).get("tools") or []):
            q = f'"{t}"'
            if not any(q in x for x in texts.values()):
                errs.append(f"S9 family {f.get('id')}: {t} is named in no test under tools/ (as {q} in a .c, .py or .sh file)")
    return errs


def goals_step_done(goals, record):
    m = re.search(r"GOALS\.md (G\d+) step (\d+)", record or "")
    if not m:
        return None
    g, step = m.groups()
    sec = re.search(r"^### " + g + r"\..*?(?=^### G\d+\.|\Z)", goals, re.M | re.S)
    if not sec:
        return False
    return re.search(r"^\s*" + step + r"\. \[x\]", sec.group(0), re.M) is not None


def check(reg, root=ROOT, physics=None, goals=None, tiers=None, texts=None):
    errs = []
    physics = physics if physics is not None else (root / "docs/map/PHYSICS.md").read_text()
    goals = goals if goals is not None else (root / "GOALS.md").read_text()
    tools = mcp_tools(root)
    rows = physics_rows(physics)
    if not isinstance(reg, dict) or reg.get("states") != STATES or not isinstance(reg.get("families"), list):
        return ["S1 the registry needs version, states equal to " + str(STATES) + " and a list of families"]
    ids = set()
    covered = {}
    for k, f in enumerate(reg["families"]):
        fid = f.get("id") if isinstance(f, dict) else None
        where = f"family {fid or k}"
        if not fid or not isinstance(f.get("name"), str) or "physics_row" not in f or not isinstance(f.get("states"), dict):
            errs.append(f"S1 {where}: needs id, name, physics_row and states")
            continue
        if fid in ids:
            errs.append(f"S1 {where}: id repeated")
        ids.add(fid)
        st = f["states"]
        if sorted(st) != sorted(STATES) or not all(isinstance(st[s], dict) and isinstance(st[s].get("value"), bool) for s in STATES):
            errs.append(f"S1 {where}: states must be the five, each with a boolean value")
            continue
        val = {s: st[s]["value"] for s in STATES}
        for p in f.get("code", []):
            if not (root / p).exists():
                errs.append(f"S2 {where}: code {p} does not exist")
        if val["implemented"] and not f.get("code"):
            errs.append(f"S3 {where}: implemented without code")
        ver = st["verified"]
        for t in ver.get("tests", []):
            if not (root / t).exists():
                errs.append(f"S2 {where}: test {t} does not exist")
        if val["verified"] and not ver.get("tests"):
            errs.append(f"S3 {where}: verified without a test")
        integ = st["integrated"]
        for p in integ.get("evidence", []):
            if not (root / p).exists():
                errs.append(f"S2 {where}: evidence {p} does not exist")
        for sc in integ.get("scenarios", []):
            if not (root / "examples/lab" / (sc + ".json")).exists():
                errs.append(f"S2 {where}: scenario {sc} is not in examples/lab")
        if val["integrated"] and not (integ.get("how") and (integ.get("evidence") or integ.get("scenarios"))):
            errs.append(f"S3 {where}: integrated without how and evidence")
        m = st["mcp"]
        if val["mcp"] and not m.get("tools"):
            errs.append(f"S3 {where}: mcp without tools")
        for t in m.get("tools", []):
            if t not in tools:
                errs.append(f"S4 {where}: {t} is not a tool the MCP server offers")
        v = st["validated"]
        if val["validated"]:
            if not v.get("record") or v.get("criteria_met") is not True:
                errs.append(f"S3 {where}: validated without a record whose criterion was met")
            done = goals_step_done(goals, v.get("record"))
            if done is False:
                errs.append(f"S5 {where}: {v.get('record')} is not marked done in GOALS.md")
        for a, b in (("verified", "implemented"), ("integrated", "implemented"), ("mcp", "implemented"),
                     ("mcp", "integrated"), ("validated", "verified")):
            if val[a] and not val[b]:
                errs.append(f"S6 {where}: {a} without {b}")
        row = f["physics_row"]
        if row is not None:
            if row not in rows:
                errs.append(f"S7 {where}: physics_row is not a row of PHYSICS.md: {row[:60]!r}")
            else:
                covered.setdefault(row, []).append(fid)
                for t in ver.get("tests", []):
                    if Path(t).name not in rows[row]:
                        errs.append(f"S7 {where}: {Path(t).name} is not in the row's 'Verified by' cell")
    for row in rows:
        n = len(covered.get(row, []))
        if n != 1:
            errs.append(f"S7 the PHYSICS.md row {row[:60]!r} is covered by {n} families")
    rules, tier_map = tiers if tiers is not None else load_tiers(root)
    errs += check_tiers(reg, rules, tier_map, root)
    errs += check_named(reg, texts if texts is not None else test_texts(root))
    return errs


def selftest(reg):
    ok = True
    base = check(reg)
    if base:
        print("selftest: the registry itself fails, so the self-test cannot run:", base[:3])
        return False
    fam = next(f for f in reg["families"] if f["states"]["verified"]["value"] and f["physics_row"])
    mcpf = next(f for f in reg["families"] if f["states"]["mcp"]["value"])
    valf = next((f for f in reg["families"] if f["states"]["validated"]["value"]), None)
    cases = []

    def mut(name, code, fn):
        r = copy.deepcopy(reg)
        fn(r)
        cases.append((name, code, r))
    mut("a state missing", "S1", lambda r: r["families"][0]["states"].pop("mcp"))
    mut("a test that does not exist", "S2", lambda r: next(f for f in r["families"] if f["id"] == fam["id"])["states"]["verified"]["tests"].append("tools/nosuchtest.c"))
    mut("verified without a test", "S3", lambda r: next(f for f in r["families"] if f["id"] == fam["id"])["states"]["verified"].update(tests=[]))
    mut("a tool the server does not offer", "S4", lambda r: next(f for f in r["families"] if f["id"] == mcpf["id"])["states"]["mcp"]["tools"].append("teleport_part"))
    if valf:
        mut("a validation record not done in GOALS.md", "S5", lambda r: next(f for f in r["families"] if f["id"] == valf["id"])["states"]["validated"].update(record="GOALS.md G20 step 3"))
    mut("validated without verified", "S6", lambda r: next(f for f in r["families"] if f["id"] == fam["id"])["states"].update(
        verified={"value": False}, validated={"value": True, "record": "x", "criteria_met": True}))
    mut("a PHYSICS.md row left uncovered", "S7", lambda r: r["families"].remove(next(f for f in r["families"] if f["id"] == fam["id"])))
    # S8: the same registry against recipes from which every run of one tier-run test is removed
    rules, tiers = load_tiers()
    tfam, ttest = next((f, t) for f in reg["families"] if f["states"]["verified"]["value"]
                       for t in f["states"]["verified"].get("tests", []) if t not in (f["states"]["verified"].get("run") or {}))
    ref = test_ref(ttest)
    cut = {k: {"prereqs": v["prereqs"], "lines": [ln for ln in v["lines"] if ref not in line_runs(ln)]} for k, v in rules.items()}
    # (a script a tier runs, such as tools/quick.sh, may run it too: it is taken out of what the scripts give as well)
    s8_cases = [(f"{ttest} removed from every recipe", reg, (cut, {k: target_runs(cut, k) - {ref} for k in cut if is_tier(k)}))]
    bad = copy.deepcopy(reg)
    bf = next(f for f in bad["families"] if f["id"] == tfam["id"])["states"]["verified"]
    bf["run"] = {**(bf.get("run") or {}), ttest: "detached: make test-no-such-target"}
    s8_cases.append((f"{ttest} said to run detached by a target that does not exist", bad, None))
    for name, code, r in cases:
        errs = check(r, tiers=(rules, tiers))
        hit = any(e.startswith(code) for e in errs)
        print(f"  {'ok  ' if hit else 'FAIL'} {code} {name}: {next((e for e in errs if e.startswith(code)), 'not caught')}")
        ok &= hit
    for name, r, tr in s8_cases:
        errs = check(r, tiers=tr if tr is not None else (rules, tiers))
        hit = any(e.startswith("S8") for e in errs)
        print(f"  {'ok  ' if hit else 'FAIL'} S8 {name}: {next((e for e in errs if e.startswith('S8')), 'not caught')}")
        ok &= hit
    # S9: every naming of the least-named tool a family lists under mcp removed from a copy of the test texts
    texts = test_texts()
    listed = sorted({t for f in reg["families"] for t in ((f["states"].get("mcp") or {}).get("tools") or [])})
    tool = min(listed, key=lambda t: (sum(f'"{t}"' in x for x in texts.values()), t))
    named_in = [k for k, x in texts.items() if f'"{tool}"' in x]
    cut_texts = {k: x.replace(f'"{tool}"', '""') for k, x in texts.items()}
    errs = check(reg, tiers=(rules, tiers), texts=cut_texts)
    hit = any(e.startswith("S9") and f" {tool} " in e for e in errs)
    print(f"  {'ok  ' if hit else 'FAIL'} S9 {tool} removed from the test texts that named it ({', '.join(named_in)}): "
          f"{next((e for e in errs if e.startswith('S9')), 'not caught')}")
    ok &= hit
    # the parser: a build rule is not a run, a run line is
    mk = ("build/geomtest: tools/geomtest.c build/obj/geom/mesh.o\n\t$(CC) $(NOFAST) $^ -o $@ $(LDFLAGS)\n"
          "test-x: build/geomtest\n\t@echo built build/geomtest\n"
          "test-y: test-z\ntest-z:\n\t$(if $(X),./build/geomtest --fast)\n")
    pr = parse_recipes([mk])
    tx, ty = target_runs(pr, "test-x"), target_runs(pr, "test-y")
    hit = "build/geomtest" not in tx and "build/geomtest" in ty
    print(f"  {'ok  ' if hit else 'FAIL'} S8 the parser: a build rule and its prerequisite run nothing ({sorted(tx)}), "
          f"a run line two targets down counts ({sorted(ty)})")
    ok &= hit
    return ok


def main(argv):
    args = [a for a in argv[1:] if not a.startswith("--")]
    path = Path(args[0]) if args else ROOT / "docs/map/states.json"
    reg = json.loads(path.read_text())
    if "--selftest" in argv:
        good = selftest(reg)
        print(f"states_check selftest: {'passed' if good else 'FAILED'}")
        return 0 if good else 1
    if "--tiers" in argv:
        for line in tiers_report(reg, load_tiers()[1]):
            print(line)
        return 0
    errs = check(reg)
    for e in errs:
        print("  FAIL " + e)
    fams = reg.get("families", [])
    counts = {s: sum(1 for f in fams if (f.get("states", {}).get(s) or {}).get("value")) for s in STATES}
    print(f"states_check: {len(fams)} families; " + ", ".join(f"{s} {n}" for s, n in counts.items())
          + f"; {len(errs)} failures")
    return 0 if not errs else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
