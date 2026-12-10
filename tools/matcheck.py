#!/usr/bin/env python3
"""matcheck.py - the materials library must carry a source on every value it claims.

Checks src/ctl/materials.json before it is embedded:
  - every record has id, name, family, status, provenance and at least density and Young's modulus
  - status is one of demonstration, user_supplied, calibrated, measured, published
  - a record whose status is measured or published has, on EVERY property object, a provenance and a source that is
    not empty and does not look like a placeholder; a table {"t_c": [...], "value": [...]} needs the same
  - a demonstration record says so in its provenance text
  - ids are unique, lower case, and every value is finite and positive where physics demands it
  - the directional yield pair (yield_strength_along_layers_pa, yield_strength_across_layers_pa; lpbf-build.md section
    22) comes whole from one document, each value in MPa appears in its source text, and where the record's
    yield_strength_pa note begins "Mean of", yield_strength_pa is the mean of the pair within 1e-9 relative
Usage: python3 tools/matcheck.py [FILE]   (FILE: another copy of the library, for example a broken one; default the library)
       python3 tools/matcheck.py --selftest   (breaks three copies of the library's directional yield and expects each caught)
Exit 0 when clean; 1 with the list of problems. No dependencies.
"""
import json
import math
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
LIB = ROOT / "src" / "ctl" / "materials.json"
STATUSES = {"demonstration", "user_supplied", "calibrated", "measured", "published"}
VALUE_PROVENANCE = STATUSES | {"inferred", "computed"}  # a single value may be inferred or computed, if its source says from what
PROPS_POSITIVE = {"density_kg_m3", "youngs_modulus_pa", "conductivity_w_per_mk", "specific_heat_j_per_kgk",
                  "yield_strength_pa", "strength_pa", "hardening_modulus_pa", "latent_heat_j_per_kg",
                  "youngs_modulus_along_layers_pa", "youngs_modulus_across_layers_pa",
                  "tensile_strength_along_layers_pa", "tensile_strength_across_layers_pa",
                  "yield_strength_along_layers_pa", "yield_strength_across_layers_pa"}
# a printed part's two directions (GOALS.md G17): each pair comes whole, from one document, with its URL and access date
LAYER_PAIRS = (("youngs_modulus_along_layers_pa", "youngs_modulus_across_layers_pa"),
               ("tensile_strength_along_layers_pa", "tensile_strength_across_layers_pa"),
               ("yield_strength_along_layers_pa", "yield_strength_across_layers_pa"))
YIELD_PAIR = LAYER_PAIRS[2]
CITED = re.compile(r"https?://\S+.*\(accessed \d{4}-\d{2}-\d{2}\)")
PLACEHOLDER = re.compile(r"^(|todo|tbd|unknown|n/?a|from memory|-)$", re.I)


def values_of(obj):
    if isinstance(obj, dict) and "t_c" in obj:
        return list(obj.get("value", []))
    if isinstance(obj, dict):
        v = obj.get("value")
        return values_of(v) if isinstance(v, dict) else [v]
    return [obj]


def in_text(value_pa, text):
    """the value, written in MPa as the documents write it (283, 860.6), stands in the text as a number of its own"""
    s = f"{value_pa / 1e6:g}"
    return re.search(r"(?<![0-9.])" + re.escape(s) + r"(?![0-9])", text) is not None


# the direction each value of the pair is tagged with in its source text (lpbf-build.md section 22.5): along the layers
# the XY or horizontal specimens, across them the Z or vertical ones
YIELD_TAGS = {"yield_strength_along_layers_pa": ("XY", "horizontal"), "yield_strength_across_layers_pa": ("Z", "vertical")}


def tagged_in_text(value_pa, text, tags):
    """the value stands in the text followed by its direction's tag: an optional "+- N" spread, then "MPa (" and the tag"""
    s = f"{value_pa / 1e6:g}"
    pat = (r"(?<![0-9.])" + re.escape(s) + r"(?![0-9])(?:\s*\+-\s*[0-9.]+)?\s*MPa\s*\((?:" + "|".join(map(re.escape, tags))
           + r")(?![A-Za-z])")
    return re.search(pat, text) is not None


def main(path=None):
    lib = pathlib.Path(path) if path else LIB
    data = json.loads(lib.read_text())
    records = data if isinstance(data, list) else data.get("materials", [])
    problems, ids = [], set()
    for r in records:
        rid = r.get("id", "?")
        if rid in ids:
            problems.append(f"{rid}: duplicate id")
        ids.add(rid)
        if rid != rid.lower():
            problems.append(f"{rid}: id must be lower case")
        needed = ["id", "name", "family", "status", "provenance", "density_kg_m3"]
        if r.get("family") != "fluid":
            needed.append("youngs_modulus_pa")
        for k in needed:
            if k not in r:
                problems.append(f"{rid}: missing {k}")
        status = r.get("status")
        if status not in STATUSES:
            problems.append(f"{rid}: status '{status}' not allowed")
        if status == "demonstration":
            text = (str(r.get("provenance", "")) + " " + str(r.get("name", ""))).lower()
            if not any(w in text for w in ("demonstration", "not calibrated", "not traceable", "illustrative")):
                problems.append(f"{rid}: a demonstration record must say so in its provenance or name")
        sourced = status in ("measured", "published")
        for key, obj in r.items():
            if key in ("id", "name", "family", "processes", "status", "provenance", "not_modelled", "powder", "note"):
                continue
            if sourced:
                if not isinstance(obj, dict) or "provenance" not in obj or PLACEHOLDER.match(str(obj.get("source", "")).strip()):
                    problems.append(f"{rid}: {key} needs provenance and a real source (record is {status})")
                elif obj.get("provenance") not in VALUE_PROVENANCE:
                    problems.append(f"{rid}: {key} provenance '{obj.get('provenance')}' not allowed")
            for v in values_of(obj):
                if isinstance(v, (int, float)):
                    if not math.isfinite(v):
                        problems.append(f"{rid}: {key} is not finite")
                    elif key in PROPS_POSITIVE and v <= 0:
                        problems.append(f"{rid}: {key} must be positive")
            if isinstance(obj, dict) and "t_c" in obj:
                t, v = obj.get("t_c", []), obj.get("value", [])
                if len(t) != len(v) or len(t) < 2 or any(b <= a for a, b in zip(t, t[1:])):
                    problems.append(f"{rid}: {key} table must have equal-length, increasing t_c")
        for a, b in LAYER_PAIRS:
            if (a in r) != (b in r):
                problems.append(f"{rid}: {a} and {b} come as a pair")
            elif a in r:
                sa, sb = (str(r[k].get("source", "")) if isinstance(r[k], dict) else "" for k in (a, b))
                if not CITED.search(sa) or not CITED.search(sb):
                    problems.append(f"{rid}: {a} and {b} need a URL and an access date in their source")
                elif sa.split("(accessed")[0] != sb.split("(accessed")[0]:
                    problems.append(f"{rid}: {a} and {b} must come from one document")
        if all(k in r and isinstance(r[k], dict) for k in YIELD_PAIR):  # section 22 of lpbf-build.md
            for k in YIELD_PAIR:
                v = r[k].get("value")
                if not isinstance(v, (int, float)) or not in_text(v, str(r[k].get("source", ""))):
                    problems.append(f"{rid}: {k} {v} does not appear, in MPa, in its source text")
                elif not tagged_in_text(v, str(r[k].get("source", "")), YIELD_TAGS[k]):
                    problems.append(f"{rid}: {k} {v} is not tagged {' or '.join(YIELD_TAGS[k])} in its source text "
                                    f"(the pair swapped?)")
            y = r.get("yield_strength_pa")
            if isinstance(y, dict) and str(y.get("note", "")).startswith("Mean of"):
                a, b, m = r[YIELD_PAIR[0]].get("value"), r[YIELD_PAIR[1]].get("value"), y.get("value")
                if not all(isinstance(q, (int, float)) for q in (a, b, m)) or abs(m - 0.5 * (a + b)) > 1e-9 * abs(m):
                    problems.append(f"{rid}: yield_strength_pa {m} is noted as a mean, and the mean of {YIELD_PAIR[0]} and "
                                    f"{YIELD_PAIR[1]} is {0.5 * (a + b) if None not in (a, b) else None}")
        if "tensile_strength_along_layers_pa" in r and "youngs_modulus_along_layers_pa" not in r:
            problems.append(f"{rid}: along- and across-layer strengths need the two moduli of the same document")
        pr = r.get("poisson_ratio")
        for v in values_of(pr) if pr is not None else []:
            if isinstance(v, (int, float)) and not (-1.0 < v < 0.5):
                problems.append(f"{rid}: poisson_ratio {v} outside (-1, 0.5)")
    n_sourced = sum(1 for r in records if r.get("status") in ("measured", "published"))
    print(f"matcheck: {len(records)} materials, {n_sourced} with a source on every value, {len(records) - n_sourced} demonstration or other")
    for p in problems:
        print("  " + p)
    return 1 if problems else 0


def selftest():
    """V22b (iv) of lpbf-build.md: one of the pair removed, a value not in its source text, a mean that does not match, and
    (section 22.5) the pair swapped"""
    import copy
    import subprocess
    import tempfile
    data = json.loads(LIB.read_text())

    def rec(d, rid):
        return next(r for r in d["materials"] if r.get("id") == rid)
    broken = []
    a = copy.deepcopy(data)
    del rec(a, "alsi10mg_lpbf")["yield_strength_across_layers_pa"]
    broken.append(("one of the pair removed", a, "come as a pair"))
    b = copy.deepcopy(data)
    rec(b, "alsi10mg_lpbf")["yield_strength_across_layers_pa"]["value"] = 265e6
    broken.append(("a value not in its source", b, "does not appear"))
    c = copy.deepcopy(data)
    rec(c, "in718_lpbf")["yield_strength_pa"]["value"] = 690e6
    broken.append(("a mean that does not match", c, "noted as a mean"))
    d = copy.deepcopy(data)
    ra = rec(d, "alsi10mg_lpbf")
    ra["yield_strength_along_layers_pa"]["value"], ra["yield_strength_across_layers_pa"]["value"] = (
        ra["yield_strength_across_layers_pa"]["value"], ra["yield_strength_along_layers_pa"]["value"])
    broken.append(("the pair swapped", d, "is not tagged"))
    bad = 0
    with tempfile.TemporaryDirectory() as tmp:
        for what, d, words in broken:
            path = pathlib.Path(tmp) / "materials.json"
            path.write_text(json.dumps(d, indent=1))
            r = subprocess.run([sys.executable, __file__, str(path)], capture_output=True, text=True)
            caught = r.returncode == 1 and words in r.stdout
            bad += not caught
            line = next((x.strip() for x in r.stdout.splitlines() if words in x), r.stdout.strip().splitlines()[-1].strip())
            print(f"selftest: {what}: {'caught' if caught else 'NOT CAUGHT'} ({line})")
    clean = main() == 0
    print(f"selftest: the library itself {'passes' if clean else 'FAILS'}; {len(broken) - bad} of {len(broken)} broken copies caught")
    return 0 if clean and not bad else 1


if __name__ == "__main__":
    sys.exit(selftest() if sys.argv[1:] == ["--selftest"] else main(sys.argv[1] if len(sys.argv) > 1 else None))
