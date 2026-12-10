"""common.py - reading a campaign folder (docs/campaign.md): the format check, JSON paths, number formatting, the keys
that trace every printed number to an event, and the series the report plots. Standard library only."""
import ast
import hashlib
import json
import math
import re
from pathlib import Path

STAGES = ["cad", "flow", "thermal", "structural", "modal", "print", "report", "other"]
STATES = ["implemented", "verified", "integrated", "mcp", "validated", "demonstration"]
STAGE_TITLE = {"cad": "CAD", "flow": "Flow", "thermal": "Thermal", "structural": "Structural", "modal": "Modal",
               "print": "Print", "report": "Report", "other": "Other"}
HEX64 = re.compile(r"^[0-9a-f]{64}$")
REPO = Path(__file__).resolve().parent.parent.parent


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def resolve_file(folder, meta, entry, overrides=None):
    """where a recorded file is on this machine: an absolute path as it is; a path with a "root" under that root's folder
    (an override given by the reader, else campaign.json's file_roots); any other relative path under the campaign folder.
    None when the root is named nowhere (docs/campaign.md, "Relocatable paths")"""
    p = Path(entry.get("path", ""))
    if p.is_absolute():
        return p
    root = entry.get("root")
    if root is None:
        return Path(folder) / p
    base = (overrides or {}).get(root) or ((meta or {}).get("file_roots") or {}).get(root)
    return Path(base) / p if base else None


def parse_root_overrides(argv):
    """--root NAME=DIR (repeatable) from a command line, as {name: DIR}"""
    out = {}
    for i, a in enumerate(argv):
        if a == "--root" and i + 1 < len(argv) and "=" in argv[i + 1]:
            k, v = argv[i + 1].split("=", 1)
            out[k] = v
    return out


def call_tool(ev):
    """the tool a call stands for: its own, or for run_status, which follows a background run (docs/mcp-clients.md), the tool
    that started the run (its args.tool)"""
    args = ev.get("args")
    if ev.get("tool") == "run_status" and isinstance(args, dict) and isinstance(args.get("tool"), str) and args["tool"]:
        return args["tool"]
    return ev.get("tool")


def effective_tool(ev, number, by_seq):
    """the tool whose verification states a number's claim is held against: the call it names with source_seq, else the tool
    it names with source_tool, else the tool of its own event (a note's is campaign_note, which has no family)"""
    if isinstance(number, dict):
        sq = number.get("source_seq")
        if isinstance(sq, int) and sq in by_seq and by_seq[sq].get("tool"):
            return call_tool(by_seq[sq])
        if isinstance(number.get("source_tool"), str) and number["source_tool"]:
            return number["source_tool"]
    return ev.get("tool")


def is_num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


# ---- the folder and its format -------------------------------------------------------------------------------------

def load_campaign(folder):
    """(meta, events, problems): campaign.json, events.jsonl in file order, and every departure from docs/campaign.md"""
    folder = Path(folder)
    problems = []
    meta = {}
    try:
        meta = json.loads((folder / "campaign.json").read_text())
    except (OSError, ValueError) as e:
        problems.append(f"campaign.json: {e}")
    for k in ("id", "title", "brief", "created_utc", "tool_version"):
        if not isinstance(meta.get(k), str):
            problems.append(f"campaign.json: '{k}' missing or not a string")
    roots = meta.get("file_roots")
    if roots is not None and (not isinstance(roots, dict) or not all(isinstance(k, str) and isinstance(v, str) and v.startswith("/")
                                                                      for k, v in roots.items())):
        problems.append("campaign.json: 'file_roots' must map a root's name to an absolute folder")
        roots = {}
    roots = roots or {}
    events = []
    calls = {}
    try:
        lines = (folder / "events.jsonl").read_text().splitlines()
    except OSError as e:
        lines = []
        problems.append(f"events.jsonl: {e}")
    last = None
    seen = set()
    for n, line in enumerate(lines, 1):
        if not line.strip():
            continue
        try:
            ev = json.loads(line)
        except ValueError as e:
            problems.append(f"events.jsonl line {n}: not JSON ({e})")
            continue
        if not isinstance(ev, dict):
            problems.append(f"events.jsonl line {n}: not an object")
            continue
        problems += [f"event line {n}: {p}" for p in event_problems(ev, folder)]
        problems += [f"event line {n}: {p}" for p in reference_problems(ev, calls, roots)]
        if ev.get("kind") == "call" and isinstance(ev.get("seq"), int):
            calls[ev["seq"]] = ev
        s = ev.get("seq")
        if isinstance(s, int):
            if s in seen:
                problems.append(f"event line {n}: seq {s} repeated")
            if last is not None and s <= last:
                problems.append(f"event line {n}: seq {s} does not increase")
            seen.add(s)
            last = s
        events.append(ev)
    return meta, events, problems


def event_problems(ev, folder):
    p = []
    if not isinstance(ev.get("seq"), int) or isinstance(ev.get("seq"), bool):
        p.append("seq missing or not an integer")
    if not isinstance(ev.get("time_utc"), str) or not re.match(r"^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d", ev.get("time_utc", "")):
        p.append("time_utc missing or not ISO 8601")
    kind = ev.get("kind")
    if kind not in ("call", "note"):
        p.append(f"kind {kind!r} is neither call nor note")
    if kind == "call":
        if not isinstance(ev.get("tool"), str) or not ev.get("tool"):
            p.append("a call without its tool")
        if not isinstance(ev.get("ok"), bool):
            p.append("a call without ok")
        if not is_num(ev.get("duration_s")) or ev.get("duration_s") < 0:
            p.append("a call without a duration_s")
        if not isinstance(ev.get("args", {}), dict):
            p.append("args is not an object")
        if not isinstance(ev.get("result", {}), dict):
            p.append("result is not an object")
    if ev.get("stage") not in STAGES:
        p.append(f"stage {ev.get('stage')!r} is not one of {STAGES}")
    it = ev.get("iteration")
    if it is not None and (not isinstance(it, int) or isinstance(it, bool)):
        p.append("iteration is neither an integer nor null")
    for key in ("images", "files"):
        for k, im in enumerate(ev.get(key) or []):
            if not isinstance(im, dict) or not isinstance(im.get("path"), str):
                p.append(f"{key}[{k}] has no path")
                continue
            if not HEX64.match(str(im.get("sha256", ""))):
                p.append(f"{key}[{k}] {im['path']}: sha256 is not 64 lowercase hex digits")
            if key == "images":
                if not re.match(r"^images/[^/]+\.png$", im["path"]):
                    p.append(f"images[{k}] {im['path']}: not images/<name>.png")
                if not isinstance(im.get("caption"), str):
                    p.append(f"images[{k}] {im['path']}: no caption")
    nums = ev.get("numbers") or {}
    if not isinstance(nums, dict):
        p.append("numbers is not an object")
        nums = {}
    for name, n in nums.items():
        if not isinstance(n, dict):
            p.append(f"number {name}: not an object")
            continue
        if not is_num(n.get("value")):
            p.append(f"number {name}: value is not a finite number")
        if not isinstance(n.get("unit"), str) or not n.get("unit"):
            p.append(f"number {name}: no unit")
        if n.get("state") not in STATES:
            p.append(f"number {name}: state {n.get('state')!r} is not one of {STATES}")
        if "vs" in n and n["vs"] not in nums:
            p.append(f"number {name}: vs names {n['vs']!r}, which this event does not carry")
        if "source_path" in n:
            try:
                got = resolve(ev.get("result") or {}, n["source_path"])
                if got != n.get("value"):
                    p.append(f"number {name}: {n.get('value')!r} is not the result's {n['source_path']} ({got!r})")
            except KeyError as e:
                p.append(f"number {name}: source_path {n['source_path']} does not resolve ({e})")
    if ev.get("kind") == "note" and not isinstance(ev.get("text", ""), str):
        p.append("text is not a string")
    for name, s in (ev.get("series") or {}).items():
        if not isinstance(s, dict) or not isinstance(s.get("x"), list) or not isinstance(s.get("y"), list) \
                or len(s["x"]) != len(s["y"]) or not all(is_num(v) for v in s["x"] + s["y"]):
            p.append(f"series {name}: x and y must be lists of numbers of one length")
        elif s.get("kind") not in ("convergence", "history", "layers"):
            p.append(f"series {name}: kind {s.get('kind')!r}")
    return p


def reference_problems(ev, calls, roots):
    """what an event says about other things: a file's root must be one campaign.json names (its file_roots) and a number's
    source_seq / source_tool must name an earlier call that succeeded (docs/campaign.md, "Relocatable paths", "Numbers from a tool")"""
    p = []
    for k, f in enumerate(ev.get("files") or []):
        if isinstance(f, dict) and "root" in f:
            if not isinstance(f["root"], str) or f["root"] not in roots:
                p.append(f"files[{k}] {f.get('path')}: root {f['root']!r} is not named in campaign.json's file_roots")
            elif isinstance(f.get("path"), str) and f["path"].startswith("/"):
                p.append(f"files[{k}] {f['path']}: a path with a root is relative to it")
    for name, n in (ev.get("numbers") or {}).items():
        if not isinstance(n, dict):
            continue
        if "source_tool" in n and (not isinstance(n["source_tool"], str) or not n["source_tool"]):
            p.append(f"number {name}: source_tool is not a tool name")
        if "source_seq" in n:
            sq = n["source_seq"]
            call = calls.get(sq) if isinstance(sq, int) and not isinstance(sq, bool) else None
            if call is None:
                p.append(f"number {name}: source_seq {sq!r} names no earlier call")
            else:
                if call.get("ok") is not True:
                    p.append(f"number {name}: source_seq {sq} is a call that failed")
                if isinstance(n.get("source_tool"), str) and n["source_tool"] not in (call.get("tool"), call_tool(call)):
                    p.append(f"number {name}: source_tool {n['source_tool']!r} is not the tool of call {sq} ({call.get('tool')!r})")
    return p


def iteration_key(it):
    return (1, 0) if it is None else (0, it)


# ---- JSON paths ----------------------------------------------------------------------------------------------------

_SEG = re.compile(r'\.?([A-Za-z_][A-Za-z0-9_\-]*)|\[(\d+)\]|\["((?:[^"\\]|\\.)*)"\]')


def parse_path(path):
    out, pos = [], 0
    while pos < len(path):
        m = _SEG.match(path, pos)
        if not m or m.end() == pos:
            raise KeyError(f"bad path {path!r} at {pos}")
        if m.group(1) is not None:
            out.append(m.group(1))
        elif m.group(2) is not None:
            out.append(int(m.group(2)))
        else:
            out.append(json.loads('"' + m.group(3) + '"'))
        pos = m.end()
    return out


def resolve(obj, path):
    for seg in parse_path(path):
        if isinstance(seg, int):
            if not isinstance(obj, list) or seg >= len(obj):
                raise KeyError(f"{path}: no element [{seg}]")
            obj = obj[seg]
        else:
            if not isinstance(obj, dict) or seg not in obj:
                raise KeyError(f"{path}: no key {seg!r}")
            obj = obj[seg]
    return obj


def path_name(name):
    """a dict key as a path segment"""
    return ("." + name) if re.match(r"^[A-Za-z_][A-Za-z0-9_\-]*$", name) else "[" + json.dumps(name) + "]"


# ---- numbers -------------------------------------------------------------------------------------------------------

def fmt(v):
    """a number as the report prints it: integers whole, others with four significant digits"""
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, int) or (isinstance(v, float) and v.is_integer() and abs(v) < 1e15):
        return str(int(v))
    s = "%.4g" % v
    if "e" in s:
        mant, ex = s.split("e")
        s = mant + "e" + str(int(ex))
    return s


# a number in prose: optional sign, digits, decimals, exponent; not glued to a word character or a point on either side,
# not the power of a unit (mm^3), and not joined by a hyphen to a word (SHA-256)
NUMBER = re.compile(r"(?<![\w.^])(?<!\w-)([-+]?)(\d+(?:\.\d+)?)(?:[eE]([-+]?\d+))?(?![\w.]\w|\w)")


def quantum(digits, exp):
    dec = len(digits.split(".")[1]) if "." in digits else 0
    return 10.0 ** (-dec + (int(exp) if exp else 0))


def matches(printed, value):
    """the rounding rule of docs/campaign.md: |printed - value| <= half a unit of the last printed digit"""
    m = NUMBER.fullmatch(printed.strip())
    if not m or not is_num(value):
        return False
    sign, digits, exp = m.groups()
    p = float(sign + digits + ("e" + exp if exp else ""))
    q = quantum(digits, exp)
    return abs(p - value) <= q / 2 + 1e-9 * q


# ---- unit of a result key ------------------------------------------------------------------------------------------

SUFFIX_UNITS = [("_mpa", "MPa"), ("_mm3", "mm^3"), ("_mm2", "mm^2"), ("_mm", "mm"), ("_c", "degC"), ("_k", "K"),
                ("_s", "s"), ("_n", "N"), ("_w", "W"), ("_pa", "Pa"), ("_kg", "kg"), ("_m", "m")]


def unit_of_key(key):
    for suf, unit in SUFFIX_UNITS:
        if key.lower().endswith(suf):
            return unit
    return "1"


# ---- series --------------------------------------------------------------------------------------------------------

def series_of(events):
    """every plottable sequence, each point with its source key: explicit series, results_probe histories, and the
    convergence of numbers repeated inside one stage and iteration (docs/campaign.md, What the readers derive)"""
    out = []
    for ev in events:
        seq = ev.get("seq")
        for name, s in (ev.get("series") or {}).items():
            base = f"e{seq}:series{path_name(name)}"
            out.append({"name": name, "kind": s.get("kind"), "stage": ev.get("stage"), "iteration": ev.get("iteration"),
                        "seq": seq, "x_unit": s.get("x_unit", "1"), "y_unit": s.get("y_unit", "1"),
                        "x_label": s.get("x_label", "x"),
                        "points": [(x, y, f"{base}.x[{i}]", f"{base}.y[{i}]") for i, (x, y) in enumerate(zip(s["x"], s["y"]))]})
        if ev.get("kind") == "call" and ev.get("tool") == "results_probe":
            res = ev.get("result") or {}
            for root in ("value.", ""):
                try:
                    probes = resolve(res, root + "probes") if root else res.get("probes")
                except KeyError:
                    continue
                if not isinstance(probes, list):
                    continue
                for k, pr in enumerate(probes):
                    hist = pr.get("history") if isinstance(pr, dict) else None
                    if not isinstance(hist, list) or len(hist) < 2:
                        continue
                    keys = [key for key in hist[0] if key != "time_s" and is_num(hist[0].get(key))]
                    for key in keys:
                        pts = []
                        for i, h in enumerate(hist):
                            if is_num(h.get("time_s")) and is_num(h.get(key)):
                                b = f"e{seq}:result.{root}probes[{k}].history[{i}]"
                                pts.append((h["time_s"], h[key], b + ".time_s", b + path_name(key)))
                        layers = ev.get("stage") == "print"
                        where = pr.get("point_mm") if isinstance(pr.get("point_mm"), list) else []
                        point = [(v, f"e{seq}:result.{root}probes[{k}].point_mm[{j}]") for j, v in enumerate(where)]
                        out.append({"name": key, "point": point, "kind": "layers" if layers else "history",
                                    "stage": ev.get("stage"), "iteration": ev.get("iteration"), "seq": seq,
                                    "x_unit": "s", "y_unit": unit_of_key(key),
                                    "x_label": "stored time (one per simulated layer)" if layers else "time",
                                    "points": pts})
                break
    # convergence: a number repeated in two or more events of one stage and iteration
    groups = {}
    for ev in events:
        for name, n in (ev.get("numbers") or {}).items():
            if isinstance(n, dict) and is_num(n.get("value")):
                groups.setdefault((ev.get("stage"), ev.get("iteration"), name), []).append(ev)
    for (stage, it, name), evs in groups.items():
        if len(evs) < 2:
            continue
        vs = [ev["numbers"][name].get("vs") for ev in evs]
        use_vs = all(v and is_num((ev["numbers"].get(v) or {}).get("value")) for v, ev in zip(vs, evs)) and len(set(vs)) == 1
        pts = []
        for k, ev in enumerate(evs):
            ysrc = f"e{ev['seq']}:numbers{path_name(name)}.value"
            if use_vs:
                pts.append((ev["numbers"][vs[0]]["value"], ev["numbers"][name]["value"],
                            f"e{ev['seq']}:numbers{path_name(vs[0])}.value", ysrc))
            else:
                pts.append((ev["seq"], ev["numbers"][name]["value"], f"e{ev['seq']}:seq", ysrc))
        out.append({"name": name, "kind": "convergence", "stage": stage, "iteration": it, "seq": evs[-1]["seq"],
                    "x_unit": evs[0]["numbers"][vs[0]]["unit"] if use_vs else "1",
                    "y_unit": evs[0]["numbers"][name]["unit"], "x_label": vs[0] if use_vs else "event seq",
                    "points": pts})
    return out


def tradeoffs(events):
    """{name: [(iteration, value, unit, state, src)]}, the last value of each iteration, for names in two or more
    iterations"""
    last = {}
    for ev in events:
        it = ev.get("iteration")
        if it is None:
            continue
        for name, n in (ev.get("numbers") or {}).items():
            if isinstance(n, dict) and is_num(n.get("value")):
                last[(name, it)] = (it, n["value"], n.get("unit"), n.get("state"), f"e{ev['seq']}:numbers{path_name(name)}.value")
    by = {}
    for (name, it), row in last.items():
        by.setdefault(name, []).append(row)
    return {name: sorted(rows) for name, rows in sorted(by.items()) if len(rows) >= 2}


# ---- the keys and their expressions --------------------------------------------------------------------------------

class Sources:
    """resolves a key's source against the campaign: eSEQ:PATH, c:PATH, =EXPR"""

    def __init__(self, meta, events, folder=None):
        self.meta, self.events, self.folder = meta, events, folder
        self.by_seq = {ev.get("seq"): ev for ev in events}

    def value(self, src):
        if src.startswith("="):
            return self.expr(src[1:])
        if src.startswith("c:"):
            return resolve(self.meta, src[2:])
        m = re.match(r"^e(\d+):(.*)$", src)
        if not m:
            raise KeyError(f"unknown source {src!r}")
        seq = int(m.group(1))
        if seq not in self.by_seq:
            raise KeyError(f"no event seq {seq}")
        return resolve(self.by_seq[seq], m.group(2))

    def _select(self, kw):
        out = []
        for ev in self.events:
            if all(ev.get(k) == v for k, v in kw.items()):
                out.append(ev)
        return out

    def expr(self, text):
        tree = ast.parse(text, mode="eval")

        def count(**kw):
            return len(self._select(kw))

        def total(field, **kw):
            return math.fsum(ev.get(field) for ev in self._select(kw) if is_num(ev.get(field)))

        def iterations(**kw):
            return len({ev.get("iteration") for ev in self._select(kw) if ev.get("iteration") is not None})

        def images(**kw):
            return sum(len(ev.get("images") or []) for ev in self._select(kw))

        def files(**kw):
            return sum(len(ev.get("files") or []) for ev in self._select(kw))

        def numbers(state=None, **kw):
            return sum(1 for ev in self._select(kw) for n in (ev.get("numbers") or {}).values()
                       if isinstance(n, dict) and (state is None or n.get("state") == state))

        fns = {"v": self.value, "count": count, "total": total, "iterations": iterations, "images": images,
               "files": files, "numbers": numbers, "abs": abs, "min": min, "max": max, "round": round}

        def ev_(n):
            if isinstance(n, ast.Expression):
                return ev_(n.body)
            if isinstance(n, ast.Constant) and isinstance(n.value, (int, float, str, bool, type(None))):
                return n.value
            if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)):
                x = ev_(n.operand)
                return -x if isinstance(n.op, ast.USub) else x
            if isinstance(n, ast.BinOp) and isinstance(n.op, (ast.Add, ast.Sub, ast.Mult, ast.Div)):
                a, b = ev_(n.left), ev_(n.right)
                return {ast.Add: lambda: a + b, ast.Sub: lambda: a - b, ast.Mult: lambda: a * b,
                        ast.Div: lambda: a / b}[type(n.op)]()
            if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in fns:
                return fns[n.func.id](*[ev_(a) for a in n.args], **{k.arg: ev_(k.value) for k in n.keywords})
            raise KeyError(f"expression not allowed: {ast.dump(n)[:80]}")
        return ev_(tree)


def unit_suffix(unit):
    """' (unit)' for a header, nothing for a pure number"""
    if not unit or unit == "1":
        return ""
    return f" ({unit})"


def keyed(v, src):
    """a number as printed, with its key"""
    return f"{fmt(v)}<!--@{src}-->"


def canonical(v):
    return json.dumps(v, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


# characters escaped in a quote, so that Markdown shows it literally and check.py can undo it
_QESC = [("\\", "\\\\"), ("|", "\\|"), ("*", "\\*"), ("_", "\\_"), ("`", "\\`"), ("[", "\\["), ("]", "\\]"),
         ("<", "&lt;"), (">", "&gt;")]


def quote_escape(s):
    s = " ".join(str(s).split())
    for a, b in _QESC:
        s = s.replace(a, b)
    return s


def quote_unescape(s):
    s = s.replace("&lt;", "<").replace("&gt;", ">")
    return re.sub(r"\\(.)", r"\1", s)


def quoted(text, src):
    return f"<!--q-->{quote_escape(text)}<!--@q:{src}-->"


def json_span(v, src, limit=240):
    s = canonical(v)
    if len(s) > limit:
        s = s[:limit] + "..."
    fence = "``" if "`" in s else "`"
    pad = " " if fence == "``" else ""
    return f"{fence}{pad}{s}{pad}{fence}<!--@j:{src}-->"


# ---- the registry of verification states ---------------------------------------------------------------------------

def load_states(path=None):
    p = Path(path) if path else REPO / "docs" / "map" / "states.json"
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return None


def families_of_tool(reg, tool):
    if not reg:
        return []
    return [f for f in reg.get("families", []) if tool in ((f.get("states", {}).get("mcp") or {}).get("tools") or [])]


def claim_supported(reg, tool, state):
    """whether some family reachable by this tool reaches the claimed state (demonstration is never a claim)"""
    if state == "demonstration" or tool is None:
        return True
    fams = families_of_tool(reg, tool)
    return any((f["states"].get(state) or {}).get("value") is True for f in fams)
