#!/usr/bin/env python3
"""sweep.py - design_sweep: many design iterations in one call (docs/design-sweep.md).

    python3 tools/design/sweep.py REQUEST.json --lab REPO --results DIR [--mcp CMD] [--out DIR] [--workspace DIR]

openphysics-mcp runs this as a program (the tool design_sweep). A request names parameters {name, min, max, unit}, a
template of tool calls with ${expression} placeholders, outputs, an objective and constraints as expressions, a sampler
(grid, lhs, cmaes, bo) and budgets. Every evaluation opens its calls in a nested stdio MCP session of the same server
(openphysics-mcp --embedded --lab REPO), because the CAD tools are local tools that the engine's own control socket
cannot call. The last line printed is the answer: {"ok": true, "value": {...}} or {"ok": false, "error": {...}}.

Pure Python 3 (numpy only for the Bayesian optimiser, bo.py).
"""
import argparse
import ast
import csv
import json
import math
import os
import queue
import random
import re
import shlex
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import optim  # noqa: E402

NAME_RE = re.compile(r"^[a-z0-9][a-z0-9_-]{0,63}$")
IDENT_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]{0,39}$")
TOKEN_RE = re.compile(r"\$\{([^}]*)\}")
KINDS = ("grid", "lhs", "cmaes", "bo")


class SweepError(Exception):
    def __init__(self, code, message, hint=None):
        super().__init__(message)
        self.code, self.hint = code, hint


class ExprError(Exception):
    pass


# ---------------------------------------------------------------------------------------------------------------------
# expressions: a small, safe subset of Python over numbers, dicts and lists (no calls except the listed functions)

FUNCS = {"abs": abs, "min": min, "max": max, "sum": sum, "len": len, "round": round, "sqrt": math.sqrt,
         "exp": math.exp, "log": math.log, "log10": math.log10, "sin": math.sin, "cos": math.cos, "tan": math.tan,
         "atan": math.atan, "atan2": math.atan2, "hypot": math.hypot, "floor": math.floor, "ceil": math.ceil,
         "pow": math.pow, "radians": math.radians, "degrees": math.degrees}
CONSTS = {"pi": math.pi, "e": math.e, "inf": math.inf, "true": True, "false": False}
BINOPS = {ast.Add: lambda a, b: a + b, ast.Sub: lambda a, b: a - b, ast.Mult: lambda a, b: a * b,
          ast.Div: lambda a, b: a / b, ast.FloorDiv: lambda a, b: a // b, ast.Mod: lambda a, b: a % b}
CMPS = {ast.Lt: lambda a, b: a < b, ast.LtE: lambda a, b: a <= b, ast.Gt: lambda a, b: a > b,
        ast.GtE: lambda a, b: a >= b, ast.Eq: lambda a, b: a == b, ast.NotEq: lambda a, b: a != b}
_cache = {}


def parse(src):
    if not isinstance(src, str) or not src.strip():
        raise ExprError("an expression is a non-empty string")
    if len(src) > 2000:
        raise ExprError("an expression is at most 2000 characters")
    if src not in _cache:
        try:
            _cache[src] = ast.parse(src.strip(), mode="eval").body
        except SyntaxError as e:
            raise ExprError("cannot read '%s': %s" % (src, e.msg))
    return _cache[src]


def ev(node, ns):
    t = type(node)
    if t is ast.Constant:
        if isinstance(node.value, (int, float, str, bool)) or node.value is None:
            return node.value
        raise ExprError("this constant is not allowed")
    if t is ast.Name:
        if node.id in ns:
            return ns[node.id]
        if node.id in CONSTS:
            return CONSTS[node.id]
        raise ExprError("unknown name '%s' (known: %s)" % (node.id, ", ".join(sorted(k for k in ns if not k.startswith("_"))[:30])))
    if t is ast.BinOp:
        a, b = ev(node.left, ns), ev(node.right, ns)
        if type(node.op) is ast.Pow:
            if abs(float(b)) > 400:
                raise ExprError("exponent too large")
            return float(a) ** b
        if type(node.op) in BINOPS:
            try:
                return BINOPS[type(node.op)](a, b)
            except (TypeError, ZeroDivisionError, OverflowError) as e:
                raise ExprError("%s" % e)
        raise ExprError("operator not allowed")
    if t is ast.UnaryOp:
        v = ev(node.operand, ns)
        if type(node.op) is ast.USub:
            return -v
        if type(node.op) is ast.UAdd:
            return +v
        if type(node.op) is ast.Not:
            return not v
        raise ExprError("operator not allowed")
    if t is ast.BoolOp:
        vals = [ev(v, ns) for v in node.values]
        return all(vals) if type(node.op) is ast.And else any(vals)
    if t is ast.Compare:
        left = ev(node.left, ns)
        for op, c in zip(node.ops, node.comparators):
            right = ev(c, ns)
            if type(op) not in CMPS:
                raise ExprError("comparison not allowed")
            if not CMPS[type(op)](left, right):
                return False
            left = right
        return True
    if t is ast.IfExp:
        return ev(node.body, ns) if ev(node.test, ns) else ev(node.orelse, ns)
    if t is ast.Attribute:
        v = ev(node.value, ns)
        if node.attr.startswith("_"):
            raise ExprError("names starting with _ are not reachable")
        if isinstance(v, dict) and node.attr in v:
            return v[node.attr]
        raise ExprError("no field '%s'%s" % (node.attr, " in " + ", ".join(list(v)[:12]) if isinstance(v, dict) else " (not a record)"))
    if t is ast.Subscript:
        v = ev(node.value, ns)
        i = ev(node.slice, ns)
        try:
            return v[i]
        except (KeyError, IndexError, TypeError):
            raise ExprError("cannot take [%r] of that" % (i,))
    if t in (ast.List, ast.Tuple):
        return [ev(x, ns) for x in node.elts]
    if t is ast.Call and type(node.func) is ast.Name and node.func.id in FUNCS and not node.keywords:
        args = [ev(a, ns) for a in node.args]
        try:
            return FUNCS[node.func.id](*args)
        except (TypeError, ValueError, ZeroDivisionError, OverflowError) as e:
            raise ExprError("%s(...): %s" % (node.func.id, e))
    raise ExprError("this form is not allowed in an expression (numbers, names, + - * / ** %%, comparisons, and/or/not, "
                    "a.b, a[i] and %s)" % ", ".join(sorted(FUNCS)[:8] + ["..."]))


def evaluate_expr(src, ns):
    return ev(parse(src), ns)


def margin(src, ns):
    """a constraint as a number g with g <= 0 when it holds: a <= b gives a - b, a >= b gives b - a (strict ones are
    treated as not strict); any other expression is true (0) or false (1)"""
    node = parse(src)
    if type(node) is ast.Compare and len(node.ops) == 1 and type(node.ops[0]) in (ast.Lt, ast.LtE, ast.Gt, ast.GtE):
        a, b = ev(node.left, ns), ev(node.comparators[0], ns)
        if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
            return float(a - b) if type(node.ops[0]) in (ast.Lt, ast.LtE) else float(b - a)
    return 0.0 if ev(node, ns) else 1.0


def fmt(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float):
        return format(v, ".12g")
    return str(v)


def subst(x, ns):
    """${expression} inside strings: a string that is only one placeholder becomes the value itself (a number stays a
    number); a placeholder inside longer text is written into it"""
    if isinstance(x, str):
        m = TOKEN_RE.fullmatch(x)
        if m:
            return evaluate_expr(m.group(1), ns)
        return TOKEN_RE.sub(lambda m: fmt(evaluate_expr(m.group(1), ns)), x)
    if isinstance(x, list):
        return [subst(v, ns) for v in x]
    if isinstance(x, dict):
        return {k: subst(v, ns) for k, v in x.items()}
    return x


# ---------------------------------------------------------------------------------------------------------------------
# the nested MCP session

class Session:
    """one openphysics-mcp over stdio, spoken to as an MCP client"""

    def __init__(self, cmd, cwd, logpath):
        self.cmd, self.cwd, self.logpath = cmd, cwd, logpath
        self.p = None
        self.q = queue.Queue()
        self.nid = 0
        self.dead = True

    def start(self):
        self.log = open(self.logpath, "a")
        self.p = subprocess.Popen(self.cmd, cwd=self.cwd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=self.log,
                                  text=True, bufsize=1)
        self.q = queue.Queue()
        threading.Thread(target=self._read, args=(self.p, self.q), daemon=True).start()
        self.dead = False
        r = self.rpc("initialize", {"protocolVersion": "2025-06-18", "capabilities": {},
                                    "clientInfo": {"name": "design_sweep", "version": "1"}}, 60)
        if "error" in r:
            raise SweepError("UNAVAILABLE", "the nested server refused to start: %s" % r["error"].get("message"))
        self._send({"jsonrpc": "2.0", "method": "notifications/initialized"})

    @staticmethod
    def _read(p, q):
        for line in p.stdout:
            line = line.strip()
            if line.startswith("{"):
                try:
                    q.put(json.loads(line))
                except ValueError:
                    pass
        q.put(None)

    def _send(self, msg):
        self.p.stdin.write(json.dumps(msg) + "\n")
        self.p.stdin.flush()

    def rpc(self, method, params, timeout):
        self.nid += 1
        mid = self.nid
        try:
            self._send({"jsonrpc": "2.0", "id": mid, "method": method, "params": params})
        except (BrokenPipeError, OSError):
            self.kill()
            return {"error": {"message": "the nested server is gone"}}
        end = time.monotonic() + timeout
        while True:
            try:
                m = self.q.get(timeout=max(0.01, end - time.monotonic()))
            except queue.Empty:
                self.kill()
                return {"error": {"message": "no answer within %g s (the nested server was stopped)" % timeout}}
            if m is None:
                self.dead = True
                return {"error": {"message": "the nested server ended"}}
            if m.get("id") == mid:
                return m

    def call(self, tool, args, timeout):
        """(ok, value, message): value is the tool's answer with its {ok, value} wrapper taken off"""
        if self.dead:
            self.start()
        r = self.rpc("tools/call", {"name": tool, "arguments": args}, timeout)
        if "error" in r:
            return False, None, "%s: %s" % (tool, r["error"].get("message", "error"))
        res = r["result"]
        sc = res.get("structuredContent")
        if sc is None:
            text = "".join(c.get("text", "") for c in res.get("content", []) if c.get("type") == "text")
            try:
                sc = json.loads(text)
            except ValueError:
                sc = {"text": text}
        if isinstance(sc, dict) and sc.get("ok") is False or res.get("isError"):
            e = sc.get("error") if isinstance(sc, dict) else None
            if isinstance(e, dict):
                return False, None, "%s: %s: %s%s" % (tool, e.get("code", "error"), e.get("message", ""), (" (" + e["hint"] + ")") if e.get("hint") else "")
            return False, None, "%s: %s" % (tool, json.dumps(sc)[:300])
        if isinstance(sc, dict) and "ok" in sc and "value" in sc:
            return True, sc["value"], None
        return True, sc, None

    def tools(self):
        if self.dead:
            self.start()
        r = self.rpc("tools/list", {}, 60)
        return [t["name"] for t in r.get("result", {}).get("tools", [])]

    def kill(self):
        self.dead = True
        if self.p and self.p.poll() is None:
            self.p.kill()

    def close(self):
        if self.p and self.p.poll() is None:
            try:
                self.p.stdin.close()
                self.p.wait(3)
            except Exception:
                self.p.kill()
        self.dead = True


# ---------------------------------------------------------------------------------------------------------------------
# the request

def num(x, what):
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x):
        raise SweepError("INVALID_ARGUMENT", "%s must be a finite number" % what)
    return float(x)


class Request:
    def __init__(self, req):
        self.raw = req
        if not isinstance(req, dict):
            raise SweepError("INVALID_ARGUMENT", "the request is an object")
        self.name = req.get("name", "")
        if not isinstance(self.name, str) or not NAME_RE.match(self.name):
            raise SweepError("INVALID_ARGUMENT", "name: lowercase letters, digits, _ and - (up to 64)")
        self.params = []
        for i, p in enumerate(req.get("parameters") or []):
            nm = p.get("name") if isinstance(p, dict) else None
            if not isinstance(nm, str) or not IDENT_RE.match(nm) or nm in FUNCS or nm in CONSTS or nm.startswith("_"):
                raise SweepError("INVALID_ARGUMENT", "parameters[%d].name: a letter then letters, digits and _ (not a function name)" % i)
            lo, hi = num(p.get("min"), "parameters[%d].min" % i), num(p.get("max"), "parameters[%d].max" % i)
            if not lo < hi:
                raise SweepError("INVALID_ARGUMENT", "parameters[%d] (%s): min must be below max" % (i, nm))
            if p.get("log") and lo <= 0:
                raise SweepError("INVALID_ARGUMENT", "parameters[%d] (%s): log needs min above 0" % (i, nm))
            self.params.append({"name": nm, "min": lo, "max": hi, "unit": p.get("unit", ""), "integer": bool(p.get("integer")),
                                "log": bool(p.get("log")), "levels": p.get("levels")})
        if not 1 <= len(self.params) <= 40:
            raise SweepError("INVALID_ARGUMENT", "parameters: one to 40 of {name, min, max, unit}")
        names = [p["name"] for p in self.params]
        if len(set(names)) != len(names):
            raise SweepError("INVALID_ARGUMENT", "parameters: names must differ")
        self.derived = req.get("derived") or {}
        self.template = req.get("template")
        if not isinstance(self.template, list) or not 1 <= len(self.template) <= 24:
            raise SweepError("INVALID_ARGUMENT", "template: a list of one to 24 steps {id, tool, args}")
        ids = set()
        for i, s in enumerate(self.template):
            if not isinstance(s, dict) or not isinstance(s.get("tool"), str) or not IDENT_RE.match(str(s.get("id", ""))):
                raise SweepError("INVALID_ARGUMENT", "template[%d]: {id (letters, digits, _), tool, args}" % i)
            if s["tool"] == "design_sweep":
                raise SweepError("INVALID_ARGUMENT", "template[%d]: a sweep cannot start a sweep" % i)
            if s["id"] in ids or s["id"] in names or s["id"] in self.derived:
                raise SweepError("INVALID_ARGUMENT", "template[%d]: id '%s' is already a parameter, derived value or step" % (i, s["id"]))
            ids.add(s["id"])
        self.outputs = req.get("outputs") or {}
        for k, e in list(self.outputs.items()) + list(self.derived.items()):
            if not IDENT_RE.match(k) or k in names or k in ids:
                raise SweepError("INVALID_ARGUMENT", "outputs/derived name '%s' is not a fresh identifier" % k)
            parse_or_raise(e, "outputs/derived '%s'" % k)
        obj = req.get("objectives")
        if obj is None and req.get("objective") is not None:
            obj = [req["objective"]]
        self.objectives = []
        for i, o in enumerate(obj or []):
            if isinstance(o, str):
                o = {"expr": o}
            if not isinstance(o, dict) or o.get("sense", "min") not in ("min", "max"):
                raise SweepError("INVALID_ARGUMENT", "objective: {expr, sense: min or max}")
            parse_or_raise(o.get("expr"), "objective %d" % i)
            self.objectives.append({"expr": o["expr"], "sense": o.get("sense", "min")})
        self.constraints = list(req.get("constraints") or [])
        for i, c in enumerate(self.constraints):
            parse_or_raise(c, "constraints[%d]" % i)
        self.max_evals = int(req.get("max_evaluations", 100))
        if not 1 <= self.max_evals <= 5000:
            raise SweepError("INVALID_ARGUMENT", "max_evaluations: 1 to 5000")
        self.time_budget = float(req.get("time_budget_s", 600))
        if not 1 <= self.time_budget <= 7200:
            raise SweepError("INVALID_ARGUMENT", "time_budget_s: 1 to 7200")
        self.step_timeout = float(req.get("step_timeout_s", 300))
        self.workers = int(req.get("workers", 1))
        if not 1 <= self.workers <= 4:
            raise SweepError("INVALID_ARGUMENT", "workers: 1 to 4")
        self.table_rows = int(req.get("table_rows", 60))
        self.keep_steps = bool(req.get("keep_steps", False))
        sm = req.get("sampler") or {"kind": "lhs"}
        self.sampler = dict(sm)
        self.kind = sm.get("kind", "lhs")
        if self.kind not in KINDS:
            raise SweepError("INVALID_ARGUMENT", "sampler.kind: one of %s" % ", ".join(KINDS))
        self.seed = int(sm.get("seed", 0))
        if self.kind in ("cmaes", "bo"):
            if len(self.objectives) != 1:
                raise SweepError("INVALID_ARGUMENT", "an optimiser (%s) needs exactly one objective" % self.kind,
                                 "for several, sample with lhs or grid (the answer has the Pareto set) or combine them in one expression")
        if self.kind == "bo" and self.max_evals < max(2 * len(self.params), 6) + 1:
            raise SweepError("INVALID_ARGUMENT", "bo needs max_evaluations above its first sample (%d)" % max(2 * len(self.params), 6))

    def value(self, p, u):
        """the parameter's value at u in [0,1]"""
        if p["log"]:
            v = math.exp(math.log(p["min"]) + u * (math.log(p["max"]) - math.log(p["min"])))
        else:
            v = p["min"] + u * (p["max"] - p["min"])
        v = min(p["max"], max(p["min"], v))
        if p["integer"]:
            v = int(min(math.floor(p["max"]), max(math.ceil(p["min"]), round(v))))
        return v

    def unit_of(self, p, v):
        if p["log"]:
            return (math.log(v) - math.log(p["min"])) / (math.log(p["max"]) - math.log(p["min"]))
        return (v - p["min"]) / (p["max"] - p["min"])

    def point(self, u):
        return {p["name"]: self.value(p, ui) for p, ui in zip(self.params, u)}


def parse_or_raise(e, what):
    try:
        parse(e)
    except ExprError as x:
        raise SweepError("INVALID_ARGUMENT", "%s: %s" % (what, x))


# ---------------------------------------------------------------------------------------------------------------------
# the run

class Sweep:
    def __init__(self, req, mcp_cmd, lab, results, out, workspace):
        self.r = Request(req)
        self.lab, self.results, self.out = lab, results, out
        os.makedirs(out, exist_ok=True)
        self.workspace = workspace or os.path.join(out, "workspace")
        os.makedirs(self.workspace, exist_ok=True)
        # --no-inline-pictures: the nested answers carry no pictures named by path (docs/mcp-clients.md, "Pictures a
        # result names by path"), so that a sweep's records are what they were before that change
        cmd = list(mcp_cmd) + ["--embedded", "--workspace", self.workspace, "--no-inline-pictures"]
        if lab:
            cmd += ["--lab", lab]
        if results:
            cmd += ["--lab-results", results]
        self.sessions = queue.Queue()
        self.all_sessions = []
        for w in range(self.r.workers):
            s = Session(cmd, out, os.path.join(out, "nested-%d.log" % w))
            self.all_sessions.append(s)
            self.sessions.put(s)
        self.lock = threading.Lock()
        self.records = []
        self.started = 0
        self.t0 = time.monotonic()
        self.stopped = None
        self.sense = [1.0 if o["sense"] == "min" else -1.0 for o in self.r.objectives]

    # -- one evaluation
    def reserve(self, n):
        """the indices of the next n evaluations, as many as the budget of evaluations allows; they are given out in
        the order of the points, so that a table does not depend on which worker finished first"""
        with self.lock:
            if self.stopped:
                return []
            k = min(n, self.r.max_evals - self.started)
            if k < n:
                self.stopped = "max_evaluations"
            base = self.started
            self.started += k
            return list(range(base, base + k))

    def evaluate_point(self, pt, idx):
        with self.lock:
            if not self.stopped and time.monotonic() - self.t0 >= self.r.time_budget:
                self.stopped = "time_budget"
            if self.stopped in ("time_budget", "template_error"):
                return None
        s = self.sessions.get()
        try:
            rec = self._evaluate(s, idx, pt)
        finally:
            self.sessions.put(s)
        with self.lock:
            self.records.append(rec)
            self._progress()
            fails = [x for x in self.records if x["status"] == "failed"]
            if len(self.records) >= 3 and len(fails) == len(self.records) and len({x["error"] for x in fails}) == 1 and not self.stopped:
                self.stopped = "template_error"
        return rec

    def _evaluate(self, s, idx, pt):
        r = self.r
        t = time.monotonic()
        ns = dict(pt)
        ns["_i"] = idx
        ns["_id"] = "%s-%04d" % (r.name, idx)
        rec = {"i": idx, "id": ns["_id"], "parameters": dict(pt), "derived": {}, "outputs": {}, "objective": None,
               "constraints": [], "violation": 0.0, "feasible": False, "status": "failed", "error": None, "files": {}, "seconds": 0.0}
        step = None
        try:
            for k, e in r.derived.items():
                ns[k] = rec["derived"][k] = evaluate_expr(e, ns)
            for st in r.template:
                step = st["id"]
                args = subst(st.get("args", {}), ns)
                ok, val, msg = s.call(st["tool"], args, float(st.get("timeout_s", r.step_timeout)))
                if not ok:
                    raise ExprError(msg)
                ns[step] = val
                if idx == 0 or r.keep_steps:
                    rec.setdefault("steps", {})[step] = val
                if isinstance(val, dict) and isinstance(val.get("files"), dict):
                    rec["files"][step] = val["files"]
            step = None
            for k, e in r.outputs.items():
                v = evaluate_expr(e, ns)
                if isinstance(v, bool):
                    v = int(v)
                if not isinstance(v, (int, float)) or not math.isfinite(v):
                    raise ExprError("output '%s' is not a finite number (%r)" % (k, v))
                ns[k] = rec["outputs"][k] = v
            objs = []
            for o in r.objectives:
                v = evaluate_expr(o["expr"], ns)
                if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
                    raise ExprError("objective '%s' is not a finite number (%r)" % (o["expr"], v))
                objs.append(float(v))
            rec["objective"] = objs[0] if len(objs) == 1 else (objs or None)
            for c in r.constraints:
                rec["constraints"].append(margin(c, ns))
            rec["violation"] = sum(max(0.0, g) for g in rec["constraints"])
            rec["feasible"] = rec["violation"] <= 0.0
            rec["status"] = "ok"
        except ExprError as e:
            rec["error"] = ("step %s: " % step if step else "") + str(e)
        except SweepError:
            raise
        rec["seconds"] = round(time.monotonic() - t, 3)
        return rec

    def evaluate_many(self, pts):
        n0 = len(pts)
        idxs = self.reserve(n0)
        pts = pts[:len(idxs)]
        if self.r.workers == 1 or len(pts) <= 1:
            out = [self.evaluate_point(p, i) for p, i in zip(pts, idxs)]
        else:
            with ThreadPoolExecutor(self.r.workers) as ex:
                out = list(ex.map(self.evaluate_point, pts, idxs))
        return out + [None] * (n0 - len(out))

    def _progress(self):
        best = self._best(self.records)
        tmp = os.path.join(self.out, "progress.json.tmp")
        with open(tmp, "w") as f:
            json.dump({"evaluations_done": len(self.records), "started": self.started, "max_evaluations": self.r.max_evals,
                       "seconds": round(time.monotonic() - self.t0, 1), "best_objective": best["objective"] if best else None}, f)
        os.replace(tmp, os.path.join(self.out, "progress.json"))
        print("[design_sweep] %d/%d done" % (len(self.records), self.r.max_evals), file=sys.stderr)

    # -- keys for the optimisers
    def key(self, rec):
        if rec is None:
            return (3, 0.0)
        if rec["status"] != "ok":
            return (2, 0.0)
        if not rec["feasible"]:
            return (1, rec["violation"])
        return (0, self.sense[0] * rec["objective"])

    def run(self):
        r = self.r
        first = self.sessions.queue[0]
        try:
            have = set(first.tools())
        except SweepError:
            raise
        if not have:
            raise SweepError("UNAVAILABLE", "the nested server listed no tools", "is --mcp an openphysics-mcp built with this repository?")
        for st in r.template:
            if st["tool"] not in have:
                raise SweepError("INVALID_ARGUMENT", "template step '%s': no tool named '%s' in the nested server" % (st["id"], st["tool"]),
                                 "known: " + ", ".join(sorted(have)[:60]) + (" (CAD tools need --lab with build/openphysics-cad built)" if st["tool"].startswith("cad_") else ""))
        d = len(r.params)
        rng = random.Random(r.seed)
        sm = r.sampler
        info = {"kind": r.kind, "seed": r.seed}
        if r.kind == "grid":
            pts = self.grid_points()
            if len(pts) > r.max_evals:
                raise SweepError("INVALID_ARGUMENT", "the grid has %d points but max_evaluations is %d" % (len(pts), r.max_evals),
                                 "fewer levels, or raise max_evaluations")
            info["points"] = len(pts)
            self.evaluate_many(pts)
        elif r.kind == "lhs":
            n = int(sm.get("n", r.max_evals))
            if not 1 <= n <= r.max_evals:
                raise SweepError("INVALID_ARGUMENT", "sampler.n must be 1 to max_evaluations (%d)" % r.max_evals)
            X = optim.lhs_maximin(n, d, rng, int(sm.get("tries", 50))) if sm.get("criterion") == "maximin" else optim.lhs_unit(n, d, rng, sm.get("criterion") == "centred")
            info["points"] = n
            self.evaluate_many([r.point(u) for u in X])
        elif r.kind == "cmaes":
            x0 = [0.5] * d
            if isinstance(sm.get("start"), dict):
                x0 = [min(1.0, max(0.0, r.unit_of(p, float(sm["start"].get(p["name"], (p["min"] + p["max"]) / 2))))) for p in r.params]

            def batch(X):
                return [self.key(x) for x in self.evaluate_many([r.point(u) for u in X])]
            optim.cmaes(batch, d, rng, r.max_evals, x0, float(sm.get("sigma0", 0.3)), sm.get("popsize"), lambda: bool(self.stopped))
        else:
            self.run_bo(rng)
        return self.finish(info)

    def grid_points(self):
        r = self.r
        spec = r.sampler.get("levels", 3)
        axes = []
        for p in r.params:
            n = p["levels"] or (spec.get(p["name"], 3) if isinstance(spec, dict) else spec)
            if not isinstance(n, int) or not 1 <= n <= 1000:
                raise SweepError("INVALID_ARGUMENT", "grid levels for %s: an integer from 1 to 1000" % p["name"])
            axes.append(optim.grid_levels(p["min"], p["max"], n, p["log"], p["integer"]))
        pts = [{}]
        for p, ax in zip(r.params, axes):
            pts = [dict(q, **{p["name"]: v}) for q in pts for v in ax]
        return pts

    def run_bo(self, rng_unused):
        try:
            import numpy as np
            import bo
        except ImportError:
            raise SweepError("UNAVAILABLE", "the Bayesian optimiser needs numpy", "use sampler.kind cmaes, which needs nothing")
        r = self.r
        d = len(r.params)
        nrng = np.random.default_rng(r.seed)
        hist = {"y": [], "g": []}

        def f(x):
            rec = (self.evaluate_many([r.point(list(x))]) or [None])[0]
            if rec is None:
                raise StopIteration
            nc = len(r.constraints)
            if rec["status"] == "ok":
                y, g = self.sense[0] * rec["objective"], list(rec["constraints"])
                hist["y"].append(y)
                hist["g"].append(g)
            else:  # a failed evaluation: the worst objective seen and a violated constraint
                y = max(hist["y"]) if hist["y"] else 0.0
                g = [(max(h[j] for h in hist["g"]) if hist["g"] else 0.0) + 1.0 for j in range(max(nc, 1))] if nc else [1.0]
            return y, (g if nc else None)

        opt = bo.BO(f, d, nrng, n_init=max(2 * d, 6), batch=1)
        try:
            while len(opt.X) < r.max_evals and not self.stopped:
                opt.step()
        except StopIteration:
            pass

    # -- the answer
    def _best(self, recs):
        if not self.r.objectives:
            return None
        ok = [x for x in recs if x["status"] == "ok" and x["feasible"] and x["objective"] is not None]
        if not ok or len(self.r.objectives) != 1:
            return None
        return min(ok, key=lambda x: self.sense[0] * x["objective"])

    def pareto(self, recs):
        if len(self.r.objectives) < 2:
            return []
        ok = [x for x in recs if x["status"] == "ok" and x["feasible"]]
        vec = {x["i"]: [s * v for s, v in zip(self.sense, x["objective"])] for x in ok}
        out = []
        for x in ok:
            a = vec[x["i"]]
            if not any(all(b[k] <= a[k] for k in range(len(a))) and any(b[k] < a[k] for k in range(len(a)))
                       for y in ok if y is not x for b in [vec[y["i"]]]):
                out.append(x)
        return out

    def finish(self, info):
        r = self.r
        recs = sorted(self.records, key=lambda x: x["i"])
        ok = [x for x in recs if x["status"] == "ok"]
        feas = [x for x in ok if x["feasible"]]
        best = self._best(recs)
        pareto = self.pareto(recs)
        pn = [p["name"] for p in r.params]
        dn, on = list(r.derived), list(r.outputs)
        cols = ["i"] + pn + dn + on + (["objective"] if len(r.objectives) == 1 else ["objective_%d" % k for k in range(len(r.objectives))]) + ["violation", "feasible", "status"]

        def row(x):
            ob = x["objective"] if isinstance(x["objective"], list) else [x["objective"]]
            return ([x["i"]] + [x["parameters"][k] for k in pn] + [x["derived"].get(k) for k in dn] + [x["outputs"].get(k) for k in on]
                    + (ob if r.objectives else []) + [x["violation"], x["feasible"], x["status"]])
        if not r.objectives:
            cols = [c for c in cols if not c.startswith("objective")]
        files = {"request": os.path.join(self.out, "request.json"), "evaluations_json": os.path.join(self.out, "evaluations.json"),
                 "evaluations_csv": os.path.join(self.out, "evaluations.csv"), "result": os.path.join(self.out, "result.json"),
                 "picture_svg": os.path.join(self.out, "sweep.svg"), "folder": self.out}
        first = recs[0].get("steps") if recs else None
        with open(files["evaluations_json"], "w") as f:
            json.dump({"columns": cols, "parameters": r.params,
                       "evaluations": recs if r.keep_steps else [{k: v for k, v in x.items() if k != "steps"} for x in recs]}, f, indent=1)
        with open(files["evaluations_csv"], "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(cols + ["error", "seconds"])
            for x in recs:
                w.writerow(row(x) + [x["error"] or "", x["seconds"]])
        try:
            write_svg(files["picture_svg"], r, recs, best)
        except Exception as e:  # a picture never fails a sweep
            print("[design_sweep] no picture: %s" % e, file=sys.stderr)
            files.pop("picture_svg")
        shown = recs
        if len(recs) > r.table_rows:  # the best first, then the rest in order
            key = (lambda x: (x["status"] != "ok", not x["feasible"], self.sense[0] * (x["objective"] or 0.0))) if len(r.objectives) == 1 else (lambda x: (x["status"] != "ok", not x["feasible"], x["i"]))
            shown = sorted(recs, key=key)[:r.table_rows]
        sanitise = lambda x: {k: x[k] for k in ("i", "id", "parameters", "derived", "outputs", "objective", "constraints", "violation", "feasible", "status", "error", "files")}
        stopped = self.stopped or ("completed" if len(recs) else "no_evaluation")
        value = {"name": r.name, "evaluations": len(recs), "succeeded": len(ok), "failed": len(recs) - len(ok), "feasible": len(feas),
                 "stopped": stopped,
                 "seconds": round(time.monotonic() - self.t0, 1), "sampler": info,
                 "parameters": [{k: p[k] for k in ("name", "min", "max", "unit")} for p in r.params],
                 "objectives": r.objectives, "constraints": r.constraints,
                 "best": sanitise(best) if best else None, "pareto": [sanitise(x) for x in pareto],
                 "table": {"columns": cols, "rows": [row(x) for x in shown], "rows_shown": len(shown), "rows_total": len(recs)},
                 "files": files}
        if r.objectives and len(r.objectives) == 1 and not best and ok:
            least = min(ok, key=lambda x: x["violation"])
            value["least_violating"] = sanitise(least)
        if first:  # what the first evaluation's calls answered, shortened, so that the outputs can name its fields
            value["first_answers"] = shorten(first)
        if stopped == "template_error":
            value["error_sample"] = recs[0]["error"] if recs else None
        if recs and len(recs) == len([x for x in recs if x["status"] != "ok"]):
            value["error_sample"] = recs[0]["error"]
        value["next"] = ("geometry_import the STL of the best point and mesh it, or run a finer sweep around it (narrow min and max)"
                         if best else "read table.rows and files.evaluations_csv; change the template or the limits where the errors or violations say")
        with open(files["result"], "w") as f:
            json.dump(value, f, indent=1)
        return value

    def close(self):
        for s in self.all_sessions:
            s.close()


def shorten(x, depth=0):
    """a copy of an answer with long lists cut to 6 items and long text to 160 characters"""
    if isinstance(x, dict):
        return {k: shorten(v, depth + 1) for k, v in list(x.items())[:40]}
    if isinstance(x, list):
        return [shorten(v, depth + 1) for v in x[:6]] + (["... %d more" % (len(x) - 6)] if len(x) > 6 else [])
    if isinstance(x, str) and len(x) > 160:
        return x[:160] + "..."
    return x


# ---------------------------------------------------------------------------------------------------------------------
# the picture: objective against evaluation order (with the best so far), and against the first parameter

def write_svg(path, r, recs, best):
    W, H, P = 920, 340, 46
    pts = [x for x in recs if x["status"] == "ok" and isinstance(x["objective"], (int, float))]
    sense = 1.0 if not r.objectives or r.objectives[0]["sense"] == "min" else -1.0
    lab = r.objectives[0]["expr"] if r.objectives else "(no objective)"
    out = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" font-family="sans-serif" font-size="11">' % (W, H, W, H),
           '<rect width="%d" height="%d" fill="#fbfaf7"/>' % (W, H),
           '<text x="%d" y="18" font-size="13" fill="#222">%s: %d evaluations, %d feasible%s</text>' % (
               P, esc(r.name), len(recs), sum(1 for x in recs if x["feasible"]), ", best %s = %.6g" % (esc(lab), best["objective"]) if best else "")]
    if pts:
        ys = [x["objective"] for x in pts]
        lo, hi = min(ys), max(ys)
        if hi == lo:
            lo, hi = lo - 1, hi + 1

        def panel(x0, w, xs, xl, xh, xlabel):
            out.append('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="#bbb"/>' % (x0, P, w, H - 2 * P))
            out.append('<text x="%d" y="%d" fill="#555" text-anchor="middle">%s</text>' % (x0 + w // 2, H - 12, esc(xlabel)))
            out.append('<text x="%d" y="%d" fill="#555" text-anchor="end">%.4g</text><text x="%d" y="%d" fill="#555" text-anchor="end">%.4g</text>' % (x0 - 4, P + 10, hi, x0 - 4, H - P, lo))
            out.append('<text x="%d" y="%d" fill="#555">%.4g</text><text x="%d" y="%d" fill="#555" text-anchor="end">%.4g</text>' % (x0, H - P + 14, xl, x0 + w, H - P + 14, xh))
            for x, xv in zip(pts, xs):
                cx = x0 + (xv - xl) / ((xh - xl) or 1) * w
                cy = H - P - (x["objective"] - lo) / (hi - lo) * (H - 2 * P)
                out.append('<circle cx="%.1f" cy="%.1f" r="3.5" fill="%s" fill-opacity="0.8"/>' % (cx, cy, "#2f6f4f" if x["feasible"] else "#b5b0a5"))
            return
        panel(P, 400, [x["i"] for x in pts], 0, max(1, max(x["i"] for x in pts)), "evaluation (green feasible, grey not)")
        # the best so far over the feasible evaluations
        runbest, line = None, []
        for x in pts:
            if x["feasible"] and (runbest is None or sense * x["objective"] < sense * runbest):
                runbest = x["objective"]
            if runbest is not None:
                line.append((P + x["i"] / (max(1, max(q["i"] for q in pts))) * 400, H - P - (runbest - lo) / (hi - lo) * (H - 2 * P)))
        if len(line) > 1:
            out.append('<polyline points="%s" fill="none" stroke="#333" stroke-width="1.2"/>' % " ".join("%.1f,%.1f" % q for q in line))
        p0 = r.params[0]
        panel(P + 440, 400, [x["parameters"][p0["name"]] for x in pts], p0["min"], p0["max"], "%s%s" % (p0["name"], " (%s)" % p0["unit"] if p0["unit"] else ""))
    else:
        out.append('<text x="%d" y="%d" fill="#555">no evaluation succeeded</text>' % (P, 80))
    out.append("</svg>")
    with open(path, "w") as f:
        f.write("\n".join(out))


def esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


# ---------------------------------------------------------------------------------------------------------------------

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("request")
    ap.add_argument("--mcp", default=None, help="the nested server's command (default: LAB/openphysics-mcp)")
    ap.add_argument("--lab", default="")
    ap.add_argument("--results", default="")
    ap.add_argument("--out", default=None)
    ap.add_argument("--workspace", default=None)
    a = ap.parse_args(argv)
    try:
        with open(a.request) as f:
            req = json.load(f)
        # the server passes its own path, which may hold a space: a path that exists is one word, not split
        mcp = ([a.mcp] if os.path.exists(a.mcp) else shlex.split(a.mcp)) if a.mcp else [os.path.join(a.lab, "openphysics-mcp")]
        if not os.path.exists(mcp[0]) and len(mcp) == 1:
            raise SweepError("UNAVAILABLE", "no openphysics-mcp at %s" % mcp[0], "make openphysics-mcp in the repository")
        out = a.out or os.path.join(a.results or ".", "design", str(req.get("name", "sweep")))
        sw = Sweep(req, mcp, a.lab, a.results, out, a.workspace)
        try:
            with open(os.path.join(out, "request.json"), "w") as f:
                json.dump(req, f, indent=1)
            value = sw.run()
        finally:
            sw.close()
        print(json.dumps({"ok": True, "value": value}))
        return 0
    except SweepError as e:
        print(json.dumps({"ok": False, "error": {"code": e.code, "message": str(e), "hint": e.hint or "see docs/design-sweep.md"}}))
        return 1
    except (OSError, ValueError) as e:
        print(json.dumps({"ok": False, "error": {"code": "INVALID_ARGUMENT", "message": str(e), "hint": "see docs/design-sweep.md"}}))
        return 1


if __name__ == "__main__":
    sys.exit(main())
