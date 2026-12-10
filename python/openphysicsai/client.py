"""openphysicsai.Client: the typed layer over a session (docs/python.md).

    from openphysicsai import Client, ToolError
    with Client.spawn(workspace="/tmp/ws", read_roots=["/tmp/parts"]) as c:
        c.call("project_create", name="beam")
        c.call("geometry_import", path="/tmp/parts/beam.stl", units="mm", name="beam")
        ...
        job = c.call("analysis_run", analysis="static_structural")["job_id"]
        status = c.job_wait(job)

call() returns a Result (ok, value, error, revision, images, raw) and raises ToolError when the tool refused, unless
raise_error=False. A JSON-RPC error is a ProtocolError, a server that died is ServerExited, a call past its limit is
CallTimeout. The tool's name and the arguments dict are positional only, so every argument name works as a keyword
(run_status's own `tool` and `name` included); the call's options are timeout, raise_error and images_dir.
"""
import base64
import hashlib
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

from .session import PROTOCOL, HttpSession, StdioSession

REPO = Path(__file__).resolve().parent.parent.parent   # python/openphysicsai/client.py -> the repository, when run from it
# job_wait asks again only while a job is queued or running, as openphysics-ctl --wait does (src/ctl/cli_local.c;
# docs/python.md, P1k3). It returns the status of a job that succeeded or was paused, and raises JobFailed for every
# other state: one that ended without results (failed, cancelled; interrupted, unknown and unreadable are final states
# of a job found in a run directory, an earlier session or another process: src/ctl/runindex.c, which job_status
# reports at once, without waiting; P1k and P1k2), a state this client does not know, or an answer without a state
JOB_WAITING = ("queued", "running")
JOB_RETURNED = ("succeeded", "paused")
JOB_FAILED = ("failed", "cancelled", "interrupted", "unknown", "unreadable")
ENDED = JOB_RETURNED + JOB_FAILED
JOB_WAIT_MAX_S = 60.0   # job_status's wait_seconds is at most 60 (src/ctl/ops_schema.json)


class OpenPhysicsError(Exception):
    """every error this package raises"""


class ToolError(OpenPhysicsError):
    """a tool refused or failed: its error object's code, message, hint and details"""

    def __init__(self, code, message, hint=None, details=None, tool=None, result=None):
        self.code, self.message, self.hint, self.details, self.tool, self.result = code, message, hint, details, tool, result
        text = (f"{tool}: " if tool else "") + f"{code}: {message}" + (f" (hint: {hint})" if hint else "")
        super().__init__(text)

    @classmethod
    def from_result(cls, result):
        e = result.error or {}
        return cls(e.get("code", "ERROR"), e.get("message", ""), e.get("hint"), e.get("details"), result.tool, result)


class JobFailed(ToolError):
    """a job that ended without results: failed or cancelled, or, for a job found in a run directory, interrupted,
    unknown or unreadable; also a job_status answer in a state this client does not know (code UNEXPECTED_STATE) or
    without a state (code NO_STATE), on which job_wait stops rather than asking forever. status is the last job_status
    value (its checkpoint and recovery_options, when it has them)"""

    def __init__(self, job_id, status):
        status = status if isinstance(status, dict) else {"value": status}
        state = status.get("state")
        self.job_id, self.state, self.status = job_id, state, status
        e = status.get("error") if isinstance(status.get("error"), dict) else {}
        why = e.get("message") or status.get("message") or status.get("unreadable_reason") or status.get("state_basis")
        recovery = status.get("recovery_options")
        hint = e.get("hint") or ("; ".join(str(x) for x in recovery) if isinstance(recovery, list) and recovery else None)
        if state is None:
            code, text = "NO_STATE", f"job {job_id}: job_status answered with no state"
        elif state in JOB_FAILED:
            code, text = state.upper(), f"job {job_id} ended {state}"
        else:
            code, text = "UNEXPECTED_STATE", (f"job {job_id} answered the state {state!r}, which this client does not know "
                                              f"(job_wait waits only while a job is queued or running)")
        super().__init__(e.get("code", code), text + (f": {why}" if why else ""), hint, e.get("details"), "job_status")


class ProtocolError(OpenPhysicsError):
    """a JSON-RPC error answer (an unknown tool, arguments that are not an object, a method the server lacks)"""

    def __init__(self, error, method=None, tool=None):
        self.error = error if isinstance(error, dict) else {"message": str(error)}
        self.code, self.message, self.data = self.error.get("code"), self.error.get("message", ""), self.error.get("data")
        self.method, self.tool = method, tool
        super().__init__(f"{tool or method or 'request'}: JSON-RPC error {self.code}: {self.message}")


class ServerExited(OpenPhysicsError, EOFError):
    """the server closed its output: it exited or crashed. returncode and the end of its standard error, when kept."""

    def __init__(self, message, returncode=None, stderr_tail=""):
        self.returncode, self.stderr_tail = returncode, stderr_tail
        super().__init__(message + (f" (exit code {returncode})" if returncode is not None else "")
                         + (f"; its last words: {stderr_tail.strip()[-600:]}" if stderr_tail.strip() else ""))


class CallTimeout(OpenPhysicsError, TimeoutError):
    """no answer within the call's limit; for a background run, the run goes on (folder names it)"""

    def __init__(self, message, tool=None, seconds=None, folder=None):
        self.tool, self.seconds, self.folder = tool, seconds, folder
        super().__init__(message)


class Image:
    """a picture of a tool's answer: kept as a file (path) when the client has an images_dir, else in data"""

    def __init__(self, name, mime_type, data, sha256, path=None):
        self.name, self.mime_type, self.sha256, self.size, self.path = name, mime_type, sha256, len(data), path
        self.data = None if path else data

    def save(self, path):
        """writes the picture to path (only while its bytes are held: data) and returns the path"""
        if self.data is None:
            raise ValueError(f"{self.name}: the picture is in {self.path}, not held in memory")
        Path(path).write_bytes(self.data)
        return Path(path)

    def __repr__(self):
        return f"Image({self.name!r}, {self.mime_type}, {self.size} bytes, sha256 {self.sha256[:12]}..., {self.path or 'in memory'})"


class Result:
    """a tool's answer: ok, value (the tool's own result), error (its error object when it failed), revision, replayed,
    images, structured (the whole structuredContent), raw (the JSON-RPC answer without the pictures' base64), seconds.
    result[key] and result.get(key) read the value."""

    def __init__(self, tool, structured, raw, images, seconds, is_error):
        self.tool, self.structured, self.raw, self.images, self.seconds = tool, structured, raw, images, seconds
        self.ok = bool(structured.get("ok", not is_error))
        self.value = structured.get("value", structured) if self.ok else structured.get("value")
        self.error = None if self.ok else (structured.get("error") or {"code": "ERROR", "message": structured.get("text", "")})
        self.revision = structured.get("revision")
        self.replayed = bool(structured.get("replayed", False))

    def __getitem__(self, key):
        return self.value[key]

    def get(self, key, default=None):
        return self.value.get(key, default) if isinstance(self.value, dict) else default

    def __contains__(self, key):
        return isinstance(self.value, dict) and key in self.value

    def __repr__(self):
        body = json.dumps(self.value if self.ok else self.error)
        return f"Result({self.tool}, ok={self.ok}, {body[:200]}{'...' if len(body) > 200 else ''})"


def _safe(name):
    """an image's own name with only letters, digits, '.', '_' and '-' kept (openphysics-ctl --images)"""
    return "".join(c if (c.isascii() and c.isalnum()) or c in "._-" else "_" for c in name)


def find_server(binary=None):
    """openphysics-mcp: the binary given, else $OPENPHYSICS_BIN (or $NAVIER_BIN) / openphysics-mcp, else this repository's,
    else the one on PATH"""
    if binary:
        return Path(binary)
    looked = []
    env = os.environ.get("OPENPHYSICS_BIN") or os.environ.get("NAVIER_BIN")
    for p in ([Path(env) / "openphysics-mcp"] if env else []) + [REPO / "openphysics-mcp"]:
        looked.append(str(p))
        if p.is_file() and os.access(p, os.X_OK):
            return p
    w = shutil.which("openphysics-mcp")
    if w:
        return Path(w)
    raise FileNotFoundError("openphysics-mcp not found (looked in " + ", ".join(looked) + " and on PATH); build it with "
                            "`make am` or pass binary=")


class Client:
    """a typed MCP client of openphysics-mcp. Make one with Client.spawn (a server of its own), Client.command (any
    command line, such as an MCP configuration's) or Client.http (the local HTTP adapter)."""

    def __init__(self, session, *, images_dir=None, timeout=120.0, busy_stretch=False, protocol=PROTOCOL,
                 client_name="openphysicsai", client_version="1"):
        self.session = session
        self.images_dir = Path(images_dir) if images_dir else None
        self.timeout = timeout
        self._dead = None
        self._tools = None
        if isinstance(session, StdioSession) and not busy_stretch:
            session.busy = lambda: 1.0   # a timeout is the caller's (P1m); busy_stretch=True keeps mcptest's stretch
        t0 = time.time()
        resp = self._rpc("initialize", {"protocolVersion": protocol, "capabilities": {},
                                        "clientInfo": {"name": client_name, "version": client_version}}, max(timeout, 30.0))
        if "error" in resp:
            raise ProtocolError(resp["error"], "initialize")
        self.server_info = resp.get("result", {})
        self.protocol = self.server_info.get("protocolVersion")
        if isinstance(session, HttpSession):
            session.version = self.protocol
        session.notify("notifications/initialized")
        self.init_seconds = time.time() - t0

    # ---- making one ----------------------------------------------------------------------------------------------

    @classmethod
    def spawn(cls, binary=None, *, embedded=True, connect=None, workspace=None, read_roots=(), write_roots=(), lab=None,
              lab_results=None, campaigns=None, profile=None, args=(), env=None, cwd=None, stderr="tail", **kw):
        """starts openphysics-mcp: embedded (an engine of its own, the default) or connected to a running server
        (connect: its socket). workspace, read_roots, write_roots, lab, lab_results, campaigns and profile are the
        server's options of the same names (docs/mcp-clients.md); args are passed on after them."""
        cmd = [str(find_server(binary))]
        if connect:
            cmd += ["--connect", str(connect)]
        elif embedded:
            cmd += ["--embedded"]
        if workspace:
            cmd += ["--workspace", str(workspace)]
        for r in read_roots:
            cmd += ["--allow-read", str(r)]
        for r in write_roots:
            cmd += ["--allow-write", str(r)]
        for flag, v in (("--lab", lab), ("--lab-results", lab_results), ("--campaigns", campaigns), ("--profile", profile)):
            if v:
                cmd += [flag, str(v)]
        cmd += [str(a) for a in args]
        return cls.command(cmd, env=env, cwd=cwd, stderr=stderr, **kw)

    @classmethod
    def command(cls, cmd, *, env=None, cwd=None, stderr="tail", **kw):
        """starts any MCP server command line (a list) and speaks to it over stdio. stderr: "tail" (keep the last
        64 KiB, said by ServerExited), a file object, subprocess.DEVNULL, or subprocess.PIPE"""
        session = StdioSession(cmd, env=env, stderr=stderr, cwd=cwd, record_lines=False)
        try:
            return cls(session, **kw)
        except BaseException:
            session.proc.kill()
            session.proc.wait()
            raise

    @classmethod
    def http(cls, url, **kw):
        """the local Streamable HTTP adapter, tools/mcp_http.py (url: http://127.0.0.1:PORT/mcp)"""
        return cls(HttpSession(url), **kw)

    @property
    def proc(self):
        return self.session.proc

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def close(self, timeout=10):
        """ends the session: the server's exit code and its standard error (or the kept end of it)"""
        return self.session.close(timeout)

    # ---- the conversation ----------------------------------------------------------------------------------------

    def _exited(self, why):
        proc = getattr(self.session, "proc", None)
        code = None
        if proc is not None:
            try:
                code = proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                code = None
            t = getattr(self.session, "_drainer", None)
            if t is not None:
                t.join(timeout=2)
        tail = self.session.stderr_tail() if hasattr(self.session, "stderr_tail") else ""
        self._dead = ServerExited(f"openphysics-mcp {why}", code, tail)
        return self._dead

    def _rpc(self, method, params, timeout):
        """one request; its answer, skipping notifications and late answers to earlier requests that timed out"""
        if self._dead is not None:
            raise self._dead
        s = self.session
        if isinstance(s, HttpSession):
            try:
                return s.request(method, params, timeout)
            except TimeoutError as e:
                raise CallTimeout(f"{params.get('name', method) if params else method}: no answer after {timeout:g} s",
                                  params.get("name") if params else None, timeout) from e
            except EOFError as e:
                raise ServerExited(str(e)) from e
        rid = s.next_id
        s.next_id += 1
        msg = {"jsonrpc": "2.0", "id": rid, "method": method}
        if params is not None:
            msg["params"] = params
        t0 = time.time()
        try:
            s.send(msg)
        except (BrokenPipeError, ValueError, OSError):
            raise self._exited("is not running")
        while True:
            left = t0 + timeout - time.time()
            try:
                if left <= 0:
                    raise TimeoutError
                resp = s.recv(left)
            except TimeoutError:
                what = params.get("name", method) if method == "tools/call" else method
                raise CallTimeout(f"{what}: no answer after {time.time() - t0:.1f} s (limit {timeout:g} s)",
                                  params.get("name") if method == "tools/call" else None, timeout) from None
            except EOFError:
                raise self._exited("closed its output") from None
            if isinstance(resp, dict) and resp.get("id") == rid:
                return resp

    def call(self, tool, args=None, /, *, timeout=None, raise_error=True, images_dir=None, **kwargs):
        """calls a tool: its Result. Raises ToolError when the tool refused (unless raise_error=False), ProtocolError,
        ServerExited, CallTimeout. images_dir: where this call's pictures go (default the client's)."""
        arguments = dict(args or {})
        arguments.update(kwargs)
        t0 = time.time()
        resp = self._rpc("tools/call", {"name": tool, "arguments": arguments}, self.timeout if timeout is None else timeout)
        if "error" in resp:
            raise ProtocolError(resp["error"], "tools/call", tool)
        result = self._result(tool, resp, images_dir if images_dir is not None else self.images_dir, time.time() - t0)
        if not result.ok and raise_error:
            raise ToolError.from_result(result)
        return result

    def _result(self, tool, resp, images_dir, seconds):
        res = resp.get("result") or {}
        content = res.get("content") or []
        is_error = bool(res.get("isError", False))
        sc = res.get("structuredContent")
        if not isinstance(sc, dict):   # revision 2024-11-05: the envelope is the JSON text item
            sc, texts = None, [c.get("text", "") for c in content if c.get("type") == "text"]
            for t in reversed(texts):
                try:
                    obj = json.loads(t)
                except ValueError:
                    continue
                if isinstance(obj, dict) and "ok" in obj:
                    sc = obj
                    break
            if sc is None:
                sc = {"ok": not is_error, "text": "\n".join(texts)}
                if not is_error:
                    sc["value"] = {"text": sc["text"]}
        names = sc.get("images") or []
        images, k = [], 0
        for item in content:
            if item.get("type") != "image" or "data" not in item:
                continue
            k += 1
            data = base64.b64decode(item["data"])
            sha = hashlib.sha256(data).hexdigest()
            name = names[k - 1].get("name", "") if k - 1 < len(names) and isinstance(names[k - 1], dict) else ""
            path = self._keep(images_dir, tool, k, name, data, sha) if images_dir else None
            images.append(Image(name, item.get("mimeType", ""), data, sha, path))
            del item["data"]
            item["sha256"] = sha
            if path:
                item["path"] = str(path)
        return Result(tool, sc, resp, images, seconds, is_error)

    @staticmethod
    def _keep(folder, tool, k, name, data, sha):
        """DIR/<tool>_<k>_<name> (openphysics-ctl --images); a name already taken by other bytes gets -2, -3... before
        its extension, so that an earlier picture's file is never replaced"""
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=True)
        safe = _safe(name) or "image"
        stem, ext = safe.rsplit(".", 1) if "." in safe.strip(".") else (safe, None)
        n = 1
        while True:
            own = safe if n == 1 else (f"{stem}-{n}.{ext}" if ext is not None else f"{safe}-{n}")
            p = folder / f"{tool}_{k}_{own}"
            if not p.exists():
                tmp = p.with_name(p.name + f".tmp{os.getpid()}")
                tmp.write_bytes(data)
                tmp.replace(p)
                return p
            if hashlib.sha256(p.read_bytes()).hexdigest() == sha:
                return p
            n += 1

    # ---- what the server offers ------------------------------------------------------------------------------------

    def tools(self, refresh=False):
        """every tool the server lists (following nextCursor), asked once"""
        if self._tools is None or refresh:
            tools, cursor = [], None
            while True:
                resp = self._rpc("tools/list", {"cursor": cursor} if cursor else {}, max(self.timeout, 30.0))
                if "error" in resp:
                    raise ProtocolError(resp["error"], "tools/list")
                r = resp.get("result") or {}
                tools += r.get("tools") or []
                cursor = r.get("nextCursor")
                if not cursor:
                    break
            self._tools = tools
        return self._tools

    def serves(self, name):
        return any(t.get("name") == name for t in self.tools())

    # ---- jobs and background runs ----------------------------------------------------------------------------------

    def job_wait(self, job_id, *, poll_s=20, limit_s=None, on_progress=None):
        """follows an engine job (analysis_run and the like) with job_status while it is queued or running (P1k3, as
        openphysics-ctl --wait): its last status when it succeeded or paused; JobFailed for any other state, which is
        when it failed or was cancelled, or, for a job found in a run directory (an earlier session or another process),
        was interrupted, unknown or unreadable, and also for a state this client does not know or an answer without a
        state; CallTimeout past limit_s. on_progress(status) is called with every answer before the last.

        job_status waits up to poll_s only for a job of this session; for any other it answers at once, so a question
        is never asked sooner than poll_s after the one before (P1k2). A poll_s above 60 s is asked as 60 s, the bound
        of job_status's wait_seconds."""
        if not (isinstance(poll_s, (int, float)) and poll_s > 0):
            raise ValueError(f"job_wait: poll_s must be a positive number of seconds, not {poll_s!r}")
        poll_s = min(float(poll_s), JOB_WAIT_MAX_S)
        t0 = time.time()
        while True:
            asked = time.time()
            wait = poll_s if limit_s is None else max(0.0, min(poll_s, t0 + limit_s - asked))
            st = self.call("job_status", job_id=job_id, wait_seconds=wait, timeout=wait + max(self.timeout, 30.0)).value
            if not isinstance(st, dict):
                st = {"value": st}
            state = st.get("state")
            if state in JOB_RETURNED:
                return st
            if state not in JOB_WAITING:
                raise JobFailed(job_id, st)
            if limit_s is not None and time.time() - t0 > limit_s:
                raise CallTimeout(f"job {job_id} still {state} after {limit_s:g} s", "job_status", limit_s)
            if on_progress:
                on_progress(st)
            rest = poll_s - (time.time() - asked)
            if limit_s is not None:
                rest = min(rest, t0 + limit_s - time.time())
            if rest > 0:
                time.sleep(rest)

    def call_long(self, tool, args=None, /, *, wait_seconds=50.0, timeout=1200.0, raise_error=True, images_dir=None,
                  **kwargs):
        """a long tool (nozzle_flow, cad_part, design_sweep...: docs/mcp-clients.md, background runs) run in the
        background and followed with run_status until it ends, so that no single answer waits longer than
        wait_seconds: the same Result as a call that waits. Where the server does not serve run_status (--profile
        design), one call that waits for the end. Past timeout: CallTimeout naming the run's folder (the run goes on)."""
        arguments = dict(args or {})
        arguments.update(kwargs)
        if not self.serves("run_status"):
            return self.call(tool, arguments, timeout=timeout, raise_error=raise_error, images_dir=images_dir)
        if "name" not in arguments:
            raise ValueError(f"{tool}: a background run needs its name argument (run_status finds it by tool and name)")
        t0 = time.time()
        r = self.call(tool, dict(arguments, wait_seconds=wait_seconds), timeout=wait_seconds + 120, raise_error=False,
                      images_dir=images_dir)

        def running(x):
            return x.ok and isinstance(x.value, dict) and x.value.get("running") is True
        while running(r) and time.time() - t0 < timeout:
            follow = max(1.0, min(wait_seconds or 50.0, timeout - (time.time() - t0)))
            r = self.call("run_status", {"tool": tool, "name": arguments["name"], "wait_seconds": follow}, timeout=follow + 120,
                          raise_error=False, images_dir=images_dir)
        r.tool = tool
        if running(r):
            v = r.value
            raise CallTimeout(f"{tool}: {arguments['name']} still computing after {timeout:g} s in the background "
                              f"({v.get('folder')}; log {v.get('log_path')}); run_status {{tool, name}} follows it",
                              tool, timeout, v.get("folder"))
        if not r.ok and raise_error:
            raise ToolError.from_result(r)
        return r

    # ---- the campaign record (docs/campaign.md) ------------------------------------------------------------------

    def campaign_start(self, title=None, /, *, brief=None, root=None, resume=None, **kw):
        """opens a campaign (or resumes one by its id): every later call is recorded in its events.jsonl"""
        a = {k: v for k, v in (("title", title), ("brief", brief), ("root", None if root is None else str(root)),
                                ("resume", resume)) if v is not None}
        return self.call("campaign_start", a, **kw)

    def campaign_note(self, text, /, *, numbers=None, decision=None, stage=None, iteration=None, **kw):
        """the agent's own entry: what was found, the numbers it rests on (name: number(...)), the decision taken"""
        a = {"text": text}
        for k, v in (("numbers", numbers), ("decision", decision), ("stage", stage), ("iteration", iteration)):
            if v is not None:
                a[k] = v
        return self.call("campaign_note", a, **kw)

    def campaign_status(self, **kw):
        return self.call("campaign_status", **kw)

    @staticmethod
    def number(value, unit, state, source_tool=None, source_seq=None):
        """one number of a campaign note: its value, unit and state (computed, measured, assumed, target,
        demonstration...), and the recorded call it comes from"""
        n = {"value": value, "unit": unit, "state": state}
        if source_tool:
            n["source_tool"] = source_tool
        if source_seq is not None:
            n["source_seq"] = int(source_seq)
        return n
