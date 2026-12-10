"""Sessions: the raw JSON-RPC conversation with openphysics-mcp, over stdio or over the local HTTP adapter.

StdioSession is the client that tools/mcptest.py wrote with the standard library to test the server from the outside
(moved here on 2026-11-07, docs/python.md, behaviour unchanged): it starts the server, writes one JSON message per line
and reads one per line, and its request() returns the JSON-RPC answer exactly as it came, errors included. tools/mcptest.py
keeps it under the name Client for its importers. The typed layer for scripts is openphysicsai.client.Client.

HttpSession speaks the same conversation to tools/mcp_http.py (Streamable HTTP, JSON answers, a session id).
"""
import json
import os
import select
import subprocess
import sys
import threading
import time
from collections import deque

# The limit on each response (changed 2026-10-08 with the owner's leave, GOALS.md G16): `timeout` seconds while the
# machine has a core to spare. When it is oversubscribed, its 1-minute load average above its core count, the same work
# takes that much longer, so the limit stretches by the load over the cores, at most BUSY_MAX times, and the client says
# so on stderr. A hung or runaway server still fails; on an idle machine nothing changes.
BUSY_MAX = 10.0

PROTOCOL = "2025-11-25"


def busy_factor():
    """the 1-minute load average over the cores, between 1 and BUSY_MAX"""
    try:
        return min(BUSY_MAX, max(1.0, os.getloadavg()[0] / (os.cpu_count() or 1)))
    except (OSError, AttributeError):
        return 1.0


class StdioSession:
    """openphysics-mcp (or any MCP server) over stdio, one JSON-RPC message per line.

    command: the whole command line (a list). stderr: subprocess.PIPE (the default, read by close()), a file object,
    subprocess.DEVNULL, or "tail" to keep only the last 64 KiB in a thread (so a long session never blocks on a full
    pipe; stderr_tail() reads it). record_lines: keep every line received in all_lines (mcptest checks them; a long
    session should not)."""

    busy = staticmethod(busy_factor)   # how much slower than an idle machine a response may come (a test replaces it)
    label = "openphysicsai"            # the name on the busy-machine message
    client_name, client_version = "openphysicsai", "1"   # clientInfo of initialize (the engine records it with a job)
    record_lines = True
    _tail = None
    _drainer = None

    def __init__(self, command, env=None, stderr=subprocess.PIPE, cwd=None, record_lines=True):
        self._tail = None
        if stderr == "tail":
            self._tail = deque(maxlen=64)
            stderr = subprocess.PIPE
        self.proc = subprocess.Popen([str(a) for a in command], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                     stderr=stderr, env=env, cwd=cwd)
        if self._tail is not None:
            self._drainer = threading.Thread(target=self._drain, daemon=True)
            self._drainer.start()
        self.next_id = 1
        self.buf = b""
        self.all_lines = []
        self.record_lines = record_lines

    def _drain(self):
        """keeps the last lines of standard error (at most 64 KiB) so that a crash can say what the server said"""
        for chunk in iter(lambda: self.proc.stderr.readline(1024), b""):
            self._tail.append(chunk)

    def stderr_tail(self):
        """the end of the server's standard error, when it is kept ("tail"), else an empty string"""
        if self._tail is None:
            return ""
        return b"".join(list(self._tail)).decode(errors="replace")

    def send_raw(self, data: bytes):
        self.proc.stdin.write(data)
        self.proc.stdin.flush()

    def send(self, obj):
        self.send_raw(json.dumps(obj, separators=(",", ":")).encode() + b"\n")

    def recv(self, timeout=20.0):
        start, factor = time.time(), 1.0
        fd = self.proc.stdout.fileno()
        while b"\n" not in self.buf:
            left = start + timeout * factor - time.time()
            if left <= 0:
                busy = self.busy()
                if busy > factor:   # oversubscribed: the same work takes longer, so wait that much longer
                    factor = busy
                    continue
                raise TimeoutError(f"no response from openphysics-mcp after {time.time() - start:.1f} s (limit {timeout:g} s"
                                   + (f", stretched {factor:.2f} times for a busy machine" if factor > 1 else "") + ")")
            r, _, _ = select.select([fd], [], [], left)
            if not r:
                continue
            chunk = os.read(fd, 1 << 20)
            if not chunk:
                raise EOFError("openphysics-mcp closed stdout")
            self.buf += chunk
        if factor > 1:
            print(f"{self.label}: a response took {time.time() - start:.1f} s against the {timeout:g} s limit, accepted because the "
                  f"machine was busy (the limit stretched {factor:.2f} times, its load average over its cores)", file=sys.stderr, flush=True)
        line, self.buf = self.buf.split(b"\n", 1)
        if self.record_lines:
            self.all_lines.append(line)
        return json.loads(line)

    def request(self, method, params=None, timeout=None):
        """sends one request and returns the next message, which must be its answer. timeout: the limit on it; left
        out, recv's own default (20 s, or what a subclass's recv sets: several importers make theirs patient so)"""
        rid = self.next_id
        self.next_id += 1
        msg = {"jsonrpc": "2.0", "id": rid, "method": method}
        if params is not None:
            msg["params"] = params
        self.send(msg)
        resp = self.recv() if timeout is None else self.recv(timeout)
        assert resp.get("id") == rid, f"response id {resp.get('id')} != {rid}: {resp}"
        return resp

    def notify(self, method, params=None):
        msg = {"jsonrpc": "2.0", "method": method}
        if params is not None:
            msg["params"] = params
        self.send(msg)

    def initialize(self, version=PROTOCOL, client_name=None, client_version=None):
        r = self.request("initialize", {"protocolVersion": version, "capabilities": {},
                                        "clientInfo": {"name": client_name or self.client_name,
                                                       "version": client_version or self.client_version}})
        self.notify("notifications/initialized")
        return r

    def call(self, name, args=None):
        params = {"name": name}
        if args is not None:
            params["arguments"] = args
        return self.request("tools/call", params)

    def close(self, timeout=10):
        try:
            self.proc.stdin.close()
        except BrokenPipeError:
            pass
        try:
            code = self.proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            self.proc.kill()
            code = None
        if self._tail is not None:
            if self._drainer is not None:
                self._drainer.join(timeout=2)
            err = self.stderr_tail()
        elif self.proc.stderr is not None:
            err = self.proc.stderr.read().decode(errors="replace")
        else:
            err = ""
        return code, err


class HttpSession:
    """the same conversation with tools/mcp_http.py: one POST per message to URL (http://127.0.0.1:PORT/mcp), the
    session id from the initialize answer's Mcp-Session-Id header, DELETE at close. The adapter answers JSON, not an SSE
    stream; a notification is answered 202 with no body."""

    def __init__(self, url):
        from urllib.parse import urlsplit
        u = urlsplit(url)
        if u.scheme != "http" or not u.hostname:
            raise ValueError(f"an http:// URL of the local adapter is expected, not {url!r}")
        self.host, self.port, self.path = u.hostname, u.port or 80, u.path or "/mcp"
        self.sid, self.version = None, None
        self.next_id = 1
        self.proc = None
        self._pending = deque()

    def _post(self, msg, timeout, method="POST"):
        import http.client
        headers = {"Content-Type": "application/json", "Accept": "application/json, text/event-stream"}
        if self.sid:
            headers["Mcp-Session-Id"] = self.sid
            headers["MCP-Protocol-Version"] = self.version or PROTOCOL
        conn = http.client.HTTPConnection(self.host, self.port, timeout=timeout)
        try:
            conn.request(method, self.path, body=None if msg is None else json.dumps(msg, separators=(",", ":")), headers=headers)
            res = conn.getresponse()
            data = res.read()
            return res.status, dict(res.getheaders()), data
        except OSError as e:
            if isinstance(e, TimeoutError) or "timed out" in str(e):
                raise TimeoutError(f"no response from the HTTP adapter after {timeout:g} s") from e
            raise EOFError(f"the HTTP adapter at {self.host}:{self.port} is not answering: {e}") from e
        finally:
            conn.close()

    def send(self, obj):
        status, headers, data = self._post(obj, 60)
        if data:
            self._pending.append(json.loads(data))

    def recv(self, timeout=20.0):
        if not self._pending:
            raise TimeoutError("nothing was sent that awaits an answer")
        return self._pending.popleft()

    def request(self, method, params=None, timeout=20.0):
        rid = self.next_id
        self.next_id += 1
        msg = {"jsonrpc": "2.0", "id": rid, "method": method}
        if params is not None:
            msg["params"] = params
        status, headers, data = self._post(msg, timeout)
        if method == "initialize" and status == 200:
            self.sid = headers.get("Mcp-Session-Id") or headers.get("mcp-session-id")
        if not data:
            raise EOFError(f"the HTTP adapter answered {status} with no body to {method}")
        try:
            return json.loads(data)
        except ValueError:
            raise EOFError(f"the HTTP adapter answered {status}: {data[:300]!r}")

    def notify(self, method, params=None):
        msg = {"jsonrpc": "2.0", "method": method}
        if params is not None:
            msg["params"] = params
        self._post(msg, 30)

    def initialize(self, version=PROTOCOL, client_name="openphysicsai", client_version="1"):
        r = self.request("initialize", {"protocolVersion": version, "capabilities": {},
                                        "clientInfo": {"name": client_name, "version": client_version}})
        self.version = (r.get("result") or {}).get("protocolVersion", version)
        self.notify("notifications/initialized")
        return r

    def close(self, timeout=10):
        if self.sid:
            try:
                self._post(None, timeout, method="DELETE")
            except (EOFError, TimeoutError):
                pass
        return 0, ""
