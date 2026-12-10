#!/usr/bin/env python3
"""site_serve.py - serve the built website (build/site/) on this machine the way Cloudflare Pages serves it.

    python3 tools/site_serve.py [--dir build/site] [--port 0]

Two things the local router's plain file server does not do, and the films need: it answers a byte-range request with
206 Partial Content, as site/_worker.js does in production (without it Safari plays no film and Chrome cannot jump
inside one, so the reel's scene buttons fall back to its start), and it sends the headers site/_headers sets for every
path (the security policy among them), so a page that breaks the policy breaks here first. It listens on 127.0.0.1
only, on the port given or a free one, prints the address, and is meant to be put behind the router:

    python3 ~/.localhost-router/register.py add NAME --proxy 127.0.0.1:PORT

Python 3.9 or later, no dependencies.
"""
from __future__ import annotations

import argparse
import http.server
import mimetypes
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
mimetypes.add_type("video/mp4", ".mp4")
mimetypes.add_type("application/wasm", ".wasm")
mimetypes.add_type("text/javascript", ".js")
mimetypes.add_type("image/svg+xml", ".svg")


def global_headers(site: Path) -> list[tuple[str, str]]:
    """The headers _headers gives every path (its "/*" block)."""
    out, inside = [], False
    path = site / "_headers"
    if not path.is_file():
        return out
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        if not line.startswith((" ", "\t")):
            inside = line.strip() == "/*"
        elif inside and ":" in line:
            name, value = line.strip().split(":", 1)
            out.append((name.strip(), value.strip()))
    return out


class Handler(http.server.SimpleHTTPRequestHandler):
    extra: list[tuple[str, str]] = []

    def end_headers(self):
        for name, value in self.extra:
            self.send_header(name, value)
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Cache-Control", "no-store")
        super().end_headers()

    def send_head(self):
        path = self.translate_path(self.path)
        rng = self.headers.get("Range")
        if not rng or os.path.isdir(path) or not os.path.isfile(path):
            return super().send_head()
        size = os.path.getsize(path)
        m = re.fullmatch(r"bytes=(\d*)-(\d*)", rng.strip())
        start = end = -1
        if m and m.group(1):
            start = int(m.group(1))
            end = size - 1 if not m.group(2) else min(int(m.group(2)), size - 1)
        elif m and m.group(2):  # the last N bytes
            start, end = max(0, size - int(m.group(2))), size - 1
        if start < 0 or start >= size or end < start:
            self.send_response(416)
            self.send_header("Content-Range", f"bytes */{size}")
            self.end_headers()
            return None
        f = open(path, "rb")
        f.seek(start)
        self.send_response(206)
        self.send_header("Content-Type", self.guess_type(path))
        self.send_header("Content-Range", f"bytes {start}-{end}/{size}")
        self.send_header("Content-Length", str(end - start + 1))
        self.end_headers()
        self._left = end - start + 1
        return f

    def copyfile(self, source, outputfile):
        left = getattr(self, "_left", None)
        if left is None:
            return super().copyfile(source, outputfile)
        while left > 0:
            block = source.read(min(1 << 16, left))
            if not block:
                break
            outputfile.write(block)
            left -= len(block)
        self._left = None

    def log_message(self, fmt, *args):
        pass


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dir", default=str(ROOT / "build" / "site"))
    ap.add_argument("--port", type=int, default=0)
    args = ap.parse_args()
    site = Path(args.dir).resolve()
    if not (site / "index.html").is_file():
        print(f"site_serve: {site} has no index.html; run python3 tools/site_build.py first")
        return 1
    Handler.extra = global_headers(site)
    server = http.server.ThreadingHTTPServer(("127.0.0.1", args.port),
                                             lambda *a, **k: Handler(*a, directory=str(site), **k))
    print(f"site_serve: {site} at http://127.0.0.1:{server.server_address[1]}/ with byte ranges and {len(Handler.extra)} "
          f"headers from _headers", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
