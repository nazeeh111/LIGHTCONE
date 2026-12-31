"""Loopback-only lab. Serve a fixed asset set and a typed numerical operation."""

import argparse
import json
import math
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import BoundedSemaphore
from urllib.parse import urlsplit

from .antenna import FREQUENCIES, Board
from .compile import Archive
from .validate import full_check
from .visual import sample_volume

WEB = Path(__file__).with_name("web")
CONTENT = {
    "index.html": "text/html; charset=utf-8",
    "mark.svg": "image/svg+xml",
    "lab.css": "text/css",
    "scene.js": "text/javascript",
    "lab.js": "text/javascript",
    "experiments.js": "text/javascript",
    "experiments-data.js": "text/javascript",
    "data.js": "text/javascript",
    "cooling.js": "text/javascript",
    "bulk.js": "text/javascript",
    "program.js": "text/javascript",
    "spectra.js": "text/javascript",
    "fields.js": "text/javascript",
    "operator.js": "text/javascript",
    "solver.js": "text/javascript",
    "PublicSans.ttf": "font/ttf",
    "PublicSans-OFL.txt": "text/plain",
}


def experiment(store, tiles, ghz):
    if type(ghz) not in (float, int) or not math.isfinite(ghz) or ghz not in FREQUENCIES:
        raise ValueError("unknown observation frequency")
    b = Board()
    if type(tiles) is not list or len(tiles) != 21 or any(type(row) is not str for row in tiles):
        raise ValueError("expected 21 tile rows")
    t = b.parse(tiles)
    band = []
    view = None
    check = None
    for g in FREQUENCIES:
        r = store.response(g, g == ghz)
        if g == ghz:
            check, field = full_check(r, t, b.box, True)
            view = sample_volume(b.box, field)
            band.append(check["measurements"])
            del field
        else:
            m, _, _ = b.solve(r, t)
            band.append(m)
        del r
    return dict(tiles=tiles, ghz=ghz, band=band, field=view, check=check)


def make_server(path, port):
    store = Archive(path)
    lock = BoundedSemaphore(1)

    class Handler(BaseHTTPRequestHandler):
        def reply(self, status, data, mime="application/json"):
            if not isinstance(data, bytes):
                data = json.dumps(data, allow_nan=False, separators=(",", ":")).encode()
            self.send_response(status)
            self.send_header("Content-Type", mime)
            self.send_header("Content-Length", str(len(data)))
            self.send_header("Cache-Control", "no-cache")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header(
                "Content-Security-Policy",
                "default-src 'self'; object-src 'none'; base-uri 'none'; frame-ancestors 'none'; style-src 'self' 'unsafe-inline'",
            )
            self.end_headers()
            self.wfile.write(data)

        def local(self):
            hosts = [f"{host}:{self.server.server_port}" for host in ("127.0.0.1", "localhost")]
            return self.headers.get("Host") in hosts and self.headers.get("Origin") in (
                None,
                "http://" + self.headers.get("Host", ""),
            )

        def do_GET(self):
            if not self.local():
                return self.reply(403, dict(error="local lab only"))
            target = urlsplit(self.path).path
            if target == "/api/health":
                ready = all(
                    (store.folder(g) / "G.npy").is_file()
                    and (store.folder(g) / "manifest.json").is_file()
                    for g in FREQUENCIES
                )
                return self.reply(200, dict(ready=ready))
            key = "index.html" if target == "/" else target[1:]
            if key not in CONTENT:
                return self.reply(404, dict(error="no such lab asset"))
            self.reply(200, (WEB / key).read_bytes(), CONTENT[key])

        def do_POST(self):
            if (
                not self.local()
                or self.path != "/api/solve"
                or self.headers.get_content_type() != "application/json"
            ):
                return self.reply(403, dict(error="expected same-origin JSON"))
            if not lock.acquire(blocking=False):
                return self.reply(409, dict(error="Another experiment is running."))
            try:
                length = int(self.headers.get("Content-Length", "0"))
                if not 0 < length <= 8192:
                    return self.reply(413, dict(error="expected a small board and frequency"))
                doc = json.loads(self.rfile.read(length))
                if type(doc) is not dict or set(doc) != {"tiles", "ghz"}:
                    raise ValueError("expected tiles and ghz")
                return self.reply(200, experiment(store, **doc))
            except (OSError, ArithmeticError, ValueError, TypeError, KeyError) as e:
                if isinstance(e, (BrokenPipeError, ConnectionResetError)):
                    return
                return self.reply(
                    422,
                    dict(
                        error="Compile the full board archive first."
                        if isinstance(e, OSError)
                        else str(e)
                    ),
                )
            finally:
                lock.release()

    return ThreadingHTTPServer(("127.0.0.1", port), Handler)


def serve(archive="work/greens", port=8765):
    with make_server(archive, port) as server:
        print(f"LIGHTCONE at http://127.0.0.1:{server.server_port}/", flush=True)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", default="work/greens")
    p.add_argument("--port", type=int, default=8765)
    args = p.parse_args()
    serve(args.archive, args.port)
