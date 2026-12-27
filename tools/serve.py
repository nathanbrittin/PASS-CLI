"""Serve web/ on this computer: python tools/serve.py [port]

Unlike `python -m http.server`, it forbids caching. Browsers otherwise keep old
worker scripts even after a forced reload, and mix them with the new page.
"""

import sys
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path


class Handler(SimpleHTTPRequestHandler):
    def end_headers(self):
        self.send_header("Cache-Control", "no-store")
        super().end_headers()


if __name__ == "__main__":
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8080
    web = Path(__file__).resolve().parent.parent / "web"
    print(f"http://localhost:{port}", flush=True)
    ThreadingHTTPServer(("127.0.0.1", port), partial(Handler, directory=web)).serve_forever()
