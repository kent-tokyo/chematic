#!/usr/bin/env python3
"""Run the published @kent-tokyo/chematic npm package in the Safari application.

Downloads the package tarball from the npm registry, checks its integrity
against the registry metadata, serves it from 127.0.0.1 under a restrictive
CSP, opens the page in Safari (`open -a Safari`, macOS), and collects the
results that the page posts back. The same checks
(`published_wasm_checks.mjs`) run in Node on the same package files as the
reference; every computed value must match exactly, since all chemistry runs
inside WebAssembly. Usage:

    python3 scripts/diagnostics/safari_published_wasm.py --version 1.3.4 \
        --output /tmp/safari-published-wasm.json

Pass --no-open to print the URL instead of launching Safari (for example to
open it on another device on the same network with --host 0.0.0.0).
"""
import argparse
import base64
import hashlib
import http.server
import io
import json
import platform
import ssl
import subprocess
import sys
import tarfile
import threading
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
CHECKS = HERE / "published_wasm_checks.mjs"
CSP = (
    "default-src 'self'; script-src 'self' 'wasm-unsafe-eval'; connect-src 'self'; "
    "style-src 'unsafe-inline'; img-src 'none'; object-src 'none'; base-uri 'none'"
)
PAGE = """<!doctype html><meta charset=utf-8><meta name=viewport content="width=device-width">
<title>chematic published WASM check</title><pre id=log>running...</pre>
<script type=module src=/page.js></script>"""
PAGE_JS = """
import init, * as w from '/pkg/chematic_wasm.js';
import { runChecks } from '/checks.mjs';
const log = document.getElementById('log');
let body;
try {
  const t0 = performance.now();
  await init('/pkg/chematic_wasm_bg.wasm');
  const t1 = performance.now();
  const results = await runChecks(w);
  const t2 = performance.now();
  body = { ok: true, userAgent: navigator.userAgent, init_ms: t1 - t0, checks_ms: t2 - t1, results };
} catch (error) {
  body = { ok: false, userAgent: navigator.userAgent, error: String(error), stack: String(error && error.stack) };
}
log.textContent = JSON.stringify(body, null, 1);
await fetch('/result', { method: 'POST', body: JSON.stringify(body) });
log.textContent = 'done\\n' + log.textContent;
"""
NODE_REF = """
import { readFile } from 'node:fs/promises';
const [dir, checks] = process.argv.slice(2);
const w = await import(dir + '/chematic_wasm.js');
await w.default({ module_or_path: await readFile(new URL(dir + '/chematic_wasm_bg.wasm')) });
const { runChecks } = await import(checks);
console.log(JSON.stringify(await runChecks(w)));
"""


def tls_context():
    # python.org builds on macOS ship without a CA bundle; fall back to the
    # system bundle rather than disabling verification.
    context = ssl.create_default_context()
    if not context.cert_store_stats()["x509_ca"] and Path("/etc/ssl/cert.pem").exists():
        context.load_verify_locations("/etc/ssl/cert.pem")
    return context


def fetch_package(version, workdir):
    context = tls_context()
    meta_url = f"https://registry.npmjs.org/@kent-tokyo/chematic/{version}"
    with urllib.request.urlopen(meta_url, timeout=60, context=context) as response:
        meta = json.load(response)
    tarball = meta["dist"]["tarball"]
    integrity = meta["dist"]["integrity"]
    with urllib.request.urlopen(tarball, timeout=300, context=context) as response:
        data = response.read()
    algorithm, expected = integrity.split("-", 1)
    actual = base64.b64encode(hashlib.new(algorithm, data).digest()).decode()
    if actual != expected:
        sys.exit(f"integrity mismatch for {tarball}")
    files = {}
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        for member in archive.getmembers():
            if member.isfile() and member.name.startswith("package/"):
                files[member.name[len("package/"):]] = archive.extractfile(member).read()
    pkg = workdir / "package"
    pkg.mkdir(parents=True, exist_ok=True)
    for name, content in files.items():
        if "/" not in name:
            (pkg / name).write_bytes(content)
    return pkg, {
        "tarball": tarball,
        "integrity": integrity,
        "wasm_sha256": hashlib.sha256(files["chematic_wasm_bg.wasm"]).hexdigest(),
        "js_sha256": hashlib.sha256(files["chematic_wasm.js"]).hexdigest(),
    }


def node_reference(pkg):
    script = pkg.parent / "node_ref.mjs"
    script.write_text(NODE_REF, encoding="utf-8")
    done = subprocess.run(
        ["node", str(script), pkg.as_uri(), CHECKS.as_uri()],
        capture_output=True, text=True, check=True,
    )
    version = subprocess.run(["node", "--version"], capture_output=True, text=True).stdout.strip()
    return json.loads(done.stdout), version


def serve(pkg, host, port, open_safari, timeout):
    routes = {
        "/": ("text/html; charset=utf-8", PAGE.encode()),
        "/page.js": ("text/javascript; charset=utf-8", PAGE_JS.encode()),
        "/checks.mjs": ("text/javascript; charset=utf-8", CHECKS.read_bytes()),
        "/pkg/chematic_wasm.js": ("text/javascript; charset=utf-8", (pkg / "chematic_wasm.js").read_bytes()),
        "/pkg/chematic_wasm_bg.wasm": ("application/wasm", (pkg / "chematic_wasm_bg.wasm").read_bytes()),
    }
    received = {}

    class Handler(http.server.BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def do_GET(self):
            content_type, body = routes.get(self.path, ("text/plain", b"not found"))
            self.send_response(200 if self.path in routes else 404)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Security-Policy", CSP)
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def do_POST(self):
            length = int(self.headers.get("Content-Length", "0"))
            if self.path == "/result" and length <= 1 << 20:
                received["body"] = json.loads(self.rfile.read(length))
            self.send_response(204)
            self.end_headers()

    server = http.server.ThreadingHTTPServer((host, port), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    url = f"http://{'127.0.0.1' if host == '127.0.0.1' else platform.node()}:{server.server_address[1]}/"
    if open_safari:
        subprocess.run(["open", "-a", "Safari", url], check=True)
    else:
        print(f"open {url}", flush=True)
    deadline = time.time() + timeout
    while "body" not in received and time.time() < deadline:
        time.sleep(0.2)
    server.shutdown()
    if "body" not in received:
        sys.exit("no result received from the browser")
    return received["body"]


def safari_version():
    try:
        return subprocess.run(
            ["defaults", "read", "/Applications/Safari.app/Contents/Info", "CFBundleShortVersionString"],
            capture_output=True, text=True, check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--version", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--workdir", default="/tmp/chematic-safari-wasm")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=0)
    parser.add_argument("--no-open", action="store_true")
    parser.add_argument("--timeout", type=float, default=300)
    args = parser.parse_args()
    pkg, package = fetch_package(args.version, Path(args.workdir))
    reference, node = node_reference(pkg)
    browser = serve(pkg, args.host, args.port, not args.no_open, args.timeout)
    mismatches = sorted(
        key for key in set(reference) | set(browser.get("results", {}))
        if reference.get(key) != browser.get("results", {}).get(key)
    )
    record = {
        "package": f"@kent-tokyo/chematic@{args.version}",
        **package,
        "host": platform.platform(),
        "safari_version": safari_version() if not args.no_open else None,
        "node_version": node,
        "browser": browser,
        "node_reference": reference,
        "mismatched_checks": mismatches,
        "pass": bool(browser.get("ok")) and not mismatches,
    }
    Path(args.output).write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({"pass": record["pass"], "mismatched_checks": mismatches,
                      "userAgent": browser.get("userAgent")}))


if __name__ == "__main__":
    main()
