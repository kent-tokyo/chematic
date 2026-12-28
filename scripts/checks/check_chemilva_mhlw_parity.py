#!/usr/bin/env python3
"""Freeze / compare the offline MHLW commands against the original sdsforge.

record: run the original `sdsforge` binary (commit 8c4d441) and store the results.
check:  run `chemilva mhlw ...` and require identical exit code, output and files.

DOCX files are compared by their unzipped entries (the ZIP container bytes
change with the ZIP library). PDF bytes depend on the installed CJK font, so PDF cases run only with --pdf on
the machine that recorded them.

Deliberate differences (PDF layout and text extraction, now harumi; DOCX
tables and breaks, now read) are kept in mhlw-intended.json; `accept` rewrites
it from the given binary, so without --pdf it drops the PDF render entries.

Usage: check_chemilva_mhlw_parity.py record|check|accept <binary> [--pdf]
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import threading
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INPUTS = ROOT / "tests/chemilva/mhlw"
BASELINE = ROOT / "tests/chemilva/mhlw-baseline.json"
INTENDED = BASELINE.with_name("mhlw-intended.json")
QC_SCRIPT = BASELINE.parents[2] / "crates/chemilva-cli/tools/quality_check.py"


def cases(pdf: bool):
    for name in ("ethanol", "mixture", "blocked", "empty", "broken"):
        for flags in ([], ["--json"], ["--strict-mhlw"]):
            yield f"validate {name} {flags}", ["validate", "-i", f"{name}.json", *flags]
    for path in sorted(INPUTS.glob("*.yaml")):
        for flags in ([], ["--strict"]):
            yield f"generate {path.stem} {flags}", ["generate", "-i", path.name, "-o", "{out}", *flags]
    formats = ["html", "docx"] + (["pdf"] if pdf else [])
    for name in ("ethanol", "mixture", "blocked", "empty"):
        for fmt in formats:
            for lang in ("ja", "en", "zh-cn", "zh-tw"):
                yield f"render {name} {fmt} {lang}", [
                    "render", "-i", f"{name}.json", "--to", fmt, "--lang", lang,
                    "-o", "{out}/r." + fmt,
                ]
    yield "detect-lang", ["detect-lang", "-i", "sample.html"]
    yield "extract-text", ["extract-text", "-i", "sample.html"]
    for name in ("sample.html", "sample.docx", "sample.xlsx", "latin.pdf", "japanese.pdf"):
        yield f"extract-text {name}", ["extract-text", "-i", f"docs/{name}"]
    for flags in ([], ["--json"], ["--strict-mhlw"]):
        yield f"validate populated {flags}", ["validate", "-i", "docs/populated.json", *flags]
    for fmt in formats:
        for lang in ("ja", "en", "zh-cn", "zh-tw"):
            yield f"render populated {fmt} {lang}", [
                "render", "-i", "docs/populated.json", "--to", fmt, "--lang", lang,
                "-o", "{out}/r." + fmt,
            ]
    stub = ["--provider", "local", "--base-url", "{stub}", "--model", "stub"]
    for name, extra in (("sample.html", []), ("sample.xlsx", ["--correct", "--country", "jp"])):
        yield f"to-json {name}", [
            "to-json", "-i", f"docs/{name}", "-o", "{out}/r.json", "--lang", "ja", *extra, *stub,
        ]
    for name, extra in (("plain", []), ("jp strict", ["--country", "jp", "--strict-mhlw"])):
        script = str(QC_SCRIPT)
        yield f"eval-corpus {name}", [
            "eval-corpus", "--input-dir", "corpus", "--output-dir", "{out}", "--jobs", "1",
            "--lang", "ja", "--qc-script", script, *extra, *stub,
        ]
    yield "assist", [
        "assist", "--source", "docs/latin.pdf", "--source-kind", "supplier-sds",
        "--section", "4", "--output", "{out}/a.json", *stub,
    ]


class Stub(BaseHTTPRequestHandler):
    """An OpenAI-compatible endpoint with fixed answers."""

    def do_POST(self):
        request = self.rfile.read(int(self.headers["content-length"])).decode()
        if "source_excerpt" in request:
            path = "FirstAidMeasures.ExposureRoute.FirstAidInhalation.FullText"
            answer = json.dumps([
                {"path": path, "proposed_value": "move to fresh air", "source_page": 1,
                 "source_excerpt": "If inhaled: move to fresh air.", "rationale": "r"},
                {"path": path, "proposed_value": "x", "source_page": None,
                 "source_excerpt": "not in the source", "rationale": None},
            ])
        else:
            answer = (INPUTS / "docs/populated.json").read_text(encoding="utf-8")
        body = json.dumps({"choices": [{"message": {"content": answer}}]}).encode()
        self.send_response(200)
        self.send_header("content-type", "application/json")
        self.send_header("content-length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, *args):
        pass


def start_stub() -> str:
    server = ThreadingHTTPServer(("127.0.0.1", 0), Stub)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return f"http://127.0.0.1:{server.server_port}/v1/chat/completions"


def normalized(log: str) -> str:
    # Library log lines (timestamps, dependency internals) are not results.
    lines = re.sub(r"\x1b\[[0-9;]*m", "", log).splitlines(keepends=True)
    return "".join(x for x in lines if not re.match(r"\d{4}-\d\d-\d\dT", x))


def untimed(path: Path) -> bytes:
    """Reports without measured times and without sdsforge's random tie order."""
    text = path.read_text(encoding="utf-8")
    if path.name == "manifest.jsonl":
        text = re.sub(r'"extraction_time_ms":\d+', "", text)
    elif path.name == "causasv_features.csv":
        text = re.sub(r"(?m)^((?:[^,\n]*,){4})\d+,", r"\1,", text)
    elif path.name == "failures_by_rule.csv":
        text = "\n".join(sorted(text.splitlines()))
    elif path.name.endswith("_qc.jsonl"):
        # The script echoes the temporary path of the file it read.
        text = re.sub(r'"file": "[^"]*/generated_json/', '"file": "', text)
    return text.encode()


def digest(path: Path) -> str:
    if path.suffix != ".docx":
        timed = path.name in (
            "manifest.jsonl",
            "causasv_features.csv",
            "failures_by_rule.csv",
        ) or path.name.endswith("_qc.jsonl")
        data = untimed(path) if timed else path.read_bytes()
        return hashlib.sha256(data).hexdigest()
    total = hashlib.sha256()
    with zipfile.ZipFile(path) as archive:
        for name in sorted(archive.namelist()):
            total.update(name.encode() + b"\0" + archive.read(name) + b"\0")
    return total.hexdigest()


def run(binary: str, prefix: list[str], args: list[str], stub: str) -> dict:
    with tempfile.TemporaryDirectory() as out:
        argv = [binary, *prefix, *(a.replace("{out}", out).replace("{stub}", stub) for a in args)]
        env = {k: v for k, v in os.environ.items() if not k.endswith("_API_KEY")}
        # No pdftotext/OCR: the external fallbacks would hide library differences.
        env["PATH"] = "/nonexistent"
        env["NO_PROXY"] = "*"
        if args[0] == "eval-corpus":
            # quality_check.py needs python3, and nothing else.
            tools = Path(out, ".tools")
            tools.mkdir()
            (tools / "python3").symlink_to(sys.executable)
            env["PATH"] = str(tools)
            env["PYTHONHASHSEED"] = "0"
        done = subprocess.run(argv, cwd=INPUTS, env=env, capture_output=True, text=True)
        files = {
            str(p.relative_to(out)): digest(p)
            for p in sorted(Path(out).rglob("*"))
            if p.is_file() and ".tools" not in p.parts
        }
        if args[0] == "eval-corpus":
            # Only the reports are compared: progress output replaced the progress bar.
            return {"exit": done.returncode, "files": files}
        return {
            "exit": done.returncode,
            "stdout": done.stdout.replace(out, "<OUT>"),
            "stderr": normalized(done.stderr.replace(out, "<OUT>")),
            "files": files,
        }


def main() -> int:
    mode, binary = sys.argv[1], str(Path(sys.argv[2]).resolve())
    pdf = "--pdf" in sys.argv[3:]
    if mode == "record":
        stub = start_stub()
        results = {name: run(binary, [], args, stub) for name, args in cases(pdf)}
        BASELINE.write_text(json.dumps(results, ensure_ascii=False, indent=1, sort_keys=True) + "\n")
        print(f"recorded {len(results)} cases")
        return 0
    expected = json.loads(BASELINE.read_text())
    intended = json.loads(INTENDED.read_text()) if INTENDED.exists() else {}
    if mode != "accept":
        expected.update(intended)
    selected = list(cases(pdf))
    stub = start_stub()
    bad = []
    accepted = {}
    for name, args in selected:
        actual = run(binary, ["mhlw"], args, stub)
        if actual != expected[name]:
            bad.append(name)
            accepted[name] = actual
            diff = [k for k in actual if actual[k] != expected[name][k]]
            print(f"MISMATCH {name}: {diff}")
    if mode == "accept":
        # Deliberate differences from sdsforge: keep its results, record ours beside them.
        INTENDED.write_text(json.dumps(accepted, ensure_ascii=False, indent=1, sort_keys=True) + "\n")
        print(f"accepted {len(accepted)} intended differences")
        return 0
    print(f"{len(selected) - len(bad)}/{len(selected)} cases match")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
