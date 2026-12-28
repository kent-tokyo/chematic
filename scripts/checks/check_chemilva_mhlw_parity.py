#!/usr/bin/env python3
"""Freeze / compare the offline MHLW commands against the original sdsforge.

record: run the original `sdsforge` binary (commit 8c4d441) and store the results.
check:  run `chemilva mhlw ...` and require identical exit code, output and files.

DOCX files are compared by their unzipped entries (the ZIP container bytes
change with the ZIP library). PDF bytes depend on the installed CJK font, so PDF cases run only with --pdf on
the machine that recorded them.

Usage: check_chemilva_mhlw_parity.py record|check <binary> [--pdf]
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INPUTS = ROOT / "tests/chemilva/mhlw"
BASELINE = ROOT / "tests/chemilva/mhlw-baseline.json"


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


def digest(path: Path) -> str:
    if path.suffix != ".docx":
        return hashlib.sha256(path.read_bytes()).hexdigest()
    total = hashlib.sha256()
    with zipfile.ZipFile(path) as archive:
        for name in sorted(archive.namelist()):
            total.update(name.encode() + b"\0" + archive.read(name) + b"\0")
    return total.hexdigest()


def run(binary: str, prefix: list[str], args: list[str]) -> dict:
    with tempfile.TemporaryDirectory() as out:
        argv = [binary, *prefix, *(a.replace("{out}", out) for a in args)]
        env = {k: v for k, v in os.environ.items() if not k.endswith("_API_KEY")}
        done = subprocess.run(argv, cwd=INPUTS, env=env, capture_output=True, text=True)
        files = {
            str(p.relative_to(out)): digest(p)
            for p in sorted(Path(out).rglob("*"))
            if p.is_file()
        }
        return {
            "exit": done.returncode,
            "stdout": done.stdout.replace(out, "<OUT>"),
            "stderr": done.stderr.replace(out, "<OUT>"),
            "files": files,
        }


def main() -> int:
    mode, binary = sys.argv[1], str(Path(sys.argv[2]).resolve())
    pdf = "--pdf" in sys.argv[3:]
    if mode == "record":
        results = {name: run(binary, [], args) for name, args in cases(pdf)}
        BASELINE.write_text(json.dumps(results, ensure_ascii=False, indent=1, sort_keys=True) + "\n")
        print(f"recorded {len(results)} cases")
        return 0
    expected = json.loads(BASELINE.read_text())
    selected = list(cases(pdf))
    bad = []
    for name, args in selected:
        actual = run(binary, ["mhlw"], args)
        if actual != expected[name]:
            bad.append(name)
            diff = [k for k in actual if actual[k] != expected[name][k]]
            print(f"MISMATCH {name}: {diff}")
    print(f"{len(selected) - len(bad)}/{len(selected)} cases match")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
