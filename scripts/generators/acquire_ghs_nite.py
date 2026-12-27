#!/usr/bin/env python3
"""Explicitly acquire NITE GHS public source files for a local offline catalog.

No compound names/structures are sent. --download is required. Downloads use
verified TLS, bounded size/time, one-second spacing, and never overwrite an
existing archive directory. Use the companion importer after reviewing terms.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.generators.import_ghs_nite import PAGE, WORKBOOK
from scripts.generators.regulatory_source_common import cas_values


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--download", action="store_true", required=True)
    p.add_argument("--output", type=Path, required=True, help="new archive directory")
    p.add_argument("--record-id", action="append", default=[], help="explicit m-nite-... classification ID from the source workbook")
    a = p.parse_args()
    ids = list(dict.fromkeys(a.record_id))
    if len(ids) > 64:
        p.error("at most 64 explicit source pages per acquisition; use local bulk data for large screens")
    for record in ids:
        if not re.fullmatch(r"m-nite-(?:[1-9][0-9]{1,6}-[0-9]{2}-[0-9]|nocas-[0-9]+)", record):
            p.error("invalid NITE classification ID")
        if not record.startswith("m-nite-nocas-"):
            cas_values(record.removeprefix("m-nite-"))
    a.output.mkdir(parents=True, exist_ok=False)
    manifest = {"source_terms": PAGE, "retrieved_at": datetime.now(timezone.utc).isoformat(), "files": []}
    requests = [("ghs-nite-all.xlsx", WORKBOOK, 64 * 1024 * 1024)] + [
        (record + ".html", f"https://www.chem-info.nite.go.jp/chem/ghs/{record}.html", 2 * 1024 * 1024)
        for record in ids
    ]
    try:
        for i, (name, url, maximum) in enumerate(requests):
            if i:
                time.sleep(1)
            target = a.output / name
            subprocess.run(["curl", "--fail", "--silent", "--show-error", "--location",
                            "--proto", "=https", "--proto-redir", "=https", "--max-redirs", "3",
                            "--max-time", "60", "--max-filesize", str(maximum), url, "--output", str(target)], check=True)
            manifest["files"].append(dict(file=name, url=url, bytes=target.stat().st_size,
                                           sha256=hashlib.sha256(target.read_bytes()).hexdigest()))
            print(name)
    finally:
        (a.output / "acquisition.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
