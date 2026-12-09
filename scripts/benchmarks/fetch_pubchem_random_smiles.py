#!/usr/bin/env python3
"""Fetch SMILES for a seeded random sample of PubChem CIDs (PUG REST).

Draws ``--draw`` distinct CIDs uniformly from ``1..--max-cid`` with
``random.Random(--seed)``, asks PubChem for their SMILES in batches, and
writes ``SMILES<TAB>CID`` lines in draw order for the CIDs PubChem returns.
Deposited records that were removed simply do not come back.
"""

from __future__ import annotations

import argparse
import csv
import io
import random
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/property/SMILES/CSV"


def fetch(cids: list[int]) -> dict[int, str]:
    data = urllib.parse.urlencode({"cid": ",".join(map(str, cids))}).encode()
    for attempt in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(URL, data=data), timeout=120) as r:
                text = r.read().decode()
            break
        except Exception as e:  # noqa: BLE001 - retried, then raised
            if attempt == 4:
                raise
            print(f"retry {attempt + 1}: {e}", file=sys.stderr)
            time.sleep(5 * (attempt + 1))
    rows = csv.DictReader(io.StringIO(text))
    return {int(row["CID"]): row["SMILES"] for row in rows if row.get("SMILES")}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--draw", type=int, required=True)
    ap.add_argument("--max-cid", type=int, required=True)
    ap.add_argument("--batch", type=int, default=200)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    cids = random.Random(args.seed).sample(range(1, args.max_cid + 1), args.draw)
    out = []
    for k in range(0, len(cids), args.batch):
        chunk = cids[k : k + args.batch]
        got = fetch(chunk)
        out.extend(f"{got[c]}\t{c}" for c in chunk if c in got)
        time.sleep(0.3)
    args.output.write_text("\n".join(out) + "\n")
    print(f"{len(out)} of {len(cids)} CIDs returned SMILES", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
