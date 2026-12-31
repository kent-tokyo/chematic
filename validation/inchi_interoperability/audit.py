"""Cross-check direct output against the pinned upstream SQLite snapshots."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import sqlite3
from urllib.request import urlopen

from run import DATA, URL

DIGEST = {
    "inchi": "86b2395ee241a1aa45c06eb566784f5c5874636b8ada384e6e72e4fd39c1c86d",
    "mcule": "bef1d8909c18f050082512b10f5117c9519ef8ba5f044d9ce3ef22e38d41a4e7",
}


def audit(folder, name, rows):
    path = folder / (name + ".sdf.regression_reference.sqlite")
    if not path.exists():
        with urlopen(URL + path.name, timeout=90) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != DIGEST[name]:
            raise ValueError(f"checksum failed: {path}")
        path.write_bytes(data)
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST[name]:
        raise ValueError(f"checksum failed: {path}")
    db = sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
    try:
        refs = {i: json.loads(v) for i, v in db.execute("SELECT molfile_id, result FROM results")}
    finally:
        db.close()
    if len(rows) != len(refs) or set(refs) != {r["id"] for r in rows}:
        raise ValueError(f"ID coverage mismatch: {name}")
    counts = Counter()
    for row in rows:
        ref = refs[row["id"]]
        prefix = ref["inchi"].split("/")[0]
        if prefix != "InChI=1S":
            counts["excluded " + prefix] += 1
        elif row["reference"] == [ref["inchi"], ref["key"]]:
            counts["match"] += 1
        else:
            counts["difference"] += 1
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data"))
    parser.add_argument("--out", type=Path, default=Path("out"))
    args = parser.parse_args()
    with (args.out / "results.jsonl").open(encoding="utf8") as f:
        results = list(map(json.loads, f))
    summary = {n: audit(args.data, n, [r for r in results if r["dataset"] == n]) for n in DATA}
    print(json.dumps(summary, indent=2))
    if any(s["difference"] for s in summary.values()):
        raise SystemExit(1)
