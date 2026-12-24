#!/usr/bin/env python3
"""Compare `predict_h1_splitting` with reported 1H multiplicities.

Needs pyarrow and NMRexp_10to24_1_1004.parquet (CC BY 4.0,
https://zenodo.org/records/17296666), which is not committed:

    cargo build --release -p chematic-chem --example h1_splitting_dump
    python3 scripts/validation/check_h1_splitting.py NMREXP.parquet OUTPUT.json

NMRexp does not say which atom gives which signal. A molecule is compared only
when the signals, sorted by shift, have the same hydrogen counts on both sides
and every shift pair is within 0.6 ppm. Molecules with F, P or deuterium are
skipped, because their couplings are outside the rules.
"""

from __future__ import annotations

import argparse
import ast
import collections
import hashlib
import json
import random
import re
import subprocess
from pathlib import Path

import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[2]
DUMPER = ROOT / "target/release/examples/h1_splitting_dump"
NAMES = {
    "p": "quint",
    "quin": "quint",
    "quintet": "quint",
    "pent": "quint",
    "h": "sext",
    "hex": "sext",
    "sex": "sext",
    "hept": "sept",
    "sep": "sept",
}
CANDIDATES = 150_000
MOLECULES = 20_000
SEED = 2464


def candidates(path: Path) -> list[tuple[str, str]]:
    table = pq.ParquetFile(path)
    rng = random.Random(SEED)
    groups = list(range(table.num_row_groups))
    rng.shuffle(groups)
    rows: list[tuple[str, str]] = []
    seen: set[str] = set()
    for group in groups:
        records = table.read_row_group(
            group, columns=["SMILES", "NMR_type", "NMR_processed"]
        ).to_pylist()
        rng.shuffle(records)
        for record in records:
            smiles = record["SMILES"]
            if record["NMR_type"] != "1H NMR" or not smiles or smiles in seen:
                continue
            if "." in smiles or re.search(r"F|P|\[2H\]", smiles):
                continue
            seen.add(smiles)
            rows.append((smiles, record["NMR_processed"]))
        if len(rows) >= CANDIDATES:
            break
    rng.shuffle(rows)
    return rows[:CANDIDATES]


def reported(text: str) -> list[tuple[float, int, str]] | None:
    """`(shift, hydrogens, multiplicity)` sorted by shift."""
    try:
        peaks = [
            (
                (float(peak[3]) + float(peak[4])) / 2,
                int(str(peak[2]).rstrip("H")),
                str(peak[0]).strip().lower(),
            )
            for peak in ast.literal_eval(text)
        ]
    except (ValueError, SyntaxError, TypeError, IndexError):
        return None
    return sorted(peaks)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("nmrexp", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    rows = candidates(args.nmrexp)
    predicted = subprocess.run(
        [str(DUMPER)],
        input="".join(smiles + "\n" for smiles, _ in rows),
        capture_output=True,
        text=True,
        check=True,
    ).stdout.split("\n")

    molecules = 0
    signals: collections.Counter[str] = collections.Counter()
    right: collections.Counter[str] = collections.Counter()
    wrong: collections.Counter[tuple[str, str]] = collections.Counter()
    for (_, text), line in zip(rows, predicted):
        measured = reported(text) if line else None
        if measured is None:
            continue
        estimate = sorted(
            (float(shift), int(count), pattern)
            for shift, count, pattern, _ in (s.split(":") for s in line.split(";"))
        )
        if [p[1] for p in measured] != [p[1] for p in estimate] or any(
            abs(a[0] - b[0]) > 0.6 for a, b in zip(measured, estimate)
        ):
            continue
        molecules += 1
        for (_, _, seen), (_, _, pattern) in zip(measured, estimate):
            signals["all"] += 1
            if pattern == "m":
                signals["predicted_m"] += 1
                continue
            seen = seen.replace("br ", "").replace("br", "").strip(" .")
            seen = NAMES.get(seen, seen)
            if seen == "m":
                signals["reported_m"] += 1
                continue
            signals["compared"] += 1
            if seen == pattern:
                right[pattern] += 1
            else:
                wrong[(pattern, seen)] += 1
        if molecules >= MOLECULES:
            break

    totals: collections.Counter[str] = collections.Counter(right)
    for (pattern, _), count in wrong.items():
        totals[pattern] += count
    record = {
        "data_sha256": hashlib.sha256(args.nmrexp.read_bytes()).hexdigest(),
        "seed": SEED,
        "molecules": molecules,
        "signals": dict(signals),
        "agreement": round(sum(right.values()) / signals["compared"], 4),
        "by_pattern": {
            pattern: {"signals": count, "agreement": round(right[pattern] / count, 4)}
            for pattern, count in totals.most_common()
        },
        "most_common_disagreements": [
            {"predicted": p, "reported": r, "signals": n}
            for (p, r), n in wrong.most_common(15)
        ],
    }
    args.output.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record["signals"]), record["molecules"], record["agreement"])


if __name__ == "__main__":
    main()
