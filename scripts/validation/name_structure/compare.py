#!/usr/bin/env python3
"""Compare chematic with OPSIN on English name -> structure.

The protocol and the pass criteria are fixed in
validation/name-to-structure-prereg-2026-12-25.md.

    compare.py sample-pubchem SHARD.parquet OUT_DIR [--seed N] [--molecules N]
    compare.py sample-surechembl NAMES.tsv.gz OUT_DIR --modulus M --residue R
    compare.py score OUT_DIR LABEL=OUTPUT.tsv ...

OUT_DIR holds names.txt (one name per line) and rows.tsv (name, reference
SMILES, name style, molecule id). OUTPUT.tsv has one line per name with the
SMILES in the first column, empty when the name was not read.
"""

from __future__ import annotations

import argparse
import gzip
import math
import random
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

NAME_STYLES = ("Allowed", "CAS_like_Style", "Preferred", "Systematic", "Traditional")


def fnv1a(text: str) -> int:
    value = 0xCBF29CE484222325
    for byte in text.encode():
        value = ((value ^ byte) * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
    return value


def write_sample(out_dir: Path, rows: list[tuple[str, str, str, str]]) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "rows.tsv").write_text("".join("\t".join(r) + "\n" for r in rows))
    (out_dir / "names.txt").write_text("".join(r[0] + "\n" for r in rows))


def sample_pubchem(shard: Path, out_dir: Path, seed: int, molecules: int) -> None:
    import pyarrow.parquet as parquet  # optional dependency, only needed here

    rng = random.Random(seed)
    table = parquet.ParquetFile(shard)
    per_group = 250
    groups = rng.sample(range(table.num_row_groups), math.ceil(molecules / per_group))
    picked: list[dict] = []
    for group in groups:
        data = table.read_row_group(group).to_pylist()
        picked += rng.sample(data, min(len(data), per_group))
    rows = []
    for index, record in enumerate(picked[:molecules]):
        seen: set[str] = set()
        for style in NAME_STYLES:
            name = record[style]
            if name and name not in seen and "\t" not in name and "\n" not in name:
                seen.add(name)
                rows.append((name, record["SMILES"], style, str(index)))
    write_sample(out_dir, rows)
    print(f"molecules {min(len(picked), molecules)} names {len(rows)}")


def sample_surechembl(
    names: Path, out_dir: Path, modulus: int, residue: int, limit: int, fraction: float
) -> None:
    rng = random.Random(7)
    rows = []
    with gzip.open(names, "rt") as handle:
        for molecule, line in enumerate(handle):
            if rng.random() > fraction:
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            for name in parts[0].split("!"):
                if fnv1a(name) % modulus == residue:
                    rows.append((name, parts[1], "patent", str(molecule)))
    rng.shuffle(rows)
    write_sample(out_dir, rows[:limit])
    print(f"names {min(len(rows), limit)}")


def keys(smiles: str) -> tuple[str, str] | None:
    """RDKit isomeric and non-isomeric canonical SMILES, or None."""
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    molecule = Chem.MolFromSmiles(smiles) if smiles else None
    if molecule is None:
        return None
    return Chem.MolToSmiles(molecule), Chem.MolToSmiles(molecule, isomericSmiles=False)


def verdict(pair: tuple[str, str]) -> str:
    reference, produced = pair
    if not produced:
        return "none"
    got = keys(produced)
    if got is None:
        return "invalid"
    expected = keys(reference)
    if expected is None:
        return "noref"
    if got[0] == expected[0]:
        return "same"
    return "stereo" if got[1] == expected[1] else "diff"


def sign_test(wins: int, losses: int) -> float:
    """Two-sided exact sign test p value."""
    total = wins + losses
    if total == 0:
        return 1.0
    tail = sum(math.comb(total, k) for k in range(min(wins, losses) + 1))
    return min(1.0, 2 * tail / 2**total)


def score(out_dir: Path, outputs: list[str]) -> None:
    rows = [line.split("\t") for line in (out_dir / "rows.tsv").read_text().splitlines()]
    correct: dict[str, list[bool]] = {}
    with Pool() as pool:
        for spec in outputs:
            label, _, path = spec.partition("=")
            produced = [
                line.split("\t")[0].strip()
                for line in Path(path).read_text().splitlines()
            ]
            if len(produced) != len(rows):
                raise SystemExit(f"{path}: {len(produced)} lines for {len(rows)} names")
            verdicts = pool.map(
                verdict, [(r[1], p) for r, p in zip(rows, produced)], chunksize=500
            )
            counts = Counter(verdicts)
            usable = len(rows) - counts["noref"]
            read = usable - counts["none"]
            wrong = counts["diff"] + counts["stereo"] + counts["invalid"]
            print(
                f"{label}: names {usable} read {read} ({read / usable:.3%}) "
                f"correct/all {counts['same'] / usable:.3%} "
                f"wrong/read {wrong / max(read, 1):.3%} {dict(counts)}"
            )
            correct[label] = [v == "same" for v in verdicts]
            (out_dir / f"{label}.verdicts").write_text("\n".join(verdicts) + "\n")
    labels = list(correct)
    if len(labels) < 2:
        return
    # Names of one molecule are not independent, so the test is per molecule.
    base = labels[0]
    for other in labels[1:]:
        totals: dict[str, int] = defaultdict(int)
        for row, ok_base, ok_other in zip(rows, correct[base], correct[other]):
            totals[row[3]] += int(ok_other) - int(ok_base)
        wins = sum(1 for d in totals.values() if d > 0)
        losses = sum(1 for d in totals.values() if d < 0)
        print(
            f"{other} vs {base}: molecules better {wins}, worse {losses}, "
            f"sign test p = {sign_test(wins, losses):.3g}"
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    pubchem = commands.add_parser("sample-pubchem")
    pubchem.add_argument("shard", type=Path)
    pubchem.add_argument("out_dir", type=Path)
    pubchem.add_argument("--seed", type=int, default=11)
    pubchem.add_argument("--molecules", type=int, default=10_000)
    surechembl = commands.add_parser("sample-surechembl")
    surechembl.add_argument("names", type=Path)
    surechembl.add_argument("out_dir", type=Path)
    surechembl.add_argument("--modulus", type=int, required=True)
    surechembl.add_argument("--residue", type=int, required=True)
    surechembl.add_argument("--limit", type=int, default=100_000)
    surechembl.add_argument("--fraction", type=float, default=0.25)
    scoring = commands.add_parser("score")
    scoring.add_argument("out_dir", type=Path)
    scoring.add_argument("outputs", nargs="+", metavar="LABEL=PATH")
    args = parser.parse_args()
    if args.command == "sample-pubchem":
        sample_pubchem(args.shard, args.out_dir, args.seed, args.molecules)
    elif args.command == "sample-surechembl":
        sample_surechembl(
            args.names, args.out_dir, args.modulus, args.residue, args.limit, args.fraction
        )
    else:
        score(args.out_dir, args.outputs)


if __name__ == "__main__":
    main()
