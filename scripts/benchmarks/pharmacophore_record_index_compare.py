#!/usr/bin/env python3
"""Compare top-k similarity on identical chematic v2 bits, not fingerprint generation."""
from __future__ import annotations

import argparse
import hashlib
import heapq
import json
import platform
import random
import statistics
import sys
import time
import zipfile
from pathlib import Path

import chematic
import chematic.chematic as native
from chematic import _pharmacophore_records as record_module
import rdkit
from rdkit import DataStructs, RDLogger, rdBase

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_loaded_wheels(candidate: Path, reference: Path) -> None:
    """Verify loaded extensions against wheel bytes; loader dependencies may vary."""
    with zipfile.ZipFile(candidate) as wheel:
        names = [n for n in wheel.namelist() if n.startswith("chematic/chematic.") and n.endswith(".so")]
        if len(names) != 1 or hashlib.sha256(wheel.read(names[0])).hexdigest() != digest(Path(native.__file__)):
            raise ValueError("loaded chematic extension differs from candidate wheel")
        if hashlib.sha256(wheel.read("chematic/_pharmacophore_records.py")).hexdigest() != digest(Path(record_module.__file__)):
            raise ValueError("loaded pharmacophore index module differs from candidate wheel")
    root = Path(rdkit.__file__).resolve().parent
    with zipfile.ZipFile(reference) as wheel:
        paths = [n for n in wheel.namelist() if n.startswith("rdkit/") and (n.endswith(".so") or n.endswith(".dylib"))]
        if not paths:
            raise ValueError("reference wheel contains no supported native binaries")
        for path in paths:
            if hashlib.sha256(wheel.read(path)).hexdigest() != digest(root / path.removeprefix("rdkit/")):
                raise ValueError(f"loaded RDKit installation differs from wheel: {path}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate-wheel", type=Path, required=True)
    parser.add_argument("--rdkit-wheel", type=Path, required=True)
    parser.add_argument("--corpus", type=Path, default=CORPUS)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    verify_loaded_wheels(args.candidate_wheel, args.rdkit_wheel)
    RDLogger.DisableLog("rdApp.*")
    lines = args.corpus.read_text(encoding="utf-8").splitlines()
    selected = sorted(random.Random(20261207).sample(range(len(lines)), 3000))
    records, excluded = [], []
    for index in selected:
        try:
            mol = chematic.from_smiles(lines[index].split()[0])
            if mol.atom_count > 100:
                excluded.append({"line": index + 1, "reason": "over_100_atoms"})
                continue
            records.append(chematic.PharmacophoreFingerprintRecord.from_molecule(mol, layout_version=2))
        except Exception as error:
            excluded.append({"line": index + 1, "reason": type(error).__name__})
    if len(records) < 30:
        raise ValueError("insufficient parsed molecules")
    started = time.perf_counter()
    index = chematic.PharmacophoreFingerprintIndex("2d", 2, records)
    chem_setup = time.perf_counter() - started
    started = time.perf_counter()
    vectors = [DataStructs.CreateFromBinaryText(record.bits) for record in records]
    rdkit_setup = time.perf_counter() - started
    nonzero = [i for i, record in enumerate(records) if any(record.bits)]
    queries = random.Random(20261208).sample(nonzero, 30)
    k = 20

    def chem(i: int):
        return index.search(records[i], k=k)

    def reference(i: int):
        scores = DataStructs.BulkTanimotoSimilarity(vectors[i], vectors)
        return heapq.nsmallest(k, enumerate(scores), key=lambda x: (-x[1], x[0]))

    for i in queries[:2]:
        chem(i)
        reference(i)
    errors, times = [], {"chematic": [], "rdkit": []}
    for repeat in range(5):
        for i in queries:
            order = ("chematic", "rdkit") if (repeat + i) % 2 == 0 else ("rdkit", "chematic")
            results = {}
            for name in order:
                started = time.perf_counter()
                results[name] = (chem if name == "chematic" else reference)(i)
                times[name].append(time.perf_counter() - started)
            left, right = results["chematic"], results["rdkit"]
            if len(left) != len(right) or any(a[0] != b[0] or abs(a[1] - b[1]) > 1e-15 for a, b in zip(left, right)):
                errors.append({"query": i, "repeat": repeat, "chematic": left, "rdkit": right})
    result = {
        "scope": "Exposed corpus; same chematic pharmacophore v2 bits supplied to both Tanimoto implementations. Local single-process timing; not RDKit pharmacophore generation or other hardware.",
        "source_sha256": digest(args.corpus), "candidate_wheel_sha256": digest(args.candidate_wheel),
        "rdkit_wheel_sha256": digest(args.rdkit_wheel), "script_sha256": digest(Path(__file__)),
        "platform": platform.platform(), "python": sys.version, "rdkit": rdBase.rdkitVersion,
        "selected": len(selected), "indexed": len(records), "excluded": excluded,
        "unique_fingerprints": len(set(record.bits for record in records)),
        "query_count": len(queries), "query_indices": queries,
        "query_filter": "nonzero: RDKit returns 0 for empty/empty, chematic returns 1",
        "repetitions": 5, "k": k, "build_seconds": {"chematic_index_from_records": chem_setup, "rdkit_bitvectors_from_bytes": rdkit_setup},
        "search_seconds": times, "mismatch_count": len(errors), "mismatches": errors,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"indexed": len(records), "mismatch_count": len(errors), "median_ms": {name: statistics.median(values) * 1000 for name, values in times.items()}}, indent=2))
    return int(bool(errors))


if __name__ == "__main__":
    raise SystemExit(main())
