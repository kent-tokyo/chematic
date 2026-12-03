#!/usr/bin/env python3
"""Compare fingerprint operations in alternating, isolated CPython processes."""
import argparse
import collections
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
CORPORA = {
    "chembl": "scripts/fixtures/chembl_accuracy_corpus_4999.smi",
    "nci": "scripts/fixtures/nci_first_5k_smiles_only.smi",
}
OPERATIONS = ("bits", "string", "votes", "matrix")


def worker(corpus):
    import chematic
    from chematic.rdkit_compat import ExplicitBitVect, rdInfoTheory

    vectors = []
    rows = []
    for smiles in (ROOT / CORPORA[corpus]).read_text().splitlines():
        try:
            fingerprint = chematic.from_smiles(smiles).ecfp4()
        except Exception:
            continue
        vector = ExplicitBitVect._from_bytes(fingerprint, len(fingerprint) * 8)
        vectors.append(vector)
        rows.append(vector.GetOnBits())
        if len(rows) == 512:
            break
    if len(rows) != 512:
        raise RuntimeError("fixture has fewer than 512 valid molecules")
    counts = collections.Counter(bit for row in rows for bit in row)
    selected = [bit for bit, _ in counts.most_common(1024)]

    def votes():
        generator = rdInfoTheory.BitCorrMatGenerator()
        generator.SetBitList(selected)
        for vector in vectors:
            generator.CollectVotes(vector)
        return generator.GetCorrMatrix()

    operations = {
        "bits": lambda: [vector.GetOnBits() for vector in vectors],
        "string": lambda: [vector.ToBitString() for vector in vectors],
        "votes": votes,
        "matrix": lambda: chematic.sparse_tanimoto_matrix_checked(rows, metric="similarity"),
    }
    results = {}
    for name, function in operations.items():
        function()
        samples = []
        for _ in range(3):
            start = time.perf_counter_ns()
            value = function()
            samples.append(time.perf_counter_ns() - start)
        serializable = value.tolist() if name == "votes" else value
        digest = hashlib.sha256(json.dumps(serializable, separators=(",", ":")).encode()).hexdigest()
        results[name] = {"ns": statistics.median(samples), "digest": digest}
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("baseline")
    parser.add_argument("candidate")
    parser.add_argument("--output", required=True)
    parser.add_argument("--blocks", type=int, default=20)
    args = parser.parse_args()
    sites = [args.baseline, args.candidate]
    extension_hashes = {}
    for label, site in zip(("baseline", "candidate"), sites):
        extension, = (Path(site) / "chematic").glob("chematic*.so")
        extension_hashes[label] = hashlib.sha256(extension.read_bytes()).hexdigest()
    reports = {}
    for corpus in CORPORA:
        blocks = []
        for block in range(args.blocks):
            pair = [None, None]
            for index in ((0, 1) if block % 2 == 0 else (1, 0)):
                env = os.environ.copy()
                env.update(PYTHONPATH=sites[index], PYTHONDONTWRITEBYTECODE="1", RAYON_NUM_THREADS="1")
                pair[index] = json.loads(subprocess.check_output(
                    [sys.executable, __file__, "--worker", corpus], env=env, text=True
                ))
            for name in OPERATIONS:
                if pair[0][name]["digest"] != pair[1][name]["digest"]:
                    raise RuntimeError(f"Output mismatch for {corpus} {name}")
            blocks.append(pair)
            print(f"{corpus} {block + 1}/{args.blocks}", file=sys.stderr, flush=True)
        summary = {}
        for name in OPERATIONS:
            ratios = [pair[0][name]["ns"] / pair[1][name]["ns"] for pair in blocks]
            rng = random.Random(42)
            boot = sorted(statistics.median(rng.choices(ratios, k=len(ratios))) for _ in range(10_000))
            summary[name] = {
                "baseline_ms": statistics.median(pair[0][name]["ns"] for pair in blocks) / 1e6,
                "candidate_ms": statistics.median(pair[1][name]["ns"] for pair in blocks) / 1e6,
                "speedup": statistics.median(ratios),
                "ci95": [boot[250], boot[9750]],
            }
        reports[corpus] = {
            "corpus_sha256": hashlib.sha256((ROOT / CORPORA[corpus]).read_bytes()).hexdigest(),
            "summary": summary, "blocks": blocks,
        }
    Path(args.output).write_text(json.dumps({
        "platform": platform.platform(), "python": sys.version,
        "extension_sha256": extension_hashes, "corpora": reports,
    }, indent=2) + "\n")
    print(json.dumps({k: v["summary"] for k, v in reports.items()}, indent=2))


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--worker":
        print(json.dumps(worker(sys.argv[2])))
    else:
        main()
