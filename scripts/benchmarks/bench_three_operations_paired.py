#!/usr/bin/env python3
"""Compare two installed chematic builds on fixed, paired workloads.

Each arm runs in a fresh process. Blocks alternate the order of the arms.
The replace measurement includes conversion of products to canonical SMILES,
matching the public search-lane benchmark. The replace_cold mode starts with
freshly parsed molecules and runs the same six replacement queries without
the earlier search-lane operations; later queries may reuse per-molecule caches.
The JSON output includes every block, matching-output digests, input hashes and
paired bootstrap intervals.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import random
import runpy
import statistics
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SMARTS_CORPORA = (
    "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi",
    "scripts/fixtures/chembl_accuracy_corpus_4999.smi",
)
SEARCH_CORPORA = (
    "scripts/fixtures/chembl_accuracy_corpus_4999.smi",
    "scripts/fixtures/nci_first_5k_smiles_only.smi",
)


def digest(value: object) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def verify_installation(wheel: Path, site: Path) -> int:
    """Ensure the package actually imported is the supplied wheel's code."""
    with zipfile.ZipFile(wheel) as archive:
        names = [name for name in archive.namelist()
                 if name.startswith("chematic/") and name.endswith((".py", ".so"))]
        if not names or not any(name.endswith(".so") for name in names):
            raise ValueError(f"No native chematic package in {wheel}")
        for name in names:
            if archive.read(name) != (site / name).read_bytes():
                raise ValueError(f"Installed {site / name} differs from {wheel}")
    return len(names)


def worker(mode: str, corpus: str) -> dict:
    os.chdir(ROOT)
    if mode == "smarts":
        from rdkit import RDConfig

        bench = runpy.run_path("scripts/benchmarks/bench_published_smarts_set.py")
        patterns = [pattern for _, pattern in bench["load_patterns"](Path(RDConfig.RDDataDir))]
        rows = bench["load_rows"](Path(corpus), 3000)
        result = bench["worker"]("pair", patterns, rows)
        return {
            "elapsed_ns": result["match_ns"],
            "digest": result["digest"],
            "matches": result["n_pairs"],
            "patterns_refused": result["patterns_refused"],
            "rows_refused": result["parse_refused"],
        }

    bench = runpy.run_path("scripts/benchmarks/bench_published_search_lane.py")
    if mode == "replace":
        result = bench["worker"]("chematic", Path(corpus), 3000, 7, True)
        return {
            "elapsed_ns": result["ops"]["replace"]["ns"],
            "digest": digest(result["outputs"]["replace"]),
            "parse_outcomes_digest": digest(result["atoms"]),
        }

    engine = bench["Engine"]("chematic")
    rows = bench["load_rows"](Path(corpus), 3000, 7)
    if mode == "replace_cold":
        molecules, outcomes = [], []
        for row in rows:
            try:
                molecule, count = engine.parse(row)
            except Exception as error:
                molecules.append(None)
                outcomes.append(bench["error_record"](error))
            else:
                molecules.append(molecule)
                outcomes.append(count)
        replacement = engine.query_mol("OS")
        elapsed_ns, outputs = 0, []
        for text in bench["EDIT_QUERIES"]:
            query = engine.query_mol(text)
            column = []
            for molecule in molecules:
                if molecule is None:
                    column.append(None)
                    continue
                duration, value = bench["timed"](
                    engine.replace, molecule, query, replacement, text == "Cl"
                )
                elapsed_ns += duration
                column.append(value)
            outputs.append(column)
        return {
            "elapsed_ns": elapsed_ns,
            "digest": digest(outputs),
            "parse_outcomes_digest": digest(outcomes),
        }
    molecules = []
    outcomes = []
    for row in rows:
        try:
            molecule, count = engine.parse(row)
        except Exception as error:
            outcomes.append(bench["error_record"](error))
        else:
            molecules.append(molecule)
            outcomes.append(count)
    elapsed_ns, library = bench["timed"](engine.library_build, molecules)
    if isinstance(library, dict):
        raise RuntimeError(f"library construction failed: {library}")
    queries = [engine.query_mol(text) for text in bench["LIBRARY_QUERIES"]]
    first_search_ns, first = bench["timed"](engine.library_search, library, queries[0])
    rest_search_ns, rest = bench["timed"](
        lambda: [engine.library_search(library, query) for query in queries[1:]]
    )
    if isinstance(first, dict) or isinstance(rest, dict):
        raise RuntimeError(f"library search failed: {first}, {rest}")
    matches = [first, *rest]
    return {
        "elapsed_ns": elapsed_ns,
        "first_search_ns": first_search_ns,
        "search_ns": first_search_ns + rest_search_ns,
        "digest": digest(matches),
        "parse_outcomes_digest": digest(outcomes),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-site", type=Path)
    parser.add_argument("--candidate-site", type=Path)
    parser.add_argument("--baseline-wheel", type=Path)
    parser.add_argument("--candidate-wheel", type=Path)
    parser.add_argument("--baseline-revision")
    parser.add_argument("--candidate-revision")
    parser.add_argument("--blocks", type=int, default=20)
    parser.add_argument("--mode", choices=("smarts", "index", "replace", "replace_cold"), default="smarts")
    parser.add_argument("--corpus", action="append")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(worker(args.mode, args.corpus[0])))
        return
    if not all((args.baseline_site, args.candidate_site, args.baseline_wheel,
                args.candidate_wheel, args.baseline_revision, args.candidate_revision,
                args.output)) or args.blocks < 1:
        parser.error("sites, wheels, revisions, output and a positive block count are required")

    corpora = args.corpus or (SMARTS_CORPORA if args.mode == "smarts" else SEARCH_CORPORA)
    report = {
        "mode": args.mode,
        "host": platform.platform(),
        "python": sys.version,
        "harness_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "threads": 1,
        "blocks_per_corpus": args.blocks,
        "revisions": {"baseline": args.baseline_revision, "candidate": args.candidate_revision},
        "wheel_sha256": {
            "baseline": hashlib.sha256(args.baseline_wheel.read_bytes()).hexdigest(),
            "candidate": hashlib.sha256(args.candidate_wheel.read_bytes()).hexdigest(),
        },
        "wheel_package_files_verified": {
            "baseline": verify_installation(args.baseline_wheel, args.baseline_site),
            "candidate": verify_installation(args.candidate_wheel, args.candidate_site),
        },
        "results": [],
    }
    for corpus in corpora:
        blocks = []
        for index in range(args.blocks):
            order = ("baseline", "candidate") if index % 2 == 0 else ("candidate", "baseline")
            pair = {}
            for arm in order:
                env = os.environ.copy()
                env["PYTHONPATH"] = str(args.baseline_site if arm == "baseline" else args.candidate_site)
                env["PYTHONDONTWRITEBYTECODE"] = "1"
                env["RAYON_NUM_THREADS"] = "1"
                command = [sys.executable, __file__, "--worker", "--mode", args.mode, "--corpus", corpus]
                pair[arm] = json.loads(subprocess.check_output(command, cwd=ROOT, env=env, text=True))
            for key in ("digest", "parse_outcomes_digest", "matches", "patterns_refused", "rows_refused"):
                if pair["baseline"].get(key) != pair["candidate"].get(key):
                    raise RuntimeError(f"{corpus} block {index}: {key} differs: {pair}")
            blocks.append(pair)
        ratios = [pair["baseline"]["elapsed_ns"] / pair["candidate"]["elapsed_ns"] for pair in blocks]
        rng = random.Random(42)
        bootstrap = sorted(statistics.median(rng.choices(ratios, k=len(ratios))) for _ in range(10000))
        report["results"].append({
            "corpus": corpus,
            "corpus_sha256": hashlib.sha256((ROOT / corpus).read_bytes()).hexdigest(),
            "baseline_median_ns": statistics.median(p["baseline"]["elapsed_ns"] for p in blocks),
            "candidate_median_ns": statistics.median(p["candidate"]["elapsed_ns"] for p in blocks),
            "paired_ratio_median": statistics.median(ratios),
            "paired_ratio_bootstrap_95": [bootstrap[250], bootstrap[9750]],
            "blocks": blocks,
        })
        print(f"{corpus}: {report['results'][-1]['paired_ratio_median']:.3f}x", flush=True)
        args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
