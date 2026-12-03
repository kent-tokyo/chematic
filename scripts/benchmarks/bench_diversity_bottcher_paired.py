#!/usr/bin/env python3
"""Compare three Python operations in alternating fresh-process pairs."""
import argparse
import hashlib
import json
import os
import platform
import random
import resource
import statistics
import subprocess
import sys
import time
from pathlib import Path

from bench_three_operations_paired import verify_installation

ROOT = Path(__file__).resolve().parents[2]
CORPORA = (
    "scripts/fixtures/chembl_accuracy_corpus_4999.smi",
    "scripts/fixtures/nci_first_5k_smiles_only.smi",
)
OPERATIONS = ("maxmin", "butina", "bottcher")


def worker(corpus):
    import chematic

    rows = (ROOT / corpus).read_text().splitlines()[:3000]
    results = {}
    molecules, outcomes = [], []
    started = time.perf_counter_ns()
    for row in rows:
        try:
            molecule = chematic.from_smiles(row.strip())
            molecules.append(molecule)
            outcomes.append(["ok", molecule.atom_count])
        except Exception as error:
            outcomes.append([type(error).__name__, str(error)])
    parse_ns = time.perf_counter_ns() - started
    for operation in OPERATIONS:
        started = time.perf_counter_ns()
        if operation == "maxmin":
            outputs = chematic.maxmin_picks(rows[:512], 64)
        elif operation == "butina":
            outputs = chematic.butina_cluster(rows[:512], 0.65)
        else:
            outputs = []
            for molecule in molecules:
                try:
                    outputs.append(["ok", molecule.bottcher_complexity.hex()])
                except Exception as error:
                    outputs.append([type(error).__name__, str(error)])
        elapsed = time.perf_counter_ns() - started
        relevant = outcomes if operation == "bottcher" else outcomes[:512]
        results[operation] = {
            "elapsed_ns": elapsed,
            # The diversity API times already include parsing.
            "parse_ns": parse_ns if operation == "bottcher" else 0,
            "output_sha256": hashlib.sha256(json.dumps(outputs, sort_keys=True, separators=(",", ":")).encode()).hexdigest(),
            "parse_outcomes_sha256": hashlib.sha256(json.dumps(relevant, separators=(",", ":")).encode()).hexdigest(),
            "successes": sum(item[0] == "ok" for item in relevant),
            "failures": sum(item[0] != "ok" for item in relevant),
        }

    return {
        "operations": results,
        "peak_rss": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "peak_rss_units": "bytes" if sys.platform == "darwin" else "KiB",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-site", type=Path)
    parser.add_argument("--candidate-site", type=Path)
    parser.add_argument("--baseline-wheel", type=Path)
    parser.add_argument("--candidate-wheel", type=Path)
    parser.add_argument("--baseline-revision")
    parser.add_argument("--candidate-revision")
    parser.add_argument("--blocks", type=int, default=20)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--worker", choices=CORPORA)
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(worker(args.worker)))
        return
    required = (args.baseline_site, args.candidate_site, args.baseline_wheel,
                args.candidate_wheel, args.baseline_revision, args.candidate_revision,
                args.output)
    if not all(required) or args.blocks < 1:
        parser.error("sites, wheels, revisions, output and a positive block count are required")

    sites = {"baseline": args.baseline_site.resolve(), "candidate": args.candidate_site.resolve()}
    wheels = {"baseline": args.baseline_wheel.resolve(), "candidate": args.candidate_wheel.resolve()}
    report = {
        "host": platform.platform(), "python": sys.version,
        "harness_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "threads": 1, "blocks_per_corpus": args.blocks,
        "revisions": {"baseline": args.baseline_revision, "candidate": args.candidate_revision},
        "wheel_sha256": {k: hashlib.sha256(v.read_bytes()).hexdigest() for k, v in wheels.items()},
        "verified_files": {k: verify_installation(wheels[k], sites[k]) for k in sites},
        "results": [],
    }
    for corpus in CORPORA:
        blocks = []
        for index in range(args.blocks):
            order = ("baseline", "candidate") if index % 2 == 0 else ("candidate", "baseline")
            pair = {}
            for arm in order:
                env = os.environ.copy()
                env.update(PYTHONPATH=str(sites[arm]), PYTHONDONTWRITEBYTECODE="1", RAYON_NUM_THREADS="1")
                command = [sys.executable, __file__, "--worker", corpus]
                pair[arm] = json.loads(subprocess.check_output(command, cwd=ROOT, env=env, text=True))
            for operation in OPERATIONS:
                a = pair["baseline"]["operations"][operation]
                b = pair["candidate"]["operations"][operation]
                for key in ("output_sha256", "parse_outcomes_sha256", "successes", "failures"):
                    if a[key] != b[key]:
                        raise RuntimeError(f"{corpus} block {index} {operation}: {key} differs")
            blocks.append(pair)
            print(f"{corpus} {index + 1}/{args.blocks}", flush=True)
        summary = {}
        for operation in OPERATIONS:
            baseline = [p["baseline"]["operations"][operation] for p in blocks]
            candidate = [p["candidate"]["operations"][operation] for p in blocks]
            ratios = [a["elapsed_ns"] / b["elapsed_ns"] for a, b in zip(baseline, candidate)]
            rng = random.Random(42)
            boot = sorted(statistics.median(rng.choices(ratios, k=len(ratios))) for _ in range(10000))
            summary[operation] = {
                "baseline_median_ns": statistics.median(x["elapsed_ns"] for x in baseline),
                "candidate_median_ns": statistics.median(x["elapsed_ns"] for x in candidate),
                "baseline_parse_inclusive_median_ns": statistics.median(x["elapsed_ns"] + x["parse_ns"] for x in baseline),
                "candidate_parse_inclusive_median_ns": statistics.median(x["elapsed_ns"] + x["parse_ns"] for x in candidate),
                "ratio_median": statistics.median(ratios),
                "ratio_bootstrap_95": [boot[250], boot[9750]],
            }
        report["results"].append({
            "corpus": corpus, "corpus_sha256": hashlib.sha256((ROOT / corpus).read_bytes()).hexdigest(),
            "summary": summary, "blocks": blocks,
        })
        args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
