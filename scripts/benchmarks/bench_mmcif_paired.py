#!/usr/bin/env python3
"""Compare mmCIF Python extension entry points using paired fresh processes."""

import argparse
import gzip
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
FIXTURES = ROOT / "crates/chematic-mol/tests/fixtures"
NAMES = ("1ake", "1stp", "1aay", "1brs", "4ins", "1ehz")


def worker():
    import chematic

    results = {}
    for name in NAMES:
        path = next(FIXTURES.glob(f"mmcif*/{name}.cif.gz"))
        source = gzip.decompress(path.read_bytes()).decode()
        if name in ("1ake", "1stp"):
            component = "AP5" if name == "1ake" else "BTN"
            residues = chematic.parse_mmcif_structure(source)["residues"]
            index = next(
                i for i, residue in enumerate(residues)
                if residue["label_comp_id"] == component
                and (name != "1ake" or residue["auth_asym_id"] == "A")
            )
            alt = "A" if name == "1ake" else None

            def call():
                return chematic.mmcif_residue_contacts(source, index, 4.0, alt_id=alt)

        elif name in ("1aay", "1brs"):
            chains = chematic.mmcif_chain_instances(source)["chains"]
            labels = [chain["label_asym_id"] for chain in chains]
            left = labels.index("A")
            right = labels.index("C" if name == "1aay" else "D")

            def call():
                return chematic.mmcif_chain_contacts(source, left, right, 4.0)

        else:
            def call():
                return chematic.mmcif_deposited_connections(source)

        call()
        samples = []
        for _ in range(10):
            started = time.perf_counter_ns()
            value = call()
            samples.append(time.perf_counter_ns() - started)
        digest = hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()
        def capture(operation):
            try:
                return {"value": operation(source)}
            except Exception as error:
                return {"error_type": type(error).__name__, "message": str(error)}

        parsed = {
            "structure": capture(chematic.parse_mmcif_structure),
            "polymers": capture(chematic.parse_mmcif_polymers),
            "instances": capture(chematic.mmcif_chain_instances),
            "connections": capture(chematic.mmcif_deposited_connections),
        }
        parsed_digest = hashlib.sha256(json.dumps(parsed, sort_keys=True).encode()).hexdigest()
        results[name] = {
            "ns": statistics.median(samples), "digest": digest, "parsed_digest": parsed_digest
        }
    print(json.dumps(results))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("baseline", help="Directory containing the baseline extension")
    parser.add_argument("candidate", help="Directory containing the candidate extension")
    parser.add_argument("--output", required=True)
    parser.add_argument("--blocks", type=int, default=20)
    args = parser.parse_args()
    extension_hashes = {}
    for label, directory in (("baseline", args.baseline), ("candidate", args.candidate)):
        matches = list(Path(directory).glob("chematic*.so"))
        if len(matches) != 1:
            raise ValueError(f"Expected one extension in {directory}")
        extension_hashes[label] = hashlib.sha256(matches[0].read_bytes()).hexdigest()
    blocks = []
    for block in range(args.blocks):
        pair = [None, None]
        for index in ((0, 1) if block % 2 == 0 else (1, 0)):
            env = os.environ.copy()
            env.update(PYTHONPATH=[args.baseline, args.candidate][index],
                       PYTHONDONTWRITEBYTECODE="1", RAYON_NUM_THREADS="1")
            pair[index] = json.loads(subprocess.check_output(
                [sys.executable, __file__, "--worker"], env=env, text=True
            ))
        for name in NAMES:
            for field in ("digest", "parsed_digest"):
                if pair[0][name][field] != pair[1][name][field]:
                    raise RuntimeError(f"{field} differs for {name}")
        blocks.append(pair)
        print(f"Completed pair {block + 1}/{args.blocks}", file=sys.stderr, flush=True)
    result = {}
    for name in NAMES:
        ratios = [pair[0][name]["ns"] / pair[1][name]["ns"] for pair in blocks]
        rng = random.Random(42)
        intervals = sorted(statistics.median(rng.choices(ratios, k=len(ratios)))
                           for _ in range(10000))
        result[name] = {
            "baseline_median_ms": statistics.median(pair[0][name]["ns"] for pair in blocks) / 1e6,
            "candidate_median_ms": statistics.median(pair[1][name]["ns"] for pair in blocks) / 1e6,
            "speedup": statistics.median(ratios),
            "bootstrap_95": [intervals[250], intervals[9750]],
        }
    fixtures = {name: hashlib.sha256(next(FIXTURES.glob(f"mmcif*/{name}.cif.gz")).read_bytes()).hexdigest()
                for name in NAMES}
    Path(args.output).write_text(json.dumps({
        "platform": platform.platform(), "python": sys.version,
        "fixtures_sha256": fixtures, "extension_sha256": extension_hashes,
        "summary": result, "blocks": blocks,
    }, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker()
    else:
        main()
