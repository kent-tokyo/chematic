"""Repeat a fixed 1-in-1,000 slice with alternating fresh Python processes."""
import hashlib
import json
import os
from pathlib import Path
import random
import statistics
import subprocess
import sys
import tempfile

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts" / "benchmarks"
CORPUS = "9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1"
PATTERNS = "833bb607b825de50a7ebc3cd912f5fec6b95291e68092a4d91bfd30f8e05894e"
VERSIONS = {"chematic": "1.3.5", "rdkit": "2026.09.3"}


def repeat(op, directory, patterns):
    corpus = directory / "sample.smi"
    digest = hashlib.sha256(corpus.read_bytes()).hexdigest()
    outputs = {}
    observations = []
    ratios = []
    for block in range(21):
        order = list(VERSIONS)
        if block % 2:
            order.reverse()
        times = {}
        for engine in order:
            command = [
                sys.executable, str(SCRIPTS / f"bench_million_{op}.py"),
                "--engine", engine, "--limit", "1000", "--corpus", str(corpus),
                "--output", str(directory / f"{engine}.tsv"),
            ]
            if op == "smarts":
                command += ["--patterns", str(patterns)]
            r = json.loads(subprocess.check_output(command))
            if (r["version"] != VERSIONS[engine] or r["engine"] != engine
                    or r["rows"] != 1000 or r["success"] != 1000 or r["failures"]
                    or r["input_sha256"] != digest
                    or (op == "smarts" and r["patterns_sha256"] != PATTERNS)
                    or outputs.setdefault(engine, r["output_sha256"]) != r["output_sha256"]):
                raise ValueError(f"unexpected worker report: {r}")
            times[engine] = r["timed_ns"]
        observations.append({"order": order, "ns": times})
        ratios.append(times["rdkit"] / times["chematic"])
    agreement = json.loads(subprocess.check_output([
        sys.executable, str(SCRIPTS / f"compare_million_{op}.py"),
        str(directory / "rdkit.tsv"), str(directory / "chematic.tsv"),
    ]))
    if agreement["counts"]["agree"] != 1000:
        raise ValueError(agreement)
    rng = random.Random(20261213)
    bootstrap = sorted(statistics.median(rng.choices(ratios, k=21)) for _ in range(10000))
    return {
        "sample_sha256": digest, "output_sha256": outputs, "agreement": agreement,
        "observations": observations, "median_ratio": statistics.median(ratios),
        "bootstrap_95": [bootstrap[249], bootstrap[9749]], "min_ratio": min(ratios),
    }


if __name__ == "__main__":
    source, patterns = map(Path, sys.argv[1:])
    os.environ.update(RAYON_NUM_THREADS="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        with source.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != CORPUS:
                raise ValueError("expected the pinned million-row input")
        with source.open("rb") as stream, (directory / "sample.smi").open("wb") as sample:
            for i, line in enumerate(stream):
                if i % 1000 == 0:
                    sample.write(line)
        print(json.dumps({op: repeat(op, directory, patterns)
                          for op in ("smarts", "morgan", "tpsa")}, indent=2))
