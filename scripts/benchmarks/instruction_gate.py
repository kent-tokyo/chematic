#!/usr/bin/env python3
"""Compare instruction counts of hot paths between two checkouts.

Wall time on hosted runners varies by tens of percent; instruction counts
(callgrind) repeat to well under 1% and followed the wall time of the 1.3.14
canonical SMILES slowdown (+12.8% instructions, +12% time). The baseline is
the last release tag, so that several small slowdowns cannot each pass.

    python3 scripts/benchmarks/instruction_gate.py --baseline /path/to/v1.3.14 --candidate .
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
RECORDS = ROOT / "validation/benchmark_corpora/pdb-ligands-2021h1-v6.sdf"
CRATES = (
    "chematic-smiles",
    "chematic-fp",
    "chematic-mol",
    "chematic-chem",
    "chematic-depict",
)
FAIL, WARN = 0.05, 0.02


def inputs(work: Path) -> dict[str, tuple[str, Path]]:
    """Workload name -> (probe mode, input file), the same for both sides."""
    smiles = [
        line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()
    ]
    plain = [s for s in smiles if "." not in s]
    # Symmetric and multi-component inputs take other canonicalization paths.
    symmetric = [f"{s}.{s}.{s}" for s in plain[:300]]
    multi = [".".join(plain[i : i + 4]) for i in range(0, 1200, 4)]
    records = RECORDS.read_text().split("$$$$\n")[:100]
    files = {
        "plain.smi": "\n".join(plain[:1500]),
        "symmetric.smi": "\n".join(symmetric),
        "multi.smi": "\n".join(multi),
        "records.sdf": "".join(f"{r}$$$$\n" for r in records if r.strip()),
    }
    for name, text in files.items():
        (work / name).write_text(text + "\n")
    return {
        "parse": ("parse", work / "plain.smi"),
        "canonical": ("canonical", work / "plain.smi"),
        "canonical_symmetric": ("canonical", work / "symmetric.smi"),
        "canonical_multi": ("canonical", work / "multi.smi"),
        "ecfp4": ("ecfp4", work / "plain.smi"),
        "gasteiger": ("gasteiger", work / "plain.smi"),
        "layout2d": ("layout2d", work / "plain.smi"),
        "mol3d": ("mol3d", work / "records.sdf"),
    }


def build(checkout: Path, work: Path) -> Path:
    crate = work / "crate"
    (crate / "src").mkdir(parents=True)
    shutil.copy(
        ROOT / "scripts/benchmarks/instruction_gate_probe.rs", crate / "src/main.rs"
    )
    shutil.copy(checkout / "Cargo.lock", crate / "Cargo.lock")
    dependencies = "".join(
        f'{name} = {{ path = "{checkout.as_posix()}/crates/{name}" }}\n'
        for name in CRATES
    )
    (crate / "Cargo.toml").write_text(
        '[package]\nname = "perf-probe"\nversion = "0.0.0"\nedition = "2024"\n\n'
        f"[dependencies]\n{dependencies}\n"
        "[profile.release]\nlto = true\ncodegen-units = 1\n\n[workspace]\n"
    )
    env = os.environ | {"CARGO_TARGET_DIR": str(work / "target")}
    # The checkout's .cargo/config.toml is not seen from here; match it.
    if os.uname().machine == "x86_64":
        env["RUSTFLAGS"] = "-C target-cpu=x86-64-v2"
    subprocess.run(
        ["cargo", "build", "--release", "--quiet"], cwd=crate, env=env, check=True
    )
    return work / "target/release/perf-probe"


def instructions(binary: Path, mode: str, path: Path, work: Path) -> int:
    result = subprocess.run(
        [
            "valgrind",
            "--tool=callgrind",
            f"--callgrind-out-file={work}/callgrind.out",
            str(binary),
            mode,
            str(path),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    return int(re.search(r"refs:\s+([\d,]+)", result.stderr).group(1).replace(",", ""))


def verdict(baseline: int, candidate: int) -> str:
    change = candidate / baseline - 1
    return "FAIL" if change >= FAIL else "warn" if change >= WARN else "ok"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, default=ROOT)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        workloads = inputs(work)
        binaries = {
            side: build(getattr(args, side).resolve(), work / side)
            for side in ("baseline", "candidate")
        }
        lines = [
            "| workload | baseline | candidate | change | |",
            "|---|---:|---:|---:|---|",
        ]
        failed = False
        for name, (mode, path) in workloads.items():
            base, new = (
                instructions(binaries[s], mode, path, work)
                for s in ("baseline", "candidate")
            )
            result = verdict(base, new)
            failed |= result == "FAIL"
            lines.append(
                f"| {name} | {base:,} | {new:,} | {new / base - 1:+.1%} | {result} |"
            )
    report = "\n".join(lines)
    print(report)
    if summary := os.environ.get("GITHUB_STEP_SUMMARY"):
        Path(summary).write_text(report + "\n")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
