#!/usr/bin/env python3
"""Seeded ETKDGv3 coordinate parity against RDKit.

For each input molecule, RDKit's ``EmbedMolecule`` (ETKDGv3, randomSeed=42)
on ``AddHs`` output is the reference. An arm matches when its coordinates
have the same shape and every coordinate is within ``--tol`` angstrom (no
alignment: the same seed must give the same pose). Each arm runs in its own
process so several chematic builds can be compared in one call.

Sets:

* ``druglike``: ``--sample`` rows of the pinned RDKit.js 10k corpus, drawn
  with ``random.Random(7)``; single-fragment molecules RDKit embeds.
* ``macro``: the first ``--limit`` holdout cases of the MacroCycle Benchmark
  scaffold split (``--macro-dir`` holds ``benchmark_index.csv``, see
  ``bench_published_3d_tail.py``).

Example::

    python3 scripts/benchmarks/bench_etkdg_seed_parity.py --set druglike \\
        --sample 500 --rdkit /tmp/envs/rdkit-2026.9.3 \\
        --arm chematic=/tmp/envs/chematic --arm cosmolkit=/tmp/envs/cosmolkit
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import hashlib
import platform
import random
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

ARM_CODE = r"""
import json, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
kind, ref_path, tol = sys.argv[2], sys.argv[3], float(sys.argv[4])
ref = json.load(open(ref_path))
if kind == "cosmolkit":
    import cosmolkit
    params = cosmolkit.EmbedParams.etkdg_v3()
    params.random_seed = 42
    def embed(smiles):
        mol = cosmolkit.Molecule.from_smiles(smiles).with_hydrogens()
        mol.embed_3d_conformer_result_(params)
        return mol.coordinates_3d()
else:
    import chematic
    def embed(smiles):
        return chematic.from_smiles(smiles).add_hydrogens().rdkit_embed(random_seed=42)
matched, errors, cases = 0, 0, []
for case in ref:
    smiles = case["smiles"]
    expected = np.array(case["coords"])
    try:
        got = np.array(embed(smiles))
    except Exception as exc:
        errors += 1
        cases.append({"index": case["index"], "smiles": smiles, "status": "error", "error": f"{type(exc).__name__}: {exc}"})
        continue
    if got.shape != expected.shape:
        cases.append({"index": case["index"], "smiles": smiles, "status": "shape_mismatch", "shape": list(got.shape)})
        continue
    if not np.isfinite(got).all():
        cases.append({"index": case["index"], "smiles": smiles, "status": "nonfinite"})
        continue
    delta = float(np.abs(expected - got).max())
    ok = delta < tol
    matched += ok
    cases.append({"index": case["index"], "smiles": smiles, "status": "matched" if ok else "mismatch", "max_abs_delta_A": delta})
module = cosmolkit if kind == "cosmolkit" else chematic
print(json.dumps({"matched": int(matched), "errors": errors, "module_path": module.__file__, "module_version": getattr(module, "__version__", None), "cases": cases}))
"""


def load_smiles(args: argparse.Namespace) -> list[str]:
    if args.set == "druglike":
        corpus = REPO / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
        lines = [line.split()[0] for line in corpus.read_text().splitlines() if line.strip()]
        return random.Random(7).sample(lines, args.sample)
    index = {r["case_id"]: r for r in csv.DictReader((args.macro_dir / "benchmark_index.csv").open())}
    split = json.load(gzip.open(REPO / "validation/results/macrocycle-pdb-scaffold-split-2026-11-22.json.gz"))
    holdout = [r for r in split["rows"] if r["split"] == "holdout"]
    # Same case selection as bench_published_3d_tail.py: one case per
    # scaffold, ordered by the SHA-256 of the case name.
    seen, cases = set(), []
    for row in sorted(holdout, key=lambda r: hashlib.sha256(r["name"].encode()).hexdigest()):
        if row["scaffold_sha256"] in seen:
            continue
        seen.add(row["scaffold_sha256"])
        cases.append(index[row["name"]]["unprotonated_isomeric_smiles"])
    return cases[: args.limit]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", choices=("druglike", "macro"), default="druglike")
    ap.add_argument("--sample", type=int, default=500)
    ap.add_argument("--limit", type=int, default=60)
    ap.add_argument("--macro-dir", type=Path)
    ap.add_argument("--rdkit", required=True, help="site-packages path of the reference RDKit")
    ap.add_argument("--arm", action="append", default=[], help="name=site-packages path")
    ap.add_argument("--tol", type=float, default=0.01)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    if args.set == "macro" and args.macro_dir is None:
        ap.error("--macro-dir is required for the macro set")
    if not 0 < args.tol < float("inf"):
        ap.error("--tol must be positive and finite")

    sys.path.insert(0, args.rdkit)
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem import AllChem

    RDLogger.DisableLog("rdApp.*")
    reference = []
    excluded = []
    for index, smiles in enumerate(load_smiles(args)):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or len(Chem.GetMolFrags(mol)) > 1:
            excluded.append({"index": index, "smiles": smiles, "reason": "parse_or_fragments"})
            continue
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        if AllChem.EmbedMolecule(mol, params) != 0:
            excluded.append({"index": index, "smiles": smiles, "reason": "rdkit_embed_failed"})
            continue
        reference.append({"index": index, "smiles": smiles, "coords": mol.GetConformer().GetPositions().tolist()})

    corpus = REPO / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
    result = {"set": args.set, "rdkit": rdBase.rdkitVersion, "rdkit_path": rdBase.__file__, "python": sys.version, "platform": platform.platform(), "machine": platform.machine(), "seed": 42, "sample_seed": 7, "corpus_sha256": hashlib.sha256(corpus.read_bytes()).hexdigest() if args.set == "druglike" else None, "excluded": excluded, "molecules": len(reference), "tol_A": args.tol, "arms": {}}
    with tempfile.TemporaryDirectory() as tmpdir:
        reference_path = Path(tmpdir) / "reference.json"
        reference_path.write_text(json.dumps(reference))
        for spec in args.arm:
            name, path = spec.split("=", 1)
            kind = "cosmolkit" if name.startswith("cosmolkit") else "chematic"
            out = subprocess.run(
                [sys.executable, "-c", ARM_CODE, path, kind, str(reference_path), str(args.tol)],
                capture_output=True, text=True, check=True,
            )
            result["arms"][name] = json.loads(out.stdout.strip().splitlines()[-1])
            print(name, {k: v for k, v in result["arms"][name].items() if k != "cases"}, f"of {len(reference)}", flush=True)
    if args.output:
        args.output.write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
