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
matched, errors = 0, 0
for smiles, coords in ref.items():
    expected = np.array(coords)
    try:
        got = np.array(embed(smiles))
    except Exception:
        errors += 1
        continue
    matched += got.shape == expected.shape and float(np.abs(expected - got).max()) < tol
print(json.dumps({"matched": int(matched), "errors": errors}))
"""


def load_smiles(args: argparse.Namespace) -> list[str]:
    if args.set == "druglike":
        corpus = REPO / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
        lines = [line.split()[0] for line in corpus.read_text().splitlines() if line.strip()]
        return random.Random(7).sample(lines, args.sample)
    index = {r["case_id"]: r for r in csv.DictReader((args.macro_dir / "benchmark_index.csv").open())}
    split = json.load(gzip.open(REPO / "validation/results/macrocycle-pdb-scaffold-split-2026-11-22.json.gz"))
    import hashlib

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

    sys.path.insert(0, args.rdkit)
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem import AllChem

    RDLogger.DisableLog("rdApp.*")
    reference = {}
    for smiles in load_smiles(args):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or len(Chem.GetMolFrags(mol)) > 1:
            continue
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        if AllChem.EmbedMolecule(mol, params) != 0:
            continue
        reference[smiles] = mol.GetConformer().GetPositions().tolist()

    result = {"set": args.set, "rdkit": rdBase.rdkitVersion, "molecules": len(reference), "tol_A": args.tol, "arms": {}}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as handle:
        json.dump(reference, handle)
    for spec in args.arm:
        name, path = spec.split("=", 1)
        kind = "cosmolkit" if name.startswith("cosmolkit") else "chematic"
        out = subprocess.run(
            [sys.executable, "-c", ARM_CODE, path, kind, handle.name, str(args.tol)],
            capture_output=True, text=True, check=True,
        )
        result["arms"][name] = json.loads(out.stdout.strip().splitlines()[-1])
        print(name, result["arms"][name], f"of {len(reference)}", flush=True)
    Path(handle.name).unlink()
    if args.output:
        args.output.write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
