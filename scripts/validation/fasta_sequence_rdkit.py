#!/usr/bin/env python3
"""Compare chematic's sequence builder with RDKit's MolFromSequence.

For every RDKit flavor (0-9) this generates random sequences over the
flavor's alphabet (plus every single residue) and checks, per sequence:

* graph identity: RDKit canonical SMILES of chematic's SMILES output equals
  RDKit canonical SMILES of ``Chem.MolFromSequence``;
* atom order and labels: element, PDB atom name, residue name and residue
  number of every atom, in index order;
* ``MolToSequence`` equality.

Usage:
    cargo build --release -p chematic-mol --example fasta_sequence_probe
    python3 scripts/validation/fasta_sequence_rdkit.py [--per-flavor N] [--seed S]
"""
import argparse
import json
import random
import subprocess
import sys

from rdkit import Chem, rdBase

PROBE = "target/release/examples/fasta_sequence_probe"
ALPHABET = {
    0: "ACDEFGHIKLMNPQRSTVWYacdefghiklmnpqrstvwy",
    1: "ACDEFGHIKLMNPQRSTVWYacdefghiklmnpqrstvwy",
}
for flavor in range(2, 10):
    ALPHABET[flavor] = "ACGTUacgtu"


def rdkit_row(flavor, sequence):
    mol = Chem.MolFromSequence(sequence, flavor=flavor)
    atoms = []
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        atoms.append([atom.GetSymbol(), info.GetName().strip(),
                      info.GetResidueName().strip(), str(info.GetResidueNumber())])
    return Chem.MolToSmiles(mol), atoms, Chem.MolToSequence(mol)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--per-flavor", type=int, default=300)
    parser.add_argument("--max-length", type=int, default=40)
    parser.add_argument("--seed", type=int, default=20261130)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    cases = []
    for flavor, alphabet in ALPHABET.items():
        cases += [(flavor, letter) for letter in alphabet]
        for _ in range(args.per_flavor):
            length = rng.randint(1, args.max_length)
            cases.append((flavor, "".join(rng.choice(alphabet) for _ in range(length))))
    stdin = "".join(f"{flavor}\t{sequence}\n" for flavor, sequence in cases)
    result = subprocess.run([PROBE], input=stdin, capture_output=True, text=True, check=True)
    rows = [json.loads(line) for line in result.stdout.splitlines()]
    counts = {"cases": len(cases), "graph": 0, "atoms": 0, "sequence": 0, "errors": 0}
    failures = []
    for (flavor, sequence), row in zip(cases, rows, strict=True):
        if "error" in row:
            counts["errors"] += 1
            failures.append((flavor, sequence, row["error"]))
            continue
        smiles, atoms, seq = rdkit_row(flavor, sequence)
        ours = Chem.MolFromSmiles(row["smiles"])
        graph = ours is not None and Chem.MolToSmiles(ours) == smiles
        counts["graph"] += graph
        counts["atoms"] += row["atoms"] == atoms
        counts["sequence"] += row["sequence"] == seq
        if not (graph and row["atoms"] == atoms and row["sequence"] == seq):
            failures.append((flavor, sequence, "mismatch"))
    print(json.dumps({"rdkit": rdBase.rdkitVersion, "seed": args.seed, **counts}, indent=2))
    for failure in failures[:20]:
        print("FAIL", failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
