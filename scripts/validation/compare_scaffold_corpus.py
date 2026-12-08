#!/usr/bin/env python3
"""Compare Rust Murcko scaffold SMILES against RDKit on a line-based corpus.

Build `cargo build -p chematic-chem --example scaffold_corpus --release --locked`
first. Results are JSON on stdout. A mismatch can originate in extraction,
serialization, or RDKit parsing; inspect it before drawing conclusions.
"""
import collections
import hashlib
import json
import subprocess
import sys
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold


def main():
    RDLogger.DisableLog("rdApp.*")
    corpus = Path(sys.argv[1])
    inputs = corpus.read_text().splitlines()
    proc = subprocess.run(
        ["target/release/examples/scaffold_corpus"],
        input="\n".join(inputs) + "\n",
        text=True,
        capture_output=True,
        check=True,
    )
    outputs = proc.stdout.splitlines()
    if len(outputs) != len(inputs):
        raise ValueError(f"output count {len(outputs)} != input count {len(inputs)}")
    counts = collections.Counter()
    examples = []
    for line, (smiles, output) in enumerate(zip(inputs, outputs), 1):
        mol = Chem.MolFromSmiles(smiles)
        reference = None
        if mol is None:
            status = "rdkit_input_rejected"
        elif output == "<parse-error>":
            status = "chematic_input_rejected"
        else:
            reference = Chem.MolToSmiles(
                MurckoScaffold.GetScaffoldForMol(mol), isomericSmiles=True
            )
            graph = Chem.MolFromSmiles(output)
            if graph is None:
                status = "chematic_output_rejected"
            else:
                actual = Chem.MolToSmiles(graph, isomericSmiles=True)
                status = "match" if actual == reference else "different"
        counts[status] += 1
        if status != "match" and len(examples) < 40:
            examples.append({
                "line": line, "input": smiles, "output": output,
                "reference": reference, "status": status,
            })
    print(json.dumps({
        "corpus": str(corpus),
        "sha256": hashlib.sha256(corpus.read_bytes()).hexdigest(),
        "rdkit": rdBase.rdkitVersion,
        "counts": dict(counts),
        "examples": examples,
    }, indent=2))


if __name__ == "__main__":
    main()
