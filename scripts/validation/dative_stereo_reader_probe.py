#!/usr/bin/env python3
"""Compare V3000 readers on six previously exposed development inputs."""
import argparse
import hashlib
import importlib
import json
from pathlib import Path

import chematic
import rdkit
from rdkit import Chem

ROWS = [
    (1786, "O=C(O)->[C@H](CC#[C][Sn]1=[CH]C=CC=[C]1F)NCP(=O)(O)O"),
    (2133, "O[C@@H]1CCC2CN3CCc4cc5c(cc4[C@@H]3C[C@H]2(->[Zn])C1)OCO5"),
    (2270, "Br.NC->[C@@H](O)C[O](N)->[Pt]"),
    (2285, "CC1O[C@@H](O->[C@H]2C[C@](O)(CO)Cc3c(O)c4c(c(O)c32)C(=O)c2ccccc2C4=O)C[C@@H](O)[C@@H]1N=[N+]=[N-]"),
    (2289, "O=C(O)[C@@H]1(->[SnH])C[C@@H](/C=C/CP(=O)(O)O)CCN1"),
    (2851, "CO[C@H]1CCOP(=O)(N->1)N(CCCl)CCCl"),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    results = []
    for row, smiles in ROWS:
        entry = {"row": row, "input": smiles}
        try:
            expected = Chem.MolFromSmiles(smiles)
            if expected is None:
                raise ValueError("RDKit did not parse input")
            source = chematic.from_smiles(smiles)
            block = source.rdkit_mol_block_2d()
            chem_readback = chematic.from_mol_v3000(block)
            chem_rdkit = Chem.MolFromSmiles(chem_readback.rdkit_smiles)
            rdkit_readback = Chem.MolFromMolBlock(block)
            if chem_rdkit is None or rdkit_readback is None:
                raise ValueError("readback could not be parsed")
            entry.update({"input_canonical": Chem.MolToSmiles(expected),
                          "chematic_readback": Chem.MolToSmiles(chem_rdkit),
                          "rdkit_readback": Chem.MolToSmiles(rdkit_readback),
                          "block_sha256": hashlib.sha256(block.encode()).hexdigest()})
        except Exception as exc:
            entry["error"] = f"{type(exc).__name__}: {exc}"
        results.append(entry)
    extension = Path(importlib.import_module("chematic.chematic").__file__)
    output = {"versions": {"chematic": chematic.__version__, "rdkit": rdkit.__version__},
              "native_extension_sha256": hashlib.sha256(extension.read_bytes()).hexdigest(),
              "rows": results}
    args.output.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    if any("error" in row for row in results):
        raise SystemExit("one or more rows could not be evaluated")


if __name__ == "__main__":
    main()
