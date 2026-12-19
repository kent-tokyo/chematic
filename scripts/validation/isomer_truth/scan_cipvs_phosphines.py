#!/usr/bin/env python3
"""Screen generated CIPVS inputs for neutral three-single-bond phosphorus.

This is a broad topology screen, not a stereo assignment. It deliberately does
not require distinct ligands or nondegenerate geometry; atom IDs refer to the
referee's H-folded model, not necessarily the input CTAB's atom order.
"""
import argparse
import json

import runner
from referee import cipvs, model, molfile


def candidate_atoms(mol):
    result = []
    for index, atom in enumerate(mol.atoms):
        neighbors = mol.neighbors(index)
        if (atom.element == "P" and atom.charge == 0 and atom.hcount == 0
                and len(neighbors) == 3 and all(mol.order(index, n) == 1 for n in neighbors)):
            result.append(index)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", help="directory containing the pinned CIPVS files")
    args = parser.parse_args()
    for name, truth, info in cipvs.load(args.suite):
        if truth is None:
            print(json.dumps({"id": name, "outcome": "excluded", "reason": info["excluded"]}), flush=True)
            continue
        generated, _ = runner.make_inputs(name, truth, truth.coords)
        for order, inputs in generated.items():
            if "mol3d" not in inputs:
                print(json.dumps({"id": name, "order": order, "outcome": "excluded_input"}), flush=True)
                continue
            mol = model.fold_hydrogens(molfile.parse(inputs["mol3d"]))
            print(json.dumps({"id": name, "order": order, "phosphorus": candidate_atoms(mol)}), flush=True)


if __name__ == "__main__":
    main()
