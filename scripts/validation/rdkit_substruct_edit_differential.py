#!/usr/bin/env python3
"""Differential check of molecule-query matching and substructure edits.

Compares chematic's ``mol_substruct_matches``, ``delete_substructs``,
``replace_substructs`` and ``replace_sidechains`` with RDKit's
``GetSubstructMatches`` (``MolFromSmiles`` queries), ``DeleteSubstructs``,
``ReplaceSubstructs`` and ``ReplaceSidechains`` on a SMILES corpus.

Matches compare the sets of matched atom sets. Edit results are unsanitized
in both engines, so they compare graph topology (elements, isotopes, charges,
bond orders with aromatic bonds as one class); H counts and stereo flags are
ignored. Requires an installed chematic wheel and RDKit.

    python scripts/validation/rdkit_substruct_edit_differential.py \
        scripts/fixtures/chembl_accuracy_corpus_4999.smi --limit 1500
"""
from __future__ import annotations

import argparse
import random

import chematic
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

QUERIES = [
    "c1ccccc1", "C=O", "CO", "N", "C(=O)N", "c1ccncc1", "[N+](=O)[O-]",
    "S(=O)(=O)", "CC", "Cl", "C#N", "OC=O", "C(=O)[O-]", "c1ccc2ccccc2c1",
    "C1CCNCC1", "O=C1CCCN1", "CC(C)C", "F", "C=C", "c1ccoc1", "[13C]", "*",
    "C1CC1", "Br", "P", "S", "c1cc[nH]c1", "C(F)(F)F", "NC(=N)N",
]
EDIT_QUERIES = {"C=O", "Cl", "c1ccccc1", "N", "C(=O)[O-]", "C(=O)N"}


def topology(smiles: str) -> str | None:
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return None
    for atom in mol.GetAtoms():
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(0)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        atom.SetIsAromatic(False)
    for bond in mol.GetBonds():
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        bond.SetBondDir(Chem.BondDir.NONE)
        if bond.GetBondType() == Chem.BondType.AROMATIC:
            bond.SetBondType(Chem.BondType.ONEANDAHALF)
    mol.UpdatePropertyCache(False)
    Chem.FastFindRings(mol)
    return Chem.MolToSmiles(mol)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("corpus")
    parser.add_argument("--limit", type=int, default=1500)
    parser.add_argument("--seed", type=int, default=7)
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    rows = [line.split()[0] for line in open(args.corpus) if line.strip()]
    random.Random(args.seed).shuffle(rows)
    counts = {k: [0, 0] for k in ("match", "delete", "replace", "sidechain")}
    replacement_r = Chem.MolFromSmiles("OS")
    replacement_c = chematic.from_smiles("OS")
    for smiles in rows[: args.limit]:
        ref = Chem.MolFromSmiles(smiles)
        if ref is None:
            continue
        try:
            # RDKit sanitizes on parse; compare against the same aromatic form.
            mol = chematic.from_smiles(smiles).apply_aromaticity("rdkit_like")
        except Exception:
            continue
        if ref.GetNumAtoms() != mol.atom_count:
            continue
        for text in QUERIES:
            rq, cq = Chem.MolFromSmiles(text), chematic.from_smiles(text)
            expected = {frozenset(m) for m in ref.GetSubstructMatches(rq, maxMatches=100000)}
            got = {frozenset(m) for m in chematic.mol_substruct_matches(mol, cq, True, 100000)}
            counts["match"][0] += 1
            counts["match"][1] += expected != got
            if text not in EDIT_QUERIES:
                continue
            pairs = {
                "delete": (
                    [Chem.MolToSmiles(AllChem.DeleteSubstructs(ref, rq))],
                    [chematic.delete_substructs(mol, cq).smiles],
                ),
                "replace": (
                    [Chem.MolToSmiles(x) for x in AllChem.ReplaceSubstructs(
                        ref, rq, replacement_r, replaceAll=text == "Cl")],
                    [x.smiles for x in chematic.replace_substructs(
                        mol, cq, replacement_c, replace_all=text == "Cl")],
                ),
            }
            side_r = AllChem.ReplaceSidechains(ref, rq)
            side_c = chematic.replace_sidechains(mol, cq)
            pairs["sidechain"] = (
                [Chem.MolToSmiles(side_r)] if side_r is not None else [],
                [side_c.smiles] if side_c is not None else [],
            )
            for key, (a, b) in pairs.items():
                counts[key][0] += 1
                counts[key][1] += [topology(x) for x in a] != [topology(x) for x in b]
    for key, (total, mismatched) in counts.items():
        print(f"{key}: {total} comparisons, {mismatched} mismatched")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
