#!/usr/bin/env python3
"""Differential check of SubstructLibrary and TautomerQuery against RDKit.

Library: for each molecule query, compares RDKit
``rdSubstructLibrary.SubstructLibrary.GetMatches`` with chematic
``SubstructLibrary.get_matches`` and with a brute-force
``has_mol_substruct`` scan (which would expose a fingerprint-screen false
negative). TautomerQuery: compares the sets of matched atom sets of
``rdTautomerQuery.TautomerQuery.GetSubstructMatches`` and
``chematic.TautomerQuery.substruct_matches``. Requires chematic and RDKit.

    python scripts/validation/rdkit_substruct_library_differential.py \
        scripts/fixtures/chembl_accuracy_corpus_4999.smi --limit 3000
"""
from __future__ import annotations

import argparse
import random

import chematic
from rdkit import Chem, RDLogger
from rdkit.Chem import rdSubstructLibrary, rdTautomerQuery

LIBRARY_QUERIES = [
    "c1ccccc1", "C=O", "CO", "N", "C(=O)N", "c1ccncc1", "[N+](=O)[O-]", "CC",
    "Cl", "C#N", "OC=O", "C(=O)[O-]", "c1ccc2ccccc2c1", "C1CCNCC1", "O=C1CCCN1",
    "CC(C)C", "F", "C=C", "c1ccoc1", "C1CC1", "Br", "S", "c1cc[nH]c1",
    "C(F)(F)F", "NC(=N)N", "O=C(O)c1ccccc1", "c1ccc2[nH]ccc2c1", "CN(C)C",
    "OCCO", "S(=O)(=O)N",
]
TAUTOMER_QUERIES = [
    "Oc1ccccn1", "O=C1CCCC1", "CC(=O)CC(C)=O", "Oc1ncccc1", "c1ccc2[nH]ncc2c1",
    "NC(=O)c1ccccc1", "O=c1cc[nH]cc1", "C(=O)N", "OC=C", "c1nc[nH]n1",
    "Oc1ccccc1", "CC=NO", "O=C1NC(=O)CC1", "Nc1ncccn1", "O=c1[nH]cnc2[nH]cnc12",
]
# Oxime and imine queries for the imine/enamine H shift (reported separately).
IMINE_QUERIES = [
    "CC(C)=NO", "C1CCC(=NO)CC1", "ON=Cc1ccccc1", "CC(=O)C=NO", "CC(=NO)N",
    "CC=NC", "CC=N", "C=CN", "CC=NN", "O=[N+]([O-])C=C",
]
# Enamine queries for the reverse shift (N-H onto carbon), including the
# threonine fragment whose N-methyl enamine RDKit never turns into an imine.
ENAMINE_QUERIES = [
    "CNC=C", "CNC(C)=C", "CC(C)NC(C)=CC", "C=CNc1ccccc1", "C1=CNCC1",
    "CN[C@H](C(=O)N)[C@@H](C)O",
]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("corpus")
    parser.add_argument("--limit", type=int, default=3000)
    parser.add_argument("--seed", type=int, default=7)
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    rows = [line.split()[0] for line in open(args.corpus) if line.strip()]
    random.Random(args.seed).shuffle(rows)
    pairs = []
    for smiles in rows[: args.limit]:
        ref = Chem.MolFromSmiles(smiles)
        if ref is None:
            continue
        try:
            mol = chematic.from_smiles(smiles).apply_aromaticity("rdkit_like")
        except Exception:
            continue
        if ref.GetNumAtoms() == mol.atom_count:
            pairs.append((ref, mol))
    ref_lib = rdSubstructLibrary.SubstructLibrary()
    for ref, _ in pairs:
        ref_lib.AddMol(ref)
    lib = chematic.SubstructLibrary([mol for _, mol in pairs])
    lib_bad = 0
    for text in LIBRARY_QUERIES:
        query = chematic.from_smiles(text)
        expected = sorted(ref_lib.GetMatches(Chem.MolFromSmiles(text), maxResults=10**6))
        got = lib.get_matches(query)
        brute = [i for i, (_, mol) in enumerate(pairs) if chematic.has_mol_substruct(mol, query)]
        lib_bad += expected != got or got != brute
    def tautomer_lane(queries):
        total = bad = 0
        for text in queries:
            ref_q = rdTautomerQuery.TautomerQuery(Chem.MolFromSmiles(text))
            query = chematic.TautomerQuery(chematic.from_smiles(text))
            for ref, mol in pairs:
                total += 1
                expected = {frozenset(m) for m in ref_q.GetSubstructMatches(ref)}
                if expected != {frozenset(m) for m in query.substruct_matches(mol)}:
                    bad += 1
                    print(f"  mismatch: query {text} target {Chem.MolToSmiles(ref)}")
        return total, bad

    taut_total, taut_bad = tautomer_lane(TAUTOMER_QUERIES)
    imine_total, imine_bad = tautomer_lane(IMINE_QUERIES)
    enamine_total, enamine_bad = tautomer_lane(ENAMINE_QUERIES)
    print(f"library: {len(LIBRARY_QUERIES)} queries x {len(pairs)} molecules, {lib_bad} mismatched queries")
    print(f"tautomer query: {taut_total} comparisons, {taut_bad} mismatched")
    print(f"imine tautomer query: {imine_total} comparisons, {imine_bad} mismatched")
    print(f"enamine tautomer query: {enamine_total} comparisons, {enamine_bad} mismatched")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
