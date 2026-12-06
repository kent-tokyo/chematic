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
import hashlib
import random
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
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
    parser.add_argument("--check", action="store_true", help="fail on skipped molecules, mismatches, or an empty sample")
    args = parser.parse_args()
    if args.limit <= 0:
        parser.error("--limit must be positive")
    RDLogger.DisableLog("rdApp.*")
    corpus = Path(args.corpus).read_bytes()
    rows = [line.split()[0] for line in corpus.decode("utf-8").splitlines() if line.strip()]
    random.Random(args.seed).shuffle(rows)
    pairs = []
    selected = rows[: args.limit]
    skipped_rdkit = skipped_chematic = skipped_atom_count = 0
    for smiles in selected:
        ref = Chem.MolFromSmiles(smiles)
        if ref is None:
            skipped_rdkit += 1
            continue
        try:
            mol = chematic.from_smiles(smiles).apply_aromaticity("rdkit_like")
        except Exception:
            skipped_chematic += 1
            continue
        if ref.GetNumAtoms() == mol.atom_count:
            pairs.append((ref, mol))
        else:
            skipped_atom_count += 1
    if not pairs:
        print("No molecules could be compared")
        return 1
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
    print(f"chematic: {chematic.__version__}, RDKit: {rdBase.rdkitVersion}, "
          f"corpus sha256: {hashlib.sha256(corpus).hexdigest()}, seed: {args.seed}")
    print(f"selected: {len(selected)}, RDKit parse failures: {skipped_rdkit}, "
          f"chematic parse failures: {skipped_chematic}, atom count differences: {skipped_atom_count}")
    print(f"library: {len(LIBRARY_QUERIES)} queries x {len(pairs)} molecules, {lib_bad} mismatched queries")
    print(f"tautomer query: {taut_total} comparisons, {taut_bad} mismatched")
    print(f"imine tautomer query: {imine_total} comparisons, {imine_bad} mismatched")
    print(f"enamine tautomer query: {enamine_total} comparisons, {enamine_bad} mismatched")
    if args.check and (len(selected) != args.limit
                       or skipped_rdkit or skipped_chematic or skipped_atom_count
                       or lib_bad or taut_bad or imine_bad or enamine_bad):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
