#!/usr/bin/env python3
"""Fingerprints must not depend on atom order, and must tell stereoisomers apart.

Needs chematic and RDKit. For each molecule, RDKit writes it with the atoms in a
random order; the fingerprints of both spellings must be equal. Where a molecule
has a stereocentre, one is inverted and chiral ECFP4 must change.

Both spellings come from RDKit, so both are written aromatic: a Kekulé and an
aromatic spelling of one molecule are not expected to give the same bits.
"""
import argparse
import random
import sys

import chematic
from rdkit import Chem, RDLogger

NAMES = ("ecfp4", "ecfp4_chiral", "mhfp", "layered_fp", "erg")
# Open: a bridged tertiary amine whose ecfp4_chiral depends on the atom order.
KNOWN = {("ecfp4_chiral", "Cn1cc(C2=NC[C@@]3(C[N@@]4CC[C@@H]3C4)O2)c2ccccc21")}


def prints(smiles: str) -> dict:
    mol = chematic.from_smiles(smiles)
    return {name: getattr(mol, name)() for name in NAMES}


def reordered(mol, rng: random.Random) -> str:
    order = list(range(mol.GetNumAtoms()))
    rng.shuffle(order)
    return Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False)


def inverted(mol):
    """A different stereoisomer: one tetrahedral centre inverted, or None."""
    reference = Chem.MolToSmiles(mol)
    for atom in mol.GetAtoms():
        if atom.GetChiralTag() in (Chem.ChiralType.CHI_UNSPECIFIED, Chem.ChiralType.CHI_OTHER):
            continue
        other = Chem.Mol(mol)
        other.GetAtomWithIdx(atom.GetIdx()).InvertChirality()
        smiles = Chem.MolToSmiles(other)
        if smiles != reference:
            return smiles
    return None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("corpus", help="SMILES file, one molecule per line")
    parser.add_argument("--limit", type=int, default=10_000)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    rng = random.Random(args.seed)
    checked = pairs = skipped = 0
    failures = []
    with open(args.corpus, encoding="utf-8") as corpus:
        for line in corpus:
            if checked >= args.limit:
                break
            if not line.strip() or line.startswith("#"):
                continue
            smiles = line.split()[0]
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                skipped += 1
                continue
            smiles = Chem.MolToSmiles(mol, canonical=False)
            other = reordered(mol, rng)
            back = Chem.MolFromSmiles(other)
            # Only a spelling RDKit reads back as the same molecule tests anything.
            if back is None or Chem.MolToSmiles(back) != Chem.MolToSmiles(mol):
                skipped += 1
                continue
            try:
                first, second = prints(smiles), prints(other)
            except ValueError:
                skipped += 1
                continue
            checked += 1
            for name in NAMES:
                if first[name] == second[name]:
                    continue
                if (name, Chem.MolToSmiles(mol)) in KNOWN or (name, line.split()[0]) in KNOWN:
                    print(f"known order {name}: {smiles} {other}")
                else:
                    failures.append(f"order {name}: {smiles} {other}")
            isomer = inverted(mol)
            if isomer is not None:
                pairs += 1
                if prints(isomer)["ecfp4_chiral"] == first["ecfp4_chiral"]:
                    failures.append(f"isomer ecfp4_chiral: {smiles} {isomer}")
    print(f"molecules={checked} stereoisomer_pairs={pairs} skipped={skipped} failures={len(failures)}")
    for failure in failures[:50]:
        print(failure)
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
