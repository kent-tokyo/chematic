#!/usr/bin/env python3
"""Differential check of ``chematic.SaltRemover`` against RDKit's ``SaltRemover``.

For each corpus molecule the script builds salt forms by appending 0-4
counterion/solvent fragments drawn from a fixed pool (and also checks every
multi-fragment corpus row as-is). It compares, with RDKit 2026.09's default
``Salts.txt`` and ``dontRemoveEverything`` off and on:

* the stripped molecule (canonical SMILES of the graph topology; RDKit
  re-sanitizes, chematic does not, so H counts and aromatic flags are ignored);
* the ``StripMolWithDeleted`` pattern list (SMARTS, in order);
* chematic's per-pattern removed-fragment counts against a count derived
  from RDKit by replaying each deleted pattern with ``DeleteSubstructs``.

    python scripts/validation/rdkit_salt_remover_differential.py \
        validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi --limit 3000
"""
from __future__ import annotations

import argparse
import random
from collections import Counter

import chematic
from rdkit import Chem, RDLogger
from rdkit.Chem.SaltRemover import SaltRemover

POOL = [
    "Cl", "[Cl-]", "Br", "[Br-]", "I", "[Na+]", "[K+]", "[Li+]", "[Ca+2]",
    "[Mg+2]", "O", "N", "[NH4+]", "O=[N+]([O-])[O-]", "OP(=O)(O)O",
    "F[P-](F)(F)(F)(F)F", "OS(=O)(=O)O", "CS(=O)(=O)O", "CS(=O)(=O)[O-]",
    "Cc1ccc(S(=O)(=O)O)cc1", "CC(=O)O", "CC(=O)[O-]", "OC(=O)C(F)(F)F",
    "O=C(O)/C=C/C(=O)O", "O=C(O)/C=C\\C(=O)O", "O=C(O)C(=O)O",
    "O=C(O)C(O)C(O)C(=O)O", "C1CCC(NC2CCCCC2)CC1", "CO", "CCO",
]


def topology(mol) -> str:
    mol = Chem.Mol(mol)
    for atom in mol.GetAtoms():
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(0)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        atom.SetNumRadicalElectrons(0)
        atom.SetIsAromatic(False)
    for bond in mol.GetBonds():
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        bond.SetBondDir(Chem.BondDir.NONE)
        if bond.GetBondType() == Chem.BondType.AROMATIC:
            bond.SetBondType(Chem.BondType.ONEANDAHALF)
        bond.SetIsAromatic(False)
    mol.UpdatePropertyCache(False)
    return Chem.MolToSmiles(mol)


def rdkit_counts(mol, deleted, dont_remove_everything: bool) -> list[int]:
    """Fragments removed by each deleted pattern, replaying RDKit's loop."""
    counts = []
    current = mol
    for salt in deleted:
        before = len(Chem.GetMolFrags(current)) if current.GetNumAtoms() else 0
        res = current
        n = res.GetNumAtoms()
        t = Chem.DeleteSubstructs(res, salt, True)
        if not (dont_remove_everything and t.GetNumAtoms() == 0):
            res = t
            while res.GetNumAtoms() and n > res.GetNumAtoms():
                n = res.GetNumAtoms()
                t = Chem.DeleteSubstructs(res, salt, True)
                if dont_remove_everything and t.GetNumAtoms() == 0:
                    break
                res = t
        after = len(Chem.GetMolFrags(res)) if res.GetNumAtoms() else 0
        counts.append(before - after)
        current = res
    return counts


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("corpus")
    parser.add_argument("--limit", type=int, default=3000)
    parser.add_argument("--seed", type=int, default=11)
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    rng = random.Random(args.seed)
    rows = [line.split()[0] for line in open(args.corpus) if line.strip()]
    inputs = [r for r in rows if "." in r]
    for smiles in rng.sample(rows, min(args.limit, len(rows))):
        extra = [rng.choice(POOL) for _ in range(rng.randint(0, 4))]
        parts = [smiles, *extra]
        rng.shuffle(parts)
        inputs.append(".".join(parts))
    # Salt-only inputs exercise dontRemoveEverything.
    for _ in range(200):
        inputs.append(".".join(rng.choice(POOL) for _ in range(rng.randint(1, 4))))

    rd_remover = SaltRemover()
    ch_remover = chematic.SaltRemover()
    stats = Counter()
    mismatches = []
    for text in inputs:
        ref = Chem.MolFromSmiles(text)
        if ref is None:
            stats["rdkit_parse_error"] += 1
            continue
        try:
            mol = chematic.from_smiles(text).apply_aromaticity("rdkit_like")
        except Exception:
            stats["chematic_parse_error"] += 1
            continue
        for keep in (False, True):
            stats["compared"] += 1
            r_mol, r_del = rd_remover.StripMolWithDeleted(ref, dontRemoveEverything=keep)
            c_mol, c_del = ch_remover.strip_mol_with_deleted(mol, keep)
            r_smi = topology(r_mol) if r_mol.GetNumAtoms() else ""
            c_rd = Chem.MolFromSmiles(c_mol.smiles, sanitize=False) if c_mol.atom_count else None
            c_smi = topology(c_rd) if c_rd is not None else ""
            r_pats = [Chem.MolToSmarts(s) for s in r_del]
            c_pats = [Chem.MolToSmarts(Chem.MolFromSmarts(d["smarts"])) for d in c_del]
            r_counts = rdkit_counts(ref, r_del, keep)
            c_counts = [d["count"] for d in c_del]
            ok = r_smi == c_smi and r_pats == c_pats and r_counts == c_counts
            if ok:
                stats["exact"] += 1
                stats["fragments_removed"] += sum(c_counts)
            else:
                stats["mismatch"] += 1
                mismatches.append((text, keep, r_smi, c_smi, r_pats, c_pats, r_counts, c_counts))
    print(f"rdkit {Chem.rdBase.rdkitVersion} chematic {chematic.__version__}")
    for key in sorted(stats):
        print(f"{key}: {stats[key]}")
    for row in mismatches[:20]:
        print("MISMATCH", *row, sep="\n  ")
    return 1 if mismatches else 0


if __name__ == "__main__":
    raise SystemExit(main())
