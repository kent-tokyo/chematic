#!/usr/bin/env python3
"""Differential check of ``useChirality=True`` molecule-query matching.

Compares chematic's ``mol_substruct_matches(..., use_chirality=True)`` with
RDKit's ``GetSubstructMatches(query, useChirality=True)`` (``MolFromSmiles``
queries). Queries are cut from stereo-bearing corpus molecules: the
radius-1 and radius-2 environment of every tagged atom and stereo double
bond, written as isomeric SMILES, plus

- the enantiomer of each query (every tetrahedral tag inverted),
- the E/Z-flipped query (every ``/`` and ``\\`` swapped), and
- a randomised-atom-order SMILES of each query (query atom order and the
  stored neighbour frames differ from the target's).

Each query is matched against its own source molecule and against random
other stereo-bearing molecules. Matches are compared as *ordered* tuples
with ``uniquify=False``, so symmetric embeddings and query-atom order must
also agree. Requires an installed chematic wheel and RDKit.

    python scripts/validation/rdkit_substruct_chirality_differential.py \\
        scripts/fixtures/chembl_accuracy_corpus_4999.smi --limit 1500
"""
from __future__ import annotations

import argparse
import random

import chematic
from rdkit import Chem, RDLogger


def invert_tags(smiles: str) -> str:
    return smiles.replace("@@", "\0").replace("@", "@@").replace("\0", "@")


def flip_bonds(smiles: str) -> str:
    return smiles.replace("/", "\0").replace("\\", "/").replace("\0", "\\")


def stereo_queries(mol: Chem.Mol, rng: random.Random) -> list[str]:
    seeds: list[list[int]] = []
    for atom in mol.GetAtoms():
        if atom.GetChiralTag() in (
            Chem.ChiralType.CHI_TETRAHEDRAL_CW,
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
        ):
            seeds.append([atom.GetIdx()])
    for bond in mol.GetBonds():
        if bond.GetStereo() > Chem.BondStereo.STEREOANY:
            seeds.append([bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()])
    out = []
    for seed in seeds:
        for radius in (1, 2):
            atoms = set(seed)
            frontier = set(seed)
            for _ in range(radius):
                frontier = {
                    n.GetIdx() for a in frontier for n in mol.GetAtomWithIdx(a).GetNeighbors()
                } - atoms
                atoms |= frontier
            smiles = Chem.MolFragmentToSmiles(mol, sorted(atoms), isomericSmiles=True)
            if "." in smiles:
                continue
            out.append(smiles)
    rng.shuffle(out)
    return out[:3]


def variants(smiles: str) -> list[str]:
    out = [smiles, invert_tags(smiles), flip_bonds(smiles)]
    mol = Chem.MolFromSmiles(smiles)
    if mol is not None:
        out.append(Chem.MolToSmiles(mol, doRandom=True, canonical=False))
    return list(dict.fromkeys(out))


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("corpus")
    parser.add_argument("--limit", type=int, default=1500)
    parser.add_argument("--others", type=int, default=20)
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--show", type=int, default=10)
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    rng = random.Random(args.seed)
    rows = [line.split()[0] for line in open(args.corpus) if line.strip()]
    rng.shuffle(rows)
    targets = []
    for smiles in rows:
        ref = Chem.MolFromSmiles(smiles)
        if ref is None or "@" not in smiles and "/" not in smiles and "\\" not in smiles:
            continue
        try:
            mol = chematic.from_smiles(smiles).apply_aromaticity("rdkit_like")
        except Exception:
            continue
        if ref.GetNumAtoms() != mol.atom_count:
            continue
        targets.append((smiles, ref, mol))
        if len(targets) >= args.limit:
            break
    total = mismatched = nonempty = skipped = 0
    shown = 0
    for k, (smiles, ref, _mol) in enumerate(targets):
        for base in stereo_queries(ref, rng):
            for text in variants(base):
                rq = Chem.MolFromSmiles(text)
                try:
                    cq = chematic.from_smiles(text)
                except Exception:
                    skipped += 1
                    continue
                if rq is None or rq.GetNumAtoms() != cq.atom_count:
                    skipped += 1
                    continue
                pool = [targets[k]] + rng.sample(targets, min(args.others, len(targets)))
                for t_smiles, t_ref, t_mol in pool:
                    expected = sorted(
                        tuple(m)
                        for m in t_ref.GetSubstructMatches(
                            rq, uniquify=False, useChirality=True, maxMatches=100000
                        )
                    )
                    got = sorted(
                        tuple(m)
                        for m in chematic.mol_substruct_matches(
                            t_mol, cq, False, 100000, use_chirality=True
                        )
                    )
                    total += 1
                    nonempty += bool(expected)
                    if expected != got:
                        mismatched += 1
                        if shown < args.show:
                            shown += 1
                            print(f"MISMATCH query={text} target={t_smiles}")
                            print(f"  rdkit={expected[:4]} chematic={got[:4]}")
    print(
        f"chiral match: {total} comparisons ({nonempty} with RDKit matches), "
        f"{mismatched} mismatched, {skipped} queries skipped"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
