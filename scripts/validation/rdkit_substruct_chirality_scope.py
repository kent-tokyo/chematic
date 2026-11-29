#!/usr/bin/env python3
"""Scoped differential check of ``useChirality=True`` molecule-query matching.

Extends ``rdkit_substruct_chirality_differential.py`` with categories that
the corpus cut does not stress on its own, and reports false positives and
false negatives separately. Each comparison matches one query against one
target in chematic (``mol_substruct_matches(..., use_chirality=True)``) and
RDKit 2026.09.x (``GetSubstructMatches(query, useChirality=True)``), with
``uniquify=False`` so ordered embeddings must agree.

Categories:

``symmetric``
    Molecules with symmetry-equivalent stereo (meso, C2, ring cis/trans,
    pseudo-asymmetric ring centres), curated plus corpus molecules with tied
    canonical ranks among stereo atoms. Every stereo-isomer of each molecule
    is matched against every other.
``partial``
    Corpus queries where a random subset of stereo marks is removed (part of
    the query specified, part left open).
``unspecified``
    Fully specified queries against targets with all or part of their
    stereo removed, and stereo-free queries against specified targets.
``ez``
    Queries cut around double bonds only (radius 1-3), with each end flipped
    separately, plus curated imines, oximes, azo, conjugated dienes and
    medium-ring double bonds.
``permutation``
    Both the query and the target written in random atom order (the target's
    atom numbering differs from the corpus SMILES).
``heteroatom``
    Curated S, P, N+, Si and implicit-H stereocentres.
``tautomer``
    ``TautomerQuery`` with ``use_chirality=True`` against RDKit
    ``rdTautomerQuery.TautomerQuery.GetSubstructMatches(target, params)``
    (unique matches, sorted; stereo on tautomerically labile atoms/bonds is
    ignored by both). Comparisons where the two enumerators' tautomer sets
    already differ without chirality are skipped, so only the stereo step is
    tested.

A false positive (FP) is an embedding chematic reports that RDKit does not; a
false negative (FN) is the reverse. ``hit FP``/``hit FN`` count comparisons
where one side reports no match at all. Requires an installed chematic wheel
and RDKit.

    python scripts/validation/rdkit_substruct_chirality_scope.py \\
        scripts/fixtures/chembl_accuracy_corpus_4999.smi --limit 600
"""
from __future__ import annotations

import argparse
import random
from collections import defaultdict

import chematic
from rdkit import Chem, RDLogger
from rdkit.Chem import rdTautomerQuery
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)

CHIRAL_TAGS = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)

SYMMETRIC = [
    "O[C@@H](C(=O)O)[C@H](O)C(=O)O",  # meso-tartaric acid
    "O[C@@H](C(=O)O)[C@@H](O)C(=O)O",  # L-tartaric acid
    "C[C@@H]1CCCC[C@H]1C",
    "C[C@@H]1CC[C@H](C)CC1",  # 1,4-cis (pseudo-asymmetric ring centres)
    "C[C@@H]1CC[C@@H](C)CC1",
    "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",  # myo-inositol
    "C[C@H](O)[C@@H](C)O",
    "C[C@H](O)[C@H](C)O",
    "C[C@@H]1C[C@H]1C",
    "C[C@@H]1C[C@@H]1C",
    "O[C@H]1CC[C@@H](O)CC1",
    "F[C@H]1[C@@H](F)[C@H](F)[C@@H]1F",
    "OC[C@H](O)[C@@H](O)[C@H](O)CO",  # ribitol-like
    "C/C=C/C=C/C",
    "C/C=C\\C=C/C",
    "N[C@@H](C)C(=O)N[C@H](C)C(=O)O",
    "C[C@H]1C[C@@H](C)C[C@H](C)C1",
    "C1C[C@H]2CC[C@@H]1C2",
]

EZ = [
    "C/C=N/O",
    "C/C(C)=N\\O",
    "C/N=N/C",
    "c1ccccc1/N=N/c1ccccc1",
    "C/C=C/C(=O)O",
    "C/C=C(\\C)C(=O)O",
    "F/C=C/C=C/Cl",
    "F/C=C\\C=C/Cl",
    "C1CCC/C=C/CC1",
    "C1CCC/C=C\\CC1",
    "C/C=C/c1ccccc1",
    "CC/C(C)=C(/CC)C",
    "Cl/C(F)=C(\\Br)I",
    "C/C=N/N=C/C",
    "OC(=O)/C=C/C(=O)O",
    "OC(=O)/C=C\\C(=O)O",
]

HETERO = [
    "C[S@](=O)CC",
    "C[S@@](=O)c1ccccc1",
    "C[S@+]([O-])CC",
    "C[P@](=O)(O)CC",
    "C[P@@](CC)c1ccccc1",
    "C[N@+](CC)(CCC)c1ccccc1",
    "C[Si@](F)(Cl)CC",
    "[C@H](F)(Cl)Br",
    "F[C@H](Cl)Br",
    "N[C@@H](C)C(=O)O",
    "C[C@@]1(O)CCCCC1=O",
    "O=C1CC[C@@H](C)[C@H](O)C1",
]


def tagged_atoms(mol: Chem.Mol) -> list[int]:
    return [a.GetIdx() for a in mol.GetAtoms() if a.GetChiralTag() in CHIRAL_TAGS]


def stereo_bonds(mol: Chem.Mol) -> list[int]:
    return [b.GetIdx() for b in mol.GetBonds() if b.GetStereo() > Chem.BondStereo.STEREOANY]


def smi(mol: Chem.Mol, random_order: bool = False) -> str:
    return Chem.MolToSmiles(mol, doRandom=random_order, canonical=not random_order)


def stereoisomers(mol: Chem.Mol, cap: int = 16) -> list[str]:
    """Every combination of the molecule's tetrahedral and E/Z marks (capped)."""
    opts = StereoEnumerationOptions(onlyUnassigned=False, maxIsomers=cap, unique=True)
    out = [smi(m) for m in EnumerateStereoisomers(Chem.Mol(mol), options=opts)]
    return list(dict.fromkeys([smi(mol)] + out))


def strip(mol: Chem.Mol, rng: random.Random, fraction: float) -> str:
    """Remove each stereo mark with probability ``fraction``."""
    m = Chem.Mol(mol)
    for idx in tagged_atoms(m):
        if rng.random() < fraction:
            m.GetAtomWithIdx(idx).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for idx in stereo_bonds(m):
        if rng.random() < fraction:
            b = m.GetBondWithIdx(idx)
            b.SetStereo(Chem.BondStereo.STEREONONE)
    for b in m.GetBonds():
        if b.GetBondDir() != Chem.BondDir.NONE:
            b.SetBondDir(Chem.BondDir.NONE)
    return smi(m)


def environments(mol: Chem.Mol, seeds: list[list[int]], radii: tuple[int, ...]) -> list[str]:
    out = []
    for seed in seeds:
        for radius in radii:
            atoms = set(seed)
            frontier = set(seed)
            for _ in range(radius):
                frontier = {
                    n.GetIdx() for a in frontier for n in mol.GetAtomWithIdx(a).GetNeighbors()
                } - atoms
                atoms |= frontier
            text = Chem.MolFragmentToSmiles(mol, sorted(atoms), isomericSmiles=True)
            if "." not in text:
                out.append(text)
    return list(dict.fromkeys(out))


def flip_one_end(text: str, rng: random.Random) -> str:
    """Swap one directional bond mark: inverts exactly one E/Z bond side."""
    positions = [i for i, c in enumerate(text) if c in "/\\"]
    if not positions:
        return text
    i = rng.choice(positions)
    return text[:i] + ("\\" if text[i] == "/" else "/") + text[i + 1 :]


class Tally:
    def __init__(self) -> None:
        self.rows: dict[str, list[int]] = defaultdict(lambda: [0] * 6)
        self.examples: dict[str, list[str]] = defaultdict(list)

    def add(self, cat: str, query: str, target: str, expected, got, show: int) -> None:
        row = self.rows[cat]
        exp, out = set(expected), set(got)
        row[0] += 1
        row[1] += bool(exp)
        row[2] += len(out - exp)
        row[3] += len(exp - out)
        row[4] += bool(out) and not exp
        row[5] += bool(exp) and not out
        if exp != out and len(self.examples[cat]) < show:
            self.examples[cat].append(
                f"{cat}: query={query} target={target}\n"
                f"  rdkit={sorted(exp)[:3]} chematic={sorted(out)[:3]}"
            )

    def report(self) -> None:
        for lines in self.examples.values():
            for line in lines:
                print("MISMATCH", line)
        print()
        print("| Category | Comparisons | With RDKit matches | FP embeddings | FN embeddings | Hit FP | Hit FN |")
        print("|---|---:|---:|---:|---:|---:|---:|")
        total = [0] * 6
        for cat, row in self.rows.items():
            total = [a + b for a, b in zip(total, row)]
            print(f"| {cat} | " + " | ".join(f"{v:,}" for v in row) + " |")
        print("| **total** | " + " | ".join(f"**{v:,}**" for v in total) + " |")


def chematic_target(text: str):
    try:
        return chematic.from_smiles(text).apply_aromaticity("rdkit_like")
    except Exception:
        return None


def compare(tally: Tally, cat: str, query: str, target: str, show: int) -> None:
    rq, rt = Chem.MolFromSmiles(query), Chem.MolFromSmiles(target)
    try:
        cq = chematic.from_smiles(query)
    except Exception:
        return
    ct = chematic_target(target)
    if rq is None or rt is None or ct is None:
        return
    if rq.GetNumAtoms() != cq.atom_count or rt.GetNumAtoms() != ct.atom_count:
        return
    expected = [
        tuple(m)
        for m in rt.GetSubstructMatches(rq, uniquify=False, useChirality=True, maxMatches=100000)
    ]
    got = [
        tuple(m)
        for m in chematic.mol_substruct_matches(ct, cq, False, 100000, use_chirality=True)
    ]
    tally.add(cat, query, target, expected, got, show)


def compare_tautomer(tally: Tally, query: str, target: str, show: int) -> None:
    rq, rt = Chem.MolFromSmiles(query), Chem.MolFromSmiles(target)
    try:
        cq = chematic.from_smiles(query)
    except Exception:
        return
    ct = chematic_target(target)
    if rq is None or rt is None or ct is None or rq.GetNumAtoms() != cq.atom_count:
        return
    try:
        rtq = rdTautomerQuery.TautomerQuery(rq)
    except Exception:
        return
    ctq = chematic.TautomerQuery(cq)
    params = Chem.SubstructMatchParameters()
    params.maxMatches = 100000
    plain_r = {tuple(sorted(m)) for m in rtq.GetSubstructMatches(rt, params)}
    plain_c = {tuple(sorted(m)) for m in ctq.substruct_matches(ct, 100000)}
    if plain_r != plain_c:
        return  # enumerator difference, not a stereo one
    params.useChirality = True
    expected = [tuple(sorted(m)) for m in rtq.GetSubstructMatches(rt, params)]
    got = [
        tuple(sorted(m)) for m in ctq.substruct_matches(ct, 100000, use_chirality=True)
    ]
    tally.add("tautomer", query, target, expected, got, show)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("corpus")
    parser.add_argument("--limit", type=int, default=600)
    parser.add_argument("--others", type=int, default=8)
    parser.add_argument("--seed", type=int, default=11)
    parser.add_argument("--show", type=int, default=5)
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    rng = random.Random(args.seed)
    rows = [line.split()[0] for line in open(args.corpus) if line.strip()]
    rng.shuffle(rows)
    targets: list[tuple[str, Chem.Mol]] = []
    for text in rows:
        ref = Chem.MolFromSmiles(text)
        if ref is None or not (tagged_atoms(ref) or stereo_bonds(ref)):
            continue
        ct = chematic_target(text)
        if ct is None or ct.atom_count != ref.GetNumAtoms():
            continue
        targets.append((text, ref))
        if len(targets) >= args.limit:
            break
    tally = Tally()

    def pool(own: str) -> list[str]:
        return [own] + [t for t, _ in rng.sample(targets, min(args.others, len(targets)))]

    # symmetric: curated + corpus molecules with tied ranks among stereo atoms
    symmetric = list(SYMMETRIC)
    for text, ref in targets:
        ranks = list(Chem.CanonicalRankAtoms(ref, breakTies=False))
        stereo_ranks = [ranks[i] for i in tagged_atoms(ref)]
        if len(stereo_ranks) != len(set(stereo_ranks)):
            symmetric.append(text)
    for text in symmetric:
        mol = Chem.MolFromSmiles(text)
        if mol is None:
            continue
        isomers = stereoisomers(mol)
        envs = environments(mol, [[a] for a in tagged_atoms(mol)], (1, 2))[:4]
        for q in isomers + envs:
            for t in isomers:
                compare(tally, "symmetric", q, t, args.show)

    for text, ref in targets:
        seeds = [[a] for a in tagged_atoms(ref)] + [
            [ref.GetBondWithIdx(b).GetBeginAtomIdx(), ref.GetBondWithIdx(b).GetEndAtomIdx()]
            for b in stereo_bonds(ref)
        ]
        envs = environments(ref, seeds, (1, 2))
        rng.shuffle(envs)
        envs = envs[:3]
        # partial: drop part of the query's stereo
        for q in envs + [text]:
            qm = Chem.MolFromSmiles(q)
            if qm is None:
                continue
            for _ in range(2):
                for t in pool(text):
                    compare(tally, "partial", strip(qm, rng, 0.5), t, args.show)
        # unspecified: stereo removed from the target, or from the query
        for q in envs:
            for frac in (1.0, 0.5):
                compare(tally, "unspecified", q, strip(ref, rng, frac), args.show)
            qm = Chem.MolFromSmiles(q)
            if qm is not None:
                compare(tally, "unspecified", strip(qm, rng, 1.0), text, args.show)
        # ez: environments of stereo double bonds only, one end flipped
        bond_seeds = [s for s in seeds if len(s) == 2]
        for q in environments(ref, bond_seeds, (1, 2, 3))[:3]:
            for v in dict.fromkeys([q, flip_one_end(q, rng)]):
                for t in pool(text):
                    compare(tally, "ez", v, t, args.show)
        # permutation: random atom order on both sides
        for q in envs:
            qm = Chem.MolFromSmiles(q)
            if qm is None:
                continue
            for _ in range(2):
                compare(tally, "permutation", smi(qm, True), smi(ref, True), args.show)
        # tautomer: TautomerQuery stereo step
        for q in envs[:2]:
            for t in pool(text)[:3]:
                compare_tautomer(tally, q, t, args.show)

    for curated, cat in ((EZ, "ez"), (HETERO, "heteroatom")):
        for text in curated:
            mol = Chem.MolFromSmiles(text)
            if mol is None:
                continue
            isomers = stereoisomers(mol)
            for q in isomers + [strip(mol, rng, 1.0)]:
                for t in isomers + [smi(Chem.MolFromSmiles(i), True) for i in isomers]:
                    compare(tally, cat, q, t, args.show)
    for text in SYMMETRIC + HETERO:
        mol = Chem.MolFromSmiles(text)
        if mol is None:
            continue
        for q in stereoisomers(mol):
            for t in stereoisomers(mol):
                compare_tautomer(tally, q, t, args.show)

    tally.report()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
