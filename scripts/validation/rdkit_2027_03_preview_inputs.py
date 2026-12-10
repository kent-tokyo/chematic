#!/usr/bin/env python3
"""Generate the RDKit 2027.03 preview input sets (deterministic).

Inputs are derived from repository corpora with RDKit 2026.09.3:

* ``sulfonium``: every three-coordinate S/Se center that RDKit's
  ``isAtomPotentialTetrahedralChalcogenCenter`` accepts, written with each
  tetrahedral tag, plus S-/Se-methylated thiophenes and selenophenes
  (aromatic sp2 onium centers, RDKit PR 9950).
* ``wiggly``: V2000 records with one wiggly (stereo 4) single bond starting
  at a tetrahedral center, at a neighbour of a defined center, or next to a
  double bond (RDKit PR 9637).

Usage: rdkit_2027_03_preview_inputs.py CORPUS.smi OUTDIR
"""

from __future__ import annotations

import sys
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")


def chalcogen_center(atom: Chem.Atom) -> bool:
    ev = atom.GetValence(Chem.ValenceType.EXPLICIT)
    return (
        atom.GetAtomicNum() in (16, 34)
        and atom.GetDegree() == 3
        and atom.GetTotalNumHs() == 0
        and (ev == 4 or (ev == 3 and atom.GetFormalCharge() == 1))
    )


def tagged(mol: Chem.Mol, idx: int, tag) -> str:
    rw = Chem.RWMol(mol)
    rw.GetAtomWithIdx(idx).SetChiralTag(tag)
    return Chem.MolToSmiles(rw, canonical=False)


def onium(mol: Chem.Mol, idx: int) -> Chem.Mol:
    rw = Chem.RWMol(mol)
    c = rw.AddAtom(Chem.Atom(6))
    rw.AddBond(idx, c, Chem.BondType.SINGLE)
    rw.GetAtomWithIdx(idx).SetFormalCharge(1)
    rw.GetAtomWithIdx(idx).SetNoImplicit(True)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


def sulfonium_rows(smiles: list[str]) -> list[str]:
    rows: list[str] = []
    seen: set[str] = set()
    tags = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    for smi in smiles:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        variants = [mol]
        for atom in mol.GetAtoms():
            if (
                atom.GetAtomicNum() in (16, 34)
                and atom.GetIsAromatic()
                and atom.GetDegree() == 2
                and atom.GetFormalCharge() == 0
            ):
                try:
                    variants.append(onium(mol, atom.GetIdx()))
                except Exception:
                    pass
        for variant in variants:
            for atom in variant.GetAtoms():
                if not chalcogen_center(atom):
                    continue
                for tag in tags:
                    out = tagged(variant, atom.GetIdx(), tag)
                    if out not in seen:
                        seen.add(out)
                        rows.append(out)
    return rows


def wiggly_records(smiles: list[str], limit: int) -> list[str]:
    blocks: list[str] = []
    for n, smi in enumerate(smiles):
        if len(blocks) >= limit:
            break
        mol = Chem.MolFromSmiles(smi)
        if mol is None or mol.GetNumAtoms() > 60:
            continue
        centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
        if not centers:
            continue
        AllChem.Compute2DCoords(mol)
        center = centers[n % len(centers)][0]
        atom = mol.GetAtomWithIdx(center)
        bonds = [b for b in atom.GetBonds() if b.GetBondType() == Chem.BondType.SINGLE]
        if not bonds:
            continue
        kind = n % 3
        if kind == 0:
            # Wiggly bond at the center itself: configuration explicitly unknown.
            bond = bonds[0]
            narrow = center
        elif kind == 1:
            # Wiggly bond starting at a neighbour of a defined center.
            bond = bonds[-1]
            narrow = bond.GetOtherAtomIdx(center)
        else:
            dbl = [
                b
                for b in mol.GetBonds()
                if b.GetBondType() == Chem.BondType.DOUBLE and not b.IsInRing()
            ]
            if not dbl:
                bond = bonds[0]
                narrow = center
            else:
                d = dbl[0]
                singles = [
                    b
                    for b in d.GetBeginAtom().GetBonds()
                    if b.GetBondType() == Chem.BondType.SINGLE
                ]
                if not singles:
                    continue
                bond = singles[0]
                narrow = d.GetBeginAtomIdx()
        block = Chem.MolToMolBlock(mol)
        lines = block.split("\n")
        natoms = mol.GetNumAtoms()
        line_no = 4 + natoms + bond.GetIdx()
        line = lines[line_no]
        a1, a2 = int(line[0:3]), int(line[3:6])
        begin, end = narrow + 1, bond.GetOtherAtomIdx(narrow) + 1
        assert {a1, a2} == {begin, end}
        lines[line_no] = f"{begin:>3}{end:>3}{line[6:9]}  4" + line[12:]
        # Other wedges stay as RDKit 2026.09.3 drew them.
        blocks.append("\n".join(lines).rstrip("\n") + "\n$$$$\n")
    return blocks


def main() -> None:
    corpus, outdir = Path(sys.argv[1]), Path(sys.argv[2])
    outdir.mkdir(parents=True, exist_ok=True)
    smiles = [l.split()[0] for l in corpus.read_text().splitlines() if l.strip()]
    rows = sulfonium_rows(smiles)
    (outdir / "sulfonium.smi").write_text("".join(r + "\n" for r in rows))
    blocks = wiggly_records(smiles, 1500)
    (outdir / "wiggly.sdf").write_text("".join(blocks))
    print(f"sulfonium rows={len(rows)} wiggly records={len(blocks)}")


if __name__ == "__main__":
    main()
