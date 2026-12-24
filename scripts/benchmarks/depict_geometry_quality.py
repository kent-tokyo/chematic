#!/usr/bin/env python3
"""2D drawing geometry and E/Z read-back: chematic against RDKit and CoordGen.

A drawing is *clean* when no unbonded atoms are closer than 0.45 bond lengths,
no atom is within 0.3 of a bond it is not on, no bonds cross, the bond-length
coefficient of variation is below 0.15 and the mean ring-angle error of rings
of at most eight atoms is below 10 degrees. These criteria follow a
third-party evaluation whose script was not published.

E/Z is read back from each engine's coordinates with RDKit's
``DetectBondStereochemistry``.

    python3 scripts/benchmarks/depict_geometry_quality.py OUTPUT.json
"""

from __future__ import annotations

import collections
import json
import sys
from pathlib import Path

import chematic
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdDepictor, rdMolDescriptors
from rdkit.Geometry import Point3D

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"

RINGS = """C1C2CC3CC1CC(C2)C3
C12C3C4C1C5C2C3C45
C1CN2CCC1CC2
C1CC2CCC1C2
C1CC2CCC1CC2
C1CC2CC1C=C2
CC1(C)C2CCC1(C)C(=O)C2
CN1C2CCC1CC(C2)O
CN1C2CCC1CC(C2)OC(=O)C(CO)c1ccccc1
C1CC2(C1)CCC2
C1CCC2(CC1)CCCCC2
C1CCC2(C1)OCCO2
O=C1NC(=O)C2(N1)CCCCC2
C1CC2CCC1N2
C1C2CNCC1c1ccccc12
C1CN2CCN1CC2
C1N2CN3CN1CN(C2)C3
C1CC2CC3CCC2C1C3
C1CC2CCC3CCC1C23
CC12CCC(CC1)C(C)(C)O2
C1CC2CCC(C1)CCC2
C1CC2CCCC(C1)C2
C1CC2(CC1)CC1CCC2C1
OC12CC3CC(CC(C3)C1)C2
C1CC2CC1CC2C(=O)O
C1CC12CCNCC2
C1CC2(CCN1)c1ccccc1NC2=O
CN1CCC23C4Oc5c2c(CC1C3C=CC4O)ccc5O
CC12CCC3C(CCC4=CC(=O)CCC34C)C1CCC2O
C1CC2C3CCC(C3)C2C1
C1C2CC3C1C3C2
C12CC1CC2
C1CC2CN(C1)CC2
N12CCC(CC1)C(C2)OC(=O)c1ccccc1
C1OC2COC1C2
C1CC23CCC(CC2)CC3C1
C1CC2CCC1(C2)c1ccccc1
O1C2CC3CC1CC(C2)O3
C1CC2CC(C1)C1CCCC2C1
C1CCC23CCCC2(C1)CCC3""".split()  # noqa: SIM905


def ez_synthetic() -> list[str]:
    """Acyclic and macrocyclic C=C, C=N and N=N double bonds with marks."""
    heads = [
        "C",
        "CC",
        "c1ccccc1",
        "CC(C)",
        "C1CCCCC1",
        "OC",
        "OC(=O)",
        "ClC",
        "FC(F)(F)",
    ]
    tails = [
        "C",
        "CC",
        "c1ccccc1",
        "C(C)C",
        "C1CCCCC1",
        "CO",
        "C(=O)O",
        "CCl",
        "C(F)(F)F",
    ]
    out = []
    for head in heads:
        for tail in tails:
            for mark in ("/", "\\"):
                out += [
                    f"{head}/C=C{mark}{tail}",
                    f"{head}/C=N{mark}{tail}",
                    f"{head}/N=N{mark}{tail}",
                ]
                out += [f"{head}/C(C)=C{mark}{tail}", f"{head}/C(C)=N{mark}O{tail}"]
    for size in range(8, 24):
        for mark in ("/", "\\"):
            for k in (0, 2, 5):
                for p, q in (("C", "C"), ("C", "N"), ("N", "N")):
                    out.append(
                        "C1" + "C" * k + f"/{p}={q}{mark}" + "C" * (size - k - 4) + "C1"
                    )
                out.append(
                    "O=C1" + "C" * k + "/C=C" + mark + "C" * (size - k - 5) + "O1"
                )
                if size > 12:
                    out.append(
                        "C1"
                        + "C" * k
                        + "/C=C"
                        + mark
                        + "CC/C=C\\"
                        + "C" * (size - k - 9)
                        + "C1"
                    )
    return out


def chematic_xy(smiles: str) -> np.ndarray:
    atoms = chematic.from_smiles(smiles).depict_data()["atoms"]
    # depict_data uses screen coordinates (y down).
    return np.array([(a["x"], -a["y"]) for a in atoms])


def rdkit_xy(mol: Chem.Mol, coordgen: bool) -> np.ndarray:
    copy = Chem.Mol(mol)
    rdDepictor.SetPreferCoordGen(coordgen)
    rdDepictor.Compute2DCoords(copy)
    return copy.GetConformer().GetPositions()[:, :2]


def defects(mol: Chem.Mol, xy: np.ndarray) -> set[str]:
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    if not bonds:
        return set()
    lengths = np.array([np.hypot(*(xy[a] - xy[b])) for a, b in bonds])
    scale = np.median(lengths)
    xy, lengths = xy / scale, lengths / scale
    found: set[str] = set()
    bonded = {frozenset(b) for b in bonds}
    distance = np.hypot(
        xy[:, None, 0] - xy[None, :, 0], xy[:, None, 1] - xy[None, :, 1]
    )
    for i, j in zip(*np.tril_indices(len(xy), -1)):
        if distance[i, j] < 0.45 and frozenset((int(i), int(j))) not in bonded:
            found.add("atom_clash")

    def cross(o, p, q):
        return (p[0] - o[0]) * (q[1] - o[1]) - (p[1] - o[1]) * (q[0] - o[0])

    for index, (a, b) in enumerate(bonds):
        direction = xy[b] - xy[a]
        for k in range(len(xy)):
            if k not in (a, b):
                t = np.dot(xy[k] - xy[a], direction) / max(
                    np.dot(direction, direction), 1e-9
                )
                if np.hypot(*(xy[a] + np.clip(t, 0, 1) * direction - xy[k])) < 0.3:
                    found.add("atom_on_bond")
        for c, d in bonds[:index]:
            if (
                len({a, b, c, d}) == 4
                and cross(xy[a], xy[b], xy[c]) * cross(xy[a], xy[b], xy[d]) < 0
                and cross(xy[c], xy[d], xy[a]) * cross(xy[c], xy[d], xy[b]) < 0
            ):
                found.add("crossing")
    if lengths.std() / lengths.mean() >= 0.15:
        found.add("bond_length")
    errors = []
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) <= 8:
            for i, atom in enumerate(ring):
                u, v = (
                    xy[ring[i - 1]] - xy[atom],
                    xy[ring[(i + 1) % len(ring)]] - xy[atom],
                )
                cosine = np.dot(u, v) / max(np.hypot(*u) * np.hypot(*v), 1e-9)
                angle = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
                errors.append(abs(angle - 180 * (1 - 2 / len(ring))))
    if errors and np.mean(errors) >= 10:
        found.add("ring_angle")
    return found


def stereo_bonds(mol: Chem.Mol) -> dict[int, str]:
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return {
        b.GetIdx(): str(b.GetStereo())
        for b in mol.GetBonds()
        if str(b.GetStereo()) in ("STEREOE", "STEREOZ")
    }


def ez_kept(mol: Chem.Mol, xy: np.ndarray) -> bool:
    declared = stereo_bonds(mol)
    probe = Chem.RWMol(mol)
    for bond in probe.GetBonds():
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        bond.SetBondDir(Chem.BondDir.NONE)
    conformer = Chem.Conformer(mol.GetNumAtoms())
    scale = np.median(
        [
            np.hypot(*(xy[b.GetBeginAtomIdx()] - xy[b.GetEndAtomIdx()]))
            for b in mol.GetBonds()
        ]
    )
    for i, (x, y) in enumerate(xy / scale):
        conformer.SetAtomPosition(i, Point3D(float(x), float(y), 0.0))
    probe.RemoveAllConformers()
    probe.AddConformer(conformer, True)
    Chem.DetectBondStereochemistry(probe, -1)
    read = stereo_bonds(probe.GetMol())
    return all(read.get(index) == label for index, label in declared.items())


def run(smiles_list: list[str], keep_hydrogens: bool = False) -> dict:
    params = Chem.SmilesParserParams()
    params.removeHs = not keep_hydrogens
    engines = ("chematic", "rdkit", "coordgen")
    stats = {
        e: {
            "molecules": 0,
            "clean": 0,
            "defects": collections.Counter(),
            "ez_molecules": 0,
            "ez_wrong": 0,
        }
        for e in engines
    }
    for smiles in smiles_list:
        mol = Chem.MolFromSmiles(smiles, params)
        if mol is None:
            continue
        layouts = {
            "chematic": chematic_xy(smiles),
            "rdkit": rdkit_xy(mol, False),
            "coordgen": rdkit_xy(mol, True),
        }
        if len(layouts["chematic"]) != mol.GetNumAtoms():
            continue
        has_ez = bool(stereo_bonds(mol))
        for engine, xy in layouts.items():
            row = stats[engine]
            found = defects(mol, xy)
            row["molecules"] += 1
            row["clean"] += not found
            row["defects"].update(found)
            if has_ez:
                row["ez_molecules"] += 1
                row["ez_wrong"] += not ez_kept(mol, xy)
    return stats


def main() -> None:
    corpus = [
        line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()
    ]
    bridged_spiro = []
    for smiles in corpus:
        mol = Chem.MolFromSmiles(smiles)
        if mol and rdMolDescriptors.CalcNumBridgeheadAtoms(
            mol
        ) + rdMolDescriptors.CalcNumSpiroAtoms(mol):
            bridged_spiro.append(smiles)
    marked = [s for s in corpus if "/" in s or "\\" in s]
    explicit = [Chem.MolToSmiles(Chem.AddHs(Chem.MolFromSmiles(s))) for s in marked]
    result = {
        "chematic": chematic.__version__,
        "rdkit": rdBase.rdkitVersion,
        "sets": {
            "ring_systems_40": run(RINGS),
            "ez_synthetic": run(ez_synthetic()),
            "corpus_10k": run(corpus),
            "corpus_bridged_spiro": run(bridged_spiro),
            "corpus_ez_explicit_hydrogens": run(explicit, keep_hydrogens=True),
        },
    }
    Path(sys.argv[1]).write_text(json.dumps(result, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
