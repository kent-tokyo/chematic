#!/usr/bin/env python3
"""Check BigSMILES copolymer conversion against RDKit's S-group reader.

Each BigSMILES string is read by chematic (``AnnotatedMol.from_bigsmiles``),
written as a V2000 and a V3000 MOL block, and read by RDKit. The check
requires RDKit to see the same S-groups: one ``COP`` (subtype ``RAN``) with
the copolymer's atoms and two crossing bonds, and one child ``SRU`` per
repeat unit with its atoms, crossing bonds, ``CONNECT`` and ``PARENT``.
RDKit then writes the molecule back (V3000), chematic reads that block and
writes BigSMILES, which must describe the same molecule and S-groups.

    pip install rdkit==2026.9.3
    python scripts/validation/bigsmiles_copolymer_rdkit.py
"""

from __future__ import annotations

import json
import sys

from rdkit import Chem, rdBase

import chematic

CASES = [
    "{[$]CC[$],[$]CC(C)[$]}",  # ethylene-propylene
    "CC{[$]CC[$],[$]CC(C)[$]}CO",
    "{[$]CC[$],[$]CC(C)[$],[$]CC(c1ccccc1)[$]}",
    "{[>][<]CC(C(=O)OC)(C)[>],[<]CC(c1ccccc1)[>][<]}",  # MMA-styrene
    "CC{[>][<]CC(C)[>],[<]CC(Cl)[>][<]}O",
    "{[<]C(=O)CCCCC(=O)[>],[<]NCCCCCCN[>]}",
    "OC{[$]CC[$],[$]C(F)(F)C(F)(F)[$]}C",
    "{[$]CC(C#N)[$],[$]CC=CC[$],[$]CC(c1ccccc1)[$]}",  # ABS
    "{[<]CC(C)[>],[>]CC(Cl)[<]}",  # second unit written tail-first
    "{[$]CC[$]}",  # homopolymer: one SRU
]


def chematic_groups(doc):
    out = []
    for kind, atoms, bonds, parent, fields in doc.sgroups:
        f = dict(fields)
        out.append((kind, sorted(atoms), sorted(bonds), parent, f.get("CONNECT"), f.get("SUBTYPE")))
    return out


def rdkit_groups(mol):
    groups = list(Chem.GetMolSubstanceGroups(mol))
    index = {g.GetProp("index"): i for i, g in enumerate(groups) if g.HasProp("index")}
    out = []
    for g in groups:
        props = g.GetPropsAsDict()
        parent = props.get("PARENT")
        out.append(
            (
                props.get("TYPE"),
                sorted(g.GetAtoms()),
                sorted(g.GetBonds()),
                index.get(str(parent)) if parent is not None else None,
                props.get("CONNECT"),
                props.get("SUBTYPE"),
            )
        )
    return out


def main() -> int:
    rows, failures = [], []
    for text in CASES:
        doc = chematic.AnnotatedMol.from_bigsmiles(text)
        expected = chematic_groups(doc)
        row = {"bigsmiles": text, "sgroups": len(expected)}
        for label, v3000 in (("v2000", False), ("v3000", True)):
            block, omitted = doc.to_molblock(v3000=v3000)
            mol = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
            got = rdkit_groups(mol) if mol is not None else None
            row[label] = got == expected and not omitted
            if not row[label]:
                failures.append({"case": text, "format": label, "chematic": expected, "rdkit": got, "omitted": omitted})
        mol = Chem.MolFromMolBlock(doc.to_molblock(v3000=True)[0], sanitize=False, removeHs=False)
        rdkit_block = Chem.MolToV3KMolBlock(mol)
        back = chematic.AnnotatedMol.from_molblock(rdkit_block)
        written = back.to_bigsmiles()
        again = chematic.AnnotatedMol.from_bigsmiles(written)
        same = (
            Chem.CanonSmiles(doc.mol.smiles) == Chem.CanonSmiles(again.mol.smiles)
            and [g[0] for g in chematic_groups(again)] == [g[0] for g in expected]
            and [len(g[1]) for g in chematic_groups(again)] == [len(g[1]) for g in expected]
        )
        row["rdkit_molblock_to_bigsmiles"] = written
        row["round_trip"] = same
        if not same:
            failures.append({"case": text, "format": "rdkit-v3000->bigsmiles", "written": written})
        rows.append(row)
    print(json.dumps({"rdkit": rdBase.rdkitVersion, "cases": rows, "failures": failures}, indent=2))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
