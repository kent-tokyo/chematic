"""
Moving from legacy CIP labels to the default accurate engine.

Since 1.2.13 `Mol.cip_stereo()` uses `mode="accurate"`, a hierarchical-digraph
engine that follows RDKit's rdCIPLabeler. `mode="legacy"` is deprecated (it
emits `DeprecationWarning`) and is only for reproducing output stored by older
releases. This script shows how to list the atoms whose label changes, so that
stored labels can be regenerated and reviewed.

Labels that depend on how a ring's Kekulé form is written carry
`"kekule_dependent": True`. Atoms the accurate engine cannot label are listed by
`cip_stereo_unresolved()` with a reason; they are not guessed.
"""

import warnings

import chematic


def labels(mol, mode):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)  # legacy is deprecated
        return {
            (d["atom_idx"], d.get("bond_idx")): d["descriptor"]
            for d in mol.cip_stereo(mode=mode)
        }


def changed(smiles):
    """{(atom, bond): (legacy label, current label)} where the two differ."""
    mol = chematic.from_smiles(smiles)
    old, new = labels(mol, "legacy"), labels(mol, "accurate")
    return {k: (old.get(k), new.get(k)) for k in old.keys() | new.keys() if old.get(k) != new.get(k)}


for smiles in [
    "C[C@H](N)C(=O)O",  # L-alanine
    "C/C=C/[C@H](N)C(=O)O",  # a double bond and a stereocentre
    "CNP1(NC)=N[P@](NC)(N2CC2)=NP(NC)(NC)=N[P@@](NC)(N2CC2)=N1",  # cyclophosphazene
]:
    mol = chematic.from_smiles(smiles)
    print(smiles)
    print("  current:   ", mol.cip_stereo())
    print("  changed:   ", changed(smiles) or "none")
    print("  unresolved:", mol.cip_stereo_unresolved() or "none")

assert not changed("C[C@H](N)C(=O)O")
