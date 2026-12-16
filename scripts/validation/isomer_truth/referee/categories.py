"""Hard-case categories found in CCD components (PROTOCOL amendment 6).

Each predicate reads only the referee's truth molecule (CCD ideal geometry
after cleanup), so the selection does not depend on any toolkit. A component
is put in the first category it matches, in ``ORDER``; each category takes
the first ``per_category`` components by SHA-256 of the component id.
"""
from __future__ import annotations

from .identity import _bridgeheads
from .model import Mol, ring_bond_size

HETERO = {"S", "P", "Si", "Se", "As", "Ge", "Sn", "B"}


def bridgehead_n(mol: Mol, rings) -> bool:
    return any(mol.atoms[c].element == "N" for c in mol.tetra)


def hetero_centre(mol: Mol, rings) -> bool:
    return any(mol.atoms[c].element in HETERO
               or (mol.atoms[c].element == "N" and mol.atoms[c].charge > 0)
               for c in mol.tetra)


def isotope_centre(mol: Mol, rings) -> bool:
    return any(mol.atoms[x].isotope for c in mol.tetra for x in mol.neighbors(c))


def medium_ring_ez(mol: Mol, rings) -> bool:
    return any(8 <= rings.get(k, 0) <= 12 for k in mol.db)


def bridgehead_c(mol: Mol, rings) -> bool:
    return any(len(group) >= 2 for group in _bridgeheads(mol).values())


def charged_neighbour(mol: Mol, rings) -> bool:
    units = set(mol.tetra) | {a for k in mol.db for a in k}
    return any(mol.atoms[x].charge for u in units for x in [u, *mol.neighbors(u)])


def many_centres(mol: Mol, rings) -> bool:
    """Six or more stereo elements (dense polycyclic natural products)."""
    return len(mol.tetra) + len(mol.db) >= 6


def conjugated_ez(mol: Mol, rings) -> bool:
    """Two stereo double bonds joined by one single bond (polyenes)."""
    dbs = list(mol.db)
    return any(a in mol.neighbors(c) or b in mol.neighbors(c) or a in mol.neighbors(d)
               or b in mol.neighbors(d)
               for i, (a, b) in enumerate(dbs) for (c, d) in dbs[i + 1:])


ORDER = [
    ("bridgehead_n", bridgehead_n),
    ("hetero_centre", hetero_centre),
    ("isotope_centre", isotope_centre),
    ("medium_ring_ez", medium_ring_ez),
    ("bridgehead_c", bridgehead_c),
    ("charged_neighbour", charged_neighbour),
    ("conjugated_ez", conjugated_ez),
    ("many_centres", many_centres),
]


def category(mol: Mol) -> str | None:
    if not (mol.tetra or mol.db):
        return None
    rings = ring_bond_size(mol)
    for name, pred in ORDER:
        if pred(mol, rings):
            return name
    return None
