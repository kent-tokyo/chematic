"""Toolkit-free molecule model used by the referee.

A molecule is a heavy-atom graph (hydrogens without isotope are folded into
``Atom.hcount``) plus stereo elements:

* ``tetra[c] = (n, sign)``: ``n`` is a 4-tuple of neighbour indices, ``-1``
  standing for the implicit hydrogen or lone pair, and ``sign`` is
  ``sign4(n)`` of the real arrangement (see :func:`sign4`).
* ``db[(i, j)] = (ri, rj, cis)`` for a specified double bond ``i < j``;
  ``ri``/``rj`` are substituents of ``i``/``j``; ``cis`` tells whether they
  are on the same side.

Nothing here knows about aromaticity models, CIP rules or any toolkit.
"""
from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field

# Lowest-first normal valences (MDL / OpenSMILES organic subset). Charge is
# handled by ``default_hcount`` through the isoelectronic shift.
VALENCES = {
    "H": [1], "B": [3], "C": [4], "N": [3, 5], "O": [2], "F": [1], "Si": [4],
    "P": [3, 5], "S": [2, 4, 6], "Cl": [1, 3, 5, 7], "Se": [2, 4, 6],
    "Br": [1, 3, 5, 7], "I": [1, 3, 5, 7], "As": [3, 5], "Ge": [4],
}
GROUP = {"B": 13, "C": 14, "Si": 14, "Ge": 14, "N": 15, "P": 15, "As": 15,
         "O": 16, "S": 16, "Se": 16, "F": 17, "Cl": 17, "Br": 17, "I": 17, "H": 1}


@dataclass
class Atom:
    element: str
    charge: int = 0
    isotope: int = 0
    hcount: int = 0


@dataclass
class Mol:
    atoms: list = field(default_factory=list)
    bonds: dict = field(default_factory=dict)  # (i, j) i<j -> 1|2|3
    tetra: dict = field(default_factory=dict)
    db: dict = field(default_factory=dict)
    coords: list | None = None  # per-atom (x, y, z) when known
    flags: list = field(default_factory=list)  # reader notes, e.g. ambiguity
    full: object = None  # unfolded molecule with explicit H (CCD truth only)

    def add_atom(self, atom: Atom) -> int:
        self.atoms.append(atom)
        return len(self.atoms) - 1

    def add_bond(self, i: int, j: int, order: int) -> None:
        if i == j:
            raise ValueError("self bond")
        self.bonds[key(i, j)] = order

    def order(self, i: int, j: int) -> int:
        return self.bonds.get(key(i, j), 0)

    def neighbors(self, i: int) -> list:
        out = []
        for (a, b) in self.bonds:
            if a == i:
                out.append(b)
            elif b == i:
                out.append(a)
        return sorted(out)

    def adjacency(self) -> list:
        adj = [[] for _ in self.atoms]
        for (a, b) in self.bonds:
            adj[a].append(b)
            adj[b].append(a)
        for row in adj:
            row.sort()
        return adj

    def copy(self) -> Mol:
        return copy.deepcopy(self)


def key(i: int, j: int) -> tuple:
    return (i, j) if i < j else (j, i)


def perm_sign(seq, ref) -> int:
    """Sign of the permutation taking ``ref`` to ``seq`` (same elements)."""
    idx = [list(ref).index(x) for x in seq]
    s = 1
    for a in range(len(idx)):
        for b in range(a + 1, len(idx)):
            if idx[a] > idx[b]:
                s = -s
    return s


def det3(u, v, w) -> float:
    return (u[0] * (v[1] * w[2] - v[2] * w[1])
            - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def sign4_points(p):
    """Signed volume of the ordered points p[0..3]."""
    return det3(sub(p[1], p[0]), sub(p[2], p[0]), sub(p[3], p[0]))


def _smiles_at_sign() -> int:
    # '@': seen from the first neighbour, the other three run anticlockwise.
    p0 = (0.0, 0.0, 1.0)
    pts = [p0] + [(math.cos(t), math.sin(t), -1.0 / 3.0)
                  for t in (0.0, 2 * math.pi / 3, 4 * math.pi / 3)]
    return 1 if sign4_points(pts) > 0 else -1


SMILES_AT = _smiles_at_sign()  # our sign for an '@' neighbour order


def default_hcount(element: str, charge: int, bond_sum: int) -> int:
    """Implicit H count by the MDL/OpenSMILES lowest-valence rule."""
    vals = VALENCES.get(element)
    if vals is None:
        return 0
    g = GROUP.get(element, 0)
    if charge and g in (15, 16, 17):
        vals = [v + charge for v in vals if v + charge >= 0]
    elif charge and g == 14:
        vals = [v - abs(charge) for v in vals]
    elif charge and g == 13:
        vals = [v - charge for v in vals]
    for v in vals:
        if v >= bond_sum:
            return v - bond_sum
    return 0


def bond_sum(mol: Mol, i: int) -> int:
    return sum(o for (a, b), o in mol.bonds.items() if i in (a, b))


def ring_bond_size(mol: Mol, adj=None) -> dict:
    """Smallest ring size through each bond (absent for chain bonds)."""
    adj = adj or mol.adjacency()
    out = {}
    for (a, b) in mol.bonds:
        # BFS from a to b without the direct edge.
        frontier = [a]
        dist = {a: 0}
        found = None
        while frontier and found is None:
            nxt = []
            for u in frontier:
                for v in adj[u]:
                    if (u == a and v == b) or (u == b and v == a):
                        continue
                    if v not in dist:
                        dist[v] = dist[u] + 1
                        if v == b:
                            found = dist[v] + 1
                            break
                        nxt.append(v)
                if found:
                    break
            frontier = nxt
        if found:
            out[(a, b)] = found
    return out


def kekulize(mol: Mol, aromatic_atoms: set, aromatic_bonds: set) -> None:
    """Give aromatic bonds orders 1/2 so every atom that needs a pi bond gets one.

    ``aromatic_bonds`` are keys already present in ``mol.bonds`` (order 1).
    Atoms needing a pi bond are decided by the caller (``needs_pi``).
    """
    import networkx as nx

    g = nx.Graph()
    g.add_nodes_from(aromatic_atoms)
    for (a, b) in aromatic_bonds:
        if a in aromatic_atoms and b in aromatic_atoms:
            g.add_edge(a, b)
    match = nx.max_weight_matching(g, maxcardinality=True)
    covered = {x for e in match for x in e}
    if covered != set(aromatic_atoms):
        raise ValueError("cannot kekulize aromatic system")
    for (a, b) in match:
        mol.bonds[key(a, b)] = 2


def fold_hydrogens(mol: Mol) -> Mol:
    """Fold plain H atoms into hcount; rewrite stereo references."""
    adj = mol.adjacency()
    drop = set()
    for i, at in enumerate(mol.atoms):
        if at.element == "H" and at.isotope == 0 and at.charge == 0 and len(adj[i]) == 1:
            heavy = adj[i][0]
            if mol.atoms[heavy].element == "H":
                continue  # H2
            mol.atoms[heavy].hcount += 1
            drop.add(i)
    if not drop:
        return mol
    tetra = {}
    for c, (n, s) in mol.tetra.items():
        n2 = tuple(-1 if x in drop else x for x in n)
        if n2.count(-1) <= 1 and c not in drop:
            tetra[c] = (n2, s)
    db = {}
    for (i, j), val in mol.db.items():
        if val is None:
            db[(i, j)] = None
            continue
        ri, rj, cis = val
        ok = True
        for side in (0, 1):
            atom, ref = (i, ri) if side == 0 else (j, rj)
            partner = j if side == 0 else i
            if ref in drop:
                others = [x for x in adj[atom] if x not in (partner, ref) and x not in drop]
                if not others:
                    ok = False
                    break
                if side == 0:
                    ri = others[0]
                else:
                    rj = others[0]
                cis = not cis
        if ok:
            db[(i, j)] = (ri, rj, cis)
    keep = [i for i in range(len(mol.atoms)) if i not in drop]
    remap = {old: new for new, old in enumerate(keep)}
    remap[-1] = -1
    out = Mol()
    out.atoms = [mol.atoms[i] for i in keep]
    out.bonds = {key(remap[a], remap[b]): o for (a, b), o in mol.bonds.items()
                 if a not in drop and b not in drop}
    out.tetra = {remap[c]: (tuple(remap[x] for x in n), s) for c, (n, s) in tetra.items()}
    out.db = {}
    for (i, j), val in db.items():
        k = key(remap[i], remap[j])
        if val is None:
            out.db[k] = None
        else:
            ri, rj, cis = val
            if (remap[i], remap[j]) == k:
                out.db[k] = (remap[ri], remap[rj], cis)
            else:
                out.db[k] = (remap[rj], remap[ri], cis)
    if mol.coords is not None:
        out.coords = [mol.coords[i] for i in keep]
    return out


def kekulize_flexible(mol: Mol, mandatory: set, optional: set, aromatic_bonds: set) -> None:
    """Kekulize covering every ``mandatory`` atom; ``optional`` atoms (N, P,
    O+, S+ with spare valence) take a pi bond only where needed."""
    import networkx as nx

    nodes = mandatory | optional
    g = nx.Graph()
    g.add_nodes_from(nodes)
    for (a, b) in aromatic_bonds:
        if a in nodes and b in nodes:
            g.add_edge(a, b, weight=1 + 4 * ((a in mandatory) + (b in mandatory)))
    match = nx.max_weight_matching(g)
    covered = {x for e in match for x in e}
    if not mandatory <= covered:
        raise ValueError("cannot kekulize aromatic system")
    for (a, b) in match:
        mol.bonds[key(a, b)] = 2
