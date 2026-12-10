"""Stereo from coordinates, and which atoms/bonds may carry stereo.

Eligibility (fixed in PROTOCOL amendment 1; applies to truth built from 3D):

* tetrahedral: any atom with 4 neighbours (explicit H included), or 3 single-bonded
  neighbours plus one implicit H; with 3 neighbours and no H:
  S, Se, Te, P, As (pyramidal, no slow-inversion question),
  N only in a 3-membered ring or as a bridgehead (another atom, not bonded
  to it, reachable by 3 vertex-disjoint paths).
* double bond: order 2 between C/N/Si atoms, not in a ring smaller than 8,
  neither atom cumulated, each end with a substituent besides its partner.
Elements that are eligible but not stereogenic are dropped later by
``identity.cleanup``.
"""
from __future__ import annotations

import math

from .model import key, ring_bond_size, sign4_points

PYRAMIDAL_3 = {"S", "Se", "Te", "P", "As"}
DB_ELEMENTS = {"C", "N", "Si"}
VOL_TOL = 0.05  # |det| of the unit neighbour vectors below this = planar
DIHEDRAL_TOL = 0.17  # |cos(dihedral)| below this = ambiguous E/Z


def ring_size_ok(size) -> bool:
    return size is None or size >= 8


def _unit(v):
    r = math.sqrt(sum(x * x for x in v)) or 1.0
    return tuple(x / r for x in v)


def _bridgehead_n(mol, adj, c) -> bool:
    import networkx as nx
    from networkx.algorithms.connectivity import local_node_connectivity

    g = nx.Graph()
    g.add_nodes_from(range(len(mol.atoms)))
    g.add_edges_from(mol.bonds)
    for x in range(len(mol.atoms)):
        if x == c or x in adj[c] or mol.atoms[x].element == "H":
            continue
        if local_node_connectivity(g, c, x) >= 3:
            return True
    return False


def eligible_tetra(mol, adj, rings, c) -> bool:
    nb = adj[c]
    at = mol.atoms[c]
    if len(nb) == 4:
        return True
    if len(nb) != 3:
        return False
    single = all(mol.order(c, x) == 1 for x in nb)
    if at.hcount == 1:
        return single
    if at.hcount:
        return False
    if at.element in PYRAMIDAL_3:
        return True
    if at.element == "N" and at.charge == 0 and single:
        if any(rings.get(key(c, x)) == 3 for x in nb):
            return True
        return _bridgehead_n(mol, adj, c)
    return False


def tetra_from_coords(mol, coords, ambiguous=None) -> dict:
    adj = mol.adjacency()
    rings = ring_bond_size(mol, adj)
    out = {}
    for c in range(len(mol.atoms)):
        if not eligible_tetra(mol, adj, rings, c):
            continue
        nb = adj[c]
        units = [_unit(tuple(coords[x][k] - coords[c][k] for k in range(3))) for x in nb]
        if len(nb) == 3:
            vol = abs(_det(units))
            lp = tuple(-sum(u[k] for u in units) for k in range(3))
            pts = units + [lp]
            order = tuple(nb) + (-1,)
        else:
            pts = units
            order = tuple(nb)
            vol = min(abs(_det([pts[i] for i in range(4) if i != skip])) for skip in range(4))
        if vol < VOL_TOL:
            if ambiguous is not None:
                ambiguous.append(("t", c))
            continue
        out[c] = (order, 1 if sign4_points(pts) > 0 else -1)
    return out


def _det(u):
    from .model import det3
    return det3(u[0], u[1], u[2])


def db_from_coords(mol, coords, ambiguous=None) -> dict:
    adj = mol.adjacency()
    rings = ring_bond_size(mol, adj)
    out = {}
    for (i, j), o in mol.bonds.items():
        if o != 2:
            continue
        if mol.atoms[i].element not in DB_ELEMENTS or mol.atoms[j].element not in DB_ELEMENTS:
            continue
        if not ring_size_ok(rings.get((i, j))):
            continue
        if any(mol.order(i, x) == 2 for x in adj[i] if x != j) or \
                any(mol.order(j, x) == 2 for x in adj[j] if x != i):
            continue
        si = [x for x in adj[i] if x != j]
        sj = [x for x in adj[j] if x != i]
        if not si or not sj:
            continue
        axis = _unit(tuple(coords[j][k] - coords[i][k] for k in range(3)))

        def perp(p, origin, axis=axis):
            v = tuple(coords[p][k] - coords[origin][k] for k in range(3))
            d = sum(v[k] * axis[k] for k in range(3))
            return _unit(tuple(v[k] - d * axis[k] for k in range(3)))

        cosv = sum(a * b for a, b in zip(perp(si[0], i), perp(sj[0], j)))
        if abs(cosv) < DIHEDRAL_TOL:
            if ambiguous is not None:
                ambiguous.append(("d", (i, j)))
            continue
        out[(i, j)] = (si[0], sj[0], cosv > 0)
    return out


WEDGE_TOL = 0.05  # |signed volume| of the unit-vector drawing below this = ambiguous


def centre_sign(nb, pts) -> int:
    """Sign of a 2D wedge drawing; 0 when the drawing does not decide it
    (IUPAC 2006 ST-1.2: e.g. a T-shaped centre with two in-plane bonds at
    180 degrees, which toolkits read in opposite ways)."""
    p = [pts[x] for x in nb]
    if len(p) == 3:
        p.append(tuple(-sum(q[k] for q in p) for k in range(3)))
    v = sign4_points(p)
    if abs(v) < WEDGE_TOL:
        return 0
    return 1 if v > 0 else -1
