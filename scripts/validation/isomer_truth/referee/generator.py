"""Inputs made from truth by the referee (never by a compared tool).

* ``permuted(mol, seed)``: same molecule, atoms renumbered.
* ``drawing(mol, coords3d)``: 2D coordinates by projecting the 3D
  coordinates onto a principal plane, one wedge/hash per tetrahedral centre
  from the out-of-plane displacement. The caller must check that the
  referee reads the drawing back to the truth (``check_drawing``); other
  planes are tried, then the molecule is excluded for drawing formats.
"""
from __future__ import annotations

import math
import random

from .model import Mol, key, ring_bond_size


def permuted(mol: Mol, seed: int):
    n = len(mol.atoms)
    perm = list(range(n))
    random.Random(seed).shuffle(perm)  # new index of old atom i = perm[i]
    out = Mol()
    out.atoms = [None] * n
    for old, new in enumerate(perm):
        out.atoms[new] = mol.atoms[old]
    out.bonds = {key(perm[a], perm[b]): o for (a, b), o in mol.bonds.items()}
    m = dict(enumerate(perm))
    m[-1] = -1
    out.tetra = {m[c]: (tuple(m[x] for x in nb), s) for c, (nb, s) in mol.tetra.items()}
    out.db = {}
    for (i, j), val in mol.db.items():
        k = key(m[i], m[j])
        if val is None:
            out.db[k] = None
        elif (m[i], m[j]) == k:
            out.db[k] = (m[val[0]], m[val[1]], val[2])
        else:
            out.db[k] = (m[val[1]], m[val[0]], val[2])
    if mol.coords is not None:
        out.coords = [None] * n
        for old, new in enumerate(perm):
            out.coords[new] = mol.coords[old]
    return out, perm


def _principal_axes(pts):
    n = len(pts)
    c = [sum(p[k] for p in pts) / n for k in range(3)]
    q = [[p[k] - c[k] for k in range(3)] for p in pts]
    cov = [[sum(v[a] * v[b] for v in q) for b in range(3)] for a in range(3)]
    axes = []
    m = [row[:] for row in cov]
    for _ in range(3):
        v = [1.0, 0.7, 0.3]
        for _ in range(200):
            w = [sum(m[a][b] * v[b] for b in range(3)) for a in range(3)]
            for u in axes:  # deflate
                d = sum(w[k] * u[k] for k in range(3))
                w = [w[k] - d * u[k] for k in range(3)]
            r = math.sqrt(sum(x * x for x in w)) or 1.0
            v = [x / r for x in w]
        axes.append(v)
    return c, axes


def _cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


PLANES = [(0, 1), (0, 2), (1, 2)]


def drawing(mol: Mol, coords3d, plane: int = 0):
    """Return (coords2d, wedges) for plane index 0..2."""
    centre, axes = _principal_axes(coords3d)
    a, b = PLANES[plane]
    u, v = axes[a], axes[b]
    nrm = _cross(u, v)

    def proj(p):
        d = [p[k] - centre[k] for k in range(3)]
        return (sum(d[k] * u[k] for k in range(3)), sum(d[k] * v[k] for k in range(3)),
                sum(d[k] * nrm[k] for k in range(3)))

    p3 = [proj(p) for p in coords3d]
    coords2d = [(x, y, 0.0) for x, y, _ in p3]
    rings = ring_bond_size(mol)
    used = set()
    wedges = {}
    for c in sorted(mol.tetra):
        nb, _ = mol.tetra[c]
        cand = [x for x in nb if x != -1]
        # prefer chain bonds, then the neighbour farthest out of plane
        cand.sort(key=lambda x: ((min(c, x), max(c, x)) in rings,
                                 x in mol.tetra, -abs(p3[x][2] - p3[c][2])))
        for x in cand:
            if x in used or (x, c) in wedges:
                continue
            dz = p3[x][2] - p3[c][2]
            if abs(dz) < 1e-3:
                continue
            wedges[(c, x)] = 1 if dz > 0 else -1
            used.add(c)
            break
    return coords2d, wedges
