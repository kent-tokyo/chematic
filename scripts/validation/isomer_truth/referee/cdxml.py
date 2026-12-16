"""CDXML reader/writer (first fragment of every page; abbreviations refused).

CDXML y grows downwards, so y is negated on reading and writing; wedge
handedness is then the same as in a molfile.
"""
from __future__ import annotations

import math
import xml.etree.ElementTree as ET

from .model import Atom, Mol, bond_sum, default_hcount, fold_hydrogens, key
from .molfile import _stereo_2d

Z = {1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 14: "Si", 15: "P", 16: "S",
     17: "Cl", 33: "As", 34: "Se", 35: "Br", 53: "I", 32: "Ge", 52: "Te",
     3: "Li", 11: "Na", 12: "Mg", 13: "Al", 19: "K", 20: "Ca", 50: "Sn"}
ZINV = {v: k for k, v in Z.items()}


class Unsupported(ValueError):
    pass


def parse(text: str) -> Mol:
    root = ET.fromstring(text.encode() if isinstance(text, str) else text)
    mol = Mol()
    coords = []
    ids = {}
    explicit_h = {}
    wedges, either_db, wavy = {}, set(), set()
    frags = root.findall(".//fragment")
    if not frags:
        raise ValueError("no fragment")
    for frag in frags:
        if any(p.tag == "n" for p in _ancestors(root, frag)):
            continue  # nested abbreviation fragment handled by refusal below
        for n in frag.findall("n"):
            nt = n.get("NodeType", "Element")
            if nt not in ("Element",):
                raise Unsupported(f"node type {nt}")
            z = int(n.get("Element", "6"))
            if z not in Z:
                raise Unsupported(f"element {z}")
            at = Atom(Z[z], int(n.get("Charge", "0") or 0), int(n.get("Isotope", "0") or 0))
            idx = mol.add_atom(at)
            ids[n.get("id")] = idx
            x, y = (float(v) for v in n.get("p", "0 0").split()[:2])
            coords.append((x, -y, 0.0))
            if n.get("NumHydrogens") is not None:
                explicit_h[idx] = int(n.get("NumHydrogens"))
        for b in frag.findall("b"):
            a, c = ids[b.get("B")], ids[b.get("E")]
            order = b.get("Order", "1")
            o = {"1": 1, "2": 2, "3": 3, "1.5": 1}.get(order)
            if o is None:
                raise Unsupported(f"bond order {order}")
            if order == "1.5":
                raise Unsupported("aromatic bond in CDXML")
            mol.add_bond(a, c, o)
            disp = b.get("Display", "")
            if o == 1:
                if disp == "WedgeBegin":
                    wedges[(a, c)] = 1
                elif disp == "WedgeEnd":
                    wedges[(c, a)] = 1
                elif disp == "WedgedHashBegin":
                    wedges[(a, c)] = -1
                elif disp == "WedgedHashEnd":
                    wedges[(c, a)] = -1
                elif disp == "Wavy":
                    wavy.add(a)
            elif o == 2 and (disp in ("Wavy",) or b.get("BS") == "U"):
                either_db.add(key(a, c))
    for i, at in enumerate(mol.atoms):
        at.hcount = explicit_h.get(i, default_hcount(at.element, at.charge, bond_sum(mol, i)))
    mol.coords = coords
    _stereo_2d(mol, coords, wedges, either_db, wavy)
    return fold_hydrogens(mol)


def _ancestors(root, node):
    parent = {c: p for p in root.iter() for c in p}
    out = []
    while node in parent:
        node = parent[node]
        out.append(node)
    return out


def write(mol: Mol, coords, wedges=None, either=()) -> str:
    """CDXML document for a 2D drawing (coords in arbitrary units)."""
    wedges = wedges or {}
    xs = [c[0] for c in coords] or [0.0]
    ys = [c[1] for c in coords] or [0.0]
    # scale to ChemDraw's default 14.4 pt bond length
    lengths = [math.dist(coords[a][:2], coords[b][:2]) for (a, b) in mol.bonds]
    scale = 14.4 / (sum(lengths) / len(lengths)) if lengths else 1.0
    ox, oy = min(xs), max(ys)
    lines = ['<?xml version="1.0" encoding="UTF-8" ?>',
             '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >',
             '<CDXML BondLength="14.4"><page id="1"><fragment id="2">']
    for i, at in enumerate(mol.atoms):
        x = 50 + (coords[i][0] - ox) * scale
        y = 50 + (oy - coords[i][1]) * scale
        attrs = [f'id="{i + 10}"', f'p="{x:.2f} {y:.2f}"']
        if at.element != "C":
            attrs.append(f'Element="{ZINV[at.element]}"')
        if at.element != "C" or at.hcount != default_hcount(at.element, at.charge, bond_sum(mol, i)):
            attrs.append(f'NumHydrogens="{at.hcount}"')
        if at.charge:
            attrs.append(f'Charge="{at.charge}"')
        if at.isotope:
            attrs.append(f'Isotope="{at.isotope}"')
        lines.append("<n " + " ".join(attrs) + "/>")
    bid = 10 + len(mol.atoms)
    for (a, b), o in sorted(mol.bonds.items()):
        attrs = [f'id="{bid}"']
        bid += 1
        disp = ""
        if (a, b) in wedges:
            disp = "WedgeBegin" if wedges[(a, b)] > 0 else "WedgedHashBegin"
        elif (b, a) in wedges:
            a, b = b, a
            disp = "WedgeBegin" if wedges[(a, b)] > 0 else "WedgedHashBegin"
        attrs += [f'B="{a + 10}"', f'E="{b + 10}"']
        if o != 1:
            attrs.append(f'Order="{o}"')
        if disp:
            attrs.append(f'Display="{disp}"')
        if o == 2 and key(a, b) in either:
            attrs.append('BS="U"')
        lines.append("<b " + " ".join(attrs) + "/>")
    lines.append("</fragment></page></CDXML>")
    return "\n".join(lines) + "\n"
