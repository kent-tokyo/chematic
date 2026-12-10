"""ChemDraw binary CDX reader and writer (fragments, nodes, bonds only).

Format per the public CDX specification (CambridgeSoft "CDX File Format"):
header ``VjCD0100`` + 4 bytes + 10 reserved (22 bytes), then nested objects
(tag >= 0x8000, uint32 id, properties, 0x0000 terminator) and properties
(tag < 0x8000, uint16 length or 0xFFFF + uint32 length, data).
Coordinates are int32 in 1/65536 pt with y growing downwards (negated here).
"""
from __future__ import annotations

import struct

from .cdxml import ZINV, Z
from .model import Atom, Mol, bond_sum, default_hcount, fold_hydrogens, key
from .molfile import _stereo_2d

HEADER = b"VjCD0100" + b"\x04\x03\x02\x01" + b"\x00" * 10  # 22 bytes
OBJ_DOCUMENT, OBJ_PAGE, OBJ_FRAGMENT, OBJ_NODE, OBJ_BOND = 0x8000, 0x8001, 0x8003, 0x8004, 0x8005
P_POS = 0x0200
P_NODE_TYPE = 0x0400
P_ELEMENT = 0x0402
P_ISOTOPE = 0x0420
P_CHARGE = 0x0421
P_NUM_H = 0x042B
P_BOND_ORDER = 0x0600
P_BOND_DISPLAY = 0x0601
P_BOND_BEGIN = 0x0604
P_BOND_END = 0x0605
DISPLAY = {3: ("hash", "begin"), 4: ("hash", "end"), 6: ("wedge", "begin"), 7: ("wedge", "end"),
           8: ("wavy", None)}


class Unsupported(ValueError):
    pass


def _read_objects(buf, pos, depth, sink):
    while pos < len(buf):
        tag = struct.unpack_from("<H", buf, pos)[0]
        pos += 2
        if tag == 0:
            return pos
        if tag & 0x8000:
            oid = struct.unpack_from("<I", buf, pos)[0]
            pos += 4
            props = {}
            children_start = len(sink)
            sink.append((tag, oid, props, depth))
            pos = _read_props_and_children(buf, pos, depth + 1, props, sink)
            del children_start
        else:
            raise ValueError("property outside object")
    return pos


def _read_props_and_children(buf, pos, depth, props, sink):
    while pos < len(buf):
        tag = struct.unpack_from("<H", buf, pos)[0]
        if tag == 0:
            return pos + 2
        if tag & 0x8000:
            pos += 2
            oid = struct.unpack_from("<I", buf, pos)[0]
            pos += 4
            child = {}
            sink.append((tag, oid, child, depth))
            pos = _read_props_and_children(buf, pos, depth + 1, child, sink)
            continue
        pos += 2
        ln = struct.unpack_from("<H", buf, pos)[0]
        pos += 2
        if ln == 0xFFFF:
            ln = struct.unpack_from("<I", buf, pos)[0]
            pos += 4
        props[tag] = bytes(buf[pos:pos + ln])
        pos += ln
    return pos


def _int(data):
    if len(data) == 1:
        return struct.unpack("<b", data)[0]
    if len(data) == 2:
        return struct.unpack("<h", data)[0]
    return struct.unpack("<i", data[:4])[0]


def parse(data: bytes) -> Mol:
    if not data.startswith(b"VjCD"):
        raise ValueError("not a CDX file")
    objs = []
    _read_objects(data, 22, 0, objs)
    nodes = [(oid, p, d) for t, oid, p, d in objs if t == OBJ_NODE]
    bonds = [(oid, p) for t, oid, p, d in objs if t == OBJ_BOND]
    frag_depths = sorted({d for t, _, _, d in objs if t == OBJ_FRAGMENT})
    if not frag_depths:
        raise ValueError("no fragment")
    top_node_depth = frag_depths[0] + 1
    mol = Mol()
    ids, coords, explicit_h = {}, [], {}
    for oid, p, d in nodes:
        if d != top_node_depth:
            raise Unsupported("nested fragment (abbreviation)")
        if P_NODE_TYPE in p and _int(p[P_NODE_TYPE]) not in (0, 1):
            raise Unsupported(f"node type {_int(p[P_NODE_TYPE])}")
        z = _int(p[P_ELEMENT]) if P_ELEMENT in p else 6
        if z not in Z:
            raise Unsupported(f"element {z}")
        chg = _int(p[P_CHARGE]) if P_CHARGE in p else 0
        iso = _int(p[P_ISOTOPE]) if P_ISOTOPE in p else 0
        idx = mol.add_atom(Atom(Z[z], chg, iso))
        ids[oid] = idx
        if P_POS in p:
            y, x = struct.unpack("<ii", p[P_POS][:8])
            coords.append((x / 65536.0, -y / 65536.0, 0.0))
        else:
            coords.append((0.0, 0.0, 0.0))
        if P_NUM_H in p:
            explicit_h[idx] = _int(p[P_NUM_H])
    wedges, either_db, wavy = {}, set(), set()
    for _oid, p in bonds:
        a, b = ids[_int(p[P_BOND_BEGIN])], ids[_int(p[P_BOND_END])]
        order = _int(p[P_BOND_ORDER]) if P_BOND_ORDER in p else 1
        o = {1: 1, 2: 2, 4: 3}.get(order)
        if o is None:
            raise Unsupported(f"bond order flag {order}")
        mol.add_bond(a, b, o)
        disp = DISPLAY.get(_int(p[P_BOND_DISPLAY])) if P_BOND_DISPLAY in p else None
        if disp and o == 1:
            kind, end = disp
            if kind == "wavy":
                wavy.add(a)
            else:
                c, x = (a, b) if end == "begin" else (b, a)
                wedges[(c, x)] = 1 if kind == "wedge" else -1
    for i, at in enumerate(mol.atoms):
        at.hcount = explicit_h.get(i, default_hcount(at.element, at.charge, bond_sum(mol, i)))
    mol.coords = coords
    _stereo_2d(mol, coords, wedges, either_db, wavy)
    return fold_hydrogens(mol)


def _prop(tag, data):
    return struct.pack("<HH", tag, len(data)) + data


def write(mol: Mol, coords, wedges=None) -> bytes:
    import math
    wedges = wedges or {}
    lengths = [math.dist(coords[a][:2], coords[b][:2]) for (a, b) in mol.bonds]
    scale = 14.4 / (sum(lengths) / len(lengths)) if lengths else 1.0
    out = bytearray(HEADER)
    out += struct.pack("<HI", OBJ_DOCUMENT, 1)
    out += _prop(0x0003, b"\x00\x00referee")  # CreationProgram (readers need a property)
    out += struct.pack("<HI", OBJ_PAGE, 2)
    out += struct.pack("<HI", OBJ_FRAGMENT, 3)
    for i, at in enumerate(mol.atoms):
        out += struct.pack("<HI", OBJ_NODE, 100 + i)
        x = round((50 + coords[i][0] * scale) * 65536)
        y = round((50 - coords[i][1] * scale) * 65536)
        out += _prop(P_POS, struct.pack("<ii", y, x))
        if at.element != "C":
            out += _prop(P_ELEMENT, struct.pack("<h", ZINV[at.element]))
        if at.element != "C" or at.hcount != default_hcount(at.element, at.charge, bond_sum(mol, i)):
            out += _prop(P_NUM_H, struct.pack("<H", at.hcount))
        if at.charge:
            out += _prop(P_CHARGE, struct.pack("<b", at.charge))
        if at.isotope:
            out += _prop(P_ISOTOPE, struct.pack("<h", at.isotope))
        out += b"\x00\x00"
    bid = 100 + len(mol.atoms)
    for (a, b), o in sorted(mol.bonds.items()):
        disp = None
        if (a, b) in wedges:
            disp = 6 if wedges[(a, b)] > 0 else 3
        elif (b, a) in wedges:
            a, b = b, a
            disp = 6 if wedges[(a, b)] > 0 else 3
        out += struct.pack("<HI", OBJ_BOND, bid)
        bid += 1
        out += _prop(P_BOND_BEGIN, struct.pack("<I", 100 + a))
        out += _prop(P_BOND_END, struct.pack("<I", 100 + b))
        if o != 1:
            out += _prop(P_BOND_ORDER, struct.pack("<H", {2: 2, 3: 4}[o]))
        if disp is not None:
            out += _prop(P_BOND_DISPLAY, struct.pack("<H", disp))
        out += b"\x00\x00"
    out += b"\x00\x00" * 3  # fragment, page, document
    return bytes(out)


__all__ = ["key", "parse", "write"]
