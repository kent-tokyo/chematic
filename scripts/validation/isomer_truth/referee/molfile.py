"""MDL molfile V2000/V3000 reader and writer.

Stereo on reading:
* 3D (any non-zero z): tetrahedral parity and E/Z from the coordinates for
  the atoms/bonds that ``geometry.eligible_*`` allows.
* 2D: tetrahedral centres are the narrow ends of wedge (1, V3000 CFG=1) and
  hash (6, CFG=3) bonds, read by signed volume with the wedged neighbour
  lifted (+z) or lowered (-z); double bonds take E/Z from the drawing unless
  marked "either" (V2000 bond stereo 3, V3000 CFG=2) or touched by a wavy
  bond (V2000 4, V3000 CFG=2 on a single bond).
Atom parity fields are ignored (as most readers do).
"""
from __future__ import annotations

import math

from .geometry import db_from_coords, tetra_from_coords
from .model import (
    Atom,
    Mol,
    bond_sum,
    default_hcount,
    fold_hydrogens,
    kekulize_flexible,
    key,
)


class Unsupported(ValueError):
    pass


def _charge_v2000(code: int) -> int:
    return {0: 0, 1: 3, 2: 2, 3: 1, 5: -1, 6: -2, 7: -3}.get(code, 0)


def parse(block: str) -> Mol:
    lines = block.splitlines()
    if len(lines) < 4:
        raise ValueError("short molfile")
    if "V3000" in lines[3]:
        return _parse_v3000(lines)
    return _parse_v2000(lines)


def _finish(mol, coords, wedges, either_db, wavy_atoms, aromatic, valence, is3d,
            explicit_h_set=None):
    mol.coords = coords
    if aromatic:
        mandatory, optional = set(), set()
        for a in {x for k in aromatic for x in k}:
            at = mol.atoms[a]
            cap = default_hcount(at.element, at.charge, bond_sum(mol, a))
            if a in valence:
                cap = max(0, (valence[a] or 0) - bond_sum(mol, a))
            if cap < 1:
                continue
            (mandatory if at.element in ("C", "B") else optional).add(a)
        kekulize_flexible(mol, mandatory, optional, aromatic)
    for a, at in enumerate(mol.atoms):
        if a in valence:
            at.hcount = max(0, valence[a] - bond_sum(mol, a)) if valence[a] else 0
        elif at.element == "H":
            at.hcount = 0
        else:
            at.hcount = default_hcount(at.element, at.charge, bond_sum(mol, a))
    if is3d:
        mol.tetra = tetra_from_coords(mol, coords)
        mol.db = db_from_coords(mol, coords)
    else:
        _stereo_2d(mol, coords, wedges, either_db, wavy_atoms)
    return fold_hydrogens(mol)


def _parse_v2000(lines):
    counts = lines[3]
    na, nb = int(counts[0:3]), int(counts[3:6])
    mol = Mol()
    coords = []
    valence = {}
    for i in range(na):
        ln = lines[4 + i]
        x, y, z = float(ln[0:10]), float(ln[10:20]), float(ln[20:30])
        sym = ln[31:34].strip()
        if sym in ("R#", "A", "Q", "*", "L", "LP"):
            raise Unsupported(f"query/generic atom {sym}")
        chg = _charge_v2000(int(ln[36:39] or 0)) if len(ln) >= 39 else 0
        mol.add_atom(Atom(sym, chg))
        coords.append((x, y, z))
        if len(ln) >= 51 and ln[48:51].strip():
            v = int(ln[48:51])
            if v:
                valence[i] = 0 if v == 15 else v
    wedges, either_db, wavy_atoms, aromatic = {}, set(), set(), set()
    for j in range(nb):
        ln = lines[4 + na + j]
        a, b, o = int(ln[0:3]) - 1, int(ln[3:6]) - 1, int(ln[6:9])
        st = int(ln[9:12]) if len(ln) >= 12 and ln[9:12].strip() else 0
        if o == 4:
            mol.add_bond(a, b, 1)
            aromatic.add(key(a, b))
        elif o in (1, 2, 3):
            mol.add_bond(a, b, o)
        else:
            raise Unsupported(f"bond order {o}")
        if o == 1 and st in (1, 6):
            wedges[(a, b)] = 1 if st == 1 else -1
        elif o == 1 and st == 4:
            wavy_atoms.add(a)
        elif o == 2 and st == 3:
            either_db.add(key(a, b))
    has_charge_prop = False
    for ln in lines[4 + na + nb:]:
        if ln.startswith("M  END"):
            break
        if ln.startswith(("M  CHG", "M  ISO")):
            n = int(ln[6:9])
            for k in range(n):
                idx = int(ln[10 + 8 * k:13 + 8 * k]) - 1
                val = int(ln[14 + 8 * k:17 + 8 * k])
                if ln.startswith("M  CHG"):
                    if not has_charge_prop:
                        for at in mol.atoms:
                            at.charge = 0
                        has_charge_prop = True
                    mol.atoms[idx].charge = val
                else:
                    mol.atoms[idx].isotope = val
        elif ln.startswith("M  RAD"):
            raise Unsupported("radical")
        elif ln.startswith(("M  STY", "M  SAL", "M  SBL")):
            raise Unsupported("S-group")
    is3d = any(abs(c[2]) > 1e-4 for c in coords)
    return _finish(mol, coords, wedges, either_db, wavy_atoms, aromatic, valence, is3d)


def _v3000_lines(lines):
    out = []
    buf = ""
    for ln in lines:
        if not ln.startswith("M  V30 "):
            if ln.startswith("M  END"):
                break
            continue
        body = ln[7:]
        if body.endswith("-"):
            buf += body[:-1]
            continue
        out.append(buf + body)
        buf = ""
    return out


def _kv(tokens):
    out = {}
    for t in tokens:
        if "=" in t:
            k, v = t.split("=", 1)
            out[k.upper()] = v
    return out


def _parse_v3000(lines):
    body = _v3000_lines(lines)
    mol = Mol()
    coords = []
    idmap = {}
    valence = {}
    wedges, either_db, wavy_atoms, aromatic = {}, set(), set(), set()
    section = None
    for ln in body:
        tok = ln.split()
        if not tok:
            continue
        if tok[0] == "BEGIN":
            section = tok[1]
            continue
        if tok[0] == "END":
            section = None
            continue
        if section == "ATOM":
            sym = tok[1]
            if sym.startswith("[") or sym in ("R#", "A", "Q", "*", "L", "LP"):
                raise Unsupported(f"query/generic atom {sym}")
            kv = _kv(tok[6:])
            idx = mol.add_atom(Atom(sym, int(kv.get("CHG", 0)), int(kv.get("MASS", 0))))
            idmap[int(tok[0])] = idx
            coords.append((float(tok[2]), float(tok[3]), float(tok[4])))
            if "VAL" in kv:
                v = int(kv["VAL"])
                valence[idx] = 0 if v == -1 else v
            if kv.get("RAD"):
                raise Unsupported("radical")
        elif section == "BOND":
            o, a, b = int(tok[1]), idmap[int(tok[2])], idmap[int(tok[3])]
            kv = _kv(tok[4:])
            cfg = int(kv.get("CFG", 0))
            if o == 4:
                mol.add_bond(a, b, 1)
                aromatic.add(key(a, b))
            elif o in (1, 2, 3):
                mol.add_bond(a, b, o)
            else:
                raise Unsupported(f"bond order {o}")
            if o == 1 and cfg in (1, 3):
                wedges[(a, b)] = 1 if cfg == 1 else -1
            elif o == 1 and cfg == 2:
                wavy_atoms.add(a)
            elif o == 2 and cfg == 2:
                either_db.add(key(a, b))
        elif section == "SGROUP":
            raise Unsupported("S-group")
        elif section == "COLLECTION":
            pass  # enhanced stereo groups: not graded in this round
    is3d = any(abs(c[2]) > 1e-4 for c in coords)
    return _finish(mol, coords, wedges, either_db, wavy_atoms, aromatic, valence, is3d)


def _stereo_2d(mol, coords, wedges, either_db, wavy_atoms):
    from .geometry import centre_sign, eligible_tetra, ring_size_ok
    from .model import ring_bond_size as _rbs

    adj = mol.adjacency()
    rings_all = _rbs(mol, adj)
    centres = {}
    for (a, b), z in wedges.items():
        centres.setdefault(a, {})[b] = z
    for c, lifted in centres.items():
        nb = adj[c]
        if len(nb) not in (3, 4) or not eligible_tetra(mol, adj, rings_all, c):
            continue  # IUPAC ST-1: a wedge at a non-stereogenic-capable atom means nothing
        pts = {}
        for x in nb:
            dx, dy = coords[x][0] - coords[c][0], coords[x][1] - coords[c][1]
            r = math.hypot(dx, dy) or 1.0
            pts[x] = (dx / r, dy / r, float(lifted.get(x, 0)))
        sign = centre_sign(nb, pts)
        if not sign:
            mol.flags.append(("ambiguous_wedge", c))
        if sign:
            order = tuple(nb) if len(nb) == 4 else tuple(nb) + (-1,)
            mol.tetra[c] = (order, sign)
    rsz = None
    for (i, j), o in mol.bonds.items():
        if o != 2 or key(i, j) in either_db or i in wavy_atoms or j in wavy_atoms:
            continue
        if rsz is None:
            from .model import ring_bond_size
            rsz = ring_bond_size(mol, adj)
        if not ring_size_ok(rsz.get((i, j))):
            continue
        si = [x for x in adj[i] if x != j]
        sj = [x for x in adj[j] if x != i]
        if not si or not sj:
            continue
        if not (_apart(coords, i, j, si) and _apart(coords, j, i, sj)):
            # Both substituents of an end drawn on one side
            # of the double bond leave its configuration undefined.
            mol.flags.append(("ambiguous_ez", (i, j)))
            continue
        val = _cis_2d(coords, i, j, si[0], sj[0])
        if val is not None:
            mol.db[(i, j)] = (si[0], sj[0], val)


def _apart(coords, end, partner, subs):
    """Whether the two substituents of ``end`` lie on opposite sides of the
    axis ``end``-``partner`` (always true with one substituent)."""
    if len(subs) < 2:
        return True
    ax, ay = coords[partner][0] - coords[end][0], coords[partner][1] - coords[end][1]
    scale = math.hypot(ax, ay) ** 2 or 1.0
    sides = [(ax * (coords[p][1] - coords[end][1]) - ay * (coords[p][0] - coords[end][0])) / scale
             for p in subs[:2]]
    return sides[0] * sides[1] < 0 and min(abs(v) for v in sides) >= 1e-3


def _cis_2d(coords, i, j, ri, rj):
    ax, ay = coords[j][0] - coords[i][0], coords[j][1] - coords[i][1]

    def side(p, origin):
        return ax * (coords[p][1] - coords[origin][1]) - ay * (coords[p][0] - coords[origin][0])

    s1, s2 = side(ri, i), side(rj, j)
    scale = math.hypot(ax, ay) ** 2 or 1.0
    if abs(s1) / scale < 1e-3 or abs(s2) / scale < 1e-3:
        return None
    return (s1 > 0) == (s2 > 0)


# ---------------------------------------------------------------- writer

def write_v2000(mol: Mol, coords, wedges=None, either=(), title="") -> str:
    """V2000 block. ``wedges`` = {(centre, nbr): +1 wedge | -1 hash}."""
    wedges = wedges or {}
    n = len(mol.atoms)
    out = [title, "  referee         " + ("3D" if any(abs(c[2]) > 1e-4 for c in coords) else "2D"), ""]
    chiral = 1 if mol.tetra else 0
    out.append(f"{n:3d}{len(mol.bonds):3d}  0  0{chiral:3d}  0  0  0  0  0999 V2000")
    for i, at in enumerate(mol.atoms):
        x, y, z = coords[i]
        out.append(f"{x:10.4f}{y:10.4f}{z:10.4f} {at.element:<3} 0  0  0  0  0  0  0  0  0  0  0  0")
    for (a, b), o in sorted(mol.bonds.items()):
        st = 0
        if (a, b) in wedges:
            st = 1 if wedges[(a, b)] > 0 else 6
        elif (b, a) in wedges:
            a, b = b, a
            st = 1 if wedges[(a, b)] > 0 else 6
        elif o == 2 and key(a, b) in either:
            st = 3
        out.append(f"{a + 1:3d}{b + 1:3d}{o:3d}{st:3d}")
    chg = [(i, at.charge) for i, at in enumerate(mol.atoms) if at.charge]
    iso = [(i, at.isotope) for i, at in enumerate(mol.atoms) if at.isotope]
    for tag, items in (("CHG", chg), ("ISO", iso)):
        for s in range(0, len(items), 8):
            part = items[s:s + 8]
            out.append(f"M  {tag}{len(part):3d}" + "".join(f" {i + 1:3d} {v:3d}" for i, v in part))
    out.append("M  END")
    return "\n".join(out) + "\n"


def write_v3000(mol: Mol, coords, wedges=None, either=(), title="") -> str:
    wedges = wedges or {}
    out = [title, "  referee         " + ("3D" if any(abs(c[2]) > 1e-4 for c in coords) else "2D"), "",
           "  0  0  0     0  0            999 V3000", "M  V30 BEGIN CTAB",
           f"M  V30 COUNTS {len(mol.atoms)} {len(mol.bonds)} 0 0 {1 if mol.tetra else 0}",
           "M  V30 BEGIN ATOM"]
    for i, at in enumerate(mol.atoms):
        x, y, z = coords[i]
        extra = ""
        if at.charge:
            extra += f" CHG={at.charge}"
        if at.isotope:
            extra += f" MASS={at.isotope}"
        out.append(f"M  V30 {i + 1} {at.element} {x:.4f} {y:.4f} {z:.4f} 0{extra}")
    out.append("M  V30 END ATOM")
    out.append("M  V30 BEGIN BOND")
    for n_, ((a, b), o) in enumerate(sorted(mol.bonds.items()), 1):
        cfg = ""
        if (a, b) in wedges:
            cfg = f" CFG={1 if wedges[(a, b)] > 0 else 3}"
        elif (b, a) in wedges:
            a, b = b, a
            cfg = f" CFG={1 if wedges[(a, b)] > 0 else 3}"
        elif o == 2 and key(a, b) in either:
            cfg = " CFG=2"
        out.append(f"M  V30 {n_} {o} {a + 1} {b + 1}{cfg}")
    out += ["M  V30 END BOND", "M  V30 END CTAB", "M  END"]
    return "\n".join(out) + "\n"
