"""wwPDB Chemical Component Dictionary (components.cif) -> truth molecules.

Streams ``components.cif`` (optionally .gz) block by block; no toolkit.
Truth = CCD bonds/charges + stereo from the *ideal* coordinates; the model
coordinates and the CCD R/S/E/Z flags are used only for exclusion checks.
"""
from __future__ import annotations

import gzip

from .geometry import db_from_coords, tetra_from_coords
from .identity import cleanup, stereo_equal
from .model import Atom, Mol, fold_hydrogens

ORDER = {"SING": 1, "DOUB": 2, "TRIP": 3}
ORGANIC = {"H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Se", "Br", "I"}


def _tokens(lines):
    """mmCIF tokenizer over one data block's lines."""
    i = 0
    n = len(lines)
    while i < n:
        ln = lines[i]
        if ln.startswith(";"):
            buf = [ln[1:]]
            i += 1
            while i < n and not lines[i].startswith(";"):
                buf.append(lines[i])
                i += 1
            i += 1
            yield "\n".join(buf).strip()
            continue
        j = 0
        m = len(ln)
        while j < m:
            c = ln[j]
            if c.isspace():
                j += 1
                continue
            if c == "#":
                break
            if c in "'\"":
                k = j + 1
                while k < m and not (ln[k] == c and (k + 1 == m or ln[k + 1].isspace())):
                    k += 1
                yield ln[j + 1:k]
                j = k + 1
                continue
            k = j
            while k < m and not ln[k].isspace():
                k += 1
            yield ln[j:k]
            j = k
        i += 1


def parse_block(lines) -> dict:
    """Return {'items': {tag: value}, 'loops': {category: [row dicts]}}."""
    toks = list(_tokens(lines))
    items, loops = {}, {}
    i = 0
    while i < len(toks):
        t = toks[i]
        if t == "loop_":
            tags = []
            i += 1
            while i < len(toks) and toks[i].startswith("_"):
                tags.append(toks[i])
                i += 1
            rows = []
            while i < len(toks) and not toks[i].startswith("_") and toks[i] != "loop_" \
                    and not toks[i].startswith("data_"):
                rows.append(dict(zip(tags, toks[i:i + len(tags)])))
                i += len(tags)
            cat = tags[0].split(".")[0] if tags else ""
            loops[cat] = rows
            continue
        if t.startswith("_") and i + 1 < len(toks):
            items[t] = toks[i + 1]
            i += 2
            continue
        i += 1
    return {"items": items, "loops": loops}


def iter_blocks(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        name, buf = None, []
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln.startswith("data_"):
                if name is not None:
                    yield name, buf
                name, buf = ln[5:], []
            else:
                buf.append(ln)
        if name is not None:
            yield name, buf


def _float(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def build(block: dict):
    """Return (truth Mol, info dict) or (None, {'excluded': reason})."""
    items, loops = block["items"], block["loops"]
    atoms = loops.get("_chem_comp_atom")
    if atoms is None and "_chem_comp_atom.atom_id" in items:
        atoms = [{k: v for k, v in items.items() if k.startswith("_chem_comp_atom.")}]
    bonds = loops.get("_chem_comp_bond")
    if bonds is None and "_chem_comp_bond.atom_id_1" in items:
        bonds = [{k: v for k, v in items.items() if k.startswith("_chem_comp_bond.")}]
    if not atoms:
        return None, {"excluded": "no_atoms"}
    if items.get("_chem_comp.pdbx_ideal_coordinates_missing_flag", "N") == "Y":
        return None, {"excluded": "ideal_coordinates_missing"}
    mol = Mol()
    ideal, model, idx, flags = [], [], {}, {}
    for row in atoms:
        el = row["_chem_comp_atom.type_symbol"].capitalize()
        if el not in ORGANIC:
            return None, {"excluded": "element"}
        chg = int(_float(row.get("_chem_comp_atom.charge")) or 0)
        i = mol.add_atom(Atom(el, chg))
        idx[row["_chem_comp_atom.atom_id"]] = i
        p = tuple(_float(row.get(f"_chem_comp_atom.pdbx_model_Cartn_{a}_ideal")) for a in "xyz")
        q = tuple(_float(row.get(f"_chem_comp_atom.model_Cartn_{a}")) for a in "xyz")
        if None in p:
            return None, {"excluded": "ideal_coordinates_missing"}
        ideal.append(p)
        model.append(q if None not in q else None)
        flags[i] = row.get("_chem_comp_atom.pdbx_stereo_config", "N")
    for row in bonds or []:
        o = ORDER.get(row["_chem_comp_bond.value_order"].upper())
        if o is None:
            return None, {"excluded": "bond_order"}
        mol.add_bond(idx[row["_chem_comp_bond.atom_id_1"]], idx[row["_chem_comp_bond.atom_id_2"]], o)
    # H counts: CCD lists every hydrogen explicitly.
    amb = []
    mol.tetra = tetra_from_coords(mol, ideal, amb)
    mol.db = db_from_coords(mol, ideal, amb)
    info = {"heavy_atoms": sum(1 for a in mol.atoms if a.element != "H"),
            "initial_date": items.get("_chem_comp.pdbx_initial_date"),
            "status": items.get("_chem_comp.pdbx_release_status"),
            "type": items.get("_chem_comp.type")}
    mol.coords = ideal
    truth = cleanup(fold_hydrogens(mol.copy()))
    full = mol.copy()  # with explicit H, for 3D inputs
    stereo_atoms_amb = [e for e in amb]
    if stereo_atoms_amb:
        # an eligible element too flat to read is only a problem if it
        # could be stereogenic; keep it simple and exclude.
        return None, {**info, "excluded": "ambiguous_geometry"}
    if all(m is not None for m in model):
        mm = mol.copy()
        mm.coords = None
        mm.tetra = tetra_from_coords(mol, model)
        mm.db = db_from_coords(mol, model)
        other = cleanup(fold_hydrogens(mm))
        ident = {i: i for i in range(len(truth.atoms))}
        if not stereo_equal(truth, other, ident):
            return None, {**info, "excluded": "ideal_model_disagree"}
    # consistency with CCD flags on which atoms are stereo (not labels)
    heavy_index = _heavy_index(mol)
    flagged = {heavy_index[i] for i, f in flags.items() if f in ("R", "S") and i in heavy_index}
    ours = set(truth.tetra)
    info["ccd_flag_only"] = sorted(flagged - ours)
    info["referee_only"] = sorted(ours - flagged)  # e.g. ring cis/trans, r/s
    if flagged - ours:
        return None, {**info, "excluded": "ccd_flags_disagree"}
    truth.full = full
    return truth, info


def _heavy_index(mol: Mol) -> dict:
    """Index map from the unfolded molecule to the H-folded one."""
    adj = mol.adjacency()
    out, k = {}, 0
    for i, at in enumerate(mol.atoms):
        if at.element == "H" and at.isotope == 0 and at.charge == 0 and len(adj[i]) == 1 \
                and mol.atoms[adj[i][0]].element != "H":
            continue
        out[i] = k
        k += 1
    return out
