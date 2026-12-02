"""Round-trip check of chematic's annotated file I/O on third-party files.

For every MOL, SD and CDXML file under the given roots, this script:

1. reads it with ``chematic.AnnotatedMol`` (refusals are recorded, not fatal);
2. applies two edits: reverse the atom order (E1), and remove atom 0 (E2);
3. writes each edited document as V3000 and V2000 (and CDXML for CDXML inputs);
4. reads the written text back with chematic and compares it with the edited
   in-memory document, item by item (molecule properties, S-groups and their
   fields and index fields, conformer coordinates, atom/bond properties);
5. checks that every item that did not survive is named in the writer's
   ``omitted`` list (``silent`` losses are the failure this script looks for),
   and that every ``omitted`` entry names something that really did not survive;
6. reads the original and the E1 V3000 output with RDKit and compares the
   canonical SMILES, the S-group types and the SD data names, as an independent
   check. It also records whether RDKit's own read -> RenumberAtoms -> write ->
   read keeps the S-groups and molecule properties, for context.

The "vendor" of a CTfile record is the program field of header line 2
(columns 3-10), e.g. ``Marvin``, ``ChemDraw``, ``-ISIS-``, ``-INDIGO-``.

Usage::

    python scripts/validation/annotated_io_real_files.py --root DIR [--root DIR ...] \
        [--max-records 50] --output result.json

Run with the chematic wheel under test and RDKit importable.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
import time
from collections import Counter
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase

RDLogger.DisableLog("rdApp.*")
A = chematic.AnnotatedMol
COORD_TOL = 1e-3


# ------------------------------------------------------------ snapshots

def snapshot(doc) -> dict:
    """Flatten a document into ``{key: value}`` items named like ``omitted``."""
    items = {}
    for k, v in doc.properties:
        items[f"property {k}"] = v
    for i, (kind, atoms, bonds, parent, fields) in enumerate(doc.sgroups):
        items[f"sgroup {i}"] = (kind, tuple(atoms), tuple(bonds), parent)
        # A key can repeat (two BRKXYZ brackets), so each item holds a list.
        for k, v in fields:
            if v.strip():  # a blank value (e.g. QUERYOP of spaces) carries nothing
                items.setdefault(f"sgroup {i} field {k}", []).append(v.strip())
        for k, atoms_f, bonds_f, text in doc.sgroup_index_fields(i):
            items.setdefault(f"sgroup {i} field {k}", []).append(
                (tuple(atoms_f), tuple(bonds_f), (text or "").strip()))
    for c, (is_3d, points) in enumerate(doc.conformers):
        items[f"conformer {c}"] = (is_3d, [tuple(p) for p in points])
    for a in range(doc.atom_count):
        for k, v in doc.atom_properties(a):
            items[f"atom {a} property {k}"] = v
    # `ctfile:endpts` names source atoms; express it in current atom indices.
    source_to_current = {doc.atom_source(a)[1]: a for a in range(doc.atom_count)}
    for b in range(doc.bond_count):
        for k, v in doc.bond_properties(b):
            if k == "ctfile:endpts":
                v = tuple(source_to_current.get(int(t), -1) for t in v.split())
            items[f"bond {b} property {k}"] = v
    return items


def numbers(text: str) -> list[float] | None:
    try:
        return [float(t) for t in re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", text)]
    except ValueError:
        return None


def same(key: str, a, b) -> bool:
    if key.startswith("conformer"):
        (_, p1), (_, p2) = a, b
        if len(p1) != len(p2):
            return False
        # A flat 3D block reads back as 2D; compare coordinates only.
        return all(math.dist(x, y) <= COORD_TOL for x, y in zip(p1, p2))
    if key.endswith(("field BRKXYZ", "field FIELDDISP")) and isinstance(a, list) and isinstance(b, list):
        # V2000 columns round coordinates to 4 decimals.
        if len(a) != len(b):
            return False
        for x, y in zip(a, b):
            nx, ny = numbers(x), numbers(y)
            if nx is None or ny is None or len(nx) != len(ny):
                return False
            if any(abs(u - v) > 1e-4 for u, v in zip(nx, ny)):
                return False
        return True
    return a == b


def drop_sgroups(items: dict, dropped: set[int]) -> dict:
    """Re-key S-group items after removing whole S-groups the writer omitted."""
    if not dropped:
        return items
    out = {}
    keep = sorted({int(k.split()[1]) for k in items if k.startswith("sgroup ")} - dropped)
    new_index = {old: new for new, old in enumerate(keep)}
    for k, v in items.items():
        if not k.startswith("sgroup "):
            out[k] = v
            continue
        parts = k.split(" ", 2)
        old = int(parts[1])
        if old in dropped:
            continue
        if len(parts) == 2:
            kind, atoms, bonds, parent = v
            v = (kind, atoms, bonds, new_index.get(parent) if parent is not None else None)
        out[" ".join([parts[0], str(new_index[old])] + parts[2:])] = v
    return out


def unindexed(key: str) -> str:
    """Writers name atom/bond property omissions without the index."""
    return re.sub(r"^(atom|bond) \d+ ", r"\1 ", key)


def aliases(key: str) -> tuple[str, ...]:
    """Omission names that can account for `key`."""
    out = [key, unindexed(key)]
    m = re.fullmatch(r"sgroup (\d+) field (\S+)", key)
    if m:  # an index field that lost entries is reported as a removed reference
        out.append(f"sgroup {m[1]} removed reference {m[2]}")
    return tuple(out)


def covered(key: str, omitted: list[str]) -> bool:
    return any(k == o or k.startswith(o + " ") for o in omitted for k in aliases(key))


def compare(doc, written: str, omitted: list[str], reader) -> dict:
    expected = snapshot(doc)
    try:
        back = reader(written)
    except Exception as error:  # noqa: BLE001
        return {"reread": "refused", "error": str(error)[:300]}
    got = snapshot(back)
    whole = {int(o.split()[1]) for o in omitted if re.fullmatch(r"sgroup \d+", o)}
    expected_aligned = drop_sgroups(expected, whole)
    lost = sorted(k for k, v in expected_aligned.items() if k not in got or not same(k, v, got[k]))
    lost += sorted(f"sgroup {i}" for i in whole)
    silent = [k for k in lost if not covered(k, omitted)]
    # An omitted entry is accurate when it names something that did not survive.
    lost_set = set(lost)
    over = [o for o in omitted
            if not any(k == o or k.startswith(o + " ") for k0 in lost_set for k in aliases(k0))
            and not re.fullmatch(r"sgroup \d+", o)]
    added = sorted(k for k in got if k not in expected_aligned)
    return {"reread": "ok", "lost": len(lost), "omitted": len(omitted), "silent": silent,
            "over_reported": over, "added": added,
            "omitted_kinds": sorted({re.sub(r"\d+", "N", o) for o in omitted})}


# ------------------------------------------------------------ RDKit side

def rd_smiles(mol) -> str | None:
    if mol is None:
        return None
    try:
        m = Chem.Mol(mol)
        Chem.SanitizeMol(m)
        return Chem.MolToSmiles(m)
    except Exception:  # noqa: BLE001
        try:
            return Chem.MolToSmiles(mol, canonical=True)
        except Exception:  # noqa: BLE001
            return None


def rd_summary(mol) -> dict | None:
    if mol is None:
        return None
    return {"smiles": rd_smiles(mol),
            "sgroups": sorted(sg.GetProp("TYPE") for sg in Chem.GetMolSubstanceGroups(mol)),
            "props": sorted(p for p in mol.GetPropNames() if not p.startswith("_")),
            "title": mol.GetProp("_Name") if mol.HasProp("_Name") else "",
            "prop_values": {p: mol.GetProp(p) for p in mol.GetPropNames() if not p.startswith("_")}}


def rd_from_block(text: str):
    return Chem.MolFromMolBlock(text, sanitize=False, removeHs=False)


def rd_read(text: str, kind: str):
    if kind != "sdf":
        return rd_from_block(text)
    sup = Chem.SDMolSupplier()
    sup.SetData(text, sanitize=False, removeHs=False)
    return next(iter(sup), None)


def rdkit_own_roundtrip(mol) -> dict | None:
    """RDKit's own reorder-and-save path, for context only.

    Mirrors edit E1 (reverse atom order) with ``Chem.RenumberAtoms`` and a
    V3000 MolBlock write. Only S-groups are compared: a MolBlock carries no
    SD data items, so molecule properties are not comparable here.
    """
    if mol is None:
        return None
    n = mol.GetNumAtoms()
    try:
        moved = Chem.RenumberAtoms(mol, list(range(n))[::-1])
        back = rd_from_block(Chem.MolToV3KMolBlock(moved, kekulize=False))
    except Exception as error:  # noqa: BLE001
        return {"error": str(error)[:200]}
    before = rd_summary(mol)["sgroups"]
    return {"sgroups_before": len(before),
            "sgroups_after_renumber": len(Chem.GetMolSubstanceGroups(moved)),
            "sgroups_kept": rd_summary(back)["sgroups"] == before}


# ------------------------------------------------------------ driver

def vendor_of(block: str) -> str:
    lines = block.splitlines()
    if len(lines) < 2:
        return "unknown"
    program = lines[1][2:10].strip()
    return program or "blank"


def split_sdf(text: str) -> list[str]:
    records, cur = [], []
    for line in text.splitlines(keepends=True):
        cur.append(line)
        if line.strip() == "$$$$":
            records.append("".join(cur))
            cur = []
    if "".join(cur).strip():
        records.append("".join(cur))
    return records


def check_document(doc, kind: str, rd_original) -> dict:
    out = {"atoms": doc.atom_count, "sgroups": len(doc.sgroups), "properties": len(doc.properties),
           "conformers": len(doc.conformers)}
    n = doc.atom_count
    edits = {}
    try:
        e1, _ = doc.renumber_atoms(list(range(n))[::-1])
        edits["E1_reverse"] = e1
    except Exception as error:  # noqa: BLE001
        out["E1_reverse"] = {"edit": "refused", "error": str(error)[:200]}
    if n > 1:
        try:
            e2, info = doc.remove_atoms([0])
            edits["E2_remove_atom0"] = e2
            out["E2_dropped_sgroups"] = len(info["dropped_sgroups"])
        except Exception as error:  # noqa: BLE001
            out["E2_remove_atom0"] = {"edit": "refused", "error": str(error)[:200]}
    if kind == "sdf" and any(k not in ("_Name", "_MolFileComments") for k, _ in doc.properties):
        _, om = doc.to_molblock(v3000=True)
        sd = [k for k, _ in doc.properties if k not in ("_Name", "_MolFileComments")]
        out["sd_items_via_molblock_reported"] = all(f"property {k}" in om for k in sd)
    for name, ed in edits.items():
        res = {}
        for fmt, v3 in (("v3000", True), ("v2000", False)):
            try:
                if kind == "sdf":
                    # SD data items only fit in an SD record, so SD inputs go back to SDF.
                    text, per_record = A.to_sdf([ed], v3000=v3)
                    omitted = [o for rec, o in per_record if rec == 0]
                    reader = lambda t: A.from_sdf(t)[0]
                else:
                    text, omitted = ed.to_molblock(v3000=v3)
                    reader = A.from_molblock
            except Exception as error:  # noqa: BLE001
                res[fmt] = {"write": "refused", "error": str(error)[:200]}
                continue
            res[fmt] = compare(ed, text, omitted, reader)
            if name == "E1_reverse" and fmt == "v3000" and rd_original is not None:
                orig = rd_summary(rd_original)
                got = rd_summary(rd_read(text, kind))
                res["rdkit"] = {
                    "reads_output": got is not None,
                    "smiles_equal": got is not None and got["smiles"] == orig["smiles"],
                    "sgroup_types_equal": got is not None and got["sgroups"] == orig["sgroups"],
                    "props_equal": got is not None and got["props"] == orig["props"],
                    "title_equal": got is not None and got["title"] == orig["title"],
                    "prop_values_equal": got is not None and got["prop_values"] == orig["prop_values"],
                }
        if kind == "cdxml":
            try:
                text, omitted = ed.to_cdxml()
                res["cdxml"] = compare(ed, text, omitted, lambda t: A.from_cdxml(t)[0])
            except Exception as error:  # noqa: BLE001
                res["cdxml"] = {"write": "refused", "error": str(error)[:200]}
        out[name] = res
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", action="append", type=Path, required=True)
    ap.add_argument("--max-records", type=int, default=50)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    files = sorted(p for root in args.root for p in root.rglob("*")
                   if p.suffix.lower() in (".mol", ".sdf", ".cdxml") and p.is_file())
    records = []
    for path in files:
        raw = path.read_bytes()
        text = raw.decode("utf-8", errors="replace")
        kind = path.suffix.lower().lstrip(".")
        base = {"file": str(path), "sha256": hashlib.sha256(raw).hexdigest(), "kind": kind}
        if kind == "cdxml":
            try:
                docs = A.from_cdxml(text)
                error = None
            except Exception as e:  # noqa: BLE001
                docs, error = [], str(e)[:300]
            try:
                rd_mols = list(Chem.MolsFromCDXML(text, sanitize=False, removeHs=False))
            except Exception:  # noqa: BLE001
                rd_mols = []
            if error is not None:
                records.append({**base, "record": 0, "vendor": "ChemDraw/CDXML", "read": "refused",
                                "error": error, "rdkit_reads": bool(rd_mols)})
                continue
            # RDKit and chematic may list a page's fragments in different
            # orders, so the RDKit check is per file: the multiset of SMILES of
            # the original against that of chematic's reversed-order V3000 output.
            outputs = []
            for i, doc in enumerate(docs[: args.max_records]):
                rec = {**base, "record": i, "vendor": "ChemDraw/CDXML", "read": "ok",
                       "rdkit_reads": bool(rd_mols)}
                rec.update(check_document(doc, kind, None))
                records.append(rec)
                try:
                    e1, _ = doc.renumber_atoms(list(range(doc.atom_count))[::-1])
                    outputs.append(rd_smiles(rd_from_block(e1.to_molblock(v3000=True)[0])))
                except Exception:  # noqa: BLE001
                    outputs.append(None)
            if rd_mols and len(docs) <= args.max_records:
                records[-1]["rdkit_file_check"] = {
                    "fragments_rdkit": len(rd_mols), "fragments_chematic": len(docs),
                    "smiles_multiset_equal": sorted(map(str, (rd_smiles(m) for m in rd_mols)))
                    == sorted(map(str, outputs)),
                }
            continue
        blocks = split_sdf(text) if kind == "sdf" else [text]
        for i, block in enumerate(blocks[: args.max_records]):
            rec = {**base, "record": i, "vendor": vendor_of(block)}
            rd = rd_from_block(block) if kind == "mol" else None
            if kind == "sdf":
                rd = rd_read(block, kind)
            rec["rdkit_reads"] = rd is not None
            try:
                docs = A.from_sdf(block) if kind == "sdf" else [A.from_molblock(block)]
            except Exception as e:  # noqa: BLE001
                rec.update({"read": "refused", "error": str(e)[:300]})
                records.append(rec)
                continue
            if not docs:
                rec.update({"read": "empty"})
                records.append(rec)
                continue
            rec["read"] = "ok"
            rec.update(check_document(docs[0], kind, rd))
            rec["rdkit_own_roundtrip"] = rdkit_own_roundtrip(rd)
            records.append(rec)

    def tally(pred):
        return sum(1 for r in records if pred(r))

    lanes = [(e, f) for e in ("E1_reverse", "E2_remove_atom0") for f in ("v3000", "v2000", "cdxml")]
    summary = {
        "records": len(records), "files": len(files),
        "by_kind": dict(Counter(r["kind"] for r in records)),
        "by_vendor": dict(Counter(r["vendor"] for r in records).most_common()),
        "read_ok": tally(lambda r: r["read"] == "ok"),
        "read_refused": tally(lambda r: r["read"] == "refused"),
        "read_refused_rdkit_reads": tally(lambda r: r["read"] == "refused" and r["rdkit_reads"]),
        "with_sgroups": tally(lambda r: r.get("sgroups", 0) > 0),
        "lanes": {},
    }
    for e, f in lanes:
        rs = [r[e][f] for r in records if isinstance(r.get(e), dict) and f in r[e]]
        if not rs:
            continue
        summary["lanes"][f"{e}/{f}"] = {
            "documents": len(rs),
            "write_refused": sum(1 for x in rs if x.get("write") == "refused"),
            "reread_refused": sum(1 for x in rs if x.get("reread") == "refused"),
            "complete": sum(1 for x in rs if x.get("reread") == "ok" and x["lost"] == 0),
            "lossy_reported": sum(1 for x in rs if x.get("reread") == "ok" and x["lost"] and not x["silent"]),
            "silent_loss_documents": sum(1 for x in rs if x.get("silent")),
            "over_reported_documents": sum(1 for x in rs if x.get("over_reported")),
            "omitted_kinds": dict(Counter(k for x in rs for k in x.get("omitted_kinds", []))),
            "silent_kinds": dict(Counter(re.sub(r"\d+", "N", k) for x in rs for k in x.get("silent", []))),
        }
    rk = [r["E1_reverse"]["rdkit"] for r in records if isinstance(r.get("E1_reverse"), dict) and "rdkit" in r["E1_reverse"]]
    summary["rdkit_check_E1_v3000"] = {
        "documents": len(rk),
        "reads_output": sum(x["reads_output"] for x in rk),
        "smiles_equal": sum(x["smiles_equal"] for x in rk),
        "sgroup_types_equal": sum(x["sgroup_types_equal"] for x in rk),
        "props_equal": sum(x["props_equal"] for x in rk),
        "title_equal": sum(x["title_equal"] for x in rk),
        "prop_values_equal": sum(x["prop_values_equal"] for x in rk),
    }
    files = [r["rdkit_file_check"] for r in records if "rdkit_file_check" in r]
    summary["rdkit_check_cdxml_files"] = {
        "files": len(files),
        "same_fragment_count": sum(x["fragments_rdkit"] == x["fragments_chematic"] for x in files),
        "smiles_multiset_equal": sum(x["smiles_multiset_equal"] for x in files),
    }
    own = [r["rdkit_own_roundtrip"] for r in records if r.get("rdkit_own_roundtrip") and "error" not in r["rdkit_own_roundtrip"]]
    summary["rdkit_own_roundtrip"] = {
        "documents": len(own),
        "with_sgroups": sum(1 for x in own if x["sgroups_before"]),
        "sgroups_kept_when_present": sum(1 for x in own if x["sgroups_before"] and x["sgroups_kept"]),
        "sgroups_survive_renumber": sum(1 for x in own if x["sgroups_before"] and x["sgroups_after_renumber"]),
    }
    report = {
        "schema": "annotated-io-real-files/v1",
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "chematic": chematic.__version__, "rdkit": rdBase.rdkitVersion,
        "python": sys.version.split()[0],
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "summary": summary, "records": records,
    }
    args.output.write_text(json.dumps(report, indent=1, default=str) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
