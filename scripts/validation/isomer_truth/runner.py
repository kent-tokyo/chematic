"""Build items from truth and grade tool outputs (PROTOCOL T1/T2)."""
from __future__ import annotations

import hashlib
import subprocess
import time

from referee import cdxml as RX
from referee import identity as I
from referee import molfile as RM
from referee import smiles as RS
from referee.generator import drawing, permuted


def _smi(text):
    return RS.parse(text.strip().split()[0])


READERS = {"smi": _smi, "mol": RM.parse, "mol3": RM.parse, "cdxml": RX.parse}

PATHS = [("smi", "smi"), ("smi", "mol"), ("smi", "mol3"), ("mol", "smi"), ("mol3d", "smi"),
         ("mol3", "smi"), ("mol", "mol3"), ("mol3", "mol"), ("cdxml", "smi"), ("cdxml", "mol"),
         ("mol", "cdxml"), ("smi", "cdxml")]


def seed_of(name: str, salt: str) -> int:
    return int(hashlib.sha256(f"{name}:{salt}".encode()).hexdigest()[:8], 16)


def make_inputs(name, truth, coords3d):
    """Inputs per atom order: {'orig'|'perm': {fmt: text}} + exclusion notes."""
    out, notes = {}, []
    for order in ("orig", "perm"):
        if order == "orig":
            mol, xyz = truth, coords3d
        else:
            mol, perm = permuted(truth, seed_of(name, "perm"))
            xyz = [None] * len(coords3d)
            for old, new in enumerate(perm):
                xyz[new] = coords3d[old]
        inp = {}
        for attempt in range(20):
            try:
                smi = RS.write(mol, seed=seed_of(name, f"{order}:smi:{attempt}"))
            except RS.Unsupported:
                continue  # e.g. E/Z whose only single bonds close rings in this order
            parsed = RS.parse(smi)
            if not parsed.flags and I.identical(parsed, truth):
                inp["smi"] = smi
                break
        else:
            notes.append(f"{order}:smi_unwritable")
        full = getattr(truth, "full", None)
        if full is not None:
            fmol = full if order == "orig" else permuted(full, seed_of(name, "perm3d"))[0]
            m3 = RM.write_v2000(fmol, fmol.coords)
        else:
            m3 = RM.write_v2000(mol, xyz)
        if I.identical(RM.parse(m3), truth):
            inp["mol3d"] = m3
        else:
            notes.append(f"{order}:mol3d_unreadable")
        for plane in range(3):
            c2, wedges = drawing(mol, xyz, plane)
            m2 = RM.write_v2000(mol, c2, wedges)
            if I.identical(RM.parse(m2), truth):
                inp["mol"] = m2
                inp["mol3"] = RM.write_v3000(mol, c2, wedges)
                inp["cdxml"] = RX.write(mol, c2, wedges)
                break
        else:
            source = getattr(truth, "drawing2d", None)
            if order == "orig" and source is not None:
                # hard cases: the source's own 2D drawing (already checked
                # identical to the truth); no V3000/CDXML rewrite of it
                inp["mol"] = source
                notes.append(f"{order}:drawing_from_source")
            else:
                notes.append(f"{order}:drawing_unreadable")
        out[order] = inp
    return out, notes


def grade_path(adapter, truth, inputs, src, dst):
    if src not in inputs:
        return {"outcome": "excluded_input"}
    fmt_in = "mol" if src == "mol3d" else src
    t0 = time.perf_counter()
    try:
        text = adapter.convert(fmt_in, inputs[src], dst)
    except (TimeoutError, subprocess.TimeoutExpired):
        return {"outcome": "timeout"}
    except Exception as exc:  # noqa: BLE001
        return {"outcome": "failed", "error": f"{type(exc).__name__}: {exc}"[:200]}
    dt = time.perf_counter() - t0
    if dt > 60:
        return {"outcome": "timeout"}
    try:
        out = READERS[dst](text)
    except Exception as exc:  # noqa: BLE001
        return {"outcome": "failed", "error": f"unreadable output: {exc}"[:200], "output": text[:2000]}
    res = I.grade(truth, out)
    if out.flags:
        res["flags"] = sorted({f[0] for f in out.flags})
        if res["outcome"] == "stereo_loss" and (
                "ambiguous_wedge" in res["flags"] or "ambiguous_ez" in res["flags"]):
            res["outcome"] = "ambiguous_drawing"
    if res["outcome"] != "correct":
        res["output"] = text[:8000]
    return res
