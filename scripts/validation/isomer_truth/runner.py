"""Build items from truth and grade tool outputs (PROTOCOL T1/T2)."""
from __future__ import annotations

import hashlib
import time

from referee import cdxml as RX
from referee import identity as I
from referee import molfile as RM
from referee import smiles as RS
from referee.generator import drawing, permuted

READERS = {"smi": RS.parse, "mol": RM.parse, "mol3": RM.parse, "cdxml": RX.parse}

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
        for attempt in range(5):
            smi = RS.write(mol, seed=seed_of(name, f"{order}:smi:{attempt}"))
            parsed = RS.parse(smi)
            if not parsed.flags and I.identical(parsed, truth):
                inp["smi"] = smi
                break
        else:
            notes.append(f"{order}:smi_unwritable")
        inp["mol3d"] = RM.write_v2000(mol, xyz)
        for plane in range(3):
            c2, wedges = drawing(mol, xyz, plane)
            m2 = RM.write_v2000(mol, c2, wedges)
            if I.identical(RM.parse(m2), truth):
                inp["mol"] = m2
                inp["mol3"] = RM.write_v3000(mol, c2, wedges)
                inp["cdxml"] = RX.write(mol, c2, wedges)
                break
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
        res["flags"] = [f[0] for f in out.flags]
    if res["outcome"] != "correct":
        res["output"] = text[:4000]
    return res
