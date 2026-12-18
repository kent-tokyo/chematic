"""Hard cases from the CIP Validation Suite (Hanson, Mayfield, Vainio, Yerin,
Musacchio, Redkin, J. Chem. Inf. Model. 2018, 58, doi:10.1021/acs.jcim.8b00324;
https://github.com/CIPValidationSuite/ValidationSuite, v1.0).

The suite gives each of its 300 structures three ways: SMILES, a 2D molfile
with wedges and a 3D molfile. The truth is the configuration read from the 3D
file; an entry enters only when all three encodings are the same molecule
(the authors' own cross-check, standing in for a third-party adjudicator,
PROTOCOL amendment 4). Axial (AT), helical (HE) and cumulene (TH3, TH5, CT4)
units are outside the referee's model and are excluded with that reason.
"""
from __future__ import annotations

import hashlib
import os

from . import molfile as RM
from . import smiles as RS
from .identity import cleanup, identical
from .model import fold_hydrogens

FILES = {
    "compounds.smi": "df178635c00b6c41fad820d2609fc4ff18403c63dec4e5c3e1756a6db5858059",
    "compounds_2d.sdf": "60c0fb2d2e6f8fb19bb83b8bd976231c440ad09cab173e4934b549176ce174b8",
    "compounds_3d.sdf": "28a000b36506dabe5a45f6d7672451c61c6e34f3e0f027f2599000d850273325",
}
UNREPRESENTED = {"AT", "HE", "TH3", "TH5", "CT4"}


def _blocks(path):
    with open(path) as fh:
        return [b for b in fh.read().split("$$$$\n") if b.strip()]


def verify(directory):
    for name, digest in FILES.items():
        with open(os.path.join(directory, name), "rb") as fh:
            got = hashlib.sha256(fh.read()).hexdigest()
        if got != digest:
            raise ValueError(f"{name}: sha256 {got} != pinned {digest}")


def _records(directory):
    verify(directory)
    with open(os.path.join(directory, "compounds.smi")) as fh:
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    b2 = _blocks(os.path.join(directory, "compounds_2d.sdf"))
    b3 = _blocks(os.path.join(directory, "compounds_3d.sdf"))
    if not (len(rows) == len(b2) == len(b3)):
        raise ValueError("suite files differ in length")
    return list(zip(rows, b2, b3))


def _case(row, x2, x3):
    smi, name = row[0], row[1]
    units = row[4] if len(row) > 4 else ""
    info = {"units": units, "rule": row[3] if len(row) > 3 else ""}
    if x2.splitlines()[0].strip() != name or x3.splitlines()[0].strip() != name:
        raise ValueError(f"{name}: files out of step")
    if set(filter(None, units.split(","))) & UNREPRESENTED:
        return name, None, {**info, "excluded": "unit_not_in_referee_model"}
    try:
        full = RM.parse(x3)
        m2 = RM.parse(x2)
        ms = RS.parse(smi)
    except Exception as exc:  # noqa: BLE001
        return name, None, {**info, "excluded": f"unreadable:{type(exc).__name__}"}
    truth = cleanup(fold_hydrogens(full.copy()))
    if not (identical(truth, m2) and identical(truth, ms)):
        return name, None, {**info, "excluded": "encodings_disagree"}
    truth.full = full
    truth.drawing2d = x2.split("M  END")[0] + "M  END\n"
    return name, truth, info


def load_case(directory, index):
    """Load one zero-based source record, including the standard hash checks."""
    records = _records(directory)
    if index < 0 or index >= len(records):
        raise IndexError("CIPVS record index out of range")
    return _case(*records[index])


def load(directory):
    """Yield (name, truth, info); truth is None when excluded (info says why)."""
    for record in _records(directory):
        yield _case(*record)
