#!/usr/bin/env python3
"""Rescan a PubChem CID-SMILES prefix: chematic vs RDKit atom count and Morgan bits.

Each row of the gzip TSV (``CID<TAB>SMILES``) in ``[start, end)`` is parsed
by RDKit (``Chem.MolFromSmiles``) and chematic (``chematic.from_smiles``).
Rows are classified as:

* ``rdkit_error``: RDKit returns ``None`` or raises (not a chematic result).
* ``chematic_error``: chematic raises on a molecule RDKit accepts.
* ``rdkit_num_atoms_mismatch``: ``Mol.rdkit_num_atoms()`` differs from
  ``GetNumAtoms()`` (RDKit-compatible accessor disagrees).
* ``fingerprint_mismatch``: radius-2, 2,048-bit Morgan bits differ
  (``rdkit_ecfp_config`` vs ``GetMorganGenerator``).
* ``explicit_h_model``: informational. ``Mol.atom_count`` keeps explicit
  ``[H]`` atoms (chematic's graph model) while RDKit removed them; the
  RDKit-compatible count and fingerprint both agree.

Writes one JSON summary with per-category counts and every non-ok row.
"""
from __future__ import annotations

import argparse
import collections
import gzip
import hashlib
import json
import sys
import time

import chematic
import rdkit
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True, help="gzip CID<TAB>SMILES prefix")
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--end", type=int, required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    RDLogger.DisableLog("rdApp.*")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    counts: collections.Counter[str] = collections.Counter()
    rows = []
    source_hash = hashlib.sha256()
    t0 = time.perf_counter()
    index = -1
    seen = 0
    with gzip.open(args.input, "rb") as src:
        for line in src:
            index += 1
            if index < args.start:
                continue
            if index >= args.end:
                break
            seen += 1
            source_hash.update(line)
            cid_b, smi_b = line.rstrip(b"\r\n").split(b"\t", 1)
            smiles = smi_b.decode("utf-8")
            row = {"source_index": index, "cid": int(cid_b), "smiles": smiles}
            try:
                mol = Chem.MolFromSmiles(smiles)
                if mol is None:
                    raise ValueError("RDKit returned None")
                rdkit_fp = DataStructs.BitVectToBinaryText(gen.GetFingerprint(mol))
                rdkit_atoms = mol.GetNumAtoms()
            except Exception as exc:  # noqa: BLE001 - classified, not hidden
                counts["rdkit_error"] += 1
                rows.append({**row, "reason": "rdkit_error", "error": str(exc)[:300]})
                continue
            try:
                cm = chematic.from_smiles(smiles)
                compat_atoms = cm.rdkit_num_atoms()
                chematic_fp = cm.rdkit_ecfp_config(2, 2048)
                graph_atoms = cm.atom_count
            except Exception as exc:  # noqa: BLE001
                counts["chematic_error"] += 1
                rows.append({
                    **row, "reason": "chematic_error",
                    "error_type": type(exc).__name__, "error": str(exc)[:300],
                })
                continue
            reason = None
            if compat_atoms != rdkit_atoms:
                reason = "rdkit_num_atoms_mismatch"
            elif chematic_fp != rdkit_fp:
                reason = "fingerprint_mismatch"
            if reason is not None:
                counts[reason] += 1
                rows.append({
                    **row, "reason": reason, "rdkit_atoms": rdkit_atoms,
                    "chematic_rdkit_num_atoms": compat_atoms,
                    "chematic_atom_count": graph_atoms,
                })
                continue
            if graph_atoms != rdkit_atoms:
                counts["explicit_h_model"] += 1
                rows.append({
                    **row, "reason": "explicit_h_model", "rdkit_atoms": rdkit_atoms,
                    "chematic_atom_count": graph_atoms,
                })
            counts["ok"] += 1
    summary = {
        "start": args.start,
        "end": args.end,
        "rows_seen": seen,
        "counts": dict(counts),
        "source_sha256": source_hash.hexdigest(),
        "rdkit_version": rdkit.__version__,
        "chematic_version": chematic.__version__,
        "seconds": round(time.perf_counter() - t0, 1),
        "rows": rows,
    }
    with open(args.output, "w") as fh:
        json.dump(summary, fh, indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "rows"}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
