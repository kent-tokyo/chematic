#!/usr/bin/env python3
"""A fixed NMR evaluation set that no training run may see.

The set is nmrshiftdb2 molecules (from the half that never chose a threshold)
whose Murcko scaffold appears in no NMRexp record and in no molecule of the
other half. Only SHA-256 digests are committed, and
``train_nmr_shift_model.py`` drops every molecule with one of the scaffolds, so
later models are still measured on unseen scaffolds.

    cargo build --release -p chematic-mol --example nmr_features
    python scripts/validation/nmr_frozen_eval.py select NMREXP.parquet NSDB.sd
    python scripts/validation/nmr_frozen_eval.py measure NSDB.sd

``select`` was run once; running it again would replace the frozen set.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import chematic

ROOT = Path(__file__).resolve().parents[2]
FROZEN = ROOT / "validation/nmr_frozen_eval_v1.json"
RESULT = ROOT / "validation/results/nmr_frozen_eval-v1.json"
DUMPER = ROOT / "target/release/examples/nmr_features"
NUCLEI = ("13C", "1H")


def digest(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def scaffold(smiles: str) -> "str | None":
    """chematic's Murcko scaffold SMILES; ``None`` for unreadable or acyclic."""
    try:
        return chematic.from_smiles(smiles).rdkit_murcko_scaffold() or None
    except ValueError:
        return None


def frozen_scaffolds() -> frozenset:
    return frozenset(json.loads(FROZEN.read_text())["scaffold_sha256"])


def measured_molecules(path: Path):
    """(record, smiles, {nucleus: {atom: shift}}) of nmrshiftdb2, as training reads it."""
    blocks = path.read_text(errors="replace").split("$$$$\n")
    with tempfile.NamedTemporaryFile("w+") as out:
        subprocess.run([DUMPER, "sd", path], stdout=out, check=True)
        out.seek(0)
        lines = out.read().splitlines()
    for line in lines:
        record, smiles, _ = line.split("\t")
        block = blocks[int(record)]
        if "<Program>" in block:
            continue
        spectra = {}
        for nucleus in NUCLEI:
            parts = block.split(f"> <Spectrum {nucleus}")
            if len(parts) < 2:
                continue
            shifts: dict[int, list[float]] = {}
            for item in parts[1].split("\n")[1].split("|"):
                fields = item.split(";")
                if len(fields) >= 3 and fields[2].strip().isdigit():
                    shifts.setdefault(int(fields[2]), []).append(float(fields[0]))
            limit = 3.0 if nucleus == "13C" else 0.5
            spectra[nucleus] = {a: sum(v) / len(v) for a, v in shifts.items()
                                if max(v) - min(v) < limit}
        if spectra:
            yield int(record), smiles, block, spectra


def select(parquet: Path, sd: Path) -> None:
    import pyarrow.parquet as pq

    def tuned(smiles: str) -> bool:  # train_nmr_shift_model.held_out_half is False
        return hashlib.sha256(smiles.encode()).digest()[1] % 2 != 0

    molecules = list(measured_molecules(sd))
    candidates = {}
    excluded = set()
    for record, smiles, _, _ in molecules:
        found = scaffold(smiles)
        if found is None:
            continue
        if tuned(smiles):
            excluded.add(found)
        else:
            candidates[record] = (smiles, found)
    wanted = {found for _, found in candidates.values()}
    seen_structures: set[str] = set()
    table = pq.ParquetFile(parquet)
    for group in range(table.num_row_groups):
        column = table.read_row_group(group, columns=["SMILES"]).column(0)
        for smiles in set(column.to_pylist()):
            if not smiles or smiles in seen_structures:
                continue
            seen_structures.add(smiles)
            try:
                mol = chematic.from_smiles(smiles.split()[0])
                seen_structures.add(mol.smiles)
                found = mol.rdkit_murcko_scaffold()
            except ValueError:
                continue
            if found in wanted:
                excluded.add(found)
        print(group + 1, table.num_row_groups, file=sys.stderr, flush=True)
    kept = {record: (s, f) for record, (s, f) in candidates.items()
            if f not in excluded and s not in seen_structures
            and chematic.from_smiles(s).smiles not in seen_structures}
    FROZEN.write_text(json.dumps({
        "schema_version": 1,
        "source": "nmrshiftdb2withsignals.sd",
        "source_sha256": hashlib.sha256(sd.read_bytes()).hexdigest(),
        "records": sorted(kept),
        "scaffold_sha256": sorted({digest(f) for _, f in kept.values()}),
    }, separators=(",", ":")) + "\n")


def measure(sd: Path) -> None:
    frozen = json.loads(FROZEN.read_text())
    if hashlib.sha256(sd.read_bytes()).hexdigest() != frozen["source_sha256"]:
        sys.exit("not the nmrshiftdb2 file the set was chosen from")
    wanted = set(frozen["records"])
    errors = {nucleus: [] for nucleus in NUCLEI}
    shifts = dict.fromkeys(NUCLEI, 0)
    molecules = dict.fromkeys(NUCLEI, 0)
    for record, _, block, spectra in measured_molecules(sd):
        if record not in wanted:
            continue
        mol = chematic.from_mol_block(block)
        for nucleus, measured in spectra.items():
            predicted = {atom: p["shift"] for p in
                         chematic.predict_nmr_shifts(mol, nucleus)["predictions"]
                         for atom in p["atoms"]}
            molecules[nucleus] += bool(measured)
            shifts[nucleus] += len(measured)
            errors[nucleus] += [abs(predicted[a] - v) for a, v in measured.items() if a in predicted]
    results = {}
    for nucleus, values in errors.items():
        values.sort()
        results[nucleus] = {
            "molecules": molecules[nucleus],
            "shifts": shifts[nucleus],
            "estimated": len(values),
            "mae_ppm": round(sum(values) / len(values), 3),
            "median_ppm": round(values[len(values) // 2], 3),
            "p90_ppm": round(values[int(len(values) * 0.9)], 3),
        }
    record = {"schema_version": 1, "set": FROZEN.name,
              "method": chematic.predict_nmr_shifts(chematic.from_smiles("CC"), "13C")["method"],
              "results": results}
    RESULT.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(results))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("command", choices=("select", "measure"))
    parser.add_argument("files", type=Path, nargs="+")
    args = parser.parse_args()
    (select if args.command == "select" else measure)(*args.files)
    return 0


if __name__ == "__main__":
    sys.exit(main())
