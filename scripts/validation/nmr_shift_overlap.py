#!/usr/bin/env python3
"""How much of the NMR shift model's measured error rests on familiar molecules.

Uses the committed model tables and the same data as
`scripts/generators/train_nmr_shift_model.py`, and changes nothing. For the
reported half of nmrshiftdb2 it counts the structures and Murcko scaffolds that
also occur in the NMRexp molecules the model was fitted to, and splits the error
by that and by the kind of carbon.

    cargo build --release -p chematic-mol --example nmr_features
    pip install numpy scipy pyarrow rdkit==2026.9.3
    python3 scripts/validation/nmr_shift_overlap.py NMREXP.parquet NSDB.sd out.json
"""

import collections
import json
import struct
import sys
import tempfile
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "generators"))
import train_nmr_shift_model as train_model

RDLogger.DisableLog("rdApp.*")


def keys(smiles):
    """(structure without stereo, Murcko scaffold without stereo) or None."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    Chem.RemoveStereochemistry(mol)
    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    return Chem.MolToSmiles(mol), Chem.MolToSmiles(scaffold)


# As in crates/chematic-chem/src/nmr_predict.rs.
HETEROAROMATIC_WIDENING = {"13C": 1.48, "1H": 2.14}


def read_table(path):
    raw = path.read_bytes()

    def block(offset):
        value, count = struct.unpack_from("<fI", raw, offset)
        rows = struct.iter_unpack("<Qf", raw[offset + 8 : offset + 8 + 12 * count])
        return value, dict(rows), offset + 8 + 12 * count

    intercept, weights, offset = block(0)
    default, uncertainty, _ = block(offset)
    return intercept, weights, default, uncertainty


def carbon_class(mol, index):
    if mol is None or index >= mol.GetNumAtoms():
        return "unknown"
    atom = mol.GetAtomWithIdx(index)
    if atom.GetSymbol() != "C":
        return "unknown"
    if not atom.GetIsAromatic():
        return "aliphatic"
    for ring in mol.GetRingInfo().AtomRings():
        if index in ring:
            atoms = [mol.GetAtomWithIdx(i) for i in ring]
            if all(a.GetIsAromatic() for a in atoms) and any(
                a.GetSymbol() != "C" for a in atoms
            ):
                return "heteroaromatic"
    return "aromatic carbocycle"


def summary(rows):
    """rows: (absolute error, inside the stated uncertainty)."""
    if not rows:
        return {"shifts": 0}
    errors = np.array([e for e, _ in rows])
    return {
        "shifts": len(rows),
        "mae_ppm": round(float(errors.mean()), 3),
        "median_ppm": round(float(np.median(errors)), 3),
        "p90_ppm": round(float(np.quantile(errors, 0.9)), 3),
        "fraction_within_uncertainty": round(float(np.mean([w for _, w in rows])), 3),
    }


def evaluate(nucleus, stem, nmrexp, nsdb, pool):
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        book = train_model.Features()
        measured = train_model.load_nmrshiftdb(nsdb, nucleus, book, work)
        molecules = train_model.load_nmrexp(
            nmrexp, nucleus, book, work, {s for s, _ in measured}
        )
    training = [m[0] for m in molecules if not train_model.held_out(m[0])]
    reported = [(s, f) for s, f in measured if train_model.held_out_half(s)]
    train_keys = [k for k in pool.map(keys, training, 500) if k]
    structures = {s for s, _ in train_keys}
    scaffolds = {s for _, s in train_keys}

    # Atom numbers of the measured shifts are those of the SD block.
    blocks = nsdb.read_text(errors="replace").split("$$$$\n")
    with tempfile.TemporaryDirectory() as directory:
        records = {
            smiles: record
            for record, smiles, _ in train_model.dump(
                "sd", nsdb, Path(directory) / "nsdb.tsv"
            )
        }

    intercept, weights, default, uncertainty = read_table(
        train_model.DATA / f"{stem}.bin"
    )
    names = {index: key for key, index in book.ids.items()}
    groups = collections.defaultdict(list)
    molecule_count = collections.Counter()
    for smiles, found in reported:
        key = keys(smiles)
        if key is None:
            structure = scaffold = "unreadable by RDKit"
        else:
            structure = (
                "structure in training" if key[0] in structures else "new structure"
            )
            if not key[1]:
                scaffold = "no ring"
            elif key[1] in scaffolds:
                scaffold = "scaffold in training"
            else:
                scaffold = "new scaffold"
        molecule_count[structure] += 1
        molecule_count[scaffold] += 1
        mol = Chem.MolFromMolBlock(blocks[records[smiles]], removeHs=False)
        for carbon, shift in found:
            required = [names[i] for i in carbon.required]
            if not carbon.usable or any(k not in weights for k in required):
                continue
            predicted = intercept + sum(
                weights.get(names[i], 0.0) for i in carbon.features
            )
            error = abs(predicted - shift)
            kind = carbon_class(mol, carbon.index)
            width = uncertainty.get(carbon.kind, default)
            if kind == "heteroaromatic":
                width *= HETEROAROMATIC_WIDENING[nucleus]
            row = (error, error <= width)
            for name in ("all", structure, scaffold, kind, f"{scaffold} / {kind}"):
                groups[name].append(row)
    return {
        "training_molecules": len(training),
        "training_scaffolds": len(scaffolds),
        "evaluation_molecules": len(reported),
        "molecules_by_overlap": dict(sorted(molecule_count.items())),
        "errors": {name: summary(rows) for name, rows in sorted(groups.items())},
    }


def main():
    nmrexp, nsdb, output = (Path(p) for p in sys.argv[1:4])
    record = {
        "nmrexp_sha256": train_model.sha256(nmrexp),
        "nmrshiftdb_sha256": train_model.sha256(nsdb),
        "results": {},
    }
    with Pool() as pool:
        for nucleus, stem in train_model.NUCLEI.items():
            record["results"][nucleus] = evaluate(nucleus, stem, nmrexp, nsdb, pool)
            print(nucleus, json.dumps(record["results"][nucleus]), flush=True)
    output.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
