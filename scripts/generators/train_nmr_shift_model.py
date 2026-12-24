#!/usr/bin/env python3
"""Fit the additive 1H / 13C shift model of `chematic_chem::nmr_predict`.

Needs numpy, scipy and pyarrow, and two downloads that are not committed:

* NMRexp_10to24_1_1004.parquet (CC BY 4.0, https://zenodo.org/records/17296666)
  -- the only data the coefficients are fitted to.
* nmrshiftdb2withsignals.sd (https://sourceforge.net/projects/nmrshiftdb2/)
  -- measured spectra, used only to measure the error. No coefficient is
  fitted to them; one number per nucleus, the factor that widens the
  uncertainties, comes from half of the molecules and the error is reported on
  the other half.

    cargo build --release -p chematic-mol --example nmr_features
    python3 scripts/generators/train_nmr_shift_model.py NMREXP.parquet NSDB.sd

NMRexp does not say which atom gives which peak. The fit starts from textbook
guesses, assigns the sorted peaks to the sorted estimates, refits and repeats.

A 13C record is used when it has one peak per set of equivalent carbons. A 1H
record is used when its hydrogen count equals the number of hydrogens on carbon,
so merged multiplets are kept; each hydrogen takes one of the sorted shifts.
"""

from __future__ import annotations

import argparse
import array
import ast
import collections
import hashlib
import json
import random
import struct
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import scipy.sparse as sparse

ROOT = Path(__file__).resolve().parents[2]
DUMPER = ROOT / "target/release/examples/nmr_features"
DATA = ROOT / "crates/chematic-chem/src/nmr_data"
RECORD = ROOT / "validation/results/nmr_shift_model-nmrexp-2.json"

NUCLEI = {"13C": "c13", "1H": "h1"}
SAMPLE = {"13C": 200_000, "1H": 400_000}
MIN_ROWS = 8
OUTLIER = {"13C": 12.0, "1H": 1.2}
ROUNDS = 10
RIDGE = 1.5
TARGET_MAE = {"13C": 5.5, "1H": 0.36}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def held_out(smiles: str) -> bool:
    """One molecule in ten, chosen by name, never used for fitting."""
    return hashlib.sha256(smiles.encode()).digest()[0] % 10 == 0


def held_out_half(smiles: str) -> bool:
    """The half of the measured molecules the error is reported on."""
    return hashlib.sha256(smiles.encode()).digest()[1] % 2 == 0


class Features:
    """Feature lists of many carbons in one flat array."""

    def __init__(self) -> None:
        self.ids: dict[int, int] = {}

    def index(self, text: str) -> int:
        return self.ids.setdefault(int(text, 16), len(self.ids))


class Carbon:
    __slots__ = (
        "index",
        "cls",
        "hydrogens",
        "kind",
        "usable",
        "required",
        "features",
        "prior",
    )

    def __init__(self, text: str, book: Features) -> None:
        index, cls, hydrogens, kind, usable, required, features, p13, p1 = text.split(
            ":"
        )
        self.index = int(index)
        self.cls = int(cls)
        self.hydrogens = int(hydrogens)
        self.kind = int(kind, 16)
        self.usable = usable == "1"
        self.required = array.array("i", (book.index(k) for k in required.split(",")))
        self.features = array.array("i", (book.index(k) for k in features.split(",")))
        self.prior = {"13C": float(p13), "1H": float(p1)}


def dump(mode: str, path: Path, out: Path):
    with out.open("w") as handle:
        subprocess.run([DUMPER, mode, path], stdout=handle, check=True)
    with out.open() as handle:
        for line in handle:
            record, smiles, carbons = line.rstrip("\n").split("\t")
            yield int(record), smiles, carbons.split(";")


def nmrexp_peaks(nucleus: str, text: str):
    """13C: sorted shifts. 1H: sorted (shift, hydrogens)."""
    try:
        peaks = ast.literal_eval(text)
        if nucleus == "13C":
            values = sorted(float(p[0]) for p in peaks)
            return values if all(-20 < v < 240 for v in values) else None
        values = sorted(((p[3] + p[4]) / 2, int(p[2].rstrip("H"))) for p in peaks)
        return values if all(-2 < s < 16 and 0 < n <= 40 for s, n in values) else None
    except (ValueError, TypeError, SyntaxError, IndexError, KeyError, AttributeError):
        return None


def load_nmrexp(
    parquet: Path, nucleus: str, book: Features, work: Path, exclude: set[str]
):
    rows = []
    table = pq.ParquetFile(parquet)
    for group in range(table.num_row_groups):
        part = table.read_row_group(
            group, columns=["SMILES", "NMR_type", "NMR_processed"]
        )
        for smiles, kind, peaks in zip(*(part.column(i).to_pylist() for i in range(3))):
            if kind == f"{nucleus} NMR" and smiles and peaks and "." not in smiles:
                rows.append((smiles, peaks))
    random.Random(1).shuffle(rows)
    rows = rows[: SAMPLE[nucleus]]
    source = work / "rows.smi"
    source.write_text("".join(f"{s.split()[0]}\n" for s, _ in rows))
    molecules = []
    for record, smiles, carbons in dump("smiles", source, work / "rows.tsv"):
        if smiles in exclude:
            continue
        peaks = nmrexp_peaks(nucleus, rows[record][1])
        if peaks is None:
            continue
        classes: dict[int, list[Carbon]] = {}
        for text in carbons:
            carbon = Carbon(text, book)
            if nucleus == "13C" or carbon.hydrogens:
                classes.setdefault(carbon.cls, []).append(carbon)
        atoms = [
            (c[0], len(c) * c[0].hydrogens if nucleus == "1H" else 1)
            for c in classes.values()
        ]
        if nucleus == "1H":
            # One value per hydrogen on both sides.
            peaks = [shift for shift, count in peaks for _ in range(count)]
        if not atoms or len(peaks) != sum(n for _, n in atoms):
            continue
        molecules.append((smiles, atoms, peaks))
    return molecules


def load_nmrshiftdb(path: Path, nucleus: str, book: Features, work: Path):
    """Measured, assigned shifts: (smiles, [(carbon, shift)])."""
    blocks = path.read_text(errors="replace").split("$$$$\n")
    molecules = []
    for record, smiles, carbons in dump("sd", path, work / "nsdb.tsv"):
        block = blocks[record]
        parts = block.split(f"> <Spectrum {nucleus}")
        if "<Program>" in block or len(parts) < 2:
            continue
        shifts = collections.defaultdict(list)
        for item in parts[1].split("\n")[1].split("|"):
            fields = item.split(";")
            if len(fields) >= 3 and fields[2].strip().isdigit():
                shifts[int(fields[2])].append(float(fields[0]))
        found = []
        for text in carbons:
            carbon = Carbon(text, book)
            values = shifts.get(carbon.index)
            spread = 3.0 if nucleus == "13C" else 0.5
            if values and max(values) - min(values) < spread:
                found.append((carbon, sum(values) / len(values)))
        if found:
            molecules.append((smiles, found))
    return molecules


def feature_matrix(lists, size: int):
    """One row per list of feature numbers, repeated features counted."""
    indices = array.array("i")
    pointers = array.array("q", [0])
    for features in lists:
        indices.extend(features)
        pointers.append(len(indices))
    matrix = sparse.csr_matrix(
        (
            np.ones(len(indices)),
            np.frombuffer(indices, np.int32),
            np.frombuffer(pointers, np.int64),
        ),
        shape=(len(pointers) - 1, size),
    )
    matrix.sum_duplicates()
    return matrix


class Peaks:
    """Molecules with unassigned peaks, one matrix row per set of atoms."""

    def __init__(self, molecules, nucleus: str, size: int) -> None:
        self.carbons = [c for _, atoms, _ in molecules for c, _ in atoms]
        self.matrix = feature_matrix((c.features for c in self.carbons), size)
        self.counts = np.array([n for _, atoms, _ in molecules for _, n in atoms])
        molecule = np.repeat(
            np.arange(len(molecules)), [len(atoms) for _, atoms, _ in molecules]
        )
        # One slot per peak: the row it belongs to and that row's molecule.
        self.row_of = np.repeat(np.arange(len(self.carbons)), self.counts)
        self.molecule_of = molecule[self.row_of]
        self.peaks = np.array([p for _, _, peaks in molecules for p in peaks])
        self.prior = np.array([c.prior[nucleus] for c in self.carbons])

    def assign(self, estimate) -> np.ndarray:
        """The mean peak of each row, giving each molecule's sorted peaks to
        its atoms in the order of their estimates."""
        assigned = np.empty(len(self.peaks))
        assigned[np.lexsort((estimate[self.row_of], self.molecule_of))] = self.peaks
        return np.bincount(self.row_of, assigned, len(self.carbons)) / self.counts


class Model:
    """Weighted ridge regression, refitted without the worst rows."""

    def __init__(self, data: Peaks, nucleus: str, size: int) -> None:
        seen = (data.matrix > 0).T @ data.counts.astype(float)
        kept = np.flatnonzero(seen >= MIN_ROWS)
        matrix = data.matrix[:, kept]
        estimate = data.prior
        for _ in range(ROUNDS):
            target = data.assign(estimate)
            self.intercept = float(np.median(target))
            residual = target - self.intercept
            keep = np.ones(len(target), bool)
            for _ in range(3):
                weight = sparse.diags((data.counts * keep).astype(float))
                normal = (matrix.T @ weight @ matrix).toarray()
                normal[np.diag_indices_from(normal)] += RIDGE**2
                weights = np.linalg.solve(normal, matrix.T @ (weight @ residual))
                keep = abs(residual - matrix @ weights) < OUTLIER[nucleus]
            estimate = self.intercept + matrix @ weights
        self.weights = np.zeros(size)
        self.weights[kept] = weights
        self.known = np.zeros(size, bool)
        self.known[kept] = True

    def predict(self, carbon: Carbon) -> float:
        features = np.frombuffer(carbon.features, np.int32)
        return self.intercept + float(self.weights[features].sum())

    def supports(self, carbon: Carbon) -> bool:
        return carbon.usable and all(
            f < len(self.known) and self.known[f] for f in carbon.required
        )


def errors(model: Model, rows):
    return [
        (carbon, abs(model.predict(carbon) - shift))
        for carbon, shift in rows
        if model.supports(carbon)
    ]


def table_bytes(
    model: Model, book: Features, default: float, uncertainty: dict[int, float]
) -> bytes:
    terms = sorted(
        (key, model.weights[i])
        for key, i in book.ids.items()
        if i < len(model.known) and model.known[i]
    )
    out = struct.pack("<fI", model.intercept, len(terms))
    out += b"".join(struct.pack("<Qf", key, weight) for key, weight in terms)
    out += struct.pack("<fI", default, len(uncertainty))
    out += b"".join(
        struct.pack("<Qf", key, value) for key, value in sorted(uncertainty.items())
    )
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("nmrexp", type=Path)
    parser.add_argument("nmrshiftdb", type=Path)
    args = parser.parse_args()
    record = {
        "schema_version": 1,
        "method": "chematic-additive-nmrexp-2",
        "training_data": {
            "name": args.nmrexp.name,
            "license": "CC BY 4.0",
            "doi_record": "https://zenodo.org/records/17296666",
            "sha256": sha256(args.nmrexp),
        },
        "evaluation_data": {
            "name": args.nmrshiftdb.name,
            "sha256": sha256(args.nmrshiftdb),
            "use": "error measurement only",
        },
        "results": {},
    }
    DATA.mkdir(exist_ok=True)
    for nucleus, stem in NUCLEI.items():
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            book = Features()
            measured = load_nmrshiftdb(args.nmrshiftdb, nucleus, book, work)
            molecules = load_nmrexp(
                args.nmrexp, nucleus, book, work, {s for s, _ in measured}
            )
        train = [m for m in molecules if not held_out(m[0])]
        calibration = [m for m in molecules if held_out(m[0])]
        size = len(book.ids)
        model = Model(Peaks(train, nucleus, size), nucleus, size)
        unseen = Peaks(calibration, nucleus, size)
        shifts = unseen.assign(
            model.intercept + unseen.matrix @ model.weights
        ).tolist()
        held = errors(model, zip(unseen.carbons, shifts))
        by_kind = collections.defaultdict(list)
        for carbon, error in held:
            by_kind[carbon.kind].append(error)
        default = float(np.quantile([e for _, e in held], 0.8))
        uncertainty = {
            k: float(np.quantile(v, 0.8)) for k, v in by_kind.items() if len(v) >= 30
        }
        # Errors against self-assigned peaks are optimistic, so the widths are
        # scaled to cover 80% of independently assigned shifts.
        tune = [row for s, found in measured if not held_out_half(s) for row in found]
        ratios = [e / uncertainty.get(c.kind, default) for c, e in errors(model, tune)]
        scale = float(np.quantile(ratios, 0.8))
        default *= scale
        uncertainty = {k: v * scale for k, v in uncertainty.items()}
        (DATA / f"{stem}.bin").write_bytes(
            table_bytes(model, book, default, uncertainty)
        )

        reported = [(s, found) for s, found in measured if held_out_half(s)]
        rows = [row for _, found in reported for row in found]
        test = errors(model, rows)
        absolute = np.array([e for _, e in test])
        within = np.mean([e <= uncertainty.get(c.kind, default) for c, e in test])
        result = {
            "training_molecules": len(train),
            "calibration_molecules": len(calibration),
            "terms": int(model.known.sum()),
            "uncertainty_scale": round(scale, 3),
            "evaluation_molecules": len(reported),
            "evaluation_shifts": len(rows),
            "evaluation_estimated": len(test),
            "mae_ppm": round(float(absolute.mean()), 3),
            "median_ppm": round(float(np.median(absolute)), 3),
            "p90_ppm": round(float(np.quantile(absolute, 0.9)), 3),
            "fraction_within_uncertainty": round(float(within), 3),
            "target_mae_ppm": TARGET_MAE[nucleus],
        }
        record["results"][nucleus] = result
        print(nucleus, json.dumps(result), flush=True)
    RECORD.write_text(json.dumps(record, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
