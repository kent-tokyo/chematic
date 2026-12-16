#!/usr/bin/env python3
"""Same-platform 3D parity of chematic with the local RDKit wheel.

Runs on whatever host it is started on (Linux x86-64, macOS arm64,
Windows x86-64 in ``cross-platform-rdkit-parity.yml``) and compares chematic
with the RDKit wheel installed next to it. Three lanes per molecule:

* ``etkdg``: ``Mol.rdkit_embed(random_seed=42)`` on ``add_hydrogens()``
  output against RDKit ``EmbedMolecule(AddHs(m), ETKDGv3, randomSeed=42)``.
  Match = same shape and every coordinate within ``--tol`` Å, without
  alignment (the same seed must give the same pose).
* ``mmff_energy``: MMFF94 energy at RDKit's embedded coordinates
  (``nonBondedThresh=100``, ``ignoreInterfragInteractions=True``). Match =
  ``|dE| <= 1e-6 * max(1, |E|)``. Molecules RDKit cannot type must also be
  refused by chematic (and vice versa).
* ``mmff_optimize``: ``MMFFOptimizeMolecule(maxIters=200)`` from RDKit's
  embedded coordinates. Match = same status, ``|dE| <= 1e-4 * max(1, |E|)``
  and every optimized coordinate within ``--opt-tol`` Å.

Molecules come from the pinned RDKit.js 10k corpus, ``--sample`` rows drawn
with ``random.Random(7)`` (the sample of ``bench_etkdg_seed_parity.py``),
single-fragment molecules RDKit parses and embeds.

``--sdf`` replaces the corpus sample with every record of an SDF that has a
``smiles`` property (the sets written by ``fetch_pdb_recent_ligands.py``);
indices are then record positions in that file.

``--reference`` writes RDKit's results so another artifact (the WASM package,
``rdkit_3d_wasm_parity.cjs``) can be compared on the same inputs.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import random
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CORPUS = REPO / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"


def max_delta(a, b, *, rows=None, columns=None) -> float:
    """Maximum absolute component delta; reject incomplete or nonfinite matrices."""
    if not isinstance(a, (list, tuple)) or not isinstance(b, (list, tuple)):
        raise ValueError("matrix must be a sequence")
    if not a or len(a) != len(b) or (rows is not None and len(a) != rows):
        raise ValueError("matrix row count mismatch or empty")
    if not isinstance(a[0], (list, tuple)):
        raise ValueError("matrix row must be a sequence")
    expected_width = columns if columns is not None else len(a[0])
    if expected_width < 1:
        raise ValueError("matrix rows must not be empty")
    delta = 0.0
    for left, right in zip(a, b, strict=True):
        if not isinstance(left, (list, tuple)) or not isinstance(right, (list, tuple)):
            raise ValueError("matrix row must be a sequence")
        if len(left) != expected_width or len(right) != expected_width:
            raise ValueError("matrix column count mismatch")
        for x, y in zip(left, right, strict=True):
            if isinstance(x, bool) or isinstance(y, bool) or not isinstance(x, (int, float)) or not isinstance(y, (int, float)):
                raise ValueError("matrix component must be numeric")
            if not finite_number(x) or not finite_number(y):
                raise ValueError("matrix component must be finite")
            component = abs(x - y)
            if not math.isfinite(component):
                raise ValueError("matrix difference overflow")
            delta = max(delta, component)
    return delta


def finite_number(value):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return False
    try:
        return math.isfinite(value)
    except OverflowError:
        return False


def paths_alias(first, second):
    if first.resolve() == second.resolve():
        return True
    try:
        return os.path.samefile(first, second)
    except FileNotFoundError:
        return False


def sampled_rows(lines, sample, seed=7):
    """Sample original zero-based nonempty-corpus indices, not shuffled positions."""
    return random.Random(seed).sample(list(enumerate(lines)), sample)


def sdf_rows(path):
    """(record position, smiles) for every SDF record with a nonempty smiles property."""
    from rdkit import Chem

    rows = []
    for index, mol in enumerate(Chem.SDMolSupplier(str(path), removeHs=False)):
        if mol is not None and mol.HasProp("smiles") and mol.GetProp("smiles").strip():
            rows.append((index, mol.GetProp("smiles").strip()))
    if not rows:
        raise ValueError(f"no SDF record with a smiles property in {path}")
    return rows


def invalid_required_lanes(lanes, required):
    return [name for name in required if lanes[name]["compared"] == 0
            or lanes[name]["matched"] != lanes[name]["compared"]
            or (name == "mmff_energy" and lanes[name]["numeric_compared"] == 0)]


def rdkit_reference(smiles_rows, args):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem

    RDLogger.DisableLog("rdApp.*")
    reference, excluded = [], []
    for index, smiles in smiles_rows:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or len(Chem.GetMolFrags(mol)) > 1:
            excluded.append({"index": index, "reason": "parse_or_fragments"})
            continue
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        if AllChem.EmbedMolecule(mol, params) != 0:
            excluded.append({"index": index, "reason": "rdkit_embed_failed"})
            continue
        coords = mol.GetConformer().GetPositions().tolist()
        bounds = AllChem.GetMoleculeBoundsMatrix(mol).tolist()
        row = {"index": index, "smiles": smiles, "coords": coords, "bounds": bounds, "mmff": None}
        if AllChem.MMFFHasAllMoleculeParams(mol):
            props = AllChem.MMFFGetMoleculeProperties(mol)
            ff = AllChem.MMFFGetMoleculeForceField(mol, props, nonBondedThresh=100.0)
            energy = ff.CalcEnergy()
            status = AllChem.MMFFOptimizeMolecule(mol, maxIters=args.max_iters, nonBondedThresh=100.0)
            props = AllChem.MMFFGetMoleculeProperties(mol)
            opt_energy = AllChem.MMFFGetMoleculeForceField(mol, props, nonBondedThresh=100.0).CalcEnergy()
            row["mmff"] = {
                "energy": energy,
                "status": status,
                "opt_energy": opt_energy,
                "opt_coords": mol.GetConformer().GetPositions().tolist(),
            }
        reference.append(row)
    return reference, excluded


def compare_chematic(reference, args):
    import chematic

    lanes = {name: {"compared": 0, "matched": 0, "numeric_compared": 0, "max_delta": 0.0, "mismatches": []}
             for name in ("bounds", "etkdg", "mmff_energy", "mmff_optimize")}

    def record(lane, ok, index, *, numeric=False, **detail):
        entry = lanes[lane]
        entry["compared"] += 1
        entry["matched"] += bool(ok)
        entry["numeric_compared"] += bool(numeric)
        if "delta" in detail:
            entry["max_delta"] = max(entry["max_delta"], detail["delta"])
        if not ok and len(entry["mismatches"]) < args.keep:
            entry["mismatches"].append({"index": index, **detail})

    for row in reference:
        index = row["index"]
        try:
            max_delta(row["coords"], row["coords"], columns=3)
        except (KeyError, TypeError, ValueError) as exc:
            for lane in lanes:
                record(lane, False, index, error=f"invalid reference coordinates: {exc}")
            continue
        try:
            mol = chematic.from_smiles(row["smiles"]).add_hydrogens()
        except Exception as exc:
            for lane in lanes:
                record(lane, False, index, error=f"input: {type(exc).__name__}: {exc}")
            continue
        if row.get("bounds") is not None:
            # Diagnostic: the smoothed distance bounds, compared bit for bit.
            try:
                bounds = mol.rdkit_bounds_matrix()
            except Exception as exc:  # recorded, not raised
                record("bounds", False, index, error=f"{type(exc).__name__}: {exc}")
            else:
                try:
                    n = len(row["coords"])
                    delta = max_delta(bounds, row["bounds"], rows=n, columns=n)
                except (TypeError, ValueError) as exc:
                    record("bounds", False, index, error=str(exc))
                else:
                    record("bounds", delta == 0.0, index, numeric=True, delta=delta)
        try:
            got = mol.rdkit_embed(random_seed=42)
        except Exception as exc:  # recorded, not raised
            record("etkdg", False, index, error=f"{type(exc).__name__}: {exc}")
        else:
            try:
                delta = max_delta(got, row["coords"], rows=len(row["coords"]), columns=3)
            except (TypeError, ValueError) as exc:
                record("etkdg", False, index, error=str(exc))
            else:
                record("etkdg", delta < args.tol, index, numeric=True, delta=delta)

        expected = row["mmff"]
        try:
            energy = mol.rdkit_mmff_energy(row["coords"])
        except ValueError as exc:
            record("mmff_energy", expected is None, index, error=f"chematic refused: {exc}")
            continue
        except Exception as exc:
            record("mmff_energy", False, index, error=f"{type(exc).__name__}: {exc}")
            continue
        if expected is None:
            record("mmff_energy", False, index, error="RDKit refused, chematic typed")
            continue
        if not finite_number(energy) or not finite_number(expected["energy"]):
            record("mmff_energy", False, index, error="non-finite or invalid energy")
            continue
        delta = abs(energy - expected["energy"])
        if not math.isfinite(delta):
            record("mmff_energy", False, index, error="energy difference overflow")
            continue
        record("mmff_energy", delta <= 1e-6 * max(1.0, abs(expected["energy"])), index, numeric=True, delta=delta)
        try:
            status, opt_energy, opt_coords = mol.rdkit_mmff_optimize(row["coords"], max_iters=args.max_iters)
        except ValueError as exc:
            record("mmff_optimize", False, index, error=str(exc))
            continue
        except Exception as exc:
            record("mmff_optimize", False, index, error=f"{type(exc).__name__}: {exc}")
            continue
        if not finite_number(opt_energy) or not finite_number(expected["opt_energy"]):
            record("mmff_optimize", False, index, error="non-finite or invalid optimized energy")
            continue
        d_energy = abs(opt_energy - expected["opt_energy"])
        try:
            if not math.isfinite(d_energy):
                raise ValueError("optimized energy difference overflow")
            d_coords = max_delta(opt_coords, expected["opt_coords"], rows=len(row["coords"]), columns=3)
        except (TypeError, ValueError) as exc:
            record("mmff_optimize", False, index, error=str(exc))
            continue
        ok = (type(status) is int and type(expected["status"]) is int and status == expected["status"]
              and d_energy <= 1e-4 * max(1.0, abs(expected["opt_energy"]))
              and d_coords < args.opt_tol)
        record("mmff_optimize", ok, index, numeric=True, delta=d_coords, energy_delta=d_energy,
               status=[status, expected["status"]])
    return lanes, chematic.__version__, chematic.__file__


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", type=int, default=500)
    ap.add_argument("--tol", type=float, default=0.01, help="ETKDG coordinate tolerance (Å)")
    ap.add_argument("--opt-tol", type=float, default=1e-3, help="optimized coordinate tolerance (Å)")
    ap.add_argument("--max-iters", type=int, default=200)
    ap.add_argument("--keep", type=int, default=20, help="mismatches kept per lane")
    ap.add_argument("--sdf", type=Path, help="use every record of this SDF (its smiles property) instead of the corpus sample")
    ap.add_argument("--reference", type=Path, help="write RDKit's results here (for the WASM lane)")
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--require", action="append", default=[],
                    choices=("etkdg", "mmff_energy", "mmff_optimize"),
                    help="exit 1 unless every compared molecule matches in this lane")
    args = ap.parse_args()

    if args.sample < 1 or args.keep < 0 or args.max_iters < 1:
        ap.error("sample and max-iters must be positive and keep must be nonnegative")
    if not math.isfinite(args.tol) or args.tol <= 0 or not math.isfinite(args.opt_tol) or args.opt_tol <= 0:
        ap.error("coordinate tolerances must be finite and positive")
    if paths_alias(args.output, CORPUS) or (args.reference and (
        paths_alias(args.reference, args.output) or paths_alias(args.reference, CORPUS))):
        ap.error("output, reference and corpus paths must differ")

    from rdkit import rdBase

    if args.sdf:
        if paths_alias(args.output, args.sdf) or (args.reference and paths_alias(args.reference, args.sdf)):
            ap.error("output, reference and SDF paths must differ")
        rows = sdf_rows(args.sdf)
        source, source_sha = args.sdf, hashlib.sha256(args.sdf.read_bytes()).hexdigest()
    else:
        lines = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
        if args.sample > len(lines):
            ap.error("sample exceeds the number of nonempty corpus rows")
        rows = sampled_rows(lines, args.sample)
        source, source_sha = CORPUS, hashlib.sha256(CORPUS.read_bytes()).hexdigest()
    reference, excluded = rdkit_reference(rows, args)
    if args.reference:
        args.reference.write_text(json.dumps({"rdkit": rdBase.rdkitVersion, "platform": platform.platform(),
                                              "machine": platform.machine(), "max_iters": args.max_iters,
                                              "rows": reference}, allow_nan=False))
    lanes, version, path = compare_chematic(reference, args)
    result = {
        "artifact": "python",
        "platform": platform.platform(),
        "machine": platform.machine(),
        "python": sys.version,
        "rdkit": rdBase.rdkitVersion,
        "chematic": version,
        "chematic_path": path,
        "corpus": source.name,
        "corpus_sha256": source_sha,
        "sample": None if args.sdf else args.sample,
        "sample_seed": 7,
        "embed_seed": 42,
        "tol_A": args.tol,
        "opt_tol_A": args.opt_tol,
        "max_iters": args.max_iters,
        "molecules": len(reference),
        "excluded": excluded,
        "lanes": lanes,
    }
    args.output.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    for name, lane in lanes.items():
        print(json.dumps({"lane": name, **{k: lane[k] for k in ("compared", "matched", "max_delta")}}))
    failed = invalid_required_lanes(lanes, args.require)
    if failed:
        print(f"required lanes with mismatches: {failed}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
