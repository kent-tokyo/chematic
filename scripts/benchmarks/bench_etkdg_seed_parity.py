#!/usr/bin/env python3
"""Seeded ETKDGv3 coordinate parity against RDKit.

For each input molecule, RDKit's ``EmbedMolecule`` (ETKDGv3, randomSeed=42)
on ``AddHs`` output is the reference. An arm matches when its coordinates
have the same shape and every coordinate is within ``--tol`` angstrom (no
alignment: the same seed must give the same pose). Each arm runs in its own
process so several chematic builds can be compared in one call.

Sets:

* ``druglike``: ``--sample`` rows of the pinned RDKit.js 10k corpus, drawn
  with ``random.Random(7)``; single-fragment molecules RDKit embeds.
* ``macro``: the first ``--limit`` holdout cases of the MacroCycle Benchmark
  scaffold split (``--macro-dir`` holds ``benchmark_index.csv``, see
  ``bench_published_3d_tail.py``).

Example::

    python3 scripts/benchmarks/bench_etkdg_seed_parity.py --set druglike \\
        --sample 500 --rdkit /tmp/envs/rdkit-2026.9.3 \\
        --arm chematic=/tmp/envs/chematic --arm cosmolkit=/tmp/envs/cosmolkit
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import hashlib
import math
import os
import re
import platform
import random
import subprocess
import sys
import tempfile
from pathlib import Path

def paths_alias(first, second):
    first, second = Path(first), Path(second)
    if first.resolve() == second.resolve():
        return True
    try:
        return os.path.samefile(first, second)
    except FileNotFoundError:
        return False


REPO = Path(__file__).resolve().parents[2]

ARM_CODE = r"""
import collections, hashlib, importlib.util, json, pathlib, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
kind, ref_path, tol = sys.argv[2], sys.argv[3], float(sys.argv[4])
ref = json.load(open(ref_path))
if kind == "cosmolkit":
    import cosmolkit
    params = cosmolkit.EmbedParams.etkdg_v3()
    params.random_seed = 42
    def embed(smiles):
        mol = cosmolkit.Molecule.from_smiles(smiles).with_hydrogens()
        mol.embed_3d_conformer_result_(params)
        return mol.coordinates_3d()
else:
    import chematic
    def embed(smiles):
        mol = chematic.from_smiles(smiles).add_hydrogens()
        return mol.rdkit_embed(random_seed=42)
module = cosmolkit if kind == "cosmolkit" else chematic
module_path = pathlib.Path(module.__file__).resolve()
requested_path = pathlib.Path(sys.argv[1]).resolve()
if not module_path.is_relative_to(requested_path):
    raise RuntimeError(f"imported {module_path} outside requested {requested_path}")
matched, errors, cases = 0, 0, []
for case in ref:
    smiles = case["smiles"]
    expected = np.array(case["coords"])
    try:
        got = np.array(embed(smiles), dtype=np.float64)
    except Exception as exc:
        errors += 1
        cases.append({"index": case["index"], "smiles": smiles, "status": "error", "error": f"{type(exc).__name__}: {exc}"})
        continue
    if got.shape != expected.shape:
        cases.append({"index": case["index"], "smiles": smiles, "status": "shape_mismatch", "shape": list(got.shape)})
        continue
    if not np.isfinite(got).all():
        cases.append({"index": case["index"], "smiles": smiles, "status": "nonfinite"})
        continue
    with np.errstate(over="ignore", invalid="ignore"):
        differences = np.abs(expected - got)
    if not np.isfinite(differences).all():
        cases.append({"index": case["index"], "smiles": smiles, "status": "difference_overflow"})
        continue
    delta = float(differences.max())
    ok = delta < tol
    matched += ok
    cases.append({"index": case["index"], "smiles": smiles, "status": "matched" if ok else "mismatch", "max_abs_delta_A": delta})
counts = dict(collections.Counter(c["status"] for c in cases))
module_sha256 = hashlib.sha256(module_path.read_bytes()).hexdigest()
native_path, native_sha256 = None, None
if kind == "chematic":
    try:
        spec = importlib.util.find_spec("chematic.chematic")
    except (ImportError, ModuleNotFoundError, AttributeError, ValueError):
        spec = None
    if spec and spec.origin:
        native_path = pathlib.Path(spec.origin).resolve()
        if not native_path.is_relative_to(requested_path):
            raise RuntimeError(f"native extension {native_path} is outside requested {requested_path}")
        native_sha256 = hashlib.sha256(native_path.read_bytes()).hexdigest()
print(json.dumps({"matched": int(matched), "errors": errors, "status_counts": counts,
                  "module_path": str(module_path), "module_sha256": module_sha256,
                  "module_version": getattr(module, "__version__", None),
                  "native_path": str(native_path) if native_path else None, "native_sha256": native_sha256,
                  "numpy_version": np.__version__, "numpy_path": np.__file__, "atom_order_verified": False, "cases": cases}, allow_nan=False))
"""


def parse_arms(specs):
    """Validate arm names and directories before any benchmark runs."""
    if not specs:
        raise ValueError("at least one --arm is required")
    arms = []
    names = set()
    for spec in specs:
        if "=" not in spec:
            raise ValueError("each --arm must be name=site-packages-directory")
        name, raw_path = spec.split("=", 1)
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", name):
            raise ValueError(f"invalid arm name: {name!r}")
        if name in names:
            raise ValueError(f"duplicate arm name: {name}")
        path = Path(raw_path)
        if not raw_path or not path.is_dir():
            raise ValueError(f"arm directory does not exist: {raw_path!r}")
        names.add(name)
        arms.append((name, path.resolve()))
    return arms


def input_paths(args):
    if args.set == "druglike":
        return [REPO / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"]
    return [args.macro_dir / "benchmark_index.csv",
            REPO / "validation/results/macrocycle-pdb-scaffold-split-2026-11-22.json.gz"]


def validate_paths(args, arms):
    if not Path(args.rdkit).is_dir():
        raise ValueError("--rdkit must be an existing site-packages directory")
    if args.output:
        for source in input_paths(args):
            if paths_alias(args.output, source):
                raise ValueError("output must not alias a benchmark input")
        # Never replace a requested package or extension with JSON.
        output = args.output.resolve()
        for directory in [Path(args.rdkit).resolve(), *(path for _, path in arms)]:
            if output.is_relative_to(directory):
                raise ValueError("output must not be inside a package directory")


def load_smiles(args: argparse.Namespace) -> list[str]:
    if args.set == "druglike":
        corpus = input_paths(args)[0]
        lines = [line.split()[0] for line in corpus.read_text().splitlines() if line.strip()]
        if args.sample <= 0 or args.sample > len(lines):
            raise ValueError("--sample must be positive and no greater than corpus size")
        return random.Random(7).sample(lines, args.sample)
    if args.limit <= 0:
        raise ValueError("--limit must be positive")
    with input_paths(args)[0].open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    ids = [row["case_id"] for row in rows]
    if len(ids) != len(set(ids)):
        raise ValueError("duplicate case IDs in macrocycle index")
    index = {r["case_id"]: r for r in rows}
    with gzip.open(input_paths(args)[1], "rt") as stream:
        split = json.load(stream)
    holdout = [r for r in split["rows"] if r["split"] == "holdout"]
    seen, cases = set(), []
    for row in sorted(holdout, key=lambda r: hashlib.sha256(r["name"].encode()).hexdigest()):
        if row["scaffold_sha256"] in seen:
            continue
        seen.add(row["scaffold_sha256"])
        cases.append(index[row["name"]]["unprotonated_isomeric_smiles"])
    if args.limit > len(cases):
        raise ValueError("--limit exceeds the available macrocycle holdout")
    selected = cases[:args.limit]
    if any(not isinstance(smiles, str) or not smiles.strip() for smiles in selected):
        raise ValueError("macrocycle holdout contains an empty SMILES")
    return selected


def valid_reference_coordinates(coords, atom_count):
    try:
        return (type(atom_count) is int and atom_count > 0 and isinstance(coords, list)
                and len(coords) == atom_count and all(
                    isinstance(p, list) and len(p) == 3
                    and all(type(x) in (int, float) and math.isfinite(x) for x in p)
                    for p in coords))
    except OverflowError:
        return False


def atomic_write(path, content):
    """Replace a completed result in one step, cleaning up on failure."""
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                         prefix=".chematic-parity-", delete=False) as stream:
            tmp = Path(stream.name)
            stream.write(content)
        os.replace(tmp, path)
    finally:
        if tmp is not None and tmp.exists():
            tmp.unlink()


def validate_arm_result(data, reference, tolerance):
    """Reject incomplete or inconsistent subprocess evidence."""
    if not isinstance(data, dict) or not isinstance(data.get("cases"), list):
        raise ValueError("arm output must contain a cases list")
    cases = data["cases"]
    if len(cases) != len(reference):
        raise ValueError("arm omitted or duplicated benchmark cases")
    permitted = {"matched", "mismatch", "shape_mismatch", "nonfinite", "difference_overflow", "error"}
    counts = {}
    for case, expected in zip(cases, reference):
        if not isinstance(case, dict) or type(case.get("index")) is not int or case.get("index") != expected["index"] or case.get("smiles") != expected["smiles"]:
            raise ValueError("arm changed benchmark case identity or order")
        status = case.get("status")
        if status not in permitted:
            raise ValueError("arm returned an unknown status")
        if status in {"matched", "mismatch"}:
            delta = case.get("max_abs_delta_A")
            try:
                valid_delta = type(delta) in (int, float) and math.isfinite(delta) and delta >= 0
            except OverflowError:
                valid_delta = False
            if not valid_delta:
                raise ValueError("arm returned an invalid coordinate difference")
            if (delta < tolerance) != (status == "matched"):
                raise ValueError("arm status disagrees with tolerance")
        counts[status] = counts.get(status, 0) + 1
    reported = data.get("status_counts")
    if (not isinstance(reported, dict) or any(type(v) is not int for v in reported.values())
            or reported != counts or type(data.get("matched")) is not int
            or type(data.get("errors")) is not int or data.get("matched") != counts.get("matched", 0)
            or data.get("errors") != counts.get("error", 0)):
        raise ValueError("arm status totals disagree with cases")
    return data


def validate_arm_provenance(data, directory):
    """Verify that reported module files still match their recorded hashes."""
    if data.get("atom_order_verified") is not False:
        raise ValueError("atom correspondence was not independently verified")
    directory = directory.resolve()
    for path_key, hash_key, required in (("module_path", "module_sha256", True),
                                         ("native_path", "native_sha256", False)):
        path, digest = data.get(path_key), data.get(hash_key)
        if path is None and digest is None and not required:
            continue
        if not isinstance(path, str) or not isinstance(digest, str):
            raise ValueError(f"missing {path_key} provenance")
        resolved = Path(path).resolve()
        if not resolved.is_relative_to(directory):
            raise ValueError(f"{path_key} is outside the requested directory")
        try:
            actual = hashlib.sha256(resolved.read_bytes()).hexdigest()
        except OSError as exc:
            raise ValueError(f"cannot read {path_key}: {exc}") from exc
        if digest != actual:
            raise ValueError(f"{path_key} changed or its digest is incorrect")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", choices=("druglike", "macro"), default="druglike")
    ap.add_argument("--sample", type=int, default=500)
    ap.add_argument("--limit", type=int, default=60)
    ap.add_argument("--macro-dir", type=Path)
    ap.add_argument("--rdkit", required=True, help="site-packages path of the reference RDKit")
    ap.add_argument("--arm", action="append", default=[], help="name=site-packages path")
    ap.add_argument("--tol", type=float, default=0.01)
    ap.add_argument("--output", type=Path)
    ap.add_argument("--arm-timeout", type=float, help="optional seconds per arm process")
    args = ap.parse_args()
    if args.set == "macro" and args.macro_dir is None:
        ap.error("--macro-dir is required for the macro set")
    if not 0 < args.tol < float("inf"):
        ap.error("--tol must be positive and finite")
    if args.arm_timeout is not None and not 0 < args.arm_timeout < float("inf"):
        ap.error("--arm-timeout must be positive and finite")
    try:
        arms = parse_arms(args.arm)
        validate_paths(args, arms)
        input_hashes = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in input_paths(args)}
        smiles_sample = load_smiles(args)
        if input_hashes != {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in input_paths(args)}:
            raise ValueError("benchmark input changed while loading")
    except (OSError, ValueError, KeyError, TypeError) as exc:
        ap.error(str(exc))

    sys.path.insert(0, args.rdkit)
    import numpy as np
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem import AllChem

    rdkit_path = Path(rdBase.__file__).resolve()
    requested_rdkit = Path(args.rdkit).resolve()
    for module_path in (rdkit_path, Path(Chem.__file__).resolve(), Path(AllChem.__file__).resolve()):
        if not module_path.is_relative_to(requested_rdkit):
            ap.error(f"imported RDKit from {module_path}, outside requested directory")
    RDLogger.DisableLog("rdApp.*")
    reference = []
    excluded = []
    for index, smiles in enumerate(smiles_sample):
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None or len(Chem.GetMolFrags(mol)) > 1:
                excluded.append({"index": index, "smiles": smiles, "reason": "parse_or_fragments"})
                continue
            mol = Chem.AddHs(mol)
            params = AllChem.ETKDGv3()
            params.randomSeed = 42
            if AllChem.EmbedMolecule(mol, params) != 0:
                excluded.append({"index": index, "smiles": smiles, "reason": "rdkit_embed_failed"})
                continue
            coords = mol.GetConformer().GetPositions().tolist()
        except Exception as exc:
            excluded.append({"index": index, "smiles": smiles, "reason": "rdkit_exception",
                             "error": f"{type(exc).__name__}: {exc}"})
            continue
        if not valid_reference_coordinates(coords, mol.GetNumAtoms()):
            excluded.append({"index": index, "smiles": smiles, "reason": "rdkit_invalid_coordinates"})
            continue
        reference.append({"index": index, "smiles": smiles, "coords": coords})
    if not reference:
        ap.error("no valid RDKit reference molecules")

    corpus = REPO / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
    result = {"set": args.set, "rdkit": rdBase.rdkitVersion, "rdkit_path": rdBase.__file__, "python": sys.version, "platform": platform.platform(), "machine": platform.machine(), "seed": 42, "sample_seed": 7, "corpus_sha256": input_hashes[str(corpus)] if args.set == "druglike" else None, "excluded": excluded, "molecules": len(reference), "tol_A": args.tol,
              "input_sha256": input_hashes, "rdkit_binary_sha256": hashlib.sha256(rdkit_path.read_bytes()).hexdigest(),
              "rdkit_chem_sha256": hashlib.sha256(Path(Chem.__file__).read_bytes()).hexdigest(),
              "rdkit_allchem_sha256": hashlib.sha256(Path(AllChem.__file__).read_bytes()).hexdigest(),
              "numpy_version": np.__version__, "numpy_path": np.__file__,
              "sample_sha256": hashlib.sha256(json.dumps(smiles_sample, ensure_ascii=False).encode()).hexdigest(),
              "atom_order_verified": False, "arms": {}}
    with tempfile.TemporaryDirectory() as tmpdir:
        reference_path = Path(tmpdir) / "reference.json"
        reference_text = json.dumps(reference, allow_nan=False)
        result["reference_sha256"] = hashlib.sha256(reference_text.encode()).hexdigest()
        reference_path.write_text(reference_text)
        for name, path in arms:
            kind = "cosmolkit" if name.startswith("cosmolkit") else "chematic"
            try:
                out = subprocess.run(
                    [sys.executable, "-c", ARM_CODE, str(path), kind, str(reference_path), str(args.tol)],
                    capture_output=True, text=True, check=True, timeout=args.arm_timeout,
                )
            except subprocess.TimeoutExpired:
                ap.error(f"arm {name} exceeded the {args.arm_timeout:g}s time limit")
            except subprocess.CalledProcessError as exc:
                ap.error(f"arm {name} failed with exit code {exc.returncode}: {exc.stderr.strip()}")
            lines = out.stdout.strip().splitlines()
            if not lines:
                ap.error(f"arm {name} produced no JSON output")
            try:
                result["arms"][name] = validate_arm_result(json.loads(lines[-1]), reference, args.tol)
                validate_arm_provenance(result["arms"][name], path)
            except (ValueError, TypeError) as exc:
                ap.error(f"invalid output from arm {name}: {exc}")
            print(name, {k: v for k, v in result["arms"][name].items() if k != "cases"}, f"of {len(reference)}", flush=True)
    if args.output:
        atomic_write(args.output, json.dumps(result, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
