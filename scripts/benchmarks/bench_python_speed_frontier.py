#!/usr/bin/env python3
"""Compare two source wheels, RDKit and COSMolKit in rotating fresh processes.

Records actual parse-inclusive, first-use and repeated-use calls separately.
Outputs are checked outside timing on every block. Errors, nonfinite outputs,
or unequal results suppress speed claims. This is a fixed-corpus Python lane,
not evidence of toolkit-wide superiority.
"""

from __future__ import annotations

import argparse
import itertools
import random
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time
import zipfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "benchmarks"))
from bench_corpus import paired_median_ratio_ci, table  # noqa: E402

OPS = (
    "tpsa", "labute_asa", "qed", "num_rings", "morgan2_2048",
    "morgan2_chiral", "morgan3_2048", "maccs",
)
EXTRA_OPS = ("rotatable_bonds", "mqn", "hba", "hbd", "formula", "mol_wt",
             "exact_mw", "chi1v", "kappa2", "logp", "slogp_vsa",
             "fp_atom_pair", "fp_torsion", "fp_pattern", "fp_layered", "fp_rdkit")
MODES = ("first_use", "repeated_use", "parse_inclusive")


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def corpus_rows(data: bytes, offset: int, limit: int) -> list[str]:
    if offset < 0 or limit < 1:
        raise ValueError("nonnegative offset and positive limit required")
    rows = [line.split()[0] for line in data.decode().splitlines() if line.strip()][offset:offset + limit]
    if len(rows) != limit:
        raise ValueError("corpus shorter than requested slice")
    return rows


def normal(value, engine: str, op: str):
    if "morgan" in op or op == "maccs" or op.startswith("fp_"):
        if engine == "chematic":
            offset = int(op == "maccs")
            bits = []
            for byte, v in enumerate(value):
                while v:
                    low = v & -v
                    bits.append(8 * byte + low.bit_length() - 1 + offset)
                    v ^= low
            return bits
        if engine == "rdkit":
            return list(value.GetOnBits())
        on_bits = value.on_bits
        bits = on_bits() if callable(on_bits) else on_bits
        return sorted(i + int(op == "maccs") for i in bits)
    if isinstance(value, float) and not math.isfinite(value):
        raise ValueError(f"nonfinite {op} output")
    return value


def worker(args) -> dict:
    engine = "chematic" if args.worker in ("baseline", "candidate", "older") else args.worker
    if engine == "cosmolkit":
        import cosmolkit as ck
        if ck.__version__.startswith("0.6."):
            parse = ck.Molecule.from_smiles
            functions = {
                "tpsa": lambda m: m.tpsa(),
                "labute_asa": lambda m: m.labute_asa(),
                "qed": lambda m: m.qed(),
                "num_rings": lambda m: m.num_rings(),
                "morgan2_2048": lambda m: m.fingerprint_morgan(radius=2, fp_size=2048),
                "morgan2_chiral": lambda m: m.fingerprint_morgan(radius=2, fp_size=2048, include_chirality=True),
                "morgan3_2048": lambda m: m.fingerprint_morgan(radius=3, fp_size=2048),
                "maccs": lambda m: m.fingerprint_maccs(),
                "rotatable_bonds": lambda m: m.num_rotatable_bonds(),
                "mqn": lambda m: m.mqns(),
                "hba": lambda m: m.num_hba(),
                "hbd": lambda m: m.num_hbd(),
                "formula": lambda m: m.molecular_formula(),
                "mol_wt": lambda m: m.molecular_weight(),
                "exact_mw": lambda m: m.exact_molecular_weight(),
                "chi1v": lambda m: m.chi_1_v(),
                "kappa2": lambda m: m.kappa_2(),
                "logp": lambda m: m.crippen_descriptors().logp,
                "slogp_vsa": lambda m: m.slogp_vsa(),
                "fp_atom_pair": lambda m: m.fingerprint_atom_pair(),
                "fp_torsion": lambda m: m.fingerprint_topological_torsion_legacy(),
                "fp_pattern": lambda m: m.fingerprint_pattern(),
                "fp_layered": lambda m: m.fingerprint_layered(),
                "fp_rdkit": lambda m: m.fingerprint_topological(),
            }
        else:
            parse, functions = table(engine)
    else:
        parse, functions = table(engine)
    data = args.corpus.read_bytes()
    rows = corpus_rows(data, args.offset, args.limit)

    def parsed():
        molecules = [parse(s) for s in rows]
        if any(m is None for m in molecules):
            raise ValueError("input parse failed; no timing claim")
        return molecules

    # Warm disjoint objects, preserving first-use input state in the timed lane.
    for op in args.ops.split(","):
        functions[op](parse(rows[0]))
    start = time.perf_counter_ns()
    molecules = parsed()
    elapsed = time.perf_counter_ns() - start
    del molecules
    result = {"parse_ns": elapsed, "corpus_sha256": sha(data), "operations": {}}
    for op in args.ops.split(","):
        fn = functions[op]
        record = {}
        reference_values = None
        for mode in MODES:
            molecules = None if mode == "parse_inclusive" else parsed()
            if mode == "repeated_use":
                for m in molecules:
                    fn(m)
            start = time.perf_counter_ns()
            values = ([fn(parse(s)) for s in rows] if mode == "parse_inclusive"
                      else [fn(m) for m in molecules])
            ns = time.perf_counter_ns() - start
            if ns <= 0:
                raise ValueError("nonpositive timing")
            normalized = [normal(v, engine, op) for v in values]
            if reference_values is not None and reference_values != normalized:
                raise ValueError(f"{op}: output changes across preparation modes")
            reference_values = normalized
            record[mode] = ns
            del values, molecules
        record["values"] = reference_values
        result["operations"][op] = record
    scale = 1 if sys.platform == "darwin" else 1024
    result["peak_process_rss_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * scale
    module = __import__(engine)
    result["version"] = module.__version__
    result["module_path"] = module.__file__
    result["extension_sha256"] = {
        p.name: sha(p.read_bytes()) for p in Path(module.__file__).parent.glob("*.so")
    }
    return result


def agreement(reference: list, values: list, *, exact: bool) -> dict:
    if len(values) != len(reference):
        return {"passed": False, "rows": len(reference), "mismatches": len(reference)}
    mismatches = 0
    for a, b in zip(reference, values, strict=True):
        if isinstance(a, float) or isinstance(b, float):
            matched = (isinstance(a, (int, float)) and isinstance(b, (int, float))
                       and not isinstance(a, bool) and not isinstance(b, bool)
                       and math.isfinite(a) and math.isfinite(b)
                       and (a == b if exact else math.isclose(a, b, rel_tol=0, abs_tol=1e-9)))
        else:
            matched = type(a) is type(b) and a == b
        mismatches += not matched
    return {"passed": mismatches == 0, "rows": len(reference), "mismatches": mismatches}


def comparable(checks: dict, competitor: str) -> bool:
    if competitor == "older":
        return checks["candidate_vs_older"]["passed"]
    if competitor == "baseline":
        return checks["candidate_vs_baseline"]["passed"]
    if competitor == "rdkit":
        return checks["candidate_vs_rdkit"]["passed"]
    return checks["candidate_vs_rdkit"]["passed"] and checks[competitor + "_vs_rdkit"]["passed"]


def block_orders(names, blocks: int, balanced: bool = False):
    if balanced:
        permutations = list(itertools.permutations(names))
        if blocks % len(permutations):
            raise ValueError(f"balanced permutation blocks must be a multiple of {len(permutations)}")
        random.Random(20261019).shuffle(permutations)
        return [permutations[i % len(permutations)] for i in range(blocks)]
    return [names[i % len(names):] + names[:i % len(names)] for i in range(blocks)]


def parent(args) -> None:
    if args.blocks < 20 or args.limit < 1:
        raise ValueError("at least 20 blocks and a positive limit required")
    names = (("older",) if args.older_wheel else ()) + ("baseline", "candidate", "rdkit") + (() if args.no_cosmolkit else ("cosmolkit",))
    if (args.older_wheel is None) != (args.older_path is None):
        raise ValueError("older wheel and installed path must be supplied together")
    orders = block_orders(names, args.blocks, args.balanced_permutations)
    wheels = {name: getattr(args, name + "_wheel") for name in names if name in ("older", "baseline", "candidate")}
    installed_extensions = {}
    for name, path in wheels.items():
        with zipfile.ZipFile(path) as archive:
            installed_extensions[name] = {Path(p).name: sha(archive.read(p))
                                          for p in archive.namelist() if p.endswith(".so")}
    report = {
        "schema": "python-speed-frontier/v1", "base_revision": args.base_revision,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "load_average_start": list(os.getloadavg()),
        "host": {"platform": platform.platform(), "python": sys.version, "cpus": os.cpu_count()},
        "wheels": {name: {"path": str(path), "sha256": sha(path.read_bytes())}
                   for name, path in wheels.items()},
        "comparator_paths": {
            name: None if getattr(args, name + "_path") is None else str(getattr(args, name + "_path"))
            for name in names if name in ("rdkit", "cosmolkit")
        },
        "corpus": {"path": str(args.corpus), "sha256": sha(args.corpus.read_bytes()),
                   "offset": args.offset, "limit": args.limit},
        "protocol": {"blocks": args.blocks, "order": ("seeded full permutations (20261019), fresh-process sequential arms"
                               if args.balanced_permutations else f"{len(names)} rotating fresh-process arms, sequential"),
                     "timing": "native return objects retained; normalization outside timing",
                     "first_use": "fresh parsed molecules; eager/lazy perception differs",
                     "repeated_use": "one untimed operation on every fresh molecule",
                     "parse_inclusive": "actual parse and operation inside the same timed loop",
                     "memory": "whole-process peak, including imports and all operations"},
        "blocks": [], "agreement": {}, "summary": {}, "complete": False,
    }
    report["source_manifest"] = json.loads(args.source_manifest.read_text()) if args.source_manifest else None
    if args.resume:
        previous = json.loads(args.output.read_text())
        for key in (
            "schema", "base_revision", "source_manifest", "wheels", "comparator_paths",
            "corpus", "protocol", "host",
        ):
            if previous[key] != report[key]:
                raise ValueError(f"resume {key} differs")
        if len(previous["blocks"]) > args.blocks:
            raise ValueError("too many existing blocks")
        report = previous
    expected = {}
    args.output.parent.mkdir(parents=True, exist_ok=True)

    def save():
        tmp = args.output.with_suffix(".partial")
        tmp.write_text(json.dumps(report, indent=2) + "\n")
        tmp.replace(args.output)

    # Re-establish the full output values in fresh workers before reusing any
    # saved samples. Validation-only workers do not add timing observations.
    blocks = ([-1] if args.resume else []) + list(range(len(report["blocks"]), args.blocks))
    for block in blocks:
        order = orders[block]
        record = {"order": order, "load_average_start": list(os.getloadavg())}
        for name in order:
            env = os.environ.copy()
            path = getattr(args, name + "_path")
            if path is not None:
                env["PYTHONPATH"] = str(path)
            else:
                env.pop("PYTHONPATH", None)
            cmd = [sys.executable, __file__, "--worker", name, "--corpus", str(args.corpus),
                   "--limit", str(args.limit), "--offset", str(args.offset), "--ops", args.ops]
            process = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=300)
            if process.returncode:
                save()
                raise RuntimeError(f"{name}: worker failed, no completed speed claim\n{process.stderr[-2000:]}")
            sample = json.loads(process.stdout)
            if name in wheels and sample["extension_sha256"] != installed_extensions[name]:
                raise ValueError(f"{name}: installed extension does not match the supplied wheel")
            if sample["corpus_sha256"] != report["corpus"]["sha256"]:
                raise ValueError("corpus changed during measurement")
            outputs = {op: value.pop("values") for op, value in sample["operations"].items()}
            if name not in expected:
                expected[name] = outputs
            if outputs != expected[name]:
                raise ValueError(f"{name}: nondeterministic outputs across blocks")
            sample["output_sha256"] = sha(json.dumps(outputs, sort_keys=True).encode())
            if block == -1:
                for previous in report["blocks"]:
                    for key in ("output_sha256", "version", "extension_sha256"):
                        if previous[name][key] != sample[key]:
                            raise ValueError(f"{name}: saved {key} differs from fresh validation")
            record[name] = sample
        if block == -1:
            print("saved sample outputs and extensions revalidated", flush=True)
            continue
        report["blocks"].append(record)
        save()
        print(f"block {block + 1}/{args.blocks}", flush=True)

    for op in args.ops.split(","):
        checks = {"candidate_vs_baseline": agreement(expected["baseline"][op], expected["candidate"][op], exact=True)}
        if "older" in names:
            checks["candidate_vs_older"] = agreement(expected["older"][op], expected["candidate"][op], exact=True)
        checks.update({name + "_vs_rdkit": agreement(expected["rdkit"][op], expected[name][op], exact=False)
                       for name in tuple(name for name in names if name != "rdkit")})
        report["agreement"][op] = checks
        for mode in MODES:
            comparisons = {}
            for index, name in enumerate(name for name in names if name != "candidate"):
                allowed = comparable(checks, name)
                interval = paired_median_ratio_ci(
                    [b[name]["operations"][op][mode] for b in report["blocks"]],
                    [b["candidate"]["operations"][op][mode] for b in report["blocks"]], seed=index,
                ) if allowed else None
                comparisons[name] = {"speedup": interval, "demonstrated_win": bool(
                    interval and interval["ci95"][0] > 1 and interval["winning_blocks"] == args.blocks)}
            report["summary"][op + "/" + mode] = comparisons
    report["complete"] = True
    report["load_average_end"] = list(os.getloadavg())
    save()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", choices=("older", "baseline", "candidate", "rdkit", "cosmolkit"))
    parser.add_argument("--corpus", type=Path, required=True)
    parser.add_argument("--limit", type=int, default=1000)
    parser.add_argument("--offset", type=int, default=0, help="zero-based nonempty SMILES row offset")
    parser.add_argument("--blocks", type=int, default=20)
    parser.add_argument("--balanced-permutations", action="store_true", help="run every four-arm order once per 24 blocks")
    parser.add_argument("--ops", default=",".join(OPS))
    parser.add_argument("--base-revision")
    parser.add_argument("--source-manifest", type=Path)
    parser.add_argument("--resume", action="store_true", help="verify and reuse saved raw blocks")
    parser.add_argument("--output", type=Path)
    for name in ("older", "baseline", "candidate"):
        parser.add_argument("--" + name + "-wheel", type=Path)
        parser.add_argument("--" + name + "-path", type=Path)
    parser.add_argument("--rdkit-path", type=Path)
    parser.add_argument("--cosmolkit-path", type=Path)
    parser.add_argument("--no-cosmolkit", action="store_true", help="compare with RDKit only")
    args = parser.parse_args()
    if set(args.ops.split(",")) - set(OPS + EXTRA_OPS):
        parser.error("unsupported operation")
    if args.worker:
        print(json.dumps(worker(args)))
    else:
        if any(getattr(args, name) is None for name in (
            "baseline_wheel", "candidate_wheel", "baseline_path", "candidate_path", "output", "base_revision",
        )):
            parser.error("both source wheels, installed paths, base revision and output are required")
        parent(args)


if __name__ == "__main__":
    main()
