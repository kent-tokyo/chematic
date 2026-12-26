#!/usr/bin/env python3
"""Measure prepared MCS search in fresh processes with rotating package order."""

import argparse
import hashlib
import importlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import re
import resource
import statistics
import subprocess
import sys
import time
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bench_corpus import paired_median_ratio_ci

CASES = [
    ["c1ccccc1", "Cc1ccccc1"],
    ["C1CC1", "CCC"],
    ["CC(O)C", "CC(=O)C", "CC(N)C"],
    ["C1CC2CCC1C2", "C1CCC2CCCCC2C1"],
    ["c1ccc2ccccc2c1", "c1ccc2c(c1)cco2"],
]
RELEASE_SETS = {
    "v122": (("v120", "v121", "v122", "rdkit", "cosmolkit"),
             {"v120": ("chematic", "1.2.0"), "v121": ("chematic", "1.2.1"),
              "v122": ("chematic", "1.2.2"), "rdkit": ("rdkit", "2026.9.2"),
              "cosmolkit": ("cosmolkit", "0.6.2")}),
    # Every chematic arm in this set has find_mcs_smarts_checked (>= 1.2.2).
    "v126": (("v124", "v125", "v126", "rdkit", "cosmolkit"),
             {"v124": ("chematic", "1.2.4"), "v125": ("chematic", "1.2.5"),
              "v126": ("chematic", "1.2.6"), "rdkit": ("rdkit", "2026.9.2"),
              "cosmolkit": ("cosmolkit", "0.6.4")}),
    "v127": (("v125", "v126", "v127", "rdkit", "cosmolkit"),
             {"v125": ("chematic", "1.2.5"), "v126": ("chematic", "1.2.6"),
              "v127": ("chematic", "1.2.7"), "rdkit": ("rdkit", "2026.9.2"),
              "cosmolkit": ("cosmolkit", "0.6.4")}),
    "v128": (("v126", "v127", "v128", "rdkit", "cosmolkit"),
             {"v126": ("chematic", "1.2.6"), "v127": ("chematic", "1.2.7"),
              "v128": ("chematic", "1.2.8"), "rdkit": ("rdkit", "2026.9.2"),
              "cosmolkit": ("cosmolkit", "0.6.4")}),
    "v1213": (("v1210", "v1212", "v1213", "rdkit", "cosmolkit"),
              {"v1210": ("chematic", "1.2.10"), "v1212": ("chematic", "1.2.12"),
               "v1213": ("chematic", "1.2.13"), "rdkit": ("rdkit", "2026.9.3"),
               "cosmolkit": ("cosmolkit", "0.6.5")}),
    "v136": (("v134", "v135", "v136", "rdkit", "cosmolkit"),
             {"v134": ("chematic", "1.3.4"), "v135": ("chematic", "1.3.5"),
              "v136": ("chematic", "1.3.6"), "rdkit": ("rdkit", "2026.9.3"),
              "cosmolkit": ("cosmolkit", "0.6.5")}),
    "v1312": (("v1213", "v1311", "v1312", "rdkit"),
              {"v1213": ("chematic", "1.2.13"), "v1311": ("chematic", "1.3.11"),
               "v1312": ("chematic", "1.3.12"), "rdkit": ("rdkit", "2026.9.3")}),
    "v1314": (("v1213", "v1312", "v1314", "rdkit"),
              {"v1213": ("chematic", "1.2.13"), "v1312": ("chematic", "1.3.12"),
               "v1314": ("chematic", "1.3.14"), "rdkit": ("rdkit", "2026.9.3")}),
}
RELEASE_SET = "v122"
ARMS, VERSIONS = RELEASE_SETS[RELEASE_SET]
NEWEST = ARMS[2]
ALL_ARMS = tuple(sorted({arm for arms, _ in RELEASE_SETS.values() for arm in arms}))


def select_release_set(name):
    global RELEASE_SET, ARMS, VERSIONS, NEWEST
    RELEASE_SET = name
    ARMS, VERSIONS = RELEASE_SETS[name]
    NEWEST = ARMS[2]


def same_numeric_version(actual, expected):
    """Accept zero-padded numeric releases, but not a prerelease or other build."""
    if not isinstance(actual, str) or not isinstance(expected, str):
        return False
    if not re.fullmatch(r'\d+(?:\.\d+)*', actual) or not re.fullmatch(r'\d+(?:\.\d+)*', expected):
        return False
    return tuple(map(int, actual.split('.'))) == tuple(map(int, expected.split('.')))


def validate_saved_blocks(report, blocks, cosmolkit_version):
    if (report.get('cases') != CASES or report.get('case_sha256') != hashlib.sha256(json.dumps(CASES).encode()).hexdigest()
            or not isinstance(report.get('blocks'), list) or len(report['blocks']) != blocks):
        raise ValueError('saved inputs, hash or block count differ')
    for index, block in enumerate(report['blocks']):
        order = list(ARMS[index % len(ARMS):] + ARMS[:index % len(ARMS)])
        if block.get('order') != order:
            raise ValueError(f'invalid saved arm order in block {index}')
        for arm in ARMS:
            result = block.get(arm)
            expected = cosmolkit_version if arm == 'cosmolkit' else VERSIONS[arm][1]
            if (not isinstance(result, dict) or not same_numeric_version(result.get('version'), expected)
                    or not isinstance(result.get('results'), list) or len(result['results']) != len(CASES)):
                raise ValueError(f'invalid saved result for {arm} in block {index}')


def verify_wheel(arm, wheel_dir, installed_root, version_override=None):
    package, version = VERSIONS[arm]
    if version_override is not None:
        version = version_override
    wheels = list(wheel_dir.glob(f"{package}-{version}-*.whl"))
    if len(wheels) != 1:
        raise ValueError(f"expected one {package} {version} wheel, found {len(wheels)}")
    wheel = wheels[0]
    with zipfile.ZipFile(wheel) as archive:
        files = [name for name in archive.namelist() if name.startswith(package + "/") and not name.endswith("/")]
        if not files:
            raise ValueError(f"no package files in {wheel}")
        for name in files:
            installed = installed_root / name
            if not installed.is_file() or installed.read_bytes() != archive.read(name):
                raise ValueError(f"installed file differs from wheel: {installed}")
    return {"filename": wheel.name, "sha256": hashlib.sha256(wheel.read_bytes()).hexdigest(),
            "installed_files_verified": len(files)}


def same_query_predicates(actual, reference, chem):
    if (actual.GetNumAtoms(), actual.GetNumBonds()) != (reference.GetNumAtoms(), reference.GetNumBonds()):
        return False
    params = chem.SubstructMatchParameters()
    params.useQueryQueryMatches = True
    params.useChirality = True
    params.maxMatches = 10000
    for mapping in actual.GetSubstructMatches(reference, params):
        atoms_match = all(
            reference.GetAtomWithIdx(i).DescribeQuery() == actual.GetAtomWithIdx(j).DescribeQuery()
            and reference.GetAtomWithIdx(i).GetChiralTag() == actual.GetAtomWithIdx(j).GetChiralTag()
            for i, j in enumerate(mapping)
        )
        if not atoms_match:
            continue
        bonds_match = True
        for bond in reference.GetBonds():
            other = actual.GetBondBetweenAtoms(mapping[bond.GetBeginAtomIdx()], mapping[bond.GetEndAtomIdx()])
            if other is None or bond.DescribeQuery() != other.DescribeQuery() or bond.GetStereo() != other.GetStereo():
                bonds_match = False
                break
        if bonds_match:
            return True
    return False


def worker(arm, v122_smarts=False, uniform_smarts=False):
    start = time.perf_counter_ns()
    if arm.startswith("v"):
        lib = importlib.import_module("chematic")
        parse = lib.from_smiles
        def search(mols):
            if (arm == NEWEST and (v122_smarts or uniform_smarts)) or (RELEASE_SET != "v122" and uniform_smarts):
                result, limited = lib.find_mcs_smarts_checked(mols, timeout_ms=2000, bond_count_first=True)
                return result, limited, "smarts"
            result, limited = lib.find_mcs_checked(mols, timeout_ms=2000)
            if uniform_smarts and result is not None:
                try:
                    return result.rdkit_smarts(), limited, "smarts"
                except ValueError as error:
                    return None, limited, f"output error: {error}"
            return (result.smiles if result is not None else None), limited, "smiles"
    elif arm == "rdkit":
        lib = importlib.import_module("rdkit")
        from rdkit import Chem
        from rdkit.Chem import rdFMCS
        parse = Chem.MolFromSmiles
        def search(mols):
            result = rdFMCS.FindMCS(mols, timeout=2, maximizeBonds=True)
            return result.smartsString, result.canceled, "smarts"
    else:
        lib = importlib.import_module("cosmolkit")
        parse = lib.Molecule.from_smiles
        def search(mols):
            result = lib.maximum_common_substructure(mols, timeout=2, maximize_bonds=True)
            return result.smarts, not result.completed, "smarts"
    import_ns = time.perf_counter_ns() - start
    start = time.perf_counter_ns()
    molsets = [[parse(smiles) for smiles in case] for case in CASES]
    parse_ns = time.perf_counter_ns() - start
    results, first_ns, repeated, repeated_ns = [], [], [], []
    for mols in molsets:
        start = time.perf_counter_ns()
        results.append(search(mols))
        first_ns.append(time.perf_counter_ns() - start)
    for mols in molsets:
        start = time.perf_counter_ns()
        repeated.append(search(mols))
        repeated_ns.append(time.perf_counter_ns() - start)
    if results != repeated:
        raise ValueError("MCS result differs between repeated searches")
    scale = 1 if sys.platform == "darwin" else 1024
    return {"version": lib.__version__, "module": lib.__file__, "import_ns": import_ns,
            "parse_ns": parse_ns, "first_ns": first_ns, "repeated_ns": repeated_ns,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * scale,
            "results": results}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--worker", choices=ALL_ARMS)
    parser.add_argument("--release-set", choices=tuple(RELEASE_SETS), default="v122")
    parser.add_argument("--blocks", type=int, default=20)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--validate-only", action="store_true")
    parser.add_argument("--wheel-dir", type=Path)
    parser.add_argument("--v122-smarts", action="store_true")
    parser.add_argument("--uniform-smarts", action="store_true")
    parser.add_argument("--cosmolkit-path", type=Path, help="isolated installed COSMolKit package root")
    parser.add_argument("--cosmolkit-version", default=None, help="override COSMolKit wheel version for the selected release set")
    for arm in ALL_ARMS:
        if arm not in ("rdkit", "cosmolkit"):
            parser.add_argument(f"--{arm}-path", type=Path)
    args = parser.parse_args()
    select_release_set(args.release_set)
    if args.cosmolkit_version is None and 'cosmolkit' in VERSIONS:
        args.cosmolkit_version = VERSIONS['cosmolkit'][1]
    if args.worker:
        print(json.dumps(worker(args.worker, args.v122_smarts, args.uniform_smarts)))
        return
    if args.blocks < 20 or not args.output or any(getattr(args, f"{arm}_path") is None for arm in ARMS[:3]):
        parser.error("20 blocks, output and all three installed package paths are required")
    report = {"cases": CASES, "case_sha256": hashlib.sha256(json.dumps(CASES).encode()).hexdigest(),
              "host": platform.platform(), "python": sys.version, "blocks": [], "complete": False,
              "v122_smarts": args.v122_smarts or args.uniform_smarts, "uniform_smarts": args.uniform_smarts}
    if args.validate_only:
        report = json.loads(args.output.read_text())
        validate_saved_blocks(report, args.blocks, args.cosmolkit_version)
    else:
        if args.wheel_dir is None:
            parser.error("wheel directory is required for measurement")
        verified = {}
        for arm in ARMS:
            if arm.startswith("v") or (arm == "cosmolkit" and args.cosmolkit_path is not None):
                root = getattr(args, f"{arm}_path")
            else:
                spec = importlib.util.find_spec(arm)
                if spec is None or spec.origin is None:
                    raise ValueError(f"cannot locate {arm}")
                root = Path(spec.origin).parent.parent
            verified[arm] = verify_wheel(arm, args.wheel_dir, root,
                                         args.cosmolkit_version if arm == "cosmolkit" else None)
        report["wheel_verification"] = verified
    for index in range(0 if args.validate_only else args.blocks):
        order = ARMS[index % len(ARMS):] + ARMS[:index % len(ARMS)]
        block = {"order": order, "load_average": os.getloadavg()}
        for arm in order:
            env = os.environ.copy()
            env.pop("PYTHONPATH", None)
            path = getattr(args, f"{arm}_path", None)
            if path:
                env["PYTHONPATH"] = str(path)
            command = [sys.executable, __file__, "--worker", arm, "--release-set", args.release_set]
            if args.v122_smarts:
                command.append("--v122-smarts")
            if args.uniform_smarts:
                command.append("--uniform-smarts")
            result = subprocess.run(command, env=env,
                                    text=True, capture_output=True, timeout=120, check=True)
            block[arm] = json.loads(result.stdout)
            expected_version = args.cosmolkit_version if arm == 'cosmolkit' else VERSIONS[arm][1]
            if not same_numeric_version(block[arm].get('version'), expected_version):
                raise ValueError(f'{arm} version differs from the verified wheel')
        report["blocks"].append(block)
        args.output.write_text(json.dumps(report, indent=2) + "\n")
        print(f"block {index + 1}/{args.blocks}", flush=True)
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.error")
    for block in report["blocks"]:
        for arm in ARMS:
            validations = []
            for case, (query, limited, kind) in zip(CASES, block[arm]["results"], strict=True):
                if not query:
                    validations.append({"error": kind if kind.startswith("output error:") else "no MCS output",
                                        "limited": limited})
                    continue
                mol = Chem.MolFromSmiles(query) if kind == "smiles" else Chem.MolFromSmarts(query)
                if mol is None:
                    validations.append({"error": "unparseable output", "limited": limited})
                    continue
                validations.append({"atoms": mol.GetNumAtoms(), "bonds": mol.GetNumBonds(),
                                    "matches": [Chem.MolFromSmiles(s).HasSubstructMatch(mol) for s in case],
                                    "query_smarts": Chem.MolToSmarts(mol) if kind == "smiles" else query,
                                    "limited": limited})
            block[arm]["validation"] = validations
        for arm in ARMS:
            for index, actual in enumerate(block[arm]["validation"]):
                reference = block["rdkit"]["validation"][index]
                if "error" in actual or "error" in reference:
                    actual["same_query_predicates_as_rdkit"] = False
                    continue
                query = Chem.MolFromSmarts(actual["query_smarts"])
                expected = Chem.MolFromSmarts(reference["query_smarts"])
                actual["same_query_predicates_as_rdkit"] = (
                    query is not None and expected is not None and same_query_predicates(query, expected, Chem)
                )
    report["summary"] = {arm: {key: statistics.median(b[arm][key] for b in report["blocks"])
                                for key in ("import_ns", "parse_ns", "peak_rss_bytes")}
                         for arm in ARMS}
    report["case_summary"] = {}
    for arm in ARMS:
        cases = []
        for index in range(len(CASES)):
            comparable = []
            for block in report["blocks"]:
                actual = block[arm]["validation"][index]
                reference = block["rdkit"]["validation"][index]
                comparable.append(
                    "error" not in actual and "error" not in reference
                    and not actual["limited"] and not reference["limited"]
                    and all(actual["matches"]) and all(reference["matches"])
                    and actual["same_query_predicates_as_rdkit"]
                    and actual["atoms"] == reference["atoms"]
                    and actual["bonds"] == reference["bonds"]
                )
            cases.append({"case": index, "passes_all_blocks": all(comparable),
                          "first_ns_median": statistics.median(b[arm]["first_ns"][index] for b in report["blocks"]),
                          "repeat_ns_median": statistics.median(b[arm]["repeated_ns"][index] for b in report["blocks"])})
        report["case_summary"][arm] = cases
    report["paired_repeated_search"] = {}
    for arm in ARMS:
        if arm == NEWEST:
            continue
        comparisons = []
        for index in range(len(CASES)):
            comparable = (report["case_summary"][arm][index]["passes_all_blocks"]
                          and report["case_summary"][NEWEST][index]["passes_all_blocks"])
            interval = None
            if comparable:
                interval = paired_median_ratio_ci(
                    [block[arm]["repeated_ns"][index] for block in report["blocks"]],
                    [block[NEWEST]["repeated_ns"][index] for block in report["blocks"]],
                    seed=index,
                )
            comparisons.append({"case": index, "comparable_by_query_predicates_and_input_matches": comparable,
                                f"competitor_over_{NEWEST}": interval})
        report["paired_repeated_search"][arm] = comparisons
    report["protocol"] = {
        "order": f"{args.blocks} rotating blocks of {len(ARMS)} fresh processes",
        "timeout_seconds": 2,
        "search": "prepared molecules; first and second calls timed per case",
        "validation": "RDKit checks parseability, input matches, and query graph predicates after timing; concrete molecules are converted to SMARTS",
        "memory": "whole process peak RSS",
        "note": ("Every lane returns SMARTS; earlier chematic versions convert their concrete result within the timed search. "
                 if report.get("uniform_smarts") else
                 "The v1.2.2 lane returns SMARTS; earlier chematic versions return concrete molecules. "
                 if report.get("v122_smarts") else
                 "The chematic API returns a concrete molecule; RDKit and COSMolKit return SMARTS. ")
                + "RDKit parse includes first-use initialization. Query predicates are compared after "
                "conversion; invalid or differing results cannot support speed ratios.",
    }
    report["complete"] = True
    args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
