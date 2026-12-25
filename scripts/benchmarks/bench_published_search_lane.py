#!/usr/bin/env python3
"""Substructure-search lane for published wheels with explicit outcomes.

Compares installed packages (each in its own ``--target`` directory) on the
same SMILES rows, in fresh worker processes with rotating arm order:

* ``smarts_match``: SMARTS query matching, available in every arm.
* ``mol_match``: molecule-as-query matching (RDKit ``GetSubstructMatches``
  with a ``MolFromSmiles`` query).
* ``mol_match_chiral``: the same with ``useChirality=True`` on stereo-bearing
  queries and their enantiomers / E-Z flips (chematic >= 1.2.8).
* ``delete`` / ``replace`` / ``sidechain``: ``DeleteSubstructs``,
  ``ReplaceSubstructs`` and ``ReplaceSidechains``.
* ``library``: ``SubstructLibrary`` build and molecule-query search.
* ``tautomer``: ``TautomerQuery`` construction and matching.

RDKit is the reference. Every comparison gets one outcome: ``agree``,
``disagree``, ``refused`` (the arm raised a typed error or returned a typed
refusal), ``failed`` (panic or other unexpected error), ``unevaluable`` (the
row did not parse in the reference or the arm, the atom count differs, or the
reference itself raised) or ``unsupported`` (the arm has no such API). ``order_only`` marks edit results
with the same products as RDKit in a different order.
Matches compare sets of matched atom sets. Edit results compare graph
topology with hydrogen counts and stereo flags ignored, as in
``scripts/validation/rdkit_substruct_edit_differential.py``.

Timings exclude interpreter start, import and parsing (parse time is
reported separately). Each block runs every arm once in a fresh process; the
first block also captures outputs for the accuracy comparison.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import sys
import time

KNOWN_ARMS = ("chematic-1.2.5", "chematic-1.2.6", "chematic-1.2.7", "chematic-1.2.8",
              "chematic-1.2.9", "chematic-1.2.10", "chematic-1.2.12", "chematic-1.2.13",
              "chematic-1.3.1", "chematic-1.3.11", "chematic-1.3.12",
              "chematic-1.3.14", "rdkit", "cosmolkit")
DEFAULT_ARMS = ("chematic-1.2.5", "chematic-1.2.6", "chematic-1.2.7", "rdkit", "cosmolkit")
ARMS = DEFAULT_ARMS
OPS = ("smarts_match", "mol_match", "mol_match_chiral", "delete", "replace", "sidechain",
       "library_build", "library_search", "tautomer_build", "tautomer_match")

# Same query sets as the source-build differential scripts.
QUERIES = [
    "c1ccccc1", "C=O", "CO", "N", "C(=O)N", "c1ccncc1", "[N+](=O)[O-]",
    "S(=O)(=O)", "CC", "Cl", "C#N", "OC=O", "C(=O)[O-]", "c1ccc2ccccc2c1",
    "C1CCNCC1", "O=C1CCCN1", "CC(C)C", "F", "C=C", "c1ccoc1", "[13C]", "*",
    "C1CC1", "Br", "P", "S", "c1cc[nH]c1", "C(F)(F)F", "NC(=N)N",
]
# Tetrahedral and E/Z queries with their enantiomers / flipped isomers, plus
# two stereo-free controls; matched with useChirality=True.
CHIRAL_QUERIES = [
    "C[C@H](N)C=O", "C[C@@H](N)C=O", "N[C@@H](C)C(=O)N", "N[C@H](C)C(=O)N",
    "C[C@H](O)CC", "C[C@@H](O)CC", "C[C@H]1CCCN1", "C[C@@H]1CCCN1",
    "O[C@@H]1CCOC1", "O[C@H]1CCOC1", "C[C@H](N)c1ccccc1", "C[C@@H](N)c1ccccc1",
    "C/C=C/C", "C/C=C\\C", "C/C=C/c1ccccc1", "C/C=C\\c1ccccc1",
    "C/C=C/C(=O)O", "C/C=C\\C(=O)O", "c1ccccc1", "C=O",
]
EDIT_QUERIES = ["C=O", "Cl", "c1ccccc1", "N", "C(=O)[O-]", "C(=O)N"]
LIBRARY_QUERIES = [
    "c1ccccc1", "C=O", "CO", "N", "C(=O)N", "c1ccncc1", "[N+](=O)[O-]", "CC",
    "Cl", "C#N", "OC=O", "C(=O)[O-]", "c1ccc2ccccc2c1", "C1CCNCC1", "O=C1CCCN1",
    "CC(C)C", "F", "C=C", "c1ccoc1", "C1CC1", "Br", "S", "c1cc[nH]c1",
    "C(F)(F)F", "NC(=N)N", "O=C(O)c1ccccc1", "c1ccc2[nH]ccc2c1", "CN(C)C",
    "OCCO", "S(=O)(=O)N",
]
TAUTOMER_QUERIES = [
    "Oc1ccccn1", "O=C1CCCC1", "CC(=O)CC(C)=O", "Oc1ncccc1", "c1ccc2[nH]ncc2c1",
    "NC(=O)c1ccccc1", "O=c1cc[nH]cc1", "C(=O)N", "OC=C", "c1nc[nH]n1",
    "Oc1ccccc1", "CC=NO", "O=C1NC(=O)CC1", "Nc1ncccn1", "O=c1[nH]cnc2[nH]cnc12",
]
MAX_MATCHES = 100000


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_rows(corpus: Path, limit: int, seed: int) -> list[str]:
    rows = [line.split()[0] for line in corpus.read_text().splitlines() if line.strip()]
    random.Random(seed).shuffle(rows)
    return rows[:limit]


def error_record(error: BaseException) -> dict:
    name = type(error).__name__
    kind = "failed" if "Panic" in name or isinstance(error, (SystemError, MemoryError)) else "refused"
    return {"error": kind, "type": name, "message": str(error)[:200]}


def match_key(matches) -> list:
    return sorted(sorted(int(i) for i in m) for m in matches)


# ---------------------------------------------------------------- workers

class Engine:
    """Uniform calls per toolkit. A missing method means ``unsupported``."""

    def __init__(self, name: str):
        self.name = name
        if name == "chematic":
            import chematic as lib
            self.lib, self.version = lib, lib.__version__
        elif name == "rdkit":
            import rdkit
            from rdkit import Chem, RDLogger
            from rdkit.Chem import AllChem, rdSubstructLibrary, rdTautomerQuery
            RDLogger.DisableLog("rdApp.*")
            self.Chem, self.AllChem = Chem, AllChem
            self.rdSubstructLibrary, self.rdTautomerQuery = rdSubstructLibrary, rdTautomerQuery
            self.version = rdkit.__version__
        else:
            import cosmolkit as lib
            self.lib = lib
            self.version = getattr(lib, "__version__", None)
            if self.version is None:
                from importlib.metadata import version
                self.version = version("cosmolkit")

    def supports(self, op: str) -> bool:
        if self.name == "rdkit":
            return True
        if self.name == "cosmolkit":
            return op == "smarts_match"
        if op == "mol_match_chiral":
            parts = tuple(int(x) for x in self.version.split(".")[:3])
            return hasattr(self.lib, "mol_substruct_matches") and parts >= (1, 2, 8)
        need = {"smarts_match": "SmartsQuery", "mol_match": "mol_substruct_matches",
                "delete": "delete_substructs", "replace": "replace_substructs",
                "sidechain": "replace_sidechains", "library_build": "SubstructLibrary",
                "library_search": "SubstructLibrary", "tautomer_build": "TautomerQuery",
                "tautomer_match": "TautomerQuery"}[op]
        return hasattr(self.lib, need)

    def parse(self, smiles: str):
        if self.name == "chematic":
            # RDKit sanitizes on parse; compare against the same aromatic form.
            mol = self.lib.from_smiles(smiles).apply_aromaticity("rdkit_like")
            return mol, mol.atom_count
        if self.name == "rdkit":
            mol = self.Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError("MolFromSmiles returned None")
            return mol, mol.GetNumAtoms()
        mol = self.lib.Molecule.from_smiles(smiles)
        count = mol.num_atoms
        return mol, count() if callable(count) else count

    def smarts(self, text: str):
        if self.name == "chematic":
            return self.lib.SmartsQuery(text)
        if self.name == "rdkit":
            return self.Chem.MolFromSmarts(text)
        return self.lib.QueryGraph.from_smarts(text)

    def smarts_match(self, mol, query):
        if self.name == "chematic":
            return query.find_matches(mol)
        if self.name == "rdkit":
            return mol.GetSubstructMatches(query, maxMatches=MAX_MATCHES)
        return [m.atom_mapping for m in mol.substruct_matches(query, max_matches=MAX_MATCHES)]

    def query_mol(self, text: str):
        return self.lib.from_smiles(text) if self.name == "chematic" else self.Chem.MolFromSmiles(text)

    def mol_match(self, mol, query):
        if self.name == "chematic":
            return self.lib.mol_substruct_matches(mol, query, True, MAX_MATCHES)
        return mol.GetSubstructMatches(query, maxMatches=MAX_MATCHES)

    def mol_match_chiral(self, mol, query):
        if self.name == "chematic":
            return self.lib.mol_substruct_matches(mol, query, True, MAX_MATCHES, use_chirality=True)
        return mol.GetSubstructMatches(query, useChirality=True, maxMatches=MAX_MATCHES)

    def delete(self, mol, query):
        if self.name == "chematic":
            return [self.lib.delete_substructs(mol, query).smiles]
        return [self.Chem.MolToSmiles(self.AllChem.DeleteSubstructs(mol, query))]

    def replace(self, mol, query, replacement, replace_all):
        if self.name == "chematic":
            return [x.smiles for x in self.lib.replace_substructs(
                mol, query, replacement, replace_all=replace_all)]
        return [self.Chem.MolToSmiles(x) for x in self.AllChem.ReplaceSubstructs(
            mol, query, replacement, replaceAll=replace_all)]

    def sidechain(self, mol, query):
        if self.name == "chematic":
            out = self.lib.replace_sidechains(mol, query)
            return [out.smiles] if out is not None else []
        out = self.AllChem.ReplaceSidechains(mol, query)
        return [self.Chem.MolToSmiles(out)] if out is not None else []

    def library_build(self, mols):
        if self.name == "chematic":
            return self.lib.SubstructLibrary(mols)
        lib = self.rdSubstructLibrary.SubstructLibrary(
            self.rdSubstructLibrary.MolHolder(), self.rdSubstructLibrary.PatternHolder())
        for mol in mols:
            lib.AddMol(mol)
        return lib

    def library_search(self, lib, query):
        if self.name == "chematic":
            return list(lib.get_matches(query))
        return sorted(lib.GetMatches(query, numThreads=1, maxResults=10**6))

    def tautomer_build(self, query):
        if self.name == "chematic":
            return self.lib.TautomerQuery(query)
        return self.rdTautomerQuery.TautomerQuery(query)

    def tautomer_match(self, tq, mol):
        if self.name == "chematic":
            return tq.substruct_matches(mol)
        return tq.GetSubstructMatches(mol)


def timed(fn, *args):
    start = time.perf_counter_ns()
    try:
        value = fn(*args)
    except BaseException as error:  # noqa: BLE001 - outcomes must stay visible
        if isinstance(error, KeyboardInterrupt):
            raise
        return time.perf_counter_ns() - start, error_record(error)
    return time.perf_counter_ns() - start, value


def worker(engine_name: str, corpus: Path, limit: int, seed: int, capture: bool) -> dict:
    t0 = time.perf_counter_ns()
    eng = Engine(engine_name)
    import_ns = time.perf_counter_ns() - t0
    rows = load_rows(corpus, limit, seed)
    out = {"version": eng.version, "import_ns": import_ns, "ops": {}, "outputs": {}}
    start = time.perf_counter_ns()
    mols, atoms = [], []
    for smiles in rows:
        try:
            mol, count = eng.parse(smiles)
        except Exception as error:  # noqa: BLE001
            mols.append(None)
            atoms.append(error_record(error))
            continue
        mols.append(mol)
        atoms.append(count)
    out["parse_ns"] = time.perf_counter_ns() - start
    out["atoms"] = atoms
    live = [m for m in mols if m is not None]

    def record(op: str, ns: int, outputs):
        out["ops"][op] = {"ns": ns, "supported": True}
        if capture:
            out["outputs"][op] = outputs

    for op in OPS:
        if not eng.supports(op):
            out["ops"][op] = {"supported": False}

    if out["ops"].get("smarts_match", {}).get("supported", True):
        total, outputs = 0, []
        for text in QUERIES:
            ns, query = timed(eng.smarts, text)
            total += ns
            column = []
            for mol in mols:
                if mol is None or isinstance(query, dict):
                    column.append(query if isinstance(query, dict) else None)
                    continue
                ns, value = timed(eng.smarts_match, mol, query)
                total += ns
                column.append(value if isinstance(value, dict) else match_key(value))
            outputs.append(column)
        record("smarts_match", total, outputs)

    for op, queries, call in (("mol_match", QUERIES, eng.mol_match),
                              ("mol_match_chiral", CHIRAL_QUERIES, eng.mol_match_chiral)):
        if not out["ops"].get(op, {}).get("supported", True):
            continue
        total, outputs, per_query, calls = 0, [], [], ([], [])
        for qi, text in enumerate(queries):
            query = eng.query_mol(text)
            column, query_ns = [], 0
            for mol in mols:
                if mol is None:
                    column.append(None)
                    continue
                ns, value = timed(call, mol, query)
                total += ns
                query_ns += ns
                calls[qi > 0].append(ns)
                column.append(value if isinstance(value, dict) else match_key(value))
            outputs.append(column)
            per_query.append(query_ns)
        record(op, total, outputs)
        # The first query is the first stereo-aware call on each molecule, so
        # it pays any lazy stereo perception; later queries can reuse it.
        out["ops"][op]["first_query_ns"] = per_query[0]
        out["ops"][op]["later_queries_ns"] = sum(per_query[1:])
        out["ops"][op]["call_us"] = {
            name: {"p50": statistics.median(c) / 1e3,
                   "p95": sorted(c)[int(0.95 * (len(c) - 1))] / 1e3}
            for name, c in (("first_query", calls[0]), ("later_queries", calls[1])) if c}

    replacement = eng.query_mol("OS") if engine_name != "cosmolkit" else None
    for op in ("delete", "replace", "sidechain"):
        if not out["ops"].get(op, {}).get("supported", True):
            continue
        total, outputs = 0, []
        for text in EDIT_QUERIES:
            query = eng.query_mol(text)
            column = []
            for mol in mols:
                if mol is None:
                    column.append(None)
                    continue
                if op == "delete":
                    ns, value = timed(eng.delete, mol, query)
                elif op == "replace":
                    ns, value = timed(eng.replace, mol, query, replacement, text == "Cl")
                else:
                    ns, value = timed(eng.sidechain, mol, query)
                total += ns
                column.append(value)
            outputs.append(column)
        record(op, total, outputs)

    if out["ops"].get("library_build", {}).get("supported", True):
        ns, lib = timed(eng.library_build, live)
        record("library_build", ns, None)
        total, outputs = 0, []
        for text in LIBRARY_QUERIES:
            query = eng.query_mol(text)
            if isinstance(lib, dict):
                outputs.append(lib)
                continue
            ns, value = timed(eng.library_search, lib, query)
            total += ns
            # Library indices refer to parsed rows only; map back to row numbers.
            outputs.append(value)
        record("library_search", total, outputs)
        out["library_rows"] = [i for i, m in enumerate(mols) if m is not None]

    if out["ops"].get("tautomer_build", {}).get("supported", True):
        build_total, match_total, outputs = 0, 0, []
        for text in TAUTOMER_QUERIES:
            ns, tq = timed(eng.tautomer_build, eng.query_mol(text))
            build_total += ns
            column = []
            for mol in mols:
                if mol is None or isinstance(tq, dict):
                    column.append(tq if isinstance(tq, dict) else None)
                    continue
                ns, value = timed(eng.tautomer_match, tq, mol)
                match_total += ns
                column.append(value if isinstance(value, dict) else match_key(value))
            outputs.append(column)
        record("tautomer_build", build_total, None)
        record("tautomer_match", match_total, outputs)
    return out


# ---------------------------------------------------------------- parent

def run_worker(arm: str, path: Path | None, args, capture: bool) -> dict:
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    if path is not None:
        env["PYTHONPATH"] = str(path)
    engine = "chematic" if arm.startswith("chematic") else arm
    cmd = [sys.executable, "-I" if path is None else "-s", __file__, "--worker", engine,
           "--corpus", str(args.corpus), "--limit", str(args.limit), "--seed", str(args.seed)]
    if capture:
        cmd.append("--capture")
    start = time.perf_counter()
    try:
        proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=args.seconds)
    except subprocess.TimeoutExpired:
        return {"worker": "timeout", "wall_s": time.perf_counter() - start}
    wall = time.perf_counter() - start
    if proc.returncode:
        tail = proc.stderr.strip().splitlines()[-1:] or ["no stderr"]
        return {"worker": "exit", "returncode": proc.returncode, "error": tail[0][:300], "wall_s": wall}
    result = json.loads(proc.stdout)
    result["worker"] = "ok"
    result["wall_s"] = wall
    return result


def topology(Chem, smiles: str) -> str | None:
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return None
    for atom in mol.GetAtoms():
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(0)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        atom.SetIsAromatic(False)
    for bond in mol.GetBonds():
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        bond.SetBondDir(Chem.BondDir.NONE)
        if bond.GetBondType() == Chem.BondType.AROMATIC:
            bond.SetBondType(Chem.BondType.ONEANDAHALF)
    mol.UpdatePropertyCache(False)
    Chem.FastFindRings(mol)
    return Chem.MolToSmiles(mol)


def classify(ref, got, comparable: bool, normalize=None) -> tuple[str, bool]:
    if not comparable or ref is None or isinstance(ref, dict):
        return "unevaluable", False
    if got is None:
        return "unevaluable", False
    if isinstance(got, dict):
        return got["error"], False
    if normalize is not None:
        ref, got = normalize(ref), normalize(got)
        if ref != got and sorted(ref, key=str) == sorted(got, key=str):
            return "order_only", False
    elif ref and isinstance(ref[0], list):
        ref, got = sorted(map(tuple, ref)), sorted(map(tuple, got))
    return ("agree", False) if ref == got else ("disagree", True)


def compare(ref: dict, arm: dict, Chem, rows: list[str]) -> dict:
    """Outcome counts of ``arm`` against the RDKit reference outputs."""
    result = {}
    comparable = [isinstance(r, int) and isinstance(a, int) and r == a
                  for r, a in zip(ref["atoms"], arm["atoms"])]
    topo_cache: dict[str, str | None] = {}

    def topo_list(values):
        out = []
        for smiles in values:
            if smiles not in topo_cache:
                topo_cache[smiles] = topology(Chem, smiles)
            out.append(topo_cache[smiles])
        return out

    for op in OPS:
        info = arm["ops"].get(op, {"supported": False})
        if not info.get("supported"):
            result[op] = {"unsupported": True}
            continue
        if op in ("library_build", "tautomer_build"):
            continue
        counts = {k: 0 for k in ("agree", "order_only", "disagree", "refused", "failed", "unevaluable")}
        examples = []
        r_out, a_out = ref["outputs"][op], arm["outputs"][op]
        if op == "library_search":
            ref_rows, arm_rows = ref["library_rows"], arm["library_rows"]
            shared = set(ref_rows) & {r for r, ok in zip(range(len(comparable)), comparable) if ok}
            shared &= set(arm_rows)
            for q, (r_hits, a_hits) in enumerate(zip(r_out, a_out)):
                if isinstance(a_hits, dict):
                    counts[a_hits["error"]] += 1
                    continue
                r_set = {ref_rows[i] for i in r_hits} & shared
                a_set = {arm_rows[i] for i in a_hits} & shared
                key = "agree" if r_set == a_set else "disagree"
                counts[key] += 1
                if key == "disagree" and len(examples) < 5:
                    examples.append({"query": LIBRARY_QUERIES[q],
                                     "missing": sorted(r_set - a_set)[:5],
                                     "extra": sorted(a_set - r_set)[:5]})
            counts["shared_rows"] = len(shared)
            result[op] = {"counts": counts, "examples": examples}
            continue
        queries = {"smarts_match": QUERIES, "mol_match": QUERIES, "mol_match_chiral": CHIRAL_QUERIES,
                   "tautomer_match": TAUTOMER_QUERIES}.get(op, EDIT_QUERIES)
        normalize = topo_list if op in ("delete", "replace", "sidechain") else None
        ok_rows = comparable
        for q, (r_col, a_col) in enumerate(zip(r_out, a_out)):
            for i, (r_val, a_val) in enumerate(zip(r_col, a_col)):
                key, bad = classify(r_val, a_val, ok_rows[i], normalize)
                counts[key] += 1
                if bad and len(examples) < 5:
                    examples.append({"query": queries[q], "row_smiles": rows[i]})
        result[op] = {"counts": counts, "examples": examples}
    return result


def dist(values: list[float]) -> dict:
    values = sorted(values)
    if not values:
        return {}

    def q(p):
        return values[min(len(values) - 1, int(p * (len(values) - 1) + 0.5))]

    return {"n": len(values), "p10": q(0.1), "median": statistics.median(values), "p90": q(0.9)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", choices=("chematic", "rdkit", "cosmolkit"))
    parser.add_argument("--capture", action="store_true")
    parser.add_argument("--corpus", type=Path, required=True)
    parser.add_argument("--limit", type=int, default=1500)
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--blocks", type=int, default=5)
    parser.add_argument("--seconds", type=float, default=1800.0)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--arms", default=",".join(DEFAULT_ARMS),
                        help="comma-separated subset of " + ",".join(KNOWN_ARMS))
    for arm in KNOWN_ARMS:
        parser.add_argument(f"--{arm}-path", type=Path)
    args = parser.parse_args()
    global ARMS
    ARMS = tuple(a for a in args.arms.split(",") if a)
    unknown = set(ARMS) - set(KNOWN_ARMS)
    if unknown:
        parser.error(f"unknown arms: {sorted(unknown)}")
    if args.worker:
        print(json.dumps(worker(args.worker, args.corpus, args.limit, args.seed, args.capture)))
        return
    if args.output is None:
        parser.error("--output is required")
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    data = args.corpus.read_bytes()
    rows = load_rows(args.corpus, args.limit, args.seed)
    report = {
        "schema": "published-search-lane/v1",
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "host": {"platform": platform.platform(), "python": sys.version, "cpus": os.cpu_count()},
        "corpus": {"path": str(args.corpus), "sha256": sha(data), "limit": args.limit,
                   "shuffle_seed": args.seed},
        "script_sha256": sha(Path(__file__).read_bytes()),
        "arms": list(ARMS),
        "queries": {"match": QUERIES, "chiral_match": CHIRAL_QUERIES, "edit": EDIT_QUERIES, "library": LIBRARY_QUERIES,
                    "tautomer": TAUTOMER_QUERIES},
        "load_average_start": list(os.getloadavg()),
        "blocks": [],
    }
    captured = {}
    for block in range(args.blocks):
        order = ARMS[block % len(ARMS):] + ARMS[:block % len(ARMS)]
        entry = {}
        for arm in order:
            path = getattr(args, f"{arm}_path".replace("-", "_"))
            result = run_worker(arm, path, args, capture=block == 0)
            if block == 0 and result.get("worker") == "ok":
                captured[arm] = result
                result = {k: v for k, v in result.items() if k != "outputs"}
            entry[arm] = result
        report["blocks"].append(entry)
        print(f"block {block + 1}/{args.blocks}", {a: entry[a].get("worker") for a in ARMS}, flush=True)
    report["load_average_end"] = list(os.getloadavg())
    summary = {}
    ref = captured.get("rdkit")
    for arm in ARMS:
        first = report["blocks"][0][arm]
        arm_summary = {"version": first.get("version"), "worker": first.get("worker")}
        if first.get("worker") == "ok":
            atoms = first["atoms"]
            arm_summary["rows"] = len(atoms)
            arm_summary["parse_refused"] = sum(isinstance(a, dict) for a in atoms)
            timing = {"parse_ms": dist([b[arm]["parse_ns"] / 1e6 for b in report["blocks"]
                                        if b[arm].get("worker") == "ok"]),
                      "import_ms": dist([b[arm]["import_ns"] / 1e6 for b in report["blocks"]
                                         if b[arm].get("worker") == "ok"])}
            for op in OPS:
                samples = [b[arm]["ops"][op]["ns"] / 1e6 for b in report["blocks"]
                           if b[arm].get("worker") == "ok" and b[arm]["ops"][op].get("supported")]
                timing[op + "_ms"] = dist(samples) if samples else "unsupported"
            for op in ("mol_match", "mol_match_chiral"):
                ok = [b[arm]["ops"][op] for b in report["blocks"]
                      if b[arm].get("worker") == "ok" and b[arm]["ops"][op].get("supported")]
                if ok and "first_query_ns" in ok[0]:
                    timing[op + "_first_query_ms"] = dist([o["first_query_ns"] / 1e6 for o in ok])
                    timing[op + "_later_queries_ms"] = dist([o["later_queries_ns"] / 1e6 for o in ok])
                    timing[op + "_call_us"] = {
                        name: {k: statistics.median(o["call_us"][name][k] for o in ok) for k in ("p50", "p95")}
                        for name in ok[0]["call_us"]}
            arm_summary["timing"] = timing
            if ref is not None and arm in captured:
                arm_summary["vs_rdkit"] = compare(ref, captured[arm], Chem, rows)
        summary[arm] = arm_summary
    report["summary"] = summary
    args.output.write_text(json.dumps(report, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
