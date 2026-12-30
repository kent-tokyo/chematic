#!/usr/bin/env python3
"""Pre-registered SMARTS and MCS holdout: chematic defaults vs RDKit defaults.

See benchmarks/2026-12-16-smarts-mcs-holdout/PROTOCOL.md. Subcommands:

- ``select``  pick the holdout molecules from ChEMBL 36 chemreps;
- ``mcs``     default MCS calls on pairs / groups of three (one chunk);
- ``smarts``  default substructure matches against RDKit's bundled SMARTS;
- ``summary`` merge the chunk outputs into ``summary.json`` and a table.

Only the published RDKit 2026.9.3 wheel is the reference. chematic is called
exactly as a user would without options: ``find_mcs_smarts_checked(mols)`` and
``Mol.find_matches(smarts)``.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import statistics
import sys
import time
from pathlib import Path

SELECT_PREFIX = "a5"  # sha256(chembl_id) hex prefix: about 1 in 256 rows
SKIP_FIRST_ROWS = 400  # rows used by the toolkit-landscape MCS comparison
N_MOLECULES = 2000
MAX_HEAVY_ATOMS = 100
N_PAIRS = 500  # molecules 0..999
N_GROUPS = 100  # groups of three, molecules 1000..1299
RDKIT_TIMEOUT_S = 10
RDKIT_RETRY_TIMEOUT_S = 60
SMARTS_MAX_MATCHES = 10000


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def _rdkit_canon(smiles: str):
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    return None if mol is None else Chem.MolToSmiles(mol)


def cmd_select(args) -> int:
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    excluded = set()
    for path in args.exclude:
        for line in Path(path).read_text().splitlines():
            if line.strip():
                canon = _rdkit_canon(line.split()[0])
                if canon:
                    excluded.add(canon)
    picked = []
    with gzip.open(args.chemreps, "rt") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        for row_index, row in enumerate(reader):
            if row_index < SKIP_FIRST_ROWS or len(row) < 2 or not row[1]:
                continue
            key = _sha(row[0])
            if not key.startswith(SELECT_PREFIX):
                continue
            picked.append((key, row[0], row[1]))
    picked.sort()
    out = []
    from rdkit import Chem

    for _key, chembl_id, smiles in picked:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or mol.GetNumHeavyAtoms() > MAX_HEAVY_ATOMS:
            continue
        if Chem.MolToSmiles(mol) in excluded:
            continue
        out.append(f"{smiles}\t{chembl_id}")
        if len(out) == N_MOLECULES:
            break
    text = "\n".join(out) + "\n"
    Path(args.output).write_text(text)
    print(json.dumps({"candidates": len(picked), "selected": len(out), "excluded_known": len(excluded),
                      "sha256": _sha(text)}))
    return 0 if len(out) == N_MOLECULES else 1


def _load(path: str) -> list[str]:
    return [line.split("\t")[0] for line in Path(path).read_text().splitlines() if line.strip()]


def mcs_inputs(smiles: list[str]) -> list[list[int]]:
    pairs = [[2 * i, 2 * i + 1] for i in range(N_PAIRS)]
    base = 2 * N_PAIRS
    groups = [[base + 3 * i, base + 3 * i + 1, base + 3 * i + 2] for i in range(N_GROUPS)]
    return [ix for ix in pairs + groups if ix[-1] < len(smiles)]


def _rdkit_mcs(mols, timeout):
    from rdkit.Chem import rdFMCS

    started = time.perf_counter()
    result = rdFMCS.FindMCS(mols, timeout=timeout)
    return result, time.perf_counter() - started


def run_mcs_call(smiles: list[str]) -> dict:
    import chematic
    from rdkit import Chem

    row: dict = {"smiles": smiles}
    rd_mols = [Chem.MolFromSmiles(s) for s in smiles]
    result, elapsed = _rdkit_mcs(rd_mols, RDKIT_TIMEOUT_S)
    row["rdkit_s"] = round(elapsed, 4)
    if result.canceled:
        result, elapsed = _rdkit_mcs(rd_mols, RDKIT_RETRY_TIMEOUT_S)
        row["rdkit_retry_s"] = round(elapsed, 4)
    row["rdkit"] = [result.numAtoms, result.numBonds]
    row["rdkit_complete"] = not result.canceled
    started = time.perf_counter()
    try:
        mols = [chematic.from_smiles(s) for s in smiles]
        smarts, timed_out = chematic.find_mcs_smarts_checked(mols)
        row["chematic_s"] = round(time.perf_counter() - started, 4)
        row["chematic_complete"] = not timed_out
        query = Chem.MolFromSmarts(smarts) if smarts else None
        row["chematic"] = [0, 0] if query is None else [query.GetNumAtoms(), query.GetNumBonds()]
        row["chematic_smarts"] = smarts
        row["witness"] = query is None or all(m.HasSubstructMatch(query) for m in rd_mols)
    except Exception as error:  # noqa: BLE001 - recorded, not hidden
        row["chematic_s"] = round(time.perf_counter() - started, 4)
        row["chematic_complete"] = False
        row["chematic_error"] = getattr(error, "code", None) or type(error).__name__
    row["status"] = mcs_status(row)
    return row


def mcs_status(row: dict) -> str:
    if row.get("chematic_complete") and row["rdkit_complete"]:
        if row["chematic"] != row["rdkit"] or not row.get("witness", False):
            return "mismatch"
        return "match"
    if row["rdkit_complete"]:
        return "chematic_incomplete"
    if row.get("chematic_complete"):
        return "rdkit_incomplete"
    return "both_incomplete"


def cmd_mcs(args) -> int:
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    smiles = _load(args.holdout)
    calls = mcs_inputs(smiles)[args.start:args.stop]
    rows = []
    for ix in calls:
        row = run_mcs_call([smiles[i] for i in ix])
        row["rows"] = ix
        rows.append(row)
        if row["status"] != "match":
            print(ix, row["status"], row.get("chematic"), row["rdkit"], flush=True)
    Path(args.output).write_text(json.dumps({"lane": "mcs", "start": args.start, "stop": args.stop,
                                             "rows": rows}, indent=1))
    return 0


def rdkit_smarts_queries() -> list[tuple[str, str]]:
    """RDKit's bundled SMARTS (PAINS, fragment descriptors, Crippen, groups, SmartsLib)."""
    from rdkit import Chem, RDConfig

    data = Path(RDConfig.RDDataDir)
    found: list[tuple[str, str]] = []

    def add(source: str, smarts: str) -> None:
        smarts = smarts.strip()
        if smarts and Chem.MolFromSmarts(smarts) is not None:
            found.append((source, smarts))

    with open(data / "Pains" / "wehi_pains.csv") as handle:
        for row in csv.reader(handle):
            add("pains", row[0])
    for name, column, sep in (("FragmentDescriptors.csv", 2, "\t"), ("Crippen.txt", 1, "\t"),
                              ("FunctionalGroups.txt", 1, "\t")):
        for line in (data / name).read_text().splitlines():
            if not line.strip() or line.startswith(("#", "//")):
                continue
            parts = line.split(sep)
            if len(parts) > column:
                add(name.split(".")[0], parts[column])
    for name in ("RLewis_smarts.txt", "patty_rules.txt"):
        for line in (data / "SmartsLib" / name).read_text().splitlines():
            if line.strip() and not line.startswith("#"):
                add(name.split("_")[0], line.split()[0])
    seen, unique = set(), []
    for source, smarts in found:
        if smarts not in seen:
            seen.add(smarts)
            unique.append((source, smarts))
    return unique


def cmd_smarts(args) -> int:
    import chematic
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    smiles = _load(args.holdout)
    queries = rdkit_smarts_queries()
    rd_queries = [Chem.MolFromSmarts(q) for _s, q in queries]
    counts = {"pairs": 0, "match": 0, "mismatch": 0, "rdkit_capped": 0, "chematic_error": 0, "parse": 0}
    diffs = []
    chematic_s = rdkit_s = 0.0
    for mol_index, smi in enumerate(smiles):
        rd_mol = Chem.MolFromSmiles(smi)
        try:
            mol = chematic.from_smiles(smi)
        except Exception as error:  # noqa: BLE001
            counts["parse"] += 1
            diffs.append({"row": mol_index, "parse_error": str(error)[:200]})
            continue
        for (source, smarts), rd_query in zip(queries, rd_queries):
            counts["pairs"] += 1
            t0 = time.perf_counter()
            reference = rd_mol.GetSubstructMatches(rd_query, maxMatches=SMARTS_MAX_MATCHES)
            t1 = time.perf_counter()
            rdkit_s += t1 - t0
            if len(reference) >= SMARTS_MAX_MATCHES:
                counts["rdkit_capped"] += 1
                continue
            try:
                found = mol.find_matches(smarts, use_chirality=False)
            except Exception as error:  # noqa: BLE001
                counts["chematic_error"] += 1
                diffs.append({"row": mol_index, "smarts": smarts, "error": str(error)[:200]})
                continue
            finally:
                chematic_s += time.perf_counter() - t1
            if {frozenset(m) for m in found} == {frozenset(m) for m in reference}:
                counts["match"] += 1
            else:
                counts["mismatch"] += 1
                diffs.append({"row": mol_index, "source": source, "smarts": smarts,
                              "chematic": len({frozenset(m) for m in found}), "rdkit": len(reference)})
    out = {"lane": "smarts", "molecules": len(smiles), "queries": len(queries),
           "query_sha256": _sha("\n".join(q for _s, q in queries)), "counts": counts,
           "chematic_s": round(chematic_s, 3), "rdkit_s": round(rdkit_s, 3), "diffs": diffs}
    Path(args.output).write_text(json.dumps(out, indent=1))
    print(json.dumps(counts))
    return 0


def _pct(values: list[float], q: float) -> float | None:
    if not values:
        return None
    values = sorted(values)
    return round(values[min(len(values) - 1, int(q * len(values)))] * 1000, 1)


def cmd_summary(args) -> int:
    directory = Path(args.directory)
    mcs_rows, smarts = [], None
    for path in sorted(directory.glob("*.json")):
        if path.name == "summary.json":
            continue
        data = json.loads(path.read_text())
        if data.get("lane") == "mcs":
            mcs_rows.extend(data["rows"])
        elif data.get("lane") == "smarts":
            smarts = data
    statuses: dict[str, int] = {}
    for row in mcs_rows:
        statuses[row["status"]] = statuses.get(row["status"], 0) + 1
    times = {
        "chematic": [r["chematic_s"] for r in mcs_rows],
        "rdkit": [r["rdkit_s"] for r in mcs_rows],
    }
    summary = {
        "mcs": {
            "calls": len(mcs_rows), "statuses": statuses,
            "chematic_complete": sum(1 for r in mcs_rows if r.get("chematic_complete")),
            "rdkit_complete": sum(1 for r in mcs_rows if r["rdkit_complete"]),
            "ms": {k: {"p50": _pct(v, 0.5), "p95": _pct(v, 0.95), "p99": _pct(v, 0.99),
                       "total_s": round(sum(v), 2)} for k, v in times.items()},
            "not_match": [{k: r.get(k) for k in ("rows", "status", "chematic", "rdkit", "chematic_error")}
                          for r in mcs_rows if r["status"] != "match"],
        },
        "smarts": None if smarts is None else {k: smarts[k] for k in
                                               ("molecules", "queries", "query_sha256", "counts",
                                                "chematic_s", "rdkit_s")},
    }
    mcs_pass = statuses.get("mismatch", 0) == 0 and statuses.get("chematic_incomplete", 0) == 0
    smarts_pass = smarts is not None and smarts["counts"]["mismatch"] == 0 \
        and smarts["counts"]["chematic_error"] == 0 and smarts["counts"]["parse"] == 0
    summary["pass"] = {"mcs": mcs_pass, "smarts": smarts_pass}
    (directory / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary["pass"]), json.dumps(statuses), json.dumps(summary["smarts"]))
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("select")
    p.add_argument("--chemreps", required=True)
    p.add_argument("--exclude", nargs="*", default=[])
    p.add_argument("--output", required=True)
    p = sub.add_parser("mcs")
    p.add_argument("--holdout", required=True)
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--stop", type=int, default=N_PAIRS + N_GROUPS)
    p.add_argument("--output", required=True)
    p = sub.add_parser("smarts")
    p.add_argument("--holdout", required=True)
    p.add_argument("--output", required=True)
    p = sub.add_parser("summary")
    p.add_argument("directory")
    args = parser.parse_args()
    return {"select": cmd_select, "mcs": cmd_mcs, "smarts": cmd_smarts, "summary": cmd_summary}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
