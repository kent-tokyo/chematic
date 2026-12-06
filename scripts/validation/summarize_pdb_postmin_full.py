#!/usr/bin/env python3
"""Validate shard membership and summarize both arms of the exposed PDB run."""
import collections
import gzip
import json
import math
import statistics
import sys
from pathlib import Path

from rdkit import Chem
from rdkit import rdBase
from rdkit.Chem import AllChem

SDF = Path("validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf")
ARMS = ("rdkit-v3-postmin10", "chematic-compact10")
if rdBase.rdkitVersion != "2026.09.3":
    raise ValueError("the parameter audit requires RDKit 2026.09.3")
refs = list(Chem.SDMolSupplier(str(SDF)))
if len(refs) != 300 or any(m is None for m in refs):
    raise ValueError("expected exactly 300 readable reference molecules")
names = [m.GetProp("_Name") for m in refs]
if len(set(names)) != len(names):
    raise ValueError("reference names are not unique")

rows = []
for shard in range(10):
    path = Path(sys.argv[1]) / f"seed42-shard{shard}.json"
    if path.exists():
        data = json.loads(path.read_text())
    else:
        path = Path(str(path) + ".gz")
        with gzip.open(path, "rt") as stream:
            data = json.load(stream)
    if (data["confs"], data["seed"], data["mmff_iters"]) != (50, 42, 500):
        raise ValueError(f"unexpected run parameters: {path}")
    expected = refs[shard::10]
    actual = data["rows"]
    if len(actual) != len(expected):
        raise ValueError(f"missing rows: {path}")
    for row, ref in zip(actual, expected):
        if row["name"] != ref.GetProp("_Name") or row["smiles"] != ref.GetProp("smiles"):
            raise ValueError(f"row or SMILES mismatch: {path}")
        if set(row["arms"]) != set(ARMS):
            raise ValueError(f"missing or extra arm: {row['name']}")
        for arm, version in zip(ARMS, ("2026.09.3", "1.3.0")):
            result = row["arms"][arm]
            if result["outcome"] == "ok":
                n = result["n"]
                if (result["version"] != version or not 1 <= n <= 10
                    or any(len(result[k]) != n for k in ("status", "energy", "rms_optimized"))
                    or not all(math.isfinite(result[k]) and result[k] >= 0 for k in ("embed_s", "opt_s"))):
                    raise ValueError(f"invalid result in {row['name']} / {arm}")
        rows.append(row)

common = [r for r in rows if all(r["arms"][a]["outcome"] == "ok" for a in ARMS)]
summary = {"input": len(rows), "common_successes": len(common), "arms": {}, "paired": {}}
for arm in ARMS:
    data = [r["arms"][arm] for r in rows]
    ok = [r for r in data if r["outcome"] == "ok"]
    if any(not r["rms_optimized"] or not all(math.isfinite(v) for v in r["rms_optimized"]) for r in ok):
        raise ValueError(f"empty or nonfinite RMS values in {arm}")
    times = sorted(r["embed_s"] + r["opt_s"] for r in ok)
    common_times = sorted(r["arms"][arm]["embed_s"] + r["arms"][arm]["opt_s"] for r in common)
    summary["arms"][arm] = {
        "outcomes": dict(collections.Counter(r["outcome"] for r in data)),
        "force_fields": dict(collections.Counter(r["ff"] for r in ok)),
        "within_1a_over_all_input": sum(min(r["rms_optimized"]) <= 1.0 for r in ok),
        "returned_conformers": sum(r["n"] for r in ok),
        "converged_returned": sum(r["converged"] for r in ok),
        "short_ensembles": sum(r["n"] < 10 for r in ok),
        "total_seconds_median": statistics.median(times) if times else None,
        "total_seconds_p95": times[min(len(times)-1, int(0.95 * (len(times)-1) + 0.5))] if times else None,
        "common_seconds_median": statistics.median(common_times) if common_times else None,
        "common_seconds_p95": common_times[min(len(common_times)-1, int(0.95 * (len(common_times)-1) + 0.5))] if common_times else None,
    }

for row in rows:
    a, b = (row["arms"][arm] for arm in ARMS)
    if a["outcome"] == b["outcome"] == "ok":
        hit_a = min(a["rms_optimized"]) <= 1.0
        hit_b = min(b["rms_optimized"]) <= 1.0
        key = f"rdkit_{int(hit_a)}_chematic_{int(hit_b)}"
        summary["paired"][key] = summary["paired"].get(key, 0) + 1
summary["failures"] = [{"name": r["name"], "arms": {a: r["arms"][a] for a in ARMS
                       if r["arms"][a]["outcome"] != "ok"}} for r in rows
                       if any(r["arms"][a]["outcome"] != "ok" for a in ARMS)]
summary["rdkit_uff_parameter_audit"] = []
for row in rows:
    rdkit_result = row["arms"][ARMS[0]]
    if rdkit_result.get("ff") == "UFF":
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None:
            raise ValueError(f"RDKit could not parse {row['name']}")
        mol = Chem.AddHs(mol)
        summary["rdkit_uff_parameter_audit"].append({
            "name": row["name"], "all_uff_parameters": bool(AllChem.UFFHasAllMoleculeParams(mol))})
print(json.dumps(summary, indent=2, sort_keys=True))
