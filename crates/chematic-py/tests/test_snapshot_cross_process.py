"""Prepared indexes must retain search semantics after a process restart."""
import json
import subprocess
import sys

import chematic
import pytest


@pytest.mark.parametrize("fp", ["ecfp4", "rdkit_ecfp4", "ecfp6", "ecfp4_chiral", "fcfp4", "maccs", "topo_path"])
@pytest.mark.parametrize("population_sorted", [False, True])
def test_snapshot_survives_process_restart(tmp_path, fp, population_sorted):
    rows = ["invalid[[", "CCO", "C", "CCO", "c1ccccc1", "F[C@H](Cl)Br"]
    index = chematic.PreparedFingerprintIndex.from_smiles(
        rows, fp=fp, population_sorted=population_sorted
    )
    path = tmp_path / "index.cidx"
    index.save_snapshot(path)
    query = "CCO"
    expected = {
        "failed": index.failed_indices(),
        "smiles": [index.get_smiles(i) for i in range(len(index))],
        "searches": [index.search_threshold(query, threshold, k=len(rows)) for threshold in (0.0, 0.7, 0.9, 1.0)],
    }
    script = '''
import json, sys
import chematic
index = chematic.PreparedFingerprintIndex.load_snapshot(sys.argv[1], max_entries=10)
print(json.dumps({"failed": index.failed_indices(),
    "smiles": [index.get_smiles(i) for i in range(len(index))],
    "searches": [index.search_threshold("CCO", threshold, k=6) for threshold in (0.0, 0.7, 0.9, 1.0)]}))
'''
    completed = subprocess.run(
        [sys.executable, "-c", script, str(path)], check=True, text=True, capture_output=True
    )
    # JSON encodes result tuples as arrays.
    assert json.loads(completed.stdout) == json.loads(json.dumps(expected))
