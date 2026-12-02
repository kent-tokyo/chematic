#!/usr/bin/env python3
"""Measure per-molecule 2D fingerprint time by atom and feature counts."""
import hashlib
import json
import sys
import time
from pathlib import Path

import chematic

for corpus in sys.argv[1:]:
    rows = Path(corpus).read_text().splitlines()[:3000]
    groups = {}
    digest = hashlib.sha256()
    for row in rows:
        molecule = chematic.from_smiles(row)
        atoms = molecule.atom_count
        features = sum(molecule.pharmacophore_feature_counts())
        started = time.perf_counter_ns()
        value = molecule.pharmacophore_fp()
        elapsed = time.perf_counter_ns() - started
        digest.update(value)
        atom_group = "1-15" if atoms <= 15 else "16-30" if atoms <= 30 else "31+"
        feature_group = "0-5" if features <= 5 else "6-15" if features <= 15 else "16+"
        groups.setdefault((atom_group, feature_group), []).append(elapsed)
    timings = sorted((value for group in groups.values() for value in group), reverse=True)
    summary = {
        str(key): {"count": len(values), "ns": sum(values)}
        for key, values in sorted(groups.items())
    }
    print(json.dumps({
        "corpus": corpus,
        "sha256": digest.hexdigest(),
        "groups": summary,
        "top_1_percent_time_share": sum(timings[:max(1, len(timings) // 100)]) / sum(timings),
    }), flush=True)
