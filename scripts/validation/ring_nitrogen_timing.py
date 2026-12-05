#!/usr/bin/env python3
"""Measure paired embedding cost for a recorded beta-lactam corpus subset."""
import argparse
import hashlib
import json
import platform
import statistics
import sys
import time
import zipfile
from pathlib import Path

import chematic
import chematic.chematic as native


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--candidate-wheel', type=Path, required=True)
    p.add_argument('--corpus-report', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    with zipfile.ZipFile(a.candidate_wheel) as z:
        names = [n for n in z.namelist() if n.startswith('chematic/chematic.') and n.endswith('.so')]
        if len(names) != 1 or hashlib.sha256(z.read(names[0])).hexdigest() != sha(native.__file__):
            raise ValueError('loaded extension differs from wheel')
    report = json.loads(a.corpus_report.read_text())
    selected = [r for r in report['rows'] if r.get('beta_lactam_centers') and 'excluded' not in r]
    molecules = [(r['index'], chematic.from_smiles(r['canonical_smiles']).add_hydrogens()) for r in selected]
    if len(molecules) != 34:
        raise ValueError('unexpected eligible subset')
    def run(arm):
        t = time.perf_counter()
        for _, mol in molecules:
            fn = mol.etkdg_embed_corrected if arm == 'corrected' else mol.etkdg_embed_corrected_relaxed_ring_nitrogen
            coords = fn(random_seed=42, et_version=4)
            if len(coords) != mol.atom_count:
                raise ValueError('embedding failed')
        return time.perf_counter() - t
    run('corrected')
    run('relaxed')
    rounds = []
    for i in range(5):
        result = {}
        for arm in (('corrected', 'relaxed') if i % 2 == 0 else ('relaxed', 'corrected')):
            result[arm] = run(arm)
        rounds.append(result)
    out = {'wheel_sha256': sha(a.candidate_wheel), 'extension_sha256': sha(native.__file__),
           'corpus_report_sha256': sha(a.corpus_report), 'script_sha256': sha(__file__),
           'platform': platform.platform(), 'python': sys.version,
           'indices': [i for i, _ in molecules], 'rounds_seconds': rounds,
           'medians_seconds': {arm: statistics.median(r[arm] for r in rounds) for arm in ('corrected', 'relaxed')}}
    a.output.write_text(json.dumps(out, indent=1, allow_nan=False) + '\n')
    print(out['medians_seconds'])


if __name__ == '__main__':
    main()
