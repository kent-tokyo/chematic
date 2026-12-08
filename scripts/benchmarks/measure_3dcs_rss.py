#!/usr/bin/env python3
"""Measure peak child RSS on the fixed, previously selected 3DCS structures."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import platform
import sys
import tempfile

import measure_openbind_rss as rss
import probe_openbind_versions as versions

ROOT = Path(__file__).resolve().parents[2]
SELECTION = ROOT / 'validation/results/3dcs-chirality-2026-12-09/selection.json.gz'
PROTOCOL = '6939de7c7e50e1e6added18f259420a50e96e683'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--chematic-wheel', type=Path, required=True)
    parser.add_argument('--chematic-site', type=Path, required=True)
    parser.add_argument('--rdkit-wheel', type=Path, required=True)
    parser.add_argument('--rdkit-site', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if platform.system() != 'Darwin':
        raise ValueError('Darwin wait4 ru_maxrss is required for byte units')
    verified = {'chematic': rss.verify_wheel(args.chematic_wheel, args.chematic_site),
                'rdkit': versions.verify_wheel(args.rdkit_wheel, args.rdkit_site, versions.WHEEL_2025)}
    selection = json.loads(gzip.decompress(SELECTION.read_bytes()))
    if selection['protocol_commit'] != PROTOCOL or len(selection['selected']) != 100:
        raise ValueError('unexpected selection')
    rows = []
    with tempfile.TemporaryDirectory(prefix='chematic-3dcs-rss-') as temp:
        job = Path(temp) / 'job.json'
        for item in selection['selected']:
            job.write_text(json.dumps({'smiles': item['smiles'], 'confs': 5}), encoding='utf-8')
            arms = [('chematic-1.3.3', args.chematic_site), ('rdkit-2025.09.3', args.rdkit_site)]
            if len(rows) % 2:
                arms.reverse()
            result = {'key': item['key'], 'arms': {}}
            for name, site in arms:
                kind = 'rdkit' if name.startswith('rdkit') else 'chematic'
                result['arms'][name] = rss.measure(kind, job, site, 45)
            rows.append(result)
            if len(rows) % 10 == 0:
                print(f'{len(rows)} / 100', flush=True)
    report = {'scope': 'post-hoc process peak RSS; imports, embedding, MMFF or UFF, UFF and pruning',
              'protocol_commit': PROTOCOL, 'selection_sha256': digest(SELECTION),
              'driver_sha256': digest(Path(__file__)), 'rss_driver_sha256': digest(Path(rss.__file__)),
              'worker_sha256': digest(ROOT / 'scripts/benchmarks/bench_published_3d_unseen.py'),
              'candidate_wheel_sha256': rss.WHEEL_SHA, 'rdkit_wheel_sha256': versions.WHEEL_2025,
              'wheel_files_verified': verified, 'platform': platform.platform(),
              'python': sys.version.split()[0], 'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
