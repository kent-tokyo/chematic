#!/usr/bin/env python3
"""Apply the frozen tracked-SDF/SMI exposure screen to OpenBind records."""
import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess

from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parents[2]
BASE = 'e98b6f1ee9a0d70080a150b30bc2f86de2ff2366'
FILES = ('xtal-76.sdf', 'xtal-32.sdf')
SOURCE = ROOT / 'validation/benchmark_corpora/openbind-2026-12-09'


def key(mol):
    if mol is None:
        return None
    try:
        return Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True, isomericSmiles=True)
    except (ValueError, RuntimeError):
        return None


def sdf_keys(data):
    return [key(m) for m in Chem.ForwardSDMolSupplier(io.BytesIO(data), removeHs=False)]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--book-dir', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    if __import__('rdkit').__version__ != '2025.09.3':
        raise SystemExit('RDKit 2025.09.3 is required by the frozen protocol')
    rows, first = [], {}
    for filename in FILES:
        data = (SOURCE / filename).read_bytes()
        for index, k in enumerate(sdf_keys(data)):
            duplicate_of = first.get(k) if k is not None else None
            row = {'source': f'{filename}#{index}', 'key': k, 'duplicate_of': duplicate_of,
                   'matches': []}
            rows.append(row)
            if k is not None and duplicate_of is None:
                first[k] = row['source']
    wanted = {r['key'] for r in rows if r['key'] is not None}
    ls = subprocess.check_output(['git', 'ls-tree', '-r', '--name-only', BASE], cwd=ROOT, text=True)
    paths = sorted(p for p in ls.splitlines() if p.endswith(('.sdf', '.sdf.gz', '.smi', '.smi.gz')))
    books = [(args.book_dir / x).resolve(strict=True) for x in ('cdk2.sdf', 'bzr.sdf')]
    expected_books = ('5b11476d71a589f7e4ae42bbed347eb5e10891756f26469c14bd41a74a93bdf6',
                      '2d21804fa68a63f08ce47b60f1c899fd264642c95bdafa97601b82e8aa4d1bbd')
    if any(hashlib.sha256(p.read_bytes()).hexdigest() != expected for p, expected in zip(books, expected_books)):
        raise SystemExit('RDKit Book source hash mismatch')
    sources = []
    matches = {k: [] for k in wanted}
    for path in paths + [str(p) for p in books]:
        data = (Path(path).read_bytes() if path.startswith('/') else
                subprocess.check_output(['git', 'show', f'{BASE}:{path}'], cwd=ROOT))
        digest = hashlib.sha256(data).hexdigest()
        decoded = gzip.decompress(data) if path.endswith('.gz') else data
        if path.endswith(('.sdf', '.sdf.gz')):
            keys = sdf_keys(decoded)
        else:
            lines = decoded.decode('utf-8').splitlines()
            smiles = [line.split()[0] for line in lines if line.strip() and not line.lstrip().startswith('#')]
            keys = [key(Chem.MolFromSmiles(s)) for s in smiles]
        for k in wanted.intersection(keys):
            matches[k].append(path)
        sources.append({'path': path if not path.startswith('/') else f'RDKit-2025.09.3/{Path(path).name}',
                        'sha256': digest, 'records': len(keys),
                        'unparseable': sum(k is None for k in keys)})
    for row in rows:
        row['matches'] = matches.get(row['key'], [])
    report = {'base': BASE, 'rdkit': __import__('rdkit').__version__,
              'scope': 'tracked SDF/SMI files plus two RDKit Book SDF files; excludes other formats and private/external data',
              'inputs': [{'name': n, 'sha256': hashlib.sha256((SOURCE / n).read_bytes()).hexdigest()} for n in FILES],
              'screened_sources': sources, 'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print('rows', len(rows), 'unparseable', sum(r['key'] is None for r in rows),
          'duplicates', sum(r['duplicate_of'] is not None for r in rows),
          'known_matches', sum(bool(r['matches']) for r in rows),
          'screen_files', len(sources), 'screen_unparseable', sum(s['unparseable'] for s in sources))


if __name__ == '__main__':
    main()
