#!/usr/bin/env python3
"""Post-hoc exact-key screen of explicitly named SMILES fields in tracked tables."""
import csv
from functools import lru_cache
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess

from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parents[2]
BASE = 'e98b6f1ee9a0d70080a150b30bc2f86de2ff2366'
ORIGINAL = ROOT / 'validation/results/openbind-3d-2026-12-09/exposure.json'


@lru_cache(maxsize=100_000)
def canonical(smiles):
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        return Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True, isomericSmiles=True)
    except (ValueError, RuntimeError):
        return None


def smiles_field(name):
    return isinstance(name, str) and (name.lower() == 'smi' or name.lower().endswith('smiles'))


def json_values(item):
    stack = [item]
    while stack:
        value = stack.pop()
        if isinstance(value, dict):
            for name, child in value.items():
                if smiles_field(name) and isinstance(child, str):
                    yield child
                elif smiles_field(name) and isinstance(child, list):
                    yield from (v for v in child if isinstance(v, str))
                elif isinstance(child, (dict, list)):
                    stack.append(child)
        elif isinstance(value, list):
            stack.extend(value)


def main():
    import argparse
    import rdkit
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if rdkit.__version__ != '2025.09.3':
        raise SystemExit('RDKit 2025.09.3 is required')
    RDLogger.DisableLog('rdApp.*')
    exposure_bytes = ORIGINAL.read_bytes()
    exposure = json.loads(exposure_bytes)
    wanted = {r['key'] for r in exposure['rows'] if r['key'] is not None and r['duplicate_of'] is None}
    listing = subprocess.check_output(['git', 'ls-tree', '-r', '--name-only', BASE], cwd=ROOT, text=True)
    suffixes = ('.csv', '.tsv', '.jsonl', '.csv.gz', '.tsv.gz', '.jsonl.gz')
    paths = sorted(p for p in listing.splitlines() if p.lower().endswith(suffixes))
    matches = {key: [] for key in wanted}
    files = []
    csv.field_size_limit(16 * 1024 * 1024)
    for path in paths:
        data = subprocess.check_output(['git', 'show', f'{BASE}:{path}'], cwd=ROOT)
        binary = gzip.GzipFile(fileobj=io.BytesIO(data)) if path.lower().endswith('.gz') else io.BytesIO(data)
        text = io.TextIOWrapper(binary, encoding='utf-8', errors='strict', newline='')
        record = {'path': path, 'sha256': hashlib.sha256(data).hexdigest(), 'records': 0,
                  'smiles_values': 0, 'invalid_smiles': 0, 'parse_errors': 0, 'has_smiles_field': False}
        def consume(s):
            record['smiles_values'] += 1
            k = canonical(s)
            if k is None:
                record['invalid_smiles'] += 1
            elif k in matches and path not in matches[k]:
                matches[k].append(path)
        try:
            if '.jsonl' in path.lower():
                for line in text:
                    if not line.strip():
                        continue
                    record['records'] += 1
                    try:
                        item = json.loads(line)
                    except json.JSONDecodeError:
                        record['parse_errors'] += 1
                        continue
                    values = list(json_values(item))
                    record['has_smiles_field'] |= bool(values)
                    for s in values:
                        consume(s)
            else:
                reader = csv.DictReader(text, delimiter='\t' if '.tsv' in path.lower() else ',')
                fields = [f for f in (reader.fieldnames or []) if smiles_field(f)]
                record['has_smiles_field'] = bool(fields)
                for row in reader:
                    record['records'] += 1
                    for field in fields:
                        val = row.get(field)
                        if isinstance(val, str) and val.strip():
                            consume(val.strip())
        except (UnicodeError, csv.Error, OSError, EOFError, ValueError) as exc:
            record['parse_errors'] += 1
            record['error'] = f'{type(exc).__name__}: {str(exc)[:200]}'
        finally:
            text.close()
        files.append(record)
    report = {'scope': 'post-hoc tracked CSV/TSV/JSONL fields named smi or ending in smiles; other fields and file types excluded',
              'base': BASE, 'rdkit': rdkit.__version__, 'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'exposure_sha256': hashlib.sha256(exposure_bytes).hexdigest(), 'files': files,
              'matches': [{'key': k, 'sources': v} for k, v in sorted(matches.items()) if v]}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print('files', len(files), 'files_with_smiles', sum(f['has_smiles_field'] for f in files),
          'values', sum(f['smiles_values'] for f in files), 'invalid', sum(f['invalid_smiles'] for f in files),
          'parse_errors', sum(f['parse_errors'] for f in files), 'matching_keys', len(report['matches']))


if __name__ == '__main__':
    main()
