#!/usr/bin/env python3
"""Extract ranked coordinates from the exposed PDB discordance artifact."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('source', type=Path)
parser.add_argument('output', type=Path)
args = parser.parse_args()
digest = hashlib.sha256(args.source.read_bytes()).hexdigest()
if digest != 'af7c2d7b4663242e9504a6104b014a5d4daae8d76422adfe887ab679612b5f01':
    parser.error('unexpected source artifact hash')
rows = [json.loads(line) for line in gzip.open(args.source, 'rt')]
out = []
for row in rows:
    if row.get('record') != 'row' or row.get('outcome') != 'ok':
        continue
    candidates = sorted(row['candidates'], key=lambda c: (
        c['chematic']['status'] != 0, c['chematic']['energy'], c['index']))
    out.append({'name': row['name'], 'smiles': row['smiles'], 'candidates': [
        {'index': c['index'], 'coords': c['chematic']['end']} for c in candidates]})
if len(out) != 16 or any(len(r['candidates']) != 50 for r in out):
    parser.error('expected 16 rows with 50 candidates each')
raw = json.dumps({'source_sha256': digest, 'rows': out}, separators=(',', ':')).encode()
args.output.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
