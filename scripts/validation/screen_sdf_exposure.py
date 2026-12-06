#!/usr/bin/env python3
"""Screen SDF records against the historical graph index without coordinates.

A nonmatch is unverified: the historical exposure inventory is incomplete.
The input is hashed, then individual records are reduced to graph-only CTABs.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from rdkit import RDLogger, rdBase
from blind_candidate_archive import BASE, classify, exposure_sets
from blind_graph_control_backend import verify_wheel, WHEEL_SHA256
from blind_sdf_graph import BlindGraphError, graph_keys, mol_from_blind_record
from verify_blind_exposure_index import verify


def sha(data):
    return hashlib.sha256(data).hexdigest()


def records(raw):
    current = []
    for line in raw.splitlines(keepends=True):
        current.append(line)
        if line.strip() == b'$$$$':
            yield b''.join(current)
            current = []
    if any(line.strip() for line in current):
        raise ValueError('unterminated SDF record')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate', required=True, type=Path)
    parser.add_argument('--wheel', required=True, type=Path)
    parser.add_argument('--expected-sha256', required=True)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    index = BASE / 'exposure-index.jsonl.gz'
    summary = BASE / 'exposure-index-summary.json'
    partial = BASE / 'exposure-partial-keys.json'
    if args.output.resolve() in {p.resolve() for p in (args.candidate, args.wheel, index, summary, partial)}:
        parser.error('output must not overwrite an input')
    raw = args.candidate.read_bytes()
    if sha(raw) != args.expected_sha256:
        parser.error('candidate SHA-256 mismatch')
    checked_files = verify_wheel(args.wheel)
    indexed_rows = verify(index, summary)
    maps = exposure_sets(index, partial)
    rows = []
    RDLogger.DisableLog('rdApp.*')
    for number, record in enumerate(records(raw), 1):
        try:
            keys = graph_keys(mol_from_blind_record(record))
            status, reason = classify(keys, maps)
        except BlindGraphError as error:
            status, reason = 'refused', str(error)
        rows.append({'record': number, 'status': status, 'reason': reason})
    counts = Counter((row['status'], row['reason']) for row in rows)
    result = {
        'candidate_sha256': sha(raw), 'index_sha256': sha(index.read_bytes()),
        'partial_sha256': sha(partial.read_bytes()), 'indexed_rows': indexed_rows,
        'rdkit_version': rdBase.rdkitVersion, 'wheel_sha256': WHEEL_SHA256,
        'verified_wheel_files': len(checked_files),
        'script_sha256': sha(Path(__file__).read_bytes()),
        'exposure_inventory_complete': False, 'sealed_evaluation_ready': False,
        'counts': [{'status': status, 'reason': reason, 'count': count}
                   for (status, reason), count in sorted(counts.items())],
        'rows': rows,
    }
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'records': len(rows), 'counts': result['counts']}, sort_keys=True))


if __name__ == '__main__':
    main()
