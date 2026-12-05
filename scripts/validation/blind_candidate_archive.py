#!/usr/bin/env python3
"""Screen a pinned candidate archive by graph only; never certify a holdout."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import zipfile

from rdkit import RDLogger, rdBase
from blind_graph_control_backend import verify_wheel, WHEEL_SHA256
from blind_sdf_graph import BlindGraphError, graph_keys, mol_from_blind_record
from verify_blind_exposure_index import verify

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'benchmarks/2026-12-05-blind-graph-preflight'
ARCHIVE_SHA = 'd973fe178917f4ff9cc17cbba7401f464ad03a00389a404402020340d02a32ab'
PUBLISHER_MD5 = 'fdeac0fa6ff4aeb46ce662f3ff8753dd'
PARTIAL_SHA = 'ffd128e9da88ea2397e501aa7cea55b973913697e0bd35063222674d68a2a9cc'
NAME = re.compile(r'posebusters_ligands_256/[A-Za-z0-9]{4}_[A-Za-z0-9]+_ligand\.sdf\Z')
FIELDS = ('exact_sha256', 'normalized_sha256', 'scaffold_sha256', 'coarse_sha256')
REASONS = ('exact_graph', 'normalized_graph', 'normalized_scaffold', 'coarse_scaffold')


def sha(data):
    return hashlib.sha256(data).hexdigest()


def exposure_sets(index, partial):
    """Preindex only verified historical graph keys; partial keys are match-only."""
    maps = {field: set() for field in FIELDS}
    for line in gzip.decompress(index.read_bytes()).splitlines():
        row = json.loads(line)
        if row['status'] == 'indexed':
            for field in FIELDS:
                if row[field] is not None:
                    maps[field].add(row[field])
    data = partial.read_bytes()
    if sha(data) != PARTIAL_SHA:
        raise ValueError('partial exposure hash mismatch')
    source = json.loads(data)
    if source['source_index_sha256'] != sha(index.read_bytes()):
        raise ValueError('partial exposure source mismatch')
    maps['partial'] = {key for row in source['rows'] for key in row['exact_component_sha256']}
    return maps


def classify(keys, maps):
    for field, reason in zip(FIELDS, REASONS):
        if keys[field] is not None and keys[field] in maps[field]:
            return 'excluded_overlap', reason
        if field == 'exact_sha256' and keys[field] in maps['partial']:
            return 'excluded_overlap', 'partial_exact_component'
    # Known inventory is incomplete and has refused records. Scaffold-empty
    # or scaffold-unavailable records also cannot be declared independent.
    return 'unverified', 'incomplete_exposure_screen'


def screen_archive(archive, maps):
    rows = []
    with zipfile.ZipFile(archive) as source:
        files = [entry for entry in source.infolist() if not entry.is_dir() and not entry.filename.startswith('__MACOSX/')]
        names = [entry.filename for entry in files]
        if len(files) != 256 or len(set(names)) != 256 or any(not NAME.fullmatch(name) for name in names):
            raise ValueError('unexpected candidate archive members')
        if any(entry.file_size > 2_000_000 or entry.flag_bits & 1 for entry in files):
            raise ValueError('unsupported candidate archive member')
        if sum(entry.file_size for entry in files) > 16_000_000:
            raise ValueError('candidate archive too large')
        for entry in sorted(files, key=lambda x: x.filename):
            # Hash the filename without emitting PDB/ligand IDs or record text.
            row = {'member_sha256': sha(entry.filename.encode()), 'record': 1}
            raw = source.read(entry)
            # No headers, coordinates or properties are decoded or logged.
            lines = raw.splitlines()
            markers = [i for i, line in enumerate(lines) if line.strip() == b'$$$$']
            if len(markers) != 1 or any(line.strip() for line in lines[markers[0] + 1:]):
                row.update(status='refused', reason='invalid_sdf_record_count')
            else:
                try:
                    keys = graph_keys(mol_from_blind_record(raw))
                    status, reason = classify(keys, maps)
                    row.update(status=status, reason=reason, **keys)
                except BlindGraphError as error:
                    row.update(status='refused', reason=str(error))
                except Exception:
                    row.update(status='refused', reason='unexpected_graph_error')
            rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, required=True)
    parser.add_argument('--wheel', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    archive_bytes = args.archive.read_bytes()
    if sha(archive_bytes) != ARCHIVE_SHA or hashlib.md5(archive_bytes).hexdigest() != PUBLISHER_MD5:
        raise ValueError('candidate archive checksum mismatch')
    checked = verify_wheel(args.wheel)
    index, summary = BASE / 'exposure-index.jsonl.gz', BASE / 'exposure-index-summary.json'
    verify(index, summary)
    maps = exposure_sets(index, BASE / 'exposure-partial-keys.json')
    RDLogger.DisableLog('rdApp.*')
    rows = screen_archive(args.archive, maps)
    result = {'purpose': 'coordinate-blind partial graph overlap screening; not a holdout attestation',
              'archive_sha256': ARCHIVE_SHA, 'archive_publisher_md5': PUBLISHER_MD5,
              'screening_wheel_sha256': WHEEL_SHA256, 'screening_rdkit': rdBase.rdkitVersion,
              'checked_package_files': len(checked), 'index_sha256': sha(index.read_bytes()),
              'partial_sha256': PARTIAL_SHA, 'script_sha256': sha(Path(__file__).read_bytes()),
              'graph_module_sha256': sha(Path(__file__).with_name('blind_sdf_graph.py').read_bytes()),
              'python': sys.version, 'exposure_inventory_complete': False,
              'identifier_overlap_audited': False, 'source_unused_attested': False,
              'sealed_evaluation_ready': False,
              'counts': dict(sorted(Counter(row['status'] for row in rows).items())),
              'reasons': dict(sorted(Counter(row['reason'] for row in rows).items())), 'rows': rows}
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2) + '\n')
    print(json.dumps({'counts': result['counts'], 'reasons': result['reasons']}, sort_keys=True))


if __name__ == '__main__':
    main()
