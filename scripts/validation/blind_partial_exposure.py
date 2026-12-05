#!/usr/bin/env python3
"""Recover match-only graph keys from refused prior rows, never candidate data."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
import re
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
from blind_sdf_graph import MAX_ATOMS, _digest
from blind_graph_control_backend import verify_wheel, WHEEL_SHA256
from blind_exposure_index import DRAFT, ROOT, inputs
from verify_blind_exposure_index import verify


def partial_keys(smiles):
    """Hash exact non-isomeric components; a nonmatch proves nothing."""
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return {'status': 'unavailable', 'reason': 'smiles_parse_failed', 'exact_component_sha256': []}
        if (mol.GetNumAtoms() == 0 or mol.GetNumAtoms() > MAX_ATOMS or
                any(a.GetAtomicNum() == 0 or a.HasQuery() for a in mol.GetAtoms()) or
                any(b.HasQuery() for b in mol.GetBonds())):
            return {'status': 'unavailable', 'reason': 'unsupported_graph', 'exact_component_sha256': []}
        fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
        values = []
        for fragment in fragments:
            plain = Chem.RemoveHs(Chem.Mol(fragment))
            value = Chem.MolToSmiles(plain, canonical=True, isomericSmiles=False)
            if not value:
                raise ValueError('empty component')
            values.append(_digest('exact_nonisomeric', value))
        return {'status': 'partial', 'reason': None, 'exact_component_sha256': sorted(set(values))}
    except Exception:
        return {'status': 'unavailable', 'reason': 'component_processing_failed', 'exact_component_sha256': []}


def classify_partial(candidate_exact_sha256, partial_rows):
    """Return exclusion on an exact match; a nonmatch is always unverified."""
    valid = lambda value: isinstance(value, str) and re.fullmatch('[0-9a-f]{64}', value) is not None
    if not valid(candidate_exact_sha256):
        raise ValueError('invalid candidate key')
    for row in partial_rows:
        keys = row.get('exact_component_sha256')
        if not isinstance(keys, list) or any(not valid(value) for value in keys):
            raise ValueError('invalid partial key row')
        if candidate_exact_sha256 in keys:
            return {'status': 'excluded_overlap', 'reason': 'exact_component_match'}
    return {'status': 'unverified', 'reason': 'partial_keys_do_not_establish_nonoverlap'}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--wheel', type=Path, required=True)
    p.add_argument('--index', type=Path, required=True)
    p.add_argument('--summary', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    verify(a.index, a.summary)
    checked = verify_wheel(a.wheel)
    index = [json.loads(line) for line in gzip.decompress(a.index.read_bytes()).splitlines()]
    refused = {(row['source'], row['record']): row['reason'] for row in index if row['status'] == 'refused'}
    if len(refused) != sum(row['status'] == 'refused' for row in index):
        raise ValueError('duplicate refused row')
    remaining = set(refused)
    rows = []
    RDLogger.DisableLog('rdApp.*')
    for name, _, records in inputs(json.loads(DRAFT.read_text()), ROOT):
        for number, smiles in enumerate(records, 1):
            key = (name, number)
            if key not in refused:
                continue
            rows.append({'source': name, 'record': number, 'original_refusal': refused[key], **partial_keys(smiles)})
            remaining.remove(key)
    if remaining or len(rows) != len(refused):
        raise ValueError('refused source rows missing')
    counts = Counter(row['status'] for row in rows)
    reasons = Counter(row['reason'] for row in rows if row['status'] == 'unavailable')
    out = {'purpose': 'additional match-only keys for refused prior rows', 'screening_backend_version': rdBase.rdkitVersion,
           'screening_wheel_sha256': WHEEL_SHA256, 'checked_package_files': len(checked),
           'draft_sha256': sha(DRAFT.read_bytes()), 'source_index_sha256': sha(a.index.read_bytes()),
           'source_summary_sha256': sha(a.summary.read_bytes()), 'script_sha256': sha(Path(__file__).read_bytes()),
           'graph_module_sha256': sha(Path(__file__).with_name('blind_sdf_graph.py').read_bytes()),
           'refused_input_rows': len(rows), 'counts': dict(sorted(counts.items())),
           'unavailable_reasons': dict(sorted(reasons.items())), 'candidate_source_read': False,
           'exposure_inventory_complete': False, 'source_unused_attested': False,
           'sealed_evaluation_ready': False, 'rows': rows}
    a.output.write_text(json.dumps(out, indent=2, sort_keys=True) + '\n')
    print('refused rows:', len(rows), 'partial:', counts['partial'], 'unavailable:', counts['unavailable'])


if __name__ == '__main__':
    main()
