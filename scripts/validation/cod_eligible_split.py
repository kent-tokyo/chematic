#!/usr/bin/env python3
"""Restrict a COD holdout to an independently audited common MMFF domain.

Validate every source row and support result before producing a subset. The
reported support data are trusted as supplied; this script cannot prove that
the underlying support experiment was independently conducted.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import os
from collections import Counter
from pathlib import Path
import re
import tempfile

MAX_INPUT_BYTES = 256 * 1024 * 1024


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_bounded(path, limit=MAX_INPUT_BYTES):
    with path.open('rb') as source:
        before = os.fstat(source.fileno())
        data = source.read(limit + 1)
        after = os.fstat(source.fileno())
    if len(data) > limit:
        raise ValueError(f'{path}: input exceeds byte limit')
    identity = lambda s: (s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns)
    if identity(before) != identity(after):
        raise ValueError(f'{path}: input changed during read')
    return data


def parse_json(data):
    def unique(pairs):
        value = {}
        for key, item in pairs:
            if key in value:
                raise ValueError(f'duplicate JSON key: {key}')
            value[key] = item
        return value
    def invalid(value):
        raise ValueError(f'non-finite JSON number: {value}')
    def finite_float(value):
        parsed = float(value)
        if not math.isfinite(parsed):
            raise ValueError(f'non-finite JSON number: {value}')
        return parsed
    result = json.loads(data.decode('utf-8'), object_pairs_hook=unique,
                        parse_constant=invalid, parse_float=finite_float)
    if not isinstance(result, dict):
        raise ValueError('expected a JSON object')
    return result


def is_hash(value):
    return isinstance(value, str) and re.fullmatch(r'[0-9a-f]{64}', value) is not None


def paths_alias(first, second):
    if first.resolve() == second.resolve():
        return True
    try:
        return os.path.samefile(first, second)
    except FileNotFoundError:
        return False


def derive(split, audit, support, split_bytes, audit_bytes, support_bytes):
    """Return a filtered copy and audit; raise on incomplete or invalid input."""
    if not all(isinstance(value, dict) for value in (split, audit, support)):
        raise ValueError('split and audits must be objects')
    for item in (split, audit, support):
        if item.get('rdkit_version') is not None and not isinstance(item['rdkit_version'], str):
            raise ValueError('invalid RDKit version')
    source_hash = split.get('source_sha256')
    split_hash = sha(split_bytes)
    if not is_hash(source_hash):
        raise ValueError('invalid source SHA-256')
    if audit.get('split_sha256') != split_hash or audit.get('source_sha256') != source_hash:
        raise ValueError('exclusion audit does not match the split or source')
    overlaps = audit.get('overlaps')
    overlap_counts = audit.get('overlap_counts')
    if not isinstance(overlaps, list) or overlaps:
        raise ValueError('exclusion audit is not clean')
    if not isinstance(overlap_counts, dict) or any(type(n) is not int or n != 0 for n in overlap_counts.values()):
        raise ValueError('exclusion audit overlap counts are invalid or nonzero')
    if not isinstance(audit.get('rule'), str) or not audit['rule']:
        raise ValueError('exclusion audit rule is missing')
    if support.get('split_sha256') != split_hash or support.get('source_sha256') != source_hash or support.get('partition') != 'holdout':
        raise ValueError('support audit does not match the holdout')
    rows = split.get('rows')
    if not isinstance(rows, list) or not rows:
        raise ValueError('split rows must be a nonempty array')
    ids = set()
    expected = {}
    scaffolds = {'development': set(), 'holdout': set()}
    for row in rows:
        if not isinstance(row, dict) or type(row.get('index')) is not int or row['index'] < 0:
            raise ValueError('invalid split row index')
        index = row['index']
        if index in ids:
            raise ValueError('duplicate split row index')
        ids.add(index)
        label = row.get('split', row.get('status'))
        if not isinstance(label, str) or not label:
            raise ValueError('split row has no valid classification')
        if label in scaffolds:
            if row.get('split') != label:
                raise ValueError('eligible rows must declare their split explicitly')
            if not isinstance(row.get('name'), str) or not row['name'] or not is_hash(row.get('scaffold_sha256')):
                raise ValueError('invalid eligible split record identity or scaffold')
            scaffolds[label].add(row['scaffold_sha256'])
        if label == 'holdout':
            expected[index] = row
    if not expected:
        raise ValueError('split has no holdout records')
    if scaffolds['development'] & scaffolds['holdout']:
        raise ValueError('development and holdout share a scaffold')
    actual_counts = dict(Counter(r.get('split', r.get('status')) for r in rows))
    declared_split_counts = split.get('counts')
    if (not isinstance(declared_split_counts, dict)
            or any(type(value) is not int or value < 0 for value in declared_split_counts.values())
            or declared_split_counts != actual_counts):
        raise ValueError('split counts do not match the rows')
    original_scaffolds = len(scaffolds['development'] | scaffolds['holdout'])
    if type(audit.get('eligible_scaffolds')) is not int or audit['eligible_scaffolds'] != original_scaffolds:
        raise ValueError('exclusion audit scaffold count does not match the split')
    results = support.get('results')
    if not isinstance(results, list):
        raise ValueError('support results must be an array')
    observed = {}
    support_counts = Counter()
    for row in results:
        if not isinstance(row, dict) or type(row.get('index')) is not int or row['index'] < 0:
            raise ValueError('invalid support row index')
        index = row['index']
        if index in observed:
            raise ValueError('duplicate support row index')
        if not isinstance(row.get('name'), str) or not row['name']:
            raise ValueError('invalid support record name')
        for flag in ('rdkit_mmff', 'chematic_mmff', 'graph_matches'):
            if type(row.get(flag)) is not bool:
                raise ValueError(f'invalid support flag: {flag}')
        observed[index] = row
        support_counts[(row['rdkit_mmff'], row['chematic_mmff'])] += 1
    if set(expected) != set(observed):
        raise ValueError('support audit is incomplete or contains extra records')
    for index, original in expected.items():
        if observed[index]['name'] != original['name']:
            raise ValueError('support audit record identity mismatch')
    declared = support.get('counts')
    if not isinstance(declared, list):
        raise ValueError('support counts must be an array')
    declared_counts = {}
    for item in declared:
        if (not isinstance(item, dict) or type(item.get('rdkit_mmff')) is not bool
                or type(item.get('chematic_mmff')) is not bool or type(item.get('records')) is not int
                or item['records'] < 0):
            raise ValueError('invalid support count')
        key = (item['rdkit_mmff'], item['chematic_mmff'])
        if key in declared_counts:
            raise ValueError('duplicate support count category')
        declared_counts[key] = item['records']
    if {key: value for key, value in declared_counts.items() if value} != dict(support_counts):
        raise ValueError('support counts do not match results')

    derived = copy.deepcopy(split)
    reasons = Counter()
    eligible = 0
    for row in derived['rows']:
        if row.get('split') != 'holdout':
            continue
        evidence = observed[row['index']]
        if evidence['rdkit_mmff'] and evidence['chematic_mmff'] and evidence['graph_matches']:
            eligible += 1
        else:
            row['split'] = 'excluded_noncommon_mmff_or_graph'
            if not evidence['rdkit_mmff']: reasons['rdkit_mmff_unavailable'] += 1
            if not evidence['chematic_mmff']: reasons['chematic_mmff_unavailable'] += 1
            if not evidence['graph_matches']: reasons['graph_mismatch'] += 1
    derived['counts'] = dict(Counter(r.get('split', r.get('status')) for r in derived['rows']))
    derived['eligibility'] = {
        'rule': 'both engines construct MMFF and graphs match in the independent support audit',
        'support_sha256': sha(support_bytes), 'full_holdout_records': len(expected),
        'input_split_sha256': split_hash, 'input_audit_sha256': sha(audit_bytes),
        'split_rdkit_version': split.get('rdkit_version'),
        'audit_rdkit_version': audit.get('rdkit_version'),
        'support_rdkit_version': support.get('rdkit_version'),
        'eligible_holdout_records': eligible, 'excluded_holdout_records': len(expected) - eligible,
        'exclusion_reason_counts': dict(sorted(reasons.items())),
        'reason_counts_may_overlap': True,
    }
    output_bytes = (json.dumps(derived, indent=2, allow_nan=False) + '\n').encode('utf-8')
    derived_audit = copy.deepcopy(audit)
    derived_audit['split_sha256'] = sha(output_bytes)
    derived_audit['eligible_scaffolds'] = len({r['scaffold_sha256'] for r in derived['rows'] if r.get('split') in ('development', 'holdout')})
    derived_audit['derived_from_audit_sha256'] = sha(audit_bytes)
    derived_audit['rule'] += ' Filtered to a subset using the independently recorded support audit.'
    audit_output = (json.dumps(derived_audit, indent=2, allow_nan=False) + '\n').encode('utf-8')
    return output_bytes, audit_output


def publish_new(outputs):
    """Write two complete new files; on a publication failure remove our links."""
    outputs = tuple(outputs)
    if len(outputs) != 2:
        raise ValueError('expected two output files')
    temporary, published = [], []
    try:
        for path, data in outputs:
            with tempfile.NamedTemporaryFile(dir=path.parent, prefix='.cod-audit-', delete=False) as handle:
                temporary.append(Path(handle.name))
                handle.write(data)
        for (path, _), temp in zip(outputs, temporary):
            os.link(temp, path)
            published.append((path, temp))
    except Exception:
        for path, temp in published:
            try:
                if path.samefile(temp): path.unlink()
            except FileNotFoundError:
                pass
        raise
    finally:
        for temp in temporary:
            temp.unlink(missing_ok=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('split', type=Path)
    p.add_argument('audit', type=Path)
    p.add_argument('support', type=Path)
    p.add_argument('--output-split', type=Path, required=True)
    p.add_argument('--output-audit', type=Path, required=True)
    args = p.parse_args()
    sources = (args.split, args.audit, args.support)
    outputs = (args.output_split, args.output_audit)
    if paths_alias(*outputs) or any(paths_alias(out, source) for out in outputs for source in sources):
        p.error('outputs must be distinct from one another and all input files')
    if any(out.exists() or out.is_symlink() for out in outputs):
        p.error('outputs must be new paths')
    if any(not out.parent.is_dir() for out in outputs):
        p.error('output directories must exist')
    split_bytes, audit_bytes, support_bytes = (read_bounded(path) for path in sources)
    split, audit, support = (parse_json(data) for data in (split_bytes, audit_bytes, support_bytes))
    output, output_audit = derive(split, audit, support, split_bytes, audit_bytes, support_bytes)
    publish_new(((outputs[0], output), (outputs[1], output_audit)))
    print(json.dumps(parse_json(output)['eligibility'], sort_keys=True))


if __name__ == '__main__':
    main()
