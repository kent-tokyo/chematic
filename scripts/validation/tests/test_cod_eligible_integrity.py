import copy
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'cod_eligible_split.py'
REPO = Path(__file__).resolve().parents[3]
spec = importlib.util.spec_from_file_location('cod_eligible_integrity', SCRIPT)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def encode(value): return json.dumps(value, sort_keys=True).encode()


def inputs():
    split = {'source_sha256': 'a' * 64, 'rdkit_version': 'test',
             'counts': {'development': 1, 'holdout': 2, 'parse_failure': 1},
             'rows': [{'index': 0, 'name': 'D', 'scaffold_sha256': 'b' * 64, 'split': 'development'},
                      {'index': 1, 'name': 'A', 'scaffold_sha256': 'c' * 64, 'split': 'holdout'},
                      {'index': 2, 'name': 'B', 'scaffold_sha256': 'd' * 64, 'split': 'holdout'},
                      {'index': 3, 'status': 'parse_failure'}]}
    split_bytes = encode(split)
    audit = {'split_sha256': mod.sha(split_bytes), 'source_sha256': split['source_sha256'],
             'overlaps': [], 'overlap_counts': {}, 'eligible_scaffolds': 3, 'rule': 'clean audit'}
    support = {'split_sha256': mod.sha(split_bytes), 'source_sha256': split['source_sha256'], 'partition': 'holdout',
               'counts': [{'rdkit_mmff': True, 'chematic_mmff': True, 'records': 1},
                          {'rdkit_mmff': False, 'chematic_mmff': False, 'records': 1}],
               'results': [{'index': 1, 'name': 'A', 'rdkit_mmff': True, 'chematic_mmff': True, 'graph_matches': True},
                           {'index': 2, 'name': 'B', 'rdkit_mmff': False, 'chematic_mmff': False, 'graph_matches': False}]}
    return split, audit, support


def derive(split, audit, support, *, relink=True):
    split_bytes = encode(split)
    if relink:
        audit['split_sha256'] = support['split_sha256'] = mod.sha(split_bytes)
    return mod.derive(split, audit, support, split_bytes, encode(audit), encode(support))


def test_derive_preserves_source_and_reports_full_denominator():
    split, audit, support = inputs()
    original = copy.deepcopy((split, audit, support))
    output, audit_output = derive(split, audit, support)
    result, derived_audit = json.loads(output), json.loads(audit_output)
    assert (split, audit, support) == original
    assert result['eligibility']['full_holdout_records'] == 2
    assert result['eligibility']['eligible_holdout_records'] == 1
    assert result['eligibility']['excluded_holdout_records'] == 1
    assert result['eligibility']['input_split_sha256'] == mod.sha(encode(split))
    assert result['eligibility']['input_audit_sha256'] == mod.sha(encode(audit))
    assert result['eligibility']['reason_counts_may_overlap'] is True
    assert result['eligibility']['exclusion_reason_counts'] == {'rdkit_mmff_unavailable': 1, 'chematic_mmff_unavailable': 1, 'graph_mismatch': 1}
    assert result['rows'][2]['split'] == 'excluded_noncommon_mmff_or_graph'
    assert result['rows'][0] == split['rows'][0] and result['rows'][3] == split['rows'][3]
    assert derived_audit['split_sha256'] == mod.sha(output)
    assert derived_audit['eligible_scaffolds'] == 2
    assert derived_audit['derived_from_audit_sha256'] == mod.sha(encode(audit))


@pytest.mark.parametrize('change', [
    lambda s, a, p: s['rows'][1].update(index=0),
    lambda s, a, p: s['rows'][1].update(index=-1),
    lambda s, a, p: s['rows'][1].update(index=True),
    lambda s, a, p: s['rows'][1].update(name=''),
    lambda s, a, p: s['rows'][1].update(scaffold_sha256='bad'),
    lambda s, a, p: s['rows'][1].update(scaffold_sha256='b' * 64),
    lambda s, a, p: s['counts'].update(holdout=1),
    lambda s, a, p: s['counts'].update(development=True),
    lambda s, a, p: s.update(source_sha256='bad'),
    lambda s, a, p: s['rows'][1].update(split=None),
    lambda s, a, p: a.update(overlaps=[{'index': 1}]),
    lambda s, a, p: a.update(overlap_counts={'holdout': 1}),
    lambda s, a, p: a.update(eligible_scaffolds=2),
    lambda s, a, p: a.update(rule=''),
    lambda s, a, p: a.update(source_sha256='f' * 64),
    lambda s, a, p: p.update(source_sha256='f' * 64),
    lambda s, a, p: p.update(partition='development'),
    lambda s, a, p: p.update(rdkit_version=3),
    lambda s, a, p: p['results'].pop(),
    lambda s, a, p: p['results'].append(copy.deepcopy(p['results'][0])),
    lambda s, a, p: p['results'][0].update(index=99),
    lambda s, a, p: p['results'][0].update(name='wrong'),
    lambda s, a, p: p['results'][0].update(rdkit_mmff=1),
    lambda s, a, p: p['results'][0].update(chematic_mmff=None),
    lambda s, a, p: p['results'][0].pop('graph_matches'),
    lambda s, a, p: p['counts'][0].update(records=2),
    lambda s, a, p: p['counts'].append(copy.deepcopy(p['counts'][0])),
])
def test_malformed_or_inconsistent_evidence_is_rejected(change):
    split, audit, support = inputs(); change(split, audit, support)
    with pytest.raises(ValueError): derive(split, audit, support)


def test_mismatched_digest_rejected():
    split, audit, support = inputs(); audit['split_sha256'] = 'f' * 64
    with pytest.raises(ValueError): derive(split, audit, support, relink=False)


def test_duplicate_keys_and_nonfinite_json_rejected():
    for value in (b'{"a":1,"a":2}', b'{"a":{"x":1,"x":2}}', b'{"a":NaN}', b'{"a":1e999}', b'[]', b'\xff'):
        with pytest.raises((ValueError, UnicodeDecodeError)): mod.parse_json(value)


def test_zero_support_category_is_permitted():
    split, audit, support = inputs()
    support['counts'].append({'rdkit_mmff': True, 'chematic_mmff': False, 'records': 0})
    assert json.loads(derive(split, audit, support)[0])['eligibility']['eligible_holdout_records'] == 1


def test_bounded_read_and_hardlink_alias(tmp_path):
    source = tmp_path / 'source'; source.write_bytes(b'12345')
    assert mod.read_bounded(source, 5) == b'12345'
    with pytest.raises(ValueError): mod.read_bounded(source, 4)
    alias = tmp_path / 'alias'; os.link(source, alias)
    assert mod.paths_alias(source, alias)


def test_publication_rolls_back_if_second_output_exists(tmp_path):
    first = tmp_path / 'first'; second = tmp_path / 'second'; second.write_text('untouched')
    with pytest.raises(FileExistsError): mod.publish_new(((first, b'a'), (second, b'b')))
    assert not first.exists() and second.read_text() == 'untouched'
    assert not list(tmp_path.glob('.cod-audit-*'))


def test_cli_refuses_output_aliases_and_existing_files(tmp_path):
    paths = [tmp_path / name for name in ('split', 'audit', 'support')]
    split, audit, support = inputs()
    for path, data in zip(paths, (split, audit, support)): path.write_bytes(encode(data))
    before = paths[0].read_bytes()
    alias = tmp_path / 'alias'; os.link(paths[0], alias)
    cmd = [sys.executable, str(SCRIPT), *(str(p) for p in paths), '--output-split', str(alias), '--output-audit', str(tmp_path / 'new')]
    assert subprocess.run(cmd, capture_output=True).returncode != 0
    assert paths[0].read_bytes() == before
    out = tmp_path / 'exists'; out.write_text('untouched')
    cmd[-3:] = [str(out), '--output-audit', str(tmp_path / 'other')]
    assert subprocess.run(cmd, capture_output=True).returncode != 0
    assert out.read_text() == 'untouched'


def test_real_reserved_holdout_smoke(tmp_path):
    inputs = [REPO / 'validation/manifests/cod-reserved-2026-11-26-split.json',
              REPO / 'validation/manifests/cod-reserved-2026-11-26-invalid-audit.json',
              REPO / 'validation/results/2026-11-26-reserved-cod-timed/linux-support.json']
    output, output_audit = tmp_path / 'split.json', tmp_path / 'audit.json'
    cmd = [sys.executable, str(SCRIPT), *(str(p) for p in inputs), '--output-split', str(output), '--output-audit', str(output_audit)]
    result = subprocess.run(cmd, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    derived, audit = json.loads(output.read_bytes()), json.loads(output_audit.read_bytes())
    assert derived['eligibility']['full_holdout_records'] == 5193
    assert derived['eligibility']['eligible_holdout_records'] == 4838
    assert audit['split_sha256'] == mod.sha(output.read_bytes())
