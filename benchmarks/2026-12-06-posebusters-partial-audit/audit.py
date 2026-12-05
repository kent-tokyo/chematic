"""Partial identifier and raw-scaffold screening, never a holdout attestation."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/validation'))
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold
from blind_candidate_archive import ARCHIVE_SHA, PUBLISHER_MD5, NAME
from blind_exposure_index import DRAFT, inputs
from blind_graph_control_backend import verify_wheel, WHEEL_SHA256
from blind_sdf_graph import BlindGraphError, MAX_ATOMS, mol_from_blind_record
from verify_blind_exposure_index import verify

BASE = ROOT / 'benchmarks/2026-12-05-blind-graph-preflight'
PREVIOUS = ROOT / 'benchmarks/2026-12-06-posebusters-graph-screen/results.json.gz'
PREVIOUS_SHA = '0251e43229f38fbb174d52e4aeae6a9f13e2bf074d70446bfe72884adf52b1c3'
SPLITS = {
    'platinum_diverse': ('validation/results/platinum-diverse-scaffold-split-audited-2026-11-21.json',
                         'da9b171d80e2fb4c1da8b443dcbb886660050ce4834ad2ebb4c5a9996818b16b', 2859),
    'platinum_complete': ('validation/results/platinum-complete-scaffold-split-2026-11-22.json',
                          '00a3871e2157745dd1a90efeaa0c357912c5e04ec97a668b8c926c9815e63b0b', 4548),
}
PRIOR_NAME = re.compile(r'([A-Za-z0-9]+)_([A-Za-z0-9]{4})_([A-Za-z0-9]+)\Z')
CANDIDATE_NAME = re.compile(r'posebusters_ligands_256/([A-Za-z0-9]{4})_([A-Za-z0-9]+)_ligand\.sdf\Z')


def sha(data):
    return hashlib.sha256(data).hexdigest()


def scaffold_keys(mol):
    """Raw, non-chiral component scaffold hashes; only matches are informative."""
    if mol is None:
        return {'status': 'unavailable', 'reason': 'parse_failed', 'keys': []}
    if not 0 < mol.GetNumAtoms() <= MAX_ATOMS or any(a.GetAtomicNum() == 0 or a.HasQuery() for a in mol.GetAtoms()) or any(b.HasQuery() for b in mol.GetBonds()):
        return {'status': 'unavailable', 'reason': 'unsupported_graph', 'keys': []}
    try:
        fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
        keys = set()
        for fragment in fragments:
            fragment = Chem.RemoveHs(Chem.Mol(fragment))
            scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=fragment, includeChirality=False)
            if scaffold:
                keys.add(sha(('raw_murcko_v1\0' + scaffold).encode()))
        return {'status': 'partial' if keys else 'empty', 'reason': None, 'keys': sorted(keys)}
    except Exception:
        return {'status': 'unavailable', 'reason': 'scaffold_failed', 'keys': []}


def prior_identifiers(splits, root):
    """Validate known split records; PDB matches conservatively exclude."""
    result = {}
    for label, (name, expected, count) in splits.items():
        data = (root / name).read_bytes()
        if sha(data) != expected:
            raise ValueError('prior split hash mismatch')
        rows = json.loads(data)['rows']
        if len(rows) != count or [r['index'] for r in rows] != list(range(count)):
            raise ValueError('prior split row coverage mismatch')
        names = [r['name'] for r in rows]
        parsed = [PRIOR_NAME.fullmatch(n) for n in names]
        if len(set(names)) != count or any(m is None for m in parsed):
            raise ValueError('invalid or duplicate prior identifiers')
        pdb = {m.group(2).upper() for m in parsed}
        pairs = {(m.group(2).upper(), m.group(1).upper()) for m in parsed}
        result[label] = {'pdb': pdb, 'pairs': pairs, 'rows': count}
    return result


def candidate_members(archive):
    """Return only the expected 256 ligand entries, without extracting them."""
    files = [entry for entry in archive.infolist() if not entry.is_dir() and not entry.filename.startswith('__MACOSX/')]
    names = [entry.filename for entry in files]
    if (len(names) != 256 or len(set(names)) != 256 or any(not NAME.fullmatch(name) for name in names)
            or any(entry.file_size > 2_000_000 or entry.flag_bits & 1 for entry in files)
            or sum(entry.file_size for entry in files) > 16_000_000):
        raise ValueError('unexpected candidate archive members')
    return sorted(files, key=lambda x: x.filename)


def identifier_flags(name, sources):
    match = CANDIDATE_NAME.fullmatch(name)
    if not match:
        raise ValueError('invalid candidate identifier')
    pdb, ligand = (value.upper() for value in match.groups())
    return {key: {'same_pdb': pdb in v['pdb'], 'same_pdb_ligand': (pdb, ligand) in v['pairs']}
            for key, v in sources.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, required=True)
    parser.add_argument('--wheel', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    data = args.archive.read_bytes()
    if sha(data) != ARCHIVE_SHA or hashlib.md5(data).hexdigest() != PUBLISHER_MD5:
        raise ValueError('archive checksum mismatch')
    checked = verify_wheel(args.wheel)
    index, summary = BASE / 'exposure-index.jsonl.gz', BASE / 'exposure-index-summary.json'
    verify(index, summary)
    prior_data = json.loads(gzip.decompress(PREVIOUS.read_bytes()))
    if sha(PREVIOUS.read_bytes()) != PREVIOUS_SHA or prior_data['archive_sha256'] != ARCHIVE_SHA:
        raise ValueError('previous screen mismatch')
    prior_candidate = {r['member_sha256']: r for r in prior_data['rows']}
    if len(prior_candidate) != 256:
        raise ValueError('previous candidate records missing')
    index_rows = [json.loads(x) for x in gzip.decompress(index.read_bytes()).splitlines()]
    refused = {(row['source'], row['record']): row['reason'] for row in index_rows if row['status'] == 'refused'}
    if len(refused) != sum(row['status'] == 'refused' for row in index_rows):
        raise ValueError('duplicate refused record')
    RDLogger.DisableLog('rdApp.*')
    prior_rows, known, remaining = [], set(), set(refused)
    for name, _, records in inputs(json.loads(DRAFT.read_text()), ROOT):
        for number, smiles in enumerate(records, 1):
            key = name, number
            if key not in refused:
                continue
            try:
                info = scaffold_keys(Chem.MolFromSmiles(smiles))
            except Exception:
                info = {'status': 'unavailable', 'reason': 'parse_failed', 'keys': []}
            prior_rows.append({'source': name, 'record': number, 'original_refusal': refused[key], **info})
            known.update(info['keys'])
            remaining.remove(key)
    if remaining or len(prior_rows) != len(refused):
        raise ValueError('prior refusal coverage mismatch')
    sources = prior_identifiers(SPLITS, ROOT)
    rows = []
    with zipfile.ZipFile(args.archive) as archive:
        for member in candidate_members(archive):
            name_hash = sha(member.filename.encode())
            if name_hash not in prior_candidate:
                raise ValueError('missing prior candidate')
            previous = prior_candidate[name_hash]
            raw = archive.read(member)
            lines = raw.splitlines()
            marks = [i for i, line in enumerate(lines) if line.strip() == b'$$$$']
            if len(marks) != 1 or any(line.strip() for line in lines[marks[0]+1:]):
                info = {'status': 'unavailable', 'reason': 'invalid_sdf_record_count', 'keys': []}
            else:
                try:
                    info = scaffold_keys(mol_from_blind_record(raw))
                except BlindGraphError as error:
                    info = {'status': 'unavailable', 'reason': str(error), 'keys': []}
                except Exception:
                    info = {'status': 'unavailable', 'reason': 'unexpected_graph_error', 'keys': []}
            matched = bool(set(info['keys']) & known)
            identifiers = identifier_flags(member.filename, sources)
            identifier_match = any(x['same_pdb'] for x in identifiers.values())
            excluded = previous['status'] == 'excluded_overlap' or matched or identifier_match
            rows.append({'member_sha256': name_hash, 'previous_status': previous['status'],
                         'raw_scaffold': info, 'raw_scaffold_match': matched,
                         'identifiers': identifiers,
                         'status': 'excluded_overlap' if excluded else 'unverified'})
    counts = Counter(r['status'] for r in rows)
    previous_cross = Counter((r['previous_status'], r['raw_scaffold_match']) for r in rows)
    output = {'purpose': 'partial match-only overlap audit; nonmatches remain unverified',
              'archive_sha256': ARCHIVE_SHA, 'previous_sha256': PREVIOUS_SHA,
              'screening_backend_version': rdBase.rdkitVersion, 'screening_wheel_sha256': WHEEL_SHA256,
              'checked_package_files': len(checked), 'prior_index_sha256': sha(index.read_bytes()),
              'draft_sha256': sha(DRAFT.read_bytes()), 'script_sha256': sha(Path(__file__).read_bytes()),
              'graph_script_sha256': sha((ROOT / 'scripts/validation/blind_sdf_graph.py').read_bytes()),
              'split_sha256': {k: v[1] for k,v in SPLITS.items()},
              'prior_refused_rows': len(prior_rows),
              'prior_raw_status': dict(sorted(Counter(r['status'] for r in prior_rows).items())),
              'unique_raw_scaffolds': len(known),
              'candidate_counts': dict(sorted(counts.items())),
              'candidate_scaffold_status': dict(sorted(Counter(r['raw_scaffold']['status'] for r in rows).items())),
              'candidate_raw_match_count': sum(r['raw_scaffold_match'] for r in rows),
              'previous_status_raw_match': {f'{status}:{match}': n for (status, match), n in sorted(previous_cross.items())},
              'identifier_counts': {k: {'same_pdb': sum(r['identifiers'][k]['same_pdb'] for r in rows),
                                        'same_pdb_ligand': sum(r['identifiers'][k]['same_pdb_ligand'] for r in rows)} for k in sources},
              'candidate_source_unused_attested': False, 'exposure_inventory_complete': False,
              'all_identifier_sources_audited': False, 'sealed_evaluation_ready': False,
              'prior_refused': prior_rows, 'candidates': rows}
    args.output.write_text(json.dumps(output, indent=2, sort_keys=True) + '\n')
    print(json.dumps({k: output[k] for k in ('prior_raw_status','unique_raw_scaffolds','candidate_counts',
                    'candidate_scaffold_status','candidate_raw_match_count','previous_status_raw_match','identifier_counts')}, sort_keys=True))


if __name__ == '__main__':
    main()
