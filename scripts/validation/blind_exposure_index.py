#!/usr/bin/env python3
"""Index the draft's known prior SMILES; never read the candidate archive."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
from blind_sdf_graph import BlindGraphError, graph_keys
from blind_graph_control_backend import verify_wheel, WHEEL_SHA256

ROOT = Path(__file__).resolve().parents[2]
DRAFT = ROOT / 'validation/manifests/posebusters-conformer-preflight-v1.json'


def sha(data):
    return hashlib.sha256(data).hexdigest()


def inputs(draft, root):
    if (draft.get('state') != 'draft_not_sealed' or
            draft.get('exposure_inventory_complete') is not False or
            draft.get('sealed_evaluation_ready') is not False):
        raise ValueError('requires incomplete, unsealed draft')
    entries = draft.get('exposure_sources')
    if not isinstance(entries, list) or not entries:
        raise ValueError('missing sources')
    seen = set()
    for entry in entries:
        path = Path(entry['path'])
        if path.is_absolute() or '..' in path.parts or str(path) in seen:
            raise ValueError('invalid or duplicate source path')
        seen.add(str(path))
        target = (root / path).resolve()
        if not target.is_relative_to(root.resolve()) or target.suffix not in ('.smi', '.json'):
            raise ValueError('unsupported source path')
        data = target.read_bytes()
        if sha(data) != entry['sha256']:
            raise ValueError('source hash mismatch: ' + str(path))
        if target.suffix == '.smi':
            records = [line.strip() for line in data.decode('utf-8').splitlines()]
            if any(not line or len(line.split()) != 1 for line in records):
                raise ValueError('SMILES source must have exactly one field per line')
        else:
            doc = json.loads(data)
            records = doc.get('molecules') if isinstance(doc, dict) else None
            if not isinstance(records, list) or any(not isinstance(row, dict) or
                    not isinstance(row.get('smiles'), str) or not row['smiles'] or
                    len(row['smiles'].split()) != 1 for row in records):
                raise ValueError('invalid molecules manifest')
            records = [row['smiles'] for row in records]
        yield str(path), entry['sha256'], records


def index_row(smiles):
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return {'status': 'refused', 'reason': 'smiles_parse_failed'}
        result = graph_keys(mol)
        return {'status': 'indexed', **result}
    except BlindGraphError as error:
        return {'status': 'refused', 'reason': str(error)}
    except Exception:
        return {'status': 'refused', 'reason': 'unexpected_graph_error'}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--wheel', type=Path, required=True)
    p.add_argument('--index', type=Path, required=True)
    p.add_argument('--summary', type=Path, required=True)
    a = p.parse_args()
    checked = verify_wheel(a.wheel)
    draft = json.loads(DRAFT.read_text())
    graph_script = Path(__file__).with_name('blind_sdf_graph.py')
    if sha(graph_script.read_bytes()) != draft['graph_module_sha256']:
        raise ValueError('graph module hash mismatch')
    RDLogger.DisableLog('rdApp.*')
    rows, sources = [], []
    for name, source_hash, records in inputs(draft, ROOT):
        counts = Counter()
        for number, smiles in enumerate(records, 1):
            result = index_row(smiles)
            counts[result['status']] += 1
            if result['status'] == 'refused':
                counts['refused:' + result['reason']] += 1
            else:
                counts['scaffold:' + result['scaffold_status']] += 1
            rows.append({'source': name, 'record': number, **result})
        sources.append({'path': name, 'sha256': source_hash, 'records': len(records), 'counts': dict(sorted(counts.items()))})
        print(name, len(records), dict(counts), flush=True)
    raw = (''.join(json.dumps(row, sort_keys=True, separators=(',', ':')) + '\n' for row in rows)).encode()
    compressed = gzip.compress(raw, mtime=0)
    a.index.write_bytes(compressed)
    summary = {'schema_version': 1, 'purpose': 'known exposure inventory only; not a complete audit',
               'screening_backend_version': rdBase.rdkitVersion, 'screening_wheel_sha256': WHEEL_SHA256,
               'checked_package_files': len(checked), 'draft_sha256': sha(DRAFT.read_bytes()),
               'graph_module_sha256': sha(graph_script.read_bytes()), 'script_sha256': sha(Path(__file__).read_bytes()),
               'index_sha256': sha(compressed), 'index_uncompressed_sha256': sha(raw),
               'index_rows': len(rows), 'source_count': len(sources), 'sources': sources,
               'exposure_inventory_complete': False, 'candidate_source_read': False,
               'source_unused_attested': False, 'sealed_evaluation_ready': False}
    a.summary.write_text(json.dumps(summary, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
