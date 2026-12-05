#!/usr/bin/env python3
"""Check pinned local wheels with synthetic graphs; never read candidate data."""
import argparse
import json
import platform
import sys
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold

from blind_sdf_graph import graph_keys
from etdg_v4_platinum_development import check_wheels, sha


ROOT = Path(__file__).resolve().parents[2]

SAMPLES = ('CCO', 'c1ccccc1', 'CCc1ccncc1', 'O=C(O)c1ccccc1')


def check_draft(draft, root, candidate_hash, rdkit_hash, module_hash):
    """Check a preparation-only inventory; this cannot attest source novelty."""
    if draft.get('state') != 'draft_not_sealed' or draft.get('sealed_evaluation_ready') is not False:
        raise ValueError('only a non-sealed draft is accepted')
    source = draft.get('candidate_source', {})
    if (source.get('unused_source_attested') is not False or
            source.get('overlap_audit_completed') is not False or
            source.get('downloaded_or_parsed_in_this_preflight') is not False or
            source.get('sha256') is not None or
            draft.get('candidate', {}).get('source_build_attested') is not False or
            draft.get('exposure_inventory_complete') is not False):
        raise ValueError('draft must not claim acquisition, attestation or complete overlap')
    if (draft.get('candidate', {}).get('wheel_sha256') != candidate_hash or
            draft.get('comparator', {}).get('wheel_sha256') != rdkit_hash or
            draft.get('graph_module_sha256') != module_hash):
        raise ValueError('draft artifact or graph module hash mismatch')
    paths = draft.get('exposure_sources')
    if not isinstance(paths, list) or not paths:
        raise ValueError('empty exposure inventory')
    checked = {}
    for item in paths:
        path = Path(item['path'])
        if path.is_absolute() or '..' in path.parts or str(path) in checked:
            raise ValueError('invalid or duplicate inventory path')
        resolved = (root / path).resolve()
        if not resolved.is_relative_to(root.resolve()) or sha(resolved) != item['sha256']:
            raise ValueError('exposure inventory hash mismatch')
        checked[str(path)] = item['sha256']
    return checked


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--candidate-wheel', type=Path, required=True)
    p.add_argument('--rdkit-wheel', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--draft', type=Path, required=True)
    a = p.parse_args()
    libraries = check_wheels(a.candidate_wheel, a.rdkit_wheel)
    draft = json.loads(a.draft.read_text())
    if draft.get('comparator', {}).get('rdkit_version') != rdBase.rdkitVersion:
        p.error('loaded RDKit version differs from draft')
    module_hash = sha(Path(__file__).with_name('blind_sdf_graph.py'))
    exposure_sources = check_draft(draft, ROOT, sha(a.candidate_wheel), sha(a.rdkit_wheel), module_hash)
    RDLogger.DisableLog('rdApp.*')
    rows = []
    for smiles in SAMPLES:
        mol = Chem.MolFromSmiles(smiles)
        keys = graph_keys(mol)
        try:
            value = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
            direct = {'status': 'ok', 'scaffold': value}
        except Exception as error:
            direct = {'status': 'error', 'error': f'{type(error).__name__}: {error}'}
        rows.append({'synthetic_smiles': smiles, 'rdkit_direct': direct, **keys})
    # No real candidate source or sealed data is read by this self-check.
    out = {'candidate_wheel_sha256': sha(a.candidate_wheel), 'rdkit_wheel_sha256': sha(a.rdkit_wheel),
           'rdkit_version': rdBase.rdkitVersion, 'platform': platform.platform(),
           'python': sys.version, 'checked_rdkit_files': libraries,
           'script_sha256': sha(Path(__file__)), 'graph_module_sha256': module_hash,
           'draft_sha256': sha(a.draft), 'checked_exposure_source_hashes': exposure_sources,
           'scaffold_backend_usable_for_synthetic_rings': all(r['scaffold_status'] == 'ok' for r in rows[1:]),
           'source_unused_attested': False, 'prior_exposure_coverage_attested': False,
           'candidate_source_build_attested': False,
           'sealed_evaluation_ready': False, 'rows': rows}
    a.output.write_text(json.dumps(out, indent=2, sort_keys=True) + '\n')
    print('synthetic ring scaffold usable:', out['scaffold_backend_usable_for_synthetic_rings'],
          'sealed evaluation ready:', out['sealed_evaluation_ready'])


if __name__ == '__main__':
    main()
