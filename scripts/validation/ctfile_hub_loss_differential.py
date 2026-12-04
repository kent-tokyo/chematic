#!/usr/bin/env python3
"""Compare a fixed CTfile sample across hub, annotated and Open Babel paths.

RDKit is the independent reader/oracle. This is a characterization of listed
fixtures, not a general format-conformance test. Requires chematic, RDKit and
Open Babel 3.2.1 in the active environment.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path

import chematic
import rdkit
from rdkit import Chem, RDLogger, rdBase

ROOT = Path(__file__).resolve().parents[2]
FIXTURES = (
    'crates/chematic-mol/tests/fixtures/rdkit_sru_v2000.mol',
    'crates/chematic-mol/tests/fixtures/annotated/sgroups_v2000.mol',
    'crates/chematic-mol/tests/fixtures/annotated/sgroups_v3000.mol',
    'crates/chematic-mol/tests/data/mdff-openbabel-ions-integer.sdf',
    'validation/openbabel-3005-2026-10-24/acetophenone-C13.sdf',
    'validation/openbabel-3005-2026-10-24/acetophenone-d8.sdf',
    'crates/chematic-mol/tests/fixtures/rdkit-sulfoxide-2d-v2000.mol',
)


def snapshot(text):
    block = text.split('$$$$', 1)[0]
    m = Chem.MolFromMolBlock(block, removeHs=False, sanitize=False, strictParsing=False)
    if m is None:
        raise ValueError('RDKit could not parse the output')
    atoms = [{'element': a.GetAtomicNum(), 'charge': a.GetFormalCharge(),
              'isotope': a.GetIsotope()} for a in m.GetAtoms()]
    edges = sorted([min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    max(b.GetBeginAtomIdx(), b.GetEndAtomIdx())] for b in m.GetBonds())
    bond_types = sorted([min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                         max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType())]
                        for b in m.GetBonds())
    groups = [{'type': g.GetProp('TYPE'), 'atoms': sorted(g.GetAtoms()),
               'bonds': sorted(g.GetBonds())} for g in Chem.GetMolSubstanceGroups(m)]
    try:
        s = Chem.Mol(m)
        Chem.SanitizeMol(s)
        Chem.AssignStereochemistry(s, cleanIt=True, force=True)
        smiles = Chem.MolToSmiles(s, isomericSmiles=True, canonical=True)
        hydrogens = [a.GetNumImplicitHs() + a.GetNumExplicitHs() for a in s.GetAtoms()]
    except Exception:
        smiles = None
        hydrogens = None
    return {'atoms': atoms, 'edges': edges, 'bond_types': bond_types, 'sgroups': groups,
            'isomeric_smiles': smiles, 'hydrogens': hydrogens}


def compare(reference, actual):
    if len(reference['atoms']) != len(actual['atoms']):
        return {'atom_count_equal': False, 'atom_index_comparison': 'unavailable',
                'sgroups_equal': False, 'isomeric_smiles_equal': None}
    elements_equal = [x['element'] for x in reference['atoms']] == [x['element'] for x in actual['atoms']]
    edges_equal = reference['edges'] == actual['edges']
    mapped = elements_equal and edges_equal
    result = {'atom_count_equal': True, 'element_order_equal': elements_equal,
              'connectivity_equal': edges_equal, 'atom_index_comparison': 'available' if mapped else 'unavailable',
              'sgroups_equal': reference['sgroups'] == actual['sgroups'] if mapped else None,
              'source_sgroups': reference['sgroups'], 'output_sgroups': actual['sgroups'],
              'bond_types_equal': reference['bond_types'] == actual['bond_types'] if mapped else None,
              'source_bond_types': reference['bond_types'], 'output_bond_types': actual['bond_types'],
              'source_isomeric_smiles': reference['isomeric_smiles'],
              'output_isomeric_smiles': actual['isomeric_smiles'],
              'isomeric_smiles_equal': reference['isomeric_smiles'] == actual['isomeric_smiles']
              if reference['isomeric_smiles'] is not None and actual['isomeric_smiles'] is not None else None}
    if mapped:
        for field in ('charge', 'isotope'):
            result[field + '_changes'] = [{'atom': i, 'source': a[field], 'output': b[field]}
                                         for i, (a, b) in enumerate(zip(reference['atoms'], actual['atoms']))
                                         if a[field] != b[field]]
        if reference['hydrogens'] is not None and actual['hydrogens'] is not None:
            result['hydrogen_count_changes'] = [
                {'atom': i, 'source': a, 'output': b}
                for i, (a, b) in enumerate(zip(reference['hydrogens'], actual['hydrogens']))
                if a != b
            ]
    return result


def convert_obabel(binary, text, fixture):
    run = subprocess.run([binary, '-imol' if fixture.endswith('.mol') else '-isdf', '-osdf'],
                         input=text, text=True, capture_output=True, check=True)
    if not run.stdout.strip():
        raise ValueError(f'Open Babel produced no structure: {run.stderr.strip()}')
    return run.stdout, None


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--obabel', default='obabel')
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    RDLogger.DisableLog('rdApp.*')
    version = subprocess.check_output([args.obabel, '-V'], text=True).strip()
    result = {'platform': platform.platform(), 'python': sys.version, 'rdkit': rdBase.rdkitVersion,
              'rdkit_module': rdkit.__file__, 'chematic': chematic.__version__,
              'chematic_module': chematic.__file__, 'openbabel': version, 'cases': []}
    for name in FIXTURES:
        path = ROOT / name
        data = path.read_bytes()
        text = data.decode('utf-8')
        original = snapshot(text)
        row = {'fixture': name, 'sha256': hashlib.sha256(data).hexdigest(),
               'source': original, 'paths': {}}
        calls = {
            'hub_sdf': lambda: (chematic.convert(text, 'sdf', 'sdf'), None),
            'annotated_v3000': lambda: chematic.AnnotatedMol.from_molblock(text.split('$$$$', 1)[0]).to_molblock(v3000=True),
            'openbabel_sdf': lambda: convert_obabel(args.obabel, text, name),
        }
        for label, convert in calls.items():
            try:
                output, omitted = convert()
                row['paths'][label] = {'status': 'ok', 'omitted': omitted,
                                       **compare(original, snapshot(output))}
            except Exception as exc:
                row['paths'][label] = {'status': 'error', 'error': f'{type(exc).__name__}: {exc}'}
        result['cases'].append(row)
        print(name, [(k, v['status'], v.get('sgroups_equal')) for k, v in row['paths'].items()])
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
