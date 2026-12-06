#!/usr/bin/env python3
"""Compare CX atropisomer axes and graph identity with a pinned RDKit oracle."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import platform
import sys

import chematic
from rdkit import Chem, RDLogger, rdBase


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def axes_rdkit(mol):
    return sorted([min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                   max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                   'CW' if b.GetStereo() == Chem.BondStereo.STEREOATROPCW else 'CCW']
                  for b in mol.GetBonds() if b.GetStereo() in (
                      Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    fixture = json.loads(gzip.decompress(args.fixture.read_bytes()))
    if rdBase.rdkitVersion != fixture['metadata']['rdkit'] or rdBase.rdkitVersion != '2026.09.3':
        parser.error('unexpected RDKit version')
    RDLogger.DisableLog('rdApp.*')
    rows, counts = [], Counter()
    for case in fixture['rows']:
        expected = Chem.MolFromSmiles(case['cx'])
        if expected is None or axes_rdkit(expected) != case['expected']:
            parser.error(f'RDKit oracle changed on {case["i"]}')
        if any(atom.GetIsotope() for atom in expected.GetAtoms()):
            parser.error(f'unexpected isotope on {case["i"]}')
        try:
            actual, _ = chematic.from_cxsmiles(case['cx'])
            ref_atoms = [(a.GetAtomicNum(), a.GetFormalCharge()) for a in expected.GetAtoms()]
            atoms = [(a[1], a[2]) for a in actual.atom_table]
            ref_bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                                max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                                'AROMATIC' if b.GetIsAromatic() else str(b.GetBondType()))
                               for b in expected.GetBonds())
            bonds = sorted((min(b[0], b[1]), max(b[0], b[1]), b[2]) for b in actual.bond_table)
            ref_connectivity = [(a, b) for a, b, _ in ref_bonds]
            connectivity = [(a, b) for a, b, _ in bonds]
            strict_graph = bonds == ref_bonds and [a[3] for a in actual.atom_table] == [
                a.GetIsAromatic() for a in expected.GetAtoms()]
            normalized_equal = strict_graph or (
                actual.rdkit_smiles_with(isomeric=False) == Chem.MolToSmiles(expected, isomericSmiles=False))
            if atoms != ref_atoms or connectivity != ref_connectivity or not normalized_equal:
                result = {'i': case['i'], 'outcome': 'graph_mismatch'}
            else:
                axes = sorted([min(a, b), max(a, b), sense] for a, b, sense in actual.rdkit_atropisomers())
                result = {'i': case['i'], 'outcome': 'equal' if axes == case['expected'] else 'different',
                          'actual': axes, 'strict_graph': strict_graph}
        except Exception as error:
            result = {'i': case['i'], 'outcome': 'error', 'error': str(error)}
        counts[result['outcome']] += 1
        rows.append(result)
    data = {'fixture_sha256': sha(args.fixture), 'script_sha256': sha(__file__),
            'chematic_extension_sha256': sha(chematic.chematic.__file__),
            'rdkit_extension_sha256': sha(rdBase.__file__), 'rdkit': rdBase.rdkitVersion,
            'python': sys.version, 'platform': platform.platform(), 'counts': dict(counts), 'rows': rows}
    raw = (json.dumps(data, sort_keys=True, separators=(',', ':')) + '\n').encode()
    args.output.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    print(json.dumps(data['counts'], sort_keys=True))


if __name__ == '__main__':
    main()
