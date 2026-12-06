#!/usr/bin/env python3
"""Compare selected enhanced, axial and non-tetrahedral stereo inputs."""
import collections
import hashlib
import json
from pathlib import Path
import re
import sys

import chematic
import rdkit
from rdkit import Chem, RDLogger


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    if len(sys.argv) != 2:
        raise SystemExit('usage: compare_extended_stereo.py OUTPUT.json')
    if rdkit.__version__ != '2026.09.3':
        raise SystemExit(f'expected RDKit 2026.09.3, got {rdkit.__version__}')
    RDLogger.DisableLog('rdApp.*')
    fixture = Path(__file__).with_name('multiaxis-cxsmiles.json').read_bytes()
    enhanced = [
        'C[C@H](F)[C@H](Cl)Br |o1:1,3|',
        'C[C@H](F)[C@H](Cl)Br |&1:1,3|',
        'C[C@H](F)[C@H](Cl)Br |a:1,3|',
    ]
    cases = [('enhanced', s, True) for s in enhanced]
    cases.extend(('axial', s, True) for s in json.loads(fixture))
    nontet = []
    for path in sorted(Path('crates/chematic-smiles/tests').glob('*.rs')):
        for s in re.findall(r'r?"([^"\n]+@(?:SP|TB|OH|AL)[^"\n]*)"', path.read_text()):
            if len(s) < 220 and all(c not in s for c in '{}'):
                nontet.append((str(path), s))
    cases.extend(('nontetrahedral', s, False) for _, s in dict.fromkeys(nontet))
    counts = collections.Counter()
    errors = []
    references = []
    for group, smiles, is_cx in cases:
        try:
            oracle = Chem.MolFromSmiles(smiles)
            expected = Chem.MolToInchi(oracle) if oracle else ''
        except Exception:
            expected = ''
        if not expected:
            counts[group + '_rdkit_no_output'] += 1
            continue
        references.append([group, smiles, expected])
        try:
            candidate = chematic.from_cxsmiles(smiles)[0] if is_cx else chematic.from_smiles(smiles)
            actual = candidate.standard_inchi_rdkit_smiles_model
            original = candidate.standard_inchi
        except Exception as error:
            counts[group + '_candidate_error'] += 1
            errors.append([group, smiles, str(error)])
            continue
        counts[group + '_rows'] += 1
        counts[group + '_new_match'] += actual == expected
        counts[group + '_original_match'] += original == expected
        if actual != expected:
            errors.append([group, smiles, expected, actual, original])
    # A matching identifier is not evidence that the identifier represents
    # these stereo distinctions: this oracle collapses both pairs.
    pair_cases = [
        ('square_planar', 'Cl[Pt@SP1](Cl)(N)N', 'Cl[Pt@SP2](Cl)(N)N'),
        ('allene', 'CC=[C@AL1]=C(C)F', 'CC=[C@AL2]=C(C)F'),
    ]
    oracle_collapses = {}
    for name, left, right in pair_cases:
        a = Chem.MolToInchi(Chem.MolFromSmiles(left))
        b = Chem.MolToInchi(Chem.MolFromSmiles(right))
        oracle_collapses[name] = bool(a) and a == b
    ref_bytes = json.dumps(references, ensure_ascii=True, separators=(',', ':')).encode()
    result = {
        'rdkit': rdkit.__version__, 'fixture_sha256': sha(fixture),
        'script_sha256': sha(Path(__file__).read_bytes()),
        'extension_sha256': sha(Path(chematic.chematic.__file__).read_bytes()),
        'reference_sha256': sha(ref_bytes), 'counts': dict(sorted(counts.items())),
        'differences': errors, 'oracle_collapses_distinct_stereo': oracle_collapses,
    }
    Path(sys.argv[1]).write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result['counts'], sort_keys=True))
    if (errors or not all(oracle_collapses.values())
            or [counts[g + '_rows'] for g in ('enhanced', 'axial', 'nontetrahedral')] != [3, 54, 47]):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
