#!/usr/bin/env python3
"""Compare C-13 substitutions and reversed atom orders against RDKit."""
import collections
import hashlib
import json
from pathlib import Path
import sys

import chematic
import rdkit
from rdkit import Chem, RDLogger


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    if len(sys.argv) != 2:
        raise SystemExit('usage: compare_isotope_permutations.py OUTPUT.json')
    if rdkit.__version__ != '2026.09.3':
        raise SystemExit(f'expected RDKit 2026.09.3, got {rdkit.__version__}')
    RDLogger.DisableLog('rdApp.*')
    corpus = Path('validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi').read_bytes()
    smiles = corpus.decode().splitlines()
    stereo = [s for s in smiles if any(c in s for c in '@/\\')]
    plain = [s for s in smiles if not any(c in s for c in '@/\\')]
    counts = collections.Counter()
    differences = []
    reference = []
    for category, inputs in [('stereo', stereo[:1000]), ('plain', plain[:1000])]:
        for index, original in enumerate(inputs):
            mol = Chem.MolFromSmiles(original)
            if mol is None:
                counts[category + '_rdkit_parse_error'] += 1
                continue
            carbons = [a.GetIdx() for a in mol.GetAtoms()
                       if a.GetAtomicNum() == 6 and a.GetIsotope() == 0]
            if not carbons:
                counts[category + '_no_carbon'] += 1
                continue
            mol.GetAtomWithIdx(carbons[len(carbons) // 2]).SetIsotope(13)
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
            mol = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
            variant = Chem.MolToSmiles(mol, canonical=False, isomericSmiles=True)
            reparsed = Chem.MolFromSmiles(variant)
            expected = Chem.MolToInchi(reparsed) if reparsed else ''
            if not expected:
                counts[category + '_rdkit_inchi_error'] += 1
                continue
            reference.append([category, index, variant, expected])
            try:
                candidate = chematic.from_smiles(variant)
                new = candidate.standard_inchi_rdkit_smiles_model
                old = candidate.standard_inchi_rdkit_hydrogen_model
            except Exception as error:
                counts[category + '_candidate_error'] += 1
                differences.append([category, index, variant, str(error)])
                continue
            counts[category + '_rows'] += 1
            counts[category + '_new_match'] += new == expected
            counts[category + '_old_match'] += old == expected
            if new != expected:
                differences.append([category, index, variant, expected, new, old])
    ref_bytes = json.dumps(reference, ensure_ascii=True, separators=(',', ':')).encode()
    result = {
        'rdkit': rdkit.__version__,
        'corpus_sha256': sha(corpus),
        'reference_sha256': sha(ref_bytes),
        'script_sha256': sha(Path(__file__).read_bytes()),
        'extension_sha256': sha(Path(chematic.chematic.__file__).read_bytes()),
        'counts': dict(sorted(counts.items())),
        'differences': differences,
    }
    Path(sys.argv[1]).write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result['counts'], sort_keys=True))
    if differences or any(counts[k + '_rows'] != 1000 for k in ('stereo', 'plain')):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
