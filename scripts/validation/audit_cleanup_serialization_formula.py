#!/usr/bin/env python3
"""Audit Cleanup formula across in-memory, SMILES and sanitize boundaries.

The input is the previously exposed 47-row Cleanup audit. RDKit 2025 performs
Cleanup and re-parses both toolkits' output; Indigo separately parses the output
strings and reports valence diagnostics. Neither checker is a correctness oracle.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import zipfile

import chematic
import indigo
from indigo import Indigo
from indigo.indigo.indigo_lib import IndigoLib
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'validation/results/cleanup47-rdkit-2025-2026-12-09'
WHEEL_SHA = 'f5624b0556f1d72c26ccb19092f8239c3a22fc54a14cf462e1958c7b0150490a'


def sha(data):
    return hashlib.sha256(data).hexdigest()


def wheel_check(wheel):
    if sha(wheel.read_bytes()) != WHEEL_SHA:
        raise ValueError('unexpected wheel hash')
    package_root = Path(chematic.__file__).resolve().parent.parent
    count = 0
    with zipfile.ZipFile(wheel) as archive:
        for name in archive.namelist():
            if not name.startswith('chematic/') or name.endswith('/') or '__pycache__/' in name or name.endswith('.pyc'):
                continue
            path = package_root / name
            if not path.is_file() or path.read_bytes() != archive.read(name):
                raise ValueError(f'installed package differs from wheel: {name}')
            count += 1
    if not count:
        raise ValueError('wheel contains no chematic package files')
    return count


def rdkit_properties(mol):
    if mol is None:
        return None
    return {'formula': rdMolDescriptors.CalcMolFormula(mol),
            'radical_electrons': sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms())}


def independent_properties(engine, smiles):
    try:
        mol = engine.loadMolecule(smiles)
    except Exception as error:
        return {'parse_error': str(error)}
    result = {}
    for name, fn in [('bad_valence', mol.checkBadValence), ('ambiguous_hydrogen', mol.checkAmbiguousH),
                     ('gross_formula', mol.grossFormula), ('canonical_smiles', mol.canonicalSmiles)]:
        try:
            result[name] = fn()
        except Exception as error:
            result[name + '_error'] = str(error)
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--wheel', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if chematic.__version__ != '1.3.3' or rdBase.rdkitVersion != '2025.09.3':
        raise ValueError('requires the pinned candidate and RDKit 2025.09.3')
    verified = wheel_check(args.wheel)
    engine = Indigo()
    if engine.version() != '1.46.0.0-gb36d38f52-aarch64-darwin-appleclang-17000013':
        raise ValueError('requires the pinned Indigo build')
    RDLogger.DisableLog('rdApp.*')
    raw_cases, raw_memory = (DATA / 'results.json').read_bytes(), (DATA / 'in-memory.json').read_bytes()
    cases, memory = json.loads(raw_cases)['cases'], json.loads(raw_memory)['rows']
    if len(cases) != 47 or len(memory) != 47:
        raise ValueError('unexpected number of records')
    assessments = {r['index']: r['assessment'] for r in memory}
    rows = []
    for case in cases:
        index, source = case['index'], case['input']
        candidate = chematic.from_smiles(source).cleanup()
        candidate_smiles = candidate.rdkit_smiles
        oracle_input = Chem.MolFromSmiles(source)
        if oracle_input is None:
            raise ValueError(f'RDKit input failed: {index}')
        oracle = rdMolStandardize.Cleanup(oracle_input)
        oracle_smiles = Chem.MolToSmiles(oracle, canonical=True, isomericSmiles=True)
        if candidate_smiles != case['actual'] or oracle_smiles != case['expected']:
            raise ValueError(f'outputs differ from recorded audit: {index}')
        oracle_sanitized = Chem.Mol(oracle)
        try:
            Chem.SanitizeMol(oracle_sanitized)
            sanitized_text = Chem.MolToSmiles(oracle_sanitized, canonical=True, isomericSmiles=True)
            sanitized = {'in_memory': rdkit_properties(oracle_sanitized),
                         'reparsed': rdkit_properties(Chem.MolFromSmiles(sanitized_text)),
                         'indigo_smiles': independent_properties(engine, sanitized_text)}
        except (ValueError, RuntimeError) as error:
            sanitized = {'error': str(error)}
        rows.append({'index': index, 'prior_assessment': assessments[index],
                     'input_rdkit': rdkit_properties(oracle_input),
                     'candidate_in_memory_formula': candidate.formula,
                     'candidate_smiles_reparsed_rdkit': rdkit_properties(Chem.MolFromSmiles(candidate_smiles)),
                     'rdkit_in_memory': rdkit_properties(oracle),
                     'rdkit_smiles_reparsed_rdkit': rdkit_properties(Chem.MolFromSmiles(oracle_smiles)),
                     'rdkit_sanitized': sanitized,
                     'indigo_input': independent_properties(engine, source),
                     'indigo_candidate_smiles': independent_properties(engine, candidate_smiles),
                     'indigo_rdkit_smiles': independent_properties(engine, oracle_smiles)})
    binary = Path(IndigoLib.lib._name).resolve()
    result = {'scope': 'post-hoc serialization audit of 47 exposed Cleanup cases; not a chemical correctness verdict',
              'candidate_wheel_sha256': WHEEL_SHA, 'candidate_files_verified': verified,
              'rdkit_version': rdBase.rdkitVersion, 'indigo_version': engine.version(),
              'indigo_module_sha256': sha(Path(indigo.__file__).read_bytes()),
              'indigo_binary_sha256': sha(binary.read_bytes()), 'python': sys.version.split()[0],
              'cases_sha256': sha(raw_cases), 'in_memory_sha256': sha(raw_memory),
              'script_sha256': sha(Path(__file__).read_bytes()), 'rows': rows}
    args.output.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
