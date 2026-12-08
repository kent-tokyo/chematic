#!/usr/bin/env python3
"""Reproduce explicit metal-H handling in pinned Cleanup implementations."""
import argparse
import hashlib
import json
from pathlib import Path
import zipfile

import chematic
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'validation/results/cleanup47-rdkit-2025-2026-12-09/results.json'
WHEEL_SHA = 'f5624b0556f1d72c26ccb19092f8239c3a22fc54a14cf462e1958c7b0150490a'
EXAMPLES = ('[FeH](N)C', '[PtH](N)C', '[CoH](N)C', '[NiH](N)C', '[FeH]C', '[PtH]C', '[FeH](C)C')
METALS = {26, 27, 28, 78}


def verify_wheel(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != WHEEL_SHA:
        raise ValueError('candidate wheel hash mismatch')
    root = Path(chematic.__file__).resolve().parent.parent
    count = 0
    with zipfile.ZipFile(path) as archive:
        for name in archive.namelist():
            if name.endswith(('/', '.pyc', '.dist-info/RECORD')):
                continue
            installed = root / name
            if not installed.is_file() or installed.read_bytes() != archive.read(name):
                raise ValueError(f'installed candidate differs from wheel: {name}')
            count += 1
    return count


def observed(smiles):
    candidate = chematic.from_smiles(smiles)
    cleaned = candidate.cleanup()
    reference = Chem.MolFromSmiles(smiles)
    if reference is None:
        raise ValueError('RDKit input parse failed')
    disconnected = rdMolStandardize.MetalDisconnector().Disconnect(reference)
    rdcleaned = rdMolStandardize.Cleanup(reference)
    def rd_metals(mol):
        return [{'element': a.GetSymbol(), 'explicit_h': a.GetNumExplicitHs(),
                 'charge': a.GetFormalCharge()} for a in mol.GetAtoms() if a.GetAtomicNum() in METALS]
    def chem_metals(mol):
        return [{'element': a[0], 'attached_h': a[4], 'charge': a[2]}
                for a in mol.atom_table if a[1] in METALS]
    return {'input': smiles,
            'chematic': {'input_formula': candidate.formula, 'output_formula': cleaned.formula,
                         'input_metals': chem_metals(candidate), 'output_metals': chem_metals(cleaned),
                         'output': cleaned.rdkit_smiles},
            'rdkit': {'input_formula': rdMolDescriptors.CalcMolFormula(reference),
                      'output_formula': rdMolDescriptors.CalcMolFormula(rdcleaned),
                      'input_metals': rd_metals(reference), 'disconnected_metals': rd_metals(disconnected),
                      'output_metals': rd_metals(rdcleaned),
                      'output': Chem.MolToSmiles(rdcleaned)}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--wheel', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if rdkit.__version__ != '2025.09.3' or chematic.__version__ != '1.3.3':
        raise SystemExit('requires RDKit 2025.09.3 and the pinned candidate wheel')
    RDLogger.DisableLog('rdApp.*')
    verified = verify_wheel(args.wheel)
    source = DATA.read_bytes()
    cases = {c['index']: c for c in json.loads(source)['cases']}
    rows = [{'label': f'constructed-{i+1}', **observed(s)} for i, s in enumerate(EXAMPLES)]
    rows += [{'label': f'original-{idx}', **observed(cases[idx]['input'])} for idx in (2025, 2203)]
    for row in rows:
        a, b = row['chematic'], row['rdkit']
        if len(a['input_metals']) != 1 or len(b['input_metals']) != 1:
            raise ValueError(f"unexpected metal count: {row['label']}")
        if not (a['input_metals'][0]['attached_h'] == a['output_metals'][0]['attached_h'] == 1
                and b['input_metals'][0]['explicit_h'] == 1
                and b['disconnected_metals'][0]['explicit_h'] == 0
                and b['output_metals'][0]['explicit_h'] == 0
                and a['input_formula'] == a['output_formula']
                and b['input_formula'] != b['output_formula']):
            raise ValueError(f"observation changed: {row['label']}")
    report = {'candidate_wheel_sha256': WHEEL_SHA, 'candidate_files_verified': verified,
              'rdkit_version': rdkit.__version__, 'cases_sha256': hashlib.sha256(source).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), 'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print('verified rows', len(rows), 'candidate files', verified)


if __name__ == '__main__':
    main()
