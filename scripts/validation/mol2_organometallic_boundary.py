#!/usr/bin/env python3
"""Investigate the exposed organometallic MOL2 read-back boundary.

Run separately against a baseline and candidate chematic build. Full RDKit
sanitization is an experimental reader-side operation for this one example,
not a replacement for the ordinary MOL2 reader or a general stereo policy.
"""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

import chematic
from rdkit import Chem, RDLogger, rdBase

CORPUS_SHA256 = 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f'
INDEX = 8341


def canonical(mol):
    return Chem.MolToSmiles(mol) if mol is not None else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--corpus', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--obabel', default='obabel')
    args = parser.parse_args()
    raw = args.corpus.read_bytes()
    if hashlib.sha256(raw).hexdigest() != CORPUS_SHA256:
        parser.error('unexpected corpus hash')
    RDLogger.DisableLog('rdApp.*')
    smiles = raw.decode('utf8').splitlines()[INDEX].strip()
    source = Chem.MolFromSmiles(smiles)
    if source is None:
        raise ValueError('RDKit could not parse input SMILES')
    output = chematic.convert(smiles, 'smi', 'mol2')
    direct = Chem.MolFromMol2Block(output)
    raw_mol = Chem.MolFromMol2Block(output, sanitize=False, removeHs=False)
    normalized, normalize_error = None, None
    try:
        if raw_mol is None:
            raise ValueError('unsanitized MOL2 parse returned None')
        Chem.SanitizeMol(raw_mol)
        normalized = Chem.RemoveHs(raw_mol)
        Chem.AssignStereochemistry(normalized, cleanIt=True, force=True)
    except Exception as error:
        normalize_error = f'{type(error).__name__}: {error}'
    babel = subprocess.run([args.obabel, '-imol2', '-ocan'], input=output,
                           text=True, capture_output=True, timeout=30, check=False)
    babel_version = subprocess.run([args.obabel, '-V'], text=True, capture_output=True,
                                   timeout=30, check=False)
    babel_smiles = babel.stdout.split()[0] if babel.stdout.strip() else None
    babel_parsed = Chem.MolFromSmiles(babel_smiles) if babel_smiles else None
    expected = canonical(source)
    result = {
        'corpus_sha256': CORPUS_SHA256, 'index': INDEX, 'input': smiles,
        'expected': expected, 'direct_rdkit': canonical(direct),
        'explicit_full_sanitize_rdkit': canonical(normalized),
        'explicit_full_sanitize_error': normalize_error,
        'openbabel_exit': babel.returncode, 'openbabel_version': babel_version.stdout.strip(),
        'openbabel_smiles': babel_smiles,
        'openbabel_rdkit_canonical': canonical(babel_parsed),
        'mol2_sha256': hashlib.sha256(output.encode()).hexdigest(),
        'extension_sha256': hashlib.sha256(Path(chematic.chematic.__file__).read_bytes()).hexdigest(),
        'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'python': sys.version, 'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion,
        'note': 'Explicit full sanitization changes organometallic bond interpretation; not a general MOL2 stereo guarantee.',
    }
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'direct_match': result['direct_rdkit'] == expected,
                      'full_sanitize_match': result['explicit_full_sanitize_rdkit'] == expected,
                      'openbabel_match': result['openbabel_rdkit_canonical'] == expected}, sort_keys=True))


if __name__ == '__main__':
    main()
