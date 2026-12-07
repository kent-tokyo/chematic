#!/usr/bin/env python3
"""Probe Open Babel's direct SMILES read/write for the exposed mismatch."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from rdkit import Chem, RDLogger, rdBase

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('corpus', type=Path)
parser.add_argument('output', type=Path)
parser.add_argument('--obabel', default='obabel')
args = parser.parse_args()
raw = args.corpus.read_bytes()
corpus_hash = hashlib.sha256(raw).hexdigest()
if corpus_hash != 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f':
    parser.error('unexpected corpus')
if rdBase.rdkitVersion != '2026.09.3':
    parser.error('expected RDKit 2026.09.3')
RDLogger.DisableLog('rdApp.*')
source = raw.decode().splitlines()[90].split()[0]
run = subprocess.run([args.obabel, '-ismi', '-ocan'], input=source + '\n',
                     text=True, capture_output=True, timeout=20, check=True)
before = Chem.MolFromSmiles(source)
after = Chem.MolFromSmiles(run.stdout.split()[0]) if run.stdout.strip() else None
expected = Chem.MolToSmiles(before) if before is not None else None
actual = Chem.MolToSmiles(after) if after is not None else None
version = subprocess.run([args.obabel, '-V'], text=True, capture_output=True,
                         timeout=20, check=True).stdout.strip()
result = {'corpus_sha256': corpus_hash, 'index': 90, 'rdkit': rdBase.rdkitVersion,
          'openbabel': version, 'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
          'python': sys.version, 'expected': expected, 'actual': actual,
          'exact': expected is not None and expected == actual}
args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
print(json.dumps({'index': 90, 'exact': result['exact']}))
