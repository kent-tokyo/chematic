#!/usr/bin/env python3
"""Compare published Python packages on the pinned migration corpus."""
import collections
import hashlib
import json
import sys
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")
path = Path(sys.argv[1])
rows = path.read_text().splitlines()[:int(sys.argv[2])]
queries = ["c1ccccc1", "[N;H1,H2]", "C(=O)O", "[R]", "[Cl,Br,I]", "[nH]", "[O-]", "C#N", "[C@H](F)Cl", "[$([N+](=O)[O-])]"]
cset = chematic.SmartsSet(queries)
rqueries = [Chem.MolFromSmarts(q) for q in queries]
generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
enumerator = rdMolStandardize.TautomerEnumerator()
counts = collections.Counter()
details = []
for index, smiles in enumerate(rows):
    try:
        cm = chematic.from_smiles(smiles)
    except Exception as exc:
        cm = None
        details.append([index, smiles, 'chematic_parse_failure', str(exc)])
    try:
        rm = Chem.MolFromSmiles(smiles)
    except Exception as exc:
        rm = None
        details.append([index, smiles, 'rdkit_parse_failure', str(exc)])
    if cm is None or rm is None:
        counts['both_parse_failure' if cm is None and rm is None else
               'chematic_parse_failure' if cm is None else 'rdkit_parse_failure'] += 1
        continue
    for name, operation in [
        ('smarts', (lambda: cset.get_matches(cm), lambda: [i for i, q in enumerate(rqueries) if rm.HasSubstructMatch(q)])),
        ('morgan', (lambda: list(cm.rdkit_ecfp4_numpy().nonzero()[0]), lambda: list(generator.GetFingerprint(rm).GetOnBits()))),
        ('rdkit_tautomer', (lambda: cm.rdkit_canonical_tautomer(), lambda: Chem.MolToSmiles(enumerator.Canonicalize(rm)))),
        ('native_tautomer', (lambda: cm.native_canonical_tautomer().rdkit_smiles, lambda: Chem.MolToSmiles(enumerator.Canonicalize(rm)))),
    ]:
        outcomes = []
        for side, call in zip(('chematic', 'rdkit'), operation):
            try:
                outcomes.append((True, call()))
            except Exception as exc:
                outcomes.append((False, str(exc)))
                details.append([index, smiles, name, side, str(exc)])
        if not all(ok for ok, _ in outcomes):
            status = 'both_error' if not outcomes[0][0] and not outcomes[1][0] else ('chematic_error' if not outcomes[0][0] else 'rdkit_error')
            counts[f'{name}_{status}'] += 1
            continue
        actual, expected = (value for _, value in outcomes)
        key = 'match' if actual == expected else 'different'
        counts[f'{name}_{key}'] += 1
        if key == 'different':
            details.append([index, smiles, name, str(actual), str(expected)])
print(json.dumps({'corpus': str(path), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest(), 'rows': len(rows), 'chematic': chematic.__version__, 'rdkit': rdBase.rdkitVersion, 'queries': queries, 'counts': counts, 'details': details}, indent=2))
