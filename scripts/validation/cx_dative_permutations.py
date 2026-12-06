#!/usr/bin/env python3
"""Check CX dative normalization across mapped atom-order permutations."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import platform
import random
import sys

import chematic
from rdkit import Chem, RDLogger, rdBase

SOURCES = [
    'N->[Fe]', 'N<-[Fe]', '[Fe](Cl)(Cl)<-N', 'N->1CC[Fe]1', 'N<-1CC[Fe]1',
    '[NH3]->[Cu+2]', '[Cu+2](<-[NH3])(<-[NH3])', '[O-]->[Zn+2]<-[NH3]',
    '[NH3]->[Pt+2](Cl)(Cl)<-[NH3]',
    '[Fe+2]12([cH-]3[cH][cH][cH][cH]3->1)[cH-]3[cH][cH][cH][cH]3->2',
    'C[C@H](O)N->[Cu+2]', '[NH3]->[Cu+2]<-N[C@@H](F)Cl',
    'F/C=C/N->[Pt+2]', 'N->[Cu+2]<-N[C@H](C)O', 'N->1CC[C@H](F)[Fe]1',
]

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    rng = random.Random(72641)
    rows = []
    for source in SOURCES:
        original = Chem.MolFromSmiles(source)
        if original is None:
            rows.append({'source': source, 'outcome': 'rdkit_source_fail'})
            continue
        for atom in original.GetAtoms():
            atom.SetAtomMapNum(atom.GetIdx() + 1)
        for trial in range(50):
            permutation = list(range(original.GetNumAtoms()))
            rng.shuffle(permutation)
            molecule = Chem.RenumberAtoms(original, permutation)
            cx = Chem.MolToCXSmiles(molecule, canonical=False)
            before = Chem.MolFromSmiles(cx)
            row = {'source': source, 'trial': trial, 'permutation': permutation, 'input': cx}
            if before is None:
                row['outcome'] = 'rdkit_cx_fail'
            else:
                try:
                    output = chematic.normalize_cxsmiles_wavy_checked(cx)
                except Exception as error:
                    row.update(outcome='refused', error=str(error))
                else:
                    after = Chem.MolFromSmiles(output)
                    row['output'] = output
                    if after is None:
                        row['outcome'] = 'rdkit_output_fail'
                    else:
                        row['expected'] = Chem.MolToCXSmiles(before)
                        row['actual'] = Chem.MolToCXSmiles(after)
                        row['outcome'] = 'match' if row['actual'] == row['expected'] else 'mismatch'
            rows.append(row)
    output = {'seed': 72641, 'permutations_per_source': 50, 'sources': SOURCES,
              'script_sha256': digest(__file__), 'rdkit': rdBase.rdkitVersion,
              'rdkit_extension_sha256': digest(rdBase.__file__), 'chematic': chematic.__version__,
              'chematic_extension_sha256': digest(chematic.chematic.__file__),
              'python': sys.version, 'platform': platform.platform(),
              'counts': dict(Counter(row['outcome'] for row in rows)), 'rows': rows}
    args.output.write_text(json.dumps(output, indent=2, sort_keys=True) + '\n')
    print(json.dumps(output['counts'], sort_keys=True))

if __name__ == '__main__':
    main()
