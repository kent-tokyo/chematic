"""Enumerate independent axis sense flips for the seven unresolved pairs."""
import itertools
import json
import sys
from rdkit import Chem, RDLogger

RDLogger.DisableLog('rdApp.*')
refs = {x['i']: x for x in json.load(open('benchmarks/2026-12-06-cip-multiaxis/reference.json'))}
differences = json.load(open('benchmarks/2026-12-06-cip-multiaxis/classified.json'))
indices = sorted({row['i'] for row in differences if row['classification'] == 'label_missing'})
output = []
for index in indices:
    initial = Chem.MolFromSmiles(refs[index]['cx'])
    axis_ids = [b.GetIdx() for b in initial.GetBonds()
                if b.GetStereo() in (Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW)]
    assert len(axis_ids) == 2
    for flips in itertools.product((False, True), repeat=2):
        m = Chem.Mol(initial)
        for idx, flip in zip(axis_ids, flips):
            bond = m.GetBondWithIdx(idx)
            if flip:
                value = (Chem.BondStereo.STEREOATROPCCW if bond.GetStereo() == Chem.BondStereo.STEREOATROPCW
                         else Chem.BondStereo.STEREOATROPCW)
                bond.SetStereo(value)
        Chem.AssignCIPLabels(m)
        axes = []
        for idx in axis_ids:
            b = m.GetBondWithIdx(idx)
            axes.append({'atoms': sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())),
                         'label': b.GetProp('_CIPCode') if b.HasProp('_CIPCode') else None})
        output.append({'index': index, 'flips': flips, 'axes': axes})
json.dump(output, open(sys.argv[1], 'w'), sort_keys=True, indent=2)
print('cases', len(indices), 'configurations', len(output))
