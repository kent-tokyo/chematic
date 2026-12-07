#!/usr/bin/env python3
"""Audit indexed molecular graphs and hydrogen-prefix assumptions."""
import collections
import gzip
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import chematic
from rdkit import Chem, rdBase

spec = importlib.util.spec_from_file_location('geometry_probe', 'scripts/validation/compact_fill_geometry_probe.py')
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)
out = {'rdkit': rdBase.rdkitVersion, 'chematic': chematic.__version__, 'datasets': {}}
for arg in sys.argv[1:]:
    path = Path(arg)
    with gzip.open(path, 'rb') as stream:
        refs = list(Chem.ForwardSDMolSupplier(stream))
    counts = collections.Counter()
    errors = []
    for ref in refs:
        counts['input'] += 1
        if ref is None:
            errors.append({'error': 'unreadable record'})
            continue
        name = ref.GetProp('_Name')
        smiles = ref.GetProp('smiles')
        heavy = Chem.MolFromSmiles(smiles)
        rm = Chem.AddHs(heavy)
        cm = chematic.from_smiles(smiles).add_hydrogens()
        prefix_before = [(a.GetAtomicNum(), a.GetFormalCharge()) for a in heavy.GetAtoms()]
        prefix_after = [(a.GetAtomicNum(), a.GetFormalCharge()) for a in rm.GetAtoms()][:len(prefix_before)]
        if prefix_before != prefix_after or not probe.verify_indexed_graph(cm, rm):
            errors.append({'name': name, 'error': 'indexed graph, isotope, or heavy-prefix mismatch'})
            continue
        counts['graph_verified'] += 1
        atoms = sum(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in heavy.GetAtoms())
        bonds = sum(b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ,
                                     Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS) for b in heavy.GetBonds())
        counts['declared_atoms'] += atoms
        counts['declared_bonds'] += bonds
        counts['molecules_with_declared_atoms'] += atoms > 0
        counts['molecules_with_declared_bonds'] += bonds > 0
    out['datasets'][path.name] = {'sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
                                  'counts': dict(sorted(counts.items())), 'errors': errors}
print(json.dumps(out, indent=2, sort_keys=True))
