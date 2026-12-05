#!/usr/bin/env python3
"""Line-oriented wheel probe for restricted sequential Gaussian ETDG."""
import json
import hashlib
import sys
from pathlib import Path
import chematic
import chematic.chematic as native

provenance = {'package': chematic.__file__, 'extension': native.__file__,
              'extension_sha256': hashlib.sha256(Path(native.__file__).read_bytes()).hexdigest()}

for line in sys.stdin:
    row = json.loads(line)
    try:
        mol = chematic.from_smiles(row['smiles']).add_hydrogens()
        if row.get('corrected', False):
            if not (row.get('exp', True) and row.get('basic', False)
                    and not row.get('small', False) and row.get('macro', True)):
                raise ValueError('corrected binding supports only default torsion settings')
            if row.get('retry', False):
                retry = mol.etkdg_embed_corrected_retry(random_seed=row['seed'], et_version=4, max_seeds=2)
                if retry is None:
                    raise RuntimeError('corrected seed budget exhausted')
                coords = retry['coords']
            else:
                coords = mol.etkdg_embed_corrected(random_seed=row['seed'], et_version=4)
        else:
            coords = mol.rdkit_embed(random_seed=row['seed'], et_version=4,
                                     use_exp_torsion_angle_prefs=row.get('exp', True),
                                     use_basic_knowledge=row.get('basic', False),
                                     use_small_ring_torsions=row.get('small', False),
                                     use_macrocycle_torsions=row.get('macro', True))
        result = {'coords': coords, 'atom_numbers': [a[1] for a in mol.atom_table],
                  'bonds': [[min(b[0], b[1]), max(b[0], b[1])] for b in mol.bond_table]}
        if row.get('retry', False):
            result['actual_seed'] = retry['seed']
            result['attempts'] = retry['attempts']
    except Exception as exc:
        result = {'error': f'{type(exc).__name__}: {exc}'}
    result['provenance'] = provenance
    print(json.dumps(result, separators=(',', ':'), allow_nan=False), flush=True)
