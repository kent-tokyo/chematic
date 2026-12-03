"""Hash descriptor outputs for each parsable 3D SDF record."""
import gzip
import hashlib
import json
import sys
import chematic

output = []
for filename in sys.argv[1:]:
    accepted = 0
    digest = hashlib.sha256()
    for block in gzip.open(filename, 'rt').read().split('$$$$\n'):
        if not block.strip():
            continue
        try:
            mol, _, coords = chematic.from_mol_block_with_coords_3d(block)
            values = [mol.sasa_per_atom_3d(coords), mol.getaway(coords), mol.autocorr_3d(coords), mol.whim_getaway(coords)]
            digest.update(json.dumps(values, allow_nan=False).encode())
            digest.update(b'\n')
            accepted += 1
        except ValueError as exc:
            digest.update(json.dumps({'error': str(exc)}).encode())
            digest.update(b'\n')
    output.append({'file': filename, 'accepted': accepted, 'digest': digest.hexdigest()})
print(json.dumps(output, indent=2))
