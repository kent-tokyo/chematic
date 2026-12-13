"""Hash descriptor outputs for each parsable 3D SDF record."""
import gzip
import hashlib
import json
import sys

import chematic


def iter_sdf_blocks(lines):
    """Yield one record at a time; retain a final unterminated record."""
    parts = []
    for line in lines:
        if line.rstrip('\r\n') == '$$$$':
            block = ''.join(parts)
            if block.strip():
                yield block
            parts = []
        else:
            parts.append(line)
    block = ''.join(parts)
    if block.strip():
        yield block


def main(filenames):
    output = []
    for filename in filenames:
        accepted = 0
        digest = hashlib.sha256()
        with gzip.open(filename, 'rt', newline=None) as source:
            for block in iter_sdf_blocks(source):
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


if __name__ == '__main__':
    main(sys.argv[1:])
