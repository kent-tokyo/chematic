import { test } from 'node:test';
import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';

const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));

test('sequential ETDG v4 accepts internal bounds without changing v2', () => {
  const molecule = wasm.parse_smiles('CCCC');
  try {
    const constraints = JSON.stringify({
      bondLengths: [{ atom1: 0, atom2: 1, target: 1.8, tolerance: 0.01 }],
      bondAngles: [{ atom1: 0, center: 1, atom2: 2, targetDegrees: 100, toleranceDegrees: 1 }],
      torsions: [{ atom1: 0, atom2: 1, atom3: 2, atom4: 3, targetDegrees: 60, toleranceDegrees: 2 }],
    });
    const old = molecule.rdkit_embed_with_constraints_json(constraints, 42, 0);
    assert.equal(molecule.rdkit_embed_with_constraints_and_version_json(constraints, 42, 0, 2), old);
    const v4 = JSON.parse(molecule.rdkit_embed_with_constraints_and_version_json(constraints, 42, 0, 4));
    assert.equal(v4.length, 4);
    const distance = Math.hypot(...v4[0].map((x, i) => x - v4[1][i]));
    assert.ok(Math.abs(distance - 1.8) < 0.05, `distance: ${distance}`);
    assert.throws(() => molecule.rdkit_embed_with_constraints_and_version_json(constraints, 42, 0, 3));
  } finally {
    molecule.free();
  }
});
