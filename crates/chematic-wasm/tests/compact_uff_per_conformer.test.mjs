import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';
const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));

const mol = wasm.parse_smiles('FP(F)(F)(F)F');
const mh = wasm.add_hydrogens(mol);
const all = JSON.parse(mh.compact_conformer_ensemble_json(8, 8, 0.0, 42, 50));
assert.equal(all.forceField, 'UFF');
assert.equal(all.embedded, 8);
assert.equal(all.conformers.length, 8);
for (const conf of all.conformers) {
  const one = JSON.parse(mh.compact_conformer_ensemble_json(1, 1, 0.0, 42 * (conf.candidateIndex + 1), 50));
  assert.equal(one.forceField, 'UFF');
  assert.equal(one.conformers.length, 1);
  assert.equal(conf.converged, one.conformers[0].converged);
  assert.ok(Math.abs(conf.energy - one.conformers[0].energy) < 1e-8);
  for (let i = 0; i < conf.coordinates.length; i++) {
    for (let j = 0; j < 3; j++) {
      assert.ok(Math.abs(conf.coordinates[i][j] - one.conformers[0].coordinates[i][j]) < 1e-8);
    }
  }
}
mh.free();
mol.free();
console.log('compact UFF per-conformer WASM: OK');
