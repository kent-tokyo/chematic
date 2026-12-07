import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';
const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));

for (const [smiles, forceField] of [['CCCCO', 'MMFF94'], ['B(O)(O)O', 'UFF']]) {
  const mol = wasm.parse_smiles(smiles);
  const mh = wasm.add_hydrogens(mol);
  const primary = JSON.parse(mh.compact_conformer_ensemble_json(6, 8, 10.0, 42, 200));
  const filled = JSON.parse(mh.compact_conformer_ensemble_with_fill_json(6, 8, 10.0, 0.0, 42, 200));
  assert.equal(primary.forceField, forceField);
  assert.equal(filled.forceField, forceField);
  assert.equal(filled.primaryCount, 1);
  assert.deepEqual(filled.conformers.slice(0, filled.primaryCount), primary.conformers);
  assert.equal(filled.conformers.length, 6);
  assert.equal(new Set(filled.conformers.map(c => c.candidateIndex)).size, 6);
  const same = JSON.parse(mh.compact_conformer_ensemble_with_fill_json(6, 8, 10.0, 10.0, 42, 200));
  assert.deepEqual(same.conformers, primary.conformers);
  assert.throws(() => mh.compact_conformer_ensemble_with_fill_json(6, 8, 10.0, 10.1, 42, 200));
  mh.free();
  mol.free();
}
console.log('compact fill WASM: OK');
