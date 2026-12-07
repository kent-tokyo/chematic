import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';
const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));
const input = [
  [-1.3844552273407562, -0.690134412121943, 0.07232603745231586],
  [0.06466168847365972, -0.26589474222325105, 0.7855135716327553],
  [1.4527264243611118, -0.6618902254418425, -0.02330010833613937],
  [-0.804287823167449, 0.9397040657582041, -0.007997276566020041],
  [-0.11546498430229786, -0.3708101061429416, -0.8627033228897215],
  [0.7868199219757311, 1.0490254201717737, 0.0361610987068089],
];
const mol = wasm.parse_smiles('FP(F)(F)(F)F');
const start = JSON.parse(mol.rdkit_uff_optimize_report_json(JSON.stringify(input), 0, 10.0, true));
assert.deepEqual(start.coordinates, input);
assert.ok(Math.abs(start.energyAtPosition - 318.1998188323673) < 1e-6);
assert.ok(Math.abs(start.maxAbsGradient - 215.74183012274432) < 1e-6);
assert.ok(Math.abs(start.cachedEnergy - start.energyAtPosition) < 1e-8);
const after = JSON.parse(mol.rdkit_uff_optimize_report_json(JSON.stringify(input), 50, 10.0, true));
assert.ok(Number.isFinite(after.energyAtPosition));
assert.ok(Number.isFinite(after.maxAbsGradient));
assert.equal(after.coordinates.length, 6);
assert.throws(() => mol.rdkit_uff_optimize_report_json('[]', 50, 10.0, true));
assert.throws(() => mol.rdkit_uff_optimize_report_json(JSON.stringify(input), 10001, 10.0, true));
assert.throws(() => mol.rdkit_uff_optimize_report_json(JSON.stringify(input), 50, 0, true));
const xe = wasm.parse_smiles('[Xe]');
assert.throws(() => xe.rdkit_uff_optimize_report_json('[[0,0,0]]', 50, 10.0, true));
xe.free();
mol.free();
console.log('UFF returned-position report WASM: OK');
