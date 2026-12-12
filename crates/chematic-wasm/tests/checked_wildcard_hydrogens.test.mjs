import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));
for (const smiles of ['[*H14]C', '[13*H14-]C', 'C[*H14]']) {
  const strict = JSON.parse(wasm.convert_checked_json(smiles, 'smiles', 'sdf', 'strict', undefined, false, true));
  assert.equal(strict.accepted, 0);
  assert.equal(strict.rejected, 1);
  assert.equal(strict.records[0].diff.aspects.find(a => a.aspect === 'hydrogens').status, 'changed');
  const report = JSON.parse(wasm.convert_checked_json(smiles, 'smiles', 'sdf', 'report_only', undefined, false, true));
  assert.equal(report.accepted, 1);
  assert.equal(report.records[0].diff.aspects.find(a => a.aspect === 'hydrogens').status, 'changed');
}
console.log('Checked wildcard hydrogen loss is reported');
