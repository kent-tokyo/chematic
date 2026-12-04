import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

const WATER = '3\nwater\nO 0.000 0.000 0.117\nH 0.000 0.757 -0.467\nH 0.000 -0.757 -0.467\n';

test('format hub converts between registered formats', () => {
  const ids = JSON.parse(w.conversion_formats_json()).map((f) => f.id);
  assert.ok(ids.includes('xyz') && ids.includes('orca') && ids.includes('sdf'));
  assert.equal(w.detect_conversion_format('w.xyz', ''), 'xyz');
  assert.equal(w.convert_formats(WATER, 'auto', 'can', 'w.xyz', false, true), 'O\twater\n');
  const [record] = JSON.parse(w.read_structures_json(w.convert_formats(WATER, 'xyz', 'sdf', undefined, false, true), 'sdf', undefined, false));
  assert.deepEqual(record.atomic_numbers, [8, 1, 1]);
  assert.equal(record.smiles, 'O');
  assert.throws(() => w.convert_formats(WATER, 'xyz', 'orca', undefined, false, true));
});
