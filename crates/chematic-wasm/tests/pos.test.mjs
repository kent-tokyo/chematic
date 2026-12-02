import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createRequire} from 'node:module';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('POS reads basis coordinates and primitive vectors', () => {
  const source = readFileSync(new URL('../../chematic-mol/tests/data/pos-synthetic-crystal.pos', import.meta.url), 'utf8');
  const record = JSON.parse(w.parse_pos_json(source));
  assert.equal(record.title, 'Synthetic example #221');
  assert.deepEqual(record.primitive_vectors[1], [0, 4, 0]);
  assert.deepEqual(record.atoms[1], {atomic_number: 8, fractional: [0.25, 0.25, 0.25], cartesian: [1, 1, 1]});
  assert.equal(record.source_text, source);
  assert.throws(() => w.parse_pos_json(source.replace('1.0 1.0 1.0', 'NaN 1.0 1.0')));
});
