import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {readFileSync} from 'node:fs';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('Cacao DIST retains cell and ethanol atoms', () => {
  const source = readFileSync(new URL('../../chematic-mol/tests/data/cacao-openbabel-ethanol.caccrt', import.meta.url), 'utf8');
  const doc = JSON.parse(w.parse_cacao_json(source));
  assert.deepEqual(doc.cell, [1, 1, 1, 90, 90, 90]);
  assert.equal(doc.atoms.length, 9);
  assert.deepEqual(JSON.parse(w.parse_cacao_json(w.write_cacao_json(JSON.stringify(doc)))), doc);
  assert.throws(() => w.parse_cacao_json(source.replace('DIST', 'FRACTIONAL')));
});
