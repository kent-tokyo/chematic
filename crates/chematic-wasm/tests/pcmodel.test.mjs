import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {readFileSync} from 'node:fs';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('PCModel retains types, connectivity and partial charges', () => {
  const source = readFileSync(new URL('../../chematic-mol/tests/data/pcmodel-openbabel-ethanol.pcm', import.meta.url), 'utf8');
  const doc = JSON.parse(w.parse_pcmodel_json(source));
  assert.equal(doc.atoms.length, 9);
  assert.equal(doc.atoms[0].atom_type, 6);
  assert.deepEqual(JSON.parse(w.parse_pcmodel_json(w.write_pcmodel_json(JSON.stringify(doc)))), doc);
  doc.atoms[0].bonds[0].atom = 99;
  assert.throws(() => w.write_pcmodel_json(JSON.stringify(doc)));
});
