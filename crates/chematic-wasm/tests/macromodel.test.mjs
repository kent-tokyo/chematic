import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {readFileSync} from 'node:fs';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('MacroModel keeps atom types, connections, coordinates and charges', () => {
  const source = readFileSync(new URL('../../chematic-mol/tests/data/macromodel-openbabel-ethanol.mmd', import.meta.url), 'utf8');
  const doc = JSON.parse(w.parse_macromodel_json(source));
  assert.equal(doc.atoms.length, 9);
  assert.equal(doc.atoms[0].atom_type, 16);
  assert.deepEqual(JSON.parse(w.parse_macromodel_json(w.write_macromodel_json(JSON.stringify(doc)))), doc);
  doc.atoms[0].connections[0].atom = 10;
  assert.throws(() => w.write_macromodel_json(JSON.stringify(doc)));
});
