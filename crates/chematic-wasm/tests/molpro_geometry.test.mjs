import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';

const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('Molpro geometry declares XYZ and angstroms with ordered atoms', () => {
  const atoms = [{atomic_number: 8, position: [0, 0, 0]}, {atomic_number: 1, position: [0.96, 0, 0]}];
  assert.equal(w.molpro_geometry_from_json(JSON.stringify(atoms)), 'geomtyp=xyz\nangstrom\ngeometry={\n2\nCartesian geometry\nO 0 0 0\nH 0.96 0 0\n}\n');
  assert.throws(() => w.molpro_geometry_from_json(JSON.stringify([{...atoms[0], charge: 1}])));
  assert.throws(() => w.molpro_geometry_from_json('[]'));
});
