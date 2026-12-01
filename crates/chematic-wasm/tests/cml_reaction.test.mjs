import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('CML Reaction direct references retain exact integer counts', () => {
  const source = '<cml><moleculeList><molecule id="m1"><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></moleculeList><reactionList><reaction><reactantList><reactant ref="m1" count="0.2e1"/></reactantList><productList><product ref="m1"/></productList></reaction></reactionList></cml>';
  const record = JSON.parse(w.parse_cml_reaction_json(source));
  assert.deepEqual(record.steps[0].components.map(c => c.coefficient), [2, 1]);
  const output = w.write_cml_reaction_json(JSON.stringify(record));
  assert.deepEqual(JSON.parse(w.parse_cml_reaction_json(output)).steps[0].components.map(c => c.coefficient), [2, 1]);
  assert.throws(() => w.parse_cml_reaction_json(source.replace('0.2e1', '2.0000000000000001')));
  assert.throws(() => w.parse_cml_reaction_json(source.replace('ref="m1" count', 'ref="missing" count')));
});

test('CML Reaction geometry retains per-component 2D and 3D coordinates', () => {
  const source = '<reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C" x2="1" y2="2" x3="3" y3="4" z3="5"/></atomArray></molecule></reactant></reactantList></reaction>';
  const record = JSON.parse(w.parse_cml_reaction_geometry_json(source));
  assert.deepEqual(record.geometries[0], {component_id: 'reactant-1', coordinates_2d: [[1, 2]], coordinates_3d: [[3, 4, 5]]});
  const roundtrip = JSON.parse(w.parse_cml_reaction_geometry_json(w.write_cml_reaction_geometry_json(JSON.stringify(record))));
  assert.deepEqual(roundtrip.geometries, record.geometries);
  assert.throws(() => w.parse_cml_reaction_json(source));
  assert.throws(() => w.parse_cml_reaction_geometry_json(source.replace(' z3="5"', '')));
  record.geometries[0].coordinates_3d.push([1, 2, 3]);
  assert.throws(() => w.write_cml_reaction_geometry_json(JSON.stringify(record)));
});
