import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {readFileSync} from 'node:fs';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('CML Reaction rejects duplicate molecule IDs', () => {
  const source = '<cml><moleculeList><molecule id="m1"><atomArray><atom id="a1" elementType="C"/></atomArray></molecule><molecule id="m1"><atomArray><atom id="a2" elementType="O"/></atomArray></molecule></moleculeList><reaction><reactantList><reactant><molecule ref="m1"/></reactant></reactantList></reaction></cml>';
  assert.throws(() => w.parse_cml_reaction_json(source), /duplicate molecule id/);
  assert.throws(() => w.parse_cml_reaction_geometry_json(source), /duplicate molecule id/);
});

test('CML Reaction requires element and exactly two bond references', () => {
  const source = '<reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/><atom id="a2" elementType="O"/><atom id="a3" elementType="N"/></atomArray><bondArray><bond atomRefs2="a1 a2"/></bondArray></molecule></reactant></reactantList></reaction>';
  for (const invalid of [source.replace(' elementType="C"', ''), source.replace('a1 a2"', 'a1 a2 a3"')]) {
    assert.throws(() => w.parse_cml_reaction_json(invalid));
    assert.throws(() => w.parse_cml_reaction_geometry_json(invalid));
  }
});

test('CML Reaction and RXN exchange requires explicit origin normalization', () => {
  const source = '<reaction><reactantList><reactant><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactant></reactantList><productList><product><molecule><atomArray><atom id="b1" elementType="O"/></atomArray></molecule></product></productList></reaction>';
  const original = JSON.parse(w.parse_cml_reaction_json(source));
  const rich = JSON.parse(JSON.stringify(original));
  rich.steps[0].conditions = [{key: 'temperature', value: '300 K'}];
  assert.throws(() => w.rxn_document_to_rxn(JSON.stringify(rich)));
  const rxn = w.rxn_document_to_rxn(JSON.stringify(original));
  const document = JSON.parse(w.rxn_document_from_rxn(rxn));
  assert.throws(() => w.write_cml_reaction_json(JSON.stringify(document)));
  document.steps[0].origin = 'authored';
  for (const component of document.steps[0].components) component.origin = 'authored';
  const result = JSON.parse(w.parse_cml_reaction_json(w.write_cml_reaction_json(JSON.stringify(document))));
  assert.deepEqual(result.steps[0].components.map(c => [c.role, c.smiles]), [['reactant', '[CH4]'], ['product', '[OH2]']]);
});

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

test('CML Reaction geometry accepts Open Babel CML molecule fixtures', () => {
  const root = new URL('../../chematic-mol/tests/data/', import.meta.url);
  for (const cid of [702, 2519]) {
    const cml = readFileSync(new URL(`cml-reaction-openbabel-cid${cid}.xml`, root), 'utf8');
    const source = readFileSync(new URL(`pubchem-cid${cid}-3d.json`, root), 'utf8');
    const pubchem = JSON.parse(w.parse_pubchem_json_json(source))[0];
    const doc = JSON.parse(w.parse_cml_reaction_geometry_json(cml));
    const positions = a => a.map(p => p.join(',')).sort();
    assert.deepEqual(positions(doc.geometries[0].coordinates_3d), positions(pubchem.conformers[0].positions));
    const reread = JSON.parse(w.parse_cml_reaction_geometry_json(w.write_cml_reaction_geometry_json(JSON.stringify(doc))));
    assert.deepEqual(reread.geometries, doc.geometries);
  }
});

test('CML Reaction accepts mechanism and direct molecule components', () => {
  const source = '<mechanism><moleculeList><molecule id="m1"><atomArray><atom id="a1" elementType="C" x3="1" y3="2" z3="3"/></atomArray></molecule></moleculeList><reactionList><reaction><reactantList><molecule ref="m1"/></reactantList><productList><molecule ref="m1"/></productList></reaction></reactionList></mechanism>';
  const doc = JSON.parse(w.parse_cml_reaction_geometry_json(source));
  assert.equal(doc.reaction.steps[0].components.length, 2);
  assert.deepEqual(doc.geometries.map(g => g.coordinates_3d), [[[1, 2, 3]], [[1, 2, 3]]]);
  assert.throws(() => w.parse_cml_reaction_geometry_json(source.replace('ref="m1"', 'ref="missing"')));
  const root = new URL('../../chematic-mol/tests/data/', import.meta.url);
  assert.throws(() => w.parse_cml_reaction_json(readFileSync(new URL('cml-reaction-openbabel-empty-molecule-list.xml', root), 'utf8')));
});

test('CML Reaction document keeps reaction id and title', () => {
  const source = '<reaction id="r-42" title="a &amp; b&#10;next"><reactantList><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactantList></reaction>';
  const doc = JSON.parse(w.parse_cml_reaction_geometry_json(source));
  assert.equal(doc.reaction_id, 'r-42');
  assert.equal(doc.reaction_title, 'a & b\nnext');
  const reread = JSON.parse(w.parse_cml_reaction_geometry_json(w.write_cml_reaction_geometry_json(JSON.stringify(doc))));
  assert.equal(reread.reaction_id, doc.reaction_id);
  assert.equal(reread.reaction_title, doc.reaction_title);
  assert.throws(() => w.parse_cml_reaction_json(source));
  doc.reaction_title = 'invalid\u0001';
  assert.throws(() => w.write_cml_reaction_geometry_json(JSON.stringify(doc)));
});

test('CML Reaction document preserves named text conditions', () => {
  const source = '<reaction><reactantList><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactantList><conditionList><scalar title="temperature">25 &amp; 30 °C</scalar></conditionList></reaction>';
  const doc = JSON.parse(w.parse_cml_reaction_geometry_json(source));
  assert.deepEqual(doc.reaction.steps[0].conditions, [{key: 'temperature', value: '25 & 30 °C'}]);
  const output = w.write_cml_reaction_geometry_json(JSON.stringify(doc));
  assert.deepEqual(JSON.parse(w.parse_cml_reaction_geometry_json(output)).reaction.steps[0].conditions, doc.reaction.steps[0].conditions);
  assert.throws(() => w.parse_cml_reaction_geometry_json(source.replace('title="temperature"', 'title="temperature" units="K"')));
  assert.throws(() => w.write_cml_reaction_json(JSON.stringify(doc.reaction)));
});

test('CML Reaction preserves qualified condition units and types', () => {
  const source = '<reaction xmlns:u="urn:units" xmlns:d="urn:conditions" xmlns:t="http://www.w3.org/2001/XMLSchema"><reactantList><molecule><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactantList><conditionList><scalar dictRef="d:temperature" units="u:kelvin" dataType="t:double">298.15</scalar></conditionList></reaction>';
  const doc = JSON.parse(w.parse_cml_reaction_geometry_json(source));
  assert.equal(doc.reaction.steps[0].conditions[0].key, '{urn:conditions}temperature');
  assert.deepEqual(doc.condition_metadata[0].units, {namespace_uri: 'urn:units', local_name: 'kelvin'});
  const reread = JSON.parse(w.parse_cml_reaction_geometry_json(w.write_cml_reaction_geometry_json(JSON.stringify(doc))));
  assert.deepEqual(reread.condition_metadata, doc.condition_metadata);
  assert.deepEqual(reread.reaction.steps[0].conditions, doc.reaction.steps[0].conditions);
  assert.throws(() => w.parse_cml_reaction_geometry_json(source.replace('u:kelvin', 'missing:kelvin')));
  doc.condition_metadata[0].units.local_name = 'invalid:name';
  assert.throws(() => w.write_cml_reaction_geometry_json(JSON.stringify(doc)));
});

test('CML Reaction writes direct molecules for Indigo-style layout', () => {
  const root = new URL('../../chematic-mol/tests/data/', import.meta.url);
  const source = readFileSync(new URL('cml-reaction-indigo-ethanol.xml', root), 'utf8');
  const doc = JSON.parse(w.parse_cml_reaction_json(source));
  const output = w.write_cml_reaction_direct_json(JSON.stringify(doc));
  assert.ok(!output.includes('<reactionList>'));
  assert.equal(JSON.parse(w.parse_cml_reaction_json(output)).steps[0].components.length, 3);
  doc.steps[0].components[0].coefficient = 2;
  assert.throws(() => w.write_cml_reaction_direct_json(JSON.stringify(doc)));
});

test('CML Reaction retains Indigo spectator role', () => {
  const source = readFileSync(new URL('../../chematic-mol/tests/data/cml-reaction-indigo-agent.xml', import.meta.url), 'utf8');
  const doc = JSON.parse(w.parse_cml_reaction_geometry_json(source));
  assert.deepEqual(doc.spectator_component_ids, ['agent-1']);
  const result = JSON.parse(w.parse_cml_reaction_geometry_json(w.write_cml_reaction_geometry_json(JSON.stringify(doc))));
  assert.deepEqual(result.spectator_component_ids, ['agent-1']);
  assert.throws(() => w.parse_cml_reaction_json(source));
});


test('CML Reaction direct output keeps spectator and rejects ambiguous agents', () => {
  const source = readFileSync(new URL('../../chematic-mol/tests/data/cml-reaction-indigo-agent.xml', import.meta.url), 'utf8');
  const doc = JSON.parse(w.parse_cml_reaction_geometry_json(source));
  const output = w.write_cml_reaction_geometry_direct_json(JSON.stringify(doc));
  assert.deepEqual(JSON.parse(w.parse_cml_reaction_geometry_json(output)).spectator_component_ids, ['agent-1']);
  doc.spectator_component_ids = [];
  assert.throws(() => w.write_cml_reaction_geometry_direct_json(JSON.stringify(doc)));
});
