import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {readFileSync} from 'node:fs';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('PubChem XML retains source and projects molecular structure', () => {
  const source = readFileSync(new URL('../../chematic-mol/tests/data/pubchem-cid702-3d.xml', import.meta.url), 'utf8');
  const doc = JSON.parse(w.parse_pubchem_xml_json(source));
  assert.equal(doc.source_xml, source);
  assert.equal(doc.compounds[0].cid, 702);
  assert.equal(doc.compounds[0].atoms.length, 9);
  assert.equal(doc.compounds[0].bonds.length, 8);
  assert.equal(doc.compounds[0].conformers[0].positions.length, 9);
});
