import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {readFileSync} from 'node:fs';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('Open Babel CRK 2D and 3D retain atoms and bonds', () => {
  for (const [dim, is3d] of [['2d', false], ['3d', true]]) {
    const source = readFileSync(new URL(`../../chematic-mol/tests/data/crk-openbabel-ethanol-${dim}.xml`, import.meta.url), 'utf8');
    const doc = JSON.parse(w.parse_crk_json(source));
    assert.equal(doc.is_3d, is3d);
    assert.equal(doc.atoms.length, 9);
    assert.equal(doc.bonds.length, 8);
    assert.deepEqual(JSON.parse(w.parse_crk_json(w.write_crk_json(JSON.stringify(doc)))), doc);
  }
});
