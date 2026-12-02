import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {readFileSync} from 'node:fs';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('Feature ethanol retains title and coordinates', () => {
  const source = readFileSync(new URL('../../chematic-mol/tests/data/feat-openbabel-ethanol.feat', import.meta.url), 'utf8');
  const doc = JSON.parse(w.parse_feat_json(source));
  assert.equal(doc.title, '702');
  assert.equal(doc.atoms.length, 9);
  assert.deepEqual(JSON.parse(w.parse_feat_json(w.write_feat_json(JSON.stringify(doc)))), doc);
  assert.throws(() => w.parse_feat_json(source + source));
});
