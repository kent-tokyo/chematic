import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {readFileSync} from 'node:fs';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');
test('PQS Open Babel water roundtrips', () => {
  const source = readFileSync(new URL('../../chematic-mol/tests/data/pqs-openbabel-water.pqs', import.meta.url), 'utf8');
  const doc = JSON.parse(w.parse_pqs_json(source));
  assert.deepEqual(doc.atoms.map(a => a.atomic_number), [8, 1, 1]);
  assert.deepEqual(JSON.parse(w.parse_pqs_json(w.write_pqs_json(JSON.stringify(doc)))), doc);
  assert.throws(() => w.parse_pqs_json(source.replace('GEOM=PQS', 'GEOM=PQS BOHR')));
});
