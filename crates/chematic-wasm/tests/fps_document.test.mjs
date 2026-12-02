import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createRequire} from 'node:module';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('Open Babel FPS document supports bounded editing', () => {
  const source = readFileSync(new URL('../../chematic-fp/tests/data/openbabel-fp2.fps', import.meta.url), 'utf8');
  const doc = JSON.parse(w.parse_fps_document_json(source));
  assert.equal(doc.header.num_bits, 1021);
  assert.deepEqual(doc.records.map(r => r.id), ['ethanol', 'ethane']);
  doc.records[0].id = 'edited';
  assert.deepEqual(JSON.parse(w.parse_fps_document_json(w.write_fps_document_json(JSON.stringify(doc)))), doc);
  assert.throws(() => w.parse_fps_document_json('#num_bits=9\n00fe\tx\n'));
  doc.records[0].hex = '00';
  assert.throws(() => w.write_fps_document_json(JSON.stringify(doc)));
});
