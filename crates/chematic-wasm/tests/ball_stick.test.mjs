import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {readFileSync} from 'node:fs';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('Open Babel Ball and Stick retains atoms and neighbor lists', () => {
  const source = readFileSync(new URL('../../chematic-mol/tests/data/ball-stick-openbabel-ethanol.bs', import.meta.url), 'utf8');
  const doc = JSON.parse(w.parse_ball_stick_json(source));
  assert.equal(doc.atoms.length, 9);
  assert.deepEqual(doc.atoms[0].neighbors, [2, 9]);
  assert.deepEqual(JSON.parse(w.parse_ball_stick_json(w.write_ball_stick_json(JSON.stringify(doc)))), doc);
});
