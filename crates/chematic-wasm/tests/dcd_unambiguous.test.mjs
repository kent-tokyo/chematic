import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createRequire} from 'node:module';
const w = createRequire(import.meta.url)(
  process.env.CHEMATIC_WASM_MODULE ?? "../pkg-node/chematic_wasm.js",
);
const fixture = readFileSync(new URL('../../chematic-trajectory/tests/fixtures/chemfiles-charmm-matrix.dcd', import.meta.url));
assert.ok(JSON.parse(w.read_trajectory_json(fixture, 'dcd', 'charmm-matrix')).length);
assert.throws(() => w.read_trajectory_json(fixture, 'dcd', 'unambiguous'), /ambiguous cell convention/);
const reader = new w.TrajectoryChunkReader('dcd', 'unambiguous');
assert.throws(() => reader.push(fixture), /ambiguous cell convention/);
reader.free();
const simple = [{positions:[[0,0,0]], cell:[[30,0,0],[0,31,0],[0,0,32]]}];
const bytes = w.write_trajectory(JSON.stringify(simple), 'dcd');
assert.equal(JSON.parse(w.read_trajectory_json(bytes, 'dcd', 'unambiguous')).length, 1);
console.log('DCD unambiguous cell contract passed');
