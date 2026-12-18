import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {readFileSync} from 'node:fs';

const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');
const matrix = [[1, 2, 3], [4, 5, 6], [7, 8, 9]];
const frames = [
  {positions: [[1, 2, 3]], velocities: [[0.5, -1, 2]], forces: [[3, 4, 5]],
    cell: matrix, virial: matrix, pressure: matrix, step: 3, time_ps: 1.25, lambda: 0.5, precision: 'single'},
  {positions: null, velocities: [[1, 2, 3]], forces: null, cell: null, virial: matrix,
    pressure: null, step: 4, time_ps: 2.5, lambda: 0.25, precision: 'double'},
];

test('native TRR preserves fields and per-frame precision', () => {
  const result = JSON.parse(w.read_trr_native_json(w.write_trr_native(JSON.stringify(frames))));
  for (const [index, actual] of result.entries()) {
    const expected = frames[index];
    for (const key of ['step', 'time_ps', 'lambda', 'precision']) assert.equal(actual[key], expected[key]);
    for (const key of ['positions', 'velocities', 'forces', 'cell', 'virial', 'pressure']) {
      if (expected[key] === null) assert.equal(actual[key], null);
      else actual[key].flat().forEach((value, i) => assert.ok(Math.abs(value - expected[key].flat()[i]) < 1e-5));
    }
  }
  assert.throws(() => w.write_trr_native('[]'), /no frames/);
  assert.throws(() => w.write_trr_native(JSON.stringify([{...frames[0], precision: 'half'}])));
  assert.throws(() => w.write_trr_native(JSON.stringify([{...frames[0], extra: 1}])));
  assert.throws(() => w.read_trr_native_json(new Uint8Array([1, 2, 3])));
});

test('native TRR reads independent MDAnalysis fixture', () => {
  const fixture = readFileSync(new URL('../../chematic-trajectory/tests/fixtures/mda-3frames.trr', import.meta.url));
  const native = JSON.parse(w.read_trr_native_json(fixture));
  const common = JSON.parse(w.read_trajectory_json(fixture, 'trr', 'cosines'));
  assert.equal(native.length, 3);
  assert.deepEqual(native.map(f => f.positions), common.map(f => f.positions));
  assert.deepEqual(JSON.parse(w.read_trr_native_json(w.write_trr_native(JSON.stringify(native)))), native);
});
