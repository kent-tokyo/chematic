import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';

const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

const frames = [0, 1].map((k) => ({
  positions: Array.from({length: 12}, (_, i) => [i * 1.5 + k, 0.25 * i, -1.0]),
  velocities: Array.from({length: 12}, () => [0.5, -0.25, 1.0]),
  forces: Array.from({length: 12}, () => [10.0, -20.0, 0.5]),
  cell: [[20, 0, 0], [0, 21, 0], [0, 0, 22]],
  time_ps: 2 * k,
  step: 1000 * k,
}));

const close = (a, b, tol) => a.flat(2).forEach((v, i) => assert.ok(Math.abs(v - b.flat(2)[i]) <= tol));

test('TRR keeps positions, velocities, forces, cell, step and time', () => {
  const back = JSON.parse(w.read_trajectory_json(w.write_trajectory(JSON.stringify(frames), 'trr'), 'trr', 'cosines'));
  assert.equal(back.length, 2);
  for (const [a, b] of frames.map((f, i) => [f, back[i]])) {
    for (const key of ['positions', 'velocities', 'forces', 'cell']) close(a[key], b[key], 1e-5);
    assert.equal(b.step, a.step);
    assert.equal(b.time_ps, a.time_ps);
  }
});

test('TRR source loss report includes lambda for every frame', () => {
  const bytes = w.write_trajectory(JSON.stringify(frames), 'trr');
  const result = JSON.parse(w.read_trajectory_with_source_losses_json(bytes, 'auto', 'cosines'));
  assert.equal(result.frames.length, 2);
  assert.deepEqual(result.losses, [[0, 'lambda'], [1, 'lambda']]);
  assert.equal(result.frames[1].step, 1000);
  assert.throws(() => w.read_trajectory_with_source_losses_json(bytes.slice(0, -1), 'trr', 'cosines'));
  assert.throws(() => w.read_trajectory_with_source_losses_json(bytes, 'auto', 'invalid'));
  const plain = frames.map(({velocities, forces, ...rest}) => rest);
  const xtc = w.write_trajectory(JSON.stringify(plain), 'xtc');
  assert.deepEqual(JSON.parse(w.read_trajectory_with_source_losses_json(xtc, 'xtc', 'cosines')).losses, []);
});

test('XTC and DCD keep positions and cell, refuse forces', () => {
  const plain = frames.map(({velocities, forces, ...rest}) => rest);
  for (const [fmt, tol] of [['xtc', 0.006], ['dcd', 1e-5]]) {
    const back = JSON.parse(w.read_trajectory_json(w.write_trajectory(JSON.stringify(plain), fmt), fmt, 'cosines'));
    close(plain[1].positions, back[1].positions, tol);
    close(plain[1].cell, back[1].cell, 1e-5);
    assert.throws(() => w.write_trajectory(JSON.stringify(frames), fmt));
  }
  assert.throws(() => w.read_trajectory_json(new Uint8Array([1, 2, 3]), 'pdb', 'cosines'));
  assert.throws(() => w.read_trajectory_json(new Uint8Array([1, 2, 3]), 'dcd', 'radians'));
});

test('DCD refuses a rotated cell; XTC and TRR keep it', () => {
  const rotated = [{
    positions: [[0, 0, 0], [0, 8, 0]],
    cell: [[0, 10, 0], [-20, 0, 0], [0, 0, 30]],
    step: 0,
    time_ps: 0,
  }];
  assert.throws(() => w.write_trajectory(JSON.stringify(rotated), 'dcd'), /standard orientation/);
  for (const fmt of ['xtc', 'trr']) {
    const back = JSON.parse(w.read_trajectory_json(w.write_trajectory(JSON.stringify(rotated), fmt), fmt, 'cosines'));
    close(rotated[0].cell, back[0].cell, 1e-4);
  }
});
