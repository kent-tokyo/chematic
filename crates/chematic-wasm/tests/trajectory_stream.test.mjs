import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';

const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

const frames = [0, 1, 2].map((k) => ({
  positions: Array.from({length: 12}, (_, i) => [i * 1.5 + k, 0.25 * i, -1.0]),
  velocities: Array.from({length: 12}, () => [0.5, -0.25, 1.0 + k]),
  forces: Array.from({length: 12}, () => [10.0, -20.0, 0.5]),
  cell: [[20, 0, 0], [0, 21, 0], [0, 0, 22]],
  time_ps: 2 * k,
  step: 1000 * k,
}));
const plain = frames.map(({velocities, forces, ...rest}) => rest);

function stream(bytes, fmt, size) {
  const r = new w.TrajectoryChunkReader(fmt, 'cosines');
  const out = [];
  const drain = () => { for (let f = r.next_frame(); f; f = r.next_frame()) out.push(f); };
  for (let i = 0; i < bytes.length; i += size) { r.push(bytes.subarray(i, i + size)); drain(); }
  r.finish();
  drain();
  return {r, out};
}

test('chunked frames equal whole-file reading for every chunk size', () => {
  for (const [fmt, src] of [['xtc', plain], ['trr', frames], ['dcd', plain]]) {
    const bytes = w.write_trajectory(JSON.stringify(src), fmt);
    const whole = JSON.parse(w.read_trajectory_json(bytes, fmt, 'cosines'));
    for (const size of [1, 13, 1 << 16]) {
      const {r, out} = stream(bytes, fmt, size);
      assert.equal(out.length, whole.length);
      assert.equal(r.frames_read, whole.length);
      out.forEach((f, i) => {
        assert.equal(f.atom_count, 12);
        assert.deepEqual(Array.from(f.positions()), whole[i].positions.flat());
        assert.deepEqual(Array.from(f.cell()), whole[i].cell.flat());
        assert.equal(f.step ?? null, whole[i].step);
        assert.equal(f.time_ps ?? null, whole[i].time_ps);
        if (fmt === 'trr') {
          assert.deepEqual(Array.from(f.velocities()), whole[i].velocities.flat());
          assert.deepEqual(Array.from(f.forces()), whole[i].forces.flat());
        } else {
          assert.equal(f.velocities(), undefined);
          assert.equal(f.forces(), undefined);
        }
        // Random access from the recorded span.
        const one = w.read_trajectory_frame(bytes.subarray(f.offset, f.offset + f.byte_length), fmt,
          r.dcd_header(), 'cosines');
        assert.deepEqual(Array.from(one.positions()), whole[i].positions.flat());
      });
      assert.equal(r.dcd_header() === undefined, fmt !== 'dcd');
    }
  }
});

test('truncated input and bad arguments are refused', () => {
  const bytes = w.write_trajectory(JSON.stringify(plain), 'xtc');
  const r = new w.TrajectoryChunkReader('xtc', 'cosines');
  assert.equal(r.push(bytes.subarray(0, bytes.length - 2)), 2);
  assert.throws(() => r.finish(), /ends inside a frame/);
  assert.throws(() => new w.TrajectoryChunkReader('pdb', 'cosines'));
  assert.throws(() => new w.TrajectoryChunkReader('dcd', 'radians'));
  for (const angles of ['degrees', 'charmm-matrix', 'auto']) new w.TrajectoryChunkReader('dcd', angles).free();
  assert.throws(() => w.read_trajectory_frame(bytes, 'xtc', undefined, 'cosines'), /exactly one frame/);
});

test('atom selections project streamed frames in the requested order', () => {
  const bytes = w.write_trajectory(JSON.stringify(frames), 'trr');
  const {r, out} = stream(bytes, 'trr', 67);
  const selection = new w.TrajectoryAtomSelection(12, new Uint32Array([9, 0, 4]));
  const wrongCount = new w.TrajectoryAtomSelection(11, new Uint32Array([0]));
  assert.throws(() => wrongCount.project(out[0]), /AtomCountMismatch/);
  wrongCount.free();
  for (const [i, source] of out.entries()) {
    const projected = selection.project(source);
    assert.equal(projected.atom_count, 3);
    const pick = data => [9, 0, 4].flatMap(index => Array.from(data).slice(index * 3, index * 3 + 3));
    assert.deepEqual(Array.from(projected.positions()), pick(source.positions()));
    assert.deepEqual(Array.from(projected.velocities()), pick(source.velocities()));
    assert.deepEqual(Array.from(projected.forces()), pick(source.forces()));
    assert.deepEqual(Array.from(projected.cell()), Array.from(source.cell()));
    assert.equal(projected.step, source.step);
    assert.equal(projected.time_ps, source.time_ps);
    assert.equal(projected.offset, source.offset);
    assert.equal(projected.byte_length, source.byte_length);
    assert.equal(projected.step, 1000 * i);
    projected.free(); source.free();
  }
  assert.throws(() => new w.TrajectoryAtomSelection(12, new Uint32Array([])), /EmptySelection/);
  assert.throws(() => new w.TrajectoryAtomSelection(12, new Uint32Array([1, 1])), /InvalidSelection/);
  assert.throws(() => new w.TrajectoryAtomSelection(12, new Uint32Array([12])), /InvalidSelection/);
  assert.throws(() => new w.TrajectoryAtomSelection(2000001, new Uint32Array([0])), /atom limit/);
  selection.free(); r.free();
});
