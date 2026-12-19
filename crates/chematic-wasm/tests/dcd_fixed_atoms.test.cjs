const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const wasm = require(path.resolve(process.argv[2], 'chematic_wasm.js'));
const root = path.resolve(__dirname, '../../chematic-trajectory/tests/fixtures');
const expected = JSON.parse(fs.readFileSync(path.join(root, 'chemfiles-fixed-atoms.json'))).positions_angstrom;
for (const name of ['chemfiles-fixed-atoms.dcd', 'chemfiles-fixed-atoms-64-le.dcd', 'chemfiles-fixed-atoms-64-be.dcd']) {
  const bytes = fs.readFileSync(path.join(root, name));
  const whole = JSON.parse(wasm.read_trajectory_json(bytes, 'auto', 'cosines'));
  const reader = new wasm.TrajectoryChunkReader('dcd', 'cosines');
  const frames = [];
  for (let i = 0; i < bytes.length; i += 7) {
    reader.push(bytes.subarray(i, i + 7));
    for (let f = reader.next_frame(); f; f = reader.next_frame()) frames.push(f);
  }
  reader.finish();
  for (let f = reader.next_frame(); f; f = reader.next_frame()) frames.push(f);
  assert.equal(whole.length, 10);
  assert.equal(frames.length, 10);
  for (let i = 0; i < 10; i++) {
    assert.deepEqual(whole[i].positions, expected[i]);
    assert.deepEqual(Array.from(frames[i].positions()), expected[i].flat());
  }
  const f = frames[9];
  const part = bytes.subarray(f.offset, f.offset + f.byte_length);
  const reconstructed = wasm.read_fixed_dcd_frame(part, reader.dcd_header(), frames[0].positions(), 'cosines');
  assert.deepEqual(Array.from(reconstructed.positions()), expected[9].flat());
  assert.throws(() => wasm.read_fixed_dcd_frame(part, reader.dcd_header(), new Float64Array([1,2]), 'cosines'));
  reconstructed.free();
  frames.forEach(frame => frame.free());
  reader.free();
}
