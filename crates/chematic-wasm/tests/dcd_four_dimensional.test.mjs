import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
const w = createRequire(import.meta.url)(
  process.env.CHEMATIC_WASM_MODULE ?? "../pkg-node/chematic_wasm.js",
);
const dir = new URL('../../chematic-trajectory/tests/fixtures/', import.meta.url);
const ref = JSON.parse(readFileSync(new URL('chemfiles-4d-dynamic.json', dir)));
for (const file of ['chemfiles-4d-dynamic.dcd', 'chemfiles-4d-dynamic-64-le.dcd', 'chemfiles-4d-dynamic-64-be.dcd']) {
  const bytes = readFileSync(new URL(file, dir));
  const frames = JSON.parse(w.read_dcd_four_dimensional_json(bytes, 'cosines'));
  assert.equal(frames.length, 5);
  frames.forEach((frame, i) => {
    assert.deepEqual(frame.positions, ref.positions[i]);
    assert.deepEqual(frame.fourth, ref.fourth[i]);
  });
  assert.throws(() => w.read_dcd_four_dimensional_json(bytes.subarray(0, -1), 'cosines'), /Truncated/);
}
const ordinary = readFileSync(new URL('chemfiles-fixed-atoms.dcd', dir));
assert.throws(() => w.read_dcd_four_dimensional_json(ordinary, 'cosines'), /missing fourth coordinate flag/);
console.log('4D DCD WASM binding passed');
