import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';

const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');
const frame = title => `${title}\n2\n` +
  '    1SOL     OW    1   0.100   0.200   0.300  0.1000 -0.2000  0.3000\n' +
  '    1SOL    HW1    2   0.400   0.500   0.600  0.4000 -0.5000  0.6000\n' +
  '2.0 2.2 3.0 0.1 0.0 0.0 0.2 0.0 0.0\n';

test('GRO trajectory records preserve frames, labels, velocity and cell', () => {
  const records = JSON.parse(w.read_gro_trajectory_json(frame('first') + frame('second')));
  assert.equal(records.length, 2);
  assert.equal(records[1].source_text, frame('second'));
  assert.deepEqual(records[0].frame.positions[0], [1, 2, 3]);
  assert.deepEqual(records[0].frame.velocities[0], [1, -2, 3]);
  records[1].frame.positions[0][0] = -1.25;
  const out = JSON.parse(w.read_gro_trajectory_json(w.write_gro_trajectory(JSON.stringify(records), 3)));
  assert.equal(out[1].frame.positions[0][0], -1.25);
  assert.deepEqual(out[1].frame.cell[0], [20, 1, 0]);
  assert(out[1].source_text.startsWith('second\n'));
});

test('GRO writer rejects unrepresentable data and changing identities', () => {
  const records = JSON.parse(w.read_gro_trajectory_json(frame('first') + frame('second')));
  const invalid = structuredClone(records);
  invalid[0].frame.step = 1;
  assert.throws(() => w.write_gro_trajectory(JSON.stringify(invalid), 3), /not encoded/);
  delete invalid[0].frame.step;
  invalid[0].frame.unrecognized = 1;
  assert.throws(() => w.write_gro_trajectory(JSON.stringify(invalid), 3), /unknown field/);
  records[1].source_text = records[1].source_text.replace('  HW1', '  HW2');
  assert.throws(() => w.write_gro_trajectory(JSON.stringify(records), 3), /IdentityChanged/);
  assert.throws(() => w.write_gro_trajectory('[]', 3), /frame count/);
});
