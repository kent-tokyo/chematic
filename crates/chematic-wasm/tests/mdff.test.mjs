import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';

const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

const water = '3\nwater\n0 0 0\n0 0 0\n0 0 0\n2\nO H\n1 2\nCartesian\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n';
const ions = ' ! O  H  \n mass = 15.9994d0 1.00794d0 \n ! O  H  \n qch = 0d0 0d0 \n';

test('MDFF preserves Open Babel IONS.POT masses and charges', () => {
  const record = JSON.parse(w.parse_mdff_with_ions_json(water, ions));
  assert.deepEqual(record.masses, [15.9994, 1.00794]);
  assert.deepEqual(record.charges, [0, 0]);
  const [geometry, companion] = JSON.parse(w.write_mdff_with_ions_json(JSON.stringify(record)));
  assert.deepEqual(JSON.parse(w.parse_mdff_with_ions_json(geometry, companion)), record);
});

test('MDFF enforces the same WASM atom limit with or without IONS.POT', () => {
  const tooMany = '10001\ntest\n1 0 0\n0 1 0\n0 0 1\n1\nH\n10001\nCartesian\n' + 'H 0 0 0\n'.repeat(10001);
  assert.throws(() => w.parse_mdff_json(tooMany), /MDFF atom limit exceeded/);
  assert.throws(() => w.parse_mdff_with_ions_json(tooMany, null), /MDFF atom limit exceeded/);
  assert.throws(() => w.parse_mdff_with_ions_json(tooMany, '! H\nmass = 1d0\n'), /MDFF atom limit exceeded/);
});

test('MDFF reads unlabeled charges in POSFF type order', () => {
  const record = JSON.parse(w.parse_mdff_with_ions_json(water, 'qch = -0.8d0 0.4d0'));
  assert.deepEqual(record.types, [8, 1]);
  assert.deepEqual(record.charges, [-0.8, 0.4]);
  const [geometry, companion] = JSON.parse(w.write_mdff_with_ions_json(JSON.stringify(record)));
  assert.deepEqual(JSON.parse(w.parse_mdff_with_ions_json(geometry, companion)), record);
  assert.throws(() => w.parse_mdff_with_ions_json(water, 'qch = -0.8d0'));
});
