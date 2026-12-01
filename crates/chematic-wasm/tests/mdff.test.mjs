import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {readFileSync} from 'node:fs';

const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

const water = '3\nwater\n0 0 0\n0 0 0\n0 0 0\n2\nO H\n1 2\nCartesian\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n';
const ions = ' ! O  H  \n mass = 15.9994d0 1.00794d0 \n ! O  H  \n qch = 0d0 0d0 \n';

test('MDFF preserves opaque labels and extra numeric columns', () => {
  const source = '1\nexample\n1 0 0\n0 1 0\n0 0 1\n1\nA\n1\nCartesian\nA 1 2 3 4 5 6 7 8 9\n';
  const companion = '! A\nmass = 1.5d0\nqch = -0.2d0\n';
  const record = JSON.parse(w.parse_mdff_labeled_with_ions_json(source, companion));
  assert.deepEqual(record.types, ['A']);
  assert.deepEqual(record.atoms[0].extra_values, [4, 5, 6, 7, 8, 9]);
  const [text, writtenIons] = JSON.parse(w.write_mdff_labeled_with_ions_json(JSON.stringify(record)));
  assert.deepEqual(JSON.parse(w.parse_mdff_labeled_with_ions_json(text, writtenIons)), record);
  assert.throws(() => w.parse_mdff_json(source));
  assert.throws(() => w.parse_mdff_labeled_with_ions_json(source.replace('7 8 9', '7 8'), null));
});

test('MDFF keeps a skew cell, atom type order, and companion data', () => {
  const url = new URL('../../chematic-mol/tests/data/mdff-chematic-skew-fractional.posff', import.meta.url);
  const source = readFileSync(url, 'utf8');
  const record = JSON.parse(w.parse_mdff_with_ions_json(source, '! Si O\nmass = 28.085d0 15.999d0\nqch = 1d0 -0.5d0\n'));
  assert.deepEqual(record.cell, [[4.1, 0, 0], [1.2, 5.3, 0], [0.4, 0.8, 6.7]]);
  assert.deepEqual(record.types, [14, 8]);
  assert.deepEqual(record.atoms.map(a => a.type_index), [0, 1, 1]);
  const [text, companion] = JSON.parse(w.write_mdff_with_ions_json(JSON.stringify(record)));
  assert.deepEqual(JSON.parse(w.parse_mdff_with_ions_json(text, companion)), record);
});

test('Jaguar input retains charge, multiplicity and atom labels', () => {
  const source = 'oxygen anion\n&gen\niunit=1 molchg=-1 multip=2\n&\n&zmat\nO9 1 2 3\n&\n';
  const record = JSON.parse(w.parse_jaguar_input_json(source));
  assert.equal(record.charge, -1);
  assert.equal(record.multiplicity, 2);
  assert.deepEqual(record.atom_labels, ['O9']);
  assert.deepEqual(JSON.parse(w.parse_jaguar_input_json(w.write_jaguar_input_json(JSON.stringify(record)))), record);
  assert.throws(() => w.parse_jaguar_input_json(source.replace('iunit=1', 'iunit=0')));
});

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
