import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

const WATER = '3\nwater\nO 0.000 0.000 0.117\nH 0.000 0.757 -0.467\nH 0.000 -0.757 -0.467\n';

test('format hub converts between registered formats', () => {
  const ids = JSON.parse(w.conversion_formats_json()).map((f) => f.id);
  assert.ok(ids.includes('xyz') && ids.includes('orca') && ids.includes('sdf'));
  assert.equal(w.detect_conversion_format('w.xyz', ''), 'xyz');
  assert.equal(w.convert_formats(WATER, 'auto', 'can', 'w.xyz', false, true), 'O\twater\n');
  const [record] = JSON.parse(w.read_structures_json(w.convert_formats(WATER, 'xyz', 'sdf', undefined, false, true), 'sdf', undefined, false));
  assert.deepEqual(record.atomic_numbers, [8, 1, 1]);
  assert.equal(record.smiles, 'O');
  assert.throws(() => w.convert_formats(WATER, 'xyz', 'orca', undefined, false, true));
});

test('format hub allows an explicit finite bond tolerance', () => {
  const xyz = '2\nborderline\nC 0 0 0\nC 1.90 0 0\n';
  const sdf = (tol, perceive = true) => w.convert_formats_with_tolerance(xyz, 'xyz', 'sdf', undefined, false, perceive, tol);
  const nBonds = (text) => Number(text.split('\n')[3].slice(3, 6).trim());
  assert.equal(sdf(0.4), w.convert_formats(xyz, 'xyz', 'sdf', undefined, false, true));
  assert.equal(nBonds(sdf(0.4)), 1);
  assert.equal(nBonds(sdf(0.35)), 0);
  assert.equal(nBonds(sdf(-0.1)), 0);
  assert.equal(sdf(0.4, false), sdf(0.35, false));
  assert.equal(w.read_structures_json_with_tolerance(xyz, 'xyz', undefined, false, 0.4),
    w.read_structures_json(xyz, 'xyz', undefined, false));
  const normal = JSON.parse(w.read_structures_json_with_tolerance(xyz, 'xyz', undefined, false, 0.4))[0];
  const narrow = JSON.parse(w.read_structures_json_with_tolerance(xyz, 'xyz', undefined, false, 0.35))[0];
  assert.notEqual(normal.smiles, narrow.smiles);
  for (const invalid of [NaN, Infinity, -Infinity]) {
    assert.throws(() => sdf(invalid), /bond_tolerance must be finite/);
    assert.throws(() => w.read_structures_json_with_tolerance(xyz, 'xyz', undefined, false, invalid), /bond_tolerance must be finite/);
  }
});

test('explicit PDB connectivity is preserved', () => {
  const pdb = 'HETATM    1  O   UNL A   1       0.000   0.000   0.000  1.00  0.00           O1-\n' +
    'HETATM    2  C   UNL A   1       1.300   0.000   0.000  1.00  0.00           C  \n' +
    'HETATM    3  H   UNL A   1       0.800   0.000   0.000  1.00  0.00           H  \n' +
    'CONECT    1    2    2\nCONECT    2    1    1\nEND\n';
  const sdf = w.convert_pdb_with_explicit_connectivity(pdb, 'sdf');
  const [result] = JSON.parse(w.read_structures_json(sdf, 'sdf', undefined, false));
  assert.equal(result.atomic_numbers.length, 3);
  const mol = w.mol_from_sdf_block(sdf);
  assert.equal(mol.bond_count(), 1);
  assert.equal(mol.formal_charge_sum(), -1);
  assert.throws(() => w.convert_pdb_with_explicit_connectivity(pdb.replace('    2    2', '  999    2'), 'sdf'));
});
