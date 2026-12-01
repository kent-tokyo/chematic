import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('Q-Chem Cartesian input preserves comment, state, atoms and REM', () => {
  const text = '$comment\nwater\n$end\n$molecule\n0 1\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93D0 0\n$end\n$rem\nmethod hf\n$end\n';
  const record = JSON.parse(w.parse_qchem_input_json(text));
  assert.deepEqual(record.comment, ['water']);
  assert.deepEqual(record.atoms[2].position, [-0.24, 0.93, 0]);
  assert.deepEqual(JSON.parse(w.parse_qchem_input_json(w.qchem_input_from_json(JSON.stringify(record)))), record);
  assert.throws(() => w.parse_qchem_input_json(text.replace('method hf', 'INPUT_BOHR true')));
  assert.throws(() => w.openbabel_adf_from_json(JSON.stringify({...record, rem: []})));
});


test('Q-Chem Cartesian comma and equals separators', () => {
  const source = '$molecule\n0,1\nO=0,0,0\nH,0.96,0,0\n$end\n$rem\nmethod,hf\n$end\n';
  const record = JSON.parse(w.parse_qchem_input_json(source));
  assert.deepEqual(record.atoms[1].position, [0.96, 0, 0]);
  assert.deepEqual(JSON.parse(w.parse_qchem_input_json(w.qchem_input_from_json(JSON.stringify(record)))), record);
  assert.throws(() => w.parse_qchem_input_json(source.replace('method,hf', 'INPUT_BOHR,TRUE')));
});


test('Q-Chem element symbols are case insensitive', () => {
  const source = '$molecule\n0 2\nCL 0 0 0\n$end\n$rem\nmethod hf\n$end\n';
  const record = JSON.parse(w.parse_qchem_input_json(source));
  assert.equal(record.atoms[0].atomic_number, 17);
  assert.deepEqual(JSON.parse(w.parse_qchem_input_json(w.qchem_input_from_json(JSON.stringify(record)))), record);
  assert.throws(() => w.parse_qchem_input_json(source.replace('CL', 'Cfoo')));
});


test('Q-Chem accepts explicit angstrom selection and refuses bohr', () => {
  const source = '$molecule\n0 1\nO 0 0 0\n$end\n$rem\nINPUT_BOHR = false\n$end\n';
  const record = JSON.parse(w.parse_qchem_input_json(source));
  assert.deepEqual(JSON.parse(w.parse_qchem_input_json(w.qchem_input_from_json(JSON.stringify(record)))), record);
  assert.throws(() => w.parse_qchem_input_json(source.replace('false', 'true')));
});
