import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createRequire} from 'node:module';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('PubChem JSON rejects ambiguous atom references', () => {
  const atoms = {aid: [1], element: [6]};
  const examples = [
    {atoms: {...atoms, charge: [{aid: 4294967297, value: 1}]}},
    {atoms: {...atoms, isotope: [{aid: 1, value: 13}, {aid: 1, value: 14}]}},
    {atoms, coords: [{type: [1], aid: [1, 1], conformers: [{x: [0, 5], y: [0, 0]}]}]},
  ];
  for (const input of examples) assert.throws(() => w.parse_pubchem_json_json(JSON.stringify(input)));
});

test('PubChem JSON edits two conformers while retaining stereo', () => {
  const url = new URL('../../chematic-mol/tests/data/pubchem-cid5950-2d.json', import.meta.url);
  const source = JSON.parse(readFileSync(url, 'utf8'));
  const compound = source.PC_Compounds[0];
  assert.ok(compound.stereo.length);
  const conformers = compound.coords[0].conformers;
  conformers.push(JSON.parse(JSON.stringify(conformers[0])));
  const records = JSON.parse(w.parse_pubchem_json_json(JSON.stringify(source)));
  records[0].conformers[0].positions[0][0] += 0.25;
  records[0].conformers[1].positions[0][1] -= 0.5;
  const output = w.write_pubchem_json_json(JSON.stringify(records));
  assert.deepEqual(JSON.parse(w.parse_pubchem_json_json(output))[0].conformers, records[0].conformers);
  assert.deepEqual(JSON.parse(output).PC_Compounds[0].stereo, compound.stereo);
});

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


test('Open Babel Q-Chem output retains PubChem atom positions', () => {
  for (const cid of [702, 2519]) {
    const root = new URL('../../chematic-mol/tests/data/', import.meta.url);
    const source = readFileSync(new URL(`pubchem-cid${cid}-3d.json`, root), 'utf8');
    const output = readFileSync(new URL(`qchem-openbabel-cid${cid}.in`, root), 'utf8');
    const pubchem = JSON.parse(w.parse_pubchem_json_json(source))[0];
    const qchem = JSON.parse(w.parse_qchem_input_json(output));
    assert.deepEqual(qchem.comment, [String(cid)]);
    const key = (number, pos) => `${number}:${pos.join(',')}`;
    const expected = pubchem.atoms.map((a, i) => key(a.atomic_number, pubchem.conformers[0].positions[i])).sort();
    const actual = qchem.atoms.map(a => key(a.atomic_number, a.position)).sort();
    assert.deepEqual(actual, expected);
    assert.deepEqual(JSON.parse(w.parse_qchem_input_json(w.qchem_input_from_json(JSON.stringify(qchem)))), qchem);
  }
});
