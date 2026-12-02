import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';

const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('ADF Cartesian template retains flat basis and geometry lines', () => {
  const text = 'TITLE oxygen\nCHARGE 0 0\nNumber of atoms\n1\nATOMS Cartesian\nO 0 0 0\nEnd\nBasis\nType TZP\nCore Small\nEnd\nGeometry\nOptim Deloc\nEnd\n';
  const input = JSON.parse(w.parse_adf_input_json(text));
  assert.deepEqual(input.basis_lines, ['Type TZP', 'Core Small']);
  assert.deepEqual(input.geometry_lines, ['Optim Deloc']);
  assert.deepEqual(JSON.parse(w.parse_adf_input_json(w.write_adf_input_json(JSON.stringify(input)))), input);
  input.basis_lines.push('End # invalid');
  assert.throws(() => w.write_adf_input_json(JSON.stringify(input)));
});
