import test from 'node:test';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {readFileSync} from 'node:fs';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('DALTON Open Babel basis modes preserve units and atom groups', () => {
  for (const [suffix, angstrom] of [['', true], ['-atomic', false]]) {
    const source = readFileSync(new URL(`../../chematic-mol/tests/data/dalton-openbabel-ethanol${suffix}.mol`, import.meta.url), 'utf8');
    const doc = JSON.parse(w.parse_dalton_input_json(source));
    assert.equal(doc.angstrom, angstrom);
    assert.equal(doc.atom_types.reduce((n, g) => n + g.atoms.length, 0), 9);
    assert.deepEqual(JSON.parse(w.parse_dalton_input_json(w.write_dalton_input_json(JSON.stringify(doc)))), doc);
    assert.throws(() => w.parse_dalton_input_json(source.replace('NoSymmetry', 'Generators=1 X')));
  }
});
