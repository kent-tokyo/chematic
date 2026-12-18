// Build with --features elements, then pass the generated Node package directory.
const assert = require('node:assert/strict');
const path = require('node:path');
if (!process.argv[2]) throw new Error('pass the generated wasm-pack Node package directory');
const wasm = require(path.join(path.resolve(process.argv[2]), 'chematic_wasm.js'));
const iron = JSON.parse(wasm.element_info_json('iron'));
assert.equal(iron.symbol, 'Fe');
assert.equal(iron.atomic_number, 26);
assert.equal(iron.group, 8);
assert.deepEqual(iron.electron_shells, [2, 8, 14, 2, 0, 0, 0]);
assert.equal(iron.outer_shell_electrons, 2);
assert.equal(iron.group_style_valence_electrons, 8);
assert.equal(JSON.parse(wasm.element_info_json('Lu')).group_style_valence_electrons, 3);
assert.equal(JSON.parse(wasm.element_info_json('No')).group_style_valence_electrons, 16);
assert.equal(JSON.parse(wasm.element_info_json('Og')).electronegativity, null);
assert.equal(JSON.parse(wasm.element_info_json('invalid')), null);
console.log('Node WASM element lookup passed');
