// Usage: node scripts/validation/wasm_element_lookup.cjs /path/to/nodejs/pkg
const assert = require('node:assert/strict');
const path = require('node:path');
if (!process.argv[2]) throw new Error('pass the generated wasm-pack Node package directory');
const wasm = require(path.join(path.resolve(process.argv[2]), 'chematic_wasm.js'));
const iron = JSON.parse(wasm.element_info_json('iron'));
assert.equal(iron.symbol, 'Fe');
assert.equal(iron.atomic_number, 26);
assert.equal(iron.group, 8);
assert.equal(JSON.parse(wasm.element_info_json('Og')).electronegativity, null);
assert.equal(JSON.parse(wasm.element_info_json('invalid')), null);
console.log('Node WASM element lookup passed');
