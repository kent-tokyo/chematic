// Run with a wasm-pack nodejs output directory as the first argument.
const assert = require('node:assert/strict');
const path = require('node:path');
const wasm = require(path.resolve(process.argv[2], 'chematic_wasm.js'));
const carbon = JSON.parse(wasm.isotope_catalog_json(6));
assert.deepEqual(carbon.find(row => row[0] === 12).slice(0, 2), [12, 12]);
assert(carbon.some(row => row[2] === null));
assert(JSON.parse(wasm.isotope_catalog_json(43)).every(row => row[2] === null));
for (const value of [0, 119, 262, 6.5, NaN, Infinity]) {
  assert.throws(() => wasm.isotope_catalog_json(value));
}
