// Build the Node package with --features nuclear-data before running.
const assert = require('node:assert/strict');
const path = require('node:path');
const wasm = require(path.resolve(process.argv[2], 'chematic_wasm.js'));
const carbon = JSON.parse(wasm.nuclide_info_json(6));
const c12 = carbon.find(row => row.mass_number === 12);
assert.equal(c12.mass_da, 12);
assert(c12.natural_abundance > 0.98);
assert.equal(c12.lifetime.kind, 'stable');
const ne34 = JSON.parse(wasm.nuclide_info_json(10)).find(row => row.mass_number === 34);
assert(ne34.lifetime.value.endsWith('#'));
assert(JSON.parse(wasm.nuclide_info_json(64)).some(row => row.mass_da === null && row.lifetime !== null));
for (const value of [0, 119, 262, 6.5, NaN, Infinity]) assert.throws(() => wasm.nuclide_info_json(value));
