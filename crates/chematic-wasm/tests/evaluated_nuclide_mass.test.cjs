// Run with the package directory built with --features nuclear-data.
const assert = require('node:assert/strict');
const path = require('node:path');
const wasm = require(path.resolve(process.argv[2], 'chematic_wasm.js'));
const c12 = JSON.parse(wasm.evaluated_nuclide_mass_json(6, 12));
assert.equal(c12.atomic_mass_u, 12);
const ca52 = JSON.parse(wasm.evaluated_nuclide_mass_json(20, 52));
assert(Math.abs(ca52.atomic_mass_u - 51.9632136) < 2e-8);
assert.equal(ca52.mass_excess_kev, -34266.3);
assert.equal(ca52.uncertainty_kev, 0.7);
assert(Math.abs(ca52.uncertainty_u - 0.7 / 931494.10242) < 1e-15);
assert.equal(ca52.mass_estimated, false);
assert.equal(JSON.parse(wasm.evaluated_nuclide_mass_json(5, 6)).mass_estimated, true);
assert.equal(JSON.parse(wasm.evaluated_nuclide_mass_json(6, 500)), null);
for (const z of [0, 119, -1, 6.5, NaN, Infinity]) {
  assert.throws(() => wasm.evaluated_nuclide_mass_json(z, 12));
}
for (const a of [0, 65536, -1, 12.5, NaN, Infinity]) {
  assert.throws(() => wasm.evaluated_nuclide_mass_json(6, a));
}
console.log('evaluated nuclide mass: passed');
