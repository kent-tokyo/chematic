const assert = require('node:assert/strict');
const path = require('node:path');
const wasm = require(path.resolve(process.argv[2], 'chematic_wasm.js'));
const opts = [1e-7, 0, 10000, 100000, 1000000];
const fe = wasm.parse_smiles('[Fe]');
const result = JSON.parse(fe.isotope_distribution_approximate_nubase2020_json(...opts));
const exact = JSON.parse(fe.isotope_distribution_nubase2020_json(0));
assert.equal(result.peaks.length, exact.length);
for (let i = 0; i < exact.length; i++) {
  assert(Math.abs(result.peaks[i].mass_da - exact[i].mass) < 1e-8);
  assert(Math.abs(result.peaks[i].relative_intensity - exact[i].abundance) < 1e-10);
}
assert.equal(result.discarded_probability, 0);
const ca = wasm.parse_smiles('[52Ca]');
assert(Math.abs(JSON.parse(ca.isotope_distribution_approximate_nubase2020_json(...opts)).peaks[0].mass_da - 51.9632136) < 2e-8);
const methane = wasm.parse_smiles('[13CH4]');
const c = JSON.parse(wasm.evaluated_nuclide_mass_json(6, 13)).atomic_mass_u;
const h = JSON.parse(wasm.evaluated_nuclide_mass_json(1, 1)).atomic_mass_u;
assert(Math.abs(JSON.parse(methane.isotope_distribution_approximate_nubase2020_json(...opts)).peaks[0].mass_da - c - 4*h) < 1e-10);
assert.throws(() => fe.isotope_distribution_approximate_nubase2020_json(1e-3, 0, 10001, 100000, 1000000), /browser limit/);
assert.throws(() => methane.isotope_distribution_approximate_nubase2020_json(1e-3, 0, 10000, 100000, 1), /resource limit/);
const missing = wasm.parse_smiles('[999Ca]');
assert.throws(() => missing.isotope_distribution_approximate_nubase2020_json(...opts), /unavailable/);
for (const mol of [fe, ca, methane, missing]) mol.free();
console.log('NUBASE approximate isotope distribution: passed');
