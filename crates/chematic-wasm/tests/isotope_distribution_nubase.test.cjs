// Run with the package directory built with --features nuclear-data.
const assert = require('node:assert/strict');
const path = require('node:path');
const wasm = require(path.resolve(process.argv[2], 'chematic_wasm.js'));

const iron = wasm.parse_smiles('[Fe]');
const defaultPeaks = JSON.parse(iron.isotope_distribution_json(0));
const evaluated = JSON.parse(iron.isotope_distribution_nubase2020_json(0));
assert.equal(evaluated.length, 4);
assert.equal(defaultPeaks.length, 4);
assert.equal(defaultPeaks[1].mass, 55.9349);
assert(Math.abs(evaluated[1].mass - 55.93493554) < 1e-8);
assert.equal(evaluated[1].abundance, 1);
const calcium = wasm.parse_smiles('[52Ca]');
const ca52 = JSON.parse(calcium.isotope_distribution_nubase2020_json(0));
assert(Math.abs(ca52[0].mass - 51.9632136) < 2e-8);
const methane = wasm.parse_smiles('[13CH4]');
const c13 = JSON.parse(wasm.evaluated_nuclide_mass_json(6, 13)).atomic_mass_u;
const h1 = JSON.parse(wasm.evaluated_nuclide_mass_json(1, 1)).atomic_mass_u;
assert(Math.abs(JSON.parse(methane.isotope_distribution_nubase2020_json(0))[0].mass - c13 - 4*h1) < 1e-10);
const missing = wasm.parse_smiles('[999Ca]');
assert.throws(() => missing.isotope_distribution_nubase2020_json(0));
assert.throws(() => iron.isotope_distribution_nubase2020_json(NaN));
for (const mol of [iron, calcium, methane, missing]) mol.free();
console.log('NUBASE isotope distribution: passed');
