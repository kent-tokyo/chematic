import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';
const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));
const text = '[13CH3:7][C@H](F)C/C=C/C.S(=O)(=O)(C)N';
const result = JSON.parse(wasm.convert_to_mol2_with_report_json(text, 'smi', undefined, false, true));
assert.equal(result.text, wasm.convert_formats(text, 'smi', 'mol2', undefined, false, true));
assert.deepEqual(result.structures[0].isotope_atoms, [0]);
assert.deepEqual(result.structures[0].atom_map_atoms, [0]);
assert.deepEqual(result.structures[0].configured_stereo_atoms, [1]);
assert.equal(result.structures[0].directional_bonds.length, 2);
assert.equal(result.structures[0].flat_unconfigured_four_neighbor_s_or_p.length, 1);
const phosphorus = JSON.parse(wasm.convert_to_mol2_with_report_json('NC(N)=NCCCC(N)[PH](=O)O', 'smi', undefined, false, true));
assert.equal(phosphorus.structures[0].flat_unconfigured_four_neighbor_s_or_p.length, 1);
for (const [smiles, atoms, ezCount] of [
  ['CC(F)Cl', [1], 0], ['CS(=O)CC', [1], 0],
  ['CC=CC', [], 1], ['C/C=C/C', [], 0],
]) {
  const report = JSON.parse(wasm.convert_to_mol2_with_report_json(smiles, 'smi', undefined, false, true)).structures[0];
  assert.deepEqual(report.unconfigured_potential_stereo_atoms, atoms);
  assert.equal(report.unconfigured_potential_ez_count, ezCount);
}
for (const [smiles, expected] of [
  ['CC1CCC(C(C)(C)[N+](C)(C)C)CC1', true],
  ['CCCCCCCC[N+]12CN3CN(CN(C3)C1)C2', true],
  ['C[C@H](F)Cl', false],
]) {
  const report = JSON.parse(wasm.convert_to_mol2_with_report_json(smiles, 'smi', undefined, false, true)).structures[0];
  assert.equal(report.rdkit_style_multiple_stereo_assignments, expected);
}
const unsupported = JSON.parse(wasm.convert_to_mol2_with_report_json('[C]#[C]#[C]', 'smi', undefined, false, true));
assert.equal(unsupported.structures[0].rdkit_style_multiple_stereo_assignments, null);
assert.equal(unsupported.text, wasm.convert_formats('[C]#[C]#[C]', 'smi', 'mol2', undefined, false, true));
const dative = JSON.parse(wasm.convert_to_mol2_with_report_json('[NH3]->[Cu+2]', 'smi', undefined, false, true));
assert.deepEqual(dative.structures[0].projected_dative_bonds, [0]);
assert.deepEqual(dative.structures[0].generic_mol2_bond_type_bonds, []);
const quadruple = JSON.parse(wasm.convert_to_mol2_with_report_json('[C]$[C]', 'smi', undefined, false, true));
assert.deepEqual(quadruple.structures[0].projected_dative_bonds, []);
assert.deepEqual(quadruple.structures[0].generic_mol2_bond_type_bonds, [0]);
console.log('MOL2 report WASM checks passed');
