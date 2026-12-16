// RDKit-compatible WASM binding parity (issue #784).
//
// Build and run with:
//   wasm-pack build crates/chematic-wasm --target nodejs --out-dir pkg-node --release
//   node crates/chematic-wasm/tests/rdkit_interop_parity.test.mjs

import assert from "node:assert/strict";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const repoRoot = path.resolve(__dirname, "..", "..", "..");
const wasm = await import(path.join(repoRoot, "crates/chematic-wasm/pkg-node/chematic_wasm.js"));

const mol = wasm.parse_smiles("O=C1CC[C@H](C)N1CCc1ccccc1");

// Writers and structured chemistry use zero-based MolHandle atom indices.
assert.match(mol.rdkit_smarts(true), /^\[/);
assert.match(mol.rdkit_cx_smarts(), /^\[/);
assert.match(mol.rdkit_pdb_block(), /HETATM/);
assert.equal(mol.rdkit_murcko_scaffold(), "O=C1CCCN1CCc1ccccc1");
assert.deepEqual(JSON.parse(mol.rdkit_chiral_centers_json(true)), [[4, "S"]]);

const stereo = wasm.parse_smiles("CC(F)C(Cl)Br");
assert.equal(stereo.rdkit_stereoisomer_count(), "4");
assert.equal(JSON.parse(stereo.rdkit_stereoisomer_smiles_json(16)).length, 4);
assert.equal(
  wasm.parse_smiles("Cc1ccccc1CC(=O)O").rdkit_mol_hash("ExtendedMurcko", false),
  "*c1ccccc1*",
);
const bitInfo = JSON.parse(mol.rdkit_morgan_bit_info_json(2, 2048, false));
assert.ok(Object.keys(bitInfo).length > 0);

// PDB, XYZ and MOL2 readers return a handle and coordinates in the same order.
const pdbResult = wasm.rdkit_from_pdb_block(mol.rdkit_pdb_block(), true, true, 0, true);
assert.equal(pdbResult.molecule().atom_count(), mol.atom_count());
assert.equal(JSON.parse(pdbResult.coords_json()).length, mol.atom_count());

const xyzResult = wasm.rdkit_from_xyz_block("2\nethane\nC 0 0 0\nC 1.5 0 0\n");
assert.equal(xyzResult.molecule().atom_count(), 2);
assert.deepEqual(JSON.parse(xyzResult.coords_json())[1], [1.5, 0, 0]);

const mol2 = wasm.smiles_to_mol2("CCO");
const mol2Result = wasm.rdkit_from_mol2_block(mol2, true, true, true);
assert.equal(mol2Result.molecule().atom_count(), 3);
assert.equal(JSON.parse(mol2Result.coords_json()).length, 3);

// Alignment calls are explicitly bounded and return transforms/maps as JSON.
const ethanol = wasm.parse_smiles("CCO");
const reference = JSON.stringify([[0, 0, 0], [1, 0, 0], [2, 0, 0]]);
const probe = JSON.stringify([[1, 0, 0], [2, 0, 0], [3, 0, 0]]);
const aligned = JSON.parse(ethanol.rdkit_align_json(probe, reference, undefined, undefined, false, 50));
assert.ok(aligned.rmsd < 1e-12);
assert.equal(aligned.atom_map.length, 3);
assert.ok(ethanol.rdkit_best_rms(probe, reference, 100, true) < 1e-12);
assert.ok(ethanol.rdkit_calc_rms(reference, reference, 100, true) < 1e-12);
const best = JSON.parse(ethanol.rdkit_best_alignment_json(probe, reference, 100, true));
assert.equal(best.transform.length, 4);
assert.equal(best.atom_map.length, 3);
const conformers = JSON.stringify([
  [[0, 0, 0], [1, 0, 0], [1, 1, 0]],
  [[0, 0, 0], [1, 0, 0], [1, 2, 0]],
]);
const conformerRmsds = JSON.parse(
  ethanol.rdkit_all_conformer_best_rms_json(conformers, 100, true),
);
assert.equal(conformerRmsds.length, 1);
assert.ok(conformerRmsds[0] > 0.1);
const ethanolReordered = wasm.parse_smiles("OCC");
const referenceConformers = JSON.stringify([
  [[1, 1, 0], [1, 0, 0], [0, 0, 0]],
  [[1, 3, 0], [1, 0, 0], [0, 0, 0]],
]);
const crossRmsds = JSON.parse(
  ethanol.rdkit_all_conformer_best_rms_to_reference_json(
    ethanolReordered,
    conformers,
    referenceConformers,
    100,
    true,
  ),
);
assert.equal(crossRmsds.length, 4);
assert.ok(crossRmsds[0] < 1e-7);

// Seeded embedding and bounds are separate from the generic 3D browser API.
const ethanolH = wasm.add_hydrogens(ethanol);
const embedded = JSON.parse(ethanolH.rdkit_embed_json(42, 0));
// RDKit-compatible MMFF94 energy and MMFFOptimizeMolecule at given coordinates.
const embeddedJson = JSON.stringify(embedded);
const mmffStart = ethanolH.rdkit_mmff_energy(embeddedJson, "MMFF94");
assert.ok(Number.isFinite(mmffStart));
const mmffOpt = JSON.parse(ethanolH.rdkit_mmff_optimize_json(embeddedJson, 200, "MMFF94s"));
assert.equal(mmffOpt.status, 0);
assert.equal(mmffOpt.coordinates.length, ethanolH.atom_count());
assert.ok(mmffOpt.energy <= ethanolH.rdkit_mmff_energy(embeddedJson, "MMFF94s"));
assert.throws(() => ethanolH.rdkit_mmff_energy("[[0,0,0]]", "MMFF94"), /rdkit_3d_error/);
assert.throws(() => ethanolH.rdkit_mmff_energy(embeddedJson, "UFF"), /rdkit_3d_error/);
assert.throws(() => ethanolH.rdkit_mmff_optimize_json(embeddedJson, 200001, "MMFF94"), /rdkit_3d_error/);
// RDKit leaves 2-coordinate iodine untyped (MMFFHasAllMoleculeParams False).
const iodonium = wasm.add_hydrogens(wasm.parse_smiles("[I]1c2ccccc2-c2ccccc12"));
const iodoniumCoords = JSON.stringify(Array.from({ length: iodonium.atom_count() }, (_, i) => [1.5 * i, 0, 0]));
assert.throws(() => iodonium.rdkit_mmff_energy(iodoniumCoords, "MMFF94"), /no type for I/);
const gaussianEtdg = JSON.parse(ethanolH.etdg_v4_sequential_json(42, 0, false, true));
assert.equal(gaussianEtdg.length, ethanolH.atom_count());
assert.ok(gaussianEtdg.flat().every(Number.isFinite));
assert.deepEqual(gaussianEtdg, JSON.parse(ethanolH.etdg_v4_sequential_json(42, 0, false, true)));
const gaussianBasic = JSON.parse(ethanolH.etdg_v4_sequential_with_options_json(42, 0, true, true, false, true));
assert.equal(gaussianBasic.length, ethanolH.atom_count());
assert.ok(gaussianBasic.flat().every(Number.isFinite));
const gaussianCorrected = JSON.parse(ethanolH.etkdg_embed_corrected_version_json(42, 0, 4));
assert.equal(gaussianCorrected.length, ethanolH.atom_count());
assert.ok(gaussianCorrected.flat().every(Number.isFinite));
const checkedMmff = JSON.parse(ethanolH.optimize_embedded_mmff_checked_report_json(JSON.stringify([gaussianCorrected]), 500, 0));
assert.equal(checkedMmff.embedded, 1);
assert.equal(checkedMmff.conformers[0].outcome, "converged");
assert.equal(checkedMmff.conformers[0].coordinates.length, ethanolH.atom_count());
assert.equal(JSON.parse(ethanolH.optimize_embedded_mmff_checked_report_json("[]", 500, 0)).embedded, 0);
assert.throws(() => ethanolH.optimize_embedded_mmff_checked_report_json("[[[0,0,0]]]", 500, 0));
assert.throws(() => ethanolH.optimize_embedded_mmff_checked_report_json(JSON.stringify(Array(65).fill(gaussianCorrected)), 500, 0));
assert.throws(() => ethanolH.optimize_embedded_mmff_checked_report_json("[]", 10001, 0));
const allene = wasm.parse_smiles("CC=[C@AL1]=C(C)F");
assert.throws(() => allene.optimize_embedded_mmff_checked_report_json(
  JSON.stringify([Array(allene.atom_count()).fill([0, 0, 0])]), 500, 0), /cannot verify atom stereo/);
const gaussianRetry = JSON.parse(ethanolH.etkdg_embed_corrected_retry_json(42, 0, 4, 2));
assert.deepEqual(gaussianRetry.coords, gaussianCorrected);
assert.equal(gaussianRetry.seed, 42);
assert.equal(gaussianRetry.attempts, 1);
const gaussianChecked = JSON.parse(ethanolH.etkdg_embed_corrected_checked_json(42, 0, 4, 2));
assert.equal(gaussianChecked.attempts, 1);
assert.equal(gaussianChecked.seed, 42);
assert.deepEqual(gaussianChecked.coords, gaussianCorrected);
assert.deepEqual(JSON.parse(ethanolH.etkdg_embed_corrected_relaxed_ring_nitrogen_json(42, 0, 4)), gaussianCorrected);
assert.throws(() => wasm.parse_smiles("C.C").etkdg_embed_corrected_relaxed_ring_nitrogen_json(42, 0, 4));
for (const smiles of [
  "c1ccc2c(c1)SC1=[S+][Cu]3([S+]=C4Sc5ccccc5[N]43)[N]12",
  "c1ccc(N2N=C3N(c4ccccc4)C2N3c2ccccc2)cc1",
]) {
  const otherRing = wasm.add_hydrogens(wasm.parse_smiles(smiles));
  assert.deepEqual(JSON.parse(otherRing.etkdg_embed_corrected_relaxed_ring_nitrogen_json(42, 0, 4)),
                   JSON.parse(otherRing.etkdg_embed_corrected_version_json(42, 0, 4)));
}
for (const smiles of ["CCCCO", "C1CCCCCCCCCCC1"]) {
  const explicitH = wasm.add_hydrogens(wasm.parse_smiles(smiles));
  for (const [small, macro] of [[false, false], [true, false], [false, true], [true, true]]) {
    const coords = JSON.parse(explicitH.etdg_v4_sequential_json(42, 0, small, macro));
    assert.equal(coords.length, explicitH.atom_count());
    assert.ok(coords.flat().every(Number.isFinite));
  }
}
const plainEtdg = JSON.parse(ethanolH.rdkit_embed_with_torsion_options_json(42, 0, true, false));
assert.equal(plainEtdg.length, ethanolH.atom_count());
assert.ok(plainEtdg.flat().every(Number.isFinite));
for (const [torsions, basic] of [[false, false], [false, true]]) {
  const coords = JSON.parse(ethanolH.rdkit_embed_with_torsion_options_json(42, 0, torsions, basic));
  assert.equal(coords.length, ethanolH.atom_count());
  assert.ok(coords.flat().every(Number.isFinite));
}
assert.deepEqual(embedded, JSON.parse(ethanolH.rdkit_embed_with_torsion_options_json(42, 0, true, true)));
const bounds = JSON.parse(ethanolH.rdkit_bounds_matrix_json(true, true, false));
assert.equal(embedded.length, ethanolH.atom_count());
assert.equal(bounds.length, ethanolH.atom_count());
assert.ok(bounds.every((row) => row.length === ethanolH.atom_count()));

// Native CheMatic can opt into the mathematically exact sixth-order ETKDG
// torsion gradient while the pinned RDKit compatibility method stays stable.
const tertiaryAmineH = wasm.add_hydrogens(wasm.parse_smiles("CCN(C)C"));
const corrected = JSON.parse(tertiaryAmineH.etkdg_embed_corrected_json(42, 0));
assert.deepEqual(
  corrected,
  JSON.parse(tertiaryAmineH.etkdg_embed_corrected_json(42, 0)),
);
assert.notDeepEqual(corrected, JSON.parse(tertiaryAmineH.rdkit_embed_json(42, 0)));

// Every argument-bearing operation rejects malformed or unbounded inputs by
// throwing a stable JS error, never by panicking or silently coercing values.
assert.throws(() => mol.rdkit_smarts(true, 999), /rdkit_compatibility_error/);
assert.throws(() => mol.rdkit_pdb_block("[]"), /rdkit_coordinate_count/);
assert.throws(() => stereo.rdkit_stereoisomer_smiles_json(0), /rdkit_stereoisomer_limit/);
assert.throws(() => mol.rdkit_mol_hash("NoSuchHash", false), /rdkit_hash_function/);
assert.throws(() => mol.rdkit_morgan_bit_info_json(9, 2048, false), /rdkit_morgan_config/);
assert.throws(
  () => ethanol.rdkit_align_json("[]", reference, undefined, undefined, false, 50),
  /rdkit_coordinate_count/,
);
assert.throws(() => ethanol.rdkit_best_rms(probe, reference, 0, true), /rdkit_alignment_limit/);
assert.throws(
  () => ethanol.rdkit_best_alignment_json(probe, reference, 1_000_001, true),
  /rdkit_alignment_limit/,
);
assert.throws(() => ethanol.rdkit_calc_rms(probe, reference, 0, true), /rdkit_alignment_limit/);
assert.throws(() => ethanolH.rdkit_embed_json(-1, 0), /rdkit_compatibility_error/);
assert.throws(() => wasm.rdkit_from_pdb_block("not pdb", true, true, 0, true), /rdkit_parse_failed|rdkit_compatibility_error/);
assert.throws(() => wasm.rdkit_from_xyz_block("not xyz"), /rdkit_compatibility_error/);
assert.throws(() => wasm.rdkit_from_mol2_block("not mol2", true, true, true), /rdkit_compatibility_error/);

const enhancedStereoBlock = `enhanced
  chematic

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0
M  V30 2 C 1 0 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 END BOND
M  V30 BEGIN COLLECTION
M  V30 MDLV30/STEREL1 ATOMS=(1 1)
M  V30 END COLLECTION
M  V30 END CTAB
M  END
`;
const enhanced = wasm.mol_from_v3000_block(enhancedStereoBlock);
assert.throws(() => enhanced.rdkit_cx_smarts(), /rdkit_compatibility_error/);
// Atom stereo groups are supported by the count and enumeration (RDKit
// 2026.09.3: the group on a non-stereo atom is dropped, one isomer "CC").
assert.equal(enhanced.rdkit_stereoisomer_count(), "1");
assert.deepEqual(JSON.parse(enhanced.rdkit_stereoisomer_smiles_json(16)), ["CC"]);

// Bounds output is O(n^2), so the WASM contract refuses more than 512 atoms.
const oversized = wasm.parse_smiles("C".repeat(513));
assert.throws(() => oversized.rdkit_bounds_matrix_json(true, true, false), /rdkit_3d_limit/);

oversized.free();
enhanced.free();
ethanolH.free();
ethanol.free();
mol2Result.molecule().free();
mol2Result.free();
xyzResult.molecule().free();
xyzResult.free();
pdbResult.molecule().free();
pdbResult.free();
stereo.free();
mol.free();

console.log("RDKit-compatible WASM parity bindings passed");
