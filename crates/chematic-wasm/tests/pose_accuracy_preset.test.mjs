import assert from "node:assert/strict";
import { add_hydrogens, parse_smiles } from "../pkg-node/chematic_wasm.js";

const mol = parse_smiles("OCC(N)C(=O)O");
const mh = add_hydrogens(mol);
const preset = JSON.parse(mh.pose_accuracy_conformers_json(7));
assert.equal(preset.embedded, 50);
assert.ok(preset.conformers.length >= 1 && preset.conformers.length <= 10);
// The constant-dielectric compact ensemble ranks with different energies.
const constant = JSON.parse(mh.compact_conformer_ensemble_json(10, 50, 1.0, 7, 500));
assert.notDeepEqual(
  preset.conformers.map((c) => c.energy),
  constant.conformers.map((c) => c.energy),
);
mh.free();
mol.free();
