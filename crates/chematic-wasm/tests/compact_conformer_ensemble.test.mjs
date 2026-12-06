import assert from "node:assert/strict";
import { add_hydrogens, parse_smiles } from "../pkg-node/chematic_wasm.js";

const mol = parse_smiles("CCCCOc1ccc(CC(=O)NCCN2CCOCC2)cc1");
const mh = add_hydrogens(mol);
const result = JSON.parse(mh.compact_conformer_ensemble_json(5, 20, 1.0, 42, 500));
assert.equal(result.embedded, 20);
assert.equal(result.forceField, "MMFF94");
assert.ok(result.conformers.length >= 1 && result.conformers.length <= 5);
const energies = result.conformers.filter((c) => c.converged).map((c) => c.energy);
assert.deepEqual(energies, [...energies].sort((a, b) => a - b));
assert.throws(() => mh.compact_conformer_ensemble_json(5, 1000, 1.0, 42, 500));
mol.free();
mh.free();
console.log("compact conformer ensemble WASM: OK");
