// Build: wasm-pack build crates/chematic-wasm --target nodejs --out-dir pkg-node
import assert from "node:assert/strict";
import path from "node:path";
import { fileURLToPath } from "node:url";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "../../..");
const wasm = await import(path.join(root, "crates/chematic-wasm/pkg-node/chematic_wasm.js"));
const mol = wasm.add_hydrogens(wasm.parse_smiles("CCCO"));
const run = (limit) => JSON.parse(mol.etkdg_mmff_torsion_search_json(1, 2, 42, 0, 200, limit));
const normal = run(undefined);
assert.deepEqual(normal, run(null));
const checked = run(0.01);
assert.equal(normal.length, 1);
assert.equal(checked.length, 1);
assert.equal(checked[0].status, 0);
assert.equal(typeof checked[0].energy, "number");
assert.equal(checked[0].coords.length, mol.atom_count());
assert.ok(checked[0].coords.every((xyz) => xyz.length === 3 && xyz.every(Number.isFinite)));
assert.throws(() => mol.etkdg_mmff_torsion_search_json(1, 0, 42, 0, 200, undefined), /candidate_confs/);
assert.throws(() => mol.etkdg_mmff_torsion_search_json(1, 65, 42, 0, 200, undefined), /candidate_confs/);
assert.throws(() => mol.etkdg_mmff_torsion_search_json(0, 0, 42, 0, 200, -1), /max_gradient/);
assert.throws(() => mol.etkdg_mmff_torsion_search_json(0, 0, 42, 0, 200, Infinity), /max_gradient/);
assert.throws(() => mol.etkdg_mmff_torsion_search_json(0, 0, 42, 0, 200, NaN), /max_gradient/);
assert.throws(() => mol.etkdg_mmff_torsion_search_json(0, 0, 42, 1000001, 200, undefined), /iteration limit/);
const oversized = wasm.parse_smiles("C".repeat(513));
assert.throws(() => oversized.etkdg_mmff_torsion_search_json(0, 0, 42, 0, 200, undefined), /rdkit_3d_limit/);
oversized.free();
const grouped = wasm.mol_from_v3000_block(`enhanced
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
`);
assert.throws(() => grouped.etkdg_mmff_torsion_search_json(0, 0, 42, 0, 200, 0.01), /enhanced stereo groups/);
grouped.free();
mol.free();
console.log("WASM ETKDG/MMFF torsion search passed");
