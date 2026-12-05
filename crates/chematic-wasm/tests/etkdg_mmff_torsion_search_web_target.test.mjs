// Smoke the web-target wasm bytes with Node; this does not test a browser UI.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const pkg = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "../pkg-web");
const wasm = await import(path.join(pkg, "chematic_wasm.js"));
wasm.initSync({ module: readFileSync(path.join(pkg, "chematic_wasm_bg.wasm")) });
const mol = wasm.add_hydrogens(wasm.parse_smiles("CCCO"));
const rows = JSON.parse(mol.etkdg_mmff_torsion_search_json(1, 2, 42, 0, 200, 0.01));
assert.equal(rows.length, 1);
assert.equal(rows[0].status, 0);
assert.equal(rows[0].coords.length, mol.atom_count());
assert.ok(Number.isFinite(rows[0].energy));
assert.throws(() => mol.etkdg_mmff_torsion_search_json(0, 0, 42, 0, 200, NaN), /max_gradient/);
console.log("Web-target WASM ETKDG/MMFF torsion search passed");
