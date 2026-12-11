// SMARTS matching checks query isotopes by default, as RDKit (and chematic's
// Rust and Python APIs) do: `[13C]` does not match an unlabelled carbon.
//
//   wasm-pack build crates/chematic-wasm --target nodejs --out-dir pkg-node --release
//   node crates/chematic-wasm/tests/smarts_isotope_default.test.mjs

import assert from "node:assert/strict";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const repoRoot = path.resolve(__dirname, "..", "..", "..");
const wasm = await import(path.join(repoRoot, "crates/chematic-wasm/pkg-node/chematic_wasm.js"));

const hits = (json) => JSON.parse(json).length;
const plain = wasm.parse_smiles("CC(=O)O");
const labelled = wasm.parse_smiles("[13CH3]C(=O)O");

for (const mol of [plain, labelled]) {
  const expected = mol === labelled ? 1 : 0;
  assert.equal(hits(wasm.smarts_match_atoms("[13C]", mol)), expected);
  assert.equal(hits(wasm.smarts_match_atoms_with_chirality("[13C]", mol, false)), expected);
  assert.equal(hits(wasm.smarts_match_atoms_with_config("[13C]", mol, "{}")), expected);
  // Opting out ignores the isotope: every carbon matches.
  assert.equal(hits(wasm.smarts_match_atoms_with_config("[13C]", mol, '{"useIsotopes":false}')), 2);
}
assert.equal(hits(wasm.match_smarts_smiles("CC", "[13C]")), 0);
assert.equal(hits(wasm.match_smarts_smiles("[13CH3]C", "[13C]")), 1);
// An unlabelled atom has isotope 0, as in RDKit.
assert.equal(hits(wasm.smarts_match_atoms("[0C]", plain)), 2);
console.log("smarts isotope default: ok");
