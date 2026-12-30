// Each SMILES reader gives its reading of `@` at a centre with a lone pair,
// and SMARTS stereo marks are matched by default.
//
//   wasm-pack build crates/chematic-wasm --target nodejs --out-dir pkg-node --release
//   node crates/chematic-wasm/tests/lone_pair_readings.test.mjs

import assert from "node:assert/strict";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const repoRoot = path.resolve(__dirname, "..", "..", "..");
const wasm = await import(path.join(repoRoot, "crates/chematic-wasm/pkg-node/chematic_wasm.js"));

const canonical = (mol) => mol.canonical_smiles();
for (const [spelling, agreed, rdkitDiffers] of [
  ["[S@](=O)(C)CC", "C[S@](=O)CC", true],
  ["C[C@H]1CC[S@+]1[O-]", "C1[S@@+]([O-])[C@@H](C)C1", true],
  ["[S@+]1([O-])CC[C@@H]1C", "C1[S@+]([O-])[C@@H](C)C1", false],
]) {
  const expected = canonical(wasm.parse_smiles(agreed));
  assert.equal(canonical(wasm.parse_smiles_lone_pair_as_hydrogen(spelling)), expected);
  const rdkit = canonical(wasm.parse_smiles_lone_pair_rdkit(spelling));
  assert.equal(rdkit !== expected, rdkitDiffers, spelling);
  assert.equal(rdkit, canonical(wasm.parse_smiles(spelling)));
}
assert.throws(() => wasm.parse_smiles_lone_pair_as_hydrogen("C("));

const alanine = wasm.parse_smiles("N[C@H](C)C(=O)O");
const hits = (smarts, config) =>
  JSON.parse(
    config
      ? wasm.smarts_match_atoms_with_config(smarts, alanine, JSON.stringify(config))
      : wasm.smarts_match_atoms(smarts, alanine),
  ).length;
assert.equal(hits("N[C@H](C)C(=O)O"), 1);
assert.equal(hits("N[C@@H](C)C(=O)O"), 0);
assert.equal(hits("N[C@@H](C)C(=O)O", { useChirality: false }), 1);
