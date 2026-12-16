// Tests for mcs_smiles_json_with_config (Track A/99-point directive Phase 3):
// full McsConfig + McsOutcome exposed to WASM, mirroring the Rust
// chematic_smarts::find_mcs_with_config_checked API and the Python
// find_mcs_checked() binding's (mol, was_timed_out) shape.
//
// Run manually after building the Node target:
//
//   wasm-pack build crates/chematic-wasm --target nodejs --out-dir pkg-node --release
//   node crates/chematic-wasm/tests/mcs.test.mjs

import assert from "node:assert/strict";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const repoRoot = path.resolve(__dirname, "..", "..", "..");

const wasm = await import(path.join(repoRoot, "crates/chematic-wasm/pkg-node/chematic_wasm.js"));
const { mcs_smiles_json, mcs_smiles_json_with_config, mcs_smarts_json_with_config } = wasm;

{
  const inputs = ["CCO", "CCCO"];
  const result = JSON.parse(mcs_smarts_json_with_config(
    JSON.stringify(inputs), JSON.stringify({ ringMatchesRingOnly: true, bondCountFirst: true })
  ));
  assert.equal(result.wasTimedOut, false);
  assert.equal(result.wasResourceLimited, false);
  for (const [smiles, expected] of [...inputs.map(s => [s, true]), ["C1CCOCC1", false]]) {
    const mol = wasm.parse_smiles(smiles);
    try {
      const matches = JSON.parse(wasm.smarts_match_atoms_with_chirality(result.smarts, mol, false));
      assert.equal(matches.length > 0, expected, result.smarts);
    } finally {
      mol.free();
    }
  }
}

{
  const inputs = ["C1=CC=CC=C1", "c1ccccc1"];
  const options = { bondCompare: "order", bondCountFirst: true, rdkitView: true };
  const result = JSON.parse(mcs_smarts_json_with_config(JSON.stringify(inputs), JSON.stringify(options)));
  assert.equal(result.wasTimedOut, false);
  assert.equal(result.wasResourceLimited, false);
  assert.equal(result.smarts.match(/#6/g).length, 6);
  for (const smiles of inputs) {
    const mol = wasm.parse_smiles(smiles);
    try {
      assert.ok(JSON.parse(wasm.smarts_match_atoms_with_chirality(result.smarts, mol, false)).length > 0);
    } finally {
      mol.free();
    }
  }
}

{
  const result = JSON.parse(mcs_smarts_json_with_config(
    JSON.stringify(["NO", "CO"]), JSON.stringify({ atomCompare: "any" })
  ));
  assert.match(result.smarts, /,/);
  assert.equal(result.wasTimedOut, false);
  assert.equal(result.wasResourceLimited, false);
  const constrained = JSON.parse(mcs_smarts_json_with_config(
    JSON.stringify(["[13CH3][NH3+]", "[NH3+][13CH3]"]),
    JSON.stringify({ matchIsotope: true, matchCharge: true })
  ));
  assert.match(constrained.smarts, /;13\*/);
  assert.match(constrained.smarts, /;\+1/);
  assert.equal(constrained.wasTimedOut, false);
  assert.equal(constrained.wasResourceLimited, false);
}

{
  const options = JSON.stringify({ matchChiralTag: true, bondCountFirst: true });
  const inputs = ["[C@H]1(N)CCOC1", "N[C@H]1CCOC1"];
  const result = JSON.parse(mcs_smarts_json_with_config(JSON.stringify(inputs), options));
  assert.equal(result.wasTimedOut, false);
  assert.equal(result.wasResourceLimited, false);
  assert.match(result.smarts, /@/);
  for (const [smiles, expected] of [...inputs.map(s => [s, true]), ["N[C@@H]1CCOC1", false]]) {
    const mol = wasm.parse_smiles(smiles);
    try {
      const matches = JSON.parse(wasm.smarts_match_atoms_with_chirality(result.smarts, mol, true));
      assert.equal(matches.length > 0, expected, result.smarts);
    } finally {
      mol.free();
    }
  }
  const partialInputs = ["F[C@](Cl)(Br)I", "F[C@H](Cl)Br"];
  const partial = JSON.parse(mcs_smarts_json_with_config(JSON.stringify(partialInputs), options));
  assert.equal(partial.wasTimedOut, false);
  assert.equal(partial.wasResourceLimited, false);
  assert.equal(partial.smarts.match(/#/g).length, 4);
  for (const [smiles, expected] of [...partialInputs.map(s => [s, true]), ["F[C@@H](Cl)Br", false]]) {
    const mol = wasm.parse_smiles(smiles);
    try {
      const matches = JSON.parse(wasm.smarts_match_atoms_with_chirality(partial.smarts, mol, true));
      assert.equal(matches.length > 0, expected, partial.smarts);
    } finally {
      mol.free();
    }
  }
  const isotopic = "[13CH3][C@H](C)Cl";
  const isotopeOptions = JSON.stringify({matchChiralTag: true, matchIsotope: true});
  const isotopeQuery = JSON.parse(mcs_smarts_json_with_config(JSON.stringify([isotopic, isotopic]), isotopeOptions)).smarts;
  const matching = JSON.stringify({useChirality: true, useIsotopes: true});
  for (const [smiles, expected] of [[isotopic, true], ["[13CH3][C@@H](C)Cl", false]]) {
    const mol = wasm.parse_smiles(smiles);
    try {
      assert.equal(JSON.parse(wasm.smarts_match_atoms_with_config(isotopeQuery, mol, matching)).length > 0, expected);
    } finally {
      mol.free();
    }
  }
  assert.throws(() => mcs_smarts_json_with_config(
    JSON.stringify(["[Pt@SP1](F)(Cl)(Br)I", "[Pt@SP1](F)(Cl)(Br)I"]), options
  ), /representable absolute tetrahedral stereo/);
}

{
  const inputs = JSON.stringify(["CCCCC.C12C3C1C23", "CCCCC.C12C3C1C23"]);
  const atomFirst = JSON.parse(mcs_smarts_json_with_config(
    inputs, JSON.stringify({ bondCountFirst: false })
  ));
  // Bond-first is the default, as in RDKit FindMCS (maximizeBonds=True).
  const bondFirst = JSON.parse(mcs_smarts_json_with_config(inputs, "{}"));
  assert.equal(atomFirst.smarts.match(/#6/g).length, 5);
  assert.equal(bondFirst.smarts.match(/#6/g).length, 4);
  assert.equal(bondFirst.wasTimedOut, false);
  assert.equal(bondFirst.wasResourceLimited, false);
}

// Default config (`{}`) matches the bare mcs_smiles_json's own default.
// (mcs_smiles_json returns a plain SMILES string, or the literal string
// "null" -- not JSON -- so it's compared directly, not JSON.parse'd.)
{
  const smiles = JSON.stringify(["CC(=O)Oc1ccccc1C(=O)O", "CC(=O)Nc1ccc(O)cc1"]);
  const full = JSON.parse(mcs_smiles_json_with_config(smiles, "{}"));
  const bare = mcs_smiles_json(smiles);
  assert.equal(full.smiles, bare);
  assert.equal(full.wasTimedOut, false);
  assert.equal(full.wasResourceLimited, false);
  // Regression test: qmol_to_molecule once matched only the bare
  // AtomQuery::Primitive(AtomicNum(n)) case, but at the time find_mcs's query
  // atoms were always the compound And(AtomicNum(n), Aromatic(bool)) -- so
  // every atom silently fell through to carbon. Aspirin/paracetamol's shared
  // hydroxyphenyl MCS must keep its oxygen atom.
  assert.match(full.smiles, /[Oo]/, `MCS lost its oxygen atom: ${full.smiles}`);
}

// Both result formats retain an input dummy atom.
{
  const input = JSON.stringify(["[*]O", "[*]O"]);
  const query = JSON.parse(mcs_smarts_json_with_config(input, "{}"));
  const projected = JSON.parse(mcs_smiles_json_with_config(input, "{}"));
  assert.match(query.smarts, /\[#0\]/);
  assert.match(projected.smiles, /\*/);
}

// Resource limits are distinct from timeouts and cannot be mistaken for an
// exhaustive result.
{
  const smiles = JSON.stringify(["CCC", "CCC"]);
  const result = JSON.parse(
    mcs_smiles_json_with_config(smiles, JSON.stringify({ maxSearchNodes: 0 }))
  );
  assert.equal(result.wasTimedOut, false);
  assert.equal(result.wasResourceLimited, true);
}

// No common substructure -> smiles: null, not an error.
{
  const smiles = JSON.stringify(["[He]", "[Ne]"]);
  const result = JSON.parse(mcs_smiles_json_with_config(smiles, "{}"));
  assert.equal(result.smiles, null);
  assert.equal(result.wasTimedOut, false);
}

// matchCharge:true changes the result vs the false default.
{
  const smiles = JSON.stringify(["CC(=O)[O-]", "CC(=O)O"]);
  const without = mcs_smiles_json_with_config(smiles, JSON.stringify({ matchCharge: false }));
  const withCharge = mcs_smiles_json_with_config(smiles, JSON.stringify({ matchCharge: true }));
  assert.notEqual(without, withCharge, "matchCharge:true must change the MCS result");
}

// atomCompare:"any_heavy_atom" widens the match vs the "elements" default.
{
  const smiles = JSON.stringify(["c1ccccc1", "c1ccncc1"]);
  const elements = mcs_smiles_json_with_config(smiles, JSON.stringify({ atomCompare: "elements" }));
  const anyHeavy = mcs_smiles_json_with_config(
    smiles,
    JSON.stringify({ atomCompare: "any_heavy_atom" })
  );
  assert.notEqual(elements, anyHeavy, "any_heavy_atom compare must change the MCS result");
}

// timeoutMs:0 is reported as timed out.
{
  const smiles = JSON.stringify(["CC(=O)Oc1ccccc1C(=O)O", "CC(=O)Nc1ccc(O)cc1"]);
  const result = JSON.parse(mcs_smiles_json_with_config(smiles, JSON.stringify({ timeoutMs: 0 })));
  assert.equal(result.wasTimedOut, true);
}

// Invalid atomCompare string is a real thrown error, not a silent default.
{
  const smiles = JSON.stringify(["CCO", "CCO"]);
  assert.throws(
    () => mcs_smiles_json_with_config(smiles, JSON.stringify({ atomCompare: "bogus" })),
    "invalid atomCompare must throw"
  );
}

// Unknown config field is rejected (deny_unknown_fields), not silently ignored.
{
  const smiles = JSON.stringify(["CCO", "CCO"]);
  assert.throws(
    () => mcs_smiles_json_with_config(smiles, JSON.stringify({ notAField: true })),
    "unknown config field must throw"
  );
}

// Fewer than 2 SMILES is rejected.
{
  assert.throws(
    () => mcs_smiles_json_with_config(JSON.stringify(["CCO"]), "{}"),
    "fewer than 2 SMILES must throw"
  );
}

console.log("mcs.test.mjs: all assertions passed");
