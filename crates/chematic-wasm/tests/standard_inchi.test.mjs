// Standard IUPAC InChI in WASM (feature `standard-inchi`): the vendored IUPAC
// InChI library compiled to wasm32 must give exactly the native build's
// strings. The fixture holds native results for 500 molecules.

import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const repoRoot = path.resolve(__dirname, "..", "..", "..");
const wasm = await import(path.join(repoRoot, "crates/chematic-wasm/pkg-node/chematic_wasm.js"));
const fixture = JSON.parse(
  readFileSync(path.join(__dirname, "data/standard_inchi_native.json"), "utf8"),
);

// IUPAC reference values.
assert.equal(
  wasm.standard_inchi_from_smiles("Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
  "InChI=1S/C8H10N4O2/c1-10-4-9-6-5(10)7(13)12(3)8(14)11(6)2/h4H,1-3H3",
);
assert.equal(
  wasm.standard_inchikey_from_smiles("Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
  "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
);
assert.equal(wasm.standard_inchikey_from_smiles("CCO"), "LFQSCWFLJHTTHZ-UHFFFAOYSA-N");
assert.equal(
  wasm.standard_inchi_from_smiles("C[C@H](N)C(=O)O"),
  "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1",
);

// The non-standard pure-Rust output stays distinguishable.
assert.ok(wasm.inchi_from_smiles("CCO").startsWith("InChI=1/"));

// MolHandle methods give the same strings.
const caffeine = wasm.parse_smiles("Cn1cnc2c1c(=O)n(C)c(=O)n2C");
assert.equal(caffeine.to_standard_inchikey(), "RYYVLZVUVIJVGH-UHFFFAOYSA-N");
assert.equal(
  caffeine.to_standard_inchi(),
  wasm.standard_inchi_from_smiles("Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
);
caffeine.free();

// Errors throw instead of returning a string.
assert.throws(() => wasm.standard_inchi_from_smiles("C1CC"));
assert.throws(() => wasm.standard_inchikey_from_smiles("not smiles"));

// The format hub can now write InChI and InChIKey in WASM too.
assert.equal(
  wasm.convert_formats("CCO", "smi", "inchikey", undefined, false, true).trim(),
  "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
);

// Same strings as the native build on 500 molecules.
assert.equal(fixture.cases.length, 500);
const mismatches = fixture.cases.filter(
  ({ smiles, inchi, inchikey }) =>
    wasm.standard_inchi_from_smiles(smiles) !== inchi ||
    wasm.standard_inchikey_from_smiles(smiles) !== inchikey,
);
assert.deepEqual(mismatches, []);

console.log("standard_inchi: ok");
