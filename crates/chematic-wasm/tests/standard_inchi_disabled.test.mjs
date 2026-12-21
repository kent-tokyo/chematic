// Build with --no-default-features and pass the generated nodejs package path.
import assert from "node:assert/strict";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const packageDir = process.argv[2];
assert.ok(packageDir, "pass the feature-disabled nodejs package directory");
const wasm = await import(pathToFileURL(resolve(packageDir, "chematic_wasm.js")));
for (const name of ["standard_inchi_from_smiles", "standard_inchikey_from_smiles"]) {
  assert.throws(() => wasm[name]("CCO"), /requires the standard-inchi feature/);
}
