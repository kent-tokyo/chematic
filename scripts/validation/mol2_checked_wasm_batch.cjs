// Batch driver for distributed_mol2_checked_parity.py: reads a JSON array of
// SMILES on stdin and prints a JSON array of convert_to_mol2_checked_json
// results (or {"error": ...}) from the chematic WASM package (nodejs target).
// Usage: node mol2_checked_wasm_batch.cjs PKG_DIR < smiles.json
const path = require('node:path');
const fs = require('node:fs');
const w = require(path.resolve(process.argv[2], 'chematic_wasm.js'));
const smiles = JSON.parse(fs.readFileSync(0, 'utf8'));
const out = smiles.map((s) => {
  try {
    return JSON.parse(w.convert_to_mol2_checked_json(s + '\n', 'smiles', undefined, false, true, 42, 2, true));
  } catch (e) {
    return {error: String(e)};
  }
});
process.stdout.write(JSON.stringify(out));
