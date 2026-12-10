// Batch driver for distributed_standard_inchi_parity.py: reads a JSON array of
// SMILES on stdin and prints, for each, the standard InChI and InChIKey
// (standard_inchi_from_smiles / standard_inchikey_from_smiles), the hub
// conversion (convert_formats smiles -> inchi) and the pure-Rust non-standard
// identifiers (inchi_from_smiles / inchikey_from_smiles) of the chematic WASM
// package (nodejs target). Errors are returned as {"error": ...}.
// Usage: node standard_inchi_wasm_batch.cjs PKG_DIR < smiles.json
const path = require('node:path');
const fs = require('node:fs');
const w = require(path.resolve(process.argv[2], 'chematic_wasm.js'));
const smiles = JSON.parse(fs.readFileSync(0, 'utf8'));
const call = (f) => {
  try {
    return f();
  } catch (e) {
    return {error: String(e)};
  }
};
const out = smiles.map((s) => ({
  inchi: call(() => w.standard_inchi_from_smiles(s)),
  key: call(() => w.standard_inchikey_from_smiles(s)),
  hub: call(() => w.convert_formats(s + '\n', 'smiles', 'inchi', undefined, false, true).trim()),
  nonstandard: call(() => w.inchi_from_smiles(s)),
  nonstandard_key: call(() => w.inchikey_from_smiles(s)),
}));
process.stdout.write(JSON.stringify(out));
