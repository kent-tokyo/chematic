import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const wasm = require(process.argv[2] ?? process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));
for (const input of ['*C', '[13*H-]C', 'C[*]N']) {
  const source = wasm.parse_smiles(input);
  const encoded = wasm.to_moljson(source);
  const decoded = wasm.mol_from_moljson(encoded);
  try {
    assert.ok(JSON.parse(encoded).atoms.some(atom => atom.element === '*'));
    assert.equal(decoded.canonical_smiles(), source.canonical_smiles());
    assert.equal(wasm.convert_common_format(encoded, 'moljson', 'smiles'), source.canonical_smiles());
  } finally {
    decoded.free();
    source.free();
  }
}
console.log('MolJSON wildcard roundtrips passed');
