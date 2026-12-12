import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));
for (const smiles of ['[*H]C', '[13*H-]C', 'C[*H2]', '[*H]=O', '[*H]#N', '[*H13]C']) {
  const source = wasm.parse_smiles(smiles);
  const decoded = wasm.mol_from_sdf_block(wasm.to_mol_block(source));
  try {
    assert.equal(decoded.canonical_smiles(), source.canonical_smiles(), smiles);
  } finally {
    decoded.free();
    source.free();
  }
}
console.log('V2000 wildcard hydrogen roundtrips passed');
