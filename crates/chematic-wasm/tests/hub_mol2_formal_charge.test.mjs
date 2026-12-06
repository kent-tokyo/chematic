// Run against pkg-node, or set CHEMATIC_WASM_MODULE to another Node build.
import assert from 'node:assert/strict';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const here = path.dirname(fileURLToPath(import.meta.url));
const modulePath = process.env.CHEMATIC_WASM_MODULE || path.join(here, '../pkg-node/chematic_wasm.js');
const wasm = await import(pathToFileURL(path.resolve(modulePath)).href);

for (const [smiles, charge] of [['[CH3-]', -1], ['[CH3+]', 1]]) {
  const text = wasm.convert_formats(smiles, 'smi', 'mol2', undefined, false, true);
  assert.match(text, new RegExp(`AtomExpr ${charge}\\n`));
  assert.match(text, new RegExp(`charge ${charge}\\n`));
}

const formate = wasm.convert_formats('[O-]C=O', 'smi', 'mol2', undefined, false, true);
assert.match(formate, /AtomExpr -1\n/);
const bonds = formate.split('@<TRIPOS>BOND\n')[1].split('@<TRIPOS>')[0]
  .trim().split('\n').map(line => line.trim().split(/\s+/)[3]);
assert.deepEqual(bonds.sort(), ['1', '1', '2']);
console.log('MOL2 formal charge WASM checks passed');
