// Run against a wasm-pack nodejs build; override the module path if needed.
import assert from 'node:assert/strict';
import { pathToFileURL } from 'node:url';
import path from 'node:path';
import fs from 'node:fs';
const pythonReference = process.env.CHEMATIC_PY_REFERENCE_JSON ? JSON.parse(fs.readFileSync(process.env.CHEMATIC_PY_REFERENCE_JSON, 'utf8')) : null;
const modulePath = process.env.CHEMATIC_WASM_JS ?? path.resolve('crates/chematic-wasm/pkg-node/chematic_wasm.js');
const wasm = await import(pathToFileURL(modulePath).href);
for (const smiles of ['CCCCO', 'CC#CC', 'C[C@H](F)Cl', 'F/C=C/F']) {
  const mol = wasm.add_hydrogens(wasm.parse_smiles(smiles));
  const coords = JSON.parse(mol.etkdg_v4_aio_embed_json(42, 0, false));
  assert.equal(coords.length, mol.atom_count());
  assert.ok(coords.every(p => p.length === 3 && p.every(Number.isFinite)));
  assert.deepEqual(coords, JSON.parse(mol.etkdg_v4_aio_embed_json(42, 0, false)));
  const fused = JSON.parse(mol.etkdg_v4_aio_embed_fused_json(42, 0, false));
  assert.equal(fused.length, mol.atom_count());
  assert.ok(fused.flat().every(Number.isFinite));
  assert.deepEqual(fused, JSON.parse(mol.etkdg_v4_aio_embed_fused_json(42, 0, false)));
  if (pythonReference) {
    const expected = pythonReference[smiles];
    const delta = Math.max(...coords.flatMap((point, i) => point.map((v, k) => Math.abs(v - expected[i][k]))));
    assert.ok(delta < 1e-6, `${smiles}: Python/WASM max delta ${delta}`);
    console.log(`${smiles}: Python/WASM max delta ${delta}`);
  }
  mol.free();
}
const mol = wasm.add_hydrogens(wasm.parse_smiles('CCCCO'));
const corrected = JSON.parse(mol.etkdg_v4_aio_embed_json(42, 0, true));
assert.ok(corrected.flat().every(Number.isFinite));
assert.throws(() => mol.etkdg_v4_aio_embed_json(-1, 0, false), /rdkit_compatibility_error/);
assert.throws(() => mol.etkdg_v4_aio_embed_json(42, 1_000_001, false), /rdkit_embed_limit/);
const fragments = wasm.add_hydrogens(wasm.parse_smiles('C.C'));
assert.throws(() => fragments.etkdg_v4_aio_embed_json(42, 0, false), /rdkit_compatibility_error/);
console.log('ETKDGv4 all-in-one WASM binding tests passed');
