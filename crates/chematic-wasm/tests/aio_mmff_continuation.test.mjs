import assert from 'node:assert/strict';
import { pathToFileURL } from 'node:url';
import path from 'node:path';
const modulePath = process.env.CHEMATIC_WASM_JS ?? path.resolve('crates/chematic-wasm/pkg-node/chematic_wasm.js');
const wasm = await import(pathToFileURL(modulePath).href);
const mol = wasm.add_hydrogens(wasm.parse_smiles('C[C@H](F)CCO'));
const checked = JSON.parse(mol.etkdg_v4_aio_embed_seeds_mmff_checked_json('[42,43]', 0, 1, 0, false, false));
const report = JSON.parse(mol.etkdg_v4_aio_embed_seeds_mmff_continued_json('[42,43]', 0, 1, 500, 0, false, false));
assert.deepEqual(report.initial, checked);
const pending = checked.entries.flatMap((x, i) => x.outcome === 'not_converged' ? [i] : []);
assert.ok(pending.length > 0);
assert.deepEqual(report.attempted_indices, pending);
assert.ok(report.accepted_indices.length > 0);
assert.notEqual(report.final.best_index, null);
for (const i of report.accepted_indices) {
  assert.ok(pending.includes(i));
  assert.ok(report.final.entries[i].energy <= checked.entries[i].energy + 1e-9);
}
const noop = JSON.parse(mol.etkdg_v4_aio_embed_seeds_mmff_continued_json('[42]', 0, 1, 0, 0, false, false));
assert.deepEqual(noop.initial, noop.final);
assert.deepEqual(noop.attempted_indices, []);
assert.throws(() => mol.etkdg_v4_aio_embed_seeds_mmff_continued_json('[42]', 0, 1, 10001, 0, false, false), /rdkit_embed_limit/);
console.log('ETKDGv4 MMFF continuation WASM tests passed');
