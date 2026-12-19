// Build: wasm-pack build crates/chematic-wasm --target nodejs --dev --out-dir <dir>
// Run: CHEMATIC_WASM_MODULE=/absolute/dir/chematic_wasm.js node crates/chematic-wasm/tests/conformer_batch.test.mjs
import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
const wasm = createRequire(import.meta.url)(
  process.env.CHEMATIC_WASM_MODULE
    ?? process.env.CHEMATIC_WASM_NODE
    ?? '../pkg-node/chematic_wasm.js',
);
const config = JSON.stringify({
  perConformer: {embedSeed:7, maxAttempts:8, embedTimeoutMs:null,
    useExpTorsions:false, useSmallRingTorsions:false, useMacrocycleTorsions:false,
    useMacrocycle14Bounds:false, includeLegacyTorsionHeuristic:false,
    stereoPolicy:'ignore', failOnUnevaluableStereo:false, forceFieldPolicy:'none',
    forceFieldMaxIterations:200, gateMmff94TorsionOop:false, gateMmff94StretchBend:false,
    ringTorsionPolicy:'fail_closed', totalTimeoutMs:null},
  count:2, baseSeed:42, rmsdThreshold:0.5, useSymmetricRmsdPruning:true, ensembleTimeoutMs:null,
});
const run = () => JSON.parse(wasm.embed_smiles_batch_v2_json(JSON.stringify(['CCO','C1CC','O']), config, true));
const a=run(), b=run();
assert.deepEqual(a,b);
assert.equal(a.ok,true);
assert.equal(a.results[0].atomSymbols.length,9);
assert.equal(a.results[0].result.conformers[0].length,9);
assert.equal(a.results[1].ok,false);
assert.equal(a.results[1].stage,'parse');
assert.equal(a.results[2].ok,true);
assert.equal(JSON.parse(wasm.embed_smiles_batch_v2_json('[]',config,true)).ok,false);
console.log('WASM batch conformer smoke passed');
