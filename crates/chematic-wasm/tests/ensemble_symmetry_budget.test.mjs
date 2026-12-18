import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');
const config = {
  perConformer: {embedSeed: 7, maxAttempts: 1, embedTimeoutMs: null,
    useExpTorsions: false, useSmallRingTorsions: false, useMacrocycleTorsions: false,
    useMacrocycle14Bounds: false, includeLegacyTorsionHeuristic: false,
    stereoPolicy: 'ignore', failOnUnevaluableStereo: false, forceFieldPolicy: 'none',
    forceFieldMaxIterations: 200, gateMmff94TorsionOop: false,
    gateMmff94StretchBend: false, ringTorsionPolicy: 'fail_closed', totalTimeoutMs: null},
  count: 2, baseSeed: 42, rmsdThreshold: 1e6,
  useSymmetricRmsdPruning: true, ensembleTimeoutMs: null,
};
const input = JSON.stringify(['CCO', 'CC(C)(C)c1cc(O)c(C(C)(C)C)cc1O']);
const call = c => JSON.parse(w.embed_smiles_batch_v2_json(input, JSON.stringify(c), true));
assert.equal(call(config).results[1].ok, true);
const identityWitness = call({...config, maxSymmetryMappings: 1, maxSymmetryVisits: 1});
assert.equal(identityWitness.results[1].ok, true);
assert.equal(identityWitness.results[1].result.conformers.length, 1);
const limited = call({...config, rmsdThreshold: 0.5, maxSymmetryMappings: 1, maxSymmetryVisits: 1});
assert.equal(limited.results[0].ok, true);
assert.equal(limited.results[1].ok, false);
assert.match(limited.results[1].error, /symmetry-aware pruning exceeded/);
assert.equal(call({...config, maxSymmetryMappings: 0}).ok, false);
assert.equal(call({...config, maxSymmetryVisits: 100_000_001}).ok, false);
console.log('WASM ensemble symmetry budget: OK');
