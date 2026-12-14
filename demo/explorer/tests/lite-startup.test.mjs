import assert from 'node:assert/strict';
import { createRetryableLoader } from '../wasm-loader.js';
import { validateWorkerAnalysis, validateWorkerRequest } from '../worker-validation.js';
import { applyFilters } from '../table.js';
import { exportToCsv } from '../export.js';

let calls = 0;
const load = createRetryableLoader(async () => { calls++; if (calls === 1) throw new Error('network'); return { ok: true }; });
await assert.rejects(Promise.all([load(), load()]), /network/);
assert.equal(calls, 1);
const [a, b] = await Promise.all([load(), load()]);
assert.equal(a, b);
assert.equal(calls, 2);
const descriptors = { mw: 12, logP: -2, tpsa: 0, hbd: 0, hba: 0, rotatableBonds: 0,
  qed: .5, lipinskiPasses: true, painsPasses: null };
assert.doesNotThrow(() => validateWorkerAnalysis(descriptors, [], { allowPendingPains: true }));
assert.throws(() => validateWorkerAnalysis(descriptors, []), /painsPasses/);
assert.doesNotThrow(() => validateWorkerRequest({ type: 'pains', requestId: 1, records: [{ index: 5, smiles: 'C' }] }));
assert.throws(() => validateWorkerRequest({ type: 'pains', requestId: 1, records: [{ smiles: 'C' }] }), /index/);
assert.throws(() => validateWorkerRequest({ type: 'pains', requestId: 1, records: [{ index: 5, smiles: 'C' }, { index: 5, smiles: 'N' }] }), /Duplicate/);
const row = { index: 5, name: 'test', inputSmiles: 'C', canonicalSmiles: 'C', formula: 'CH4', status: 'ok', descriptors, painsAlerts: [], similarity: null };
assert.equal(applyFilters([row], { painsPass: true }).length, 0);
assert.match(exportToCsv([{ ...row, painsError: 'failure' }]), /failure/);
row.descriptors.painsPasses = true;
assert.equal(applyFilters([row], { painsPass: true }).length, 1);
console.log('Lite startup tests passed');

const { applyPainsResults } = await import('../pains-results.js');
const rows = [{ index: 1, descriptors: { painsPasses: null } }, { index: 2, descriptors: { painsPasses: null } }];
assert.throws(() => applyPainsResults(rows, [{ index: 1, painsPasses: true, painsAlerts: [] }, { index: 99, painsPasses: true, painsAlerts: [] }]));
assert.equal(rows[0].descriptors.painsPasses, null);
applyPainsResults(rows, [{ index: 1, painsPasses: true, painsAlerts: [] }, { index: 2, error: 'not evaluated' }]);
assert.equal(rows[0].descriptors.painsPasses, true);
assert.equal(rows[1].descriptors.painsPasses, null);
assert.equal(rows[1].painsError, 'not evaluated');
