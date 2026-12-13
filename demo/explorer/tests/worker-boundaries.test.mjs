import assert from 'node:assert/strict';
import { validateWorkerAnalysis, validateWorkerRequest, WORKER_MAX_BATCH_ITEMS } from '../worker-validation.js';

const valid = { mw: 12, logP: -2, tpsa: 0, hbd: 0, hba: 0, rotatableBonds: 0,
  qed: .5, lipinskiPasses: true, painsPasses: false };
assert.doesNotThrow(() => validateWorkerAnalysis(valid, []));
for (const key of ['mw', 'tpsa']) {
  assert.throws(() => validateWorkerAnalysis({ ...valid, [key]: -1 }, []), new RegExp(key));
  assert.doesNotThrow(() => validateWorkerAnalysis({ ...valid, [key]: 0 }, []));
}
for (const key of ['hbd', 'hba', 'rotatableBonds']) {
  for (const value of [-1, 1.5, Number.MAX_SAFE_INTEGER + 1, NaN, Infinity]) {
    assert.throws(() => validateWorkerAnalysis({ ...valid, [key]: value }, []), new RegExp(key));
  }
  assert.doesNotThrow(() => validateWorkerAnalysis({ ...valid, [key]: 1 }, []));
}
for (const value of [-0.01, 1.01, NaN, Infinity]) assert.throws(() => validateWorkerAnalysis({ ...valid, qed: value }, []), /qed/);
for (const value of [0, 1]) assert.doesNotThrow(() => validateWorkerAnalysis({ ...valid, qed: value }, []));
assert.doesNotThrow(() => validateWorkerAnalysis({ ...valid, logP: -500 }, ['alert']));
assert.throws(() => validateWorkerAnalysis(valid, [null]), /PAINS/);
assert.throws(() => validateWorkerAnalysis({ ...valid, lipinskiPasses: 1 }, []), /lipinskiPasses/);

const parse = { type: 'parse', requestId: 1, startIndex: 0, records: [{ smiles: 'C' }, { smiles: '', sourceError: 'invalid', index: 8, sourceLine: 3 }] };
const requestCases = [
  null, [], {}, { ...parse, requestId: 0 }, { ...parse, requestId: 1.5 },
  { ...parse, requestId: Number.MAX_SAFE_INTEGER + 1 }, { ...parse, type: 'unknown' },
  { ...parse, records: null }, { ...parse, records: Array(WORKER_MAX_BATCH_ITEMS + 1).fill({ smiles: 'C' }) },
  { ...parse, startIndex: -1 }, { ...parse, startIndex: Number.MAX_SAFE_INTEGER },
  { ...parse, records: [null] }, { ...parse, records: [{ smiles: 1 }] },
  { ...parse, records: [{ smiles: 'C', name: 2 }] }, { ...parse, records: [{ smiles: 'C', sourceError: {} }] },
  { ...parse, records: [{ smiles: 'C', index: -1 }] }, { ...parse, records: [{ smiles: 'C', index: 1.5 }] },
  { ...parse, records: [{ smiles: 'C', sourceLine: 0 }] }, { ...parse, records: [{ smiles: 'C', sourceLine: NaN }] },
  { ...parse, records: [{ smiles: 'C', sourceProperties: { ID: 2 } }] },
  { ...parse, records: [{ smiles: 'C', sourceProperties: new Map() }] },
  { ...parse, records: [{ smiles: 'C', sourceStereoDiagnostics: {} }] },
  { ...parse, records: [{ smiles: 'C', sourceStereoDiagnostics: [{ atom_idx: -1, reason: 'bad' }] }] },
  { ...parse, records: [{ smiles: 'C', sourceStereoDiagnostics: [{ atom_idx: 0, reason: 4 }] }] },
  { ...parse, records: [{ smiles: 'C', index: 1 }, { smiles: 'N' }] },
  { type: 'sdf-open', requestId: 1, session: -1, sdf: '' },
  { type: 'sdf-open', requestId: 1, session: 0, sdf: null },
  { type: 'sdf-close', requestId: 1, session: NaN },
  { type: 'sdf-batch', requestId: 1, session: -1, offset: 0, batchSize: 1 },
  { type: 'sdf-batch', requestId: 1, session: 0, offset: -1, batchSize: 1 },
  { type: 'sdf-batch', requestId: 1, session: 0, offset: 0, batchSize: 0 },
  { type: 'sdf-batch', requestId: 1, session: 0, offset: 0, batchSize: 1025 },
  { type: 'sdf-batch', requestId: 1, session: 0, offset: 0xffff_ffff, batchSize: 1 },
];
for (const request of requestCases) assert.throws(() => validateWorkerRequest(request));
for (const request of [parse, { type: 'init', requestId: 1 },
  { type: 'sdf-open', requestId: 1, session: 0, sdf: '' },
  { type: 'sdf-close', requestId: 1, session: 0 },
  { ...parse, records: [{ smiles: 'C', sourceProperties: { ID: '123' }, sourceStereoDiagnostics: [{ atom_idx: 0, reason: 'warning' }] }] },
  { type: 'sdf-batch', requestId: 1, session: 0, offset: 0, batchSize: 1024 },
  { type: 'sdf-batch', requestId: 1, sdf: '', offset: 0, batchSize: 1 },
]) assert.doesNotThrow(() => validateWorkerRequest(request));

// Exercise the actual Worker dispatch and its error envelope without fetching WASM.
const messages = [];
globalThis.self = { postMessage: (message) => messages.push(message) };
await import('../worker.js');
await self.onmessage({ data: null });
assert.equal(messages.at(-1).type, 'error');
await self.onmessage({ data: { type: 'parse', requestId: 7, startIndex: 0, records: [{}] } });
assert.equal(messages.at(-1).requestId, 7);
assert.match(messages.at(-1).message, /SMILES/);
await self.onmessage({ data: { type: 'sdf-open', requestId: 8, session: 1, sdf: 'source' } });
assert.deepEqual(messages.at(-1), { type: 'sdf-opened', requestId: 8 });
await self.onmessage({ data: { type: 'sdf-close', requestId: 9, session: 1 } });
assert.deepEqual(messages.at(-1), { type: 'sdf-closed', requestId: 9 });
console.log('Worker boundary tests passed');
