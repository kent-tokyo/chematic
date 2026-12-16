import test from 'node:test';
import assert from 'node:assert/strict';
import { scoreSimilarity, formatSimilarityOutcome } from '../similarity.js';
import { createWorkerBroker } from '../worker-broker.js';
import { runImportChunks, validateImportResponse } from '../import-chunks.js';
import { runSdfBatches } from '../sdf-batch.js';
import { summarizeKnownLengthBatch, summarizeStreamingBatch, formatBatchOutcome, formatStreamingBatchOutcome } from '../batch-accounting.js';
import { applyFilters, buildComparator } from '../table.js';

test('invalid similarity results become visible failures and a later valid result clears the failure', () => {
  const record = {canonicalSmiles: 'CC', similarity: 0.8};
  for (const bad of [NaN, Infinity, -0.1, 1.1, null, '0.5']) {
    assert.equal(scoreSimilarity(record, 'C', () => bad), false);
    assert.equal(record.similarity, null);
    assert.match(record.similarityError, /finite number/);
  }
  assert.equal(scoreSimilarity(record, 'C', () => 0), true);
  assert.equal(record.similarity, 0);
  assert.equal(record.similarityError, null);
  assert.throws(() => formatSimilarityOutcome(0, 1, 0, 'yes'), /invalid/);
});

test('broker owns its request identifiers and rejects wrong response kinds', async () => {
  const posted = [];
  const broker = createWorkerBroker({postMessage: message => posted.push(message), terminate() {}});
  const pending = broker.request('parse', {requestId: 100, type: 'init'});
  assert.equal(posted[0].type, 'parse');
  assert.equal(posted[0].requestId, 1);
  broker.receive({requestId: 1, type: 'ready'});
  await assert.rejects(pending, /unexpected response/);
  await assert.rejects(broker.request('unknown'), /Unsupported/);
  const failure = broker.request('parse');
  broker.receive({requestId: posted[1].requestId, type: 'error'});
  await assert.rejects(failure, /Worker failed/);
  broker.close();
});

test('chunk validation rejects invalid indices, duplicates and promoted source errors', () => {
  assert.throws(() => validateImportResponse([{index: -1}], 0, [{index: -1, status: 'ok'}]), /invalid/);
  assert.throws(() => validateImportResponse([{index: 1}, {index: 1}], 0,
    [{index: 1, status: 'ok'}, {index: 1, status: 'ok'}]), /invalid/);
  assert.throws(() => validateImportResponse([{sourceError: 'bad CSV'}], 0, [{index: 0, status: 'ok'}]), /invalid/);
  assert.throws(() => validateImportResponse([{sourceError: 'bad CSV'}], 0, [{index: 0, status: 'error', errorMessage: 'different'}]), /invalid/);
  assert.doesNotThrow(() => validateImportResponse([{sourceError: 'bad CSV'}], 0, [{index: 0, status: 'error', errorMessage: 'bad CSV'}]));
  assert.throws(() => validateImportResponse([{sourceLine: 4}], 0, [{index: 0, status: 'ok', sourceLine: 5}]), /invalid/);
  assert.throws(() => validateImportResponse([{sourceProperties: {ID: 'a'}}], 0, [{index: 0, status: 'ok'}]), /invalid/);
  assert.doesNotThrow(() => validateImportResponse([{sourceProperties: {ID: 'a'}}], 0, [{index: 0, status: 'ok', sourceProperties: {ID: 'a'}}]));
  const diagnostic = [{atom_idx: 1, reason: 'unknown'}];
  assert.throws(() => validateImportResponse([{sourceStereoDiagnostics: diagnostic}], 0, [{index: 0, status: 'ok', sourceStereoDiagnostics: []}]), /invalid/);
  assert.doesNotThrow(() => validateImportResponse([{sourceStereoDiagnostics: diagnostic}], 0, [{index: 0, status: 'ok', sourceStereoDiagnostics: diagnostic}]));
});

test('chunks reject zero size and duplicates across batches without committing the duplicate', async () => {
  const signal = new AbortController().signal;
  const common = {rows: [{index: 1}, {index: 1}], signal, owns: () => true,
    parse: async (chunk) => chunk.map((r) => ({index: r.index, status: 'ok'})),
    onBatch: () => {}, yieldControl: async () => {}};
  await assert.rejects(runImportChunks({...common, chunkSize: 0}), /chunk size/);
  const outcome = await runImportChunks({...common, chunkSize: 1});
  assert.equal(outcome.status, 'worker_failure');
  assert.equal(outcome.processed, 1);
  assert.match(outcome.error, /duplicate/);
});

test('SDF import rejects invalid limits and cannot promote rejected records', async () => {
  const args = {text: '', signal: new AbortController().signal, owns: () => true, batchSize: 1,
    readBatch: async () => ({schema_version: 1, operation: 'sdf_records_batch', offset: 0,
      next_offset: 1, record_count: 1, status: 'complete',
      records: [{input_index: 0, status: 'rejected', record: null, error: 'bad SDF'}]}),
    analyzeBatch: async () => [{index: 0, status: 'ok'}], onBatch: () => {}, yieldControl: async () => {}};
  await assert.rejects(runSdfBatches({...args, batchSize: 0}), /invalid/);
  await assert.rejects(runSdfBatches({...args, maxRecords: -1}), /invalid/);
  const outcome = await runSdfBatches(args);
  assert.equal(outcome.status, 'invalid_manifest');
  assert.equal(outcome.offset, 0);
  assert.equal(outcome.observed, 1);
  const lostReason = await runSdfBatches({...args, analyzeBatch: async () => [{index: 0, status: 'error', errorMessage: 'different'}]});
  assert.equal(lostReason.status, 'invalid_manifest');
  const retained = await runSdfBatches({...args, analyzeBatch: async () => [{index: 0, status: 'error', errorMessage: 'bad SDF'}]});
  assert.equal(retained.status, 'complete');
  const source = {schema_version: 1, operation: 'sdf_records_batch', offset: 0,
    next_offset: 1, record_count: 1, status: 'complete', records: [{input_index: 0,
      status: 'accepted', record: {smiles: 'C', name: 'x', properties: {ID: 'a'}}}]};
  const lost = await runSdfBatches({...args, readBatch: async () => source,
    analyzeBatch: async () => [{index: 0, status: 'ok'}]});
  assert.equal(lost.status, 'invalid_manifest');
  const saved = await runSdfBatches({...args, readBatch: async () => source,
    analyzeBatch: async () => [{index: 0, status: 'ok', sourceProperties: {ID: 'a'}}]});
  assert.equal(saved.status, 'complete');
});

test('batch counts and incomplete reasons are validated', () => {
  assert.throws(() => summarizeKnownLengthBatch({inputCount: Number.MAX_SAFE_INTEGER + 1, completedCount: 0, terminalReason: 'cancelled'}));
  assert.throws(() => summarizeStreamingBatch({observedInputCount: 1, completedCount: 0, streamComplete: false, terminalReason: ''}));
  const known = summarizeKnownLengthBatch({inputCount: 1, completedCount: 1});
  assert.throws(() => formatBatchOutcome(known, {acceptedCount: -1, rejectedCount: 2}));
  const stream = summarizeStreamingBatch({observedInputCount: 1, completedCount: 1, streamComplete: true});
  assert.throws(() => formatStreamingBatchOutcome(stream, {acceptedCount: 0.5, rejectedCount: 0.5}));
});

test('numeric filters and sort reject nonfinite observations', () => {
  const good = {index: 0, status: 'ok', name: 'A', descriptors: {mw: 10, logP: 0, tpsa: 3, qed: 0.5}, similarity: 0.7};
  const bad = {...good, index: 1, descriptors: {...good.descriptors, mw: NaN}, similarity: NaN};
  assert.deepEqual(applyFilters([good, bad], {mwMin: 1}), [good]);
  assert.deepEqual(applyFilters([good], {mwMin: 'bad'}), []);
  assert.deepEqual(applyFilters([good, bad], {similarityMin: 0.2}), [good]);
  const stale = {...good, status: 'error', similarity: 0.9};
  assert.deepEqual(applyFilters([good, stale], {similarityMin: 0.2}), [good]);
  assert.deepEqual(applyFilters([good], {qedMin: 'bad'}), []);
  assert.deepEqual([bad, good].sort(buildComparator('similarity', 'desc')), [good, bad]);
  assert.deepEqual([bad, good].sort(buildComparator('similarity', 'asc')), [good, bad]);
});
