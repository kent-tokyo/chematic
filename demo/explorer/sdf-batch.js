import { preservesSourceMetadata } from './source-metadata.js';

/** Validate the SDF Worker manifest before any rows are accepted. */
export function validateSdfBatch(batch, offset, maxBatchSize) {
  if (!batch || batch.schema_version !== 1 || batch.operation !== 'sdf_records_batch'
      || !Array.isArray(batch.records) || !Number.isSafeInteger(batch.next_offset)
      || batch.offset !== offset || !Number.isSafeInteger(offset) || offset < 0
      || !Number.isSafeInteger(maxBatchSize) || maxBatchSize < 1
      || batch.records.length > maxBatchSize || batch.record_count !== batch.records.length
      || batch.next_offset !== offset + batch.records.length
      || !['partial', 'complete'].includes(batch.status)
      || (batch.status === 'partial' && batch.records.length === 0)) {
    throw new Error('SDF batch returned an invalid manifest.');
  }
  for (let i = 0; i < batch.records.length; i++) {
    const entry = batch.records[i];
    if (!entry || entry.input_index !== offset + i || !['accepted', 'rejected'].includes(entry.status)
        || (entry.status === 'accepted' && (!entry.record || typeof entry.record.smiles !== 'string'
          || typeof entry.record.name !== 'string'
          || (entry.record.properties != null && (typeof entry.record.properties !== 'object'
            || Array.isArray(entry.record.properties)
            || Object.values(entry.record.properties).some((value) => typeof value !== 'string')))
          || (entry.record.stereo_diagnostics != null && (!Array.isArray(entry.record.stereo_diagnostics)
            || entry.record.stereo_diagnostics.some((d) => !d || !Number.isSafeInteger(d.atom_idx)
              || d.atom_idx < 0 || typeof d.reason !== 'string')))))
        || (entry.status === 'rejected' && entry.record !== null)) {
      throw new Error('SDF batch returned invalid or out-of-order records.');
    }
  }
}

/** Run SDF batches while ensuring late Worker responses cannot update a newer import. */
export async function runSdfBatches({ text, signal, owns, readBatch, analyzeBatch, onBatch, yieldControl, batchSize, maxRecords = Number.MAX_SAFE_INTEGER }) {
  if (!Number.isSafeInteger(batchSize) || batchSize < 1 || !Number.isSafeInteger(maxRecords) || maxRecords < 0) {
    throw new RangeError('SDF batch size and record limit are invalid.');
  }
  let offset = 0;
  let accepted = 0;
  let rejected = 0;
  let observed = 0;
  const result = (status) => ({ status, offset, accepted, rejected, ...(status === "cancelled" ? { observed } : {}) });
  const failure = (status, error, observed) => ({...result(status), error: String(error), observed});
  for (;;) {
    if (!owns()) return result('superseded');
    if (signal.aborted) return result('cancelled');
    if (offset >= maxRecords) return result('client_record_cap');
    const requested = Math.min(batchSize, maxRecords - offset);
    let batch;
    try { batch = await readBatch(text, offset, requested); }
    catch (error) { if (!owns()) return result('superseded'); if (signal.aborted) return result('cancelled'); return failure('worker_failure', error, offset); }
    if (!owns()) return result('superseded');
    if (signal.aborted) return result('cancelled');
    try { validateSdfBatch(batch, offset, requested); }
    catch (error) { return failure('invalid_manifest', error, offset); }
    observed = batch.next_offset;
    let records;
    try { records = await analyzeBatch(batch.records, offset); }
    catch (error) { if (!owns()) return result('superseded'); if (signal.aborted) return result('cancelled'); return failure('worker_failure', error, batch.next_offset); }
    if (!owns()) return result('superseded');
    if (signal.aborted) return result('cancelled');
    if (!Array.isArray(records) || records.length !== batch.records.length
        || records.some((record, i) => !record || record.index !== batch.records[i].input_index
          || !['ok', 'error'].includes(record.status)
          || (batch.records[i].status === 'rejected' && record.status !== 'error')
          || (batch.records[i].status === 'accepted' && !preservesSourceMetadata({
            sourceProperties: batch.records[i].record.properties,
            sourceStereoDiagnostics: batch.records[i].record.stereo_diagnostics,
          }, record))
          || (batch.records[i].status === 'rejected' && typeof batch.records[i].error === 'string'
              && batch.records[i].error.trim() && record.errorMessage !== batch.records[i].error))) {
      return failure('invalid_manifest', 'SDF analysis returned invalid or out-of-order records.', batch.next_offset);
    }
    accepted += records.filter((record) => record.status === 'ok').length;
    rejected += records.filter((record) => record.status === 'error').length;
    offset = batch.next_offset;
    onBatch(records, { offset, accepted, rejected, complete: batch.status === 'complete' });
    if (batch.status === 'complete') return result('complete');
    await yieldControl();
  }
}

/** Count loaded records with at least one SDF stereochemistry diagnostic. */
export function countSdfStereoWarnings(records) {
  return records.reduce((count, record) => count + (record.sourceStereoDiagnostics?.length > 0 ? 1 : 0), 0);
}
