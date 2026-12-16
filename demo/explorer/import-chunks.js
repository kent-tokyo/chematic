import { preservesSourceMetadata } from './source-metadata.js';

/** Refuse incomplete, duplicated or out-of-order Worker responses. */
export function validateImportResponse(chunk, start, records) {
  if (!Array.isArray(chunk) || !Number.isSafeInteger(start) || start < 0
      || !Array.isArray(records) || records.length !== chunk.length
      || records.some((record, i) => !record || !['ok', 'error'].includes(record.status)
        || !chunk[i] || (chunk[i].index !== undefined && (!Number.isSafeInteger(chunk[i].index) || chunk[i].index < 0))
        || !Number.isSafeInteger(record.index) || record.index < 0
        || (chunk[i].sourceError && record.status !== 'error')
        || (typeof chunk[i].sourceError === 'string' && chunk[i].sourceError
            && record.errorMessage !== chunk[i].sourceError)
        || !preservesSourceMetadata(chunk[i], record)
        || record.index !== (chunk[i].index !== undefined ? chunk[i].index : start + i))
      || new Set(records.map((record) => record.index)).size !== records.length) {
    throw new Error('Worker returned invalid or out-of-order records.');
  }
}

/** Process known input in ordered Worker batches, preserving partial outcomes. */
export async function runImportChunks({ rows, chunkSize, signal, owns, parse, onBatch, yieldControl }) {
  if (!Array.isArray(rows) || !Number.isSafeInteger(chunkSize) || chunkSize < 1) {
    throw new RangeError('Import rows and chunk size are invalid.');
  }
  let processed = 0;
  const seen = new Set();
  const outcome = (status, error = null) => ({ status, processed, error });
  for (let start = 0; start < rows.length; start += chunkSize) {
    if (!owns()) return outcome('superseded');
    if (signal.aborted) return outcome('cancelled');
    const chunk = rows.slice(start, start + chunkSize);
    let records;
    try { records = await parse(chunk, start); }
    catch (error) {
      if (!owns()) return outcome('superseded');
      if (signal.aborted) return outcome('cancelled');
      return outcome('worker_failure', String(error));
    }
    if (!owns()) return outcome('superseded');
    if (signal.aborted) return outcome('cancelled');
    try {
      validateImportResponse(chunk, start, records);
      if (records.some((record) => seen.has(record.index))) throw new Error('Worker returned duplicate record indices.');
    }
    catch (error) { return outcome('worker_failure', String(error)); }
    onBatch(records);
    for (const record of records) seen.add(record.index);
    processed += records.length;
    await yieldControl();
  }
  return owns() ? outcome('complete') : outcome('superseded');
}
