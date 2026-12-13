/** Refuse incomplete, duplicated or out-of-order Worker responses. */
export function validateImportResponse(chunk, start, records) {
  if (!Array.isArray(records) || records.length !== chunk.length
      || records.some((record, i) => !record || !['ok', 'error'].includes(record.status)
        || record.index !== (Number.isInteger(chunk[i].index) ? chunk[i].index : start + i))) {
    throw new Error('Worker returned invalid or out-of-order records.');
  }
}

/** Process known input in ordered Worker batches, preserving partial outcomes. */
export async function runImportChunks({ rows, chunkSize, signal, owns, parse, onBatch, yieldControl }) {
  let processed = 0;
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
    try { validateImportResponse(chunk, start, records); }
    catch (error) { return outcome('worker_failure', String(error)); }
    onBatch(records);
    processed += records.length;
    await yieldControl();
  }
  return owns() ? outcome('complete') : outcome('superseded');
}
