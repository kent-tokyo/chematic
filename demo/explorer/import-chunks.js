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
    if (!Array.isArray(records) || records.length !== chunk.length
        || records.some((record, i) => !record || !['ok', 'error'].includes(record.status)
          || record.index !== (Number.isInteger(chunk[i].index) ? chunk[i].index : start + i))) {
      return outcome('worker_failure', 'Worker returned invalid or out-of-order records.');
    }
    onBatch(records);
    processed += records.length;
    await yieldControl();
  }
  return owns() ? outcome('complete') : outcome('superseded');
}
