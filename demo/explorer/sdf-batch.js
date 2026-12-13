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
          || typeof entry.record.name !== 'string'))
        || (entry.status === 'rejected' && entry.record !== null)) {
      throw new Error('SDF batch returned invalid or out-of-order records.');
    }
  }
}
