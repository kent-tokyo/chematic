/** Apply one PAINS batch only after validating every returned record. */
export function applyPainsResults(chunk, results) {
  if (!Array.isArray(chunk) || !Array.isArray(results) || results.length !== chunk.length
      || new Set(chunk.map((item) => item?.index)).size !== chunk.length
      || results.some((r, i) => !r || !chunk[i] || !chunk[i].descriptors || r.index !== chunk[i].index
        || (r.error == null && (typeof r.painsPasses !== 'boolean' || !Array.isArray(r.painsAlerts)
          || !r.painsAlerts.every((a) => typeof a === 'string')))
        || (r.error != null && (typeof r.error !== 'string' || !r.error)))) {
    throw new Error('Worker returned invalid PAINS results.');
  }
  for (let i = 0; i < chunk.length; i++) {
    const result = results[i];
    chunk[i].descriptors.painsPasses = result.error ? null : result.painsPasses;
    chunk[i].painsAlerts = result.error ? [] : result.painsAlerts;
    chunk[i].painsError = result.error || null;
  }
}
