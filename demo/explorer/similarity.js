// Record an individual similarity failure instead of silently treating it as
// a missing score. Each new search replaces both fields.
export function scoreSimilarity(record, referenceSmiles, tanimotoSmiles) {
  try {
    record.similarity = tanimotoSmiles(referenceSmiles, record.canonicalSmiles);
    record.similarityError = null;
    return true;
  } catch (error) {
    record.similarity = null;
    record.similarityError = typeof error === 'string' ? error : String(error);
    return false;
  }
}

/** Format completed and cancelled similarity work without calling it complete. */
export function formatSimilarityOutcome(processed, total, failed, cancelled) {
  if (![processed, total, failed].every((n) => Number.isInteger(n) && n >= 0)
      || processed > total || failed > processed || (!cancelled && processed !== total)) {
    throw new RangeError('invalid similarity outcome');
  }
  if (cancelled) return `Similarity search cancelled: ${processed}/${total} processed, ${failed} failed; ${total - processed} not processed.`;
  return `Similarity search complete: ${processed - failed} scored, ${failed} failed (ECFP4, radius 2, 2048 bits).`;
}
