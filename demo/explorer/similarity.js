// Record an individual similarity failure instead of silently treating it as
// a missing score. Each new search replaces both fields.
export function scoreSimilarity(record, referenceSmiles, tanimotoSmiles) {
  try {
    const similarity = tanimotoSmiles(referenceSmiles, record.canonicalSmiles);
    if (typeof similarity !== 'number' || !Number.isFinite(similarity) || similarity < 0 || similarity > 1) {
      throw new Error('Similarity result must be a finite number between 0 and 1.');
    }
    record.similarity = similarity;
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
  if (typeof cancelled !== 'boolean' || ![processed, total, failed].every((n) => Number.isSafeInteger(n) && n >= 0)
      || processed > total || failed > processed || (!cancelled && processed !== total)) {
    throw new RangeError('invalid similarity outcome');
  }
  if (cancelled) return `Similarity search cancelled: ${processed}/${total} processed, ${failed} failed; ${total - processed} not processed.`;
  return `Similarity search complete: ${processed - failed} scored, ${failed} failed (ECFP4, radius 2, 2048 bits).`;
}
