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
