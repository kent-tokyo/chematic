/** Check source metadata survives the Worker round trip before publishing a row. */
export function preservesSourceMetadata(raw, result) {
  try {
    for (const key of ['sourceLine', 'sourceProperties', 'sourceStereoDiagnostics']) {
      if (raw[key] != null && JSON.stringify(raw[key]) !== JSON.stringify(result[key])) return false;
    }
    return true;
  } catch (_) {
    return false;
  }
}
