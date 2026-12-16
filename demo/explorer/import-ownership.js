// Worker/file promises cannot be cancelled once issued. Suppress late values
// and late errors after another operation has taken ownership of the page.
export const SUPERSEDED = Symbol('superseded');
export async function awaitOwned(promise, owns) {
  try {
    const value = await promise;
    return owns() ? value : SUPERSEDED;
  } catch (error) {
    if (!owns()) return SUPERSEDED;
    throw error;
  }
}

/** Cancel an incomplete file reader on abort, without leaking rejected promises. */
export function trackReaderCancellation(reader, signal) {
  let cancelled = false;
  const cancel = () => {
    if (cancelled) return;
    cancelled = true;
    try { Promise.resolve(reader.cancel()).catch(() => {}); } catch (_) { /* already closed */ }
  };
  signal.addEventListener('abort', cancel, { once: true });
  if (signal.aborted) cancel();
  return { cancel, dispose: () => signal.removeEventListener('abort', cancel) };
}
