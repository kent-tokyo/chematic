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
