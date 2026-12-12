/** Store at most one SDF input inside the Worker and guard it by import ID. */
export function createSdfSession() {
  let current = null;
  return {
    open(id, text) {
      if (!Number.isSafeInteger(id) || id < 0 || typeof text !== 'string') throw new Error('Invalid SDF session.');
      current = {id, text};
    },
    get(id) {
      if (!current || current.id !== id) throw new Error('SDF session is unavailable.');
      return current.text;
    },
    close(id) {
      if (current?.id === id) current = null;
    },
  };
}
