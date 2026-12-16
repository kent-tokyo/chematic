/** Memoize an asynchronous module load and permit a later retry after failure. */
export function createRetryableLoader(load) {
  let pending;
  return () => {
    if (!pending) {
      pending = Promise.resolve().then(load).catch((error) => {
        pending = undefined;
        throw error;
      });
    }
    return pending;
  };
}

export const loadLiteWasm = createRetryableLoader(async () => {
  const mod = await import('../pkg-lite/chematic_wasm_lite.js');
  const response = await fetch('../pkg-lite/chematic_wasm_lite_bg.wasm');
  if (!response.ok) throw new Error(`Lite WASM HTTP ${response.status}`);
  await mod.default(response);
  return mod;
});

export const loadFullWasm = createRetryableLoader(async () => {
  const mod = await import('../pkg/chematic_wasm.js');
  const response = await fetch('../pkg/chematic_wasm_bg.wasm');
  if (!response.ok) throw new Error(`Full WASM HTTP ${response.status}`);
  await mod.default(response);
  return mod;
});
