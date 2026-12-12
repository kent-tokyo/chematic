/** Track Worker requests and reject them deterministically when it closes. */
export function createWorkerBroker(worker) {
  let nextId = 1;
  let closed = null;
  const pending = new Map();
  return {
    request(type, payload = {}) {
      if (closed) return Promise.reject(closed);
      const requestId = nextId++;
      return new Promise((resolve, reject) => {
        pending.set(requestId, { resolve, reject });
        try { worker.postMessage({ type, requestId, ...payload }); }
        catch (error) { pending.delete(requestId); reject(error); }
      });
    },
    receive(data) {
      const entry = pending.get(data?.requestId);
      if (!entry) return;
      pending.delete(data.requestId);
      if (data.type === 'error') entry.reject(new Error(data.message));
      else entry.resolve(data);
    },
    close(error = new Error('Explorer Worker closed.')) {
      if (closed) return;
      closed = error;
      for (const { reject } of pending.values()) reject(error);
      pending.clear();
      worker.terminate();
    },
  };
}
