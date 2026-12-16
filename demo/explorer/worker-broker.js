/** Track Worker requests and reject them deterministically when it closes. */
export function createWorkerBroker(worker) {
  const replies = { init: 'ready', parse: 'parsed', pains: 'pains-result', 'sdf-open': 'sdf-opened',
    'sdf-close': 'sdf-closed', 'sdf-batch': 'sdf-batch' };
  let nextId = 1;
  let closed = null;
  const pending = new Map();
  return {
    request(type, payload = {}) {
      if (closed) return Promise.reject(closed);
      if (!Object.prototype.hasOwnProperty.call(replies, type)) return Promise.reject(new Error('Unsupported Worker request.'));
      if (!Number.isSafeInteger(nextId)) return Promise.reject(new Error('Worker request ID exhausted.'));
      const requestId = nextId++;
      return new Promise((resolve, reject) => {
        pending.set(requestId, { resolve, reject, expected: replies[type] });
        try { worker.postMessage({ ...payload, type, requestId }); }
        catch (error) { pending.delete(requestId); reject(error); }
      });
    },
    receive(data) {
      const entry = pending.get(data?.requestId);
      if (!entry) return;
      pending.delete(data.requestId);
      if (data.type === 'error') entry.reject(new Error(typeof data.message === 'string' ? data.message : 'Explorer Worker failed.'));
      else if (data.type !== entry.expected) entry.reject(new Error('Explorer Worker returned an unexpected response.'));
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
