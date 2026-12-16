/** Check the descriptor fields Explorer renders before accepting a row. */
export function validateWorkerAnalysis(descriptors, painsAlerts, { allowPendingPains = false } = {}) {
  if (!descriptors || typeof descriptors !== 'object' || Array.isArray(descriptors)) {
    throw new Error('Invalid descriptor result.');
  }
  for (const key of ['mw', 'logP', 'tpsa', 'hbd', 'hba', 'rotatableBonds', 'qed']) {
    if (!Number.isFinite(descriptors[key])) throw new Error(`Invalid descriptor: ${key}.`);
  }
  for (const key of ['mw', 'tpsa']) {
    if (descriptors[key] < 0) throw new Error(`Invalid descriptor: ${key}.`);
  }
  for (const key of ['hbd', 'hba', 'rotatableBonds']) {
    if (!Number.isSafeInteger(descriptors[key]) || descriptors[key] < 0) {
      throw new Error(`Invalid descriptor: ${key}.`);
    }
  }
  if (descriptors.qed < 0 || descriptors.qed > 1) throw new Error('Invalid descriptor: qed.');
  for (const key of ['lipinskiPasses', 'painsPasses']) {
    if (key === 'painsPasses' && allowPendingPains && descriptors[key] === null) continue;
    if (typeof descriptors[key] !== 'boolean') throw new Error(`Invalid descriptor: ${key}.`);
  }
  if (!Array.isArray(painsAlerts) || !painsAlerts.every((alert) => typeof alert === 'string')) {
    throw new Error('Invalid PAINS alerts.');
  }
}

// The WASM SDF batch API uses a 32-bit usize and allows at most 1,024 items.
const WASM_U32_MAX = 0xffff_ffff;
export const WORKER_MAX_BATCH_ITEMS = 1024;
const index = (value) => Number.isSafeInteger(value) && value >= 0;
const optionalString = (value) => value == null || typeof value === 'string';

/** Validate a Worker request before using it or passing numeric values to WASM. */
export function validateWorkerRequest(data) {
  if (!data || typeof data !== 'object' || Array.isArray(data)) throw new Error('Invalid Worker request.');
  if (!Number.isSafeInteger(data.requestId) || data.requestId < 1) throw new Error('Invalid Worker request ID.');
  if (data.type === 'init') return;
  if (data.type === 'parse' || data.type === 'pains') {
    if (!Array.isArray(data.records) || data.records.length > WORKER_MAX_BATCH_ITEMS) throw new Error('Invalid Worker records.');
    if (data.type === 'parse' && (!index(data.startIndex) || !Number.isSafeInteger(data.startIndex + data.records.length))) throw new Error('Invalid Worker start index.');
    const ids = new Set();
    data.records.forEach((record, offset) => {
      if (!record || typeof record !== 'object' || Array.isArray(record)) throw new Error('Invalid Worker record.');
      if (typeof record.smiles !== 'string') throw new Error('Invalid Worker SMILES.');
      if (!optionalString(record.name)) throw new Error('Invalid Worker name.');
      if (!optionalString(record.sourceError)) throw new Error('Invalid Worker source error.');
      if (record.index != null && !index(record.index)) throw new Error('Invalid Worker record index.');
      if (record.sourceLine != null && (!index(record.sourceLine) || record.sourceLine === 0)) throw new Error('Invalid Worker source line.');
      if (record.sourceProperties != null) {
        const properties = record.sourceProperties;
        if (typeof properties !== 'object' || Array.isArray(properties)
          || ![Object.prototype, null].includes(Object.getPrototypeOf(properties))
          || Object.values(properties).some((value) => typeof value !== 'string')) {
          throw new Error('Invalid Worker source properties.');
        }
      }
      if (record.sourceStereoDiagnostics != null && (!Array.isArray(record.sourceStereoDiagnostics)
        || record.sourceStereoDiagnostics.some((item) => !item || typeof item !== 'object'
          || !index(item.atom_idx) || typeof item.reason !== 'string'))) {
        throw new Error('Invalid Worker source stereo diagnostics.');
      }
      if (data.type === 'pains' && !index(record.index)) throw new Error('Invalid Worker record index.');
      const id = record.index ?? data.startIndex + offset;
      if (ids.has(id)) throw new Error('Duplicate Worker record index.');
      ids.add(id);
    });
    return;
  }
  if (data.type === 'sdf-open') {
    if (!index(data.session) || typeof data.sdf !== 'string') throw new Error('Invalid SDF session.');
    return;
  }
  if (data.type === 'sdf-close') {
    if (!index(data.session)) throw new Error('Invalid SDF session.');
    return;
  }
  if (data.type === 'sdf-batch') {
    if (typeof data.sdf !== 'string' && !index(data.session)) throw new Error('Invalid SDF session.');
    if (!index(data.offset) || data.offset > WASM_U32_MAX) throw new Error('Invalid SDF offset.');
    if (!Number.isSafeInteger(data.batchSize) || data.batchSize < 1 || data.batchSize > WORKER_MAX_BATCH_ITEMS) throw new Error('Invalid SDF batch size.');
    if (data.offset + data.batchSize > WASM_U32_MAX) throw new Error('SDF batch range exceeds WASM limits.');
    return;
  }
  throw new Error(`Unsupported explorer worker request: ${String(data.type)}`);
}
