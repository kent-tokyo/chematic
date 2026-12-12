/** Check the descriptor fields Explorer renders before accepting a row. */
export function validateWorkerAnalysis(descriptors, painsAlerts) {
  if (!descriptors || typeof descriptors !== 'object' || Array.isArray(descriptors)) {
    throw new Error('Invalid descriptor result.');
  }
  for (const key of ['mw', 'logP', 'tpsa', 'hbd', 'hba', 'rotatableBonds', 'qed']) {
    if (!Number.isFinite(descriptors[key])) throw new Error(`Invalid descriptor: ${key}.`);
  }
  for (const key of ['lipinskiPasses', 'painsPasses']) {
    if (typeof descriptors[key] !== 'boolean') throw new Error(`Invalid descriptor: ${key}.`);
  }
  if (!Array.isArray(painsAlerts) || !painsAlerts.every((alert) => typeof alert === 'string')) {
    throw new Error('Invalid PAINS alerts.');
  }
}
