// WASM lane of rdkit_3d_platform_parity.py: reads the RDKit reference JSON
// written by `rdkit_3d_platform_parity.py --reference` and runs the same
// three lanes (seeded ETKDGv3, MMFF94 energy at RDKit coordinates, MMFF94
// optimization from RDKit coordinates) on the chematic WASM package (nodejs
// target), with the same match rules as the Python script.
//
// Only the MMFF94 energy lane is required to match: the WASM build gets sin,
// cos, acos, exp, log and pow from the pure-Rust `libm` crate, whose last
// bits differ from the host C library that native RDKit and chematic use,
// and ETKDG / BFGS amplify those bits into different poses. The other two
// lanes are recorded. Exit code 1 when the energy lane has a mismatch.
// Usage: node rdkit_3d_wasm_parity.cjs PKG_DIR REFERENCE.json OUTPUT.json [tol] [opt_tol]
const path = require('node:path');
const fs = require('node:fs');
const w = require(path.resolve(process.argv[2], 'chematic_wasm.js'));
const reference = JSON.parse(fs.readFileSync(process.argv[3], 'utf8'));
const output = process.argv[4];
const tol = Number(process.argv[5] ?? 0.01);
const optTol = Number(process.argv[6] ?? 1e-3);
const keep = 20;

const { maxCoordinateDelta } = require('./rdkit_3d_parity_checks.cjs');
if (!Number.isFinite(tol) || tol <= 0 || !Number.isFinite(optTol) || optTol <= 0) {
  throw new Error('coordinate tolerances must be finite and positive');
}
if (!Array.isArray(reference.rows) || reference.rows.length === 0) {
  throw new Error('reference must contain at least one row');
}
if (!Number.isSafeInteger(reference.max_iters) || reference.max_iters < 1) {
  throw new Error('reference max_iters must be a positive safe integer');
}
const referenceIds = new Set();
for (const row of reference.rows) {
  if (!row || !Number.isSafeInteger(row.index) || row.index < 0
      || referenceIds.has(row.index) || typeof row.smiles !== 'string' || !row.smiles
      || (row.mmff !== null && (!row.mmff || typeof row.mmff !== 'object' || Array.isArray(row.mmff)))) {
    throw new Error('invalid or duplicate reference row');
  }
  referenceIds.add(row.index);
}

const lanes = {};
for (const name of ['etkdg', 'mmff_energy', 'mmff_optimize']) {
  lanes[name] = {compared: 0, matched: 0, numeric_compared: 0, max_delta: 0, mismatches: []};
}
const record = (lane, ok, index, detail) => {
  const entry = lanes[lane];
  entry.compared += 1;
  entry.matched += ok ? 1 : 0;
  entry.numeric_compared += detail.numeric ? 1 : 0;
  if (detail.delta !== undefined) entry.max_delta = Math.max(entry.max_delta, detail.delta);
  if (!ok && entry.mismatches.length < keep) entry.mismatches.push({index, ...detail});
};

for (const row of reference.rows) {
  let source, mol;
  try {
    maxCoordinateDelta(row.coords, row.coords);
    source = w.parse_smiles(row.smiles);
    mol = w.add_hydrogens(source);
  } catch (e) {
    for (const lane of Object.keys(lanes)) record(lane, false, row.index, {error: `input: ${e}`});
    if (mol) mol.free();
    if (source) source.free();
    continue;
  }
  try {
    try {
      const got = JSON.parse(mol.rdkit_embed_json(42, 0));
      if (got.length !== row.coords.length) {
        record('etkdg', false, row.index, {error: 'shape'});
      } else {
        const delta = maxCoordinateDelta(got, row.coords, row.coords.length);
        record('etkdg', delta < tol, row.index, {delta, numeric: true});
      }
    } catch (e) {
      record('etkdg', false, row.index, {error: String(e)});
    }

    const expected = row.mmff;
    const coordsJson = JSON.stringify(row.coords);
    let energy;
    try {
      energy = mol.rdkit_mmff_energy(coordsJson, 'MMFF94');
    } catch (e) {
      record('mmff_energy', expected === null, row.index, {error: `chematic refused: ${e}`});
      continue;
    }
    if (expected === null) {
      record('mmff_energy', false, row.index, {error: 'RDKit refused, chematic typed'});
      continue;
    }
    if (!Number.isFinite(energy) || !Number.isFinite(expected.energy)) {
      record('mmff_energy', false, row.index, {error: 'non-finite or invalid energy'});
      continue;
    }
    const dE = Math.abs(energy - expected.energy);
    if (!Number.isFinite(dE)) {
      record('mmff_energy', false, row.index, {error: 'energy difference overflow'});
      continue;
    }
    record('mmff_energy', dE <= 1e-6 * Math.max(1, Math.abs(expected.energy)), row.index, {delta: dE, numeric: true});
    try {
      const opt = JSON.parse(mol.rdkit_mmff_optimize_json(coordsJson, reference.max_iters, 'MMFF94'));
      if (!Number.isFinite(opt.energy) || !Number.isFinite(expected.opt_energy)) throw new Error('invalid optimized energy');
      const dOptE = Math.abs(opt.energy - expected.opt_energy);
      if (!Number.isFinite(dOptE)) throw new Error('optimized energy difference overflow');
      const dC = maxCoordinateDelta(opt.coordinates, expected.opt_coords, row.coords.length);
      const ok = Number.isInteger(opt.status) && Number.isInteger(expected.status) && opt.status === expected.status
        && dOptE <= 1e-4 * Math.max(1, Math.abs(expected.opt_energy))
        && dC < optTol;
      record('mmff_optimize', ok, row.index, {delta: dC, energy_delta: dOptE, status: [opt.status, expected.status], numeric: true});
    } catch (e) {
      record('mmff_optimize', false, row.index, {error: String(e)});
    }
  } finally {
    try { mol.free(); } finally { source.free(); }
  }
}

const result = {
  artifact: 'wasm',
  node: process.version,
  reference_rdkit: reference.rdkit,
  reference_platform: reference.platform,
  tol_A: tol,
  opt_tol_A: optTol,
  max_iters: reference.max_iters,
  molecules: reference.rows.length,
  lanes,
};
fs.writeFileSync(output, JSON.stringify(result, null, 1) + '\n');
for (const [name, lane] of Object.entries(lanes)) {
  console.log(JSON.stringify({lane: name, compared: lane.compared, matched: lane.matched, max_delta: lane.max_delta}));
}
if (lanes.mmff_energy.compared === 0 || lanes.mmff_energy.numeric_compared === 0 || lanes.mmff_energy.matched !== lanes.mmff_energy.compared) {
  console.error('mmff_energy lane has mismatches');
  process.exitCode = 1;
}
