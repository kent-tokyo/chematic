// Export targeted charged molecules and the first 400 pinned corpus rows.
// Usage: node mol2_wasm_charge_export.cjs /path/to/chematic_wasm.js corpus.smi output.json
const fs = require('node:fs');
const crypto = require('node:crypto');
const path = require('node:path');
const [modulePath, corpusPath, output] = process.argv.slice(2);
if (!modulePath || !corpusPath || !output) throw new Error('module, corpus and output are required');
const wasm = require(path.resolve(modulePath));
const raw = fs.readFileSync(corpusPath);
const digest = crypto.createHash('sha256').update(raw).digest('hex');
if (digest !== 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f') {
  throw new Error('unexpected corpus hash');
}
const target = ['[CH3-]', '[CH3+]', 'C[CH2-]', 'C[CH2+]', '[O-]C=O',
  'C[N+](C)(C)C', '[NH4+]', '[Cl-]', '[NH3+]CC(=O)[O-]', '[BH4-]',
  '[C-]#N', '[N-]=[N+]=N', '[O-][N+](=O)c1ccccc1', '[C+]1=CC=CC=C1', '[Fe+2]'];
const corpus = raw.toString('utf8').split(/\r?\n/).filter(Boolean).slice(0, 400);
if (corpus.length !== 400) throw new Error('short corpus');
const result = {};
for (const [name, inputs] of Object.entries({target, corpus})) {
  result[name] = inputs.map((smiles, i) => {
    try {
      return {i, smiles, mol2: wasm.convert_formats(smiles, 'smi', 'mol2', undefined, false, true)};
    } catch (e) {
      return {i, smiles, error: String(e)};
    }
  });
}
fs.writeFileSync(output, JSON.stringify(result));
if (Object.values(result).flat().some(row => row.error)) process.exitCode = 1;
