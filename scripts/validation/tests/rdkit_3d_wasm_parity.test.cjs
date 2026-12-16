'use strict';
const assert = require('node:assert/strict');
const { test } = require('node:test');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const { spawnSync } = require('node:child_process');
const { maxCoordinateDelta } = require('../rdkit_3d_parity_checks.cjs');
const script = path.resolve(__dirname, '../rdkit_3d_wasm_parity.cjs');

test('coordinate comparison refuses empty, truncated, malformed, and non-finite vectors', () => {
  assert.equal(maxCoordinateDelta([[1, 2, 3]], [[1, 2, 4]]), 1);
  for (const [a, b] of [
    [[], []], [[[0, 0, 0]], []], [[[0, 0]], [[0, 0]]],
    [[[0, 0, NaN]], [[0, 0, 0]]], [[[0, 0, Infinity]], [[0, 0, 0]]],
    [[[1e308, 0, 0]], [[-1e308, 0, 0]]], [[[0, 0, '0']], [[0, 0, 0]]],
  ]) assert.throws(() => maxCoordinateDelta(a, b));
  assert.throws(() => maxCoordinateDelta([[0, 0, 0]], [[0, 0, 0]], 2));
});

function execute(rows, tol = '0.01') {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'schematic-parity-test-'));
  try {
    fs.writeFileSync(path.join(dir, 'chematic_wasm.js'), `
      const fs = require('node:fs');
      let frees = 0;
      process.on('exit', () => fs.writeFileSync(${JSON.stringify(path.join(dir, 'frees'))}, String(frees)));
      exports.parse_smiles = (smiles) => ({ smiles, free() { frees++; } });
      exports.add_hydrogens = (source) => {
        if (source.smiles === 'add-fail') throw new Error('add failed');
        return ({
        free() { frees++; },
        rdkit_embed_json() { return JSON.stringify(source.smiles === 'short' ? [[0,0]] : [[0,0,0]]); },
        rdkit_mmff_energy() {
          if (source.smiles === 'refuse') throw new Error('unsupported');
          if (source.smiles === 'nonfinite') return NaN;
          return 1;
        },
        rdkit_mmff_optimize_json() { return JSON.stringify({ status: 0, energy: 1, coordinates: [[0,0,0]] }); }
        });
      };
    `);
    const reference = path.join(dir, 'reference.json');
    const output = path.join(dir, 'output.json');
    fs.writeFileSync(reference, JSON.stringify({rdkit: 'test', platform: 'test', max_iters: 200, rows}));
    const child = spawnSync(process.execPath, [script, dir, reference, output, tol], {encoding: 'utf8'});
    return { status: child.status, stderr: child.stderr,
      result: fs.existsSync(output) ? JSON.parse(fs.readFileSync(output)) : null,
      frees: fs.existsSync(path.join(dir, 'frees')) ? Number(fs.readFileSync(path.join(dir, 'frees'))) : 0 };
  } finally { fs.rmSync(dir, {recursive: true, force: true}); }
}
const row = (smiles, mmff = {energy: 1, status: 0, opt_energy: 1, opt_coords: [[0, 0, 0]]}) =>
  ({ index: 0, smiles, coords: [[0, 0, 0]], mmff });

test('valid measurements pass and both WASM handles are freed', () => {
  const out = execute([row('C')]);
  assert.equal(out.status, 0, out.stderr);
  assert.equal(out.result.lanes.mmff_energy.numeric_compared, 1);
  assert.equal(out.frees, 2);
});
test('short generated coordinates are rejected while finite energy remains comparable', () => {
  const out = execute([row('short')]);
  assert.equal(out.status, 0);
  assert.equal(out.result.lanes.etkdg.matched, 0);
  assert.equal(out.frees, 2);
});
test('all refusals do not satisfy the numeric energy gate', () => {
  const out = execute([row('refuse', null)]);
  assert.equal(out.status, 1);
  assert.equal(out.result.lanes.mmff_energy.numeric_compared, 0);
  assert.equal(out.frees, 2);
});
test('nonfinite energy and invalid reference cannot pass', () => {
  const out = execute([row('nonfinite')]);
  assert.equal(out.status, 1);
  assert.equal(out.result.lanes.mmff_energy.matched, 0);
  assert.equal(out.frees, 2);
  assert.notEqual(execute([{...row('C'), coords: [[]]}]).status, 0);
});
test('source handle is freed when hydrogen addition fails', () => {
  const out = execute([row('add-fail')]);
  assert.equal(out.status, 1);
  assert.equal(out.result.lanes.etkdg.matched, 0);
  assert.equal(out.frees, 1);
});
test('empty reference and invalid tolerances fail closed', () => {
  assert.notEqual(execute([]).status, 0);
  assert.notEqual(execute([row('C')], 'NaN').status, 0);
  assert.notEqual(execute([row('C'), row('C')]).status, 0);
  assert.notEqual(execute([{...row('C'), index: -1}]).status, 0);
  assert.notEqual(execute([{...row('C'), mmff: undefined}]).status, 0);
});
