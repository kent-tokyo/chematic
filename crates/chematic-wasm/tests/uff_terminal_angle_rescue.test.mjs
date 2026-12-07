import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));
const data = JSON.parse(readFileSync(new URL('../../../validation/fixtures/uff-terminal-rescue-v1.json', import.meta.url), 'utf8'));
for (const row of data.rows) {
  const m = wasm.parse_smiles(row.smiles);
  const h = wasm.add_hydrogens(m);
  const report = JSON.parse(h.uff_terminal_angle_rescue_json(JSON.stringify(row.coordinates), 200, 0.01, 16));
  assert.ok(report.baseline.maxAbsGradient > 10);
  assert.equal(report.rescued, true);
  assert.equal(report.passesScreen, true);
  assert.ok(report.attempts > 0 && report.attempts <= 16);
  assert.ok(report.result.maxAbsGradient <= 0.01);
  assert.ok(report.result.energyAtPosition < report.baseline.energyAtPosition);
  assert.throws(() => h.uff_terminal_angle_rescue_json('[]', 200, 0.01, 16));
  assert.throws(() => h.uff_terminal_angle_rescue_json(JSON.stringify(row.coordinates), 200, 0.01, 0));
  h.free();
  m.free();
}
console.log('UFF terminal-angle rescue WASM: OK');
