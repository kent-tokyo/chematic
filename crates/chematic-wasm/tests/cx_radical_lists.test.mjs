import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';
const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));

const parsed = JSON.parse(wasm.parse_cxsmiles_json('[CH2]C[CH2] |^1:0,2|'));
assert.deepEqual(parsed.atomRadicals, [1, null, 1]);
const roundtrip = JSON.parse(wasm.parse_cxsmiles_json(parsed.cxsmiles));
assert.deepEqual(roundtrip.atomRadicals, [1, null, 1]);
const mixed = JSON.parse(wasm.parse_cxsmiles_json('[CH3].[CH3].[CH2].[CH2] |^1:0,1,^2:2,3|'));
assert.deepEqual(mixed.atomRadicals, [1, 1, 2, 2]);
console.log('CX radical list WASM checks passed');
