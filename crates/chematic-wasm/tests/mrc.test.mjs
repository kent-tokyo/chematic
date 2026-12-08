import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { fileURLToPath } from "node:url";

const wasm = await import("../pkg-node/chematic_wasm.js");
const file = fileURLToPath(new URL("../../chematic-mol/tests/fixtures/mrc/be-f4.mrc", import.meta.url));
const bytes = await readFile(file);
const grid = JSON.parse(wasm.mrc_grid_json(bytes, "header"));
assert.deepEqual(grid.shape, [2, 3, 4]);
assert.deepEqual(grid.origin, [10, 20, 30]);
assert.equal(grid.values[23], 23);
const start = JSON.parse(wasm.mrc_grid_json(bytes, "start_indices")).origin;
assert.ok(start.every((x, i) => Math.abs(x - [4, 9, 4][i]) < 1e-10));
assert.throws(() => wasm.mrc_grid_json(bytes, "auto"));
assert.throws(() => wasm.mrc_grid_json(bytes.subarray(0, 1023), "header"));
