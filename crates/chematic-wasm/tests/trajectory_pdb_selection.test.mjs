import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';

const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');
const pdb = readFileSync(new URL('../../../validation/openbabel_issues/pdb-selection/rich.pdb', import.meta.url), 'utf8');
const select = (rows, order) => JSON.parse(wasm.trajectory_pdb_selection_json(
  pdb, JSON.stringify(rows), JSON.stringify(order), false));
assert.deepEqual(select([4, 2, 0], [4, 2, 1, 0, 3, 5]), {
  frame_indices: [0, 1, 3], source_rows: [4, 2, 0],
});
assert.throws(() => select([0, 2, 4], [4, 2, 1]), /SelectedRowNotMapped/);
assert.throws(() => select([0, 0], [0]), /duplicate/);
assert.throws(() => select([], [0]), /EmptySelection/);
assert.throws(() => wasm.trajectory_pdb_selection_json(pdb, 'bad', '[]', false), /invalid row array/);
assert.throws(() => wasm.trajectory_pdb_selection_json(' '.repeat(1_000_001), '[]', '[]', false), /byte limit/);
