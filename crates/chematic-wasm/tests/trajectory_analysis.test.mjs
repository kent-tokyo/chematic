import assert from "node:assert/strict";
import path from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "../../..");
const modulePath = process.env.CHEMATIC_WASM_MODULE ?? path.join(root, "crates/chematic-wasm/pkg-node/chematic_wasm.js");
const wasm = await import(pathToFileURL(modulePath));
const encode = JSON.stringify;

const acc = new wasm.TrajectoryRmsf(2);
try {
  assert.throws(() => acc.rmsf_json());
  acc.push(encode([[0, 0, 0], [0, 1, 0]]));
  assert.throws(() => acc.push(encode([[0, 0, 0]])));
  assert.equal(acc.frame_count(), 1n);
  acc.push(encode([[2, 0, 0], [2, 1, 0]]));
  assert.deepEqual(JSON.parse(acc.rmsf_json()), [1, 1]);
  assert.equal(acc.frame_count(), 2n);
} finally { acc.free(); }
assert.throws(() => new wasm.TrajectoryRmsf(0));
assert.throws(() => new wasm.TrajectoryRmsf(10001));
assert.throws(() => wasm.trajectory_aligned_rmsd(" ".repeat(1_000_001), "[]", "[]"));
const ref = [[0, 0, 0], [1, 0, 0], [0, 1, 0]];
const mobile = [[2, 3, 4], [3, 3, 4], [2, 4, 4]];
assert.ok(wasm.trajectory_aligned_rmsd(encode(ref), encode(mobile), encode([0, 1, 2])) < 1e-8);
assert.throws(() => wasm.trajectory_aligned_rmsd(encode(ref), encode(mobile), encode([0, 0])));
assert.throws(() => wasm.trajectory_aligned_rmsd("[1]", encode(mobile), encode([0])));
