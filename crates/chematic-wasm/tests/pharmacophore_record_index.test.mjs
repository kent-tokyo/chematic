// Build: wasm-pack build crates/chematic-wasm --target nodejs --out-dir pkg-node
import assert from "node:assert/strict";
import path from "node:path";
import { fileURLToPath } from "node:url";
const here = path.dirname(fileURLToPath(import.meta.url));
const wasm = await import(path.resolve(here, "../pkg-node/chematic_wasm.js"));
const record = (v, dimension = "2d", layout_version = 2, generator_version = null) => ({
  format: "chematic.pharmacophore", schema_version: 1, dimension, layout_version,
  generator_version, bits_hex: v.toString(16).padStart(2, "0") + "00".repeat(255),
});
const a = record(3), b = record(1), wrong = record(1, "3d"), old = record(1, "2d", 1);
const index = new wasm.PharmacophoreFingerprintIndex("2d", 2);
assert.equal(index.len(), 0);
assert.equal(index.is_empty(), true);
assert.equal(index.add(JSON.stringify(b)), 0);
assert.equal(index.is_empty(), false);
assert.equal(index.add(JSON.stringify(a)), 1);
assert.throws(() => index.add(JSON.stringify(old)), /dimensions and layout versions/);
assert.throws(() => index.extend_json(JSON.stringify([b, wrong])), /dimensions and layout versions/);
assert.equal(index.len(), 2);
index.extend_json(JSON.stringify([record(1, "2d", 2, "other"), record(0)]));
assert.deepEqual(JSON.parse(index.search_json(JSON.stringify(a), 10, 0)), [[1, 1], [0, 0.5], [2, 0.5], [3, 0]]);
assert.deepEqual(JSON.parse(index.search_json(JSON.stringify(record(0)), 1, 1)), [[3, 1]]);
assert.deepEqual(JSON.parse(index.search_json(JSON.stringify(a), 4294967296, 0)), [[1, 1], [0, 0.5], [2, 0.5], [3, 0]]);
assert.deepEqual(JSON.parse(index.search_json(JSON.stringify(a), 2, 0.5)), [[1, 1], [0, 0.5]]);
assert.deepEqual(JSON.parse(index.search_json(JSON.stringify(a), 10, 0.5000000000000001)), [[1, 1]]);
assert.throws(() => index.search_json(JSON.stringify(wrong), 0, 0), /dimensions and layout versions/);
for (const value of [-0.1, 1.1, NaN, Infinity, true, "0.5", null, undefined]) {
  assert.throws(() => index.search_json(JSON.stringify(a), 0, value), /threshold/);
}
for (const value of [-1, 1.5, Number.MAX_SAFE_INTEGER + 1, NaN, Infinity, true, "1", null, undefined]) {
  assert.throws(() => index.search_json(JSON.stringify(a), value, 0), /k must be/);
}
assert.throws(() => index.extend_json(JSON.stringify([b, {...a, extra: 1}])), /unknown field/);
assert.equal(index.len(), 4);
const full = new wasm.PharmacophoreFingerprintIndex("2d", 2);
assert.throws(() => full.extend_json(JSON.stringify(Array(1025).fill(a))), /1,024/);
assert.equal(full.len(), 0);
full.extend_json(JSON.stringify(Array(1024).fill(a)));
assert.equal(full.len(), 1024);
assert.throws(() => full.add(JSON.stringify(a)), /1,024/);
assert.throws(() => new wasm.PharmacophoreFingerprintIndex("4d", 2), /dimension/);
assert.throws(() => new wasm.PharmacophoreFingerprintIndex("2d", 3), /layout_version/);
for (const invalid of [1.5, 2.5, -4294967294, NaN, Infinity, true, "1", null, undefined]) {
  assert.throws(() => new wasm.PharmacophoreFingerprintIndex("2d", invalid), /layout_version/);
}
full.free(); index.free();
console.log("WASM pharmacophore record index passed");
