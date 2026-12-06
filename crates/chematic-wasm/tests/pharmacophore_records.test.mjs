// Cross-language fixture produced by the Python schema-1 implementation.
// Build: wasm-pack build crates/chematic-wasm --target nodejs --out-dir pkg-node
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
const here = path.dirname(fileURLToPath(import.meta.url));
const wasm = await import(path.resolve(here, "../pkg-node/chematic_wasm.js"));
const fixture = JSON.parse(readFileSync(path.join(here, "data/pharmacophore-records-python.json"), "utf8"));
// The fixture was written by an earlier release; generator_version names the
// producing release and must be this crate's version, not the fixture's.
const crateVersion = JSON.parse(readFileSync(path.resolve(here, "../pkg-node/package.json"), "utf8")).version;
function assertSameRecord(actual, expected) {
  assert.equal(actual.generator_version, crateVersion);
  assert.deepEqual({ ...actual, generator_version: expected.generator_version }, expected);
}
const generated = [];
for (const item of fixture.cases) {
  const mol = wasm.parse_smiles(item.smiles);
  const records = {};
  for (const version of [1, 2]) {
    records[`2d-v${version}`] = JSON.parse(mol.pharmacophore_record_2d_json(version));
    records[`3d-v${version}`] = JSON.parse(mol.pharmacophore_record_3d_json(JSON.stringify(item.coords), version));
    assertSameRecord(records[`2d-v${version}`], item.records[`2d-v${version}`]);
    assertSameRecord(records[`3d-v${version}`], item.records[`3d-v${version}`]);
    for (const dim of ["2d", "3d"]) {
      const raw = JSON.stringify(item.records[`${dim}-v${version}`]);
      assert.equal(wasm.pharmacophore_record_tanimoto_json(raw, JSON.stringify(records[`${dim}-v${version}`])), 1);
    }
  }
  assert.throws(() => mol.pharmacophore_record_2d_json(3), /layout_version/);
  for (const invalid of [1.5, 2.5, -4294967294, NaN, Infinity, true, "1", null, undefined]) {
    assert.throws(() => mol.pharmacophore_record_2d_json(invalid), /layout_version/);
    assert.throws(() => mol.pharmacophore_record_3d_json(JSON.stringify(item.coords), invalid), /layout_version/);
  }
  assert.throws(() => mol.pharmacophore_record_3d_json("[]", 2), /coordinate_count/);
  generated.push(records);
  mol.free();
}
for (const {left, right, record, tanimoto} of fixture.comparisons) {
  const a = JSON.stringify(generated[left][record]);
  const b = JSON.stringify(fixture.cases[right].records[record]);
  assert.ok(Math.abs(wasm.pharmacophore_record_tanimoto_json(a, b) - tanimoto) < 1e-15);
}
const a = fixture.cases[0].records["2d-v1"];
const v2 = fixture.cases[0].records["2d-v2"];
const d3 = fixture.cases[0].records["3d-v1"];
const compare = (x, y) => wasm.pharmacophore_record_tanimoto_json(JSON.stringify(x), JSON.stringify(y));
assert.throws(() => compare(a, v2), /dimensions and layout versions/);
assert.throws(() => compare(a, d3), /dimensions and layout versions/);
for (const changed of [{format: "other"}, {schema_version: true}, {layout_version: 3}, {dimension: "4d"}, {bits_hex: "xx".repeat(256)}, {bits_hex: "00"}, {generator_version: ""}, {extra: 1}]) {
  assert.throws(() => compare({...a, ...changed}, a));
}
const missing = {...a}; delete missing.generator_version;
assert.throws(() => compare(missing, a));
const unknown = {...a, generator_version: null};
assert.equal(compare(unknown, a), 1);
console.log("Python/WASM pharmacophore records passed");
