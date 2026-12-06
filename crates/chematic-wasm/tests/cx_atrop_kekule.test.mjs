import assert from "node:assert/strict";
import test from "node:test";

import * as wasm from "../pkg-node/chematic_wasm.js";

test("CX parsing accepts multiple wedges on a Kekule aromatic system", () => {
  const source = "OC(=O)C1=C(C=CC=C1)C2=C3C=CC(=O)C(=C3OC4=C2C=CC(=C4Br)O)Br |wD:9.10,10.17,1.0|";
  const result = JSON.parse(wasm.parse_cxsmiles_json(source));
  assert.equal(result.atomCount, 27);
  assert.equal(result.bondCount, 30);
  assert.deepEqual(result.wedges, [[9, 10, false], [10, 17, false], [1, 0, false]]);
});
