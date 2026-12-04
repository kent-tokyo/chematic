import assert from "node:assert/strict";
import test from "node:test";

import * as wasm from "../pkg-node/chematic_wasm.js";

const CYCLOPHOSPHAZENE = "N[P@]1(Cl)=NP(N2CC2)(N2CC2)=N[P@](N)(Cl)=N1";

test("accurate CIP labels cyclophosphazene phosphorus as RDKit, marked spelling-dependent", () => {
  const mol = wasm.parse_smiles(CYCLOPHOSPHAZENE);
  try {
    // RDKit 2026.03.6 rdCIPLabeler: atom 1 S, atom 12 R.
    assert.deepEqual(JSON.parse(wasm.cip_assignments_accurate_json(mol)), [
      { atomIdx: 1, cipCode: "S", kekuleDependent: true },
      { atomIdx: 12, cipCode: "R", kekuleDependent: true },
    ]);
    assert.deepEqual(JSON.parse(wasm.cip_unresolved_json(mol)), []);
  } finally {
    mol.free();
  }
});

test("accurate CIP keeps E/Z on a bond whose first atom is an R/S centre", () => {
  // RDKit 2026.09.3 rdCIPLabeler: As (atom 2) S, As=N Z.
  const mol = wasm.parse_smiles("CC/[As@H](C)=N\\N");
  try {
    const entries = JSON.parse(wasm.cip_assignments_accurate_json(mol));
    assert.deepEqual(
      entries.filter((e) => e.bondIdx === undefined).map((e) => [e.atomIdx, e.cipCode]),
      [[2, "S"]],
    );
    assert.deepEqual(
      entries.filter((e) => e.bondIdx !== undefined).map((e) => [e.bondAtoms, e.cipCode]),
      [[[2, 4], "Z"]],
    );
  } finally {
    mol.free();
  }
});
