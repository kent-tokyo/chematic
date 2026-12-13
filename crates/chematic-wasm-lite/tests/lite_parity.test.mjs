// The lite package must give the same answers as the full package for every
// function it shares, and stay small. Run after building both packages:
//   (cd crates/chematic-wasm && wasm-pack build --target nodejs --out-dir pkg-node --release)
//   (cd crates/chematic-wasm-lite && wasm-pack build --target nodejs --out-dir pkg-node --release)
import assert from "node:assert/strict";
import { createRequire } from "node:module";
import { readFileSync } from "node:fs";
import { gzipSync } from "node:zlib";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const require = createRequire(import.meta.url);
const lite = require(process.env.CHEMATIC_LITE_NODE || join(here, "../pkg-node/chematic_wasm_lite.js"));
const full = require(process.env.CHEMATIC_FULL_NODE || join(here, "../../chematic-wasm/pkg-node/chematic_wasm.js"));

const SMILES = [
  "CC(=O)Oc1ccccc1C(=O)O",
  "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
  "C[C@H](N)C(=O)O",
  "O=[N+]([O-])c1ccc(Cl)cc1",
  "c1ccc2c(c1)c1cc[n+]2Cc2ccc(cc2)-c2ccc(cc2)C[n+]2ccc(c3ccccc32)NCCCCCCCCCCN1",
  "C1C2CC3CC1CC(C2)C3",
  "CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O",
  "F/C=C/F",
  "[Na+].[O-]C(=O)c1ccccc1",
  "[13CH3]C(=O)O",
];
const SMARTS = [
  "[CX3](=O)[OX2H1]", "c1ccccc1", "[R2]", "[R2][R2]", "[$([NX3](=O)=O),$([NX3+](=O)[O-])]",
  "[#7;R]", "[!#6;!#1]", "[C@H]", "a:a-[CH3]", "[r6;x3]", "[13C]", "[12C]",
];

for (const s of SMILES) {
  const m = lite.parseSmiles(s);
  const f = full.parse_smiles(s);
  assert.equal(m.canonicalSmiles(), f.canonical_smiles(), s);
  assert.equal(m.formula(), f.formula(), s);
  assert.equal(m.molecularWeight(), f.molecular_weight(), s);
  assert.equal(m.logP(), f.logp_crippen(), s);
  assert.equal(m.tpsa(), f.tpsa(), s);
  assert.equal(m.hbd(), f.hbd_count(), s);
  assert.equal(m.hba(), f.hba_count(), s);
  assert.equal(m.rotatableBonds(), f.rotatable_bond_count(), s);
  assert.equal(m.qed(), f.qed(), s);
  assert.equal(m.lipinskiPasses(), f.lipinski_passes(), s);
  for (const [liteName, fullName] of [
    ['exactMass', 'exact_mass'], ['heavyAtomCount', 'heavy_atom_count'],
    ['ringCount', 'ring_count'], ['aromaticRingCount', 'aromatic_ring_count'],
    ['numHeteroatoms', 'num_heteroatoms'], ['fsp3', 'fsp3'],
    ['formalChargeSum', 'formal_charge_sum'], ['molarRefractivity', 'molar_refractivity'],
    ['veberPasses', 'veber_passes'], ['eganPasses', 'egan_passes'],
    ['ghosePasses', 'ghose_passes'], ['reosPasses', 'reos_passes'],
  ]) {
    assert.equal(m[liteName](), f[fullName](), `${s}: ${liteName}`);
  }
  const search = JSON.parse(m.searchDescriptorsJson());
  const descriptors = JSON.parse(full.get_descriptors_json(f));
  for (const key of ['mw', 'logP', 'tpsa', 'hbd', 'hba', 'rotatableBonds', 'qed', 'lipinskiPasses']) {
    assert.equal(search[key], descriptors[key], `${s}: ${key}`);
  }
  assert.equal(Object.hasOwn(search, 'painsPasses'), false);
  assert.deepEqual([...m.ecfp4()], [...full.ecfp4_bitvec(f)], s);
  assert.deepEqual([...m.maccs()], [...full.maccs_bitvec(f)], s);
  assert.equal(m.toSvg(), f.depict_svg(), s);
  for (const q of SMARTS) {
    const ours = m.substructureMatches(q).map((a) => [...a].sort((x, y) => x - y));
    const bounded = m.substructureMatchesWithBudget(q, 1000000).map((a) => [...a].sort((x, y) => x - y));
    // The lite package checks isotopes like RDKit (useIsotopes: true).
    const theirs = JSON.parse(full.smarts_match_atoms_with_config(q, f, '{"useIsotopes":true}'));
    const key = (xs) => xs.map((a) => a.join(",")).sort();
    assert.deepEqual(key(ours), key(theirs), `${s} ${q}`);
    assert.deepEqual(key(bounded), key(ours), `${s} ${q} bounded`);
    assert.equal(m.hasSubstructure(q), theirs.length > 0, `${s} ${q}`);
  }
}

const set = new lite.SmartsSet(SMARTS);
for (const s of SMILES) {
  const m = lite.parseSmiles(s);
  const expected = SMARTS.flatMap((q, i) => (m.hasSubstructure(q) ? [i] : []));
  assert.deepEqual([...set.matches(m)], expected, s);
  assert.deepEqual([...set.matchesWithBudget(m, 1000000)], expected, s);
}
assert.equal(lite.parseSmiles("CC").hasSubstructure("[13C]"), false);
assert.equal(lite.parseSmiles("[13CH4]").hasSubstructure("[13C]"), true);
assert.throws(() => lite.parseSmiles("CC").hasSubstructureWithBudget("C", 0), /budget exhausted/);
assert.throws(() => lite.parseSmiles("CC").substructureMatchesWithBudget("C", 0), /budget exhausted/);
assert.throws(() => new lite.SmartsSet(["C"]).matchesWithBudget(lite.parseSmiles("CC"), 0), /pattern 0/);
assert.throws(() => lite.parseSmiles("CC").hasSubstructureWithBudget("C", 1000001), /maximum/);
assert.throws(() => lite.parseSmiles("CC").substructureMatchesWithBudget("C", 1000001), /maximum/);
assert.throws(() => set.matchesWithBudget(lite.parseSmiles("CC"), 1000001), /maximum/);
assert.deepEqual([...new lite.SmartsSet([]).matchesWithBudget(lite.parseSmiles("CC"), 0)], []);
assert.equal(lite.parseSmiles("CC").hasSubstructureWithBudget("CCC", 0), false);
assert.throws(() => lite.parseSmiles("C1CC"));
assert.throws(() => new lite.SmartsSet(["C", "[C"]), /pattern 1/);
const a = lite.parseSmiles("CCO").ecfp4();
assert.equal(lite.tanimoto(a, a), 1);
assert.equal(lite.tanimoto(new Uint8Array([0]), new Uint8Array([0])), 0);
assert.throws(() => lite.tanimoto(new Uint8Array([0]), new Uint8Array([0, 0])), /differ in length/);
assert.equal(lite.tanimotoSmiles("CCO", "CCN"), full.tanimoto_smiles("CCO", "CCN"));
assert.throws(() => lite.tanimotoSmiles("CCO", "C1CC"));
assert.equal(
  lite.tanimoto(a, lite.parseSmiles("CCN").ecfp4()),
  full.tanimoto_ecfp4(full.parse_smiles("CCO"), full.parse_smiles("CCN")),
);

// Size gate: the point of the package is a small first download.
const bytes = readFileSync(process.env.CHEMATIC_LITE_WASM || join(here, "../pkg-node/chematic_wasm_lite_bg.wasm"));
const gz = gzipSync(bytes, { level: 9 }).length;
console.log(`lite wasm ${bytes.length} bytes, gzip ${gz}`);
assert.ok(gz < 1_100_000, `lite wasm gzip ${gz} bytes exceeds 1.1 MB`);
console.log("lite parity: ok");
