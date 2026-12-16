// Coordinate-map embedding, conformer RMS pruning and restrained MMFF/UFF
// minimization in WASM. Expected values come from RDKit 2026.09.3.
import assert from "node:assert/strict";
import path from "node:path";
import { fileURLToPath } from "node:url";

const here = path.dirname(fileURLToPath(import.meta.url));
const repoRoot = path.resolve(here, "../../..");
const wasm = await import(path.join(repoRoot, "crates/chematic-wasm/pkg-node/chematic_wasm.js"));

const dist = (p, q) => Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]);

// Restrained MMFF94: RDKit EmbedMolecule(AddHs(CCCCO), randomSeed=42), then
// MMFFGetMoleculeForceField + AddFixedPoint(0) +
// MMFFAddDistanceConstraint(0, 4, False, 3.0, 3.1, 100.0), Minimize(maxIts=2000).
const butanol = wasm.add_hydrogens(wasm.parse_smiles("CCCCO"));
const start = [
  [-1.5092215209005106, 0.8159114014766459, 0.02788526960650837],
  [-0.7425628712391821, -0.3197134152933313, 0.6219902634500267],
  [0.3078075504112089, -0.9115198722068142, -0.261662766716507],
  [1.387878197509011, 0.03433009910183791, -0.6992351338629629],
  [2.0947072718515845, 0.5742820453669178, 0.37579175091252043],
  [-2.4623479432708573, 0.4089516463840733, -0.40495380159613786],
  [-1.816145999970639, 1.492849541721016, 0.8528529378349736],
  [-1.00446262627495, 1.3826701718874823, -0.7601899847401797],
  [-1.4622668633644451, -1.1299668514360668, 0.8732624346957303],
  [-0.27823416812268953, 0.011081353429172694, 1.5700483114833816],
  [0.8150653364380136, -1.698949865410429, 0.3361220727479221],
  [-0.10221884393748644, -1.4385834652766734, -1.1437098327516286],
  [2.072086708706142, -0.5066771244325114, -1.4019037346158167],
  [0.9948741986098192, 0.9223541629773614, -1.2346619515828483],
  [1.70504157355497, 0.36298017171131564, 1.248364165135014],
];
const restraints = [
  { kind: "fixed", atom: 0 },
  { kind: "distance", atoms: [0, 4], min: 3.0, max: 3.1, force_constant: 100.0 },
];
const energyOnly = JSON.parse(
  butanol.rdkit_force_field_optimize_json(JSON.stringify(start), JSON.stringify({ max_iters: 0, restraints })),
);
assert.equal(energyOnly.status, 0);
assert.ok(Math.abs(energyOnly.energy - 21.58116253504745) < 1e-8, String(energyOnly.energy));
const optimized = JSON.parse(
  butanol.rdkit_force_field_optimize_json(JSON.stringify(start), JSON.stringify({ max_iters: 2000, restraints })),
);
assert.equal(optimized.status, 0);
assert.ok(Math.abs(optimized.energy - 0.6780971358705754) < 1e-4, String(optimized.energy));
assert.ok(Math.abs(dist(optimized.coordinates[0], optimized.coordinates[4]) - 3.1666060268240876) < 1e-3);
assert.deepEqual(optimized.coordinates[0], start[0]);
const uff = JSON.parse(
  butanol.rdkit_force_field_optimize_json(
    JSON.stringify(start),
    JSON.stringify({
      force_field: "UFF",
      restraints: [
        { kind: "angle", atoms: [0, 1, 2], relative: true, min: -5, max: 0, force_constant: 20 },
        { kind: "torsion", atoms: [0, 1, 2, 3], relative: true, min: -10, max: 10, force_constant: 10 },
        { kind: "position", atom: 4, max_displacement: 0.2, force_constant: 100 },
      ],
    }),
  ),
);
assert.ok(Number.isFinite(uff.energy) && uff.coordinates.length === start.length);
assert.throws(
  () => butanol.rdkit_force_field_optimize_json(JSON.stringify(start), JSON.stringify({ force_field: "GAFF" })),
  /rdkit_force_field_error/,
);
assert.throws(
  () =>
    butanol.rdkit_force_field_optimize_json(
      JSON.stringify(start),
      JSON.stringify({ restraints: [{ kind: "distance", atoms: [0, 99], min: 1, max: 2, force_constant: 1 }] }),
    ),
  /rdkit_restraint_error/,
);
assert.throws(
  () => butanol.rdkit_force_field_optimize_json(JSON.stringify(start), JSON.stringify({ max_iters: 1e9 })),
  /rdkit_force_field_limit/,
);

// Coordinate maps: mapped heavy-atom distances are kept.
const core = [0, 1, 2, 3].map((i) => [i, start[i]]);
const mapped = JSON.parse(butanol.rdkit_embed_with_coord_map_json(JSON.stringify(core), 42, 0));
for (const [i, p] of core) {
  for (const [j, q] of core) {
    assert.ok(Math.abs(dist(mapped[i], mapped[j]) - dist(p, q)) < 0.05);
  }
}
const constrained = JSON.parse(butanol.rdkit_constrained_embed_json(JSON.stringify(core), 2342, true));
assert.ok(constrained.rms < 0.1, String(constrained.rms));
const ensemble = JSON.parse(butanol.rdkit_embed_multiple_confs_json(4, 42, -1, true, JSON.stringify(core)));
assert.equal(ensemble.length, 4);
assert.throws(() => butanol.rdkit_embed_with_coord_map_json("[[99,[0,0,0]]]", 42, 0), /rdkit_atom_index/);
assert.throws(() => butanol.rdkit_embed_multiple_confs_json(1000, 42, -1, true), /rdkit_ensemble_limit/);

// RMS pruning: RDKit EmbedMultipleConfs(AddHs(benzoic acid), 10,
// randomSeed=7, pruneRmsThresh=0.3) keeps 1 conformer. The Kekulé spelling
// must prune the same way (ring flips are symmetric after sanitization).
for (const smiles of ["OC(=O)c1ccccc1", "OC(=O)C1=CC=CC=C1"]) {
  const acid = wasm.add_hydrogens(wasm.parse_smiles(smiles));
  const pruned = JSON.parse(acid.rdkit_embed_multiple_confs_json(10, 7, 0.3, true));
  assert.equal(pruned.length, 1, smiles);
  const all = JSON.parse(acid.rdkit_embed_multiple_confs_json(10, 7, -1, true));
  assert.equal(all.length, 10);
  assert.deepEqual(JSON.parse(acid.rdkit_prune_conformers_by_rms_json(JSON.stringify(all), 0.3, true)), [0]);
  assert.equal(JSON.parse(acid.rdkit_prune_conformers_by_rms_json(JSON.stringify(all), -1, true)).length, 10);
  acid.free();
}
butanol.free();

console.log("RDKit-compatible WASM 3D tools passed");
