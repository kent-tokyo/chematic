# Coupled 3D tetrahedral and exocyclic alkene stereo

These original and permuted 3D V2000 and V3000 records are generated from the pinned CIP
Validation Suite inputs by `scripts/validation/isomer_truth/runner.py`. The
independent, toolkit-free referee graded each of the corresponding output
SMILES in `graded.tsv` as identical to the suite truth. Different spellings in
the two atom orders are independently graded; this fixture does not claim the
canonical writer itself is atom-order invariant.

VS279 has an acyclic centre whose two ring-containing substituents differ
through remote stereochemistry. Its V2000 files are generated from the pinned
suite; V3000 files are written by the toolkit-free referee. The corresponding
SMILES were graded against the suite truth.

`acyclic-same.mol` and `acyclic-opposite.mol` were generated with RDKit
2025.09.3 using explicit hydrogens and embedding seed 17 from respectively
`OC(C)(C[C@H](F)Cl)C[C@H](F)Cl` and
`OC(C)(C[C@H](F)Cl)C[C@@H](F)Cl`. They test that identical remote stereo
does not create a central stereocentre while opposite stereo is preserved.
The toolkit-free referee graded their generated 3D coordinates and output.

The `isotope-methyl` and `isotope-fluoro` controls were generated with RDKit
2025.09.3 and embedding seed 97 from `C[C@H]([13CH3])O` and
`[18F][C@](F)(Cl)Br`. The toolkit-free referee graded their geometry and
output; they check that isotopic differences still distinguish ligands.

The two `symmetric-*.mol` controls were generated from `CC=C1CCCCC1` and
`CC=C1CC(C)(C)C1` using RDKit 2025.09.3, explicit hydrogens, and embedding
seed 42. Neither ring can acquire E/Z stereochemistry by changing its spatial
conformation. They check that the new recovery path does not create stereo.

`VS246-orig-explicit.mol` adds hydrogen coordinates to the original VS246
structure using RDKit 2025.09.3. The explicitly unknown double-bond flag
written by RDKit with `includeStereo=False` was removed for the positive
geometry test; both its input and the resulting SMILES were independently
graded against VS246. A separate test restores that flag and confirms it
prevents speculative recovery.

`ring-control-0` through `ring-control-3` are symmetric cage and spiro
molecules generated with RDKit 2025.09.3 and embedding seed 42. Their 3D MOL
inputs and outputs were checked by the toolkit-free referee against their
stereo-free source SMILES. Their graded baseline spellings are retained in
`ring-controls.tsv` to detect changes. One baseline spelling contains
redundant tetrahedral marks that the referee classifies as non-stereogenic;
this check does not claim the writer suppresses all such marks.

`hard-symmetry-11gv.mol` is extracted from the repository's
`pdb-recent-ligands-2026h2-v1.sdf` as `11GV_A1DEQ`. The independent isomer
referee classified its baseline and candidate outputs as correct. It exercises
unresolved provisional cage centres in a molecule with other real stereo;
its input corpus was available during development and is not a holdout.

`VS289-*` (ring fusion) and `VS291-*` (spiro) are centres that RDKit does not
list as potential stereocentres. `orig` is the suite record; `perm`,
`orig-v3000` and `mirror` (z negated) were written from it with RDKit 2026.09.3.

`ring-symmetric-0` through `ring-symmetric-4` (spiro[4.4]nonane, adamantane,
cubane, a propellane, spiro[5.5]undecane) were generated with RDKit 2026.09.3,
explicit hydrogens and embedding seed 11. They must gain no stereo.
