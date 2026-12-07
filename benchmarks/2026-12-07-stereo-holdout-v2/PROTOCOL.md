# Stereochemistry vs RDKit on unseen PDB components: pre-registered protocol (2026-12-07)

Written and committed before the set is fetched. The implementation work
(multi-axis CIP and others) is done by a different thread than the one that
chose this set, so the set cannot be tuned to.

## Set

CCD stereo SMILES of PDB chemical components first released 2026-06-01 to
2026-12-07, NON-POLYMER, 150-800 Da, organic elements, one fragment, 8-80
heavy atoms, **excluding** components of the two 3D sets
(`pdb-recent-ligands-2026h2-v1` and `-v2`). Fetched by
`scripts/benchmarks/fetch_ccd_stereo_set.py` from RCSB at run time (the SMILES
are not in the repository before the run), visited in sha256 order, all kept.

## Comparison

`scripts/validation/rdkit_stereo_differential.py --only-manifest` on the
fetched manifest, chematic built from the commit under test vs RDKit 2026.9.3:
lanes `cip` (accurate), `cip_legacy`, `chiral_centers`, `smiles`
(canonical-SMILES stereo), `isomer_count`, `isomers`, plus the CXSMILES
enhanced-stereo lane, on the components and on the stereoisomers the script
enumerates from them (max 3 per molecule, seeded).

## Pass condition (fixed before any result)

Zero differing molecules in every lane. Any difference is published with the
molecule list; it counts against the condition even if it later turns out to
be an RDKit quirk (it is then classified, not removed).
