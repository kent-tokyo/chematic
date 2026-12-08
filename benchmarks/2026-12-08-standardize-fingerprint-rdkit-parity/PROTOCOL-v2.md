# Fingerprints, descriptors and standardization vs RDKit: unseen set v2 (2026-12-08)

v1 ([PROTOCOL.md](PROTOCOL.md)) met its condition on U1 and failed on U2
(15 molecules, README.md). After v1 these changes were made, using only
those 15 molecules: Cleanup keeps a hydrogen atom that alone defines a
double bond's E/Z, SuperParent canonicalizes tautomers with that hydrogen
still an atom, `NHOHCount` counts hydrogen atoms, `NumBridgeheadAtoms` uses
RDKit's symmetrized SSSR.

Same harness, lanes, comparison and classification rules as v1, at the
commit that adds this file; RDKit 2026.9.3.

## Set

**V2**: CCD SMILES of PDB chemical components first released
**2023-07-01 to 2023-12-31**, fetched at run time by
`scripts/benchmarks/fetch_ccd_stereo_set.py` (organic elements, one
fragment, 8-80 heavy atoms). Disjoint from every earlier chematic set (U2
2024-01..06, drawing sets 2024-07..2025-12, stereo sets 2026).

U1 is run again for regression only; it is no longer unseen and is not part
of the condition.

## Pass condition (fixed before any result)

For V2: **zero `mismatch` in every lane.** Run once; any failure is
published as is.
