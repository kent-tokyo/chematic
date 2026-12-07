# Stereochemistry vs RDKit, second unseen set: pre-registered protocol (2026-12-07)

Written and committed before the set is fetched. This is the second check
after [holdout v2](../2026-12-07-stereo-holdout-v2/README.md), which missed its
literal condition because of the deprecated `cip_legacy` lane and three RDKit
non-canonical spellings. The condition below is revised **after** seeing v2
and **before** this set is fetched; it is stricter on the default lanes and
states the two classes up front.

## Set

CCD stereo SMILES of PDB chemical components first released 2026-01-01 to
2026-05-31 (a window no earlier chematic set used: the 3D sets and holdout v2
all start at 2026-06-01), NON-POLYMER, 150-800 Da, organic elements, one
fragment, 8-80 heavy atoms, excluding components of the earlier 3D sets and
holdout v2. Fetched by `scripts/benchmarks/fetch_ccd_stereo_set.py` from RCSB
at run time, visited in sha256 order, all kept. No code is changed between
this commit and the run other than the results workflow.

## Comparison

`scripts/validation/rdkit_stereo_differential.py --only-manifest`, chematic
built from the commit under test vs RDKit 2026.9.3: lanes `cip` (accurate),
`chiral_centers`, `smiles`, `isomer_count`, `isomers`, `cip_legacy`, and the
CXSMILES enhanced-stereo lane, on the components and on the stereoisomers the
script enumerates (max 3 per molecule, seeded).

## Pass condition (fixed before any result)

1. Zero differing molecules in `cip`, `chiral_centers`, `smiles`,
   `isomer_count` and the CXSMILES lanes (components and stereoisomers).
2. In `isomers`: zero molecules classed `mismatch`. Molecules classed
   `rdkit_noncanonical_spelling` (RDKit's enumerator emits a spelling that is
   not its own canonical one; chematic equals the reparsed canonical form) are
   listed and counted but do not fail the condition.
3. `cip_legacy` (deprecated since #1724, labels unchanged) is run and
   published; it is excluded from the condition.

Any difference is published with the molecule list; a difference in (1) fails
the condition even if it later turns out to be an RDKit quirk (it is then
classified, not removed).
