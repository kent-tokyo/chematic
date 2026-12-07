# Stereochemistry vs RDKit on unseen PDB components: result (2026-12-07)

Run of the [pre-registered protocol](PROTOCOL.md): workflow run
[47777704815](https://github.com/kent-tokyo/chematic/actions/runs/47777704815),
chematic built from main `bc0b117d` (includes the multi-axis CIP work, #1716),
RDKit 2026.9.3, Linux x86-64 GitHub runner. Set: 1,123 CCD stereo SMILES
(1,168 candidates; 33 element, 11 unparsed, 1 size/fragment skips), none of
which was in the repository or visible to the implementers before the run.
Files: [`stereo-set.json`](stereo-set.json), [`stereo-result.json`](stereo-result.json),
[`stereo-summary.txt`](stereo-summary.txt).

## Result against the pass condition

The pre-registered condition was **zero differing molecules in every lane**. It was **not met**.

| Corpus | Lane | Compared | Differing molecules |
|---|---|---:|---:|
| components | cip (default, accurate) | 582 | 0 |
| components | chiral_centers | 1,123 | 0 |
| components | smiles | 582 | 0 |
| components | isomer_count | 1,123 | 0 |
| components | isomers | 1,123 | 0 |
| components | cip_legacy | 582 | **72** |
| stereoisomers (≤3 each) | cip, chiral_centers, smiles, isomer_count | 152–154 | 0 |
| stereoisomers | isomers | 154 | **2** (RDKit non-canonical spelling) |
| stereoisomers | cip_legacy | 152 | **127** |
| enhanced stereo (CXSMILES) | cx_smiles, isomer_count | 99 | 0 |
| enhanced stereo | isomers | 99 | **1** (RDKit non-canonical spelling) |

## What the misses are

- `cip_legacy` is `cip_stereo(mode="legacy")`, chematic's old approximate
  engine (the default through 1.2.12, now deprecated), compared with RDKit's
  `rdCIPLabeler`. It differs on ring centres of sugars, nucleotides and
  phosphates (for example one of four ring centres labelled the other way);
  it also differs from RDKit's own old `_CIPCode` labels on 76 of 543
  molecules, so it matches neither RDKit labeler. It is not the default and
  was not part of the recent CIP work.
- The three `isomers` rows are bridged bicyclic enumerations where RDKit's own
  enumerator emits a spelling that is not its canonical one; the lane records
  them as `rdkit_noncanonical_spelling`, not as a configuration difference. They
  still count against the zero-difference condition as written.

Every default lane (accurate CIP, chiral centres, canonical SMILES stereo,
stereoisomer count, CXSMILES enhanced stereo) has zero differing molecules on
this set. The miss is published as registered; it is not reclassified away.
