# Stereo through drawing-format conversions on unseen PDB components: pre-registered protocol (2026-12-08)

Written and committed together with the workflow that fetches the set, before
the set is fetched. The development set was rdkit-js-browser-10k-v1 only
(see README.md); nobody working on this change has looked at the components
below.

## Why

The 1.3.2 external review found the hub path CDX -> CDXML dropping the
configuration of a bridgehead nitrogen (0/4 examples), although the direct
CDXML/CDX writers kept it (4/4). Rewriting a drawing read from a file
(CDX/CDXML/MOL -> CDXML/MOL) used the file's coordinates, and on that path

1. a nitrogen centre read from a drawing (lone pair stored as an explicit
   fourth neighbour) got no wedge,
2. double bonds without declared E/Z were not marked "either", so readers
   took a configuration from the drawing, and
3. a neighbouring centre's wedge was read as the E/Z marker of a double bond.

## Set

CCD stereo SMILES of PDB chemical components first released **2025-07-01 to
2025-12-31** (a window used by no earlier set: the stereo holdouts used
2026-01..05 and 2026-06..12), NON-POLYMER, 150-800 Da, organic elements, one
fragment, 8-80 heavy atoms, fetched at run time by
`scripts/benchmarks/fetch_ccd_stereo_set.py`. Components without stereo in
RDKit's canonical SMILES are skipped.

## Comparison

`scripts/validation/drawing_format_stereo_roundtrip.py` with RDKit 2026.9.3
on two arms: the published chematic 1.3.2 wheel and a wheel built from the
commit under test. Six lanes, each read back by RDKit and compared with
RDKit's canonical isomeric SMILES of the source: SMILES -> CDXML,
SMILES -> CDX -> CDXML, CDXML -> CDXML, SMILES -> MOL, MOL -> CDXML,
CDXML -> MOL.

A molecule counts when RDKit's own MOL round trip (`MolToMolBlock` ->
`MolFromMolBlock`) reproduces it ("expressible"); the others are reported
separately and do not count.

## Pass condition (fixed before any result)

For the commit under test: **zero mismatches and zero errors in every lane
over the expressible molecules.** The run is done once; any difference is
published with the molecule list and counts against the condition even if it
later turns out to be an RDKit quirk.
