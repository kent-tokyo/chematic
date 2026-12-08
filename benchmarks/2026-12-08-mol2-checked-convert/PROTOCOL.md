# Checked MOL2 conversion on unseen PDB components: pre-registered protocol (2026-12-08)

Written and committed before the set was fetched or any result was seen.

## What is tested

`convert_to_mol2_checked` (Rust `hub_convert_to_mol2_checked`, Python and
WASM bindings) at the commit that adds this file. Each record keeps the
ordinary hub MOL2 when chematic's RDKit-compatible MOL2 reader reads it back
to the source's canonical identity, else a screened 3D MOL2 (seed 42, two
attempts), else a checked 2D V2000 MOL. The ordinary
`convert(smiles, "smi", "mol2")` output is measured in the same run as the
unchecked baseline.

## Set

CCD stereo SMILES of PDB chemical components first released **2023-01-01 to
2023-06-30**, fetched at run time by
`scripts/benchmarks/fetch_ccd_stereo_set.py` (NON-POLYMER, 150-800 Da,
organic elements, one fragment, 8-80 heavy atoms). Disjoint from every earlier
PDB window in this repository (2023-07 and later). The exposed development
set was rows 0-399 of `rdkit-js-browser-10k-v1.smi` (`dev400.json`).

## Harness

`scripts/validation/mol2_checked_convert_differential.py --manifest`, RDKit
2026.9.3, one subprocess per row, four workers, 90 s per row. A row is exact
when RDKit's canonical isomeric SMILES of the returned text (read with
`MolFromMol2Block` or `MolFromMolBlock` as the returned format says) equals
RDKit's canonical isomeric SMILES of the input.

## Reported numbers (all published, whatever they are)

- unchecked baseline: ordinary MOL2 exact count;
- checked: returned, exact, MOL2 adoption (`format == "mol2"`), method mix,
  refusals, timeouts and worker errors;
- agreement of the in-process plain-MOL2 verdict with RDKit's read-back.

## Pass condition (fixed before any result)

1. Zero returned records that RDKit does not read back exactly;
2. zero rows where the in-process verdict keeps the ordinary MOL2 but RDKit
   reads it back differently (false accept);
3. zero worker errors.

Refusals and timeouts are not failures of the condition but count against
adoption and are listed. Run once; any difference is published in README.md.
