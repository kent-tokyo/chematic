# 2D depiction and reaction drawing vs RDKit and Indigo: pre-registered unseen comparison

Registered 2026-12-09 before any run on these sets. Neither set has been
used to develop or tune chematic's layout or reaction drawing.

## Software

- chematic: wheel built from the `main` commit the workflow is dispatched on,
  which must contain PR #1842 (reaction drawing, `reaction_coords`) and
  PR #1843 (narrow forks). Recorded in `source-sha.txt`.
- RDKit 2026.09.3 (`rdkit==2026.9.3`), Indigo 1.49.0 (`epam.indigo==1.49.0`),
  CPython 3.12, `ubuntu-latest`.

## Set M: molecules (PubChem random sample)

`scripts/benchmarks/fetch_pubchem_random_smiles.py --seed 20261209 --draw 6000
--max-cid 175000000`: 6,000 distinct CIDs drawn uniformly from 1..175,000,000,
SMILES from PubChem PUG REST at run time. Every returned row that RDKit,
chematic and Indigo all read with the same atom count is scored by
`scripts/benchmarks/layout_2d_quality_three_engines.py` (metrics defined
there: clash, crossing, bond-length spread > 0.2, narrow fork). The fetched
SMILES file is uploaded with the results.

**Pass (M)**, on the scored rows, chematic against each of RDKit and Indigo:

1. more *clean* rows (no clash and no crossing);
2. no more rows with a clash;
3. no more rows with a crossing;
4. no more rows with bond-length spread > 0.2.

Rows with a narrow fork are reported for all three and are not a pass
criterion: on the development corpus chematic has more of them (34 vs 2 per
10,000), which this run measures again rather than hides.

## Set R: reactions (USPTO-50k test split)

The `test` split of the pinned USPTO-50k file already used by
`uspto-template-rdkit-holdout.yml` (ml-jku/mhn-react a3e0cc6f, sha256
be7a15e6…). That file has no atom-mapped reactions, so the mapped
`rxn_smiles` come from connorcoley/retrosim `retrosim/data/data_processed.csv`
(the same Schneider USPTO-50k reactions; `master` resolved to a commit at run
time, commit and file sha256 recorded in `source-sha.txt`), joined by
`scripts/benchmarks/uspto50k_mapped_split.py`: a reaction is in the test set
when its map-free canonical product is a product of test rows only. Each
reaction with a kept core of at least 3 atoms is scored by
`scripts/benchmarks/reaction_depiction_quality.py` (metrics defined there).

The validation split stays reserved for later reaction-parity work and is not
used here.

**Pass (R)**, on the scored reactions:

1. chematic *consistent* (kept atoms move < 0.1 bond length between reactant
   and product drawing) in more reactions than RDKit's
   `Compute2DCoordsForReaction` and than Indigo's `layout()`;
2. chematic products with a clash: no more than RDKit
   (`Compute2DCoordsForReaction`), RDKit with
   `GenerateDepictionMatching2DStructure`, or Indigo;
3. chematic *clean* products (no clash, no crossing): no fewer than each of
   the three.

RDKit with `GenerateDepictionMatching2DStructure` is expected to be
consistent in every scored reaction (it holds the kept atoms by
construction); criterion 1 does not compare against it.

## Reporting

All numbers are reported as measured, pass or fail, in
`benchmarks/2026-12-09-depiction-holdout/RESULTS.md` with the run id. A
failure is recorded as a failure; the sets are then exposed and not reused
as unseen.
