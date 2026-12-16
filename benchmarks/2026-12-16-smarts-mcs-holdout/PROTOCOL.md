# SMARTS and MCS with default settings vs RDKit: pre-registered holdout (2026-12-16)

Written and committed before the holdout molecules are selected or any
result on them is seen. Nothing in this file is changed after the run,
except for an addendum section that states its date and reason.

## Question

Does a user who calls chematic **without options** get the same SMARTS
matches and the same maximum common substructure (MCS) size as a user who
calls RDKit 2026.9.3 without options, on molecules no SMARTS or MCS work in
this repository has been developed or measured on?

A development check on 200 pairs of `rdkit-js-browser-10k-v1.smi`
(rows 0–399, already seen) with the published 1.3.7 wheel showed that the
default MCS calls differ in 82 of 200 pairs: chematic's default bond
comparison is RDKit's `CompareOrderExact` and its default objective is
atom-first, while RDKit's `FindMCS` defaults are `CompareOrder` and
`maximizeBonds=True` (bond-first). With those two options set, the same
200 pairs had 0 differences. The change that makes them the defaults is
developed on development rows only; this holdout is run once afterwards.

## Holdout molecules

Selected by [`smarts_mcs_default_holdout.py select`](../../scripts/validation/smarts_mcs_default_holdout.py)
from ChEMBL 36 `chembl_36_chemreps.txt.gz` (SHA-256
`f9c2fa730ac5000da9b0c0d4033c99bfd8fe2b99950f19df1d842c6e73dd7cc4`,
downloaded on the runner; ChEMBL data is provided by EMBL-EBI under CC BY 4.0):

1. skip the first 400 data rows (used by the toolkit-landscape MCS
   comparison and its three early-stop pairs);
2. keep rows whose `chembl_id` SHA-256 hex digest starts with `a5`
   (about 1 in 256 rows), ordered by that digest;
3. drop rows RDKit cannot parse, with more than 100 heavy atoms, or whose
   RDKit canonical SMILES occurs in `rdkit-js-browser-10k-v1.smi` or
   `rdkit-js-browser-candidates-v1.smi`;
4. take the first 2,000.

Earlier ChEMBL 36 uses in this repository were similarity search (first
1M rows, fingerprints only) and the first 400 rows for MCS; the digest
sample is not restricted against the similarity rows, because no SMARTS or
MCS result was computed on them. The selection's SHA-256 is recorded.

## MCS lane

500 pairs (molecules 0–999 in order: 0+1, 2+3, …) and 100 groups of three
(molecules 1000–1299). Calls:

- chematic: `chematic.find_mcs_smarts_checked(mols)`, no other argument;
- RDKit: `rdFMCS.FindMCS(mols, timeout=10)`, no other argument; when
  canceled, re-run with `timeout=60` and scored against that run.

Statuses: `match` (both complete, same atom and bond counts, and RDKit finds
chematic's SMARTS in every input), `mismatch` (both complete, otherwise),
`chematic_incomplete` (RDKit completes, chematic times out, stops at a
limit or errors), `rdkit_incomplete`, `both_incomplete`.
Time per call (p50/p95/p99) is reported for both, with RDKit's first run.

**Pass**: 0 `mismatch` and 0 `chematic_incomplete`.

## SMARTS lane

Every holdout molecule against RDKit's bundled SMARTS (`RDConfig.RDDataDir`:
WEHI PAINS, FragmentDescriptors, Crippen, FunctionalGroups,
SmartsLib/RLewis and patty; deduplicated, those RDKit parses; the query
list's SHA-256 is recorded). Calls:

- chematic: `Mol.find_matches(smarts)` on `chematic.from_smiles(smiles)`;
- RDKit: `GetSubstructMatches(query, maxMatches=10000)` on
  `Chem.MolFromSmiles(smiles)` (otherwise defaults, `uniquify=True`).

Compared as sets of matched atom sets. A pair where RDKit reaches 10,000
matches is counted as `rdkit_capped` and not compared.

**Pass**: 0 mismatching pairs, 0 chematic errors, 0 molecules chematic
cannot parse.

## Run

Once, by `.github/workflows/smarts-mcs-holdout.yml` on `ubuntu-latest`,
CPython 3.12, with a wheel built from the commit that changes the MCS
defaults. Results are written to `results/` next to this file with the
source commit. Both lanes are published as measured, pass or fail; a
failure is reported with its rows and is not fixed and re-run on the same
molecules.
