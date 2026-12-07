# PubChem exocyclic donor ordering follow-up

The RDKit-parity aromaticity model used Pauling electronegativity to decide
whether an exocyclic multiple-bond partner steals an electron. RDKit
2026.09.3 instead orders elements by the number of outer-shell electrons,
with lower atomic number breaking ties. For example, RDKit considers selenium
and tellurium more electronegative than carbon for this algorithm. This change
uses the RDKit ordering and a table pinned against
`Chem.GetPeriodicTable().GetNOuterElecs()` for atomic numbers 0–118.
[RDKit's implementation at the release commit](https://github.com/rdkit/rdkit/blob/2b54009e0b381fa12447402412dd0701d16f8138/Code/GraphMol/PeriodicTable.h)
shows the ordering. This is a compatibility rule for that algorithm, not a
claim about physical electronegativities.

Tests pin RDKit aromatic atom indices and 2048-bit radius-2 Morgan bits for
selenium and tellurium examples, together with sulfur and oxygen controls.

## PubChem comparison

Using the same PubChem prefix and baseline exclusions as the
[all-single heteroatom follow-up](https://github.com/kent-tokyo/chematic/blob/96df40ffd248eea5db208b199850a18b8eef2cba/benchmarks/2026-12-08-pubchem-hetero-aromaticity/README.md),
the candidate was checked in two scopes:

- Across the **first 500,000 source rows**, Morgan fingerprint differences
  versus RDKit fell from 41 to 22. The 29 RDKit errors and one atom-count
  difference remained. No new mismatch or changed failure category was
  found among those rows. [Comparison](first-500k-comparison.json).
- Of the **130 baseline fingerprint mismatches** in the full 10,000,949-row
  prefix, 87 now match and 43 remain different; no candidate error occurred.
  Only those 130 cases were rerun over the full prefix, not every row.
  [Comparison](fingerprint-exclusions-comparison.json).

The 87 corrected CIDs are disjoint from the 38 corrected by the separate
all-single-ring change, as measured independently from the same baseline.
The two changes were not combined in this measurement. Other mismatches,
atom-count differences and RDKit input failures are not resolved by this PR.
PubChem records are CID-unique but may contain duplicate structures, and the
first records are not a representative random sample.

## Performance check

Five alternating fresh-process blocks on one Apple M4 compared source-built
CPython 3.13 wheels for baseline `a083410f` and this change. Per process,
100,000 rows were loaded first; the timer covers parsing plus one Morgan or
TPSA calculation and return-value collection, but excludes input and hashing.
The PubChem sample comes from the filtered common dataset, so known original
differences are excluded. Output hashes matched between arms in all blocks.

| Input and operation | Baseline median ms | Candidate median ms | Median paired baseline/candidate |
|---|---:|---:|---:|
| ChEMBL, Morgan | 892.05 | 894.25 | 0.998× |
| ChEMBL, TPSA | 575.40 | 577.79 | 0.995× |
| PubChem common, Morgan | 981.90 | 981.21 | 1.001× |
| PubChem common, TPSA | 772.25 | 773.89 | 0.996× |

Ratios are medians of paired block ratios, not ratios of displayed medians.
A single shared host and these fixed samples cannot exclude small regressions
elsewhere. [Raw timings](performance-pairs.json).

## Inputs and reproduction

The first 500,000 PubChem CID/SMILES lines hash to
`c6e483996f6c9427225ace5c8326ea61aaf8681abd17629b02dfcb8bf2a490f7`.
The 100,000-row ChEMBL and filtered PubChem performance SMILES hash to
`bdc698c247ad43641e924c77c6543b7aeaba08b11df0e0d580cda577a4fdcd30` and
`7019bd7f334fb8ccf6890974a460eb630b2a3408b591f165c70cfacb462a9fed`.
The baseline and candidate wheel SHA-256 values are
`5970183483a0fa3a409833307e5c446953954f34a8c8f08f6798aa486a8a7168` and
`ea6e848ef5ef825a1384414c5286f62d4c032437e5a8bda1522d4138903e4d4f`.
The PubChem bulk source is mutable; the linked follow-up records the source
snapshot and full prefix hashes. The baseline exclusions and input need to be
restored locally before running the retained [500k comparator](compare-first-500k.py),
[excluded-case comparator](compare-excluded-fingerprints.py),
[performance worker](performance-worker.py), and [driver](performance-driver.py).
Their paths are specific to the measurement machine.
