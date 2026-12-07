# PubChem all-single heteroatom aromaticity follow-up

RDKit 2026.09.3 marks some rings aromatic even when their input bonds are all
single. The previous RDKit-parity fast path returned the unchanged graph for
all-single molecules, missing cases such as `S1SSSS1`, phosphorus cages and
certain nitrogen rings. This change checks for a cycle of eligible donors
before taking the shortcut when there are at least three potentially cyclic
heteroatoms. It keeps the original fast path for the common case with fewer
than three such atoms. A six-sulfur ring and ordinary saturated carbon,
nitrogen and sulfur rings are negative controls. The test suite pins both
RDKit aromatic atom indices and 2048-bit Morgan fingerprints.

## PubChem comparison

The source is the first 10,000,949 CID records streamed from the official
PubChem `Compound/Extras/CID-SMILES.gz` on 2026-12-07 UTC (source
Last-Modified 2026-12-07 14:44:34 UTC). The source prefix SHA-256 is
`1cb968004c9025ce719b958d7156732c6f68b75178443f288be701a131823b45`.
CID order is strictly increasing; different CIDs do not guarantee different
structures. The input contains unusual inorganic structures and is not a
representative random sample.

The baseline source (`a083410f`) and RDKit were first compared row by row for
atom count and 2048-bit radius-2 Morgan fingerprints. Of 10,000,949 scanned
rows, 215 failed in RDKit, 604 had different atom counts and 130 had different
fingerprints. The other 10,000,000 rows made the separate common benchmark
input. The complete [baseline exclusions](baseline-exclusions.jsonl) are
retained, including CIDs and reasons.

The candidate was then checked in two scopes:

- On **all of the first 500,000 source rows**, the number of fingerprint
  differences fell from 41 to 20. The 29 RDKit errors and one atom-count
  difference remained. No new difference or changed failure category was
  found among these 500,000 rows. [Comparison](first-500k-comparison.json).
- Of the **130 original fingerprint mismatches** from the full scanned
  prefix, 38 now match and 92 still differ; no candidate error occurred.
  Only those 130 cases were rerun in this check, not all ten million rows.
  [Comparison](fingerprint-exclusions-comparison.json).

This is a targeted compatibility improvement, not full RDKit parity. The
remaining differences include other aromaticity and chemistry cases; the
atom-count and RDKit-input failures were not addressed.

## Performance check

Five alternating fresh-process blocks on one Apple M4 compared source-built
CPython 3.13 wheels for `a083410f` and this change. Each process read 100,000
rows into memory first, then timed parsing plus one Morgan or TPSA calculation
and return-value collection. Output hashes match between arms for every
block. The PubChem sample is the first 100,000 rows of the filtered common
input, so it deliberately excludes the known discrepancies. File I/O and
hashing are outside the timer.

| Input and operation | Baseline median ms | Candidate median ms | Median paired baseline/candidate |
|---|---:|---:|---:|
| ChEMBL, Morgan | 957.89 | 939.41 | 0.991× |
| ChEMBL, TPSA | 609.78 | 607.91 | 1.004× |
| PubChem common, Morgan | 1,055.01 | 1,033.34 | 1.002× |
| PubChem common, TPSA | 835.88 | 818.30 | 1.012× |

Ratios are the median of the five per-block ratios, not the ratio of the
displayed medians. A separate FPSim2 index build ran on the shared host during
this timing, so these results are a regression screen, not an isolated
performance claim. One host, two fixed samples and five blocks cannot exclude
small regressions elsewhere. [Raw timings](performance-pairs.json).

## Inputs and reproduction

The first 500,000 source rows have SHA-256
`c6e483996f6c9427225ace5c8326ea61aaf8681abd17629b02dfcb8bf2a490f7`
including CID and SMILES columns. The 100,000-row performance inputs have
SMILES-only SHA-256 values
`bdc698c247ad43641e924c77c6543b7aeaba08b11df0e0d580cda577a4fdcd30`
(ChEMBL) and
`7019bd7f334fb8ccf6890974a460eb630b2a3408b591f165c70cfacb462a9fed`
(filtered PubChem). The full selection hashes and counts are in
[selection metadata](pubchem-selection-metadata.json). The PubChem source is
mutable; retain and verify the recorded prefix before reproducing. Its
[official download location](https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/CID-SMILES.gz)
and the ChEMBL mirror provenance in the
[million-row TPSA record](https://github.com/kent-tokyo/chematic/blob/56167ce2c35ce16b47833abd8125eb13b3d9b595/benchmarks/2026-12-08-million-tpsa/README.md)
are distinct inputs.

The baseline and candidate wheel SHA-256 values were
`5970183483a0fa3a409833307e5c446953954f34a8c8f08f6798aa486a8a7168` and
`93d7d3434680b6bcfcc911b65b974c32ccd48eedad5613857ba66f90de2b0fae`.
The candidate wheel predates comment-only edits. The actual local
[500k comparator](compare-first-500k.py), [excluded-case comparator](compare-excluded-fingerprints.py),
[performance worker](performance-worker.py) and [driver](performance-driver.py)
are retained; their machine-specific paths need adjustment.
