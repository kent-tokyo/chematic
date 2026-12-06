# Coordinate-blind SDF exposure screening

`scripts/validation/screen_sdf_exposure.py` applies the existing historical
graph index to each SDF record. It verifies the index and the pinned screening
wheel, checks the input SHA-256, strips coordinates and properties through the
existing graph-only parser, and records outcomes by record number. It rejects
an incomplete trailing record and refuses to overwrite its inputs.

A match to an exact or normalized graph indicates overlap with the indexed
sources. A normalized or coarse scaffold match is a broader structural signal,
not evidence that the whole molecule or reference pose is identical. The
index's exposure inventory is incomplete, so nonmatches are `unverified`, not
proof of independent data. Unsupported and incompletely enumerated records are
reported separately.

## Exposed development example

The 300 PDB ligand records from draft PR #1620 had input SHA-256
`60a5e3e6ff7fb87eefb48ad64933a0c6d1b280f0ce9fa9a2f85b32158828bb42`.
With RDKit 2026.03.3, the version used to build the historical index, the
results were one exact graph match, one normalized graph match, 50 normalized
scaffold matches, six coarse scaffold matches, two refusals for incomplete
tautomer enumeration, and 240 unverified records. The dataset has already been
used for development and is not a fresh sealed evaluation. Raw record-level
statuses and provenance are in [pdb-recent.json](pdb-recent.json).

An exploratory run with RDKit 2026.09.3 assigned the 56 scaffold matches to
coarse scaffolds instead. That run did not satisfy the index's pinned backend
contract and is not the result reported here. The command verifies 474 installed
wheel files against the pinned wheel before screening.

Run the command in the verified RDKit environment:

```sh
python scripts/validation/screen_sdf_exposure.py \
  --candidate /tmp/pdb-recent.sdf \
  --wheel /path/to/rdkit-2026.3.3-cp312-cp312-macosx_11_0_arm64.whl \
  --expected-sha256 60a5e3e6ff7fb87eefb48ad64933a0c6d1b280f0ce9fa9a2f85b32158828bb42 \
  --output /tmp/pdb-recent-screen.json
```

This verifies only the indexed sources. Source-use attestations, additional
historical datasets, stereochemical and coordinate overlap, and external review
remain separate requirements for an independent evaluation.
