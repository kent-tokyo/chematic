# mmCIF SASA against FreeSASA (2026-12-16)

`MmcifStructure.sasa` (Shrake-Rupley, ProtOr radii) compared with FreeSASA
2.2.1 (PyPI) by `scripts/validation/mmcif_sasa_freesasa.py`. For each file
the polymer atoms of the first model are selected (first alternate location,
hydrogens left out). FreeSASA's `calcCoord` then measures the same
coordinates with chematic's radii (Shrake-Rupley, 100 points, probe 1.4 Å),
and FreeSASA's default classifier is asked for the radius of every atom.

## Development set: repository test files

Source build of the PR branch (debug profile), CPython 3.13, Linux x86-64.
These nine files are the repository's mmCIF fixtures and were inspected
while building the feature; they are development data.

| File | Atoms | chematic Å² | FreeSASA same radii Å² | Max atom diff | Element radii |
|---|---:|---:|---:|---:|---:|
| 1crn | 327 | 3001.132 | 3001.132 | 0 | 0 |
| 1aay | 1,157 | 8463.323 | 8463.323 | 0 | 0 |
| 1brs | 4,638 | 26952.916 | 26952.916 | 0 | 0 |
| 1d3z (model 1, 629 H left out) | 602 | 5000.340 | 5000.340 | 0 | 0 |
| 1ehz | 1,652 | 12726.405 | 12726.405 | 0 | 323 |
| 1stp | 901 | 7054.180 | 7054.180 | 0 | 0 |
| 1stp assembly 1 | 3,604 | 19276.463 | 19276.463 | 0 | 0 |
| 4ins | 806 | 5971.660 | 5971.660 | 0 | 0 |
| 1ake | 3,312 | 21230.972 | 21230.972 | 0 | 0 |

Every per-atom area is bit-identical. Radius parity: every atom the FreeSASA
classifier types (15,676) gets the same ProtOr radius; the 323 untyped atoms
of 1ehz are modified nucleotides (1MA, 2MG, 5MC, 5MU, 7MG, H2U, M2G, OMC,
OMG, PSU), which chematic measures with element radii and reports as
unclassified. `results.json` keeps each row.

## Pre-registered PDB set (protocol, fixed before the run)

- **Selection:** every entry ID in the RCSB current holdings
  (`data.rcsb.org/rest/v1/holdings/current/entry_ids`) whose
  `sha256("chematic-sasa-2026-12-16:" + ID)` hex digest starts with `000`,
  excluding the nine development IDs above. mmCIF from
  `files.rcsb.org/download/<ID>.cif.gz`.
- **Run:** `.github/workflows/mmcif-sasa-freesasa.yml` (release wheel built
  from the PR commit, FreeSASA 2.2.1 hash-pinned, CPython 3.12).
- **Pass:** on every measured file, maximum per-atom area difference
  ≤ 1e-9 Å² and zero radius mismatches. Download failures and chematic
  refusals are counted and listed, never counted as matches.
- Once run, the set is development data.

Result (run 49795547730, commit 9df1c811, 2026-12-16): **pass.** 67 of
264,843 entries selected, 67 downloaded, 67 measured, 0 refused.
480,910 heavy atoms (494 to 38,760 per entry; 41,517 hydrogens skipped);
480,776 with a FreeSASA ProtOr radius, 134 on element radii. Maximum
per-atom area difference 0.0 Å² (bit-identical totals on every entry) and
0 radius mismatches. The set is now development data.
