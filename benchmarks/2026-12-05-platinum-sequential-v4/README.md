# Sequential Gaussian embedding against Platinum development poses

This development diagnostic compares one raw conformer from each of three paths with the stored protein-bound reference pose: RDKit 2026.09.3 sequential ETversion 4, chematic's corrected-gradient sequential version 4, and chematic's corrected-gradient two-seed retry. The [Platinum dataset paper](https://doi.org/10.1021/acs.jcim.6b00613) describes protein-bound ligand conformations selected from X-ray structures. These 404 development records have been used in earlier work; this is not an independent holdout and the run does not establish general experimental conformer accuracy.

## Inputs and scoring

The local mirrored Platinum Diverse SDF gzip has SHA-256 `8f3a242e76c996f8193de28a37b31319a36e3d58ef32e45130fcb8fb8cbc3a77`. The previously recorded split is `validation/results/platinum-diverse-scaffold-split-audited-2026-11-21.json`, SHA-256 `da9b171d80e2fb4c1da8b443dcbb886660050ce4834ad2ebb4c5a9996818b16b`. Only its 404 `development` entries were selected. The decompressed mirrored SDF has a different byte hash from the original source recorded by the split; the probe checks the pinned mirror hash, record index and name, and indexed canonical stereochemical SMILES against the existing exposure manifest. It does not independently prove that mirrored coordinates are identical to the original archive. Two records failed the identity/scope checks and remain in the full denominator: `2LQ_4PBT_A` has different canonical double-bond stereo from the indexed prior manifest; `NXP_2YCS_A` retains an explicit hydrogen essential to its SMILES stereo, outside this probe's heavy-atom mapping contract. Neither is counted as an embedding failure.

Reference heavy-atom coordinates are mapped to a freshly parsed canonical-SMILES graph by a full chirality-aware substructure match. Generated chematic and RDKit graphs are checked at indexed atomic number, formal charge, aromaticity and bond order, with isomeric canonical SMILES also compared. Isotope-labelled and residual explicit-H input graphs are excluded rather than silently mis-mapped. Every mapped reference is checked for zero self-RMSD. Symmetry-aware heavy-atom RMSD uses RDKit `GetBestRMS` with at most 100,000 matches; this cap can limit symmetry enumeration. CIP/E-Z labels specified by the input are reassigned from each conformer's 3D coordinates and counted separately as matched, inverted or unassigned. This oracle does not cover all forms of stereochemistry.

The geometry screen is a heuristic, not a proof of chemical validity: UFF-supported bond lengths differing by more than 50%, angles differing by more than 35 degrees, and nonbonded heavy-atom pairs at graph distance greater than two closer than 0.65 times the sum of van der Waals radii are flagged. Reference parameters were available for all scored bonds and angles in the 402 valid inputs. No force-field optimization or protein environment is included in either generated conformer. The retry allows up to two seeds, whereas the other two arms each use only the first; all scored retry cases succeeded on their first seed in this run.

## Results

The candidate is an unreleased macOS arm64 CPython 3.12.13 wheel, SHA-256 `22d6ec58faff50eef06d5101eddc02c73ede44774070f2fa4a474085a9be5a86`; the reference RDKit 2026.09.3 wheel is SHA-256 `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`. The loaded chematic extension and all 149 RDKit `.so`/`.dylib` files are checked against wheel contents; this does not prove the identity of every dependency resolved by the OS loader. Both use seed 42, explicit hydrogens, one thread and sequential Gaussian ETversion 4 with experimental torsions and basic knowledge. Two input exclusions leave 402 valid records; all three paths returned coordinates for all 402.

| Measure | RDKit | Corrected | Corrected retry |
| --- | ---: | ---: | ---: |
| Returned coordinates, full 404-record denominator | 402 | 402 | 402 |
| Reference RMSD ≤1 Å, full denominator | 89 | 89 | 89 |
| Reference RMSD ≤2 Å, full denominator | 248 | 245 | 245 |
| RMSD median / p95 / max on 402 valid inputs, Å | 1.70574 / 3.56303 / 4.92732 | 1.69172 / 3.42083 / 4.93564 | 1.69172 / 3.42083 / 4.93564 |
| Molecules with a geometry flag | 16 | 14 | 14 |
| Molecules requiring a second retry seed | — | — | 0 |

There were 519 specified CIP/E-Z labels in 195 of the 402 valid inputs. All were recovered by each path, with no observed inversions or unassigned labels. A 1 Å hit combined with the stereo and full-coverage geometry screens was obtained for 88 RDKit and 87 chematic records; the two excluded inputs remain failures in those full-denominator counts. At the 1 Å RMSD threshold, 84 records passed for both, five only for RDKit, and five only for chematic.

One chematic geometry flag is a nonbonded O–N pair in `ITB_2NVD_A`: 1.965 Å versus this screen's 2.048 Å threshold; RDKit's generated conformer did not trigger that flag. This is a screening result for one conformer, not by itself a proof of an invalid molecular structure. The other flagged cases have angle deviations under the rule above. The retry currently retries generation failures; it does not reject or retry a conformer merely because this external geometry screen flags it.

## Reproduce

Extract the two pinned wheels and NumPy into separate sites and put them on `PYTHONPATH`; set `PYTHON`, `ARCHIVE`, `CANDIDATE_WHEEL` and `RDKIT_WHEEL`. Then run:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 "$PYTHON" \
  scripts/validation/etdg_v4_platinum_development.py \
  --archive "$ARCHIVE" --split validation/results/platinum-diverse-scaffold-split-audited-2026-11-21.json \
  --candidate-wheel "$CANDIDATE_WHEEL" --rdkit-wheel "$RDKIT_WHEEL" --output results.json
```

The [compressed output](results.json.gz) records every selected record, input exclusions, generated status, seed, stereo and geometry scores, and script and wheel hashes. The separate test `scripts/validation/test_etdg_v4_platinum_development.py` checks rigid-transform RMSD invariance and the indexed-charge identity gate. No Linux x86-64, all-in-one ETKDGv4, speed or released chematic package was tested.
