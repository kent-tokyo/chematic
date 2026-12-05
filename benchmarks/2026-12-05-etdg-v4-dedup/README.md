# Sequential ETversion 4: duplicate central-bond terms

The [earlier candidate](../2026-12-05-etdg-v4-basic/README.md) collected forced cis/trans torsions and experimental or ring torsions but incorrectly put every collected candidate into the Gaussian field. RDKit's candidate selection can return several torsions for a central bond, but its force-field builder keeps only the first and excludes only that term's end pair from long-range distance restraints. The corrected candidate applies that second-stage rule in order.

For the earlier candidate, a diagnostic build showed the 172-atom peptide at seed 42 exhausted 1,720 attempts: 1,719 failed initial coordinate generation (1,716 on the negative centered-distance diagonal check and 3 on zero eigenvalues), and its only later attempt failed the linear double-bond check. RDKit's wheel reported 1,144 initial-coordinate failures before success. The two bounds matrices differed by at most 7.11e-15 Å for this molecule; this does not establish that all intermediate floating-point operations or random streams coincide. With the duplicate-term correction, chematic succeeds on this input. The diagnostic stage counts were obtained with temporary logging and are not a general failure-rate estimate.

## macOS arm64 wheel comparison

Both implementations use explicit hydrogens, one conformer, seed 42, experimental torsions and basic knowledge, and RDKit `ETversion=4, useLegacyImplementation=True`. This is a sequential algorithm, not the all-in-one ETKDGv4 preset. A local development chematic wheel and the RDKit 2026.09.3 PyPI wheel are checked against the extensions loaded by the comparison; other dynamically loaded dependencies are not all verified. Corpus, sample selection, exclusions and connectivity checks follow the [previous report](../2026-12-05-etdg-v4-basic/README.md). The follow-up sample is another slice of the same corpus, not a sealed holdout.

The **unreleased** local candidate wheel has SHA-256 `72930ad5160c551121160308896effe92e2ee71cb5988605ade8a305bf862287`; the reference RDKit wheel is SHA-256 `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`. CPython is 3.12.13. Source version reporting in the candidate remains `1.2.13`; it is not a released package.

| Sample | Experimental / basic | Processed | Failures RDKit / chematic | Both generated | Max unaligned delta <0.01 Å | Fixed-index heavy RMSD median / p95 / max Å |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Original 500 | on / on | 493 | 1 / 1 | 492 | 174 | 0.02257 / 1.10700 / 3.85641 |
| Follow-up 500 | on / on | 495 | 1 / 1 | 494 | 171 | 0.02421 / 1.04764 / 3.40241 |
| First 100 | off / on | 97 | 0 / 0 | 97 | 55 | 0.00223 / 0.50024 / 2.75551 |

The two implementations failed on the same inputs in each sample. On paired successes, both recovered all 198 specified CIP/E-Z labels in the original sample and 220/221 in the follow-up; the same bridgehead nitrogen was unassigned by both, and no inversion was observed. The knowledge-only sample recovered all 32 specified labels in both. Labels inferred by RDKit from coordinates do not prove all stereochemistry or experimental conformer quality. RMSD uses proper rotation and fixed atom indices without symmetry permutations. Fixed-seed coordinate agreement is still incomplete, and the maximum RMSD increased versus the earlier candidate despite improved median agreement and the recovered peptide. The default version-2 ETKDGv3 path matches 986/986 prior coordinate hashes on this host.

[Per-case results and provenance](.) are retained in compressed JSON files. Reproduction uses `scripts/validation/etdg_v4_sequential_differential.py` as in the previous report, with the candidate wheel changed; use `--basic`, plus `--sample-seed 19 --exclude-seed 7` for the follow-up and `--sample 100 --no-experimental` for knowledge only. The reference's [force-field builder](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/DistGeom/DistGeomUtils.cpp) specifies the duplicate-central-bond handling. Linux x86-64, physical devices, published chematic wheels, all-in-one ETKDGv4 and experimental conformer accuracy were not tested here.
