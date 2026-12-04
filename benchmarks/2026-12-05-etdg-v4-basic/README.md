# Sequential ETversion 4 with basic knowledge

This records the original candidate before correcting duplicate force-field terms. Its numerical results are historical; see the [corrected candidate](../2026-12-05-etdg-v4-dedup/README.md).

This extends the earlier sequential Gaussian ETDG path with forced cis/trans terms, planar 4–6 membered sp2 ring torsions, improper terms and the planarity acceptance check. Forced terms do not reserve a central bond against subsequent experimental pattern matching, matching the pinned RDKit source. Experimental torsions and basic knowledge can each be enabled independently. Coordinate maps and internal constraints remain unsupported; the all-in-one ETKDGv4 minimizer is not implemented.

## Local wheel comparison

The chematic candidate is an **unreleased local development wheel**, version string 1.2.13, SHA-256 `e6f04e56aa72ac259ce1a5a1a659ca4129a8a3ec0dd98e11f160ab42df63eb8a`; the reference is the PyPI RDKit 2026.09.3 macOS arm64 wheel, SHA-256 `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`. Tests used macOS arm64 and CPython 3.12.13. The comparator checks the loaded candidate extension and four selected RDKit libraries against their wheel contents, but not every loaded dependency. Both use explicit hydrogens, a single conformer, seed 42 and RDKit `ETversion=4, useLegacyImplementation=True`. These are sequential settings, not the all-in-one preset. Input selection and graph checks match the [earlier report](../2026-12-05-etdg-v4-sequential/README.md).

| Sample | Experimental / basic | Processed | RDKit failures | chematic failures | Both generated | Max unaligned delta < 0.01 Å | Fixed-index heavy RMSD median / p95 / max Å |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| Original 500, sample seed 7 | on / on | 493 | 1 | 2 | 491 | 126 | 0.04569 / 1.14831 / 2.48333 |
| Follow-up 500, seed 19, excluding original SMILES | on / on | 495 | 1 | 1 | 494 | 133 | 0.04472 / 1.22951 / 3.40241 |
| First 100, sample seed 7 | off / on | 97 | 0 | 0 | 97 | 38 | 0.01754 / 0.54224 / 2.75551 |

The follow-up is another slice of the same corpus, not an independent sealed holdout. Exclusions are parse/fragment failures and molecules with more than 256 explicit-H atoms. Original sample failures include the same large lipid in both tools and one additional peptide in chematic. On that peptide, both fail with seeds 1 and 99, both succeed with seed 7, and only chematic fails with seed 42. The cause has not been established.

On cases where both generated, the original sample contains 186 specified CIP/E-Z labels, all recovered by both; follow-up has 221, with 220 recovered and the same bridgehead nitrogen unassigned by both. The knowledge-only sample recovers all 32 specified labels in both. No inversions were detected on these cases. Labels are inferred by RDKit from generated coordinates and do not establish every kind of stereochemistry. The aligned heavy-atom RMSD uses proper rotation and fixed indices without symmetry permutations. Resemblance to RDKit does not establish agreement with experimental structures. In particular, fixed-seed coordinate and RMSD agreement remain incomplete on this host.

The default version-2 ETKDGv3 path was compared against the prior parent-run coordinate hashes: 986/986 identical on this host. The [saved outputs](.) contain per-input results, exclusions, hashes and provenance. The candidate was also exercised through Python and a locally built Node WASM package. No published chematic wheel, Linux x86-64 build, physical-device result, all-in-one ETKDGv4 equivalence or experimental conformer quality is established here.

## Reproduction

Extract the candidate and RDKit wheels into separate Python sites and make them and NumPy available on `PYTHONPATH`. Set `PYTHON`, `CANDIDATE_WHEEL` and `RDKIT_WHEEL` to the corresponding paths. The script checks the loaded binaries against the wheels before comparing:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" scripts/validation/etdg_v4_sequential_differential.py \
  --probe scripts/validation/etdg_v4_python_probe.py --probe-python "$PYTHON" \
  --candidate-wheel "$CANDIDATE_WHEEL" --rdkit-wheel "$RDKIT_WHEEL" \
  --basic --output original.json
```

For the follow-up add `--sample-seed 19 --exclude-seed 7`; for basic knowledge without experimental torsions add `--sample 100 --no-experimental`. Reproduce default-path comparison using `scripts/validation/compare_default_embedding_hashes.py` and the baseline linked in the earlier report.
