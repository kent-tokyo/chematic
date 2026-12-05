# ETversion 4 experimental torsion pattern matching

This stage selects the Gaussian experimental torsion patterns from RDKit 2026.09.3's three ordered tables. It returns the central bond index, table index, original SMARTS, four atom indices and Gaussian coefficients. It uses the existing RDKit-compatible molecular view and substructure matcher, including its per-pattern 1,000-match cap, ring exclusions and first-match-per-central-bond rule. Two upstream SMARTS contain trailing spaces: they are trimmed only for parsing and the original strings are retained in results.

This API represents **experimental patterns with basic knowledge disabled**. It does not assign forced cis/trans amides or basic ring/improper terms, does not handle fixed-coordinate exclusions, and does not enable ETKDGv4 embedding or produce conformers. A match is not a physical-quality assessment.

## RDKit wheel comparison

On macOS arm64, CPython 3.12.13 and the RDKit 2026.09.3 published wheel (SHA-256 `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`), compare `GetExperimentalTorsions` with `useBasicKnowledge=False` and ETversion 4. The fixed corpus is SHA-256 `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`. Original seed 7 draws 500 rows; the second draw uses seed 19 after excluding every SMILES from the first draw. This is another slice of the same corpus, not a sealed holdout. RDKit parse failures or disconnected entries and explicit-H structures over 256 atoms are excluded; indexed atomic numbers and bond endpoints are checked before matching, but not every graph attribute.

| Sample | Compared | Excluded parse / disconnected | Excluded >256 atoms | Equal result lists / four-mode comparisons | Reference terms by mode: neither / small / macro / both |
| --- | ---: | ---: | ---: | ---: | --- |
| Original | 493 | 6 | 1 | 1,972 / 1,972 | 2,760 / 3,967 / 2,842 / 4,049 |
| Follow-up | 495 | 4 | 1 | 1,980 / 1,980 | 2,576 / 3,936 / 2,679 / 4,039 |

Equality compares the full ordered lists, including SMARTS, parameter index, bond and atom indices, and all coefficient values. Both lists and all exclusions are retained in [original.json.gz](original.json.gz) and [followup.json.gz](followup.json.gz). Seven selected cases, including ring, macrocycle and trailing-space SMARTS cases, are also checked as a Rust regression fixture. All 833 bundled parameter vectors are independently checked against the numeric fixtures from the preceding scalar-kernel work. This evidence is restricted to these inputs and does not establish general SMARTS parity, 3D geometry, physical accuracy, Linux behavior or runtime performance.

## Reproduce

Extract the three unmodified RDKit source headers named in the [scalar-kernel report](../2026-12-05-gaussian-torsion/README.md) into `TABLE_DIR`, with the pinned wheel and NumPy available to Python. Recreate the bundled tables and run the comparison from the repository root:

```sh
python scripts/validation/export_rdkit_v4_torsion_tables.py \
  --source-dir "$TABLE_DIR" --output-dir /tmp/gaussian-v4-tables
cargo build --release -p chematic-3d --example gaussian_torsion_patterns_probe
python scripts/validation/gaussian_v4_pattern_differential.py \
  --probe target/release/examples/gaussian_torsion_patterns_probe --output original.json
python scripts/validation/gaussian_v4_pattern_differential.py \
  --probe target/release/examples/gaussian_torsion_patterns_probe \
  --sample-seed 19 --exclude-seed 7 --output followup.json
cargo test -p chematic-3d --lib gaussian_torsion_patterns::tests
```

The table exporter verifies upstream header hashes. For this run the source probe executable SHA-256 was `d541812fa48b19c70ec43b1f8e59426e39d3bff77c6b3037dc34d8d7c2c5da40`; the comparison script SHA-256 was `1c71ade0bd7cf6e2e65c2811a38f15a510ec879ce2b74fe9021ae1c0d48e0fb6`. The data and implementation source licensing are recorded in `THIRD_PARTY_NOTICES.md`.
