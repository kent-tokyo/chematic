# Plain ETDG: macOS arm64 wheel comparison

Before this change, `rdkit_embed` rejected `use_exp_torsion_angle_prefs=True, use_basic_knowledge=False`. RDKit supports this configuration. The implementation follows the [2026.09.3 plain force-field construction](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/DistGeom/DistGeomUtils.cpp) and [embedding minimization](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/GraphMol/DistGeomHelpers/Embedder.cpp): it uses experimental torsions and distance restraints, omits basic-knowledge inversion and linear-angle terms, and does not run the basic-knowledge planarity acceptance check. The ordinary ETKDG path retains its existing behavior.

## Measurements

One macOS arm64 host, CPython 3.12.13, RDKit 2026.09.3 published wheel (SHA-256 `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`), and a local chematic source wheel (SHA-256 `79c632e384aaa1acd6989d95d942b26e0d86c2c5feedbdde0a7a3b66c480b9ac`). The source wheel includes the runtime changes in this PR; later edits to tests and documentation do not change its chemistry implementation. Explicit hydrogens, seed 42, ETKDGv3 options with basic knowledge disabled. The prior published chematic 1.2.13 wheel rejected this option, so there is no numerical baseline for its plain-ETDG output.

The first sample draws 500 rows using seed 7 from the [fixed corpus](../../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi). The follow-up draws 500 with seed 19 after excluding all SMILES in that first draw; it is another slice of the same previously used corpus, not a sealed holdout. Invalid, disconnected and RDKit-embedding-failed inputs are excluded and recorded. Atom numbers and indexed connectivity are checked, not every graph property. Each resulting row records both implementations and stereo outcomes in [original.json.gz](original.json.gz) and [followup.json.gz](followup.json.gz).

| Sample | RDKit-eligible | chematic generated | Max unaligned coordinate difference <0.01 Å | Fixed-index heavy-atom RMSD median / p95 / max Å | Specified stereo labels: RDKit / chematic matched |
| --- | ---: | ---: | ---: | --- | --- |
| Original | 492 | 492 | 217 | 0.00470 / 0.11207 / 2.50337 | 198/198 / 198/198 |
| Follow-up | 494 | 494 | 230 | 0.00390 / 0.17782 / 2.04299 | 220/221 / 220/221 |

The stereo oracle reassigns CIP and E/Z from each coordinate set with RDKit and compares only input-specified labels. There were no inferred inversions; the same follow-up bridgehead N was unassigned by RDKit for both coordinate sets. RMSD uses a proper rotation and fixed heavy-atom indices, without symmetry permutations. Similarity to RDKit is not experimental conformer accuracy. No Linux, physical-device, performance, or broad chemical-population claim is made.

An additional [stereo-seed run](stereo-seeds.json.gz) selects all 145 molecules with at least one assigned input label from the two seed-42 samples and tries seeds 1, 7, 19, 99 and 2026. Both implementations generated 722 of 725 attempts; the same three attempts of one peptide failed in both. On generated attempts, each recovered 2,054 of 2,059 specified labels, with no inverted labels; the other five are the same bridgehead N, unassigned by RDKit's 3D oracle at every seed. This is a conditional test on inputs previously embedded at seed 42, not an unbiased success-rate estimate. Atom numbers and indexed bonds were verified again.

For a regression check on default ETKDG, the candidate wheel's binary coordinate hashes matched 986/986 eligible cases in the two samples against the [earlier PR #1528 parent-run rows](https://github.com/kent-tokyo/chematic/blob/codex/neutral-nitrogen-3d-diagnostics/benchmarks/2026-12-05-nitrogen-3d-diagnostics/parent-samples.json.gz), SHA-256 `22983bf94722fe9b14f0346b2c52b0d79405caf94593123975b060c2400236f6`. This checks only the seeded default embedding path on these samples.

The five-coordinate reference fixture in `crates/chematic-3d/tests/fixtures/plain-etdg/` was generated with the same RDKit wheel and settings, for an alkyne, aromatic ring, specified chiral carbon, flexible chain and amide. Rust and Python tests check it within 0.01 Å; it is a focused regression fixture, not a general accuracy guarantee.

## Reproduce

Install the intended chematic, RDKit, and NumPy wheels in the same CPython 3.12 environment, then:

```sh
python scripts/benchmarks/plain_etdg_wheel_differential.py --output original.json
python scripts/benchmarks/plain_etdg_wheel_differential.py --sample-seed 19 --exclude-seed 7 --output followup.json
python scripts/benchmarks/plain_etdg_stereo_seeds.py --output stereo-seeds.json
```

The corpus SHA-256 is `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`; script SHA-256 is `943f99e9dfe0691877e436bc0671e9eb278f61f05fd1da0cc56cd5237b299635`. Source provenance, exclusions and every case are retained in the JSON output. The experiment uses this code's option combination with ETKDGv3's remaining defaults; it is not an evaluation of RDKit's named `ETDGv2` preset, which uses different macrocycle options.
