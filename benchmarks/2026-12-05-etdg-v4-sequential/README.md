# Sequential Gaussian ETDG (ETversion 4)

This report records the earlier implementation and its measurements. For later basic-knowledge support and validation, see the [follow-up report](../2026-12-05-etdg-v4-basic/README.md).

This implements a restricted sequential ETDG path using ETversion 4 Gaussian experimental torsions without basic knowledge. It constructs the distance-restraint field with torsion end pairs excluded, adds the Gaussian energy and Cartesian gradient, and uses the existing sequential BFGS minimizer. A failed or non-finite Gaussian evaluation fails the attempt; it is not reported as a successful conformer. Nonempty coordinate maps and internal-coordinate constraints are rejected for this version. Full basic-knowledge terms and the all-in-one ETKDGv4 algorithm are **not implemented**.

The corresponding RDKit comparison uses `ETKDGv3()` parameters with `ETversion=4`, `useLegacyImplementation=True`, `useExpTorsionAnglePrefs=True` and `useBasicKnowledge=False`; other settings retain ETKDGv3 defaults unless specified below. This is not RDKit's `ETKDGv4()` preset. Python uses `mol.rdkit_embed(et_version=4, use_basic_knowledge=False)` on an explicit-H molecule. Rust uses `RdkitEmbedOptions`; WASM exposes `etdg_v4_sequential_json` with small-ring and macrocycle switches. Unsupported settings fail explicitly.

## Published RDKit wheel vs local candidate wheel

On one macOS arm64 host and CPython 3.12.13, compare the PyPI RDKit 2026.09.3 wheel SHA-256 `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab` with a **local development** chematic wheel SHA-256 `d765ba0aef68a3dba7fa35cc28c2bed46d95602a2d2a830e9fadb15d78a66fd1`. The latter is not a published release. The comparator verifies that the loaded chematic extension matches the candidate wheel and that the two RDKit extension files and two force-field/dist-geometry libraries match the reference wheel; that check does not independently identify every dependency the OS loader resolves. Source version reporting remains `1.2.13` in this unreleased build.

The fixed corpus SHA-256 is `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`. The original 500 rows use sample seed 7. A second 500 uses seed 19 after excluding every SMILES from the first draw. The follow-up is a different slice of the same previously used corpus, not a sealed holdout. Disconnected or RDKit-unparseable inputs and structures over 256 explicit-H atoms are excluded. Atom numbers and indexed undirected connectivity are checked, not all graph semantics. Both implementations use one thread and one conformer; no timing was measured.

| Sample | Embed seed | Processed | RDKit failures | chematic failures | Both generated | Unaligned max delta <0.01 Å | Fixed-index heavy RMSD median / p95 / max Å |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Original | 42 | 493 | 1 | 1 | 492 | 221 | 0.00522 / 0.09488 / 0.73532 |
| Follow-up | 42 | 495 | 1 | 1 | 494 | 227 | 0.00524 / 0.10953 / 1.27349 |
| Original | 99 | 493 | 2 | 2 | 491 | 203 | 0.00686 / 0.09479 / 1.47723 |

For each row, the two implementations failed on the same inputs. The seed-42 original contained 198 specified CIP/E-Z labels and both recovered all 198 with no inversions. The seed-42 follow-up contained 221; both recovered 220 with no inversion and the same bridgehead nitrogen unassigned by RDKit's 3D oracle. Seed 99 recovered all 186 labels on successful original-sample cases for both tools. The oracle is tested on a mirrored chiral molecule and an unassigned label. It does not establish all forms of stereochemistry or physical accuracy. RMSD uses proper rotation and fixed heavy-atom indices without symmetry permutations. Similarity to RDKit is not experimental conformer quality.

Three separately sampled 100-row seed-7 checks exercise the other small-ring/macrocycle settings. Each processed 97 inputs after two parse/fragment exclusions and one atom-limit exclusion, with no embedding or comparison failures and all 32 specified labels recovered by both tools. With small/macro both enabled, regular-only, and small-only, respectively 51, 54 and 51 cases had unaligned delta below 0.01 Å; fixed-index RMSD p95 was 0.12449, 0.08212 and 0.10371 Å. These are limited samples, not evidence of general 3D parity.

The default ETKDGv3 path was checked separately against the [earlier #1528 parent-run coordinate hashes](https://github.com/kent-tokyo/chematic/blob/codex/neutral-nitrogen-3d-diagnostics/benchmarks/2026-12-05-nitrogen-3d-diagnostics/parent-samples.json.gz), SHA-256 `22983bf94722fe9b14f0346b2c52b0d79405caf94593123975b060c2400236f6`: all 986 eligible coordinate sets were byte-identical on this host. Individual rows and exclusions are recorded in the gzip files in this directory. No Linux wheel, native x86-64, physical-device, performance, experimental-structure or released-package acceptance is established here.

For a limited [speed check](speed.json), the first 36 successful original-sample inputs with at most 60 explicit-H atoms were parsed and hydrogenated before timing. Both implementations were warmed, used one thread and generated one conformer per molecule with the same restricted settings and seed 42. The chematic call returns Python coordinate lists; the RDKit call returns a conformer ID and leaves coordinates in the molecule, with no coordinate extraction timed. Across five alternating-order runs, the median was 0.112 s for the local chematic wheel and 0.136 s for the RDKit wheel. The inputs, each run, wheel hashes and script hash are recorded. This small, previously selected sample on one host does not establish general performance or compare against the all-in-one ETKDGv4 preset.

## Reproduce

Extract the local candidate and pinned RDKit wheels into separate sites. Ensure the selected Python interpreter loads those sites and NumPy, then run from the repository root, setting `CANDIDATE_WHEEL`, `RDKIT_WHEEL`, `PYTHON` and `BASELINE` to the corresponding files:

```sh
"$PYTHON" scripts/validation/etdg_v4_sequential_differential.py \
  --probe scripts/validation/etdg_v4_python_probe.py --probe-python "$PYTHON" \
  --candidate-wheel "$CANDIDATE_WHEEL" --rdkit-wheel "$RDKIT_WHEEL" --output original.json
"$PYTHON" scripts/validation/etdg_v4_sequential_differential.py \
  --probe scripts/validation/etdg_v4_python_probe.py --probe-python "$PYTHON" \
  --candidate-wheel "$CANDIDATE_WHEEL" --rdkit-wheel "$RDKIT_WHEEL" \
  --sample-seed 19 --exclude-seed 7 --output followup.json
"$PYTHON" scripts/validation/compare_default_embedding_hashes.py \
  --baseline "$BASELINE" --candidate-wheel "$CANDIDATE_WHEEL" --output default-hashes.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" scripts/validation/etdg_v4_speed.py \
  --candidate-wheel "$CANDIDATE_WHEEL" --rdkit-wheel "$RDKIT_WHEEL" --output speed.json
```

Use `--embed-seed 99` for the alternate seed; `--sample 100 --small`, `--sample 100 --no-macro`, and `--sample 100 --small --no-macro` reproduce the three switch checks. The comparator and probe SHA-256 values are `1f7755e7bd8b14b276168ba03fbc5900c578b36bb12e863a5ebb2e3d795ea28a` and `4504b8b3e57196377eec830b1c3b6516f983965d4172adf244b7e7039ae384`, respectively. The default-hash comparison script is `763c05a96760fcc2960abc00bb3890a781136f2a8a8bf3f3c818d81eda626340`. Wheel and module identities, sample settings and per-case outcomes are also recorded in the artifacts.
