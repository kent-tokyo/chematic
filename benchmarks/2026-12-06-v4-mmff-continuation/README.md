# Bounded continuation of unfinished MMFF minimizations

The checked ETKDGv4 seed report can contain `not_converged` MMFF results. The
new opt-in continuation runs a fresh bounded MMFF optimization only on those
saved coordinates, without repeating embedding. It returns both the unchanged
initial report and the final report, along with attempted and accepted seed
indices. Converged, embedding-exhausted, unsupported and other outcomes are
not retried. If a retry fails stereo validation, fails its line search, has no
finite energy or increases energy by more than 1e-9 kcal/mol, the original
entry is retained. The final best index again ranks only converged entries.
Zero continuation iterations is a no-op. Each retry starts a fresh optimizer;
500 + 500 iterations is not necessarily the trajectory of one 1,000-iteration
run. The supplied report and molecule must refer to the same graph.

## Development measurement

The [preceding PoseBusters comparison](https://github.com/kent-tokyo/chematic/pull/1612)
used 138 records already excluded from independent evaluation due to possible
prior overlap. This is a targeted, exposed development sample, not a held-out
or representative set. The original run used four seeds and up to 500 MMFF
iterations; 26 molecules contained 49 chematic `not_converged` entries. The
new API regenerated those 26 initial reports exactly and then applied up to
500 additional iterations to the 49 unfinished candidates. For the 112 other
molecules, no continuation is needed, so the saved baseline is retained.
RDKit's comparison likewise restarted up to 500 iterations for all 46
previously ineligible minimized candidates: 8 originally exhausted iterations
and 38 reported status 0 but failed the external gradient cutoff. Both arms
require clean specified stereo and a maximum final gradient component ≤ 0.01
kcal/mol/Å for the reported new convergences.

| Measurement | chematic before → after | RDKit before → after |
| --- | ---: | ---: |
| Molecules with an eligible energy-selected pose | 127 → 133 / 138 | 131 → 135 / 138 |
| Selected pose within 1 Å of reference | 59 → 59 / 138 | 58 → 58 / 138 |
| Previously unfinished candidates retried | 49 | 46 |
| Retried candidates newly converged | 21 | 15 |

All 49 chematic retries were accepted as non-increasing-energy checked
results; 28 remained `not_converged`. All 21 newly converged candidates passed
an independent RDKit gradient and specified-stereo check. The improvement in
availability does not establish better experimental-pose accuracy, and the
selected-near counts did not change. There is no timing comparison. The
reference is a bound pose and is not universal physical truth. The other 118
unverified PoseBusters records from the source were not selected for this
benchmark.

The candidate is a macOS arm64 CPython 3.13 debug source build; RDKit is the
pinned macOS arm64 CPython 3.12.13 2026.09.3 wheel. The scripts record binary,
source-script and input hashes. The [26-case candidate report](candidate.jsonl.gz)
and [138-case comparison](comparison.json.gz) retain outcomes, energies,
coordinates, stereo/gradient checks and selections. The continuation results
for all 49 candidates agreed exactly with independent calls to the preexisting
checked optimizer on the saved coordinates. The reference comparator repeated
byte-for-byte on the same runtime. These checks do not establish Linux,
published-wheel or general 3D performance.

## Reproduction

Supply the uncompressed prepared, candidate and comparison files from #1612,
and the pinned RDKit wheel. The input hashes are checked before use:

```sh
RAYON_NUM_THREADS=1 python benchmarks/2026-12-06-v4-mmff-continuation/candidate.py --prepared /tmp/prepared.jsonl --baseline /tmp/baseline.jsonl --output /tmp/continued.jsonl
python benchmarks/2026-12-06-v4-mmff-continuation/compare.py --prepared /tmp/prepared.jsonl --baseline /tmp/baseline.jsonl --comparison /tmp/comparison.jsonl --candidate /tmp/continued.jsonl --rdkit-wheel RDKIT_2026_09_3.whl --output /tmp/continued-comparison.json
```

Use the candidate environment for the first command and the pinned RDKit
environment for the second. Rust tests check preservation, zero budgets,
rejected stereo and unavailable fields; Python, Node and Chrome test the
binding results. The [browser control](browser-test.html) loads the generated
web WASM package and checks the initial report and continuation indices.
