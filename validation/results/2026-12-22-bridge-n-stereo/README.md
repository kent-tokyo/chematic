# Constrained nitrogen stereo from 3D

The baseline is commit `2d91be7a1e43f0ad4288fc392d091590e4f83531`;
the candidate includes the bridgehead nitrogen change in this PR. The
toolkit-free isomer referee graded native debug builds on macOS arm64.

The CIP Validation Suite source hashes and exclusions are recorded in
`../2026-12-21-coupled-stereo/README.md`. Of the first 300 source records,
24 were outside the referee's model. For the remaining 276, two atom orders
gave 552 conditions. Relative to `../2026-12-21-ring-stereo/cipvs-candidate.jsonl`,
518 stayed correct, two became correct (the two orders of VS132), and 32
still lost stereo. No flips, false assignments, constitution changes or
timeouts were observed. `cipvs-candidate.jsonl` contains the per-case data.

The three PDB-derived development corpora contain 900 cases in total. The
baseline and candidate both got 895 correct; two existing losses and three
existing false assignments remained. All 900 completed. The three JSONL
files record input hashes and both results. These sets were already used in
development and are not independent holdouts.

The new rule requires neutral trivalent nitrogen with three single bonds,
distinct substituents, each neighbor pair connected within six bonds without
the nitrogen, and a normalized absolute triple product above 0.25. It
excludes acyl/sulfonyl-like conjugated neighbors and inputs with unspecified
bond stereo. The cycle-size and geometry thresholds are conservative
heuristics, not a proof of nitrogen inversion stability. Broader independent
positive and negative chemistry, and performance on other platforms, remain
to be evaluated.

`heterocycle-comparison.json` adds a computationally generated, previously
recorded heterocycle with a different bridgehead nitrogen scaffold. The
baseline lost nitrogen stereo in all 20 combinations of ten atom-order
rotations and reflection; the candidate was correct in all 20, as graded
from coordinates by the toolkit-free referee. Fixture provenance and the
important difference between the input SMILES and the generated nitrogen
geometry are documented in the fixture README. This generated example is
not an experimental structure or a broad independent holdout.

`native-release-timings.json` records 12 alternating warm-cache process
pairs on the 300-record PDB v1 corpus using native release builds. Median
total conversion time was 41.22 ms for the baseline and 40.77 ms for the
candidate; all output hashes matched. These measurements are specific to
this corpus and host and cannot rule out regressions elsewhere. The baseline
already included the ring-stereo recovery and its previously measured cost.
