# Acyclic stereo resolved by remote stereo

The baseline is commit `62113c5414ee9d91dbc01409c87b625ba793ccb8`; the
candidate includes the acyclic recovery in this PR. Native debug builds were
graded on macOS arm64 by the toolkit-free isomer referee. The CIP Validation
Suite inputs and exclusions are pinned in `../2026-12-21-coupled-stereo/`.
Of 300 source records, 24 were outside the referee model; the remaining 276
gave 552 original/permuted conditions. Relative to
`../2026-12-22-bridge-n-stereo/cipvs-candidate.jsonl`, 520 stayed correct,
two became correct (both atom orders of VS279), and 30 remained stereo loss.
There were no new flips, false assignments, constitution changes or timeouts.
The per-case candidate output is in `cipvs-candidate.jsonl`.

Three previously used PDB-derived development corpora contain 900 cases:
895 were correct before and after; two prior losses and three prior false
assignments remained. Each JSONL records input hashes and both outcomes.
These corpora and the CIP suite are development data, not independent
holdouts. Separate 3D controls check equal and opposite remote stereo; their
generation is documented with the coupled-stereo fixtures.

The added recovery is conservative: absent resolved double-bond directions,
acyclic candidates are considered only when at least two tetrahedral tags
have already survived the existing perception pass. Symmetry and accurate
CIP must then resolve the centre, and a second check after provisional tags
are removed must still succeed. This can leave other valid centres unresolved.

`native-release-timings.json` records 12 alternating warm-cache process
pairs on the 300-record PDB v1 corpus using native release builds. Median
total conversion time increased from 38.25 ms to 41.01 ms (approximately
7.2%); median per-process p95 increased from 0.306 ms to 0.336 ms. Output
hashes matched. These are local measurements on one development corpus and
do not establish performance on other platforms or data. Further work is
needed to reduce the cost of stereo refinement.
