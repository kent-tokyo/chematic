# Terminal ligand prefilter

The candidate adds a prefilter to commit
`661f0f22cab604eb935ebbe3e7754f4bf855c8a4`. It excludes provisional 3D
centres with two identical, terminal neutral methyl or halogen ligands;
different isotopes are not treated as identical. Explicitly attached
hydrogens are not folded by the prefilter, so those cases remain on the
existing path. Two isotope-labelled 3D regression fixtures were checked by
the toolkit-free referee, as described with the coupled-stereo fixtures.

Compared to `../2026-12-22-acyclic-stereo/cipvs-candidate.jsonl`, all 552
modeled CIPVS conditions retained their previous outcomes: 522 correct and
30 stereo losses. The 24 unmodeled source records remain excluded. Three
PDB-derived development corpora yielded 895 correct and five pre-existing
errors in both builds. The JSONL files include per-case results and input
hashes. These corpora are not independent holdouts.

`native-vs-acyclic.json` records 20 alternating warm-cache process pairs on
the PDB v1 corpus, using native release builds on macOS arm64. Median total
time for 300 conversions was 38.73 ms before the prefilter and 38.08 ms
after it; median per-process p95 was 0.310 ms and 0.309 ms. Output hashes
matched. The modest difference is subject to measurement noise and does not
establish performance on other platforms or corpora.

`native-vs-bridge.json` compares the same candidate with the earlier
bridgehead-nitrogen build, before the acyclic recovery was introduced.
Median total time was 38.08 ms and 37.86 ms respectively in 20 alternating
pairs. This separate comparison was made on the same development corpus; it
does not invalidate the earlier measurement of acyclic recovery overhead or
prove that other data have no regression.
