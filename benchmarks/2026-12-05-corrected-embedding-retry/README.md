# Bounded corrected-gradient seed retries

The [near-linear inversion correction](../2026-12-05-near-linear-inversion/README.md) improves the corrected gradient on synthetic geometries but its seed-42 run failed on a 172-atom peptide that the compatibility path embedded. `etkdg_embed_corrected_with_retries` retries only corrected-gradient embeddings, reusing prepared bounds and torsion data, and returns the first successful coordinates, the seed used and the number of seed attempts. It does not silently switch to the compatibility gradient. Python and WASM expose the same bounded policy; exhausting the budget returns `None`/`null`.

For a positive input seed `s`, the schedule is `s, 2s, 3s, ...`. For seed zero it is `0, 2, 3, ...`, avoiding the 0/1 alias of the underlying generator. The entire schedule is checked for signed 32-bit overflow before work starts, and `max_seeds` is limited to 1–16. Each seed can spend the full per-seed `max_iterations` budget (or the default ten iterations per atom); the worst-case cost therefore scales with the seed budget. A later seed changes the sampled conformer; fixed-seed coordinate equivalence must only be counted when the returned seed equals the reference seed. Stereochemistry is enforced by the embedding options and the separate reference-oracle checks below cover only the listed labels.

## Fixed corpus comparison

On macOS arm64 and CPython 3.12.13, compare a local **unreleased** chematic wheel SHA-256 `22d6ec58faff50eef06d5101eddc02c73ede44774070f2fa4a474085a9be5a86` with the public RDKit 2026.09.3 wheel SHA-256 `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`. The comparator checks that the loaded chematic extension and four selected RDKit library files match their wheel contents, not every dynamically loaded dependency. Both start at seed 42, with one conformer, explicit hydrogens, sequential ETversion 4, basic knowledge and experimental torsions enabled. The chematic retry budget is two seeds; the reference is RDKit `useLegacyImplementation=True`. Corpus selection, exclusions and indexed-connectivity checks match the preceding report. The follow-up is another slice of the same corpus, not a sealed holdout.

| Sample | Processed | RDKit failures | Retry failures | Both generated | Retry used second seed | Same-seed max coordinate delta <0.01 Å |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original 500 | 493 | 1 | 1 | 492 | 1 | 174 / 491 |
| Follow-up 500 | 495 | 1 | 1 | 494 | 0 | 171 / 494 |

The two implementations failed on the same input in each sample. In the original sample, the 172-atom peptide that failed corrected embedding at seed 42 succeeded on its second attempt, seed 84. All 12 specified CIP/E-Z labels on that recovered conformer were assigned the expected labels by RDKit's 3D oracle. Across all paired original successes the oracle recovered 198/198 labels with no inversions for either implementation. In the follow-up it recovered 220/221 for each, with the same bridgehead nitrogen unassigned and no inversions. These checks do not cover every form of stereo or establish experimental conformer quality. The recovered conformer uses a different seed and is **excluded** from the same-seed coordinate count.

The default ETKDGv3 compatibility path matched 986/986 prior coordinate hashes on this host. The per-case results, exclusions, actual seeds, attempt counts and binary hashes are retained in the compressed JSON files. This is a fixed corpus and one host; no Linux x86-64, published chematic wheel, all-in-one ETKDGv4 or experimental-structure quality is established.

## Timing boundary

The first 36 successful original-sample inputs with at most 60 explicit-H atoms were parsed and hydrogenated before timing. Both paths were warmed; five alternating-order rounds used one thread and seed 42. Median totals were 0.1430 s for one corrected attempt and 0.1435 s for the two-seed retry API when every case succeeded on its first seed. The corrected call returns coordinate lists; the retry call returns a dictionary including coordinates and metadata. On the peptide recovery case, five runs of the full two-seed retry had a 0.455 s median. Timing inputs and all rounds are in `timing.json`. These small measurements on one host do not establish general performance; a failed first seed can add up to a full additional per-seed budget.

## Reproduce

Extract the candidate and reference wheels and make their Python sites and NumPy available on `PYTHONPATH`. Set `PYTHON`, `CANDIDATE_WHEEL` and `RDKIT_WHEEL` to the corresponding paths. Run `scripts/validation/etdg_v4_sequential_differential.py` with `--probe scripts/validation/etdg_v4_python_probe.py --probe-python "$PYTHON" --candidate-wheel "$CANDIDATE_WHEEL" --rdkit-wheel "$RDKIT_WHEEL" --basic --corrected-probe --retry-corrected --output original.json`. Add `--sample-seed 19 --exclude-seed 7` for the follow-up. Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` for both. Run `scripts/validation/corrected_retry_timing.py --candidate-wheel "$CANDIDATE_WHEEL" --output timing.json` with the same thread settings to reproduce the narrow timing exercise.
