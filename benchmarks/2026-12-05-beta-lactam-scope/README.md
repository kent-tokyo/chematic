# Restricting the experimental ring-nitrogen heuristic

The original experimental heuristic also modified non-lactam four-membered N rings. In the exposed 10,000-SMILES browser corpus, a ring/hybridization screen identified 38 candidate records. Two retained candidates were not beta-lactams: a copper-containing complex (index 8791) and a fused nitrogen heterocycle (index 9862). Their prior experimental coordinates changed at all four sampled seeds, without reference-pose evidence for applying this heuristic there. The copper example also has incomplete UFF angle coverage.

The policy now requires a neutral, nonaromatic, three-coordinate SP2 N with three single bonds, in a four-membered ring containing an N-bonded carbonyl carbon, as well as the existing fused-ring conditions. Outside that pattern, the experimental API uses the ordinary corrected bounds. It remains an opt-in heuristic; the matching rule does not prove that all matching structures have physically appropriate bounds.

The probe evaluated all 38 candidate records at seeds 42, 84, 126 and 168, and 250 randomly sampled non-candidates at seed 42 (fixed sample seed 20261205). It excluded 13 records exceeding 100 atoms after hydrogen addition and eight disconnected records: two of the 38 candidates and 19 of the 250 controls. Remaining inputs had their indexed atom/bond graph and canonical stereochemistry checked against RDKit 2026.09.3. No retained embedding failed in either arm. All 34 retained lactams and 231 retained controls had distinct canonical SMILES.

| Retained records and attempts | Ordinary corrected | Restricted relaxed |
| --- | ---: | ---: |
| 34 lactams, 136 attempts: external geometry flags | 69 | 49 |
| Same lactams: RDKit-reassigned specified stereo inverted or unassigned | 0 | 0 |
| Two non-lactam candidates, eight attempts: coordinates matching ordinary path | 8/8 by definition | 8/8 |
| 231 non-candidate controls, 231 attempts: coordinates matching ordinary path | 231/231 by definition | 231/231 |

For the lactams, 20 previously flagged attempts became unflagged, 49 remained flagged and 67 remained unflagged; none became newly flagged. The external screen uses UFF references, an angle threshold and a heavy-atom contact heuristic, and is not a proof of chemical stability. It covered all bond/angle terms for these 34 cases; one of two non-lactam candidates and five controls had incomplete reference coverage. This sample has no experimental poses, and four attempts per molecule are correlated. The corpus was already exposed during development, so these numbers do not establish performance on a holdout or in general.

The restricted wheel reproduced all 20 prior relaxed-path results for the five now-exposed Platinum structures (including one originally labelled holdout; see the [exposure audit](../../validation/results/platinum-beta-lactam-exposure-audit-2026-12-05.json)), including unchanged per-seed angle, RMSD, geometry and stereo scores; the prior comparison remains in [the preceding report](../2026-12-05-relaxed-ring-nitrogen/README.md). Its local macOS arm64 CPython 3.12 wheel SHA-256 is `fdbf9ca2a5b16e40f1fb4c058f5bc55aab3a97dc1a5ced107bb405a8ed57f925`. The reference is the pinned RDKit 2026.09.3 wheel; neither is a newly published chematic release.

Five alternating, warmed, single-threaded runs on the 34 lactams at seed 42 had median total embedding times of 397.4 ms for ordinary corrected and 374.2 ms for restricted relaxed. The sample is small and timing varies; this is not a general speed claim. Parsing and warmup were excluded. Raw rounds, indices and wheel hashes are in [timing.json](timing.json).

Per-record inputs, exclusions, geometry coverage, outcomes, source and wheel-library hashes are in [broad.json.gz](broad.json.gz), [limited.json.gz](limited.json.gz) and [platinum-limited.json.gz](platinum-limited.json.gz). Reproduce with `scripts/validation/ring_nitrogen_corpus_probe.py`, `platinum_beta_lactam_probe.py --relaxed --include-exposed-holdout` to reproduce the original five records, and `ring_nitrogen_timing.py`, using the recorded archive, wheels and corpus. Linux, published wheels, experimental-pose accuracy on the 10k subset, unsupported stereochemistry and the all-in-one ETKDGv4 preset were not evaluated.
