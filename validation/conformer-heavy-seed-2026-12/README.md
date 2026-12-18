# Heavy-atom symmetry search experiments

These unadopted prototypes investigate the three exposed NCI-derived cases
(IDs 11, 27 and 112) that exhausted the default symmetry-pruning budget in
[the earlier comparison](https://github.com/kent-tokyo/chematic/pull/2372).
They are development cases, not an independent holdout. Each run requests ten
conformers, seed 42, one embedding attempt, MMFF94 bond/angle with UFF fallback,
a 0.5 Å symmetry threshold and default per-comparison budgets. Each molecule
runs in a separate process with a 40-second timeout. `cases.json` is the same
13-case file as the previous experiment; `probe.py` selects these three.

The first prototype enumerates at most 256 strict heavy-atom mappings and uses
those mappings to seed rigid alignments while iteratively assigning equivalent
terminal hydrogens. A found complete mapping can witness a duplicate; failure
to find one does not establish uniqueness. The second prototype additionally
tries the existing conservative pair-distance bound on every enumerated heavy
mapping when enumeration is complete and the graph passes restrictive checks.
The third adds a relaxed lower bound from heavy–hydrogen distances, choosing
independent best hydrogen targets. In exact arithmetic the retained pair sums
cannot exceed the full pair-distance discrepancy, but neither the floating-point
margin nor the graph-enumeration assumptions were formally certified. The
prototype adds work outside the original VF2 search budget and would need a
separate resource-contract review before adoption.

For the three molecules the prototype enumerated 72, 12 and 6 eligible heavy
mappings respectively and reported enumeration complete under its checks. All
three variants and the #2370 baseline returned the same search-limit errors for
all three inputs. They did not return coordinates or retained conformers; these
results therefore do not compare geometries, energies or quality. Timing was a
single sequential measurement on an uncontrolled host and is not a speed
comparison. The proposed bounds did not resolve these cases and are **not**
part of production code.

The final, unadopted source and tests are preserved as `experiment.patch.gz`
(SHA-256 `b895dd684ec8dbf3584821aa97b6298b1bc1514ef7680bfaa164165a8b06b1db`),
which applies to #2370 commit `b5552278f9271a07f91fbb88b9a881e51de64ef8`.
The initial witness-only and heavy-bound intermediate source diffs were not
retained independently. The final prototype passed a constructed heavy/hydrogen
permutation test, the candidate-count probe and three pre-existing partial-bound
tests. These tests do not directly establish numerical safety of the new
heavy–hydrogen bound or completeness for general molecular graphs.

The macOS arm64 CPython 3.13 local development wheels used debug-profile builds:

| Variant | Wheel SHA-256 |
| --- | --- |
| #2370 baseline | `f1cef364894850b327173f25ccfa2d09b2c3cfe2bd2607f32cb486cff9b3203a` |
| Heavy seed witness | `d48bb74f54e3205e947ae1f1575b72460401eaeb0f2f037c530400a7951140e8` |
| Heavy pair bound | `616522cf2753c8f6fcbb7c7e6a885db83d323fb8b6557174c69a20e4de054650` |
| Heavy–hydrogen bound | `32dfab9548ef867c53bea76bd1be83db0a51c6fe3470c08639accc114c4e6dc1` |

To investigate the last variant, apply the decompressed patch to #2370 in an
isolated checkout, build and install the wheel, and run `probe.py`. The probe
records outcomes but does not independently verify which wheel is installed.
