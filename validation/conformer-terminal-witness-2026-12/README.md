# Terminal-hydrogen witness experiment

This unadopted prototype tries to find a duplicate conformer before bounded
symmetry traversal. It keeps the heavy-atom correspondence fixed and permutes
only equivalent degree-one, single-bonded hydrogens on the same heavy atom,
with equal isotope and formal charge. It alternates a proper Kabsch alignment
with exhaustive assignments within groups of two to four hydrogens for up to
eight iterations. A found mapping is a valid witness under the current graph
query; failure to find one proves nothing, so the existing bounded traversal
remains responsible for all other cases. This is a heuristic, not a complete
symmetry search or proof of numerical robustness.

The experiment used the 13 previously exposed, high-symmetry NCI-derived
cases in `cases.json`, identical to the earlier
[distance-fingerprint experiment](https://github.com/kent-tokyo/chematic/pull/2372).
Each requests ten conformers, seed 42, a 0.5 Å pruning threshold, one
embedding attempt, MMFF94 with UFF fallback, one worker and the default
per-comparison budget. Each molecule runs in its own process with a 40-second
timeout. These are development inputs, not an independent holdout.

The candidate and the #2370 baseline both completed ten cases with the same
retained counts, and IDs 11, 27 and 112 still reported the same symmetry
search-limit errors. Full coordinates, energies, dispositions and witness
mappings were not recorded and are not established to match. Runs were
sequential on an uncontrolled host and do not establish performance or a speed
ranking. The additional heuristic did not solve the selected failures, so it
is not included in the production build.

The targeted Rust tests in the patch passed for a constructed equivalent
hydrogen permutation, isotope separation and a distant structure; the two
existing identity and later-witness tests also passed. These do not establish
correctness for all molecular graphs or floating-point inputs.

Both wheels were local macOS arm64 CPython 3.13 development builds with debug
profile, Rust 1.100.0, two build jobs and no incremental compilation. The
baseline source is #2370 commit `b5552278f9271a07f91fbb88b9a881e51de64ef8`
and its wheel SHA-256 is
`f1cef364894850b327173f25ccfa2d09b2c3cfe2bd2607f32cb486cff9b3203a`.
The candidate wheel SHA-256 is
`7b3aa8ffa7c1121124fe3ba0ce2bc83e68c89d32861c663e6e09114a3a280af0`.
The wheel was built after the targeted tests were added; its production source
is preserved in `experiment.patch.gz` with compressed SHA-256
`db0433205320c68fc7311a76e99544a4922c7b906f2790b28726bd164589f2ee`.
The cases file SHA-256 is
`1f161e67dff86fdfc61491806f5c3b772417144343f24888e99eac6a1386480f`.

To reproduce, apply the decompressed patch to #2370 in an isolated checkout,
build and install the wheel, and run `probe.py`. Verify the installed wheel
independently: the probe records outcomes but does not verify its package.
