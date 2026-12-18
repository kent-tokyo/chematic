# Later symmetry witnesses: regression and exposed failures

An incomplete comparison against one retained conformer does not rule out a
valid duplicate of another retained conformer. The unit test in
`conformer/symmetry_witness.rs` constructs this case with explicit hydrogens:
the first comparison exhausts a one-mapping budget, while the second supplies
a valid mapping. With the previous early return, the test returned `Err(())`;
with this change, it returns the second conformer's index. Removing that second
conformer still returns `Err(())`, rather than treating an incomplete search
as proof of uniqueness. Each comparison retains its own search limits.

## Two exposed stress cases

The attached exploratory probe uses IDs 11 and 112 from the first 128 rows
of the already exposed NCI comparison, selected because prior runs exhausted
the symmetry search. `cases.json` SHA-256 is
`762cb8662870ef1d9cf682780cda37f2f37d3917293a7555914718f3beae9943`.
Each case requests ten conformers, seed 42, the bond/angle MMFF94 with UFF
fallback policy, one embedding attempt, and symmetry-aware pruning at 0.5 Å.
The default budget is 10,000 mappings / 1,000,000 visits per comparison; the
raised budget is 100,000 / 10,000,000. This is a development exercise, not a
held-out comparison or a complete MMFF validation.

| Variant | Default: IDs 11, 112 | Raised: IDs 11, 112 |
| --- | --- | --- |
| Baseline | both search-limit errors | both search-limit errors |
| Check partial bound every 4 depths | both search-limit errors | both search-limit errors |
| Continue to later conformers | both search-limit errors | both search-limit errors |
| Check identity mapping before streaming | both search-limit errors | both search-limit errors |

Checking every four depths was an uncommitted one-line experiment and is not
part of the change: it did not resolve these two cases. Continuing after an
incomplete comparison fixes the constructed semantic regression but does not
resolve either exposed case under either tested budget. In this narrow probe,
the recorded error-result hashes are identical across variants. Single-run
times in the JSONL files were collected sequentially on an uncontrolled host;
they are not evidence of a speed difference. Checking additional conformers
can increase total time because the limits are per comparison, not a deadline.

The host was macOS arm64 with CPython 3.13.6 and Rust 1.100.0. All three
candidate wheels are local development builds with debug profile, not
published artifacts. The baseline source was commit
`82645052c6e1973da08374b4b6a256dd40ec535f`; the every-four variant changed
only the depth predicate, and the later-witness variant used the source in
this PR (`symmetry_witness.rs` SHA-256
`344b8b44f356ad110ac75771c19c75159f6678fd9038b2105fd03aae157838a6`).
Wheel SHA-256 values:

- baseline: `cf0831ee4c668f96311ccbae158f1a6fcfe71695cd0db898a907d2da05d0de86`
- every-four candidate: `34c92dba615ecc59b89f5c76df781de3a6eb2691df2281b3f678f943630d1e20`
- later-witness candidate: `550f0a862a3504a061d1a55da0762585c781ce0a13eb29cb07734709fc26e291`
- identity-witness candidate: `f1cef364894850b327173f25ccfa2d09b2c3cfe2bd2607f32cb486cff9b3203a`

The identity-witness build additionally tests one fixed-index alignment before
each bounded streaming comparison. It can prove duplication when that
alignment is below threshold without enumerating graph mappings; otherwise
the bounded search still decides or fails explicitly. Its results for these
two cases are in `identity-witness.jsonl`. The wheel was built with this
production change before the corresponding test additions. This shortcut does
not resolve either selected case and is not evidence of a general speedup.

To repeat one arm, install its wheel into an isolated environment and run
`python validation/conformer-later-witness-2026-12/probe.py`. The script
uses one worker, a 100-second timeout per case and budget, and records the
result hash, outcome and elapsed time. It does not verify which wheel was
installed; confirm the wheel hash separately. These two selected inputs do
not establish general success rates, timing, stereo accuracy or scalability.
