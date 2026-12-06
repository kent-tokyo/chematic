# Dative donor hybridization and descriptor differential

RDKit counts a dative bond toward the acceptor's valence, but not toward the
donor's. Chematic's SMARTS hybridization calculation used a valence that counted
both ends, even though its orbital-degree calculation already excluded the donor
end. This could misclassify donor atoms and consequently change the parameters
used by Gasteiger partial charges. The corrected valence is also used in SMARTS
hybridization and conjugation calculations, so the effects are not limited to
the originally observed descriptor.

Rust tests compare RDKit 2026.09.3 hybridizations and per-atom charges for
water/magnesium and ammonia/magnesium examples. A Python test checks the
`[O^3]` SMARTS match and charges on the four-water complex. The local debug
wheel is macOS arm64 CPython 3.12, not a published wheel.

The [charged/metal descriptor differential](2026-12-06-charged-descriptor-stress.md)
compared 1,083 selected records. The number of rows with a detected difference
fell from eight to three; five cases resolved and the three remaining case
records are unchanged. Another 209 individual descriptor values were
unavailable and excluded in both runs. See
[after-dative.json](../2026-12-06-charged-descriptor-stress/after-dative.json).

For a broader check, [compare_hybridization.py](../2026-12-06-charged-descriptor-stress/compare_hybridization.py)
tests the six single-atom SMARTS selectors `[*^0]` through `[*^5]` on the
exposed 4,072-row stress corpus, after RDKit canonical-SMILES conversion and
reparsing by both tools. RDKit rejected 14 original inputs, one canonical
SMILES did not reparse, and one row had mismatched atom counts. Among 4,056
compared rows, rows with a selector difference fell from 68 to 32: 36 resolved,
none newly differed, and the remaining recorded differences were unchanged.
This checks equal atom counts and index-based matches, not full graph or stereo
identity. The [before](../2026-12-06-charged-descriptor-stress/hybrid-before.json)
and [after](../2026-12-06-charged-descriptor-stress/hybrid-after.json) records
pin the input, script, loaded extension and wheel hashes.

On the same candidate wheel, the existing raw-SMILES differential on the
exposed 10,000-row browser corpus found no differences outside `1e-6` in the
217 descriptor names; its [summary](../2026-12-06-charged-descriptor-stress/10k-after-dative.json)
matches the prior run. The input and differential-script hashes are
`f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f` and
`c06593b7e429d60a0b2ea2a40175773e4d2eafd5bdf27b98f0a99e8a1bc4287d`.

The stress corpus was used during development; these results do not establish
physical charge accuracy, independent-data quality, or published-wheel behavior.
