# Narrow-fork follow-up on the exposed PubChem sample

This is a development-set comparison, not an independent holdout. The input is
`pubchem-6000.smi` from the `depiction-holdout` artifact of GitHub Actions run
[48384253391](https://github.com/kent-tokyo/chematic/actions/runs/48384253391)
(SHA-256 `7910dc3e6065542571914370803e7b8f9ad1718b4bf4b1ff34ebe6dd7d9d0542`).

The baseline is the published chematic 1.3.6 Python wheel. The candidate is the
stereo-aware `layout_stream` example built from this branch in release mode.
Both were scored using `scripts/benchmarks/layout_2d_quality_vs_rdkit.py` and
RDKit 2025.09.3. Of 6,000 input rows, 5,997 were scored by RDKit; three were
excluded. The fork samples in this same input informed the change.

| Metric | 1.3.6 | Candidate |
| --- | ---: | ---: |
| Molecules with narrow branches | 38 | 32 |
| Narrow branch centers | 49 | 37 |
| Molecules with clashes | 21 | 21 |
| Molecules with crossings | 93 | 93 |
| Molecules with bond-length deviation above 0.2 | 45 | 45 |

No individual scored molecule had an increase in the number of narrow centers,
clashes, or crossings. This metric counted 93 crossing molecules, versus 92 in
the earlier report; results should not be treated as measurements from an
identical toolchain. The target of at most five narrow-fork molecules remains
unmet. The measurements do not establish correctness of all stereo drawings or
reaction depictions; independent evaluation is still needed.

For context only, eight alternating local runs of the release example over the
same 6,000 inputs had median elapsed times of 0.2330 seconds at the base commit
and 0.2386 seconds with the candidate. These measurements include process
startup, parsing and JSON output and are not a controlled performance benchmark.
