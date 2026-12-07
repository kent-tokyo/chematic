# Python frontier comparison on macOS, 2026-12-07

This exploratory run compares published chematic 1.3.1 and 1.2.13 wheels,
RDKit 2025.09.3, and COSMolKit 0.6.5 on one macOS arm64 host with CPython
3.13.6. The corpus is the first 1,000 rows of the pinned RDKit.js 10k corpus.
The [raw record](frontier-v131.json) contains wheel hashes, per-block timings,
versions, corpus digest, order, and agreement. Twenty blocks run each arm in a
fresh process in rotating order. This is not a toolkit-wide ranking.

Seven operations match RDKit for all 1,000 rows. Ring count differs on six rows
between RDKit 2025.09.3 and both chematic versions and COSMolKit. The reason
has not been established, so ring-count speed comparisons are withheld. RDKit
was installed locally; the raw record gives its extension digest, and does not
identify an original wheel. This run is not a substitute for comparing the
latest published versions of all tools.

Median milliseconds per 1,000 molecules, including parse and operation:

| Operation | chematic 1.3.1 | RDKit 2025.09.3 | COSMolKit 0.6.5 |
|---|---:|---:|---:|
| TPSA | 3.78 | 50.80 | 47.32 |
| Labute ASA | 3.88 | 49.77 | 47.37 |
| QED | 84.04 | 501.88 | 531.27 |
| Morgan r2 | 6.74 | 64.70 | 56.73 |
| Morgan r2 with chirality | 15.27 | 64.91 | 56.57 |
| Morgan r3 | 7.93 | 69.51 | 59.48 |
| MACCS | 75.51 | 409.02 | 545.71 |

First-use and repeated-use results are separately recorded in the raw data.
Those boundaries are affected by work performed during parsing and caching.

## Rejected Labute ASA scratch-buffer trial

An experimental stack buffer for molecules with at most 64 atoms was tested
against source revision `a083410f`. The [raw record](frontier-labute-trial.json)
contains 20 blocks and matches all 1,000 outputs. Median first-use speedup was
1.013 (95% interval 1.009–1.020), while parse-inclusive speedup was 0.994
(0.991–1.001). The implementation was discarded. The uncommitted candidate
wheel and its hash are retained in the record for identifying this trial, not
as a reproducible source revision.

## Rejected TPSA neighbor traversal trial

Caching the first three heavy neighbors during atom typing avoided a second
neighbor traversal for three-membered-ring checks. Against `a083410f`, the
[raw record](frontier-tpsa-trial.json) shows matching results on 1,000 rows,
a 1.005 first-use median speedup (95% interval 1.002–1.015), and a 0.993
parse-inclusive median speedup (0.988–1.006). The trial was discarded. Its
uncommitted source is not retained as a reproducible revision.
