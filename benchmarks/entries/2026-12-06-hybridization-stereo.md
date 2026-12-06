# SMARTS hybridization with coordination stereo

On macOS arm64, CPython 3.12.13 and RDKit 2026.09.3, compare the `^0` through
`^5` one-atom SMARTS matches on RDKit-canonicalized SMILES. The baseline is a
local development wheel built from `9a09e9e60ac3d2802cebed3b4641fa59d04dceee`
(SHA-256 `22387eb1e76d5f8d0c8baef4641444c776bfca92b1279c76a2f3b0e957efaed1`).
The first candidate adds the stereo-class change (SHA-256
`32163d6ce294c59b9e0d8788585d257416c594a2273c5745bc4b18b23a3984df`).
The final candidate also fixes wildcard conjugation, dative radical valence,
and RDKit default valences (SHA-256
`156ba43d4e5e0cf110202f906ca89c3c5c39db1558bd7fb8a77163dfc77ab614`).
All three are debug development wheels with internal version 1.2.13, not published
1.3.0 wheels. RDKit wheel SHA-256:
`05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.

| Exposed corpus | Comparable molecules | Baseline mismatches | First candidate | Final candidate | New mismatches |
|---|---:|---:|---:|---:|---:|
| stress-v1 | 4,056 | 22 | 5 | 0 | 0 |
| RDKit.js 10k | 10,000 | 0 | 0 | 0 | 0 |

In the stress set, 14 inputs were rejected by the initial RDKit parser, one
failed after RDKit canonicalization, and one had different atom counts. They
are excluded from both comparisons. The last five differences involved wildcard, dative or unusual tin environments.
The harness
checks corresponding atom counts, not complete connectivity, and does not
independently establish which toolkit is chemically correct. Both corpora are
exposed and are not independent holdouts. Outcomes and the exact harnesses are
stored in [this directory](../2026-12-06-hybridization-stereo/compare.py).

Stress corpus SHA-256:
`879166ab5481cac805ecd2d77f37d628383ec124085b90e2ee1659d55ce76277`;
10k corpus SHA-256:
`f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`.
With each wheel and the pinned RDKit and NumPy environment installed, run
from the repository root:

```sh
python benchmarks/2026-12-06-hybridization-stereo/compare.py /tmp/stress.json
python benchmarks/2026-12-06-hybridization-stereo/compare-10k.py /tmp/corpus.json
```
