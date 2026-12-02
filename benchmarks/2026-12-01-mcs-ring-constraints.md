# MCS ring constraints against RDKit

On macOS arm64, CPython 3.12, compare the published chematic 1.2.11 wheel,
a locally built candidate wheel and RDKit 2026.9.3. Each of 30 molecule
pairs is tested in both input orders with ring-only matching, the bond-first
objective and a two-second deadline. The returned SMARTS is parsed by RDKit,
matched against both inputs and against one negative molecule, and its atom
and bond counts are compared with `rdFMCS.FindMCS`. No run timed out.

| Result on 60 cases | Published 1.2.11 | Candidate |
|---|---:|---:|
| Different atom/bond counts | 2 | 0 |
| Different negative-match result | 46 | 0 |
| Input re-match failures | 0 | 0 |

All RDKit queries rejected their designated negative molecule. The candidate
also passed the existing 3,120-case exhaustive small-graph gate. The original
15 pairs were fixed before implementation; the remaining 15 were added after
the first candidate run. The full set is development data.

The published wheel SHA-256 is
`5bd00513add9bb4686f52a025518be8738a04e3e04b00e5c9e12f999c7ebbc08`,
the candidate wheel is
`1b5eb864c4884f9a08369b5764a83e5b95ac2ebbbdc5bcb246b2c7ac516d0d46`,
and the RDKit wheel is
`05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.
The candidate uses the dev profile with `extension-module` and no default
features. Wheel files for the published packages were verified against the
installed package files.

The [fixtures](../validation/mcs-ring-constraints-v1.json),
[comparison script](../scripts/validation/mcs_ring_differential.py),
[published results](../validation/results/mcs-ring-2026-12-01-published.json)
and [candidate results](../validation/results/mcs-ring-2026-12-01-candidate.json)
record inputs, outputs and status. This check covers the recorded inputs and
options; it does not establish general FMCS equivalence or a speed ranking.
