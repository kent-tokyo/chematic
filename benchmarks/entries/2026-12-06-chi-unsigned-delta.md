# Connectivity descriptor unsigned delta boundary

RDKit 2026.09.3 gives finite `Chi0n` and `Chi0v` values for `[BH4-]`,
while the previous local wheel returned NaN. The outer-electron count minus
the hydrogen count is negative as a signed integer for this example. RDKit's
connectivity calculation applies unsigned subtraction before conversion to
floating point; chematic now matches that behavior for both the `n` and `v`
variants. This is a compatibility convention, not a claim that the resulting
value has a physical interpretation. See RDKit's
[`ConnectivityDescriptors.cpp`](https://github.com/rdkit/rdkit/blob/master/Code/GraphMol/Descriptors/ConnectivityDescriptors.cpp).

Rust and Python tests include `[BH4-]`, `[AlH4-]`, `[*H2]` and a bonded
`[BH4-][Na+]` case. The Python tests used a local macOS arm64 CPython 3.12
wheel, not a published package.

Reusing the charged/metal [stress comparison](2026-12-06-charged-descriptor-stress.md),
the number of 1,082 comparable rows with at least one observed difference fell
from eight to seven: the `[BH4-]` row is resolved and the other seven recorded
cases are unchanged. One of 1,083 selected rows was excluded because its
RDKit canonical SMILES did not reparse. [after-chi.json](../2026-12-06-charged-descriptor-stress/after-chi.json)
pins the wheel, input and script hashes and records the remaining differences.
These are exposed development inputs, not an independent chemistry-accuracy
test or evidence for all platforms.

On the same wheel, the existing 10,000-row raw-SMILES differential found no
differences outside `1e-6` in any of the 217 descriptor names. Its
[summary](../2026-12-06-charged-descriptor-stress/10k-after-chi.json) is
identical to the previous source-build run. The input and script SHA-256 hashes
are `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`
and `c06593b7e429d60a0b2ea2a40175773e4d2eafd5bdf27b98f0a99e8a1bc4287d`;
the wheel hash is recorded in `after-chi.json`. This 10k corpus is also exposed.
