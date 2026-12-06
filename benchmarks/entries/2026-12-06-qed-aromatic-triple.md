# QED in the RDKit descriptor list with aromatic triple bonds

For `CC1=c2c#cc(N)cc2=NS(N(C)C)=C1`, direct `qed` agreed with RDKit
2026.09.3 but the `qed` field of `rdkit_descriptors` did not. The descriptor
list passed a view where an aromatic triple bond had been rewritten as an
aromatic bond; QED already constructs its own RDKit parity view. Passing the
model before that rewrite makes both APIs return the RDKit value in the pinned
Rust and Python regressions.

On the [10 exposed aromatic-triple stress cases](2026-12-06-aromatic-triple-descriptors.md),
all 217 descriptor values now agree within relative or absolute `1e-6`; the
previous wheel differed only in QED on one case. See
[triples-descriptors-after-qed.json](../2026-12-06-charged-descriptor-stress/triples-descriptors-after-qed.json).
The [charged/metal selection](2026-12-06-charged-descriptor-stress.md) also
remains equal on all 1,082 comparable rows; one selected canonical SMILES was
rejected by RDKit on reparse and 14 original inputs were rejected by RDKit.
The [result](../2026-12-06-charged-descriptor-stress/after-triple-qed.json)
records these boundaries and hashes.

On the same wheel, the [10,000-row browser differential summary](../2026-12-06-charged-descriptor-stress/10k-after-triple-qed.json)
has no differences outside `1e-6` across 217 names. The input and validation
script SHA-256 hashes are
`f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f` and
`c06593b7e429d60a0b2ea2a40175773e4d2eafd5bdf27b98f0a99e8a1bc4287d`;
the wheel hash is recorded in `after-triple-qed.json`.

The wheel is a local macOS arm64 CPython 3.12 debug build, and the inputs were
already used in development. These tests do not establish independent chemical
accuracy, performance, or behavior in published packages.
