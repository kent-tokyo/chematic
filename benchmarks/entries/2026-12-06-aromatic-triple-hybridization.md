# SMARTS hybridization on aromatic triple bonds

The SMARTS hybridization shortcut treated every qualifying aromatic atom as
sp2, including atoms connected by a triple bond. RDKit 2026.09.3 reports those
atoms as sp in examples such as `c1c#cccc1`. The shortcut now defers those
atoms to the general orbital calculation; other aromatic atoms retain the
existing shortcut. Rust and Python tests cover two differently ordered rings.

The [stress comparison](2026-12-06-dative-hybridization.md) checks the six
single-atom hybridization selectors on 4,056 comparable canonical-SMILES rows.
After the earlier dative correction, 32 rows differed from RDKit; after this
change, 22 differed. Ten rows became equal, none became newly different, and
the remaining recorded results were unchanged. Fourteen original inputs were
rejected by RDKit, one canonical SMILES did not reparse, and one atom count
did not match. Atom indices were compared after a count check, not a full
independent graph or stereo audit. See [the candidate result](../2026-12-06-charged-descriptor-stress/hybrid-after-triple.json)
for all differences, input, script and wheel hashes.

The exposed charged/metal descriptor comparison still has two differing rows
among 1,082 comparable inputs; this change did not resolve them. Both involve
aromatic triple bonds, but their descriptor calculations use a separate
aromaticity view that needs further investigation. On the exposed 10,000-row
browser corpus, all 217 2D descriptors remain within relative or absolute
`1e-6` of RDKit; the [summary](../2026-12-06-charged-descriptor-stress/10k-after-triple.json)
records the result.

The measurements use local macOS arm64 CPython 3.12 debug wheels. They are not
independent chemistry-accuracy tests or published-package validation.
