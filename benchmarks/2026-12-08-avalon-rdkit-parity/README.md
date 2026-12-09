# Avalon fingerprint vs RDKit 2026.09.3

The 1.3.3 external evaluation reported Avalon differences on 3 molecules of the
rdkit-js 10k corpus (also on 1.3.1 and 1.3.2). This record classifies them.

## Finding

**Update 2026-12-09:** this record holds for Linux. On macOS and Windows
RDKit's Avalon bits also depend on the platform C library's `rand()`, which
the toolkit uses to break ring ties; see
[`../2026-12-09-cross-platform-rdkit-parity`](../2026-12-09-cross-platform-rdkit-parity/README.md).

RDKit's Avalon fingerprint depends on atom order for 4 molecules of the 10k
corpus: the three C60 fullerene adducts (rows 3837, 3976, 4004) and the
protoporphyrin IX row 7573. The Kekulé structure RDKit writes for the
Avalon toolkit is the same for every spelling (checked bond by bond), but the
toolkit's own ring perception is not order-free: `RingList` / `CombineRings`
(`graph.c`) build the ring set in bond order and break ties with `rand()`, and
`PerceiveAromaticBonds` / `PerceiveDYAromaticity` (`perceive.c`) work on that
ring set. For these large fused conjugated systems a different bond order
gives a different ring set and so different aromatic bonds and pattern bits
(inferred from the code; not traced step by step).
The same molecule written as different SMILES
therefore gets different RDKit fingerprints.

chematic reproduces RDKit for every identical input string. On the 10k corpus,
with four spellings per molecule (input, RDKit canonical, RDKit Kekulé, RDKit
random), chematic 1.3.3 (published wheel) and RDKit agree on all 40,000
strings. A comparison that gives RDKit one spelling and chematic another
(for example RDKit canonical SMILES to one side only) shows differences on
exactly these molecules: 3 (fullerenes) with Kekulé SMILES, 1 (porphyrin) with
canonical SMILES. No chematic change is needed or made.

| Set | Molecules | chematic != RDKit (same string) | RDKit order-dependent |
|---|---:|---:|---:|
| rdkit-js 10k (dev, `dev-rdkit-js-10k.json`) | 10,000 | 0 | 4 |
| rdkit-js candidates outside the 10k (seen in #1757) | 1,992 | 0 | 0 |
| PDB recent ligands 2026H2 (300) | 300 | 0 | 0 |
| PDB CCD 2022H2 (pre-registered, `PROTOCOL.md`, run 48056175251, wheel built from 1f61358c) | 1,790 | 0 | 0 |

Reproduce: `python scripts/validation/avalon_rdkit_parity.py --smi
validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi --output out.json`.
