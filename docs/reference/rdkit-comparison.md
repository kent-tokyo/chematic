---
description: "chematic vs RDKit: how they differ, measured speed and agreement, what is proved in Lean 4, and when RDKit is the better choice."
---

# chematic vs RDKit

[日本語](rdkit-comparison-ja.md)

**chematic is a pure-Rust cheminformatics engine for Python, Rust, Node.js and
the browser, with Lean 4 proofs for models of its core algorithms. RDKit is the
mature C++ toolkit with a much broader chemistry and Python ecosystem.** chematic
is a separate engine, not a port of RDKit. Its default results follow RDKit
2026.09, except where a specification gives a definite answer that differs.

| | chematic | RDKit |
|---|---|---|
| Core | Pure Rust | C++ |
| Use from | Python, Rust, Node.js, browsers (WebAssembly) | Python, C++, Java, PostgreSQL, JavaScript ([RDKit.js](https://github.com/rdkit/rdkit-js)) |
| Proofs | Lean 4 proofs for reference models of core algorithms; the Rust code is tested against them, not proved | No comparison made here |
| Speed, 100 SMARTS patterns on 1M molecules | 17.20 s (1.3.14) | 515.98 s (2026.9.3) |
| Chemistry breadth and ecosystem | Narrower; a documented RDKit-style subset | Broader and more mature |
| Licence | MIT or Apache-2.0 | BSD-3-Clause |

**Speed, with its conditions.** On one million ChEMBL 36 SMILES, one thread, one
GitHub-hosted Linux machine (AMD EPYC), published Python wheels, median of three
runs, measured 2026-12-26:

| Task, including SMILES parsing | chematic 1.3.14 | RDKit 2026.9.3 | RDKit time / chematic time |
|---|---:|---:|---:|
| 100 SMARTS patterns | 17.20 s | 515.98 s | 30.0× |
| Morgan fingerprint (radius 2, 2,048 bits) | 10.26 s | 102.21 s | 10.0× |
| TPSA | 6.14 s | 78.98 s | 12.9× |

For SMARTS, chematic matched all patterns in one `SmartsSet` call per molecule
and RDKit was called once per pattern. All 100 million decisions agreed. These
ratios apply to these tasks, not to every operation.
[Protocol and other comparisons](speed-comparison.md)

**What is proved.** Lean 4 theorems cover reference models of Kekulé assignment,
graph edits, SMARTS screening, maximum common substructure pruning, rings,
canonical SMILES, similarity search, SDF record splitting and parts of 3D
geometry. The Rust code itself is not proved.
[Every theorem and gap](formal-verification.md)

**Choose chematic** when a chemistry feature has to run in the browser without a
server, live inside a Rust service, behave the same from Python and JavaScript,
or screen many SMARTS patterns quickly, and when you want to know what each
result's correctness rests on.

**Choose RDKit** when you need its full chemistry breadth, its Python and machine
learning ecosystem, its PostgreSQL cartridge or Java wrappers, or an API outside
chematic's documented subset. RDKit is also the reference when you reproduce
published work.

[When to choose chematic](choosing-chematic.md) · [Migrate from RDKit](rdkit-migration.md) · [Compatibility scope](compatibility-scope.md)

## Measured agreement with RDKit 2026.09.3

Most of these comparisons use source builds. Each record names its version,
molecules, options and failures.

| Area | Result |
|---|---|
| SMARTS and MCS, default settings | [2,458,000 SMARTS pairs and 600 MCS calls](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-16-smarts-mcs-holdout/README.md) on 2,000 unseen ChEMBL molecules: no differences |
| Stereochemistry | [1,201 unseen PDB components](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-07-stereo-holdout-v3/README.md): no differing molecule in any default lane |
| Fingerprints, descriptors, standardization | [No unexplained mismatches](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-08-standardize-fingerprint-rdkit-parity/README.md) on 10,000 development molecules and unseen sets |
| Reactions | [308,380 USPTO-50k template applications](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-08-uspto-template-rdkit-parity/README.md): no differences (development set) |
| ETKDG and MMFF94 | [299 unseen PDB ligands](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md): same coordinates on Linux and Windows. macOS arm64 now matches on a [492-molecule sample](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-16-macos-arm64-3d-parity/README.md) |
| Published wheels | [v1.3.14 on one million molecules and across all lanes](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-26-wheel-1314/README.md): same results as RDKit except 13 known edit comparisons |

Agreement shows compatibility, not correctness. Known gaps and further records are in the
[benchmark index](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/README.md). The [validation report](validation.md)
covers release checks, and the [speed comparison](speed-comparison.md) gives timings.

## Practical differences

- **Implementation and deployment:** chematic's Rust core is shared by
  Rust, Python, Node and WASM. RDKit's official JavaScript/WASM package is
  available too, so browser availability alone is not a differentiator.
- **Profiles:** Native ECFP4 and named RDKit-compatible Morgan are different
  definitions. Aromaticity, CIP and canonical identity also have explicit
  modes or fail-closed limits. Matching names do not imply identical defaults.
- **3D:** chematic has conformer generation, RMSD and shape alignment, and
  MMFF94/UFF optimization ([table and code](3d-rdkit.md)). RDKit offers more embedding and force-field options. The agreement above applies to chematic's named RDKit-compatible
  ETKDGv3 and MMFF94 functions with a fixed seed, on the molecules tested. It
  does not extend to the general 3D APIs.
- **Torsion tables:** The Rust and Python embedding APIs support ET versions 1
  and 2, plus a restricted sequential version-4 ETDG path. An experimental
  all-in-one v4 API handles one explicit-hydrogen fragment and one conformer;
  the full ETKDGv4 interface is not implemented. See [torsion version behavior](etkdg-torsion-versions.md).
- **Formats:** chematic has selected materials and simulation formats in
  addition to common molecule formats. Read/write and binding coverage vary;
  use the [format matrix](format-capabilities.md) rather than assuming every
  format round-trips.
- **Agent and browser workflows:** chematic emphasizes local execution,
  typed errors, and input accounting. Verify cancellation, memory and
  unsupported behavior against the specific binding you deploy.

For a production migration, pin both versions and options, rebuild persisted
fingerprint indexes under one chosen profile, and compare semantic outputs
plus refusals on representative held-out data. A canonical SMILES string is
not a universal identity key; `canonical_smiles_stable_key()` is intentionally
fail-closed.
