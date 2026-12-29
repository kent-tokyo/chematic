# chematic and RDKit

chematic is a separate engine, not a Rust version of RDKit. Its core algorithms
have [machine-checked proofs](formal-verification.md) about reference models,
and its Rust code is tested against those models. Default results follow RDKit
so that migration is easy and an independent implementation can check them,
except where a specification gives a definite answer that differs. See the
[order of defaults](https://github.com/kent-tokyo/chematic/blob/main/ROADMAP.md#direction).

RDKit has a broader, more mature chemistry and Python ecosystem;
it is the better choice when a workflow needs an unsupported API or production
3D breadth. Agreement below shows compatibility, not correctness.

For individual API mappings, see [migration](rdkit-migration.md). For actual
support and refusal boundaries, see [compatibility scope](compatibility-scope.md).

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

Known gaps and further records are in the
[benchmark index](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/README.md). The [validation report](validation.md)
covers release checks, and the [speed comparison](speed-comparison.md) gives timings.

## Practical differences

- **Implementation and deployment:** chematic's Rust core is shared by
  Rust, Python, Node and WASM. RDKit's official JavaScript/WASM package is
  available too, so browser availability alone is not a differentiator.
- **Profiles:** Native ECFP4 and named RDKit-compatible Morgan are different
  definitions. Aromaticity, CIP and canonical identity also have explicit
  modes or fail-closed limits. Matching names do not imply identical defaults.
- **3D:** RDKit offers more embedding and force-field options. The agreement above applies to chematic's named RDKit-compatible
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
