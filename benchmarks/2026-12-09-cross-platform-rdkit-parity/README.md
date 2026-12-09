# Avalon and TFD vs RDKit on Linux, macOS and Windows (2026-12-09)

Workflow [`cross-platform-rdkit-parity.yml`](../../.github/workflows/cross-platform-rdkit-parity.yml),
run [48234870650](https://github.com/kent-tokyo/chematic/actions/runs/48234870650)
(PR #1833 commit 65fe1484): chematic wheel built on each runner, RDKit
2026.9.3 wheel from PyPI, CPython 3.12. Runners: Linux x86-64 (glibc 2.43),
macOS 26.7 arm64, Windows Server 2025 x86-64.

## Avalon fingerprint

The 1.3.4-candidate review found 3 of 10,000 molecules whose Avalon bits
differ from RDKit's on macOS for the same SMILES (0 on Linux). Cause: the
Avalon toolkit's `CombineRings` (`graph.c`) calls `srand(1)` and breaks ties
with `rand()`, so RDKit's result depends on the C library it is linked with.
`rand()` after `srand(1)` (probe through ctypes on each runner):

| Platform | C library | first outputs |
|---|---|---|
| Linux | glibc | 1804289383, 846930886, 1681692777, ... |
| macOS | Apple Libc (Park-Miller) | 16807, 282475249, 1622650073, ... |
| Windows | MSVC CRT (LCG, `RAND_MAX` 32767) | 41, 18467, 6334, ... |

chematic now reproduces all three (`AvalonRand`) and uses the one of the
platform it is compiled for. rdkit-js 10k, four spellings per molecule, same
string to both:

| Platform | molecules | mismatch | RDKit atom-order dependent |
|---|---:|---:|---:|
| Linux | 10,000 | 0 | 4 |
| macOS | 10,000 | 0 | 4 |
| Windows | 10,000 | 0 | 4 |

Rows 3837, 3976 and 4004 (C60 adducts) give three different RDKit
fingerprints on the three platforms; each equals chematic's variant for that
platform only (rows 4004 checked in a Rust unit test). Row 7573
(protoporphyrin) depends on atom order but not on the C library. The four
atom-order-dependent rows are the RDKit behaviour recorded in
[`../2026-12-08-avalon-rdkit-parity`](../2026-12-08-avalon-rdkit-parity/README.md).

## TFD matrix

rdkit-js candidates rows 1000-1999 (997 embedded), four settings, pass rule
fixed before this run: every matrix entry within 1e-6 absolute.

| Platform | within 1e-6 | bit-identical (each setting) | max abs difference |
|---|---:|---:|---:|
| Linux | 997/997 | 997 | 0 |
| Windows | 997/997 | 997 | 0 |
| macOS arm64 | 997/997 | 0 | 1.4e-8 |

On macOS arm64 every matrix differs in the last bits. The torsion angles
RDKit feeds `TorsionFingerprints` come from its C++ (`rdMolTransforms`),
which clang compiles with fused multiply-add on arm64; chematic's Rust does
not contract (inferred, not traced). The difference is below any reported
TFD precision.
