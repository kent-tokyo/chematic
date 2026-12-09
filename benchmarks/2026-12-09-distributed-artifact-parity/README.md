# Checked MOL2 through the Python wheel, CLI and WASM package (2026-12-09)

Workflow [`distributed-artifact-parity.yml`](../../.github/workflows/distributed-artifact-parity.yml),
job [148093764021](https://github.com/kent-tokyo/chematic/actions/runs/48242794666/job/148093764021)
(PR #1833 commit 496a341f), Linux x86-64: wheel (maturin), CLI release
binary and WASM package (wasm-pack, nodejs target) built from the same commit.
Input: rdkit-js 10k rows 0-999, one SMILES each, default checked-MOL2
settings (seed 42, 2 seeds, V2000 fallback).

| | molecules |
|---|---:|
| Same format, method, fallback reason, identities, counts and non-numeric text on all three | **1000 / 1000** |
| Method: plain MOL2 / screened 3D MOL2 / V2000 MOL | 715 / 198 / 87 |
| RDKit 2026.9.3 reads the returned record back to the input's canonical SMILES | 1000 / 1000 |
| Texts byte-identical on all three | 239 |
| Largest coordinate difference ≤ 1e-12 / ≤ 1e-6 / ≤ 1e-3 / ≤ 0.1 / larger | 476 / 8 / 12 / 59 / 206 |

Python and the CLI call the same native code; the coordinate differences are
between the WASM package and the native builds. WASM uses Rust's `libm` for
`sin`, `cos`, `atan2` and the like, native builds use the platform C library
(as RDKit does, which keeps native ETKDG coordinates equal to RDKit's). Last-bit
differences in 2D layout stay at 1e-15; the 3D embedding and MMFF
minimization amplify them, so the WASM package can return a different (equally
checked) conformer for the same seed. The chemistry each record carries is the
same everywhere; coordinates of generated conformers are portable only within
one build target.
