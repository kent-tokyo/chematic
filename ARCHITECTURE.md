# Architecture

chematic is a Cargo workspace of small crates that share one pure-Rust
chemistry core. Every language binding (Python, Node/WASM, CLI, MCP) calls the
same Rust code, so a result computed in the browser is the result computed in
Rust.

## Layers

```text
            bindings / front ends
  chematic-py   chematic-wasm   chematic-wasm-lite   chematic-cli   chematic-mcp
                     |
                 chematic   (facade crate: re-exports the public API)
                     |
  chemistry and algorithms
  chematic-chem  chematic-fp  chematic-smarts  chematic-rxn  chematic-depict
  chematic-3d  chematic-ff  chematic-cip  chematic-iupac  chematic-inchi
  chematic-crystal  chematic-ewald  chematic-trajectory  chematic-surface
  chematic-resolver  chematic-elements  chematic-nuclear-data
                     |
  parsing and perception
  chematic-smiles  chematic-mol  chematic-perception
                     |
  chematic-core   (Atom, Bond, Molecule; no external dependencies)
```

| Crate | Role |
| --- | --- |
| `chematic-core` | Molecular graph types (`Atom`, `Bond`, `Molecule`) and graph edits. No dependencies. |
| `chematic-smiles` | OpenSMILES parser and writer, canonical SMILES. |
| `chematic-mol` | MOL/SDF V2000 and V3000, the other file formats and the conversion hub. |
| `chematic-perception` | Ring perception (SSSR) and aromaticity. |
| `chematic-chem` | Descriptors, standardization, tautomers, fragmentation, CIP entry point. |
| `chematic-cip` | Low-level CIP digraph engine used by `chematic-chem`. |
| `chematic-fp` | Fingerprints (ECFP/FCFP, MACCS, path) and similarity. |
| `chematic-smarts` | SMARTS parser, substructure search (VF2) and MCS. |
| `chematic-rxn` | Reaction SMILES/SMIRKS and reaction application. |
| `chematic-depict` | 2D layout and SVG depiction. |
| `chematic-3d`, `chematic-ff` | Conformer generation (ETKDG), force fields (MMFF94, UFF, DREIDING). |
| `chematic-inchi`, `chematic-iupac` | InChI/InChIKey; writing and reading IUPAC names. |
| `chematic-resolver`, `chematic-names-en`, `chematic-names-cjk` | Compound lookup by name, CAS number or identifier, with offline dictionaries; network access is opt-in. |
| `chematic-elements`, `chematic-nuclear-data` | Element properties; nuclide half-lives and masses. |
| `chematic-crystal`, `chematic-ewald` | Periodic structures and Ewald electrostatics. |
| `chematic-trajectory`, `chematic-surface` | Trajectory I/O and analysis; volumetric grids and isosurfaces. |
| `chematic-sds`, `chematic-ghs`, `chematic-regulatory` | Compatibility facades over [Chemilva](https://github.com/kent-tokyo/chemilva), where this code is now developed. |
| `chematic` | Facade crate that re-exports the stable public API. |
| `chematic-py`, `chematic-wasm`, `chematic-wasm-lite`, `chematic-cli`, `chematic-mcp` | Python (PyO3), WebAssembly/Node (full and small), command-line, and Model Context Protocol front ends. |

## Design rules

- **Pure Rust by default.** `#![forbid(unsafe_code)]` in every crate except the
  optional `native-inchi` C FFI boundary. The published Python wheels and the
  full npm package enable it for standard InChI; the lite package does not.
- **WASM-compatible core.** Core crates use no filesystem, threads, or
  OS-specific APIs; I/O lives in callers and front ends.
- **Explicit limits.** Parsers and combinatorial searches (SMARTS, MCS,
  reactions, 3D) take finite limits and return typed errors instead of
  panicking or growing without bound. See
  [`docs/reference/security-surface.md`](docs/reference/security-surface.md).
- **One behaviour across bindings.** Bindings are thin wrappers; contract tests
  check that Rust, Python, Node and WASM agree.
- **Evidence for correctness.** Core algorithms have Lean 4 proofs about
  reference models, and the Rust code is tested against those models
  (`formal/`). Chemistry results are differentially tested against RDKit and
  other toolkits (`validation/`, `benchmarks/`). See
  [formal verification](docs/reference/formal-verification.md).

## Where things live

| Path | Contents |
| --- | --- |
| `crates/` | Workspace crates listed above. |
| `tests/`, `crates/*/tests/` | Integration and contract tests. |
| `fuzz/` | `cargo-fuzz` targets and minimized corpora. |
| `formal/` | Lean 4 proofs about models of core algorithms, TLA+ models of multi-step procedures and experimental AnTT proofs. |
| `validation/`, `benchmarks/` | Differential validation records and performance comparisons. |
| `scripts/` | CI checks, release tooling, benchmark harnesses. |
| `docs/` | User guide and reference documentation (published with MkDocs). |
