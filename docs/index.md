<div class="chm-hero" markdown>

<h1>Cheminformatics with machine-checked proofs</h1>

<p class="chm-subhead">Core algorithms are proved in Lean 4 as mathematical
models, and the Rust code is tested against those models. Default results
follow RDKit. One Rust core serves Python, Rust, Node and the browser.</p>

<div class="chm-cta-row">
  <a class="chm-btn chm-btn-primary" href="getting_started/installation/">Install chematic</a>
  <a class="chm-btn chm-btn-secondary" href="reference/formal-verification/">See what is proved</a>
  <a class="chm-btn chm-btn-secondary" href="https://kent-tokyo.github.io/chematic/playground/">Try the Playground</a>
  <a class="chm-btn chm-btn-secondary" href="https://kent-tokyo.github.io/chematic/explorer/">Open Local Compound Explorer</a>
</div>

<p class="chm-links-row">Current release: <strong>v1.4.2</strong> · <a href="reference/changelog/">release notes</a></p>

</div>

[![CI](https://github.com/kent-tokyo/chematic/actions/workflows/ci-status.yml/badge.svg?branch=main)](https://github.com/kent-tokyo/chematic/actions)
[![PyPI](https://img.shields.io/pypi/v/chematic)](https://pypi.org/project/chematic/)
[![crates.io](https://img.shields.io/crates/v/chematic)](https://crates.io/crates/chematic)
[![npm](https://img.shields.io/npm/v/@kent-tokyo/chematic)](https://www.npmjs.com/package/@kent-tokyo/chematic)

## How chematic establishes correctness

| Evidence | What it covers |
|---|---|
| **Proved in Lean 4** (about a reference model) | Kekulé assignment, graph edits, SMARTS screening, maximum common substructure pruning, rings, canonical SMILES, similarity search, SDF record splitting and parts of 3D geometry |
| **Rust checked against the proofs** | Generated inputs and real molecules, for example 2.2 million graphs for Kekulé assignment and 3.84 million query/fingerprint pairs for similarity search, with 0 failures |
| **Compared with other toolkits** | Most other results, mainly against RDKit on fixed datasets |

The Rust code itself is not proved. CIP ranking, descriptors, 2D layout,
conformer generation as a whole and pKa/ADMET are tested, not proved.

The checks have found real bugs: an exhaustive common-substructure search could
return a result that was too small, which the Lean checker caught and v1.2.9
fixed.

[Every theorem, check and gap](reference/formal-verification.md)

## RDKit-compatible by default

Default results follow RDKit 2026.09 unless a specification gives a definite
answer that differs, so existing workflows can be compared and moved step by
step. Documented exceptions keep chematic's own method, such
as `Mol.ecfp4()`; `Mol.rdkit_ecfp4()` returns RDKit's bits.

| Area | Agreement with RDKit |
|---|---|
| SMARTS search | All 100 million decisions on one million ChEMBL molecules |
| Maximum common substructure | 600 of 600 calls on unseen ChEMBL molecules, Python defaults |
| Stereochemistry | No differing molecule among 1,201 unseen PDB components, default settings |
| 3D (ETKDG and MMFF94) | Same coordinates on 299 unseen PDB ligands, Linux and Windows |

chematic is not a drop-in replacement: the `rdkit_compat` Python module covers
a documented subset and refuses the rest with an error.

[chematic vs RDKit](reference/rdkit-comparison.md) · [日本語](reference/rdkit-comparison-ja.md) · [Migrate from RDKit](reference/rdkit-migration.md)

## One million molecules with chematic 1.3.14

**chematic 1.3.14 screened one million ChEMBL molecules against 100 SMARTS patterns in 17.2 seconds. All 100 million decisions agreed with RDKit.**

| One million ChEMBL 36 SMILES, including parsing | chematic 1.3.14 | RDKit 2026.9.3 | RDKit time / chematic time |
|---|---:|---:|---:|
| 100 SMARTS patterns | 17.20 s | 515.98 s | 30.0× |
| Morgan fingerprint (radius 2, 2,048 bits) | 10.26 s | 102.21 s | 10.0× |
| TPSA | 6.14 s | 78.98 s | 12.9× |

These are medians of three runs of the published Python wheels on one
GitHub-hosted Linux machine, using one thread. The SMARTS timings include one batch call per molecule for
chematic and one call per pattern for RDKit. Both packages produced matching
Morgan fingerprints and TPSA values within 1e-9.

[See the protocol and other comparisons](reference/speed-comparison.md)

## Choose chematic when correctness, local execution and explicit limits matter

- **Local-first:** parsing, descriptors, fingerprints, similarity search, and
  2D depiction can run in the browser. The Explorer and Playground are static
  sites and do not upload molecule data to a chematic service.
- **One core:** Rust, Python, Node, and WebAssembly use the same Rust
  implementation instead of separate ports.
- **Typed boundaries:** unsupported chemistry, malformed input, cancellation,
  and resource limits are explicit outcomes.
- **Reproducible claims:** compatibility and performance results identify the
  version, corpus, operation, options, and failure policy.
- **Checked data:** `chematic validate` checks SDF
  files record by record, `chematic convert --checked` reads every written
  record back, `chematic diff` compares two files aspect by aspect, and a
  SMARTS query that does not match can explain why
  ([SDF validation](reference/sdf-validate.md),
  [checked conversion](reference/checked-conversion.md),
  [SMARTS explanation](reference/smarts-explain.md)).

RDKit remains the better default for maximum chemistry and ecosystem breadth.
Open Babel remains a strong choice for broad command-line format conversion.
Use the [selection guide](reference/choosing-chematic.md) to compare deployment,
failure handling, supported chemistry, and evidence before choosing a toolkit.

## Quick start

=== "JavaScript / WASM"

    ```js
    import init, { parse_smiles } from "@kent-tokyo/chematic";
    await init();

    const mol = parse_smiles("CC(=O)Oc1ccccc1C(=O)O");
    console.log(mol.molecular_weight(), mol.tpsa());
    mol.free();
    ```

=== "Python"

    ```python
    import chematic

    mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    print(mol.mw, mol.tpsa)
    ```

=== "Rust"

    ```rust
    use chematic::{chem, smiles};

    fn main() {
        let mol = smiles::parse("CC(=O)Oc1ccccc1C(=O)O").expect("valid SMILES");
        println!("{:.2} {:.1}", chem::molecular_weight(&mol), chem::tpsa(&mol));
    }
    ```

[Install for your runtime](getting_started/installation.md) or follow the
[Python quick start](getting_started/quickstart.md). The Rust example uses
`cargo add chematic --features smiles,chem`. For Node.js, [load the WASM file explicitly](getting_started/installation.md#nodejs).

## Choose an entry point

| You are building | Start here |
|---|---|
| A local browser tool | [Browser integration](use-cases/browser-app.md) or the [Explorer](https://kent-tokyo.github.io/chematic/explorer/); the smaller `@kent-tokyo/chematic-lite` package |
| A protein-ligand complex workflow | [mmCIF selections](reference/mmcif-selection.md), [local environments](reference/mmcif-environment.md) and [selection output](reference/mmcif-export.md) |
| A Python notebook or report | [Python notebook guide](use-cases/python-notebook.md) |
| A Rust service or CLI | [Rust server guide](use-cases/rust-server.md) |
| An MCP-enabled agent | [AI-assisted analysis](use-cases/ai-drug-discovery.md) |
| A reproducible research workflow | [Researcher guide](reference/researchers.md) |
| A migration from RDKit | [Check compatibility before migrating](reference/rdkit-migration.md), then [translate RDKit code](reference/rdkit_cheatsheet.md) with [103 side-by-side examples](reference/rdkit-examples.md) |

## Release verification

The [validation report](reference/validation.md) links the current release's
publication checks, wheel tests, and versioned benchmarks. See the [compatibility scope](reference/compatibility-scope.md)
for supported inputs and the [Cleanup migration note](reference/cleanup-migration.md)
for checked Cleanup error handling.

## Stable and bounded areas

Stable selected paths include SMILES/SMARTS, descriptors, fingerprints,
similarity and substructure search, common MOL/SDF I/O, and the documented
Rust/Python/Node/WASM bindings.

RDKit-compatible ETKDGv3 embedding and MMFF94 optimization are validated: they
gave RDKit 2026.09.3's coordinates on 299 unseen PDB ligands on Linux and
Windows ([record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md)). Other 3D
paths, pKa/ADMET screening, IUPAC name generation, Markush/polymer expansion,
rich CDXML editing and the RDKit-style API are experimental or cover a
documented subset.
`canonical_smiles()` is not always a safe identity key; use the fail-closed
`canonical_smiles_stable_key()` where the documented domain is sufficient.

Rust line coverage is measured separately from chemistry validation. CI
enforces at least 98.5% for its declared Rust scope (90% for the ported OPSIN
rules); this shows which code ran,
not whether every chemical result is correct.

## Reference

- [Project overview](reference/overview.md)
- [Cookbook](reference/cookbook.md)
- [Format support](reference/format-capabilities.md)
- [API reference](api/chematic.md)
- [Errors and resource limits](reference/error-and-limits.md)
- [Product naming](reference/product-naming.md)
- [MCP protocol and transport](reference/mcp-protocol-reference.md)
- [Speed comparison](reference/speed-comparison.md)
- [Benchmark method and evidence](reference/benchmark.md)
- [GitHub](https://github.com/kent-tokyo/chematic)
