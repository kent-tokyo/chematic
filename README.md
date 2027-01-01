# chematic

[![CI](https://github.com/kent-tokyo/chematic/actions/workflows/ci-status.yml/badge.svg?branch=main)](https://github.com/kent-tokyo/chematic/actions/workflows/ci.yml)
[![Docs](https://img.shields.io/github/deployments/kent-tokyo/chematic/github-pages?label=docs)](https://kent-tokyo.github.io/chematic/)
[![Coverage](https://github.com/kent-tokyo/chematic/actions/workflows/coverage-status.yml/badge.svg?branch=main)](https://github.com/kent-tokyo/chematic/actions/workflows/coverage.yml)
[![codecov](https://codecov.io/gh/kent-tokyo/chematic/branch/main/graph/badge.svg)](https://app.codecov.io/github/kent-tokyo/chematic)
[![OpenSSF Scorecard](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fapi.scorecard.dev%2Fprojects%2Fgithub.com%2Fkent-tokyo%2Fchematic%3Fsource%3Dreadme&query=%24.score&label=openssf%20scorecard&color=blue)](https://scorecard.dev/viewer/?uri=github.com/kent-tokyo/chematic)
[![OpenSSF Best Practices](https://www.bestpractices.dev/projects/17890/badge)](https://www.bestpractices.dev/projects/17890)
[![PyPI](https://img.shields.io/pypi/v/chematic?logo=pypi)](https://pypi.org/project/chematic/)
[![crates.io](https://img.shields.io/crates/v/chematic?logo=rust)](https://crates.io/crates/chematic)
[![npm](https://img.shields.io/npm/v/@kent-tokyo/chematic?logo=npm)](https://www.npmjs.com/package/@kent-tokyo/chematic)
[![License](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](LICENSE-MIT)
[![Ask DeepWiki](docs/assets/ask-deepwiki.svg)](https://deepwiki.com/kent-tokyo/chematic)

**A cheminformatics engine with machine-checked proofs for its core algorithms, and RDKit-compatible results by default.**

chematic searches, analyzes and draws molecular structures. Python, Rust, Node.js and browser applications share one pure-Rust core.

- **Proofs.** They are written in Lean 4 and are about mathematical models of the algorithms, not about the Rust code itself. The Rust code is tested against those models on generated and real molecules. [What is proved and what is not](#how-correctness-is-established) · [Every theorem](https://kent-tokyo.github.io/chematic/reference/formal-verification/)
- **RDKit compatibility.** Default results follow RDKit 2026.09. Documented exceptions keep chematic's own method, such as `Mol.ecfp4()`; `Mol.rdkit_ecfp4()` returns RDKit's bits. On one million ChEMBL molecules and 100 SMARTS patterns, all 100 million decisions agreed. The `rdkit_compat` Python module accepts RDKit-style calls for a documented subset and refuses the rest with an error. [Measured agreement](docs/reference/rdkit-comparison.md) · [Migrate from RDKit](docs/reference/rdkit-migration.md)
- **3D without RDKit.** Conformer generation (ETKDGv3), alignment (RMSD and shape) and MMFF94/UFF optimization are built in and give RDKit's results on the molecules tested. [Comparison and code](#3d-structures)

[日本語](README_ja.md) · [中文](README_zh.md) · [Documentation](https://kent-tokyo.github.io/chematic/) · [Playground](https://kent-tokyo.github.io/chematic/playground/)

## How correctness is established

chematic uses three levels of evidence and says which one a claim rests on.

| Level | What it means |
|---|---|
| **Proved** | A theorem about a reference model, checked by Lean 4 with no `sorry` and only Lean's standard axioms. |
| **Checked against the proof** | The Rust output is judged by a checker that the theorems justify, on generated inputs and real molecules. |
| **Differentially tested** | The Rust output is compared with an independent implementation, mostly RDKit, on fixed datasets. |

### Proved, and checked in Rust

| Algorithm | Proved about the model | Rust runs judged, 0 failures |
|---|---|---|
| Kekulé assignment | The reference search finds an assignment exactly when one exists. | 2.2 million random graphs, 33,000 molecules |
| Graph edits | Removing atoms or bonds and renumbering keep bond directions and stereo marks on the same atoms and bonds. | 950,000 edit steps |
| SMARTS search | The screens that skip molecules never reject a real match (bond screens: queries without parallel bonds). | 340,000 generated and 14,000 ChEMBL screening pairs |
| Maximum common substructure | The pruning bound and the branching rule never lose an optimum. | 67,016 exhaustive searches on inputs of up to six atoms |
| Rings | `[R]` matches exactly the atoms on a simple cycle. A certified ring set is a cycle basis; smallest total size is not proved. | 306,000 graphs and 8,300 molecules |
| Canonical SMILES | Two molecules whose strings parse back to the same graph, with checked certificates, are the same molecule. Tetrahedral stereo is included, E/Z is not. | 104,752 strings from 26,138 molecules |
| Similarity search | The pruned top-k search returns the full-scan ranking, assuming IEEE division is monotone (checked for denominators up to 4,096). | 3.84 million query/fingerprint pairs |
| SDF records | Splitting loses no line, and a resumed run gets exactly the remaining records. | 150,000 random inputs |
| 3D geometry (exact rationals) | The best RMSD does not depend on the input poses. Bound smoothing never excludes a valid geometry. MMFF94 `dE/dr`, `dE/dθ` and torsion terms are derivatives of the energy. Rotations keep R/S and mirror images swap it. | 1.31 million MMFF94 pair terms, 1,378 molecules for R/S and E/Z |

Sources: [kekule](formal/kekule/README.md), [graph](formal/graph/README.md), [fp](formal/fp/README.md), [sdf](formal/sdf/README.md), [geom](formal/geom/README.md). Experimental proofs of fingerprint bit vectors, SMILES ring labels and graph building use another proof checker ([rattle](formal/rattle/README.md)). A trial checks the Rust code of the fingerprint bit vectors directly, within stated bounds and without the similarity scores ([kani](formal/kani/README.md)).

This work has found real bugs. An exhaustive MCS search could return a result that was too small and depended on input order; the Lean checker found it, also on 4 of 1,778 ChEMBL pairs, and it was fixed in v1.2.9. The Kekulé check exposed a SMILES parser that accepted an atom bonded to itself (`C11`), also fixed. Each project also plants deliberate bugs in the Rust code and requires the checker to catch them.

### RDKit compatibility

Where a specification gives one right answer, that answer is meant to be the default, even if RDKit differs. Chiral SMARTS with an omitted ligand is one such case from 1.4.0. Where the value is a matter of definition, such as aromaticity, descriptors or standardization, the default follows RDKit (currently 2026.09). That makes migration easier and gives an independent implementation to test against. The published 1.3.14 wheel agreed with RDKit 2026.9.3 on every SMARTS, molecule-query, `useChirality`, `SubstructLibrary` and `TautomerQuery` comparison over 6,000 ChEMBL and NCI rows ([record](benchmarks/2026-12-26-wheel-1314/README.md)). On molecule sets chosen before testing, stereochemistry had 0 differing molecules in 1,201, and MCS had 0 mismatches in 2,412 comparisons ([latest results](benchmarks/README.md#latest-results-against-rdkit)).

Agreement with RDKit shows compatibility, not correctness.

### What is not guaranteed

- The Rust code is not formally proved, and nothing bounds its floating-point error.
- Chemistry rules have no independent specification. Which atoms must take a double bond, for example, follows RDKit.
- CIP ranking, descriptors, 2D layout, conformer generation as a whole and pKa/ADMET are tested, not proved.
- MCS optimality is checked against an exact search only up to six atoms. Larger inputs are tested against common substructures that Lean has verified.

Outside a documented domain, APIs **fail closed**: they return a typed error or a diagnostic instead of an approximation. Per-release evidence is in the [validation report](docs/reference/validation.md).

## Speed

**chematic 1.3.14 screened one million ChEMBL molecules against 100 SMARTS patterns in 17.2 seconds. All 100 million decisions agreed with RDKit.**

Each value is the median of three runs of the published Python wheels on one GitHub-hosted Linux machine (AMD EPYC), using a single thread. Both processed every row. Morgan fingerprints matched on every row, and TPSA values agreed within 1e-9.

| One million ChEMBL 36 SMILES, including parsing | chematic 1.3.14 | RDKit 2026.9.3 | RDKit time / chematic time |
|---|---:|---:|---:|
| 100 SMARTS patterns | 17.20 s | 515.98 s | 30.0× |
| Morgan fingerprint (radius 2, 2,048 bits) | 10.26 s | 102.21 s | 10.0× |
| TPSA | 6.14 s | 78.98 s | 12.9× |

Both packages precompiled the patterns. For each molecule, chematic called `SmartsSet.get_matches` once and RDKit called `HasSubstructMatch` 100 times. The timings include that difference in Python calls. [Measurements and output checks](benchmarks/2026-12-26-wheel-1314/README.md) · [More comparisons](https://kent-tokyo.github.io/chematic/reference/speed-comparison/)

In a [comparison with six other toolkits](benchmarks/2026-12-26-toolkit-landscape-1314.md), including Open Babel, CDK and FPSim2, chematic was the fastest in all 17 operations on one Linux machine.

## Install

```bash
python -m pip install chematic
cargo add chematic --features "smiles,perception,chem,threed,fp"
npm install @kent-tokyo/chematic
```

The Python package is also on conda-forge (Linux x86-64, macOS on Intel and Apple silicon, and Windows):

```bash
conda install -c conda-forge chematic
```

[Installation and Node.js setup](docs/getting_started/installation.md)

The Python wheels install without a C/C++ compiler. In the browser, WebAssembly processes molecules on the user's device.

Web pages that only need SMILES, SMARTS, fingerprints, common descriptors and 2D SVG can use the smaller `@kent-tokyo/chematic-lite` package (0.8 MB of WebAssembly gzipped instead of 6.9 MB in 1.3.17, same results as the full package; [README](crates/chematic-wasm-lite/README.md)).

### v1.4.2 release boundary

The current release is **v1.4.2**. See [release notes](https://github.com/kent-tokyo/chematic/releases/tag/v1.4.2) and [artifact verification](docs/reference/validation.md). Upcoming changes are listed under [Unreleased](CHANGELOG.md#unreleased).

## 3D structures

| Task | RDKit | chematic (Python) | Agreement with RDKit 2026.09.3 |
|---|---|---|---|
| Conformer generation | `EmbedMultipleConfs` (ETKDGv3) | `mol.rdkit_embed_multiple_confs(n)` | Same coordinates, [299 unseen PDB ligands](benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md), Linux and Windows |
| Optimization | `MMFFOptimizeMolecule`, `UFFOptimizeMolecule` | `mol.rdkit_mmff_optimize(coords)`, `mol.rdkit_uff_optimize(coords)` | Same coordinates: MMFF94 297/297 (same record), UFF [297/297](benchmarks/2027-01-01-compat-3d/README.md) |
| RMSD alignment | `AlignMol`, `GetBestRMS` | `mol.rdkit_align(...)`, `mol.rdkit_best_rms(...)` | Same RMSD and pose, [300 molecules](benchmarks/2027-01-01-compat-3d/README.md) |
| Shape alignment | `rdShapeAlign.AlignMol` | `chematic.rdkit_shape_align(...)` | Same scores and pose, [1,297 unseen pairs](benchmarks/2026-12-08-rdkit-shape-align/README.md) |

RDKit code also runs after changing `from rdkit` to `from chematic.rdkit_compat`; the UFF and alignment names there come with the release after 1.4.2. [Examples and what is missing](docs/reference/3d-rdkit.md)

## Molecular search and analysis

- Read molecules from SMILES or SDF and calculate molecular weight, LogP, and topological polar surface area (TPSA).
- Search for a substructure with SMARTS, or find similar molecules using Morgan fingerprints and Tanimoto similarity.
- Find the maximum common substructure (MCS) of a set of molecules.
- Generate 3D conformers with RDKit-compatible ETKDGv3 and optimize them with MMFF94 or UFF. RDKit's embedding options such as random-coordinate starts (`useRandomCoords`), failure tracking (`trackFailures`) and timeouts are also available. For poses close to crystal structures, use `pose_accuracy_conformers()` (= `compact_conformer_ensemble(10, dielectric="distance")`) ([recommended recipe](docs/reference/checked-conformer-ensembles.md#recommended-for-pose-accuracy)). On 299 PDB ligands not used in development, it recovers the crystal pose as often as RDKit with the same recipe ([pre-registered test](benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md)).
- Name molecules in IUPAC style (experimental). In 1.3.15, 48% of 5,000 drug-like molecules got a name; the others are refused. A name is not always the preferred IUPAC name.
- Read English systematic names into structures offline; unsupported or ambiguous names are errors, never guesses. In Python, `chematic.resolve(name, provider="local")` also looks up trivial names such as `aspirin` in a built-in dictionary.
- Estimate 1H and 13C NMR shifts offline, with an uncertainty per signal ([accuracy](#nmr-shift-estimates)).
- Draw molecules and reactions as SVG for web pages and reports.
- Convert between file formats with one call or `chematic convert`: 1.3.17 reads 116 and writes 104 ([format conversion](docs/reference/format-conversion.md)).
- Compute standard InChI and InChIKey with the IUPAC library (Rust, Python and WASM). For database lookup, select the standard APIs; the pure-Rust `approximate_inchi` and `approximate_inchi_key` APIs (formerly `inchi` and `inchi_key`) produce non-standard identifiers. See the [API and migration guide](docs/reference/inchi-migration.md).
- Read protein, nucleic-acid and ligand complexes from mmCIF: ligands via the CCD, sequences, biological assemblies, contacts, superposition, disulfides, metal coordination and secondary structure. Select atoms with one API, extract the local environment of a selection (also across assembly copies), and write selections as mmCIF or PDB and ligands as SDF and JSON ([structural biology plan](ROADMAP.md#structural-biology-plan)).
- Build complete, symmetry-distinct molecules from small-molecule crystal CIFs, also when a CIF gives only its space group (`cif_molecules` and a space-group table checked against gemmi and spglib; [crystal scope](docs/reference/crystal_scope.md), [space groups](docs/reference/space-groups.md)). BigSMILES can be read and written, random copolymers included ([BigSMILES](docs/reference/bigsmiles.md)).
- Check data before you trust it: validate SDF files record by record (`chematic validate`), convert with a read-back check for every output format (`chematic convert --checked`), compare two files or molecules aspect by aspect (`chematic diff`), and explain why a SMARTS query does not match ([SMARTS explanation](docs/reference/smarts-explain.md), [SDF validation](docs/reference/sdf-validate.md), [checked conversion](docs/reference/checked-conversion.md)).
- Read and write MD trajectories (XTC, TRR, DCD and others) and compute RMSD, RMSF and radial distribution functions; extract isosurfaces from volumetric grids (Cube, MRC, XSF, DelPhi PHI).

To use it inside an existing workflow, see [chematic with RDKit, pandas, scikit-learn, DeepChem and KNIME](docs/use-cases/python-ecosystem.md).

## Use it

```python
import chematic

mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
print(mol.mw, mol.logp, mol.tpsa)
print(mol.has_substructure("[OH]"))
```

```rust
use chematic::smiles::parse;

fn main() {
    let mol = parse("c1ccccc1").expect("valid SMILES");
    println!("{}", mol.atom_count()); // 6
}
```

```js
import init, { parse_smiles, get_descriptors_json } from "@kent-tokyo/chematic";

await init();
const mol = parse_smiles("CCO");
try {
  console.log(JSON.parse(get_descriptors_json(mol)));
} finally {
  mol.free();
}
```

The optional `rdkit_compat` Python namespace covers a documented subset;
unsupported options fail explicitly rather than silently approximating RDKit.

## NMR shift estimates

Releases from 1.4.0 include the `chematic-additive-nmrexp-4` model; the
figures below are for it. 1.3.16 and 1.3.17 include `nmrexp-3`, which is
slightly less accurate, and 1.3.15 has mean errors of 4.0 ppm (13C) and 0.30 ppm
(1H).

`predict_nmr_shifts` (Rust, Python, WASM) estimates 1H and 13C shifts offline
and gives each signal an 80% uncertainty.

`predict_h1_splitting` adds a first-order multiplicity and typical J ranges to
each 1H signal, from fixed rules
([what it reports and how often it agrees](docs/reference/nmr-splitting.md)).

| | 13C | 1H on carbon |
|---|---:|---:|
| Mean error | 2.8 ppm | 0.26 ppm |
| Median error | 1.6 ppm | 0.14 ppm |

Measured on nmrshiftdb2 spectra the model was not fitted to
([record](validation/results/nmr_shift_model-nmrexp-4.json)). Stereochemistry
and solvent are not modelled, and hydrogens on N, O or S get no value. The
model was fitted to [NMRexp](https://zenodo.org/records/17296666) (CC BY 4.0).

How far these numbers carry to new molecules
([record](validation/results/nmr_shift_overlap-nmrexp-4.json)):

| Subset | 13C mean error | 1H mean error |
|---|---:|---:|
| Ring scaffold not among the training molecules | 3.2 ppm | 0.32 ppm |
| Carbon (or its H) in a heteroaromatic ring | 3.5 ppm | 0.45 ppm |

The stated 80% uncertainty holds on average (81% of shifts fall inside it).
Heteroaromatic rings get a wider one, which holds 79% (13C) and 81% (1H) of
their shifts.

## Scope

Stable selected paths include SMILES/SMARTS, descriptors, fingerprints,
similarity and substructure search, common MOL/SDF I/O, and documented
Rust/Python/Node/WASM bindings.

In 3D, the RDKit-compatible ETKDGv3 embedding and MMFF94 optimization are
validated: on 299 PDB ligands not used in development, they gave RDKit
2026.09.3's coordinates on Linux and Windows
([record](benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md)).
This covers those functions with a fixed seed and the molecules tested. The
other 3D paths (ETKDGv4 all-in-one, DREIDING and
molecular dynamics) are experimental.

Trajectories, volumetric surfaces, pKa/ADMET, IUPAC name generation,
Markush/polymer, rich CDXML editing and the RDKit-style API are experimental or
cover a documented subset.

Defaults follow the specification where one gives a definite answer, and RDKit
(currently 2026.09) elsewhere. Methods of chematic's own are additive and
opt-in, and each is scoped before it is built; see the
[roadmap](ROADMAP.md#direction).

`canonical_smiles()` is not a universal identity key. Use the fail-closed
`canonical_smiles_stable_key()` only within its documented domain.

## Chemilva: SDS, GHS and regulation

[Chemilva](https://github.com/kent-tokyo/chemilva) checks SDS, GHS, chemical regulation and mixture information offline. It is developed in its own repository.

```bash
cargo add chemilva
pip install chemilva
```

The entry points that chematic kept for it were removed in 1.4.0 ([migration](https://github.com/kent-tokyo/chemilva/blob/master/docs/chemilva/migration.md)). Chemilva does not certify legal compliance.

## Find the right guide

- [When to choose chematic](docs/reference/choosing-chematic.md)
- [Getting started and cookbook](https://kent-tokyo.github.io/chematic/)
- [Compatibility scope](docs/reference/compatibility-scope.md) and [RDKit migration](docs/reference/rdkit-migration.md) ([side-by-side examples](docs/reference/rdkit-examples.md), [`rdkit_compat` coverage](docs/reference/rdkit-compat-api.md))
- [Upgrading from an older release](docs/reference/upgrading.md)
- [Validation](docs/reference/validation.md) and [benchmark methodology](docs/reference/benchmark.md)
- [Formats and bindings](docs/reference/format-capabilities.md)
- [MCP server](crates/chematic-mcp/README.md)
- [Roadmap](ROADMAP.md), [architecture](ARCHITECTURE.md), [governance](GOVERNANCE.md) and [contributing](CONTRIBUTING.md)

## Development

```bash
cargo test --workspace --all-targets --locked --exclude chematic-py
cargo test -p chematic-py --lib --no-default-features --locked
cargo clippy --workspace --all-targets --locked -- -D warnings
```

## License

Licensed under Apache-2.0 or MIT. See [NOTICE](NOTICE) for attribution.
