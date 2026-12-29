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

chematic is a pure-Rust cheminformatics library for searching, analyzing, and drawing molecular structures.
Python, Rust, Node.js, and browser applications share the same Rust core.

> **chematic 1.3.14 screened one million ChEMBL molecules against 100 SMARTS patterns in 17.2 seconds. All 100 million decisions agreed with RDKit.**

Its aim is **formally specified, independently validated kernels**: results are
checked against machine-checked mathematical specifications and independent
reference implementations, not only against another toolkit's output. Each
claim below says which of these it rests on. [How correctness is established](#how-correctness-is-established)

[日本語](README_ja.md) · [中文](README_zh.md) · [Documentation](https://kent-tokyo.github.io/chematic/) · [Playground](https://kent-tokyo.github.io/chematic/playground/)

## Speed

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

### v1.3.17 release boundary

The current release is **v1.3.17**. See [release notes](https://github.com/kent-tokyo/chematic/releases/tag/v1.3.17) and [artifact verification](docs/reference/validation.md). Upcoming changes are listed under [Unreleased](CHANGELOG.md#unreleased).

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

## How correctness is established

chematic separates three levels of assurance and names the level for each claim.

| Level | What it means | Where it applies today |
|---|---|---|
| **Proved** | A theorem checked by Lean 4, with no `sorry` and only Lean's standard axioms. | Kekulé assignment (graph part): the checker decides exactly the specification, and the reference search is sound and complete, so it finds no assignment **iff** none exists. Aromatize → kekulize round trip: a round trip that passes the check keeps every atom's valence, hydrogens and charge, and only moves aromatic double bonds (the new ones are a Kekulé assignment covering exactly the atoms that had one). [formal/kekule](formal/kekule/README.md)<br>Graph edits (reference model): removing atoms or bonds and renumbering keep every atom, bond, bond direction and stereo mark on the same physical item, and the identity renumbering changes nothing, so metadata survives reordering. MCS certificates: the embedding checker decides the specification, and an embedding as large as `G` is `G` itself. Exact MCS reference: for the default two-input objective, the Lean search enumerates every correspondence and its optimum is attained. SMARTS screens: the atom-count and implied-element screens never reject a real match, and neither do the bond and two-bond-path bits a prepared query requires (for queries without parallel bonds, whatever the atom order or the direction a path is read in), and neither do the atom-label bits (element, aromatic flag, charge, hydrogen count and degree pinned by a query atom) when every query atom's label holds on some target atom. Threshold MCS: the largest of the three pairwise maxima bounds every candidate valid in at least one pair. MCS reachability pruning: the per-element bound never cuts off a valid completion. MCS branching: the include branch and the exclude state (edges from the mapping to the frontier atom dropped, and the atom itself excluded only once no other neighbour can reach it) together cover every valid extension of a search node, whatever the objective, comparators or options, so branching never loses an optimum; the exact reference is also proved for the bond-first objective. SMARTS matches with single, double, any and unspecified bonds: an exhaustive reference answers yes exactly when some atom assignment satisfies every condition. Ring atoms (`[R]`): a path search answers yes exactly when a simple cycle passes through the atom. Canonical SMILES: if two molecules' canonical strings parse back to the same graph with checked certificates, the molecules are isomorphic (atoms, charges, hydrogens, isotopes, bonds and tetrahedral stereo; E/Z not yet modelled). Cycle bases: a ring set that passes the certificate check (spanning forest, ring count equal to the cycle rank, and a checked GF(2) inverse) consists of simple cycles that are independent and span the cycle space; smallest total size is not proved. [formal/graph](formal/graph/README.md)<br>Fingerprint similarity search (reference model): the population range, the smallest-passing-intersection cutoff and the 128-bit parity-fold screen never drop a fingerprint whose rounded Tanimoto score reaches the threshold, and the pruned top-k search (in any visiting order, with the bounded heap, and on the threshold-1.0 path) returns exactly the full-scan ranking. This assumes IEEE 754 division is monotone, which is checked for every denominator up to 4,096. [formal/fp](formal/fp/README.md)<br>3D geometry (reference model, exact rationals): moving either input of a superposition by a rigid motion does not change the optimal RMSD, and the centroid shift is the best translation. Triangle smoothing of distance-geometry bounds (the RDKit loop, with its tolerance relaxation) never excludes a geometry that met the input bounds, and reports inconsistency only when none exists. For the MMFF94 bond-stretch, van der Waals and electrostatic terms, the closed-form `dE/dr` in the gradient code is the derivative of the energy formula. Under any rotation plus translation the signed volume behind R/S is kept and under a mirror image it is negated, and the dihedral cosine behind E/Z is kept by both. Angle and torsion terms are not covered, and nothing bounds Rust's rounding error. [formal/geom](formal/geom/README.md) |
| **Checked against the proof** | The Rust output is judged by the proved checker on generated and real inputs. | Rust `kekulize` on about 2.2 million random graphs and 33,000 molecules: no invalid assignment and no wrong refusal. The run also found a SMILES parser bug (ring closure to itself, `C11`), since fixed. It re-runs in CI whenever the Rust kekulizer changes. The aromatize → kekulize round trip on the same corpora (32,412 molecules, 417,914 aromatic bonds) and 16,848 random fused systems passes, 0 failures; two wrong must-match rules that the first check cannot see are caught.<br>Rust graph edits: about 950,000 edit steps compared field by field with the reference, 0 mismatches. Rust MCS: every returned query must embed into both inputs, reach every common subgraph Lean has verified, and keep its size when the inputs are swapped or renumbered. This found a real bug (an exhaustive MCS could be too small and depend on input order), fixed in #1371 for v1.2.9. On inputs of up to six atoms, Rust's exhaustive MCS equals the Lean optimum in both input orders, for the atom-first and the bond-first objective (67,016 comparisons over three seeds); three planted branching and bound bugs, among them the #1371 one, are each caught.<br>SMARTS screens: 4,106 atom-only queries give the same match result in both Rust matchers and in Lean. The bond and two-bond-path bits Rust builds equal the Lean reference on 300,054 generated and 7,000 ChEMBL query/target pairs, 0 mismatches; a deliberately wrong screen that reads target paths in one direction only is caught by the fixed cases. The atom-label bits equal the Lean reference on 40,044 generated and 7,000 ChEMBL query/target pairs, every one of the 438,600 query/target atom pairs a query atom's predicate accepts satisfies its label, and three planted bugs (hydrogen count pinned in the degree field, explicit H neighbours left out, keys required for partly pinned fields) are each caught.<br>SMARTS matches with bonds: on 300,051 queries of up to 4 atoms against targets of up to 6 atoms, the plain matcher, the perceived matcher and `PreparedQuery` agree with the Lean reference, 0 false positives and 0 false negatives each.<br>Ring atoms: `[R]` and `[!R]` agree with the Lean reference on every atom of 300,042 graphs and 3,256 ChEMBL molecules (1.7 million atoms); answering `[R]` with the 2-core, which also counts a chain joining two rings, is caught.<br>Canonical SMILES: 26,138 molecules without E/Z stereo, each written in four atom orders (104,752 strings, 35,872 tetrahedral centers): every string parses back to a graph certified isomorphic to the input with every tetrahedral configuration kept, and every renumbering gives the same string; four planted writer bugs (ties left to input order, a dropped `+1` charge, uncorrected or inverted chirality tags) are each caught.<br>SSSR: every ring set of `find_sssr` and its Horton reference on 6,032 generated graphs and 5,105 ChEMBL molecules (68,878 rings) is certified as a cycle basis; a dependent ring, a missing ring and scrambled ring atoms are each caught.<br>Fingerprint search: both Rust indexes agree with a Lean full scan on 3.84 million query/fingerprint pairs (about 134,000 searches, thresholds set exactly at observed scores and one double either side) and on an exhaustive 8-bit case spread across fold blocks; five deliberately wrong pruning or ranking steps are each caught.<br>3D geometry: Rust's Kabsch fit on 4,000 random clouds and 1,378 ChEMBL conformer pairs (inputs moved by exact rational rotations), DG bound smoothing on 6,000 dyadic matrices (equal to the Lean replay, every witness kept), MMFF94 energy and gradient on 1,038 embedded molecules (1.31 million pair terms, within 1e-9 of the exact sums) and R/S and E/Z on 1,378 molecules after exact rotations and mirror images (1,439 centers, 335 double bonds): 0 failures; 14 planted bugs are each caught. |
| **Differentially tested** | Outputs compared with an independent implementation on pinned corpora, with versions and SHA-256 hashes recorded. | Published 1.3.14 wheel vs RDKit 2026.9.3: 1,000 of 1,000 rows agree for 8 descriptor and fingerprint operations, and every SMARTS, molecule-query, `useChirality`, `SubstructLibrary` and `TautomerQuery` comparison on 6,000 ChEMBL/NCI rows agrees. [v1.3.14 record](benchmarks/2026-12-26-wheel-1314/README.md) On `main`, chirality-aware substructure search has 0 mismatches in 310,149 ordered comparisons with RDKit.<br>Pre-registered unseen sets vs RDKit 2026.09.3: stereochemistry 0 differing molecules on 1,201 new PDB components; MCS with FMCS options 0 mismatches in 2,412 comparisons; 2D and reaction drawings with fewer clashes and crossings than RDKit and Indigo. [Latest results](benchmarks/README.md#latest-results-against-rdkit) |

The [formal verification page](https://kent-tokyo.github.io/chematic/reference/formal-verification/) lists every proved theorem, what each check covers, and what is not covered.

Outside a documented domain, APIs **fail closed**: they return a typed error or
a diagnostic instead of an approximation (for example `rdkit_compat` options,
`canonical_smiles_stable_key()` and the CDXML parse report).

**What is not guaranteed.** The Rust implementation itself is not formally
proved; the proof covers the specification and a Lean reference search, and
Rust is checked against them on the inputs tested. The chemistry rules that
choose which atoms must take a double bond follow RDKit and have no independent
specification. MCS optimality is checked against an independent exact search only for
inputs of up to six atoms; larger inputs are tested against verified witnesses, and the chemistry of edits (valence, implicit
H) is outside the graph model. Canonicalization, 3D embedding, force fields and
pKa/ADMET are tested, not proved. Agreement with RDKit shows parity, not correctness:
where a mathematical answer exists, the specification decides.
Details and per-release evidence: [Validation](docs/reference/validation.md).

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

Releases after 1.3.17 include the `chematic-additive-nmrexp-4` model; the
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
other 3D paths (ETKDGv4 all-in-one, the legacy `generate_3d`, DREIDING and
molecular dynamics) are experimental.

Trajectories, volumetric surfaces, pKa/ADMET, IUPAC name generation,
Markush/polymer, rich CDXML editing and the RDKit-style API are experimental or
cover a documented subset.

Defaults follow RDKit (currently 2026.09). Methods of chematic's own are
additive and opt-in, and each is scoped before it is built; see the
[roadmap](ROADMAP.md#direction).

`canonical_smiles()` is not a universal identity key. Use the fail-closed
`canonical_smiles_stable_key()` only within its documented domain.

## Chemilva: SDS, GHS and regulation

[Chemilva](https://github.com/kent-tokyo/chemilva) checks SDS, GHS, chemical regulation and mixture information offline. It is developed in its own repository.

```bash
cargo add chemilva
pip install chemilva
```

The `chematic-regulatory`, `-ghs` and `-sds` crates, the matching Python modules and CLI commands remain as deprecated facades over it ([migration](https://github.com/kent-tokyo/chemilva/blob/master/docs/chemilva/migration.md)). Chemilva does not certify legal compliance.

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
