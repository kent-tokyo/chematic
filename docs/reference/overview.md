---
description: An overview of chematic, a Rust library for representing, searching and comparing molecular structures, with examples of its use in other software.
---

# chematic (cheminformatics software)

chematic is an open-source library for working with molecular structures.
Written in Rust, it represents a molecule as a graph in which atoms are
vertices and chemical bonds are edges. The library provides interfaces for
Python, Node.js and web browsers through Python bindings and WebAssembly.

## Molecular structures and searches

The library reads [SMILES](https://opensmiles.org/opensmiles.html), a notation
for writing molecular structures as text. For example, `CCO` describes ethanol.
A substructure search uses a pattern such as the SMARTS expression `[OH]`
to find oxygen atoms bearing one hydrogen. Both ethanol (`CCO`) and methanol
(`CO`) match this pattern, while dimethyl ether (`COC`) does not.

Other operations include calculating molecular descriptors, drawing
two-dimensional structures and generating molecular fingerprints. A
fingerprint encodes structural features so that a program can compare
molecules for similarity.

## Use in other software

[Beavyr's documentation](https://github.com/peter88szabo/Beavyr/blob/09b56ef5826c98814d787aa478f1b9e24b538f4c/docs/smiles-builder.md)
describes how its molecular editor uses version 1.0.33 of three Rust packages
from the project (`chematic-smiles`, `chematic-chem` and `chematic-3d`) to
generate three-dimensional structures from SMILES.

[Adafede/dioxus](https://github.com/Adafede/dioxus/blob/9578282256fd1dd9fa45e46289dbb3c0a721d736/docs/benchmarks/parity.md)
compared results against RDKit on a panel of 914 molecules. Its report
records successful parsing for all 914 inputs and identical isomeric lookup
keys for 886 of the 914 input and RDKit-canonicalized SMILES pairs.
These counts describe the panel and software used in that report.

## Scope and verification

The project documents [which operations follow RDKit conventions](compatibility-scope.md)
and publishes [validation results](validation.md). Its
[stereochemistry examples](https://github.com/kent-tokyo/chematic/tree/v1.4.2/validation/stereo_omitted_ligand)
illustrate how the treatment of an unwritten ligand can affect the
interpretation of a SMILES string across toolkits.

The project uses [Lean 4](formal-verification.md) to prove properties of
mathematical models of selected algorithms. It tests the Rust implementation
against those models. The proofs cover the models only.

## Project records

- [Source code and release history](https://github.com/kent-tokyo/chematic/releases)
- [Rust workspace and license terms (MIT or Apache 2.0)](https://github.com/kent-tokyo/chematic/blob/v1.4.2/Cargo.toml)
- [Rust package](https://crates.io/crates/chematic), [Python package](https://pypi.org/project/chematic/) and [JavaScript package](https://www.npmjs.com/package/@kent-tokyo/chematic)
- [Other published uses and evaluations](external-evaluations.md)
