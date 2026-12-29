# chematic-core

Core types for chematic: `Atom`, `Bond`, `Molecule`, and `Element`. Low-level graph representation for all chematic crates. Pure Rust, WASM-compatible.

Kekulé assignment and the graph edits (removal, renumbering) have machine-checked Lean 4 proofs about reference models, and this crate's output is tested against them; the Rust code itself is not proved ([kekule](https://github.com/kent-tokyo/chematic/blob/main/formal/kekule/README.md), [graph](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/README.md)).

## Features

- **Molecule graph**: adjacency-list representation with atoms and bonds
- **Atom types**: element, hybridization, formal charge, aromatic flag, isotope
- **Bond types**: single, double, triple, aromatic bonds with configurable order
- **Element table**: periodic table with atomic number, mass, electronegativity, van der Waals radius
- **Molecular properties**: atom count, bond count, molecular weight, formula
- **Kekulization**: 4-pass kekulization (BFS + bridgehead-N exclusion + Edmonds' blossom) — handles 99.96% of drug-like molecules
- **WASM-compatible**: zero C/C++ dependencies

## Quick Start

```rust
use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};

// Create a molecule by hand (or use a parser such as `chematic-smiles`).
let mut builder = MoleculeBuilder::new();
let carbon = builder.add_atom(Atom::new(Element::C));
for _ in 0..4 {
    let hydrogen = builder.add_atom(Atom::new(Element::H));
    builder
        .add_bond(carbon, hydrogen, BondOrder::Single)
        .expect("valid bond");
}
let mol = builder.build();

assert_eq!(mol.atom_count(), 5);
assert_eq!(mol.bond_count(), 4);
assert_eq!(mol.formula(), "CH4");
for (neighbor, _bond) in mol.neighbors(carbon) {
    println!("Neighbor: {}", neighbor.0);
}
```

## API Overview

### Types

- `Molecule` — molecular graph: atoms, bonds, adjacency
- `Atom` — atomic data: element, charge, hybridization, aromaticity, isotope
- `Bond` — bond data: atoms, order, stereochemistry (Up/Down, E/Z)
- `Element` — element info: atomic number, mass, vdW radius, electronegativity
- `AtomIdx`, `BondIdx` — newtype wrappers for type safety

### Molecular Properties

```rust
use chematic_core::{Atom, AtomIdx, BondIdx, BondOrder, Element, MoleculeBuilder};

let mut builder = MoleculeBuilder::new();
let c = builder.add_atom(Atom::new(Element::C));
let o = builder.add_atom(Atom::new(Element::O));
builder.add_bond(c, o, BondOrder::Single).expect("valid bond");
let mol = builder.build();

let formula = mol.formula();
let atom = mol.atom(AtomIdx(0));
let bond = mol.bond(BondIdx(0));
let neighbors: Vec<_> = mol.neighbors(AtomIdx(0)).collect();
```

## Element Constants

```rust
use chematic_core::Element;

let elements = [
    Element::C,
    Element::H,
    Element::N,
    Element::O,
    Element::P,
    Element::S,
    Element::CL, // ...and all others
];
```

## Dependencies

None (no external dependencies).

## See Also

- [`chematic-smiles`](../chematic-smiles/README.md) — SMILES parser (builds Molecules)
- [`chematic-smarts`](../chematic-smarts/README.md) — SMARTS matching
- [`chematic`](../chematic) — main umbrella crate
