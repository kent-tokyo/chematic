# chematic-perception

Pure Rust molecular structure perception — **ring detection, aromaticity, stereochemistry, charges**.

Ring sets from `find_sssr` are tested with a cycle-basis checker that has a machine-checked Lean 4 proof; the Rust code itself is not proved, and smallest total size is only tested ([scope and results](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/README.md)).

## Features

### Ring Detection (SSSR)
- **Horton minimum cycle basis**: deterministic smallest-ring basis
- **Gaussian Elimination (GF(2))**: Linear algebra over finite fields
- Usage: `find_sssr(&mol) -> RingSet`

### Aromaticity Model
- **Hückel 4n+2 π-Electron Rule**: Aromatic vs non-aromatic detection
- **Antiaromaticity (4n)** (NEW in v0.1.32): Identifies unstable systems
  - Cyclobutadiene, Cyclooctatetraene, etc.
- **API**: 
  - `assign_aromaticity(&mol) -> AromaticityModel`
  - `ring_classifications(&mol) -> Vec<RingAromaticity>`
  - `antiaromatic_rings(&mol) -> Vec<Vec<AtomIdx>>`
  - `has_antiaromaticity(&mol) -> bool`

### Stereochemistry
- **CIP Priority Rules**: Determine R/S configuration
- **2D → 3D Stereo**: Assign stereoisomers from 2D wedge/dash
- **E/Z Geometry**: Double-bond stereochemistry
- **Chiral Enumeration**: Generate all stereoisomers

### Molecular Properties
- **Implicit Hydrogens**: OpenSMILES valence rules
- **Formal Charges**: Automatic charge assignment
- **Heteroatoms**: N, O, S, P, halogens with correct aromaticity

## Quick Start

### Detect rings

```rust
use chematic_perception::find_sssr;

let mol = chematic_smiles::parse("c1ccc2ccccc2c1").expect("naphthalene");
let rings = find_sssr(&mol);
assert_eq!(rings.ring_count(), 2);
for ring in rings.rings() {
    println!("Ring atoms: {ring:?}");
}
```

### Classify aromaticity

```rust
use chematic_perception::assign_aromaticity;

let mol = chematic_smiles::parse("C1=CC=CC=C1").expect("benzene");
let model = assign_aromaticity(&mol);
for (atoms, class, pi_electrons) in model.ring_classifications() {
    println!("{atoms:?}: {class:?}, {pi_electrons} pi electrons");
}
```

### Check for antiaromaticity (NEW)

```rust
use chematic_perception::assign_aromaticity;

let mol = chematic_smiles::parse("C1=CC=C1").expect("cyclobutadiene");
let model = assign_aromaticity(&mol);
if model.has_antiaromaticity() {
    println!("Antiaromatic rings: {}", model.antiaromatic_rings().len());
}
```

### Assign stereochemistry

```rust
use chematic_perception::assign_stereo_from_2d;

let mol = chematic_smiles::parse("C[C@H](O)F").expect("chiral alcohol");
// One (x, y) per atom, for example from a MOL file.
let coords = [(0.0, 0.0), (1.0, 0.0), (1.5, 0.9), (1.5, -0.9)];
let stereo = assign_stereo_from_2d(&mol, &coords);
println!("{} stereocentres assigned", stereo.assignments.len());
```

## Algorithms

| Algorithm | Purpose | Complexity |
|-----------|---------|-----------|
| Horton candidates + GF(2) | SSSR ring detection | graph-dependent; bounded by the implementation |
| Hückel 4n+2 Rule | Aromaticity classification | O(n) |
| CIP Priority Rules | R/S stereochemistry | O(n log n) |
| E/Z Geometry Detection | Double-bond stereochemistry | O(n) |

## Crate Dependencies

- `chematic-core` — Atom, Bond, Molecule types
- `chematic-smiles` — SMILES parsing

**Zero FFI**: Pure Rust, WASM-compatible.

## Validation

Run `cargo test -p chematic-perception`. Model choices, differential results, and known residuals are documented in [`validation`](../../docs/reference/validation.md) and [`compatibility scope`](../../docs/reference/compatibility-scope.md). Release history is maintained in [`CHANGELOG.md`](../../CHANGELOG.md).

## License

MIT OR Apache-2.0
