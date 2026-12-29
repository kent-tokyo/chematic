# chematic-3d

Pure Rust 3D coordinate generation, geometry optimization, shape analysis — **zero C/C++ dependencies, WASM-compatible**.

Rigid superposition, distance-bound smoothing and R/S and E/Z from coordinates have machine-checked Lean 4 proofs about exact models, and this crate's output is tested against them. Conformer generation as a whole and the Rust code are not proved ([scope and results](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/README.md)).

## Features

### 3D Coordinate Generation
- **ETKDG** (Experimental-Torsion Knowledge Distance Geometry): CSD-derived torsion preferences
  - **40 torsion patterns** (expanded from 28): sp3/sp2/aromatic atom types, 5-membered heterocycles (furan/thiophene), saturated N-heterocycles (morpholine/piperazine)
  - **Adaptive noise**: bond-flexibility-weighted coordinate perturbation (amide 0.2×, biaryl 0.5×, single bond 1.0×)
  - Stochastic ensemble sampling with RMSD pruning (ConformerEnsemble)
- **Distance Geometry (DG)**: Rule-based 3D placement from molecular topology
  - Ideal bond lengths (van der Waals radii)
  - Ideal valence angles (tetrahedral, trigonal, etc.)
  - Handles rings, chains, fragments independently
- **Named RDKit-compatible path**: fixed-seed ETKDGv3-style embedding and
  bounds-matrix APIs with versioned, corpus-scoped comparison evidence
- **Constraints**: checked bond-length, bond-angle, and torsion
  constraints can be applied before triangle smoothing through
  `rdkit_bounds_matrix_with_constraints` and
  `rdkit_embed_molecule_with_constraints`. Impossible, cross-fragment, and
  inconsistent inputs return typed errors instead of guessed coordinates.
- **Constraint Satisfaction**:
  - Iterative constraint projection (O(n²) per iteration)
  - Bond distance enforcement (±0.05 Å tolerance)
  - Angle enforcement (±5° tolerance)
  - Convergence in 5–10 iterations

### Force Field Minimization
- **MMFF94/MMFF94s**: typed preparation, energy/gradient evaluation, and
  bounded minimization through the shared force-field crate
- **DREIDING Force Field**: van der Waals + bond/angle energy terms
  - Lorentz-Berthelot combining rules
  - 1-2 and 1-3 exclusions
  - Velocity Verlet integration
- **UFF (Universal Force Field)**: Generic atom types
- **Configurable**: temperature, damping, convergence criteria

### Molecular Dynamics
- **Velocity Verlet Integration**: 2nd-order accuracy
- **Maxwell-Boltzmann Initialization**: Temperature-correct initial velocities
- **WASM RNG Seeding**: browser-compatible random seeding
  - Previously: fixed seed in WASM → deterministic trajectories ❌
  - Now: js feature enabled → physical randomness ✅
- **Thermostat Support**: Berendsen, Langevin

### 3D File I/O
- **PDB Reading & Writing**: Standard 80-column format
- **XYZ Format**: Simple XYZ coordinate files
- **Coordinate Indexing**: O(1) access via `AtomIdx`

### Shape Descriptors
- **RMSD** (Root Mean Square Deviation): Geometric similarity
- **Alignment**: Kabsch algorithm, rotation matrices
- **RDKit USR profile**: `rdkit_usr_descriptors` computes the 12 RDKit 2026.09.1
  moments from caller-supplied coordinates, including explicit H atoms. The
  existing `usr_descriptors` retains its previous moment scheme. Python exposes
  the same profile as `chematic.rdkit_usr_descriptors(coords)`.
- **Shape Metrics**:
  - Radius of Gyration (Rg)
  - Principal Moments of Inertia (PMI)
  - Asphericity, Eccentricity
  - Normalized PMI (NPR1, NPR2)

### 3D Partial Charges
- **EEM**: charge-conserving electronegativity equalization with the published
  NEEMP parameter set. Ionic results sum to the molecular formal charge and
  invalid or unsupported inputs return typed errors.

### Stereochemistry
- **3D Stereoisomer Assignment**: From 3D coordinates to R/S
- **Chiral Enumeration**: Generate all stereoisomers

### Conformer Ensemble
- **Multiple Conformers**: Manage diverse 3D conformations
- **RMSD Clustering**: Group similar geometries

## Quick Start

### Generate a usable conformer

One call returns a checked conformer, or says why there is none:

```rust
use chematic_3d::{EmbedSmilesOptions, embed_smiles_checked};

let aspirin = embed_smiles_checked("CC(=O)Oc1ccccc1C(=O)O", &EmbedSmilesOptions::default())
    .expect("conformer");
assert_eq!(aspirin.coords.atom_count(), aspirin.molecule.atom_count()); // Å
```

For control over each step, add hydrogens, embed and optimize with MMFF94, then check `status`
(0 means converged):

```rust
use chematic_3d::rdkit_embed::{RdkitEmbedOptions, rdkit_embed_multiple_confs_mmff};

let mol = chematic_smiles::parse("CC(=O)Oc1ccccc1C(=O)O").unwrap(); // aspirin
let mol = chematic_chem::add_hydrogens(&mol);
let conformers =
    rdkit_embed_multiple_confs_mmff(&mol, 10, &RdkitEmbedOptions::default(), 500)
        .expect("embedding");
let best = conformers
    .iter()
    .filter(|conformer| conformer.status == 0)
    .min_by(|a, b| a.energy.total_cmp(&b.energy))
    .expect("at least one converged conformer");
assert_eq!(best.coords.len(), mol.atom_count()); // [x, y, z] in Å
```

`generate_coords` and `generate_coords_etkdg` return unoptimized start
coordinates, not conformers.

### Compute EEM charges

```rust
use chematic_3d::{Coords3D, Point3, eem_charges};
use chematic_3d::rdkit_embed::{RdkitEmbedOptions, rdkit_embed_molecule};

let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CCO").unwrap());
let points = rdkit_embed_molecule(&mol, &RdkitEmbedOptions::default()).unwrap();
let mut coords = Coords3D::new_zeroed(mol.atom_count());
for (point, [x, y, z]) in coords.points.iter_mut().zip(points) {
    *point = Point3::new(x, y, z);
}

let charges = eem_charges(&mol, &coords).unwrap();
assert!(charges.iter().sum::<f64>().abs() < 1e-9); // neutral molecule
```

### Run molecular dynamics

```rust
use chematic_3d::{MDConfig, generate_and_minimize_dreiding, run_md};

let mol = chematic_smiles::parse("CCO").unwrap();
let coords = generate_and_minimize_dreiding(&mol);
let config = MDConfig { steps: 100, ..Default::default() };
let trajectory = run_md(&mol, coords, &config);
println!("{} frames", trajectory.frames.len());
```

### Calculate RMSD

```rust
use chematic_3d::rmsd_no_align;

let a = [[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]];
let b = [[0.0, 0.0, 0.0], [1.6, 0.0, 0.0]];
println!("RMSD: {:.3} Å", rmsd_no_align(&a, &b));
```

## Performance and maturity

`rdkit_embed_*` (ETKDGv3) and the RDKit-compatible MMFF94 optimization gave RDKit 2026.09.3's coordinates on 299 unseen PDB ligands on Linux and Windows ([record](../../benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md)). The other paths here (ETKDGv4 all-in-one, the legacy generators, DREIDING and molecular dynamics) remain experimental. Use typed pipeline outcomes and the documented soundness checks; a successful result does not show conformer quality on a new molecule. Reproducible measurements are indexed in [`benchmarks/README.md`](../../benchmarks/README.md).

## WASM Compatibility

All functions compile to `wasm32-unknown-unknown` without modification.

```bash
wasm-pack build --target web --release
```

For the size of the published package, see the
[`chematic-wasm` README](../chematic-wasm/README.md#bundle-size).

## Crate Dependencies

- `chematic-core` — Atom, Bond, Molecule types
- `chematic-perception` — Ring perception, aromaticity
- `chematic-ff` — Force field parameters (DREIDING, UFF)
- `fastrand` — RNG (with `js` feature for WASM)

**Zero FFI**: No rdkit-sys, no Boost, no C/C++ at all.

## Documentation

Full API reference:
```bash
cargo doc --open
```

## Examples

Runnable programs are in [`examples/`](examples).

## Validation

Run `cargo test -p chematic-3d`. Long-running Experimental lanes and reproduction commands are documented in [`docs/reference/v1.0-local-release-gate.md`](../../docs/reference/v1.0-local-release-gate.md). Release history is maintained in the repository [`CHANGELOG.md`](../../CHANGELOG.md).

## License

MIT OR Apache-2.0

## Contributing

Contributions welcome! See [CONTRIBUTING.md](../../CONTRIBUTING.md).
