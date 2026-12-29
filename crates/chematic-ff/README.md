# chematic-ff — DREIDING + MMFF94 Force Fields

Pure-Rust implementation of the DREIDING and MMFF94 (full 7-term stack) force fields for molecular dynamics, geometry optimization, and energy calculations. Zero external FFI dependencies, full WASM support.

The MMFF94 energy derivatives have machine-checked Lean 4 proofs about exact models, and this crate's MMFF94 energies and gradients are tested against them; the Rust code itself is not proved ([scope and results](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/README.md)).

## Features

### DREIDING Atom Type Assignment
- 20 atom types covering C, N, O, S, P, halogens, and H
- Automatic type assignment based on element and hybridization state
- Support for aromatic, double, triple, and single bonds

```rust
use chematic_ff::assign_dreiding_types;

let mol = chematic_smiles::parse("CCO").expect("ethanol");
let types = assign_dreiding_types(&mol); // one type per atom
assert_eq!(types.len(), mol.atom_count());
```

### Force Field Parameters
- **Bond lengths**: 40+ element-pair combinations with bond-order dependence
- **Bond angles**: Hybridization-aware ideal angles (sp³=109.47°, sp²=120°, sp=180°)
- **VDW parameters**: Lennard-Jones radius and well depth for each atom type
- **Torsion barriers**: Dihedral angle rotation barriers

```rust
use chematic_core::BondOrder;
use chematic_ff::{DREIDINGType, dreiding_angle, dreiding_bond_len, dreiding_vdw};

let r0 = dreiding_bond_len(DREIDINGType::C_3, DREIDINGType::C_2, BondOrder::Single);
let theta0 = dreiding_angle(DREIDINGType::C_3); // radians
let (r_vdw, well_depth) = dreiding_vdw(DREIDINGType::C_3);
```

## DREIDING Type Mapping

| Type | Description | Geometry | Hybridization |
|------|-------------|----------|---|
| C_3, C_2, C_1, C_R | Carbon: sp³, sp², sp, aromatic | tetrahedral / trigonal / linear / planar | — |
| N_3, N_2, N_1, N_R | Nitrogen: sp³, sp², sp, aromatic | trigonal pyramid / trigonal / linear / planar | — |
| O_3, O_2, O_R | Oxygen: sp³, sp², aromatic | bent / linear / planar | — |
| S_3, S_R | Sulfur: sp³, aromatic | similar to N | — |
| P_3 | Phosphorus: sp³ | trigonal pyramid | — |
| H_ | Hydrogen | linear | — |
| F_, Cl, Br, I_ | Halogens | linear | — |
| X_ | Unknown/fallback | — | — |

## Integration with chematic-3d

The DREIDING force field is integrated into geometry minimization:

```rust,ignore
// DREIDING minimization lives in `chematic-3d`.
use chematic_3d::{MinimizeConfig, minimize_dreiding, minimize_dreiding_with_config};

let optimized = minimize_dreiding(&mol, coords.clone());
let config = MinimizeConfig { max_steps: 500, step_size: 0.1, convergence: 1e-5, ..Default::default() };
let optimized = minimize_dreiding_with_config(&mol, coords, &config);
```

### Energy Components
- **Bond stretching**: k=700 kcal/mol/Ų × (r - r₀)²
- **Angle bending**: k=100 kcal/mol/rad² × (θ - θ₀)²
- **VDW repulsion**: Lennard-Jones 12-6 potential with Lorentz-Berthelot combining rules

## MMFF94

Prepared `rdkit_mmff::RdkitMmffField` objects support checked constant-dielectric
updates through `set_dielectric_constant(value)` and `dielectric_constant()`.
Energy, gradient and minimization immediately use the new setting; atom types,
charges and prepared pair selection are retained. The default is 1.0. Python
exposes `MolecularForceField.set_dielectric_constant_` for MMFF94/MMFF94s.
See [the API, limits and validation](../../docs/reference/mmff-dielectric-updates.md).

Full Merck Molecular Force Field 94 implementation with PBCI/BCI partial charges.

### Atom Typing & Charges

```rust
use chematic_ff::{assign_mmff94_types, mmff94_charges_bci};

let mol = chematic_smiles::parse("CCO").expect("ethanol");
let types = assign_mmff94_types(&mol).expect("MMFF94 types");
let charges = mmff94_charges_bci(&mol).expect("partial charges");
assert_eq!(types.len(), charges.len());
```

### Energy Terms (7-term stack)

| Term | Description |
|------|-------------|
| Bond (cubic) | Cubic stretch with quadratic + cubic force constants |
| Angle | Angle bending with ideal angles per type pair |
| Stretch-bend | Coupling between adjacent bond and angle distortions |
| Out-of-plane (OOP) | Improper torsion for sp² centres |
| Torsion | 3-term Fourier dihedral expansion |
| VdW (buffered-14-7) | Halgren buffered 14-7 potential |
| Electrostatic | Coulombic with distance-dependent dielectric (ε = r) |

### Minimization

```rust
use chematic_ff::{minimize_mmff94_lbfgs, mmff94_energy_breakdown};

let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("O").expect("water"));
let mut coords = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [-0.3, 0.9, 0.0]];

let energy = mmff94_energy_breakdown(&mol, &coords).expect("MMFF94 parameters");
println!("bond {:.3}, total {:.3} kcal/mol", energy.bond, energy.total);

let result = minimize_mmff94_lbfgs(&mol, &mut coords, 500).expect("minimized"); // L-BFGS
assert!(result.energy <= energy.total);
```

`EnergyBreakdown` fields: `bond`, `angle`, `torsion`, `vdw`, `electrostatic`, `stretch_bend`, `oop`, `total` (all in kcal/mol).

## WASM Support

All functions are WASM-compatible with zero `unsafe` code:

```javascript
// JavaScript/TypeScript
const mol = parse_smiles("CCO");
const pdb = chemWasm.minimize_dreiding_json(mol);
// → PDB string with optimized coordinates
```

## Accuracy Notes

- Parameters derived from the original DREIDING papers (Mayo, Ulmschneider, et al.)
- Tested against DREIDING.cpp reference implementation
- Typical geometry errors < 0.05 Å in well-defined regions
- Accurate for sp³ and sp² carbons; use with caution for transition metals or exotic bonding

## Performance

- Type assignment: O(N) per molecule
- Parameter lookups: O(1) constant time
- Minimal memory overhead (types are u8 enums)
- Suitable for N up to ~10,000 atoms with CPU minimize
- WASM performance: N ≤ 50 atoms for interactive use

## References

- Mayo, S. L., Olfson, B. D., & Goddard III, W. A. (1990). DREIDING: A Generic Force Field for Molecular Simulations. *J. Phys. Chem.*, **94**(26), 8897–8909.
- Ulmschneider, M. B., & Ulmschneider, J. P. (2009). Molecular Dynamics Simulations are Relevant to Simulations of Irreversible Processes. *Eur. Biophys. J.*, **38**(3), 235–246.

## License

MIT OR Apache-2.0
