# chematic-chem

Pure Rust chemical intelligence library — **descriptors, drug-likeness rules, diversity picking, reaction analysis**.

## Features

### Molecular descriptors

The Python facade exposes 70+ descriptor functions and 190+ individual values;
the Rust crate provides the underlying scalar and vector implementations.
RDKit agreement is metric-specific rather than universal; see
[`validation`](../../docs/reference/validation.md).

- **Physicochemical**: MW, LogP (Crippen), TPSA, PSA, MOLAR_REFR, VdW volume
- **Van der Waals volume**: `vabc(mol) -> f64` — Bondi radii + spherical-cap overlaps, no 3D coordinates required
- **Lipophilicity**: LogP (multiple models), MolLogP  
- **Hydrogen Bonding**: HBA (99.98% RDKit agreement on 5 000 molecules), HBD (100% agreement, including S-H thiols), HBA_LIPINSKI, HBD_LIPINSKI
- **Flexibility**: Rotatable bonds, ring count, scaffold RMSD
- **Complexity**: Topological Polar Surface Area, QED, SA Score
- **Topological indices**:
  - `schultz_mti(mol) -> u64` — Schultz Molecular Topological Index: Σ_{i<j}(δᵢ+δⱼ)×dᵢⱼ
  - `gutman_mti(mol) -> u64` — Gutman MTI*: Σ_{i<j}δᵢ×δⱼ×dᵢⱼ
  - `gravitational_index(mol) -> f64` — Σ_{i<j}mᵢmⱼ/dᵢⱼ² (atomic masses, graph distance)
- **Molecular Properties**: Atom/bond counts, isotopes, fragments
- **Fingerprint Similarity**: Tanimoto, Dice (ECFP, MACCS)

### Drug-Likeness Rules
- **Lipinski Rule of Five**: MW < 500, LogP < 5, HBA ≤ 10, HBD ≤ 5
- **Veber's Rules**: TPSA ≤ 140, RotBonds ≤ 10
- **Egan's Rules**: LogP 0.4-5.0, TPSA 20-130
- **Ghose's Rule**: MW 160-480, LogP -0.4-5.6, TPSA 40-130
- **REOS Filters**: Removes likely PAINS, toxic patterns
- **PAINS Filters**: Pan-Assay Interference compounds + alerts
- **Brenk Filters**: Toxicity / instability structural alerts
- **BOILED-Egg** (`boiled_egg()` → `BoiledEggProfile`): GI absorption + BBB penetration prediction (Daina & Zoete 2016)

### Advanced Analysis
- **Murcko Scaffold**: Generic scaffold from molecule
- **Maximum Common Substructure (MCS)**: Molecular similarity
- **Reaction Analysis**: Atom-map detection, reaction center identification
- **Stereochemistry**: Invert/enumerate stereoisomers
- **Isotope Distribution**: Exact mass spectrum simulation

### Diversity Selection
- **MaxMin Picking**: Diverse subset selection
- **Butina Clustering**: Distance-based clustering
- **Tanimoto Similarity**: ECFP-based distances

### Standardization
- **Mol Hash**: Canonical identifier (accounting for salts, tautomers)
- **Standardize**: Remove/identify salts, neutralize charges
- **Parse Condensed**: IUPAC-like condensed formulas

## Quick Start

### Calculate descriptors

```rust
use chematic_chem::molecular_weight;

let mol = chematic_smiles::parse("CC(=O)Oc1ccccc1C(=O)O").expect("aspirin");
println!("MW: {:.2}", molecular_weight(&mol));
```

### Check drug-likeness

```rust
use chematic_chem::{lipinski_passes, pains_matches, veber_passes};

let mol = chematic_smiles::parse("CC(=O)Oc1ccccc1C(=O)O").expect("aspirin");
assert!(lipinski_passes(&mol));
assert!(veber_passes(&mol));
for name in pains_matches(&mol) {
    println!("PAINS alert: {name}");
}
```

### Similarity search

```rust
use chematic_chem::compare_molecules;

let results = compare_molecules(&["c1ccccc1O", "c1ccccc1N"]).expect("valid SMILES");
for pair in &results.pairwise {
    println!("Similarity: {:.3}", pair.similarities.ecfp4_tanimoto);
}
```

### Diversity picking

```rust
use chematic_chem::maxmin_picks;
use chematic_fp::{ecfp4, BitVec2048};

let molecules: Vec<_> = ["CCO", "CCCO", "c1ccccc1", "CC(=O)O"]
    .iter()
    .map(|s| chematic_smiles::parse(s).expect("valid SMILES"))
    .collect();
let picks = maxmin_picks(&molecules, 2, |a, b| {
    let (a, b): (BitVec2048, BitVec2048) = (ecfp4(a), ecfp4(b));
    a.tanimoto(&b)
});
assert_eq!(picks.len(), 2);
```

## API Reference

| Function | Purpose |
|----------|---------|
| `molecular_weight(mol)` | Average isotope mass |
| `logp(mol)` | XLogP model |
| `tpsa(mol)` | Topological Polar Surface Area |
| `vabc(mol)` | Van der Waals volume (Bondi radii, no 3D needed) |
| `qed(mol)` | Drug-likeness (0-1) |
| `sa_score(mol)` | Synthetic accessibility (1-10) |
| `schultz_mti(mol)` | Schultz Molecular Topological Index |
| `gutman_mti(mol)` | Gutman MTI* |
| `gravitational_index(mol)` | Gravitational index (Σ mᵢmⱼ/dᵢⱼ²) |
| `lipinski_descriptor_pass(mol)` | Lipinski's Rule of Five |
| `compare_molecules(smiles_list)` | Multi-mol similarity |
| `screen_smiles(smiles_list)` | Batch descriptor + filtering |
| `maxmin_diversity(mols, k)` | Diverse subset picking |
| `find_mcs(mols)` | Maximum common substructure |
| `boiled_egg(mol)` | BOILED-Egg GI/BBB prediction (→ `BoiledEggProfile`) |

## Crate Dependencies

- `chematic-core` — Atom, Bond, Molecule types
- `chematic-smiles` — SMILES parsing
- `chematic-perception` — Ring, aromaticity, stereo
- `chematic-fp` — Fingerprint calculation
- `chematic-mol` — File I/O

**Zero FFI**: Pure Rust, WASM-compatible via npm `@kent-tokyo/chematic`.

## Validation

Run `cargo test -p chematic-chem`. Corpus-level agreement and known residuals are documented in [`validation`](../../docs/reference/validation.md). Release history is maintained in [`CHANGELOG.md`](../../CHANGELOG.md).

## License

MIT OR Apache-2.0
