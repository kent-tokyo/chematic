# chematic-mol

Pure Rust molecular file format reader/writer — **SDF, MOL V2000/V3000, CML, CDXML, RXN, MDL V2000/V3000**.

Splitting an SDF file into records has a machine-checked Lean 4 proof about a model, and the Rust readers are tested against it; parsing a record is not covered ([scope and results](https://github.com/kent-tokyo/chematic/blob/main/formal/sdf/README.md)).

## Features

### MOL Format Support
- **V2000 Parser/Writer**: bounded core CTAB support with `parse_mol` / `write_mol`
- **V2000 with Coords**: 2D coordinates preserved via `parse_mol_with_coords` / `write_mol_with_coords`
- **V3000 Parser/Writer**: Extended blocks (CTAB, ATOM, BOND, COLLECTION),
  including CTfile 2026 `STEBABS` / `STEBRACn` / `STEBRELn` bond
  enhanced-stereo collections and mixed atom/bond groups
- **Pseudoatoms**: real carbon, `*`, `R`, and `R1..R9999` remain distinct
  through V2000/V3000 and SDF round trips; unsupported labels fail closed
- **V3000 with Coords** (NEW in v0.1.32): 2D coordinates now recovered via `parse_mol_v3000_with_coords`
  - Previously: coordinates discarded ❌
  - Now: coordinates preserved in Vec<(f64, f64)> ✅

### SDF (Structure-Data Format)
- **Multi-Molecule**: Iterate over molecules with `SdfReader`
- **Coordinate Preservation**: Per-molecule 2D coords via `parse_sdf_with_coords`
- **Property Fields**: Read/write arbitrary data (e.g., activity, source)

### CML (Chemical Markup Language)
- **Parse/Write**: XML-based molecular format
- **Strict parsing**: `parse_cml_strict` is opt-in and rejects empty molecules,
  unbalanced/multiple-root documents, and unterminated lexical sections;
  `parse_cml` retains its historical lenient behavior.
- **Y-Coordinate System** (DOCUMENTED in v0.1.32):
  - CML uses **chemical Y-up** (Y increases upward)
  - SVG rendering requires Y-negation: `svg_y = -cml_y`

### CDXML (ChemDraw XML)
- **Parser/Writer**: molecular read/write plus a loss-preserving, bounded
  document API. This is not a complete ChemDraw object model.
- **Pseudoatoms**: bounded `GenericNickname` values `*`, `R`, and
  `R1..R9999`; arbitrary nicknames return `UnsupportedPseudoatomLabel`
- **Y-Coordinate System** (DOCUMENTED in v0.1.32):
  - CDXML uses **ChemDraw Y-down** (Y increases downward, SVG-compatible)
  - No Y-axis conversion needed for SVG rendering

### MDL RXN (Reaction Format)
- **Parse/Write**: Reaction SMILES/SMIRKS via RXN format
- **Validation**: Product valence checking

### ChemicalJSON (.cjson)
- **Parse**: `parse_cjson(s: &str) -> Result<(Molecule, Vec<(f64, f64, f64)>), CjsonError>` — returns molecule + 3D coordinates
- **Write**: `write_cjson(mol: &Molecule, coords: &[(f64, f64, f64)]) -> String`
- Used by Avogadro 2 and the MolSSI Open Chemistry toolkit

### Error Handling (NEW in v0.1.32)
- **Display trait**: All error types implement `std::fmt::Display`
- **Error trait**: CmlError, CdxmlError, Mol2Error, RxnParseError now implement `std::error::Error`

## Quick Start

### Parse a single molecule

```rust
use chematic_mol::{MolMetadata, parse_mol, write_mol};

let ethanol = chematic_smiles::parse("CCO").expect("ethanol");
let block = write_mol(&ethanol, &MolMetadata::default()); // or read a file
let (mol, metadata) = parse_mol(&block).expect("MOL V2000");
println!("Atoms: {}", mol.atom_count());
```

### Parse SDF (multi-molecule file)

```rust
use chematic_mol::SdfReader;
use chematic_mol::{MolMetadata, write_mol};

let ethanol = chematic_smiles::parse("CCO").expect("ethanol");
let sdf = format!("{}$$$$\n", write_mol(&ethanol, &MolMetadata::default()));
for record in SdfReader::new(&sdf) {
    let (mol, metadata) = record.expect("valid record");
    println!("{}: {} atoms", metadata.name, mol.atom_count());
}
// `SdfRecordReader` also returns coordinates and data fields.
```

### Preserve 2D coordinates

```rust
use chematic_mol::{MolMetadata, parse_mol_with_coords, write_mol};

let ethanol = chematic_smiles::parse("CCO").expect("ethanol");
let block = write_mol(&ethanol, &MolMetadata::default());
let (mol, metadata, coords) = parse_mol_with_coords(&block).expect("MOL V2000");
for (i, (x, y)) in coords.iter().enumerate() {
    println!("Atom {i}: ({x:.2}, {y:.2})");
}
```

### Parse V3000 with coordinates (NEW)

```rust
use chematic_mol::{MolMetadata, parse_mol_v3000_with_coords, write_mol_v3000};

let ethanol = chematic_smiles::parse("CCO").expect("ethanol");
let block = write_mol_v3000(&ethanol, &MolMetadata::default(), &[]);
let (mol, metadata, coords) = parse_mol_v3000_with_coords(&block).expect("MOL V3000");
```

### ChemicalJSON round-trip

```rust
use chematic_mol::{parse_cjson, write_cjson};

let ethanol = chematic_smiles::parse("CCO").expect("ethanol");
let json = write_cjson(&ethanol, &[(0.0, 0.0, 0.0), (1.5, 0.0, 0.0), (2.0, 1.4, 0.0)]);
let (mol, coords_3d) = parse_cjson(&json).expect("Chemical JSON");
assert_eq!(coords_3d.len(), mol.atom_count());
```

### Handle Y-coordinate systems

```rust
use chematic_depict::{Layout, Point, render_svg};
use chematic_mol::{parse_cml, write_cml};

let ethanol = chematic_smiles::parse("CCO").expect("ethanol");
let cml = write_cml(&ethanol, Some(&[(0.0, 0.0), (1.5, 0.0), (2.2, 1.3)]));
let (mol, coords) = parse_cml(&cml).expect("CML");
// CML is Y-up and SVG is Y-down, so negate Y. CDXML coordinates need no change.
let layout = Layout {
    coords: coords.iter().map(|&(x, y)| Point::new(x, -y)).collect(),
};
let svg = render_svg(&mol, &layout);
```

### Write molecule

```rust
use chematic_mol::{MolMetadata, write_mol};

let ethanol = chematic_smiles::parse("CCO").expect("ethanol");
let block = write_mol(&ethanol, &MolMetadata::default()); // V2000
println!("{block}");
```

## File Format Support Matrix

| Format | Read | Write | Coords | Notes |
|--------|------|-------|--------|-------|
| MOL V2000 | ✅ | ✅ | — | Charged atoms, isotopes, stereo, `*`/`R`/`R1..R9999` |
| MOL V3000 | ✅ | ✅ | — | Extended atoms, atom/bond enhanced-stereo COLLECTION, `*`/`R`/`R1..R9999` |
| SDF (multi) | ✅ | ✅ | ✅ | Per-record properties and MOL pseudoatom contract |
| CML | ✅ | ✅ | ✅ | Y-up convention (documented) |
| CDXML | ✅ | ✅ | ✅ | Molecular writer, bounded `GenericNickname` pseudoatoms, and loss-preserving document edits; not complete ChemDraw parity |
| MDL RXN | ✅ | ✅ | — | V2000 reactants/products |
| ChemicalJSON (.cjson) | ✅ | ✅ | ✅ (3D) | Avogadro 2, MolSSI Open Chemistry |

## Coordinate System Handling

**Critical for correct rendering**: Y-axis conventions differ between formats.

| Source | Y-Direction | Required Transform | Documentation |
|--------|-------------|-------------------|---|
| `compute_layout()` | Down (SVG) | None | crates/chematic-depict/src/layout.rs |
| `parse_cml()` | Up (chemical) | Negate: y → -y | crates/chematic-mol/src/cml.rs |
| `parse_cdxml()` | Down (ChemDraw) | None | crates/chematic-mol/src/cdxml.rs |
| `parse_mol_with_coords()` | Depends on source | Check origin | crates/chematic-mol/src/mol2000.rs |
| `parse_mol_v3000_with_coords()` (NEW) | Depends on source | Check origin | crates/chematic-mol/src/mol3000.rs |

## Error Types

All error types implement `std::fmt::Display` and `std::error::Error`:

```rust
use std::error::Error;

fn parse_any(input: &str) -> Result<(), Box<dyn Error>> {
    let (mol, _) = chematic_mol::parse_mol(input)?;
    Ok(())
}
```

## Crate Dependencies

- `chematic-core` — Atom, Bond, Molecule types
- `chematic-smiles` — SMILES parsing (for mol files with SMILES data)

**Zero FFI**: No rdkit-sys, no OpenBabel, no C/C++ libraries.

## Validation

Run `cargo test -p chematic-mol`. Exact format coverage, round-trip semantics, coordinate handling, and resource limits are maintained in the [`format matrix`](../../docs/reference/format-capabilities.md). Performance measurements are indexed in [`benchmarks/README.md`](../../benchmarks/README.md); release history is in [`CHANGELOG.md`](../../CHANGELOG.md).

## License

MIT OR Apache-2.0

## Contributing

Contributions welcome! File format issues, coordinate system problems, or new format support.
