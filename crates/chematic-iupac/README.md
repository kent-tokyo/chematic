# chematic-iupac

IUPAC systematic name generation for organic molecules. Converts SMILES to systematic nomenclature (e.g., `CC(C)O` → *2-propanol*). Pure Rust, no network required, WASM-compatible.

## Features

- **Systematic IUPAC naming**: alkanes, alkenes, alkynes, alcohols, ethers, aldehydes, ketones, carboxylic acids, amines, amides, and derivatives
- **Locant assignment**: automatic numbering and priority rules
- **Stereochemistry in names**: includes R/S and E/Z nomenclature
- **Common names fallback**: recognizes and outputs common names when appropriate
- **No network dependency**: all rules computed locally
- **WASM-compatible**: zero C/C++ dependencies

## Quick Start

```rust
use chematic_iupac::name;
use chematic_smiles::parse;

for smiles in ["CC(C)O", "c1ccccc1O"] {
    let mol = parse(smiles).expect("valid SMILES");
    println!("{}", name(&mol).expect("supported structure"));
}
```

## API Overview

### Main Function

- `name(&Molecule) -> Result<String, IupacError>` — generate an IUPAC name
- `name_with_numbering(&Molecule) -> Result<NumberedName, IupacError>` — with the locants used

### Name with numbering

```rust
use chematic_iupac::name_with_numbering;

let mol = chematic_smiles::parse("CCO").expect("ethanol");
let numbered = name_with_numbering(&mol).expect("supported structure");
println!("{numbered:?}");
```

## Reading names

`parse_name` reads an English chemical name into a structure, offline.
`chematic_chem::name_to_mol` also reads the leading R/S and E/Z descriptors.
An unsupported name, or one that is used for more than one compound, is an
error with its position; no structure is guessed.

The built-in systematic grammar is tried first. A name outside it is read
with a Rust port of the rules and vocabulary of OPSIN 2.10.0 (MIT, see
`THIRD_PARTY_NOTICES.md`), and accepted only when the reading has no warning.
The port also handles phane skeletons such as `1,4(1,4)-dibenzenacyclohexaphane`.
Use explicit superscripts such as `1^2` when the inline form `12` could
also refer to a skeleton atom.

```rust
let mol = chematic_iupac::parse_name("ethyl 4-aminobenzoate").unwrap();
assert_eq!(mol.atom_count(), 12);
```

Accuracy of `name_to_mol` on 75,998 PubChem names not used in development:
95.10% correct against OPSIN 2.10.0's 90.62%. Among the names read, 0.90% were
wrong against OPSIN's 0.64%, which is a criterion this version did not meet
([record](../../validation/name-to-structure-results-2026-12-25.md)).

The 14.4% below is for the built-in systematic grammar **alone**, without the
OPSIN port, and is not the coverage of `name_to_mol`. On SureChEMBL patent
names (CC0, <https://zenodo.org/records/16755947>, split by a hash of the name),
of 2,289,412 names held out from development that grammar read 329,003, and 173
of those (0.053%) differed from the SureChEMBL SMILES, most of them silyl
records whose SMILES does not match the name. Reproduce with
`cargo run --release -p chematic-chem --example name_to_mol_eval`.

## Coverage

Supported functional groups:
- Hydrocarbons: alkanes, alkenes, alkynes, aromatics
- Oxygenated: alcohols, ethers, aldehydes, ketones, carboxylic acids, esters
- Nitrogen: amines, amides, nitriles, imines
- Halogens: alkyl halides, halo-compounds
- Heterocycles: pyridine, furan, thiophene, imidazole (common names)

## Limitations

- No support for complex natural product stereoisomers (tropanes, steroids)
- Limited multi-functional group prioritization (use structure simplification)
- No archaic IUPAC nomenclature (pre-1979 rules)

## Dependencies

- [`chematic-core`](../chematic-core/README.md) — molecular graph
- [`chematic-smiles`](../chematic-smiles/README.md) — SMILES parser

## References

- IUPAC Nomenclature: https://iupac.org/what-we-do/nomenclature/
- Blue Book (Organic Chemistry): https://iupac.org/publications/bluebook/

## See Also

- [`chematic`](../chematic) — main umbrella crate
- [`chematic-chem`](../chematic-chem/README.md) — chemical descriptors and properties
- [`chematic-smiles`](../chematic-smiles/README.md) — SMILES parsing
