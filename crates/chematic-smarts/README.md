# chematic-smarts

SMARTS parser, VF2 subgraph isomorphism, and maximum common subgraph (MCS) for
Rust. Pure Rust and WASM-compatible, with selected RDKit-oriented behavior.

The screens that skip molecules, the MCS pruning and the `[R]` ring test have machine-checked Lean 4 proofs about reference models, and this crate's output is tested against them; the Rust code itself is not proved ([scope and results](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/README.md)).

## Features

- **SMARTS parsing**: documented OpenSMARTS subset including atom/bond logical
  expressions and recursive SMARTS
- **VF2 matching**: fast subgraph isomorphism detection (substructure search)
- **Maximum Common Subgraph (MCS)**: find largest shared structure between two molecules
- **Chirality-aware matching**: optional R/S and E/Z stereo consideration
- **RDKit-oriented matching**: broad common-query coverage; aromaticity,
  ring-count, match-order, and unsupported-extension differences remain
  explicit. Compare match sets unless ordering is part of your contract.
- **WASM-compatible**: zero C/C++ dependencies

## Quick Start

```rust
use chematic_smarts::{find_matches, parse_smarts};

let query = parse_smarts("c1ccccc1").expect("aromatic six-ring");
let mol = chematic_smiles::parse("c1ccccc1O").expect("phenol");

// Each match maps a query atom index to a molecule atom.
for hit in find_matches(&query, &mol) {
    println!("{hit:?}");
}
```

### Many patterns: use `SmartsSet`

To test many SMARTS against many molecules, build one [`SmartsSet`] instead of
matching pattern by pattern. It screens out patterns that cannot match.

```rust
use chematic_smarts::SmartsSet;

let set = SmartsSet::from_smarts(["c1ccccc1", "[OX2H]", "C(=O)O"]).expect("patterns");
let aspirin = chematic_smiles::parse("CC(=O)Oc1ccccc1C(=O)O").expect("aspirin");
assert_eq!(set.matching_indices(&aspirin), vec![0, 1, 2]);
```

[`SmartsSet`]: ../../docs/reference/smarts-set.md

### Same answers as RDKit

A molecule from `chematic_smiles::parse` is kept as written. Hydrogens written
as atoms (`[H]C`) stay atoms and a Kekulé ring stays Kekulé, so `find_matches`
can answer differently from RDKit, which removes those hydrogens and perceives
aromaticity on reading. Read with `parse_rdkit_smiles` to match RDKit's graph:

```rust
use chematic_smarts::{has_match_with_config, parse_smarts, MatchConfig};
use chematic_smiles::{parse, parse_rdkit_smiles};

let query = parse_smarts("[OX2]c1ccccc1").expect("phenolic oxygen");
let written = "[H]OC1=CC=CC=C1";
let config = MatchConfig::default();
assert!(!has_match_with_config(&query, &parse(written).unwrap(), &config));
assert!(has_match_with_config(&query, &parse_rdkit_smiles(written).unwrap(), &config));
```

Atom indices then follow RDKit's order, not the order in the string.

## API Overview

### SMARTS Matching

- `parse_smarts(smarts) -> Result<QueryMolecule, SmartsError>`
- `find_matches(&query, &mol)` — all substructure matches, each a map from query
  atom index to molecule atom
- `find_matches_with_config(&query, &mol, &config)` — with options
- `SmartsSet` — many patterns against many molecules
- `SmartsCache::find_matches_with_rings(pattern, mol, rings)` — reuse one
  precomputed SSSR when matching several cached patterns against one molecule

### Maximum Common Subgraph

- `find_mcs(&[&mol1, &mol2]) -> QueryMolecule` — largest common substructure,
  returned as a query; `find_mcs_with_config` takes a `McsConfig`

`McsConfig::atom_compare = AtomCompare::AnyHeavyAtom` excludes explicit
hydrogen from the result. The separate Rust entry point
`find_mcs_with_rdkit_any_heavy_checked` follows RDKit's
`CompareAnyHeavyAtom`: heavy atoms match each other, explicit hydrogen matches
explicit hydrogen, and wildcard atoms match wildcard atoms. Python and WASM
accept `"rdkit_any_heavy_atom"`. The new mode matches the atom and bond
counts in all 660 applicable rows of the saved
[RDKit 2026.09.1 MCS comparator fixture](../../validation/results/mcs-comparator-bounds-2026-10-17/oracle.jsonl);
this does not establish full FMCS parity.

### Configuration

```rust
use chematic_smarts::{MatchConfig, find_matches_with_config, parse_smarts};

let query = parse_smarts("C[C@H](N)O").expect("query");
let mol = chematic_smiles::parse("C[C@H](N)O").expect("target");
let config = MatchConfig {
    use_chirality: true,   // the default: match `@` and `/`
    max_matches: Some(1000),
    ..Default::default()
};
let matches = find_matches_with_config(&query, &mol, &config);
assert_eq!(matches.len(), 1);
```

## Dependencies

- [`chematic-core`](../chematic-core/README.md) — molecular graph
- [`chematic-perception`](../chematic-perception/README.md) — aromaticity, hybridization

## References

- OpenSMARTS spec: https://opensmarts.org/
- VF2 algorithm: https://en.wikipedia.org/wiki/VF2_(algorithm)
- SMARTS tutorial: https://www.daylight.com/dayhtml/doc/theory/theory.smarts.html

## See Also

- [`chematic`](../chematic) — main umbrella crate
- [`chematic-smiles`](../chematic-smiles) — SMILES parser
- [`chematic-fp`](../chematic-fp) — fingerprints and similarity
