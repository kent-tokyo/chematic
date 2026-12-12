# chematic-fp

Fast molecular fingerprints for similarity search and clustering. ECFP4/6, RDKit Morgan, MACCS 166-bit, and topological path fingerprints with Tanimoto/Dice similarity. Pure Rust, WASM-compatible.

## Features

- **ECFP fingerprints**: ECFP4 (default), ECFP6, and configurable radius
- **MACCS 166-bit**: public pharmacophore-based bit vector
- **Topological path**: branching-aware path enumeration
- **Native and RDKit-oriented Morgan modes**: native ECFP uses chematic's own
  identifiers; named compatibility APIs have separate validated contracts.
  Do not mix native bit positions with RDKit fingerprints.
- **Similarity metrics**: Tanimoto, Dice, complement similarity
- **MAP4**: MinHashed Atom-Pair fingerprint (Minervini 2020) — `map4(mol, config)` / `tanimoto_map4(a, b)`
- **MHFP / SECFP**: MinHash fingerprint for small molecules — `mhfp(mol, config)`
- **ERG**: Extended Reduced Graph pharmacophore fingerprint — `erg(mol)`
- **Interpretable RDKit diagnostics**: inspect atom-pair atom codes and encode
  or decode selected topological-torsion paths without reproducing packed-bit
  logic in application code
- **Masked RDK fingerprints**: exclude every branched path containing selected
  atoms with `rdkit_rdk_fp_ignoring_atoms`, matching RDKit 2026.09.1's
  `ignoreAtoms` contract
- **Chirality-aware**: optional stereo center consideration (R/S, E/Z)
- **WASM-compatible**: zero C/C++ dependencies

## Quick Start

```rust
use chematic_smiles::parse;
use chematic_fp::ecfp4;
use chematic_fp::similarity::tanimoto;

let mol1 = parse("c1ccccc1O").expect("phenol");
let mol2 = parse("c1ccccc1N").expect("aniline");

let fp1 = ecfp4(&mol1);
let fp2 = ecfp4(&mol2);

let similarity = tanimoto(&fp1, &fp2);
println!("Tanimoto similarity: {:.2}", similarity);
```

## API Overview

### Fingerprint Generators

- `ecfp4(mol: &Molecule) -> Vec<u64>` — 4-bond radius ECFP (most common)
- `ecfp(mol: &Molecule, config: &EcfpConfig) -> Vec<u64>` — configurable ECFP
- `maccs_166(mol: &Molecule) -> BitVec` — MACCS 166 bit pharmacophore vector
- `topo_path(mol: &Molecule) -> Vec<u64>` — topological path fingerprint

### Similarity

- `tanimoto(fp1: &[u64], fp2: &[u64]) -> f64` — Jaccard/Tanimoto coefficient
- `dice(fp1: &[u64], fp2: &[u64]) -> f64` — Dice similarity

## Configuration

```rust
use chematic_fp::EcfpConfig;

let config = EcfpConfig {
    radius: 3,           // 3-bond radius ECFP6
    use_chirality: true, // include R/S, E/Z
    use_bond_types: true,
    min_features: 1,
};
let fp = chematic_fp::ecfp(mol, &config);
```

## Dependencies

- [`chematic-core`](../chematic-core/README.md) — molecular graph
- [`chematic-perception`](../chematic-perception/README.md) — aromaticity

## References

- ECFP/Morgan fingerprints: https://pubs.acs.org/doi/10.1021/ci034667o
- MACCS keys: https://pubs.acs.org/doi/10.1021/c60045a
- Tanimoto similarity: https://en.wikipedia.org/wiki/Jaccard_index

## See Also

- [`chematic`](../chematic) — main umbrella crate
- [`chematic-smiles`](../chematic-smiles) — SMILES parser
- [`chematic-smarts`](../chematic-smarts) — SMARTS substructure matching

### Saving a prepared fingerprint index

`PreparedFingerprintIndex::write_snapshot` writes a version-bound, checksummed
stream of fingerprints in input order. `read_snapshot(reader, max_entries)`
validates the version, profile, checksum and trailing bytes, checks the entry
limit before allocation, and reconstructs popcounts without reparsing molecules.
The snapshot contains no molecules, names or external IDs. Keep the input-to-ID
mapping separately and publish files atomically. The checksum detects accidental
corruption; it does not authenticate a snapshot. The loaded index can be converted
to its population-sorted search layout as usual. This API is in-memory after
loading; it does not memory-map the snapshot.
