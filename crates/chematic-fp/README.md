# chematic-fp

Fast molecular fingerprints for similarity search and clustering. ECFP4/6, RDKit Morgan, MACCS 166-bit, and topological path fingerprints with Tanimoto/Dice similarity. Pure Rust, WASM-compatible.

The pruning in threshold and top-k similarity search has machine-checked Lean 4 proofs about a reference model, and this crate's search results are tested against it; the Rust code itself is not proved ([scope and results](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/README.md)).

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
use chematic_fp::ecfp4;
use chematic_smiles::parse;

let phenol = parse("c1ccccc1O").expect("phenol");
let aniline = parse("c1ccccc1N").expect("aniline");
let similarity = ecfp4(&phenol).tanimoto(&ecfp4(&aniline));
println!("Tanimoto similarity: {similarity:.2}");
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
use chematic_fp::{EcfpConfig, ecfp};

let mol = chematic_smiles::parse("C[C@H](O)F").expect("chiral alcohol");
let config = EcfpConfig {
    radius: 3, // ECFP6
    use_chirality: true,
    ..Default::default()
};
let fp = ecfp(&mol, &config);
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

Saving, loading and scanning indexes on disk is the `snapshot` feature, which is
on by default and brings in `sha2` for the checksums. With
`default-features = false` the fingerprints and the in-memory indexes remain, and
`sha2` is no longer a dependency. In the `chematic` crate the same switch is the
default feature `fp-snapshot`.

`PreparedFingerprintIndex::write_snapshot` writes a version-bound, checksummed
stream of fingerprints in input order. `read_snapshot(reader, max_entries)`
validates the version, profile, checksum and trailing bytes, checks the entry
limit before allocation, and reconstructs popcounts without reparsing molecules.
The snapshot contains no molecules, names or external IDs. Keep the input-to-ID
mapping separately and publish files atomically. The checksum detects accidental
corruption; it does not authenticate a snapshot. The loaded index can be converted
to its population-sorted search layout as usual. This API is in-memory after
loading; it does not memory-map the snapshot.

### Searching a snapshot without loading the index

For a finite snapshot file, `snapshot_scan::scan_snapshot_file` scans and
verifies the stream without materializing all fingerprints. It keeps at most
`k` hits, ordered by score and original insertion index, and reports the number
of threshold matches before truncation. Supply independent `max_entries` and
`max_results` limits. The query bits must have been computed with the declared
profile; the scan cannot verify their provenance. This reads Rust's raw
`CHFPIDX1` snapshots, not the Python `CHPYIDX1` wrapper format.

```rust,no_run
use chematic_fp::{ecfp4, search::FpType, snapshot_scan::{scan_snapshot_file, SnapshotScanOptions}};
use std::path::Path;

let query = chematic_smiles::parse("CCO")?;
let fingerprint = ecfp4(&query);
let result = scan_snapshot_file(
    Path::new("index.chfp"), FpType::Ecfp4, &fingerprint,
    SnapshotScanOptions { threshold: 0.7, k: 10, max_entries: 1_000_000, max_results: 100 },
)?;
println!("{} matches, {} returned", result.matching_count, result.hits.len());
# Ok::<(), Box<dyn std::error::Error>>(())
```

The scan rereads and hashes the complete snapshot for every query, even for
`k = 0`. It is sequential I/O, not memory mapping or an authenticated format;
its performance for large or cold files has not been established. Keep files
stable during each scan and retain the external ID mapping separately.

`scan_snapshot_batch` and `scan_snapshot_batch_file` apply the same threshold
and `k` to several query fingerprints during one verified pass. They return
reports in query order and require explicit limits for both query count and
combined result slots. All reports are withheld if validation fails. Memory
scales with query count and requested hits, so these limits should be chosen for
the caller's environment.
