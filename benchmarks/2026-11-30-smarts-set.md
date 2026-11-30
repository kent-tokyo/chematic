# SmartsSet: many SMARTS against many molecules (2026-11-30)

`chematic_smarts::SmartsSet` / `chematic.SmartsSet` compile a pattern set
once and report which patterns occur in each incoming molecule. This record
measures it against per-pair matching and RDKit on one cloud host.

## Setup

- Host: Linux x86-64 cloud container, 4 vCPU (Intel Xeon @ 2.10GHz).
  Timings vary 15-30% between days on this host; compare rows within this
  record only.
- chematic: this branch on top of main `9d9a8ae0` (1.2.9 + unreleased),
  `cargo build --release`, Python wheel from `maturin develop --release`.
- RDKit 2026.09.2 (PyPI), `Chem.MolFromSmarts` + `HasSubstructMatch`.
- Workloads (data files are not committed; SHA-256 of the exact inputs):
  - **Reaction templates**: 50,000 reactant-side reaction-template SMARTS
    (every one carries `&D`/`&H` labels) and 1,000 reactant SMILES, sampled
    from USPTO grant reactions in the Open Reaction Database. 50,000,000
    pairs. `smarts.txt` `a2d19e1c…f6899649bde`, `reactants.smi`
    `bc4e7382…3d32cfe54`.
  - **Alerts**: the 602 PAINS/Brenk SMARTS of `chematic_chem::alerts` plus 18
    extra ring/recursive patterns (`4e0d0671…f9967b`) against the first
    3,000 rows of `validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi`.

## Results

Reaction templates, 50M pairs:

| method | threads | time | matching pairs |
|---|---:|---:|---:|
| RDKit `HasSubstructMatch` loop (Python) | 1 process | ~209 s (100-molecule slice x 10: 20.9 s) | — |
| RDKit `HasSubstructMatch` loop (Python) | 4 processes | 77.2 s | 27,723 |
| chematic `has_match_with_config` per pair (Rust) | 1 | 91.3 s | 27,723 |
| chematic `has_match_with_config` per pair (Rust) | 4 | 20.7 s | 27,723 |
| **`SmartsSet::matching_indices`** (Rust) | 1 | **0.67 s** | 27,723 |
| **`chematic.SmartsSet.get_matches_many`** (Python) | 1 | **0.69 s** | 27,723 |
| **`chematic.SmartsSet.get_matches_many`** (Python) | 4 | **0.16 s** | 27,723 |

Compiling the 50,000 patterns takes 0.5-0.7 s (once). The screens leave
176,824 of the 50M pairs to search. Every chematic row returns the same
27,723 pairs as RDKit (0 missing, 0 extra); the pair digest (SHA-256 over
little-endian `(molecule u32, pattern u32)`, molecule-major) is
`72f6936d8ee5f05b373f67d8d0b9fac4a8397c3d703c047c227485dabdf7310b` for both.

Alerts, 602 x 3,000: per-pair 1.30 s, `SmartsSet` 0.24 s (1 thread), same
32,727 pairs.

## Where the speed comes from

1. **Per-pattern work is done once.** Per-pair matching rebuilt each
   pattern's search plan and element screen on every call; on this workload
   that was most of the time. The set keeps one plan per pattern.
2. **Per-molecule work is shared.** Atom label properties, lazily derived
   rings, hybridization and cycle flags are computed once per molecule.
3. **Exact screens.** Each pattern's top-level atom conjunctions give labels
   (element, aromaticity, total H, degree, charge). A pattern needs, with
   multiplicity, those atom labels, its labelled bonds (with bond class) and
   its two-bond paths over element+aromaticity labels; a molecule lacking
   any of them cannot contain it, because an embedding is injective on atoms
   and therefore on bonds and paths. Patterns are indexed under their
   requirement fewest patterns share, with a 512-bit signature check before
   the exact counts. The screens only remove pairs that cannot match, so
   they never change a result.
4. **Label-decided atoms.** When an atom query is exactly its label, the
   search tests `props & mask == value` instead of evaluating the query tree.

## Reproduce

```bash
cargo run --release -p chematic-smarts --example smarts_set_bench -- \
  smarts.txt reactants.smi --threads 1 --set --ref rdkit_pairs.bin
python scripts/benchmarks/bench_smarts_set.py smarts.txt reactants.smi \
  --threads 1 4 --rdkit --rdkit-processes 4
```

`smarts_set_bench` without `--set` runs the per-pair baseline; `--out`
writes the pair file. `bench_smarts_set.py --rdkit` computes the RDKit
reference (and `--reference` compares with a saved pair file).
