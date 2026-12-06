# Conjugated-bond audit for the hybridization changes

The [hybridization change](2026-12-06-hybridization-stereo.md) also changes
conjugated-bond classification, used by charge and UFF code. A Rust debug
program calls `rdkit_bond_is_conjugated` on chematic's RDKit-compatible parsed
view; the Python driver compares each bond to RDKit 2026.09.3 after
canonicalizing the same SMILES. Runs used macOS arm64, CPython 3.12.13, Rust
1.100.0, and source commits `9a09e9e60ac3d2802cebed3b4641fa59d04dceee`
(before) and `906a444b483886ca62de7237c519d0b153d4bd4e` (after). The RDKit
wheel and corpus hashes are in the linked record. These are development
builds and exposed corpora, not a release-package or holdout test.

The driver checks atomic numbers in index order and undirected bond endpoints;
it does not verify bond order, aromaticity or dative direction. A molecule is
counted as different if any corresponding bond has a different conjugation
flag. On the stress corpus, 4,056 molecules had matching atoms and endpoints;
14 initial RDKit parses, one canonicalized RDKit parse, and one chematic
perception were rejected. Before, 11 inputs differed; after, two differed, nine
were resolved and none was newly different. The two are duplicate occurrences
of the same ruthenium complex. On the 10k corpus, all 10,000 inputs matched
afterward; no before run of that corpus is reported here.

The complex has two bonds between aromatic rings that RDKit marks conjugated
and this source does not. A source-side diagnostic found that chematic's core
Kekulé calculation fails on the RDKit-compatible view. At the two carbons of
one affected bond, the fallback reports valence 3 and one radical electron;
RDKit reports valence 4 and zero radicals. The fallback therefore merits
investigation, including charges, aromatic heteroatoms and partially
kekulizable inputs. This observation does not prove a general cause for all
conjugation errors and no production fix for this complex is included here.

[Source and per-case results](../2026-12-06-conjugation-audit/compare.py) are
retained. To build the probe from a checkout of the desired revision, make the
`benchmarks/2026-12-06-conjugation-audit` directory available in that checkout
and run from its root:

```sh
cargo build --locked --manifest-path benchmarks/2026-12-06-conjugation-audit/Cargo.toml
python benchmarks/2026-12-06-conjugation-audit/compare.py \
  validation/cosmolkit_comparison/corpora/stress-v1.smi /tmp/conjugation.json \
  benchmarks/2026-12-06-conjugation-audit/target/debug/chematic-conjugation-audit
```

Use RDKit 2026.09.3 for the Python step. The candidate stress run repeated
byte-for-byte using this saved driver and independently rebuilt probe. The
first two exclusions and an atom-index/perception failure differ from the
hybridization harness's exclusion labels; their comparison denominators
happen to be equal.
