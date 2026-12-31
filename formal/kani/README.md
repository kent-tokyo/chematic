# Kani proofs of the fingerprint bit vectors

Status: **experimental trial on one file**. Not part of the Cargo workspace,
not a required CI check, not shipped in any package.

[Kani](https://github.com/model-checking/kani) is a bounded model checker for
Rust. Unlike the other projects in [`formal/`](../README.md), which prove
theorems about models, it checks the Rust code itself, as the compiler reads it: here
`crates/chematic-fp/src/bitvec.rs`, which `src/lib.rs` compiles unchanged.
Within the bounds below, a passing proof covers **every** input, not a sample.
It also shows that these calls cannot panic, overflow or index out of bounds,
apart from the documented panics.

## What is verified

`BitVec2048`, for all 2^2048 values of each vector and every index:

| Proof | Statement |
| --- | --- |
| `new_is_all_zero` | A new vector has no bit set. |
| `set_changes_only_its_bit` | `set(i)` sets bit `i` and leaves every other bit as it was. |
| `set_rejects_…`, `get_rejects_every_index_out_of_range` | Every index of 2048 or more panics. |
| `and_or_are_bitwise` | `and` and `or` are the bitwise operations, for all pairs. |
| `count_ones_counts_set_bits`, `popcount_adds_every_word_once` | `popcount` is the number of set bits (the two are combined by hand). |
| `popcount_at_most_2048` | `popcount` never exceeds 2048. |
| `intersection_popcount_counts_the_and` | The four-accumulator loop equals `and(..).popcount()`, for all pairs. |
| `fold_1024_…`, `fold_512_…`, `fold_256_is_xor_of_parts` | Each folded bit is the XOR of the bits it stands for; the rest are zero. |
| `fold_rejects_every_other_width` | Every other target width panics. |
| `parity_fold_128_is_xor_of_parts` | The same for the 128-bit parity fold used by the search. |
| `bytes_keep_bit_positions` | `to_le_bytes` keeps every bit at bit `n % 8` of byte `n / 8`. |
| `conversions_keep_every_bit` | Conversion to `BitVecN` and back keeps every bit. |

`BitVecN`, **only for the listed widths**:

| Proof | Statement |
| --- | --- |
| `n_width_1`, `_7`, `_63`, `_64`, `_65`, `_100` | For any contents of that width, `set`, `get`, `popcount` and `to_le_bytes` agree with a plain array of booleans. |
| `n_set_rejects_…`, `n_get_rejects_every_index_out_of_range` | At width 130, every index of 130 or more panics. |

## What is not verified

- **Tanimoto and Dice.** Floating-point division was too slow for the solvers
  tried (no answer in 80 to 90 seconds each), so no proof is claimed. The
  [AnTT project](../rattle/README.md) covers them with a model and a test.
- `BitVecN` at any other width, including 2048 apart from the conversions.
- Any other file, including the fingerprint generators and the search.
- 32-bit targets such as WebAssembly: Kani checks the 64-bit Linux build.
- The compiler, the machine code, and Kani, CBMC and the solvers themselves,
  which are trusted.

## Planted bugs

`mutate.py` puts one of 13 bugs into a copy of `bitvec.rs` and requires the
matching proof to fail. The source tree is not edited.

## Running

```sh
cargo install --locked kani-verifier --version "$(cat formal/kani/KANI_VERSION)"
cargo kani setup          # downloads Kani's own Rust toolchain
pip install z3-solver     # one proof needs the z3 binary on PATH
formal/kani/run.sh        # about 2 minutes on 4 cores; KANI_MUTANT=0 skips the planted bugs
```

Kani 0.69.0 brings its own Rust 1.102 beta. chematic's minimum Rust version
and normal build are not affected.
