# AnTT proofs (Rattle's proof checker) and differential tests

Status: **experimental**. Not part of the Cargo workspace, not a required CI
check, not shipped in any package.

[Rattle](https://github.com/anthropics/rattle) is a research preview: it is not
maintained, has known holes and is not security audited. Only its proof checker,
AnTT, is used here, at the commit in [`RATTLE_COMMIT`](RATTLE_COMMIT). The
Rattle compiler is not used, so **no theorem here is about the Rust code**.
They are about models in AnTT, and the Rust output is judged by those models.
See [`formal/README.md`](../README.md) for the levels.

## What is proved (about the model)

`antt/src/BitVec.antt` and `antt/src/Similarity.antt` model
`crates/chematic-fp/src/bitvec.rs`: a vector is its list of 64-bit words.

| ID | Statement |
| --- | --- |
| FP01 | After `set(i)`, bit `i` is set (for `i` inside the vector). |
| FP02 | `set(i)` leaves every other bit as it was. |
| FP03 | Setting a bit twice is the same as once. |
| FP04 | The word-wise popcount is the number of set bit positions. |
| FP05, FP06 | Word-wise AND and OR are intersection and union of the set bits. |
| FP07 | Tanimoto and Dice are fractions in `[0, 1]` with a nonzero denominator. |
| FP08 | Both are symmetric. |
| FP09 | A vector has similarity 1 with itself (the empty one too). |
| FP10 | The four-accumulator loop of `intersection_popcount` counts the same bits as `popcount(a & b)`. |

[`Statements.antt`](antt/src/Statements.antt) writes the theorems out again, so
that a weakened statement no longer type-checks.

Assumed: `u64::count_ones` counts set bits. Not modelled: floating point. The
harness checks in Rust that each f64 similarity has the bits of its exact
fraction, and that every `i / u` with `u <= 4096` lies in `[0, 1]` and equals
1 only when `i == u`.

`BitVec2048::fold` is not covered.

## What is tested (Rust against the models)

`harness/` writes random vectors and what `chematic-fp` computed for them as an
AnTT module; `Check.agree` recomputes each case with the models. `run.sh` checks
5 seeds of 200 cases (`BitVec2048` and `BitVecN` up to 256 bits), then
`mutate.py` puts seven wrong steps into `bitvec.rs`, each of which must be
caught.

## Running

x86-64 Linux. `setup.sh` builds AnTT once (about 15 minutes, 9 GiB of memory).

```sh
formal/rattle/setup.sh   # or set RATTLE_DIR to a Rattle checkout with AnTT built
formal/rattle/run.sh     # about 2 minutes; RATTLE_MUTANT=0 to skip the mutants
```
