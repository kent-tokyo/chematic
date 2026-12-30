# AnTT proofs (Rattle's proof checker) and differential tests

Status: **experimental**. Not part of the Cargo workspace, not a required CI
check, not shipped in any package.

[Rattle](https://github.com/anthropics/rattle) is a research preview that its
authors do not maintain. [rattlelang/rattle](https://github.com/rattlelang/rattle)
is an independent fork that fixes faults in it. Only the proof checker, AnTT, is
used here, built from the fork at the commit in [`RATTLE_COMMIT`](RATTLE_COMMIT);
see [How far to trust the checker](#how-far-to-trust-the-checker). The Rattle
compiler is not used, so **no theorem here is about the Rust code**.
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

`antt/src/OpenRings.antt` models
`crates/chematic-smiles/src/parser/open_rings.rs`: the open ring labels of one
parse, as a table of 100 slots with a count, plus a map for larger labels. The
theorems start from a well-formed state (`WF`: 100 slots, the count equal to the
occupied slots, map keys distinct and at least 100).

| ID | Statement |
| --- | --- |
| SM01, SM07 | After `insert(k, v)`, label `k` holds `v` and every other label is unchanged (labels below and above 100). |
| SM02 | After `remove(k)`, label `k` is closed and every other label is unchanged. |
| SM-inv | The empty state is well formed, and `insert` and `remove` keep it so. |
| SM04 | `len` grows by one when `insert` opens a closed label (not when it reopens one), and drops by one when `remove` closes an open one. |
| SM05 | `min_label` returns an open label, and no open label is below it. |
| SM08 | `min_label` returns nothing only when no label is open. |

SM03 and SM06 of the plan are covered by these: closing a label is SM02, and
the label staying reusable follows from SM01 after SM02.

`antt/src/Graph.antt` models `MoleculeBuilder::add_atom` and `add_bond`
(`crates/chematic-core/src/molecule/builder.rs`): the atom count, the bond list
and one adjacency row per atom. `Inv` holds for the empty graph and is kept by
both calls, so it holds after any sequence of them.

| ID | Statement |
| --- | --- |
| G01 | Each adjacency row is exactly the bonds of that atom, in bond order. |
| G02 | Every bond joins two different existing atoms. |
| G03 | No atom lists a neighbour twice. |
| G04 | The degrees add up to twice the number of bonds. |
| G05 | A refused `add_bond` (invalid index, self bond, duplicate) changes nothing. |

Removing atoms and bonds and renumbering are not modelled here; the Lean project
in [`formal/graph`](../graph/README.md) covers their side tables. Atom data, bond
order and the other side tables are not modelled.

## What is tested (Rust against the models)

`harness/` writes random vectors, random `insert`/`remove` sequences, random
molecules built by `add_atom`/`add_bond` (including refused calls), and what the
Rust code returned for them as an AnTT module; `Check.agree`,
`Check.agree_rings` and `Check.agree_graph` recompute each case with the models. The harness compiles
`open_rings.rs` itself (it is private to the parser) and also checks that the
parser accepts and rejects a few ring-closure strings. `run.sh` checks 5 seeds
of 200 cases (`BitVec2048` and `BitVecN` up to 256 bits), then `mutate.py` puts
eighteen wrong steps into `bitvec.rs`, `open_rings.rs`, `builder.rs` and
`adjacency.rs`, each of which must be caught.

Not covered: the parser around `OpenRings` (matching bond symbols, ring-closure
order, errors), and `u32` overflow (labels are natural numbers in the model).

## How far to trust the checker

AnTT is new, and faults that let it accept a false statement have been found
and are listed in its
[soundness record](https://github.com/rattlelang/rattle/blob/4bed969d2885e2b49e3a6c574a9b2766eb4ce058/antt/docs/soundness-record.md).
Until 2026-12-30 the proofs here were checked only with the original commit
`3237c149`, which has faults that the fork has fixed since. On 2026-12-30 they
were checked with both builds:

| | `3237c149` (original) | `4bed969d` (fork) |
| --- | --- | --- |
| `antt check`: 195 declarations | all accepted | all accepted |
| `antt-core`, second kernel | passed, no axioms | passed, no axioms |
| The 27 theorems, as `antt-core` prints them | the same text and content hashes | the same text and content hashes |
| Differential test: 5 seeds of 200 cases | all agree | all agree |
| A text that misuses a fixed fault (row E172: one operator brought in with two precedences) | accepted | refused |

So the fixed faults did not affect these proofs. The kernels and the standard
library are the same files in both commits; the fixes are in the code that reads
source text and keeps the cache.

What `run.sh` does about the faults that are still open:

- Most of them need an axiom that the project accepts. This project accepts
  none. `run.sh` first makes sure that `antt check` and `antt-core` each refuse
  a proof of `0 ≡ 1` that rests on an axiom.
- Others come from stale or mixed cache files. The cache folder is emptied
  before each check of the proofs.
- `antt-core` checks every finished term again with a second kernel, without
  the elaborator. That kernel's authors state a Lean theorem that it accepts no
  proof of a contradiction, but the proof is not published, and the kernel was
  ported from the first one, so this is a second check and not an independent
  one.

What is left on trust: both kernels where that theorem is silent, the native
code for natural numbers (`nat`), and that AnTT reads each statement as it is
written. A wrong reading is the most common kind of open fault. `run.sh` leaves
the statements as `antt-core` prints them in
`target/formal-rattle/statements.txt`, to compare with
[`Statements.antt`](antt/src/Statements.antt) by eye.

## Running

x86-64 Linux. `setup.sh` builds AnTT once (about 15 minutes, 9 GiB of memory).

```sh
formal/rattle/setup.sh   # or set RATTLE_DIR to a Rattle checkout with AnTT built
formal/rattle/run.sh     # about 2 minutes once AnTT is built; RATTLE_MUTANT=0 to skip the mutants
```
