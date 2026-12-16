# Kekulé assignment: Lean 4 specification and differential test (pilot)

Status: **experimental pilot**. Not part of the workspace, not a required CI
check, not shipped in any package. It exists to measure whether a Lean 4
specification pays for itself on one chematic kernel before doing more.

## What is here

| Path | What |
| --- | --- |
| `lean/Kekule/Spec.lean` | The specification `IsKekule E S D` (double bonds are aromatic bonds, no atom gets two, every must-match atom gets one) and an executable checker, with `checkKekule_iff`: the checker decides exactly the specification. |
| `lean/Kekule/Search.lean` | A deliberately simple backtracking reference `search`, with `search_sound`, `search_complete` and `search_none_iff`: it returns `none` **iff** no Kekulé assignment exists. |
| `lean/Kekule/RoundTrip.lean` | The aromatize → kekulize round trip as a bond assignment: `checkRoundTrip` and `roundTrip_sound` (valence preserved at every atom, and the new aromatic double bonds are a Kekulé assignment covering exactly the atoms that had one). |
| `lean/Main.lean` | `kekule-check`: reads cases on stdin and judges each Rust result; `kekule-check roundtrip` judges round trips. |
| `lean/Challenges/` | Frozen statements of the main theorems and the check that the proofs match them (see [formal/README.md](../README.md)). |
| `harness/` | Standalone Rust binary (own `[workspace]`) that runs `kekulize` / `kekulize_with` and exports inputs and results. |
| `run.sh` | Builds both and runs random graphs plus the repository's SMILES corpora. |
| `mutate-roundtrip.sh` | Plants two wrong must-match rules in `kekulization.rs` (restored on exit) and requires the round-trip check to fail. |

All theorems are proved with no `sorry`; `#print axioms` reports only Lean's
standard `propext`, `Classical.choice`, `Quot.sound`. No Mathlib dependency.

## What is and is not covered

The model covers the **graph part** of `chematic-core/src/kekulization.rs`:
given the aromatic bonds and the must-match set, is the Rust answer a valid
Kekulé assignment, and does Rust return `Err` only when none exists? This
checks the augmenting-path passes, the two-order retry and the Edmonds blossom
fallback together.

It does **not** model the chemistry: which atoms must be matched
(`atom_must_be_matched`) and the ring-fusion / bridgehead N/P exclusion
heuristics are RDKit-parity rules with no independent mathematical
specification. The harness exports the must-set Rust computed and a superset of
the atoms those heuristics may drop; results that use them are reported as
`pass_relaxed` (no full assignment existed) or `heuristic_deviation` (a full
assignment existed but Rust used the relaxed one). Neither fails the run.

Verdicts that fail the run: `INVALID_OUTPUT` (Rust returned something that
breaks the specification), `COMPLETENESS_BUG` (Rust returned `Err` although
Lean found an assignment), `BAD_INPUT`.

## Running

```sh
formal/kekule/run.sh                 # needs lake (elan) and cargo
KEKULE_RANDOM_CASES=50000 formal/kekule/run.sh   # quicker
```

## Pilot results (2026-11-28, Lean 4.29.1)

* 2.2 M random graphs (G(n,p) and fused-ring systems with chords, arbitrary
  must-sets) and about 33 k molecules from 7 repository corpora plus the
  `fuzz/corpus/smiles` seeds: **no `INVALID_OUTPUT` and no
  `COMPLETENESS_BUG`**. Kekulé-form inputs were aromatized first, so the
  aromatize -> kekulize round trip never failed either.
* `heuristic_deviation` appears for one molecule (in two corpora),
  `O=C1N2N(C(=O)C3=C1C=CC=C3)C(=O)C4=CC=CC=C4C2=O`: after aromatization a
  full assignment would need an N=N double bond, and the ring-fusion N
  heuristic keeps the input's N-N single bond instead. Chemically that is the
  better answer; the spec flags it only because the must-set says otherwise.
* Mutation check: disabling the blossom fallback is caught immediately (17
  completeness bugs per 200 k random cases). Two other mutants (dropping the
  reverse-order retry, dropping one blossom path-marking call) were not
  detected, because the blossom pass masks them; they are equivalent at the
  output level on these inputs.
* Side finding: the SMILES parser accepts a ring closure from an atom to
  itself (`C11`, `c11`, `n11n11`) and builds a self-loop bond; `kekulize`'s
  N/P exclusion then counts the loop twice. Found via a
  `heuristic_deviation` on a fuzz seed. Fixed in #1323: the parser now
  rejects such ring closures.
* Upgrading Lean 4.25.0 -> 4.29.1 needed no proof changes; only two
  deprecated `String.trim` calls in `Main.lean`.

## Round trip: valence-preserving bond assignment (2026-12-16)

The checks above take the must-match set from Rust. The round trip judges
the chemistry too, without a model of it: a molecule in Kekulé form
(`before`; aromatic SMILES are kekulized first) is aromatized
(`chematic_perception::aromatize`) and kekulized again (`after`). For each
bond the harness exports its order before, whether perception marked it
aromatic, and its order after; for each atom its hydrogen count and charge
before and after.

`RoundTrip.checkRoundTrip` requires: non-aromatic bonds keep their order,
aromatic bonds were and are single or double, hydrogens and charges are
unchanged, every atom's bond-order sum is unchanged, and before no atom had
two aromatic double bonds. `roundTrip_sound` proves that a passing round
trip changes only aromatic bonds, keeps every valence, and that its
aromatic double bonds are a Kekulé assignment (`IsKekule`) of the aromatic
bonds covering **exactly** the atoms that had an aromatic double bond
before: aromaticity perception plus kekulization only move double bonds
around rings. Which rings are aromatic (Hückel rules) is **not** modelled;
a ring Rust leaves non-aromatic is simply unchanged.

Verdicts that fail the run: `INVALID_ROUNDTRIP` (with the atoms and bonds
that broke the check), `ROUNDTRIP_ERR` (Rust could not kekulize what it had
just aromatized, although the input is a Kekulé structure of it),
`BAD_INPUT`. `ERR_INVALID_VALENCE` (the same failure on an input that
already breaks `validate_valence`, e.g. a carbon with five bonds in
`stress-v1.smi`) is counted but does not fail.

Results: 32,412 molecules from the 7 corpora (417,914 aromatic bonds) and
16,848 random fused all-carbon systems (2 seeds × 50,000 graphs; the rest
are not perceived aromatic): **0 failures**; 2 stress-corpus inputs with
`C(=[H])` hit `ERR_INVALID_VALENCE`. `mutate-roundtrip.sh` makes the
exocyclic-double-bond atom of 2-pyridone, and then the N of N-substituted
pyrroles, take a ring double bond; the plain `kekule-check` cannot see
either (it takes the must set as input), the round trip catches both
(39 and 34 failing ChEMBL molecules). Adds about 45 s plus two incremental
rebuilds of `chematic-core`.
