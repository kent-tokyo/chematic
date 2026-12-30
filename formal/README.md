# Formal verification (Lean 4, TLA+ and Kani)

Status: **experimental**. Nothing here is part of the Cargo workspace, a
required CI check or a shipped package, and the normal Rust build does not
depend on it.

| Project | What it covers |
| --- | --- |
| [kekule](kekule/README.md) | Kekulé assignment (graph part): checker and reference search |
| [graph](graph/README.md) | Graph edits and renumbering, MCS certificates and pruning bounds, SMARTS screens and matching, ring atoms |
| [fp](fp/README.md) | Tanimoto threshold and top-k search (pruning never drops a hit, ranking equals a full scan) and index delta replay |
| [sdf](sdf/README.md) | SDF record splitting and resumed `validate` runs |
| [geom](geom/README.md) | 3D geometry: RMSD pose invariance, DG bound smoothing, MMFF94 pair-term gradients, R/S and E/Z under rigid motions and mirror images, periodic neighbor search |

A separate experiment writes proofs in AnTT, the proof checker of Rattle, for
fingerprint bit vectors, similarity, SMILES ring labels and building molecular
graphs; see [rattle/README.md](rattle/README.md).

A trial with the model checker Kani verifies one Rust file directly, the
fingerprint bit vectors, within stated bounds; see
[kani/README.md](kani/README.md).

Models of multi-step procedures (publishing a release, the HTTP server's
connection slots) are written in TLA+ and model-checked; see
[tla/README.md](tla/README.md). The rest of this page is about the Lean
projects.

The public summary, with the full theorem list generated from
[`catalog.json`](catalog.json), is
[docs/reference/formal-verification.md](../docs/reference/formal-verification.md).

## What "proved" means here

Each theorem is about a **Lean reference model** of an algorithm, not about
the Rust code. The Rust implementation is then compared with that model:

| Level | Meaning |
| --- | --- |
| Proved | A Lean 4 theorem about the reference model, with no `sorry` and only Lean's standard axioms (`propext`, `Classical.choice`, `Quot.sound`). |
| Checked against the proof | The Rust output is judged by a proved Lean checker on generated and real inputs (each project's `run.sh`). |
| Differentially tested | The Rust output is compared with an independent reference implementation. |

The README's "How correctness is established" table uses the same three
levels. No Lean, TLA+ or AnTT entry claims that the Rust implementation itself
is proved; only the Kani trial checks Rust code, and only the one file.

## Theorem catalog

[`catalog.json`](catalog.json) lists every theorem the project READMEs cite,
one entry each:

| Field | Meaning |
| --- | --- |
| `id` | Stable identifier, `<area>.<name>` |
| `declaration`, `project`, `file` | Fully qualified Lean name and the file (relative to the project's `lean/`) that proves it |
| `role` | `main` for a headline result, `supporting` for a step towards one |
| `area`, `claim` | Which algorithm, and the statement in one English sentence |
| `level`, `model_only` | Always `proved` and `true`: a statement about the model, not the Rust code |
| `rust` | Rust sources whose behaviour the model describes |
| `evidence` | The script that checks Rust against the model |
| `comparator` | For `main` theorems: the frozen statement it must match (below) |

`python3 scripts/checks/check_formal_catalog.py` fails when a catalogued
theorem is missing from its file, when a project README cites a theorem that
is not catalogued, when a listed path does not exist, or when the Lean version
differs from a project's toolchain or workflow pin. The
`formal-audit.yml` workflow runs it on every pull request that touches
`formal/`.

## Frozen statements (comparator check)

A proof can go wrong by proving a weaker statement than the one advertised.
Each project therefore has a `lean/Challenges/` library, kept apart from the
proofs:

* `Challenges/Statements.lean` restates every `main` theorem as a `def … : Prop`,
  written out in full rather than taken from the proof file.
* `Challenges/Check.lean` assigns each proved theorem to its frozen statement.
  Lean accepts this only if the proved type is the frozen one (up to
  unfolding definitions), so weakening a theorem in the proof files, for
  example `↔` to `→` or an extra hypothesis, fails `lake build`.

Changing what a main theorem says therefore needs an edit to
`Statements.lean`, which a reviewer sees as such. `lake build` builds the
challenges by default, so every `run.sh` and formal workflow checks them.
The idea is from openai/math
[ComparatorChallenges](https://github.com/openai/math/tree/main/lean/ComparatorChallenges);
unlike the `comparator` tool, this check runs inside the same Lean build, so
definitions the statements use are shared with the proofs. The audit below
pins those definitions by hash.

## Audit: axioms, `sorry`, statement lock

`formal/audit.sh graph` (or `kekule`, `fp`, `geom`, `sdf`) builds the project and then, in Lean:

* checks every theorem in the project's modules, proofs and challenges
  alike, with `collectAxioms`: only `allowed_axioms` from the catalog may
  appear, so a `sorry` (`sorryAx`) or a new `axiom` fails;
* hashes the statement of every catalogued theorem together with every
  project definition, inductive type and constructor it mentions
  (transitively through definition bodies, never through proofs) and
  compares with `formal/<project>/statements.lock`.

Rewriting a proof changes no hash. Changing what a catalogued theorem says,
or a definition it depends on, does; the lock is then regenerated with
`AUDIT_UPDATE=1 formal/audit.sh <project>`, and the diff of the lock shows
which statements changed. Hashes use Lean's structural `Expr.hash` and are
tied to the pinned Lean version.

`formal/audit/mutate.sh` checks that the audit catches four mutants: a main
theorem weakened from `↔` to `→` (the comparator build fails), a supporting
theorem weakened the same way (lock mismatch), a theorem proved by `sorry`,
and a theorem using a new axiom. The `formal-audit.yml` workflow runs the
catalog check, both audits and the mutants (about two minutes).

The catalog follows the idea of
[formalization.yaml](https://github.com/openai/math/blob/main/lean/formalization.yaml)
(results mapped to declarations and files), in JSON so the check needs only
the Python standard library.
