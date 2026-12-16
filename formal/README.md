# Formal verification (Lean 4)

Status: **experimental**. Nothing here is part of the Cargo workspace, a
required CI check or a shipped package, and the normal Rust build does not
depend on it.

| Project | What it covers |
| --- | --- |
| [kekule](kekule/README.md) | Kekulé assignment (graph part): checker and reference search |
| [graph](graph/README.md) | Graph edits and renumbering, MCS certificates and pruning bounds, SMARTS screens and matching, ring atoms |

## What "proved" means here

Each theorem is about a **Lean reference model** of an algorithm, not about
the Rust code. The Rust implementation is then compared with that model:

| Level | Meaning |
| --- | --- |
| Proved | A Lean 4 theorem about the reference model, with no `sorry` and only Lean's standard axioms (`propext`, `Classical.choice`, `Quot.sound`). |
| Checked against the proof | The Rust output is judged by a proved Lean checker on generated and real inputs (each project's `run.sh`). |
| Differentially tested | The Rust output is compared with an independent reference implementation. |

The README's "How correctness is established" table uses the same three
levels. No entry in this directory claims that the Rust implementation itself
is proved.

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

`python3 scripts/checks/check_formal_catalog.py` fails when a catalogued
theorem is missing from its file, when a project README cites a theorem that
is not catalogued, when a listed path does not exist, or when the Lean version
differs from a project's toolchain or workflow pin. The
`formal-audit.yml` workflow runs it on every pull request that touches
`formal/`.

The catalog follows the idea of
[formalization.yaml](https://github.com/openai/math/blob/main/lean/formalization.yaml)
(results mapped to declarations and files), in JSON so the check needs only
the Python standard library.
