# Explaining SMARTS mismatches

`explain_substructure` answers "why does this SMARTS not match this
molecule?". It runs the ordinary substructure search first; on a miss it
reports which query conditions block the match, what the molecule has
there instead, and a query that does match.

```python
import chematic

report = chematic.from_smiles("c1ccccc1").explain_substructure("[C]")
report.status        # "explained"
print(report.summary)
```

```text
No match for [C].
Query atom 0 [C] matches no target atom:
  - requires element C: 6 target atoms have it.
  - requires aliphatic (non-aromatic): no target atom has it; the 6 atoms meeting the other conditions are: aromatic x6.

Cause 1: the query matches once this condition is dropped: aliphatic (non-aromatic) on query atom 0.
  query atom 0 -> target atom 0: aromatic
  Relaxed query: [#6]
  Embedding (query atom order): 0
  Matching alternative: [c]
  Matched target atoms: 0, 1, 2, 3, 4, 5
```

## How it works

1. Each query atom and bond expression is split into its top-level AND
   terms. `[CH3+]` is four terms: element C, aliphatic, H3, charge +1.
   Each term is a *condition* with a kind: `element`, `aromaticity`,
   `bond_order`, `hydrogen_count`, `charge`, `stereo` (tetrahedral `@`/`@@`
   and `/` `\` bonds), `ring` (`R`, `r`, `k`, `x`, ring bonds), `isotope`,
   `connectivity` (`D`, `X`, `d`), `valence`, `hybridization`,
   `hetero_neighbors` (`z`, `Z`), `recursive` (`$(...)`) or `mixed`.
2. A query atom that no target atom satisfies on its own is listed under
   `atom_diagnostics`, with, for each term, how many target atoms satisfy
   it and the values of the atoms that satisfy every other term.
3. Conditions are dropped one at a time, then two, then three
   (`max_relaxed_conditions`), and each relaxed query is searched again.
   The smallest relaxations that match are the *causes*. When some query
   atom matches nothing on its own, only relaxations that touch it are
   tried. If none matches, all terms of those atoms and their bonds are
   dropped together as a last step.
4. For each cause, every dropped condition is replaced by the value the
   molecule has at the matched atom or bond, and that query is searched
   again; it is reported as `alternative_smarts` only if it matches.
5. A dropped recursive SMARTS is explained again, rooted at the target
   atom, under `nested`.

Every `relaxed_smarts` and `alternative_smarts` in a report was written,
parsed again and searched again before it is shown. A query that cannot be
confirmed that way is reported as `null`.

## Status

| Status | Meaning |
|---|---|
| `matched` | The query matches as written; `matches` lists embeddings. |
| `explained` | At least one relaxation matches; see `causes`. |
| `unexplained` | No relaxation of up to `max_relaxed_conditions` terms matches (for example the query has more atoms than the molecule). |
| `unsupported` | The query cannot be explained (empty query, or the CLI's `--rdkit-parity` mode, which this explainer does not model). |
| `limit_exceeded` | `max_attempts` searches were run, or one search used its whole `visit_budget`, before a cause was found; `limit` is `attempts` or `visit_budget`. |

`limit` can also be set on an `explained` report when the search for
further causes was cut off.

## Matching semantics

The explanation uses the same matcher as `Mol.has_substructure` and
`Mol.find_matches` (perceived aromaticity of the target, implicit bond =
single or aromatic, isotopes enforced, chirality only with
`use_chirality=True`). Asking for an explanation does not change ordinary
matching or its speed: the explainer is separate code that only runs when
called.

## Python

```python
report = mol.explain_substructure(
    smarts, use_chirality=False,
    max_relaxed_conditions=3, max_attempts=4096, visit_budget=1_000_000,
)
report.status, report.summary, report.causes, report.limit
report.failed_atoms, report.failed_bonds    # where the first cause failed
report.to_dict(), report.to_json()

svg = mol.explain_substructure_svg(smarts)  # failed atoms/bonds red, rest of the match green
```

## Command line

```bash
chematic substructure 'c1ccccc1' '[C]' --explain
```

The usual `substructure` JSON gains an `explanation` object (the same
document as `report.to_json()`).

## JavaScript (WASM)

```js
const mol = chematic.parse_smiles("c1ccccc1");
const report = JSON.parse(chematic.explain_substructure_json("[C]", mol, "{}"));
const svg = chematic.explain_substructure_svg("[C]", mol, "{}");
```

The config takes `useChirality`, `useIsotopes`, `maxRelaxedConditions`,
`maxAttempts` (at most 4096) and `visitBudget` (at most 1,000,000 per
search).

## Rust

```rust
use chematic_smarts::{explain_smarts, ExplainConfig};

let mol = chematic_smiles::parse("c1ccccc1")?;
let report = explain_smarts("[C]", &mol, &ExplainConfig::default())?;
println!("{}", report.summary());
```

`explain_substructure` matches the molecule exactly as given (the
`find_matches_with_config` semantics); `explain_substructure_perceived` and
`explain_smarts` use the perceived aromaticity of the bindings.
`chematic_smarts::query_to_smarts` writes any parsed query back as SMARTS.

## Tests

`crates/chematic-smarts/tests/data/explain_fixtures.tsv` holds 319 fixed
cases (expected status and cause kind). The test checks that the status
agrees with the ordinary matcher, that every printed relaxed and
alternative SMARTS re-parses and matches, and that the JSON parses.
