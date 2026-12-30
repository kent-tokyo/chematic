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
single or aromatic, isotopes enforced, stereo enforced unless
`use_chirality=False`). Asking for an explanation does not change ordinary
matching or its speed: the explainer is separate code that only runs when
called.

## Python

```python
report = mol.explain_substructure(
    smarts, use_chirality=True,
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

## Comparing a SMARTS rewrite

`compare_smarts_rewrite` answers "which molecules does my edited SMARTS
pick up or drop?". It runs the old and the new query over a set of
molecules (the matching of `has_substructure`), counts the molecules both,
neither, only the new (*gained*) and only the old (*lost*) query match, and
explains the smallest gained and lost molecules (fewest heavy atoms; ties
go to the earlier molecule) with `explain_substructure`: for a lost molecule
the new query's report says why the new query misses it.

```python
mols = [chematic.from_smiles(s) for s in ["CCO", "Oc1ccccc1", "CC(=O)O", "CC(C)=O"]]
report = chematic.compare_smarts_rewrite("[OX2H]", "[OX2H][CX4]", mols)
report.lost                                  # [1, 2]  phenol, acetic acid
report.lost_examples[0]["index"]             # 2  (acetic acid, 4 heavy atoms)
print(report.lost_examples[0]["new"].summary)
```

| Molecule | `[OX2H]` | `[OX2H][CX4]` |
| --- | --- | --- |
| ethanol | match | match |
| phenol | match | no match |
| acetic acid | match | no match |
| acetone | no match | no match |

When nothing changes, the report says so together with the number of
molecules compared ("Same result on all 4 molecules"); it claims nothing
beyond those molecules. `examples=N` explains the N smallest molecules per
direction; `use_chirality` and the explanation limits are those of
`explain_substructure`.

Command line (SMILES with an optional title per line, or SDF; plain or
gzip). Exit status `0` when the queries agree on every molecule, `1` when
some molecule is gained or lost, `2` for an argument error and `3` for an
I/O error. Records that do not parse are skipped and counted:

```console
$ chematic smarts-diff '[OX2H]' '[OX2H][CX4]' library.smi
[OX2H] -> [OX2H][CX4] on 4 molecules
Newly matched: 0. No longer matched: 2. Matched by both: 1. By neither: 1.
No longer matched: molecule 2 (4 heavy atoms). Why the new query misses it:
  No match for [OX2H][CX4].
  ...
molecule 2: acetic acid
```

`--json` prints the report as JSON (with `input`, `unreadable` and the
titles of the example records); `--examples N` and `--use-chirality` as in
Python. WASM: `compare_smarts_rewrite_json(oldSmarts, newSmarts,
smilesLines, configJson)` takes the molecules as SMILES lines and the
options of `explain_substructure_json` plus `examples` (at most 16).

## When the input does not give the stereo

`Mol.stereo_determination(smarts)` answers "does this chiral query match a
molecule whose stereo is (partly) missing?". The molecule stands for
several stereoisomers. They are enumerated as RDKit's
`EnumerateStereoisomers(onlyUnassigned=True, unique=True,
tryEmbedding=False)` does (`Mol.rdkit_stereoisomers`), and the query is
matched against each with `use_chirality=True`:

| `determination` | Meaning |
| --- | --- |
| `all_match` | every stereoisomer matches: the missing stereo does not matter |
| `none_match` | no stereoisomer matches: the missing stereo does not matter |
| `some_match` | the answer depends on the missing stereo |
| `undetermined` | not every isomer was checked (more than `max_isomers`, default 1024, or a molecule the enumeration does not model); `reason` says which |

For `some_match` the report gives one matching and one non-matching
isomer (RDKit SMILES), the `explain_substructure` report for the
non-matching one, and `deciding_atoms`: the input atoms where that report
puts the blocking stereo condition. Those are the centres to look up in the
source data.

```python
report = chematic.from_smiles("CC(O)C(=O)O").stereo_determination("C[C@H](O)C(=O)O")
report.determination     # "some_match"
report.deciding_atoms    # [1]
print(report.summary)
```

```text
1 of 2 stereoisomers match C[C@H](O)C(=O)O: the result depends on the missing stereo.
Matches: C[C@H](O)C(=O)O
Does not match: C[C@@H](O)C(=O)O
Stereo to check in the input: atom 1
```

Command line: `chematic stereo-determination SMARTS FILE` (SMILES or SDF,
plain or gzip) prints one line per record (`index`, `title`,
`determination`, `matching/isomers`, the atoms to check or the reason), or
one JSON document per record with `--json`. A count of each result goes to
stderr. Rust: `chematic_chem::smarts_stereo::stereo_determination`.

Checked against RDKit 2026.09.3, using
`scripts/validation/stereo_determination_vs_rdkit.py`, on the stereo
molecules of the 10,000-molecule rdkit-js corpus (4,093 cases):

- Each molecule is checked against its own stereo SMARTS, with all of its
  stereo removed and with only its first centre kept.
- The molecule with only its first centre kept is also checked against a
  query that holds only that centre, together with its mirror image at
  that centre.

The determination, the number of matching isomers and the number of
isomers agreed on every case.
