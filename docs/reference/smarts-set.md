# SmartsSet: many patterns, many molecules

`SmartsSet` answers "which of these SMARTS occur in this molecule?" for a
fixed pattern set and a stream of molecules: reaction-template
applicability, structural alerts, functional-group tagging. Patterns are
compiled once; each molecule is then matched against all of them.

The answer for each pattern is exactly the per-pattern existence check:
Rust `has_match_with_config(pattern, mol, set.config())`, Python
`mol.has_substructure(pattern)` (perceived aromaticity, like RDKit
`HasSubstructMatch`). Only the work differs.

## Python

```python
import chematic

templates = chematic.SmartsSet(["[C&H2&D2&+0]-[O&H1&D1&+0]", "C(=O)[OH]", "c1ccccc1"])
mol = chematic.from_smiles("OCc1ccccc1C(=O)O")
templates.get_matches(mol)            # [0, 1, 2]
templates.has_match(mol)              # True
templates.screen(mol)                 # patterns left after the exact screens

# Many molecules, GIL released, rayon threads (None = all cores):
templates.get_matches_many(mols, n_threads=4)          # list[list[int]]
templates.get_matches_smiles(smiles, n_threads=4)      # None for bad SMILES
```

`SmartsSet(patterns, use_chirality=True, use_isotopes=True)` raises
`ValueError` naming the first pattern that does not parse. `use_chirality=False`
ignores `@` and `/` in the patterns, like RDKit's default.

## Rust

```rust
use chematic_smarts::SmartsSet;

let set = SmartsSet::from_smarts(["[OX2H]", "C(=O)[OH]", "c1ccccc1"])?;
let mol = chematic_smiles::parse("CC(=O)Oc1ccccc1C(=O)O")?;
assert_eq!(set.matching_indices(&mol), vec![0, 1, 2]);
```

`SmartsSet` is `Send + Sync`; share one set across threads. Also:
`with_config(MatchConfig)`, `any_match`, `for_each_match`,
`matching_indices_with_stats` (how many patterns were searched),
`candidates` (screen only). Rust matches the molecule as given; wrap the
call in `chematic_smarts::with_perceived_target` for the bindings'
perceived-aromaticity semantics.

## How it is fast without changing results

- Search plans are built once per pattern, and per-molecule facts (atom
  properties, rings, hybridization) once per molecule.
- Exact screens: from each pattern's top-level atom conjunctions the set
  derives labels (element, aromaticity, total H, degree, charge), labelled
  bonds with their bond class, and two-bond element/aromaticity paths. A
  molecule must contain each of them at least as often as the pattern does;
  an embedding is injective on atoms, bonds and paths, so a molecule that
  fails this cannot contain the pattern. Patterns are indexed under their
  least shared requirement.
- Atoms whose query is exactly a label are tested with a mask compare.

On a 50,000-template x 1,000-reactant workload the set matches in 0.67 s on
one thread versus 91 s for per-pair matching, with the same 27,723 pairs as
RDKit 2026.09.2; see the [benchmark record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-11-30-smarts-set.md).

To judge whole reaction templates (every reactant slot, stereo and
`[#N]` variants, pool applicability), use
[`ReactionTemplateSet`](reaction-template-set.md).
