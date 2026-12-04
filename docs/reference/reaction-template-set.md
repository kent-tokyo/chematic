# Reaction template sets: many templates, many molecules

`ReactionTemplateSet` answers the screening questions of template-based
reaction discovery and retrosynthesis pipelines, for a fixed list of reaction
templates (SMIRKS / reaction SMARTS) and a stream or pool of molecules:

- **Which templates is this molecule a reactant of?** Every
  `(template, slot)` whose reactant template matches the molecule; for one
  template this is RDKit's `rxn.IsMoleculeReactant(mol)` and its `which`
  list.
- **Which templates can run on this pool?** Templates whose every reactant
  slot is matched by some pool molecule, with the matching molecules per
  slot, ready to pass to `run_reactants`.

All reactant templates of all reactions are compiled into one
[`SmartsSet`](smarts-set.md), so each template is compiled once and each
molecule is perceived and screened once for all templates.

## Python

```python
import chematic

templates = chematic.ReactionTemplateSet([
    "[C:1](=[O:2])[OH].[N;H2:3]>>[C:1](=[O:2])[N:3]",   # amide coupling
    "[c:1][Br].[c:2]B(O)O>>[c:1][c:2]",                  # Suzuki
])
acid = chematic.from_smiles("CC(=O)O")
templates.get_reactant_slots(acid)        # [(0, 0)]
templates.get_reactant_of(acid)           # [0]

pool = [chematic.from_smiles(s) for s in ["CC(=O)O", "CCN", "Brc1ccccc1"]]
templates.get_applicable_to_pool(pool)    # [(0, [[0], [1]])]

# Many molecules, GIL released, rayon threads (None = all cores):
templates.get_reactant_slots_many(mols, n_threads=4)
templates.get_reactant_slots_smiles(smiles, n_threads=4)   # None for bad SMILES
```

`ReactionTemplateSet(templates, profile="native")` raises `ValueError`
naming the first template that does not compile.

## Rust

```rust
use chematic_rxn::{ReactionTemplateSet, TemplateProfile};

let set = ReactionTemplateSet::from_smirks(smirks_lines, TemplateProfile::Rdkit)?;
let slots = set.reactant_slots(&mol);           // Vec<TemplateSlot>
let runnable = set.applicable_to_pool(&pool);   // Vec<TemplateApplicability>
```

`hits(mol)` returns an opaque per-molecule result that can be computed in
parallel and combined with `slots_of` or `applicable_from_hits`.
`ReactionTemplateSet` is `Send + Sync`.

## Semantics

The answers are exact, not a pre-filter:

- `profile="native"` (default): a slot matches when
  `PreparedReaction::find_matches` would accept an embedding for it: same
  query, match settings and perceived aromaticity, and the template's
  reactant `@`/`@@` and `/`/`\` must hold.
- `profile="rdkit"`: RDKit's reading (`IsMoleculeReactant`,
  `RunReactants` matching): reactant `@`/`@@` do not restrict matching,
  and ring queries on cage molecules use RDKit's ring model.
- Templates whose `[#N]` primitives expand into SMILES-compatible variants
  (`[#7:1]` into `[N:1]` and `[n:1]`) match a slot when any variant does, and
  are runnable on a pool when one variant has every slot filled, as
  `run_reactants` tries every variant.
- A molecule may fill several slots (as when it is passed more than once to
  `run_reactants`). Match-count resource limits are not applied.

Runnable means a match exists; whether the products sanitize is decided by
`run_reactants`.

## Validation and speed

On 51,562 USPTO reaction templates (reactant sides of Open Reaction Database
reactions, 50,691 one-reactant, 865 two-reactant, 6 three-reactant) against
1,000 reactants, the RDKit profile returns the same 30,218
`(molecule, template, slot)` matches as RDKit 2026.09.3
`HasSubstructMatch(mol, template, rxn.GetSubstructParams())`, 0 missing and
0 extra. RDKit took 94 s on 4 processes; the set took about 0.6 s on one thread
(compile 1.3 s once). See the
[benchmark record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-03-reaction-template-set.md).
Unit tests check both profiles against per-template `find_matches`,
including stereo, E/Z, variant and cage ring-model templates.
