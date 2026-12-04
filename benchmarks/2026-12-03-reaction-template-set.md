# ReactionTemplateSet: many reaction templates against many molecules (2026-12-03)

`chematic_rxn::ReactionTemplateSet` / `chematic.ReactionTemplateSet` compile
a reaction-template list once and report, for each molecule, every
`(template, reactant slot)` it matches, and for a pool, which templates can
run. This record checks it against RDKit on one cloud host.

## Setup

- Host: Linux x86-64 cloud container, 4 vCPU. Compare rows within this
  record only.
- chematic: this branch on top of main `798ef7c9` (1.2.12 + unreleased),
  `cargo build --release`, example `template_set_corpus`.
- RDKit 2026.09.3 (PyPI), `rdChemReactions.ReactionFromSmarts` +
  `Initialize()`, then for every reactant template
  `HasSubstructMatch(mol, template, rxn.GetSubstructParams())` — RDKit's
  `isMoleculeReactantOfReaction` check
  (`scripts/validation/reaction_template_set_rdkit.py`).
- Workload (data files are not committed; SHA-256 of the exact inputs):
  - **Templates**: 51,562 reaction SMARTS built from 50,000 reactant-side
    USPTO template SMARTS sampled from Open Reaction Database reactions,
    grouped by reaction in reactant order (50,691 one-reactant, 865
    two-reactant, 6 three-reactant), product `[He]` (only the reactant
    side is judged). `templates.smirks` `04b429ee…05a3b260`.
  - **Molecules**: 1,000 reactant SMILES from the same source,
    `reactants.smi` `bc4e7382…d32cfe54` (the input of the
    [SmartsSet record](2026-11-30-smarts-set.md)).

## Results

| method | threads | time | matching slots |
|---|---:|---:|---:|
| RDKit `HasSubstructMatch` per reactant template (Python) | 4 processes | 94 s | 30,218 |
| `ReactionTemplateSet::reactant_slots`, `TemplateProfile::Rdkit` (Rust) | 1 | 0.58-0.66 s | 30,218 |

Compiling the 51,562 templates takes 1.3-2.5 s (once). The chematic and
RDKit `(molecule, template, slot)` lists are byte-identical after sorting
(0 missing, 0 extra).

Pool applicability (`applicable_to_pool` over all 1,000 molecules): 3,851
templates can run, 10 of them multi-reactant, in 0.50 s; the same 3,851 as
derived from the RDKit slot lists (every reactant slot matched by some
molecule).

`TemplateProfile::Native` refuses 3,716 of these templates when they are
compiled one by one: their SMARTS-only reactant templates carry `@`/`@@` or
`/`/`\`, which chematic's native reading does not interpret (an existing,
documented refusal of `PreparedReaction::new`). Use the RDKit profile for
SMARTS-only template libraries such as USPTO extractions.

## Exactness checks

- `transform/template_set_tests.rs`: for 14 hand-written templates (stereo,
  E/Z, `[#N]` variants, ring queries), the 60 default retro templates and
  the 17 witness templates against 25 molecules (including cages), both
  profiles give exactly the templates for which per-variant
  `find_matches` accepts a match.
- `crates/chematic-py/tests/test_reaction_template_set.py` compares the
  Python binding with RDKit when RDKit is installed.
