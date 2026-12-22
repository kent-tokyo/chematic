# chematic-rxn

Reaction SMILES and SMIRKS parser for Rust. Parses chemical transformations
(reactants → products) and bounded transform rules. Pure Rust and
WASM-compatible, with selected RDKit-oriented behavior.

## Features

- **Reaction SMILES parsing**: parse reaction equations (e.g., `CC(C)C>>CC(C)[O]`)
- **SMIRKS parsing**: transform patterns for reaction template matching (`run_reactants`, `run_reactants_strict`)
- **Prepared templates**: compile a SMIRKS once with `PreparedReaction` and
  reuse it across targets; optional `RingSet` inputs avoid repeating ring
  perception in high-throughput template banks. Simple `[#N]` and `[#N:map]`
  atomic-number primitives are expanded deterministically across the same
  reusable application paths. `run_reactants_with_variant_diagnostics` keeps
  per-variant normalized templates and match/application counts available.
  `run_reactants_with_rings_and_limits_with_variant_diagnostics` provides the
  same accounting while reusing caller-provided ring perception.
  `PreparedReaction::requirements()` exposes conservative lower bounds for
  cheap fail-open candidate prefilters, and `could_match()` applies those
  bounds without running the graph matcher. Unsupported or ambiguous query
  primitives are omitted so the prefilter cannot create false negatives;
  callers must still run the matcher for acceptance.
- **Atom mapping**: track which atoms in reactants map to which atoms in products
- **Reaction properties**: count reactants, products, and agents
- **Evidence-scoped stoichiometry**: `analyze_reaction_document` and
  `analyze_components` report explicit atom/isotope inventory and formal-charge
  diagnostics with stable paths. This is not a claim of chemical completeness,
  mechanism correctness, or product prediction.
- **Stereo-selective SMIRKS**: `@`/`@@` in reactant templates filter by absolute configuration using
  permutation-parity comparison (write-order independent — the same enantiomer is matched regardless
  of how the reactant SMILES was written)
- **Template-based retrosynthesis** (`retro_disconnect`): 60 retro-SMIRKS templates across 6 classes:
  - `AmideBond` — amide, sulfonamide, carbamate, urea, hydrazide, imide
  - `Ester` — ester, thioester, carbonate, anhydride, acetal, lactone
  - `Ether` — aryl ether (SNAr/Ullmann), Williamson, benzyl, Mitsunobu, silyl
  - `CNBond` — reductive amination, SNAr, Buchwald, N-alkylation, imine reduction
  - `CCBond` — Suzuki, Heck, Sonogashira, Negishi, Grignard, aldol, Michael, Wittig
  - `CSBond` — thioether, disulfide, borylation, halogenation, phosphonate
- **RDKit-oriented interoperability**: common reaction SMILES and SMIRKS are
  supported, but product enumeration, sanitization, ordering, and unsupported
  extensions are not claimed to be universally identical to RDKit.
- **WASM-compatible**: zero C/C++ dependencies

## Quick Start

```rust
use chematic_rxn::parse_reaction;

let rxn = parse_reaction("CC(C)Br.[OH-]>>CC(C)O.[Br-]").expect("substitution");
println!("Reactants: {}, products: {}", rxn.reactants.len(), rxn.products.len());
for mol in &rxn.reactants {
    println!("Atoms: {}", mol.atom_count());
}
```

### Reusing a compiled SMIRKS

For repeated application of one template, construct `PreparedReaction` once.
Its fields are private and the value is `Send + Sync`, so an immutable instance
can be shared by workers. The legacy string APIs remain available and preserve
their existing output order.

```rust
use chematic_rxn::PreparedReaction;

let template = PreparedReaction::new("[C:1](=[O:2])[O:3][C:4]>>[C:1](=[O:2])O.[O:3][C:4]")
    .expect("valid SMIRKS");
let ester = chematic_smiles::parse("CCOC(=O)C").expect("ethyl acetate");
let products = template.run_reactants(&[&ester]).expect("reaction");
assert!(!products.is_empty());
```

For target banks, precompute one `RingSet` per target and use
`run_reactants_with_rings` (or its `_and_limits` variant) to reuse ring
perception.

## API Overview

### Parsing

- `parse_reaction(rxn_smiles: &str) -> Result<Reaction, ParseError>` — parse reaction SMILES
- `parse_smirks(pattern: &str) -> Result<ReactionPattern, ParseError>` — parse SMIRKS pattern

### Retrosynthesis

- `retro_disconnect(mol, templates, max_results) -> Vec<RetroResult>` — apply retro-SMIRKS templates
- `DEFAULT_TEMPLATES` — 60 built-in retro-SMIRKS templates (6 reaction classes)
- `RetroResult` — `{template_name, reaction_class, precursors, precursor_smiles, max_sa_score}`

```rust
use chematic_rxn::{DEFAULT_TEMPLATES, retro_disconnect};

let mol = chematic_smiles::parse("CC(=O)Nc1ccccc1").expect("acetanilide");
for result in retro_disconnect(&mol, DEFAULT_TEMPLATES, 10) {
    println!("{}: {:?}", result.template_name, result.precursor_smiles);
}
```

### Reaction Structure

- `Reaction` — contains reactants, agents, products, and optional atom mappings
- `Molecule` — each reactant/product is a standard Molecule
- `ReactionPattern` — SMIRKS pattern for template matching
- `PreparedReaction` — immutable compiled SMIRKS template for repeated use
- `ReactionRequirements` — conservative atom, bond, element, aromaticity, and
  bond-pair lower bounds derived from a prepared template
- `StoichiometryReport` — per-step, serializable evidence-scoped inventory
  diagnostics with preserve-or-warn-or-reject status
- `ReactionTransformLimits` — match/combinatorial resource bounds

### Properties

```rust
use chematic_rxn::parse_reaction;

let rxn = parse_reaction("C.C>>CC").expect("coupling");
assert_eq!(rxn.reactants.len(), 2);
assert_eq!(rxn.products.len(), 1);
assert_eq!(rxn.agents.len(), 0);
let first_reactant = &rxn.reactants[0];
```

## Dependencies

- [`chematic-core`](../chematic-core/README.md) — molecular graph
- [`chematic-smiles`](../chematic-smiles/README.md) — SMILES parser

## References

- Reaction SMILES: https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html#reactions
- SMIRKS: https://www.daylight.com/meetings/emug05/Friedman_SMIRKS.pdf

## See Also

- [`chematic`](../chematic) — main umbrella crate
- [`chematic-smiles`](../chematic-smiles) — SMILES parser
- [`chematic-smarts`](../chematic-smarts) — substructure matching and reactions
- [`chematic-depict`](../chematic-depict) — reaction scheme visualization
