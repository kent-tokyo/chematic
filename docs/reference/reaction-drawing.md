# Reaction drawings and template-matched layouts

## Reaction SVG

`chematic.reaction_svg(reaction_smiles, **options)` (Rust
`depict_reaction_svg_with`, WASM `depict_reaction_svg_with_options`) draws
reactants → products with `+` separators. Options:

| Option | Default | Effect |
|---|---|---|
| `show_agents` | `True` | Agents (`reactants>agents>products`) at 0.6 size above the arrow; the arrow grows to fit them. |
| `show_atom_maps` | `False` | Each mapped atom's map number in small blue text beside it. |
| `highlight_by_reactant` | `False` | Mapped atoms of each reactant, and the same atoms and their kept bonds in the products, in that reactant's color (RDKit `highlightByReactant`). |
| `reactant_colors` | 6 light colors | CSS colors for the above, cycled. |
| `highlight_reaction_center` | `False` | Bonds broken (reactants) or formed (products), bonds whose order changes, their atoms, and atoms whose element or charge changes. A bond from a mapped to an unmapped atom counts as broken / formed. |
| `reaction_center_color` | `#FF4D4D` | Color of the reaction centre. |
| `align_products` | `True` | See below. |
| `dark`, `kekulize`, `background` | | As for molecule drawings. |

WASM takes the same options as a JSON object with camelCase keys
(`showAgents`, `highlightByReactant`, …); unknown keys are refused.
The older WASM `depict_reaction_svg` (fixed 200×180 cells) is unchanged.

### Products drawn like their reactant

With atom maps, each product is paired with the reactant that gives it the
most mapped atoms. The *kept atoms* are the largest set of those connected
by bonds that the reactant has too. They are held at the reactant's
coordinates and the rest of the product is grown from them, so the part of
the molecule the reaction leaves alone is drawn the same on both sides of
the arrow. This is refused, and the product is instead turned as a whole
onto the reactant (2D Kabsch; mirrored only when it has no wedges), when:

- the reaction closes a ring between kept atoms, or a ring system is only
  partly kept;
- the product has several fragments;
- the held drawing would have more clashes plus crossings than the
  product's own drawing;
- the product has wedges and redrawing them on the new coordinates would
  lose one.

`chematic.reaction_coords(reaction_smiles, align_products=True)` returns the
coordinates the drawing uses (RDKit's `Compute2DCoordsForReaction` gives every
component its own layout instead).

## Template-matched layout

`Mol.depict_data_matching(reference, atom_map=None)` (Rust
`compute_layout_with_template`) is RDKit's
`GenerateDepictionMatching2DStructure`: atoms matching `reference` are held
where `reference`'s own depiction has them and the rest is grown from them.
Without `atom_map` the first substructure match is used. Stereo wedges are
chosen on the new coordinates. It raises `ValueError` (Rust returns `None`)
rather than distort the drawing: several fragments, held atoms not bonded
together, a held bond far from one bond length, a ring system only partly
held, a declared E/Z that would move a held atom, or more clashes plus
crossings than the molecule's own layout.

## Measuring it

`scripts/benchmarks/reaction_depiction_quality.py` scores atom-mapped
reactions for chematic (`reaction_coords`), RDKit
(`Compute2DCoordsForReaction`, and the product redrawn with
`GenerateDepictionMatching2DStructure` as RDKit's manual alternative) and
Indigo (`layout()`): how far the kept atoms move between reactant and product
(RMS, in bond lengths, after centring; *consistent* below 0.1), the same after
the best rotation, and the product drawing's clashes, crossings and bond-length
spread.
