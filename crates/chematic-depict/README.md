# chematic-depict

2D molecular structure depiction as SVG. Ring templates, wedge/dash stereo bonds, CPK coloring, and automatic layout. Pure Rust, no C/C++ dependencies, WASM-compatible.

## Features

- **SVG output**: vector graphics suitable for web and print
- **PDF output**: `depict_pdf(mol)` / `depict_pdf_opts(mol, opts)` — via `harumi`; opt-in `pdf` feature
- **Headless PDF fonts**: an embedded OFL-licensed Lato font keeps atom labels visible without system fonts
- **EPS output**: `depict_eps(mol)` / `depict_eps_opts(mol, opts)` — pure Rust PostScript, no extra deps, always available
- **Ring templates**: pre-drawn benzene and other common rings for cleaner depiction
- **Stereo bonds**: wedge (Up) and dash (Down) for 3D stereochemistry
- **CPK coloring**: element-specific color scheme (C gray, H white, O red, N blue, etc.)
- **Automatic 2D layout**: geometric placement rules (ring templates, zigzag chains, angle-aware branching) for readable coordinates — no physics simulation
- **Atom/bond highlighting**: highlight arbitrary atoms or bonds with color overlays
- **Label customization**: hide/show atom symbols, hydrogens, or atom indices
- **PNG rasterization**: optional `png` feature (default=enabled) via `tiny_skia`; excluded from WASM — use SVG there
- **WASM-compatible**: zero C/C++ dependencies (SVG + EPS always available)

## Quick Start

```rust
use chematic_smiles::parse;
use chematic_depict::depict_smiles;

let mol = parse("c1ccccc1O").expect("phenol");

let svg = depict_smiles(
    "c1ccccc1O",
    &Default::default(),
).expect("depiction");

println!("{}", svg);  // Print SVG to stdout or write to file
```

## API Overview

### Main Functions

- `depict_smiles(smiles: &str, options: &DepictOptions) -> Result<String, DepictError>` — SVG from SMILES
- `depict_molecule(mol: &Molecule, options: &DepictOptions) -> String` — SVG from Molecule
- `depict_reaction(rxn_smiles: &str, options: &RenderOptions) -> Result<String, RenderError>` — reaction scheme SVG
- `depict_pdf(mol: &Molecule) -> Vec<u8>` — PDF bytes (`pdf` feature)
- `depict_pdf_opts(mol: &Molecule, opts: &RenderOptions) -> Vec<u8>` — PDF with options
- `depict_eps(mol: &Molecule) -> String` — EPS output (always available, pure Rust)
- `depict_eps_opts(mol: &Molecule, opts: &DepictOptions) -> String` — EPS with options

### Configuration

```rust
use chematic_depict::DepictOptions;

let opts = DepictOptions {
    width: 300,
    height: 300,
    atom_color: true,    // CPK colors
    show_atom_labels: true,
    highlight_atoms: vec![0, 1],  // highlight atoms 0 and 1
    highlight_color: "#FF0000",
    ..Default::default()
};
let svg = chematic_depict::depict_molecule(&mol, &opts);
```

### Atom-label colors

Label text colors are separate from highlights. `RenderOptions::atom_color_map`
(WASM `set_atom_color`) still draws a highlight circle; label fills come from a
`LabelColors` passed to `render_svg_with_label_colors` /
`render_eps_with_label_colors`:

1. `by_atom` — per atom (WASM `set_atom_label_color`), highest precedence;
2. `by_element` — per atomic number (WASM `set_element_label_color`);
3. the default CPK palette (carbon white when `dark` is set).

```rust
use chematic_depict::{LabelColors, LabelPaletteTheme, RenderOptions, render_svg_with_label_colors};

let opts = RenderOptions { background: "#0E2231".into(), dark: true, ..Default::default() };
let labels = LabelColors::accessible(LabelPaletteTheme::Dark).with_element(16, "#FFE066");
let svg = render_svg_with_label_colors(&mol, &layout, &opts, &labels);
```

The presets cover H, B, C, N, O, F, Si, P, S, Cl, Br and I with WCAG contrast
of at least 4.5:1 on their stated background only (`Light` = `#FFFFFF`,
`Dark` = `#0E2231`; WASM `use_accessible_label_palette("light" | "dark")`).
Contrast for any other foreground/background pair is the caller's
responsibility.

### Explicit size and background

When `width`/`height` are set, the viewBox is widened (centred) to the
requested aspect ratio, so an opaque `background` fills the whole image and the
molecule keeps its proportions. `"transparent"` draws no background at all.

## Output Example

For benzene (`c1ccccc1`):
```svg
<svg xmlns="http://www.w3.org/2000/svg" width="300" height="300">
  <!-- regular hexagon with C atoms at vertices -->
  <!-- bonds connecting each vertex -->
</svg>
```

## Dependencies

- [`chematic-core`](../chematic-core/README.md) — molecular graph
- [`chematic-smiles`](../chematic-smiles/README.md) — SMILES parser
- [`chematic-perception`](../chematic-perception/README.md) — 2D coordinate generation

## References

- SVG spec: https://www.w3.org/TR/SVG2/
- CPK coloring: https://en.wikipedia.org/wiki/CPK_coloring

## See Also

- [`chematic`](../chematic) — main umbrella crate
- [`chematic-3d`](../chematic-3d) — 3D structure generation and visualization
- [`chematic-smiles`](../chematic-smiles) — SMILES parser
