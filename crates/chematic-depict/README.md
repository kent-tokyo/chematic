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
use chematic_depict::depict_svg;

let mol = chematic_smiles::parse("c1ccccc1O").expect("phenol");
let svg = depict_svg(&mol);
assert!(svg.starts_with("<svg"));
```

### Stereochemistry

`depict_svg`, and `compute_layout` with `render_svg`, do **not** draw the
stereochemistry of a SMILES. To draw E/Z geometry and wedge or hash bonds, use
`chematic-mol` (features `depict`):

```rust,ignore
let svg = chematic_mol::stereo_depiction::with_stereo_depiction(
    &mol,
    chematic_depict::render_svg,
);
```

## API Overview

### Main Functions

- `depict_svg(&mol) -> String` / `depict_svg_opts(&mol, &opts)` — SVG
- `compute_layout(&mol) -> Layout` with `render_svg(&mol, &layout)` /
  `render_svg_opts(&mol, &layout, &opts)` — reuse a layout
- `depict_reaction_svg(&reaction) -> String` — reaction scheme
- `depict_eps(&mol)` / `depict_eps_opts(&mol, &opts)` — EPS
- `depict_pdf(&mol)` / `depict_pdf_opts(&mol, &opts)` — PDF (`pdf` feature)

### Configuration

```rust
use chematic_core::AtomIdx;
use chematic_depict::{RenderOptions, depict_svg_opts};

let mol = chematic_smiles::parse("c1ccccc1O").expect("phenol");
let opts = RenderOptions {
    width: Some(300),
    height: Some(300),
    highlight_atoms: [AtomIdx(0), AtomIdx(1)].into_iter().collect(),
    highlight_color: "#FF0000".to_string(),
    ..Default::default()
};
let svg = depict_svg_opts(&mol, &opts);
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
use chematic_depict::{
    LabelColors, LabelPaletteTheme, RenderOptions, compute_layout, render_svg_with_label_colors,
};

let mol = chematic_smiles::parse("CSC").expect("dimethyl sulfide");
let layout = compute_layout(&mol);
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
