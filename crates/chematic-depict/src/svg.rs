//! SVG serializer for molecular 2D layouts.
//!
//! Converts a `Layout` (atom coordinates) plus a `Molecule` (atoms, bonds)
//! into a self-contained SVG string suitable for embedding in HTML or saving
//! as a `.svg` file.

use chematic_core::{AtomIdx, BondIdx, BondOrder, Molecule, apply_kekule, kekulize};

use crate::layout::{BOND_LEN, Layout, Point};
pub(crate) mod linear_carbon;

/// Font size used for atom labels, in SVG pixels.
const FONT_SIZE: f64 = 12.0;

/// Approximate half-width of a label background rectangle.
const LABEL_HALF_W: f64 = 8.0;

/// Approximate half-height of a label background rectangle.
const LABEL_HALF_H: f64 = 7.0;

// ---------------------------------------------------------------------------
// Public options
// ---------------------------------------------------------------------------

/// Options controlling SVG rendering style.
#[derive(Clone, Debug)]
pub struct RenderOptions {
    /// Override SVG `width` attribute (px). `None` = auto from bounding box.
    pub width: Option<u32>,
    /// Override SVG `height` attribute (px). `None` = auto from bounding box.
    pub height: Option<u32>,
    /// Padding around the molecule bounding box (SVG user units, default 20.0).
    pub padding: f64,
    /// Background fill color.  `"transparent"` suppresses the background rect
    /// and also removes per-label background rectangles so bonds show through.
    /// Default: `"white"`.
    pub background: String,
    /// Dark-theme mode: bonds rendered in white, carbon text in white.
    /// Default: `false`.
    pub dark: bool,
    /// Atom indices to highlight (yellow circle background by default).
    pub highlight_atoms: std::collections::HashSet<AtomIdx>,
    /// Bond indices to highlight.  A highlighted bond keeps its normal
    /// depiction (double/triple lines, wedges, …) and gets a wide
    /// semi-transparent underlay in [`highlight_color`]; with the default
    /// yellow `highlight_color` the underlay stays orange (`#FF8C00`) so it
    /// remains visible on white.
    pub highlight_bonds: std::collections::HashSet<BondIdx>,
    /// Highlight color (CSS hex, default `"#FFFF00"`).
    pub highlight_color: String,
    /// Per-atom color overrides.  Keys are atom indices; values are CSS colors.
    /// Takes precedence over [`highlight_color`] when both apply to the same atom.
    /// Atoms in this map are highlighted even if absent from [`highlight_atoms`].
    pub atom_color_map: std::collections::HashMap<AtomIdx, String>,
    /// Attach `data-atom-idx`, `data-element`, `data-charge` attributes to
    /// atom label `<text>` elements, enabling JS hover/click tooltips.
    /// Default: `false`.
    pub atom_ids: bool,
    /// Overlay atom index numbers (0-based) as small grey text near each atom.
    /// Default: `false`.
    pub show_atom_indices: bool,
    /// Render aromatic bonds as Kekulé (alternating single/double) instead of
    /// the default dashed aromatic style.
    /// Default: `false`.
    pub kekulize: bool,
}

impl RenderOptions {
    /// Return `RenderOptions` with per-atom CPK colors pre-filled for every
    /// non-carbon atom in `mol`.  Carbon is left black (default label color).
    ///
    /// This is a convenience constructor for quick coloured depictions; all
    /// other options retain their defaults.
    pub fn with_cpk_colors_for(mol: &chematic_core::Molecule) -> Self {
        let mut opts = Self::default();
        for (idx, atom) in mol.atoms() {
            let color = atom_color(atom.element.atomic_number());
            if color != "#000000" {
                opts.atom_color_map.insert(idx, color.to_string());
            }
        }
        opts
    }
}

impl Default for RenderOptions {
    fn default() -> Self {
        Self {
            width: None,
            height: None,
            padding: 20.0,
            background: "white".into(),
            dark: false,
            highlight_atoms: std::collections::HashSet::new(),
            highlight_bonds: std::collections::HashSet::new(),
            highlight_color: "#FFFF00".into(),
            atom_color_map: std::collections::HashMap::new(),
            atom_ids: false,
            show_atom_indices: false,
            kekulize: false,
        }
    }
}

/// Background a label palette preset is designed for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LabelPaletteTheme {
    /// Designed for and checked against a white `#FFFFFF` background.
    Light,
    /// Designed for and checked against a dark navy `#0E2231` background.
    Dark,
}

impl LabelPaletteTheme {
    /// The background color the preset's contrast ratios were measured against.
    pub fn reference_background(self) -> &'static str {
        match self {
            Self::Light => "#FFFFFF",
            Self::Dark => "#0E2231",
        }
    }
}

const ACCESSIBLE_LIGHT: &[(u8, &str)] = &[
    (1, "#000000"),
    (5, "#9C4A4A"),
    (6, "#000000"),
    (7, "#2D47C8"),
    (8, "#C41E1E"),
    (9, "#1D7324"),
    (14, "#6B5A3A"),
    (15, "#A84300"),
    (16, "#806400"),
    (17, "#1D7324"),
    (35, "#8B2A0F"),
    (53, "#6A1B9A"),
];

const ACCESSIBLE_DARK: &[(u8, &str)] = &[
    (1, "#FFFFFF"),
    (5, "#FFB5B5"),
    (6, "#FFFFFF"),
    (7, "#8FA8FF"),
    (8, "#FF8A8A"),
    (9, "#7CE07C"),
    (14, "#E0C8A0"),
    (15, "#FFB366"),
    (16, "#FFE066"),
    (17, "#7CE07C"),
    (35, "#E8A27C"),
    (53, "#D59BFF"),
];

/// Atom-label text colors, separate from highlights.
///
/// Only the label `<text>` fill changes: no highlight circle is drawn and
/// bond / highlight colors are untouched ([`RenderOptions::atom_color_map`]
/// stays a highlight override). Precedence: [`by_atom`](Self::by_atom), then
/// [`by_element`](Self::by_element), then the default CPK palette (carbon
/// white in dark mode). Pass to [`render_svg_with_label_colors`] or
/// [`crate::render_eps_with_label_colors`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct LabelColors {
    /// Label colors by atomic number (CSS colors), e.g. `8 => "#C41E1E"`.
    pub by_element: std::collections::HashMap<u8, String>,
    /// Per-atom label colors (CSS colors); win over `by_element`.
    pub by_atom: std::collections::HashMap<AtomIdx, String>,
}

impl LabelColors {
    /// No overrides: the default palette.
    pub fn new() -> Self {
        Self::default()
    }

    /// An accessible element preset for H, B, C, N, O, F, Si, P, S, Cl, Br
    /// and I; every entry has a WCAG contrast ratio of at least 4.5:1 against
    /// [`LabelPaletteTheme::reference_background`]. Other elements keep the
    /// default palette. Contrast on any other background, or for
    /// caller-chosen colors, is the caller's responsibility.
    pub fn accessible(theme: LabelPaletteTheme) -> Self {
        let table = match theme {
            LabelPaletteTheme::Light => ACCESSIBLE_LIGHT,
            LabelPaletteTheme::Dark => ACCESSIBLE_DARK,
        };
        Self {
            by_element: table.iter().map(|&(z, c)| (z, c.to_string())).collect(),
            by_atom: std::collections::HashMap::new(),
        }
    }

    /// Set the label color of every atom of `atomic_number`.
    pub fn with_element(mut self, atomic_number: u8, color: impl Into<String>) -> Self {
        self.by_element.insert(atomic_number, color.into());
        self
    }

    /// Set the label color of one atom.
    pub fn with_atom(mut self, idx: AtomIdx, color: impl Into<String>) -> Self {
        self.by_atom.insert(idx, color.into());
        self
    }

    /// Resolved label color for atom `idx` of element `atomic_number`
    /// (not XML-escaped). `dark` is [`RenderOptions::dark`].
    pub fn resolve(&self, dark: bool, idx: AtomIdx, atomic_number: u8) -> &str {
        if let Some(c) = self.by_atom.get(&idx) {
            return c;
        }
        if let Some(c) = self.by_element.get(&atomic_number) {
            return c;
        }
        if dark && atomic_number == 6 {
            "white"
        } else {
            atom_color(atomic_number)
        }
    }
}

// ---------------------------------------------------------------------------
// Internal draw context
// ---------------------------------------------------------------------------

struct DrawCtx<'a> {
    labels: &'a LabelColors,
    dark: bool,
    bond_color: &'a str,
    label_rect_fill: Option<&'a str>, // None = skip background rect
    atom_ids: bool,
    show_atom_indices: bool,
}

impl<'a> DrawCtx<'a> {
    fn from_opts(opts: &'a RenderOptions, labels: &'a LabelColors) -> Self {
        let bond_color = if opts.dark { "white" } else { "black" };
        let label_rect_fill = if opts.background == "transparent" {
            None
        } else {
            Some(opts.background.as_str())
        };
        DrawCtx {
            labels,
            dark: opts.dark,
            bond_color,
            label_rect_fill,
            atom_ids: opts.atom_ids,
            show_atom_indices: opts.show_atom_indices,
        }
    }

    fn text_color(&self, idx: AtomIdx, atomic_number: u8) -> String {
        escape_xml(self.labels.resolve(self.dark, idx, atomic_number)) // S1: may be user input
    }
}

// ---------------------------------------------------------------------------
// Entry points
// ---------------------------------------------------------------------------

/// An `f64` written as `{:.2}` would write it, without the general float
/// formatter (its exact path was most of an SVG's cost). Values near a
/// rounding tie, very large and non-finite values use the formatter, so the
/// text is always the same; any other format spec also goes to it.
struct F2(f64);

/// The order of `a * 200` against `target`, computed exactly from `a`'s
/// bits (`a` finite and non-negative); `None` when out of range.
fn exact_cmp_times_200(a: f64, target: u64) -> Option<std::cmp::Ordering> {
    let bits = a.to_bits();
    let exp_bits = ((bits >> 52) & 0x7ff) as i32;
    let frac = bits & ((1u64 << 52) - 1);
    let (mantissa, exp) = if exp_bits == 0 {
        (frac, -1074)
    } else {
        (frac | (1u64 << 52), exp_bits - 1075)
    };
    let lhs = mantissa as u128 * 200;
    if exp >= 0 {
        if exp > 40 {
            return None;
        }
        Some((lhs << exp).cmp(&(target as u128)))
    } else {
        let shift = (-exp) as u32;
        if shift > 70 {
            return None;
        }
        Some(lhs.cmp(&((target as u128) << shift)))
    }
}

impl std::fmt::Display for F2 {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if f.precision() != Some(2) || f.width().is_some() || f.sign_plus() {
            return std::fmt::Display::fmt(&self.0, f);
        }
        let mut buf = [0u8; 24];
        match fixed2_digits(self.0, &mut buf) {
            Some(start) => f.write_str(std::str::from_utf8(&buf[start..]).expect("ASCII digits")),
            None => std::fmt::Display::fmt(&self.0, f),
        }
    }
}

/// `x` as `{:.2}` writes it, as ASCII in `buf[start..]` (`start` returned),
/// or `None` where the general formatter must decide (non-finite or very
/// large values, a tie it cannot settle exactly).
fn fixed2_digits(x: f64, buf: &mut [u8; 24]) -> Option<usize> {
    let scaled = x.abs() * 100.0;
    if !x.is_finite() || scaled >= 1e15 {
        return None;
    }
    // `scaled` is below 2^50: truncation is `floor`.
    let k = scaled as u64;
    let units = if (scaled - k as f64 - 0.5).abs() < 1e-6 {
        // Near a tie the formatter decides on the exact binary value:
        // compare |x| * 200 with 2k + 1 exactly, ties to even.
        match exact_cmp_times_200(x.abs(), 2 * k + 1)? {
            std::cmp::Ordering::Greater => k + 1,
            std::cmp::Ordering::Less => k,
            std::cmp::Ordering::Equal => k + (k & 1),
        }
    } else {
        // Away from a tie, rounding to nearest is the formatter's choice
        // (`scaled + 0.5` cannot round across an integer this far from .5).
        (scaled + 0.5) as u64
    };
    let mut pos = buf.len();
    let (mut int, dec) = (units / 100, units % 100);
    pos -= 1;
    buf[pos] = b'0' + (dec % 10) as u8;
    pos -= 1;
    buf[pos] = b'0' + (dec / 10) as u8;
    pos -= 1;
    buf[pos] = b'.';
    loop {
        pos -= 1;
        buf[pos] = b'0' + (int % 10) as u8;
        int /= 10;
        if int == 0 {
            break;
        }
    }
    if x.is_sign_negative() {
        pos -= 1;
        buf[pos] = b'-';
    }
    Some(pos)
}

/// Append `x` as `format!("{x:.2}")` would.
fn push_f2(out: &mut String, x: f64) {
    let mut buf = [0u8; 24];
    match fixed2_digits(x, &mut buf) {
        Some(start) => out.push_str(std::str::from_utf8(&buf[start..]).expect("ASCII digits")),
        None => {
            use std::fmt::Write as _;
            write!(out, "{x:.2}").expect("writing to String cannot fail");
        }
    }
}

/// Render just the bonds and atom labels for `mol` without an SVG wrapper.
///
/// Used by the grid renderer to compose multiple molecules into one SVG.
pub(crate) fn render_mol_body(mol: &Molecule, layout: &Layout) -> String {
    let labels = LabelColors::default();
    let ctx = DrawCtx {
        labels: &labels,
        dark: false,
        bond_color: "black",
        label_rect_fill: Some("white"),
        atom_ids: false,
        show_atom_indices: false,
    };
    let mut body = String::new();
    for (bond_idx, bond) in mol.bonds() {
        let (p1, p2) = linear_carbon::bond_endpoints(mol, layout, bond.atom1, bond.atom2);
        body.push_str(&render_bond_c(
            crate::drawing_bond_order(mol, bond_idx),
            p1,
            p2,
            ctx.bond_color,
        ));
    }
    write_atom_labels_ctx(mol, layout, &ctx, &mut body);
    body
}

/// Render bonds, highlight circles, and atom labels without an SVG wrapper.
///
/// Used by the highlighted grid renderer.
pub(crate) fn render_mol_body_opts(
    mol: &Molecule,
    layout: &Layout,
    opts: &RenderOptions,
) -> String {
    let labels = LabelColors::default();
    let ctx = DrawCtx::from_opts(opts, &labels);
    let mut body = String::new();

    // Highlight atom circles (drawn beneath bonds).
    let default_hc = escape_xml(&opts.highlight_color);
    let atom_count = mol.atom_count();
    let mut circles: Vec<(AtomIdx, String)> = Vec::new();
    for idx in &opts.highlight_atoms {
        if idx.0 as usize >= atom_count {
            continue;
        }
        let color = opts
            .atom_color_map
            .get(idx)
            .map(|c| escape_xml(c))
            .unwrap_or_else(|| default_hc.clone());
        circles.push((*idx, color));
    }
    circles.sort_unstable_by_key(|(idx, _)| *idx);
    for (idx, color) in &circles {
        let p = layout.get(*idx);
        body.push_str(&format!(
            "  <circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"16\" fill=\"{}\" opacity=\"0.5\"/>\n",
            F2(p.x),
            F2(p.y),
            color,
        ));
    }

    write_bonds_highlighted(mol, layout, opts, ctx.bond_color, &mut body);

    write_atom_labels_ctx(mol, layout, &ctx, &mut body);
    body
}

/// Render `mol` with the given `layout` as a self-contained SVG string.
pub fn render_svg(mol: &Molecule, layout: &Layout) -> String {
    render_svg_opts(mol, layout, &RenderOptions::default())
}

/// Render `mol` with highlighted atoms and bonds.
///
/// An empty `highlight_atoms`/`highlight_bonds` produces the same output
/// as [`render_svg`].
pub fn render_svg_highlighted(
    mol: &Molecule,
    layout: &Layout,
    highlight_atoms: &std::collections::HashSet<AtomIdx>,
    highlight_bonds: &std::collections::HashSet<BondIdx>,
) -> String {
    let opts = RenderOptions {
        highlight_atoms: highlight_atoms.clone(),
        highlight_bonds: highlight_bonds.clone(),
        ..RenderOptions::default()
    };
    render_svg_opts(mol, layout, &opts)
}

/// Render `mol` with full control over style via [`RenderOptions`].
pub fn render_svg_opts(mol: &Molecule, layout: &Layout, opts: &RenderOptions) -> String {
    render_svg_with_label_colors(mol, layout, opts, &LabelColors::default())
}

/// [`render_svg_opts`] with atom-label text colors from `labels`.
pub fn render_svg_with_label_colors(
    mol: &Molecule,
    layout: &Layout,
    opts: &RenderOptions,
    labels: &LabelColors,
) -> String {
    render_svg_with_bond_colors(mol, layout, opts, labels, &[])
}

/// [`render_svg_with_label_colors`] where the bonds in `bond_colors` get a
/// highlight underlay in their own color (drawn after the
/// [`RenderOptions::highlight_bonds`] underlays).
pub(crate) fn render_svg_with_bond_colors(
    mol: &Molecule,
    layout: &Layout,
    opts: &RenderOptions,
    labels: &LabelColors,
    bond_colors: &[(BondIdx, String)],
) -> String {
    // R4: cleaner than the uninit-borrow dance; kekulize failure silently falls back to aromatic.
    let maybe_kekule: Option<Molecule> = if opts.kekulize {
        kekulize(mol).ok().map(|kr| apply_kekule(mol, &kr))
    } else {
        None
    };
    let mol: &Molecule = maybe_kekule.as_ref().unwrap_or(mol);

    let ctx = DrawCtx::from_opts(opts, labels);
    let mut svg = String::new();

    write_svg_header_opts(mol, layout, opts, &mut svg);

    // Highlight atom circles (beneath bonds).
    // Union of highlight_atoms and atom_color_map keys; per-atom color overrides highlight_color.
    let atom_count = mol.atom_count();
    let default_hc = escape_xml(&opts.highlight_color);
    let mut atom_circles: Vec<(AtomIdx, String)> = Vec::new();
    for idx in &opts.highlight_atoms {
        if idx.0 as usize >= atom_count {
            continue;
        }
        let color = opts
            .atom_color_map
            .get(idx)
            .map(|c| escape_xml(c))
            .unwrap_or_else(|| default_hc.clone());
        atom_circles.push((*idx, color));
    }
    for (idx, color) in &opts.atom_color_map {
        if idx.0 as usize >= atom_count {
            continue;
        }
        if !opts.highlight_atoms.contains(idx) {
            atom_circles.push((*idx, escape_xml(color)));
        }
    }
    atom_circles.sort_unstable_by_key(|(idx, _)| *idx);
    for (idx, color) in &atom_circles {
        let p = layout.get(*idx);
        svg.push_str(&format!(
            "  <circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"16\" fill=\"{}\" opacity=\"0.5\"/>\n",
            F2(p.x),
            F2(p.y),
            color
        ));
    }

    write_colored_bond_underlays(mol, layout, bond_colors, &mut svg);
    write_bonds_highlighted(mol, layout, opts, ctx.bond_color, &mut svg);

    write_atom_labels_ctx(mol, layout, &ctx, &mut svg);

    svg.push_str("</svg>");
    svg
}

/// Highlight underlays for bonds with their own color.
fn write_colored_bond_underlays(
    mol: &Molecule,
    layout: &Layout,
    bond_colors: &[(BondIdx, String)],
    out: &mut String,
) {
    for (bond_idx, color) in bond_colors {
        if bond_idx.0 as usize >= mol.bond_count() {
            continue;
        }
        let bond = mol.bond(*bond_idx);
        let (p1, p2) = linear_carbon::bond_endpoints(mol, layout, bond.atom1, bond.atom2);
        out.push_str(&format!(
            "  <line class=\"bond-highlight\" x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" \
             stroke=\"{}\" stroke-width=\"8.0\" stroke-opacity=\"0.5\" stroke-linecap=\"round\" fill=\"none\"/>\n",
            F2(p1.x),
            F2(p1.y),
            F2(p2.x),
            F2(p2.y),
            escape_xml(color),
        ));
    }
}

/// Render `mol` with embedded SMILES metadata in the SVG.
///
/// The canonical SMILES is embedded in a `<metadata><smiles>...</smiles></metadata>`
/// element immediately after the opening `<svg>` tag. This allows the structure to
/// be recovered from the image without external data.
pub fn render_svg_with_metadata(
    mol: &Molecule,
    layout: &Layout,
    opts: &RenderOptions,
    smiles: &str,
) -> String {
    use chematic_smiles::canonical_smiles;

    let maybe_kekule: Option<Molecule> = if opts.kekulize {
        kekulize(mol).ok().map(|kr| apply_kekule(mol, &kr))
    } else {
        None
    };
    let mol: &Molecule = maybe_kekule.as_ref().unwrap_or(mol);

    let labels = LabelColors::default();
    let ctx = DrawCtx::from_opts(opts, &labels);
    let mut svg = String::new();

    write_svg_header_opts(mol, layout, opts, &mut svg);

    // Embed metadata with SMILES
    let display_smiles = if smiles.is_empty() {
        canonical_smiles(mol)
    } else {
        smiles.to_string()
    };
    svg.push_str(&format!(
        "  <metadata><smiles>{}</smiles></metadata>\n",
        escape_xml(&display_smiles)
    ));

    // Rest of rendering is identical to render_svg_opts
    let atom_count = mol.atom_count();
    let default_hc = escape_xml(&opts.highlight_color);
    let mut atom_circles: Vec<(AtomIdx, String)> = Vec::new();
    for idx in &opts.highlight_atoms {
        if idx.0 as usize >= atom_count {
            continue;
        }
        let color = opts
            .atom_color_map
            .get(idx)
            .map(|c| escape_xml(c))
            .unwrap_or_else(|| default_hc.clone());
        atom_circles.push((*idx, color));
    }
    for (idx, color) in &opts.atom_color_map {
        if idx.0 as usize >= atom_count {
            continue;
        }
        if !opts.highlight_atoms.contains(idx) {
            atom_circles.push((*idx, escape_xml(color)));
        }
    }
    atom_circles.sort_unstable_by_key(|(idx, _)| *idx);
    for (idx, color) in &atom_circles {
        let p = layout.get(*idx);
        svg.push_str(&format!(
            "  <circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"16\" fill=\"{}\" opacity=\"0.5\"/>\n",
            F2(p.x),
            F2(p.y),
            color
        ));
    }

    write_bonds_highlighted(mol, layout, opts, ctx.bond_color, &mut svg);

    write_atom_labels_ctx(mol, layout, &ctx, &mut svg);

    svg.push_str("</svg>");
    svg
}

// ---------------------------------------------------------------------------
// SVG header
// ---------------------------------------------------------------------------

fn write_svg_header_opts(mol: &Molecule, layout: &Layout, opts: &RenderOptions, svg: &mut String) {
    let padding = opts.padding;
    let (min_x, min_y, max_x, max_y) = layout.bounding_box();

    let raw_w = (max_x - min_x).max(BOND_LEN);
    let raw_h = (max_y - min_y).max(BOND_LEN);

    let mut view_x = min_x - padding;
    let mut view_y = min_y - padding;
    let mut right = min_x + raw_w + padding;
    let mut bottom = min_y + raw_h + padding;
    for (idx, _) in mol.atoms().filter(|(idx, _)| mol.degree(*idx) == 0) {
        let p = layout.get(idx);
        let half_width = isolated_label(mol, idx).chars().count() as f64 * FONT_SIZE * 0.4;
        view_x = view_x.min(p.x - half_width);
        right = right.max(p.x + half_width);
        view_y = view_y.min(p.y - FONT_SIZE * 0.65);
        bottom = bottom.max(p.y + FONT_SIZE * 0.65);
    }
    let mut view_w = right - view_x;
    let mut view_h = bottom - view_y;

    let display_w = opts.width.unwrap_or_else(|| view_w.round() as u32);
    let display_h = opts.height.unwrap_or_else(|| view_h.round() as u32);

    // #1328: with a caller-chosen viewport, widen the viewBox (centred) to the
    // viewport's aspect ratio. Geometry keeps its proportions, and the
    // background rect below then covers the whole image instead of leaving
    // the default `preserveAspectRatio` letterbox margins transparent.
    if (opts.width.is_some() || opts.height.is_some()) && display_w > 0 && display_h > 0 {
        let target = display_w as f64 / display_h as f64;
        let current = view_w / view_h;
        if current < target {
            let new_w = view_h * target;
            view_x -= (new_w - view_w) / 2.0;
            view_w = new_w;
        } else if current > target {
            let new_h = view_w / target;
            view_y -= (new_h - view_h) / 2.0;
            view_h = new_h;
        }
    }

    svg.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" \
         width=\"{}\" height=\"{}\" \
         viewBox=\"{:.2} {:.2} {:.2} {:.2}\">\n",
        display_w,
        display_h,
        F2(view_x),
        F2(view_y),
        F2(view_w),
        F2(view_h)
    ));

    if opts.background != "transparent" {
        svg.push_str(&format!(
            "  <rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{}\"/>\n",
            F2(view_x),
            F2(view_y),
            F2(view_w),
            F2(view_h),
            escape_xml(&opts.background) // S1: escape user input
        ));
    }
}

// ---------------------------------------------------------------------------
// Atom labels
// ---------------------------------------------------------------------------

fn write_atom_labels_ctx(mol: &Molecule, layout: &Layout, ctx: &DrawCtx, svg: &mut String) {
    for (idx, atom) in mol.atoms() {
        let label = atom_label(mol, layout, idx);
        let p = layout.get(idx);

        if !label.is_empty() {
            if let Some(fill) = ctx.label_rect_fill {
                svg.push_str(&format!(
                    "  <rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{}\"/>\n",
                    F2(p.x - LABEL_HALF_W),
                    F2(p.y - LABEL_HALF_H),
                    F2(LABEL_HALF_W * 2.0),
                    F2(LABEL_HALF_H * 2.0),
                    escape_xml(fill), // S1: escape background colour
                ));
            }

            // R2: build optional data attrs, then single format!
            let data_attrs = if ctx.atom_ids {
                format!(
                    " data-atom-idx=\"{}\" data-element=\"{}\" data-charge=\"{}\"",
                    idx.0,
                    atom.element.symbol(),
                    atom.charge
                )
            } else {
                String::new()
            };
            svg.push_str(&format!(
                "  <text x=\"{:.2}\" y=\"{:.2}\" \
                 font-family=\"sans-serif\" font-size=\"{}\" \
                 text-anchor=\"middle\" dominant-baseline=\"central\" \
                 fill=\"{}\"{}>{}</text>\n",
                F2(p.x),
                F2(p.y),
                FONT_SIZE as u32,
                ctx.text_color(idx, atom.element.atomic_number()),
                data_attrs,
                escape_xml(&label)
            ));
        } else if ctx.atom_ids {
            // B3: unlabelled atoms (plain carbons) get an invisible anchor so JS can address them.
            svg.push_str(&format!(
                "  <text x=\"{:.2}\" y=\"{:.2}\" font-size=\"0\" \
                 data-atom-idx=\"{}\" data-element=\"{}\" data-charge=\"{}\"/>\n",
                F2(p.x),
                F2(p.y),
                idx.0,
                atom.element.symbol(),
                atom.charge
            ));
        }

        // Atom index overlay (all atoms, including unlabelled carbons).
        if ctx.show_atom_indices {
            svg.push_str(&format!(
                "  <text x=\"{:.2}\" y=\"{:.2}\" \
                 font-family=\"sans-serif\" font-size=\"8\" \
                 text-anchor=\"start\" dominant-baseline=\"auto\" \
                 fill=\"#8b92a9\">{}</text>\n",
                F2(p.x + LABEL_HALF_W),
                F2(p.y - LABEL_HALF_H),
                idx.0
            ));
        }
    }
}

// ---------------------------------------------------------------------------
// Bond rendering
// ---------------------------------------------------------------------------

/// Legacy bond-highlight color used while `highlight_color` is the default yellow.
pub(crate) const DEFAULT_BOND_HIGHLIGHT_COLOR: &str = "#FF8C00";

/// Color used for highlighted bonds: the caller's `highlight_color`, or
/// [`DEFAULT_BOND_HIGHLIGHT_COLOR`] when it is still the default yellow.
pub(crate) fn bond_highlight_color(opts: &RenderOptions) -> &str {
    let c = opts.highlight_color.trim();
    if c.is_empty() || c.eq_ignore_ascii_case("#FFFF00") {
        DEFAULT_BOND_HIGHLIGHT_COLOR
    } else {
        c
    }
}

/// Write every bond of `mol`; highlighted bonds get an underlay beneath all
/// bond strokes, then are drawn with their normal bond order (issue #1362).
fn write_bonds_highlighted(
    mol: &Molecule,
    layout: &Layout,
    opts: &RenderOptions,
    bond_color: &str,
    out: &mut String,
) {
    if !opts.highlight_bonds.is_empty() {
        let hc = escape_xml(bond_highlight_color(opts));
        for (bond_idx, bond) in mol.bonds() {
            if !opts.highlight_bonds.contains(&bond_idx) {
                continue;
            }
            let (p1, p2) = linear_carbon::bond_endpoints(mol, layout, bond.atom1, bond.atom2);
            out.push_str(&format!(
                "  <line class=\"bond-highlight\" x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" \
                 stroke=\"{}\" stroke-width=\"8.0\" stroke-opacity=\"0.5\" stroke-linecap=\"round\" fill=\"none\"/>\n",
                F2(p1.x),
                F2(p1.y),
                F2(p2.x),
                F2(p2.y),
                hc,
            ));
        }
    }
    for (bond_idx, bond) in mol.bonds() {
        let (p1, p2) = linear_carbon::bond_endpoints(mol, layout, bond.atom1, bond.atom2);
        out.push_str(&render_bond_c(
            crate::drawing_bond_order(mol, bond_idx),
            p1,
            p2,
            bond_color,
        ));
    }
}

fn render_bond_c(order: BondOrder, p1: Point, p2: Point, color: &str) -> String {
    match order {
        BondOrder::Single => render_line(p1, p2, "1.5", color),
        BondOrder::Up => render_wedge_up(p1, p2, color),
        BondOrder::Down => render_dash_bond(p1, p2, color),
        BondOrder::Double => render_double_bond(p1, p2, color),
        BondOrder::Triple => render_triple_bond(p1, p2, color),
        BondOrder::Aromatic => render_aromatic_bond(p1, p2, color),
        BondOrder::Quadruple => render_line(p1, p2, "3.0", color),
        BondOrder::Zero => render_line(p1, p2, "1.0", color), // Zero-order as thin line
        BondOrder::Dative => render_dative_bond(p1, p2, color),
        BondOrder::QueryAny => render_query_any_bond(p1, p2, color),
        BondOrder::QuerySingleOrDouble => render_query_dashed_bond(p1, p2, color, "2,2"),
        BondOrder::QuerySingleOrAromatic => render_query_dashed_bond(p1, p2, color, "4,2"),
        BondOrder::QueryDoubleOrAromatic => render_query_dashed_bond(p1, p2, color, "3,3"),
    }
}

fn render_line(p1: Point, p2: Point, stroke_width: &str, color: &str) -> String {
    let mut s = String::with_capacity(112);
    s.push_str("  <line x1=\"");
    push_f2(&mut s, p1.x);
    s.push_str("\" y1=\"");
    push_f2(&mut s, p1.y);
    s.push_str("\" x2=\"");
    push_f2(&mut s, p2.x);
    s.push_str("\" y2=\"");
    push_f2(&mut s, p2.y);
    s.push_str("\" stroke=\"");
    s.push_str(color);
    s.push_str("\" stroke-width=\"");
    s.push_str(stroke_width);
    s.push_str("\" fill=\"none\"/>\n");
    s
}

fn perp_unit(p1: Point, p2: Point) -> (f64, f64) {
    let dx = p2.x - p1.x;
    let dy = p2.y - p1.y;
    let len = (dx * dx + dy * dy).sqrt();
    if len < 1e-10 {
        return (0.0, 1.0);
    }
    (-dy / len, dx / len)
}

fn render_double_bond(p1: Point, p2: Point, color: &str) -> String {
    let offset = 2.0;
    let (px, py) = perp_unit(p1, p2);
    let mut s = String::new();
    for sign in [-1.0_f64, 1.0] {
        s.push_str(&render_line(
            Point::new(p1.x + px * offset * sign, p1.y + py * offset * sign),
            Point::new(p2.x + px * offset * sign, p2.y + py * offset * sign),
            "1.5",
            color,
        ));
    }
    s
}

fn render_triple_bond(p1: Point, p2: Point, color: &str) -> String {
    let (px, py) = perp_unit(p1, p2);
    let mut s = String::new();
    for &offset in &[0.0_f64, -3.0, 3.0] {
        s.push_str(&render_line(
            Point::new(p1.x + px * offset, p1.y + py * offset),
            Point::new(p2.x + px * offset, p2.y + py * offset),
            "1.5",
            color,
        ));
    }
    s
}

fn render_line_dashed(
    p1: Point,
    p2: Point,
    stroke_width: &str,
    color: &str,
    dasharray: &str,
) -> String {
    format!(
        "  <line x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" \
         stroke=\"{}\" stroke-width=\"{}\" fill=\"none\" stroke-dasharray=\"{}\"/>\n",
        F2(p1.x),
        F2(p1.y),
        F2(p2.x),
        F2(p2.y),
        color,
        stroke_width,
        dasharray
    )
}

fn render_aromatic_bond(p1: Point, p2: Point, color: &str) -> String {
    let offset = 2.0;
    let (px, py) = perp_unit(p1, p2);
    let mut s = String::new();
    s.push_str(&render_line(
        Point::new(p1.x - px * offset, p1.y - py * offset),
        Point::new(p2.x - px * offset, p2.y - py * offset),
        "1.5",
        color,
    ));
    s.push_str(&render_line_dashed(
        Point::new(p1.x + px * offset, p1.y + py * offset),
        Point::new(p2.x + px * offset, p2.y + py * offset),
        "1.5",
        color,
        "4,3",
    ));
    s
}

fn render_wedge_up(p1: Point, p2: Point, color: &str) -> String {
    let (px, py) = perp_unit(p1, p2);
    let half_w = 3.0;
    let x2a = p2.x - px * half_w;
    let y2a = p2.y - py * half_w;
    let x2b = p2.x + px * half_w;
    let y2b = p2.y + py * half_w;
    format!(
        "  <polygon points=\"{:.2},{:.2} {:.2},{:.2} {:.2},{:.2}\" \
         fill=\"{}\" stroke=\"{}\" stroke-width=\"0.5\"/>\n",
        F2(p1.x),
        F2(p1.y),
        F2(x2a),
        F2(y2a),
        F2(x2b),
        F2(y2b),
        color,
        color
    )
}

fn render_dash_bond(p1: Point, p2: Point, color: &str) -> String {
    let dx = p2.x - p1.x;
    let dy = p2.y - p1.y;
    let len = (dx * dx + dy * dy).sqrt();
    if len < 1e-10 {
        return String::new();
    }
    let (px, py) = perp_unit(p1, p2);
    let steps = 6usize;
    let mut s = String::new();
    for i in 0..=steps {
        let t = i as f64 / steps as f64;
        let cx = p1.x + t * dx;
        let cy = p1.y + t * dy;
        let hw = t * 3.0 + 0.5;
        s.push_str(&render_line(
            Point::new(cx - px * hw, cy - py * hw),
            Point::new(cx + px * hw, cy + py * hw),
            "1.0",
            color,
        ));
    }
    s
}

/// Render a dative bond (coordinate covalent) as an arrow from donor to acceptor.
/// Typically indicates a bond where both electrons come from one atom.
fn render_dative_bond(p1: Point, p2: Point, color: &str) -> String {
    let dx = p2.x - p1.x;
    let dy = p2.y - p1.y;
    let len = (dx * dx + dy * dy).sqrt();
    if len < 1e-10 {
        return String::new();
    }

    let mut s = String::new();

    // Draw the line from p1 to p2
    s.push_str(&render_line(p1, p2, "1.5", color));

    // Draw arrowhead at p2 pointing in the direction of the bond
    let arrow_len = 8.0;
    let arrow_width = 6.0;

    // Normalize direction
    let dx_norm = dx / len;
    let dy_norm = dy / len;

    // Arrowhead point is slightly before p2
    let arrow_tip_x = p2.x - dx_norm * 2.0;
    let arrow_tip_y = p2.y - dy_norm * 2.0;

    // Perpendicular direction
    let perp_x = -dy_norm;
    let perp_y = dx_norm;

    // Arrow base
    let base_x = arrow_tip_x - dx_norm * arrow_len;
    let base_y = arrow_tip_y - dy_norm * arrow_len;

    // Arrowhead polygon (filled triangle)
    let left_x = base_x + perp_x * arrow_width / 2.0;
    let left_y = base_y + perp_y * arrow_width / 2.0;
    let right_x = base_x - perp_x * arrow_width / 2.0;
    let right_y = base_y - perp_y * arrow_width / 2.0;

    s.push_str(&format!(
        "  <polygon points=\"{:.2},{:.2} {:.2},{:.2} {:.2},{:.2}\" \
         fill=\"{}\" stroke=\"{}\" stroke-width=\"0.5\"/>\n",
        F2(p2.x),
        F2(p2.y),
        F2(left_x),
        F2(left_y),
        F2(right_x),
        F2(right_y),
        color,
        color
    ));

    s
}

/// Render a query bond for "any bond type" as a dotted line with asterisks.
fn render_query_any_bond(p1: Point, p2: Point, color: &str) -> String {
    let dx = p2.x - p1.x;
    let dy = p2.y - p1.y;
    let len = (dx * dx + dy * dy).sqrt();
    if len < 1e-10 {
        return String::new();
    }

    let mut s = String::new();

    // Draw main dotted line
    s.push_str(&render_line_dashed(p1, p2, "1.5", color, "3,3"));

    // Add asterisk marker in the middle
    let mid_x = (p1.x + p2.x) / 2.0;
    let mid_y = (p1.y + p2.y) / 2.0;

    s.push_str(&format!(
        "  <text x=\"{:.2}\" y=\"{:.2}\" font-family=\"serif\" font-size=\"14\" \
         text-anchor=\"middle\" dominant-baseline=\"central\" fill=\"{}\" \
         font-weight=\"bold\">*</text>\n",
        F2(mid_x),
        F2(mid_y),
        color
    ));

    s
}

/// Render query bonds with different dash patterns to distinguish bond types.
/// - QuerySingleOrDouble: short dashes (2,2)
/// - QuerySingleOrAromatic: medium dashes (4,2)
/// - QueryDoubleOrAromatic: long dashes (3,3)
fn render_query_dashed_bond(p1: Point, p2: Point, color: &str, dasharray: &str) -> String {
    render_line_dashed(p1, p2, "1.5", color, dasharray)
}

// ---------------------------------------------------------------------------
// Atom coloring (CPK palette)
// ---------------------------------------------------------------------------

/// CPK standard color for an element (black for carbon/hydrogen/default).
pub fn atom_color(atomic_number: u8) -> &'static str {
    match atomic_number {
        7 => "#3050F8",  // N  blue
        8 => "#FF0D0D",  // O  red
        16 => "#FFFF30", // S  yellow
        17 => "#1FF01F", // Cl green
        9 => "#90E050",  // F  light-green
        35 => "#A62929", // Br dark-red/brown
        53 => "#940094", // I  purple
        15 => "#FF8000", // P  orange
        _ => "#000000",  // default black
    }
}

/// CPK color for `atomic_number` as an `[r, g, b]` byte triple.
///
/// Values match [`atom_color`]; elements not in the CPK table return `[0, 0, 0]`.
/// Use this instead of parsing the hex string when integrating with a GUI
/// framework (e.g. `egui::Color32::from_rgb(r, g, b)`).
pub fn atom_color_rgb(atomic_number: u8) -> [u8; 3] {
    match atomic_number {
        7 => [0x30, 0x50, 0xF8],  // N  blue
        8 => [0xFF, 0x0D, 0x0D],  // O  red
        16 => [0xFF, 0xFF, 0x30], // S  yellow
        17 => [0x1F, 0xF0, 0x1F], // Cl green
        9 => [0x90, 0xE0, 0x50],  // F  light-green
        35 => [0xA6, 0x29, 0x29], // Br brown
        53 => [0x94, 0x00, 0x94], // I  purple
        15 => [0xFF, 0x80, 0x00], // P  orange
        _ => [0x00, 0x00, 0x00],  // default black
    }
}

// ---------------------------------------------------------------------------
// Atom labels
// ---------------------------------------------------------------------------

/// Compute the display label for an atom.
///
/// Isolated atoms (single-atom molecule or degree-0 in a multi-atom molecule)
/// use a typeset formula, with the element first for ions.
/// Bonded atoms are typeset the same way, without hydrogens on carbon.
/// Plain carbons in bonded multi-atom molecules return "" unless collinear.
pub(crate) fn atom_label(mol: &Molecule, layout: &Layout, idx: AtomIdx) -> String {
    let atom = mol.atom(idx);
    let is_carbon = atom.element.atomic_number() == 6;
    let has_charge = atom.charge != 0;
    let has_isotope = atom.isotope.is_some();

    if mol.degree(idx) == 0 {
        return isolated_label(mol, idx);
    }

    // Suppress only carbons whose bond geometry still reveals their position.
    if is_carbon && !has_charge && !has_isotope && !linear_carbon::needs_label(mol, layout, idx) {
        return String::new();
    }

    // Implicit H count for non-carbon atoms only.
    let h = if is_carbon {
        0
    } else {
        chematic_core::implicit_hcount(mol, idx)
    };
    typeset_label(mol, idx, h, false)
}

/// Label an atom with no bonds as a formula: hydrogens first for a neutral
/// heteroatom (H₂O), element first for carbon and ions (CH₄, NH₄⁺).
fn isolated_label(mol: &Molecule, idx: AtomIdx) -> String {
    let atom = mol.atom(idx);
    let hydrogen_first = atom.charge == 0 && atom.element.atomic_number() != 6;
    let h = chematic_core::implicit_hcount(mol, idx);
    typeset_label(mol, idx, h, hydrogen_first)
}

/// Typeset the atom as a single SVG text run so PDF and browsers can render it:
/// isotope as a superscript prefix, `h` hydrogens with a subscript count, and the
/// charge as a superscript suffix.
fn typeset_label(mol: &Molecule, idx: AtomIdx, h: u8, hydrogen_first: bool) -> String {
    const SUBSCRIPT: [char; 10] = ['₀', '₁', '₂', '₃', '₄', '₅', '₆', '₇', '₈', '₉'];
    const SUPERSCRIPT: [char; 10] = ['⁰', '¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹'];

    fn digits(number: u16, glyphs: &[char; 10]) -> impl Iterator<Item = char> {
        number
            .to_string()
            .into_bytes()
            .into_iter()
            .map(|b| glyphs[(b - b'0') as usize])
    }

    let atom = mol.atom(idx);
    let mut element = String::new();
    if let Some(isotope) = atom.isotope {
        element.extend(digits(isotope, &SUPERSCRIPT));
    }
    element.push_str(atom.element.symbol());

    let mut hydrogen = String::new();
    if h > 0 {
        hydrogen.push('H');
    }
    if h > 1 {
        hydrogen.extend(digits(u16::from(h), &SUBSCRIPT));
    }

    let mut label = if hydrogen_first {
        hydrogen + &element
    } else {
        element + &hydrogen
    };
    if atom.charge != 0 {
        let magnitude = atom.charge.unsigned_abs();
        if magnitude > 1 {
            label.extend(digits(u16::from(magnitude), &SUPERSCRIPT));
        }
        label.push(if atom.charge > 0 { '⁺' } else { '⁻' });
    }
    label
}

/// Position where H count should be displayed relative to the atom symbol.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HPosition {
    Left,
    Right,
    Up,
    Down,
}

/// Hydrogen count and position for condensed notation (e.g., "CH₃", "NH₂").
#[derive(Debug, Clone)]
pub struct AtomLabel {
    pub symbol: String,
    pub h_count: u8,
    pub h_position: HPosition,
}

/// Return the structured display label for an atom with implicit H position.
///
/// Terminal atoms (degree 1) and isolated atoms show condensed notation:
/// - "CH₃" for terminal carbon
/// - "NH₂" for terminal nitrogen
/// - "OH" for terminal oxygen
///
/// Bent interior carbons (degree ≥ 2) with no charge/isotope return empty label.
pub fn atom_label_with_h(mol: &Molecule, idx: AtomIdx) -> AtomLabel {
    let atom = mol.atom(idx);
    let is_carbon = atom.element.atomic_number() == 6;
    let degree = mol.degree(idx);

    // Single-atom molecule: always show as molecular formula
    if mol.atom_count() == 1 {
        let h = chematic_core::implicit_hcount(mol, idx);
        return AtomLabel {
            symbol: atom.element.symbol().to_string(),
            h_count: h,
            h_position: HPosition::Right,
        };
    }

    // Isolated degree-0 atom: show label
    if degree == 0 {
        let h = chematic_core::implicit_hcount(mol, idx);
        return AtomLabel {
            symbol: atom.element.symbol().to_string(),
            h_count: h,
            h_position: HPosition::Right,
        };
    }

    // Keep an sp-axis carbon visible in structured labels too.
    if is_carbon
        && atom.charge == 0
        && atom.isotope.is_none()
        && degree >= 2
        && !linear_carbon::has_sp_axis(mol, idx)
    {
        return AtomLabel {
            symbol: String::new(),
            h_count: 0,
            h_position: HPosition::Right,
        };
    }

    // Terminal atom (degree 1): show with implicit H count
    if degree == 1 {
        let h = chematic_core::implicit_hcount(mol, idx);
        return AtomLabel {
            symbol: atom.element.symbol().to_string(),
            h_count: h,
            h_position: HPosition::Right,
        };
    }

    // Non-terminal non-carbon with implicit H: show element symbol and H count
    if !is_carbon {
        let h = chematic_core::implicit_hcount(mol, idx);
        return AtomLabel {
            symbol: atom.element.symbol().to_string(),
            h_count: h,
            h_position: HPosition::Right,
        };
    }

    // Fallback: carbon with charge or isotope
    AtomLabel {
        symbol: atom.element.symbol().to_string(),
        h_count: 0,
        h_position: HPosition::Right,
    }
}

/// Return the display label string for an atom in condensed notation.
///
/// Examples:
/// - Terminal carbon with 3 H: "CH₃"
/// - Non-terminal nitrogen with 2 H: "NH₂"
/// - Hydroxyl (O with 1 H): "OH"
/// - Isolated oxygen with 2 H: "H₂O" (Hill notation)
/// - Bent interior carbon in skeleton: "" (empty)
pub fn atom_display_label(mol: &Molecule, idx: AtomIdx) -> String {
    let label = atom_label_with_h(mol, idx);

    if label.symbol.is_empty() {
        return String::new();
    }

    if label.h_count == 0 {
        return label.symbol;
    }

    // For single-atom molecules, use Hill notation (H first for non-carbon)
    let is_isolated = mol.atom_count() == 1;
    let is_carbon = mol.atom(idx).element.atomic_number() == 6;

    if is_isolated && !is_carbon {
        // Hill notation: H first for non-carbon atoms (e.g., H₂O not OH₂)
        let h_subscript = match label.h_count {
            1 => "H".to_string(),
            2 => "H₂".to_string(),
            3 => "H₃".to_string(),
            4 => "H₄".to_string(),
            5 => "H₅".to_string(),
            n => format!("H{}", n),
        };
        return format!("{}{}", h_subscript, label.symbol);
    }

    // For other cases, element symbol followed by H subscript
    let h_subscript = match label.h_count {
        1 => "H".to_string(),
        2 => "H₂".to_string(),
        3 => "H₃".to_string(),
        4 => "H₄".to_string(),
        5 => "H₅".to_string(),
        n => format!("H{}", n),
    };

    format!("{}{}", label.symbol, h_subscript)
}

/// Escape XML special characters in a label string.
fn escape_xml(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests;

#[cfg(test)]
mod f2_tests;
