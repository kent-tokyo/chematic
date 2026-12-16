//! SVG rendering of chemical reactions.
//!
//! Produces a side-by-side SVG layout:
//!
//! ```text
//!  [mol] + [mol] → [mol] + [mol]
//! ```

use std::collections::HashMap;

use chematic_core::{AtomIdx, BondIdx, BondOrder, Molecule};
use chematic_rxn::Reaction;

use crate::fmath::DetMath;
use crate::layout::{
    BOND_LEN, Layout, Point, compute_layout, compute_layout_with_template, defect_count,
};
use crate::svg::{LabelColors, RenderOptions, render_svg_with_bond_colors};

/// Default reactant colors for [`ReactionDrawOptions::highlight_by_reactant`]
/// (light, distinguishable on white; cycled past the sixth reactant).
pub const DEFAULT_REACTANT_COLORS: [&str; 6] = [
    "#FFB3B3", "#B3D1FF", "#B8F0B8", "#FFD9A8", "#E0C2FF", "#A8EDED",
];

/// Default color of [`ReactionDrawOptions::highlight_reaction_center`].
pub const DEFAULT_REACTION_CENTER_COLOR: &str = "#FF4D4D";

/// What a reaction drawing shows, on top of the per-molecule
/// [`RenderOptions`] every component is drawn with.
#[derive(Debug, Clone)]
pub struct ReactionDrawOptions {
    /// Style of every component (theme, kekulization, …), applied to each
    /// reactant, agent and product alike.
    pub render: RenderOptions,
    /// Draw the agents (the middle part of `reactants>agents>products`)
    /// above the arrow, at [`agent_scale`](Self::agent_scale) size, as
    /// RDKit's `DrawReaction` does. Default `true`.
    pub show_agents: bool,
    /// Size of the agents relative to reactants and products (default 0.6).
    pub agent_scale: f64,
    /// Write each mapped atom's map number beside it. Default `false`.
    pub show_atom_maps: bool,
    /// Color the mapped atoms of each reactant, and the same atoms and
    /// their kept bonds in the products, with that reactant's color
    /// (RDKit's `highlightByReactant`). Default `false`.
    pub highlight_by_reactant: bool,
    /// Colors for [`highlight_by_reactant`](Self::highlight_by_reactant),
    /// cycled by reactant; empty means [`DEFAULT_REACTANT_COLORS`].
    pub reactant_colors: Vec<String>,
    /// Highlight the reaction centre from the atom maps: bonds broken or
    /// changed in the reactants, bonds formed or changed in the products,
    /// and their atoms, plus atoms whose element or charge changes.
    /// Default `false`.
    pub highlight_reaction_center: bool,
    /// Color of the reaction centre (default [`DEFAULT_REACTION_CENTER_COLOR`]).
    pub reaction_center_color: String,
    /// Turn each product so its mapped atoms lie as in the reactant that
    /// gives it the most of them (a proper rotation; mirrored too when the
    /// product has no drawn stereo). Default `true`; without atom maps
    /// nothing moves.
    pub align_products: bool,
}

impl Default for ReactionDrawOptions {
    fn default() -> Self {
        Self {
            render: RenderOptions::default(),
            show_agents: true,
            agent_scale: 0.6,
            show_atom_maps: false,
            highlight_by_reactant: false,
            reactant_colors: Vec::new(),
            highlight_reaction_center: false,
            reaction_center_color: DEFAULT_REACTION_CENTER_COLOR.to_string(),
            align_products: true,
        }
    }
}

/// Render a `Reaction` as a self-contained SVG string using default options.
pub fn depict_reaction_svg(rxn: &Reaction) -> String {
    depict_reaction_svg_opts(rxn, &RenderOptions::default())
}

/// Render a `Reaction` as a self-contained SVG string with custom options.
///
/// The output places reactants to the left of a "→" arrow and products to
/// the right, agents above the arrow.  Each component is laid out
/// independently at the same vertical centre line.  A "+" separator is
/// inserted between components on each side.
pub fn depict_reaction_svg_opts(rxn: &Reaction, opts: &RenderOptions) -> String {
    depict_reaction_svg_prepared(rxn, opts, &|mol| (None, compute_layout(mol)))
}

/// [`depict_reaction_svg_opts`] with each component drawn as `prepare`
/// gives it: an optional replacement molecule (e.g. with stereo wedges) and
/// its layout, in [`compute_layout`] units.
pub fn depict_reaction_svg_prepared(
    rxn: &Reaction,
    opts: &RenderOptions,
    prepare: &dyn Fn(&Molecule) -> (Option<Molecule>, Layout),
) -> String {
    let options = ReactionDrawOptions {
        render: opts.clone(),
        ..ReactionDrawOptions::default()
    };
    depict_reaction_svg_with(rxn, &options, prepare, &|_, _| None)
}

/// One reaction component ready to place: its drawing molecule, layout and
/// highlight colors.
struct Prepared {
    copy: Option<Molecule>,
    layout: Layout,
    atom_colors: HashMap<AtomIdx, String>,
    bond_colors: Vec<(BondIdx, String)>,
}

/// Render a reaction with [`ReactionDrawOptions`]; components are drawn as
/// `prepare` gives them (see [`depict_reaction_svg_prepared`]).
///
/// `restereo` redraws a molecule's stereo on new coordinates (wedges chosen
/// for them), for a product with drawn stereo whose kept atoms are moved
/// onto its reactant's; `None` (or `|_, _| None`) turns such a product as a
/// whole instead.
pub fn depict_reaction_svg_with(
    rxn: &Reaction,
    options: &ReactionDrawOptions,
    prepare: &dyn Fn(&Molecule) -> (Option<Molecule>, Layout),
    restereo: &Restereo,
) -> String {
    let (reactants, agents, products) = prepare_parts(rxn, options, prepare, restereo);
    let render = |mols: &[Molecule], parts: &[Prepared]| -> Vec<Component> {
        mols.iter()
            .zip(parts)
            .map(|(m, p)| render_component(m, p, options))
            .collect()
    };
    assemble(
        &render(&rxn.reactants, &reactants),
        &render(&rxn.agents, &agents),
        &render(&rxn.products, &products),
        options,
    )
}

/// Padding between components, and around the drawing.
const PAD: f64 = BOND_LEN;

/// Every component prepared, products aligned and colored as `options` ask:
/// (reactants, agents, products); no agents unless they are shown.
fn prepare_parts(
    rxn: &Reaction,
    options: &ReactionDrawOptions,
    prepare: &dyn Fn(&Molecule) -> (Option<Molecule>, Layout),
    restereo: &Restereo,
) -> (Vec<Prepared>, Vec<Prepared>, Vec<Prepared>) {
    let prep = |mol: &Molecule| {
        let (copy, layout) = prepare(mol);
        Prepared {
            copy,
            layout,
            atom_colors: HashMap::new(),
            bond_colors: Vec::new(),
        }
    };
    let mut reactants: Vec<Prepared> = rxn.reactants.iter().map(prep).collect();
    let mut products: Vec<Prepared> = rxn.products.iter().map(prep).collect();
    let agents: Vec<Prepared> = if options.show_agents {
        rxn.agents.iter().map(prep).collect()
    } else {
        Vec::new()
    };
    if options.align_products {
        align_products(rxn, &reactants, &mut products, restereo);
    }
    if options.highlight_by_reactant {
        color_by_reactant(rxn, options, &mut reactants, &mut products);
    }
    if options.highlight_reaction_center {
        let color = &options.reaction_center_color;
        let center = reaction_center(rxn);
        for (side, parts) in [
            (&center.reactants, &mut reactants),
            (&center.products, &mut products),
        ] {
            for (m, atoms, bonds) in side {
                let part = &mut parts[*m];
                for &a in atoms {
                    part.atom_colors.insert(a, color.clone());
                }
                part.bond_colors.retain(|(b, _)| !bonds.contains(b));
                part.bond_colors
                    .extend(bonds.iter().map(|&b| (b, color.clone())));
            }
        }
    }
    (reactants, agents, products)
}

/// One component drawn, ready to place.
struct Component {
    svg_inner: String, // SVG content without outer <svg> wrapper
    w: f64,
    h: f64,
    // The content is drawn in layout coordinates: left edge, top and
    // vertical centre of the layout's bounding box.
    min_x: f64,
    min_y: f64,
    mid_y: f64,
}

fn render_component(mol: &Molecule, part: &Prepared, options: &ReactionDrawOptions) -> Component {
    let opts = &options.render;
    let mol = part.copy.as_ref().unwrap_or(mol);
    let layout = &part.layout;
    let (min_x, min_y, max_x, max_y) = layout.bounding_box();
    let (mw, mh) = ((max_x - min_x).max(1.0), (max_y - min_y).max(1.0));
    let mut mol_opts = opts.clone();
    mol_opts
        .atom_color_map
        .extend(part.atom_colors.iter().map(|(a, c)| (*a, c.clone())));
    let mut bond_colors = part.bond_colors.clone();
    bond_colors.sort_by_key(|(b, _)| *b);
    let mol_svg = render_svg_with_bond_colors(
        mol,
        layout,
        &mol_opts,
        &LabelColors::default(),
        &bond_colors,
    );
    // Strip the outer <svg …> wrapper so we can re-embed with a translate.
    let mut inner = strip_svg_wrapper(&mol_svg);
    if options.show_atom_maps {
        inner.push_str(&atom_map_labels(mol, layout, opts.dark));
    }
    Component {
        svg_inner: inner,
        w: mw + PAD,
        h: mh + PAD,
        min_x,
        min_y,
        mid_y: (min_y + max_y) / 2.0,
    }
}

/// Components side by side on one centre line, each in a cell of width
/// `w` with its bounding box centred, so every gap between two boxes, or a
/// box and the edge, is `PAD` wide; "+" between them.
fn emit_components(
    parts: &mut Vec<String>,
    comps: &[Component],
    cursor: &mut f64,
    mid_y: f64,
    ink: &str,
) {
    let sep_w = BOND_LEN; // width of the "+" separator
    for (i, comp) in comps.iter().enumerate() {
        if i > 0 {
            let cx = *cursor + sep_w / 2.0;
            parts.push(format!(
                "<text x=\"{cx:.1}\" y=\"{mid_y:.1}\" text-anchor=\"middle\" dominant-baseline=\"middle\" font-family=\"sans-serif\" font-size=\"18\" fill=\"{ink}\">+</text>"
            ));
            *cursor += sep_w;
        }
        let tx = *cursor + PAD / 2.0 - comp.min_x;
        let ty = mid_y - comp.mid_y;
        parts.push(format!(
            r#"<g transform="translate({tx:.1},{ty:.1})">{}</g>"#,
            comp.svg_inner
        ));
        *cursor += comp.w;
    }
}

/// Agents side by side at `scale`, bottoms on `bottom`, from `left`.
fn emit_agents(parts: &mut Vec<String>, agents: &[Component], left: f64, bottom: f64, scale: f64) {
    let mut ax = left;
    for comp in agents {
        let (w, h) = ((comp.w - PAD) * scale, (comp.h - PAD) * scale);
        let tx = ax - comp.min_x * scale;
        let ty = bottom - h - comp.min_y * scale;
        parts.push(format!(
            r#"<g class="reaction-agent" transform="translate({tx:.1},{ty:.1}) scale({scale:.3})">{}</g>"#,
            comp.svg_inner
        ));
        ax += w + PAD * scale;
    }
}

/// The whole reaction drawing.
fn assemble(
    reactants: &[Component],
    agents: &[Component],
    products: &[Component],
    options: &ReactionDrawOptions,
) -> String {
    let pad = PAD;
    // Arrow and "+" follow the theme, like the bonds.
    let ink = if options.render.dark { "white" } else { "#333" };

    // Agents sit side by side above the arrow, scaled down.
    let scale = options.agent_scale.clamp(0.1, 1.0);
    let agents_w: f64 = agents.iter().map(|c| (c.w - pad) * scale).sum::<f64>()
        + pad * scale * agents.len().saturating_sub(1) as f64;
    let agents_h = agents
        .iter()
        .map(|c| (c.h - pad) * scale)
        .fold(0.0, f64::max);
    let arrow_w = (BOND_LEN * 2.0).max(agents_w + pad);
    let agent_gap = BOND_LEN * 0.3;

    let max_h = reactants
        .iter()
        .chain(products.iter())
        .map(|c| c.h)
        .fold(BOND_LEN * 4.0, f64::max);
    let mut total_h = max_h + pad;
    if !agents.is_empty() {
        total_h = total_h.max(2.0 * (agents_h + agent_gap + pad / 2.0 + scale * FONT_HALF));
    }
    // Components, "+" and arrow share this horizontal centre line.
    let mid_y = total_h / 2.0;

    let mut svg_parts: Vec<String> = Vec::new();
    let mut cursor_x = pad / 2.0;
    emit_components(&mut svg_parts, reactants, &mut cursor_x, mid_y, ink);

    // Reaction arrow
    let arrow_x1 = cursor_x + pad / 2.0;
    let arrow_x2 = arrow_x1 + arrow_w;
    svg_parts.push(format!(
        "<line x1=\"{:.1}\" y1=\"{mid_y:.1}\" x2=\"{:.1}\" y2=\"{mid_y:.1}\" stroke=\"{ink}\" stroke-width=\"2\" marker-end=\"url(#arrowhead)\"/>",
        arrow_x1, arrow_x2
    ));
    // Agents: bottoms on a line just above the arrow, centred over it.
    emit_agents(
        &mut svg_parts,
        agents,
        (arrow_x1 + arrow_x2) / 2.0 - agents_w / 2.0,
        mid_y - agent_gap - scale * FONT_HALF,
        scale,
    );
    cursor_x += pad / 2.0 + arrow_w + pad / 2.0;

    emit_components(&mut svg_parts, products, &mut cursor_x, mid_y, ink);
    cursor_x += pad / 2.0;
    let total_w = cursor_x;

    let defs = format!(
        "<defs><marker id=\"arrowhead\" markerWidth=\"10\" markerHeight=\"7\" refX=\"9\" refY=\"3.5\" orient=\"auto\"><polygon points=\"0 0, 10 3.5, 0 7\" fill=\"{ink}\"/></marker></defs>"
    );
    format!(
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{total_w:.0}" height="{total_h:.0}" viewBox="0 0 {total_w:.1} {total_h:.1}">{defs}{}</svg>"#,
        svg_parts.join("")
    )
}

/// Each component's 2D layout as [`depict_reaction_svg_with`] draws it
/// (before placing it on the canvas), in [`compute_layout`] units: the
/// reactants, agents and products, with products aligned to their mapped
/// reactant when `align_products` is set. RDKit's
/// `Compute2DCoordsForReaction` gives each component its own layout.
pub struct ReactionLayouts {
    pub reactants: Vec<Layout>,
    pub agents: Vec<Layout>,
    pub products: Vec<Layout>,
}

/// The layouts of [`ReactionLayouts`]; components are prepared as in
/// [`depict_reaction_svg_prepared`].
pub fn reaction_layouts(
    rxn: &Reaction,
    align: bool,
    prepare: &dyn Fn(&Molecule) -> (Option<Molecule>, Layout),
    restereo: &Restereo,
) -> ReactionLayouts {
    let prep = |mol: &Molecule| {
        let (copy, layout) = prepare(mol);
        Prepared {
            copy,
            layout,
            atom_colors: HashMap::new(),
            bond_colors: Vec::new(),
        }
    };
    let reactants: Vec<Prepared> = rxn.reactants.iter().map(prep).collect();
    let mut products: Vec<Prepared> = rxn.products.iter().map(prep).collect();
    if align {
        align_products(rxn, &reactants, &mut products, restereo);
    }
    ReactionLayouts {
        reactants: reactants.into_iter().map(|p| p.layout).collect(),
        agents: rxn.agents.iter().map(|m| prepare(m).1).collect(),
        products: products.into_iter().map(|p| p.layout).collect(),
    }
}

/// Half the atom-label font size: labels reach this far past atom centres.
const FONT_HALF: f64 = 6.0;

/// Map numbers of `mol`'s mapped atoms as small text below-right of each atom.
fn atom_map_labels(mol: &Molecule, layout: &Layout, dark: bool) -> String {
    let fill = if dark { "#9ecbff" } else { "#1f5fbf" };
    let mut out = String::new();
    for (idx, atom) in mol.atoms() {
        let Some(map) = atom.atom_map.filter(|&m| m > 0) else {
            continue;
        };
        let p = layout.get(idx);
        out.push_str(&format!(
            "<text class=\"atom-map\" x=\"{:.2}\" y=\"{:.2}\" font-family=\"sans-serif\" font-size=\"8\" text-anchor=\"start\" dominant-baseline=\"hanging\" fill=\"{fill}\">{map}</text>",
            p.x + 6.0,
            p.y + 4.0,
        ));
    }
    out
}

/// Where each atom-map number sits: (component, atom), first occurrence.
fn map_index(mols: &[Molecule]) -> HashMap<u16, (usize, AtomIdx)> {
    let mut index = HashMap::new();
    for (m, mol) in mols.iter().enumerate() {
        for (a, atom) in mol.atoms() {
            if let Some(map) = atom.atom_map.filter(|&m| m > 0) {
                index.entry(map).or_insert((m, a));
            }
        }
    }
    index
}

/// Turns each product onto the reactant that gives it the most mapped atoms
/// (at least two).
/// Redraws a molecule's stereo on given coordinates: the drawing molecule
/// with wedges chosen for `layout`, or `None` when it cannot.
pub type Restereo = dyn Fn(&Molecule, &Layout) -> Option<Molecule>;

/// Bonds drawn as a wedge or hash.
fn wedge_count(mol: &Molecule) -> usize {
    mol.bonds()
        .filter(|(i, _)| {
            matches!(
                crate::drawing_bond_order(mol, *i),
                BondOrder::Up | BondOrder::Down
            )
        })
        .count()
}

fn align_products(
    rxn: &Reaction,
    reactants: &[Prepared],
    products: &mut [Prepared],
    restereo: &Restereo,
) {
    let reactant_maps = map_index(&rxn.reactants);
    for (p, product) in products.iter_mut().enumerate() {
        let mol = &rxn.products[p];
        let mut by_reactant: HashMap<usize, Vec<(AtomIdx, AtomIdx)>> = HashMap::new();
        for (a, atom) in mol.atoms() {
            let Some(&(r, ra)) = atom.atom_map.and_then(|m| reactant_maps.get(&m)) else {
                continue;
            };
            by_reactant.entry(r).or_default().push((a, ra));
        }
        let Some((r, atoms)) = by_reactant
            .into_iter()
            .filter(|(_, atoms)| atoms.len() >= 2)
            .max_by_key(|(r, atoms)| (atoms.len(), std::cmp::Reverse(*r)))
        else {
            continue;
        };
        let reactant = &reactants[r];
        // The kept part takes the reactant's coordinates; drawn stereo is
        // redrawn on them, and kept only when no wedge is lost.
        let kept = kept_core(mol, &rxn.reactants[r], &atoms);
        let fixed: Vec<(AtomIdx, Point)> = kept
            .iter()
            .map(|&(a, ra)| (a, reactant.layout.get(ra)))
            .collect();
        // Never more clashes and crossings than the product's own drawing.
        if kept.len() >= 2
            && let Some(layout) = compute_layout_with_template(mol, &fixed)
            && defect_count(mol, &layout) <= defect_count(mol, &product.layout)
        {
            match &product.copy {
                None => {
                    product.layout = layout;
                    continue;
                }
                Some(copy) => {
                    if let Some(redrawn) = restereo(mol, &layout)
                        && wedge_count(&redrawn) >= wedge_count(copy)
                    {
                        product.copy = Some(redrawn);
                        product.layout = layout;
                        continue;
                    }
                }
            }
        }
        let pairs: Vec<(Point, Point)> = atoms
            .iter()
            .map(|&(a, ra)| (product.layout.get(a), reactant.layout.get(ra)))
            .collect();
        // A mirror image keeps E/Z but not wedges.
        let allow_mirror = product.copy.as_ref().is_none_or(|c| wedge_count(c) == 0);
        if let Some(transform) = best_rotation(&pairs, allow_mirror) {
            for q in &mut product.layout.coords {
                *q = transform.apply(*q);
            }
        }
    }
}

/// The largest set of `atoms` (product atom, reactant atom) connected by
/// product bonds that the reactant has too, when no other product bond
/// joins two of them (a ring the reaction closes would need new geometry).
fn kept_core(
    product: &Molecule,
    reactant: &Molecule,
    atoms: &[(AtomIdx, AtomIdx)],
) -> Vec<(AtomIdx, AtomIdx)> {
    let in_reactant: HashMap<AtomIdx, AtomIdx> = atoms.iter().copied().collect();
    let kept_bond = |a: AtomIdx, b: AtomIdx| {
        reactant
            .bond_between(in_reactant[&a], in_reactant[&b])
            .is_some()
    };
    let mut best: Vec<AtomIdx> = Vec::new();
    let mut seen: std::collections::HashSet<AtomIdx> = std::collections::HashSet::new();
    let mut starts: Vec<AtomIdx> = in_reactant.keys().copied().collect();
    starts.sort_unstable();
    for start in starts {
        if !seen.insert(start) {
            continue;
        }
        let mut part = vec![start];
        let mut k = 0;
        while k < part.len() {
            let a = part[k];
            k += 1;
            for (b, _) in product.neighbors(a) {
                if in_reactant.contains_key(&b) && kept_bond(a, b) && seen.insert(b) {
                    part.push(b);
                }
            }
        }
        if part.len() > best.len() {
            best = part;
        }
    }
    let members: std::collections::HashSet<AtomIdx> = best.iter().copied().collect();
    let closes_ring = product.bonds().any(|(_, b)| {
        members.contains(&b.atom1) && members.contains(&b.atom2) && !kept_bond(b.atom1, b.atom2)
    });
    if closes_ring {
        return Vec::new();
    }
    best.sort_unstable();
    best.into_iter().map(|a| (a, in_reactant[&a])).collect()
}

/// A rotation (optionally after a mirror x → −x) about the origin.
#[derive(Debug, Clone, Copy)]
struct Turn {
    mirror: bool,
    cos: f64,
    sin: f64,
}

impl Turn {
    fn apply(&self, p: Point) -> Point {
        let x = if self.mirror { -p.x } else { p.x };
        Point::new(self.cos * x - self.sin * p.y, self.sin * x + self.cos * p.y)
    }
}

/// The rotation (and mirror, when allowed and better) taking the first
/// points of `pairs` closest onto the second, both centred (2D Kabsch).
fn best_rotation(pairs: &[(Point, Point)], allow_mirror: bool) -> Option<Turn> {
    let n = pairs.len() as f64;
    let centre = |f: &dyn Fn(&(Point, Point)) -> Point| {
        let (sx, sy) = pairs
            .iter()
            .map(f)
            .fold((0.0, 0.0), |(x, y), p| (x + p.x, y + p.y));
        Point::new(sx / n, sy / n)
    };
    let (cp, cq) = (centre(&|pr| pr.0), centre(&|pr| pr.1));
    let fit = |mirror: bool| {
        let (mut h, mut k) = (0.0, 0.0);
        for (p, q) in pairs {
            let px = if mirror { -(p.x - cp.x) } else { p.x - cp.x };
            let (py, qx, qy) = (p.y - cp.y, q.x - cq.x, q.y - cq.y);
            h += px * qx + py * qy;
            k += px * qy - py * qx;
        }
        let norm = h.dhypot(k);
        // `norm` is the summed overlap after the best turn: larger fits better.
        (norm > 1e-9).then(|| {
            (
                norm,
                Turn {
                    mirror,
                    cos: h / norm,
                    sin: k / norm,
                },
            )
        })
    };
    let plain = fit(false);
    let mirrored = if allow_mirror { fit(true) } else { None };
    match (plain, mirrored) {
        (Some(a), Some(b)) => Some(if b.0 > a.0 + 1e-6 { b.1 } else { a.1 }),
        (a, b) => a.or(b).map(|x| x.1),
    }
}

fn color_by_reactant(
    rxn: &Reaction,
    options: &ReactionDrawOptions,
    reactants: &mut [Prepared],
    products: &mut [Prepared],
) {
    let palette: Vec<String> = if options.reactant_colors.is_empty() {
        DEFAULT_REACTANT_COLORS
            .iter()
            .map(|c| c.to_string())
            .collect()
    } else {
        options.reactant_colors.clone()
    };
    let color = |r: usize| palette[r % palette.len()].clone();
    let reactant_maps = map_index(&rxn.reactants);
    for (r, (mol, part)) in rxn.reactants.iter().zip(reactants.iter_mut()).enumerate() {
        let mapped = |a: AtomIdx| mol.atom(a).atom_map.is_some_and(|m| m > 0);
        for (a, _) in mol.atoms() {
            if mapped(a) {
                part.atom_colors.insert(a, color(r));
            }
        }
        for (b, bond) in mol.bonds() {
            if mapped(bond.atom1) && mapped(bond.atom2) {
                part.bond_colors.push((b, color(r)));
            }
        }
    }
    for (mol, part) in rxn.products.iter().zip(products.iter_mut()) {
        let origin = |a: AtomIdx| {
            mol.atom(a)
                .atom_map
                .and_then(|m| reactant_maps.get(&m))
                .copied()
        };
        for (a, _) in mol.atoms() {
            if let Some((r, _)) = origin(a) {
                part.atom_colors.insert(a, color(r));
            }
        }
        for (b, bond) in mol.bonds() {
            if let (Some((r1, a1)), Some((r2, a2))) = (origin(bond.atom1), origin(bond.atom2))
                && r1 == r2
                && rxn.reactants[r1].bond_between(a1, a2).is_some()
            {
                part.bond_colors.push((b, color(r1)));
            }
        }
    }
}

/// Atoms and bonds to highlight, per component: (component, atoms, bonds).
type CenterSide = Vec<(usize, Vec<AtomIdx>, Vec<BondIdx>)>;

struct Center {
    reactants: CenterSide,
    products: CenterSide,
}

/// Bond order as drawn for comparison: E/Z marks are single bonds.
fn plain_order(order: BondOrder) -> BondOrder {
    match order {
        BondOrder::Up | BondOrder::Down => BondOrder::Single,
        o => o,
    }
}

/// The reaction centre from atom maps (see
/// [`ReactionDrawOptions::highlight_reaction_center`]). A bond with one
/// mapped and one unmapped end counts as broken (reactants) or formed
/// (products); bonds between unmapped atoms are not judged.
fn reaction_center(rxn: &Reaction) -> Center {
    let side = |mols: &[Molecule], other: &[Molecule]| -> CenterSide {
        let other_maps = map_index(other);
        let mut out = Vec::new();
        for (m, mol) in mols.iter().enumerate() {
            let map_of = |a: AtomIdx| mol.atom(a).atom_map.filter(|&x| x > 0);
            let mut atoms = std::collections::BTreeSet::new();
            let mut bonds = Vec::new();
            for (b, bond) in mol.bonds() {
                let (m1, m2) = (map_of(bond.atom1), map_of(bond.atom2));
                let changed = match (m1, m2) {
                    (Some(x), Some(y)) => match (other_maps.get(&x), other_maps.get(&y)) {
                        (Some(&(o1, a1)), Some(&(o2, a2))) => {
                            o1 != o2
                                || other[o1].bond_between(a1, a2).is_none_or(|(_, ob)| {
                                    plain_order(ob.order) != plain_order(bond.order)
                                })
                        }
                        // A mapped atom missing on the other side: not judged.
                        _ => false,
                    },
                    (Some(x), None) | (None, Some(x)) => other_maps.contains_key(&x),
                    (None, None) => false,
                };
                if changed {
                    bonds.push(b);
                    atoms.insert(bond.atom1);
                    atoms.insert(bond.atom2);
                }
            }
            for (a, atom) in mol.atoms() {
                if let Some(&(o, oa)) = map_of(a).and_then(|x| other_maps.get(&x)) {
                    let before = other[o].atom(oa);
                    if before.element != atom.element || before.charge != atom.charge {
                        atoms.insert(a);
                    }
                }
            }
            if !atoms.is_empty() || !bonds.is_empty() {
                out.push((m, atoms.into_iter().collect(), bonds));
            }
        }
        out
    };
    Center {
        reactants: side(&rxn.reactants, &rxn.products),
        products: side(&rxn.products, &rxn.reactants),
    }
}

// ---------------------------------------------------------------------------
// Helper: strip the outer <svg …> … </svg> tags
// ---------------------------------------------------------------------------

fn strip_svg_wrapper(svg: &str) -> String {
    // Find the first `>` that closes the opening <svg …> tag.
    let start = svg.find('>').map(|i| i + 1).unwrap_or(0);
    let end = svg.rfind("</svg>").unwrap_or(svg.len());
    svg[start..end].to_string()
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_rxn::parse_reaction;

    #[test]
    fn test_depict_reaction_svg_produces_svg() {
        let rxn = parse_reaction("CC>>CCO").unwrap();
        let svg = depict_reaction_svg(&rxn);
        assert!(svg.starts_with("<svg"), "must start with <svg");
        assert!(svg.ends_with("</svg>"), "must end with </svg>");
        assert!(svg.contains("arrowhead"), "must contain arrow marker");
    }

    #[test]
    fn test_depict_reaction_svg_two_reactants() {
        let rxn = parse_reaction("CC.N>>CCN").unwrap();
        let svg = depict_reaction_svg(&rxn);
        assert!(svg.contains('+'), "must contain '+' separator");
    }

    /// Value of the first `name="…"` attribute after `from`.
    fn attr(svg: &str, from: &str, name: &str) -> f64 {
        let rest = &svg[svg.find(from).unwrap()..];
        let key = format!(" {name}=\"");
        let rest = &rest[rest.find(&key).unwrap() + key.len()..];
        rest[..rest.find('"').unwrap()].parse().unwrap()
    }

    /// Attribute of the reaction arrow (bonds are `<line>`s too).
    fn arrow(svg: &str, name: &str) -> f64 {
        let end = svg.find("marker-end").unwrap();
        attr(&svg[svg[..end].rfind("<line").unwrap()..], "<line", name)
    }

    /// Each component's layout bounding box on the canvas, in drawing order.
    fn placed_boxes(rxn: &Reaction, svg: &str) -> Vec<(f64, f64, f64, f64)> {
        let mols: Vec<_> = rxn.reactants.iter().chain(&rxn.products).collect();
        let translations: Vec<(f64, f64)> = svg
            .match_indices("translate(")
            .map(|(i, _)| {
                let rest = &svg[i + "translate(".len()..];
                let (x, y) = rest[..rest.find(')').unwrap()].split_once(',').unwrap();
                (x.parse().unwrap(), y.parse().unwrap())
            })
            .collect();
        assert_eq!(translations.len(), mols.len());
        mols.iter()
            .zip(translations)
            .map(|(mol, (tx, ty))| {
                let (min_x, min_y, max_x, max_y) = compute_layout(mol).bounding_box();
                (tx + min_x, ty + min_y, tx + max_x, ty + max_y)
            })
            .collect()
    }

    /// Esterification: each component has atoms at negative layout
    /// coordinates and labels on its edges.
    const ESTERIFICATION: &str = "CC(=O)O.OCC>>CC(=O)OCC.O";

    #[test]
    fn components_are_inside_the_canvas_and_centred_on_the_arrow() {
        let rxn = parse_reaction(ESTERIFICATION).unwrap();
        let svg = depict_reaction_svg(&rxn);
        let (w, h) = (attr(&svg, "<svg", "width"), attr(&svg, "<svg", "height"));
        let arrow_y = arrow(&svg, "y1");
        for (left, top, right, bottom) in placed_boxes(&rxn, &svg) {
            // Labels reach about FONT_SIZE / 2 past the atom centres.
            assert!(
                left >= 10.0 && right <= w - 10.0,
                "x {left:.1}..{right:.1}, width {w}"
            );
            assert!(
                top >= 10.0 && bottom <= h - 10.0,
                "y {top:.1}..{bottom:.1}, height {h}"
            );
            let centre = (top + bottom) / 2.0;
            assert!(
                (centre - arrow_y).abs() < 0.2,
                "centre {centre:.1}, arrow at {arrow_y}"
            );
        }
    }

    #[test]
    fn separators_sit_midway_between_components() {
        let rxn = parse_reaction(ESTERIFICATION).unwrap();
        let svg = depict_reaction_svg(&rxn);
        let boxes = placed_boxes(&rxn, &svg);
        let arrow_mid = (arrow(&svg, "x1") + arrow(&svg, "x2")) / 2.0;
        let plus: Vec<f64> = svg
            .match_indices(">+</text>")
            .map(|(i, _)| attr(&svg[svg[..i].rfind("<text").unwrap()..], "<text", "x"))
            .collect();
        assert_eq!(plus.len(), 2);
        for (left_edge, mid, right_edge) in [
            (boxes[0].2, plus[0], boxes[1].0),
            (boxes[1].2, arrow_mid, boxes[2].0),
            (boxes[2].2, plus[1], boxes[3].0),
        ] {
            let (before, after) = (mid - left_edge, right_edge - mid);
            assert!(
                (before - after).abs() < 0.2,
                "{before:.1} before, {after:.1} after"
            );
        }
    }

    #[test]
    fn plus_names_a_font_and_dark_theme_recolours_arrow_and_plus() {
        let rxn = parse_reaction(ESTERIFICATION).unwrap();
        let svg = depict_reaction_svg(&rxn);
        // As for atom labels: a renderer without a default font draws nothing.
        assert!(
            svg.contains("font-family=\"sans-serif\" font-size=\"18\""),
            "{svg}"
        );
        let dark = RenderOptions {
            dark: true,
            background: "transparent".into(),
            ..RenderOptions::default()
        };
        let svg = depict_reaction_svg_opts(&rxn, &dark);
        assert!(!svg.contains("#333"), "{svg}");
        assert!(svg.contains("stroke=\"white\" stroke-width=\"2\""), "{svg}");
    }

    /// Mapped Fischer esterification with an acid catalyst as agent.
    const MAPPED: &str = "[CH3:1][C:2](=[O:3])[OH:4].[OH:5][CH2:6][CH3:7]>[H+]>[CH3:1][C:2](=[O:3])[O:5][CH2:6][CH3:7].[OH2:4]";

    fn with(f: impl FnOnce(&mut ReactionDrawOptions)) -> ReactionDrawOptions {
        let mut o = ReactionDrawOptions::default();
        f(&mut o);
        o
    }

    fn draw(rxn: &str, o: &ReactionDrawOptions) -> String {
        let rxn = parse_reaction(rxn).unwrap();
        depict_reaction_svg_with(&rxn, o, &|m| (None, compute_layout(m)), &|_, _| None)
    }

    #[test]
    fn agents_are_drawn_above_the_arrow_inside_the_canvas() {
        let svg = draw(MAPPED, &ReactionDrawOptions::default());
        assert_eq!(svg.matches("class=\"reaction-agent\"").count(), 1, "{svg}");
        let g = &svg[svg.find("class=\"reaction-agent\"").unwrap()..];
        let rest = &g[g.find("translate(").unwrap() + "translate(".len()..];
        let (x, y) = rest[..rest.find(')').unwrap()].split_once(',').unwrap();
        let (x, y): (f64, f64) = (x.parse().unwrap(), y.parse().unwrap());
        let (x1, x2, ay) = (arrow(&svg, "x1"), arrow(&svg, "x2"), arrow(&svg, "y1"));
        // A one-atom agent: its label is centred at the translation.
        assert!(x > x1 && x < x2, "agent x {x}, arrow {x1}..{x2}");
        assert!(y < ay && y > 0.0, "agent y {y}, arrow y {ay}");
        let hidden = draw(MAPPED, &with(|o| o.show_agents = false));
        assert!(!hidden.contains("reaction-agent"));
        // Without agents the default drawing is unchanged by them.
        let plain = "CC(=O)O.OCC>>CC(=O)OCC.O";
        assert_eq!(
            draw(plain, &ReactionDrawOptions::default()),
            depict_reaction_svg(&parse_reaction(plain).unwrap())
        );
    }

    #[test]
    fn wide_agents_lengthen_the_arrow() {
        let short = draw("CC>N>CN", &ReactionDrawOptions::default());
        let long = draw(
            "CC>CCCCCCCCCCCC.CCCCCCCCCC>CN",
            &ReactionDrawOptions::default(),
        );
        let len = |svg: &str| arrow(svg, "x2") - arrow(svg, "x1");
        assert!(
            len(&long) > len(&short) + BOND_LEN,
            "{} vs {}",
            len(&long),
            len(&short)
        );
    }

    #[test]
    fn atom_maps_are_labelled_on_request() {
        assert!(!draw(MAPPED, &ReactionDrawOptions::default()).contains("atom-map"));
        let svg = draw(MAPPED, &with(|o| o.show_atom_maps = true));
        // 7 reactant atoms + 7 product atoms; the agent has none.
        assert_eq!(svg.matches("class=\"atom-map\"").count(), 14, "{svg}");
        assert!(svg.contains(">7</text>"));
        let dark = draw(
            MAPPED,
            &with(|o| {
                o.show_atom_maps = true;
                o.render.dark = true;
            }),
        );
        assert!(dark.contains("#9ecbff"));
    }

    #[test]
    fn highlight_by_reactant_colors_atoms_and_kept_bonds() {
        let svg = draw(MAPPED, &with(|o| o.highlight_by_reactant = true));
        let [acid, alcohol] = [DEFAULT_REACTANT_COLORS[0], DEFAULT_REACTANT_COLORS[1]];
        let circles = |c: &str| svg.matches(&format!("fill=\"{c}\" opacity")).count();
        // Each mapped atom twice: in its reactant and in a product.
        assert_eq!(circles(acid), 8, "{svg}");
        assert_eq!(circles(alcohol), 6, "{svg}");
        let underlays = |c: &str| {
            svg.matches(&format!("stroke=\"{c}\" stroke-width=\"8.0\""))
                .count()
        };
        // Acid: 3 bonds; ester keeps C-C and C=O (C-O4 broken). Alcohol: 2 + 2.
        assert_eq!(underlays(acid), 5, "{svg}");
        assert_eq!(underlays(alcohol), 4, "{svg}");
        let custom = draw(
            MAPPED,
            &with(|o| {
                o.highlight_by_reactant = true;
                o.reactant_colors = vec!["#123456".into()];
            }),
        );
        assert_eq!(custom.matches("fill=\"#123456\" opacity").count(), 14);
    }

    #[test]
    fn reaction_center_marks_broken_and_formed_bonds() {
        let svg = draw(MAPPED, &with(|o| o.highlight_reaction_center = true));
        let c = DEFAULT_REACTION_CENTER_COLOR;
        // Broken C2-O4 in the acid, formed C2-O5 in the ester.
        assert_eq!(
            svg.matches(&format!("stroke=\"{c}\" stroke-width=\"8.0\""))
                .count(),
            2,
            "{svg}"
        );
        assert_eq!(
            svg.matches(&format!("fill=\"{c}\" opacity")).count(),
            4,
            "{svg}"
        );
        // Bond-order change and charge change.
        let rxn = parse_reaction("[CH2:1]=[CH2:2].[H:3][Br:4]>>[CH3:1][CH2:2][Br:4]").unwrap();
        let center = reaction_center(&rxn);
        let (m, atoms, bonds) = &center.reactants[0];
        assert_eq!((*m, atoms.len(), bonds.len()), (0, 2, 1));
        let rxn = parse_reaction("[NH3:1]>>[NH4+:1]").unwrap();
        let center = reaction_center(&rxn);
        assert_eq!(center.reactants[0].1, vec![AtomIdx(0)]);
        // Both colorings: the centre color wins on its bonds.
        let both = draw(
            MAPPED,
            &with(|o| {
                o.highlight_by_reactant = true;
                o.highlight_reaction_center = true;
            }),
        );
        assert_eq!(
            both.matches(&format!("stroke=\"{c}\" stroke-width=\"8.0\""))
                .count(),
            2
        );
        // Unmapped reactions have no centre.
        let none = parse_reaction("CC>>CO").unwrap();
        assert!(reaction_center(&none).reactants.is_empty());
    }

    /// RMS distance between a product's mapped atoms and their reactant
    /// atoms, after centring both (no turning).
    fn mapped_misfit(rxn: &Reaction, reactant: &Layout, product: &Layout) -> f64 {
        let r = &rxn.reactants[0];
        let p = &rxn.products[0];
        let mut pairs = Vec::new();
        for (a, atom) in p.atoms() {
            if let Some((ra, _)) = r
                .atoms()
                .find(|(_, x)| x.atom_map == atom.atom_map && atom.atom_map.is_some())
            {
                pairs.push((product.get(a), reactant.get(ra)));
            }
        }
        let n = pairs.len() as f64;
        let c = |f: fn(&(Point, Point)) -> Point| {
            let s = pairs
                .iter()
                .map(f)
                .fold((0.0, 0.0), |s, p| (s.0 + p.x, s.1 + p.y));
            Point::new(s.0 / n, s.1 / n)
        };
        let (cp, cq) = (c(|x| x.0), c(|x| x.1));
        (pairs
            .iter()
            .map(|(p, q)| {
                ((p.x - cp.x) - (q.x - cq.x)).powi(2) + ((p.y - cp.y) - (q.y - cq.y)).powi(2)
            })
            .sum::<f64>()
            / n)
            .sqrt()
    }

    #[test]
    fn products_turn_onto_their_reactant() {
        // Product written from the other end so its own layout is turned.
        let rxn = parse_reaction(
            "[CH3:1][CH2:2][CH2:3][CH2:4][C:5](=[O:6])[OH:7]>>[NH2:8][C:5](=[O:6])[CH2:4][CH2:3][CH2:2][CH3:1]",
        )
        .unwrap();
        let prep = |m: &Molecule| Prepared {
            copy: None,
            layout: compute_layout(m),
            atom_colors: HashMap::new(),
            bond_colors: Vec::new(),
        };
        let reactants: Vec<Prepared> = rxn.reactants.iter().map(prep).collect();
        let mut products: Vec<Prepared> = rxn.products.iter().map(prep).collect();
        let before = mapped_misfit(&rxn, &reactants[0].layout, &products[0].layout);
        align_products(&rxn, &reactants, &mut products, &|_, _| None);
        let after = mapped_misfit(&rxn, &reactants[0].layout, &products[0].layout);
        // The chains zigzag in their own phase, so only the turn is fixed.
        assert!(
            after < 0.3 * BOND_LEN && after * 5.0 < before,
            "misfit {before:.2} -> {after:.2}"
        );
        // Bond lengths are kept.
        let p = &rxn.products[0];
        for (_, b) in p.bonds() {
            let d = products[0]
                .layout
                .get(b.atom1)
                .dist(&products[0].layout.get(b.atom2));
            assert!((d - BOND_LEN).abs() < 1.0, "{d}");
        }
        // The whole drawing turns the product too, and can be told not to.
        let s = "[CH3:1][CH2:2][CH2:3][CH2:4][C:5](=[O:6])[OH:7]>>[NH2:8][C:5](=[O:6])[CH2:4][CH2:3][CH2:2][CH3:1]";
        assert_ne!(
            draw(s, &ReactionDrawOptions::default()),
            draw(s, &with(|o| o.align_products = false))
        );
    }

    #[test]
    fn stereo_products_are_turned_but_never_mirrored() {
        let pairs = [
            (Point::new(0.0, 0.0), Point::new(0.0, 0.0)),
            (Point::new(1.0, 0.0), Point::new(-1.0, 0.0)),
            (Point::new(0.0, 1.0), Point::new(0.0, 1.0)),
        ];
        let mirrored = best_rotation(&pairs, true).unwrap();
        assert!(mirrored.mirror);
        let turned = best_rotation(&pairs, false).unwrap();
        assert!(!turned.mirror);
        // Coincident points give no turn.
        let same = [(Point::new(1.0, 1.0), Point::new(2.0, 2.0)); 2];
        assert!(best_rotation(&same, false).is_none());
        // A product drawn with stereo keeps its handedness.
        let rxn = parse_reaction(
            "[CH3:1][C@H:2]([OH:3])[CH2:4][CH3:5]>>[CH3:5][CH2:4][C@@H:2]([CH3:1])[OH:3]",
        )
        .unwrap();
        let reactants = vec![Prepared {
            copy: None,
            layout: compute_layout(&rxn.reactants[0]),
            atom_colors: HashMap::new(),
            bond_colors: Vec::new(),
        }];
        // The drawing copy has a wedge (C2 -> C1).
        let mut wedged = rxn.products[0].clone();
        let (b, _) = wedged.bond_between(AtomIdx(2), AtomIdx(3)).unwrap();
        wedged.set_bond_order(b, BondOrder::Up);
        assert_eq!(wedge_count(&wedged), 1);
        let mut products = vec![Prepared {
            copy: Some(wedged),
            layout: compute_layout(&rxn.products[0]),
            atom_colors: HashMap::new(),
            bond_colors: Vec::new(),
        }];
        let signed_area = |l: &Layout| {
            let (a, b, c) = (l.get(AtomIdx(0)), l.get(AtomIdx(1)), l.get(AtomIdx(2)));
            (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)
        };
        let before = signed_area(&products[0].layout);
        align_products(&rxn, &reactants, &mut products, &|_, _| None);
        let after = signed_area(&products[0].layout);
        assert!(before * after > 0.0, "{before} {after}");
    }

    #[test]
    fn ring_closures_and_stereo_fall_back_to_turning() {
        // Cyclisation: the new C1-O6 bond joins two kept atoms.
        let rxn = parse_reaction(
            "[OH:6][CH2:5][CH2:4][CH2:3][CH2:2][Br:1]>>[CH2:2]1[CH2:3][CH2:4][CH2:5][O:6]1",
        )
        .unwrap();
        let atoms: Vec<(AtomIdx, AtomIdx)> = (0..5).map(|i| (AtomIdx(i), AtomIdx(4 - i))).collect();
        assert!(kept_core(&rxn.products[0], &rxn.reactants[0], &atoms).is_empty());
        let prep = |m: &Molecule| Prepared {
            copy: None,
            layout: compute_layout(m),
            atom_colors: HashMap::new(),
            bond_colors: Vec::new(),
        };
        let reactants: Vec<Prepared> = rxn.reactants.iter().map(prep).collect();
        let mut products: Vec<Prepared> = rxn.products.iter().map(prep).collect();
        let own = products[0].layout.coords.clone();
        align_products(&rxn, &reactants, &mut products, &|_, _| None);
        // Turned as a whole: bond lengths and ring shape kept.
        let l = &products[0].layout;
        for (i, j) in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)] {
            let before = own[i].dist(&own[j]);
            let after = l.coords[i].dist(&l.coords[j]);
            assert!((before - after).abs() < 1e-6);
        }
        // Kept core: the largest connected kept part.
        let rxn = parse_reaction(
            "[CH3:1][CH2:2][O:3][CH2:4][CH3:5]>>[CH3:1][CH2:2][OH:3].[CH3:5][CH2:4][Cl:6]",
        )
        .unwrap();
        let core = kept_core(
            &rxn.products[0],
            &rxn.reactants[0],
            &[
                (AtomIdx(0), AtomIdx(0)),
                (AtomIdx(1), AtomIdx(1)),
                (AtomIdx(2), AtomIdx(2)),
            ],
        );
        assert_eq!(core.len(), 3);
    }

    #[test]
    fn reaction_layouts_match_the_drawing() {
        let rxn = parse_reaction(MAPPED).unwrap();
        let plain = |m: &Molecule| (None, compute_layout(m));
        let l = reaction_layouts(&rxn, true, &plain, &|_, _| None);
        assert_eq!(
            (l.reactants.len(), l.agents.len(), l.products.len()),
            (2, 1, 2)
        );
        // Ester's acid part sits where the acid has it.
        let (acid, ester) = (&l.reactants[0], &l.products[0]);
        for (r, p) in [(0, 0), (1, 1), (2, 2)] {
            assert!(acid.get(AtomIdx(r)).dist(&ester.get(AtomIdx(p))) < 1e-6);
        }
        let unaligned = reaction_layouts(&rxn, false, &plain, &|_, _| None);
        assert_eq!(
            unaligned.products[0].coords,
            compute_layout(&rxn.products[0]).coords
        );
    }

    #[test]
    fn stereo_products_take_the_template_when_restereo_keeps_wedges() {
        let rxn = parse_reaction(
            "[CH3:1][CH2:2][CH2:3][C@H:4]([OH:5])[CH3:6]>>[CH3:1][CH2:2][CH2:3][C@H:4]([O:5][CH3:7])[CH3:6]",
        )
        .unwrap();
        let prep = |m: &Molecule, wedges: usize| {
            let mut copy = m.clone();
            for (b, _) in m.bonds().take(wedges) {
                copy.set_bond_order(b, BondOrder::Up);
            }
            Prepared {
                copy: Some(copy),
                layout: compute_layout(m),
                atom_colors: HashMap::new(),
                bond_colors: Vec::new(),
            }
        };
        let reactants = vec![prep(&rxn.reactants[0], 0)];
        // A redraw with as many wedges is taken: kept atoms on the reactant's.
        let one_wedge = |m: &Molecule, _: &Layout| {
            let mut c = m.clone();
            let (b, _) = c.bond_between(AtomIdx(3), AtomIdx(4)).unwrap();
            c.set_bond_order(b, BondOrder::Up);
            Some(c)
        };
        let mut products = vec![prep(&rxn.products[0], 1)];
        align_products(&rxn, &reactants, &mut products, &one_wedge);
        for i in 0..5 {
            assert!(
                products[0]
                    .layout
                    .get(AtomIdx(i))
                    .dist(&reactants[0].layout.get(AtomIdx(i)))
                    < 1e-6
            );
        }
        assert_eq!(wedge_count(products[0].copy.as_ref().unwrap()), 1);
        // A redraw that loses a wedge is refused: the product is only turned.
        let mut products = vec![prep(&rxn.products[0], 2)];
        let own = products[0].layout.coords.clone();
        align_products(&rxn, &reactants, &mut products, &one_wedge);
        assert_eq!(wedge_count(products[0].copy.as_ref().unwrap()), 2);
        let d = |l: &[Point]| l[0].dist(&l[5]);
        assert!((d(&own) - d(&products[0].layout.coords)).abs() < 1e-6);
    }
}
