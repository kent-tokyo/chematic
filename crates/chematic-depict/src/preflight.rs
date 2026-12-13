//! Deterministic, conservative publication checks for SVG consumers.
//!
//! This catches malformed geometry, obvious clipping/overlap, and crossings before
//! publication. It is not a substitute for pixel inspection by the target renderer.

use crate::{Layout, Point, RenderOptions, detect_crossings, svg::atom_label};
use chematic_core::Molecule;
use serde::{Deserialize, Serialize};

const LABEL_HALF_W: f64 = 8.0;
const LABEL_HALF_H: f64 = 7.0;
const ATOM_RADIUS: f64 = 6.0;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PreflightCode {
    NonFiniteGeometry,
    NegativeStyle,
    ClippedAtom,
    ClippedBond,
    ClippedLabel,
    AtomOverlap,
    LabelOverlap,
    CrossingBond,
    DegenerateBond,
    ResourceLimit,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PreflightDiagnostic {
    pub code: PreflightCode,
    pub path: String,
    pub message: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PreflightStyle {
    pub font_family: String,
    pub font_size: f64,
    pub bond_width: f64,
    pub padding: f64,
    pub viewport_width: u32,
    pub viewport_height: u32,
    pub font_metrics: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PreflightLimits {
    pub max_atoms: usize,
    pub max_bonds: usize,
    pub max_labels: usize,
}

impl Default for PreflightLimits {
    fn default() -> Self {
        Self {
            max_atoms: 10_000,
            max_bonds: 20_000,
            max_labels: 10_000,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PreflightReport {
    pub schema_version: u32,
    pub ready: bool,
    pub diagnostics: Vec<PreflightDiagnostic>,
    pub style: PreflightStyle,
    /// Non-cryptographic input fingerprint. Values can change between releases;
    /// they are not proof that two SVG renderings are identical.
    pub fingerprint: String,
}

/// Run deterministic conservative checks over a molecule and its layout.
pub fn preflight_svg(
    mol: &Molecule,
    layout: &Layout,
    opts: &RenderOptions,
    limits: &PreflightLimits,
) -> PreflightReport {
    let style = effective_style(layout, opts);
    let mut diagnostics = Vec::new();
    let labels = display_labels(mol, layout);
    check_preflight_limits(mol, layout, &style, limits, labels.len(), &mut diagnostics);
    check_finite_coordinates(layout, &mut diagnostics);
    if geometry_is_complete(mol, layout) && style.padding.is_finite() {
        let (min_x, min_y, max_x, max_y) = layout.bounding_box();
        let values = [
            min_x - style.padding,
            min_y - style.padding,
            (max_x - min_x).max(crate::BOND_LEN) + 2.0 * style.padding,
            (max_y - min_y).max(crate::BOND_LEN) + 2.0 * style.padding,
        ];
        if values.iter().any(|v| !v.is_finite()) {
            diagnostic(
                &mut diagnostics,
                PreflightCode::NonFiniteGeometry,
                "layout.viewBox".into(),
                "SVG viewBox must be finite",
            );
        }
    }
    // The detailed overlap and crossing checks can be quadratic. Once any
    // resource limit is exceeded, do not run them on the oversized input.
    if geometry_is_complete(mol, layout)
        && !diagnostics.iter().any(|d| {
            matches!(
                d.code,
                PreflightCode::ResourceLimit | PreflightCode::NonFiniteGeometry
            )
        })
    {
        check_complete_geometry(mol, layout, &style, &labels, &mut diagnostics);
    }
    let fingerprint = fingerprint(mol, layout, &style, opts);
    PreflightReport {
        schema_version: 1,
        ready: diagnostics.is_empty(),
        diagnostics,
        style,
        fingerprint,
    }
}

type DisplayLabel = (usize, Point, String);

fn diagnostic(
    diagnostics: &mut Vec<PreflightDiagnostic>,
    code: PreflightCode,
    path: String,
    message: &str,
) {
    diagnostics.push(PreflightDiagnostic {
        code,
        path,
        message: message.to_string(),
    });
}

fn display_labels(mol: &Molecule, layout: &Layout) -> Vec<DisplayLabel> {
    mol.atoms()
        .filter_map(|(idx, _)| {
            layout
                .coords
                .get(idx.0 as usize)
                .copied()
                .map(|point| (idx.0 as usize, point, atom_label(mol, layout, idx)))
        })
        .filter(|(_, _, label)| !label.is_empty())
        .collect()
}

fn check_preflight_limits(
    mol: &Molecule,
    layout: &Layout,
    style: &PreflightStyle,
    limits: &PreflightLimits,
    label_count: usize,
    diagnostics: &mut Vec<PreflightDiagnostic>,
) {
    if mol.atom_count() > limits.max_atoms {
        diagnostic(
            diagnostics,
            PreflightCode::ResourceLimit,
            "molecule.atoms".into(),
            "atom count exceeds limit",
        );
    }
    if mol.bond_count() > limits.max_bonds {
        diagnostic(
            diagnostics,
            PreflightCode::ResourceLimit,
            "molecule.bonds".into(),
            "bond count exceeds limit",
        );
    }
    if layout.coords.len() != mol.atom_count() {
        diagnostic(
            diagnostics,
            PreflightCode::ResourceLimit,
            "layout.coords".into(),
            "layout coordinate count does not match atom count",
        );
    }
    if !style.padding.is_finite()
        || style.padding < 0.0
        || style.font_size <= 0.0
        || style.bond_width <= 0.0
    {
        diagnostic(
            diagnostics,
            PreflightCode::NegativeStyle,
            "style".into(),
            "style values must be finite and positive",
        );
    }
    if style.viewport_width == 0 || style.viewport_height == 0 {
        diagnostic(
            diagnostics,
            PreflightCode::NegativeStyle,
            "style.viewport".into(),
            "SVG viewport dimensions must be positive",
        );
    }
    if label_count > limits.max_labels {
        diagnostic(
            diagnostics,
            PreflightCode::ResourceLimit,
            "molecule.labels".into(),
            "label count exceeds limit",
        );
    }
}

fn check_finite_coordinates(layout: &Layout, diagnostics: &mut Vec<PreflightDiagnostic>) {
    for (index, point) in layout.coords.iter().enumerate() {
        if !point.x.is_finite() || !point.y.is_finite() {
            diagnostic(
                diagnostics,
                PreflightCode::NonFiniteGeometry,
                format!("atoms[{index}].geometry"),
                "atom coordinates must be finite",
            );
        }
    }
}

fn geometry_is_complete(mol: &Molecule, layout: &Layout) -> bool {
    layout.coords.len() == mol.atom_count()
        && layout
            .coords
            .iter()
            .all(|point| point.x.is_finite() && point.y.is_finite())
}

fn check_complete_geometry(
    mol: &Molecule,
    layout: &Layout,
    style: &PreflightStyle,
    labels: &[DisplayLabel],
    diagnostics: &mut Vec<PreflightDiagnostic>,
) {
    let (min_x, min_y, max_x, max_y) = layout.bounding_box();
    let view = (
        min_x - style.padding,
        min_y - style.padding,
        (max_x - min_x).max(crate::BOND_LEN) + 2.0 * style.padding,
        (max_y - min_y).max(crate::BOND_LEN) + 2.0 * style.padding,
    );
    for (index, point) in layout.coords.iter().enumerate() {
        if outside(view, *point, ATOM_RADIUS) {
            diagnostic(
                diagnostics,
                PreflightCode::ClippedAtom,
                format!("atoms[{index}].geometry"),
                "atom extends outside the SVG viewBox",
            );
        }
    }
    for (index, bond) in mol.bonds() {
        let Some(a) = layout.coords.get(bond.atom1.0 as usize).copied() else {
            continue;
        };
        let Some(b) = layout.coords.get(bond.atom2.0 as usize).copied() else {
            continue;
        };
        if a.dist(&b) <= f64::EPSILON {
            diagnostic(
                diagnostics,
                PreflightCode::DegenerateBond,
                format!("bonds[{}].geometry", index.0),
                "bond endpoints are coincident",
            );
        } else if segment_outside(view, a, b) {
            diagnostic(
                diagnostics,
                PreflightCode::ClippedBond,
                format!("bonds[{}].geometry", index.0),
                "bond extends outside the SVG viewBox",
            );
        }
    }
    // Skeletal carbons have no displayed label, but their positions can still
    // collide. Sort on x so distant pairs do not need a distance calculation.
    let mut points: Vec<_> = layout.coords.iter().enumerate().collect();
    points.sort_by(|a, b| a.1.x.total_cmp(&b.1.x));
    for (i, &(a, p)) in points.iter().enumerate() {
        for &(b, q) in &points[i + 1..] {
            if q.x - p.x >= 2.0 * ATOM_RADIUS {
                break;
            }
            if p.dist(q) < 2.0 * ATOM_RADIUS {
                diagnostic(
                    diagnostics,
                    PreflightCode::AtomOverlap,
                    format!("atoms[{a}].geometry/atoms[{b}].geometry"),
                    "atom positions overlap",
                );
                // One collision per atom is enough to reject the report and
                // avoids quadratic diagnostic growth for coincident inputs.
                break;
            }
        }
    }
    for (index, (atom_i, point, label)) in labels.iter().enumerate() {
        let half_width = label_half_width(label);
        if outside_rect(view, *point, half_width, LABEL_HALF_H) {
            diagnostic(
                diagnostics,
                PreflightCode::ClippedLabel,
                format!("atoms[{atom_i}].label"),
                "label may be clipped by the SVG viewBox",
            );
        }
        for (atom_j, other, other_label) in labels.iter().skip(index + 1) {
            if rect_overlap(
                (*point, half_width, LABEL_HALF_H),
                (*other, label_half_width(other_label), LABEL_HALF_H),
            ) {
                diagnostic(
                    diagnostics,
                    PreflightCode::LabelOverlap,
                    format!("atoms[{atom_i}].label/atoms[{atom_j}].label"),
                    "label boxes overlap",
                );
            }
        }
        if layout
            .coords
            .iter()
            .enumerate()
            .any(|(other_index, other)| {
                other_index != *atom_i && point.dist(other) < ATOM_RADIUS + LABEL_HALF_H
            })
        {
            diagnostic(
                diagnostics,
                PreflightCode::AtomOverlap,
                format!("atoms[{atom_i}].label"),
                "label overlaps a nearby atom",
            );
        }
    }
    for (a, b) in detect_crossings(layout, mol) {
        diagnostic(
            diagnostics,
            PreflightCode::CrossingBond,
            format!("bonds[{}]/bonds[{}]", a.0, b.0),
            "bonds cross",
        );
    }
}

// The SVG text uses a 12 px sans-serif font. Font metrics depend on the
// renderer, so this is a conservative width estimate, not a pixel guarantee.
fn label_half_width(label: &str) -> f64 {
    LABEL_HALF_W.max(label.chars().count() as f64 * 12.0 * 0.4)
}

fn outside_rect(view: (f64, f64, f64, f64), p: Point, half_w: f64, half_h: f64) -> bool {
    p.x - half_w < view.0
        || p.y - half_h < view.1
        || p.x + half_w > view.0 + view.2
        || p.y + half_h > view.1 + view.3
}

pub fn preflight_svg_json(
    mol: &Molecule,
    layout: &Layout,
    opts: &RenderOptions,
    limits: &PreflightLimits,
) -> String {
    serde_json::to_string(&preflight_svg(mol, layout, opts, limits))
        .expect("preflight report is serializable")
}

fn effective_style(layout: &Layout, opts: &RenderOptions) -> PreflightStyle {
    let (min_x, min_y, max_x, max_y) = layout.bounding_box();
    let width = opts.width.unwrap_or_else(|| {
        ((max_x - min_x).max(crate::BOND_LEN) + 2.0 * opts.padding)
            .round()
            .max(0.0) as u32
    });
    let height = opts.height.unwrap_or_else(|| {
        ((max_y - min_y).max(crate::BOND_LEN) + 2.0 * opts.padding)
            .round()
            .max(0.0) as u32
    });
    PreflightStyle {
        font_family: "sans-serif".into(),
        font_size: 12.0,
        bond_width: 1.5,
        padding: opts.padding,
        viewport_width: width,
        viewport_height: height,
        font_metrics: "approximate; target renderer authoritative".into(),
    }
}

fn outside(view: (f64, f64, f64, f64), p: Point, radius: f64) -> bool {
    p.x - radius < view.0
        || p.y - radius < view.1
        || p.x + radius > view.0 + view.2
        || p.y + radius > view.1 + view.3
}

fn segment_outside(view: (f64, f64, f64, f64), a: Point, b: Point) -> bool {
    outside(view, a, 0.75) || outside(view, b, 0.75)
}

fn rect_overlap(a: (Point, f64, f64), b: (Point, f64, f64)) -> bool {
    a.0.x - a.1 < b.0.x + b.1
        && b.0.x - b.1 < a.0.x + a.1
        && a.0.y - a.2 < b.0.y + b.2
        && b.0.y - b.2 < a.0.y + a.2
}

fn fingerprint(
    mol: &Molecule,
    layout: &Layout,
    style: &PreflightStyle,
    opts: &RenderOptions,
) -> String {
    let mut h: u64 = 0xcbf29ce484222325;
    let mut add = |s: String| {
        for byte in s.as_bytes() {
            h ^= u64::from(*byte);
            h = h.wrapping_mul(0x100000001b3);
        }
    };
    add(format!("style:{style:?};"));
    add(format!(
        "viewport:{:?}:{:?};background:{:?};dark:{};ids:{};indices:{};kekulize:{};highlight:{:?};",
        opts.width,
        opts.height,
        opts.background,
        opts.dark,
        opts.atom_ids,
        opts.show_atom_indices,
        opts.kekulize,
        opts.highlight_color
    ));
    let mut highlighted_atoms: Vec<_> = opts.highlight_atoms.iter().map(|i| i.0).collect();
    highlighted_atoms.sort_unstable();
    let mut highlighted_bonds: Vec<_> = opts.highlight_bonds.iter().map(|i| i.0).collect();
    highlighted_bonds.sort_unstable();
    let mut atom_colors: Vec<_> = opts
        .atom_color_map
        .iter()
        .map(|(i, color)| (i.0, color))
        .collect();
    atom_colors.sort_unstable_by_key(|(i, _)| *i);
    add(format!(
        "highlights:{highlighted_atoms:?}:{highlighted_bonds:?}:{atom_colors:?};"
    ));
    for (idx, atom) in mol.atoms() {
        add(format!(
            "atom{}:{atom:?}:label={:?}:rgroup={:?};",
            idx.0,
            atom_label(mol, layout, idx),
            mol.r_group_label(idx)
        ));
    }
    for (i, p) in layout.coords.iter().enumerate() {
        add(format!(
            "a{i}:{:016x},{:016x};",
            p.x.to_bits(),
            p.y.to_bits()
        ));
    }
    for (idx, bond) in mol.bonds() {
        add(format!("b{}:{bond:?};", idx.0));
    }
    format!("fnv1a64-{h:016x}")
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    #[test]
    fn clean_report_is_ready_and_stable() {
        let mol = parse("CCO").unwrap();
        let layout = crate::compute_layout(&mol);
        let opts = RenderOptions::default();
        let a = preflight_svg_json(&mol, &layout, &opts, &PreflightLimits::default());
        let b = preflight_svg_json(&mol, &layout, &opts, &PreflightLimits::default());
        assert_eq!(a, b);
        assert!(preflight_svg(&mol, &layout, &opts, &PreflightLimits::default()).ready);
    }

    #[test]
    fn reports_invalid_overlap_and_clipping() {
        let mol = parse("NN").unwrap();
        let layout = Layout {
            coords: vec![Point::new(f64::NAN, 0.0), Point::new(0.0, 0.0)],
        };
        let report = preflight_svg(
            &mol,
            &layout,
            &RenderOptions::default(),
            &PreflightLimits::default(),
        );
        assert!(
            report
                .diagnostics
                .iter()
                .any(|d| d.code == PreflightCode::NonFiniteGeometry)
        );
        let layout = Layout {
            coords: vec![Point::new(0.0, 0.0), Point::new(0.0, 0.0)],
        };
        let opts = RenderOptions {
            padding: -1.0,
            ..RenderOptions::default()
        };
        let report = preflight_svg(&mol, &layout, &opts, &PreflightLimits::default());
        assert!(
            report
                .diagnostics
                .iter()
                .any(|d| d.code == PreflightCode::NegativeStyle)
        );
        assert!(
            report
                .diagnostics
                .iter()
                .any(|d| d.code == PreflightCode::DegenerateBond)
        );
    }

    #[test]
    fn resource_limits_stop_pairwise_geometry_checks() {
        let mol = parse("NN").unwrap();
        let layout = Layout {
            coords: vec![Point::new(0.0, 0.0), Point::new(0.0, 0.0)],
        };
        let limits = PreflightLimits {
            max_atoms: 1,
            ..PreflightLimits::default()
        };
        let report = preflight_svg(&mol, &layout, &RenderOptions::default(), &limits);
        assert!(!report.ready);
        assert!(
            report
                .diagnostics
                .iter()
                .any(|d| d.code == PreflightCode::ResourceLimit)
        );
        assert!(!report.diagnostics.iter().any(|d| matches!(
            d.code,
            PreflightCode::DegenerateBond | PreflightCode::LabelOverlap
        )));
    }

    #[test]
    fn catches_unlabelled_atom_overlaps() {
        let mol = parse("CCCCC").unwrap();
        let layout = Layout {
            coords: vec![
                Point::new(-40., 0.),
                Point::new(0., 0.),
                Point::new(40., 40.),
                Point::new(0., 0.),
                Point::new(40., 0.),
            ],
        };
        let report = preflight_svg(
            &mol,
            &layout,
            &RenderOptions::default(),
            &PreflightLimits::default(),
        );
        assert!(
            report
                .diagnostics
                .iter()
                .any(|d| d.code == PreflightCode::AtomOverlap
                    && d.path.contains("atoms[1].geometry")
                    && d.path.contains("atoms[3].geometry"))
        );
    }

    #[test]
    fn rejects_zero_viewport_and_overflowing_viewbox() {
        let mol = parse("CC").unwrap();
        let layout = crate::compute_layout(&mol);
        for opts in [
            RenderOptions {
                width: Some(0),
                ..Default::default()
            },
            RenderOptions {
                height: Some(0),
                ..Default::default()
            },
        ] {
            let report = preflight_svg(&mol, &layout, &opts, &PreflightLimits::default());
            assert!(
                report
                    .diagnostics
                    .iter()
                    .any(|d| d.path == "style.viewport")
            );
        }
        let layout = Layout {
            coords: vec![Point::new(-f64::MAX, 0.), Point::new(f64::MAX, 0.)],
        };
        let report = preflight_svg(
            &mol,
            &layout,
            &RenderOptions::default(),
            &PreflightLimits::default(),
        );
        assert!(
            report
                .diagnostics
                .iter()
                .any(|d| d.code == PreflightCode::NonFiniteGeometry && d.path == "layout.viewBox")
        );
    }

    #[test]
    fn fingerprint_includes_atoms_and_render_options() {
        let nitrogen = parse("CN").unwrap();
        let oxygen = parse("CO").unwrap();
        let layout = Layout {
            coords: vec![Point::new(0.0, 0.0), Point::new(40.0, 0.0)],
        };
        let opts = RenderOptions::default();
        let n = preflight_svg(&nitrogen, &layout, &opts, &PreflightLimits::default()).fingerprint;
        let o = preflight_svg(&oxygen, &layout, &opts, &PreflightLimits::default()).fingerprint;
        assert_ne!(n, o);
        let dark = RenderOptions {
            dark: true,
            ..opts.clone()
        };
        assert_ne!(
            n,
            preflight_svg(&nitrogen, &layout, &dark, &PreflightLimits::default()).fingerprint
        );
        let mut highlighted = opts.clone();
        highlighted
            .highlight_atoms
            .insert(chematic_core::AtomIdx(1));
        assert_ne!(
            n,
            preflight_svg(
                &nitrogen,
                &layout,
                &highlighted,
                &PreflightLimits::default()
            )
            .fingerprint
        );
        assert_eq!(
            n,
            preflight_svg(&nitrogen, &layout, &opts, &PreflightLimits::default()).fingerprint
        );
        let mut first = opts.clone();
        first.highlight_atoms.insert(chematic_core::AtomIdx(0));
        first.highlight_atoms.insert(chematic_core::AtomIdx(1));
        let mut second = opts.clone();
        second.highlight_atoms.insert(chematic_core::AtomIdx(1));
        second.highlight_atoms.insert(chematic_core::AtomIdx(0));
        assert_eq!(
            preflight_svg(&nitrogen, &layout, &first, &PreflightLimits::default()).fingerprint,
            preflight_svg(&nitrogen, &layout, &second, &PreflightLimits::default()).fingerprint
        );
    }

    #[test]
    fn label_budget_uses_the_actual_svg_labels() {
        // Both bonded carbons are omitted by the skeletal SVG renderer.
        let mol = parse("CCO").unwrap();
        let layout = crate::compute_layout(&mol);
        let labels = display_labels(&mol, &layout);
        assert_eq!(labels.len(), 1);
        assert_eq!(labels[0].2, "OH");
        let report = preflight_svg(
            &mol,
            &layout,
            &RenderOptions::default(),
            &PreflightLimits {
                max_labels: 1,
                ..Default::default()
            },
        );
        assert!(
            !report
                .diagnostics
                .iter()
                .any(|d| d.path == "molecule.labels")
        );
    }

    #[test]
    fn labels_match_svg_for_isotopes_charges_and_linear_carbons() {
        for (smi, expected) in [
            ("[13CH3][NH3+]", vec!["¹³C", "NH₃⁺"]),
            ("[Na+].[Cl-]", vec!["Na⁺", "Cl⁻"]),
        ] {
            let mol = parse(smi).unwrap();
            let layout = crate::compute_layout(&mol);
            let actual = display_labels(&mol, &layout);
            assert_eq!(
                actual
                    .iter()
                    .map(|(_, _, s)| s.as_str())
                    .collect::<Vec<_>>(),
                expected,
                "{smi}"
            );
        }
    }

    #[test]
    fn fingerprint_distinguishes_sub_nanounit_coordinate_changes() {
        let mol = parse("CC").unwrap();
        let a = Layout {
            coords: vec![Point::new(0.0, 0.0), Point::new(40.0, 0.0)],
        };
        let b = Layout {
            coords: vec![Point::new(0.0, 0.0), Point::new(40.0 + 1e-10, 0.0)],
        };
        let opts = RenderOptions::default();
        assert_ne!(
            preflight_svg(&mol, &a, &opts, &PreflightLimits::default()).fingerprint,
            preflight_svg(&mol, &b, &opts, &PreflightLimits::default()).fingerprint
        );
    }

    #[test]
    fn long_isotope_label_can_be_clipped_despite_default_padding() {
        let mol = parse("[123C+2]C").unwrap();
        let layout = Layout {
            coords: vec![Point::new(0.0, 0.0), Point::new(40.0, 0.0)],
        };
        let report = preflight_svg(
            &mol,
            &layout,
            &RenderOptions::default(),
            &PreflightLimits::default(),
        );
        assert!(
            report
                .diagnostics
                .iter()
                .any(|d| d.code == PreflightCode::ClippedLabel && d.path == "atoms[0].label")
        );
    }
}
