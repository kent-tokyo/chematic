//! PNG rendering degrades to a placeholder or skips shapes instead of
//! panicking when a layout is too large, non-finite, or collapses a bond.
use chematic_core::{Atom, BondOrder, Element, Molecule, MoleculeBuilder};
use chematic_depict::layout::{Layout, Point};
use chematic_depict::render_png;

const PNG_MAGIC: &[u8] = b"\x89PNG\r\n\x1a\n";

fn hashed_pair() -> Molecule {
    let mut builder = MoleculeBuilder::new();
    let c = builder.add_atom(Atom::new(Element::C));
    let f = builder.add_atom(Atom::new(Element::F));
    builder.add_bond(c, f, BondOrder::Down).unwrap();
    builder.build()
}

fn layout(points: [(f64, f64); 2]) -> Layout {
    Layout {
        coords: points.into_iter().map(|(x, y)| Point { x, y }).collect(),
    }
}

#[test]
fn layout_too_large_for_a_pixmap_renders_the_placeholder_png() {
    let mol = hashed_pair();
    let huge = render_png(&mol, &layout([(0.0, 0.0), (1.0e12, 0.0)]));
    let empty = render_png(
        &MoleculeBuilder::new().build(),
        &Layout { coords: Vec::new() },
    );
    assert_eq!(huge, empty);
}

#[test]
fn collapsed_and_non_finite_layouts_still_render_a_png() {
    let mol = hashed_pair();
    for points in [[(0.0, 0.0), (0.0, 0.0)], [(f64::NAN, 0.0), (0.0, f64::NAN)]] {
        let png = render_png(&mol, &layout(points));
        assert!(png.starts_with(PNG_MAGIC));
    }
}
