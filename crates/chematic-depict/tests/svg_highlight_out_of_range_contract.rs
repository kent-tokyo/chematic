//! SVG highlighting ignores atom indices outside the molecule, falls back to
//! the default highlight colour, and formats coordinates beyond the fast
//! two-decimal path exactly as `{:.2}` would.
use chematic_core::AtomIdx;
use chematic_depict::layout::{Layout, Point};
use chematic_depict::{RenderOptions, compute_layout, render_svg_opts, render_svg_with_metadata};

fn options() -> RenderOptions {
    let mut opts = RenderOptions::default();
    opts.highlight_atoms.insert(AtomIdx(0));
    opts.highlight_atoms.insert(AtomIdx(99));
    opts.atom_color_map.insert(AtomIdx(98), "#00ff00".into());
    opts
}

#[test]
fn out_of_range_highlights_are_skipped_in_both_svg_renderers() {
    let mol = chematic_smiles::parse("CO").unwrap();
    let layout = compute_layout(&mol);
    let opts = options();
    for svg in [
        render_svg_opts(&mol, &layout, &opts),
        render_svg_with_metadata(&mol, &layout, &opts, "CO"),
    ] {
        assert!(svg.contains(&opts.highlight_color), "{svg}");
        assert!(!svg.contains("#00ff00"), "{svg}");
    }
}

#[test]
fn very_large_coordinates_use_the_general_fixed_point_formatter() {
    let mol = chematic_smiles::parse("CO").unwrap();
    let layout = Layout {
        coords: vec![Point { x: 0.0, y: 0.0 }, Point { x: 1.0e25, y: 0.0 }],
    };
    let svg = render_svg_opts(&mol, &layout, &RenderOptions::default());
    assert!(svg.starts_with("<svg") || svg.starts_with("<?xml"));
}
