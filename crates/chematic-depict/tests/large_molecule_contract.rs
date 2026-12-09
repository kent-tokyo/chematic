//! Depiction of large and many-fragment molecules returns a complete SVG.
//!
//! Browser apps (where `panic = "abort"` turns a panic into a blank page)
//! have capped input at a few hundred atoms before calling `depict_svg`.
//! This pins that the public SVG entry points handle molecules well past
//! such caps, up to thousands of atoms, without panicking.

use std::collections::HashSet;

use chematic_core::{AtomIdx, BondIdx};
use chematic_depict::{RenderOptions, depict_svg, depict_svg_highlighted, depict_svg_opts};
use chematic_smiles::parse;

fn cases() -> Vec<(&'static str, String)> {
    vec![
        ("alkane 1000", "C".repeat(1000)),
        ("alkane 5000", "C".repeat(5000)),
        ("PEG 300", format!("{}O", "OCC".repeat(300))),
        ("peptide 100", format!("N{}CC(=O)O", "CC(=O)N".repeat(100))),
        ("macrocycle 199", format!("C1{}1", "C".repeat(198))),
        ("200 linked benzenes", "c1ccccc1".repeat(200)),
        ("branched 550", "C(C(C(C(C)(C)C)(C)C)(C)C)".repeat(50)),
        (
            "300 fragments",
            std::iter::repeat_n("c1ccccc1O", 300).collect::<Vec<_>>().join("."),
        ),
        (
            "fullerene",
            "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41".to_string(),
        ),
    ]
}

fn assert_svg(label: &str, svg: &str) {
    let t = svg.trim();
    assert!(
        t.starts_with("<svg") && t.ends_with("</svg>"),
        "{label}: not a complete SVG document"
    );
}

#[test]
fn large_and_many_fragment_molecules_depict_to_complete_svg() {
    for (label, smiles) in cases() {
        let mol = parse(&smiles).unwrap_or_else(|e| panic!("{label}: {e}"));
        assert_svg(label, &depict_svg(&mol));
        assert_svg(label, &depict_svg_opts(&mol, &RenderOptions::default()));
        // Highlight every other atom, the bonds between highlighted atoms,
        // and indices past the end (ignored, not a panic).
        let atoms: HashSet<AtomIdx> = (0..mol.atom_count() as u32 + 5)
            .step_by(2)
            .map(AtomIdx)
            .collect();
        let bonds: HashSet<BondIdx> = mol
            .bonds()
            .filter(|(_, b)| atoms.contains(&b.atom1) && atoms.contains(&b.atom2))
            .map(|(i, _)| i)
            .collect();
        assert_svg(label, &depict_svg_highlighted(&mol, &atoms, &bonds));
    }
}
