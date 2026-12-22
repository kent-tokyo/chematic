//! Regression tests for the ways applications call the facade crate.

use chematic::core::{Atom, BondOrder, Element, MoleculeBuilder};
use chematic::{chem, depict, smarts, smiles, threed};

#[test]
fn properties_hydrogens_3d_and_mmff94() {
    let mol = smiles::parse("CC(=O)Oc1ccccc1C(=O)O").unwrap();
    assert!(!mol.formula().is_empty());
    assert!((chem::molecular_weight(&mol) - 180.16).abs() < 0.01);
    assert!(chem::tpsa(&mol) > 60.0);
    assert!(chem::logp_crippen(&mol).is_finite());

    let explicit = chem::add_hydrogens(&mol);
    let coords = threed::minimize_mmff94(&explicit, threed::generate_coords(&explicit));
    let report = threed::check_geometry(
        &explicit,
        &coords,
        &threed::GeometryCheckConfig {
            bond_relative_tolerance: 0.2,
            nonbonded_min_distance: 1.2,
        },
    )
    .unwrap();
    assert!(
        report.bond_violations.is_empty(),
        "{:?}",
        report.bond_violations
    );
}

#[test]
fn hand_built_graph_writes_canonical_smiles() {
    let mut builder = MoleculeBuilder::new();
    let c1 = builder.add_atom(Atom::new(Element::C));
    let c2 = builder.add_atom(Atom::new(Element::C));
    let o = builder.add_atom(Atom::new(Element::O));
    builder.add_bond(c1, c2, BondOrder::Single).unwrap();
    builder.add_bond(c2, o, BondOrder::Single).unwrap();
    let written = smiles::canonical_smiles(&builder.build());
    assert_eq!(
        written,
        smiles::canonical_smiles(&smiles::parse("CCO").unwrap())
    );
}

#[test]
fn limited_parse_layout_and_styled_svg() {
    let mol =
        smiles::parse_with_limits("c1ccccc1CCN", &smiles::SmilesParseLimits::default()).unwrap();
    let layout = depict::compute_layout(&mol);
    let options = depict::RenderOptions {
        width: Some(320),
        height: Some(240),
        dark: true,
        background: "transparent".to_string(),
        ..Default::default()
    };
    let svg = depict::render_svg_opts(&mol, &layout, &options);
    assert!(svg.contains("width=\"320\"") && svg.contains("height=\"240\""));
    assert!(!svg.contains("NaN"));
}

#[test]
fn mapped_wildcard_atoms_keep_their_maps() {
    let mol = smiles::parse("[*:1]CC(=O)[*:2]").unwrap();
    let mut maps: Vec<_> = mol.atoms().filter_map(|(_, atom)| atom.atom_map).collect();
    maps.sort_unstable();
    assert_eq!(maps, [1, 2]);
    assert_eq!(mol.bond_count(), mol.atom_count() - 1);
}

#[test]
fn pairwise_matching_agrees_with_smarts_set() {
    let patterns = ["C[C@H](N)O", "[13C]", "c1ccccc1", "C(=O)O", "[OX2H]"];
    let config = smarts::MatchConfig {
        use_chirality: true,
        ..Default::default()
    };
    let queries: Vec<_> = patterns
        .iter()
        .map(|p| smarts::parse_smarts(p).unwrap())
        .collect();
    let set = smarts::SmartsSet::new(queries.clone()).with_config(config.clone());
    for target in ["C[C@H](N)O", "C[C@@H](N)O", "[13CH3]c1ccccc1", "CC(=O)O"] {
        let mol = smiles::parse(target).unwrap();
        let pairwise: Vec<usize> = queries
            .iter()
            .enumerate()
            .filter(|(_, q)| !smarts::find_matches_with_config(q, &mol, &config).is_empty())
            .map(|(i, _)| i)
            .collect();
        assert_eq!(set.matching_indices(&mol), pairwise, "{target}");
    }
}
