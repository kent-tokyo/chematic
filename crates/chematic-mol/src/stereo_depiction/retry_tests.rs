use super::*;

#[test]
fn coincident_layout_retry_recovers_tetrahedral_stereo() {
    let mol = chematic_smiles::parse("F[C@](Cl)(Br)I").unwrap();
    let centres = tetrahedral_centres(&mol);
    let mut coords = layout_angstrom(&mol, false);
    coords[1] = coords[0];
    let (wedges, unexpressed_centres) = place_wedges(&mol, &coords, &centres, &[]);
    assert_eq!(unexpressed_centres, vec![AtomIdx(1)]);
    let original = coords.clone();
    let mut drawing = StereoDepiction {
        coords,
        wedges,
        unexpressed_centres,
        ..Default::default()
    };

    retry_coincident_centres(&mol, &mut drawing, &centres, &[], &HashMap::new());

    assert!(drawing.unexpressed_centres.is_empty());
    assert_eq!(drawing.wedges.len(), 1);
    assert_eq!(drawing.wedges.values().next().unwrap().start, AtomIdx(1));
    assert_ne!(drawing.coords, original);
}

/// A three-neighbour centre with an implicit H is never wedged on the stem
/// of a T (the other two bonds drawn opposite each other): Open Babel and
/// CDK read such a drawing as the enantiomer of what RDKit reads.
#[test]
fn implicit_h_centre_is_not_wedged_on_the_stem_of_a_t() {
    for smiles in [
        "O[C@@H]1[C@@H]2C[C@@H](CC[C@@H]2O)N(C(=O)NC=2C=CC=CC2)C1",
        "CO[C@@H]1[C@@H]2C[C@H](N(C1)S(=O)(C)=O)CC[C@H]2O",
        "[C@@H](NC(C)=O)(C(N1C[C@H](O)C[C@H]1C(NCC1=CC=C(C=2SC=NC2C)C=C1)=O)=S)C",
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let drawing = stereo_depiction(&mol, &[]);
        assert!(drawing.unexpressed_centres.is_empty(), "{smiles}");
        for (&bond, wedge) in &drawing.wedges {
            let centre = wedge.start;
            let b = mol.bond(bond);
            let end = if b.atom1 == centre { b.atom2 } else { b.atom1 };
            if mol.neighbors(centre).count() != 3
                || chematic_core::implicit_hcount(&mol, centre) != 1
            {
                continue;
            }
            let c = drawing.coords[centre.0 as usize];
            let plain: Vec<f64> = mol
                .neighbors(centre)
                .filter(|&(nb, _)| nb != end)
                .map(|(nb, _)| {
                    let p = drawing.coords[nb.0 as usize];
                    (p.1 - c.1).atan2(p.0 - c.0)
                })
                .collect();
            let d = (plain[0] - plain[1]).rem_euclid(std::f64::consts::TAU);
            let between = d.min(std::f64::consts::TAU - d).to_degrees();
            assert!(between < 165.0, "{smiles}: centre {centre:?} {between}");
        }
    }
}

/// A double bond made stereogenic only by a stereocentre across a ring
/// (no CIP label on its own ends) is drawn as its markers declare; without
/// markers it is written "either", so a fresh layout claims no isomer.
#[test]
fn ez_across_a_ring_is_drawn_as_declared_or_marked_either() {
    let declared = chematic_smiles::parse("C/C=C1\\CC[C@H](C)CC1").unwrap();
    let drawing = stereo_depiction(&declared, &[]);
    let db = declared
        .bonds()
        .find(|(_, b)| b.order == BondOrder::Double)
        .map(|(bi, _)| bi)
        .unwrap();
    assert_eq!(
        ez_drawn_as_declared(&declared, &drawing.coords, db),
        Some(true)
    );
    assert!(!drawing.unspecified_double_bonds.contains(&db));

    let open = chematic_smiles::parse("CC=C1CC[C@H](C)CC1").unwrap();
    let drawing = stereo_depiction(&open, &[]);
    let db = open
        .bonds()
        .find(|(_, b)| b.order == BondOrder::Double)
        .map(|(bi, _)| bi)
        .unwrap();
    assert!(drawing.unspecified_double_bonds.contains(&db));
    // Without a stereo element on the ring the two branches are equal.
    let plain = chematic_smiles::parse("CC=C1CCCCC1").unwrap();
    assert!(undeclared_stereo_double_bonds(&plain).is_empty());
}

/// Two open-chain branches that differ only in the E/Z of their own double
/// bonds tell the ends of a double bond apart too.
#[test]
fn ez_between_branches_that_differ_in_ez_is_marked_either() {
    let open = chematic_smiles::parse("CC=C(C/C=C\\C)C/C=C/C").unwrap();
    let centre = open
        .bonds()
        .find(|(_, b)| b.order == BondOrder::Double && open.neighbors(b.atom2).count() == 3)
        .map(|(bi, _)| bi)
        .unwrap();
    assert!(
        stereo_depiction(&open, &[])
            .unspecified_double_bonds
            .contains(&centre)
    );
    // A carbonyl cannot tell two acetyl branches apart.
    let acetyls = chematic_smiles::parse("CC=C(C(C)=O)C(C)=O").unwrap();
    assert!(undeclared_stereo_double_bonds(&acetyls).is_empty());
}

/// An end whose two substituents are drawn on one side of the double-bond
/// axis does not express the declared E/Z: a reader may take either
/// substituent as the reference. Such a bond is written "either" rather
/// than as the opposite isomer.
#[test]
fn ez_with_both_substituents_on_one_side_is_not_expressed() {
    let m = chematic_smiles::parse("C=12CCC=C3CC(C2)CC(=C\\CC3)/CCC1").unwrap();
    let d = stereo_depiction(&m, &[]);
    for (bi, b) in m.bonds() {
        if b.order == BondOrder::Double && ez_drawn_as_declared(&m, &d.coords, bi) == Some(false) {
            assert!(d.unexpressed_double_bonds.contains(&bi));
        }
    }
    let db = BondIdx(10);
    assert_eq!(m.bond(db).order, BondOrder::Double);
    // Atom 9 carries atoms 8 and 13; atom 10 is its partner.
    let side = |x: usize| {
        let (p, q, s) = (d.coords[9], d.coords[10], d.coords[x]);
        ((q.0 - p.0) * (s.1 - p.1) - (q.1 - p.1) * (s.0 - p.0)) > 0.0
    };
    assert!(side(8) != side(13) || d.unexpressed_double_bonds.contains(&db));
    // A fresh drawing of a plain alkene still counts as declared.
    let plain = chematic_smiles::parse("F/C=C/F").unwrap();
    let d = stereo_depiction(&plain, &[]);
    assert_eq!(
        ez_drawn_as_declared(&plain, &d.coords, BondIdx(1)),
        Some(true)
    );
}

/// With file coordinates, a double bond whose E/Z only stereo in its
/// branches defines is left as drawn (the file is its only record); with
/// chematic's own layout it is marked "either".
#[test]
fn branch_stereo_ez_keeps_file_drawing() {
    let mol = chematic_smiles::parse("CC=C1C[C@@]2(C1)CC(=CC)C2").unwrap();
    let own = stereo_depiction(&mol, &[]);
    assert_eq!(own.unspecified_double_bonds.len(), 2);
    // Our own layout written back records nothing: still "either".
    let again = stereo_depiction(&mol, &own.coords);
    assert_eq!(again.unspecified_double_bonds.len(), 2);
    // The same drawing from a file (here moved by 1 Å) is kept as drawn.
    let moved: Vec<_> = own.coords.iter().map(|&(x, y)| (x + 1.0, y)).collect();
    let file = stereo_depiction(&mol, &moved);
    assert!(file.unspecified_double_bonds.is_empty());
}

// Chains of adjacent stereocentres (CIPVS VS249, VS270, VS278), where every
// bond of some centre leads to a neighbour whose own wedge ends there.
#[test]
fn centres_among_stereocentres_get_a_narrow_end_wedge() {
    for smiles in [
        r"Cl[C@@H]([C@H]([C@H](Cl)[C@@H]([C@H](Cl)[C@@H]([C@@H](Cl)C)[C@@H](Cl)C)[C@H](Br)C[C@@H](O)C[C@H](Br)[C@@H]([C@@H](Cl)[C@@H]([C@H](Cl)C)[C@H](Cl)C)[C@H](Cl)[C@H]([C@@H](Cl)C)[C@H](Cl)C)[C@@H](Cl)C)C",
        r"Cl[C@@H]([C@H]([C@H](Cl)[C@@H]([C@H](Cl)[C@@H]([C@@H](Cl)C)[C@@H](Cl)C)[C@@H](Br)C[C@@H](O)C[C@H](Br)[C@@H]([C@@H](Cl)[C@@H]([C@H](Cl)C)[C@H](Cl)C)[C@H](Cl)[C@H]([C@@H](Cl)C)[C@H](Cl)C)[C@@H](Cl)C)C",
        r"Cl[C@@H]([C@H]([C@H](Cl)[C@@H]([C@H](Cl)[C@@H]([C@H](Cl)C)[C@@H](Cl)C)[C@H](Br)C[C@@H](O)C[C@@H](Br)[C@H]([C@H](Cl)[C@@H]([C@H](Cl)C)[C@@H](Cl)C)[C@@H](Cl)[C@H]([C@H](Cl)C)[C@@H](Cl)C)[C@@H](Cl)C)C",
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        assert!(
            !depict_strictly(&mol, &[]).unexpressed_centres.is_empty(),
            "{smiles}"
        );
        let drawing = stereo_depiction(&mol, &[]);
        assert!(drawing.unexpressed_centres.is_empty(), "{smiles}");
        let block = crate::write_laid_out_mol(&mol, &crate::MolMetadata::default()).0;
        let back = crate::parse_mol(&block).unwrap().0;
        assert_eq!(
            chematic_smiles::canonical_smiles(&back),
            chematic_smiles::canonical_smiles(&mol),
            "{smiles}"
        );
    }
}
