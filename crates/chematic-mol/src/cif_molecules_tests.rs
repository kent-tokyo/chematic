use super::*;

const CELL_7: &str = "_cell_length_a 7.0 _cell_length_b 7.0 _cell_length_c 7.0\n\
    _cell_angle_alpha 90 _cell_angle_beta 90 _cell_angle_gamma 90\n";

fn run(body: &str) -> CifMoleculeSet {
    let text = format!("data_t\n{CELL_7}{body}");
    cif_molecules(&text, &CifMoleculeOptions::default()).unwrap()
}

fn formula(m: &CrystalMolecule) -> String {
    let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
    for (_, a) in m.molecule.atoms() {
        *counts.entry(a.element.symbol()).or_default() += 1;
    }
    counts.iter().map(|(e, n)| format!("{e}{n}")).collect()
}

const SITES: &str = "loop_ _atom_site_label _atom_site_type_symbol \
    _atom_site_fract_x _atom_site_fract_y _atom_site_fract_z\n";

#[test]
fn inversion_completes_half_molecule() {
    let s = run(&format!(
        "loop_ _symmetry_equiv_pos_as_xyz 'x,y,z' '-x,-y,-z'\n{SITES}O1 O 0.1 0.0 0.0\n"
    ));
    assert_eq!(s.molecules.len(), 1);
    assert_eq!(s.molecules[0].molecule.atom_count(), 2);
    assert_eq!(s.molecules[0].molecule.bond_count(), 1);
    assert_eq!(s.molecules[0].copies_in_cell, 1);
    assert_eq!(s.molecules[0].source_labels, ["O1", "O1"]);
    assert_eq!(s.cell_atom_count, 2);
    assert_eq!(s.symmetry_operation_count, 2);
}

#[test]
fn molecule_split_across_cell_face_is_joined() {
    // Two O atoms 1.4 Å apart across the x = 0 face.
    let s = run(&format!("{SITES}O1 O 0.95 0.5 0.5\nO2 O 0.05 0.5 0.5\n"));
    assert_eq!(s.molecules.len(), 1);
    let m = &s.molecules[0];
    let d = norm([0, 1, 2].map(|k| m.coordinates[0][k] - m.coordinates[1][k]));
    assert!((d - 0.7).abs() < 1e-9, "{d}");
    // First in-place atom keeps its CIF position.
    assert!((m.coordinates[0][0] - 6.65).abs() < 1e-9);
}

#[test]
fn symmetry_copies_counted_once() {
    let s = run(&format!(
        "loop_ _symmetry_equiv_pos_as_xyz 'x,y,z' '-x,-y,-z'\n\
         {SITES}O1 O 0.2 0.2 0.2\nO2 O 0.3 0.2 0.2\n"
    ));
    assert_eq!(s.molecules.len(), 1);
    assert_eq!(s.molecules[0].copies_in_cell, 2);
    assert_eq!(formula(&s.molecules[0]), "O2");
}

#[test]
fn chain_through_cell_is_extended_1d() {
    // C every 1.5 Å along a 1.5 Å axis: infinite chain.
    let text = "data_t\n_cell_length_a 1.5 _cell_length_b 7 _cell_length_c 7\n\
        _cell_angle_alpha 90 _cell_angle_beta 90 _cell_angle_gamma 90\n"
        .to_string()
        + SITES
        + "C1 C 0 0 0\n";
    let s = cif_molecules(&text, &CifMoleculeOptions::default()).unwrap();
    assert!(s.molecules.is_empty());
    assert_eq!(s.extended.len(), 1);
    assert_eq!(s.extended[0].dimensionality, 1);
    assert_eq!(s.extended[0].source_labels, ["C1"]);
}

#[test]
fn rock_salt_is_3d_framework() {
    let text = "data_t\n_cell_length_a 5.64 _cell_length_b 5.64 _cell_length_c 5.64\n\
        _cell_angle_alpha 90 _cell_angle_beta 90 _cell_angle_gamma 90\n\
        loop_ _symmetry_equiv_pos_as_xyz x,y,z x+1/2,y+1/2,z x+1/2,y,z+1/2 x,y+1/2,z+1/2\n"
        .to_string()
        + SITES
        + "Na1 Na 0 0 0\nCl1 Cl 0.5 0 0\n";
    let s = cif_molecules(&text, &CifMoleculeOptions::default()).unwrap();
    assert_eq!(s.cell_atom_count, 8);
    assert_eq!(s.extended.len(), 1);
    assert_eq!(s.extended[0].dimensionality, 3);
    assert_eq!(s.extended[0].atoms_in_cell, 8);
}

#[test]
fn isolated_ions_are_charged() {
    let s = run(&format!("{SITES}Cl1 Cl 0.1 0.1 0.1\nNa1 Na 0.6 0.6 0.6\n"));
    let charges: Vec<i8> = s
        .molecules
        .iter()
        .map(|m| m.molecule.atom(AtomIdx(0)).charge)
        .collect();
    assert_eq!(charges, [-1, 1]);
}

#[test]
fn major_disorder_part_is_kept() {
    let s = run(
        "loop_ _atom_site_label _atom_site_type_symbol _atom_site_fract_x \
         _atom_site_fract_y _atom_site_fract_z _atom_site_occupancy \
         _atom_site_disorder_assembly _atom_site_disorder_group\n\
         O1 O 0.5 0.5 0.5 1 . .\n\
         O2A O 0.6 0.5 0.5 0.7 A 1\n\
         O2B O 0.5 0.6 0.5 0.3 A 2\n",
    );
    assert_eq!(s.dropped_disorder_labels, ["O2B"]);
    assert_eq!(s.molecules.len(), 1);
    assert_eq!(s.molecules[0].source_labels, ["O1", "O2A"]);
    let all = cif_molecules(
        &format!(
            "data_t\n{CELL_7}loop_ _atom_site_label _atom_site_type_symbol _atom_site_fract_x \
             _atom_site_fract_y _atom_site_fract_z _atom_site_disorder_group\n\
             O1 O 0.5 0.5 0.5 -1\n"
        ),
        &CifMoleculeOptions {
            disorder: CifDisorderPolicy::All,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(all.has_special_position_disorder);
}

#[test]
fn non_p1_without_operations_is_refused() {
    let text =
        format!("data_t\n{CELL_7}_symmetry_space_group_name_H-M 'P 21/c'\n{SITES}C1 C 0 0 0\n");
    let err = cif_molecules(&text, &CifMoleculeOptions::default()).unwrap_err();
    assert!(matches!(
        err,
        CifMoleculeError::MissingSymmetryOperations { .. }
    ));
    assert!(err.to_string().contains("P 21/c"));
}

#[test]
fn errors_and_limits() {
    let no_cell = cif_molecules("data_t\nloop_ _atom_site_label\nC1\n", &Default::default());
    assert!(matches!(
        no_cell,
        Err(CifMoleculeError::Cif(CifError::MissingCellParameters))
    ));
    let big = cif_molecules(
        &format!("data_t\n{CELL_7}{SITES}C1 C 0 0 0\nC2 C 0.5 0.5 0.5\n"),
        &CifMoleculeOptions {
            max_cell_atoms: 1,
            ..Default::default()
        },
    );
    assert!(matches!(
        big,
        Err(CifMoleculeError::TooManyAtoms { atoms: 2, limit: 1 })
    ));
    let occ = cif_molecules(
        &format!(
            "data_t\n{CELL_7}loop_ _atom_site_label _atom_site_fract_x _atom_site_fract_y \
             _atom_site_fract_z _atom_site_occupancy\nC1 0 0 0 abc\n"
        ),
        &Default::default(),
    );
    assert!(matches!(occ, Err(CifMoleculeError::InvalidOccupancy(_))));
    let bad_cell = cif_molecules(
        "data_t\n_cell_length_a 0 _cell_length_b 1 _cell_length_c 1 _cell_angle_alpha 90 \
         _cell_angle_beta 90 _cell_angle_gamma 90\nloop_ _atom_site_fract_x _atom_site_fract_y \
         _atom_site_fract_z\n0 0 0\n",
        &Default::default(),
    );
    assert!(matches!(bad_cell, Err(CifMoleculeError::Lattice(_))));
    assert!(
        cif_molecules(
            &format!("data_t\n{CELL_7}loop_ _x\n1\n"),
            &Default::default()
        )
        .unwrap_err()
        .to_string()
        .contains("atom")
    );
}

#[test]
fn labels_resolve_elements_and_dummies_skip() {
    let s = run(
        "loop_ _atom_site_label _atom_site_fract_x _atom_site_fract_y _atom_site_fract_z \
         _atom_site_calc_flag\n\
         Cl12A 0.1 0.1 0.1 d\nD1 0.5 0.5 0.5 calc\nQ1 0.3 0.3 0.3 dum\n",
    );
    let elements: Vec<&str> = s
        .molecules
        .iter()
        .map(|m| m.molecule.atom(AtomIdx(0)).element.symbol())
        .collect();
    assert_eq!(elements, ["Cl", "H"]);
}

#[test]
fn second_data_block_is_ignored_and_cartesian_read() {
    let text = format!(
        "data_a\n{CELL_7}loop_ _atom_site_label _atom_site_type_symbol _atom_site_Cartn_x \
         _atom_site_Cartn_y _atom_site_Cartn_z\nO1 O 1 1 1\nO2 O 2.2 1 1\n\
         data_b\n{CELL_7}{SITES}C1 C 0 0 0\n"
    );
    let s = cif_molecules(&text, &Default::default()).unwrap();
    assert_eq!(s.molecules.len(), 1);
    assert_eq!(formula(&s.molecules[0]), "O2");
}

#[test]
fn hydrogen_free_structure_gets_implicit_h() {
    // Water O alone, no H anywhere: implicit hydrogens allowed.
    let s = run(&format!("{SITES}O1 O 0.5 0.5 0.5\n"));
    let m = &s.molecules[0].molecule;
    assert_eq!(chematic_core::Molecule::atom_count(m), 1);
}

#[test]
fn rank_counts_independent_vectors() {
    assert_eq!(rank(&[]), 0);
    assert_eq!(rank(&[[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]), 1);
    assert_eq!(
        rank(&[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]]),
        2
    );
    assert_eq!(
        rank(&[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
        3
    );
}

#[test]
fn display_debug_and_conversions() {
    let bad_op =
        format!("data_t\n{CELL_7}loop_ _symmetry_equiv_pos_as_xyz 'x,y,q'\n{SITES}C1 C 0 0 0\n");
    let err = cif_molecules(&bad_op, &Default::default()).unwrap_err();
    assert!(matches!(err, CifMoleculeError::Symmetry(_)));
    assert!(!err.to_string().is_empty());
    let lattice_err = CifMoleculeError::from(
        Lattice::from_parameters(0.0, 1.0, 1.0, 90.0, 90.0, 90.0).unwrap_err(),
    );
    assert!(!lattice_err.to_string().is_empty());
    assert!(
        CifMoleculeError::from(CifError::NoAtomSiteLoop)
            .to_string()
            .contains("atom")
    );
    assert!(
        CifMoleculeError::InvalidOccupancy("x".into())
            .to_string()
            .contains("'x'")
    );
    assert!(
        CifMoleculeError::TooManyAtoms { atoms: 3, limit: 2 }
            .to_string()
            .contains('3')
    );
    let err: &dyn std::error::Error = &lattice_err;
    assert!(err.source().is_none());
    let s = run(&format!("{SITES}O1 O 0.5 0.5 0.5\n"));
    let shown = format!("{:?}", s.molecules[0]);
    assert!(shown.contains("CrystalMolecule") && shown.contains("copies_in_cell"));
    assert!(format!("{s:?}").contains("cell_atom_count"));
    assert_eq!(CifDisorderPolicy::default(), CifDisorderPolicy::MajorPart);
}

#[test]
fn overbonded_hydrogen_keeps_shortest_bond() {
    // H 0.98 Å from O1 and 1.05 Å from O2 (O1-O2 2.03 Å, too far to bond).
    let s = run(&format!(
        "{SITES}O1 O 0.30 0.5 0.5\nH1 H 0.44 0.5 0.5\nO2 O 0.59 0.5 0.5\n"
    ));
    let sizes: Vec<usize> = s
        .molecules
        .iter()
        .map(|m| m.molecule.atom_count())
        .collect();
    assert_eq!(sizes, [2, 1]);
    assert_eq!(s.molecules[0].source_labels, ["O1", "H1"]);
}

#[test]
fn element_fallbacks() {
    assert_eq!(element_symbol("T1").unwrap(), Element::H);
    assert_eq!(element_symbol("CL3").unwrap(), Element::CL);
    assert_eq!(element_symbol("N1A").unwrap(), Element::N);
    assert!(element_symbol("Qq").is_err());
    assert_eq!(wrap([1.0 - 1e-13, -0.25, 2.5]), [0.0, 0.75, 0.5]);
}

#[test]
fn special_position_atom_is_not_duplicated() {
    // Atom on the inversion centre and a P1 file listing both halves.
    let s = run(&format!(
        "loop_ _symmetry_equiv_pos_as_xyz 'x,y,z' '-x,-y,-z'\n{SITES}C1 C 0 0 0\nO1 O 0.1 0.5 0.5\nO1i O 0.9 0.5 0.5\n"
    ));
    assert_eq!(s.cell_atom_count, 3);
    let o2 = s
        .molecules
        .iter()
        .find(|m| m.molecule.atom_count() == 2)
        .unwrap();
    assert_eq!(o2.source_labels, ["O1", "O1"]);
}

#[test]
fn loop_end_noble_gas_and_divalent_ion() {
    let s = run(&format!(
        "{SITES}Mg1 Mg 0.5 0.5 0.5\nAr1 Ar 0.1 0.1 0.1\nloop_ _geom_bond_atom_site_label_1\nAr1\n"
    ));
    let charges: Vec<i8> = s
        .molecules
        .iter()
        .map(|m| m.molecule.atom(AtomIdx(0)).charge)
        .collect();
    assert_eq!(charges, [2, 0]);
    let only_dummies = cif_molecules(
        &format!(
            "data_t\n{CELL_7}loop_ _atom_site_label _atom_site_fract_x _atom_site_fract_y \
             _atom_site_fract_z _atom_site_calc_flag\nQ1 0 0 0 dum\n_cell_measurement_temperature 100\n"
        ),
        &Default::default(),
    );
    assert!(matches!(
        only_dummies,
        Err(CifMoleculeError::Cif(CifError::NoAtomSiteLoop))
    ));
}
