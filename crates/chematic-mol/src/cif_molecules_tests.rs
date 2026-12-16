use super::*;
use crate::space_group::SpaceGroupError;
use chematic_core::BondOrder;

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
fn non_p1_without_operations_is_refused_without_table() {
    let text =
        format!("data_t\n{CELL_7}_symmetry_space_group_name_H-M 'P 21/c'\n{SITES}C1 C 0 0 0\n");
    let options = CifMoleculeOptions {
        space_group_table: false,
        ..Default::default()
    };
    let err = cif_molecules(&text, &options).unwrap_err();
    assert!(matches!(
        err,
        CifMoleculeError::MissingSymmetryOperations { .. }
    ));
    assert!(err.to_string().contains("P 21/c"));
}

fn shape(s: &CifMoleculeSet) -> (usize, usize, usize, usize, Vec<String>) {
    let mut formulas: Vec<String> = s.molecules.iter().map(formula).collect();
    formulas.sort();
    (
        s.cell_atom_count,
        s.symmetry_operation_count,
        s.molecules.len(),
        s.extended.len(),
        formulas,
    )
}

/// Drop every symmetry-operation loop from a CIF.
fn without_operation_loop(text: &str) -> String {
    let mut out = Vec::new();
    let mut skipping = false;
    let lines: Vec<&str> = text.lines().collect();
    for (i, line) in lines.iter().enumerate() {
        let lower = line.trim().to_ascii_lowercase();
        if lower == "loop_"
            && lines.get(i + 1).is_some_and(|n| {
                let n = n.trim().to_ascii_lowercase();
                n.starts_with("_space_group_symop") || n.starts_with("_symmetry_equiv")
            })
        {
            skipping = true;
            continue;
        }
        if skipping {
            if lower.starts_with("loop_")
                || (lower.starts_with('_')
                    && !lower.starts_with("_space_group_symop")
                    && !lower.starts_with("_symmetry_equiv"))
            {
                skipping = false;
            } else {
                continue;
            }
        }
        out.push(*line);
    }
    out.join("\n")
}

#[test]
fn declared_space_group_fills_the_cell_like_an_explicit_list() {
    let explicit = include_str!("../tests/data/hub/cod-9015328.cif");
    let stripped = without_operation_loop(explicit);
    assert!(!stripped.contains("_space_group_symop_operation_xyz"));
    let a = cif_molecules(explicit, &Default::default()).unwrap();
    let b = cif_molecules(&stripped, &Default::default()).unwrap();
    assert_eq!(a.symmetry_operation_count, 36);
    assert_eq!(shape(&a), shape(&b));
    // Hermann-Mauguin name alone (no Hall symbol) gives the same cell.
    let name_only = stripped.replace("_symmetry_space_group_name_Hall", "_x_hall");
    let c = cif_molecules(&name_only, &Default::default()).unwrap();
    assert_eq!(shape(&a), shape(&c));
}

#[test]
fn declared_space_group_completes_molecules() {
    let explicit = run(&format!(
        "loop_ _symmetry_equiv_pos_as_xyz 'x,y,z' '-x,y+1/2,-z+1/2' '-x,-y,-z' 'x,-y+1/2,z+1/2'\n\
         {SITES}O1 O 0.1 0.0 0.0\n"
    ));
    for declared in [
        "_symmetry_space_group_name_H-M 'P 21/c'",
        "_space_group_name_H-M_alt 'P 1 21/c 1'",
        "_space_group_name_Hall '-P 2ybc'",
        "_symmetry_space_group_name_H-M 'P2(1)/c' _symmetry_Int_Tables_number 14",
    ] {
        let s = run(&format!("{declared}\n{SITES}O1 O 0.1 0.0 0.0\n"));
        assert_eq!(shape(&s), shape(&explicit), "{declared}");
        assert_eq!(s.symmetry_operation_count, 4);
    }
    // A number with a single standard setting is enough.
    let cubic = run(&format!(
        "_space_group_IT_number 221\n{SITES}Cs1 Cs 0 0 0\n"
    ));
    assert_eq!(cubic.symmetry_operation_count, 48);
    assert_eq!(cubic.cell_atom_count, 1);
}

#[test]
fn declared_space_group_errors() {
    let err = |declared: &str| {
        cif_molecules(
            &format!("data_t\n{CELL_7}{declared}\n{SITES}C1 C 0.1 0.2 0.3\n"),
            &Default::default(),
        )
        .unwrap_err()
    };
    // Origin choice not stated.
    let e = err("_symmetry_space_group_name_H-M 'F d -3 m'");
    assert!(
        matches!(
            e,
            CifMoleculeError::SpaceGroup(SpaceGroupError::Ambiguous { .. })
        ),
        "{e}"
    );
    assert!(e.to_string().contains("F d -3 m:1"));
    // A number with several settings.
    assert!(matches!(
        err("_space_group_IT_number 14"),
        CifMoleculeError::SpaceGroup(SpaceGroupError::Ambiguous { .. })
    ));
    assert!(matches!(
        err("_symmetry_space_group_name_H-M 'P 99'"),
        CifMoleculeError::SpaceGroup(SpaceGroupError::Unknown { .. })
    ));
    assert!(matches!(
        err("_symmetry_space_group_name_H-M 'P 21/c' _space_group_IT_number 15"),
        CifMoleculeError::SpaceGroup(SpaceGroupError::Conflicting { .. })
    ));
    assert!(matches!(
        err("_space_group_name_Hall '-P 2ybc' _space_group_name_H-M_alt 'C 2/c'"),
        CifMoleculeError::SpaceGroup(SpaceGroupError::Conflicting { .. })
    ));
    assert!(matches!(
        err("_space_group_name_Hall 'P 7'"),
        CifMoleculeError::SpaceGroup(SpaceGroupError::InvalidHallSymbol { .. })
    ));
    assert!(matches!(
        err("_space_group_IT_number twelve"),
        CifMoleculeError::SpaceGroup(SpaceGroupError::Unknown { .. })
    ));
    // R -3 on a cubic cell: neither hexagonal nor rhombohedral axes.
    assert!(matches!(
        err("_symmetry_space_group_name_H-M 'R -3'"),
        CifMoleculeError::SpaceGroup(SpaceGroupError::Ambiguous { .. })
    ));
}

#[test]
fn rhombohedral_axes_follow_the_cell() {
    let rhombohedral = "_cell_length_a 5.0 _cell_length_b 5.0 _cell_length_c 5.0\n\
        _cell_angle_alpha 80 _cell_angle_beta 80 _cell_angle_gamma 80\n";
    let s = cif_molecules(
        &format!(
            "data_t\n{rhombohedral}_symmetry_space_group_name_H-M 'R -3'\n{SITES}C1 C 0.1 0.2 0.3\n"
        ),
        &Default::default(),
    )
    .unwrap();
    assert_eq!(s.symmetry_operation_count, 6);
    let hexagonal = "_cell_length_a 5.0 _cell_length_b 5.0 _cell_length_c 12.0\n\
        _cell_angle_alpha 90 _cell_angle_beta 90 _cell_angle_gamma 120\n";
    let s = cif_molecules(
        &format!("data_t\n{hexagonal}_symmetry_Int_Tables_number 148\n{SITES}C1 C 0.1 0.2 0.3\n"),
        &Default::default(),
    )
    .unwrap();
    assert_eq!(s.symmetry_operation_count, 18);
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

// ---------------------------------------------------------------------------
// Charges, metals and unresolved disorder
// ---------------------------------------------------------------------------

const CELL_10: &str = "_cell_length_a 10 _cell_length_b 10 _cell_length_c 10\n\
    _cell_angle_alpha 90 _cell_angle_beta 90 _cell_angle_gamma 90\n";

/// Cartesian sites with occupancy and disorder columns.
const CARTN: &str = "loop_ _atom_site_label _atom_site_type_symbol _atom_site_Cartn_x \
    _atom_site_Cartn_y _atom_site_Cartn_z _atom_site_occupancy \
    _atom_site_disorder_assembly _atom_site_disorder_group\n";

fn run10(rows: &str) -> CifMoleculeSet {
    let text = format!("data_t\n{CELL_10}{CARTN}{rows}");
    cif_molecules(&text, &CifMoleculeOptions::default()).unwrap()
}

fn charges(m: &CrystalMolecule) -> Vec<i8> {
    m.molecule.atoms().map(|(_, a)| a.charge).collect()
}

#[test]
fn metal_ligand_contacts_are_dative_and_charged() {
    let s =
        run10("Co1 Co 5 5 5 1 . .\nF1 F 6.8 5 5 1 . .\nF2 F 5 6.8 5 1 . .\nF3 F 5 5 6.8 1 . .\n");
    let m = &s.molecules[0];
    assert_eq!(charges(m), [3, -1, -1, -1]);
    for (_, b) in m.molecule.bonds() {
        assert_eq!(b.order, BondOrder::Dative);
        assert_eq!(b.atom2, AtomIdx(0), "donor F -> Co");
    }
    // Metal–metal contact: a plain single bond.
    let s = run10("Fe1 Fe 5 5 5 1 . .\nFe2 Fe 7.4 5 5 1 . .\n");
    let m = &s.molecules[0].molecule;
    assert_eq!(m.bond_count(), 1);
    assert_eq!(m.bond(chematic_core::BondIdx(0)).order, BondOrder::Single);
}

#[test]
fn short_valence_becomes_anion_or_unlocated_hydrogen() {
    // Acetate, a lone water O and methanol without its O–H, in a file
    // that locates hydrogens elsewhere.
    let s = run10(
        "C1 C 5 5 5 1 . .\nC2 C 6.5 5 5 1 . .\nO1 O 7.1 6.1 5 1 . .\nO2 O 7.1 3.9 5 1 . .\n\
         H1 H 4.6 6 5 1 . .\nH2 H 4.6 4.5 5.9 1 . .\nH3 H 4.6 4.5 4.1 1 . .\n\
         OW O 1 1 1 1 . .\n\
         C3 C 1 8 1 1 . .\nO3 O 2.43 8 1 1 . .\nH4 H 0.6 9 1 1 . .\nH5 H 0.6 7.5 1.9 1 . .\n\
         H6 H 0.6 7.5 0.1 1 . .\n",
    );
    assert_eq!(s.molecules.len(), 3);
    let acetate = &s.molecules[0];
    assert_eq!(
        charges(acetate).iter().map(|&c| i32::from(c)).sum::<i32>(),
        -1
    );
    let water = &s.molecules[1].molecule;
    assert_eq!(water.atom(AtomIdx(0)).hydrogen_count, Some(2));
    let methanol = &s.molecules[2].molecule;
    assert_eq!(methanol.atom(AtomIdx(1)).hydrogen_count, Some(1));
    assert_eq!(methanol.atom(AtomIdx(1)).charge, 0);
}

#[test]
fn chelate_hole_moves_to_donor_oxygen() {
    // Cu bound by both O of a malondialdehyde enolate (H for the methyls).
    let elements = [
        Element::from_symbol("Cu").unwrap(),
        Element::O,
        Element::C,
        Element::C,
        Element::C,
        Element::O,
        Element::H,
        Element::H,
        Element::H,
    ];
    let positions = [
        [0.0, 0.0, 0.0],
        [1.4, 1.3, 0.0],
        [2.7, 1.3, 0.0],
        [3.4, 0.0, 0.0],
        [2.7, -1.3, 0.0],
        [1.4, -1.3, 0.0],
        [3.2, 2.2, 0.0],
        [4.5, 0.0, 0.0],
        [3.2, -2.2, 0.0],
    ];
    let neighbors = vec![
        vec![1, 5],
        vec![0, 2],
        vec![1, 3, 6],
        vec![2, 4, 7],
        vec![3, 5, 8],
        vec![0, 4],
        vec![2],
        vec![3],
        vec![4],
    ];
    let m = chem::molecule(&elements, &positions, &neighbors, false);
    let q = charges_of(&m);
    assert_eq!(q[0], 1, "{q:?}");
    assert_eq!(q.iter().filter(|&&c| c == -1).count(), 1, "{q:?}");
    assert_eq!(q[3], 0, "the central carbon keeps no charge: {q:?}");
}

fn charges_of(m: &Molecule) -> Vec<i8> {
    m.atoms().map(|(_, a)| a.charge).collect()
}

#[test]
fn shift_hole_flips_alternating_path() {
    use chematic_core::{Atom, MoleculeBuilder};
    // O=C-C (hole on the last C) -> O-C=C.
    let mut b = MoleculeBuilder::new();
    for e in [Element::O, Element::C, Element::C] {
        b.add_atom(Atom::new(e));
    }
    b.add_bond(AtomIdx(0), AtomIdx(1), BondOrder::Double)
        .unwrap();
    b.add_bond(AtomIdx(1), AtomIdx(2), BondOrder::Single)
        .unwrap();
    let mut m = b.build();
    chem::shift_hole(&mut m, 2, &|k| k == 0);
    let orders: Vec<BondOrder> = m.bonds().map(|(_, b)| b.order).collect();
    assert_eq!(orders, [BondOrder::Single, BondOrder::Double]);
    // A long polyene with no target: the search stops, nothing changes.
    let mut b = MoleculeBuilder::new();
    for _ in 0..16 {
        b.add_atom(Atom::new(Element::C));
    }
    for k in 0..15u32 {
        let order = if k % 2 == 0 {
            BondOrder::Single
        } else {
            BondOrder::Double
        };
        b.add_bond(AtomIdx(k), AtomIdx(k + 1), order).unwrap();
    }
    let mut m = b.build();
    let before: Vec<BondOrder> = m.bonds().map(|(_, b)| b.order).collect();
    chem::shift_hole(&mut m, 0, &|_| false);
    let after: Vec<BondOrder> = m.bonds().map(|(_, b)| b.order).collect();
    assert_eq!(before, after);
}

#[test]
fn untagged_alternative_sites_keep_one() {
    // Two half-occupied water sites 1.3 Å apart; methane locates H.
    let s = run10(
        "O1W O 5 5 5 0.5 . .\nO2W O 6.3 5 5 0.5 . .\n\
         C1 C 1 1 1 1 . .\nH1 H 2.09 1 1 1 . .\n",
    );
    assert_eq!(s.dropped_disorder_labels, ["O2W"]);
    let water = &s.molecules[0].molecule;
    assert_eq!(water.atom_count(), 1);
    assert_eq!(water.atom(AtomIdx(0)).hydrogen_count, Some(2));
    // A mixed F/O site: the minor element goes. Three coincident thirds:
    // the first row stays.
    let s = run10("F1 F 5 5 5 0.75 . .\nO1 O 5 5 5 0.25 . .\n");
    assert_eq!(s.dropped_disorder_labels, ["O1"]);
    let s = run10("O1 O 5 5 5 0.25 . .\nF1 F 5 5 5 0.75 . .\n");
    assert_eq!(s.dropped_disorder_labels, ["O1"]);
    let s = run10("N1 N 5 5 5 0.33 . .\nN2 N 5 5.05 5 0.33 . .\nN3 N 5 4.95 5 0.33 . .\n");
    assert_eq!(s.dropped_disorder_labels, ["N2", "N3"]);
    // Bonded partial carbons with occupancies above one in sum are kept.
    let s = run10("C1 C 5 5 5 0.6 . .\nC2 C 6.5 5 5 0.6 . .\n");
    assert!(s.dropped_disorder_labels.is_empty());
    assert_eq!(s.molecules.len(), 1);
}

#[test]
fn groups_in_separate_assemblies_still_compete() {
    let s = run10("C1A C 5 5 5 0.8 A 1\nC1B C 5.3 5 5 0.2 B 2\nC2 C 6.5 5 5 1 . .\n");
    assert_eq!(s.dropped_disorder_labels, ["C1B"]);
    assert_eq!(s.molecules.len(), 1);
    assert_eq!(s.molecules[0].source_labels, ["C1A", "C2"]);
}

#[test]
fn disorder_across_symmetry_element_keeps_one_image() {
    let inv = "loop_ _symmetry_equiv_pos_as_xyz 'x,y,z' '-x,-y,-z'\n";
    let cols = "loop_ _atom_site_label _atom_site_type_symbol _atom_site_fract_x \
        _atom_site_fract_y _atom_site_fract_z _atom_site_occupancy \
        _atom_site_disorder_assembly _atom_site_disorder_group\n";
    // SHELX negative part: the inverted copy would bond to the original.
    let s = run(&format!(
        "{inv}{cols}C1 C 0.1 0.02 0 0.5 . -1\nC2 C 0.3 0.02 0 0.5 . -1\n"
    ));
    assert!(s.has_special_position_disorder);
    assert_eq!(s.molecules.len(), 1);
    assert_eq!(formula(&s.molecules[0]), "C2");
    assert_eq!(s.molecules[0].copies_in_cell, 1);
    // Untagged half atom overlapping its own image.
    let s = run(&format!("{inv}{cols}C1 C 0.04 0 0 0.5 . .\n"));
    assert_eq!(s.cell_atom_count, 1);
    assert_eq!(formula(&s.molecules[0]), "C1");
}

#[test]
fn hydrogen_pairs_are_not_bonded() {
    let s = run10("H1 H 5 5 5 1 . .\nH2 H 5.7 5 5 1 . .\n");
    assert_eq!(s.molecules.len(), 2);
}

#[test]
fn oxoanion_valence_and_hydrogen_free_oxygen() {
    // Perchlorate in a hydrogen-free structure: Cl(=O)3O-, no implicit H.
    let s = run10(
        "Cl1 Cl 5 5 5 1 . .\nO1 O 5.83 5.83 5.83 1 . .\nO2 O 4.17 4.17 5.83 1 . .\n\
         O3 O 4.17 5.83 4.17 1 . .\nO4 O 5.83 4.17 4.17 1 . .\n",
    );
    let m = &s.molecules[0];
    assert_eq!(charges(m).iter().map(|&c| i32::from(c)).sum::<i32>(), -1);
    let doubles = m
        .molecule
        .bonds()
        .filter(|(_, b)| b.order == BondOrder::Double)
        .count();
    assert_eq!(doubles, 3);
    // CO2: its O atoms need no pin and keep implicit-hydrogen form.
    let s = run10("C1 C 5 5 5 1 . .\nO1 O 6.16 5 5 1 . .\nO2 O 3.84 5 5 1 . .\n");
    let m = &s.molecules[0].molecule;
    assert_eq!(m.atom(AtomIdx(1)).hydrogen_count, None);
    assert_eq!(charges(&s.molecules[0]), [0, 0, 0]);
}

#[test]
fn nitrile_and_ammonium_need_no_change() {
    let s = run10(
        "N1 N 1 1 1 1 . .\nH1 H 1.6 1.6 1.6 1 . .\nH2 H 0.4 0.4 1.6 1 . .\n\
         H3 H 0.4 1.6 0.4 1 . .\nH4 H 1.6 0.4 0.4 1 . .\n\
         C1 C 5 5 5 1 . .\nN2 N 6.16 5 5 1 . .\nC2 C 3.54 5 5 1 . .\n\
         H5 H 3.18 6 5 1 . .\nH6 H 3.18 4.5 5.87 1 . .\nH7 H 3.18 4.5 4.13 1 . .\n",
    );
    assert_eq!(charges(&s.molecules[0])[0], 1);
    let nitrile = &s.molecules[1].molecule;
    assert!(nitrile.bonds().any(|(_, b)| b.order == BondOrder::Triple));
    assert!(charges(&s.molecules[1]).iter().all(|&c| c == 0));
}

#[test]
fn nitro_group_stays_charge_separated() {
    let s = run10(
        "C1 C 5 6.397 5 1 . .\nC2 C 6.21 5.698 5 1 . .\nC3 C 6.21 4.302 5 1 . .\n\
         C4 C 5 3.603 5 1 . .\nC5 C 3.79 4.302 5 1 . .\nC6 C 3.79 5.698 5 1 . .\n\
         H2 H 7.15 6.24 5 1 . .\nH3 H 7.15 3.76 5 1 . .\nH4 H 5 2.52 5 1 . .\n\
         H5 H 2.85 3.76 5 1 . .\nH6 H 2.85 6.24 5 1 . .\n\
         N1 N 5 7.87 5 1 . .\nO1 O 6.08 8.44 5 1 . .\nO2 O 3.92 8.44 5 1 . .\n",
    );
    let mut q = charges(&s.molecules[0]);
    q.sort_unstable();
    assert_eq!(q.first(), Some(&-1));
    assert_eq!(q.last(), Some(&1));
}

#[test]
fn hypervalent_main_group_centres_are_ate_anions() {
    // PF6-: P with six bonds takes one negative charge.
    let s = run10(
        "P1 P 5 5 5 1 . .\nF1 F 6.6 5 5 1 . .\nF2 F 3.4 5 5 1 . .\nF3 F 5 6.6 5 1 . .\n\
         F4 F 5 3.4 5 1 . .\nF5 F 5 5 6.6 1 . .\nF6 F 5 5 3.4 1 . .\n",
    );
    assert_eq!(charges(&s.molecules[0]), [-1, 0, 0, 0, 0, 0, 0]);
    // BeCl4 2-: Be is a main-group centre here, not a coordination metal.
    let s = run10(
        "Be1 Be 5 5 5 1 . .\nCl1 Cl 6.15 6.15 6.15 1 . .\nCl2 Cl 6.15 3.85 3.85 1 . .\n\
         Cl3 Cl 3.85 6.15 3.85 1 . .\nCl4 Cl 3.85 3.85 6.15 1 . .\n",
    );
    let m = &s.molecules[0];
    assert_eq!(charges(m), [-2, 0, 0, 0, 0]);
    assert!(
        m.molecule
            .bonds()
            .all(|(_, b)| b.order == BondOrder::Single)
    );
}

#[test]
fn metal_bound_ether_keeps_its_carbons_and_the_metal() {
    // Dimethyl ether on Zn: the Zn–O contact is a third bond for O and
    // must not push out an O–C bond (or be dropped itself).
    let s = run10(
        "O1 O 5 5 5 1 . .\nC1 C 6.17 5 5.75 1 . .\nC2 C 3.83 5 5.75 1 . .\n\
         Zn1 Zn 5 5 3 1 . .\n",
    );
    assert_eq!(s.molecules.len(), 1);
    let m = &s.molecules[0].molecule;
    assert_eq!(m.bond_count(), 3);
    assert_eq!(
        m.bonds()
            .filter(|(_, b)| b.order == BondOrder::Dative)
            .count(),
        1
    );
}

#[test]
fn carbon_bound_halogen_has_no_halogen_halogen_bond() {
    // CH3Cl whose Cl overlaps a second Cl image 2.0 Å away: no Cl–Cl bond,
    // while a free Cl2 (1.99 Å) stays bonded.
    let s = run10("C1 C 3.2 5 5 1 . .\nCl1 Cl 5 5 5 1 . .\nCl2 Cl 7 5 5 1 . .\n");
    assert!(s.molecules.iter().all(|m| m.molecule.bond_count() <= 1));
    let s = run10("Cl1 Cl 5 5 5 1 . .\nCl2 Cl 6.99 5 5 1 . .\n");
    assert_eq!(s.molecules.len(), 1);
}

#[test]
fn excessive_periodic_neighbor_search_is_refused() {
    let input = format!("data_t\n{CELL_7}{SITES}C1 C 0 0 0\n");
    for tolerance in [10000.0, f64::MAX] {
        for disorder in [CifDisorderPolicy::MajorPart, CifDisorderPolicy::All] {
            let options = CifMoleculeOptions {
                bond_tolerance: tolerance,
                disorder,
                ..Default::default()
            };
            assert!(matches!(
                cif_molecules(&input, &options),
                Err(CifMoleculeError::NeighborSearchTooLarge)
            ));
        }
    }
    assert!(cif_molecules(&input, &Default::default()).is_ok());
}

#[test]
fn nonfinite_coordinates_from_cartesian_conversion_are_refused() {
    let input = "data_t\n_cell_length_a 0.01 _cell_length_b 0.01 _cell_length_c 0.01\n\
        _cell_angle_alpha 90 _cell_angle_beta 90 _cell_angle_gamma 90\n\
        loop_ _atom_site_label _atom_site_Cartn_x _atom_site_Cartn_y _atom_site_Cartn_z\n\
        C1 1e308 0 0\n";
    assert!(matches!(
        cif_molecules(input, &Default::default()),
        Err(CifMoleculeError::Cif(CifError::InvalidCoordinate(_)))
    ));
}

#[test]
fn nonfinite_coordinates_from_symmetry_are_refused() {
    let input = format!(
        "data_t\n{CELL_7}loop_ _symmetry_equiv_pos_as_xyz 'x,y,z' 'x+y,y,z'\n\
         {SITES}C1 C 1e308 1e308 0\n"
    );
    assert!(matches!(
        cif_molecules(&input, &Default::default()),
        Err(CifMoleculeError::Cif(CifError::InvalidCoordinate(_)))
    ));
}

#[test]
fn occupancy_must_be_finite_and_nonnegative() {
    for value in ["NaN", "inf", "-inf", "-0.25", "1e999"] {
        for disorder in [CifDisorderPolicy::MajorPart, CifDisorderPolicy::All] {
            let input = format!(
                "data_t\n{CELL_7}loop_ _atom_site_label _atom_site_fract_x \
                 _atom_site_fract_y _atom_site_fract_z _atom_site_occupancy\nC1 0 0 0 {value}\n"
            );
            let result = cif_molecules(
                &input,
                &CifMoleculeOptions {
                    disorder,
                    ..Default::default()
                },
            );
            assert!(
                matches!(result, Err(CifMoleculeError::InvalidOccupancy(ref found)) if found == value)
            );
        }
    }
    for value in ["0", "1", "0.5(2)", "?", "."] {
        let input = format!(
            "data_t\n{CELL_7}loop_ _atom_site_label _atom_site_fract_x \
             _atom_site_fract_y _atom_site_fract_z _atom_site_occupancy\nC1 0 0 0 {value}\n"
        );
        assert!(
            cif_molecules(&input, &Default::default()).is_ok(),
            "{value}"
        );
    }
}

#[test]
fn bond_tolerance_must_be_finite_and_nonnegative() {
    let input = format!("data_t\n{CELL_7}{SITES}C1 C 0 0 0\n");
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -0.1] {
        for disorder in [CifDisorderPolicy::MajorPart, CifDisorderPolicy::All] {
            let options = CifMoleculeOptions {
                bond_tolerance: value,
                disorder,
                ..Default::default()
            };
            let error = cif_molecules(&input, &options).unwrap_err();
            assert!(matches!(error, CifMoleculeError::InvalidBondTolerance(_)));
            assert!(error.to_string().contains("bond tolerance"));
        }
    }
    let options = CifMoleculeOptions {
        bond_tolerance: 0.0,
        ..Default::default()
    };
    assert!(cif_molecules(&input, &options).is_ok());
}

#[test]
fn cif_numbers_preserve_exponents_and_validate_uncertainties() {
    for (token, expected) in [
        ("1.25(3)e-2", 0.0125),
        ("-2(5)E+1", -20.0),
        ("4.5e-1(2)", 0.45),
        ("1.0(2)", 1.0),
        ("0e-9999", 0.0),
    ] {
        assert!(
            (finite_cif_number(token).unwrap() - expected).abs() < 1e-12,
            "{token}"
        );
    }
    for token in [
        "1()", "1(x)", "1(2", "1(2)junk", "1(2)(3)", "1e2(3)e4", "1e-9999", "NaN", "inf",
    ] {
        assert!(finite_cif_number(token).is_none(), "{token}");
    }
}

#[test]
fn incomplete_atom_site_rows_are_not_silently_discarded() {
    let text = format!("data_t\n{CELL_7}{SITES}C1 C 0 0 0\nC2 C 0.1 0.2\n");
    assert!(matches!(
        cif_molecules(&text, &Default::default()),
        Err(CifMoleculeError::IncompleteAtomSiteRow {
            row: 2,
            expected: 5,
            actual: 4
        })
    ));
    let text = format!("data_t\n{CELL_7}{SITES}C1 C 0.1\n");
    assert!(matches!(
        cif_molecules(&text, &Default::default()),
        Err(CifMoleculeError::IncompleteAtomSiteRow {
            row: 1,
            expected: 5,
            actual: 3
        })
    ));
}

#[test]
fn explicit_stop_ends_atom_site_loop() {
    let set = run(&format!("{SITES}C1 C 0 0 0\nstop_\n_other_tag value\n"));
    assert_eq!(set.cell_atom_count, 1);
    assert_eq!(set.molecules[0].source_labels, ["C1"]);
}

#[test]
fn repeated_coordinate_headers_are_rejected() {
    let text = format!(
        "data_t\n{CELL_7}loop_ _atom_site_label _atom_site_type_symbol \
        _atom_site_fract_x _atom_site_fract_y _atom_site_fract_z _atom_site_fract_x\n\
        C1 C 0 0 0 0\n"
    );
    assert!(matches!(cif_molecules(&text, &Default::default()),
        Err(CifMoleculeError::DuplicateAtomSiteColumn { column }) if column == "_atom_site_fract_x"));
}

#[test]
fn partial_coordinates_are_distinguished_from_no_atom_site_loop() {
    let text = format!("data_t\n{CELL_7}loop_ _atom_site_label _atom_site_fract_x C1 0\n");
    assert!(matches!(
        cif_molecules(&text, &Default::default()),
        Err(CifMoleculeError::Cif(CifError::MissingCoordinateColumns))
    ));
    let text = format!("data_t\n{CELL_7}loop_ _other a\n");
    assert!(matches!(
        cif_molecules(&text, &Default::default()),
        Err(CifMoleculeError::Cif(CifError::NoAtomSiteLoop))
    ));
}

#[test]
fn missing_labels_count_original_rows_including_dummies() {
    let text = format!(
        "data_t\n{CELL_7}loop_ _atom_site_type_symbol _atom_site_fract_x \
        _atom_site_fract_y _atom_site_fract_z _atom_site_calc_flag\n\
        C 0 0 0 dum\nO 0.3 0.3 0.3 .\n"
    );
    let set = cif_molecules(&text, &Default::default()).unwrap();
    assert_eq!(set.molecules[0].source_labels, ["#2"]);
}

#[test]
fn disorder_group_occupancy_sum_must_not_overflow() {
    let text = format!(
        "data_t\n{CELL_7}loop_ _atom_site_label _atom_site_type_symbol \
        _atom_site_fract_x _atom_site_fract_y _atom_site_fract_z _atom_site_occupancy \
        _atom_site_disorder_assembly _atom_site_disorder_group\n\
        C1 C 0 0 0 1e308 A 1\nC2 C 0.2 0.2 0.2 1e308 A 1\n"
    );
    assert!(matches!(cif_molecules(&text, &Default::default()),
        Err(CifMoleculeError::InvalidOccupancy(message)) if message.contains("overflow")));
}

#[test]
fn uncertainty_exponent_controls_fractional_position_and_occupancy() {
    let text = format!(
        "data_t\n{CELL_7}loop_ _atom_site_label _atom_site_type_symbol \
        _atom_site_fract_x _atom_site_fract_y _atom_site_fract_z _atom_site_occupancy\n\
        C1 C 1(2)e-1 0 0 5(1)e-1\n"
    );
    let set = cif_molecules(&text, &Default::default()).unwrap();
    assert!((set.molecules[0].coordinates[0][0] - 0.7).abs() < 1e-9);
}

#[test]
fn skewed_cell_coincidence_uses_the_true_periodic_image() {
    let lattice = Lattice::from_parameters(10.0, 10.0, 10.0, 90.0, 90.0, 0.1).unwrap();
    // Component-wise rounding picks (-0.5,-0.5), almost 10 Å apart;
    // the alternate image (0.5,-0.5) is about 0.0087 Å apart.
    assert!(sites_coincident(&lattice, [0., 0., 0.], [0.5, 0.5, 0.]).unwrap());
    assert!(!sites_coincident(&lattice, [0., 0., 0.], [0.5, 0.49, 0.]).unwrap());
    let cubic = Lattice::cubic(10.0).unwrap();
    assert!(!sites_coincident(&cubic, [0., 0., 0.], [0.5, 0.5, 0.]).unwrap());
}

#[test]
fn skewed_cell_deduplicates_overlapping_site_images() {
    let cell = "_cell_length_a 10 _cell_length_b 10 _cell_length_c 10\n\
        _cell_angle_alpha 90 _cell_angle_beta 90 _cell_angle_gamma 0.1\n";
    let text = format!("data_t\n{cell}{SITES}C1 C 0 0 0\nC2 C 0.5 0.5 0\n");
    let set = cif_molecules(&text, &Default::default()).unwrap();
    assert_eq!(set.cell_atom_count, 1);
}

#[test]
fn bounded_site_search_matches_small_brute_force_cases() {
    for angles in [
        [90., 90., 90.],
        [90., 90., 45.],
        [75., 85., 70.],
        [90., 90., 0.1],
    ] {
        let lattice =
            Lattice::from_parameters(10., 10., 10., angles[0], angles[1], angles[2]).unwrap();
        for point in [
            [0., 0., 0.],
            [0.5, 0.5, 0.],
            [0.5, 0.49, 0.],
            [0.9999, 0., 0.],
            [0.3, 0.7, 0.2],
        ] {
            let mut expected = false;
            for x in -2..=2 {
                for y in -2..=2 {
                    for z in -2..=2 {
                        let image = [
                            point[0] + f64::from(x),
                            point[1] + f64::from(y),
                            point[2] + f64::from(z),
                        ];
                        expected |= norm(to_cart(&lattice, image)) < SITE_MERGE_ANGSTROM;
                    }
                }
            }
            assert_eq!(
                sites_coincident(&lattice, [0., 0., 0.], point).unwrap(),
                expected,
                "{angles:?} {point:?}"
            );
        }
    }
}

#[test]
fn dotted_cell_and_atom_site_aliases_preserve_fractional_coordinates() {
    let underscore = format!("data_t\n{CELL_7}{SITES}C1 C 0.1 0.2 0.3\n");
    let dotted = underscore
        .replace("_cell_", "_cell.")
        .replace("_atom_site_", "_atom_site.");
    let a = cif_molecules(&underscore, &Default::default()).unwrap();
    let b = cif_molecules(&dotted, &Default::default()).unwrap();
    assert_eq!(shape(&a), shape(&b));
    assert_eq!(a.molecules[0].coordinates, b.molecules[0].coordinates);
    assert_eq!(b.molecules[0].source_labels, ["C1"]);
}

#[test]
fn dotted_cartesian_and_disorder_columns_match_legacy_spelling() {
    let cell = CELL_7.replace("_cell_", "_cell.");
    let text = format!(
        "data_t\n{cell}loop_ _ATOM_SITE.label _atom_site.type_symbol \
        _atom_site.Cartn_x _atom_site.Cartn_y _atom_site.Cartn_z _atom_site.occupancy \
        _atom_site.disorder_assembly _atom_site.disorder_group\n\
        C1 C 0.7 1.4 2.1 0.7 A 1\nC2 C 2.1 2.1 2.1 0.3 A 2\n"
    );
    let set = cif_molecules(&text, &Default::default()).unwrap();
    assert_eq!(set.dropped_disorder_labels, ["C2"]);
    assert_eq!(set.molecules[0].source_labels, ["C1"]);
    for (actual, expected) in set.molecules[0].coordinates[0].iter().zip([0.7, 1.4, 2.1]) {
        assert!((actual - expected).abs() < 1e-9);
    }
}

#[test]
fn duplicate_underscore_and_dotted_aliases_are_rejected() {
    let text = format!(
        "data_t\n{CELL_7}loop_ _atom_site.label _atom_site_type_symbol \
        _atom_site.fract_x _atom_site_fract_x _atom_site.fract_y _atom_site.fract_z\n\
        C1 C 0 0 0 0\n"
    );
    assert!(matches!(cif_molecules(&text, &Default::default()),
        Err(CifMoleculeError::DuplicateAtomSiteColumn { column }) if column == "_atom_site_fract_x"));
}

#[test]
fn dotted_calculation_flags_skip_dummy_rows_without_renumbering() {
    let text = format!(
        "data_t\n{CELL_7}loop_ _atom_site.type_symbol _atom_site.fract_x \
        _atom_site.fract_y _atom_site.fract_z _atom_site.calc_flag\n\
        C 0 0 0 DUM\nO 0.3 0.3 0.3 .\n"
    );
    let set = cif_molecules(&text, &Default::default()).unwrap();
    assert_eq!(set.molecules[0].source_labels, ["#2"]);
}
