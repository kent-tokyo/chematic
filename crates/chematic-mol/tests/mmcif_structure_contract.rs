use std::io::Read;

use chematic_mol::{
    CcdError, MmcifParseLimits, MmcifStructureError, parse_ccd_component, parse_mmcif_structure,
    parse_mmcif_structure_with_limits,
};
use chematic_smarts::{find_matches, parse_smarts};
use flate2::read::GzDecoder;

const ATOM_COLUMNS: &str = "data_fixture
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.auth_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
";
const ATOMS: &str = "HETATM 1 C C1 Cauthor . LIG A A . 21 A 0 0 0 1
HETATM 2 O O1 Oauthor left LIG A A . 21 A 2 0 0 1
HETATM 3 O O1 Oauthor right LIG A A . 21 A -2 0 0 1
HETATM 4 C C1 Cauthor . LIG B A . 21 A 30 0 0 1
HETATM 5 O O O . HOH W A . 22 ? 6 0 0 1
HETATM 6 Zn ZN ZN . ZN Z A . 23 ? -5 0 0 1
HETATM 7 O O O . HOH W A . 22 ? 0 0 0 2
HETATM 8 C C1 Cauthor . LIG A A . 21 A 20 0 0 2
ATOM 9 C CA CA . ALA P A 4 21 ? 5 0 0 1
";
const CCD: &str = "data_LIG
_chem_comp.id LIG
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
LIG C1 C 0
LIG O1 O 0
LIG O2 O 0
LIG H1 H 0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
LIG C1 O1 SING
LIG C1 O2 SING
LIG C1 H1 SING
";
const CONNECTIONS: &str = "loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.pdbx_ptnr1_PDB_ins_code
_struct_conn.pdbx_ptnr1_label_alt_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_seq_id
link-left covale A 21 LIG A left P 4
coordination metalc A 21 LIG A right Z .
";

#[test]
fn selected_conformer_maps_to_source_rows_and_reports_incomplete_chemistry() {
    let doc = parse_mmcif_structure(&[ATOM_COLUMNS, ATOMS, CONNECTIONS].concat()).unwrap();
    let template = parse_ccd_component(CCD).unwrap();
    assert!(matches!(
        doc.extract_ligand(0, &template, None, false),
        Err(MmcifStructureError::AlternateLocationRequired(ids)) if ids == ["left", "right"]
    ));
    let left = doc
        .extract_ligand(0, &template, Some("left"), false)
        .unwrap();
    let right = doc
        .extract_ligand(0, &template, Some("right"), false)
        .unwrap();
    assert_eq!(left.molecule.atom_count(), 4);
    assert_eq!(left.molecule.bond_count(), 3);
    assert_eq!(left.alternate_location.as_deref(), Some("left"));
    assert_eq!(left.observations[0].unwrap().atom_index, 0);
    assert_eq!(left.observations[1].unwrap().atom_index, 1);
    assert_eq!(left.observations[1].unwrap().coordinates, [2.0, 0.0, 0.0]);
    assert_eq!(right.observations[1].unwrap().atom_index, 2);
    assert!(left.observations[2..].iter().all(Option::is_none));
    assert_eq!(left.missing_heavy_atom_ids, ["O2"]);
    assert_eq!(left.covalent_connection_ids, ["link-left"]);
    assert!(right.covalent_connection_ids.is_empty());
    assert!(!left.stereo_lost);

    let other_chain = doc.extract_ligand(1, &template, None, false).unwrap();
    assert_eq!(other_chain.observations[0].unwrap().atom_index, 3);
    assert!(other_chain.covalent_connection_ids.is_empty());
    assert_eq!(
        doc.document().residues[1].identity.auth_asym_id.as_deref(),
        Some("A")
    );
    let second_model = doc.extract_ligand(5, &template, None, false).unwrap();
    assert_eq!(second_model.observations[0].unwrap().atom_index, 7);
}

#[test]
fn contacts_use_the_selected_model_and_conformer_and_include_the_cutoff() {
    let doc = parse_mmcif_structure(&[ATOM_COLUMNS, ATOMS].concat()).unwrap();
    let left = doc.residue_contacts(0, Some("left"), 4.0).unwrap();
    assert_eq!(left.len(), 2);
    assert_eq!(
        (
            left[0].residue_index,
            left[0].ligand_atom_index,
            left[0].neighbor_atom_index
        ),
        (2, 1, 4)
    );
    assert_eq!(left[0].distance_angstrom, 4.0);
    assert_eq!((left[1].residue_index, left[1].neighbor_atom_index), (6, 8));
    assert_eq!(left[1].distance_angstrom, 3.0);
    let right = doc.residue_contacts(0, Some("right"), 4.0).unwrap();
    assert_eq!(right.len(), 1);
    assert_eq!(
        (
            right[0].residue_index,
            right[0].ligand_atom_index,
            right[0].neighbor_atom_index
        ),
        (3, 2, 5)
    );
    assert_eq!(right[0].distance_angstrom, 3.0);
    assert!(matches!(
        doc.residue_contacts(0, Some("unknown"), 4.0),
        Err(MmcifStructureError::UnknownAlternateLocation(_))
    ));
    assert!(matches!(
        doc.residue_contacts(0, Some("left"), f64::NAN),
        Err(MmcifStructureError::InvalidCutoff)
    ));
    assert!(matches!(
        doc.residue_contacts(100, None, 4.0),
        Err(MmcifStructureError::ResidueIndex(100))
    ));
}

#[test]
fn rejects_bad_identity_template_and_connection_data() {
    let text = [ATOM_COLUMNS, ATOMS].concat();
    let template = parse_ccd_component(CCD).unwrap();
    let doc = parse_mmcif_structure(&text).unwrap();
    assert!(matches!(
        doc.extract_ligand(2, &template, None, false),
        Err(MmcifStructureError::ComponentMismatch { .. })
    ));
    let bad = parse_mmcif_structure(&text.replace("2 O O1", "2 C O1")).unwrap();
    assert!(matches!(
        bad.extract_ligand(0, &template, Some("left"), false),
        Err(MmcifStructureError::AtomMismatch(1))
    ));
    let bad =
        parse_mmcif_structure(&text.replace("3 O O1 Oauthor right", "3 O O1 Oauthor .")).unwrap();
    assert!(matches!(
        bad.extract_ligand(0, &template, None, false),
        Err(MmcifStructureError::AmbiguousAtom(_))
    ));
    let limited = MmcifParseLimits {
        max_atoms: 1,
        ..MmcifParseLimits::default()
    };
    assert!(matches!(
        parse_mmcif_structure_with_limits(&text, &limited),
        Err(MmcifStructureError::Residues(_))
    ));
    let bad = [
        text.as_str(),
        "loop_\n_struct_conn.id\n_struct_conn.conn_type_id\nbroken\n",
    ]
    .concat();
    assert!(matches!(
        parse_mmcif_structure(&bad),
        Err(MmcifStructureError::InvalidConnection(0))
    ));
    assert!(matches!(
        parse_mmcif_structure("data_x\n'broken"),
        Err(MmcifStructureError::Syntax(_))
    ));
}

#[test]
fn supports_scalar_links_bare_controls_and_keeps_the_first_coordinate_block() {
    let scalar = "
_struct_conn.id 'data_link'
_struct_conn.conn_type_id covale
_struct_conn.ptnr1_auth_asym_id A
_struct_conn.ptnr1_auth_seq_id 21
_struct_conn.ptnr1_label_asym_id A
_struct_conn.ptnr2_label_asym_id P
";
    let text = [
        ATOM_COLUMNS,
        ATOMS,
        "stop_\n",
        scalar,
        "DATA_second\n",
        CONNECTIONS,
    ]
    .concat();
    let structure = parse_mmcif_structure(&text).unwrap();
    let ccd = parse_ccd_component(CCD).unwrap();
    let ligand = structure
        .extract_ligand(0, &ccd, Some("left"), false)
        .unwrap();
    assert_eq!(structure.document().parsed.atoms.len(), 9);
    assert_eq!(ligand.covalent_connection_ids, ["data_link"]);
}

#[test]
fn deposited_1ake_supports_ap5_substructure_hits_and_reference_contacts() {
    let mut text = String::new();
    GzDecoder::new(&include_bytes!("fixtures/mmcif_structure/1ake.cif.gz")[..])
        .read_to_string(&mut text)
        .unwrap();
    let structure = parse_mmcif_structure(&text).unwrap();
    let document = structure.document();
    let ccd = parse_ccd_component(include_str!("fixtures/mmcif_structure/AP5.cif")).unwrap();
    assert_eq!(document.parsed.atoms.len(), 3816);
    let ligands: Vec<_> = document
        .residues
        .iter()
        .enumerate()
        .filter(|(_, r)| r.identity.label_comp_id.as_deref() == Some("AP5"))
        .collect();
    assert_eq!(ligands.len(), 2);
    let (index, a) = ligands[0];
    let (_, b) = ligands[1];
    assert_eq!(a.identity.label_asym_id.as_deref(), Some("C"));
    assert_eq!(a.identity.auth_asym_id.as_deref(), Some("A"));
    assert_eq!(b.identity.auth_asym_id.as_deref(), Some("B"));
    assert!(matches!(
        structure.extract_ligand(index, &ccd, Some("A"), false),
        Err(MmcifStructureError::Ccd(CcdError::StereoLoss))
    ));
    let ligand = structure
        .extract_ligand(index, &ccd, Some("A"), true)
        .unwrap();
    assert!(ligand.stereo_lost);
    assert!(ligand.missing_heavy_atom_ids.is_empty());
    assert_eq!(ligand.observations.iter().flatten().count(), 57);
    let query = parse_smarts("[P]-[O]-[P]").unwrap();
    let hits = find_matches(&query, &ligand.molecule);
    assert!(!hits.is_empty());
    for hit in hits {
        for atom in hit.values() {
            let source = ligand.observations[atom.0 as usize].unwrap();
            assert_eq!(document.atom_to_residue[source.atom_index], index);
            let identity = &document.atom_ids[source.atom_index];
            assert_eq!(
                identity.label_atom_id.as_deref(),
                Some(ccd.atoms[atom.0 as usize].atom_id.as_str())
            );
            assert!(identity.alt_id.as_deref().is_none_or(|alt| alt == "A"));
        }
    }
    let contacts = structure.residue_contacts(index, Some("A"), 4.0).unwrap();
    assert_eq!(contacts.len(), 50);
    let closest = contacts
        .iter()
        .min_by(|a, b| a.distance_angstrom.total_cmp(&b.distance_angstrom))
        .unwrap();
    assert_eq!(
        (closest.ligand_atom_index, closest.neighbor_atom_index),
        (3333, 1193)
    );
    assert!((closest.distance_angstrom - 2.002045454029455).abs() < 1e-12);
}

#[test]
fn retains_nucleic_acid_and_glycan_residue_identities() {
    let atoms = "ATOM 1 P P P . DA DN D 1 100 ? 0 0 0 1
ATOM 2 P P P . A RN R 1 100 ? 1 0 0 1
HETATM 3 C C1 C1 . NAG G T . 100 ? 2 0 0 1
HETATM 4 C C1 C1 . NAG G T . 101 ? 3 0 0 1
";
    let structure = parse_mmcif_structure(&[ATOM_COLUMNS, atoms].concat()).unwrap();
    let document = structure.document();
    assert_eq!(document.atom_to_residue, [0, 1, 2, 3]);
    for (index, (comp, chain, seq)) in [
        ("DA", "DN", "100"),
        ("A", "RN", "100"),
        ("NAG", "G", "100"),
        ("NAG", "G", "101"),
    ]
    .into_iter()
    .enumerate()
    {
        let residue = &document.residues[index];
        assert_eq!(residue.atom_indices, [index]);
        assert_eq!(residue.identity.label_asym_id.as_deref(), Some(chain));
        assert_eq!(residue.identity.label_comp_id.as_deref(), Some(comp));
        assert_eq!(residue.identity.auth_seq_id.as_deref(), Some(seq));
    }
}

#[test]
fn structure_errors_have_distinct_messages() {
    use chematic_mol::MmcifStructureError as E;
    let errors = [
        E::Syntax("x".into()),
        E::ResidueIndex(3),
        E::AlternateLocationRequired(vec!["A".into(), "B".into()]),
        E::UnknownAlternateLocation("C".into()),
        E::ComponentMismatch {
            residue: Some("ALA".into()),
            ccd: "GLY".into(),
        },
        E::AtomMismatch(4),
        E::AmbiguousAtom("CA".into()),
        E::InvalidConnection(5),
        E::InvalidCutoff,
        E::UnknownModel(2),
        E::UnknownAssembly("9".into()),
        E::ExpandedAtomLimit(10),
        E::ChainInstanceIndex(6),
        E::SameChain,
        E::UnknownChain("Z".into()),
        E::InvalidAlignment("gap".into()),
    ];
    let messages: std::collections::HashSet<String> =
        errors.iter().map(ToString::to_string).collect();
    assert_eq!(messages.len(), errors.len());
    assert!(messages.iter().all(|m| !m.is_empty()));
}
