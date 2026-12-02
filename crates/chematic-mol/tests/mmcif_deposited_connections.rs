use std::io::Read;

use chematic_mol::{MmcifStructureError, parse_mmcif_macromolecule};
use flate2::read::GzDecoder;

#[test]
fn insulin_connections_match_the_deposited_partners_and_symmetry() {
    let mut input = String::new();
    GzDecoder::new(&include_bytes!("fixtures/mmcif_macromolecule/4ins.cif.gz")[..])
        .read_to_string(&mut input)
        .unwrap();
    let molecule = parse_mmcif_macromolecule(&input).unwrap();
    let source = molecule.structure().document();
    let expected = [
        ("disulf", ("A", 6, "SG", "1_555"), ("A", 11, "SG", "1_555")),
        ("disulf", ("A", 7, "SG", "1_555"), ("B", 7, "SG", "1_555")),
        ("disulf", ("A", 20, "SG", "1_555"), ("B", 19, "SG", "1_555")),
        ("disulf", ("C", 6, "SG", "1_555"), ("C", 11, "SG", "1_555")),
        ("disulf", ("C", 7, "SG", "1_555"), ("D", 7, "SG", "1_555")),
        ("disulf", ("C", 20, "SG", "1_555"), ("D", 19, "SG", "1_555")),
        (
            "metalc",
            ("B", 10, "NE2", "1_555"),
            ("E", 101, "ZN", "1_555"),
        ),
        (
            "metalc",
            ("B", 10, "NE2", "2_555"),
            ("E", 101, "ZN", "1_555"),
        ),
        (
            "metalc",
            ("B", 10, "NE2", "3_555"),
            ("E", 101, "ZN", "1_555"),
        ),
        (
            "metalc",
            ("E", 101, "ZN", "1_555"),
            ("H", 213, "O", "1_555"),
        ),
        (
            "metalc",
            ("D", 10, "NE2", "1_555"),
            ("F", 101, "ZN", "1_555"),
        ),
        (
            "metalc",
            ("D", 10, "NE2", "3_555"),
            ("F", 101, "ZN", "1_555"),
        ),
        (
            "metalc",
            ("D", 10, "NE2", "2_555"),
            ("F", 101, "ZN", "1_555"),
        ),
    ];
    let connections = molecule.deposited_connections(1, None).unwrap();
    assert_eq!(connections.len(), expected.len());
    for (i, (record, (kind, first, second))) in connections.iter().zip(expected).enumerate() {
        assert_eq!(record.source_index, i);
        assert_eq!(record.kind, kind);
        let type_index = if kind == "disulf" { i + 1 } else { i - 5 };
        assert_eq!(record.id, format!("{kind}{type_index}"));
        assert_eq!(record.endpoints.len(), 2);
        for (endpoint, (chain, author_pos, atom, symmetry)) in
            record.endpoints.iter().zip([first, second])
        {
            let [atom_index] = endpoint.atom_indices[..] else {
                panic!("expected a single coordinate row for {endpoint:?}");
            };
            let residue = &source.residues[source.atom_to_residue[atom_index]].identity;
            let author_pos = author_pos.to_string();
            assert_eq!(residue.label_asym_id.as_deref(), Some(chain));
            assert_eq!(residue.auth_seq_id.as_deref(), Some(author_pos.as_str()));
            assert_eq!(
                source.atom_ids[atom_index].label_atom_id.as_deref(),
                Some(atom)
            );
            assert_eq!(endpoint.partner.label_asym_id.as_deref(), Some(chain));
            assert_eq!(
                endpoint.partner.auth_seq_id.as_deref(),
                Some(author_pos.as_str())
            );
            assert_eq!(endpoint.partner.label_atom_id.as_deref(), Some(atom));
            assert_eq!(endpoint.partner.symmetry.as_deref(), Some(symmetry));
            assert_eq!(
                endpoint.partner.requires_symmetry(),
                Some(symmetry != "1_555")
            );
        }
    }
    let zinc = source
        .residues
        .iter()
        .position(|r| r.identity.label_asym_id.as_deref() == Some("E"))
        .unwrap();
    assert_eq!(
        molecule.deposited_connections(1, Some(zinc)).unwrap(),
        connections[6..10]
    );
}

#[test]
fn connections_report_alternates_missing_atoms_and_author_only_references() {
    let input = r"data_example
loop_
_atom_site.group_PDB
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.auth_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.auth_comp_id
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
ATOM S SG S1 A CYS CYS X A 2 10A B 0 0 0 1
ATOM S SG S1 B CYS CYS X A 2 10A B 0 1 0 1
ATOM N N N . GLY GLY X A 3 11 ? 0 2 0 1
ATOM S SG S1 B CYS CYS X A 2 10A B 0 3 0 2
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.pdbx_ptnr1_label_alt_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.pdbx_ptnr2_PDB_ins_code
_struct_conn.ptnr2_auth_atom_id
_struct_conn.ptnr3_label_asym_id
_struct_conn.ptnr3_label_seq_id
_struct_conn.ptnr3_label_atom_id
ambiguous covale X 2 SG ? A 10A B S1 X 3 CA
specific covale X 2 SG A A 10A B S1 ? ? ?
";
    let molecule = parse_mmcif_macromolecule(input).unwrap();
    let connections = molecule.deposited_connections(1, None).unwrap();
    assert_eq!(connections.len(), 2);
    let ambiguous = &connections[0].endpoints;
    assert_eq!(ambiguous.len(), 3);
    assert_eq!(ambiguous[0].atom_indices, [0, 1]);
    assert_eq!(ambiguous[1].atom_indices, [0, 1]);
    assert_eq!(ambiguous[2].partner.number, 3);
    assert!(ambiguous[2].atom_indices.is_empty());
    assert_eq!(ambiguous[2].partner.requires_symmetry(), None);
    assert_eq!(
        molecule.deposited_connections(1, Some(1)).unwrap(),
        connections[..1]
    );
    assert_eq!(connections[1].endpoints[0].atom_indices, [0]);
    let second_model = molecule.deposited_connections(2, None).unwrap();
    assert_eq!(second_model[0].endpoints[1].atom_indices, [3]);
    assert!(second_model[1].endpoints[0].atom_indices.is_empty());
    assert!(matches!(
        molecule.deposited_connections(2, Some(0)),
        Err(MmcifStructureError::ResidueIndex(0))
    ));
    assert!(matches!(
        molecule.deposited_connections(3, None),
        Err(MmcifStructureError::UnknownModel(3))
    ));
}

#[test]
fn connections_resolve_chain_only_and_atomless_partners() {
    let input = r"data_example
loop_
_atom_site.group_PDB
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.auth_atom_id
_atom_site.label_comp_id
_atom_site.auth_comp_id
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
ATOM S SG SG CYS CYS X A 2 10 0 0 0 1
ATOM N N N GLY GLY X A 3 11 0 2 0 1
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_atom_id
_struct_conn.ptnr3_label_seq_id
_struct_conn.ptnr3_label_atom_id
_struct_conn.ptnr4_label_asym_id
_struct_conn.ptnr4_label_seq_id
chain covale X SG A N 3 N X 2
";
    let molecule = parse_mmcif_macromolecule(input).unwrap();
    let connections = molecule.deposited_connections(1, None).unwrap();
    assert_eq!(connections.len(), 1);
    let endpoints = &connections[0].endpoints;
    assert_eq!(endpoints[0].atom_indices, [0]);
    assert_eq!(endpoints[1].atom_indices, [1]);
    assert!(endpoints[2].atom_indices.is_empty());
    assert!(endpoints.iter().all(|e| e.atom_indices.len() <= 1));
}
