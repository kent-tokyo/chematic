use std::collections::BTreeMap;
use std::io::Read;

use chematic_mol::{
    MmcifAlignmentObservation, MmcifAlignmentOptions, MmcifChainSelection, MmcifMacromolecule,
    MmcifStructureError, parse_mmcif_macromolecule,
};
use flate2::read::GzDecoder;

fn read(bytes: &[u8]) -> MmcifMacromolecule {
    let mut input = String::new();
    GzDecoder::new(bytes).read_to_string(&mut input).unwrap();
    parse_mmcif_macromolecule(&input).unwrap()
}

#[test]
fn reconstructs_all_observed_atoms_in_the_deposited_streptavidin_tetramer() {
    let input = read(include_bytes!("fixtures/mmcif_macromolecule/1stp.cif.gz"));
    let official = read(include_bytes!(
        "fixtures/mmcif_macromolecule/1stp-assembly1.cif.gz"
    ));
    assert_eq!(input.assembly_ids().collect::<Vec<_>>(), ["1"]);
    let result = input.coordinate_set(1, Some("1"), 4_004).unwrap();
    let expected = official.coordinate_set(1, None, 4_004).unwrap();
    assert_eq!(result.chains().len(), 12);
    for (chain, count) in [("A", 901), ("B", 16), ("C", 84)] {
        for operation in ["1", "2", "3", "4"] {
            let actual = result
                .chains()
                .iter()
                .find(|item| item.label_asym_id == chain && item.operation_ids == [operation])
                .unwrap();
            let label = if operation == "1" {
                chain.to_owned()
            } else {
                format!("{chain}-{operation}")
            };
            let expected_chain = expected
                .chains()
                .iter()
                .find(|item| item.label_asym_id == label)
                .unwrap();
            assert_eq!(actual.atoms.len(), count);
            assert_eq!(expected_chain.atoms.len(), count);
            for (a, b) in actual.atoms.iter().zip(&expected_chain.atoms) {
                let source = &result.document().parsed.atoms[a.atom_index];
                let reference = &expected.document().parsed.atoms[b.atom_index];
                assert_eq!(source.atom_name, reference.atom_name);
                assert_eq!(source.res_name, reference.res_name);
                assert_eq!(source.res_seq, reference.res_seq);
                for (actual, expected) in a.coordinates.into_iter().zip(b.coordinates) {
                    assert!(
                        (actual - expected).abs() <= 0.00051,
                        "{label} {actual} {expected}"
                    );
                }
            }
        }
    }
    assert!(matches!(
        input.coordinate_set(1, Some("1"), 4_003),
        Err(MmcifStructureError::ExpandedAtomLimit(4_003))
    ));
    assert!(matches!(
        input.coordinate_set(1, Some("absent"), 5_000),
        Err(MmcifStructureError::UnknownAssembly(_))
    ));
}

const ATOM_HEADER: &str = "data_example
loop_
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
";

const OPERATIONS: &str = "
loop_
_pdbx_struct_oper_list.id
_pdbx_struct_oper_list.matrix[1][1]
_pdbx_struct_oper_list.matrix[1][2]
_pdbx_struct_oper_list.matrix[1][3]
_pdbx_struct_oper_list.vector[1]
_pdbx_struct_oper_list.matrix[2][1]
_pdbx_struct_oper_list.matrix[2][2]
_pdbx_struct_oper_list.matrix[2][3]
_pdbx_struct_oper_list.vector[2]
_pdbx_struct_oper_list.matrix[3][1]
_pdbx_struct_oper_list.matrix[3][2]
_pdbx_struct_oper_list.matrix[3][3]
_pdbx_struct_oper_list.vector[3]
1 1 0 0 0 0 1 0 0 0 0 1 0
2 1 0 0 10 0 1 0 0 0 0 1 0
3 0 -1 0 0 1 0 0 0 0 0 1 0
";

#[test]
fn applies_noncommuting_operations_right_to_left_and_queries_generated_copies() {
    let generation = "
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
demo '(2,3)(1-2)' A
demo '(3)(2)' A
";
    let text = [
        ATOM_HEADER,
        "1 C CA ALA A 1 10 1 2 0 1\n2 C CA ALA A 1 10 80 20 0 2\n",
        OPERATIONS,
        generation,
    ]
    .concat();
    let input = parse_mmcif_macromolecule(&text).unwrap();
    let set = input.coordinate_set(1, Some("demo"), 4).unwrap();
    let actual: Vec<_> = set
        .chains()
        .iter()
        .map(|chain| chain.atoms[0].coordinates)
        .collect();
    assert_eq!(
        actual,
        [[11., 2., 0.], [21., 2., 0.], [-2., 1., 0.], [-2., 11., 0.]]
    );
    assert_eq!(set.chains()[3].operation_ids, ["3", "2"]);
    assert!(
        set.chains()
            .iter()
            .all(|chain| chain.atoms[0].atom_index == 0)
    );
    let contacts = set.chain_contacts(2, 3, 10.0).unwrap();
    assert_eq!(contacts.len(), 1);
    assert_eq!(contacts[0].distance_angstrom, 10.0);
    assert_eq!(contacts[0].left_atom_index, 0);
    assert_eq!(contacts[0].right_atom_index, 0);
    assert!(set.chain_contacts(2, 3, 9.99).unwrap().is_empty());
    assert!(set.chain_contacts(2, 2, 1.0).is_err());
    assert!(set.chain_contacts(2, 4, 1.0).is_err());
    assert!(set.chain_contacts(2, 3, f64::NAN).is_err());
    for bad in ["(2,3)(1-5)", "(2,3)(1-2", "()", "(1)3", "(3-1)", "2,"] {
        let malformed = text.replace("(2,3)(1-2)", bad);
        let input = parse_mmcif_macromolecule(&malformed).unwrap();
        assert!(input.coordinate_set(1, Some("demo"), 4).is_err(), "{bad}");
    }
}

#[test]
fn protein_dna_and_protein_protein_interfaces_match_a_brute_force_scan() {
    for (data, left, right) in [
        (
            &include_bytes!("fixtures/mmcif_macromolecule/1aay.cif.gz")[..],
            "A",
            "C",
        ),
        (
            &include_bytes!("fixtures/mmcif_macromolecule/1brs.cif.gz")[..],
            "A",
            "D",
        ),
    ] {
        let input = read(data);
        let set = input.coordinate_set(1, None, 10_000).unwrap();
        let chain = |label| {
            set.chains()
                .iter()
                .position(|chain| chain.label_asym_id == label)
                .unwrap()
        };
        let (left, right) = (chain(left), chain(right));
        let actual = set.chain_contacts(left, right, 4.0).unwrap();
        let mut expected: BTreeMap<_, (f64, usize, usize)> = BTreeMap::new();
        let map = &set.document().atom_to_residue;
        for a in &set.chains()[left].atoms {
            for b in &set.chains()[right].atoms {
                let distance = a
                    .coordinates
                    .iter()
                    .zip(b.coordinates)
                    .map(|(x, y)| (x - y).powi(2))
                    .sum::<f64>()
                    .sqrt();
                if distance <= 4.0 {
                    let entry = expected
                        .entry((map[a.atom_index], map[b.atom_index]))
                        .or_insert((f64::INFINITY, 0, 0));
                    let pair = (distance, a.atom_index, b.atom_index);
                    if pair < *entry {
                        *entry = pair;
                    }
                }
            }
        }
        assert!(!actual.is_empty());
        assert_eq!(actual.len(), expected.len());
        for hit in actual {
            let (distance, a, b) = expected
                .remove(&(hit.left_residue_index, hit.right_residue_index))
                .unwrap();
            assert!((distance - hit.distance_angstrom).abs() <= 1e-12);
            assert_eq!((a, b), (hit.left_atom_index, hit.right_atom_index));
            assert!(hit.left_label_seq_id.is_some() && hit.right_label_seq_id.is_some());
        }
        assert!(expected.is_empty());
    }
}

#[test]
fn fits_a_known_transform_and_reports_every_excluded_position() {
    let reference = [
        ATOM_HEADER,
        "1 C CA ALA A 1 1 0 0 0 1\n2 C CA GLY A 2 2 1 0 0 1\n3 C CA SER A 3 3 0 2 0 1\n4 C CA VAL A 4 4 0 0 3 1\n",
    ].concat();
    let mobile = [
        ATOM_HEADER,
        "1 C CA ALA B 6 6 4 5 -1 1\n2 C CA GLY B 7 7 4 6 -1 1\n3 C CA SER B 8 8 2 5 -1 1\n4 C CA VAL B 9 9 4 5 2 1\n",
    ].concat();
    let first = parse_mmcif_macromolecule(&reference).unwrap();
    let second = parse_mmcif_macromolecule(&mobile).unwrap();
    let selection = |label| MmcifChainSelection {
        label_asym_id: label,
        model_num: 1,
        alt_id: None,
    };
    let outcome = first
        .align_chain(
            selection("A"),
            &second,
            selection("B"),
            MmcifAlignmentOptions {
                correspondence: Some(&[(1, 6), (2, 7), (3, 8), (4, 9), (5, 10)]),
                atom_names: &["CA", "O"],
            },
        )
        .unwrap();
    assert!(outcome.transform.rmsd <= 1e-6);
    assert_eq!(outcome.residues.len(), 5);
    for (row, residue) in outcome.residues[..4].iter().enumerate() {
        assert_eq!(residue.atom_pairs[0].reference_atom_index, row);
        assert_eq!(residue.atom_pairs[0].mobile_atom_index, row);
        assert!(residue.rmsd_angstrom.unwrap() <= 1e-6);
        assert_eq!(residue.omissions[0].atom_name, "O");
    }
    assert!(outcome.residues[4].rmsd_angstrom.is_none());
    assert_eq!(
        outcome.residues[4].omissions[0].mobile,
        MmcifAlignmentObservation::Missing
    );
    assert!(
        first
            .align_chain(
                selection("A"),
                &second,
                selection("B"),
                MmcifAlignmentOptions::default()
            )
            .is_err()
    );
}

#[test]
fn alignment_refuses_invalid_options_and_degenerate_pairs() {
    let reference = [
        ATOM_HEADER,
        "1 C CA ALA A 1 1 0 0 0 1\n2 C CA GLY A 2 2 1 0 0 1\n3 C CA SER A 3 3 0 2 0 1\n4 C CA VAL A 4 4 0 0 3 1\n",
    ]
    .concat();
    let line = [
        ATOM_HEADER,
        "1 C CA ALA B 1 1 0 0 0 1\n2 C CA GLY B 2 2 1 0 0 1\n3 C CA SER B 3 3 2 0 0 1\n4 C CA VAL B 4 4 3 0 0 1\n",
    ]
    .concat();
    let first = parse_mmcif_macromolecule(&reference).unwrap();
    let second = parse_mmcif_macromolecule(&line).unwrap();
    let selection = |label| MmcifChainSelection {
        label_asym_id: label,
        model_num: 1,
        alt_id: None,
    };
    let align = |correspondence: Option<&[(i64, i64)]>, atom_names: &[&str]| {
        first.align_chain(
            selection("A"),
            &second,
            selection("B"),
            MmcifAlignmentOptions {
                correspondence,
                atom_names,
            },
        )
    };
    let pairs: &[(i64, i64)] = &[(1, 1), (2, 2), (3, 3), (4, 4)];
    for (correspondence, names) in [
        (Some(pairs), &[][..]),
        (Some(pairs), &["CA", "CA"][..]),
        (Some(&[(0, 1)][..]), &["CA"][..]),
        (Some(&[(1, 1), (1, 2)][..]), &["CA"][..]),
        (Some(pairs), &["CA"][..]),
    ] {
        assert!(matches!(
            align(correspondence, names),
            Err(MmcifStructureError::InvalidAlignment(_))
        ));
    }
    assert!(
        first
            .align_chain(
                selection("Z"),
                &second,
                selection("B"),
                MmcifAlignmentOptions::default()
            )
            .is_err()
    );
    let set = first.coordinate_set(1, None, 100).unwrap();
    assert_eq!(set.model_num(), 1);
    assert_eq!(set.assembly_id(), None);
    assert!(first.coordinate_set(7, None, 100).is_err());
    assert!(first.coordinate_set(1, None, 1).is_err());
}

#[test]
fn assembly_tables_refuse_unknown_chains_and_duplicate_ids() {
    let generation = |chains: &str| {
        format!(
            "
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
demo '(1)' {chains}
"
        )
    };
    let text = |operations: &str, chains: &str| {
        [
            ATOM_HEADER,
            "1 C CA ALA A 1 10 1 2 0 1\n",
            operations,
            &generation(chains),
        ]
        .concat()
    };
    let valid = parse_mmcif_macromolecule(&text(OPERATIONS, "A")).unwrap();
    assert!(valid.coordinate_set(1, Some("demo"), 4).is_ok());
    for (operations, chains) in [
        (OPERATIONS.to_owned(), "Q"),
        (OPERATIONS.to_owned(), "''"),
        (
            OPERATIONS.replace("3 0 -1 0 0 1 0 0 0 0 0 1 0", "1 0 -1 0 0 1 0 0 0 0 0 1 0"),
            "A",
        ),
    ] {
        let failed = parse_mmcif_macromolecule(&text(&operations, chains))
            .map(|input| input.coordinate_set(1, Some("demo"), 4).is_err())
            .unwrap_or(true);
        assert!(failed, "{chains}");
    }
}

#[test]
fn registered_sequences_supply_or_refuse_the_default_correspondence() {
    let ensemble = read(include_bytes!("fixtures/mmcif_macromolecule/1d3z.cif.gz"));
    let model = |model_num| MmcifChainSelection {
        label_asym_id: "A",
        model_num,
        alt_id: None,
    };
    // Same registered sequence in two NMR models: positions pair one-to-one.
    let outcome = ensemble
        .align_chain(
            model(1),
            &ensemble,
            model(2),
            MmcifAlignmentOptions::default(),
        )
        .unwrap();
    assert_eq!(outcome.residues.len(), 76);
    assert!(outcome.transform.rmsd.is_finite());

    let header = "data_seq
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA ALA A 1 1 0 0 0 1
ATOM 2 C CA GLY A 1 2 1 0 0 1
ATOM 3 C CA SER A 1 3 0 2 0 1
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
";
    let build = |sequence: &[&str]| {
        let rows: String = sequence
            .iter()
            .enumerate()
            .map(|(i, mon)| format!("1 {} {mon}\n", i + 1))
            .collect();
        parse_mmcif_macromolecule(&format!("{header}{rows}")).unwrap()
    };
    let chain = || model(1);
    let reference = build(&["ALA", "GLY", "SER"]);
    let same = build(&["ALA", "GLY", "SER"]);
    let renamed = build(&["ALA", "GLY", "THR"]);
    let shorter = build(&["ALA", "GLY"]);
    let align = |other: &MmcifMacromolecule| {
        reference.align_chain(chain(), other, chain(), MmcifAlignmentOptions::default())
    };
    assert!(align(&same).unwrap().transform.rmsd <= 1e-6);
    for other in [&renamed, &shorter] {
        assert!(matches!(
            align(other),
            Err(MmcifStructureError::InvalidAlignment(_))
        ));
    }
}

#[test]
fn nonfinite_operations_and_duplicate_assemblies_are_refused() {
    let generation = "
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
demo '(2)' A
";
    let atoms = "1 C CA ALA A 1 10 1 2 0 1\n";
    let refused = |operations: &str, extra: &str| {
        let text = [ATOM_HEADER, atoms, operations, generation, extra].concat();
        match parse_mmcif_macromolecule(&text) {
            Err(_) => true,
            Ok(input) => input.coordinate_set(1, Some("demo"), 4).is_err(),
        }
    };
    assert!(!refused(OPERATIONS, ""));
    // A matrix element that is not a finite number.
    assert!(refused(
        &OPERATIONS.replace("2 1 0 0 10", "2 inf 0 0 10"),
        ""
    ));
    // Finite operators whose product overflows the coordinates.
    assert!(refused(
        &OPERATIONS.replace("2 1 0 0 10", "2 1e308 1e308 1e308 1e308"),
        ""
    ));
    let assemblies = "
loop_
_pdbx_struct_assembly.id
demo
demo
";
    assert!(refused(OPERATIONS, assemblies));
}
