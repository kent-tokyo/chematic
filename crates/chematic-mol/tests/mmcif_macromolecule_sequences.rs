use std::io::Read;

use chematic_mol::{MmcifMacromolecule, parse_mmcif_macromolecule};
use flate2::read::GzDecoder;

fn read(bytes: &[u8]) -> MmcifMacromolecule {
    let mut input = String::new();
    GzDecoder::new(bytes).read_to_string(&mut input).unwrap();
    parse_mmcif_macromolecule(&input).unwrap()
}

#[test]
fn streptavidin_retains_the_entire_registered_sequence() {
    let source = read(include_bytes!("fixtures/mmcif_macromolecule/1stp.cif.gz"));
    let chains = source.polymer_chains(1).unwrap();
    assert_eq!(chains.len(), 1);
    let positions = chains[0].positions.as_ref().unwrap();
    assert_eq!(positions.len(), 159);
    assert_eq!(
        positions
            .iter()
            .filter(|p| !p.atom_indices.is_empty())
            .count(),
        121
    );
    assert_eq!(positions.first().unwrap().label_seq_id, 1);
    assert_eq!(positions.last().unwrap().label_seq_id, 159);
    assert_eq!(chains[0].canonical_sequence.as_ref().unwrap().len(), 159);
    let doc = source.structure().document();
    for position in positions {
        for &index in &position.atom_indices {
            let residue = &doc.residues[doc.atom_to_residue[index]];
            assert_eq!(residue.identity.model_num, 1);
            assert_eq!(residue.identity.label_seq_id, Some(position.label_seq_id));
            assert!(
                position
                    .residue_indices
                    .contains(&doc.atom_to_residue[index])
            );
        }
    }
}

#[test]
fn preserves_polymer_types_and_modified_rna_monomers() {
    let complex = read(include_bytes!("fixtures/mmcif_macromolecule/1aay.cif.gz"));
    let chains = complex.polymer_chains(1).unwrap();
    assert!(
        chains
            .iter()
            .any(|c| c.polymer_type.as_deref() == Some("polypeptide(L)"))
    );
    assert!(
        chains
            .iter()
            .any(|c| c.polymer_type.as_deref() == Some("polydeoxyribonucleotide"))
    );
    let rna = read(include_bytes!("fixtures/mmcif_macromolecule/1ehz.cif.gz"));
    let chains = rna.polymer_chains(1).unwrap();
    let chain = &chains[0];
    assert_eq!(chain.polymer_type.as_deref(), Some("polyribonucleotide"));
    let position = &chain.positions.as_ref().unwrap()[9];
    assert_eq!(position.component_ids, ["2MG"]);
    assert_eq!(position.label_seq_id, 10);
    assert!(!position.atom_indices.is_empty());
    assert_eq!(
        chain.canonical_sequence.as_ref().unwrap().as_bytes()[9],
        b'G'
    );
}

#[test]
fn model_specific_coordinates_share_the_registration() {
    let ensemble = read(include_bytes!("fixtures/mmcif_macromolecule/1d3z.cif.gz"));
    let doc = ensemble.structure().document();
    let one = ensemble.polymer_chains(1).unwrap();
    let two = ensemble.polymer_chains(2).unwrap();
    assert!(ensemble.polymer_chains(99).is_err());
    assert_eq!(one[0].canonical_sequence, two[0].canonical_sequence);
    for (chain, model) in [(&one[0], 1), (&two[0], 2)] {
        let positions = chain.positions.as_ref().unwrap();
        assert_eq!(positions.len(), 76);
        for position in positions {
            assert!(!position.atom_indices.is_empty());
            assert!(
                position
                    .atom_indices
                    .iter()
                    .all(|&i| doc.parsed.atoms[i].model_num == model)
            );
        }
    }
}

const HEADER: &str = "data_sequence
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
";

#[test]
fn text_identifiers_and_chain_copies_keep_distinct_model_observations() {
    let rows = "ATOM 1 C CA ALA A 1 1 a10 X iA 0 0 0 1
ATOM 2 C CA SER B 1 1 b10 Y ? 1 0 0 1
ATOM 3 C CA GLY A 1 2 a11 X ? 0 0 1 2
";
    let registration = "loop_
_struct_asym.id
_struct_asym.entity_id
A 1
B 1
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 ALA
1 1 SER
1 2 GLY
_pdbx_poly_seq_scheme.asym_id A
_pdbx_poly_seq_scheme.entity_id 1
_pdbx_poly_seq_scheme.seq_id 1
_pdbx_poly_seq_scheme.mon_id ALA
_pdbx_poly_seq_scheme.auth_seq_num a10
_pdbx_poly_seq_scheme.pdb_ins_code iA
";
    let source = parse_mmcif_macromolecule(&[HEADER, rows, registration].concat()).unwrap();
    let model_one = source.polymer_chains(1).unwrap();
    let model_two = source.polymer_chains(2).unwrap();
    let a = model_one[0].positions.as_ref().unwrap();
    let b = model_one[1].positions.as_ref().unwrap();
    assert_eq!(a[0].component_ids, ["ALA", "SER"]);
    assert_eq!(a[0].aliases[0].auth_seq_num.as_deref(), Some("a10"));
    assert_eq!(a[0].aliases[0].insertion_code.as_deref(), Some("iA"));
    assert_eq!(a[0].atom_indices, [0]);
    assert_eq!(b[0].atom_indices, [1]);
    assert!(a[1].atom_indices.is_empty());
    assert!(
        model_two[0].positions.as_ref().unwrap()[0]
            .atom_indices
            .is_empty()
    );
    assert_eq!(
        model_two[0].positions.as_ref().unwrap()[1].atom_indices,
        [2]
    );
    assert!(model_two[1].observed_residue_indices.is_empty());
    let doc = source.structure().document();
    assert_eq!(doc.residues[0].identity.auth_seq_id.as_deref(), Some("a10"));
    assert_eq!(
        doc.residues[0].identity.insertion_code.as_deref(),
        Some("iA")
    );
    assert_eq!(doc.residues[0].identity.auth_asym_id.as_deref(), Some("X"));
}

#[test]
fn coordinates_only_leave_registered_sequence_unknown() {
    let source =
        parse_mmcif_macromolecule(&[HEADER, "ATOM 1 C CA ALA A 1 1 1 A ? 0 0 0 1\n"].concat())
            .unwrap();
    let chains = source.polymer_chains(1).unwrap();
    assert!(chains[0].positions.is_none());
    assert_eq!(chains[0].observed_residue_indices, [0]);
}

#[test]
fn malformed_registration_tables_are_refused() {
    let rows = "ATOM 1 C CA ALA A 1 1 1 A ? 0 0 0 1\n";
    for registration in [
        // A registration tag with no value.
        "_struct_asym.id\nloop_\n_atom_type.symbol\nC\n",
        // The same item twice.
        "_struct_asym.id A\n_struct_asym.id B\n",
        // A loop mixing two categories, or repeating a tag.
        "loop_\n_struct_asym.id\n_entity_poly_seq.num\nA 1\n",
        "loop_\n_struct_asym.id\n_struct_asym.id\nA A\n",
        // A category given as items and then as a loop.
        "_struct_asym.id A\nloop_\n_struct_asym.entity_id\n1\n",
        "loop_\n_struct_asym.id\nA\nloop_\n_struct_asym.entity_id\n1\n",
        // Rows that do not fill the loop.
        "loop_\n_struct_asym.id\n_struct_asym.entity_id\nA\n",
    ] {
        let text = [HEADER, rows, registration].concat();
        let error = parse_mmcif_macromolecule(&text)
            .err()
            .or_else(|| {
                parse_mmcif_macromolecule(&text)
                    .unwrap()
                    .polymer_chains(1)
                    .err()
            });
        assert!(error.is_some(), "{registration}");
    }
}
