use std::io::Read;

use chematic_mol::{MmcifSecondaryStructureKind as Kind, parse_mmcif_macromolecule};
use flate2::read::GzDecoder;

#[test]
fn crambin_annotations_cover_the_deposited_ranges_and_disulfide() {
    let mut text = String::new();
    GzDecoder::new(&include_bytes!("fixtures/mmcif_macromolecule/1crn.cif.gz")[..])
        .read_to_string(&mut text)
        .unwrap();
    let molecule = parse_mmcif_macromolecule(&text).unwrap();
    let ranges = molecule.secondary_structure();
    assert_eq!(ranges.len(), 4);
    let expected = [
        (Kind::Helix, "HELX_P1", None, 7, 19),
        (Kind::Helix, "HELX_P2", None, 23, 30),
        (Kind::Strand, "1", Some("S1"), 1, 4),
        (Kind::Strand, "2", Some("S1"), 32, 35),
    ];
    for (range, (kind, id, sheet, first, last)) in ranges.iter().zip(expected) {
        assert_eq!(range.kind, kind);
        assert_eq!(range.id, id);
        assert_eq!(range.sheet_id.as_deref(), sheet);
        assert_eq!(range.start_label_asym_id, "A");
        assert_eq!(range.end_label_asym_id, "A");
        assert_eq!(range.start_label_seq_id, first);
        assert_eq!(range.end_label_seq_id, last);
        for position in first..=last {
            assert!(
                molecule
                    .secondary_structure_at("A", position)
                    .any(|r| r == range)
            );
        }
        assert!(!range.contains("A", first - 1));
        assert!(!range.contains("A", last + 1));
        assert!(!range.contains("B", first));
    }
    assert!(molecule.secondary_structure_at("A", 5).next().is_none());

    let connections = molecule.deposited_connections(1, None).unwrap();
    let disulfide = connections
        .iter()
        .find(|record| record.id == "disulf2")
        .unwrap();
    let source = molecule.structure().document();
    for (endpoint, strand) in disulfide.endpoints.iter().zip(["1", "2"]) {
        let residue = &source.residues[source.atom_to_residue[endpoint.atom_indices[0]]].identity;
        let annotations: Vec<_> = molecule
            .secondary_structure_at(
                residue.label_asym_id.as_deref().unwrap(),
                residue.label_seq_id.unwrap(),
            )
            .collect();
        assert_eq!(annotations.len(), 1);
        assert_eq!(annotations[0].kind, Kind::Strand);
        assert_eq!(annotations[0].sheet_id.as_deref(), Some("S1"));
        assert_eq!(annotations[0].id, strand);
    }
}

#[test]
fn deposited_ranges_cover_registered_positions_with_missing_coordinates() {
    let text = r"data_example
_struct_asym.id A
_struct_asym.entity_id 1
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 CYS
1 2 GLY
1 3 SER
_struct_conf.id helix1
_struct_conf.conf_type_id HELX_RH_AL_P
_struct_conf.beg_label_asym_id A
_struct_conf.beg_label_seq_id 1
_struct_conf.end_label_asym_id A
_struct_conf.end_label_seq_id 3
loop_
_atom_site.group_PDB
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM C CA CYS A 1 1 0 0 0
";
    let molecule = parse_mmcif_macromolecule(text).unwrap();
    let chains = molecule.polymer_chains(1).unwrap();
    let positions = chains[0].positions.as_ref().unwrap();
    assert_eq!(positions.len(), 3);
    for position in &positions[1..] {
        assert!(position.atom_indices.is_empty());
        let range = molecule
            .secondary_structure_at("A", position.label_seq_id)
            .next()
            .unwrap();
        assert_eq!(range.kind, Kind::Helix);
        assert_eq!(range.conformation_type.as_deref(), Some("HELX_RH_AL_P"));
    }
    assert!(molecule.secondary_structure_at("A", 4).next().is_none());
}

#[test]
fn conformation_types_map_to_kinds() {
    assert_eq!(
        [Kind::Helix, Kind::Strand, Kind::Turn, Kind::Other].map(Kind::as_str),
        ["helix", "strand", "turn", "other"]
    );
    let mut text = String::new();
    GzDecoder::new(&include_bytes!("fixtures/mmcif_macromolecule/1crn.cif.gz")[..])
        .read_to_string(&mut text)
        .unwrap();
    for (first, second, kinds) in [
        ("TURN_P", "STRN", [Kind::Turn, Kind::Strand]),
        ("BEND", "helx_p", [Kind::Other, Kind::Helix]),
    ] {
        let edited = text
            .replacen("HELX_P HELX_P1", &format!("{first} HELX_P1"), 1)
            .replacen("HELX_P HELX_P2", &format!("{second} HELX_P2"), 1);
        let molecule = parse_mmcif_macromolecule(&edited).unwrap();
        let found: Vec<_> = molecule.secondary_structure()[..2]
            .iter()
            .map(|range| range.kind)
            .collect();
        assert_eq!(found, kinds);
    }
}
