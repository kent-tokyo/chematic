use std::io::Read;

use chematic_mol::{
    MmcifAltLocFilter, MmcifEnvironmentOptions, MmcifExport, MmcifExportLoss, MmcifMacromolecule,
    MmcifMoleculeKind, MmcifPdbError, MmcifSelection, MmcifSelectionQuery, MmcifStructureError,
    PdbNamespace, parse_mmcif_macromolecule,
};
use flate2::read::GzDecoder;

fn read(bytes: &[u8]) -> MmcifMacromolecule {
    let mut input = String::new();
    GzDecoder::new(bytes).read_to_string(&mut input).unwrap();
    parse_mmcif_macromolecule(&input).unwrap()
}

/// Re-read the written mmCIF and require identical identifiers and values.
fn assert_round_trip(export: &MmcifExport) -> MmcifMacromolecule {
    let text = export.to_mmcif("export");
    let reread = parse_mmcif_macromolecule(&text).unwrap();
    let doc = reread.structure().document();
    let expected = &export.document;
    assert_eq!(doc.parsed.atoms.len(), expected.parsed.atoms.len());
    assert_eq!(doc.atom_ids, expected.atom_ids);
    assert_eq!(doc.residues.len(), expected.residues.len());
    for (actual, wanted) in doc.residues.iter().zip(&expected.residues) {
        assert_eq!(actual.identity, wanted.identity);
        assert_eq!(actual.atom_indices, wanted.atom_indices);
    }
    for (actual, wanted) in doc.parsed.atoms.iter().zip(&expected.parsed.atoms) {
        assert_eq!(
            (actual.x, actual.y, actual.z),
            (wanted.x, wanted.y, wanted.z)
        );
        assert_eq!(actual.serial, wanted.serial);
        assert_eq!(actual.element, wanted.element);
        assert_eq!(actual.occupancy, wanted.occupancy);
        assert_eq!(actual.b_iso, wanted.b_iso);
        assert_eq!(actual.formal_charge, wanted.formal_charge);
        assert_eq!(actual.group_pdb, wanted.group_pdb);
        assert_eq!(actual.model_num, wanted.model_num);
    }
    assert_eq!(doc.parsed.cell, expected.parsed.cell);
    assert_eq!(doc.parsed.space_group, expected.parsed.space_group);
    // Kept connections are re-read and resolve to the same output rows.
    let connections = reread.deposited_connections(1, None).unwrap_or_default();
    assert_eq!(connections.len(), export.connections.len());
    for (actual, kept) in connections.iter().zip(&export.connections) {
        assert_eq!(actual.id, kept.id);
        assert_eq!(actual.kind, kept.kind);
        let rows: Vec<_> = actual
            .endpoints
            .iter()
            .map(|e| e.atom_indices.clone())
            .collect();
        assert_eq!(
            rows,
            [vec![kept.atom_indices[0]], vec![kept.atom_indices[1]]]
        );
    }
    reread
}

#[test]
fn ligand_environment_round_trips_through_mmcif() {
    let structure = read(include_bytes!("fixtures/mmcif_structure/1ake.cif.gz"));
    let query = structure
        .select(
            &MmcifSelectionQuery::new()
                .label_chain("C")
                .alt_loc(MmcifAltLocFilter::Only("A".into())),
        )
        .unwrap();
    let env = &structure
        .environments(&query, &MmcifEnvironmentOptions::new(4.0))
        .unwrap()[0];
    let export = structure.export_environment(env).unwrap();
    assert_eq!(export.source_atom_indices, env.atom_indices());
    assert!(export.operation_ids.iter().all(Vec::is_empty));
    let source = structure.structure().document();
    for (output, &row) in export.source_atom_indices.iter().enumerate() {
        assert_eq!(export.document.atom_ids[output], source.atom_ids[row]);
        assert_eq!(
            export.document.residues[export.document.atom_to_residue[output]].identity,
            source.residues[source.atom_to_residue[row]].identity
        );
    }
    let reread = assert_round_trip(&export);
    assert_eq!(reread.structure().document().residues.len(), 51);
    // The selected conformer leaves the alternate rows of AP5 behind.
    let codes = export.loss_codes();
    assert!(codes.contains(&"partial_residue"), "{codes:?}");
    assert!(codes.contains(&"structure_metadata"));
    assert!(!codes.contains(&"renamed_chain"));
    let pdb = export.to_pdb(PdbNamespace::Author, true).unwrap();
    assert_eq!(
        pdb.pdb
            .lines()
            .filter(|l| l.starts_with("ATOM") || l.starts_with("HETATM"))
            .count(),
        export.source_atom_indices.len()
    );
    assert!(pdb.losses.contains(&"identity_namespaces"));
    assert_eq!(
        export.to_pdb(PdbNamespace::Author, false),
        Err(MmcifPdbError::MetadataLossRequiresConsent)
    );
}

#[test]
fn assembly_copies_get_distinct_chains_that_pdb_refuses() {
    let structure = read(include_bytes!("fixtures/mmcif_macromolecule/1stp.cif.gz"));
    let biotin = structure
        .select(&MmcifSelectionQuery::new().component("BTN"))
        .unwrap();
    let envs = structure
        .environments(&biotin, &MmcifEnvironmentOptions::new(4.0).assembly("1"))
        .unwrap();
    let env = &envs[1];
    assert_eq!(env.operation_ids, ["2"]);
    let export = structure.export_environment(env).unwrap();
    let reread = assert_round_trip(&export);
    let labels: std::collections::BTreeSet<_> = reread
        .structure()
        .document()
        .residues
        .iter()
        .map(|r| r.identity.label_asym_id.clone().unwrap())
        .collect();
    assert!(labels.contains("B-2"), "{labels:?}");
    assert!(
        labels
            .iter()
            .any(|label| label.starts_with("A-") && label != "A-2")
    );
    for (output, coordinates) in env.atoms.iter().map(|a| a.coordinates).enumerate() {
        let atom = &reread.structure().document().parsed.atoms[output];
        assert_eq!([atom.x, atom.y, atom.z], coordinates);
    }
    assert!(export.losses.iter().any(|loss| matches!(
        loss,
        MmcifExportLoss::RenamedChain { label_asym_id, new_label_asym_id, new_auth_asym_id, .. }
            if label_asym_id == "B" && new_label_asym_id == "B-2" && new_auth_asym_id.as_deref() == Some("A-2")
    )));
    assert!(export.loss_codes().contains(&"transformed_coordinates"));
    assert!(matches!(
        export.to_pdb(PdbNamespace::Author, true),
        Err(MmcifPdbError::InvalidField {
            field: "chain identifier",
            ..
        })
    ));
    // Every copy, including the one made by operation 1, is named after
    // its operations once an environment spans several copies.
    let first = structure.export_environment(&envs[0]).unwrap();
    assert!(first.losses.iter().any(|loss| matches!(
        loss,
        MmcifExportLoss::RenamedChain { new_label_asym_id, .. } if new_label_asym_id == "B-1"
    )));
}

#[test]
fn whole_chain_export_keeps_disulfides_and_cut_bonds_are_reported() {
    let crambin = read(include_bytes!("fixtures/mmcif_macromolecule/1crn.cif.gz"));
    let protein = crambin
        .select(&MmcifSelectionQuery::new().kind(MmcifMoleculeKind::Polymer))
        .unwrap();
    let export = crambin.export_selection(&protein).unwrap();
    assert_eq!(export.connections.len(), 3);
    assert!(export.connections.iter().all(|c| c.kind == "disulf"));
    assert!(!export.loss_codes().contains(&"cut_connection"));
    assert_round_trip(&export);
    let pdb = export.to_pdb(PdbNamespace::Author, true).unwrap();
    assert!(pdb.pdb.ends_with("END\n"));

    let cys3 = crambin
        .select(&MmcifSelectionQuery::new().residues(1..=10))
        .unwrap();
    let half = crambin.export_selection(&cys3).unwrap();
    assert!(half.connections.is_empty());
    assert!(half.losses.iter().any(
        |loss| matches!(loss, MmcifExportLoss::CutConnection { kind, .. } if kind == "disulf")
    ));
    assert_round_trip(&half);

    let insulin = read(include_bytes!("fixtures/mmcif_macromolecule/4ins.cif.gz"));
    let zinc = insulin
        .select(
            &MmcifSelectionQuery::new()
                .kind(MmcifMoleculeKind::MetalIon)
                .label_chain("E"),
        )
        .unwrap();
    let env = &insulin
        .environments(&zinc, &MmcifEnvironmentOptions::new(3.0))
        .unwrap()[0];
    let export = insulin.export_environment(env).unwrap();
    let cut: Vec<_> = export
        .losses
        .iter()
        .filter_map(|loss| match loss {
            MmcifExportLoss::CutConnection { id, .. } => Some(id.as_str()),
            _ => None,
        })
        .collect();
    assert!(
        cut.contains(&"metalc2") && cut.contains(&"metalc3"),
        "{cut:?}"
    );
    assert!(export.connections.iter().any(|c| c.id == "metalc1"));
    assert_round_trip(&export);
}

#[test]
fn multi_model_exports_stay_mmcif_only() {
    let nmr = read(include_bytes!("fixtures/mmcif_macromolecule/1d3z.cif.gz"));
    let two = nmr
        .select(&MmcifSelectionQuery::new().residues(1..=3))
        .unwrap();
    let export = nmr.export_selection(&two).unwrap();
    let reread = assert_round_trip(&export);
    assert!(reread.model_numbers().len() > 1);
    assert_eq!(
        export.to_pdb(PdbNamespace::Author, true),
        Err(MmcifPdbError::UnsupportedModels)
    );
    assert!(matches!(
        nmr.export_selection(&MmcifSelection::default()),
        Err(MmcifStructureError::EmptySelection)
    ));
    assert!(matches!(
        nmr.export_selection(&MmcifSelection::from_atom_indices([usize::MAX])),
        Err(MmcifStructureError::AtomIndex(_))
    ));
    for loss in [
        MmcifExportLoss::UnwrittenConnection { id: "x".into() },
        MmcifExportLoss::RenumberedSerials,
        MmcifExportLoss::UnhandledAtomSiteColumns(vec![]),
    ] {
        assert!(!loss.code().is_empty());
    }
}
