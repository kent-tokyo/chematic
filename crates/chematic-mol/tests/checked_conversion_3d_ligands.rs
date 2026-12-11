//! 3D PDB ligands whose structure an ordinary conversion used to change.
//! Each record goes through the checked converter, which reads the output
//! back and compares it with the input; every one must come back the same.

use chematic_mol::{HubCheckPolicy, HubOptions, hub_convert_checked};

const FIXTURES: [(&str, &str); 4] = [
    // E/Z of the side-chain alkene was read from the XY shadow when the
    // block also carried wedges; RDKit reads it from 3D.
    (
        "6YF3_OOZ",
        include_str!("fixtures/checked_conversion/6YF3_OOZ.sdf"),
    ),
    // [S-] charge sat in a UNITY_ATOM_ATTR section the MOL2 reader ignored.
    (
        "6TUF_NXQ",
        include_str!("fixtures/checked_conversion/6TUF_NXQ.sdf"),
    ),
    // CDXML wedges drawn on the XY projection of a 3D conformer.
    (
        "6VOU_PZC",
        include_str!("fixtures/checked_conversion/6VOU_PZC.sdf"),
    ),
    (
        "7AXK_S68",
        include_str!("fixtures/checked_conversion/7AXK_S68.sdf"),
    ),
];

#[test]
fn three_d_ligands_survive_checked_conversion() {
    let options = HubOptions::default();
    for format in ["sdf", "mol2", "mrv", "cdxml", "cdx"] {
        for (name, sdf) in FIXTURES {
            let conversion = hub_convert_checked(
                sdf.as_bytes(),
                "sdf",
                format,
                &options,
                HubCheckPolicy::Strict,
            )
            .unwrap_or_else(|e| panic!("{name} -> {format}: {e}"));
            let record = &conversion.records[0];
            let detail = record.diff.as_ref().map(|d| {
                d.differences()
                    .map(|a| format!("{}:{} {}", a.aspect, a.status.as_str(), a.detail))
                    .collect::<Vec<_>>()
            });
            assert!(
                record.accepted,
                "{name} -> {format}: {detail:?} {:?}",
                record.error
            );
        }
    }
}

/// A 3D-only MRV record (no x2/y2) keeps its stereocentres: they are read
/// from the conformer, as the MOL reader does for a 3D block.
#[test]
fn three_d_only_mrv_reads_stereo_from_coordinates() {
    let options = HubOptions::default();
    let (_, sdf) = FIXTURES[2];
    let mrv = chematic_mol::hub_convert_bytes(sdf.as_bytes(), "sdf", "mrv", &options).unwrap();
    let text = String::from_utf8(mrv).unwrap();
    assert!(text.contains("z3="), "3D MRV expected");
    assert!(!text.contains("x2="), "no 2D coordinates expected");
    let back = chematic_mol::hub_read("mrv", &text, &options).unwrap();
    let smiles = chematic_mol::hub_write("can", &back, &options).unwrap();
    assert!(smiles.matches('@').count() >= 10, "{smiles}");
}

/// A CTfile reader gives K and Na a default valence of 1, so a bare `[K]`
/// needs an explicit zero valence in the atom block (it read back as
/// `[KH]`; Open Babel issue 340 reproducer).
#[test]
fn bare_alkali_atoms_keep_zero_hydrogens_in_molfiles() {
    let options = HubOptions::default();
    for smiles in ["[K]", "[Na]", "C[Si]C"] {
        let read = chematic_mol::hub_read("smi", smiles, &options).unwrap();
        let sdf = chematic_mol::hub_write("sdf", &read, &options).unwrap();
        let back = chematic_mol::hub_read("sdf", &sdf, &options).unwrap();
        let out = chematic_mol::hub_write("smi", &back, &options).unwrap();
        assert_eq!(out.split_whitespace().next(), Some(smiles), "{sdf}");
    }
}
/// 3D CML (with and without stereo marks) and CML with no coordinates at
/// all read back through the hub.
#[test]
fn cml_with_and_without_coordinates_reads_back() {
    let options = HubOptions::default();
    for (name, sdf) in FIXTURES {
        let cml = chematic_mol::hub_convert_bytes(sdf.as_bytes(), "sdf", "cml", &options)
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        let text = String::from_utf8(cml).unwrap();
        let back = chematic_mol::hub_read("cml", &text, &options)
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(back.len(), 1, "{name}");
        assert!(back[0].positions.is_some(), "{name}");
    }
    let bare = "<molecule id=\"m\"><atomArray>\
        <atom id=\"a1\" elementType=\"C\"/><atom id=\"a2\" elementType=\"O\"/>\
        </atomArray><bondArray><bond atomRefs2=\"a1 a2\" order=\"1\"/></bondArray></molecule>";
    let back = chematic_mol::hub_read("cml", bare, &options).unwrap();
    assert_eq!(back.len(), 1);
    assert_eq!(back[0].molecule.as_ref().unwrap().atom_count(), 2);
}
