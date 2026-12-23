//! File-format problems reported against other toolkits, checked here.

use super::*;

fn convert(text: &str, from: &str, to: &str) -> Result<String, HubError> {
    hub_convert(text, from, to, &HubOptions::default())
}

fn lost(input: &str, from: &str, to: &str) -> Vec<&'static str> {
    let out = hub_convert_checked(
        input.as_bytes(),
        from,
        to,
        &HubOptions::default(),
        HubCheckPolicy::Strict,
    )
    .unwrap();
    out.records[0]
        .diff
        .as_ref()
        .unwrap()
        .aspects
        .iter()
        .filter(|a| a.status == crate::chem_diff::DiffStatus::Lost)
        .map(|a| a.aspect)
        .collect()
}

fn block(atoms: &[&str], bonds: &[(u32, u32, u32)], extra: &str) -> String {
    let mut out = format!(
        "\n  x\n\n{:3}{:3}  0  0  0  0  0  0  0  0999 V2000\n",
        atoms.len(),
        bonds.len()
    );
    for (i, a) in atoms.iter().enumerate() {
        out += &format!(
            "{:10.4}{:10.4}{:10.4} {a:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n",
            i as f64 * 1.2,
            0.6 * (i % 2) as f64,
            0.0
        );
    }
    for (a, b, c) in bonds {
        out += &format!("{a:3}{b:3}{c:3}  0\n");
    }
    out + extra + "M  END\n"
}

/// What V2000's columns cannot hold is written as V3000 (RDKit issue 10031).
#[test]
fn v2000_overflow_is_written_as_v3000() {
    for (atoms, version) in [(999, "V2000"), (1000, "V3000")] {
        let mol = chematic_smiles::parse(&"C".repeat(atoms)).unwrap();
        let text = crate::write_mol(&mol, &crate::MolMetadata::default());
        assert!(text.contains(version), "{atoms} atoms");
    }
    let ethane = chematic_smiles::parse("CC").unwrap();
    let meta = crate::MolMetadata::default();
    for (x, version) in [(-9999.9999, "V2000"), (-10000.0, "V3000")] {
        let text = crate::write_mol_with_coords(&ethane, &meta, &[(x, 0.0), (0.0, 0.0)]);
        assert!(text.contains(version), "{x}");
        let conformer = chematic_3d::Coords3D {
            points: vec![
                chematic_3d::Point3::new(x, 0.0, 0.0),
                chematic_3d::Point3::zero(),
            ],
        };
        let text = crate::write_mol_with_conformer(&ethane, &meta, &conformer);
        assert!(text.contains(version), "{x} in 3D");
    }
    let mapped = chematic_smiles::parse("[CH4:1000]").unwrap();
    assert!(crate::write_mol(&mapped, &meta).contains("V3000"));
}

/// Fixed-width coordinate fields are not run together (RDKit issue 8265), and
/// a PQR residue name is kept whole (Open Babel issue 3027).
#[test]
fn coordinate_fields_are_checked_and_residue_names_kept() {
    let xyz = |x: f64| format!("1\n\nC {x} 0.0 0.0\n");
    for format in ["pqr", "gro"] {
        let limit = if format == "gro" { 10.0 } else { 1.0 };
        assert!(convert(&xyz(9999.0 * limit), "xyz", format).is_ok());
        assert!(convert(&xyz(100_000.0 * limit), "xyz", format).is_err());
    }
    let pqr = "ATOM      1  C1  A1AJ1 A   1       0.000   0.000   0.000  0.0000  1.7000\n";
    assert!(convert(pqr, "pqr", "pqr").unwrap().contains("A1AJ1"));
}

/// V3000 bond type 10 is a hydrogen bond (CDK issue 1061).
#[test]
fn v3000_hydrogen_bond_adds_no_valence() {
    let v3000 = |kind: u32| {
        format!(
            "\n  x\n\n  0  0  0  0  0  0  0  0  0  0999 V3000\nM  V30 BEGIN CTAB\n\
             M  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 O 0 0 0 0\n\
             M  V30 2 O 2.8 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\n\
             M  V30 1 {kind} 1 2\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n"
        )
    };
    let (mol, _) = crate::parse_mol_v3000(&v3000(10)).unwrap();
    assert_eq!(
        mol.bond(chematic_core::BondIdx(0)).order,
        chematic_core::BondOrder::Zero
    );
    assert!(crate::parse_mol_v3000(&v3000(11)).is_err());
}

/// A CX block is read, not taken as the name (CDK issue 702).
#[test]
fn cxsmiles_block_is_applied_and_written_back() {
    let input = "CNO |(0,0,;1.2,0.5,;2.4,0,)| benzene\n";
    let s = hub_read("smi", input, &HubOptions::default()).unwrap();
    assert_eq!(s[0].title, "benzene");
    assert_eq!(s[0].positions.as_ref().unwrap()[1], [1.2, 0.5, 0.0]);
    assert!(s[0].two_dimensional);
    let out = convert(input, "smi", "smi").unwrap();
    assert!(out.contains("|(") && out.contains("benzene"), "{out}");
    let sdf = convert(input, "smi", "sdf").unwrap();
    assert!(!sdf.contains("_cxsmiles"), "{sdf}");
    let labelled = convert("*CC |$_R7;;$,&1:1|\n", "smi", "ket").unwrap();
    assert!(labelled.contains("rg-7"), "{labelled}");
    let unreadable = hub_read("smi", "CC |(0,0| x\n", &HubOptions::default()).unwrap();
    assert_eq!(unreadable[0].title, "|(0,0| x");
}

/// R-group numbers and query conditions are kept or reported as lost
/// (Indigo issues 4110 and 4112).
#[test]
fn r_groups_and_query_conditions_are_not_lost_silently() {
    let rgroup = block(&["R#", "C"], &[(1, 2, 1)], "M  RGP  1   1   7\n");
    for format in ["mol", "ket", "mrv"] {
        assert!(lost(&rgroup, "mol", format).is_empty(), "{format}");
    }
    assert_eq!(lost(&rgroup, "mol", "smi"), ["r_groups"]);
    let query = block(
        &["C", "C", "O"],
        &[(1, 2, 1), (2, 3, 1)],
        "M  SUB  1   2   3\n",
    );
    assert_eq!(lost(&query, "mol", "mol"), ["query_conditions"]);
}
