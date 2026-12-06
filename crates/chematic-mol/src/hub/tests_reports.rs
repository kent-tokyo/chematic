//! Reports: FPS, similarity listing, molecule report.

use super::*;

fn read_smi(text: &str) -> Vec<HubStructure> {
    hub_read("smi", text, &HubOptions::default()).expect("smiles")
}

fn write(id: &str, smi: &str) -> String {
    hub_write(id, &read_smi(smi), &HubOptions::default()).expect(id)
}

/// The molreport atom types of `smi`, in atom order.
fn types(smi: &str) -> Vec<String> {
    write("molreport", smi)
        .lines()
        .filter(|l| l.starts_with("ATOM:"))
        .map(|l| l.split_whitespace().nth(4).unwrap_or_default().to_string())
        .collect()
}

#[test]
fn fps_writes_chemfp_header_and_rdkit_morgan_records() {
    let mut all = read_smi("CCO ethanol\nc1ccccc1\n");
    all[0].title = "eth\tanol".into();
    let out = hub_write("fps", &all, &HubOptions::default()).expect("fps");
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines[0], "#FPS1");
    assert_eq!(lines[1], "#num_bits=2048");
    assert!(lines[2].starts_with("#type=RDKit-Morgan/1 radius=2 fpSize=2048"));
    assert!(lines[3].starts_with("#software=chematic/"));
    let records: Vec<&str> = lines
        .iter()
        .copied()
        .filter(|l| !l.starts_with('#'))
        .collect();
    assert_eq!(records.len(), 2);
    let (hex, id) = records[0].split_once('\t').expect("tab");
    assert_eq!(hex.len(), 512);
    assert_eq!(id, "eth anol");
    // Ethanol has three Morgan environments at radius 0 and 1 together.
    let bits: u32 = (0..hex.len())
        .step_by(2)
        .map(|k| {
            u8::from_str_radix(&hex[k..k + 2], 16)
                .expect("hex")
                .count_ones()
        })
        .sum();
    assert!(bits >= 3, "{bits}");
    assert!(records[1].ends_with("\tmol2"), "{}", records[1]);
}

#[test]
fn fpt_lists_tanimoto_to_the_first_structure() {
    let out = write("fpt", "CCO a\nCCO b\nc1ccccc1 c\n");
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines[0], ">a");
    assert_eq!(lines[1], ">b   Tanimoto from a = 1.000000");
    assert_eq!(lines[2], ">c   Tanimoto from a = 0.000000");
}

#[test]
fn molreport_lists_formula_atoms_and_bonds() {
    let out = write("molreport", "C[N+](=O)[O-] nitromethane\n");
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines[0], "TITLE: nitromethane");
    assert_eq!(lines[1], "FORMULA: CH3NO2");
    assert!(lines[2].starts_with("MASS: 61.0"), "{}", lines[2]);
    assert!(lines[3].starts_with("ATOM:         1   C TYPE: C3     HYB:  3 CHARGE: "));
    assert_eq!(types("C[N+](=O)[O-]"), ["C3", "Ntr", "O2", "O-"]);
    assert!(out.contains("BOND:         0 START:         1 END:         2 ORDER:   1"));
    assert!(out.contains("START:         2 END:         3 ORDER:   2"));
}

#[test]
fn molreport_bond_orders_and_hybridization() {
    let out = write("molreport", "CC#N\n");
    assert!(out.contains("ORDER:   3"));
    assert!(out.contains("HYB:  1"));
    // A ring that cannot be kekulized keeps aromatic bonds.
    assert!(write("molreport", "c1cccc1\n").contains("ORDER:   5"));
    assert!(write("molreport", "[Na+].[Cl-]\n").contains("Na TYPE: Na     HYB:  0"));
    let quadruple = write("molreport", "[Re]$[Re]\n");
    assert!(quadruple.contains("ORDER:   4"), "{quadruple}");
}

#[test]
fn molreport_formula_charge_as_repeated_signs() {
    assert!(write("molreport", "C[C+2]C\n").contains("FORMULA: C3H6++"));
    assert!(write("molreport", "C[O-]\n").contains("FORMULA: CH3O-\n"));
}

#[test]
fn molreport_carbon_and_oxygen_groups() {
    assert_eq!(types("[CH3+]"), ["C+"]);
    assert_eq!(types("[CH3-]"), ["C-"]);
    assert_eq!(types("CC(=O)O"), ["C3", "Cac", "O.co2", "O.co2"]);
    assert_eq!(types("NC(N)=NC"), ["Ng+", "C+", "Ng+", "Ng+", "C3"]);
    assert_eq!(types("C=CO"), ["C2", "C2", "O2"]);
    assert_eq!(types("C/C=N/OC")[3], "O2");
    assert_eq!(types("CC(=O)OC"), ["C3", "C2", "O2", "O3", "C3"]);
    assert_eq!(types("C[O-]"), ["C3", "O-"]);
}

#[test]
fn molreport_nitrogen_groups() {
    assert_eq!(types("CC(N)=N"), ["C3", "C2", "Ng+", "Ng+"]);
    assert_eq!(types("CC(=O)NC")[3], "Nam");
    assert_eq!(types("CNO")[1], "Nox");
    assert_eq!(types("C[N+](C)(C)C")[1], "N3+");
    assert_eq!(types("CS(=O)(=O)NC")[4], "N3");
    assert_eq!(types("c1ccncc1")[3], "Nar");
    assert_eq!(types("CN(C)c1ccccc1")[1], "Npl");
}

#[test]
fn molreport_phosphorus_and_sulfur_groups() {
    assert_eq!(types("OP(=O)(O)O")[1], "Pac");
    assert_eq!(types("C[P+](C)(C)C")[1], "P3+");
    assert_eq!(types("CP(C)C")[1], "P3");
    assert_eq!(types("OS(=O)(=O)O")[1], "Sac");
    assert_eq!(types("CS(=O)(=O)C")[1], "So2");
    assert_eq!(types("CS(=O)C")[1], "Sox");
    assert_eq!(types("CC(=S)C")[2], "S2");
    assert_eq!(types("c1ccsc1")[3], "S2");
    assert_eq!(types("C[S+](C)C")[1], "S3+");
    assert_eq!(types("CSC")[1], "S3");
}

#[test]
fn report_ids_are_listed_and_others_fall_through() {
    for id in ["fps", "fpt", "molreport"] {
        assert!(
            HUB_FORMATS.iter().any(|f| f.id == id && f.write && !f.read),
            "{id}"
        );
    }
    assert!(hub_write("no-such-format", &read_smi("C\n"), &HubOptions::default()).is_err());
    assert!(super::reports::write("sdf", &read_smi("C\n"), &HubOptions::default()).is_none());
}
