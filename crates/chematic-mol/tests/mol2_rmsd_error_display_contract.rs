use chematic_mol::{Mol2RmsdError, mol2_reference_rmsds};

const REFERENCES: &str =
    include_str!("../../../validation/openbabel_issues/mol2-rmsd/references.mol2");
const PROBE: &str = include_str!("../../../validation/openbabel_issues/mol2-rmsd/probe.mol2");

#[test]
fn probe_and_reference_parse_errors_are_labelled() {
    let probe =
        mol2_reference_rmsds(REFERENCES, "garbage", false, &Default::default()).unwrap_err();
    assert!(matches!(probe, Mol2RmsdError::Probe(_)));
    assert!(probe.to_string().starts_with("MOL2 probe: "), "{probe}");
    let reference = mol2_reference_rmsds("garbage", PROBE, false, &Default::default()).unwrap_err();
    assert!(
        reference.to_string().starts_with("MOL2 reference"),
        "{reference}"
    );
}
