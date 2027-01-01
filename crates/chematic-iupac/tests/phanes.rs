//! Phane attachment order, repeated groups and ambiguous inline locants.
//! Examples include OPSIN's phanes.txt (MIT, see OPSIN-LICENSE).
use chematic_iupac::opsin;
use chematic_smiles::{canonical_smiles, parse};

#[test]
fn amplifies_each_site_and_connects_adjacent_replacements_once() {
    for (name, smiles) in [
        (
            "1,4(1,4)-dibenzenacyclohexaphane",
            "C1CC2=CC=C(C=C2)CCC2=CC=C1C=C2",
        ),
        (
            "1,2(1,4)-dibenzenacyclohexaphane",
            "C1CCCC2=CC=C(C=C2)C2=CC=C1C=C2",
        ),
        (
            "1(1,3),4(1,4)-dibenzenacycloheptaphane",
            "C1CC2=CC=C(C=C2)CCCC=2C=C1C=CC2",
        ),
        (
            "3(2,5)-pyridina-1,7(1),5(1,4)-tribenzenaheptaphane",
            "C(C1=CC=CC=C1)C1=NC=C(C=C1)CC1=CC=C(C=C1)CC1=CC=CC=C1",
        ),
        (
            "1,4(1,1)-dicyclohexanacyclohexaphane",
            "C1CC2(CCCCC2)CCC12CCCCC2",
        ),
    ] {
        let expected = canonical_smiles(&parse(smiles).unwrap());
        for read in [opsin::read, opsin::read_lenient] {
            let r = read(name).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert_eq!(canonical_smiles(&r.molecule), expected, "{name}");
            assert!(r.warnings.is_empty(), "{name}");
        }
    }
}

#[test]
fn inline_locants_do_not_displace_skeleton_atoms() {
    let short = "1,4(1,4)-dibenzenacyclohexaphane";
    let long = "1,7(1,3)-dibenzenacyclododecaphane";
    for read in [opsin::read, opsin::read_lenient] {
        let ring = |parent| read(&format!("1^2-chloro-{parent}")).unwrap();
        let inline = |parent| read(&format!("12-chloro-{parent}")).unwrap();
        assert_eq!(
            canonical_smiles(&ring(short).molecule),
            canonical_smiles(&inline(short).molecule)
        );
        assert!(inline(short).warnings.is_empty());
        assert!(ring(long).warnings.is_empty());
        let ambiguous = inline(long);
        assert_eq!(ambiguous.warnings.len(), 1);
        assert_ne!(
            canonical_smiles(&ring(long).molecule),
            canonical_smiles(&ambiguous.molecule)
        );
        assert_eq!(
            canonical_smiles(&ambiguous.molecule),
            canonical_smiles(&parse("ClC1CCCCC=2C=C(C=CC2)CCCCCC2=CC1=CC=C2").unwrap())
        );
    }
    assert!(chematic_iupac::parse_name(&format!("12-chloro-{long}")).is_err());
    assert!(chematic_iupac::parse_name(&format!("1^2-chloro-{long}")).is_ok());
}

#[test]
fn invalid_phane_sites_and_attachments_are_refused() {
    for name in [
        "1,1(1,4)-dibenzenacyclohexaphane",
        "1,9(1,4)-dibenzenacyclohexaphane",
        "1,4(1)-dibenzenacyclohexaphane",
        "1,4(1,2,3)-dibenzenacyclohexaphane",
        "1,4(1,1)-dibenzenacyclohexaphane",
        "1,4(2,9)-dibenzenacyclohexaphane",
        "1(1,4)-dibenzenacyclohexaphane",
    ] {
        for read in [opsin::read, opsin::read_lenient] {
            assert!(read(name).is_err(), "{name}");
        }
    }
}
