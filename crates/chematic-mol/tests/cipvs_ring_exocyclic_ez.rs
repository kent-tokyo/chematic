//! Exocyclic double bonds on rings whose two ring branches differ only by
//! another stereo element (CIP Validation Suite VS188, VS190, VS214, VS248,
//! VS299) keep their E/Z when read from a drawing, as they do from SMILES.
//! 1.3.8 dropped them, and wrote them "either" from CDXML to MOL.
//!
//! `smiles.tsv` holds the referee's SMILES and the canonical SMILES chematic
//! reads from both drawings; the toolkit-free referee
//! (scripts/validation/isomer_truth) graded each read SMILES identical to the
//! suite's 3D truth. The canonical writer can place the directional marks of
//! coupled ring double bonds differently for the same molecule, so the
//! drawings are checked against that graded spelling.
use chematic_mol::{parse_cdxml, parse_mol};
use chematic_smiles::{canonical_smiles, parse};

const DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/cipvs-ring-ez/");

fn read(name: &str, ext: &str) -> String {
    std::fs::read_to_string(format!("{DIR}{name}.{ext}")).unwrap()
}

#[test]
fn drawings_read_ring_coupled_ez() {
    let table = read("smiles", "tsv");
    for line in table.lines() {
        let [name, _referee, graded] = line.split('\t').collect::<Vec<_>>()[..] else {
            panic!("{line}");
        };
        assert!(graded.contains('/') || graded.contains('\\'), "{name}");
        let (mol, _) = parse_mol(&read(name, "mol")).unwrap();
        assert_eq!(canonical_smiles(&mol), graded, "{name} MOL");
        let (mol, _) = parse_cdxml(&read(name, "cdxml")).unwrap();
        assert_eq!(canonical_smiles(&mol), graded, "{name} CDXML");
    }
}

/// A single ethylidene on an otherwise plain ring stays non-stereogenic.
#[test]
fn lone_exocyclic_double_bond_on_symmetric_ring_is_not_stereo() {
    for smiles in ["CC=C1CCC1", "CC=C1CCCCC1", "CC=C1CC(C)(C)C1"] {
        let block = chematic_mol::write_mol(&parse(smiles).unwrap(), &Default::default());
        let (mol, _) = parse_mol(&block).unwrap();
        let out = canonical_smiles(&mol);
        assert!(!out.contains('/') && !out.contains('\\'), "{smiles}: {out}");
    }
}
