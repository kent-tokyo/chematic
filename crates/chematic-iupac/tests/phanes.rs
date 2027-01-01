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

/// Replacing skeleton nodes by rings must keep exactly one bond per skeleton bond.
/// For a skeleton of V atoms and E bonds whose nodes become rings of V_i atoms and
/// E_i bonds, the result has V - n + sum(V_i) atoms and E + sum(E_i) bonds, so its
/// cycle rank is the sum of the parts. This does not rely on canonical SMILES.
#[test]
fn expansion_keeps_one_bond_per_skeleton_bond() {
    const SIX_RING: (usize, usize) = (6, 6);
    const NAPHTHALENE: (usize, usize) = (10, 11);
    for (name, skeleton, rings) in [
        // Separate and adjacent replacements in a cyclic skeleton.
        (
            "1,4(1,4)-dibenzenacyclohexaphane",
            (6, 6),
            &[SIX_RING; 2][..],
        ),
        ("1,2(1,4)-dibenzenacyclohexaphane", (6, 6), &[SIX_RING; 2]),
        // Every node is replaced, so every skeleton bond joins two rings.
        (
            "1,2,3,4(1,4)-tetrabenzenacyclotetraphane",
            (4, 4),
            &[SIX_RING; 4],
        ),
        // Both attachments at the same ring atom.
        (
            "1,4(1,1)-dicyclohexanacyclohexaphane",
            (6, 6),
            &[SIX_RING; 2],
        ),
        // Open-chain skeleton with terminal rings.
        (
            "3(2,5)-pyridina-1,7(1),5(1,4)-tribenzenaheptaphane",
            (7, 6),
            &[SIX_RING; 4],
        ),
        // A fused ring contributes its own cycle rank of two.
        (
            "1(2,6)-naphthalena-4(1,4)-benzenacyclohexaphane",
            (6, 6),
            &[NAPHTHALENE, SIX_RING],
        ),
    ] {
        let atoms = skeleton.0 - rings.len() + rings.iter().map(|r| r.0).sum::<usize>();
        let bonds = skeleton.1 + rings.iter().map(|r| r.1).sum::<usize>();
        let rank =
            (skeleton.1 + 1 - skeleton.0) + rings.iter().map(|r| r.1 + 1 - r.0).sum::<usize>();
        for read in [opsin::read, opsin::read_lenient] {
            let mol = read(name)
                .unwrap_or_else(|e| panic!("{name}: {e}"))
                .molecule;
            assert_eq!(mol.atom_count(), atoms, "{name}: atoms");
            assert_eq!(mol.bond_count(), bonds, "{name}: bonds");
            // Merge the two ends of each bond; a bond within one component closes a cycle.
            let mut component: Vec<usize> = (0..atoms).collect();
            let mut cycles = 0;
            for (_, bond) in mol.bonds() {
                let from = component[bond.atom1.0 as usize];
                let to = component[bond.atom2.0 as usize];
                if from == to {
                    cycles += 1;
                }
                for c in &mut component {
                    if *c == from {
                        *c = to;
                    }
                }
            }
            assert!(
                component.iter().all(|&c| c == component[0]),
                "{name}: disconnected"
            );
            assert_eq!(cycles, rank, "{name}: cycle rank");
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
