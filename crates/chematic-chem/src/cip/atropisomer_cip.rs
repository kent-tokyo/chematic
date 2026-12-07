//! CIP P/M descriptors for atropisomer axes, as RDKit 2026.09.3's
//! `CIPLabeler` gives them (`configs/AtropisomerBond`).

use super::{AtomIdx, BondIdx, Element, LazyEzRanker, Molecule};

/// CIP descriptor of an atropisomer axis: `P`/`M`, or `p`/`m` when exactly
/// one end's ranking is pseudoasymmetric.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AtropisomerCip {
    P,
    M,
    LowerP,
    LowerM,
}

impl AtropisomerCip {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::P => "P",
            Self::M => "M",
            Self::LowerP => "p",
            Self::LowerM => "m",
        }
    }
}

/// The P/M descriptor of every atropisomer axis the CIP rules resolve, in
/// bond order. Looking along the axis, the highest-ranked ligand on the near
/// end turns clockwise (`P`) or counter-clockwise (`M`) to the highest-ranked
/// ligand on the far end. An end whose two ligands tie leaves the axis
/// unlabelled.
pub fn assign_atropisomer_cip(mol: &Molecule) -> Vec<(BondIdx, AtropisomerCip)> {
    if !mol.has_atropisomers() {
        return Vec::new();
    }
    let ranker = LazyEzRanker::new(mol, chematic_cip::CipBudget::default_budget());
    mol.atropisomers()
        .into_iter()
        .filter_map(|(bond, atrop)| {
            let entry = mol.bond(bond);
            let mut clockwise = atrop.clockwise;
            let mut pseudo = false;
            for reference in atrop.references {
                let end = [entry.atom1, entry.atom2]
                    .into_iter()
                    .find(|&e| mol.neighbors(e).any(|(n, b)| n == reference && b != bond))?;
                let ligands: Vec<AtomIdx> = mol
                    .neighbors(end)
                    .filter(|&(n, b)| b != bond && mol.atom(n).element != Element::H)
                    .map(|(n, _)| n)
                    .collect();
                let top = match ligands.as_slice() {
                    [only] => *only,
                    [a, b] => {
                        let (order, p) = ranker
                            .get()
                            .compare_atropisomer_end(mol, end, *a, *b)
                            .ok()??;
                        pseudo ^= p;
                        match order {
                            std::cmp::Ordering::Greater => *a,
                            std::cmp::Ordering::Less => *b,
                            std::cmp::Ordering::Equal => return None,
                        }
                    }
                    _ => return None,
                };
                if top != reference {
                    clockwise = !clockwise;
                }
            }
            let code = match (clockwise, pseudo) {
                (true, false) => AtropisomerCip::P,
                (false, false) => AtropisomerCip::M,
                (true, true) => AtropisomerCip::LowerP,
                (false, true) => AtropisomerCip::LowerM,
            };
            Some((bond, code))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::{AtropisomerCip, assign_atropisomer_cip};

    /// The P/M labels of a CXSMILES, as (bond atoms, descriptor).
    fn labels(cx: &str) -> Vec<((u32, u32), &'static str)> {
        let mol = chematic_smiles::parse_cxsmiles(cx).expect("parse").mol;
        assign_atropisomer_cip(&mol)
            .into_iter()
            .map(|(bond, code)| {
                let b = mol.bond(bond);
                ((b.atom1.0, b.atom2.0), code.as_str())
            })
            .collect()
    }

    // Expected labels: RDKit 2026.09.3 `rdCIPLabeler.AssignCIPLabels`.

    #[test]
    fn biaryl_axis_gets_p_or_m() {
        assert_eq!(labels("Cc1ccccc1-c1ccccn1 |wD:6.5|"), [((6, 7), "P")]);
        assert_eq!(labels("Cc1ccccc1-c1ccccn1 |wU:6.5|"), [((6, 7), "M")]);
        assert_eq!(
            labels("O=C(O)c1ccccc1-c1ccccc1C(=O)O |wU:8.7|"),
            [((8, 9), "M")]
        );
    }

    #[test]
    fn axes_sharing_an_atom_are_labelled_separately() {
        assert_eq!(
            labels("Cc1ccccc1C(=O)c1ccccc1C |wD:7.7,wU:7.9|"),
            [((6, 7), "P"), ((7, 9), "P")]
        );
    }

    #[test]
    fn symmetric_aryl_end_is_not_labelled() {
        // The two ortho carbons tie once the ring's Kekulé double bond at
        // the axis end is duplicated (RDKit's atropisomer mode).
        assert!(labels("Cc1ccccc1-c1ccccc1 |wU:6.5|").is_empty());
        assert!(labels("Cc1ccccc1-c1ccc(Cl)cc1 |wU:6.5|").is_empty());
        // A `/` on the axis leaves the pyridine ring mancude.
        assert!(labels("C/C=C/c1ccncc1 |wU:3.3|").is_empty());
    }

    #[test]
    fn enantiomorphic_ortho_groups_give_lowercase() {
        let s = "Cc1ccccc1-c1c([C@H](C)O)cccc1[C@@H](C)O";
        assert_eq!(labels(&format!("{s} |wU:6.5|")), [((6, 7), "m")]);
        assert_eq!(labels(&format!("{s} |wU:6.6|")), [((6, 7), "p")]);
        // Two like centres tie: no descriptor.
        assert!(labels("Cc1ccccc1-c1c([C@H](C)O)cccc1[C@H](C)O |wU:6.5|").is_empty());
        assert_eq!(AtropisomerCip::P.as_str(), "P");
    }

    #[test]
    fn neighbouring_axis_breaks_a_constitutional_tie() {
        // Each phenylene end ties constitutionally; the other axis's P/M
        // decides, so both labels are pseudoasymmetric.
        assert_eq!(
            labels("Cc1nc(O)ccc1-c1ccc(-n2ccnc2)cc1 |wU:7.6,11.18|"),
            [((7, 8), "p"), ((11, 12), "p")]
        );
        assert_eq!(
            labels("Cc1c(-c2ccc(-n3ccnc3)cc2)cnc(O)c1C#N |wU:6.12,2.15|"),
            [((2, 3), "m"), ((6, 7), "m")]
        );
        assert_eq!(
            labels("O=c1cnn(-c2ccc(-c3ccc4oc5ccc(Cl)cc5c(=O)c4c3)cc2)c(=O)[nH]1 |wU:8.27,4.30|"),
            [((4, 5), "p"), ((8, 9), "p")]
        );
    }

    #[test]
    fn tropone_end_keeps_integral_atomic_numbers() {
        // The exocyclic =O duplicate counts as oxygen: the ring carbon next
        // to C=O outranks the one next to C-OMe, as in RDKit.
        assert_eq!(
            labels("COc1ccc(-c2ccccc2F)ccc1=O |wU:5.13|"),
            [((5, 6), "P")]
        );
    }
}
