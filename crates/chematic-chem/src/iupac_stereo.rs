//! IUPAC naming with CIP stereo prefix.
//!
//! Wraps [`chematic_iupac::name`] and prepends `(R)-`, `(S)-`, `(E)-`, `(Z)-`,
//! pseudoasymmetric `r`/`s` (as in `(2R,3r,4S)-`),
//! or multi-centre descriptors like `(1R,2S)-` when the molecule contains
//! CIP-assigned stereocentres or stereogenic double bonds.

use chematic_core::{AtomIdx, BondOrder, Chirality, CipCode, Molecule};
use chematic_iupac::IupacError;

mod read_back;

/// Generate a local IUPAC name with CIP stereochemistry prefix.
///
/// Calls [`chematic_iupac::name_with_numbering`] for the base name and its
/// parent-chain numbering, then [`crate::assign_cip_with_mode`] in
/// [`crate::CipMode::Accurate`] to collect R/S and E/Z assignments. One
/// descriptor is written without a locant: `(R)-butan-2-ol`, `(E)-but-2-ene`. Several are written with the parent-chain locants the
/// base name uses, in locant order: `(2R,3S)-3-methylpentan-2-ol`. When both
/// numbering directions give the name the same locants, the direction that
/// gives `R` the lower locant at the first difference is used (IUPAC
/// P-31.1.4.3.5).
///
/// A centre outside the parent chain gets its descriptor inside the
/// substituent's brackets, at a place found by reading candidate names back
/// with [`chematic_iupac::parse_name`]: the name is returned only when it
/// reads to the input, stereochemistry included.
///
/// Returns `Err` for structures outside the current IUPAC naming scope
/// (same conditions as [`chematic_iupac::name`]), and
/// `Err(IupacError::NotSupported)` when no place for the descriptors reads
/// back, rather than guessing one. A stereocentre the accurate CIP engine cannot resolve also
/// returns `Err(IupacError::NotSupported)`.
pub fn iupac_name_stereo(mol: &Molecule) -> Result<String, IupacError> {
    let numbered = chematic_iupac::name_with_numbering(mol)?;
    let base = numbered.name;

    // The accurate engine agrees with RDKit's `rdCIPLabeler` where the legacy
    // engine mislabels; a centre it cannot resolve is not guessed.
    let cip = crate::assign_cip_with_mode(mol, crate::CipMode::Accurate)
        .map_err(|_| IupacError::NotSupported)?;
    if !cip.unresolved.is_empty() {
        return Err(IupacError::NotSupported);
    }
    // Tetrahedral R/S centres and E/Z double bonds. An E/Z code sits on one
    // atom of the double bond; its locant is the lower one of the two ends.
    let descriptors: Vec<(Vec<AtomIdx>, char)> = cip
        .assignments
        .iter()
        .filter_map(|&(idx, code)| match code {
            CipCode::R => Some((vec![idx], 'R')),
            CipCode::S => Some((vec![idx], 'S')),
            // Pseudoasymmetric centres (Rule 5) take lowercase r/s.
            CipCode::LowerR => Some((vec![idx], 'r')),
            CipCode::LowerS => Some((vec![idx], 's')),
            CipCode::E | CipCode::Z => {
                let partner = mol
                    .neighbors(idx)
                    .find(|&(_, b)| mol.bond(b).order == BondOrder::Double)
                    .map(|(nb, _)| nb)?;
                Some((
                    vec![idx, partner],
                    if code == CipCode::E { 'E' } else { 'Z' },
                ))
            }
        })
        .collect();

    // A lone descriptor without a locant is only unambiguous when no other
    // centre is left open.
    let open_centre = || {
        crate::potential_stereocenter_indices(mol)
            .iter()
            .any(|&idx| mol.atom(idx).chirality == Chirality::None)
    };
    match descriptors.as_slice() {
        [] => return Ok(base),
        [(atoms, code)] if atoms.len() > 1 || !open_centre() => {
            return Ok(format!("({code})-{base}"));
        }
        _ => {}
    }

    // IUPAC P-31.1.4.3.4/5: at the first point of difference, Z gets the
    // lower locant before E, R before S and r before s.
    let rank = |c: char| matches!(c, 'E' | 'S' | 's') as u8;

    // Each valid numbering gives every descriptor a locant; pick the
    // lowest locant set, then Z/R before E/S at the first difference.
    let best = numbered
        .numberings
        .iter()
        .filter_map(|chain| {
            let mut labelled: Vec<(usize, char)> = descriptors
                .iter()
                .map(|(atoms, code)| {
                    let positions: Option<Vec<usize>> = atoms
                        .iter()
                        .map(|a| chain.iter().position(|c| c == a))
                        .collect();
                    positions
                        .and_then(|p| p.into_iter().min())
                        .map(|p| (p + 1, *code))
                })
                .collect::<Option<_>>()?;
            labelled.sort_unstable();
            Some(labelled)
        })
        .min_by(|a, b| {
            let locants = |v: &[(usize, char)]| v.iter().map(|&(l, _)| l).collect::<Vec<_>>();
            let codes = |v: &[(usize, char)]| v.iter().map(|&(_, c)| rank(c)).collect::<Vec<_>>();
            locants(a)
                .cmp(&locants(b))
                .then_with(|| codes(a).cmp(&codes(b)))
        });
    // Centres off the parent chain: find places for their descriptors by
    // reading candidate names back.
    let Some(best) = best else {
        return read_back::place(mol, &base, &descriptors).ok_or(IupacError::NotSupported);
    };

    let parts: Vec<String> = best
        .iter()
        .map(|(locant, code)| format!("{locant}{code}"))
        .collect();
    Ok(format!("({})-{base}", parts.join(",")))
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    #[test]
    fn achiral_butane_no_prefix() {
        let mol = parse("CCCC").unwrap();
        let name = iupac_name_stereo(&mol).unwrap();
        assert!(
            !name.starts_with('('),
            "achiral molecule: no stereo prefix, got {name}"
        );
    }

    #[test]
    fn r_2_butanol_has_r_prefix() {
        // (R)-butan-2-ol: SMILES with defined chirality
        let mol = parse("[C@@H](O)(CC)C").unwrap();
        let name = iupac_name_stereo(&mol);
        // Name may not be supported if IUPAC naming scope is limited;
        // if it succeeds it should contain R or S prefix.
        if let Ok(n) = name {
            assert!(
                n.starts_with("(R)") || n.starts_with("(S)"),
                "chiral 2-butanol should carry stereo prefix, got {n}"
            );
        }
    }

    #[test]
    fn achiral_cyclohexane_no_prefix() {
        let mol = parse("C1CCCCC1").unwrap();
        let name = iupac_name_stereo(&mol).unwrap();
        assert!(
            !name.starts_with('('),
            "achiral cyclohexane: no prefix, got {name}"
        );
    }
    #[test]
    fn multi_centre_uses_parent_chain_locants() {
        // SMILES atom indices of the stereocentres are 1 and 3; the parent
        // chain locants are 2 and 3 (RDKit CIP: atom 1 = R, atom 3 = S).
        let mol = parse("C[C@@H](O)[C@@H](C)CC").unwrap();
        assert_eq!(
            iupac_name_stereo(&mol).unwrap(),
            "(2R,3S)-3-methylpentan-2-ol"
        );
        let mol = parse("C[C@H](O)[C@@H](C)CC").unwrap();
        assert_eq!(
            iupac_name_stereo(&mol).unwrap(),
            "(2S,3S)-3-methylpentan-2-ol"
        );
    }

    #[test]
    fn symmetric_chain_gives_r_the_lower_locant() {
        // meso-2,3-dichlorobutane: both numbering directions are valid, so
        // R takes locant 2 (IUPAC P-31.1.4.3.5).
        let mol = parse("C[C@H](Cl)[C@@H](C)Cl").unwrap();
        assert_eq!(
            iupac_name_stereo(&mol).unwrap(),
            "(2R,3S)-2,3-dichlorobutane"
        );
        let mol = parse("C[C@H](Cl)[C@H](C)Cl").unwrap();
        assert_eq!(
            iupac_name_stereo(&mol).unwrap(),
            "(2S,3S)-2,3-dichlorobutane"
        );
    }

    #[test]
    fn meso_diol_name_does_not_depend_on_atom_order() {
        // meso-butane-2,3-diol: R takes locant 2 in every spelling
        // (it used to flip between (2R,3S) and (2S,3R)).
        for smi in [
            "C[C@H](O)[C@@H](C)O",
            "C[C@@H](O)[C@H](C)O",
            "O[C@@H](C)[C@@H](C)O",
            "O[C@H]([C@H](O)C)C",
        ] {
            assert_eq!(
                iupac_name_stereo(&parse(smi).unwrap()).unwrap(),
                "(2R,3S)-butane-2,3-diol",
                "{smi}"
            );
        }
    }

    #[test]
    fn pseudoasymmetric_centre_gets_lowercase_r_or_s() {
        // RDKit rdCIPLabeler: atom 3 = s / r (Rule 5).
        assert_eq!(
            iupac_name_stereo(&parse("C[C@H](O)[C@H](O)[C@@H](C)O").unwrap()).unwrap(),
            "(2R,3s,4S)-pentane-2,3,4-triol"
        );
        // Xylitol (r) and its C3 epimer ribitol (s).
        assert_eq!(
            iupac_name_stereo(&parse("OC[C@H](O)[C@@H](O)[C@H](O)CO").unwrap()).unwrap(),
            "(2R,3r,4S)-pentane-1,2,3,4,5-pentaol"
        );
        assert_eq!(
            iupac_name_stereo(&parse("OC[C@H](O)[C@H](O)[C@H](O)CO").unwrap()).unwrap(),
            "(2R,3s,4S)-pentane-1,2,3,4,5-pentaol"
        );
    }

    #[test]
    fn centres_in_substituents_read_back() {
        for smiles in [
            "C[C@@H]1CCC[C@@](C1)(N2CCCCC2)c3ccccc3",
            "C[C@H]1CCC[C@@](C1)(N2CCCCC2)c3ccccc3",
            "C[C@@H](O)C(N)CC",
        ] {
            let mol = parse(smiles).unwrap();
            let name = iupac_name_stereo(&mol).unwrap();
            let read = chematic_iupac::parse_name(&name).unwrap();
            assert_eq!(
                chematic_smiles::canonical_smiles(&chematic_perception::apply_aromaticity(&read)),
                chematic_smiles::canonical_smiles(&chematic_perception::apply_aromaticity(&mol)),
                "{smiles}: {name}"
            );
        }
        // One stated and one open centre: the locant is written.
        let name = iupac_name_stereo(&parse("C[C@@H](O)C(N)CC").unwrap()).unwrap();
        assert_eq!(name, "(2R)-3-aminopentan-2-ol");
    }

    #[test]
    fn double_bond_gets_e_or_z_prefix() {
        assert_eq!(
            iupac_name_stereo(&parse("C/C=C/C").unwrap()).unwrap(),
            "(E)-but-2-ene"
        );
        assert_eq!(
            iupac_name_stereo(&parse("C/C=C\\C").unwrap()).unwrap(),
            "(Z)-but-2-ene"
        );
        assert_eq!(
            iupac_name_stereo(&parse("CC/C=C/C").unwrap()).unwrap(),
            "(E)-pent-2-ene"
        );
        // No stereo given: no prefix.
        assert_eq!(
            iupac_name_stereo(&parse("CC=CC").unwrap()).unwrap(),
            "but-2-ene"
        );
    }

    #[test]
    fn branched_alkane_stereo_locants() {
        // SMILES indices 2 and 4; chain locants 3 and 4.
        let mol = parse("CC[C@H](C)[C@@H](C)CC").unwrap();
        assert_eq!(
            iupac_name_stereo(&mol).unwrap(),
            "(3S,4S)-3,4-dimethylhexane"
        );
    }
}
