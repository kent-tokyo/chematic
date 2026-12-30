//! RDKit `rdMolStandardize` parent functions composed exactly as RDKit
//! 2026.09 composes them (`MolStandardize.cpp`), from chematic's
//! RDKit-parity stages: `Cleanup`, `LargestFragmentChooser`, `Uncharger`,
//! isotope and stereo removal, and the ported `TautomerEnumerator`.
//!
//! [`fragment_parent`] and [`charge_parent`] return the same molecules with an
//! audit record. [`super::native_fragment_parent`],
//! [`super::native_charge_parent`], [`crate::tautomer_parent`] and
//! [`crate::super_parent`] keep chematic's own rules.

use chematic_core::{AtomIdx, Molecule};

use super::{
    FragmentDecision, FragmentRecord, FragmentSnapshot, MoleculeSnapshot, StandardizationWarning,
    TransformationRecord, cleanup_checked, isotope_parent, native_charge_parent,
    native_fragment_parent, rdkit_uncharge, stereo_parent,
};

/// A stage the RDKit-compatible parent could not reproduce.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RdkitParentError(pub String);

impl std::fmt::Display for RdkitParentError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for RdkitParentError {}

fn cleanup(mol: &Molecule) -> Result<Molecule, RdkitParentError> {
    cleanup_checked(mol).map_err(|e| RdkitParentError(format!("cleanup: {e}")))
}

fn canonical_tautomer(mol: &Molecule) -> Result<Molecule, RdkitParentError> {
    let smiles = chematic_smiles::rdkit_canonical_tautomer(mol)
        .map_err(|e| RdkitParentError(format!("canonical tautomer: {e}")))?;
    chematic_smiles::parse(&smiles)
        .map_err(|e| RdkitParentError(format!("canonical tautomer SMILES: {e}")))
}

/// `rdMolStandardize.LargestFragmentChooser().choose(mol)` with RDKit's
/// defaults: the fragment with the most atoms counting hydrogens, then the
/// highest `100 * Z + isotope - 0.1 * charge + H` weight, then the
/// alphabetically first RDKit SMILES. Fragments are visited in RDKit's
/// order (by lowest atom index); a later fragment wins only when strictly
/// better.
pub fn rdkit_largest_fragment(mol: &Molecule) -> Molecule {
    let mut fragments = mol.fragments();
    if fragments.len() <= 1 {
        return mol.clone();
    }
    fragments.swap_remove(largest_fragment_index(&fragments))
}

fn largest_fragment_index(fragments: &[Molecule]) -> usize {
    if fragments.len() <= 1 {
        return 0;
    }
    // Atoms, weight and, once a tie has asked for it, the SMILES of the best.
    let mut best: Option<(usize, u32, f64, Option<String>)> = None;
    let smiles = |index: usize| {
        chematic_smiles::rdkit_canonical_smiles(&fragments[index]).unwrap_or_default()
    };
    for (index, fragment) in fragments.iter().enumerate() {
        let mut atoms = 0u32;
        let mut weight = 0.0f64;
        for i in 0..fragment.atom_count() {
            let idx = AtomIdx(i as u32);
            let atom = fragment.atom(idx);
            let hydrogens = u32::from(chematic_core::valence::implicit_hcount(fragment, idx));
            atoms += 1 + hydrogens;
            weight += 100.0 * f64::from(atom.element.atomic_number())
                + f64::from(atom.isotope.unwrap_or(0))
                - f64::from(atom.charge) * 0.1
                + f64::from(hydrogens);
        }
        let mut own_smiles = None;
        let better = match &mut best {
            None => true,
            Some((best_index, best_atoms, best_weight, best_smiles)) => {
                atoms > *best_atoms
                    || (atoms == *best_atoms
                        && (weight > *best_weight
                            || (weight == *best_weight && {
                                let own = own_smiles.insert(smiles(index));
                                *own <= *best_smiles.get_or_insert_with(|| smiles(*best_index))
                            })))
            }
        };
        if better {
            best = Some((index, atoms, weight, own_smiles));
        }
    }
    best.map_or(0, |(index, ..)| index)
}

/// RDKit's fragment parent of `mol` ([`rdkit_fragment_parent`]) with an audit
/// record: Cleanup, then the fragment with the most atoms.
///
/// Where Cleanup refuses the molecule, the result is that of
/// [`super::native_fragment_parent`], the rules this function used up to 1.4,
/// and the record carries the warning `rdkit_parent_unavailable`.
pub fn fragment_parent(mol: &Molecule) -> (Molecule, TransformationRecord) {
    let cleaned = match cleanup(mol) {
        Ok(cleaned) if mol.atom_count() > 0 => cleaned,
        Ok(_) => return native_fragment_parent(mol),
        Err(error) => return unavailable(native_fragment_parent(mol), &error),
    };
    let output = rdkit_largest_fragment(&cleaned);
    let record = parent_record("rdkit_fragment_parent", mol, &cleaned, &output);
    (output, record)
}

/// RDKit's charge parent of `mol` ([`rdkit_charge_parent`]) with an audit
/// record: the fragment parent, uncharged and cleaned up again.
///
/// Falls back to [`super::native_charge_parent`] like [`fragment_parent`].
pub fn charge_parent(mol: &Molecule) -> (Molecule, TransformationRecord) {
    if mol.atom_count() == 0 {
        return native_charge_parent(mol);
    }
    let parent = cleanup(mol).and_then(|cleaned| {
        let output = charge_parent_of_cleaned(&cleaned)?;
        let record = parent_record("rdkit_charge_parent", mol, &cleaned, &output);
        Ok((output, record))
    });
    parent.unwrap_or_else(|error| unavailable(native_charge_parent(mol), &error))
}

fn unavailable(
    (molecule, mut record): (Molecule, TransformationRecord),
    error: &RdkitParentError,
) -> (Molecule, TransformationRecord) {
    record.warnings.push(StandardizationWarning::new(
        "rdkit_parent_unavailable",
        error.to_string(),
    ));
    (molecule, record)
}

/// `fragments` describes the fragments after Cleanup, before any charge is
/// removed.
fn parent_record(
    rule_id: &str,
    input: &Molecule,
    cleaned: &Molecule,
    output: &Molecule,
) -> TransformationRecord {
    // Molecules with the same record have the same canonical SMILES, which is
    // the costly part of a snapshot, so each is written once.
    let after = MoleculeSnapshot::from_mol(output);
    let before = if input.is_same_record(output) {
        after.clone()
    } else {
        MoleculeSnapshot::from_mol(input)
    };
    let fragments = cleaned.fragments();
    let kept = largest_fragment_index(&fragments);
    let fragments = fragments
        .iter()
        .enumerate()
        .map(|(i, fragment)| {
            let atoms = fragment.atom_count()
                + (0..fragment.atom_count() as u32)
                    .map(|a| usize::from(chematic_core::implicit_hcount(fragment, AtomIdx(a))))
                    .sum::<usize>();
            let decision = if i == kept {
                FragmentDecision::Kept {
                    rank_key: format!("atoms_with_hydrogens={atoms}"),
                }
            } else {
                FragmentDecision::Removed {
                    rule_id: "rdkit_largest_fragment".to_string(),
                    reason: format!("not the largest fragment ({atoms} atoms with hydrogens)"),
                }
            };
            FragmentRecord {
                snapshot: FragmentSnapshot {
                    atom_count: fragment.atom_count(),
                    heavy_atom_count: fragment
                        .atoms()
                        .filter(|(_, atom)| atom.element != chematic_core::Element::H)
                        .count(),
                    formula: fragment.formula(),
                    canonical_smiles: chematic_smiles::canonical_smiles(
                        if fragment.is_same_record(output) {
                            output
                        } else {
                            fragment
                        },
                    ),
                },
                decision,
            }
        })
        .collect();
    TransformationRecord {
        rule_id: rule_id.to_string(),
        rule_version: 1,
        fragments,
        abstained: None,
        before,
        after,
        warnings: Vec::new(),
    }
}

/// `rdMolStandardize.FragmentParent(mol)`: cleanup, then the largest
/// fragment.
pub fn rdkit_fragment_parent(mol: &Molecule) -> Result<Molecule, RdkitParentError> {
    Ok(rdkit_largest_fragment(&cleanup(mol)?))
}

/// `rdMolStandardize.ChargeParent(mol)`: the fragment parent, uncharged,
/// cleaned up again.
pub fn rdkit_charge_parent(mol: &Molecule) -> Result<Molecule, RdkitParentError> {
    charge_parent_of_cleaned(&cleanup(mol)?)
}

fn charge_parent_of_cleaned(mol: &Molecule) -> Result<Molecule, RdkitParentError> {
    cleanup(&rdkit_uncharge(&rdkit_largest_fragment(mol)))
}

/// `rdMolStandardize.TautomerParent(mol)`: cleanup, canonical tautomer,
/// cleanup.
pub fn rdkit_tautomer_parent(mol: &Molecule) -> Result<Molecule, RdkitParentError> {
    cleanup(&canonical_tautomer(&cleanup(mol)?)?)
}

/// `rdMolStandardize.IsotopeParent(mol)`: cleanup, then every isotope
/// label cleared. Hydrogens that were isotopic stay explicit atoms, as in
/// RDKit (`[2H]C` becomes `[H]C`).
pub fn rdkit_isotope_parent(mol: &Molecule) -> Result<Molecule, RdkitParentError> {
    Ok(isotope_parent(&cleanup(mol)?).0)
}

/// `rdMolStandardize.StereoParent(mol)`: cleanup, then all stereo removed.
pub fn rdkit_stereo_parent(mol: &Molecule) -> Result<Molecule, RdkitParentError> {
    Ok(stereo_parent(&cleanup(mol)?).0)
}

/// `rdMolStandardize.SuperParent(mol)`: cleanup, charge parent, isotope
/// parent, stereo parent, tautomer parent, cleanup.
///
/// The tautomer step sees the molecule as RDKit holds it there: a hydrogen
/// atom kept by Cleanup (it defined E/Z) stays an atom after the stereo is
/// removed, so its proton cannot move.
pub fn rdkit_super_parent(mol: &Molecule) -> Result<Molecule, RdkitParentError> {
    let charge = charge_parent_of_cleaned(&cleanup(mol)?)?;
    let plain = stereo_parent(&isotope_parent(&charge).0).0;
    let smiles = chematic_smiles::rdkit_canonical_tautomer_keeping_hs(&plain)
        .map_err(|e| RdkitParentError(format!("canonical tautomer: {e}")))?;
    let tautomer = chematic_smiles::parse(&smiles)
        .map_err(|e| RdkitParentError(format!("canonical tautomer SMILES: {e}")))?;
    cleanup(&tautomer)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn smiles(m: &Molecule) -> String {
        chematic_smiles::canonical_smiles(m)
    }

    /// RDKit 2026.09.3 `rdMolStandardize` on the same inputs.
    #[test]
    fn parents_match_rdkit() {
        let zwitterion = chematic_smiles::parse("[S-]c1nc2ccccc2c2cccc[n+]12").unwrap();
        assert_eq!(
            smiles(&rdkit_fragment_parent(&zwitterion).unwrap()),
            smiles(&chematic_smiles::parse("S=c1nc2ccccc2c2ccccn12").unwrap())
        );
        let pyridone = chematic_smiles::parse("[13CH3]Oc1ccccn1.[Na+].[Cl-]").unwrap();
        let _ = rdkit_super_parent(&pyridone).unwrap();
        // A Kekulé-written aromatic cation is not an aliphatic iminium for
        // the 1,5-conjugated cation rule.
        let phenazinium = chematic_smiles::parse(
            "N(C1=CC=CC=C1)C2=CC3=C(C=C2)N=C4C=C(NC5=CC=CC=C5)C(=CC4=[N+]3C6=CC=CC=C6)NC7=CC=CC=C7",
        )
        .unwrap();
        assert_eq!(
            chematic_smiles::rdkit_canonical_smiles(&rdkit_charge_parent(&phenazinium).unwrap())
                .unwrap(),
            "c1ccc(Nc2ccc3nc4cc(Nc5ccccc5)c(Nc5ccccc5)cc4[n+](-c4ccccc4)c3c2)cc1"
        );
        let deuterated = chematic_smiles::parse("[2H]C([2H])([2H])NC=O").unwrap();
        // RDKit keeps the former deuterium atoms as explicit `[H]` atoms.
        let plain = rdkit_isotope_parent(&deuterated).unwrap();
        assert_eq!(plain.atom_count(), 7);
        assert!(plain.atoms().all(|(_, atom)| atom.isotope.is_none()));
        let salt = chematic_smiles::parse("NC(N)=N.OC(O)=O").unwrap();
        assert_eq!(
            chematic_smiles::rdkit_canonical_smiles(&rdkit_largest_fragment(&salt)).unwrap(),
            "N=C(N)N"
        );
        // RDKit keeps a hydrogen atom that alone defines E/Z.
        let imine = chematic_smiles::parse("[H]/N=C(/N)NCc1cccc(I)c1").unwrap();
        let kept = rdkit_fragment_parent(&imine).unwrap();
        assert_eq!(kept.atom_count(), imine.atom_count());
        let hydroxypyridine = chematic_smiles::parse("Oc1ccccn1").unwrap();
        assert_eq!(
            smiles(&rdkit_tautomer_parent(&hydroxypyridine).unwrap()),
            smiles(&chematic_smiles::parse("O=c1cccc[nH]1").unwrap())
        );
    }

    /// RDKit 2026.09.3 `LargestFragmentChooser().choose` and `StereoParent`.
    #[test]
    fn fragment_ties_and_stereo_parent_match_rdkit() {
        let rdkit = |m: &Molecule| chematic_smiles::rdkit_canonical_smiles(m).unwrap();
        for input in ["Cl.Br", "Br.Cl"] {
            let mol = chematic_smiles::parse(input).unwrap();
            assert_eq!(rdkit(&rdkit_largest_fragment(&mol)), "Br", "{input}");
        }
        let same = chematic_smiles::parse("CCO.OCC").unwrap();
        assert_eq!(rdkit(&rdkit_largest_fragment(&same)), "CCO");
        let stereo = chematic_smiles::parse("C[C@H](N)O.C/C=C/C").unwrap();
        assert_eq!(
            rdkit(&rdkit_stereo_parent(&stereo).unwrap()),
            "CC(N)O.CC=CC"
        );
    }

    #[test]
    fn largest_fragment_compares_smiles_only_on_ties() {
        for (input, kept) in [
            ("CCO.COC", "CCO"),
            ("COC.CCO", "CCO"),
            ("C.CCO.COC.OCC", "CCO"),
            ("CCCC.CCO.COC", "CCCC"),
        ] {
            let mol = chematic_smiles::parse(input).unwrap();
            assert_eq!(
                chematic_smiles::rdkit_canonical_smiles(&rdkit_largest_fragment(&mol)).unwrap(),
                kept,
                "{input}"
            );
        }
    }

    #[test]
    fn error_displays_message() {
        let err = RdkitParentError("stage".into());
        assert_eq!(err.to_string(), "stage");
        let _: &dyn std::error::Error = &err;
    }
}

#[cfg(test)]
mod default_parent_tests {
    use super::*;
    use crate::{canonical_tautomer, native_canonical_tautomer};
    use chematic_smiles::{canonical_smiles, parse};

    #[test]
    fn default_parents_are_rdkits_with_a_record() {
        for smiles in ["CC(=O)[O-].[Na+]", "O.CC[NH3+].[Cl-]", "c1ccccc1"] {
            let mol = parse(smiles).unwrap();
            let (fragment, record) = fragment_parent(&mol);
            let expected = canonical_smiles(&rdkit_fragment_parent(&mol).unwrap());
            assert_eq!(canonical_smiles(&fragment), expected);
            assert_eq!(record.rule_id, "rdkit_fragment_parent");
            assert_eq!(record.after.atoms, fragment.atom_count());
            let kept = record
                .fragments
                .iter()
                .filter(|f| matches!(f.decision, FragmentDecision::Kept { .. }))
                .count();
            assert_eq!(kept, 1, "{smiles}");

            let (charge, record) = charge_parent(&mol);
            assert_eq!(
                canonical_smiles(&charge),
                canonical_smiles(&rdkit_charge_parent(&mol).unwrap())
            );
            assert!(record.warnings.is_empty());
        }
    }

    #[test]
    fn default_parents_fall_back_where_cleanup_refuses() {
        let mol = parse("F[Cl](F)(F)F.O").unwrap();
        for (parent, record) in [fragment_parent(&mol), charge_parent(&mol)] {
            assert!(parent.atom_count() > 0);
            assert_eq!(
                cleanup(&mol).is_err(),
                record
                    .warnings
                    .iter()
                    .any(|w| w.code == "rdkit_parent_unavailable")
            );
        }
    }

    #[test]
    fn empty_molecule_has_an_empty_parent() {
        let empty = chematic_core::MoleculeBuilder::new().build();
        assert_eq!(fragment_parent(&empty).0.atom_count(), 0);
        assert_eq!(charge_parent(&empty).0.atom_count(), 0);
        assert_eq!(canonical_tautomer(&empty).atom_count(), 0);
    }

    #[test]
    fn default_tautomer_keeps_atom_order_and_annotations() {
        let mut mol = parse("[*]c1ccc(O)nc1").unwrap();
        let label = chematic_core::RGroupLabel::numbered(1).unwrap();
        mol.set_r_group(AtomIdx(0), label);
        let tautomer = canonical_tautomer(&mol);
        assert_eq!(tautomer.r_group_label(AtomIdx(0)), Some(label));
        for (idx, atom) in mol.atoms() {
            assert_eq!(tautomer.atom(idx).element, atom.element);
        }
        assert_eq!(chematic_core::implicit_hcount(&tautomer, AtomIdx(5)), 0);
        assert_eq!(chematic_core::implicit_hcount(&tautomer, AtomIdx(6)), 1);
    }

    #[test]
    fn default_tautomer_drops_movable_stereo_and_native_keeps_it() {
        let mol = parse("N[C@@H](C)C(=O)O").unwrap();
        assert!(!canonical_smiles(&canonical_tautomer(&mol)).contains('@'));
        assert!(canonical_smiles(&native_canonical_tautomer(&mol)).contains('@'));
    }
}
