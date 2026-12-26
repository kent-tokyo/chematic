//! Pharmacophore feature detection and fingerprinting.
//!
//! Pharmacophore features are abstract representations of functional groups important
//! for drug binding. This module detects: donors, acceptors, aromatic, hydrophobic,
//! positive, and negative features.

use chematic_core::{AtomIdx, Molecule};

/// Pharmacophore feature types.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FeatureType {
    /// Hydrogen bond donor (N-H, O-H)
    Donor,
    /// Hydrogen bond acceptor (N, O with lone pairs)
    Acceptor,
    /// Aromatic ring
    Aromatic,
    /// Hydrophobic (aliphatic C, Br, Cl, I)
    Hydrophobic,
    /// Positive charge (N+, guanidinium)
    Positive,
    /// Negative charge (O-, S-)
    Negative,
}

/// A detected pharmacophore feature in a molecule.
#[derive(Debug, Clone)]
pub struct Feature {
    /// Type of pharmacophore feature
    pub ftype: FeatureType,
    /// Primary atom index
    pub atom: AtomIdx,
    /// Secondary atoms (e.g., all atoms in aromatic ring)
    pub neighbors: Vec<AtomIdx>,
}

/// Detect all pharmacophore features in a molecule.
pub fn detect_features(mol: &Molecule) -> Vec<Feature> {
    let mut features = Vec::new();
    let (system_of, systems) = aromatic_systems(mol);

    for (atom_idx, atom) in mol.atoms() {
        match atom.element {
            chematic_core::Element::N => {
                // N is donor when it carries a hydrogen (N-H)
                if atom.charge == 0 && count_hydrogens(mol, atom_idx) > 0 {
                    features.push(Feature {
                        ftype: FeatureType::Donor,
                        atom: atom_idx,
                        neighbors: vec![],
                    });
                }

                // N acceptor (lone pair)
                if !atom.aromatic {
                    features.push(Feature {
                        ftype: FeatureType::Acceptor,
                        atom: atom_idx,
                        neighbors: vec![],
                    });
                }

                // N+ positive
                if atom.charge > 0 {
                    features.push(Feature {
                        ftype: FeatureType::Positive,
                        atom: atom_idx,
                        neighbors: vec![],
                    });
                }
            }
            chematic_core::Element::O => {
                // O is donor when it carries a hydrogen (O-H)
                if count_hydrogens(mol, atom_idx) > 0 {
                    features.push(Feature {
                        ftype: FeatureType::Donor,
                        atom: atom_idx,
                        neighbors: vec![],
                    });
                }

                // O acceptor (lone pair)
                features.push(Feature {
                    ftype: FeatureType::Acceptor,
                    atom: atom_idx,
                    neighbors: vec![],
                });

                // O- negative
                if atom.charge < 0 {
                    features.push(Feature {
                        ftype: FeatureType::Negative,
                        atom: atom_idx,
                        neighbors: vec![],
                    });
                }
            }
            chematic_core::Element::C => {
                // Aromatic carbon
                if let Some(system) = system_of[atom_idx.0 as usize] {
                    features.push(Feature {
                        ftype: FeatureType::Aromatic,
                        atom: atom_idx,
                        neighbors: systems[system].clone(),
                    });
                }

                // Hydrophobic aliphatic C
                if !atom.aromatic {
                    features.push(Feature {
                        ftype: FeatureType::Hydrophobic,
                        atom: atom_idx,
                        neighbors: vec![],
                    });
                }
            }
            chematic_core::Element::BR | chematic_core::Element::CL | chematic_core::Element::I => {
                // Halides are hydrophobic
                features.push(Feature {
                    ftype: FeatureType::Hydrophobic,
                    atom: atom_idx,
                    neighbors: vec![],
                });
            }
            chematic_core::Element::S => {
                // Sulfur: donor (S-H) and acceptor
                let h_count = count_hydrogens(mol, atom_idx);
                if h_count > 0 {
                    features.push(Feature {
                        ftype: FeatureType::Donor,
                        atom: atom_idx,
                        neighbors: vec![],
                    });
                }
                features.push(Feature {
                    ftype: FeatureType::Acceptor,
                    atom: atom_idx,
                    neighbors: vec![],
                });
            }
            _ => {}
        }
    }

    features
}

/// Hydrogens on `atom`, implicit ones and explicit H atoms together.
fn count_hydrogens(mol: &Molecule, atom: AtomIdx) -> usize {
    let explicit = mol
        .neighbors(atom)
        .filter(|&(nb, _)| mol.atom(nb).element == chematic_core::Element::H)
        .count();
    usize::from(chematic_core::implicit_hcount(mol, atom)) + explicit
}

/// For each atom, the connected set of aromatic atoms it belongs to, sorted
/// by index (`None` for a non-aromatic atom). Atoms of one ring system share
/// one entry of the returned list.
fn aromatic_systems(mol: &Molecule) -> (Vec<Option<usize>>, Vec<Vec<AtomIdx>>) {
    let mut system_of = vec![None; mol.atom_count()];
    let mut systems = Vec::new();
    for (start, atom) in mol.atoms() {
        if !atom.aromatic || system_of[start.0 as usize].is_some() {
            continue;
        }
        let id = Some(systems.len());
        system_of[start.0 as usize] = id;
        let mut members = vec![start];
        let mut next = 0;
        while let Some(&current) = members.get(next) {
            next += 1;
            for (neighbor, _) in mol.neighbors(current) {
                let slot = &mut system_of[neighbor.0 as usize];
                if slot.is_none() && mol.atom(neighbor).aromatic {
                    *slot = id;
                    members.push(neighbor);
                }
            }
        }
        members.sort_unstable();
        systems.push(members);
    }
    (system_of, systems)
}

/// Generate a pharmacophore fingerprint from detected features.
/// Returns a bit vector where each bit represents a feature type at a specific atom.
pub fn features_to_bitvec(features: &[Feature]) -> u64 {
    let mut bits = 0u64;

    for (i, feature) in features.iter().enumerate() {
        if i >= 8 {
            break; // Limit to 8 features per molecule
        }

        let feature_bits = match feature.ftype {
            FeatureType::Donor => 0b001,
            FeatureType::Acceptor => 0b010,
            FeatureType::Aromatic => 0b011,
            FeatureType::Hydrophobic => 0b100,
            FeatureType::Positive => 0b101,
            FeatureType::Negative => 0b110,
        };

        bits |= (feature_bits as u64) << (i * 3);
    }

    bits
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    #[test]
    fn test_benzene_aromatic() {
        let mol = parse("c1ccccc1").unwrap();
        let features = detect_features(&mol);
        let aromatic_count = features
            .iter()
            .filter(|f| f.ftype == FeatureType::Aromatic)
            .count();
        assert!(aromatic_count > 0, "benzene should have aromatic feature");
    }

    #[test]
    fn aromatic_features_list_their_connected_aromatic_system() {
        // Biphenyl is one connected system, the salt's benzene another.
        let mol = parse("c1ccc(-c2ccccc2)cc1.c1ccccc1").unwrap();
        let sizes: Vec<usize> = detect_features(&mol)
            .iter()
            .filter(|f| f.ftype == FeatureType::Aromatic)
            .map(|f| {
                assert!(f.neighbors.is_sorted() && f.neighbors.contains(&f.atom));
                f.neighbors.len()
            })
            .collect();
        assert_eq!(sizes, [vec![12; 12], vec![6; 6]].concat());
    }

    #[test]
    fn test_ethanol_donor_acceptor() {
        let mol = parse("CCO").unwrap();
        let features = detect_features(&mol);
        let has_donor = features.iter().any(|f| f.ftype == FeatureType::Donor);
        let has_acceptor = features.iter().any(|f| f.ftype == FeatureType::Acceptor);
        assert!(has_donor, "ethanol should have donor (O-H)");
        assert!(has_acceptor, "ethanol should have acceptor (O)");
    }

    #[test]
    fn test_aniline_donor_aromatic() {
        let mol = parse("Nc1ccccc1").unwrap();
        let features = detect_features(&mol);
        let has_donor = features.iter().any(|f| f.ftype == FeatureType::Donor);
        let has_aromatic = features.iter().any(|f| f.ftype == FeatureType::Aromatic);
        assert!(has_donor, "aniline should have N-H donor");
        assert!(has_aromatic, "aniline should have aromatic rings");
    }

    /// Only atoms carrying a hydrogen donate (beside RDKit issue 9770).
    #[test]
    fn donors_carry_a_hydrogen() {
        let donors = |smiles: &str| {
            detect_features(&parse(smiles).unwrap())
                .iter()
                .filter(|f| f.ftype == FeatureType::Donor)
                .count()
        };
        for smiles in ["CC#N", "CN(C)C", "CC=O", "COC", "c1ccncc1", "CSC"] {
            assert_eq!(donors(smiles), 0, "{smiles}");
        }
        for smiles in ["CO", "CN", "CS", "c1cc[nH]c1", "[H]OC", "CC(=O)O"] {
            assert_eq!(donors(smiles), 1, "{smiles}");
        }
    }
}
