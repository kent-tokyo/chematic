//! Charges of a `;` mixture, which the names of its components may not state.

use chematic_core::{AtomIdx, Molecule};

use super::convert::Reading;

/// The charge a lone metal of the first two groups takes beside an anion.
fn group_charge(atomic_number: u8) -> Option<i32> {
    match atomic_number {
        3 | 11 | 19 | 37 | 55 => Some(1),
        4 | 12 | 20 | 38 | 56 => Some(2),
        _ => None,
    }
}

/// Charge the neutral group 1 and 2 metals of `mixture` when that balances
/// its anions exactly (`potassium;phenolate`), and warn about a mixture left
/// with a net charge: the name does not give the ratio of its components.
pub(super) fn balance(mixture: &mut Reading) {
    let molecule = &mixture.molecule;
    let metals: Vec<(AtomIdx, i32)> = molecule
        .atoms()
        .filter(|&(idx, atom)| atom.charge == 0 && molecule.neighbors(idx).next().is_none())
        .filter_map(|(idx, atom)| Some((idx, group_charge(atom.element.atomic_number())?)))
        .collect();
    let mut net = net_charge(molecule);
    if !metals.is_empty() && net + metals.iter().map(|&(_, c)| c).sum::<i32>() == 0 {
        for &(idx, charge) in &metals {
            mixture.molecule = mixture.molecule.with_atom_charge(idx, charge as i8);
        }
        net = 0;
    }
    if net != 0 {
        mixture
            .warnings
            .push("The name does not give the ratio of its components".into());
    } else if has_uncharged_metal(&mixture.molecule) {
        // `yttrium;propyl acetate` may be an organometallic whose charges the
        // name leaves out.
        mixture
            .warnings
            .push("The name does not give the charge of a metal".into());
    }
}

/// Whether a metal atom stands alone and uncharged beside other components.
fn has_uncharged_metal(molecule: &Molecule) -> bool {
    molecule.atoms().count() > 1
        && molecule.atoms().any(|(idx, atom)| {
            atom.charge == 0
                && molecule.neighbors(idx).next().is_none()
                && !matches!(
                    atom.element.atomic_number(),
                    0..=2 | 5..=10 | 14..=18 | 32..=36 | 52..=54 | 85 | 86
                )
        })
}

fn net_charge(molecule: &Molecule) -> i32 {
    molecule.atoms().map(|(_, a)| i32::from(a.charge)).sum()
}

#[cfg(test)]
mod tests {
    use super::super::convert::read;

    fn smiles_and_warnings(name: &str) -> (String, usize) {
        let reading = read(name).unwrap_or_else(|e| panic!("{name}: {e}"));
        (
            chematic_smiles::canonical_smiles(&reading.molecule),
            reading.warnings.len(),
        )
    }

    #[test]
    fn a_metal_beside_an_anion_takes_its_charge() {
        let (smiles, warnings) = smiles_and_warnings("potassium;phenolate");
        assert!(smiles.contains("[K+]"), "{smiles}");
        assert_eq!(warnings, 0);
        let (smiles, warnings) = smiles_and_warnings("calcium;acetate;acetate");
        assert!(smiles.contains("+2]"), "{smiles}");
        assert_eq!(warnings, 0);
    }

    #[test]
    fn an_unbalanced_mixture_is_warned_about() {
        for name in ["sodium;sulfate", "iridium(3+);benzene"] {
            assert_eq!(smiles_and_warnings(name).1, 1, "{name}");
        }
        assert_eq!(smiles_and_warnings("piperazine;quinazoline").1, 0);
    }

    #[test]
    fn an_uncharged_metal_beside_an_organic_component_is_warned_about() {
        for name in ["yttrium;propyl acetate", "magnesium;benzene"] {
            assert_eq!(smiles_and_warnings(name).1, 1, "{name}");
        }
        assert_eq!(smiles_and_warnings("iron").1, 0);
    }
}
