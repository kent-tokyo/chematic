//! Port of RDKit 2026.09 `MolStandardize::Uncharger::unchargeInPlace`
//! (`Charge.cpp`) with its defaults: canonical ordering on, `force` and
//! `protonationOnly` off.

use std::sync::OnceLock;

use chematic_core::{AtomIdx, Molecule, implicit_hcount};
use chematic_smarts::{MatchConfig, QueryMolecule, find_matches_with_config, parse_smarts};

const POS_H: &str = "[+,+2,+3,+4;!h0;!$(*~[-]),$(*(~[-])~[-])]";
const POS_NOH: &str = "[+,+2,+3,+4;h0;!$(*~[-])]";
const NEG: &str = "[-!$(*~[+,+2,+3,+4])]";
const NEG_ACID: &str = "[$([O,S;-][C,S;+0]=[O,S]),$([O,S;-][N,P;+](=[O,S])[O,S;-]),$([O-][Cl,Br,I;+,+2,+3][O-]),$([n-]1nnnc1),$([n-]1ncnn1)]";

struct Queries {
    pos_h: QueryMolecule,
    pos_noh: QueryMolecule,
    neg: QueryMolecule,
    neg_acid: QueryMolecule,
}

fn queries() -> &'static Queries {
    static QUERIES: OnceLock<Queries> = OnceLock::new();
    QUERIES.get_or_init(|| {
        let parse = |s: &str| parse_smarts(s).expect("Uncharger SMARTS");
        Queries {
            pos_h: parse(POS_H),
            pos_noh: parse(POS_NOH),
            neg: parse(NEG),
            neg_acid: parse(NEG_ACID),
        }
    })
}

/// `isEarlyAtom` (RDKit `Atom.cpp`): elements left of carbon in their row.
fn is_early_atom(z: u8) -> bool {
    matches!(
        z,
        3..=5
            | 11..=13
            | 19..=22
            | 30..=32
            | 37..=41
            | 48..=51
            | 55..=61
            | 72
            | 73
            | 80..=83
            | 87..=93
            | 104..=118
    )
}

/// Atoms matched by a one-atom query, in atom-index order.
fn matched_atoms(query: &QueryMolecule, mol: &Molecule) -> Vec<usize> {
    let mut atoms: Vec<usize> =
        find_matches_with_config(query, mol, &MatchConfig::ignoring_stereo())
            .into_iter()
            .filter_map(|m| m.get(&0).map(|a| a.0 as usize))
            .collect();
    atoms.sort_unstable();
    atoms.dedup();
    atoms
}

struct State {
    charge: Vec<i32>,
    hydrogens: Vec<u32>,
    touched: Vec<bool>,
    atomic_number: Vec<u8>,
}

impl State {
    fn remove_charge(&mut self, idx: usize, charge: i32, h_delta: i32) {
        self.hydrogens[idx] = (self.hydrogens[idx] as i32 + h_delta).max(0) as u32;
        self.charge[idx] -= charge;
        self.touched[idx] = true;
    }

    fn h_delta_removing_neg(&self, idx: usize) -> i32 {
        let early = is_early_atom(self.atomic_number[idx]);
        if early && self.hydrogens[idx] == 0 {
            return 0;
        }
        if early { -1 } else { 1 }
    }

    fn h_delta_removing_pos(&self, idx: usize) -> i32 {
        let z = self.atomic_number[idx];
        let carbon_or_early = z == 6 || is_early_atom(z);
        if !carbon_or_early && self.hydrogens[idx] == 0 {
            return 0;
        }
        if carbon_or_early { 1 } else { -1 }
    }
}

/// RDKit's ordered list of negative sites to neutralize: non-acid anions
/// first, then acid anions, skipping those that balance a positive
/// neighbour within the group (at most its charge many, e.g. once in NO3-).
fn negative_sites(
    mol: &Molecule,
    charge: &[i32],
    n_atoms: &[(u32, usize)],
    a_atoms: &[(u32, usize)],
) -> Vec<usize> {
    let n = mol.atom_count();
    let mut is_acid = vec![false; n];
    for &(_, i) in a_atoms {
        is_acid[i] = true;
    }
    let mut neg_atoms: Vec<usize> = n_atoms
        .iter()
        .filter(|&&(_, i)| !is_acid[i])
        .map(|&(_, i)| i)
        .collect();
    let mut skip_charge_sep = vec![0i32; n];
    for &(_, i) in a_atoms {
        for (nbr, _) in mol.neighbors(AtomIdx(i as u32)) {
            let j = nbr.0 as usize;
            let nbr_charge = charge[j];
            if nbr_charge > 0 {
                if skip_charge_sep[j] < nbr_charge {
                    skip_charge_sep[j] += 1;
                    skip_charge_sep[i] = 1;
                }
                break;
            }
        }
    }
    neg_atoms.extend(
        a_atoms
            .iter()
            .filter(|&&(_, i)| skip_charge_sep[i] == 0)
            .map(|&(_, i)| i),
    );

    neg_atoms
}

/// `rdMolStandardize.Uncharger().uncharge(mol)` with RDKit's defaults.
///
/// Runs on the molecule as RDKit sanitizes it (for example `OCl(=O)(=O)=O`
/// is `O[Cl+3]([O-])([O-])[O-]` there); a molecule with nothing to uncharge
/// is returned unchanged.
pub fn rdkit_uncharge(mol: &Molecule) -> Molecule {
    chematic_smarts::with_perceived_target(mol, |view| {
        uncharge_view(view).unwrap_or_else(|| mol.clone())
    })
}

fn uncharge_view(mol: &Molecule) -> Option<Molecule> {
    let n = mol.atom_count();
    if n == 0 {
        return None;
    }
    let q = queries();
    let p_atoms = matched_atoms(&q.pos_h, mol);
    let q_atoms = matched_atoms(&q.pos_noh, mol);
    let n_atoms_raw = matched_atoms(&q.neg, mol);
    let a_atoms_raw = matched_atoms(&q.neg_acid, mol);

    let mut state = State {
        charge: (0..n)
            .map(|i| i32::from(mol.atom(AtomIdx(i as u32)).charge))
            .collect(),
        hydrogens: (0..n)
            .map(|i| u32::from(implicit_hcount(mol, AtomIdx(i as u32))))
            .collect(),
        touched: vec![false; n],
        atomic_number: (0..n)
            .map(|i| mol.atom(AtomIdx(i as u32)).element.atomic_number())
            .collect(),
    };

    let mut q_matched: i64 = q_atoms.iter().map(|&i| i64::from(state.charge[i])).sum();
    for &i in &p_atoms {
        if state.h_delta_removing_pos(i) == 0 {
            q_matched += i64::from(state.charge[i]);
        }
    }
    let needs_neutralization =
        q_matched > 0 && (!n_atoms_raw.is_empty() || !a_atoms_raw.is_empty());
    let ranks: Vec<u32> = if needs_neutralization {
        chematic_perception::rdkit_canonical_atom_ranks(mol)
    } else {
        (0..n as u32).collect()
    };
    let ranked = |atoms: &[usize]| {
        let mut v: Vec<(u32, usize)> = atoms.iter().map(|&i| (ranks[i], i)).collect();
        v.sort_unstable();
        v
    };
    let n_atoms = ranked(&n_atoms_raw);
    let a_atoms = ranked(&a_atoms_raw);

    let neg_atoms = negative_sites(mol, &state.charge, &n_atoms, &a_atoms);

    // RDKit subtracts the unsigned q_matched from an int: a negative
    // surplus is "nonzero" and never counts down to zero, so every
    // negative site is then neutralized.
    let mut neg_surplus = neg_atoms.len() as i64 - q_matched;
    if neg_surplus != 0 {
        for &i in &neg_atoms {
            let h_delta = state.h_delta_removing_neg(i);
            if h_delta != 0 {
                state.remove_charge(i, -1, h_delta);
                neg_surplus -= 1;
                if neg_surplus == 0 {
                    break;
                }
            }
        }
    }

    let mut net_charge: i32 = state.charge.iter().sum();
    if net_charge > 0 {
        for &i in &p_atoms {
            while state.charge[i] > 0 && net_charge > 0 {
                let h_delta = state.h_delta_removing_pos(i);
                if h_delta == 0 {
                    break;
                }
                state.remove_charge(i, 1, h_delta);
                net_charge -= 1;
            }
            if net_charge == 0 {
                break;
            }
        }
    }

    if !state.touched.iter().any(|&t| t) {
        return None;
    }
    let mut out = mol.clone();
    for i in 0..n {
        if state.touched[i] {
            let idx = AtomIdx(i as u32);
            out.set_charge(idx, state.charge[i] as i8);
            out.set_hydrogen_count(idx, Some(state.hydrogens[i].min(u32::from(u8::MAX)) as u8));
        }
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(smiles: &str) -> String {
        let mol = chematic_smiles::parse(smiles).unwrap();
        chematic_smiles::rdkit_canonical_smiles(&rdkit_uncharge(&mol)).unwrap()
    }

    /// Outputs of RDKit 2026.09.3 `rdMolStandardize.Uncharger().uncharge`.
    #[test]
    fn matches_rdkit_uncharger() {
        assert_eq!(run("CC(=O)[O-].[Na+]"), "CC(=O)[O-].[Na+]");
        assert_eq!(run("OCl(=O)(=O)=O"), "[O-][Cl+3]([O-])([O-])O");
        assert_eq!(run("CC(=O)[O-].C[NH3+]"), "CC(=O)O.CN");
        assert_eq!(run("C[N+](C)(C)C.CC(=O)[O-]"), "CC(=O)[O-].C[N+](C)(C)C");
        assert_eq!(
            run("N[Co+3](N)(N)(N)(N)N.[O-][N+]([O-])=O"),
            "O=[N+]([O-])O.[NH2][Co+3]([NH2])([NH2])([NH2])([NH2])[NH2]"
        );
    }
}
