//! Centres whose fate under RDKit's perception is known without running it.
//!
//! RDKit's legacy CIP ranking only ever splits ties, so two ligands told
//! apart by its first refinement stay apart, and two identical terminal
//! ligands are never told apart. When every centre of a molecule is settled by
//! one of those, the sanitised trial copy need not be built.
//!
//! The answers must match RDKit's exactly, so anything unusual is left to it.

use super::*;

/// Whether RDKit's sanitisation cannot fail on the atom or change its CIP
/// invariant: an ordinary valence (or ammonium / oxide) with no isotope, map
/// number, wildcard or aromatic flag.
fn is_plain(mol: &Molecule, idx: AtomIdx) -> bool {
    let atom = mol.atom(idx);
    if atom.wildcard || atom.aromatic || atom.isotope.is_some() || atom.atom_map.is_some() {
        return false;
    }
    let mut valence = u32::from(chematic_core::implicit_hcount(mol, idx));
    for (_, bond) in mol.neighbors(idx) {
        valence += match mol.bond(bond).order {
            // Wedges are single bonds; 3D perception does not read them.
            BondOrder::Single | BondOrder::Up | BondOrder::Down => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            _ => return false,
        };
    }
    match (atom.element.atomic_number(), atom.charge) {
        (1, 0) => mol.degree(idx) == 1 && valence == 1,
        (6, 0) => valence == 4,
        (7, 0) => valence == 3,
        (7, 1) => valence == 4,
        (8, 0) => valence == 2,
        (8, -1) => valence == 1,
        (15, 0) => matches!(valence, 3 | 5),
        (16, 0) => matches!(valence, 2 | 4 | 6),
        (9 | 17 | 35 | 53, 0) => valence == 1,
        _ => false,
    }
}

/// Which of the `assigned` tetrahedral tags RDKit keeps, when every one of
/// them is settled without it; `None` otherwise.
pub(super) fn decide_all(
    mol: &Molecule,
    assigned: &[(AtomIdx, Vec<u32>, Chirality)],
) -> Option<Vec<bool>> {
    if !assigned.iter().all(|(_, _, c)| c.is_tetrahedral())
        || !mol.atoms().all(|(idx, _)| is_plain(mol, idx))
    {
        return None;
    }
    let ring_flags = std::cell::OnceCell::new();
    let ligands = std::cell::OnceCell::new();
    assigned
        .iter()
        .map(|&(center, ..)| {
            let ring_flags = ring_flags.get_or_init(|| chematic_perception::ring_bond_flags(mol));
            if super::stereo3d_coupled::has_identical_inert_ligands(mol, ring_flags, center) {
                return Some(false);
            }
            let ligands = ligands.get_or_init(|| Ligands::new(mol));
            distinct_substituents(mol, ligands, center).then_some(true)
        })
        .collect()
}

/// Rounds of refinement. RDKit's ranking runs until no tie splits, so what
/// these rounds tell apart its ranks tell apart too.
const ROUNDS: usize = 3;

fn mix(seed: u64, value: u64) -> u64 {
    (seed ^ value)
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .rotate_left(29)
}

/// Descriptions of every atom that are never finer than RDKit's CIP ranks:
/// atoms with equal ranks always get equal descriptions. A hash collision only
/// makes two atoms look alike, which leaves their centre to RDKit.
pub(super) struct Ligands {
    /// By element, hydrogen count and the set of neighbour descriptions.
    set: Vec<u64>,
    /// The neighbour descriptions with their number, for a saturated carbon,
    /// whose bond counts aromaticity perception cannot change.
    counted: Vec<Option<u64>>,
}

impl Ligands {
    pub(super) fn new(mol: &Molecule) -> Self {
        let n = mol.atom_count();
        let hydrogen = |idx: AtomIdx| mol.atom(idx).element == Element::H;
        let mut set: Vec<u64> = (0..n)
            .map(|i| {
                let idx = AtomIdx(i as u32);
                let hydrogens = usize::from(chematic_core::implicit_hcount(mol, idx))
                    + mol.neighbors(idx).filter(|&(x, _)| hydrogen(x)).count();
                mix(
                    u64::from(mol.atom(idx).element.atomic_number()),
                    hydrogens as u64,
                )
            })
            .collect();
        let mut counted = vec![None; n];
        let mut next_to: Vec<u64> = Vec::new();
        for _ in 0..ROUNDS {
            let previous = set.clone();
            for i in 0..n {
                let idx = AtomIdx(i as u32);
                next_to.clear();
                let mut saturated = mol.atom(idx).element == Element::C;
                for (x, bond) in mol.neighbors(idx) {
                    saturated &= mol.bond(bond).order == BondOrder::Single;
                    if !hydrogen(x) {
                        next_to.push(previous[x.0 as usize]);
                    }
                }
                next_to.sort_unstable();
                counted[i] = saturated.then(|| next_to.iter().fold(1, |h, &v| mix(h, v)));
                next_to.dedup();
                set[i] = next_to.iter().fold(previous[i], |h, &v| mix(h, v));
            }
        }
        Self { set, counted }
    }

    fn surely_differ(&self, a: AtomIdx, b: AtomIdx) -> bool {
        let (a, b) = (a.0 as usize, b.0 as usize);
        self.set[a] != self.set[b]
            || matches!((self.counted[a], self.counted[b]), (Some(x), Some(y)) if x != y)
    }
}

/// Whether `center` is a carbon with four substituents that RDKit's ranking
/// is sure to tell apart, one of which may be a hydrogen.
fn distinct_substituents(mol: &Molecule, ligands: &Ligands, center: AtomIdx) -> bool {
    let implicit = usize::from(chematic_core::implicit_hcount(mol, center));
    if mol.atom(center).element != Element::C || mol.degree(center) + implicit != 4 {
        return false;
    }
    let heavy: Vec<AtomIdx> = mol
        .neighbors(center)
        .map(|(n, _)| n)
        .filter(|&n| mol.atom(n).element != Element::H)
        .collect();
    heavy.len() >= 3
        && heavy
            .iter()
            .enumerate()
            .all(|(i, &a)| heavy[..i].iter().all(|&b| ligands.surely_differ(a, b)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tagged_centres(smiles: &str, centers: &[u32]) -> Option<Vec<bool>> {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let assigned: Vec<_> = centers
            .iter()
            .map(|&i| (AtomIdx(i), Vec::new(), Chirality::Clockwise))
            .collect();
        decide_all(&mol, &assigned)
    }

    #[test]
    fn settled_centres() {
        // Four different substituents.
        assert_eq!(tagged_centres("CC(O)CC", &[1]), Some(vec![true]));
        // Two methyls, two ethyls, two ethoxy groups.
        assert_eq!(tagged_centres("CC(C)O", &[1]), Some(vec![false]));
        assert_eq!(tagged_centres("CCC(CC)(O)C", &[2]), Some(vec![false]));
        assert_eq!(tagged_centres("CCOP(=S)(OCC)SC", &[3]), Some(vec![false]));
        // The ligands differ only in the third shell.
        assert_eq!(tagged_centres("CCCC(O)CCF", &[3]), Some(vec![true]));
    }

    #[test]
    fn unsettled_centres_are_left_to_rdkit() {
        // Equal ring paths.
        assert_eq!(tagged_centres("OC1CCC(C)CC1", &[1]), None);
        // An isotope, a radical-like valence, an unlisted charge.
        assert_eq!(tagged_centres("[2H]C(O)CC", &[1]), None);
        assert_eq!(tagged_centres("C[S+](O)CC", &[1]), None);
    }
}
