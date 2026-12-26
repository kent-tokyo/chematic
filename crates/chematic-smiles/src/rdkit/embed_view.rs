//! A read-only view of an explicit-hydrogen molecule as RDKit models it
//! after `Chem.AddHs(Chem.MolFromSmiles(s))`: RDKit atom and bond order,
//! bond begin/end atoms, per-atom bond lists, sanitization results
//! (hybridization, conjugation, aromaticity, symmetrized SSSR) and legacy
//! stereo (chiral tags relative to RDKit's bond order, double-bond stereo
//! with stereo atoms). Consumed by RDKit-exact ports that need RDKit's
//! molecule model (e.g. distance-geometry embedding).

use chematic_core::{AtomIdx, Element, Molecule};

use super::RdkitSmilesError;
use super::mol::{BondStereo, ChiralTag, Hybridization};

// Other ports that read RDKit's molecule model, exported with this view.
#[path = "num_atoms.rs"]
mod num_atoms;
pub use num_atoms::rdkit_num_atoms_approx_rings;
#[path = "next_release.rs"]
mod next_release;
pub(crate) use next_release::rdkit_2027_03;
pub use next_release::{
    RdkitRelease, rdkit_canonical_smiles_for_release, rdkit_smiles_for_release, with_rdkit_release,
};
#[path = "mhfp_shingling.rs"]
mod mhfp_shingling;
pub use mhfp_shingling::{RdkitMhfpShinglingParams, rdkit_mhfp_shingling};
#[path = "spacial_score.rs"]
mod spacial_score;
pub use spacial_score::{
    rdkit_potential_tetrahedral_count, rdkit_potential_tetrahedral_indices, rdkit_spacial_score,
    rdkit_spacial_score_and_radicals, rdkit_valence_and_radical_electrons,
};

type RingList = Vec<Vec<usize>>;
type EmbeddingRingInfo = (RingList, RingList);

/// One atom of [`RdkitMolView`].
#[derive(Clone, Debug)]
pub struct RdkitViewAtom {
    pub atomic_num: u32,
    pub formal_charge: i32,
    pub is_aromatic: bool,
    /// `Atom::HybridizationType`: 0 unspecified, 1 S, 2 SP, 3 SP2, 4 SP3,
    /// 5 SP3D, 6 SP3D2, 7 SP2D (5 and 6 are shifted from RDKit's enum,
    /// which puts SP2D at 5, so that SMARTS `^n` maps to n + 1).
    pub hybridization: u8,
    /// 0 unspecified, 1 CW, 2 CCW, 6 square planar, 7 trigonal
    /// bipyramidal, 8 octahedral (RDKit's `ChiralType`).
    pub chiral_tag: u8,
    /// `getTotalNumHs(includeNeighbors=true)`.
    pub total_num_hs_with_neighbors: u32,
    /// `getTotalNumHs()`.
    pub total_num_hs: u32,
    /// `PeriodicTable::getRvdw`.
    pub rvdw: f64,
}

/// One bond of [`RdkitMolView`].
#[derive(Clone, Debug)]
pub struct RdkitViewBond {
    pub begin: usize,
    pub end: usize,
    /// RDKit `BondType` value (1 single, 2 double, 3 triple, 4 quadruple,
    /// 12 aromatic, 17 dative).
    pub bond_type: u8,
    /// `getBondTypeAsDouble`.
    pub bond_type_as_double: f64,
    pub is_aromatic: bool,
    pub is_conjugated: bool,
    /// RDKit `BondStereo` value: 0 none, 1 any, 2 Z, 3 E.
    pub stereo: u8,
    pub stereo_atoms: Vec<usize>,
}

/// See the module documentation.
#[derive(Clone, Debug)]
pub struct RdkitMolView {
    pub atoms: Vec<RdkitViewAtom>,
    pub bonds: Vec<RdkitViewBond>,
    /// Per atom: its bond indices in RDKit's adjacency order.
    pub atom_bonds: Vec<Vec<usize>>,
    /// `RingInfo::atomRings()` / `bondRings()`.
    pub atom_rings: Vec<Vec<usize>>,
    pub bond_rings: Vec<Vec<usize>>,
    /// For each RDKit bond index, the chematic bond index.
    pub chematic_bond: Vec<usize>,
}

impl RdkitMolView {
    pub fn num_atoms(&self) -> usize {
        self.atoms.len()
    }

    pub fn num_bonds(&self) -> usize {
        self.bonds.len()
    }

    pub fn degree(&self, a: usize) -> usize {
        self.atom_bonds[a].len()
    }

    pub fn other_atom(&self, b: usize, a: usize) -> usize {
        let bond = &self.bonds[b];
        if bond.begin == a {
            bond.end
        } else {
            bond.begin
        }
    }

    /// `getBondBetweenAtoms`.
    pub fn bond_between(&self, a: usize, b: usize) -> Option<usize> {
        self.atom_bonds[a]
            .iter()
            .copied()
            .find(|&x| self.other_atom(x, a) == b)
    }

    /// Neighbours in adjacency order.
    pub fn neighbors(&self, a: usize) -> impl Iterator<Item = usize> + '_ {
        self.atom_bonds[a]
            .iter()
            .map(move |&b| self.other_atom(b, a))
    }

    pub fn num_atom_rings(&self, a: usize) -> usize {
        self.atom_rings.iter().filter(|r| r.contains(&a)).count()
    }

    pub fn num_bond_rings(&self, b: usize) -> usize {
        self.bond_rings.iter().filter(|r| r.contains(&b)).count()
    }

    pub fn is_atom_in_ring_of_size(&self, a: usize, size: usize) -> bool {
        self.atom_rings
            .iter()
            .any(|r| r.len() == size && r.contains(&a))
    }

    pub fn is_bond_in_ring_of_size(&self, b: usize, size: usize) -> bool {
        self.bond_rings
            .iter()
            .any(|r| r.len() == size && r.contains(&b))
    }

    /// `RingInfo::atomRingSizes`.
    pub fn atom_ring_sizes(&self, a: usize) -> Vec<usize> {
        self.atom_rings
            .iter()
            .filter(|r| r.contains(&a))
            .map(|r| r.len())
            .collect()
    }

    /// RDKit's connected components (`MolOps::getMolFrags(mol, mapping)`:
    /// fragments numbered in order of their lowest atom index), each as its
    /// sorted atom indices.
    pub fn fragments(&self) -> Vec<Vec<usize>> {
        let n = self.num_atoms();
        let mut comp = vec![usize::MAX; n];
        let mut frags: Vec<Vec<usize>> = Vec::new();
        for s in 0..n {
            if comp[s] != usize::MAX {
                continue;
            }
            let id = frags.len();
            comp[s] = id;
            let mut stack = vec![s];
            let mut members = vec![s];
            while let Some(a) = stack.pop() {
                for b in self.neighbors(a) {
                    if comp[b] == usize::MAX {
                        comp[b] = id;
                        stack.push(b);
                        members.push(b);
                    }
                }
            }
            members.sort_unstable();
            frags.push(members);
        }
        frags
    }

    /// The fragment `MolOps::getMolFrags(mol, sanitizeFrags=true)` returns
    /// for the sorted atom set `atoms` (one connected component): atoms and
    /// bonds keep their relative order, and ring perception is redone on the
    /// fragment as `sanitizeMol` does. `None` where RDKit's ring finder
    /// would fall back to its approximate algorithm.
    pub fn fragment(&self, atoms: &[usize]) -> Option<RdkitMolView> {
        let mut new_idx = vec![usize::MAX; self.num_atoms()];
        for (k, &a) in atoms.iter().enumerate() {
            new_idx[a] = k;
        }
        let mut new_bond = vec![usize::MAX; self.num_bonds()];
        let mut bonds = Vec::new();
        let mut chematic_bond = Vec::new();
        for (bi, b) in self.bonds.iter().enumerate() {
            if new_idx[b.begin] == usize::MAX || new_idx[b.end] == usize::MAX {
                continue;
            }
            new_bond[bi] = bonds.len();
            let mut nb = b.clone();
            nb.begin = new_idx[b.begin];
            nb.end = new_idx[b.end];
            nb.stereo_atoms = b.stereo_atoms.iter().map(|&s| new_idx[s]).collect();
            bonds.push(nb);
            chematic_bond.push(self.chematic_bond[bi]);
        }
        let atom_bonds: Vec<Vec<usize>> = atoms
            .iter()
            .map(|&a| self.atom_bonds[a].iter().map(|&b| new_bond[b]).collect())
            .collect();
        let ring_input: Vec<(usize, usize, bool)> = bonds
            .iter()
            .map(|b: &RdkitViewBond| (b.begin, b.end, b.bond_type != 17))
            .collect();
        // `getMolFrags(asMols=true)` recomputes ring information on each
        // fragment: the same sorted relevant cycles as the whole-molecule
        // view, so a fragment embeds exactly like the standalone molecule.
        let mut atom_rings =
            chematic_perception::relevant_cycles_from_graph(atoms.len(), &ring_input, 10_000)
                .ok()?;
        for ring in &mut atom_rings {
            normalize_embedding_ring(ring);
        }
        atom_rings
            .sort_by(|left, right| left.len().cmp(&right.len()).then_with(|| left.cmp(right)));
        let mut view = RdkitMolView {
            atoms: atoms.iter().map(|&a| self.atoms[a].clone()).collect(),
            bonds,
            atom_bonds,
            atom_rings: Vec::new(),
            bond_rings: Vec::new(),
            chematic_bond,
        };
        let bond_rings = atom_rings
            .iter()
            .map(|ring| {
                (0..ring.len())
                    .map(|k| {
                        view.bond_between(ring[k], ring[(k + 1) % ring.len()])
                            .expect("ring atoms are bonded")
                    })
                    .collect()
            })
            .collect();
        view.atom_rings = atom_rings;
        view.bond_rings = bond_rings;
        Some(view)
    }
}

/// RDKit `PeriodicTable::getRcovalent` for an atomic number.
///
/// Values outside the supported periodic-table range use the dummy-atom
/// radius, matching the bounded lookup used by [`RdkitMolView`].
pub fn rdkit_covalent_radius(atomic_num: u32) -> f64 {
    super::periodic::RCOV[(atomic_num as usize).min(118)]
}

fn embedding_ring_info(molecule: &super::mol::Mol) -> Result<EmbeddingRingInfo, RdkitSmilesError> {
    let ring_input: Vec<_> = molecule
        .bonds
        .iter()
        .map(|bond| {
            (
                bond.begin,
                bond.end,
                bond.bt != super::mol::BondType::Dative,
            )
        })
        .collect();
    let mut atom_rings =
        chematic_perception::relevant_cycles_from_graph(molecule.atoms.len(), &ring_input, 10_000)
            .map_err(|error| RdkitSmilesError::Unsupported(error.to_string()))?;
    for ring in &mut atom_rings {
        normalize_embedding_ring(ring);
    }
    // RDKit 2026.09.2 `RingInfo::atomRelevantCycles` sorts the cycles by
    // size, then lexicographically (`MolOps::details::ringComparer`).
    atom_rings.sort_by(|left, right| left.len().cmp(&right.len()).then_with(|| left.cmp(right)));
    let bond_rings = atom_rings
        .iter()
        .map(|ring| {
            (0..ring.len())
                .map(|index| {
                    molecule
                        .bond_between(ring[index], ring[(index + 1) % ring.len()])
                        .expect("relevant-cycle atoms are bonded")
                })
                .collect()
        })
        .collect();
    Ok((atom_rings, bond_rings))
}

/// RingDecomposerLib starts each returned cycle at its lowest atom index and
/// chooses the direction with the lower adjacent index first. ETKDG consumes
/// the cycle order when it appends flat-ring torsions, so preserving this
/// otherwise cosmetic ordering avoids input-order-dependent rounding changes
/// in the force-field minimizer.
fn normalize_embedding_ring(ring: &mut [usize]) {
    let Some((start, _)) = ring.iter().enumerate().min_by_key(|(_, atom)| *atom) else {
        return;
    };
    ring.rotate_left(start);
    if ring.len() > 2 && ring[1] > ring[ring.len() - 1] {
        ring[1..].reverse();
    }
}

/// Number of trailing hydrogen atoms appended by `add_hydrogens` (RDKit
/// `AddHs`): H atoms without a hydrogen count, bonded once.
fn added_h_start(mol: &Molecule) -> usize {
    let n = mol.atom_count();
    let mut h0 = n;
    while h0 > 0 {
        let a = mol.atom(AtomIdx((h0 - 1) as u32));
        if !a.wildcard
            && a.element == Element::H
            && a.hydrogen_count.is_none()
            && mol.degree(AtomIdx((h0 - 1) as u32)) == 1
        {
            h0 -= 1;
        } else {
            break;
        }
    }
    h0
}

/// The RDKit view of `mol`, which must be an explicit-hydrogen molecule
/// produced by `add_hydrogens` from a molecule read from SMILES (RDKit's
/// `AddHs(MolFromSmiles(s))`).
pub fn rdkit_mol_view(mol: &Molecule) -> Result<RdkitMolView, RdkitSmilesError> {
    let h0 = added_h_start(mol);
    // RDKit numbers the parsed molecule's bonds first (chain bonds, then
    // ring closures) and appends AddHs' hydrogen bonds in creation order.
    let added = |b: chematic_core::BondIdx| {
        let bond = mol.bond(b);
        bond.atom1.0 as usize >= h0 || bond.atom2.0 as usize >= h0
    };
    let mut order: Vec<chematic_core::BondIdx> = mol
        .rdkit_bond_order()
        .into_iter()
        .filter(|&b| !added(b))
        .collect();
    let mut hs: Vec<chematic_core::BondIdx> = (0..mol.bond_count() as u32)
        .map(chematic_core::BondIdx)
        .filter(|&b| added(b))
        .collect();
    hs.sort_unstable_by_key(|b| b.0);
    order.extend(hs);

    let mut m = super::parse::from_chematic_ordered(mol, &order)?;
    super::sanitize::sanitize_keeping_hs(&mut m)?;
    super::stereo::legacy_stereo_perception(&mut m, true, true);

    // RDKit 2026.09 switched its default ring backend to RingDecomposerLib.
    // Its ring families are the relevant cycles, not the legacy symmetrized
    // SSSR stored by the 2026.03-compatible sanitizer above. Keep this change
    // local to the embedding view so older SMILES/canonical contracts are not
    // silently redefined.
    let (atom_rings, bond_rings) = embedding_ring_info(&m)?;
    let atoms = (0..m.atoms.len())
        .map(|a| {
            let at = &m.atoms[a];
            let h_nbrs = m.nbrs(a).filter(|&o| m.atoms[o].anum == 1).count() as u32;
            RdkitViewAtom {
                atomic_num: at.anum,
                formal_charge: at.charge,
                is_aromatic: at.aromatic,
                // AddHs does not set the new atoms' hybridization.
                hybridization: if a >= h0 {
                    0
                } else {
                    match at.hybrid {
                        Hybridization::Unspecified => 0,
                        Hybridization::S => 1,
                        Hybridization::Sp => 2,
                        Hybridization::Sp2 => 3,
                        Hybridization::Sp3 => 4,
                        Hybridization::Sp3d => 5,
                        Hybridization::Sp3d2 => 6,
                        // RDKit's SP2D (square planar); no SMARTS `^n`
                        // in the embedding tables selects it.
                        Hybridization::Sp2d => 7,
                    }
                },
                chiral_tag: match at.chiral {
                    ChiralTag::Unspecified => 0,
                    ChiralTag::Cw => 1,
                    ChiralTag::Ccw => 2,
                    // RDKit's CHI_SQUAREPLANAR / TRIGONALBIPYRAMIDAL /
                    // OCTAHEDRAL; the embedder only constrains CW/CCW.
                    ChiralTag::SquarePlanar => 6,
                    ChiralTag::TrigonalBipyramidal => 7,
                    ChiralTag::Octahedral => 8,
                },
                total_num_hs_with_neighbors: m.total_num_hs(a) + h_nbrs,
                total_num_hs: m.total_num_hs(a),
                rvdw: super::periodic::RVDW[(at.anum as usize).min(118)],
            }
        })
        .collect();
    let bonds = m
        .bonds
        .iter()
        .map(|b| RdkitViewBond {
            begin: b.begin,
            end: b.end,
            bond_type: b.bt as u8,
            bond_type_as_double: b.bt.as_double(),
            is_aromatic: b.aromatic,
            is_conjugated: b.conjugated,
            stereo: match b.stereo {
                BondStereo::None => 0,
                BondStereo::Any => 1,
                BondStereo::Z => 2,
                BondStereo::E => 3,
            },
            stereo_atoms: b.stereo_atoms.clone(),
        })
        .collect();
    Ok(RdkitMolView {
        atoms,
        bonds,
        atom_bonds: m.atom_bonds.iter().map(|b| b.to_vec()).collect(),
        atom_rings,
        bond_rings,
        chematic_bond: order.iter().map(|b| b.0 as usize).collect(),
    })
}

/// Wedges retained after RDKit-style sanitization kekulizes a CXSMILES graph.
/// The model deliberately declines explicit-H and nonstandard bonds until
/// their atom-removal / cleanup index remapping is modeled here.
pub(crate) fn cx_wedges_after_kekulization(
    mol: &Molecule,
    wedges: &[(chematic_core::AtomIdx, chematic_core::BondIdx)],
) -> Option<Vec<chematic_core::BondIdx>> {
    use chematic_core::{BondOrder, Element};
    if mol.atoms().any(|(_, atom)| atom.element == Element::H)
        || mol.bonds().any(|(_, bond)| {
            !matches!(
                bond.order,
                BondOrder::Single
                    | BondOrder::Double
                    | BondOrder::Triple
                    | BondOrder::Aromatic
                    | BondOrder::Up
                    | BondOrder::Down
            )
        })
    {
        return None;
    }
    let order = mol.rdkit_bond_order();
    let mut graph = super::parse::from_chematic(mol).ok()?;
    let mut directions = vec![None; graph.bonds.len()];
    for &(atom, bond) in wedges {
        let index = order.iter().position(|&candidate| candidate == bond)?;
        directions[index] = Some(atom.0 as usize);
    }
    super::sanitize::clean_up(&mut graph).ok()?;
    super::sanitize::clean_up_organometallics(&mut graph).ok()?;
    graph.update_property_cache(true).ok()?;
    graph.find_rings().ok()?;
    super::kekulize::kekulize_cx_wedges(&mut graph, &mut directions).ok()?;
    Some(
        order
            .into_iter()
            .enumerate()
            .filter_map(|(i, bond)| directions[i].map(|_| bond))
            .collect(),
    )
}

/// MOL2 reader with RDKit 2026.09.3's formal-charge fallback: an attribute
/// section without any `AtomExpr` formal charge does not disable substructure
/// cleanup and charge guessing. Other behavior follows
/// [`super::rdkit_mol_from_mol2_block`]; this function does not claim full
/// 2026.09.3 parity.
pub fn rdkit_mol_from_mol2_block_with_charge_fallback(
    text: &str,
    sanitize: bool,
    remove_hs: bool,
    cleanup_substructures: bool,
) -> Result<super::RdkitMol2Molecule, RdkitSmilesError> {
    let (m, coords) = super::mol2_read::mol_from_mol2_block_with_charge_fallback(
        text,
        sanitize,
        remove_hs,
        cleanup_substructures,
        true,
    )?;
    let molecule = super::pdb_read::to_chematic(&m, sanitize)?;
    let smiles = if sanitize {
        // Stereochemistry is already assigned (`_StereochemDone`).
        super::write::mol_to_smiles_owned(m, &super::RdkitSmilesParams::default())?
    } else {
        String::new()
    };
    Ok(super::RdkitMol2Molecule {
        molecule,
        coords,
        smiles,
    })
}

#[cfg(test)]
mod tests {
    use super::normalize_embedding_ring;

    #[test]
    fn embedding_ring_order_matches_ring_decomposer_convention() {
        for (mut ring, expected) in [
            (vec![13, 12, 18, 17, 15, 14], vec![12, 13, 14, 15, 17, 18]),
            (vec![6, 21, 20, 9, 8, 7], vec![6, 7, 8, 9, 20, 21]),
        ] {
            normalize_embedding_ring(&mut ring);
            assert_eq!(ring, expected);
        }
    }
}
