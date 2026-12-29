use std::collections::HashMap;
use std::os::raw::c_char;

use chematic_chem::tetrahedral_stereo_neighbors;
use chematic_core::{
    AtomIdx, BondOrder, Chirality, CipCode, Molecule, STEREO_H_SENTINEL, apply_kekule, kekulize,
};

use super::ffi::{InchiAtom, InchiStereo0D, MAXVAL};

/// Error from molecule-to-InChI-input conversion.
#[derive(Debug)]
#[non_exhaustive]
pub enum ConvertError {
    /// Aromatic bonds could not be Kekulized.
    KekulizationFailed(String),
}

/// True if `mol` contains a tetrahedral stereocentre with 2 or more H-like
/// substituents (the bracket-H sentinel, or an explicit graph H/D/T atom).
///
/// [`mol_to_inchi_atoms`] once dropped such centres. It now passes graph
/// hydrogens as atoms, as RDKit does, and keeps them (`[2H][C@]([3H])(F)Cl`),
/// but identity verification has not been revalidated on them, so
/// callers that need a verified identity comparison
/// (`crate::dedup::IdentityPolicy`) must check this FIRST and fail closed,
/// never trust the string just because generation "succeeded".
///
/// Deliberately structural, not a SMILES allowlist: any atom where
/// [`tetrahedral_stereo_neighbors`] recognizes a genuine stereocentre (which,
/// for two identically-untagged hydrogens, it already wouldn't -- CIP rule 2
/// only distinguishes them when their isotopes actually differ) AND 2+ of
/// its 4 ranked substituents are H-like is flagged, regardless of which
/// SMILES produced it.
pub(crate) fn has_unrepresentable_multi_h_stereocenter(mol: &Molecule) -> bool {
    mol.atoms().any(|(aidx, _)| {
        let Some((_, sorted_nbrs)) = tetrahedral_stereo_neighbors(mol, aidx) else {
            return false;
        };
        let h_like_count = sorted_nbrs
            .iter()
            .filter(|&&nb| nb.0 == u32::MAX || mol.atom(nb).element.atomic_number() == 1)
            .count();
        h_like_count >= 2
    })
}

/// True if `mol` contains an atom whose SMILES explicitly specified
/// tetrahedral chirality (`@`/`@@`) but the legacy CIP-based neighbor
/// ranking this crate's native conversion depends on
/// (`chematic_chem::tetrahedral_stereo_neighbors`) could not resolve a rank
/// for it -- i.e. a genuine tie/failure in that ranking, not an atom that
/// was never claimed to be a stereocentre in the first place.
///
/// This is the confirmed root cause of a real false `VerifiedDuplicate`
/// found via live corpus verification (two real diastereomers, differing
/// at exactly the two ring atoms where this predicate fires, that
/// `standard_inchi` collapsed to one string with `?` -- undefined parity --
/// at both positions, identically for both inputs). Diagnosed directly
/// (not assumed): for the affected molecule, `atom.chirality` was correctly
/// parsed as `Clockwise`/`CounterClockwise` for all 4 specified centres, but
/// `tetrahedral_stereo_neighbors` returned `None` for exactly the 2 that
/// produced `?` in the output -- confirming the failure is in CIP
/// substituent ranking, not a downstream Stereo0D-index bug (that would be
/// [`has_unrepresentable_multi_h_stereocenter`]'s territory) nor a
/// chirality-parsing loss.
///
/// Deliberately narrower than "any molecule with 2+ ring stereocentres": it
/// targets exactly the failure mode above (specified stereo the legacy
/// engine could not rank), not a broad heuristic that would also flag
/// ordinary, correctly-resolved multi-stereocentre molecules.
///
/// Matches `CounterClockwise`/`Clockwise` explicitly rather than
/// `!= Chirality::None` -- this predicate is specifically about
/// *tetrahedral* stereo the legacy CIP ranking failed to resolve, so it must
/// not silently widen its net if a future non-tetrahedral `Chirality`
/// variant (e.g. an eventual axial/allenic chirality) is added.
pub(crate) fn has_unresolved_specified_tetrahedral_stereo(mol: &Molecule) -> bool {
    !unresolved_specified_tetrahedral_stereo_atoms(mol).is_empty()
}

/// Same predicate as [`has_unresolved_specified_tetrahedral_stereo`], but
/// returns the actual atom indices instead of a bare bool.
///
/// Added for issue #161: `crate::dedup`'s accurate-CIP preflight needs to
/// know exactly *which* centres the legacy engine failed to rank (to re-check
/// each one individually via `CipMode::Accurate`), not just whether any
/// exist. Ascending order (same order as [`Molecule::atoms`]).
pub(crate) fn unresolved_specified_tetrahedral_stereo_atoms(mol: &Molecule) -> Vec<AtomIdx> {
    mol.atoms()
        .filter(|(idx, atom)| {
            matches!(
                atom.chirality,
                Chirality::CounterClockwise | Chirality::Clockwise
            ) && tetrahedral_stereo_neighbors(mol, *idx).is_none()
        })
        .map(|(idx, _)| idx)
        .collect()
}

/// InChI 0D parity of a tetrahedral centre from its SMILES neighbour order:
/// looking from the first written neighbour, `@` lists the other three
/// anticlockwise, which is an odd ("o", 1) parity over that neighbour array
/// and `@@` an even ("e", 2) one. `None` when the atom has no tetrahedral
/// tag or no recorded four-neighbour order (a lone-pair centre, a molecule
/// not read from SMILES).
fn smiles_order_parity(mol: &Molecule, aidx: AtomIdx) -> Option<(i8, [AtomIdx; 4])> {
    let mut parity = match mol.atom(aidx).chirality {
        Chirality::CounterClockwise => 1i8,
        Chirality::Clockwise => 2i8,
        _ => return None,
    };
    let mut order = mol.stereo_neighbor_order(aidx)?.to_vec();
    if order.len() == 3 && !order.contains(&chematic_core::STEREO_H_SENTINEL) {
        // A lone pair (`C[S@](=O)c1ccccc1`) counts as the second neighbour,
        // also when the centre is written first (`[S@](=O)(C)c1ccccc1`), as
        // RDKit reads it. InChI takes the centre itself in its place.
        order.insert(1, aidx.0);
        // RDKit reads such a centre with one ring-closure digit
        // (`C[S@+]1CC[C@H]1C`) with the opposite tag.
        if mol.has_smiles_lone_pair_parity(aidx) && mol.smiles_ring_closure_count(aidx) == 1 {
            parity = 3 - parity;
        }
    } else if order.len() != 4 {
        return None;
    }
    // With a second, isotopic hydrogen (`C[C@H]([2H])O`) the implicit one
    // also becomes the centre, leaving one hydrogen atom to pass.
    let explicit_h = order.iter().any(|&n| {
        n < chematic_core::STEREO_VACANT_SENTINEL
            && mol.atom(AtomIdx(n)).element == chematic_core::Element::H
    });
    // A recorded lone pair (N, P, S, As, Se) is also represented by the
    // center itself in InChI. Unlike a bracket hydrogen it must not create
    // an extra atom.
    let lone_pair = matches!(
        mol.atom(aidx).element.atomic_number(),
        7 | 15 | 16 | 33 | 34
    ) && mol.degree(aidx) == 3
        && mol.implicit_hydrogen_count(aidx) == 0;
    if explicit_h || lone_pair {
        for n in &mut order {
            if *n == chematic_core::STEREO_H_SENTINEL {
                *n = aidx.0;
            }
        }
    }
    // The recorded order must still be this atom's neighbour set.
    let neighbours: Vec<u32> = mol.neighbors(aidx).map(|(n, _)| n.0).collect();
    let real: Vec<u32> = order
        .iter()
        .copied()
        .filter(|&n| n != chematic_core::STEREO_H_SENTINEL && n != aidx.0)
        .collect();
    if real.len() != neighbours.len() || real.iter().any(|n| !neighbours.contains(n)) {
        return None;
    }
    let mut arr = [AtomIdx(0); 4];
    for (slot, &n) in arr.iter_mut().zip(&order) {
        *slot = AtomIdx(n);
    }
    Some((parity, arr))
}

/// RDKit's `rCleanUp` before `MolToInchi`: a perchlorate RDKit's sanitizer
/// wrote charge-separated (`[O-][Cl+3]([O-])([O-])O`) goes back to
/// `O=Cl(=O)(=O)O` (or `O=Cl(=O)(=O)[O-]`), which the InChI library treats
/// as one mobile-H group. `None` when there is nothing to change.
pub(super) fn rdkit_reverse_cleanup(mol: &Molecule) -> Option<Molecule> {
    let mut out: Option<Molecule> = None;
    for (cl, atom) in mol.atoms() {
        if atom.element.atomic_number() != 17 || atom.charge != 3 {
            continue;
        }
        let oxygens: Vec<(AtomIdx, chematic_core::BondIdx)> = mol
            .neighbors(cl)
            .filter(|&(o, b)| {
                mol.atom(o).element.atomic_number() == 8 && mol.bond(b).order == BondOrder::Single
            })
            .collect();
        let charged = oxygens
            .iter()
            .filter(|&&(o, _)| mol.atom(o).charge == -1)
            .count();
        let neutral = oxygens
            .iter()
            .filter(|&&(o, _)| mol.atom(o).charge == 0)
            .count();
        if oxygens.len() != 4 || charged < 3 || charged + neutral != 4 {
            continue;
        }
        let m = out.get_or_insert_with(|| mol.clone());
        // With four O-, RDKit leaves the first one single and charged.
        let mut keep_one = neutral == 0;
        for &(o, b) in &oxygens {
            if mol.atom(o).charge != -1 {
                continue;
            }
            if keep_one {
                keep_one = false;
                continue;
            }
            m.set_bond_order(b, BondOrder::Double);
            m.set_charge(o, 0);
        }
        m.set_charge(cl, 0);
    }
    out
}

/// Apply RDKit's halogen-oxo sanitization on a private copy before its
/// InChI-specific reverse cleanup. The input molecule is not modified.
pub(super) fn rdkit_halogen_oxo_cleanup(mol: &Molecule) -> Option<Molecule> {
    let mut out: Option<Molecule> = None;
    for (idx, atom) in mol.atoms() {
        if !matches!(atom.element.atomic_number(), 17 | 35 | 53) || atom.charge != 0 {
            continue;
        }
        let neighbors: Vec<_> = mol.neighbors(idx).collect();
        if !neighbors
            .iter()
            .all(|&(other, _)| mol.atom(other).element.atomic_number() == 8)
        {
            continue;
        }
        let valence = neighbors.iter().try_fold(
            i32::from(atom.hydrogen_count.unwrap_or(0)),
            |sum, &(_, bond)| {
                let order = match mol.bond(bond).order {
                    BondOrder::Single | BondOrder::Up | BondOrder::Down => 1,
                    BondOrder::Double => 2,
                    BondOrder::Triple => 3,
                    _ => return None,
                };
                Some(sum + order)
            },
        );
        if !matches!(valence, Some(3 | 5 | 7)) {
            continue;
        }
        let double_bonds: Vec<_> = neighbors
            .into_iter()
            .filter(|&(_, bond)| mol.bond(bond).order == BondOrder::Double)
            .collect();
        if double_bonds.is_empty() {
            continue;
        }
        let m = out.get_or_insert_with(|| mol.clone());
        for &(oxygen, bond) in &double_bonds {
            m.set_bond_order(bond, BondOrder::Single);
            m.set_charge(oxygen, -1);
        }
        m.set_charge(idx, double_bonds.len() as i8);
    }
    out
}

/// InChI Stereo0D describes an allene as X-A=C=B-Y, with one reference
/// ligand at each end. The SMILES frame stores both ordered ligands at each
/// end. Exchanging the two ligands on one end reverses the parity.
pub(super) fn allene_stereo(mol: &Molecule, center: AtomIdx) -> Option<([AtomIdx; 4], i8)> {
    let [a, x, other_x, b, y, other_y]: [u32; 6] =
        mol.stereo_neighbor_order(center)?.try_into().ok()?;
    let terminal = |end, first, second| {
        let end = AtomIdx(end);
        if mol.bond_between(center, end)?.1.order != BondOrder::Double {
            return None;
        }
        let reference = |atom| {
            let atom = AtomIdx(atom);
            mol.bond_between(end, atom).map(|_| atom)
        };
        // Prefer a heavy reference ligand when possible. An isotopic H can
        // still serve as the reference when its partner is implicit H.
        if let Some(first) = reference(first)
            && mol.atom(first).element.atomic_number() != 1
        {
            return Some((end, first, false));
        }
        if let Some(second) = reference(second) {
            return Some((end, second, true));
        }
        reference(first).map(|first| (end, first, false))
    };
    if a == b || x == other_x || y == other_y || a == STEREO_H_SENTINEL || b == STEREO_H_SENTINEL {
        return None;
    }
    let (a, x, swap_x) = terminal(a, x, other_x)?;
    let (b, y, swap_y) = terminal(b, y, other_y)?;
    // For the first ligand at each end, @AL1 maps to even: their
    // projection, viewed down the axis, runs clockwise from X to Y.
    let even = (mol.atom(center).chirality == Chirality::CounterClockwise) ^ swap_x ^ swap_y;
    Some(([x, a, b, y], if even { 2 } else { 1 }))
}

/// Phase 1: every graph atom in order, and its 0-based InChI index.
fn inchi_atom_order(mol: &Molecule) -> (Vec<AtomIdx>, HashMap<AtomIdx, i16>) {
    let mut heavy_order: Vec<AtomIdx> = Vec::new();
    let mut inchi_idx: HashMap<AtomIdx, i16> = HashMap::new();

    // Every graph atom is an InChI atom, hydrogens included: RDKit passes
    // the hydrogens its SMILES reader keeps (`[2H]`, `[3H]`, a lone `[H]`)
    // as atoms, and the InChI library both folds them into the hydrogen
    // layer and uses them as stereo neighbours (`[2H]/C=C/[2H]`,
    // `[2H][C@]([3H])(F)Cl`).
    for (aidx, _) in mol.atoms() {
        let idx = heavy_order.len() as i16;
        inchi_idx.insert(aidx, idx);
        heavy_order.push(aidx);
    }
    (heavy_order, inchi_idx)
}

/// `(center, parity, neighbors)` of each tetrahedral centre.
type TetrahedralCentres = Vec<(AtomIdx, i8, [AtomIdx; 4])>;

/// Phase 2: gather stereo info & find centres that need explicit H.
/// tetrahedral_stereo_neighbors returns CIP code + 4 neighbors sorted by
/// DECREASING CIP priority. AtomIdx(u32::MAX) is the virtual-H sentinel
/// (bracket-H, e.g. `[C@H]`); a real graph H atom (e.g. `[C@](Br)(Cl)(F)[H]`
/// or an isotope thereof) shows up here as its own real AtomIdx instead,
/// since chematic-chem's stereo_neighbors reads it straight out of the
/// molecule graph. Either way, H is never in `heavy_order`/`inchi_idx`
/// (Phase 1 deliberately excludes it), so neither can be referenced by
/// Stereo0D without a manufactured stand-in atom (Phase 4).
///
/// stereo_data: (center_aidx, CipCode, [p4, p3, p2, p1])
/// stereo_h: (center_aidx, InChI index of the manufactured H atom, its source)
fn tetrahedral_centres(
    mol: &Molecule,
    heavy_order: &[AtomIdx],
    legacy_tags: Option<&[bool]>,
) -> (TetrahedralCentres, Vec<(AtomIdx, i16)>) {
    let mut stereo_data: Vec<(AtomIdx, i8, [AtomIdx; 4])> = Vec::new();
    let mut stereo_h: Vec<(AtomIdx, i16)> = Vec::new(); // ordered by heavy_order

    for &aidx in heavy_order {
        if legacy_tags.is_some_and(|tags| !tags[aidx.0 as usize]) {
            continue;
        }
        // The parity comes from the SMILES itself wherever the parser kept the
        // neighbour order: `@`/`@@` over the written neighbours, as RDKit
        // passes it. Retained ring and cage centres need not have CIP labels:
        // cis/trans bridgeheads, for example, can still define relative stereo.
        // Without a stored order, use R/S over CIP-ranked neighbours.
        let Some((parity, sorted_nbrs)) = smiles_order_parity(mol, aidx).or_else(|| {
            tetrahedral_stereo_neighbors(mol, aidx)
                .map(|(code, nbrs)| (if code == CipCode::R { 2i8 } else { 1i8 }, nbrs))
        }) else {
            continue;
        };
        // A bracket hydrogen (`[C@H]`, the sentinel) is no graph atom, so it
        // gets a manufactured InChI atom; a graph hydrogen is already one.
        if sorted_nbrs.iter().any(|nb| nb.0 == u32::MAX) {
            // Index = number of graph atoms + number of H atoms added so far.
            let h_idx = (heavy_order.len() + stereo_h.len()) as i16;
            stereo_h.push((aidx, h_idx));
        }
        stereo_data.push((aidx, parity, sorted_nbrs));
    }
    (stereo_data, stereo_h)
}

/// Phase 3: the InchiAtom of one graph atom.
fn graph_atom(
    mol: &Molecule,
    aidx: AtomIdx,
    inchi_idx: &HashMap<AtomIdx, i16>,
    h_idx_for: &HashMap<AtomIdx, i16>,
) -> InchiAtom {
    let atom = mol.atom(aidx);
    let mut ca = InchiAtom::default();

    for (i, b) in atom.element.symbol().bytes().enumerate().take(5) {
        ca.elname[i] = b as c_char;
    }

    // Half-adjacency bonds (only list j when j < self).
    let self_ni = inchi_idx[&aidx];
    let mut nb = 0i16;
    for (neigh_idx, bond_idx) in mol.neighbors(aidx) {
        let ni = inchi_idx[&neigh_idx];
        if ni >= self_ni || nb as usize >= MAXVAL {
            continue;
        }
        ca.neighbor[nb as usize] = ni;
        ca.bond_type[nb as usize] = match mol.bond(bond_idx).order {
            BondOrder::Single | BondOrder::Up | BondOrder::Down | BondOrder::Dative => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Aromatic => 4,
            _ => 1,
        };
        nb += 1;
    }
    ca.num_bonds = nb;

    // Graph hydrogens are atoms of their own; only implicit ones (never
    // isotopic) are counted here, as RDKit counts them.
    let implicit_h = mol.implicit_hydrogen_count(aidx);
    // A dative donor's lone pair takes none of its valence, but the library
    // sees a single bond and would add one hydrogen too few: give the count.
    let donates = mol.neighbors(aidx).any(|(_, b)| {
        let bond = mol.bond(b);
        bond.order == BondOrder::Dative && bond.atom1 == aidx
    });
    let plain = if !donates && rdkit_library_adds_hydrogens(mol, aidx, implicit_h) {
        -1
    } else {
        implicit_h as i8
    };
    // A bracket hydrogen passed as a stereo atom is not counted twice.
    ca.num_iso_h = [
        plain - i8::from(plain > 0 && h_idx_for.contains_key(&aidx)),
        0,
        0,
        0,
    ];

    // As in RDKit, mass number zero denotes an unspecified isotope.
    if let Some(mass) = atom.isotope.filter(|&mass| mass != 0) {
        ca.isotopic_mass = rdkit_isotopic_mass(atom.element, mass);
    }
    ca.charge = atom.charge;
    ca
}

/// An explicit H atom bonded to `center_inchi`. H has the higher index, so it
/// lists the bond (half-adjacency).
fn manufactured_hydrogen(center_inchi: i16) -> InchiAtom {
    let mut h_atom = InchiAtom::default();
    h_atom.elname[0] = b'H' as c_char;
    h_atom.num_bonds = 1;
    h_atom.neighbor[0] = center_inchi;
    h_atom.bond_type[0] = 1;
    h_atom
}

/// Phase 5: build Stereo0D descriptors (tetrahedral).
///
/// CIP R (CW from lowest priority = neighbor[3]) → EVEN (2)
/// CIP S (CCW from lowest priority) → ODD (1)
fn centre_stereo(
    mol: &Molecule,
    heavy_order: &[AtomIdx],
    inchi_idx: &HashMap<AtomIdx, i16>,
    h_idx_for: &HashMap<AtomIdx, i16>,
    stereo_data: &[(AtomIdx, i8, [AtomIdx; 4])],
) -> Vec<InchiStereo0D> {
    let mut stereo: Vec<InchiStereo0D> = Vec::new();

    for (center_aidx, parity, sorted_nbrs) in stereo_data {
        let center_ni = inchi_idx[center_aidx];
        // The bracket-H sentinel routes through its manufactured atom from
        // Phase 4; every graph atom has its own index.
        let arr = sorted_nbrs.map(|nb| {
            if nb.0 == u32::MAX {
                h_idx_for[center_aidx]
            } else {
                inchi_idx[&nb]
            }
        });
        stereo.push(InchiStereo0D {
            neighbor: arr,
            central_atom: center_ni,
            stereo_type: 2,
            parity: *parity,
        });
    }

    for &center in heavy_order {
        if mol.is_allene_stereo(center)
            && let Some((neighbors, parity)) = allene_stereo(mol, center)
        {
            stereo.push(InchiStereo0D {
                neighbor: neighbors.map(|neighbor| inchi_idx[&neighbor]),
                central_atom: inchi_idx[&center],
                stereo_type: 3, // INCHI_StereoType_Allene
                parity,
            });
        }
    }
    stereo
}

/// Phase 6: build Stereo0D descriptors (E/Z double bond).
///
/// For each double bond, look for Up/Down stereo bonds on non-H substituents.
/// Same direction (both up or both down) → Z (zusammen) → ODD (1).
/// Opposite directions → E (entgegen) → EVEN (2).
/// central_atom = -1 (NO_ATOM), stereo_type = 1 (DoubleBond).
///
/// is_up(alkene_end, sub) mirrors substituent_is_up in chematic-chem/cip.rs:
///   Up bond: atom1 == alkene_end → true
///   Down bond: atom1 == sub → true (i.e. atom1 != alkene_end)
///
/// A ring bond adjacent to an exocyclic double bond (e.g. a mancude ring
/// flanking an imine) can carry its real `/`/`\` direction in
/// `Molecule::bond_direction`'s side channel while the bond's own `order`
/// is Aromatic pre-kekulization, or Single/Double post-kekulization
/// (`apply_kekule` preserves the stash verbatim on the same bond index --
/// it only ever updates `order`, never resolves the stash into it). Read
/// that stash first so this doesn't depend on which of the two ring
/// bonds happened to carry the literal marker. (No CIP-priority ranking
/// is needed here, unlike chematic-chem's own E/Z label: InChI's Stereo0D
/// format encodes the parity relative to whichever specific substituent
/// is fed in, so any one determinate substituent per end is sufficient
/// -- see `inchi_api.h`'s 0D stereo notes.)
fn double_bond_stereo(
    mol: &Molecule,
    inchi_idx: &HashMap<AtomIdx, i16>,
    stereo: &mut Vec<InchiStereo0D>,
) {
    let find_stereo_sub = |alkene_end: AtomIdx, other: AtomIdx| -> Option<(i16, bool)> {
        for (nb, bond_idx) in mol.neighbors(alkene_end) {
            if nb == other {
                continue;
            }
            let nb_bond = mol.bond(bond_idx);
            let effective_order = mol.bond_direction(bond_idx).unwrap_or(nb_bond.order);
            let is_up = match effective_order {
                BondOrder::Up => Some(nb_bond.atom1 == alkene_end),
                BondOrder::Down => Some(nb_bond.atom1 == nb),
                _ => None,
            };
            if let Some(up) = is_up {
                return Some((inchi_idx[&nb], up));
            }
        }
        None
    };

    for (_, bond) in mol.bonds() {
        if bond.order != BondOrder::Double {
            continue;
        }
        let a = bond.atom1;
        let b = bond.atom2;
        let (a_ni, b_ni) = (inchi_idx[&a], inchi_idx[&b]);

        let Some((x_ni, x_up)) = find_stereo_sub(a, b) else {
            continue;
        };
        let Some((y_ni, y_up)) = find_stereo_sub(b, a) else {
            continue;
        };

        let parity: i8 = if x_up == y_up { 1 } else { 2 };

        stereo.push(InchiStereo0D {
            neighbor: [x_ni, a_ni, b_ni, y_ni],
            central_atom: -1,
            stereo_type: 1,
            parity,
        });
    }
}

/// Convert a `Molecule` into the atom + stereo lists required by the IUPAC InChI C API.
///
/// Aromatic bonds are Kekulized first. Tetrahedral stereo is derived from CIP R/S codes:
/// neighbors are sorted by decreasing CIP priority, then CIP R → EVEN parity, S → ODD.
/// Chiral centres with bracket-H (e.g. `[C@H]`) get an explicit H atom appended to the
/// atom list so the Stereo0D neighbor array can reference it by index.
pub fn mol_to_inchi_atoms(
    mol: &Molecule,
) -> Result<(Vec<InchiAtom>, Vec<InchiStereo0D>), ConvertError> {
    // RDKit's SMILES sanitization removes non-stereogenic tetrahedral tags
    // before MolToInchi. Preserve the declared tags when its model cannot
    // represent the input or cannot retain the original atom indices.
    let legacy_tags = mol
        .atoms()
        .any(|(_, atom)| atom.chirality.is_tetrahedral())
        .then(|| chematic_smiles::rdkit_legacy_stereo(mol))
        .and_then(Result::ok)
        .map(|stereo| stereo.atom_tagged);
    // Kekulize aromatic bonds.
    let kekulized_mol;
    let mol = if mol.bonds().any(|(_, b)| b.order == BondOrder::Aromatic) {
        match kekulize(mol) {
            Ok(kekule) => {
                kekulized_mol = apply_kekule(mol, &kekule);
                &kekulized_mol
            }
            Err(e) => return Err(ConvertError::KekulizationFailed(e.to_string())),
        }
    } else {
        mol
    };

    let (heavy_order, inchi_idx) = inchi_atom_order(mol);
    let (stereo_data, stereo_h) = tetrahedral_centres(mol, &heavy_order, legacy_tags.as_deref());
    let h_idx_for: HashMap<AtomIdx, i16> = stereo_h.iter().copied().collect();

    // Phase 3: graph atoms.
    let mut c_atoms: Vec<InchiAtom> = Vec::with_capacity(heavy_order.len() + stereo_h.len());
    for &aidx in &heavy_order {
        c_atoms.push(graph_atom(mol, aidx, &inchi_idx, &h_idx_for));
    }

    // Phase 4: add explicit H atoms in the same order as stereo_h.
    // Iterate in stereo_h order (which matches heavy_order) to guarantee indices.
    for &(center_aidx, h_inchi_idx) in &stereo_h {
        debug_assert_eq!(h_inchi_idx as usize, c_atoms.len());
        c_atoms.push(manufactured_hydrogen(inchi_idx[&center_aidx]));
    }

    let mut stereo = centre_stereo(mol, &heavy_order, &inchi_idx, &h_idx_for, &stereo_data);
    double_bond_stereo(mol, &inchi_idx, &mut stereo);

    Ok((c_atoms, stereo))
}

/// Whether RDKit's `MolToInchi` lets the InChI library add this atom's
/// hydrogens (`num_iso_H[0] = -1`): C, N, O and the halogens without
/// unpaired electrons. Other atoms, and radicals, get their hydrogen count.
fn rdkit_library_adds_hydrogens(mol: &Molecule, aidx: AtomIdx, implicit_h: u8) -> bool {
    let atom = mol.atom(aidx);
    let n_outer = match atom.element.atomic_number() {
        6 => 4,
        7 => 5,
        8 => 6,
        9 | 17 | 35 | 53 => 7,
        _ => return false,
    };
    // RDKit's `assignRadicals`, after Kekulization (the bond orders here
    // are already Kekulé).
    let bonds: i32 = mol
        .neighbors(aidx)
        .map(|(_, b)| match mol.bond(b).order {
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Dative | BondOrder::Zero => 0,
            _ => 1,
        })
        .sum();
    let total_valence = bonds + i32::from(implicit_h);
    let charge = i32::from(atom.charge);
    let mut radicals = 8 - n_outer - total_valence + charge;
    if radicals < 0 {
        // RDKit's higher valences: Cl and Br 7, I 3, 5 and 7. An atom past
        // every valence is one RDKit refuses; keep its count as given.
        let valences: &[i32] = match atom.element.atomic_number() {
            17 | 35 => &[1, 7],
            53 => &[1, 3, 5, 7],
            _ => &[],
        };
        match valences
            .iter()
            .map(|v| v - total_valence + charge)
            .find(|&r| r >= 0)
        {
            Some(r) => radicals = r,
            None => return false,
        }
    }
    let radicals = match n_outer - total_valence - charge {
        r if r >= 0 => radicals.min(r),
        _ => radicals,
    };
    radicals == 0
}

/// The InChI library's `ISOTOPIC_SHIFT_FLAG` (`inchi_api.h`).
const ISOTOPIC_SHIFT_FLAG: i32 = 10_000;

/// `isotopic_mass` for a heavy atom with mass number `mass`, as RDKit's
/// `MolToInchi` passes it: the shift from the rounded average atomic weight
/// plus `ISOTOPIC_SHIFT_FLAG`. The library prints shifts within 100 as they
/// are and wraps larger ones into a byte (`[200C]` is `-63`), so the written
/// InChI matches RDKit's for every mass number.
fn rdkit_isotopic_mass(element: chematic_core::Element, mass: u16) -> i16 {
    let reference =
        (chematic_core::atomic_weight::rdkit_average_atomic_weight(element) + 0.5).floor() as i32;
    (ISOTOPIC_SHIFT_FLAG + i32::from(mass) - reference) as i16
}

#[cfg(test)]
mod tests {
    use super::mol_to_inchi_atoms;
    use chematic_smiles::parse;

    #[test]
    fn halogen_oxo_cleanup_is_limited_to_neutral_oxygen_only_centres() {
        assert!(super::rdkit_halogen_oxo_cleanup(&parse("OCl=O").unwrap()).is_some());
        for smiles in ["OCl", "[Cl+](=O)O", "Cl(=O)C", "O[Cl](O)O"] {
            let mol = parse(smiles).unwrap();
            assert!(super::rdkit_halogen_oxo_cleanup(&mol).is_none(), "{smiles}");
        }
    }

    fn element(atom: &super::InchiAtom) -> char {
        atom.elname[0] as u8 as char
    }

    /// A graph hydrogen is an InChI atom in its own place, as RDKit passes
    /// it, and the stereo descriptor names it directly.
    #[test]
    fn graph_hydrogen_is_its_own_atom_and_stereo_neighbour() {
        let mol = parse("[C@](Br)(Cl)(F)[H]").unwrap();
        let (atoms, stereo) = mol_to_inchi_atoms(&mol).unwrap();
        assert_eq!(atoms.len(), 5, "C, Br, Cl, F and H; nothing manufactured");
        assert_eq!(element(&atoms[4]), 'H');
        assert_eq!(atoms[4].num_bonds, 1);
        assert_eq!(stereo.len(), 1);
        assert_eq!(stereo[0].neighbor, [1, 2, 3, 4]);
    }

    /// A deuterium keeps its isotope on its own atom (RDKit's shift
    /// convention) and is not counted on the carbon as well.
    #[test]
    fn deuterium_carries_its_isotope_on_its_own_atom() {
        let mol = parse("[C@](Br)(Cl)(F)[2H]").unwrap();
        let (atoms, _) = mol_to_inchi_atoms(&mol).unwrap();
        assert_eq!(atoms.len(), 5);
        assert_eq!(atoms[0].isotopic_mass, 0);
        assert_eq!(atoms[0].num_iso_h, [-1, 0, 0, 0]);
        assert_eq!(element(&atoms[4]), 'H');
        assert_eq!(atoms[4].isotopic_mass, 10_001);
    }

    /// Methane-d4: four deuterium atoms around a carbon the library fills.
    #[test]
    fn methane_d4_passes_four_deuterium_atoms() {
        let mol = parse("[2H]C([2H])([2H])[2H]").unwrap();
        let (atoms, stereo) = mol_to_inchi_atoms(&mol).unwrap();
        assert_eq!(atoms.len(), 5);
        assert!(stereo.is_empty());
        assert_eq!(atoms[1].num_iso_h, [-1, 0, 0, 0]);
        assert!(
            atoms
                .iter()
                .filter(|a| element(a) == 'H')
                .all(|a| a.isotopic_mass == 10_001)
        );
    }

    /// D and T on one centre: both are atoms, so the descriptor names two
    /// distinct indices and the configuration is kept
    /// (RDKit 2026.09.3: `.../i1TD/t1-/m0/s1`).
    #[test]
    fn deuterium_and_tritium_on_one_centre_keep_stereo() {
        let mol = parse("[C@](Br)(F)([2H])[3H]").unwrap();
        let (atoms, stereo) = mol_to_inchi_atoms(&mol).unwrap();
        assert_eq!(atoms.len(), 5);
        assert_eq!(stereo.len(), 1);
        let mut nbrs = stereo[0].neighbor.to_vec();
        nbrs.sort_unstable();
        nbrs.dedup();
        assert_eq!(nbrs, vec![1, 2, 3, 4]);
    }

    /// Bracket-H plus a deuterium: the implicit H is passed as the centre
    /// itself (InChI's convention for three neighbours), the D is its own
    /// atom (RDKit 2026.09.3: `InChI=1S/CH2BrF/c2-1-3/h1H2/i1D/t1-/m1/s1`).
    #[test]
    fn bracket_h_plus_explicit_isotope_h_keeps_stereo() {
        let mol = parse("[C@H](Br)([2H])F").unwrap();
        let (atoms, stereo) = mol_to_inchi_atoms(&mol).unwrap();
        assert_eq!(atoms.len(), 4, "C, Br, D and F");
        assert_eq!(stereo.len(), 1);
        assert!(stereo[0].neighbor.contains(&stereo[0].central_atom));
        assert_eq!(atoms[0].num_iso_h, [-1, 0, 0, 0]);
    }

    /// A bracket-H stereocentre still gets one manufactured hydrogen, and a
    /// carbon the library does not fill does not count it twice.
    #[test]
    fn bracket_h_gets_one_manufactured_atom() {
        let mol = parse("C[C@H](N)O").unwrap();
        let (atoms, stereo) = mol_to_inchi_atoms(&mol).unwrap();
        assert_eq!(atoms.len(), 5);
        assert_eq!(element(&atoms[4]), 'H');
        assert_eq!(stereo.len(), 1);
        assert!(stereo[0].neighbor.contains(&4));
    }

    /// A chlorine(+3) with only two O- is no perchlorate, and a cation past
    /// chlorine's octet keeps its radical, so the library adds no hydrogens.
    #[test]
    fn cleanup_and_radical_edge_cases() {
        let acid = parse("[O-][Cl+3]([O-])(O)O").unwrap();
        assert!(super::rdkit_reverse_cleanup(&acid).is_none());
        let cation = parse("F[Cl+](F)(F)(F)(F)(F)F").unwrap();
        let centre = chematic_core::AtomIdx(1);
        assert!(!super::rdkit_library_adds_hydrogens(&cation, centre, 0));
    }

    /// E/Z on a deuterium-substituted double bond names the deuterium
    /// atoms (RDKit 2026.09.3: `InChI=1S/C2H4/c1-2/h1-2H2/i1D,2D/b2-1+`).
    #[test]
    fn deuterium_double_bond_keeps_its_configuration() {
        let mol = parse("[2H]/C=C/[2H]").unwrap();
        let (_, stereo) = mol_to_inchi_atoms(&mol).unwrap();
        assert_eq!(stereo.len(), 1);
        assert_eq!(stereo[0].stereo_type, 1);
        assert_eq!(stereo[0].neighbor, [0, 1, 2, 3]);
        assert_eq!(stereo[0].parity, 2);
    }
}
