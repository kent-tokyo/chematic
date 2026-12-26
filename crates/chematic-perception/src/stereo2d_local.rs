//! Local (CIP-independent) tetrahedral parity from wedge bonds and 2D coordinates.
//!
//! [`local_parity_from_wedges`] computes `Atom.chirality` plus a matching
//! `stereo_neighbor_order` directly from wedge/hash bonds and a 2D layout,
//! using only the neighbor order already present in `mol` (the order the
//! reader built the adjacency list in). It never consults CIP priority --
//! unlike [`crate::stereo2d::assign_stereo_from_2d`], which ranks substituents
//! by CIP to produce an R/S label. A CIP tie must not prevent a molecule from
//! having *some* known chirality: the wedge drawing itself is a complete,
//! CIP-independent statement of local parity, and CIP ranking is a separate,
//! strictly later, optional stage (mirroring how RDKit's own pipeline keeps
//! geometry-to-parity and parity-to-label as two independent stages).
//!
//! **Convention** (measured against RDKit's `CHI_TETRAHEDRAL_CW`/`CCW` tag on
//! frame-aligned fixtures -- i.e. fixtures where chematic's `mol.neighbors()`
//! order and RDKit's `GetNeighbors()` order are confirmed identical, not
//! derived by analogy to the CIP R/S convention):
//! - 4 explicit neighbors: viewing *from* the first neighbor (in `mol`'s
//!   adjacency order) toward the center, the remaining three go
//!   counterclockwise for [`Chirality::CounterClockwise`] (`@`), clockwise for
//!   [`Chirality::Clockwise`] (`@@`) -- `chematic_core::Chirality`'s own
//!   documented convention.
//! - 3 heavy neighbors + 1 implicit H: no synthetic 3D position is invented
//!   for the H, matching RDKit's own `atomChiralTypeFromBondDirPseudo3D`
//!   nNbrs==3 path, which computes purely from the 3 real bond vectors *from
//!   the center atom* (mathematically the same triple product as the 4-real
//!   case with the center itself, rather than a neighbor, as the pivot). The
//!   resulting `stereo_neighbor_order` places [`STEREO_H_SENTINEL`] *last*;
//!   the sign flips relative to the 4-explicit case because the pivot moved
//!   from "first neighbor" to "center" (an independently-calibrated, not
//!   assumed, relationship -- confirmed by an odd-permutation cross-check
//!   against RDKit's own root-atom SMILES output for the same fixture).
//!
//! This module never calls into `cip_priority` and never touches
//! `Atom.cip_code`. The MOL V2000/V3000 readers invoke the CTAB-specific
//! entry point, while MRV and CDXML use the generic public entry points after
//! constructing the graph and collecting 2D coordinates; format-specific
//! diagnostics and writer behavior remain the responsibility of those reader
//! crates.

use std::collections::VecDeque;

use chematic_core::{AtomIdx, BondOrder, Chirality, Element, Molecule, STEREO_H_SENTINEL};

use crate::stereo2d::{P3, signed_volume, wedge_z};

/// Tolerance below which a signed volume is treated as coplanar/degenerate.
const VOLUME_EPS: f64 = 1e-6;

/// Squared sine tolerance for the three-neighbor T-shaped convention. This
/// mirrors RDKit's pseudo-3D `tShapeTol`: two flat bonds that are effectively
/// collinear are not enough to form a volume with the drawn wedge, but CT
/// files in fused-ring collections routinely use that shorthand.
const T_SHAPE_SINE_SQ_EPS: f64 = 3.1e-4;

/// Why a candidate stereocenter's wedge/hash drawing was rejected by
/// [`apply_local_parity_from_wedges_with_diagnostics`] -- never emitted for an
/// atom with no wedge/hash bond at all (see [`ParityOutcome::NotRequested`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StereoRejectionReason {
    /// Two or more wedge/hash bonds at this center imply different local
    /// parity when each is considered in isolation.
    ContradictoryWedges,
    /// The center's or a neighbor's 2D coordinate is missing from `coords`.
    MissingCoordinate,
    /// The resulting signed volume is within [`VOLUME_EPS`] of zero
    /// (coplanar/degenerate drawing).
    DegenerateGeometry,
    /// The atom passed the degree-3-or-4 tetrahedral-candidate gate, but its
    /// coordination cannot represent the supported tetrahedral shapes
    /// (for example, a degree-3 center with neither an implicit hydrogen nor
    /// a supported stereogenic lone pair), or its bounded phosphine ligand
    /// comparison cannot complete. An atom
    /// outside that gate entirely (degree other than 3 or 4) is
    /// [`ParityOutcome::NotRequested`] instead, even when it carries its own
    /// wedge/hash bond -- see [`classify_local_parity`]'s doc comment.
    UnsupportedCoordination,
}

/// One rejected wedge/hash stereocenter, as returned by
/// [`apply_local_parity_from_wedges_with_diagnostics`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StereoDiagnostic {
    pub atom: AtomIdx,
    pub reason: StereoRejectionReason,
}

/// Per-atom classification underlying both the silent
/// ([`local_parity_from_wedges`]) and diagnosed
/// ([`apply_local_parity_from_wedges_with_diagnostics`]) entry points.
enum ParityOutcome {
    /// `center` has no incident `BondOrder::Up`/`Down` bond -- nothing was
    /// drawn, so there is nothing to accept or reject.
    NotRequested,
    Assigned(Chirality, Vec<u32>),
    Rejected(StereoRejectionReason),
}

/// True when `center` owns at least one wedge/hash bond.
///
/// In CTAB notation the wedge is directional: it assigns stereochemistry to
/// bond atom 1 (the wedge point), not its atom-2 endpoint. Treating an
/// incoming wedge as a second center's descriptor can manufacture a tag in a
/// fused system, or make the two centers invert one another.
fn has_wedge_or_hash(mol: &Molecule, center: AtomIdx, ctab_atom1_only: bool) -> bool {
    mol.neighbors(center).any(|(_, bidx)| {
        let bond = mol.bond(bidx);
        matches!(bond.order, BondOrder::Up | BondOrder::Down)
            && (!ctab_atom1_only || bond.atom1 == center)
    })
}

/// Whether two neighbours of `center` are end atoms that cannot be told
/// apart: same element, isotope, charge, hydrogen count and bond.
fn has_identical_end_atoms(mol: &Molecule, center: AtomIdx) -> bool {
    let mut seen: smallvec::SmallVec<[_; 4]> = smallvec::SmallVec::new();
    for (nb, bond) in mol.neighbors(center) {
        let atom = mol.atom(nb);
        if mol.degree(nb) != 1 || atom.wildcard || atom.atom_map.is_some() {
            continue;
        }
        let order = match mol.bond(bond).order {
            BondOrder::Up | BondOrder::Down => BondOrder::Single,
            other => other,
        };
        let key = (
            atom.element,
            atom.isotope,
            atom.charge,
            chematic_core::implicit_hcount(mol, nb),
            order,
        );
        if seen.contains(&key) {
            return true;
        }
        seen.push(key);
    }
    false
}

/// Classify `center`'s local parity. See [`ParityOutcome`] for the three
/// possible outcomes, and [`local_parity_from_wedges`]'s doc comment for the
/// exact conditions each one covers.
///
/// A wedge/hash bond has two endpoints, but only one of them is ever a
/// plausible tetrahedral-stereocenter *candidate* -- the other is just the
/// substituent the wedge points at (e.g. a terminal, degree-1 halogen).
/// `NotRequested` therefore requires *both* an incident wedge/hash bond *and*
/// a neighbor count of 3 or 4 (mirroring RDKit's own
/// `atomChiralTypeFromBondDirPseudo3D` entry gate, `nNbrs < 3 || nNbrs > 4`) --
/// otherwise a plain substituent atom that merely touches someone else's
/// wedge bond would spuriously get its own `UnsupportedCoordination`
/// diagnostic.
fn classify_local_parity(
    mol: &Molecule,
    coords: &[(f64, f64)],
    center: AtomIdx,
    ctab_atom1_only: bool,
) -> ParityOutcome {
    classify_local_parity_with(mol, coords, center, ctab_atom1_only, false)
}

fn classify_local_parity_with(
    mol: &Molecule,
    coords: &[(f64, f64)],
    center: AtomIdx,
    ctab_atom1_only: bool,
    lone_pair_centres: bool,
) -> ParityOutcome {
    if !(3..=4).contains(&mol.degree(center)) || !has_wedge_or_hash(mol, center, ctab_atom1_only) {
        return ParityOutcome::NotRequested;
    }
    let nbs: smallvec::SmallVec<[AtomIdx; 4]> = mol.neighbors(center).map(|(nb, _)| nb).collect();
    let geometry = || {
        if ctab_atom1_only {
            reject_overlapping_flat_bonds(mol, coords, center)
        } else {
            Ok(())
        }
    };

    let result = match nbs.len() {
        4 => geometry().and_then(|()| tetrahedral_4(mol, coords, center, &nbs, ctab_atom1_only)),
        3 if chematic_core::implicit_hcount(mol, center) == 1 => geometry()
            .and_then(|()| tetrahedral_3_implicit_h(mol, coords, center, &nbs, ctab_atom1_only)),
        // Pyramidal S/Se uses its lone pair as the fourth stereochemical
        // position. RDKit accepts both [S+](R)([O-])R (valence 3) and
        // S(=O)(R)R (valence 4) when a wedge defines the centre.
        3 if is_stereogenic_chalcogen_lone_pair(mol, center) => geometry()
            .and_then(|()| tetrahedral_3_implicit_h(mol, coords, center, &nbs, ctab_atom1_only)),
        // Neutral trivalent phosphines can retain a pyramidal lone-pair
        // configuration when the three substituents are distinguishable.
        3 if is_stereogenic_phosphine_lone_pair(mol, center, &nbs) => geometry()
            .and_then(|()| tetrahedral_3_implicit_h(mol, coords, center, &nbs, ctab_atom1_only)),
        // A three-membered ring or a three-path bridgehead prevents rapid
        // inversion of a pyramidal tertiary N. Ordinary tertiary amines do
        // not acquire a stable stereo tag from a wedge.
        3 if is_ring_constrained_n_lone_pair(mol, center, &nbs) => geometry()
            .and_then(|()| tetrahedral_3_implicit_h(mol, coords, center, &nbs, ctab_atom1_only)),
        // A three-coordinate centre with a lone pair in place of the
        // implicit H (a bridgehead `[N@@]`): the same three-bond parity.
        3 if lone_pair_centres && chematic_core::implicit_hcount(mol, center) == 0 => geometry()
            .and_then(|()| tetrahedral_3_implicit_h(mol, coords, center, &nbs, ctab_atom1_only)),
        _ => Err(StereoRejectionReason::UnsupportedCoordination),
    };

    match result {
        // Two identical end atoms (an isopropyl CH) leave nothing to configure.
        Ok(_) if has_identical_end_atoms(mol, center) => ParityOutcome::NotRequested,
        Ok((chirality, mut order)) => {
            // RDKit treats the lone pair of pyramidal S/Se as the first
            // virtual neighbor. The shared three-bond geometry routine puts
            // its implicit-H sentinel last. Rotating the order aligns wedge
            // selection. The CTAB reader stores the same three-neighbor
            // order that the SMILES parser records for a chalcogen lone pair.
            if nbs.len() == 3 && is_stereogenic_chalcogen_lone_pair(mol, center) {
                order.rotate_right(1);
                if ctab_atom1_only {
                    order.remove(0);
                }
            }
            if ctab_atom1_only
                && nbs.len() == 3
                && matches!(mol.atom(center).element, Element::P | Element::AS)
                && chematic_core::implicit_hcount(mol, center) == 0
            {
                order.pop(); // CTAB geometry supplied a virtual lone-pair sentinel.
            }
            ParityOutcome::Assigned(chirality, order)
        }
        Err(reason) => ParityOutcome::Rejected(reason),
    }
}

fn is_stereogenic_phosphine_lone_pair(
    mol: &Molecule,
    center: AtomIdx,
    neighbors: &[AtomIdx],
) -> bool {
    let atom = mol.atom(center);
    if !(matches!(
        atom.element,
        chematic_core::Element::P | chematic_core::Element::AS
    ) && atom.charge == 0
        && !atom.aromatic
        && neighbors.len() == 3
        && chematic_core::implicit_hcount(mol, center) == 0
        && mol.neighbors(center).all(|(_, bond)| {
            !mol.bond_stereo_is_unspecified(bond)
                && matches!(
                    mol.bond(bond).order,
                    BondOrder::Single | BondOrder::Up | BondOrder::Down
                )
        }))
    {
        return false;
    }
    // Wedges encode stereo, not bond multiplicity. Normalize them before
    // comparing ligands so a wedge alone cannot make identical arms distinct.
    let mut topology = mol.clone();
    let directional: Vec<_> = topology
        .bonds()
        .filter(|(_, bond)| matches!(bond.order, BondOrder::Up | BondOrder::Down))
        .map(|(idx, _)| idx)
        .collect();
    for idx in directional {
        topology.set_bond_order(idx, BondOrder::Single);
    }
    crate::stereo_validation::bounded_substituent_signatures_distinct(
        &topology, center, neighbors, 32_768,
    )
    .unwrap_or(false)
}

fn is_stereogenic_chalcogen_lone_pair(mol: &Molecule, center: AtomIdx) -> bool {
    let atom = mol.atom(center);
    if !matches!(atom.element, Element::S | Element::SE)
        || chematic_core::implicit_hcount(mol, center) != 0
    {
        return false;
    }
    let valence: u8 = mol
        .neighbors(center)
        .map(|(_, bond)| mol.bond(bond).order.order_int())
        .sum();
    (atom.charge == 1 && valence == 3)
        || (atom.charge == 0
            && valence == 4
            && mol.neighbors(center).any(|(neighbor, bond)| {
                let element = mol.atom(neighbor).element;
                // Sulfoxides, then sulfilimines and ylides. A C or N double
                // bond inside a ring is part of a conjugated
                // (thiopyrylium-like) system, which is planar.
                mol.bond(bond).order == BondOrder::Double
                    && (element == Element::O
                        || matches!(element, Element::N | Element::C)
                            && !crate::sssr::ring_bond_flags(mol)[bond.0 as usize])
            }))
}

fn is_ring_constrained_n_lone_pair(mol: &Molecule, center: AtomIdx, nbs: &[AtomIdx]) -> bool {
    let atom = mol.atom(center);
    if atom.element != Element::N
        || atom.charge != 0
        || atom.aromatic
        || chematic_core::implicit_hcount(mol, center) != 0
        || mol.neighbors(center).any(|(_, bond_idx)| {
            !matches!(
                mol.bond(bond_idx).order,
                BondOrder::Single | BondOrder::Up | BondOrder::Down
            )
        })
    {
        return false;
    }

    // In an aziridine, two of the three neighbors are directly bonded.
    if nbs.iter().enumerate().any(|(i, &a)| {
        nbs[i + 1..]
            .iter()
            .any(|&b| mol.neighbors(a).any(|(neighbor, _)| neighbor == b))
    }) {
        return true;
    }

    // A three-path bridgehead has all three neighbors in one connected
    // component even after removing the N center.
    let mut seen = vec![false; mol.atom_count()];
    let mut queue = VecDeque::from([nbs[0]]);
    seen[nbs[0].0 as usize] = true;
    while let Some(atom) = queue.pop_front() {
        for (neighbor, _) in mol.neighbors(atom) {
            let index = neighbor.0 as usize;
            if neighbor != center && !seen[index] {
                seen[index] = true;
                queue.push_back(neighbor);
            }
        }
    }
    nbs.iter().all(|nb| seen[nb.0 as usize])
}

/// A CTAB wedge cannot resolve two flat neighbors pointing in nearly the
/// same direction. Compare unit directions, not endpoint distance, so bond
/// length and drawing scale do not change this decision. RDKit's pseudo-3D
/// overlap check uses a squared unit-vector distance below 1e-3.
fn reject_overlapping_flat_bonds(
    mol: &Molecule,
    coords: &[(f64, f64)],
    center: AtomIdx,
) -> Result<(), StereoRejectionReason> {
    let &(cx, cy) = coords
        .get(center.0 as usize)
        .ok_or(StereoRejectionReason::MissingCoordinate)?;
    let mut flat: smallvec::SmallVec<[(f64, f64); 4]> = smallvec::SmallVec::new();
    for (neighbor, bond_idx) in mol.neighbors(center) {
        let bond = mol.bond(bond_idx);
        if bond.atom1 == center && matches!(bond.order, BondOrder::Up | BondOrder::Down) {
            continue;
        }
        let &(x, y) = coords
            .get(neighbor.0 as usize)
            .ok_or(StereoRejectionReason::MissingCoordinate)?;
        let (dx, dy) = (x - cx, y - cy);
        let length = dx.hypot(dy);
        if length <= VOLUME_EPS {
            return Err(StereoRejectionReason::DegenerateGeometry);
        }
        let direction = (dx / length, dy / length);
        if flat.iter().any(|&(x, y)| {
            let (dx, dy) = (direction.0 - x, direction.1 - y);
            dx * dx + dy * dy < 1e-3
        }) {
            return Err(StereoRejectionReason::DegenerateGeometry);
        }
        flat.push(direction);
    }
    Ok(())
}

/// Compute local tetrahedral parity for `center` from wedge bonds and 2D
/// coordinates, without any CIP ranking.
///
/// Returns `(chirality, stereo_neighbor_order)` on success, using the
/// neighbor order already recorded in `mol` (see module docs for the exact
/// sign convention). Returns `None` when:
/// - `center` doesn't have exactly 4 explicit neighbors, or exactly 3
///   explicit neighbors with `implicit_hcount(mol, center) == 1` (any other
///   neighbor count, or a 3-neighbor atom whose "missing" valence isn't a
///   single implicit H, isn't a tetrahedral stereocenter this function
///   handles);
/// - any required neighbor's or the center's 2D coordinate is missing;
/// - two or more wedge/hash bonds originate from `center` and imply
///   *different* local parity when each is considered in isolation (all
///   other wedges zeroed) -- a single consistent parity across every wedge
///   is valid notation (e.g. one substituent wedged forward, another hashed
///   back), but disagreement means the drawing itself doesn't describe one
///   tetrahedron. Measured against RDKit, not assumed: see
///   `docs/rfcs/stereo2d_local_parity_calibration.md`;
/// - the resulting signed volume is (near-)zero, i.e. the drawing is
///   coplanar/degenerate -- including the case where no bond is wedged at all.
pub fn local_parity_from_wedges(
    mol: &Molecule,
    coords: &[(f64, f64)],
    center: AtomIdx,
) -> Option<(Chirality, Vec<u32>)> {
    match classify_local_parity(mol, coords, center, false) {
        ParityOutcome::Assigned(chirality, order) => Some((chirality, order)),
        ParityOutcome::NotRequested | ParityOutcome::Rejected(_) => None,
    }
}

/// [`local_parity_from_wedges`], also reading a three-coordinate centre
/// without hydrogens (lone pair in the implicit-H position, as SMILES and
/// RDKit treat a bridgehead `[N@@]`). Used by the stereo depiction to check
/// a wedge it draws for such a centre; the MOL reader keeps its own gate.
pub fn local_parity_from_wedges_with_lone_pair(
    mol: &Molecule,
    coords: &[(f64, f64)],
    center: AtomIdx,
) -> Option<(Chirality, Vec<u32>)> {
    match classify_local_parity_with(mol, coords, center, false, true) {
        ParityOutcome::Assigned(chirality, order) => Some((chirality, order)),
        ParityOutcome::NotRequested | ParityOutcome::Rejected(_) => None,
    }
}

fn point_for(
    coords: &[(f64, f64)],
    mol: &Molecule,
    center: AtomIdx,
    nb: AtomIdx,
    ctab_atom1_only: bool,
) -> Option<P3> {
    let (x, y) = coords.get(nb.0 as usize).copied()?;
    let incoming_ctab_wedge = ctab_atom1_only
        && mol
            .neighbors(center)
            .any(|(neighbor, bond_idx)| neighbor == nb && mol.bond(bond_idx).atom1 != center);
    Some(P3 {
        x,
        y,
        z: if incoming_ctab_wedge {
            0.0
        } else {
            wedge_z(mol, center, nb)
        },
    })
}

/// `Some(true)`/`Some(false)` for a clearly negative/non-negative volume;
/// `None` when it's within [`VOLUME_EPS`] of zero, i.e. no reliable sign at
/// all. Used by the isolated-wedge consistency checks below so a degenerate
/// isolated volume can't be miscoded as "non-negative" and spuriously agree
/// with a real one.
fn volume_sign(volume: f64) -> Option<bool> {
    if volume.abs() < VOLUME_EPS {
        None
    } else {
        Some(volume < 0.0)
    }
}

/// When two or more of `pts` (indices `0..pts.len()`) carry a nonzero wedge
/// z, each must independently imply the same, unambiguous local parity --
/// computed by zeroing every *other* wedged point's z and checking the sign
/// of `signed_volume(pts[1], pts[2], pts[3], pts[0])` -- before the combined
/// (all-real-z-at-once) volume is trusted as a single tetrahedron. A single
/// wedge (or none) trivially agrees with itself. Any isolated volume that's
/// itself degenerate (near-zero) counts as disagreement, not as a
/// non-negative match -- otherwise a degenerate wedge could spuriously
/// "agree" with a real one.
///
/// Measured against RDKit, not assumed (see
/// `docs/rfcs/stereo2d_local_parity_calibration.md`): RDKit either explicitly
/// refuses a tag ("conflicting stereochemistry") or silently falls back to
/// a dual-volume heuristic whose result doesn't reliably match its own tag
/// once two wedges disagree in isolation -- neither is safe to reproduce, so
/// this rejects rather than guesses. Whenever the isolated parities *do*
/// agree, the combined volume's sign matched RDKit's clean (unwarned) tag on
/// every measured fixture.
fn wedges_agree_4(pts: &[P3]) -> bool {
    let wedged: Vec<usize> = (0..4).filter(|&i| pts[i].z != 0.0).collect();
    if wedged.len() <= 1 {
        return true;
    }
    let isolated_sign = |i: usize| -> Option<bool> {
        let iso: Vec<P3> = (0..4)
            .map(|j| {
                if j == i {
                    pts[j]
                } else {
                    P3 { z: 0.0, ..pts[j] }
                }
            })
            .collect();
        volume_sign(signed_volume(iso[1], iso[2], iso[3], iso[0]))
    };
    let Some(first) = isolated_sign(wedged[0]) else {
        return false;
    };
    wedged[1..].iter().all(|&i| isolated_sign(i) == Some(first))
}

/// Same consistency check as [`wedges_agree_4`], but for the 3-heavy case
/// where the pivot is `center_pt` (never one of `pts`) rather than `pts[0]`.
fn wedges_agree_3(pts: &[P3], center_pt: P3) -> bool {
    let wedged: Vec<usize> = (0..3).filter(|&i| pts[i].z != 0.0).collect();
    if wedged.len() <= 1 {
        return true;
    }
    let isolated_sign = |i: usize| -> Option<bool> {
        let iso: Vec<P3> = (0..3)
            .map(|j| {
                if j == i {
                    pts[j]
                } else {
                    P3 { z: 0.0, ..pts[j] }
                }
            })
            .collect();
        volume_sign(signed_volume(iso[0], iso[1], iso[2], center_pt))
    };
    let Some(first) = isolated_sign(wedged[0]) else {
        return false;
    };
    wedged[1..].iter().all(|&i| isolated_sign(i) == Some(first))
}

fn tetrahedral_4(
    mol: &Molecule,
    coords: &[(f64, f64)],
    center: AtomIdx,
    nbs: &[AtomIdx],
    ctab_atom1_only: bool,
) -> Result<(Chirality, Vec<u32>), StereoRejectionReason> {
    let pts: Vec<P3> = nbs
        .iter()
        .map(|&nb| point_for(coords, mol, center, nb, ctab_atom1_only))
        .collect::<Option<_>>()
        .ok_or(StereoRejectionReason::MissingCoordinate)?;

    if !wedges_agree_4(&pts) {
        return Err(StereoRejectionReason::ContradictoryWedges);
    }

    // With one wedge/hash, the parity is the wedge's sign and the angular
    // order of the three flat bonds around the centre. The triangle of their
    // end points has that orientation only when they are equally long: two
    // flat bonds a few degrees apart with different lengths turn it over
    // (artemisinin's peroxide-bridge carbon in RDKit's layout, 12 ChEMBL
    // rows, #734). Unit bond directions keep the angular order.
    let mut pts = pts;
    if pts.iter().filter(|p| p.z != 0.0).count() == 1
        && let Some(&(cx, cy)) = coords.get(center.0 as usize)
    {
        for p in &mut pts {
            let (dx, dy) = (p.x - cx, p.y - cy);
            let len = dx.hypot(dy);
            if len > VOLUME_EPS {
                p.x = cx + dx / len;
                p.y = cy + dy / len;
            }
        }
    }

    // Apex = first-listed neighbor; viewed = the other three, in order.
    let vol = signed_volume(pts[1], pts[2], pts[3], pts[0]);
    if vol.abs() < VOLUME_EPS {
        return Err(StereoRejectionReason::DegenerateGeometry);
    }
    let chirality = if vol < 0.0 {
        Chirality::CounterClockwise
    } else {
        Chirality::Clockwise
    };
    let order = nbs.iter().map(|a| a.0).collect();
    Ok((chirality, order))
}

fn tetrahedral_3_implicit_h(
    mol: &Molecule,
    coords: &[(f64, f64)],
    center: AtomIdx,
    nbs: &[AtomIdx],
    ctab_atom1_only: bool,
) -> Result<(Chirality, Vec<u32>), StereoRejectionReason> {
    let pts: Vec<P3> = nbs
        .iter()
        .map(|&nb| point_for(coords, mol, center, nb, ctab_atom1_only))
        .collect::<Option<_>>()
        .ok_or(StereoRejectionReason::MissingCoordinate)?;
    let (cx, cy) = coords
        .get(center.0 as usize)
        .copied()
        .ok_or(StereoRejectionReason::MissingCoordinate)?;
    let center_pt = P3 {
        x: cx,
        y: cy,
        z: 0.0,
    };

    if !wedges_agree_3(&pts, center_pt) {
        return Err(StereoRejectionReason::ContradictoryWedges);
    }

    // No synthetic position for the implicit H: the triple product of the
    // three real bond vectors from `center` normally carries full parity.
    //
    // A narrow exception is needed for the common CT-file T-shaped shorthand:
    // one wedge/hash plus two *flat*, effectively collinear bonds. It does
    // not have a nonzero geometric volume as drawn, yet it explicitly encodes
    // the two flat bonds as lying behind the wedge (the convention RDKit uses
    // for this fused-ring representation). Apply that rule only when there is
    // exactly one wedge/hash; contradictory or multi-wedge drawings retain
    // the fail-closed path above.
    let mut adjusted = pts.clone();
    let wedged: Vec<usize> = adjusted
        .iter()
        .enumerate()
        .filter_map(|(index, point)| (point.z != 0.0).then_some(index))
        .collect();
    if wedged.len() == 1 {
        let wedge = wedged[0];
        let flat: Vec<usize> = (0..adjusted.len())
            .filter(|&index| index != wedge)
            .collect();
        let first = adjusted[flat[0]];
        let second = adjusted[flat[1]];
        let first_dx = first.x - center_pt.x;
        let first_dy = first.y - center_pt.y;
        let second_dx = second.x - center_pt.x;
        let second_dy = second.y - center_pt.y;
        let first_len_sq = first_dx.mul_add(first_dx, first_dy * first_dy);
        let second_len_sq = second_dx.mul_add(second_dx, second_dy * second_dy);
        let cross = first_dx.mul_add(second_dy, -(first_dy * second_dx));
        if first_len_sq > VOLUME_EPS
            && second_len_sq > VOLUME_EPS
            && cross * cross <= T_SHAPE_SINE_SQ_EPS * first_len_sq * second_len_sq
        {
            // The CT-file T convention requires the flat bonds to point in
            // opposite directions. Near-overlapping bonds have no reliable
            // angular order; reflecting the drawing can otherwise reverse a
            // guessed configuration while leaving the topology unchanged.
            let dot = first_dx.mul_add(second_dx, first_dy * second_dy);
            if dot >= 0.0 {
                return Err(StereoRejectionReason::DegenerateGeometry);
            }
            let opposite_z = -adjusted[wedge].z;
            adjusted[flat[0]].z = opposite_z;
            adjusted[flat[1]].z = opposite_z;
        }
    }

    let vol = signed_volume(adjusted[0], adjusted[1], adjusted[2], center_pt);
    if vol.abs() < VOLUME_EPS {
        return Err(StereoRejectionReason::DegenerateGeometry);
    }
    let chirality = if vol < 0.0 {
        Chirality::Clockwise
    } else {
        Chirality::CounterClockwise
    };
    let mut order: Vec<u32> = nbs.iter().map(|a| a.0).collect();
    // The fourth position is the implicit hydrogen; a centre without one
    // (a sulfoxide's sulfur, a phosphine) has a lone pair there instead.
    // Its three-entry order puts the lone pair second, and moving it from
    // last to second, `[a, b, c, lp]` -> `[a, lp, b, c]`, is an even
    // permutation, so the three neighbours keep their order. The CTAB
    // readers convert the four-entry form themselves.
    let atom = mol.atom(center);
    let has_h = chematic_core::implicit_hcount(mol, center) > 0
        || atom.hydrogen_count.is_some_and(|h| h > 0);
    if has_h || ctab_atom1_only || atom.element == chematic_core::Element::C {
        order.push(STEREO_H_SENTINEL);
    }
    Ok((chirality, order))
}

/// Whether `center` only sits at the wide end of wedges, one of which starts
/// at another stereocentre. The wedge states that centre and says nothing
/// about `center`. A wedge drawn backwards, from an atom that is no centre,
/// still states `center`.
fn only_wide_end_of_a_centre(mol: &Molecule, coords: &[(f64, f64)], center: AtomIdx) -> bool {
    let mut narrow_ends: smallvec::SmallVec<[AtomIdx; 2]> = smallvec::SmallVec::new();
    for (other, bidx) in mol.neighbors(center) {
        let bond = mol.bond(bidx);
        if matches!(bond.order, BondOrder::Up | BondOrder::Down) {
            if bond.atom1 == center {
                return false;
            }
            narrow_ends.push(other);
        }
    }
    narrow_ends.into_iter().any(|other| {
        let nbs: smallvec::SmallVec<[AtomIdx; 4]> =
            mol.neighbors(other).map(|(nb, _)| nb).collect();
        matches!(
            classify_local_parity(mol, coords, other, false),
            ParityOutcome::Assigned(..)
        ) && crate::stereo_validation::substituent_signatures_distinct(mol, other, &nbs)
    })
}

/// Apply [`local_parity_from_wedges`] to every eligible atom in `mol`,
/// writing `Atom.chirality` and `stereo_neighbor_order` in-place.
///
/// Does not touch `Atom.cip_code`. MRV and CDXML readers call this generic
/// pathway after their format-specific graph and coordinate parsing; MOL
/// V2000/V3000 use the CTAB-specific variant below.
///
/// An atom at the wide end of a wedge gets no parity when the narrow end is
/// itself a stereocentre.
pub fn apply_local_parity_from_wedges(mol: &mut Molecule, coords: &[(f64, f64)]) {
    let atom_indices: Vec<AtomIdx> = mol.atoms().map(|(idx, _)| idx).collect();
    for idx in atom_indices {
        if only_wide_end_of_a_centre(mol, coords, idx) {
            continue;
        }
        if let Some((chirality, order)) = local_parity_from_wedges(mol, coords, idx) {
            mol.set_chirality(idx, chirality);
            mol.set_stereo_neighbor_order(idx, order);
        }
    }
}

/// Same as [`apply_local_parity_from_wedges`], but also returns a
/// [`StereoDiagnostic`] for every atom whose wedge/hash drawing was rejected
/// (contradictory, missing coordinates, degenerate geometry, or an
/// unsupported neighbor shape). An atom with no wedge/hash bond at all never
/// produces a diagnostic -- there is nothing to reject when nothing was
/// drawn. Atoms outside the degree-3-or-4 tetrahedral-candidate gate are
/// [`ParityOutcome::NotRequested`] too, even when incident to a wedge/hash
/// bond -- e.g. a 5-coordinate wedge-bearing center, or a plain terminal
/// substituent that merely touches someone else's wedge.
pub fn apply_local_parity_from_wedges_with_diagnostics(
    mol: &mut Molecule,
    coords: &[(f64, f64)],
) -> Vec<StereoDiagnostic> {
    let atom_indices: Vec<AtomIdx> = mol.atoms().map(|(idx, _)| idx).collect();
    let mut diagnostics = Vec::new();
    for idx in atom_indices {
        if only_wide_end_of_a_centre(mol, coords, idx) {
            continue;
        }
        match classify_local_parity(mol, coords, idx, false) {
            ParityOutcome::Assigned(chirality, order) => {
                mol.set_chirality(idx, chirality);
                mol.set_stereo_neighbor_order(idx, order);
            }
            ParityOutcome::Rejected(reason) => {
                diagnostics.push(StereoDiagnostic { atom: idx, reason });
            }
            ParityOutcome::NotRequested => {}
        }
    }
    diagnostics
}

/// CTAB-specific variant of [`apply_local_parity_from_wedges_with_diagnostics`].
///
/// MOL V2000/V3000 wedge/hash fields are directional: only bond atom 1 owns
/// the stereo marker. Other diagram formats can intentionally represent
/// non-directional wedge glyphs, so they must keep using the generic entry
/// point above rather than inheriting this CTAB rule.
pub fn apply_ctab_local_parity_from_wedges_with_diagnostics(
    mol: &mut Molecule,
    coords: &[(f64, f64)],
) -> Vec<StereoDiagnostic> {
    let atom_indices: Vec<AtomIdx> = mol.atoms().map(|(idx, _)| idx).collect();
    let mut diagnostics = Vec::new();
    for idx in atom_indices {
        match classify_local_parity(mol, coords, idx, true) {
            ParityOutcome::Assigned(chirality, order) => {
                mol.set_chirality(idx, chirality);
                mol.set_stereo_neighbor_order(idx, order);
            }
            ParityOutcome::Rejected(reason) => {
                diagnostics.push(StereoDiagnostic { atom: idx, reason })
            }
            ParityOutcome::NotRequested => {}
        }
    }
    diagnostics
}

#[cfg(test)]
#[path = "stereo2d_phosphine_tests.rs"]
mod phosphine_tests;

#[cfg(test)]
#[path = "stereo2d_local_tests.rs"]
mod tests;
