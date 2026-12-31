//! CIP-independent E/Z (double-bond cis/trans) *direction* from 2D or 3D
//! coordinates -- the double-bond counterpart to [`crate::stereo2d_local`]'s
//! tetrahedral parity stage.
//!
//! [`apply_ez_directions_from_2d`] computes writer-consumable SMILES `/`/`\`
//! direction for the substituent bonds flanking a stereogenic double bond,
//! straight from 2D geometry and topology -- mirroring RDKit's
//! `MolOps::detectBondStereochemistry`/`setDoubleBondNeighborDirections`
//! (see `docs/rfcs/stereo2d_reader_integration_rfc.md`'s RDKit source audit).
//! [`crate::stereo2d::assign_ez_from_2d`] already computes a CIP E/Z
//! *label* (`Atom.cip_code`) from the same kind of input, but a label is not
//! a direction: nothing in `chematic_smiles::write`/`canonical_smiles` reads
//! `cip_code`. This module produces the missing Stage-1-equivalent value a
//! SMILES writer can actually consume, and -- like the tetrahedral stage --
//! never reads `Atom.cip_code` and is never gated on the legacy CIP-label
//! engine succeeding.
//!
//! **Never mutates `BondOrder::Up`/`Down` on a bond's own `order` field.**
//! That field is the MOL/SDF reader's raw wedge/hash depiction (tetrahedral
//! stereocenter notation perceived by [`crate::stereo2d_local`] into
//! `Atom.chirality`) and must never be repurposed for E/Z. Every direction
//! this module writes goes through [`chematic_core::Molecule::set_bond_direction`]
//! -- the same side channel already used to stash an aromatic-bond-adjacent
//! E/Z direction, generalized here to a plain `Single`-order bond too -- a
//! strictly separate storage slot from `order`. A wedge/hash bond is used
//! as an E/Z carrier only when the alkene end has no plain substituent
//! bond; its direction then sits in `bond_direction`, which every E/Z
//! reader prefers over the literal order.
//!
//! ## Shared carriers
//!
//! Only the relative direction of a double bond's two carriers encodes its
//! geometry, so both may be flipped together. Double bonds whose carriers
//! interact -- two claiming one bond, or an alkene end whose two
//! substituents both end up marked (its own carrier and a neighbouring
//! double bond's) -- are reconciled by a two-colouring of those
//! constraints, as RDKit does for conjugated polyenes. Only a set of
//! constraints with no consistent colouring rejects its double bonds with
//! [`EzDirectionRejectionReason::CarrierConflict`]. Double bonds in rings
//! of fewer than eight atoms are not candidates.
//!
//! ## Aromatic (Kekulé) ring bonds are never candidates
//!
//! A MOL/SDF reader does not run aromaticity perception by default (per
//! `CLAUDE.md`: "Kekulé input requires explicit `apply_aromaticity`"), so a
//! benzene ring read from a Kekulized MOL file arrives as plain alternating
//! `Single`/`Double` bonds with `atom.aromatic == false` throughout --
//! structurally indistinguishable, to a naive per-bond check, from a real
//! open-chain conjugated diene. Found empirically (not anticipated in the
//! original fixture set): a broad-corpus run surfaced spurious
//! `CarrierConflict` cascades and, worse, wrongly-signed directions on
//! genuine adjacent alkenes, traced to this module attempting to assign E/Z
//! to Kekulé ring bonds that have no cis/trans isomerism at all (a ring's
//! geometry is fixed; RDKit's own pipeline never reaches this case because
//! its `sanitizeMol` step re-types these bonds as `AROMATIC` *before*
//! `detectBondStereochemistry` runs, so a literal `Double`-typed bond check
//! naturally excludes them there). Mirrored here via a one-time,
//! non-mutating [`crate::aromaticity::assign_aromaticity`] query (not
//! `apply_aromaticity`, which would return a new `Molecule` and silently
//! change the caller's aromatic flags as a side effect of adding E/Z
//! direction -- an unrelated, invasive change this module must not make):
//! any bond the Hückel model would classify as aromatic is excluded
//! up front, exactly like [`EzOutcome::NotRequested`] for a terminal alkene.

use std::collections::{HashMap, HashSet};

#[cfg(test)]
use crate::aromaticity::AromaticityModel;
use crate::aromaticity::assign_aromaticity;
use crate::cip_priority::compare_branches;
use chematic_core::{AtomIdx, BondIdx, BondOrder, Chirality, Element, Molecule, STEREO_H_SENTINEL};

mod branch_ez;

/// Tolerance below which a coordinate vector or 2D cross product is treated
/// as exactly zero.
const AXIS_EPS: f64 = 1e-6;

// ---------------------------------------------------------------------------
// Public types
// ---------------------------------------------------------------------------

/// Why a candidate stereogenic double bond's direction was rejected by
/// [`apply_ez_directions_from_2d_with_diagnostics`] -- never emitted for a
/// double bond that isn't stereogenic in the first place (terminal alkene,
/// carbonyl/heteroatom terminus, or topologically-equivalent substituents at
/// either end): those are silently [`NotRequested`](self), matching how
/// [`crate::stereo2d_local::StereoDiagnostic`] only reports on a wedge/hash
/// bond that was actually drawn.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EzDirectionRejectionReason {
    /// The double bond's own, or a chosen substituent's, coordinate is
    /// missing from `coords`.
    MissingCoordinate,
    /// A required coordinate is present but not finite (NaN or infinite).
    NonFiniteCoordinate,
    /// Zero-length double bond, collinear substituent geometry, nearly
    /// orthogonal 3D substituent planes, or a distorted 3D geometry whose
    /// substituent pairs state opposite E/Z assignments.
    DegenerateGeometry,
    /// The file explicitly marked this double bond's stereo as unspecified
    /// (MDL V2000 double-bond stereo code 3 / V3000 bond `CFG=2`, the
    /// "either"/crossed-bond convention) -- 2D coordinates are not consulted
    /// for direction in this case, matching RDKit (verified against a live
    /// RDKit 2026.03.3 oracle: an explicit "either" flag suppresses
    /// direction regardless of what the raw coordinates would otherwise
    /// imply).
    ExplicitlyUnspecified,
    /// A cumulated pi system (allene/cumulene: an endpoint participates in
    /// more than one double bond), or an endpoint with more than two
    /// non-double-bond substituents (not a valid trigonal alkene carbon).
    UnsupportedTopology,
    /// Every substituent bond usable as this double bond's carrier at some
    /// end is already claimed by something else that must not be
    /// overwritten or reinterpreted: an existing wedge/hash bond (a
    /// different physical meaning entirely), an unrelated pre-existing
    /// `bond_direction` stash, or a *different* double bond's own
    /// independently-computed, disagreeing requirement on the same shared
    /// bond (the issue #149 shape -- see module docs).
    CarrierConflict,
}

/// One rejected stereogenic double bond, as returned by
/// [`apply_ez_directions_from_2d_with_diagnostics`]. `bond` identifies the
/// double bond itself (not the substituent/carrier bond).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EzDirectionDiagnostic {
    pub bond: BondIdx,
    pub reason: EzDirectionRejectionReason,
}

// ---------------------------------------------------------------------------
// Public entry points
// ---------------------------------------------------------------------------

/// Apply [`apply_ez_directions_from_2d_with_diagnostics`], discarding
/// diagnostics.
pub fn apply_ez_directions_from_2d(mol: &mut Molecule, coords: &[(f64, f64)]) {
    apply_ez_directions_from_2d_with_diagnostics(mol, coords);
}

/// Compute and write E/Z bond directions for every stereogenic double bond
/// in `mol`, from `coords` alone (no CIP ranking, no `Atom.cip_code`).
///
/// `coords[i]` is the `(x, y)` position of atom `i`, in the same units/frame
/// used elsewhere in `chematic-perception`'s 2D stereo perception.
///
/// Returns one [`EzDirectionDiagnostic`] per double bond whose direction
/// could not be safely determined (see [`EzDirectionRejectionReason`]).
/// Never returns a diagnostic for a double bond that simply isn't
/// stereogenic (terminal alkene, carbonyl, or topologically-equivalent
/// substituents at either end) -- those are silently skipped, matching
/// `apply_local_parity_from_wedges_with_diagnostics`'s "nothing was
/// requested, nothing to reject" convention.
///
/// All-or-nothing per double bond: a bond either gets both of its carrier
/// directions written, or none at all.
pub fn apply_ez_directions_from_2d_with_diagnostics(
    mol: &mut Molecule,
    coords: &[(f64, f64)],
) -> Vec<EzDirectionDiagnostic> {
    apply_ez_directions_from_2d_ex(mol, coords, &HashSet::new())
}

/// Reader-integration entry point: same as
/// [`apply_ez_directions_from_2d_with_diagnostics`], but additionally takes
/// the set of double bonds a file explicitly marked as unspecified stereo
/// (MDL V2000 double-bond stereo code 3 / V3000 bond `CFG=2`) -- information
/// that exists only at parse time (there is no MOL/SDF-specific field on
/// `Molecule` to carry it, and this PR does not add one; see
/// `docs/rfcs/stereo2d_reader_integration_rfc.md` for why a Molecule-level
/// extension was avoided). A reader with no such bonds -- or a caller with
/// no reader-level information at all -- passes an empty set, exactly what
/// the two convenience entry points above do.
pub fn apply_ez_directions_from_2d_ex(
    mol: &mut Molecule,
    coords: &[(f64, f64)],
    explicitly_unspecified: &HashSet<BondIdx>,
) -> Vec<EzDirectionDiagnostic> {
    apply_ez_directions_from_geometry(mol, EzGeometry::TwoD(coords), explicitly_unspecified)
}

/// Recover alkene directions from a 3D conformer. Each double bond uses its
/// own axis, so the answer is invariant under rotation of the molecule.
/// Nearly orthogonal substituent planes, and distorted ends whose substituents
/// give opposite answers, are left unspecified.
pub fn apply_ez_directions_from_3d(
    mol: &mut Molecule,
    coords: &[(f64, f64, f64)],
) -> Vec<EzDirectionDiagnostic> {
    apply_ez_directions_from_geometry(mol, EzGeometry::ThreeD(coords), &HashSet::new())
}

#[derive(Clone, Copy)]
enum EzGeometry<'a> {
    TwoD(&'a [(f64, f64)]),
    ThreeD(&'a [(f64, f64, f64)]),
}

fn apply_ez_directions_from_geometry(
    mol: &mut Molecule,
    geometry: EzGeometry<'_>,
    explicitly_unspecified: &HashSet<BondIdx>,
) -> Vec<EzDirectionDiagnostic> {
    let double_bonds: Vec<BondIdx> = mol
        .bonds()
        .filter(|(_, b)| b.order == BondOrder::Double)
        .map(|(bidx, _)| bidx)
        .collect();

    // Classification returns no outcomes when every double bond is already
    // known to be NotRequested from the existing topology rules.
    let Some(mut outcomes) =
        classify_double_bonds(mol, geometry, &double_bonds, explicitly_unspecified)
    else {
        return Vec::new();
    };

    let constraints = carrier_constraints(mol, &outcomes);
    let (conflicted, flipped) = resolve_carrier_constraints(constraints, &outcomes);
    commit_ez_outcomes(mol, &double_bonds, &mut outcomes, &conflicted, &flipped)
}

type CarrierConstraint = (BondIdx, BondIdx, bool);

fn carrier_constraints(
    mol: &Molecule,
    outcomes: &HashMap<BondIdx, EzOutcome>,
) -> Vec<CarrierConstraint> {
    // Phase 2: a physical substituent bond can be the chosen carrier for TWO
    // different double bonds at once (the ordinary conjugated-diene shape,
    // see module docs). Group every Assigned outcome's claims by physical
    // bond and check they agree; any bond with disagreeing claims takes
    // every double bond relying on it down with it, symmetrically -- never
    // "first-claimed wins" (that would make the result depend on
    // `double_bonds` iteration order, i.e. bond-index/parse order, which the
    // spec explicitly rules out).
    let mut claims: HashMap<BondIdx, Vec<(BondIdx, BondOrder)>> = HashMap::new();
    for (&db, outcome) in outcomes {
        if let EzOutcome::Assigned {
            carrier_a1,
            carrier_a2,
        } = outcome
        {
            claims
                .entry(carrier_a1.0)
                .or_default()
                .push((db, carrier_a1.1));
            claims
                .entry(carrier_a2.0)
                .or_default()
                .push((db, carrier_a2.1));
        }
    }
    // Only the relative direction of a double bond's two carriers encodes
    // its geometry, so flipping both keeps it. Two double bonds that claim
    // the same bond with opposite values are reconciled by flipping one of
    // them (a two-colouring of the claim graph, as RDKit's direction
    // assignment does for conjugated polyenes). Only a claim graph with no
    // consistent colouring (an odd cycle) still rejects every double bond
    // in it.
    // Constraints `flip(x) ^ flip(y) == want`:
    // * two double bonds claiming one bond must leave it one value;
    // * an alkene end whose two substituents both carry a marker (its own
    //   carrier and another double bond's) needs them on opposite sides, as
    //   every SMILES reader requires.
    let up_from = |bond: BondIdx, dir: BondOrder, end: AtomIdx| {
        (mol.bond(bond).atom1 == end) == (dir == BondOrder::Up)
    };
    let mut constraints: Vec<(BondIdx, BondIdx, bool)> = Vec::new();
    let mut claim_list: Vec<&Vec<(BondIdx, BondOrder)>> = claims.values().collect();
    claim_list.sort_by_key(|c| c.iter().map(|&(db, _)| db.0).min());
    for claimants in &claim_list {
        let (db0, v0) = claimants[0];
        for &(db, v) in &claimants[1..] {
            constraints.push((db0, db, v != v0));
        }
    }
    type Carrier = (BondIdx, BondOrder);
    let mut assigned_sorted: Vec<(BondIdx, Carrier, Carrier)> = outcomes
        .iter()
        .filter_map(|(&db, o)| match o {
            EzOutcome::Assigned {
                carrier_a1,
                carrier_a2,
            } => Some((db, *carrier_a1, *carrier_a2)),
            _ => None,
        })
        .collect();
    assigned_sorted.sort_by_key(|&(db, ..)| db.0);
    for &(db, c1, c2) in &assigned_sorted {
        let bond = mol.bond(db);
        for (end, (cx, vx)) in [(bond.atom1, c1), (bond.atom2, c2)] {
            for (_, m) in mol.neighbors(end) {
                if m == db || m == cx {
                    continue;
                }
                for &(other, vy) in claims.get(&m).map(Vec::as_slice).unwrap_or(&[]) {
                    if other != db {
                        let same = up_from(cx, vx, end) == up_from(m, vy, end);
                        constraints.push((db, other, same));
                    }
                }
            }
        }
    }
    constraints
}

fn resolve_carrier_constraints(
    constraints: Vec<CarrierConstraint>,
    outcomes: &HashMap<BondIdx, EzOutcome>,
) -> (HashSet<BondIdx>, HashSet<BondIdx>) {
    let mut parent: HashMap<BondIdx, (BondIdx, bool)> = HashMap::new();
    fn find(parent: &mut HashMap<BondIdx, (BondIdx, bool)>, x: BondIdx) -> (BondIdx, bool) {
        let (p, flip) = *parent.get(&x).unwrap_or(&(x, false));
        if p == x {
            return (x, false);
        }
        let (root, f) = find(parent, p);
        parent.insert(x, (root, flip ^ f));
        (root, flip ^ f)
    }
    let mut inconsistent: HashSet<BondIdx> = HashSet::new();
    for (db0, db, want) in constraints {
        {
            let (r0, f0) = find(&mut parent, db0);
            let (r1, f1) = find(&mut parent, db);
            if r0 == r1 {
                if f0 ^ f1 != want {
                    inconsistent.insert(r0);
                }
            } else {
                let (lo, hi, fl) = if r0.0 < r1.0 {
                    (r0, r1, f0 ^ f1 ^ want)
                } else {
                    (r1, r0, f0 ^ f1 ^ want)
                };
                parent.insert(hi, (lo, fl));
                if inconsistent.remove(&hi) {
                    inconsistent.insert(lo);
                }
            }
        }
    }
    let mut conflicted: HashSet<BondIdx> = HashSet::new();
    let mut flipped: HashSet<BondIdx> = HashSet::new();
    let assigned: Vec<BondIdx> = outcomes
        .iter()
        .filter(|(_, o)| matches!(o, EzOutcome::Assigned { .. }))
        .map(|(&db, _)| db)
        .collect();
    for db in assigned {
        let (root, flip) = find(&mut parent, db);
        if inconsistent.contains(&root) {
            conflicted.insert(db);
        } else if flip {
            flipped.insert(db);
        }
    }

    (conflicted, flipped)
}

fn commit_ez_outcomes(
    mol: &mut Molecule,
    double_bonds: &[BondIdx],
    outcomes: &mut HashMap<BondIdx, EzOutcome>,
    conflicted: &HashSet<BondIdx>,
    flipped: &HashSet<BondIdx>,
) -> Vec<EzDirectionDiagnostic> {
    // Phase 3: commit. Only an Assigned outcome not caught by Phase 2 ever
    // writes to `mol`; everything else contributes at most one diagnostic.
    let mut diagnostics = Vec::with_capacity(double_bonds.len());
    for &bidx in double_bonds {
        match outcomes.remove(&bidx).expect("classified in phase 1") {
            EzOutcome::NotRequested => {}
            EzOutcome::Rejected(reason) => {
                diagnostics.push(EzDirectionDiagnostic { bond: bidx, reason });
            }
            EzOutcome::Assigned {
                carrier_a1,
                carrier_a2,
            } => {
                if conflicted.contains(&bidx) {
                    diagnostics.push(EzDirectionDiagnostic {
                        bond: bidx,
                        reason: EzDirectionRejectionReason::CarrierConflict,
                    });
                } else {
                    let flip = |d: BondOrder| match (flipped.contains(&bidx), d) {
                        (true, BondOrder::Up) => BondOrder::Down,
                        (true, BondOrder::Down) => BondOrder::Up,
                        (_, d) => d,
                    };
                    mol.set_bond_direction(carrier_a1.0, flip(carrier_a1.1));
                    mol.set_bond_direction(carrier_a2.0, flip(carrier_a2.1));
                }
            }
        }
    }
    diagnostics
}

// ---------------------------------------------------------------------------
// Classification
// ---------------------------------------------------------------------------

#[inline]
fn classify_double_bonds(
    mol: &Molecule,
    geometry: EzGeometry<'_>,
    double_bonds: &[BondIdx],
    explicitly_unspecified: &HashSet<BondIdx>,
) -> Option<HashMap<BondIdx, EzOutcome>> {
    // Both tests imply NotRequested regardless of aromaticity or coordinates.
    // Terminal ends qualify only after preserving the earlier cumulene and
    // explicit-unspecified diagnostics. Small rings are unconditionally out.
    if double_bonds.iter().all(|&bidx| {
        let bond = mol.bond(bidx);
        let terminal = !explicitly_unspecified.contains(&bidx)
            && !has_other_double_bond(mol, bond.atom1, bidx)
            && !has_other_double_bond(mol, bond.atom2, bidx)
            && [bond.atom1, bond.atom2].into_iter().any(|end| {
                let other = if end == bond.atom1 {
                    bond.atom2
                } else {
                    bond.atom1
                };
                mol.neighbors(end).all(|(nb, bi)| {
                    nb == other
                        || matches!(mol.bond(bi).order, BondOrder::Double | BondOrder::Dative)
                })
            });
        terminal || in_ring_smaller_than(mol, bidx, 8)
    }) {
        return None;
    }
    // Any potentially requested bond retains the original complete query,
    // classification order, diagnostics and carrier-conflict resolution.
    // Only a bond in a ring can be aromatic, so most molecules never need the
    // aromaticity model.
    let ring_flags = std::cell::OnceCell::new();
    let aromaticity = std::cell::OnceCell::new();
    let is_aromatic = |bond: BondIdx| {
        ring_flags.get_or_init(|| crate::ring_bond_flags_shared(mol))[bond.0 as usize]
            && aromaticity
                .get_or_init(|| assign_aromaticity(mol))
                .is_bond_aromatic(bond)
    };
    let mut outcomes = HashMap::with_capacity(double_bonds.len());
    for &bidx in double_bonds {
        let outcome = classify_double_bond_geometry(
            mol,
            geometry,
            bidx,
            explicitly_unspecified,
            &is_aromatic,
        );
        outcomes.insert(bidx, outcome);
    }
    Some(outcomes)
}

/// Per-double-bond classification underlying [`apply_ez_directions_from_2d_ex`].
enum EzOutcome {
    /// Not a candidate for E/Z at all: terminal alkene, carbonyl/heteroatom
    /// terminus (an end with zero non-double-bond substituents), or
    /// topologically-equivalent substituents at either end (swapping them
    /// leaves the molecule unchanged, so there is no cis/trans to encode --
    /// matches RDKit's own behavior, empirically confirmed against a live
    /// RDKit 2026.03.3 oracle on a 2-methyl-2-butene-shaped fixture: no
    /// `BondDir`, no `Bond::Stereo`, no `/`/`\` in `MolToSmiles`).
    NotRequested,
    /// Both ends resolved to a specific carrier substituent bond, tagged
    /// with the literal `BondOrder` (`Up`/`Down`) value to stash there via
    /// [`chematic_core::Molecule::set_bond_direction`].
    Assigned {
        carrier_a1: (BondIdx, BondOrder),
        carrier_a2: (BondIdx, BondOrder),
    },
    Rejected(EzDirectionRejectionReason),
}

/// One alkene end's resolution, before the whole-molecule carrier-conflict
/// check in [`apply_ez_directions_from_2d_ex`] (which can still downgrade a
/// `Resolved` outcome to a rejection).
#[derive(Clone, Copy)]
enum EndOutcome {
    /// This end's substituents are topologically equivalent -- the whole
    /// double bond is not stereogenic (see [`EzOutcome::NotRequested`]).
    NonStereogenic,
    /// `(carrier substituent bond, "up" per the axis-referenced cross
    /// product -- true means a positive sign)`.
    Resolved(BondIdx, bool),
    Failed(EzDirectionRejectionReason),
}

// The existing 2D classifier is also used by the pinned reference tests.
#[cfg(test)]
fn classify_double_bond(
    mol: &Molecule,
    coords: &[(f64, f64)],
    bond_idx: BondIdx,
    explicitly_unspecified: &HashSet<BondIdx>,
    aromaticity: &AromaticityModel,
) -> EzOutcome {
    classify_double_bond_geometry(
        mol,
        EzGeometry::TwoD(coords),
        bond_idx,
        explicitly_unspecified,
        &|bond| aromaticity.is_bond_aromatic(bond),
    )
}

fn classify_double_bond_geometry(
    mol: &Molecule,
    geometry: EzGeometry<'_>,
    bond_idx: BondIdx,
    explicitly_unspecified: &HashSet<BondIdx>,
    is_aromatic: &dyn Fn(BondIdx) -> bool,
) -> EzOutcome {
    let bond = mol.bond(bond_idx);
    debug_assert_eq!(bond.order, BondOrder::Double);
    let a1 = bond.atom1;
    let a2 = bond.atom2;

    // A Kekulé aromatic-ring bond has no cis/trans isomerism at all (see
    // module docs) -- checked first, ahead of every other classification,
    // since an aromatic bond is never a candidate regardless of what its
    // topology or geometry otherwise look like.
    // A double bond in a ring of fewer than eight atoms is held cis by the
    // ring, so its drawn geometry carries no stereo (RDKit's
    // `shouldDetectDoubleBondStereo`, used when reading MOL blocks). Both this
    // and aromaticity answer alike, so the cheaper test goes first.
    if in_ring_smaller_than(mol, bond_idx, 8) || is_aromatic(bond_idx) {
        return EzOutcome::NotRequested;
    }

    // Cumulated pi system (allene/cumulene): an endpoint with another double
    // bond besides this one. Checked before the terminal-alkene check so a
    // cumulated system is reported as UnsupportedTopology, never silently
    // folded into "not stereogenic" -- its real (orthogonal-plane) geometry
    // is a fundamentally different shape 2D coordinates in one plane can't
    // represent, not merely "no substituent here".
    if is_cumulated(mol, a1, bond_idx) || is_cumulated(mol, a2, bond_idx) {
        return EzOutcome::Rejected(EzDirectionRejectionReason::UnsupportedTopology);
    }

    if explicitly_unspecified.contains(&bond_idx) {
        return EzOutcome::Rejected(EzDirectionRejectionReason::ExplicitlyUnspecified);
    }

    let subs_a1 = substituents(mol, a1, a2);
    let subs_a2 = substituents(mol, a2, a1);
    if subs_a1.is_empty() || subs_a2.is_empty() {
        return EzOutcome::NotRequested; // terminal alkene / carbonyl / heteroatom terminus
    }
    if subs_a1.len() > 2 || subs_a2.len() > 2 {
        return EzOutcome::Rejected(EzDirectionRejectionReason::UnsupportedTopology);
    }

    let (end1, end2) = match geometry {
        EzGeometry::TwoD(coords) => resolve_pair_2d(mol, coords, a1, a2, &subs_a1, &subs_a2),
        EzGeometry::ThreeD(coords) => resolve_pair_3d(mol, coords, a1, a2, &subs_a1, &subs_a2),
    };

    match (end1, end2) {
        (EndOutcome::NonStereogenic, _) | (_, EndOutcome::NonStereogenic) => {
            EzOutcome::NotRequested
        }
        (EndOutcome::Failed(reason), _) => EzOutcome::Rejected(reason),
        (_, EndOutcome::Failed(reason)) => EzOutcome::Rejected(reason),
        (EndOutcome::Resolved(b1, up1), EndOutcome::Resolved(b2, up2)) => {
            let dir1 = direction_for_up(mol.bond(b1).atom1, a1, up1);
            let dir2 = direction_for_up(mol.bond(b2).atom1, a2, up2);
            EzOutcome::Assigned {
                carrier_a1: (b1, dir1),
                carrier_a2: (b2, dir2),
            }
        }
    }
}

fn resolve_pair_2d(
    mol: &Molecule,
    coords: &[(f64, f64)],
    a1: AtomIdx,
    a2: AtomIdx,
    subs_a1: &[(AtomIdx, BondIdx)],
    subs_a2: &[(AtomIdx, BondIdx)],
) -> (EndOutcome, EndOutcome) {
    let p1 = match coord(coords, a1) {
        Ok(p) => p,
        Err(e) => return (EndOutcome::Failed(e), EndOutcome::Failed(e)),
    };
    let p2 = match coord(coords, a2) {
        Ok(p) => p,
        Err(e) => return (EndOutcome::Failed(e), EndOutcome::Failed(e)),
    };
    let axis = (p2.0 - p1.0, p2.1 - p1.1);
    if axis.0.hypot(axis.1) < AXIS_EPS {
        return (
            EndOutcome::Failed(EzDirectionRejectionReason::DegenerateGeometry),
            EndOutcome::Failed(EzDirectionRejectionReason::DegenerateGeometry),
        );
    }

    // Both ends' cross products are referenced from the SAME origin (`p1`,
    // a1's own position) -- valid because a2 also lies on the axis line
    // through p1, so "which side of the line" is well-defined regardless of
    // which endpoint the origin sits at. Mirrors
    // `crate::stereo2d::ez_from_coords`'s existing, already-tested
    // convention exactly, so a later CIP E/Z *label* computed on top of
    // these directions (`chematic_chem::cip::assign_ez`) reproduces the
    // same Z/E verdict `assign_ez_from_2d` would compute directly from the
    // same coordinates.
    let end1 = resolve_end(mol, coords, a1, subs_a1, p1, axis);
    let end2 = resolve_end(mol, coords, a2, subs_a2, p1, axis);

    (end1, end2)
}

/// Below this cosine between the two substituent directions, the 3D geometry
/// of a double bond says neither cis nor trans.
const MIN_ALIGNMENT: f64 = 0.25;

fn alignment(a: (f64, f64, f64), b: (f64, f64, f64)) -> f64 {
    dot3d(a, b) / (dot3d(a, a) * dot3d(b, b)).sqrt()
}

/// Component of `p - origin` perpendicular to `axis`; `None` on the axis.
fn transverse_3d(
    p: (f64, f64, f64),
    origin: (f64, f64, f64),
    axis: (f64, f64, f64),
    axis_sq: f64,
) -> Option<(f64, f64, f64)> {
    let vector = sub3d(p, origin);
    let projection = dot3d(vector, axis) / axis_sq;
    let transverse = (
        vector.0 - projection * axis.0,
        vector.1 - projection * axis.1,
        vector.2 - projection * axis.2,
    );
    (dot3d(transverse, transverse) >= AXIS_EPS * AXIS_EPS).then_some(transverse)
}

/// The substituents of one double-bond end and the position of its atom.
type AlkeneEnd3d<'a> = (&'a [(AtomIdx, BondIdx)], (f64, f64, f64));

/// Whether two substituent pairs of one double bond, each clearly cis or
/// trans, state opposite geometries. The two substituents of an end lie on
/// opposite sides, so exchanging one of them must reverse the answer; in a
/// badly distorted structure it may not, and the E/Z would then depend on
/// which substituent comes first.
fn carrier_pairs_disagree_3d(
    coords: &[(f64, f64, f64)],
    ends: [AlkeneEnd3d<'_>; 2],
    axis: (f64, f64, f64),
    axis_sq: f64,
) -> bool {
    let arms = ends.map(|(subs, origin)| {
        subs.iter()
            .enumerate()
            .filter_map(|(i, &(atom, _))| {
                let p = coord3d(coords, atom).ok()?;
                Some((i, transverse_3d(p, origin, axis, axis_sq)?))
            })
            .collect::<Vec<_>>()
    });
    let mut seen = None;
    for &(i, u) in &arms[0] {
        for &(j, v) in &arms[1] {
            let cosine = alignment(u, v);
            if cosine.abs() < MIN_ALIGNMENT {
                continue;
            }
            // Expressed for the first substituent of both ends.
            let cis = (cosine > 0.0) == ((i + j) % 2 == 0);
            if *seen.get_or_insert(cis) != cis {
                return true;
            }
        }
    }
    false
}

fn resolve_pair_3d(
    mol: &Molecule,
    coords: &[(f64, f64, f64)],
    a1: AtomIdx,
    a2: AtomIdx,
    subs_a1: &[(AtomIdx, BondIdx)],
    subs_a2: &[(AtomIdx, BondIdx)],
) -> (EndOutcome, EndOutcome) {
    let p1 = match coord3d(coords, a1) {
        Ok(p) => p,
        Err(e) => return (EndOutcome::Failed(e), EndOutcome::Failed(e)),
    };
    let p2 = match coord3d(coords, a2) {
        Ok(p) => p,
        Err(e) => return (EndOutcome::Failed(e), EndOutcome::Failed(e)),
    };
    let axis = sub3d(p2, p1);
    let axis_sq = dot3d(axis, axis);
    if axis_sq < AXIS_EPS * AXIS_EPS {
        let failed = EndOutcome::Failed(EzDirectionRejectionReason::DegenerateGeometry);
        return (failed, failed);
    }
    let mut end1 = resolve_end_3d(mol, coords, a1, subs_a1, p1, axis, axis_sq);
    let mut end2 = resolve_end_3d(mol, coords, a2, subs_a2, p2, axis, axis_sq);
    // In a distorted crystal structure the first substituent of an end can
    // stick out of the alkene plane while the other one lies in it. Which one
    // comes first depends on the atom order, so try the other carriers before
    // giving up on the bond.
    if let (Ok((_, v1)), Ok((_, v2))) = (&end1, &end2)
        && alignment(*v1, *v2).abs() < MIN_ALIGNMENT
    {
        let mut best = MIN_ALIGNMENT;
        for &sub1 in subs_a1 {
            for &sub2 in subs_a2 {
                let one = resolve_end_3d(mol, coords, a1, &[sub1], p1, axis, axis_sq);
                let two = resolve_end_3d(mol, coords, a2, &[sub2], p2, axis, axis_sq);
                if let (Ok((_, v1)), Ok((_, v2))) = (&one, &two) {
                    let score = alignment(*v1, *v2).abs();
                    if score >= best {
                        best = score;
                        (end1, end2) = (one, two);
                    }
                }
            }
        }
    }
    match (end1, end2) {
        (Err(e1), Err(e2)) => (e1, e2),
        (Err(e), Ok(_)) | (Ok(_), Err(e)) => (e, e),
        (Ok((b1, v1)), Ok((b2, v2))) => {
            let cosine = alignment(v1, v2);
            if cosine.abs() < MIN_ALIGNMENT
                || carrier_pairs_disagree_3d(coords, [(subs_a1, p1), (subs_a2, p2)], axis, axis_sq)
            {
                let failed = EndOutcome::Failed(EzDirectionRejectionReason::DegenerateGeometry);
                (failed, failed)
            } else {
                (
                    EndOutcome::Resolved(b1, true),
                    EndOutcome::Resolved(b2, cosine > 0.0),
                )
            }
        }
    }
}

fn resolve_end_3d(
    mol: &Molecule,
    coords: &[(f64, f64, f64)],
    end: AtomIdx,
    subs: &[(AtomIdx, BondIdx)],
    origin: (f64, f64, f64),
    axis: (f64, f64, f64),
    axis_sq: f64,
) -> Result<(BondIdx, (f64, f64, f64)), EndOutcome> {
    if subs.len() == 2
        && equivalent_substituents(mol, end, subs[0].0, subs[1].0)
        && !linear_alkene_arms_differ_3d(mol, coords, end, subs[0], subs[1])
    {
        return Err(EndOutcome::NonStereogenic);
    }
    let mut first_failure = None;
    let mut ordered = subs.to_vec();
    ordered.sort_by_key(|&(_, b)| matches!(mol.bond(b).order, BondOrder::Up | BondOrder::Down));
    for (sub_atom, sub_bond) in ordered {
        if mol.bond_direction(sub_bond).is_some() {
            continue;
        }
        let p = match coord3d(coords, sub_atom) {
            Ok(p) => p,
            Err(e) => {
                first_failure.get_or_insert(e);
                continue;
            }
        };
        let Some(transverse) = transverse_3d(p, origin, axis, axis_sq) else {
            first_failure.get_or_insert(EzDirectionRejectionReason::DegenerateGeometry);
            continue;
        };
        return Ok((sub_bond, transverse));
    }
    Err(EndOutcome::Failed(
        first_failure.unwrap_or(EzDirectionRejectionReason::CarrierConflict),
    ))
}

/// Detect a difference between otherwise identical, non-branching ligands
/// when one of their internal double bonds has opposite 3D geometry. Restrict
/// this to simple paths with matching atom/bond attributes; more complicated
/// ligands need a full stereo-aware graph-isomorphism comparison.
fn linear_alkene_arms_differ_3d(
    mol: &Molecule,
    coords: &[(f64, f64, f64)],
    end: AtomIdx,
    a: (AtomIdx, BondIdx),
    b: (AtomIdx, BondIdx),
) -> bool {
    let (Some((aa, ab)), Some((ba, bb))) = (
        linear_alkene_arm_path(mol, end, a),
        linear_alkene_arm_path(mol, end, b),
    ) else {
        return false;
    };
    if aa.len() != ba.len() || aa.len() < 4 || aa[1..].iter().any(|v| ba[1..].contains(v)) {
        return false;
    }
    for (&x, &y) in aa[1..].iter().zip(&ba[1..]) {
        let x = mol.atom(x);
        let y = mol.atom(y);
        if (
            x.element,
            x.isotope,
            x.charge,
            x.hydrogen_count,
            x.aromatic,
            x.wildcard,
        ) != (
            y.element,
            y.isotope,
            y.charge,
            y.hydrogen_count,
            y.aromatic,
            y.wildcard,
        ) {
            return false;
        }
    }
    let mut different = false;
    for i in 0..ab.len() {
        let (x, y) = (mol.bond(ab[i]), mol.bond(bb[i]));
        if x.order != y.order
            || !matches!(x.order, BondOrder::Single | BondOrder::Double)
            || mol.bond_direction(ab[i]).is_some()
            || mol.bond_direction(bb[i]).is_some()
            || mol.bond_stereo_is_unspecified(ab[i])
            || mol.bond_stereo_is_unspecified(bb[i])
        {
            return false;
        }
        if x.order != BondOrder::Double {
            continue;
        }
        if i == 0 || i + 2 >= aa.len() {
            return false;
        }
        // This narrow proof covers isolated C(H)=C(H) units. In particular,
        // do not infer geometry at cumulenes, charged centers or heteroatoms.
        if mol.bond(ab[i - 1]).order != BondOrder::Single
            || mol.bond(ab[i + 1]).order != BondOrder::Single
            || [aa[i], aa[i + 1], ba[i], ba[i + 1]].into_iter().any(|idx| {
                let atom = mol.atom(idx);
                atom.element != Element::C
                    || atom.charge != 0
                    || chematic_core::implicit_hcount(mol, idx) != 1
            })
        {
            return false;
        }
        let (Some(x), Some(y)) = (
            linear_alkene_geometry(coords, &aa, i),
            linear_alkene_geometry(coords, &ba, i),
        ) else {
            return false;
        };
        different |= x != y;
    }
    different
}

fn linear_alkene_arm_path(
    mol: &Molecule,
    end: AtomIdx,
    first: (AtomIdx, BondIdx),
) -> Option<(Vec<AtomIdx>, Vec<BondIdx>)> {
    let mut atoms = vec![end, first.0];
    let mut bonds = vec![first.1];
    loop {
        let current = *atoms.last()?;
        if atoms[..atoms.len() - 1].contains(&current) || atoms.len() > 33 {
            return None;
        }
        let previous = atoms[atoms.len() - 2];
        let mut next = mol.neighbors(current).filter(|(n, _)| *n != previous);
        match (next.next(), next.next()) {
            (None, _) => return Some((atoms, bonds)),
            (Some((atom, bond)), None) => {
                atoms.push(atom);
                bonds.push(bond);
            }
            _ => return None,
        }
    }
}

fn linear_alkene_geometry(coords: &[(f64, f64, f64)], atoms: &[AtomIdx], i: usize) -> Option<bool> {
    let p0 = coord3d(coords, atoms[i - 1]).ok()?;
    let p1 = coord3d(coords, atoms[i]).ok()?;
    let p2 = coord3d(coords, atoms[i + 1]).ok()?;
    let p3 = coord3d(coords, atoms[i + 2]).ok()?;
    let axis = sub3d(p2, p1);
    let axis_sq = dot3d(axis, axis);
    if axis_sq < AXIS_EPS * AXIS_EPS {
        return None;
    }
    let transverse = |v: (f64, f64, f64)| {
        let p = dot3d(v, axis) / axis_sq;
        (v.0 - p * axis.0, v.1 - p * axis.1, v.2 - p * axis.2)
    };
    let u = transverse(sub3d(p0, p1));
    let v = transverse(sub3d(p3, p2));
    let lengths = (dot3d(u, u) * dot3d(v, v)).sqrt();
    if lengths < AXIS_EPS * AXIS_EPS {
        return None;
    }
    let cosine = dot3d(u, v) / lengths;
    (cosine.abs() >= 0.25).then_some(cosine > 0.0)
}

/// Whether the two substituents `a` and `b` of alkene end `end` make the
/// end non-stereogenic. Topologically equivalent ring neighbours of an
/// exocyclic double bond still give E/Z when the ring through them holds
/// another stereo element -- a stereocentre or another exocyclic double
/// bond -- whose configuration tells the two ring branches apart, as in
/// 1,3-diethylidenecyclobutane or (S)-3-propyl-1-(bromomethylidene)cyclobutane
/// (CIP Validation Suite VS188, VS248; RDKit's non-legacy perception keeps
/// these, its legacy perception drops them). The SMILES reader already keeps
/// such marks, so drawings now read the same as their SMILES.
fn equivalent_substituents(mol: &Molecule, end: AtomIdx, a: AtomIdx, b: AtomIdx) -> bool {
    compare_branches(mol, end, a, b) == std::cmp::Ordering::Equal
        && charge_and_h_shells(mol, end, a) == charge_and_h_shells(mol, end, b)
        && !ring_holds_other_stereo_element(mol, end, a, b)
        && !opposite_distinct_tetrahedral_roots(mol, a, b)
}

/// The branch from `end` through `root` as (distance, element, isotope,
/// charge, hydrogens) records. CIP ranking ignores charges and hydrogen
/// counts, but `C(=O)O` and `C(=O)[O-]`, or `[CH2-]` and `C`, are still
/// different groups. Bond orders are left out, so Kekulé forms agree.
fn charge_and_h_shells(
    mol: &Molecule,
    end: AtomIdx,
    root: AtomIdx,
) -> Vec<(u32, u8, Option<u16>, i8, u8)> {
    let mut seen = vec![false; mol.atom_count()];
    seen[end.0 as usize] = true;
    seen[root.0 as usize] = true;
    let mut queue = std::collections::VecDeque::from([(root, 0u32)]);
    let mut records = Vec::new();
    while let Some((idx, depth)) = queue.pop_front() {
        let atom = mol.atom(idx);
        if atom.element == Element::H && atom.isotope.is_none() {
            continue;
        }
        let explicit_h = mol
            .neighbors(idx)
            .filter(|&(n, _)| mol.atom(n).element == Element::H && mol.atom(n).isotope.is_none())
            .count() as u8;
        records.push((
            depth,
            atom.element.atomic_number(),
            atom.isotope,
            atom.charge,
            chematic_core::implicit_hcount(mol, idx).saturating_add(explicit_h),
        ));
        for (next, _) in mol.neighbors(idx) {
            if !std::mem::replace(&mut seen[next.0 as usize], true) {
                queue.push_back((next, depth + 1));
            }
        }
    }
    records.sort_unstable();
    records
}

/// Distinguish two otherwise equal branches when their root atoms have
/// opposite *intrinsic* tetrahedral parity. Raw @/@@ tags cannot be compared:
/// they refer to each atom's recorded neighbor order. Only use centers whose
/// four ligands are all distinguishable without relying on stereo, so the
/// ordering below is independent of atom numbering and cannot manufacture a
/// distinction at a pseudoasymmetric or unresolved center.
fn opposite_distinct_tetrahedral_roots(mol: &Molecule, a: AtomIdx, b: AtomIdx) -> bool {
    fn parity(mol: &Molecule, center: AtomIdx) -> Option<bool> {
        let clockwise = match mol.atom(center).chirality {
            Chirality::Clockwise => true,
            Chirality::CounterClockwise => false,
            _ => return None,
        };
        if mol.is_allene_stereo(center) {
            return None;
        }
        let order = mol.stereo_neighbor_order(center)?;
        if order.len() != 4 {
            return None;
        }
        let actual: Vec<_> = mol.neighbors(center).map(|(n, _)| n.0).collect();
        if order.iter().filter(|&&n| n != STEREO_H_SENTINEL).count() != actual.len()
            || actual
                .iter()
                .any(|n| order.iter().filter(|&&x| x == *n).count() != 1)
            || order.iter().filter(|&&n| n == STEREO_H_SENTINEL).count() > 1
        {
            return None;
        }
        let compare = |x: u32, y: u32| match (x == STEREO_H_SENTINEL, y == STEREO_H_SENTINEL) {
            (true, true) => std::cmp::Ordering::Equal,
            (true, false) if mol.atom(AtomIdx(y)).element == Element::H => {
                std::cmp::Ordering::Equal
            }
            (false, true) if mol.atom(AtomIdx(x)).element == Element::H => {
                std::cmp::Ordering::Equal
            }
            (true, false) => std::cmp::Ordering::Less,
            (false, true) => std::cmp::Ordering::Greater,
            (false, false) => compare_branches(mol, center, AtomIdx(x), AtomIdx(y)),
        };
        let mut odd = false;
        for i in 0..4 {
            for j in i + 1..4 {
                match compare(order[i], order[j]) {
                    std::cmp::Ordering::Equal => return None,
                    std::cmp::Ordering::Greater => odd = !odd,
                    std::cmp::Ordering::Less => {}
                }
            }
        }
        Some(clockwise ^ odd)
    }
    matches!((parity(mol, a), parity(mol, b)), (Some(x), Some(y)) if x != y)
}

fn ring_holds_other_stereo_element(mol: &Molecule, end: AtomIdx, a: AtomIdx, b: AtomIdx) -> bool {
    // Shortest path a -> b that avoids `end`: with `end`, the ring the
    // double bond hangs from.
    let n = mol.atom_count();
    let mut prev = vec![u32::MAX; n];
    let mut seen = vec![false; n];
    seen[end.0 as usize] = true;
    seen[a.0 as usize] = true;
    let mut queue = std::collections::VecDeque::from([a]);
    let mut found = false;
    while let Some(x) = queue.pop_front() {
        if x == b {
            found = true;
            break;
        }
        for (nb, bond) in mol.neighbors(x) {
            if mol.bond(bond).order == BondOrder::Dative || seen[nb.0 as usize] {
                continue;
            }
            seen[nb.0 as usize] = true;
            prev[nb.0 as usize] = x.0;
            queue.push_back(nb);
        }
    }
    if !found {
        return false;
    }
    let mut ring = vec![b];
    let mut x = b;
    while x != a {
        x = AtomIdx(prev[x.0 as usize]);
        ring.push(x);
    }
    ring.iter().any(|&x| {
        mol.atom(x).chirality.is_tetrahedral()
            || mol.neighbors(x).any(|(nb, bond)| {
                mol.bond(bond).order == BondOrder::Double
                    // A fused aromatic or other small-ring bond may leave the
                    // selected shortest path without being a stereo element.
                    && !in_ring_smaller_than(mol, bond, 8)
                    && !ring.contains(&nb)
                    && nb != end
                    && mol.neighbors(nb).count() > 1
            })
    })
}

fn coord3d(
    coords: &[(f64, f64, f64)],
    idx: AtomIdx,
) -> Result<(f64, f64, f64), EzDirectionRejectionReason> {
    let p = coords
        .get(idx.0 as usize)
        .copied()
        .ok_or(EzDirectionRejectionReason::MissingCoordinate)?;
    if !p.0.is_finite() || !p.1.is_finite() || !p.2.is_finite() {
        return Err(EzDirectionRejectionReason::NonFiniteCoordinate);
    }
    Ok(p)
}

fn sub3d(a: (f64, f64, f64), b: (f64, f64, f64)) -> (f64, f64, f64) {
    (a.0 - b.0, a.1 - b.1, a.2 - b.2)
}

fn dot3d(a: (f64, f64, f64), b: (f64, f64, f64)) -> f64 {
    a.0 * b.0 + a.1 * b.1 + a.2 * b.2
}

/// Resolve one alkene end's carrier substituent bond and geometric side.
///
/// `subs` has already been checked non-empty and at most 2 elements by the
/// caller. When there are 2 substituents and they are topologically
/// equivalent (per [`compare_branches`], used here purely as a symmetric
/// equality oracle -- never to rank/choose a "winner", so this stays
/// CIP-*independent* in the sense that matters: no substituent is ever
/// preferred by priority), the end contributes no stereogenic signal at all.
/// Otherwise, candidates are tried in adjacency order (never CIP rank,
/// matching [`crate::stereo2d_local`]'s own precedent): a candidate already
/// claimed by an existing wedge/hash bond or an unrelated pre-existing
/// `bond_direction` stash is skipped in favor of its sibling (fixture: a
/// tetrahedral wedge on the OTHER substituent of a tri-substituted alkene
/// end must not block this end's direction); a candidate lying on the
/// double-bond axis (collinear) or with a missing/non-finite coordinate is
/// likewise skipped in favor of a sibling when one exists.
fn resolve_end(
    mol: &Molecule,
    coords: &[(f64, f64)],
    end: AtomIdx,
    subs: &[(AtomIdx, BondIdx)],
    axis_origin: (f64, f64),
    axis: (f64, f64),
) -> EndOutcome {
    if subs.len() == 2
        && equivalent_substituents(mol, end, subs[0].0, subs[1].0)
        && !branch_ez::branches_differ_by_ez(mol, coords, end, subs[0].0, subs[1].0)
    {
        return EndOutcome::NonStereogenic;
    }

    let mut first_geometry_failure: Option<EzDirectionRejectionReason> = None;
    // A wedge/hash bond (tetrahedral notation in its `order`) can still carry
    // the direction in the separate `bond_direction` slot, which every E/Z
    // reader prefers over a literal `Up`/`Down` order; it is only used when
    // no plain bond will do (RDKit draws a wedge from a ring stereocentre to
    // an alkene carbon that has no other substituent).
    let mut ordered: Vec<(AtomIdx, BondIdx)> = subs.to_vec();
    ordered.sort_by_key(|&(_, b)| matches!(mol.bond(b).order, BondOrder::Up | BondOrder::Down));
    for &(sub_atom, sub_bond) in &ordered {
        if mol.bond_direction(sub_bond).is_some() {
            continue; // already occupied by an unrelated pre-existing stash
        }
        match coord(coords, sub_atom) {
            Err(reason) => {
                first_geometry_failure.get_or_insert(reason);
                continue;
            }
            Ok((sx, sy)) => {
                let side = cross2d(axis.0, axis.1, sx - axis_origin.0, sy - axis_origin.1);
                if side.abs() < AXIS_EPS {
                    first_geometry_failure
                        .get_or_insert(EzDirectionRejectionReason::DegenerateGeometry);
                    continue; // substituent lies on the double-bond axis
                }
                return EndOutcome::Resolved(sub_bond, side > 0.0);
            }
        }
    }
    match first_geometry_failure {
        Some(reason) => EndOutcome::Failed(reason),
        // Every candidate was skipped for occupancy reasons (an unrelated
        // stash), never for a geometry reason.
        None => EndOutcome::Failed(EzDirectionRejectionReason::CarrierConflict),
    }
}

// ---------------------------------------------------------------------------
// Small geometry/topology helpers
// ---------------------------------------------------------------------------

/// True when `bond` lies on a ring of fewer than `size` atoms: a path of at
/// most `size - 2` other bonds joins its endpoints.
fn in_ring_smaller_than(mol: &Molecule, bond: BondIdx, size: usize) -> bool {
    const INLINE: usize = 32;
    let (start, goal) = (mol.bond(bond).atom1, mol.bond(bond).atom2);
    // The queue is also the complete visited list. Small neighborhoods need
    // no heap allocation; larger ones keep hashed membership before spilling.
    let mut queue: smallvec::SmallVec<[AtomIdx; INLINE]> = smallvec::smallvec![start];
    let mut overflow_seen: Option<HashSet<AtomIdx>> = None;
    let mut begin = 0;
    for _ in 0..size.saturating_sub(2) {
        let end = queue.len();
        for i in begin..end {
            let a = queue[i];
            for (nb, bi) in mol.neighbors(a) {
                if bi == bond {
                    continue;
                }
                if nb == goal {
                    return true;
                }
                let fresh = match &mut overflow_seen {
                    Some(seen) => seen.insert(nb),
                    None => {
                        if queue.contains(&nb) {
                            false
                        } else {
                            if queue.len() == INLINE {
                                let mut seen: HashSet<_> = queue.iter().copied().collect();
                                seen.insert(nb);
                                overflow_seen = Some(seen);
                            }
                            true
                        }
                    }
                };
                if fresh {
                    queue.push(nb);
                }
            }
        }
        begin = end;
        if begin == queue.len() {
            break;
        }
    }
    false
}

/// A second double bond makes a linear cumulene, except on a phosphorus
/// with three neighbors: in `C/N=P(/C)=S` the P=N bond keeps its cis/trans.
fn is_cumulated(mol: &Molecule, atom: AtomIdx, exclude: BondIdx) -> bool {
    has_other_double_bond(mol, atom, exclude)
        && !(mol.atom(atom).element == chematic_core::Element::P && mol.degree(atom) >= 3)
}

fn has_other_double_bond(mol: &Molecule, atom: AtomIdx, exclude: BondIdx) -> bool {
    mol.neighbors(atom)
        .any(|(_, bidx)| bidx != exclude && mol.bond(bidx).order == BondOrder::Double)
}

/// Sigma substituents of `end`, excluding the double bond's other atom.
/// A coordinate/dative bond is not a substituent that can define E/Z:
/// otherwise C=[O]->[Na] acquires a fictitious direction from its 2D drawing.
fn substituents(mol: &Molecule, end: AtomIdx, other_end: AtomIdx) -> Vec<(AtomIdx, BondIdx)> {
    mol.neighbors(end)
        .filter(|&(nb, bidx)| {
            nb != other_end
                && !matches!(mol.bond(bidx).order, BondOrder::Double | BondOrder::Dative)
        })
        .collect()
}

/// A finite `(x, y)` coordinate for `idx`, or the specific reason it isn't
/// usable.
fn coord(coords: &[(f64, f64)], idx: AtomIdx) -> Result<(f64, f64), EzDirectionRejectionReason> {
    let (x, y) = coords
        .get(idx.0 as usize)
        .copied()
        .ok_or(EzDirectionRejectionReason::MissingCoordinate)?;
    if !x.is_finite() || !y.is_finite() {
        return Err(EzDirectionRejectionReason::NonFiniteCoordinate);
    }
    Ok((x, y))
}

/// 2D cross product scalar: `vx*uy - vy*ux`. Same convention as
/// `crate::stereo2d`'s private helper of the same name/shape (not shared
/// directly -- that one is private to a different module -- but
/// deliberately identical so both engines agree on what "side" means).
fn cross2d(vx: f64, vy: f64, ux: f64, uy: f64) -> f64 {
    vx * uy - vy * ux
}

/// Which literal `BondOrder` (`Up`/`Down`) to store on a bond so that
/// reading it back "from `alkene_end`'s side" (the same
/// `bond.atom1 == alkene_end` convention `chematic_chem::cip::substituent_is_up`
/// uses) yields `want_up`. Reimplemented locally (chematic-perception cannot
/// depend on chematic-smiles/chematic-chem for production code -- see the
/// crate dependency graph in the workspace `CLAUDE.md`) but verified to
/// match `chematic_chem::cip::substituent_is_up`'s convention exactly by
/// direct algebraic inversion of its match arms, not by inspection alone.
fn direction_for_up(bond_atom1: AtomIdx, alkene_end: AtomIdx, want_up: bool) -> BondOrder {
    if (bond_atom1 == alkene_end) == want_up {
        BondOrder::Up
    } else {
        BondOrder::Down
    }
}

#[cfg(test)]
mod tests;

#[cfg(test)]
#[path = "stereo2d_ez_empty_tests.rs"]
mod empty_double_tests;

#[cfg(test)]
#[path = "stereo2d_ez_inactive_tests.rs"]
mod inactive_double_tests;

#[cfg(test)]
#[path = "stereo2d_ez_ring_queue_tests.rs"]
mod ring_queue_tests;
