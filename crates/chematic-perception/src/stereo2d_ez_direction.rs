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

use crate::aromaticity::{AromaticityModel, assign_aromaticity};
use crate::cip_priority::compare_branches;
use chematic_core::{AtomIdx, BondIdx, BondOrder, Chirality, Element, Molecule, STEREO_H_SENTINEL};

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
    /// Zero-length double bond, collinear substituent geometry, or nearly
    /// orthogonal 3D substituent planes without a stable E/Z assignment.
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
/// Nearly orthogonal substituent planes are left unspecified.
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
    let aromaticity = assign_aromaticity(mol);
    let mut outcomes = HashMap::with_capacity(double_bonds.len());
    for &bidx in double_bonds {
        let outcome = classify_double_bond_geometry(
            mol,
            geometry,
            bidx,
            explicitly_unspecified,
            &aromaticity,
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
        aromaticity,
    )
}

fn classify_double_bond_geometry(
    mol: &Molecule,
    geometry: EzGeometry<'_>,
    bond_idx: BondIdx,
    explicitly_unspecified: &HashSet<BondIdx>,
    aromaticity: &AromaticityModel,
) -> EzOutcome {
    let bond = mol.bond(bond_idx);
    debug_assert_eq!(bond.order, BondOrder::Double);
    let a1 = bond.atom1;
    let a2 = bond.atom2;

    // A Kekulé aromatic-ring bond has no cis/trans isomerism at all (see
    // module docs) -- checked first, ahead of every other classification,
    // since an aromatic bond is never a candidate regardless of what its
    // topology or geometry otherwise look like.
    if aromaticity.is_bond_aromatic(bond_idx) {
        return EzOutcome::NotRequested;
    }

    // A double bond in a ring of fewer than eight atoms is held cis by the
    // ring, so its drawn geometry carries no stereo (RDKit's
    // `shouldDetectDoubleBondStereo`, used when reading MOL blocks).
    if in_ring_smaller_than(mol, bond_idx, 8) {
        return EzOutcome::NotRequested;
    }

    // Cumulated pi system (allene/cumulene): an endpoint with another double
    // bond besides this one. Checked before the terminal-alkene check so a
    // cumulated system is reported as UnsupportedTopology, never silently
    // folded into "not stereogenic" -- its real (orthogonal-plane) geometry
    // is a fundamentally different shape 2D coordinates in one plane can't
    // represent, not merely "no substituent here".
    if has_other_double_bond(mol, a1, bond_idx) || has_other_double_bond(mol, a2, bond_idx) {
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
    let end1 = resolve_end_3d(mol, coords, a1, subs_a1, p1, axis, axis_sq);
    let end2 = resolve_end_3d(mol, coords, a2, subs_a2, p2, axis, axis_sq);
    match (end1, end2) {
        (Err(e1), Err(e2)) => (e1, e2),
        (Err(e), Ok(_)) | (Ok(_), Err(e)) => (e, e),
        (Ok((b1, v1)), Ok((b2, v2))) => {
            let cosine = dot3d(v1, v2) / (dot3d(v1, v1) * dot3d(v2, v2)).sqrt();
            if cosine.abs() < 0.25 {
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
        let vector = sub3d(p, origin);
        let projection = dot3d(vector, axis) / axis_sq;
        let transverse = (
            vector.0 - projection * axis.0,
            vector.1 - projection * axis.1,
            vector.2 - projection * axis.2,
        );
        if dot3d(transverse, transverse) < AXIS_EPS * AXIS_EPS {
            first_failure.get_or_insert(EzDirectionRejectionReason::DegenerateGeometry);
            continue;
        }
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
    fn path(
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
    let (Some((aa, ab)), Some((ba, bb))) = (path(mol, end, a), path(mol, end, b)) else {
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
        let geometry = |atoms: &[AtomIdx]| -> Option<bool> {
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
        };
        let (Some(x), Some(y)) = (geometry(&aa), geometry(&ba)) else {
            return false;
        };
        different |= x != y;
    }
    different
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
        && !ring_holds_other_stereo_element(mol, end, a, b)
        && !opposite_distinct_tetrahedral_roots(mol, a, b)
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
    if subs.len() == 2 && equivalent_substituents(mol, end, subs[0].0, subs[1].0) {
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
mod tests {
    use super::*;
    use crate::stereo2d::cip_ez_descriptor;
    use chematic_core::{Atom, CipCode, Element, MoleculeBuilder};

    /// Read a substituent's "up"-ness back the same way
    /// `chematic_chem::cip::substituent_is_up` does (literal `Up`/`Down`
    /// bond order, or the `bond_direction` stash), so tests can verify this
    /// module's convention round-trips to the same Z/E verdict the legacy
    /// CIP engine (`cip_ez_descriptor`) computes directly from the same
    /// coordinates -- without chematic-perception depending on
    /// chematic-chem.
    fn stored_is_up(mol: &Molecule, alkene_end: AtomIdx, sub_bond: BondIdx) -> Option<bool> {
        let bond = mol.bond(sub_bond);
        let effective = mol.bond_direction(sub_bond).unwrap_or(bond.order);
        match effective {
            BondOrder::Up => Some(bond.atom1 == alkene_end),
            BondOrder::Down => Some(bond.atom1 != alkene_end),
            _ => None,
        }
    }

    /// but-2-ene skeleton (`Me0-C1=C2-Me3`) with the given 2D layout,
    /// returning `(mol, coords, double_bond_idx)`.
    fn but2ene(
        c0: (f64, f64),
        c1: (f64, f64),
        c2: (f64, f64),
        c3: (f64, f64),
    ) -> (Molecule, Vec<(f64, f64)>, BondIdx) {
        let mut b = MoleculeBuilder::new();
        let m0 = b.add_atom(Atom::new(Element::C));
        let m1 = b.add_atom(Atom::new(Element::C));
        let m2 = b.add_atom(Atom::new(Element::C));
        let m3 = b.add_atom(Atom::new(Element::C));
        b.add_bond(m0, m1, BondOrder::Single).unwrap();
        let db = b.add_bond(m1, m2, BondOrder::Double).unwrap();
        b.add_bond(m2, m3, BondOrder::Single).unwrap();
        (b.build(), vec![c0, c1, c2, c3], db)
    }

    #[test]
    fn z_but2ene_assigns_and_matches_legacy_cip_engine() {
        // Same coordinates as `stereo2d::tests::test_ez_but2ene_z`.
        let (mut mol, coords, db) = but2ene((-0.866, 0.5), (0.0, 0.0), (1.5, 0.0), (2.366, 0.5));
        let legacy = cip_ez_descriptor(&mol, db, &coords);
        assert_eq!(legacy, Some(CipCode::Z));

        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert!(diagnostics.is_empty(), "{diagnostics:?}");

        let bond = mol.bond(db);
        let (c1, c2) = (bond.atom1, bond.atom2);
        let sub1 = mol.bond_between(c1, AtomIdx(0)).unwrap().0;
        let sub2 = mol.bond_between(c2, AtomIdx(3)).unwrap().0;
        assert!(mol.bond_direction(sub1).is_some());
        assert!(mol.bond_direction(sub2).is_some());
        let up1 = stored_is_up(&mol, c1, sub1).unwrap();
        let up2 = stored_is_up(&mol, c2, sub2).unwrap();
        let reconstructed = if up1 == up2 { CipCode::Z } else { CipCode::E };
        assert_eq!(
            reconstructed,
            legacy.unwrap(),
            "direction convention must reproduce the legacy CIP engine's own Z/E verdict"
        );
        // The double bond's own order is never touched.
        assert_eq!(mol.bond(db).order, BondOrder::Double);
    }

    #[test]
    fn e_but2ene_assigns_and_matches_legacy_cip_engine() {
        let (mut mol, coords, db) = but2ene((-0.866, 0.5), (0.0, 0.0), (1.5, 0.0), (2.366, -0.5));
        let legacy = cip_ez_descriptor(&mol, db, &coords);
        assert_eq!(legacy, Some(CipCode::E));

        apply_ez_directions_from_2d(&mut mol, &coords);
        let bond = mol.bond(db);
        let (c1, c2) = (bond.atom1, bond.atom2);
        let sub1 = mol.bond_between(c1, AtomIdx(0)).unwrap().0;
        let sub2 = mol.bond_between(c2, AtomIdx(3)).unwrap().0;
        let up1 = stored_is_up(&mol, c1, sub1).unwrap();
        let up2 = stored_is_up(&mol, c2, sub2).unwrap();
        let reconstructed = if up1 == up2 { CipCode::Z } else { CipCode::E };
        assert_eq!(reconstructed, legacy.unwrap());
    }

    #[test]
    fn terminal_alkene_not_requested() {
        // CH2=CH-CH3 (propene): one end (=CH2) has zero non-double-bond
        // heavy-atom substituents.
        let mut b = MoleculeBuilder::new();
        let c0 = b.add_atom(Atom::new(Element::C)); // =CH2
        let c1 = b.add_atom(Atom::new(Element::C));
        let c2 = b.add_atom(Atom::new(Element::C)); // methyl
        b.add_bond(c0, c1, BondOrder::Double).unwrap();
        b.add_bond(c1, c2, BondOrder::Single).unwrap();
        let mut mol = b.build();
        let coords = vec![(0.0, 0.0), (1.5, 0.0), (2.366, 0.5)];
        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert!(diagnostics.is_empty());
        assert!(mol.bond_direction(BondIdx(1)).is_none());
    }

    #[test]
    fn carbonyl_not_requested() {
        // CH3-CH=O: the oxygen end has zero non-double-bond substituents.
        let mut b = MoleculeBuilder::new();
        let c0 = b.add_atom(Atom::new(Element::C));
        let c1 = b.add_atom(Atom::new(Element::C));
        let o = b.add_atom(Atom::new(Element::O));
        b.add_bond(c0, c1, BondOrder::Single).unwrap();
        b.add_bond(c1, o, BondOrder::Double).unwrap();
        let mut mol = b.build();
        let coords = vec![(-1.0, 0.0), (0.0, 0.0), (0.5, 1.0)];
        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert!(diagnostics.is_empty());
    }

    #[test]
    fn carbonyl_dative_attachment_does_not_create_ez_stereo() {
        // RDKit-written V3000 for CC(N)=[O]->[Na]: the oxygen-to-sodium
        // coordinate bond must not make the carbonyl oxygen an E/Z terminus.
        let mut b = MoleculeBuilder::new();
        let methyl = b.add_atom(Atom::new(Element::C));
        let carbonyl = b.add_atom(Atom::new(Element::C));
        let amine = b.add_atom(Atom::new(Element::N));
        let oxygen = b.add_atom(Atom::new(Element::O));
        let sodium = b.add_atom(Atom::new(Element::NA));
        let methyl_bond = b.add_bond(methyl, carbonyl, BondOrder::Single).unwrap();
        let amine_bond = b.add_bond(carbonyl, amine, BondOrder::Single).unwrap();
        b.add_bond(carbonyl, oxygen, BondOrder::Double).unwrap();
        let dative_bond = b.add_bond(oxygen, sodium, BondOrder::Dative).unwrap();
        let mut mol = b.build();
        let coords = vec![
            (-1.818653, 0.75),
            (-0.519615, 0.0),
            (-0.519615, -1.5),
            (0.779423, 0.75),
            (2.078461, 0.0),
        ];
        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert!(diagnostics.is_empty());
        for bond in [methyl_bond, amine_bond, dative_bond] {
            assert_eq!(mol.bond_direction(bond), None);
        }

        // The same topology gate is shared by 3D conformer perception.
        let mut from_3d = mol.clone();
        let coords_3d: Vec<_> = coords.iter().map(|&(x, y)| (x, y, 0.0)).collect();
        let diagnostics_3d = apply_ez_directions_from_3d(&mut from_3d, &coords_3d);
        assert!(diagnostics_3d.is_empty());
        for bond in [methyl_bond, amine_bond, dative_bond] {
            assert_eq!(from_3d.bond_direction(bond), None);
        }
    }

    #[test]
    fn equivalent_substituents_not_requested() {
        // (CH3)2C=CH-CH3, 2-methyl-2-butene: the disubstituted end carries
        // two plain, topologically-identical methyl groups -- confirmed
        // against a live RDKit 2026.03.3 oracle (B0 diagnosis) to set NO
        // BondDir/Stereo and print NO `/`/`\` at all, matching this
        // assertion.
        let mut b = MoleculeBuilder::new();
        let center = b.add_atom(Atom::new(Element::C));
        let me_a = b.add_atom(Atom::new(Element::C));
        let me_b = b.add_atom(Atom::new(Element::C));
        let ch = b.add_atom(Atom::new(Element::C));
        let me_c = b.add_atom(Atom::new(Element::C));
        b.add_bond(center, me_a, BondOrder::Single).unwrap();
        b.add_bond(center, me_b, BondOrder::Single).unwrap();
        let db = b.add_bond(center, ch, BondOrder::Double).unwrap();
        b.add_bond(ch, me_c, BondOrder::Single).unwrap();
        let mut mol = b.build();
        let coords = vec![
            (0.0, 0.0),
            (-0.866, 0.5),
            (-0.866, -0.5),
            (1.5, 0.0),
            (2.366, 0.5),
        ];
        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert!(diagnostics.is_empty(), "{diagnostics:?}");
        for bidx in 0..mol.bond_count() {
            assert!(mol.bond_direction(BondIdx(bidx as u32)).is_none());
        }
        let _ = db;
    }

    #[test]
    fn alkene_branches_distinguish_opposite_tetrahedral_roots() {
        // Both branches have the same atom graph. Their configurations differ
        // only in the first example: swapping the branch ligand order reverses
        // the meaning of an otherwise identical @ marker.
        for (smi, equivalent) in [
            (r"CC=C([C@H](Cl)C)[C@H](C)Cl", false),
            (r"CC=C([C@H](Cl)C)[C@@H](C)Cl", true),
            (r"CC=C(C(Cl)C)C(Cl)C", true),
        ] {
            let original = chematic_smiles::parse(smi).unwrap();
            let n = original.atom_count();
            for shift in 0..n {
                let order: Vec<_> = (0..n).map(|i| AtomIdx(((i + shift) % n) as u32)).collect();
                let mol = original.renumber_atoms(&order).unwrap();
                let (_, db) = mol
                    .bonds()
                    .find(|(_, b)| b.order == BondOrder::Double)
                    .unwrap();
                let end = [db.atom1, db.atom2]
                    .into_iter()
                    .find(|&idx| mol.neighbors(idx).count() == 3)
                    .unwrap();
                let other = if end == db.atom1 { db.atom2 } else { db.atom1 };
                let subs: Vec<_> = mol
                    .neighbors(end)
                    .filter(|(idx, _)| *idx != other)
                    .collect();
                assert_eq!(subs.len(), 2);
                assert_eq!(
                    equivalent_substituents(&mol, end, subs[0].0, subs[1].0),
                    equivalent,
                    "{smi}"
                );
            }
        }
    }

    #[test]
    fn linear_alkene_branches_require_distinct_unambiguous_3d_geometry() {
        let mut b = MoleculeBuilder::new();
        let atoms: Vec<_> = (0..10).map(|_| b.add_atom(Atom::new(Element::C))).collect();
        let a = b.add_bond(atoms[0], atoms[1], BondOrder::Single).unwrap();
        b.add_bond(atoms[1], atoms[2], BondOrder::Single).unwrap();
        let double_a = b.add_bond(atoms[2], atoms[3], BondOrder::Double).unwrap();
        b.add_bond(atoms[3], atoms[4], BondOrder::Single).unwrap();
        let bb = b.add_bond(atoms[0], atoms[5], BondOrder::Single).unwrap();
        b.add_bond(atoms[5], atoms[6], BondOrder::Single).unwrap();
        b.add_bond(atoms[6], atoms[7], BondOrder::Double).unwrap();
        b.add_bond(atoms[7], atoms[8], BondOrder::Single).unwrap();
        b.add_bond(atoms[0], atoms[9], BondOrder::Double).unwrap();
        let mol = b.build();
        let mut xyz = vec![
            (0., 0., 0.),
            (1., 2., 0.),
            (1., 1., 0.),
            (2., 1., 0.),
            (2., 2., 0.),
            (1., -2., 0.),
            (1., -1., 0.),
            (2., -1., 0.),
            (2., 0., 0.),
            (0., 0., 1.),
        ];
        let check = |mol: &Molecule, coords: &[(f64, f64, f64)]| {
            linear_alkene_arms_differ_3d(mol, coords, atoms[0], (atoms[1], a), (atoms[5], bb))
        };
        assert!(check(&mol, &xyz));
        let rotated: Vec<_> = xyz
            .iter()
            .map(|&(x, y, z)| (z + 8., x - 2., y + 3.))
            .collect();
        assert!(check(&mol, &rotated));
        let mut unknown = mol.clone();
        unknown.set_bond_stereo_unspecified(double_a);
        assert!(!check(&unknown, &xyz));
        xyz[8].1 = -2.; // Both internal double bonds now have the same geometry.
        assert!(!check(&mol, &xyz));
        xyz[8].1 = -1.; // A collinear substituent cannot define E/Z.
        assert!(!check(&mol, &xyz));
    }

    #[test]
    fn trisubstituted_alkene_assigns() {
        // Cl(Br)C=CH-CH3: one end has two DIFFERENT substituents (Cl, Br) --
        // must resolve to whichever is eligible, not abstain merely because
        // there are two candidates.
        let mut b = MoleculeBuilder::new();
        let center = b.add_atom(Atom::new(Element::C));
        let cl = b.add_atom(Atom::new(Element::CL));
        let br = b.add_atom(Atom::new(Element::BR));
        let ch = b.add_atom(Atom::new(Element::C));
        let me = b.add_atom(Atom::new(Element::C));
        b.add_bond(center, cl, BondOrder::Single).unwrap();
        b.add_bond(center, br, BondOrder::Single).unwrap();
        b.add_bond(center, ch, BondOrder::Double).unwrap();
        b.add_bond(ch, me, BondOrder::Single).unwrap();
        let mut mol = b.build();
        let coords = vec![
            (0.0, 0.0),
            (-0.866, 0.5),
            (-0.866, -0.5),
            (1.5, 0.0),
            (2.366, 0.5),
        ];
        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert!(diagnostics.is_empty(), "{diagnostics:?}");
        let has_direction =
            (0..mol.bond_count()).any(|i| mol.bond_direction(BondIdx(i as u32)).is_some());
        assert!(has_direction);
    }

    #[test]
    fn missing_coordinate_rejected() {
        let (mut mol, mut coords, _db) =
            but2ene((-0.866, 0.5), (0.0, 0.0), (1.5, 0.0), (2.366, 0.5));
        coords.truncate(3); // drop the last substituent's coordinate
        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert_eq!(diagnostics.len(), 1);
        assert_eq!(
            diagnostics[0].reason,
            EzDirectionRejectionReason::MissingCoordinate
        );
        for bidx in 0..mol.bond_count() {
            assert!(mol.bond_direction(BondIdx(bidx as u32)).is_none());
        }
    }

    #[test]
    fn non_finite_coordinate_rejected() {
        let (mut mol, coords, _db) =
            but2ene((-0.866, 0.5), (0.0, 0.0), (1.5, 0.0), (f64::NAN, 0.5));
        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert_eq!(diagnostics.len(), 1);
        assert_eq!(
            diagnostics[0].reason,
            EzDirectionRejectionReason::NonFiniteCoordinate
        );
    }

    #[test]
    fn zero_length_double_bond_rejected() {
        // Both alkene atoms placed at the exact same point.
        let (mut mol, coords, _db) = but2ene((-0.866, 0.5), (0.0, 0.0), (0.0, 0.0), (2.366, 0.5));
        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert_eq!(diagnostics.len(), 1);
        assert_eq!(
            diagnostics[0].reason,
            EzDirectionRejectionReason::DegenerateGeometry
        );
    }

    #[test]
    fn collinear_substituent_and_all_or_nothing() {
        // Mono-substituted end (Me0) placed exactly on the double-bond axis
        // (same y as both alkene carbons): geometrically ambiguous, and
        // with no sibling substituent to fall back to. The OTHER end (Me3)
        // has perfectly good geometry -- it must NOT get a direction either
        // (all-or-nothing per double bond).
        let (mut mol, coords, db) = but2ene((-1.0, 0.0), (0.0, 0.0), (1.5, 0.0), (2.366, 0.5));
        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert_eq!(diagnostics.len(), 1);
        assert_eq!(
            diagnostics[0].reason,
            EzDirectionRejectionReason::DegenerateGeometry
        );
        let bond = mol.bond(db);
        let sub2 = mol.bond_between(bond.atom2, AtomIdx(3)).unwrap().0;
        assert!(
            mol.bond_direction(sub2).is_none(),
            "the good end must not get a direction when the other end fails"
        );
    }

    #[test]
    fn explicitly_unspecified_rejected() {
        let (mut mol, coords, db) = but2ene((-0.866, 0.5), (0.0, 0.0), (1.5, 0.0), (2.366, 0.5));
        let mut unspecified = HashSet::new();
        unspecified.insert(db);
        let diagnostics = apply_ez_directions_from_2d_ex(&mut mol, &coords, &unspecified);
        assert_eq!(diagnostics.len(), 1);
        assert_eq!(
            diagnostics[0].reason,
            EzDirectionRejectionReason::ExplicitlyUnspecified
        );
        for bidx in 0..mol.bond_count() {
            assert!(mol.bond_direction(BondIdx(bidx as u32)).is_none());
        }
    }

    #[test]
    fn cumulene_allene_rejected() {
        // H2C=C=CH2 (propa-1,2-diene / allene): central atom has two double
        // bonds. Both double bonds must be rejected as UnsupportedTopology,
        // never silently treated as ordinary (and definitely never
        // assigned a direction from naive 2D coordinates, which cannot
        // represent an allene's orthogonal substituent planes anyway).
        let mut b = MoleculeBuilder::new();
        let t1 = b.add_atom(Atom::new(Element::C));
        let central = b.add_atom(Atom::new(Element::C));
        let t2 = b.add_atom(Atom::new(Element::C));
        let s1 = b.add_atom(Atom::new(Element::C));
        let s2 = b.add_atom(Atom::new(Element::C));
        b.add_bond(t1, central, BondOrder::Double).unwrap();
        b.add_bond(central, t2, BondOrder::Double).unwrap();
        b.add_bond(t1, s1, BondOrder::Single).unwrap();
        b.add_bond(t2, s2, BondOrder::Single).unwrap();
        let mut mol = b.build();
        let coords = vec![(-1.0, 0.0), (0.0, 0.0), (1.0, 0.0), (-1.5, 1.0), (1.5, 1.0)];
        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert_eq!(diagnostics.len(), 2);
        assert!(
            diagnostics
                .iter()
                .all(|d| d.reason == EzDirectionRejectionReason::UnsupportedTopology)
        );
    }

    #[test]
    fn existing_wedge_on_only_candidate_carries_direction_in_side_table() {
        // The ONE substituent bond at an end already carries a literal
        // wedge (RDKit draws the wedge from a ring stereocentre to such an
        // alkene carbon). It becomes the carrier: the direction goes in
        // `bond_direction`, which E/Z readers prefer, and the wedge order
        // itself is left untouched for tetrahedral perception.
        let (mol, coords, db) = but2ene((-0.866, 0.5), (0.0, 0.0), (1.5, 0.0), (2.366, 0.5));
        let bond = mol.bond(db);
        let sub1 = mol.bond_between(bond.atom1, AtomIdx(0)).unwrap().0;
        let mut b = MoleculeBuilder::new();
        for (_, atom) in mol.atoms() {
            b.add_atom(atom.clone());
        }
        for (bidx, bond) in mol.bonds() {
            let order = if bidx == sub1 {
                BondOrder::Up
            } else {
                bond.order
            };
            b.add_bond(bond.atom1, bond.atom2, order).unwrap();
        }
        let mut mol = b.build();

        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert!(diagnostics.is_empty(), "{diagnostics:?}");
        assert_eq!(mol.bond(sub1).order, BondOrder::Up);
        assert!(mol.bond_direction(sub1).is_some());
    }

    #[test]
    fn existing_wedge_on_sibling_falls_back_to_other_substituent() {
        // Trisubstituted end (Cl, Br); Cl's bond is already a literal wedge
        // (unrelated tetrahedral notation elsewhere) -- the E/Z stage must
        // fall back to Br rather than abstaining, and must never touch the
        // Cl bond's order or write anything into its direction stash.
        let mut b = MoleculeBuilder::new();
        let center = b.add_atom(Atom::new(Element::C));
        let cl = b.add_atom(Atom::new(Element::CL));
        let br = b.add_atom(Atom::new(Element::BR));
        let ch = b.add_atom(Atom::new(Element::C));
        let me = b.add_atom(Atom::new(Element::C));
        let cl_bond = b.add_bond(center, cl, BondOrder::Up).unwrap(); // pre-existing wedge
        let br_bond = b.add_bond(center, br, BondOrder::Single).unwrap();
        b.add_bond(center, ch, BondOrder::Double).unwrap();
        b.add_bond(ch, me, BondOrder::Single).unwrap();
        let mut mol = b.build();
        let coords = vec![
            (0.0, 0.0),
            (-0.866, 0.5),
            (-0.866, -0.5),
            (1.5, 0.0),
            (2.366, 0.5),
        ];
        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert!(diagnostics.is_empty(), "{diagnostics:?}");
        assert_eq!(mol.bond(cl_bond).order, BondOrder::Up, "wedge untouched");
        assert!(
            mol.bond_direction(cl_bond).is_none(),
            "must not stash a direction on the wedge bond"
        );
        assert!(
            mol.bond_direction(br_bond).is_some(),
            "must fall back to the sibling substituent"
        );
    }

    #[test]
    fn carbonyl_substituent_does_not_poison_an_adjacent_alkene() {
        // An enone has a pi bond next to the alkene, but its C=O cannot carry
        // E/Z.  It must not trigger the shared-carrier quarantine intended
        // for two *stereogenic* conjugated alkenes.  This is the minimal
        // topology behind the remaining RDKit MOL round-trip residuals.
        let mut b = MoleculeBuilder::new();
        let left = b.add_atom(Atom::new(Element::C));
        let f = b.add_atom(Atom::new(Element::F));
        let cl = b.add_atom(Atom::new(Element::CL));
        let right = b.add_atom(Atom::new(Element::C));
        let methyl = b.add_atom(Atom::new(Element::C));
        let carbonyl_c = b.add_atom(Atom::new(Element::C));
        let oxygen = b.add_atom(Atom::new(Element::O));
        let db = b.add_bond(left, right, BondOrder::Double).unwrap();
        b.add_bond(left, f, BondOrder::Single).unwrap();
        b.add_bond(left, cl, BondOrder::Single).unwrap();
        b.add_bond(right, methyl, BondOrder::Single).unwrap();
        b.add_bond(right, carbonyl_c, BondOrder::Single).unwrap();
        b.add_bond(carbonyl_c, oxygen, BondOrder::Double).unwrap();
        let mut mol = b.build();
        let coords = vec![
            (0.0, 0.0),   // left
            (-0.8, 0.6),  // F
            (-0.8, -0.6), // Cl
            (1.5, 0.0),   // right
            (2.3, -0.6),  // methyl
            (2.3, 0.6),   // carbonyl C
            (3.3, 0.6),   // O
        ];

        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert!(diagnostics.is_empty(), "{diagnostics:?}");
        let bond = mol.bond(db);
        let left_carrier = mol.bond_between(bond.atom1, f).unwrap().0;
        let right_carrier = mol.bond_between(bond.atom2, methyl).unwrap().0;
        assert!(mol.bond_direction(left_carrier).is_some());
        assert!(mol.bond_direction(right_carrier).is_some());
    }

    #[test]
    fn conjugated_diene_shared_bond_agrees() {
        // (2E,4E)-hexa-2,4-diene, standard all-anti zigzag layout: the
        // middle single bond (Cb-Cc) is simultaneously the carrier
        // candidate for BOTH double bonds. Hand-verified: both bonds'
        // independent geometric computations require `Down` on the shared
        // bond -- they must agree, not conflict, and both must be Assigned.
        let mut b = MoleculeBuilder::new();
        let me1 = b.add_atom(Atom::new(Element::C));
        let ca = b.add_atom(Atom::new(Element::C));
        let cb = b.add_atom(Atom::new(Element::C));
        let cc = b.add_atom(Atom::new(Element::C));
        let cd = b.add_atom(Atom::new(Element::C));
        let me2 = b.add_atom(Atom::new(Element::C));
        b.add_bond(me1, ca, BondOrder::Single).unwrap();
        let db1 = b.add_bond(ca, cb, BondOrder::Double).unwrap();
        let shared = b.add_bond(cb, cc, BondOrder::Single).unwrap();
        let db2 = b.add_bond(cc, cd, BondOrder::Double).unwrap();
        b.add_bond(cd, me2, BondOrder::Single).unwrap();
        let mut mol = b.build();
        let coords = vec![
            (-2.0, 0.5), // Me1
            (-1.0, 0.0), // Ca
            (0.0, 0.5),  // Cb
            (1.0, 0.0),  // Cc
            (2.0, 0.5),  // Cd
            (3.0, 0.0),  // Me2
        ];
        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert!(diagnostics.is_empty(), "{diagnostics:?}");
        assert_eq!(mol.bond_direction(shared), Some(BondOrder::Down));
        let _ = (db1, db2);
    }

    #[test]
    fn conjugated_diene_shared_bond_conflict_is_reconciled() {
        // The two double bonds computed independently want opposite values
        // on the shared Cb-Cc bond. Flipping both carriers of one of them
        // keeps its geometry, so both are kept: Ca=Cb is cis (Me1 and Cc
        // above the axis) and Cc=Cd is trans (Cb left, Me2 right).
        let mut b = MoleculeBuilder::new();
        let me1 = b.add_atom(Atom::new(Element::C));
        let ca = b.add_atom(Atom::new(Element::C));
        let cb = b.add_atom(Atom::new(Element::C));
        let cc = b.add_atom(Atom::new(Element::C));
        let cd = b.add_atom(Atom::new(Element::C));
        let me2 = b.add_atom(Atom::new(Element::C));
        let c1 = b.add_bond(me1, ca, BondOrder::Single).unwrap();
        b.add_bond(ca, cb, BondOrder::Double).unwrap();
        let shared = b.add_bond(cb, cc, BondOrder::Single).unwrap();
        b.add_bond(cc, cd, BondOrder::Double).unwrap();
        let c2 = b.add_bond(cd, me2, BondOrder::Single).unwrap();
        let mut mol = b.build();
        let coords = vec![
            (-1.0, 1.0), // Me1
            (0.0, 0.0),  // Ca
            (1.0, 0.0),  // Cb
            (2.0, 1.0),  // Cc
            (2.0, 2.0),  // Cd
            (3.0, 3.0),  // Me2
        ];
        let diagnostics = apply_ez_directions_from_2d_with_diagnostics(&mut mol, &coords);
        assert!(diagnostics.is_empty(), "{diagnostics:?}");
        // "Up" read from the bond's atom1: the far atom is above it.
        let up_from = |bond: BondIdx, end: AtomIdx| {
            let dir = mol.bond_direction(bond).expect("carrier written");
            (mol.bond(bond).atom1 == end) == (dir == BondOrder::Up)
        };
        assert_eq!(up_from(c1, ca), up_from(shared, cb), "Ca=Cb cis");
        assert_ne!(up_from(shared, cc), up_from(c2, cd), "Cc=Cd trans");
    }
}

#[cfg(test)]
#[path = "stereo2d_ez_empty_tests.rs"]
mod empty_double_tests;

#[cfg(test)]
#[path = "stereo2d_ez_inactive_tests.rs"]
mod inactive_double_tests;

#[cfg(test)]
#[path = "stereo2d_ez_ring_queue_tests.rs"]
mod ring_queue_tests;
