//! ECFP (Extended Connectivity Fingerprints) based on the Morgan algorithm.
//!
//! Uses FNV-1a 64-bit hashing for reproducibility and WASM-compatibility.

use chematic_core::{AtomIdx, BondOrder, Molecule, implicit_hcount};
use chematic_perception::find_sssr;
use chematic_perception::with_perceived_aromaticity;
use rustc_hash::FxHashMap;
use smallvec::SmallVec;

use crate::bitvec::BitVec2048;

const FNV_OFFSET: u64 = 14695981039346656037;
const FNV_PRIME: u64 = 1099511628211;

/// Compute the FNV-1a 64-bit hash of `bytes`.
pub(crate) fn fnv1a(bytes: &[u8]) -> u64 {
    let mut h = FNV_OFFSET;
    for &b in bytes {
        h = fnv1a_byte(h, b);
    }
    h
}

#[inline]
fn fnv1a_byte(h: u64, byte: u8) -> u64 {
    (h ^ byte as u64).wrapping_mul(FNV_PRIME)
}

/// Hash one atom's neighbourhood at iteration `r` of the Morgan expansion.
///
/// Byte layout: `[r as u8, self_id (8 bytes), (bond_type (1) ++ nb_id (8))*]`
/// Neighbours are sorted before hashing to make the result order-independent.
pub(crate) fn expand_atom_id(mol: &Molecule, i: usize, r: u32, ids: &[u64]) -> u64 {
    let idx = AtomIdx(i as u32);
    // SmallVec<6>: typical atoms have ≤4 heavy neighbors; avoids heap alloc for ~95% of calls.
    let mut neighbor_info: SmallVec<[(u8, u64); 6]> = mol
        .neighbors(idx)
        .map(|(nb_idx, bond_idx)| {
            (
                bond_type_int(mol.bond(bond_idx).order),
                ids[nb_idx.0 as usize],
            )
        })
        .collect();
    neighbor_info.sort_unstable();

    // Feed the exact byte layout directly into FNV instead of materializing a
    // second SmallVec. This is hot: every atom at every Morgan radius hashes
    // one such record. The byte order and sequence intentionally match the
    // former `[r, self_id, (bond_type, nb_id)*]` buffer exactly.
    let mut hash = fnv1a_byte(FNV_OFFSET, r as u8);
    for byte in ids[i].to_le_bytes() {
        hash = fnv1a_byte(hash, byte);
    }
    for (btype, nb_id) in &neighbor_info {
        hash = fnv1a_byte(hash, *btype);
        for byte in nb_id.to_le_bytes() {
            hash = fnv1a_byte(hash, byte);
        }
    }
    hash
}

type NeighborDescriptor = SmallVec<[(u8, usize); 6]>;

fn neighbor_descriptors(mol: &Molecule) -> Vec<NeighborDescriptor> {
    (0..mol.atom_count())
        .map(|i| {
            mol.neighbors(AtomIdx(i as u32))
                .map(|(nb_idx, bond_idx)| {
                    (bond_type_int(mol.bond(bond_idx).order), nb_idx.0 as usize)
                })
                .collect()
        })
        .collect()
}

#[inline]
fn expand_atom_id_with_descriptors(
    i: usize,
    r: u32,
    ids: &[u64],
    descriptors: &NeighborDescriptor,
) -> u64 {
    let mut neighbor_info: SmallVec<[(u8, u64); 6]> = descriptors
        .iter()
        .map(|&(bond_type, neighbor)| (bond_type, ids[neighbor]))
        .collect();
    neighbor_info.sort_unstable();

    let mut hash = fnv1a_byte(FNV_OFFSET, r as u8);
    for byte in ids[i].to_le_bytes() {
        hash = fnv1a_byte(hash, byte);
    }
    for (btype, nb_id) in &neighbor_info {
        hash = fnv1a_byte(hash, *btype);
        for byte in nb_id.to_le_bytes() {
            hash = fnv1a_byte(hash, byte);
        }
    }
    hash
}

/// Which atom-invariant definition [`initial_atom_id`] (and everything built on
/// it) uses for iteration 0 of the Morgan expansion.
///
/// Only the *atom invariant* is affected — hashing (FNV-1a), environment
/// deduplication, and bit-folding are unchanged in both modes, so neither mode
/// is bit-compatible with RDKit's own Morgan fingerprint bit positions. See
/// [`crate::ecfp::EcfpInvariantMode::RdkitMorgan`] for what it does and does
/// not claim.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum EcfpInvariantMode {
    /// chematic's original invariant: atomic number, degree (counts explicit
    /// H neighbors too), implicit H count, formal charge, ring membership,
    /// aromaticity. Unchanged from every prior release — this is what
    /// [`ecfp`]/[`ecfp4`]/[`ecfp6`]/[`ecfp_with_bitinfo`]/[`morgan_fp_counts`]
    /// have always computed.
    #[default]
    Chematic,
    /// RDKit's default `GetConnectivityInvariants` atom invariant, matching
    /// RDKit's own component set: atomic number, total degree (heavy
    /// neighbors + H, implicit or explicit — RDKit's `getTotalDegree()`),
    /// total H count as a *separate* component, formal charge (full `i8`
    /// range), ring membership, isotope mass delta from the element's
    /// average (IUPAC standard) atomic weight, truncated toward zero — no
    /// aromaticity component. Empirically verified against RDKit
    /// 2026.03.3's `GetConnectivityInvariants` (partition agreement, not raw
    /// hash-value agreement — the two implementations use different hash
    /// functions by construction). This is *atom-invariant* parity only, not
    /// a claim of RDKit fingerprint bit-compatibility — hence "RdkitMorgan",
    /// not "RdkitCompatible": that name is reserved for a possible future
    /// mode that also matches RDKit's hash, environment deduplication, and
    /// folding.
    RdkitMorgan,
}

/// RDKit's `getTotalDegree()`-equivalent: heavy-atom neighbors plus H count
/// (implicit or explicit — RDKit's connectivity invariant uses total degree
/// including Hs as one component, and total H count as a *separate* second
/// component; see `rdkit_total_h_count`). Explicit H atoms are already
/// counted once via `mol.neighbors`, so only `implicit_hcount` is added on
/// top (verified: `[H]C([H])([H])[H]`'s carbon gets the same invariant as
/// plain `C`'s — both total 4).
#[cfg(test)] // Reference for the fused version below.
pub(crate) fn rdkit_total_degree(mol: &Molecule, idx: AtomIdx) -> u16 {
    let atom = mol.atom(idx);
    let graph_degree = mol.neighbors(idx).count() as u16;
    // `implicit_hcount` deliberately returns zero for wildcard atoms because
    // OpenSMILES defines no *implicit* H rule for `*`. RDKit nevertheless
    // includes an explicitly written bracket count (`[*H]`, `[*H2]`) in both
    // total degree and total H, which are the first Morgan invariant inputs.
    let inferred_or_bracket_h = if atom.wildcard {
        atom.hydrogen_count.unwrap_or(0)
    } else {
        implicit_hcount(mol, idx)
    } as u16;
    graph_degree + inferred_or_bracket_h
}

/// RDKit's total H count: implicit H plus any explicit H *atoms* in the
/// graph, combined into one count regardless of how they're spelled
/// (verified: a mixed implicit/explicit-H atom gets the same invariant as
/// its all-implicit or all-explicit spelling of the same total H count).
#[cfg(test)] // Reference for the fused version below.
pub(crate) fn rdkit_total_h_count(mol: &Molecule, idx: AtomIdx) -> u8 {
    let atom = mol.atom(idx);
    let explicit_h = mol
        .neighbors(idx)
        .filter(|&(nb, _)| {
            let neighbor = mol.atom(nb);
            !neighbor.wildcard && neighbor.element.atomic_number() == 1
        })
        .count() as u8;
    let inferred_or_bracket_h = if atom.wildcard {
        atom.hydrogen_count.unwrap_or(0)
    } else {
        implicit_hcount(mol, idx)
    };
    inferred_or_bracket_h.saturating_add(explicit_h)
}

/// [`rdkit_total_degree`] and [`rdkit_total_h_count`] together, with one
/// implicit-H inference and one neighbour pass instead of two of each.
pub(crate) fn rdkit_total_degree_and_h_count(mol: &Molecule, idx: AtomIdx) -> (u16, u8) {
    let atom = mol.atom(idx);
    let inferred_or_bracket_h = if atom.wildcard {
        atom.hydrogen_count.unwrap_or(0)
    } else {
        implicit_hcount(mol, idx)
    };
    let mut graph_degree = 0u16;
    let mut explicit_h = 0u8;
    for (nb, _) in mol.neighbors(idx) {
        graph_degree += 1;
        let neighbor = mol.atom(nb);
        if !neighbor.wildcard && neighbor.element.atomic_number() == 1 {
            explicit_h += 1;
        }
    }
    (
        graph_degree + inferred_or_bracket_h as u16,
        inferred_or_bracket_h.saturating_add(explicit_h),
    )
}

/// Exact `deltaMass` for a given `(atomic_number, mass_number)` isotope, via
/// binary search over [`crate::rdkit_isotope_delta_table::RDKIT_ISOTOPE_DELTA_TABLE`] --
/// a table generated directly from RDKit's own `PeriodicTable`
/// (`scripts/generators/gen_rdkit_isotope_delta_table.py`), covering every isotope
/// RDKit's `GetMassForIsotope` recognizes for every element, not a
/// hand-picked subset. `None` means `(atomic_number, mass_number)` isn't a
/// real isotope RDKit itself recognizes either.
fn rdkit_isotope_delta_for(atomic_number: u8, mass_number: u16) -> Option<i16> {
    use crate::rdkit_isotope_delta_table::RDKIT_ISOTOPE_DELTA_TABLE;
    RDKIT_ISOTOPE_DELTA_TABLE
        .binary_search_by_key(&(atomic_number, mass_number), |&(z, a, _)| (z, a))
        .ok()
        .map(|i| RDKIT_ISOTOPE_DELTA_TABLE[i].2)
}

/// Isotope-mass delta, matching RDKit's actual `getConnectivityInvariants`
/// source (`ichi`/Morgan fingerprint invariant computation): the explicit
/// isotope's exact mass minus the element's average (standard) atomic
/// weight, truncated toward zero — **not** an integer mass-number
/// difference from the most common isotope, which was this function's
/// earlier (incorrect) definition and does not reproduce RDKit's actual
/// rounding behavior (e.g. it would treat carbon-13 as different from
/// unspecified/carbon-12, when RDKit's real mass-based truncation puts all
/// three at delta 0: `13.00335 - 12.011 = 0.992`, which truncates to `0`,
/// not `1`).
///
/// `atom.isotope == None` always gives delta 0, since `Atom::getMass()`
/// itself returns the average atomic weight for an unspecified isotope
/// (confirmed directly, not inferred: RDKit's `C`'s `GetMass()` is `12.011`,
/// not the monoisotopic `12.000`) — so both sides of the subtraction are the
/// same value. An explicit isotope RDKit itself doesn't recognize
/// (`rdkit_isotope_delta_for` returns `None`) also has defined RDKit
/// behavior, confirmed the same way: `Atom::getMass()` falls back to the
/// raw mass number itself (`[500CH4]`'s `GetMass()` is exactly `500.0`, not
/// 0 and not a nearby real isotope's mass), so the delta is
/// `mass_number - average_atomic_weight` — using
/// [`RDKIT_ATOMIC_WEIGHTS`](crate::rdkit_isotope_delta_table::RDKIT_ATOMIC_WEIGHTS)
/// for `average_atomic_weight` here, **not** chematic-core's
/// `Element::atomic_mass()` (a different, monoisotopic quantity — using it
/// would silently reproduce the exact carbon-11-shaped bug this table was
/// built to close, just for a different isotope).
pub(crate) fn rdkit_isotope_delta(mol: &Molecule, idx: AtomIdx) -> i32 {
    use crate::rdkit_isotope_delta_table::RDKIT_ATOMIC_WEIGHTS;

    let atom = mol.atom(idx);
    if atom.wildcard {
        // A dummy atom's mass is 0 with or without an isotope.
        return 0;
    }
    match atom.isotope {
        // RDKit's isotope 0 is "unspecified": the average weight.
        None | Some(0) => 0,
        Some(mass_number) => {
            match rdkit_isotope_delta_for(atom.element.atomic_number(), mass_number) {
                Some(delta) => delta as i32,
                None => {
                    let average = RDKIT_ATOMIC_WEIGHTS[atom.element.atomic_number() as usize];
                    (mass_number as f64 - average) as i32
                }
            }
        }
    }
}

/// Build the pre-chirality invariant byte sequence for `idx` under `mode`.
///
/// `Chematic` mode returns the exact same 6 bytes the pre-mode-aware
/// implementation always produced (byte order, byte count, and values
/// unchanged) — this is what makes [`ecfp`]/[`ecfp4`]/[`ecfp6`]/
/// [`ecfp_with_bitinfo`]/[`morgan_fp_counts`] fully non-regressing.
fn rdkit_connectivity_invariant_bytes(
    mol: &Molecule,
    idx: AtomIdx,
    ring_set: &chematic_perception::RingSet,
) -> SmallVec<[u8; 16]> {
    let atom = mol.atom(idx);
    let mut bytes: SmallVec<[u8; 16]> = SmallVec::new();
    bytes.push(atom.element.atomic_number());
    let (total_degree, total_h) = rdkit_total_degree_and_h_count(mol, idx);
    bytes.extend_from_slice(&total_degree.to_le_bytes());
    bytes.push(total_h);
    // Full i8 range, injective (unlike Chematic mode's `+8` clamp, which
    // collides charges outside roughly -8..+247) — a new public
    // "RdkitMorgan" invariant has no reason to inherit that collision.
    bytes.push(atom.charge as u8);
    bytes.push(ring_set.contains_atom(idx) as u8);
    bytes.extend_from_slice(&rdkit_isotope_delta(mol, idx).to_le_bytes());
    bytes
}

fn invariant_bytes(
    mol: &Molecule,
    idx: AtomIdx,
    ring_set: &chematic_perception::RingSet,
    mode: EcfpInvariantMode,
) -> SmallVec<[u8; 16]> {
    match mode {
        EcfpInvariantMode::Chematic => {
            let atom = mol.atom(idx);
            let charge_adjusted = (atom.charge as i16 + 8).clamp(0, 255) as u8;
            SmallVec::from_slice(&[
                atom.element.atomic_number(),
                mol.neighbors(idx).count().min(255) as u8,
                implicit_hcount(mol, idx),
                charge_adjusted,
                ring_set.contains_atom(idx) as u8,
                atom.aromatic as u8,
            ])
        }
        EcfpInvariantMode::RdkitMorgan => rdkit_connectivity_invariant_bytes(mol, idx, ring_set),
    }
}

/// Compute the FNV-1a atom identifier for iteration 0 of the Morgan algorithm.
///
/// See [`EcfpInvariantMode`] for what `mode` covers. When `use_chirality` is
/// true an extra chirality byte is appended; this preserves bit-compatibility
/// with the default (`use_chirality=false`) fingerprints.
pub(crate) fn initial_atom_id(
    mol: &Molecule,
    idx: AtomIdx,
    ring_set: &chematic_perception::RingSet,
    chirality_bytes: Option<&[u8]>,
    mode: EcfpInvariantMode,
) -> u64 {
    let mut bytes = invariant_bytes(mol, idx, ring_set, mode);
    if let Some(codes) = chirality_bytes {
        bytes.push(codes[idx.0 as usize]);
    }
    fnv1a(&bytes)
}

/// The chirality byte of every atom, independent of the atom order.
///
/// A raw `@`/`@@` tag is relative to the order the neighbours were written in,
/// so a tetrahedral centre is coded by the tag *after* sorting its neighbours
/// by their circular environments, using the smallest radius that tells them
/// apart (the code is then a property of that neighbourhood only). Centres
/// whose neighbours never differ are left uncoded. Allene, square-planar,
/// trigonal-bipyramidal and octahedral centres keep their tag.
pub(crate) fn chirality_bytes(mol: &Molecule, ring_set: &chematic_perception::RingSet) -> Vec<u8> {
    use chematic_core::Chirality;
    let mut codes = vec![0u8; mol.atom_count()];
    let mut centres = Vec::new();
    for (idx, atom) in mol.atoms() {
        let allene = mol.is_allene_stereo(idx);
        codes[idx.0 as usize] = match atom.chirality {
            Chirality::None => 0,
            Chirality::CounterClockwise if allene => 7,
            Chirality::Clockwise if allene => 8,
            Chirality::CounterClockwise | Chirality::Clockwise => {
                centres.push(idx);
                0
            }
            Chirality::SquarePlanar(p) => 3 + p as u8,
            Chirality::SquarePlanarUnnumbered => 6,
            Chirality::TrigonalBipyramidal(p) => 10u8.wrapping_add(p),
            Chirality::Octahedral(p) => 40u8.wrapping_add(p),
        };
    }
    if !centres.is_empty() {
        code_tetrahedral_centres(mol, ring_set, centres, &mut codes);
    }
    codes
}

/// Set `codes` to 1 or 2 for the tetrahedral `centres` of `mol`.
fn code_tetrahedral_centres(
    mol: &Molecule,
    ring_set: &chematic_perception::RingSet,
    mut centres: Vec<AtomIdx>,
    codes: &mut [u8],
) {
    /// Environments stop growing apart long before this in real molecules.
    const MAX_RADIUS: u32 = 16;
    let mut ids: Vec<u64> = (0..mol.atom_count())
        .map(|i| {
            let idx = AtomIdx(i as u32);
            initial_atom_id(mol, idx, ring_set, None, EcfpInvariantMode::Chematic)
        })
        .collect();
    for radius in 1..=MAX_RADIUS {
        let mut found = Vec::new();
        centres.retain(|&idx| match tetrahedral_code(mol, idx, &ids) {
            Some(code) => {
                found.push((idx.0 as usize, code));
                false
            }
            None => true,
        });
        if centres.is_empty() && found.is_empty() {
            return;
        }
        // Centres coded so far tell apart neighbours that differ only in
        // configuration.
        for (i, code) in found {
            codes[i] = code;
            ids[i] = fnv1a(&[&ids[i].to_le_bytes()[..], &[code]].concat());
        }
        if centres.is_empty() {
            return;
        }
        ids = (0..ids.len())
            .map(|i| expand_atom_id(mol, i, radius, &ids))
            .collect();
    }
}

/// The code of one tetrahedral centre, or `None` while two of its neighbours
/// look the same in `ids`.
fn tetrahedral_code(mol: &Molecule, idx: AtomIdx, ids: &[u64]) -> Option<u8> {
    let order: Vec<u32> = match mol.stereo_neighbor_order(idx) {
        Some(order) => order.to_vec(),
        None => {
            let mut order: Vec<u32> = mol.neighbors(idx).map(|(n, _)| n.0).collect();
            if order.len() == 3 {
                order.insert(1, chematic_core::STEREO_H_SENTINEL);
            }
            order
        }
    };
    // A hydrogen or lone pair is not an atom of the graph and sorts first.
    let keys: Vec<u64> = order
        .iter()
        .map(|&n| ids.get(n as usize).copied().unwrap_or(0))
        .collect();
    let mut odd = mol.atom(idx).chirality == chematic_core::Chirality::Clockwise;
    for (i, a) in keys.iter().enumerate() {
        for b in &keys[i + 1..] {
            if a == b {
                return None;
            }
            odd ^= a > b;
        }
    }
    Some(if odd { 2 } else { 1 })
}

/// Configuration for ECFP computation.
#[derive(Debug, Clone)]
pub struct EcfpConfig {
    /// Number of iterations (radius). ECFP4 = 2, ECFP6 = 3.
    pub radius: u32,
    /// Output bitvector size (default 2048).
    pub nbits: usize,
    /// When `true`, include tetrahedral chirality in the initial atom hash so
    /// that R and S enantiomers produce different fingerprints.
    ///
    /// Defaults to `false` (chirality ignored, matching RDKit's `useChirality=False`).
    pub use_chirality: bool,
    /// When `true`, each hash sets two bit positions (using single and double-folded hash)
    /// to reduce bitvector collisions. This reduces collision probability but changes
    /// fingerprint values — **not backwards-compatible** with stored fingerprints.
    ///
    /// Defaults to `false` (single-bit folding, current behavior preserved).
    pub use_double_fold: bool,
}

impl Default for EcfpConfig {
    fn default() -> Self {
        Self {
            radius: 2,
            nbits: 2048,
            use_chirality: false,
            use_double_fold: false,
        }
    }
}

/// Map a `BondOrder` to the integer code used in the ECFP hash.
///
/// - Single / Up / Down → 1
/// - Double            → 2
/// - Triple            → 3
/// - Aromatic          → 4
/// - Quadruple         → 5  (not in standard ECFP; assigned a distinct value)
#[inline]
pub(crate) fn bond_type_int(order: BondOrder) -> u8 {
    match order {
        BondOrder::Single | BondOrder::Up | BondOrder::Down | BondOrder::Dative => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Aromatic => 4,
        BondOrder::Quadruple => 5,
        BondOrder::Zero => 0,
        BondOrder::QueryAny => 6,
        BondOrder::QuerySingleOrDouble => 7,
        BondOrder::QuerySingleOrAromatic => 8,
        BondOrder::QueryDoubleOrAromatic => 9,
    }
}

/// Compute an ECFP fingerprint for `mol` using the given configuration.
///
/// # Algorithm overview
/// 1. Compute initial atom identifiers from atomic properties.
/// 2. Iteratively expand each identifier by incorporating neighbour identifiers
///    (with their bond types) for `config.radius` rounds.
/// 3. After each iteration (including iteration 0), map every identifier to a
///    bit in the output bitvector.
///
/// Maximum supported radius for `ecfp`.  Matches the cap in `morgan_fp_counts`.
/// Beyond this, `r as u8` would silently truncate, producing hash collisions.
pub const MAX_ECFP_RADIUS: u32 = 20;

pub fn ecfp(mol: &Molecule, config: &EcfpConfig) -> BitVec2048 {
    ecfp_with_invariant_mode(mol, config, EcfpInvariantMode::Chematic)
}

/// Like [`ecfp`], but with an explicit [`EcfpInvariantMode`] choice for the
/// iteration-0 atom invariant. [`ecfp`] is exactly
/// `ecfp_with_invariant_mode(mol, config, EcfpInvariantMode::Chematic)`.
pub fn ecfp_with_invariant_mode(
    mol: &Molecule,
    config: &EcfpConfig,
    mode: EcfpInvariantMode,
) -> BitVec2048 {
    let mol = &*with_perceived_aromaticity(mol);
    let n = mol.atom_count();
    let nbits = config.nbits;
    // Cap radius to prevent `r as u8` truncation at r > 255 (hash collision bug).
    let config = &EcfpConfig {
        radius: config.radius.min(MAX_ECFP_RADIUS),
        ..*config
    };
    let mut fp = BitVec2048::new();

    if n == 0 {
        return fp;
    }

    let ring_set = find_sssr(mol);
    let descriptors = neighbor_descriptors(mol);
    let chirality = config
        .use_chirality
        .then(|| chirality_bytes(mol, &ring_set));

    // Step 1: initial atom identifiers (iteration 0).
    let mut ids: Vec<u64> = Vec::with_capacity(n);
    for i in 0..n {
        let idx = AtomIdx(i as u32);
        let id = initial_atom_id(mol, idx, &ring_set, chirality.as_deref(), mode);
        fp.set((id % nbits as u64) as usize);
        if config.use_double_fold {
            fp.set(((id >> 11) % nbits as u64) as usize);
        }
        ids.push(id);
    }

    // Step 2: iterative expansion.
    let mut new_ids: Vec<u64> = vec![0u64; n];
    for r in 1..=config.radius {
        for (i, slot) in new_ids.iter_mut().enumerate() {
            let new_id = expand_atom_id_with_descriptors(i, r, &ids, &descriptors[i]);
            *slot = new_id;
            fp.set((new_id % nbits as u64) as usize);
            if config.use_double_fold {
                fp.set(((new_id >> 11) % nbits as u64) as usize);
            }
        }
        core::mem::swap(&mut ids, &mut new_ids);
    }

    fp
}

/// Like [`ecfp`] but also returns, for each set bit, the list of
/// `(atom_idx, radius)` environments that produced it — the data behind
/// RDKit's `bitInfo` map.
///
/// The fingerprint bits are identical to [`ecfp`] with the same config
/// (same hash, same fold), so the recorded environments are the true origin
/// of each bit. Bit positions still differ from RDKit (FNV-1a vs MurmurHash),
/// so this is shape-compatible and internally consistent, not bit-identical.
pub fn ecfp_with_bitinfo(
    mol: &Molecule,
    config: &EcfpConfig,
) -> (BitVec2048, FxHashMap<usize, Vec<(u32, u32)>>) {
    ecfp_with_bitinfo_and_mode(mol, config, EcfpInvariantMode::Chematic)
}

/// Like [`ecfp_with_bitinfo`], but with an explicit [`EcfpInvariantMode`]
/// choice for the iteration-0 atom invariant — shares the same invariant
/// computation as [`ecfp_with_invariant_mode`], so the two never diverge.
pub fn ecfp_with_bitinfo_and_mode(
    mol: &Molecule,
    config: &EcfpConfig,
    mode: EcfpInvariantMode,
) -> (BitVec2048, FxHashMap<usize, Vec<(u32, u32)>>) {
    let mol = &*with_perceived_aromaticity(mol);
    let n = mol.atom_count();
    let nbits = config.nbits;
    let config = &EcfpConfig {
        radius: config.radius.min(MAX_ECFP_RADIUS),
        ..*config
    };
    let mut fp = BitVec2048::new();
    let mut info: FxHashMap<usize, Vec<(u32, u32)>> = FxHashMap::default();

    if n == 0 {
        return (fp, info);
    }

    let ring_set = find_sssr(mol);
    let chirality = config
        .use_chirality
        .then(|| chirality_bytes(mol, &ring_set));

    // Iteration 0: initial atom identifiers.
    let mut ids: Vec<u64> = Vec::with_capacity(n);
    for i in 0..n {
        let idx = AtomIdx(i as u32);
        let id = initial_atom_id(mol, idx, &ring_set, chirality.as_deref(), mode);
        record_bit(
            &mut fp,
            &mut info,
            id,
            i as u32,
            0,
            nbits,
            config.use_double_fold,
        );
        ids.push(id);
    }

    // Iterations 1..=radius: expansion.
    let mut new_ids: Vec<u64> = vec![0u64; n];
    for r in 1..=config.radius {
        for (i, slot) in new_ids.iter_mut().enumerate() {
            let new_id = expand_atom_id(mol, i, r, &ids);
            *slot = new_id;
            record_bit(
                &mut fp,
                &mut info,
                new_id,
                i as u32,
                r,
                nbits,
                config.use_double_fold,
            );
        }
        core::mem::swap(&mut ids, &mut new_ids);
    }

    (fp, info)
}

/// Set the bit(s) for hash `id` and record the `(atom, radius)` origin.
///
/// Shared by [`ecfp_with_bitinfo`] and [`crate::fcfp::fcfp_with_bitinfo`] — the
/// bit-recording step is identical regardless of how `id` was derived.
pub(crate) fn record_bit(
    fp: &mut BitVec2048,
    info: &mut FxHashMap<usize, Vec<(u32, u32)>>,
    id: u64,
    atom: u32,
    radius: u32,
    nbits: usize,
    use_double_fold: bool,
) {
    let bit = (id % nbits as u64) as usize;
    fp.set(bit);
    info.entry(bit).or_default().push((atom, radius));
    if use_double_fold {
        let bit2 = ((id >> 11) % nbits as u64) as usize;
        fp.set(bit2);
        info.entry(bit2).or_default().push((atom, radius));
    }
}

/// Count-based Morgan fingerprint: returns a map of `hash → count` for all
/// atom environments up to `radius` iterations.
///
/// Each (atom, iteration) pair contributes its hash to the map.  Unlike the
/// default RDKit behavior, redundant (duplicate) environments are **not**
/// suppressed — every atom contributes at every iteration level.
///
/// This corresponds to `GetMorganFingerprint(mol, radius,
/// useFeatures=False, includeRedundantEnvironments=True)` in RDKit.
pub fn morgan_fp_counts(mol: &Molecule, radius: u32) -> FxHashMap<u64, u32> {
    let mol = &*with_perceived_aromaticity(mol);
    const MAX_RADIUS: u32 = 20;
    let radius = radius.min(MAX_RADIUS);

    let n = mol.atom_count();
    let mut counts: FxHashMap<u64, u32> = FxHashMap::default();

    if n == 0 {
        return counts;
    }

    let ring_set = find_sssr(mol);

    // Radius-0: initial atom identifiers.
    let mut ids: Vec<u64> = (0..n)
        .map(|i| {
            initial_atom_id(
                mol,
                AtomIdx(i as u32),
                &ring_set,
                None,
                EcfpInvariantMode::Chematic,
            )
        })
        .collect();

    for &id in &ids {
        *counts.entry(id).or_insert(0) += 1;
    }

    // Radius 1..=radius: iterative expansion (same hash scheme as ecfp).
    let mut new_ids = vec![0u64; n];
    for r in 1..=radius {
        for (i, slot) in new_ids.iter_mut().enumerate() {
            let new_id = expand_atom_id(mol, i, r, &ids);
            *slot = new_id;
            *counts.entry(new_id).or_insert(0) += 1;
        }
        core::mem::swap(&mut ids, &mut new_ids);
    }

    counts
}

/// ECFP4 fingerprint (radius = 2, 2048 bits).
pub fn ecfp4(mol: &Molecule) -> BitVec2048 {
    ecfp(mol, &EcfpConfig::default())
}

/// ECFP6 fingerprint (radius = 3, 2048 bits).
pub fn ecfp6(mol: &Molecule) -> BitVec2048 {
    ecfp(
        mol,
        &EcfpConfig {
            radius: 3,
            ..EcfpConfig::default()
        },
    )
}

/// Tanimoto similarity between two molecules using ECFP4.
pub fn tanimoto_ecfp4(a: &Molecule, b: &Molecule) -> f64 {
    ecfp4(a).tanimoto(&ecfp4(b))
}

/// ECFP4 fingerprint (radius = 2, 2048 bits) using RDKit's default Morgan
/// atom invariant instead of chematic's own. See [`EcfpInvariantMode::RdkitMorgan`].
pub fn ecfp4_rdkit_invariants(mol: &Molecule) -> BitVec2048 {
    ecfp_with_invariant_mode(mol, &EcfpConfig::default(), EcfpInvariantMode::RdkitMorgan)
}

/// ECFP6 fingerprint (radius = 3, 2048 bits) using RDKit's default Morgan
/// atom invariant instead of chematic's own. See [`EcfpInvariantMode::RdkitMorgan`].
pub fn ecfp6_rdkit_invariants(mol: &Molecule) -> BitVec2048 {
    ecfp_with_invariant_mode(
        mol,
        &EcfpConfig {
            radius: 3,
            ..EcfpConfig::default()
        },
        EcfpInvariantMode::RdkitMorgan,
    )
}

/// **Experimental.** ECFP4 fingerprint (radius = 2, 2048 bits) additionally
/// applying RDKit's redundant-environment suppression on top of
/// [`EcfpInvariantMode::RdkitMorgan`] — see
/// [`ecfp_with_bitinfo_rdkit_environment_experimental`] for what this mode
/// does and does not claim to match.
pub fn ecfp4_rdkit_environment_experimental(mol: &Molecule) -> BitVec2048 {
    ecfp_with_bitinfo_rdkit_environment_experimental(mol, &EcfpConfig::default()).0
}

/// **Experimental.** ECFP6 fingerprint (radius = 3, 2048 bits) additionally
/// applying RDKit's redundant-environment suppression. See
/// [`ecfp_with_bitinfo_rdkit_environment_experimental`].
pub fn ecfp6_rdkit_environment_experimental(mol: &Molecule) -> BitVec2048 {
    ecfp_with_bitinfo_rdkit_environment_experimental(
        mol,
        &EcfpConfig {
            radius: 3,
            ..EcfpConfig::default()
        },
    )
    .0
}

/// **Experimental.** Like [`ecfp_with_bitinfo_and_mode`], but also applies
/// RDKit's redundant-environment suppression (an atom is not re-emitted at a
/// higher radius once its cumulative bond-environment duplicates one already
/// emitted) on top of [`EcfpInvariantMode::RdkitMorgan`] — see
/// `crate::morgan_environment` for the algorithm, verified directly against
/// RDKit's own Morgan generator source.
///
/// **Not** bit-compatible with RDKit's fingerprint: FNV-1a still doesn't
/// match RDKit's hash, so representative selection when multiple atoms
/// produce an identical bond-environment in the same round (RDKit breaks
/// this tie by hash value) is not guaranteed to match RDKit's specific pick
/// when the tied atoms are chemically non-equivalent. Emitted-`(atom,
/// radius)`-pair-set agreement with RDKit is high (measured against RDKit's
/// own default Morgan generator; see `scripts/validation/ecfp_rdkit_suppression_parity.py`),
/// not the raw bit values.
pub fn ecfp_with_bitinfo_rdkit_environment_experimental(
    mol: &Molecule,
    config: &EcfpConfig,
) -> (BitVec2048, FxHashMap<usize, Vec<(u32, u32)>>) {
    let mol = &*with_perceived_aromaticity(mol);
    crate::morgan_environment::ecfp_environments(
        mol,
        config,
        EcfpInvariantMode::RdkitMorgan,
        crate::morgan_environment::EnvironmentEmissionMode::SuppressRdkitRedundant,
    )
}

/// Raw (unfolded) iteration-0 atom invariant for every atom in `mol`, under
/// `mode`, with `use_chirality=false`. One entry per atom, in `AtomIdx`
/// order. Exposed for atom-invariant-partition comparison against an
/// external oracle (e.g. RDKit's `GetConnectivityInvariants`) — the raw `u64`
/// values themselves are not meant to be compared directly across
/// implementations (different hash functions), only whether two atoms get
/// the *same* value as each other (the equivalence partition).
pub fn atom_invariants(mol: &Molecule, mode: EcfpInvariantMode) -> Vec<u64> {
    let mol = &*with_perceived_aromaticity(mol);
    let ring_set = find_sssr(mol);
    (0..mol.atom_count())
        .map(|i| initial_atom_id(mol, AtomIdx(i as u32), &ring_set, None, mode))
        .collect()
}

#[cfg(test)]
#[path = "ecfp_tests.rs"]
mod tests;
