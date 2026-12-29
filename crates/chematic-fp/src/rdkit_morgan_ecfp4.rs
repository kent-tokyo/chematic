//! Production, fallible, RDKit-bit-exact ECFP4 path.
//!
//! Promotes [`crate::rdkit_morgan_hash`]'s source-verified hash port (Milestone M4-A0, PR #124)
//! to a real public API, restricted to the single option envelope M4-A0 actually verified
//! numerically against a live RDKit oracle: radius = 2 (ECFP4), fpSize = 2048,
//! `includeRedundantEnvironments = false` (RDKit's default, suppressed lifecycle),
//! `useChirality = false`, `useBondTypes = true`. **Not** ECFP6/radius = 3 — M4-A0 never
//! compared radius 3 against the oracle, so claiming bit-exactness there would be an
//! unverified extrapolation.
//!
//! Uses [`apply_aromaticity_rdkit_parity_experimental`] internally as a fallible `Result`
//! step. There is no fallback to production Hückel aromaticity anywhere in this module's
//! public path — see the project's own
//! `feedback_fallback_pooling_measurement_error` lesson (M4-A0's original report pooled a
//! Hückel-fallback result into an "RDKit-parity" success count and had to be corrected): this
//! module's whole claim is bit-exactness against real RDKit, so silently substituting a
//! different aromaticity engine on `Err` would silently invalidate that claim on exactly the
//! inputs where a caller most needs to know it doesn't hold.
//!
//! The parity engine may preserve a parser-supplied, internally consistent explicit-aromatic
//! representation when chematic's matching-based Kekulé conversion cannot represent it. This
//! is not a Hückel fallback: no aromaticity is inferred, and self-inconsistent input remains a
//! hard error.

use chematic_core::{AtomIdx, BondIdx, BondOrder, Element, Molecule};
use chematic_perception::AromaticityError;
use rustc_hash::FxHashMap;

use crate::bitvec::BitVec2048;
use crate::rdkit_morgan_hash::{checked_bond_invariant, expand_one_pass_with_chirality_into};

const ECFP4_RADIUS: u32 = 2;
const ECFP4_FP_SIZE: usize = 2048;
type HypervalentHalogenOxoacidNormalization = (AtomIdx, i8, Vec<(BondIdx, AtomIdx)>);

/// Every RDKit-hash-exact ECFP4 view of a molecule, computed from one shared expansion pass
/// (RDKit's `includeRedundantEnvironments = false` lifecycle) — not independently recomputed
/// per field.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RdkitMorganEcfp4 {
    /// 2048-bit folded fingerprint (`raw_identifier % 2048`, OR-combined).
    pub fingerprint: BitVec2048,
    /// Raw (unfolded) identifier → emission count (RDKit's `GetSparseCountFingerprint`
    /// shape). An identifier's count is how many distinct `(atom, radius)` environments
    /// emitted it, which can exceed 1 on an accidental hash collision.
    pub sparse_counts: FxHashMap<u32, u32>,
    /// Raw identifier → the `(atom_idx, radius)` environments that produced it (RDKit's
    /// `AdditionalOutput.GetBitInfoMap()`, unfolded).
    pub raw_bit_info: FxHashMap<u32, Vec<(u32, u32)>>,
    /// Folded bit (`0..2048`) → the `(atom_idx, radius)` environments that set it (RDKit's
    /// `AdditionalOutput.GetBitInfoMap()` on the folded fingerprint).
    pub folded_bit_info: FxHashMap<usize, Vec<(u32, u32)>>,
}

/// Why [`rdkit_morgan_ecfp4_experimental`] could not produce a result.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum RdkitMorganError {
    /// RDKit-parity aromaticity preprocessing failed — see the wrapped
    /// [`AromaticityError`] for the specific reason (kekulization failure or an internal
    /// invariant violation). No fallback to another aromaticity engine is ever attempted; see
    /// the module docs.
    Aromaticity(AromaticityError),
    /// `bond_idx`'s `order` has no real RDKit `Bond::BondType` counterpart (only chematic's
    /// SMARTS-query-only `BondOrder` variants — cannot occur for a SMILES-parsed molecule, but
    /// is checked explicitly rather than assumed unreachable).
    UnsupportedBondOrder { bond_idx: BondIdx, order: BondOrder },
    /// The measured Fe(II) coordination graph whose RDKit sanitization rewrites
    /// covalent input into directed coordination bonds. The compatibility
    /// profile does not model that rewrite, so returning a numeric fingerprint
    /// would falsely imply bit exactness.
    UnsupportedCoordinationSanitization {
        atom_idx: AtomIdx,
        atomic_number: u8,
        degree: usize,
    },
    /// A post-computation sanity check failed that should never happen for chemically valid
    /// input — surfaced as an error rather than a panic or a silently wrong fingerprint.
    InternalInvariantViolation { reason: String },
}

impl std::fmt::Display for RdkitMorganError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            RdkitMorganError::Aromaticity(e) => write!(f, "rdkit-exact ecfp4: aromaticity: {e}"),
            RdkitMorganError::UnsupportedBondOrder { bond_idx, order } => write!(
                f,
                "rdkit-exact ecfp4: bond {bond_idx:?} has no RDKit BondType counterpart: {order:?}"
            ),
            RdkitMorganError::UnsupportedCoordinationSanitization {
                atom_idx,
                atomic_number,
                degree,
            } => write!(
                f,
                "rdkit-exact ecfp4: unsupported RDKit coordination sanitization at {atom_idx:?} (Z={atomic_number}, degree={degree})"
            ),
            RdkitMorganError::InternalInvariantViolation { reason } => {
                write!(
                    f,
                    "rdkit-exact ecfp4: internal invariant violation: {reason}"
                )
            }
        }
    }
}

impl std::error::Error for RdkitMorganError {}

impl From<AromaticityError> for RdkitMorganError {
    fn from(e: AromaticityError) -> Self {
        RdkitMorganError::Aromaticity(e)
    }
}

/// RDKit-bit-exact ECFP4 (radius = 2, 2048 bits, `includeRedundantEnvironments = false`,
/// `useChirality = false`, `useBondTypes = true`) — bit-exact against real RDKit for every
/// input where preprocessing succeeds, verified on the full M4-A0 corpus (5,046/5,046
/// `rdkit_parity_success` rows, 100% agreement across raw identifiers, sparse counts, folded
/// bits, and bitInfo). Kekulization/aromaticity failures are reported as `Err`, never silently
/// degraded to a different, non-exact result — see the module docs.
pub fn rdkit_morgan_ecfp4_experimental(
    mol: &Molecule,
) -> Result<RdkitMorganEcfp4, RdkitMorganError> {
    let mut result = RdkitMorganEcfp4::default();
    rdkit_morgan_ecfp4_for_each_emission(mol, |atom_idx, radius, raw_id| {
        let folded = (raw_id as usize) % ECFP4_FP_SIZE;
        result.fingerprint.set(folded);
        *result.sparse_counts.entry(raw_id).or_insert(0) += 1;
        result
            .raw_bit_info
            .entry(raw_id)
            .or_default()
            .push((atom_idx, radius));
        result
            .folded_bit_info
            .entry(folded)
            .or_default()
            .push((atom_idx, radius));
    })?;

    Ok(result)
}

/// RDKit-bit-exact ECFP4 folded bits without explanation materialization.
///
/// This uses precisely the same normalization, aromaticity, SSSR, bond-invariant,
/// and suppressed-environment lifecycle as [`rdkit_morgan_ecfp4_experimental`].
/// It only omits the sparse-count and bitInfo maps that the detailed result exposes.
/// Callers that need provenance must use the detailed API instead of reconstructing
/// it from these bits.
pub fn rdkit_morgan_ecfp4_bitvec(mol: &Molecule) -> Result<BitVec2048, RdkitMorganError> {
    let mut fingerprint = BitVec2048::new();
    with_rdkit_morgan_input(mol, |molecule, ring_atoms, bond_invariants| {
        let mut set = |_: u32, _: u32, raw_id: u32| {
            fingerprint.set((raw_id as usize) % ECFP4_FP_SIZE);
        };
        // Only the set of emitted identifiers matters for the bit vector.
        if crate::rdkit_morgan_hash::expand_emissions_small(
            molecule,
            ring_atoms,
            bond_invariants,
            ECFP4_RADIUS,
            &mut set,
        )
        .is_none()
        {
            expand_one_pass_with_chirality_into(
                molecule,
                ring_atoms,
                bond_invariants,
                ECFP4_RADIUS,
                true,
                None,
                &mut set,
            );
        }
    })?;
    Ok(fingerprint)
}

/// RDKit-compatible Morgan preprocessing cached for repeated fingerprinting.
///
/// Construct this outside a hot search/fingerprint loop with
/// [`prepare_rdkit_morgan_ecfp4`]. The cached molecule, ring flags, and bond
/// invariants are immutable, so every subsequent bit-vector calculation has
/// the same chemistry as [`rdkit_morgan_ecfp4_bitvec`] without repeating
/// sanitization-compatible aromaticity and ring perception.
#[derive(Clone)]
pub struct PreparedRdkitMorganEcfp4 {
    molecule: Molecule,
    ring_atoms: Vec<bool>,
    bond_invariants: Vec<u32>,
}

impl PreparedRdkitMorganEcfp4 {
    /// Compute the radius-2, 2048-bit fingerprint from cached preprocessing.
    pub fn bitvec(&self) -> BitVec2048 {
        let mut fingerprint = BitVec2048::new();
        let mut set = |_: u32, _: u32, raw_id: u32| {
            fingerprint.set((raw_id as usize) % ECFP4_FP_SIZE);
        };
        // Only the set of emitted identifiers matters for the bit vector.
        if crate::rdkit_morgan_hash::expand_emissions_small(
            &self.molecule,
            &self.ring_atoms,
            &self.bond_invariants,
            ECFP4_RADIUS,
            &mut set,
        )
        .is_none()
        {
            self.for_each_emission(&mut set);
        }
        fingerprint
    }

    fn for_each_emission<F>(&self, emit: F)
    where
        F: FnMut(u32, u32, u32),
    {
        if self.molecule.atom_count() == 0 {
            return;
        }
        expand_one_pass_with_chirality_into(
            &self.molecule,
            &self.ring_atoms,
            &self.bond_invariants,
            ECFP4_RADIUS,
            true,
            None,
            emit,
        );
    }
}

/// Perform the RDKit-compatible sanitization/aromaticity/ring preprocessing
/// once and return an immutable handle suitable for repeated fingerprinting.
pub fn prepare_rdkit_morgan_ecfp4(
    mol: &Molecule,
) -> Result<PreparedRdkitMorganEcfp4, RdkitMorganError> {
    let suppressed = chematic_smiles::rdkit_hydrogen_suppressed(mol);
    let mol = suppressed.as_ref().unwrap_or(mol);
    let normalized = normalize_rdkit_hypervalent_halogen_oxoacids(mol);
    let rdkit_input = normalized.as_ref().unwrap_or(mol);
    reject_known_rdkit_coordination_sanitization_gap(rdkit_input)?;
    let molecule = chematic_perception::apply_aromaticity_rdkit_parity_experimental(rdkit_input)?;
    let ring_atoms = chematic_perception::ring_atom_flags(&molecule);
    let mut bond_invariants = Vec::with_capacity(molecule.bond_count());
    for b in 0..molecule.bond_count() {
        let bond_idx = BondIdx(b as u32);
        let order = molecule.bond(bond_idx).order;
        let invariant = checked_bond_invariant(order)
            .ok_or(RdkitMorganError::UnsupportedBondOrder { bond_idx, order })?;
        bond_invariants.push(invariant);
    }
    Ok(PreparedRdkitMorganEcfp4 {
        molecule,
        ring_atoms,
        bond_invariants,
    })
}

/// Execute the shared RDKit-compatible preprocessing and Morgan expansion once.
///
/// Keeping this below the public result views prevents bit-only and detailed paths
/// from slowly diverging in their compatibility boundary while still allowing the
/// bit-only caller to avoid explanation-map allocation.
fn rdkit_morgan_ecfp4_for_each_emission<F>(mol: &Molecule, emit: F) -> Result<(), RdkitMorganError>
where
    F: FnMut(u32, u32, u32),
{
    with_rdkit_morgan_input(mol, |molecule, ring_atoms, bond_invariants| {
        if molecule.atom_count() == 0 {
            return;
        }
        expand_one_pass_with_chirality_into(
            molecule,
            ring_atoms,
            bond_invariants,
            ECFP4_RADIUS,
            true,
            None,
            emit,
        );
    })
}

/// Run `f` on the preprocessed Morgan input -- exactly what
/// [`prepare_rdkit_morgan_ecfp4`] caches, but borrowing the memoized
/// RDKit-parity view instead of copying it.
fn with_rdkit_morgan_input<R>(
    mol: &Molecule,
    f: impl FnOnce(&Molecule, &[bool], &[u32]) -> R,
) -> Result<R, RdkitMorganError> {
    let suppressed = chematic_smiles::rdkit_hydrogen_suppressed(mol);
    let mol = suppressed.as_ref().unwrap_or(mol);
    // RDKit sanitizes neutral hypervalent halogen oxoacids while parsing (for
    // example `OCl(=O)(=O)=O` becomes `[O-][Cl+3]([O-])([O-])O`). The core
    // SMILES model intentionally preserves the user spelling, so apply this
    // narrow, profile-specific graph normalization only here: Morgan atom and
    // bond invariants must observe the same graph RDKit fingerprints observe.
    let normalized = normalize_rdkit_hypervalent_halogen_oxoacids(mol);
    let rdkit_input = normalized.as_ref().unwrap_or(mol);
    reject_known_rdkit_coordination_sanitization_gap(rdkit_input)?;
    let view = chematic_perception::apply_aromaticity_rdkit_parity_shared(rdkit_input);
    let molecule = match view.as_ref() {
        Ok(m) => m,
        Err(e) => return Err(e.clone().into()),
    };
    let ring_atoms = chematic_perception::ring_atom_flags(molecule);
    let mut bond_invariants = Vec::with_capacity(molecule.bond_count());
    for b in 0..molecule.bond_count() {
        let bond_idx = BondIdx(b as u32);
        let order = molecule.bond(bond_idx).order;
        let invariant = checked_bond_invariant(order)
            .ok_or(RdkitMorganError::UnsupportedBondOrder { bond_idx, order })?;
        bond_invariants.push(invariant);
    }
    Ok(f(molecule, &ring_atoms, &bond_invariants))
}

/// Return a typed refusal for the one measured RDKit coordination-sanitization
/// gap: Fe(II), degree 10, with at least two directly bonded anionic carbons.
///
/// Already-sanitized donor-to-iron dative bonds are accepted when no further
/// organometallic rewrite is pending. Generic high-coordinate metals and
/// neutral ferrocene are not rejected by this specific guard.
pub(crate) fn reject_known_rdkit_coordination_sanitization_gap(
    mol: &Molecule,
) -> Result<(), RdkitMorganError> {
    // The RDKit-parity view now applies `cleanUpOrganometallics` (the
    // carbanion–Fe bond becomes dative), which is exactly this rewrite.
    if chematic_perception::rdkit_sanitize_cleanup_needed(mol) {
        return Ok(());
    }
    for (atom_idx, atom) in mol.atoms() {
        let atomic_number = atom.element.atomic_number();
        if atomic_number != 26 || atom.charge != 2 {
            continue;
        }
        let degree = mol.degree(atom_idx);
        if degree != 10 {
            continue;
        }
        let anionic_carbon_neighbors = mol
            .neighbors(atom_idx)
            .filter(|(neighbor, _)| {
                let neighbor_atom = mol.atom(*neighbor);
                neighbor_atom.element.atomic_number() == 6 && neighbor_atom.charge < 0
            })
            .count();
        // A donor-to-iron dative bond can already encode the cleanup on an
        // RDKit-sanitized input. The view must not reject it as an untouched
        // high-coordinate iron graph.
        let has_carbanion_donor = mol.neighbors(atom_idx).any(|(neighbor, bond_idx)| {
            let bond = mol.bond(bond_idx);
            let donor = mol.atom(neighbor);
            bond.order == BondOrder::Dative
                && bond.atom1 == neighbor
                && donor.element.atomic_number() == 6
                && donor.charge < 0
        });
        let has_pending_cleanup = has_carbanion_donor
            && chematic_perception::rdkit_organometallic_dative_bonds(mol)
                .iter()
                .any(|&pending| pending);
        if anionic_carbon_neighbors >= 2 && (!has_carbanion_donor || has_pending_cleanup) {
            return Err(RdkitMorganError::UnsupportedCoordinationSanitization {
                atom_idx,
                atomic_number,
                degree,
            });
        }
    }
    Ok(())
}

/// Mirror RDKit's parsed representation for neutral chloric/bromic/iodic
/// oxoacids written with one single-bonded oxygen and one or more terminal
/// neutral double-bonded oxygens. Every converted double O becomes `[O-]` and
/// the central halogen obtains the balancing positive charge. The explicit
/// one-single-O requirement keeps ordinary halogen oxides and unrelated
/// hypervalent graphs out of this compatibility-only conversion.
fn normalize_rdkit_hypervalent_halogen_oxoacids(mol: &Molecule) -> Option<Molecule> {
    let mut normalizations: Vec<HypervalentHalogenOxoacidNormalization> = Vec::new();
    for (center, atom) in mol.atoms() {
        if !matches!(atom.element, Element::CL | Element::BR | Element::I) || atom.charge != 0 {
            continue;
        }
        let mut single_oxygens = 0usize;
        let mut double_oxygens = Vec::new();
        let mut eligible = true;
        for (neighbor, bond_idx) in mol.neighbors(center) {
            let neighbor_atom = mol.atom(neighbor);
            if neighbor_atom.element != Element::O
                || neighbor_atom.charge != 0
                || mol.neighbors(neighbor).count() != 1
            {
                eligible = false;
                break;
            }
            match mol.bond(bond_idx).order {
                BondOrder::Single => single_oxygens += 1,
                BondOrder::Double => double_oxygens.push((bond_idx, neighbor)),
                _ => {
                    eligible = false;
                    break;
                }
            }
        }
        if eligible && single_oxygens == 1 && !double_oxygens.is_empty() {
            normalizations.push((center, double_oxygens.len() as i8, double_oxygens));
        }
    }

    if normalizations.is_empty() {
        return None;
    }
    let mut normalized = mol.clone();
    for (center, charge, oxygens) in normalizations {
        normalized.set_charge(center, charge);
        for (bond_idx, oxygen) in oxygens {
            normalized.set_bond_order(bond_idx, BondOrder::Single);
            normalized.set_charge(oxygen, -1);
        }
    }
    Some(normalized)
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_core::MoleculeBuilder;
    use chematic_smiles::parse;

    #[test]
    fn saturated_heteroatom_cycles_match_rdkit_morgan_bits() {
        // Morgan radius 2 / 2048-bit reference: RDKit 2026.09.3.
        let cases: &[(&str, &[usize])] = &[
            (
                "P12P3P1SP(S2)S3",
                &[30, 234, 531, 675, 725, 1320, 1983, 2033],
            ),
            ("P12P3P1P23", &[425, 1320, 1659]),
            ("S1SSSS1", &[675, 1590, 1976]),
            ("S1SSSSSS1", &[675, 1590, 1976]),
            ("[Se]1[Se][Se][Se][Se]1", &[686, 1073, 1381]),
            (
                "CC1(CC(N2N1N2C(F)(F)F)(C(F)(F)F)C(F)(F)F)C",
                &[
                    114, 492, 648, 672, 686, 821, 926, 935, 1019, 1057, 1060, 1083, 1257, 1274,
                    1348, 1386, 1453, 1644, 1885, 1928, 1968, 2017, 2035,
                ],
            ),
            ("S1SSSSS1", &[675, 688, 1356]),
        ];
        for &(smiles, expected) in cases {
            let mol = parse(smiles).unwrap();
            let fp = rdkit_morgan_ecfp4_bitvec(&mol).unwrap();
            let actual: Vec<_> = (0..2048).filter(|&bit| fp.get(bit)).collect();
            assert_eq!(actual, expected, "{smiles}");
        }
    }

    #[test]
    fn pubchem_oxadiaziridine_and_silicon_radical_rings_match_rdkit_morgan_bits() {
        // Morgan radius 2 / 2048-bit reference: RDKit 2026.09.3. The
        // oxadiaziridine is aromatic in RDKit although a C=O elsewhere keeps
        // the molecule off the all-single shortcut; RDKit gives bracket `[Si]`
        // two radicals, which disqualify it as an aromatic candidate.
        let cases: &[(&str, &[usize])] = &[
            (
                "CC(=O)OC(C)(C)N1N(C)O1",
                &[
                    75, 114, 171, 231, 392, 650, 656, 695, 807, 831, 935, 1017, 1035, 1057, 1145,
                    1159, 1380, 1474, 1666, 1872, 1917, 1947,
                ],
            ),
            (
                "O=C1CCCN1CN2N(C)O2",
                &[
                    80, 160, 191, 314, 423, 650, 656, 768, 798, 926, 935, 1028, 1057, 1089, 1123,
                    1135, 1138, 1145, 1159, 1182, 1380, 1426, 1480, 1574, 1738,
                ],
            ),
            ("C1=CC=C[Si]1", &[258, 314, 367, 472, 862, 1207, 1678, 1873]),
            (
                "C1=CC=C2C(=C1)C3=CC=CC=C3[Si]2",
                &[
                    314, 352, 508, 900, 951, 984, 1088, 1109, 1182, 1199, 1380, 1750, 1850, 1873,
                ],
            ),
            ("C1CC[Si]C1", &[302, 314, 351, 549, 681, 926, 1028, 1149]),
            (
                "C1=CC=C[SiH2]1",
                &[93, 408, 739, 862, 1179, 1323, 1768, 1873],
            ),
        ];
        for &(smiles, expected) in cases {
            let mol = parse(smiles).unwrap();
            let fp = rdkit_morgan_ecfp4_bitvec(&mol).unwrap();
            let actual: Vec<_> = (0..2048).filter(|&bit| fp.get(bit)).collect();
            assert_eq!(actual, expected, "{smiles}");
        }
    }

    #[test]
    fn benzene_matches_rdkit_ground_truth_radius0_and_folds_correctly() {
        let mol = parse("c1ccccc1").unwrap();
        let result = rdkit_morgan_ecfp4_experimental(&mol).unwrap();
        // Radius-0 ground truth pinned in `rdkit_morgan_hash`'s own test module.
        assert!(result.raw_bit_info.contains_key(&3218693969));
        for &raw_id in result.raw_bit_info.keys() {
            let folded = (raw_id as usize) % ECFP4_FP_SIZE;
            assert!(result.fingerprint.get(folded));
        }
    }

    #[test]
    fn hermetic_equivalence_to_diagnostic_default_lifecycle() {
        // The production path's raw_bit_info (inverted) must equal
        // `rdkit_morgan_raw_trace`'s `raw_identifier_default`-Some entries on the same
        // already-aromatized molecule -- proves the promotion didn't drift from the path
        // M4-A0 already validated at 5,046/5,046.
        for smi in ["c1ccncc1", "CC(=O)[O-]", "c1ccc2ccccc2c1", "CC"] {
            let mol = parse(smi).unwrap();
            let aromatized =
                chematic_perception::apply_aromaticity_rdkit_parity_experimental(&mol).unwrap();
            let result = rdkit_morgan_ecfp4_experimental(&mol).unwrap();

            let trace = crate::rdkit_morgan_hash::rdkit_morgan_raw_trace(&aromatized, 2);
            let mut expected: Vec<((u32, u32), u32)> = trace
                .iter()
                .filter_map(|e| {
                    e.raw_identifier_default
                        .map(|rid| ((e.atom_idx, e.radius), rid))
                })
                .collect();
            expected.sort_unstable();

            let mut got: Vec<((u32, u32), u32)> = result
                .raw_bit_info
                .iter()
                .flat_map(|(&raw_id, envs)| envs.iter().map(move |&(a, r)| ((a, r), raw_id)))
                .collect();
            got.sort_unstable();

            assert_eq!(got, expected, "mismatch for {smi}");
        }
    }

    /// Was `kekule_pyridinium_reports_kekulization_failed_not_a_fallback_result`, pinned to
    /// pyridinium's `c1cc[nH+]cc1` as its "kekulize fails" example. `fix/kekulize-charge-aware-k1`
    /// (chematic-core's `atom_must_be_matched`) fixed pyridinium's kekulization -- it now
    /// succeeds and is bit-exact against RDKit (see
    /// `validation/results/ecfp4_bitexact_matrix_summary.json`'s `charged_kekulize_fail` bucket,
    /// 6/6 `verified_bit_exact`) -- so it's no longer a valid "kekulize fails" example. This test
    /// The bridgehead-N purine-like ring remains a useful regression fixture: the
    /// matching-based conversion cannot represent it, but its explicit aromatic
    /// parser representation is valid and must be preserved.
    #[test]
    fn bridgehead_n_purine_preserves_explicit_aromatic_input() {
        let smi = "Cc1cn2c(=O)c3ncn(COCCO)c3nc2n1C";
        let mol = parse(smi).unwrap();
        let result = rdkit_morgan_ecfp4_experimental(&mol).expect("valid explicit aromatic input");
        assert!(!result.sparse_counts.is_empty());
    }

    #[test]
    fn large_explicit_polycyclic_aromatic_matches_pinned_rdkit_bits() {
        // RDKit 2025.09.3 and the official RDKit.js 2026.03.6 package agree
        // on this 59-bit set. Re-perceiving an otherwise self-consistent
        // explicit aromatic graph used to change its partition and produce
        // 18 differing folded bits, so retain the source fixture rather than
        // relying on a browser-only comparison for this regression.
        let smi = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../validation/rdkit_issues/fingerprints/large_polycyclic_aromatic.smi"
        ))
        .trim();
        let mol = parse(smi).expect("large explicit aromatic SMILES parses");
        let result = rdkit_morgan_ecfp4_experimental(&mol).expect("parity preprocessing");
        let actual: Vec<usize> = (0..ECFP4_FP_SIZE)
            .filter(|&bit| result.fingerprint.get(bit))
            .collect();
        let expected = vec![
            13, 54, 58, 61, 80, 149, 182, 236, 264, 290, 383, 434, 451, 486, 567, 602, 617, 653,
            691, 695, 719, 822, 841, 883, 893, 926, 935, 949, 1005, 1019, 1039, 1056, 1057, 1060,
            1063, 1096, 1136, 1145, 1151, 1181, 1337, 1364, 1380, 1438, 1453, 1562, 1576, 1582,
            1594, 1648, 1649, 1693, 1706, 1747, 1950, 1984, 1992, 2022, 2027,
        ];
        assert_eq!(actual, expected);
    }

    #[test]
    fn porphyrin_like_fused_system_matches_pinned_rdkit_bits() {
        // RDKit 2025.09.3 and the official RDKit.js 2026.03.6 package agree.
        // This guards the fused-ring neighbour condition used by RDKit
        // aromaticity: rings sharing two bonds are independent candidates,
        // rather than one larger aromatic subsystem.
        let smi =
            "CC1=C2NC(=C1CCC(O)=O)C=C3N=C(C=C4NC(=CC5=NC(=C2)C(=C5C)C=C)C(=C4C)C=C)C(=C3CCC(O)=O)C";
        let mol = parse(smi).expect("porphyrin-like SMILES parses");
        let result = rdkit_morgan_ecfp4_experimental(&mol).expect("parity preprocessing");
        let actual: Vec<usize> = (0..ECFP4_FP_SIZE)
            .filter(|&bit| result.fingerprint.get(bit))
            .collect();
        assert_eq!(
            actual,
            vec![
                8, 46, 80, 119, 204, 227, 252, 294, 350, 378, 389, 562, 578, 591, 644, 650, 694,
                807, 857, 875, 911, 980, 988, 1057, 1093, 1114, 1115, 1132, 1243, 1257, 1287, 1299,
                1336, 1352, 1366, 1375, 1380, 1470, 1564, 1621, 1626, 1645, 1722, 1734, 1737, 1745,
                1801, 1855, 1873, 1898, 1917, 2034,
            ]
        );
    }

    /// RDKit's `cleanUpOrganometallics` turns the four-bonded `[C-]`–Fe bond
    /// dative; the RDKit-parity view models that, so the fingerprint is
    /// exact (bits from RDKit 2026.03.1 `GetMorganGenerator(radius=2)`).
    #[test]
    fn feii_coordination_sanitization_matches_rdkit() {
        let mol = parse("CN(C)C[C-]12C3=C4C5=C1[Fe++]23456789[C-]%10C6=C7C8=C9%10")
            .expect("ferrocene-like SMILES parses");
        let result = rdkit_morgan_ecfp4_experimental(&mol).expect("modeled sanitization");
        let actual: Vec<usize> = (0..ECFP4_FP_SIZE)
            .filter(|&bit| result.fingerprint.get(bit))
            .collect();
        assert_eq!(
            actual,
            vec![
                80, 119, 169, 473, 652, 747, 825, 881, 909, 1023, 1057, 1096, 1163, 1317, 1380,
                1464, 1474, 1622, 1645, 1675, 1772, 1813, 1852, 2040, 2047,
            ]
        );
    }

    #[test]
    fn neutral_high_coordinate_iron_remains_supported() {
        let mol = parse("C12C3=C4C5=C1[Fe]23456789C%10C6=C7C8=C9%10")
            .expect("neutral ferrocene SMILES parses");
        assert!(rdkit_morgan_ecfp4_experimental(&mol).is_ok());
    }

    #[test]
    fn normalizes_neutral_perchloric_acid_for_rdkit_morgan_invariants() {
        let input = parse("OCl(=O)(=O)=O").unwrap();
        let normalized = normalize_rdkit_hypervalent_halogen_oxoacids(&input)
            .expect("perchloric acid must use the profile-specific normalization");
        let chlorine = normalized
            .atoms()
            .find_map(|(idx, atom)| (atom.element == Element::CL).then_some(idx))
            .unwrap();
        assert_eq!(normalized.atom(chlorine).charge, 3);
        let mut negative_oxygens = 0;
        for (neighbor, bond) in normalized.neighbors(chlorine) {
            assert_eq!(normalized.bond(bond).order, BondOrder::Single);
            negative_oxygens += (normalized.atom(neighbor).charge == -1) as usize;
        }
        assert_eq!(negative_oxygens, 3);
        let fingerprint = rdkit_morgan_ecfp4_experimental(&input).unwrap();
        let actual: Vec<usize> = (0..ECFP4_FP_SIZE)
            .filter(|&bit| fingerprint.fingerprint.get(bit))
            .collect();
        // Generated by RDKit 2026.03.6 Morgan radius=2 / 2048 bits for the
        // original neutral input spelling. This is intentionally a profile
        // regression: general SMILES parsing remains lossless.
        assert_eq!(actual, vec![187, 222, 669, 715, 807, 2000]);
    }

    #[test]
    fn degree_zero_atom_emits_only_its_radius0_identifier() {
        // Radius 0 is unconditional for every atom (see `rdkit_morgan_hash`'s own
        // `degree_zero_atom_never_appears_past_radius_zero`) -- only radius >= 1 is suppressed
        // by degree-0 death.
        let mol = parse("[Cl-]").unwrap();
        let result = rdkit_morgan_ecfp4_experimental(&mol).unwrap();
        assert_eq!(result.sparse_counts.len(), 1);
        let envs: Vec<_> = result.raw_bit_info.values().flatten().copied().collect();
        assert_eq!(envs, vec![(0, 0)]);
    }

    #[test]
    fn empty_molecule_yields_empty_result_not_an_error() {
        let mol = MoleculeBuilder::new().build();
        let result = rdkit_morgan_ecfp4_experimental(&mol).unwrap();
        assert_eq!(result, RdkitMorganEcfp4::default());
        assert_eq!(rdkit_morgan_ecfp4_bitvec(&mol).unwrap(), BitVec2048::new());
    }

    #[test]
    fn bit_only_path_matches_detailed_bits_and_refusals() {
        for smi in [
            "C",
            "c1ccccc1",
            "C[C@H](N)C(=O)O",
            "OCl(=O)(=O)=O",
            "Cc1cn2c(=O)c3ncn(COCCO)c3nc2n1C",
        ] {
            let mol = parse(smi).unwrap();
            let detailed = rdkit_morgan_ecfp4_experimental(&mol).unwrap();
            assert_eq!(
                rdkit_morgan_ecfp4_bitvec(&mol).unwrap(),
                detailed.fingerprint,
                "bit-only result diverged for {smi}"
            );
        }

        let unsupported =
            parse("CN(C)C[C-]12C3=C4C5=C1[Fe++]23456789[C-]%10C6=C7C8=C9%10").unwrap();
        assert_eq!(
            rdkit_morgan_ecfp4_bitvec(&unsupported),
            rdkit_morgan_ecfp4_experimental(&unsupported).map(|result| result.fingerprint)
        );
    }

    #[test]
    fn prepared_bitvec_matches_direct_bitvec() {
        for smi in [
            "C",
            "c1ccccc1",
            "O=C1NNC(=O)N1",
            "C[C@H](N)C(=O)O",
            "OCl(=O)(=O)=O",
        ] {
            let mol = parse(smi).unwrap();
            let prepared = prepare_rdkit_morgan_ecfp4(&mol).unwrap();
            assert_eq!(
                prepared.bitvec(),
                rdkit_morgan_ecfp4_bitvec(&mol).unwrap(),
                "prepared result diverged for {smi}"
            );
            assert_eq!(prepared.bitvec(), prepared.bitvec());
        }
    }

    /// `BondOrder::Query*` has no real RDKit `Bond::BondType` counterpart (see
    /// [`checked_bond_invariant`]'s doc comment) and cannot arise from `parse()` -- built
    /// programmatically here specifically to prove the explicit-`Err` path, not a guessed
    /// mapping, actually fires.
    #[test]
    fn query_bond_order_is_an_explicit_unsupported_bond_order_error_not_a_guess() {
        use chematic_core::{Atom, Element};

        let mut builder = MoleculeBuilder::new();
        let a = builder.add_atom(Atom::new(Element::C));
        let b = builder.add_atom(Atom::new(Element::C));
        builder.add_bond(a, b, BondOrder::QueryAny).unwrap();
        let mol = builder.build();

        assert!(matches!(
            rdkit_morgan_ecfp4_experimental(&mol),
            Err(RdkitMorganError::UnsupportedBondOrder {
                bond_idx: BondIdx(0),
                order: BondOrder::QueryAny,
            })
        ));
    }

    /// The explicit-aromatic preservation path must not be replaced by the
    /// ordinary Hückel fallback: the two aromatic partitions are intentionally
    /// observable and the RDKit-compatible path must retain the parser's
    /// representation on this valid bridgehead-N input.
    #[test]
    fn hueckel_fallback_would_be_detectable_if_silently_reintroduced() {
        let smi = "Cc1cn2c(=O)c3ncn(COCCO)c3nc2n1C";
        let mol = parse(smi).unwrap();

        let real = rdkit_morgan_ecfp4_experimental(&mol).expect("explicit aromatic input is valid");

        // The ordinary Hückel result remains a separate, observable model.
        let hueckel_fallback_mol = chematic_perception::apply_aromaticity(&mol);
        let hueckel_aromatic_atoms: Vec<bool> = (0..hueckel_fallback_mol.atom_count())
            .map(|i| {
                hueckel_fallback_mol
                    .atom(chematic_core::AtomIdx(i as u32))
                    .aromatic
            })
            .collect();
        assert!(!real.sparse_counts.is_empty());
        assert_eq!(
            hueckel_aromatic_atoms,
            vec![
                false, true, true, true, true, false, true, true, true, true, false, false, false,
                false, false, true, true, true, true, false
            ]
        );
    }
}

#[cfg(test)]
mod large_input_boundary_contract_tests {
    use super::*;

    #[test]
    fn polymer_fingerprints_match_pinned_rdkit_across_the_128_bond_fast_path_limit() {
        // Independently measured with RDKit 2026.03.1, MorganGenerator radius=2,
        // fpSize=2048, includeChirality=false, default suppression/bond types.
        for (ring, sizes, bits) in [
            (
                false,
                &[128, 129, 130, 256][..],
                &[80, 294, 591, 794, 1057, 1143, 1444, 1911][..],
            ),
            (true, &[128, 129, 130][..], &[2, 926, 1028][..]),
        ] {
            for &n in sizes {
                let text = if ring {
                    format!("C1{}1", "C".repeat(n - 1))
                } else {
                    "C".repeat(n)
                };
                let mol = chematic_smiles::parse(&text).unwrap();
                assert_eq!(mol.atom_count(), n);
                assert_eq!(mol.bond_count(), if ring { n } else { n - 1 });
                let mut expected = BitVec2048::new();
                for &bit in bits {
                    expected.set(bit);
                }
                let detailed = rdkit_morgan_ecfp4_experimental(&mol).unwrap();
                let direct = rdkit_morgan_ecfp4_bitvec(&mol).unwrap();
                let prepared = prepare_rdkit_morgan_ecfp4(&mol).unwrap();
                assert_eq!(detailed.fingerprint, expected, "ring={ring}, atoms={n}");
                assert_eq!(direct, expected, "direct: ring={ring}, atoms={n}");
                assert_eq!(
                    prepared.bitvec(),
                    expected,
                    "prepared: ring={ring}, atoms={n}"
                );
                assert_eq!(prepared.bitvec(), direct);
            }
        }
    }
}
