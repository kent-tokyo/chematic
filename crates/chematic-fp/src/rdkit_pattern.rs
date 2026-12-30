//! RDKit-bit-exact Pattern fingerprint (`Chem.PatternFingerprint`).
//!
//! Opt-in `RdkitExact`-mode addition, kept fully separate from
//! [`crate::pattern::pattern_fp`] (chematic's own native scheme). Third of the
//! fingerprint-parity series (Track A / 99-point directive Phase 6), after
//! [`crate::rdkit_torsion_fp`]/[`crate::rdkit_atom_pair_fp`]. Structurally
//! unrelated to those two -- Pattern uses SMARTS substructure matching against
//! 13 fixed patterns, not a path/pair enumeration + shared atom invariant.
//!
//! Derived from RDKit's C++ source
//! (`Code/GraphMol/Fingerprints/PatternFingerprints.cpp`, function
//! `updatePatternFingerprint` / `PatternFingerprintMol`), fetched at research
//! time against `master`. Every constant/formula below is a direct port.
//!
//! Algorithm, confirmed against source before implementing:
//! - [`PATTERNS`] is RDKit's own `pqs[]` array verbatim (13 SMARTS strings,
//!   1-based index `pIdx` used as a hash seed component).
//! - For each pattern, find every match via chematic's own
//!   `chematic_smarts::find_matches_with_config` with `uniquify: false` --
//!   this already reproduces RDKit's own `SubstructMatch(..., uniquify=false)`
//!   semantics exactly, *including* returning one entry per automorphism
//!   (e.g. a 6-membered-ring pattern on benzene yields 12 matches, not 1) --
//!   verified directly against a live RDKit oracle on 9 pattern/molecule pairs
//!   before writing this module, not assumed from the API's docstring.
//! - **Occurrence-count bits**: RDKit's C++ mutates a single seed variable
//!   `mIdx` (initialized to `pIdx + numPatternAtoms + numPatternBonds`) via
//!   one `hash_combine(mIdx, 0xBEEF)` step *per match*, carrying the updated
//!   value forward to the next match of the *same* pattern (not reset per
//!   match) -- a running accumulator, not a fresh hash per match. Since the
//!   combined value (`0xBEEF`) never depends on which atoms matched, this
//!   produces a sequence of `k` distinct bits purely as a function of the
//!   pattern's own seed and the match *count* `k` -- independent of match
//!   *order*, so this module doesn't need to replicate RDKit's own match
//!   enumeration order for this part (confirmed by construction, not by
//!   trial and error).
//! - **Content bits**: `bitId` starts fresh at `pIdx` per match, then folds in
//!   (via [`hash_combine`]) each matched atom's atomic number in *query-atom-
//!   index* order (0..n), followed by each pattern bond's *matched* bond type
//!   in the pattern's own bond order (query bonds and atoms are `QueryMolecule`
//!   `Vec`s, i.e. already in SMARTS-text parse order -- the same order RDKit's
//!   own query mol exposes). Aromatic bonds always hash RDKit's `AROMATIC`
//!   code (`12`) regardless of Kekule order. See [`matched_bond_code`]'s own
//!   doc comment for exactly how "is this bond aromatic" is determined --
//!   chematic's own bond model needed two real fixes here before it matched
//!   RDKit's, neither of them guessable from source alone (both found via
//!   corpus-scale, not small-molecule, testing).
//! - `fpSize` buckets directly (`bitId % fpSize`) -- **no** count-simulation
//!   tail (unlike torsion/atom-pair): `PatternFingerprintMol`'s signature has
//!   no `nBitsPerEntry` parameter at all, confirmed from source before
//!   assuming the torsion/atom-pair tail would apply here too.
//!
//! **Not implemented** (mirrors this series' established chirality/query
//! carve-outs): `tautomericFingerprint=True` (a second, alternate bond-hash
//! path for tautomer-invariant fingerprinting), and the `isQueryAtom`/
//! `isQueryBond` skip logic (only reachable when fingerprinting a
//! `QueryMolecule`/SMARTS pattern itself -- this module, like
//! `rdkit_torsion_fp`/`rdkit_atom_pair_fp`, targets fingerprinting concrete
//! molecules parsed from SMILES, which never carry query atoms/bonds, so that
//! branch is unreachable dead code for this scope, not a gap).
//!
//! **Measured against local RDKit 2025.09.3**, default 2048-bit options:
//! exact on-bit agreement on the descriptor census (5000/5000), ChEMBL
//! fixture (5000/5000), NCI fixture (4991/4991 molecules parsed by both),
//! and special-chemistry stress fixture (4072/4072). The NCI file has eight
//! SMILES rejected by RDKit. This is corpus agreement, not a general
//! guarantee for all chemical structures or RDKit versions.

mod specialized;

use std::sync::LazyLock;

use chematic_core::{AtomIdx, BondOrder, Molecule};
use chematic_perception::aromaticity::{AromaticityAlgorithm, assign_aromaticity_ex};
use chematic_smarts::{MatchConfig, QueryMolecule, parse_smarts};

use crate::bitvec::BitVec2048;
use crate::rdkit_morgan_hash::hash_combine;

/// RDKit's `pqs[]` (`PatternFingerprints.cpp`), verbatim and in order --
/// 1-based position feeds directly into each pattern's hash seed.
const PATTERNS: [&str; 13] = [
    "[*]~[*]",
    "[*]~[*]~[*]",
    "[R]~1~[R]~[R]~1",
    "[*]~[*](~[*])~[*]",
    "[R]~1[R]~[R]~[R]~1",
    "[*]~[*]~[*](~[*])~[*]",
    "[R]~1~[R]~[R]~[R]~[R]~1",
    "[R]~1~[R]~[R]~[R]~[R]~[R]~1",
    "[R](@[R])(@[R])~[R]~[R](@[R])(@[R])",
    "[R](@[R])(@[R])~[R]@[R]~[R](@[R])(@[R])",
    "[*]~[R](@[R])@[R](@[R])~[*]",
    "[*]~[R](@[R])@[R]@[R](@[R])~[*]",
    "[*]",
];

/// [`PATTERNS`], pre-compiled once. `chematic-smarts`'s own docs note that
/// re-parsing a SMARTS string is the dominant overhead in repeated matching --
/// these 13 patterns are fixed and reused for every molecule.
struct CompiledPattern {
    query: std::sync::Arc<QueryMolecule>,
    prepared: chematic_smarts::match_vf2::PreparedQuery,
    plan: Option<specialized::Plan>,
}

static COMPILED_PATTERNS: LazyLock<Vec<CompiledPattern>> = LazyLock::new(|| {
    PATTERNS
        .iter()
        .map(|s| {
            let query = std::sync::Arc::new(
                parse_smarts(s).unwrap_or_else(|e| panic!("built-in pattern '{s}': {e}")),
            );
            let prepared = chematic_smarts::match_vf2::PreparedQuery::new(query.clone());
            let plan = specialized::Plan::compile(&query);
            CompiledPattern {
                query,
                prepared,
                plan,
            }
        })
        .collect()
});

/// RDKit's raw `Bond::BondType` enum integer, for the bond types that can
/// occur on a concrete (non-query) `Molecule`'s own bonds. `Aromatic` is
/// handled by the caller (always `12`, regardless of Kekule order -- see
/// module doc comment); `Up`/`Down` are chematic's own stereo-annotated
/// single bonds, hashed as plain `SINGLE` like every other single-bond
/// context in this crate (matching [`crate::rdkit_torsion::num_pi_electrons`]'s
/// own treatment).
fn rdkit_bond_type_code(order: BondOrder) -> u32 {
    match order {
        BondOrder::Single | BondOrder::Up | BondOrder::Down | BondOrder::QueryAny => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
        BondOrder::Aromatic => 12,
        BondOrder::Dative => 17,
        BondOrder::Zero => 21,
        // Query-only bond orders never occur on a concrete Molecule's own
        // bonds (only on QueryMolecule bonds, which are never hashed here).
        BondOrder::QuerySingleOrDouble
        | BondOrder::QuerySingleOrAromatic
        | BondOrder::QueryDoubleOrAromatic => 1,
    }
}

/// Two real bugs were found and fixed here, both via corpus-scale testing
/// (small hand-picked molecules missed both):
///
/// 1. **Missing re-perception on wholly-Kekulized input.** chematic's SMILES
///    parser preserves a Kekulized *input*'s literal alternating
///    single/double bond orders verbatim (round-trip fidelity), even for a
///    ring the atoms themselves are perceived as aromatic -- unlike RDKit,
///    which always normalizes a perceived-aromatic bond's type to `AROMATIC`
///    regardless of how the input SMILES wrote it. A raw `bond.order ==
///    Aromatic` check alone therefore missed every aromatic ring bond in
///    Kekule-notation input (repro: `S1C2=CC3=CC=CC=C3C=C2N=C1C4=CC=CC=C4`,
///    a benzothiazole fused to a naphtho ring, kept `Single`/`Double` bond
///    orders in chematic while RDKit reported `AROMATIC` for the same bonds
///    -- caught an NCI-corpus sample at 30.4% bit-exact).
/// 2. **Over-eager re-perception on partially-aromatic-marked input.**
///    Naively falling back to [`chematic_perception::AromaticityModel::is_bond_aromatic`] for
///    *every* non-literally-aromatic bond regressed a ChEMBL-corpus sample
///    from 100% to 94.1%: for a molecule like
///    `C1=C(c2ccccc2)N2CCCN=C2c2ccccc21` (two lowercase, literally-aromatic
///    pendant phenyls attached to a Kekule-written, genuinely non-aromatic
///    central ring), re-perceiving the whole molecule wrongly classified the
///    central ring as aromatic too. The fallback below therefore runs only
///    for molecules with zero literal aromatic bonds. Ring double bonds now
///    use the separate RDKit-parity graph view before query matching, which
///    also handles mixed aromatic/Kekule input without applying this older
///    fallback to the entire molecule.
fn matched_bond_code_slice(
    mol: &Molecule,
    bond_codes: &[u32],
    m: &[u32],
    a1: usize,
    a2: usize,
) -> u32 {
    let (bidx, _) = mol
        .bond_between(AtomIdx(m[a1]), AtomIdx(m[a2]))
        .expect("a matched pattern bond must exist between its mapped target atoms");
    bond_codes[bidx.0 as usize]
}

/// RDKit-bit-exact Pattern fingerprint, matching
/// `rdkit.Chem.PatternFingerprint(mol, fpSize=2048)` (the Python API's own
/// default, `tautomericFingerprint=False`).
pub fn rdkit_pattern_fp(mol: &Molecule) -> BitVec2048 {
    chematic_smiles::with_rdkit_model_molecule(mol, rdkit_pattern_fp_impl)
}

fn rdkit_pattern_fp_impl(mol: &Molecule) -> BitVec2048 {
    // Query matching and bond hashing must use the same sanitized graph.
    // A Kekule-written ring may become aromatic even when another part of
    // the input already has literal aromatic bonds.
    if crate::rdkit_fp_needs_aromatic_view(mol)
        && let Ok(view) = chematic_perception::apply_aromaticity_rdkit_parity_shared(mol).as_ref()
    {
        return rdkit_pattern_fp_input(&crate::rdkit_fp_view(view), true);
    }
    // RDKit fingerprints its sanitized graph: perchlorate as
    // `[Cl+3]([O-])3O`, organometallic dative bonds
    // ([`chematic_perception::rdkit_sanitize_cleanup`]).
    if let Some(cleaned) = chematic_perception::rdkit_sanitize_cleanup(mol) {
        return rdkit_pattern_fp_input(&cleaned, false);
    }
    rdkit_pattern_fp_input(mol, false)
}

/// [`rdkit_pattern_fp`] on the graph RDKit sees.
fn rdkit_pattern_fp_input(mol: &Molecule, trust_view: bool) -> BitVec2048 {
    const FP_SIZE: u32 = 2048;
    let mut fp = BitVec2048::new();
    let cfg = MatchConfig {
        uniquify: false,
        ..MatchConfig::ignoring_stereo()
    };
    // Molecules that already carry any literal `BondOrder::Aromatic` bond went
    // through *some* aromaticity-aware writer at some point -- trust every
    // bond's own stored order throughout such a molecule rather than
    // re-perceiving, since re-perception on a partially-Kekulized,
    // partially-aromatic-marked molecule is where chematic's own model most
    // often disagrees with RDKit's (see module doc comment). Only invoke
    // [`assign_aromaticity_ex`] for molecules with zero literal `Aromatic`
    // bonds anywhere (i.e. wholly Kekule-notation input), where it's the only
    // available aromaticity signal at all.
    let has_literal_aromatic_bond =
        trust_view || mol.bonds().any(|(_, b)| b.order == BondOrder::Aromatic);
    let aromaticity = if has_literal_aromatic_bond {
        None
    } else {
        Some(assign_aromaticity_ex(mol, AromaticityAlgorithm::RdkitLike))
    };

    // Hash inputs depend only on the target and are shared by every embedding.
    let atom_numbers: Vec<_> = mol
        .atoms()
        .map(|(idx, _)| crate::rdkit_atomic_num(mol, idx))
        .collect();
    let bond_codes: Vec<_> = mol
        .bonds()
        .map(|(idx, bond)| {
            if bond.order == BondOrder::Aromatic
                || aromaticity
                    .as_ref()
                    .is_some_and(|model| model.is_bond_aromatic(idx))
            {
                12
            } else {
                rdkit_bond_type_code(bond.order)
            }
        })
        .collect();

    // Only the embedding count and the set of per-embedding bit ids are
    // observable, so embeddings are visited without building result maps.
    let target = specialized::Target::new(mol);
    for (i, entry) in COMPILED_PATTERNS.iter().enumerate() {
        let CompiledPattern {
            query,
            prepared,
            plan,
        } = entry;
        let p_idx = (i + 1) as u32;
        let mut m_idx = p_idx
            .wrapping_add(query.atoms.len() as u32)
            .wrapping_add(query.bonds.len() as u32);
        let mut visit = |m: &[u32]| {
            let mut bit_id = p_idx;
            for &t in m {
                let an = atom_numbers[t as usize];
                bit_id = hash_combine(bit_id, an);
            }
            for qb in &query.bonds {
                let code = matched_bond_code_slice(mol, &bond_codes, m, qb.atom1, qb.atom2);
                bit_id = hash_combine(bit_id, code);
            }
            fp.set((bit_id % FP_SIZE) as usize);
            m_idx = hash_combine(m_idx, 0xBEEF);
            fp.set((m_idx % FP_SIZE) as usize);
        };
        if let Some(plan) = plan {
            target.for_each(plan, &mut visit);
        } else {
            let _ = prepared.for_each_embedding(mol, &cfg, &mut visit);
        }
    }
    fp
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    fn mol(s: &str) -> Molecule {
        parse(s).unwrap_or_else(|e| panic!("parse '{s}': {e}"))
    }

    #[test]
    fn deterministic() {
        let m = mol("CCO");
        assert_eq!(rdkit_pattern_fp(&m), rdkit_pattern_fp(&m));
    }

    #[test]
    fn kekule_ring_matches_rdkit_2025_09_3_pattern_oracle() {
        // The first case lost two ring-query embeddings when matching on the
        // raw double bond; the others hashed only part of an aromatized ring.
        for (smiles, expected_popcount, expected_digest) in [
            ("O=C1C=CC1=O", 83, 0x786c45703f671547),
            ("c1ccc2c(c1)C=Cc1ccccc1-2", 227, 0x2472463997c24a0a),
            ("C1=Cc2ccccc2N1", 139, 0x052c2ed58fa1f240),
        ] {
            let fp = rdkit_pattern_fp(&mol(smiles));
            assert_eq!(fp.popcount(), expected_popcount, "{smiles}");
            assert_eq!(
                crate::fingerprint_test_digest(&fp),
                expected_digest,
                "{smiles}"
            );
        }
    }

    #[test]
    fn different_molecules_differ() {
        assert_ne!(rdkit_pattern_fp(&mol("CCO")), rdkit_pattern_fp(&mol("CCN")));
    }

    #[test]
    fn single_atom_sets_at_least_one_bit() {
        // The "[*]" fragment pattern alone guarantees a nonzero fingerprint
        // for any non-empty molecule.
        assert_ne!(rdkit_pattern_fp(&mol("C")), BitVec2048::new());
    }
}
