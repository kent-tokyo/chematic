use super::*;
use chematic_smiles::parse;

fn benzene() -> Molecule {
    parse("c1ccccc1").unwrap()
}

fn ethane() -> Molecule {
    parse("CC").unwrap()
}

fn toluene() -> Molecule {
    parse("Cc1ccccc1").unwrap()
}

fn aspirin() -> Molecule {
    // Acetylsalicylic acid
    parse("CC(=O)Oc1ccccc1C(=O)O").unwrap()
}

fn methane() -> Molecule {
    parse("C").unwrap()
}

fn water() -> Molecule {
    parse("O").unwrap()
}

#[test]
fn benzene_ecfp4_nonzero() {
    let fp = ecfp4(&benzene());
    assert!(fp.popcount() > 0, "benzene ECFP4 must be non-zero");
}

#[test]
fn benzene_ecfp4_deterministic() {
    let fp1 = ecfp4(&benzene());
    let fp2 = ecfp4(&benzene());
    assert_eq!(fp1, fp2, "ECFP4 must be deterministic");
}

#[test]
fn ethane_vs_benzene_tanimoto_lt1() {
    let t = tanimoto_ecfp4(&ethane(), &benzene());
    assert!(t < 1.0, "ethane and benzene must differ (tanimoto={t})");
}

#[test]
fn benzene_vs_benzene_tanimoto_eq1() {
    let t = tanimoto_ecfp4(&benzene(), &benzene());
    assert_eq!(t, 1.0, "identical molecules must have tanimoto == 1.0");
}

#[test]
fn bitinfo_fp_matches_ecfp4() {
    // The fp returned alongside bitInfo must equal the plain ecfp4 output.
    let mol = aspirin();
    let (fp, _info) = ecfp_with_bitinfo(&mol, &EcfpConfig::default());
    assert_eq!(fp, ecfp4(&mol), "bitInfo fp must match ecfp4");
}

#[test]
fn bitinfo_keys_are_set_bits_and_valid() {
    let mol = aspirin();
    let n = mol.atom_count() as u32;
    let (fp, info) = ecfp_with_bitinfo(&mol, &EcfpConfig::default());
    assert!(!info.is_empty());
    for (&bit, envs) in &info {
        assert!(fp.get(bit), "every bitInfo key must be a set bit");
        for &(atom, radius) in envs {
            assert!(atom < n, "atom idx in range");
            assert!(radius <= 2, "radius within ECFP4 (<=2)");
        }
    }
}

#[test]
fn benzene_vs_toluene_tanimoto_between() {
    let t = tanimoto_ecfp4(&benzene(), &toluene());
    assert!(t > 0.0, "benzene and toluene share bits (tanimoto={t})");
    assert!(
        t < 1.0,
        "benzene and toluene are not identical (tanimoto={t})"
    );
}

#[test]
fn aspirin_ecfp4_many_bits() {
    let fp = ecfp4(&aspirin());
    assert!(
        fp.popcount() > 5,
        "aspirin ECFP4 must have more than 5 bits set (got {})",
        fp.popcount()
    );
}

#[test]
fn ecfp6_vs_ecfp4_benzene_differ() {
    let fp4 = ecfp4(&benzene());
    let fp6 = ecfp6(&benzene());
    // Larger radius explores more environment — the bit counts should differ
    // because radius-3 adds new hash values not present at radius-2.
    assert_ne!(
        fp4.popcount(),
        fp6.popcount(),
        "ECFP6 and ECFP4 should produce different bit counts for benzene"
    );
}

#[test]
fn methane_ecfp4_nonzero() {
    let fp = ecfp4(&methane());
    assert!(fp.popcount() > 0, "methane ECFP4 must be non-zero");
}

#[test]
fn water_ecfp4_nonzero() {
    let fp = ecfp4(&water());
    assert!(fp.popcount() > 0, "water ECFP4 must be non-zero");
}

#[test]
fn tanimoto_ecfp4_benzene_self_is_one() {
    let t = tanimoto_ecfp4(&benzene(), &benzene());
    assert_eq!(t, 1.0, "tanimoto_ecfp4 of identical molecules must be 1.0");
}

#[test]
fn tanimoto_ecfp4_methane_vs_benzene_lt_half() {
    let t = tanimoto_ecfp4(&methane(), &benzene());
    assert!(
        t < 0.5,
        "methane and benzene should be very dissimilar (tanimoto={t})"
    );
}

// ── morgan_fp_counts ─────────────────────────────────────────────────────

#[test]
fn morgan_counts_radius0_atom_count() {
    // At radius 0, one hash per atom.
    let m = benzene();
    let counts = morgan_fp_counts(&m, 0);
    let total: u32 = counts.values().sum();
    assert_eq!(
        total,
        m.atom_count() as u32,
        "radius-0 total count == atom_count"
    );
}

#[test]
fn morgan_counts_radius2_total_grows() {
    // Each additional radius adds one hash per atom → total = n * (radius+1).
    let m = methane();
    let n = m.atom_count() as u32;
    let r = 2u32;
    let counts = morgan_fp_counts(&m, r);
    let total: u32 = counts.values().sum();
    assert_eq!(
        total,
        n * (r + 1),
        "methane total = atom_count * (radius+1)"
    );
}

#[test]
fn morgan_counts_benzene_symmetry() {
    // All 6 benzene C atoms are equivalent → radius-0 yields 1 unique hash.
    let m = benzene();
    let counts = morgan_fp_counts(&m, 0);
    assert_eq!(
        counts.len(),
        1,
        "benzene has one unique radius-0 environment"
    );
    assert_eq!(
        *counts.values().next().unwrap(),
        6,
        "that environment appears 6 times"
    );
}

#[test]
fn morgan_counts_empty_mol_is_empty() {
    use chematic_core::MoleculeBuilder;
    let m = MoleculeBuilder::new().build();
    let counts = morgan_fp_counts(&m, 2);
    assert!(counts.is_empty(), "empty molecule yields empty count map");
}

#[test]
fn morgan_counts_deterministic() {
    let m = aspirin();
    let c1 = morgan_fp_counts(&m, 2);
    let c2 = morgan_fp_counts(&m, 2);
    assert_eq!(c1, c2, "morgan_fp_counts must be deterministic");
}

#[test]
fn morgan_counts_consistent_with_ecfp_bits() {
    // Every hash in the count map should be reachable from the ecfp bit set
    // (after folding to 2048 bits).  This checks the same hash scheme.
    let m = toluene();
    let fp = ecfp(
        &m,
        &EcfpConfig {
            radius: 2,
            nbits: 2048,
            use_chirality: false,
            use_double_fold: false,
        },
    );
    let counts = morgan_fp_counts(&m, 2);
    for &hash in counts.keys() {
        let bit = (hash % 2048) as usize;
        assert!(
            fp.get(bit),
            "bit {bit} from count map not set in ECFP bitvec"
        );
    }
}

// -- Chirality tests ------------------------------------------------------

#[test]
fn ecfp4_ignores_chirality_by_default() {
    // L-alanine and D-alanine should produce the same ECFP4 when
    // use_chirality=false (default), since chirality is not in the hash.
    let l_ala = parse("N[C@@H](C)C(=O)O").unwrap();
    let d_ala = parse("N[C@H](C)C(=O)O").unwrap();
    let fp_l = ecfp4(&l_ala);
    let fp_d = ecfp4(&d_ala);
    assert_eq!(
        fp_l, fp_d,
        "L/D-alanine ECFP4 should be identical when use_chirality=false"
    );
}

#[test]
fn ecfp4_distinguishes_enantiomers_with_chirality() {
    // With use_chirality=true, L-alanine and D-alanine must have different FPs.
    let l_ala = parse("N[C@@H](C)C(=O)O").unwrap();
    let d_ala = parse("N[C@H](C)C(=O)O").unwrap();
    let config = EcfpConfig {
        radius: 2,
        nbits: 2048,
        use_chirality: true,
        use_double_fold: false,
    };
    let fp_l = ecfp(&l_ala, &config);
    let fp_d = ecfp(&d_ala, &config);
    assert_ne!(
        fp_l, fp_d,
        "L/D-alanine ECFP4 must differ when use_chirality=true"
    );
    // Tanimoto < 1.0 confirms they are not identical.
    assert!(
        fp_l.tanimoto(&fp_d) < 1.0,
        "Tanimoto of L/D-alanine must be < 1.0 with use_chirality"
    );
}

#[test]
fn ecfp4_distinguishes_allene_enantiomers_with_chirality() {
    let first = parse("CC=[C@AL1]=CCC").unwrap();
    let second = parse("CC=[C@AL2]=CCC").unwrap();
    let config = EcfpConfig {
        radius: 2,
        nbits: 2048,
        use_chirality: true,
        use_double_fold: false,
    };
    assert_ne!(ecfp(&first, &config), ecfp(&second, &config));
    assert_eq!(ecfp4(&first), ecfp4(&second));
}

#[test]
fn ecfp4_non_chiral_generates_with_chirality_flag() {
    // Non-chiral molecules like benzene should generate valid ECFP with use_chirality flag.
    // This test verifies that use_chirality=true doesn't break on achiral molecules.
    let mol = parse("c1ccccc1").unwrap(); // Benzene — no stereo centers.
    let config = EcfpConfig {
        radius: 2,
        nbits: 2048,
        use_chirality: true,
        use_double_fold: false,
    };
    let fp = ecfp(&mol, &config);
    assert!(
        fp.popcount() > 0,
        "Benzene should generate non-empty ECFP4 with use_chirality=true"
    );
}

// -----------------------------------------------------------------------
// Implicit vs. explicit hydrogen representation (CDK issue #1084 pattern)
// -----------------------------------------------------------------------
//
// chematic's molecule model stores only heavy atoms; implicit H counts are
// computed on demand via `implicit_hcount()`.  When a SMILES contains
// explicit H atoms (e.g. `[H]O` or `[OH2]`), those atoms ARE stored in
// the molecular graph and WILL change the ECFP invariant for the heavy
// atom they're bonded to (its degree increases and its implicit_hcount
// decreases).  This is the expected behaviour for a graph-based fingerprint
// and mirrors CDK / RDKit behaviour.  These tests document it explicitly.

#[test]
fn ecfp4_implicit_h_water_vs_no_atoms() {
    // "O" has 1 heavy atom (O) with 2 implicit H.
    // "[OH2]" is the same molecule: O with explicit H count = 2 but still
    // only 1 heavy atom (implicit H also = 0 because OH2 bracket sets it).
    // Both should produce the same fingerprint.
    let implicit = parse("O").unwrap();
    let bracketed = parse("[OH2]").unwrap();
    assert_eq!(
        ecfp4(&implicit),
        ecfp4(&bracketed),
        "[OH2] and O should give the same ECFP4 (same heavy-atom graph)"
    );
}

#[test]
fn ecfp4_explicit_h_atom_changes_fingerprint() {
    // "[H]O[H]" parses as 3 atoms: H-O-H.  The O atom now has degree=2
    // and implicit_hcount=0, so its Morgan invariant differs from the
    // single-atom "O" (degree=0, implicit_hcount=2).  The fingerprint
    // must differ — this documents the expected behaviour when explicit
    // H atoms are present in the molecular graph.
    let implicit = parse("O").unwrap();
    let explicit_h = parse("[H]O[H]").unwrap();
    assert_ne!(
        ecfp4(&implicit),
        ecfp4(&explicit_h),
        "explicit H atoms in the graph change the ECFP4"
    );
}

#[test]
fn ecfp4_implicit_vs_explicit_h_in_organic_molecule() {
    // Methanol "CO" vs "C([H])([H])([H])O" — the second form has 3
    // explicit H atoms on C, which changes C's degree and implicit_hcount.
    // These are different molecular graphs → different ECFP4.
    let implicit = parse("CO").unwrap();
    let explicit_h = parse("C([H])([H])([H])O").unwrap();
    assert_ne!(
        ecfp4(&implicit),
        ecfp4(&explicit_h),
        "methanol with explicit H atoms has a different heavy-atom neighbourhood"
    );
}

// ── EcfpInvariantMode::RdkitMorgan edge-case fixtures ──────────────────
//
// Every equivalence/non-equivalence asserted here was independently
// verified against RDKit 2026.03.3's `GetConnectivityInvariants` (see
// scripts/validation/ecfp_rdkit_invariant_parity.py and
// scripts/ecfp_rdkit_edge_fixtures.csv) -- 100% partition agreement on
// this fixture set (including cross-atom isotope/charge stress cases)
// and the full 5,000-molecule ChEMBL corpus, no residual.

fn rdkit_inv(mol: &Molecule) -> Vec<u64> {
    atom_invariants(mol, EcfpInvariantMode::RdkitMorgan)
}

#[test]
fn rdkit_mode_ignores_explicit_h_in_degree() {
    // Unlike Chematic mode (see `ecfp4_implicit_vs_explicit_h_in_organic_molecule`
    // above), RDKit's total-degree component counts H the same way
    // regardless of spelling -- verified: methane's C gets the same
    // RDKit invariant whether all 4 H are implicit or all 4 are
    // explicit atoms.
    let implicit = parse("C").unwrap();
    let explicit_h = parse("[H]C([H])([H])[H]").unwrap();
    assert_eq!(
        rdkit_inv(&implicit)[0],
        rdkit_inv(&explicit_h)[1],
        "RdkitMorgan mode must not distinguish implicit vs explicit H representation"
    );
}

#[test]
fn rdkit_mode_ignores_aromaticity() {
    // The whole point of this mode: benzene's aromatic ring carbon and
    // cyclohexadiene's non-aromatic sp2 ring carbon (same degree/H/ring
    // membership, only aromaticity differs) must be invariant-equivalent.
    let benzene = parse("c1ccccc1").unwrap();
    let kekule_diene = parse("C1=CC=CC=C1").unwrap();
    assert_eq!(
        rdkit_inv(&benzene)[0],
        rdkit_inv(&kekule_diene)[0],
        "RdkitMorgan mode must not distinguish aromatic from Kekule sp2 ring atoms"
    );
}

#[test]
fn rdkit_mode_distinguishes_ring_from_acyclic() {
    let cyclohexane = parse("C1CCCCC1").unwrap();
    let hexane = parse("CCCCCC").unwrap();
    assert_ne!(
        rdkit_inv(&cyclohexane)[0],
        rdkit_inv(&hexane)[1], // hexane's atom 1 is a chain CH2, same degree/H as the ring atom
        "RdkitMorgan mode must still distinguish ring membership"
    );
}

#[test]
fn rdkit_mode_distinguishes_charge() {
    let pyridine_n = parse("c1ccncc1").unwrap();
    let pyridinium_n = parse("c1cc[nH+]cc1").unwrap();
    // Ring N in each case is atom index 3.
    assert_ne!(
        rdkit_inv(&pyridine_n)[3],
        rdkit_inv(&pyridinium_n)[3],
        "RdkitMorgan mode must still distinguish formal charge (and the H it brings)"
    );
}

#[test]
fn rdkit_mode_charge_stress_full_i8_range_no_collision() {
    // The Chematic-mode `+8` clamp would collide e.g. charge -10 and
    // charge -11 (both clamp to the same byte). RdkitMorgan mode must
    // not inherit that: every formal charge in a wide, deliberately
    // out-of-clamp-range sweep must map to a distinct invariant (same
    // degree/H/ring/isotope otherwise, only charge varies).
    let mut invs = Vec::new();
    for charge in [-20i8, -10, -9, -8, -1, 0, 1, 8, 9, 10, 20, 100, 127] {
        let mut mol = parse("C").unwrap();
        let idx = AtomIdx(0);
        let mut atom = mol.atom(idx).clone();
        atom.charge = charge;
        let mut builder = chematic_core::MoleculeBuilder::new();
        builder.add_atom(atom);
        mol = builder.build();
        invs.push(rdkit_inv(&mol)[0]);
    }
    let unique: std::collections::HashSet<_> = invs.iter().collect();
    assert_eq!(
        unique.len(),
        invs.len(),
        "every charge in the sweep must produce a distinct invariant, got {invs:?}"
    );
}

#[test]
fn rdkit_mode_isotope_unspecified_equals_most_common() {
    // Verified against RDKit: an atom with no isotope specified and one
    // with its isotope explicitly set to the element's most common value
    // are invariant-equivalent (both are the delta=0 baseline).
    let unspecified = parse("C").unwrap();
    let explicit_12 = parse("[12CH4]").unwrap();
    assert_eq!(
        rdkit_inv(&unspecified)[0],
        rdkit_inv(&explicit_12)[0],
        "unspecified isotope and the most-common isotope must both be delta=0"
    );
}

#[test]
fn rdkit_mode_isotope_carbon_12_13_same_class() {
    // Fixed: RDKit's real deltaMass truncates `13.00335 - 12.011 =
    // 0.992` toward zero to `0`, the same as carbon-12's `12.00000 -
    // 12.011 = -0.011 -> 0` -- verified against RDKit, not assumed.
    // Cross-atom (not single-atom) so the partition comparison is
    // actually exercised: a 1-heavy-atom molecule's partition is
    // trivially "1 class" regardless of the invariant.
    let mol = parse("[12CH3][13CH3]").unwrap();
    let inv = rdkit_inv(&mol);
    assert_eq!(
        inv[0], inv[1],
        "carbon-12 and carbon-13 must be the same invariant class, matching RDKit"
    );
}

#[test]
fn rdkit_mode_isotope_carbon_11_12_same_class() {
    // The counterexample that caught the previous partial-table
    // fallback: carbon-11 (11.0114336, not in the original hand-picked
    // 12/13/14 table) truncated via the `mass_number as f64`
    // approximation to `(11.0 - 12.011) as i32 = -1`, disagreeing with
    // RDKit's real `(11.0114336 - 12.011) as i32 = 0` -- same as
    // carbon-12. Now backed by the full generated table
    // (RDKIT_ISOTOPE_DELTA_TABLE), not an approximation.
    let mol = parse("[11CH3][12CH3]").unwrap();
    let inv = rdkit_inv(&mol);
    assert_eq!(
        inv[0], inv[1],
        "carbon-11 and carbon-12 must be the same invariant class, matching RDKit"
    );
}

#[test]
fn rdkit_mode_isotope_carbon_10_11_different_class() {
    // `10.0168532 - 12.011 = -1.994` truncates to `-1`, different from
    // carbon-11's `0`.
    let mol = parse("[10CH3][11CH3]").unwrap();
    let inv = rdkit_inv(&mol);
    assert_ne!(
        inv[0], inv[1],
        "carbon-10 and carbon-11 must be different invariant classes, matching RDKit"
    );
}

#[test]
fn rdkit_mode_isotope_carbon_10_12_different_class() {
    let mol = parse("[10CH3][12CH3]").unwrap();
    let inv = rdkit_inv(&mol);
    assert_ne!(
        inv[0], inv[1],
        "carbon-10 and carbon-12 must be different invariant classes, matching RDKit"
    );
}

#[test]
fn rdkit_isotope_delta_table_is_sorted_for_binary_search() {
    // rdkit_isotope_delta_for's binary_search_by_key requires the table
    // to be sorted by (atomic_number, mass_number) -- a corrupted or
    // wrongly-regenerated table would silently give wrong lookups
    // rather than an error, so check the precondition explicitly rather
    // than trusting the generator forever.
    let table = crate::rdkit_isotope_delta_table::RDKIT_ISOTOPE_DELTA_TABLE;
    for w in table.windows(2) {
        let (z0, a0, _) = w[0];
        let (z1, a1, _) = w[1];
        assert!(
            (z0, a0) < (z1, a1),
            "table must be strictly sorted by (atomic_number, mass_number): \
                 ({z0}, {a0}) is not before ({z1}, {a1})"
        );
    }
}

#[test]
fn rdkit_isotope_delta_table_exhaustive_lookup_round_trip() {
    // Every one of the table's 3,111 (atomic_number, mass_number,
    // delta) rows -- generated directly from RDKit 2026.03.3's
    // PeriodicTable, covering every isotope RDKit itself recognizes for
    // every element -- must round-trip through rdkit_isotope_delta_for
    // exactly. This is the actual "full RDKit-supported isotope delta
    // table: mismatch = 0" gate: not a hand-picked sample, all 3,111
    // rows, checked against chematic's own lookup path (the table's
    // *values* are RDKit's by construction; this exhaustively verifies
    // the Rust binary-search lookup never returns the wrong one).
    let table = crate::rdkit_isotope_delta_table::RDKIT_ISOTOPE_DELTA_TABLE;
    let mismatches: Vec<_> = table
        .iter()
        .filter(|&&(z, a, delta)| rdkit_isotope_delta_for(z, a) != Some(delta))
        .collect();
    assert!(
        mismatches.is_empty(),
        "{}/{} table entries did not round-trip through rdkit_isotope_delta_for, first: {:?}",
        mismatches.len(),
        table.len(),
        &mismatches[..mismatches.len().min(5)]
    );
}

/// Parse a single-atom SMILES and return atom 0's raw RdkitMorgan
/// isotope delta directly (not just whether it matches another atom's
/// class) -- needed to catch a uniform off-by-N shift that a
/// partition-only comparison can't distinguish from "correct".
fn isotope_delta_for_smiles(smi: &str) -> i32 {
    let mol = parse(smi).unwrap();
    rdkit_isotope_delta(&mol, AtomIdx(0))
}

#[test]
fn rdkit_mode_isotope_unrecognized_uses_average_atomic_weight_fallback() {
    // Mass numbers 499/500 aren't real carbon isotopes RDKit's
    // PeriodicTable recognizes (confirmed: GetMassForIsotope(6, 500) ==
    // 0.0), so they fall back to RDKit's own defined behavior for an
    // unrecognized explicit isotope: Atom::getMass() returns the raw
    // mass number itself (confirmed directly via RDKit's
    // Atom.GetMass(), not inferred -- [500CH4]'s GetMass() is exactly
    // 500.0). deltaMass = mass_number - average_atomic_weight,
    // truncated toward zero: `500.0 - 12.011 = 487.989 -> 487`,
    // `499.0 - 12.011 = 486.989 -> 486`. Using chematic-core's
    // monoisotopic Element::atomic_mass() (12.000) here instead would
    // give 488/487 -- silently wrong by exactly 1, a uniform shift a
    // partition-only comparison (same molecule's atoms all shifted
    // together) would never catch.
    assert_eq!(isotope_delta_for_smiles("[500CH4]"), 487);
    assert_eq!(isotope_delta_for_smiles("[499CH4]"), 486);
}

#[test]
fn rdkit_mode_isotope_recognized_raw_delta_values() {
    // Exact raw deltas (not just partition membership) for a few
    // in-table isotopes, cross-checked against
    // RDKIT_ISOTOPE_DELTA_TABLE directly.
    assert_eq!(isotope_delta_for_smiles("[12CH4]"), 0);
    assert_eq!(isotope_delta_for_smiles("[13CH4]"), 0);
    assert_eq!(isotope_delta_for_smiles("[14CH4]"), 1);
    assert_eq!(isotope_delta_for_smiles("[11CH4]"), 0);
    assert_eq!(isotope_delta_for_smiles("[10CH4]"), -1);
}

#[test]
fn rdkit_mode_isotope_carbon_12_14_different_class() {
    // `14.00324 - 12.011 = 1.992` truncates to `1`, different from
    // carbon-12/13's `0`. `[12CH4]`/`[14CH4]` are each a single bracket
    // atom (H4 is the bracket's compact hydrogen-count field, not
    // separate graph atoms) -- two disconnected fragments = 2 atoms
    // total, indices 0 and 1.
    let mol = parse("[12CH4].[14CH4]").unwrap();
    let inv = rdkit_inv(&mol);
    assert_ne!(
        inv[0], inv[1],
        "carbon-12 and carbon-14 must be different invariant classes, matching RDKit"
    );
}

#[test]
fn rdkit_mode_isotope_oxygen_15_16_same_class() {
    // `15.00011 - 15.999 = -0.999` and `15.99491 - 15.999 = -0.004`
    // both truncate to `0`.
    let mol = parse("[15OH2].[16OH2]").unwrap();
    let inv = rdkit_inv(&mol);
    assert_eq!(
        inv[0], inv[1],
        "oxygen-15 and oxygen-16 must be the same invariant class, matching RDKit"
    );
}

#[test]
fn rdkit_mode_isotope_oxygen_16_17_different_class() {
    // `16.99913 - 15.999 = 1.000` truncates to `1`, different from
    // oxygen-16's `0`.
    let mol = parse("[16OH2].[17OH2]").unwrap();
    let inv = rdkit_inv(&mol);
    assert_ne!(
        inv[0], inv[1],
        "oxygen-16 and oxygen-17 must be different invariant classes, matching RDKit"
    );
}

#[test]
fn rdkit_mode_isotope_oxygen_16_18_different_class() {
    // `17.99916 - 15.999 = 2.000` truncates to `2`, different from both
    // oxygen-16 (`0`) and oxygen-17 (`1`).
    let mol = parse("[16OH2].[18OH2]").unwrap();
    let inv = rdkit_inv(&mol);
    assert_ne!(
        inv[0], inv[1],
        "oxygen-16 and oxygen-18 must be different invariant classes, matching RDKit"
    );
}

#[test]
fn rdkit_mode_isotope_multi_element_stress() {
    // A single connected molecule carrying isotope labels on three
    // different elements at once (carbon-13, nitrogen-15, oxygen-18) --
    // each atom's isotope delta must be independently correct, not just
    // in isolation. `[13CH2]([15NH2])[18OH]` -- aminomethanol-shaped.
    let mol = parse("[13CH2]([15NH2])[18OH]").unwrap();
    let unlabeled = parse("C(N)O").unwrap();
    let inv = rdkit_inv(&mol);
    let inv_ref = rdkit_inv(&unlabeled);
    // C: 13.00335-12.011=0.992->0 (same as unlabeled C, atom 0)
    assert_eq!(
        inv[0], inv_ref[0],
        "carbon-13 in a multi-isotope molecule must still be delta=0"
    );
    // N: 15.00011-14.007=0.993->0 (same as unlabeled N, atom 1)
    assert_eq!(
        inv[1], inv_ref[1],
        "nitrogen-15 in a multi-isotope molecule must still be delta=0"
    );
    // O: 17.99916-15.999=2.000->2 (different from unlabeled O, atom 2)
    assert_ne!(
        inv[2], inv_ref[2],
        "oxygen-18 in a multi-isotope molecule must be delta=2, not delta=0"
    );
}

/// The fingerprints read ring membership from the linear-time flags; it must
/// be the membership of the SSSR they were defined with.
#[test]
fn ring_atom_flags_agree_with_sssr_membership() {
    for smiles in [
        "CCO",
        "C1CC1CC",
        "c1ccc(-c2ccccc2)cc1",
        "C1CCC2(CC1)CCCCC2",
        "C1C2CC3CC1CC(C2)C3",
        "C1CC2CCC1CC2.CCO",
        "C1CC1C=CC1CCCCCCCCCCC1",
        "C12C3C4C1C5C2C3C45",
        "[NH3]->[Cu]1<-NCCN->1",
        "C[N+]12CCC(CC1)C2",
    ] {
        let mol = parse(smiles).unwrap();
        let rings = chematic_perception::find_sssr(&mol);
        let expected: Vec<bool> = mol.atoms().map(|(i, _)| rings.contains_atom(i)).collect();
        // A fresh copy, so nothing is shared with the SSSR above.
        assert_eq!(ring_atom_flags(&mol.clone()), expected, "{smiles}");
    }
}
