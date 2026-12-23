use super::*;
use chematic_smiles::parse;

#[test]
fn expanded_octet_targets_use_distinct_sites_for_distorted_input() {
    let mol = parse("FS(F)(F)(F)(F)F").unwrap();
    let center = AtomIdx(1);
    let mut coords = generate_coords(&mol);
    coords.set(AtomIdx(3), coords.get(AtomIdx(2)));
    let targets = expanded_octet_angle_targets(&mol, center, &coords);
    assert_eq!(targets.len(), 15);
    let trans = targets
        .iter()
        .filter(|(_, _, angle)| (*angle - PI).abs() < 1e-8)
        .count();
    let cis = targets
        .iter()
        .filter(|(_, _, angle)| (*angle - PI / 2.0).abs() < 1e-8)
        .count();
    assert_eq!((cis, trans), (12, 3));
}

#[test]
fn expanded_octet_domains_counts_bonds_and_lone_pairs() {
    for (smiles, expected) in [
        ("FS(F)(F)(F)(F)F", Some((6, 0))),
        ("ClP(Cl)(Cl)(Cl)Cl", Some((5, 0))),
        ("FS(F)(F)F", Some((4, 1))),
        ("FCl(F)F", Some((3, 2))),
        ("F[Xe]F", Some((2, 3))),
        ("F[Xe](F)(F)F", Some((4, 2))),
        ("FI(F)(F)(F)F", Some((5, 1))),
        ("O=[Xe](F)(F)(F)F", Some((5, 1))),
        ("F[Si-2](F)(F)(F)(F)F", Some((6, 0))),
        // Four domains or fewer: one ideal angle still describes them.
        ("CS(=O)C", None),
        ("OS(=O)(=O)O", None),
        ("FS(=O)(=O)F", None),
        ("ClP(Cl)(Cl)=O", None),
        ("F[Si](F)(F)F", None),
        ("CSC", None),
        ("C[N+](C)(C)C", None),
        ("FC(F)(F)F", None),
        ("c1sccc1", None),
    ] {
        let mol = parse(smiles).unwrap();
        assert_eq!(
            expanded_octet_domains(&mol, AtomIdx(1)),
            expected,
            "{smiles}"
        );
    }
}

#[test]
fn generate_coords_methane() {
    let mol = parse("C").unwrap();
    let coords = generate_coords(&mol);
    assert_eq!(coords.atom_count(), 1, "methane has 1 heavy atom");
    let p0 = coords.get(AtomIdx(0));
    assert_eq!(p0.x, 0.0, "first atom at origin");
}

#[test]
fn generate_coords_ethane_has_reasonable_distance() {
    let mol = parse("CC").unwrap();
    let coords = generate_coords(&mol);
    assert_eq!(coords.atom_count(), 2, "ethane has 2 carbons");
    let p0 = coords.get(AtomIdx(0));
    let p1 = coords.get(AtomIdx(1));
    let dist = p0.distance(&p1);
    // C-C single bond is ~1.54 Å, should be within ±0.15 Å
    assert!(
        (dist - 1.54).abs() < 0.15,
        "C-C distance should be ~1.54 Å, got {}",
        dist
    );
}

#[test]
fn generate_coords_benzene_has_6_atoms() {
    let mol = parse("c1ccccc1").unwrap();
    let coords = generate_coords(&mol);
    assert_eq!(coords.atom_count(), 6, "benzene has 6 carbons");
}

#[test]
fn generate_coords_cyclohexane_all_placed() {
    let mol = parse("C1CCCCC1").unwrap();
    let coords = generate_coords(&mol);
    assert_eq!(coords.atom_count(), 6, "cyclohexane has 6 carbons");
}

#[test]
fn generate_coords_disconnected_molecules() {
    let mol = parse("CC.CC").unwrap();
    let coords = generate_coords(&mol);
    assert_eq!(
        coords.atom_count(),
        4,
        "two ethanes (disconnected) have 4 carbons total"
    );
}

#[test]
fn generate_coords_propane_linear() {
    let mol = parse("CCC").unwrap();
    let coords = generate_coords(&mol);
    assert_eq!(coords.atom_count(), 3, "propane has 3 carbons");
    // Check that all atoms have valid positions (not all zero)
    let mut has_nonzero = false;
    for i in 0..3 {
        let p = coords.get(AtomIdx(i));
        if p.x != 0.0 || p.y != 0.0 || p.z != 0.0 {
            has_nonzero = true;
        }
    }
    assert!(
        has_nonzero,
        "at least some atoms should be placed away from origin"
    );
}

fn min_pairwise_distance(coords: &Coords3D, n: usize) -> f64 {
    let mut min_d = f64::MAX;
    for i in 0..n {
        for j in (i + 1)..n {
            let d = coords
                .get(AtomIdx(i as u32))
                .distance(&coords.get(AtomIdx(j as u32)));
            min_d = min_d.min(d);
        }
    }
    min_d
}

/// Asserts every BONDED pair in `mol` is finite and within
/// `[min_len, max_len]` Å. Deliberately distinct from
/// `min_pairwise_distance`, which only checks the single closest pair
/// over ALL atoms (bonded or not) -- it can miss a specific bonded
/// pair landing too far apart (a stretch only ever *increases*
/// distances, so it can't move the global minimum) while some
/// unrelated, non-bonded pair happens to be close. Panics with the
/// offending atom indices and distance so a failure is directly
/// actionable.
fn assert_bonded_pairs_sane(mol: &Molecule, coords: &Coords3D, min_len: f64, max_len: f64) {
    for (_, b) in mol.bonds() {
        let p1 = coords.get(b.atom1);
        let p2 = coords.get(b.atom2);
        let d = p1.distance(&p2);
        assert!(
            d.is_finite() && d >= min_len && d <= max_len,
            "bond {}-{} has length {d:.4} \u{c5}, expected finite and within [{min_len}, {max_len}] \u{c5}",
            b.atom1.0,
            b.atom2.0
        );
    }
}

#[test]
fn generate_coords_toluene_methyl_and_ipso_carbon_not_coincident() {
    // Regression test: `place_component` used to place a non-ring root
    // atom directly bonded to a ring at the fixed anchor (x_offset, 0, 0)
    // UNCONDITIONALLY, even when a ring had already been placed with its
    // own atom landing at that exact point (`place_rings` centres its
    // first ring at x_offset + ring_radius, putting the vertex
    // diametrically opposite k=0 at x = x_offset too). On plain toluene
    // this collided the methyl carbon with the ring's ipso carbon --
    // two chemically bonded atoms at (approximately) the same 3D point.
    let mol = parse("Cc1ccccc1").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 7, "toluene has 7 heavy atoms");
    let coords = generate_coords(&mol);
    let min_d = min_pairwise_distance(&coords, n);
    assert!(
        min_d > 0.5,
        "no two atoms should be within 0.5 \u{c5} of each other, got {min_d}"
    );
}

#[test]
fn generate_coords_para_disubstituted_ring_both_substituents_placed() {
    // Regression test: `dfs_place` used to be seeded only once, from the
    // component root -- once it reached an already-ring-placed atom it
    // stopped, so a substituent hanging off a *different* ring atom
    // than the one nearest the root was never visited and stayed at
    // `Coords3D::new_zeroed`'s (0, 0, 0) default. p-xylene has two
    // methyls on opposite ring atoms: only one was ever placed before
    // the fix.
    let mol = parse("Cc1ccc(C)cc1").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 8, "p-xylene has 8 heavy atoms");
    let coords = generate_coords(&mol);
    let min_d = min_pairwise_distance(&coords, n);
    assert!(
        min_d > 0.5,
        "no two atoms should be within 0.5 \u{c5} of each other, got {min_d}"
    );
}

#[test]
fn generate_coords_ring_with_tail_substituent_all_atoms_placed() {
    // Regression test, ibuprofen-shaped: a multi-atom substituent chain
    // (isopropyl + carboxyl) hanging off a ring atom that the initial
    // single-seed DFS never reached used to be left entirely at the
    // (0, 0, 0) default -- 5 atoms all exactly coincident.
    let mol = parse("CC(C)Cc1ccc(cc1)C(C)C(=O)O").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 15, "ibuprofen has 15 heavy atoms");
    let coords = generate_coords(&mol);
    let min_d = min_pairwise_distance(&coords, n);
    assert!(
        min_d > 0.3,
        "no two atoms should be nearly coincident, got min pairwise distance {min_d}"
    );
}

#[test]
fn generate_coords_anthracene_terminal_rings_not_superimposed() {
    // Regression test: `place_rings` used to iterate SSSR's raw ring
    // order and fuse each ring to whichever ring was placed immediately
    // before it. SSSR does NOT guarantee that order matches fusion
    // adjacency: for anthracene, SSSR returns [terminal ring A, terminal
    // ring C, middle ring B] -- ring C shares ZERO atoms with ring A
    // (only with the not-yet-placed ring B), so the old code's "0
    // already-placed atoms" branch silently reused ring A's exact
    // center for ring C, superimposing two entire terminal rings (6
    // atoms) on the same coordinates. This was independently discovered
    // while investigating issue #185 (chematic-ff's UFF minimizer
    // blowing up on naphthalene but reportedly not anthracene) --
    // anthracene's apparent "safety" turned out to be this collision
    // bug accidentally producing a degenerate-but-not-catastrophic
    // starting point, not genuine minimizer robustness: after this fix,
    // anthracene's `generate_coords` output blows up under
    // `chematic_ff::minimize_uff` too, same as naphthalene (see
    // `minimize.rs`'s `chematic_ff_own_uff_minimizer_blows_up_*` tests).
    let mol = parse("c1ccc2cc3ccccc3cc2c1").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 14, "anthracene has 14 heavy atoms");
    let coords = generate_coords(&mol);
    let min_d = min_pairwise_distance(&coords, n);
    assert!(
        min_d > 0.3,
        "no two atoms should be nearly coincident, got min pairwise distance {min_d}"
    );
    // NOT extended with `assert_bonded_pairs_sane` like the
    // biphenyl/terphenyl/meta-linked tests below: doing so here (during
    // this PR's review) surfaced FOUR distorted bonds at this molecule's
    // ring-fusion seams -- 0.8675 Å, 1.3163 Å, 2.0365 Å, 2.2644 Å,
    // not just the single 2.2644 Å this file's own commit history
    // previously (incorrectly) described as the only imperfection.
    // Confirmed by direct comparison (temporarily disabling this PR's
    // new bond-adjacency ordering edge and re-running) that these come
    // from the PRE-EXISTING `shared_atoms.len() >= 2` fuse branch above
    // -- its `ring_cy = (p0.y + p1.y) / 2.0 + r` always extends the new
    // ring in +y from the fusion bond's midpoint, regardless of which
    // direction is actually away from the rest of the structure. This
    // predates this PR entirely (shipped in `d45f91b`, this test's own
    // prior form never checked bond lengths, only
    // `min_pairwise_distance`) and is a different code path from the
    // "new island" direct-bond anchor this PR's biphenyl/terphenyl fix
    // touches -- not fixed here, flagged for a separate decision.
}

#[test]
fn generate_coords_biphenyl_disconnected_ring_islands_not_superimposed() {
    // Regression test: two rings connected only via a non-ring bond
    // (biphenyl) share zero atoms and are never fusion-adjacent -- a
    // genuine "new island" case, not a fusion-order bug. Before this
    // fix, a ring island beyond the very first reused whatever
    // `ring_cx`/`ring_cy` the previous, unrelated ring left behind
    // instead of anchoring fresh beyond it.
    //
    // The FIRST fix for this (anchor the new island at a fixed offset
    // beyond the rest of the component) traded that collision for a
    // different bug: it ignored the real single bond directly
    // connecting biphenyl's two rings entirely, stretching it to
    // exactly that fixed offset (measured: 5.0 Å, vs. an ideal ~1.5 Å
    // single bond) -- both endpoints were already `placed`, so
    // `dfs_place`'s chain walk (unplaced-neighbours only) never got a
    // chance to correct it. `min_pairwise_distance` alone could not
    // have caught this: a stretch only increases distances, so it
    // never becomes the global minimum. Fixed by detecting a direct
    // bond to an already-placed atom before falling back to the
    // fixed-offset anchor.
    let mol = parse("c1ccc(cc1)-c1ccccc1").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 12, "biphenyl has 12 heavy atoms");
    let coords = generate_coords(&mol);
    let min_d = min_pairwise_distance(&coords, n);
    assert!(
        min_d > 0.3,
        "no two atoms should be nearly coincident, got min pairwise distance {min_d}"
    );
    assert_bonded_pairs_sane(&mol, &coords, 1.0, 1.8);
}

#[test]
fn generate_coords_terphenyl_chain_of_new_island_rings_bond_lengths_sane() {
    // Regression test: a chain of 3+ rings, each directly bonded to the
    // next with zero shared atoms (so every ring after the first is a
    // "new island" per `order_rings_by_fusion_adjacency`), needs each
    // new-island anchor to extend away from the SPECIFIC ring it is
    // bonding to, not from the whole component's running centroid.
    // Using the whole-component centroid still collapsed the third
    // ring here (measured: 0.14 \u{c5} min pairwise distance) even after
    // fixing biphenyl's simpler 2-ring case, because by the time the
    // third ring is placed the average of rings 1+2 no longer points
    // "outward" from ring 2's own extent. Fixed by finding the
    // specific already-placed ring containing the connecting atom and
    // using only its own centroid.
    let mol = parse("c1ccc(cc1)-c1ccc(cc1)-c1ccccc1").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 18, "terphenyl has 18 heavy atoms");
    let coords = generate_coords(&mol);
    let min_d = min_pairwise_distance(&coords, n);
    assert!(
        min_d > 0.3,
        "no two atoms should be nearly coincident, got min pairwise distance {min_d}"
    );
    assert_bonded_pairs_sane(&mol, &coords, 1.0, 1.8);
}

#[test]
fn generate_coords_meta_linked_biaryl_bond_lengths_sane() {
    // Regression test: when the connecting ring atom sits on the side
    // of its ring FACING the already-placed structure (meta-linked,
    // unlike biphenyl's own para-like case), a fixed +X extension
    // direction points the new ring straight back into what's already
    // placed. Measured without the centroid-outward fix: 0.14 \u{c5}
    // min pairwise distance on this exact molecule.
    let mol = parse("c1ccc(cc1)-c1cccnc1").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 12, "3-phenylpyridine has 12 heavy atoms");
    let coords = generate_coords(&mol);
    let min_d = min_pairwise_distance(&coords, n);
    assert!(
        min_d > 0.3,
        "no two atoms should be nearly coincident, got min pairwise distance {min_d}"
    );
    assert_bonded_pairs_sane(&mol, &coords, 1.0, 1.8);
}

#[test]
fn generate_coords_spiro_ring_adjacency_unaffected() {
    // Positive control for the two fixes above: spiro rings share
    // EXACTLY ONE atom, so `order_rings_by_fusion_adjacency` correctly
    // marks the second ring `is_new_island = false` (fused, via the
    // existing shared-atom branch this PR does not touch) -- confirms
    // the new "new island direct-bond" logic never fires for spiro
    // systems and doesn't regress them.
    let mol = parse("C1CCC2(CC1)CCCCC2").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 11, "spiro[5.5]undecane has 11 heavy atoms");
    let coords = generate_coords(&mol);
    let min_d = min_pairwise_distance(&coords, n);
    assert!(
        min_d > 0.3,
        "no two atoms should be nearly coincident, got min pairwise distance {min_d}"
    );
    assert_bonded_pairs_sane(&mol, &coords, 1.0, 1.8);
}

#[test]
fn generate_coords_bibenzyl_chain_bridged_ring_islands_known_broken() {
    // NOT a regression test for a fix -- pins a KNOWN, still-open
    // limitation. `place_rings` places every ring in a component
    // before `dfs_place` walks any chain atom, so a ring reachable
    // from an already-placed ring only through a non-ring bridge (here
    // the -CH2CH2- of bibenzyl, PhCH2CH2Ph) has no already-placed atom
    // for the direct-bond anchor added in this PR to find -- it falls
    // through to the fixed +5 \u{c5}-offset anchor, which guarantees no
    // collision but not a correct bond length at the eventual
    // chain-to-ring junction. Fixing this needs `place_component`
    // restructured to interleave ring placement and chain DFS in true
    // graph order, not a targeted fix within `place_rings` alone --
    // out of scope here. This test exists so that future restructuring
    // has a ready-made regression fixture: it currently pins the
    // broken value so a fix is provable (this assertion should FAIL
    // once the underlying limitation is actually fixed, at which point
    // replace it with a `assert_bonded_pairs_sane` call instead of
    // deleting it).
    let mol = parse("c1ccccc1CCc1ccccc1").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 14, "bibenzyl has 14 heavy atoms");
    let coords = generate_coords(&mol);
    assert_bonded_pairs_sane(&mol, &coords, 1.0, 1.8);
}

#[test]
fn generate_coords_naphthalene_fusion_seam_known_broken() {
    // NOT a regression test for a fix -- pins a KNOWN, still-open
    // limitation (issue #255): the simplest possible 2-ring fusion
    // (exactly one shared edge) still hits `place_rings`'
    // `shared_atoms.len() >= 2` branch's fixed `+y` extension from the
    // fusion bond's midpoint, which is only correct when `+y` happens
    // to point away from the already-placed ring -- not guaranteed,
    // and not correct here. Genuinely absent from this file's test
    // suite before this addition; the file's only prior fused-ring
    // test (anthracene, 3 rings) deliberately avoided a bonded-pair
    // check for the same underlying reason (see that test's own
    // comment). This is #256 Phase 0 fixture work: pin naphthalene's
    // current broken value so the design doc's claim that a
    // connectivity-ordered rewrite should also close #255 is
    // checkable, not just asserted.
    let mol = parse("c1ccc2ccccc2c1").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 10, "naphthalene has 10 heavy atoms");
    let coords = generate_coords(&mol);
    assert_bonded_pairs_sane(&mol, &coords, 1.0, 1.8);
}

#[test]
fn generate_coords_quinoline_fused_heterocycle_known_broken() {
    // Same root cause and same measured value as naphthalene above
    // (identical 2-ring, 1-shared-edge fusion topology; the fused
    // pyridine nitrogen doesn't change which `place_rings` branch
    // fires) -- included as its own fixture, not merged into the
    // naphthalene test, so a future fix's coverage of at least one
    // fused *heterocycle* is checked explicitly, not inferred from an
    // all-carbon case.
    let mol = parse("c1ccc2ncccc2c1").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 10, "quinoline has 10 heavy atoms");
    let coords = generate_coords(&mol);
    assert_bonded_pairs_sane(&mol, &coords, 1.0, 1.8);
}

#[test]
fn generate_coords_phenanthrene_angular_fusion_known_broken() {
    // NOT a regression test for a fix -- pins a KNOWN, still-open
    // limitation (issue #255), same fixed-`+y` fusion-seam branch as
    // naphthalene above, but ANGULAR 3-ring fusion rather than linear
    // (unlike anthracene). This specific molecule matters beyond
    // general coverage: issue #255's own history records a reverted
    // overnight fix attempt (a 2-point rigid rotation of the ring
    // template onto the real shared-edge positions) that fixed
    // anthracene exactly but broke phenanthrene with two EXACT atom
    // coincidences plus a 3.7 \u{c5} stretch -- worse than today's
    // distortion. This fixture exists so any future fix attempt is
    // checked against phenanthrene from the start, not discovered to
    // regress it after the fact.
    let mol = parse("c1ccc2c(c1)ccc1ccccc12").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 14, "phenanthrene has 14 heavy atoms");
    let coords = generate_coords(&mol);
    assert_bonded_pairs_sane(&mol, &coords, 1.0, 1.8);
}

#[test]
fn generate_coords_pyrene_multi_ring_fusion_known_broken() {
    // NOT a regression test for a fix -- pins a KNOWN, still-open
    // limitation (issue #255), same fixed-`+y` fusion-seam branch,
    // 4-ring fusion. Also part of #255's reverted-fix history: the
    // same overnight attempt that broke phenanthrene also produced an
    // exact atom coincidence here. Highest-multiplicity fusion case
    // in this file's fixture set.
    let mol = parse("c1cc2ccc3cccc4ccc(c1)c2c34").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 16, "pyrene has 16 heavy atoms");
    let coords = generate_coords(&mol);
    assert_bonded_pairs_sane(&mol, &coords, 1.0, 1.8);
}

#[test]
fn generate_coords_diphenylmethane_chain_bridge_length_1_known_broken() {
    // NOT a regression test for a fix -- pins a KNOWN, still-open
    // limitation (issue #256), same root cause as the bibenzyl test
    // below but at the SHORTEST possible ring-chain-ring bridge (a
    // single -CH2- atom, vs. bibenzyl's -CH2CH2-). Confirms #256's
    // bug isn't specific to a 2-atom bridge -- even the minimal case
    // still finds no already-placed anchor for `place_rings`' direct-
    // bond check, since the ONE bridging atom is itself unplaced at
    // `place_rings` time.
    let mol = parse("c1ccccc1Cc1ccccc1").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 13, "diphenylmethane has 13 heavy atoms");
    let coords = generate_coords(&mol);
    assert_bonded_pairs_sane(&mol, &coords, 1.0, 1.8);
}

#[test]
fn generate_coords_diphenylpropane_chain_bridge_length_3_known_broken() {
    // Same root cause as bibenzyl (bridge length 2) and the
    // diphenylmethane test above (bridge length 1), at bridge length
    // 3 (-CH2CH2CH2-) -- part of a bridge-length series (1, 2, 3, 4)
    // so a future fix's differential evaluation can check the fix
    // generalizes across bridge length, not just bibenzyl's single
    // data point.
    let mol = parse("c1ccccc1CCCc1ccccc1").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 15, "1,3-diphenylpropane has 15 heavy atoms");
    let coords = generate_coords(&mol);
    assert_bonded_pairs_sane(&mol, &coords, 1.0, 1.8);
}

#[test]
fn generate_coords_diphenylbutane_chain_bridge_length_4_known_broken() {
    // Same root cause as bibenzyl (bridge length 2) and the two tests
    // above (bridge lengths 1, 3), at bridge length 4
    // (-CH2CH2CH2CH2-) -- completes the 1/2(bibenzyl)/3/4 bridge-length
    // series.
    let mol = parse("c1ccccc1CCCCc1ccccc1").unwrap();
    let n = mol.atom_count();
    assert_eq!(n, 16, "1,4-diphenylbutane has 16 heavy atoms");
    let coords = generate_coords(&mol);
    assert_bonded_pairs_sane(&mol, &coords, 1.0, 1.8);
}

#[test]
fn generate_and_minimize_dreiding_benzene() {
    use crate::minimize::minimize_dreiding;
    let mol = parse("c1ccccc1").unwrap();
    let coords = generate_coords(&mol);
    let minimized = minimize_dreiding(&mol, coords);
    assert_eq!(
        minimized.atom_count(),
        6,
        "benzene still has 6 carbons after minimization"
    );
}

// ── Macrocycle 3D (crown conformation) ──────────────────────────────────

#[test]
fn macrocycle_ring_is_non_planar() {
    // Cyclooctane (8-membered ring) should have non-zero Z spread after
    // crown conformation placement.
    let mol = parse("C1CCCCCCC1").unwrap(); // cyclooctane
    let coords = generate_coords(&mol);
    let z_vals: Vec<f64> = (0..mol.atom_count())
        .map(|i| coords.get(AtomIdx(i as u32)).z)
        .collect();
    let z_spread = z_vals.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
        - z_vals.iter().cloned().fold(f64::INFINITY, f64::min);
    assert!(
        z_spread > 0.1,
        "8-ring should have non-planar initial geometry, z_spread={z_spread}"
    );
}

#[test]
fn cyclohexane_is_chair() {
    // 6-membered aliphatic ring should use chair conformation.
    // Chair geometry: r = 1.452 Å, h = ±0.256 Å → z_spread ≈ 0.512 Å.
    let mol = parse("C1CCCCC1").unwrap();
    let coords = generate_coords(&mol);
    let z_vals: Vec<f64> = (0..6).map(|i| coords.get(AtomIdx(i as u32)).z).collect();
    let z_max = z_vals.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let z_min = z_vals.iter().cloned().fold(f64::INFINITY, f64::min);
    let z_spread = z_max - z_min;
    assert!(
        z_spread > 0.40 && z_spread < 0.65,
        "cyclohexane should be chair (z_spread ≈ 0.512 Å), got {z_spread}"
    );
    // Verify 3 atoms above and 3 atoms below the equatorial plane,
    // all at approximately ±CHAIR_H (0.256 Å).
    // (SSSR ring order != atom-index order, so we test by value, not by index.)
    let up: Vec<f64> = z_vals.iter().cloned().filter(|&z| z > 0.0).collect();
    let dn: Vec<f64> = z_vals.iter().cloned().filter(|&z| z < 0.0).collect();
    assert_eq!(up.len(), 3, "chair: 3 atoms above plane, got {:?}", z_vals);
    assert_eq!(dn.len(), 3, "chair: 3 atoms below plane, got {:?}", z_vals);
    for z in up.iter().chain(dn.iter()) {
        assert!(
            (z.abs() - 0.256).abs() < 0.01,
            "chair: z magnitude should be ≈ 0.256 Å, got {z:.4}"
        );
    }
}

#[test]
fn cyclopentane_is_envelope() {
    // 5-membered aliphatic ring should use envelope conformation.
    // Last atom lifted by ENVELOPE_H = 0.40 Å; other four remain at z=0.
    let mol = parse("C1CCCC1").unwrap();
    let coords = generate_coords(&mol);
    let z_vals: Vec<f64> = (0..5).map(|i| coords.get(AtomIdx(i as u32)).z).collect();
    // SSSR ring order != atom-index order, so we test by value.
    let flat: Vec<f64> = z_vals.iter().cloned().filter(|&z| z.abs() < 0.01).collect();
    let flap: Vec<f64> = z_vals.iter().cloned().filter(|&z| z.abs() > 0.01).collect();
    assert_eq!(flat.len(), 4, "envelope: 4 atoms flat, got {:?}", z_vals);
    assert_eq!(flap.len(), 1, "envelope: 1 flap atom, got {:?}", z_vals);
    assert!(
        (flap[0].abs() - 0.40).abs() < 0.01,
        "flap atom should be at |z| ≈ 0.40 Å, got {:.4}",
        flap[0]
    );
}

#[test]
fn macrocycle_all_atoms_placed() {
    // Cyclododecane (12-membered ring) — verify all 12 atoms have coords.
    let mol = parse("C1CCCCCCCCCCC1").unwrap(); // cycloundecane 11-ring actually
    let coords = generate_coords(&mol);
    assert_eq!(coords.atom_count(), mol.atom_count());
    for i in 0..mol.atom_count() {
        let p = coords.get(AtomIdx(i as u32));
        assert!(p.x.is_finite() && p.y.is_finite() && p.z.is_finite());
    }
}

#[test]
fn generate_conformer_ensemble_multiple() {
    use crate::conformer::ConformerEnsemble;
    let mol = parse("CC").unwrap();
    let ensemble = ConformerEnsemble::new(mol);
    assert_eq!(
        ensemble.conformer_count(),
        0,
        "fresh ensemble has 0 conformers"
    );
}
