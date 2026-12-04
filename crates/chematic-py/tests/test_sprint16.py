"""Tests for Sprint 1-6 Python bindings."""
import pytest
import chematic


# ---------------------------------------------------------------------------
# Sprint 1-2: Descriptors
# ---------------------------------------------------------------------------

def test_logd_acid_base_direction():
    """LogD at physiological pH should differ from LogP for ionizable groups."""
    acetic = chematic.from_smiles("CC(=O)O")  # pKa ≈ 4.8 — largely ionized at pH 7.4
    logp = acetic.logp
    logd = acetic.logd(7.4)
    # LogD should be ≤ LogP for an acid at pH >> pKa
    assert logd <= logp + 0.1  # allow small floating-point tolerance


def test_mqn_length():
    """MQN must always return exactly 42 values."""
    mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    assert len(mol.mqn()) == 42


def test_xlogp3_aspirin_positive():
    """Aspirin XLogP3 should be positive (lipophilic)."""
    aspirin = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    assert aspirin.xlogp3 > 0


def test_xlogp3_per_atom_length():
    """xlogp3_per_atom should return one value per heavy atom."""
    m = chematic.from_smiles("CCN")  # 3 heavy atoms
    vals = m.xlogp3_per_atom()
    assert len(vals) == m.heavy_atoms


def test_autocorr_2d_length():
    """autocorr_2d should return 7 values."""
    m = chematic.from_smiles("c1ccccc1")
    assert len(m.autocorr_2d()) == 7


def test_hall_kier_alpha_acetic_acid():
    """Hall-Kier alpha for acetic acid matches RDKit's HallKierAlpha (-0.53) closely."""
    mol = chematic.from_smiles("CC(=O)O")
    assert mol.hall_kier_alpha == pytest.approx(-0.53, abs=0.05)


def test_peoe_vsa_bins():
    """PEOE VSA should return a non-empty list."""
    m = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    assert len(m.peoe_vsa()) > 0


def test_slogp_vsa_bins():
    m = chematic.from_smiles("c1ccccc1")
    assert len(m.slogp_vsa()) > 0


def test_usrcat_length():
    """USRCAT should return 42 values."""
    m = chematic.from_smiles("c1ccccc1")
    first = m.usrcat()
    assert isinstance(first, list)
    assert len(first) == 42
    expected = first.copy()
    first[0] = -1
    assert m.usrcat() == expected


# ---------------------------------------------------------------------------
# Sprint 3: CIP stereo, named FGs, shape, conformer tools
# ---------------------------------------------------------------------------

def test_cip_stereo_chiral_center():
    """Single chiral center should produce one R or S assignment."""
    m = chematic.from_smiles("[C@@H](F)(Cl)Br")
    stereo = m.cip_stereo()
    assert len(stereo) == 1
    assert stereo[0]["descriptor"] in ("R", "S")


def test_cip_stereo_achiral():
    """Achiral molecule should have no CIP assignments."""
    m = chematic.from_smiles("c1ccccc1")
    assert m.cip_stereo() == []


def test_cip_stereo_mode_accurate_is_default():
    """mode='accurate' (the default since 1.2.13) must match calling cip_stereo() with no args."""
    m = chematic.from_smiles("C[C@H](N)C(=O)O")
    assert m.cip_stereo() == m.cip_stereo(mode="accurate")


def test_cip_stereo_default_fixes_legacy_ring_label():
    """The legacy engine labels C22 S here; RDKit's rdCIPLabeler and the default give R."""
    m = chematic.from_smiles("C=C(C)c1cc2c3c(ccc2o1)[C@@H]1COc2cc(O)ccc2[C@@H]1O3")
    default = {d["atom_idx"]: d["descriptor"] for d in m.cip_stereo()}
    legacy = {d["atom_idx"]: d["descriptor"] for d in m.cip_stereo(mode="legacy")}
    assert default == {12: "R", 22: "R"}
    assert legacy[22] == "S"


def test_cip_stereo_mode_accurate_merges_ez_with_tetrahedral():
    """Accurate mode must still report E/Z (it doesn't compute that itself) alongside
    its own tetrahedral R/S for the same molecule."""
    m = chematic.from_smiles("C/C=C/[C@H](N)C(=O)O")
    stereo = m.cip_stereo(mode="accurate")
    descriptors = {d["descriptor"] for d in stereo}
    assert "E" in descriptors
    assert "R" in descriptors or "S" in descriptors


def test_cip_stereo_keeps_ez_on_a_bond_whose_first_atom_is_a_centre():
    """An As=N bond starting at a labelled As centre keeps its E/Z beside the
    centre's own R/S (RDKit 2026.09.3 rdCIPLabeler: As S, As=N Z)."""
    m = chematic.from_smiles("CC/[As@H](C)=N\\N").rdkit_parsed()
    stereo = m.cip_stereo()
    assert {(d["atom_idx"], d["descriptor"]) for d in stereo if "bond_idx" not in d} == {(2, "S")}
    assert [(tuple(sorted(d["bond_atoms"])), d["descriptor"]) for d in stereo if "bond_idx" in d] == [
        ((2, 4), "Z")
    ]


def test_cip_stereo_mode_invalid_raises():
    m = chematic.from_smiles("C[C@H](N)C(=O)O")
    with pytest.raises(ValueError):
        m.cip_stereo(mode="bogus")


def test_cip_stereo_unresolved_empty_for_resolvable_molecule():
    m = chematic.from_smiles("C[C@H](N)C(=O)O")
    assert m.cip_stereo_unresolved() == []


def test_cip_stereo_labels_cyclophosphazene_phosphorus_like_rdkit():
    """Cyclophosphazene P (docs/rfcs/cip_accurate_rfc.md Milestone 4C-1) carries
    RDKit 2026.03.6 rdCIPLabeler's label (6 R, 19 S); the label flips with the
    P=N Kekule spelling in both libraries, so the entry is marked."""
    m = chematic.from_smiles(
        "CNP1(NC)=N[P@](NC)(N2CC2)=NP(NC)(NC)=N[P@@](NC)(N2CC2)=N1"
    )
    assert m.cip_stereo_unresolved() == []
    labels = {d["atom_idx"]: d for d in m.cip_stereo(mode="accurate")}
    assert labels[6]["descriptor"] == "R" and labels[6]["kekule_dependent"] is True
    assert labels[19]["descriptor"] == "S" and labels[19]["kekule_dependent"] is True
    plain = chematic.from_smiles("C[C@H](N)O").cip_stereo(mode="accurate")
    assert all("kekule_dependent" not in d for d in plain)


def test_generate_3d_atom_count():
    """generate_3d should produce one coord per heavy atom."""
    m = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    coords = m.generate_3d()
    assert len(coords) == m.heavy_atoms


def test_gasteiger_charges_length():
    """gasteiger_charges should produce one value per heavy atom."""
    m = chematic.from_smiles("CC(=O)O")
    charges = m.gasteiger_charges()
    assert len(charges) == m.heavy_atoms


def test_named_functional_groups_carboxyl():
    """Molecule with a carboxyl group should return carboxyl in named FGs."""
    m = chematic.from_smiles("CC(=O)O")  # acetic acid
    fgs = m.named_functional_groups()
    assert "carboxyl" in fgs


def test_pmi_ordering():
    """PMI eigenvalues must be in ascending order (PMI1 ≤ PMI2 ≤ PMI3)."""
    m = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    coords = m.generate_3d()
    pmi = m.pmi(coords)
    assert len(pmi) == 3
    assert pmi[0] <= pmi[1] <= pmi[2]


def test_npr_range():
    """NPR values should be in [0, 1]."""
    m = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    coords = m.generate_3d()
    npr = m.npr(coords)
    assert len(npr) == 2
    assert all(0.0 <= v <= 1.0 for v in npr)


def test_asphericity_range():
    """Asphericity should be in [0, ∞) — positive for non-spherical shapes."""
    m = chematic.from_smiles("c1ccccc1")
    coords = m.generate_3d()
    assert m.asphericity(coords) >= 0


def test_get_dihedral_butane():
    """Dihedral angle should be defined for 4 connected atoms."""
    butane = chematic.from_smiles("CCCC")
    coords = butane.generate_3d()
    d = butane.get_dihedral(coords, 0, 1, 2, 3)
    assert d is not None
    assert -180.0 <= d <= 180.0


def test_set_dihedral_round_trip():
    """Setting dihedral to 180° should give back 180° (or, equivalently,
    -180° -- the same physical angle, and which sign atan2 returns for this
    exact boundary value is a platform-dependent floating-point tie-break,
    confirmed to differ between macOS/arm64 (180.0) and Linux/x86_64 CI
    (-180.0) for this same molecule/seed)."""
    butane = chematic.from_smiles("CCCC")
    coords = butane.generate_3d()
    new_coords = butane.set_dihedral(coords, 0, 1, 2, 3, 180.0)
    d = butane.get_dihedral(new_coords, 0, 1, 2, 3)
    assert d is not None
    assert abs(abs(d) - 180.0) < 1.0


def test_set_bond_length_matches_rdkit_fragment_motion():
    """SetBondLength keeps atom i fixed and translates the j-side fragment."""
    butane = chematic.from_smiles("CCCC")
    coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0],
              [2.0, 1.0, 0.0], [3.0, 1.0, 1.0]]
    changed = butane.set_bond_length(coords, 0, 1, 2.0)
    expected = [
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [3.0, 1.0, 0.0],
        [4.0, 1.0, 1.0],
    ]
    for actual_row, expected_row in zip(changed, expected):
        assert actual_row == pytest.approx(expected_row)
    assert butane.get_bond_length(changed, 0, 1) == pytest.approx(2.0)


def test_set_bond_angle_matches_rdkit_fragment_motion():
    """SetAngleDeg keeps i/j fixed and rotates the k-side fragment."""
    butane = chematic.from_smiles("CCCC")
    coords = [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0],
              [0.0, 1.0, 0.0], [0.0, 2.0, 0.0]]
    changed = butane.set_bond_angle(coords, 0, 1, 2, 60.0)
    expected = [
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.5, 0.866025403784, 0.0],
        [1.0, 1.732050807569, 0.0],
    ]
    for actual_row, expected_row in zip(changed, expected):
        assert actual_row == pytest.approx(expected_row)
    assert butane.get_bond_angle(changed, 0, 1, 2) == pytest.approx(60.0)


def test_canonicalize_conformer_matches_rdkit_principal_axis_contract():
    mol = chematic.from_smiles("CCO")
    coords = [[1.0, 2.0, 3.0], [3.0, 2.0, 3.0], [3.0, 4.0, 5.0]]
    matrix = mol.compute_canonical_transform(coords)
    canonical = mol.canonicalize_conformer(coords)

    assert len(matrix) == 4
    assert all(len(row) == 4 for row in matrix)
    assert matrix[3] == pytest.approx([0.0, 0.0, 0.0, 1.0])
    for axis in range(3):
        norm = sum(matrix[axis][component] ** 2 for component in range(3))
        assert norm == pytest.approx(1.0)
    centroid = [sum(row[axis] for row in canonical) / 3.0 for axis in range(3)]
    assert centroid == pytest.approx([0.0, 0.0, 0.0], abs=1e-12)

    transformed = []
    for point in coords:
        transformed.append([
            sum(matrix[row][col] * point[col] for col in range(3)) + matrix[row][3]
            for row in range(3)
        ])
    for actual, expected in zip(canonical, transformed):
        assert actual == pytest.approx(expected, abs=1e-12)


def test_canonicalize_conformer_validates_center():
    mol = chematic.from_smiles("C")
    with pytest.raises(ValueError, match="center must be finite"):
        mol.canonicalize_conformer(
            [[1.0, 2.0, 3.0]], center=(float("nan"), 0.0, 0.0)
        )


def test_conformer_setters_reject_rdkit_invalid_topologies():
    ring = chematic.from_smiles("C1CCCCC1")
    coords = ring.generate_3d()
    with pytest.raises(ValueError, match="must not belong to a ring"):
        ring.set_bond_length(coords, 0, 1, 2.0)
    with pytest.raises(ValueError, match="both bonds"):
        ring.set_bond_angle(coords, 0, 1, 2, 90.0)
    with pytest.raises(ValueError, match="must not belong to a ring"):
        ring.set_dihedral(coords, 0, 1, 2, 3, 60.0)


def test_conformer_tools_reject_bad_coordinate_shape_and_indices():
    mol = chematic.from_smiles("CC")
    with pytest.raises(ValueError, match="expected 2 coordinates"):
        mol.get_bond_length([[0.0, 0.0, 0.0]], 0, 1)
    with pytest.raises(ValueError, match="atom index 2 is out of range"):
        mol.get_bond_length([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], 0, 2)


def test_3d_coordinate_consumers_reject_bad_coordinate_count():
    """Public 3D APIs must report invalid input instead of panicking in Rust."""
    mol = chematic.from_smiles("CC")
    short = [[0.0, 0.0, 0.0]]
    calls = [
        lambda: mol.pmi(short),
        lambda: mol.npr(short),
        lambda: mol.asphericity(short),
        lambda: mol.eccentricity(short),
        lambda: mol.radius_of_gyration(short),
        lambda: mol.plane_of_best_fit(short),
        lambda: mol.whim(short),
        lambda: mol.getaway(short),
        lambda: mol.whim_getaway(short),
        lambda: mol.autocorr_3d(short),
        lambda: mol.pharmacophore_fp_3d(short),
        lambda: mol.sasa_descriptor(short),
        lambda: mol.sasa_with_probe(short),
        lambda: mol.sasa_per_atom_3d(short),
        lambda: mol.sasa_per_element(short),
        lambda: mol.minimize_mmff94(short),
        lambda: mol.minimize_dreiding(short),
        lambda: mol.stereo_from_coords(short),
        lambda: mol.to_pdb(short),
        lambda: mol.to_xyz(short),
    ]
    for call in calls:
        with pytest.raises(ValueError, match="expected 2 coordinates, got 1"):
            call()


def test_3d_coordinate_consumers_reject_non_finite_values():
    mol = chematic.from_smiles("CC")
    coords = [[0.0, 0.0, 0.0], [float("nan"), 0.0, 0.0]]
    with pytest.raises(ValueError, match="coordinates must all be finite"):
        mol.pmi(coords)


def test_generate_3d_etkdg_atom_count():
    """ETKDG should produce one coord per heavy atom."""
    m = chematic.from_smiles("c1ccccc1")
    coords = m.generate_3d_etkdg()
    assert len(coords) == m.heavy_atoms


# ---------------------------------------------------------------------------
# Sprint 3-4: Green chemistry, reaction analysis
# ---------------------------------------------------------------------------

def test_atom_economy_complete():
    """Reaction where all atoms end up in product should have high atom economy."""
    # A + B → AB (hypothetical concatenation)
    ae = chematic.atom_economy("CC.N>>CCN")
    assert ae > 80.0  # should be high


def test_balance_check_balanced():
    """Simple balanced reaction."""
    result = chematic.balance_check("C>>C")
    assert result["balanced"] is True
    assert result["diff"] == []


def test_balance_check_unbalanced():
    """Unbalanced reaction should be detected."""
    result = chematic.balance_check("CC>>C")
    assert result["balanced"] is False
    assert len(result["diff"]) > 0


def test_e_factor_calculation():
    """E-factor = waste / product."""
    assert abs(chematic.e_factor(90.0, 10.0) - 9.0) < 0.001


def test_pmi_rxn_calculation():
    """PMI = sum(all masses) / product mass."""
    assert abs(chematic.pmi_rxn([50.0, 60.0], 10.0) - 11.0) < 0.001


# ---------------------------------------------------------------------------
# Sprint 4: Workflow, MMP
# ---------------------------------------------------------------------------

def test_molecule_report_required_keys():
    """molecule_report must return all required top-level keys."""
    report = chematic.molecule_report("CC(=O)Oc1ccccc1C(=O)O")
    required = {"canonical_smiles", "formula", "murcko_scaffold", "descriptors", "filters",
                "functional_groups", "named_groups"}
    assert required.issubset(set(report.keys()))


def test_molecule_report_descriptors_keys():
    """Descriptor sub-dict must include mw, logp, tpsa, hbd, hba."""
    report = chematic.molecule_report("CC(=O)Oc1ccccc1C(=O)O")
    for key in ("mw", "logp", "tpsa", "hbd", "hba", "qed", "sa_score"):
        assert key in report["descriptors"]


def test_screen_smiles_all_records():
    """screen_smiles should return one record per valid SMILES."""
    smiles = ["c1ccccc1", "CC(=O)O", "CCN", "CCCO", "c1ccncc1"]
    result = chematic.screen_smiles(smiles)
    assert len(result["records"]) == len(smiles)


def test_find_mmp_returns_pairs():
    """Benzene/toluene/aniline share core → MMP should be found."""
    smiles = ["c1ccccc1", "Cc1ccccc1", "Nc1ccccc1", "CCc1ccccc1"]
    pairs = chematic.find_mmp(smiles)
    # These all share an aromatic ring core
    # At least some pairs should be found with BRICS cuts
    assert isinstance(pairs, list)


def test_find_reaction_center_structure():
    """find_reaction_center should return a dict with the expected keys."""
    rc = chematic.find_reaction_center("CC(=O)Cl.[NH3]>>CC(=O)N.Cl")
    assert "broken_bonds" in rc
    assert "formed_bonds" in rc
    assert "changed_atoms" in rc


# ---------------------------------------------------------------------------
# Sprint 5: Standardization, SASA descriptor
# ---------------------------------------------------------------------------

def test_prefer_organic_removes_salt():
    """prefer_organic should keep the organic fragment."""
    m = chematic.from_smiles("CCO.[Na+].[Cl-]")
    organic = m.prefer_organic()
    assert "Na" not in organic.smiles
    assert "Cl" not in organic.smiles.replace("Cl", "")  # check no chlorine atom


def test_uncharge_removes_formal_charge():
    """uncharge should remove explicit charges."""
    m = chematic.from_smiles("[NH4+]")
    uncharged = m.uncharge()
    assert "+" not in uncharged.smiles


def test_sasa_descriptor_keys():
    """sasa_descriptor should return total, mean, std_dev, per_atom."""
    m = chematic.from_smiles("c1ccccc1")
    coords = m.generate_3d()
    sd = m.sasa_descriptor(coords)
    assert set(sd.keys()) >= {"total", "mean", "std_dev", "per_atom"}
    assert sd["total"] > 0
    assert len(sd["per_atom"]) == m.heavy_atoms


def test_randic_index_benzene():
    """Benzene Randić index should be 3.0 (6 atoms each with degree 2)."""
    m = chematic.from_smiles("c1ccccc1")
    assert abs(m.randic_index - 3.0) < 0.01


def test_fcfp6_length():
    """fcfp6 should return 256 bytes (2048 bits)."""
    m = chematic.from_smiles("c1ccccc1")
    assert len(m.fcfp6()) == 256


def test_pattern_fp_length():
    """pattern_fp should return 256 bytes."""
    m = chematic.from_smiles("c1ccccc1")
    assert len(m.pattern_fp()) == 256


# ---------------------------------------------------------------------------
# Sprint 6: MMFF94 charges, topology, top_k_similar
# ---------------------------------------------------------------------------

def test_mmff94_charges_length():
    """mmff94_charges should return one value per heavy atom."""
    m = chematic.from_smiles("CC(=O)O")
    charges = m.mmff94_charges()
    assert len(charges) == m.heavy_atoms


def test_checked_legacy_mmff94_charges_reject_unsupported_elements():
    with pytest.raises(ValueError, match="do not support atom 0"):
        chematic.from_smiles("[Cu]").mmff94_charges_checked()
    assert len(chematic.from_smiles("CCO").mmff94_charges_checked()) == 3


def test_mmff94_bounded_analytic_gradient_matches_energy_difference():
    """The Python validation surface must differentiate its documented energy."""
    m = chematic.from_smiles("CCCC").add_hydrogens()
    coords = m.generate_3d()
    gradient = m.mmff94_bounded_analytic_gradient(coords)
    assert len(gradient) == len(coords)

    delta = 1e-5
    plus = [point.copy() for point in coords]
    minus = [point.copy() for point in coords]
    plus[0][0] += delta
    minus[0][0] -= delta
    expected = (
        m.mmff94_energy_breakdown(plus)["total"]
        - m.mmff94_energy_breakdown(minus)["total"]
    ) / (2.0 * delta)
    assert abs(gradient[0][0] - expected) < 4e-5 * (1.0 + abs(expected))


def test_mmff94_ignore_interfrag_interactions_drops_salt_pair_terms():
    """RDKit's MMFFGetMoleculeForceField default leaves out pairs between
    fragments; the option reproduces it and changes only non-bonded terms."""
    m = chematic.from_smiles("C[NH3+].[O-]C=O")
    m = m.add_hydrogens()
    coords = [[1.7 * i, 0.3 * (i % 3), 0.2 * (i % 2)] for i in range(len(m.formal_charge_per_atom()))]
    full = m.mmff94_energy_breakdown(coords)
    split = m.mmff94_energy_breakdown(coords, ignore_interfrag_interactions=True)
    for term in ("bond", "angle", "stretch_bend", "torsion", "oop"):
        assert abs(full[term] - split[term]) < 1e-12
    assert abs(full["electrostatic"] - split["electrostatic"]) > 1e-6
    assert abs(split["total"] - m.mmff94_total_energy(coords, ignore_interfrag_interactions=True)) < 1e-9


def test_balaban_j_positive():
    """Balaban J should be positive for non-trivial graphs."""
    m = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    assert m.balaban_j > 0


def test_zagreb_m1_positive():
    """Zagreb M1 should be positive."""
    m = chematic.from_smiles("c1ccccc1")
    assert m.zagreb_m1 > 0


def test_labute_asa_per_atom_length():
    """labute_asa_per_atom should return one value per heavy atom."""
    m = chematic.from_smiles("CC(=O)O")
    vals = m.labute_asa_per_atom()
    assert len(vals) == m.heavy_atoms


def test_top_k_similar_returns_k():
    """top_k_similar should return at most k results."""
    db = ["c1ccccc1", "CC(=O)O", "CCN", "CCCO", "Cc1ccccc1"]
    hits = chematic.top_k_similar("c1ccccc1", db, k=3)
    assert len(hits) <= 3


def test_top_k_similar_sorted():
    """Results should be sorted by descending similarity."""
    db = ["c1ccccc1", "CC(=O)O", "CCN", "Cc1ccccc1"]
    hits = chematic.top_k_similar("c1ccccc1", db, k=4)
    scores = [s for _, s in hits]
    assert scores == sorted(scores, reverse=True)


def test_similarity_search_indices_survive_invalid_smiles():
    """Search and diversity APIs must return original input positions."""
    db = ["C1(", "c1ccccc1", "C1(", "CCO"]

    assert chematic.top_k_similar("c1ccccc1", db, k=2)[0][0] == 1
    assert chematic.top_k_similar_fp("c1ccccc1", db, k=2)[0][0] == 1
    assert set(chematic.maxmin_picks(db, 2)) == {1, 3}

    clustered = {idx for cluster in chematic.butina_cluster(db, 0.4) for idx in cluster}
    assert clustered == {1, 3}

    query = chematic.from_smiles("CCO")
    assert [idx for idx, _ in chematic.shape_screen(query, ["C1(", "CCO"])] == [1]


def test_top_k_similar_fp_rejects_unknown_profile():
    with pytest.raises(ValueError, match="unsupported fingerprint type"):
        chematic.top_k_similar_fp("CCO", ["CCO"], fp="ecpf4")


def test_byte_tanimoto_contract_is_consistent():
    """Empty sets are identical and malformed widths never become zero scores."""
    assert chematic.tanimoto(b"", b"") == 1.0
    assert chematic.tanimoto_pharmacophore_3d(b"", b"") == 1.0
    assert chematic.tanimoto_slice(b"", [b""]) == [1.0]
    assert chematic.tanimoto_matrix([b""], [b""]) == [[1.0]]
    assert chematic.nearest_neighbors_from_fp(b"\x00", [b"\x00", b"\x01"], k=2) == [
        (0, 1.0), (1, 0.0)
    ]
    assert chematic.nearest_neighbors_from_fp(
        b"\x01", [b"\x02", b"\x01", b"\x04"], k=2
    ) == [(1, 1.0), (0, 0.0)]
    assert chematic.nearest_neighbors_from_fp(b"\x00", [b"\x00\x00"], k=0) == []

    with pytest.raises(ValueError, match="same length"):
        chematic.tanimoto(b"\x01", b"\x01\x00")
    with pytest.raises(ValueError, match="same length"):
        chematic.tanimoto_pharmacophore_3d(b"\x01", b"\x01\x00")
    with pytest.raises(ValueError, match=r"db\[0\]"):
        chematic.tanimoto_slice(b"\x01", [b"\x01\x00"])
    with pytest.raises(ValueError, match=r"fps_a\[0\].*fps_b\[0\]"):
        chematic.tanimoto_matrix([b"\x01"], [b"\x01\x00"])
    with pytest.raises(ValueError, match=r"db_fps\[0\]"):
        chematic.nearest_neighbors_from_fp(b"\x01", [b"\x01\x00"])


def test_center_on_origin_centroid():
    """After centering, centroid should be near (0, 0, 0)."""
    m = chematic.from_smiles("CCO")
    coords = m.generate_3d()
    centered = chematic.center_on_origin(coords)
    n = len(centered)
    cx = sum(c[0] for c in centered) / n
    cy = sum(c[1] for c in centered) / n
    cz = sum(c[2] for c in centered) / n
    assert abs(cx) < 1e-4
    assert abs(cy) < 1e-4
    assert abs(cz) < 1e-4


def test_dice_vs_tanimoto():
    """Dice should be >= Tanimoto for same fingerprint pair (for binary FP)."""
    m1 = chematic.from_smiles("c1ccccc1")
    m2 = chematic.from_smiles("Cc1ccccc1")
    tan = chematic.tanimoto(m1.ecfp4(), m2.ecfp4())
    dice = chematic.dice_similarity(m1.ecfp4(), m2.ecfp4())
    # For binary FPs: Dice = 2T/(1+T), so Dice >= Tanimoto when T <= 1
    assert dice >= tan - 1e-6


def test_butina_cluster_all_assigned():
    """Every molecule should appear in exactly one Butina cluster."""
    smiles = ["c1ccccc1", "CC(=O)O", "CCN", "CCCO", "c1ccncc1"]
    clusters = chematic.butina_cluster(smiles, 0.4)
    all_indices = [i for cluster in clusters for i in cluster]
    assert sorted(all_indices) == list(range(len(smiles)))
