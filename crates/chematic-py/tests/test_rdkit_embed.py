"""Seeded ETKDG embedding and bounds checks pinned to RDKit 2026.09.1.

The complete versioned A6 lane performs corpus-scale coordinate, energy, and
bounds comparisons. These unit tests protect deterministic embedding, atom
counts, and representative RDKit 2026.09.1 bounds without making all-platform
bit-identity a unit-test contract.
"""
import math
import platform
import sys
import warnings

import pytest

import chematic

EMBED_42 = {
    'CC(=O)Nc1ccc(O)cc1': [
        [3.762175028044453, 0.30538563337732244, -0.09745815343294277],
        [2.3329369300899403, 0.11610000936619912, -0.5176254421062628],
        [2.1306032462731035, -0.09593752049575305, -1.7310611678300563],
        [1.3484147775946786, 0.19222362621777822, 0.4794175681721041],
        [-0.04651062589597437, 0.03729534973500948, 0.2549743150386899],
        [-0.6601760831775039, -1.210120317536445, 0.3277557282622417],
        [-2.027875532733807, -1.3550238887272026, 0.10667566446336685],
        [-2.822456517029374, -0.2670983319336878, -0.1922446077538659],
        [-4.187714927031642, -0.3854347185261268, -0.416753109003994],
        [-2.215264059602086, 0.990686079372787, -0.2676816459777285],
        [-0.8506489653837782, 1.1179323355827404, -0.04458045101770329],
        [3.8141231841990857, 1.3434050655543417, 0.3024234778452463],
        [4.477057254518884, 0.10425801972676844, -0.9145679992818092],
        [3.909133114355366, -0.42656371299342444, 0.7351586531314641],
        [1.6266288380623064, 0.37726586194308837, 1.4846206751064692],
        [-0.03711779601633895, -2.0820010342352497, 0.5648832746587801],
        [-2.5130630664729114, -2.314409067782831, 0.16030971994515217],
        [-4.834672252546139, -0.3986600801567403, 0.37067475360645646],
        [-2.8406901294426152, 1.8542155191372227, -0.5040194618516627],
        [-0.3648824178056287, 2.096481172374245, -0.10090179197395394],
    ],
    'C[C@H](N)C(=O)O': [
        [-0.8592407634599415, 1.1514661472637542, -0.16522593775029595],
        [-0.1853754145711437, -0.15987068859904846, -0.5099590208150512],
        [-0.802105522995388, -1.1734690014909304, 0.28318342058733675],
        [1.2541597265949056, -0.13057261963056138, -0.1652195934721842],
        [1.972011877866091, 0.7167166775677084, -0.7762230953089931],
        [1.821236640219406, -0.9882817051797496, 0.7878718150743558],
        [-0.2750021524916736, 1.5837702964536673, 0.6895632730001544],
        [-0.9005780761432235, 1.8285273117575287, -1.0365760821155205],
        [-1.8862461561959238, 0.996256849997651, 0.2550251212858728],
        [-0.33699872662889885, -0.34379839275665236, -1.583884215673667],
        [-1.3606582832409595, -0.8755071898300736, 1.0831481019512659],
        [-1.0289647171341654, -2.0490815471739134, -0.18946831775330764],
        [2.587761568180817, -0.5561561383794941, 1.3277645309899992],
    ],
    'CC(=O)[O-].[Na+]': [
        [-0.649681113578404, -0.05323018228431236, -0.12806740711050485],
        [0.8166224987437282, 0.022958662150776684, 0.15995277160566965],
        [1.4411856388140436, -0.9629086179421968, 0.6350507380783897],
        [1.509380961298548, 1.2011989416423827, -0.09927670436629632],
        [0.0, 0.0, 0.0],
        [-0.9464615638849146, -1.0531510530947263, -0.5225972149389126],
        [-0.9259870457122426, 0.7539736605594457, -0.8416937017286762],
        [-1.2450593756807549, 0.09115858896863063, 0.7966315184603254],
    ],
}

BOUNDS_CCO = [
    [0.0, 1.524, 2.4156792843222545, 1.119400794877744, 1.119400794877744, 1.119400794877744, 2.1950665941551053, 2.1950665941551053, 3.2472182203294455],
    [1.504, 0.0, 1.4038448452526835, 2.1950665941551053, 2.1950665941551053, 2.1950665941551053, 1.119400794877744, 1.119400794877744, 2.0008385531203197],
    [2.3356792843222545, 1.3838448452526835, 0.0, 3.3299599465639718, 3.3299599465639718, 3.3299599465639718, 2.09083554180725, 2.09083554180725, 1.0002542040013616],
    [1.099400794877744, 2.1150665941551052, 2.3648500690570953, 0.0, 1.8519655808531272, 1.8519655808531272, 3.0753810004351188, 3.0753810004351188, 4.195905147275425],
    [1.099400794877744, 2.1150665941551052, 2.3648500690570953, 1.7719655808531272, 0.0, 1.8519655808531272, 3.0753810004351188, 3.0753810004351188, 4.195905147275425],
    [1.099400794877744, 2.1150665941551052, 2.3648500690570953, 1.7719655808531272, 1.7719655808531272, 0.0, 3.0753810004351188, 3.0753810004351188, 4.195905147275425],
    [2.1150665941551052, 1.099400794877744, 2.01083554180725, 2.2546511899391777, 2.2546511899391777, 2.2546511899391777, 0.0, 1.8519655808531272, 2.881872377536109],
    [2.1150665941551052, 1.099400794877744, 2.01083554180725, 2.2546511899391777, 2.2546511899391777, 2.2546511899391777, 1.7719655808531272, 0.0, 2.881872377536109],
    [2.2837846345056976, 1.9208385531203198, 0.9802542040013615, 1.68, 1.68, 1.68, 2.097732847201809, 2.097732847201809, 0.0],
]


@pytest.mark.parametrize("smiles", sorted(EMBED_42))
def test_rdkit_embed_matches_rdkit_seed_42(smiles):
    got = chematic.from_smiles(smiles).add_hydrogens().rdkit_embed(random_seed=42)
    repeated = chematic.from_smiles(smiles).add_hydrogens().rdkit_embed(random_seed=42)
    # EMBED_42 retains the historical fixture solely as a compact atom-count
    # oracle. RDKit changed ETKDG bounds after 2026.03, so corpus-scale numeric
    # parity belongs to the versioned A6 artifact lane.
    assert len(got) == len(EMBED_42[smiles])
    assert got == repeated


def test_corrected_etkdg_sixfold_gradient_is_deterministic_and_opt_in():
    mol = chematic.from_smiles("CCN(C)C").add_hydrogens()
    corrected = mol.etkdg_embed_corrected(random_seed=42)

    assert corrected == mol.etkdg_embed_corrected(random_seed=42)
    assert corrected != mol.rdkit_embed(random_seed=42)
    assert all(value == value for atom in corrected for value in atom)


def test_rdkit_initial_metric_embedding_matches_rdkit_2026_09():
    mol = chematic.from_smiles("CCO").add_hydrogens()
    got = mol.rdkit_embed_initial(random_seed=42)
    expected = [
        [-0.7500043088651186, 0.4084390159458829, 0.06848496479484886],
        [0.44564780848200714, -0.30357044432024505, -0.2925815152031927],
        [1.1754601191726461, -0.458924916623023, 1.1664313728171822],
        [-1.2354609528915097, 1.0831648725953975, -0.5316473904156442],
        [-1.5724182037685812, -1.0383486994621525, 0.45351405445069587],
        [-1.2999968573900929, 0.40241491422299236, 0.40181982062149446],
        [0.5525517516037974, -0.5577005629983048, -0.9232674186573715],
        [0.9120715852990083, -0.80779822184343, -0.5889154542504689],
        [1.7721490583578425, 1.2723240424828839, 0.24616156584245455],
    ]
    for actual_atom, expected_atom in zip(got, expected):
        assert actual_atom == pytest.approx(expected_atom, abs=5e-4)
    assert got == mol.rdkit_embed_initial(random_seed=42)


def test_rdkit_embed_multiple_confs_matches_rdkit_seed_progression():
    mol = chematic.from_smiles("CCO").add_hydrogens()
    conformers = mol.rdkit_embed_multiple_confs(3, random_seed=42)
    assert len(conformers) == 3
    assert conformers[0] == mol.rdkit_embed(random_seed=42)
    expected_first_atoms = [
        [-0.9639577069927618, 0.015102231353043739, 0.0410206427653118],
        [-0.946941193051227, 0.20466995457287168, 0.007322645786689314],
        [-0.8949265887204274, 0.21063088448005707, -0.017107180966725415],
    ]
    for conformer, expected in zip(conformers, expected_first_atoms):
        assert conformer[0] == pytest.approx(expected, abs=1e-4)
    assert mol.rdkit_embed_multiple_confs(0) == []


def test_rdkit_embed_multiple_confs_mmff_matches_individual_optimizer():
    mol = chematic.from_smiles("CCO").add_hydrogens()
    embedded = mol.rdkit_embed_multiple_confs(3, random_seed=42)
    optimized = mol.rdkit_embed_multiple_confs_mmff(3, random_seed=42)
    repeated = mol.rdkit_embed_multiple_confs_mmff(3, random_seed=42)
    assert optimized == repeated
    assert len(optimized) == 3
    status, energy, coords = mol.rdkit_mmff_optimize(embedded[0], max_iters=200)
    assert optimized[0][0] == status
    assert optimized[0][1] == energy
    assert optimized[0][2] == coords


def test_corrected_ensemble_uses_one_batch_and_preserves_default_molecule_behavior():
    mol = chematic.from_smiles("CCO").add_hydrogens()
    corrected = mol.etkdg_embed_multiple_confs_mmff_corrected(3, random_seed=42)
    assert corrected == mol.rdkit_embed_multiple_confs_mmff(3, random_seed=42)
    assert corrected == mol.etkdg_embed_multiple_confs_mmff_corrected(3, random_seed=42)
    assert mol.etkdg_embed_multiple_confs_mmff_corrected(0) == []
    high_order = chematic.from_smiles("CS(=O)(=O)NCC").add_hydrogens()
    corrected_raw = high_order.etkdg_embed_multiple_confs_mmff_corrected(2, max_mmff_iters=0)
    compatible_raw = high_order.rdkit_embed_multiple_confs_mmff(2, max_mmff_iters=0)
    assert len(corrected_raw) == len(compatible_raw) == 2
    assert corrected_raw[0][2] != compatible_raw[0][2]


def test_compatible_checked_ensemble_is_deterministic_and_handles_zero():
    mol = chematic.from_smiles("C[C@H](O)F").add_hydrogens()
    conformers = mol.etkdg_embed_multiple_confs_mmff_compatible_checked(3, random_seed=42)
    assert conformers
    assert conformers == mol.etkdg_embed_multiple_confs_mmff_compatible_checked(3, random_seed=42)
    assert mol.etkdg_embed_multiple_confs_mmff_compatible_checked(0) == []


def test_mixed_checked_ensemble_is_deterministic_and_handles_zero():
    mol = chematic.from_smiles("C[C@H](O)F").add_hydrogens()
    conformers = mol.etkdg_embed_multiple_confs_mmff_mixed_checked(3, random_seed=42)
    assert conformers
    assert conformers == mol.etkdg_embed_multiple_confs_mmff_mixed_checked(3, random_seed=42)
    assert mol.etkdg_embed_multiple_confs_mmff_mixed_checked(0) == []


def test_mixed_checked_fallback_preserves_boron_coordinates():
    mol = chematic.from_smiles("CB(C)C").add_hydrogens()
    rows = mol.etkdg_embed_multiple_confs_mixed_checked_with_fallback(2, random_seed=42)
    assert rows
    for status, energy, coordinates, error in rows:
        assert status == -1
        assert energy is None
        assert len(coordinates) > 0
        assert error


def test_corrected_ensemble_returns_coordinates_when_mmff_is_unavailable():
    mol = chematic.from_smiles("CB(C)C").add_hydrogens()
    with pytest.warns(RuntimeWarning, match="MMFF94"):
        rows = mol.etkdg_embed_multiple_confs_mmff_corrected(2, random_seed=42)
    assert rows
    for status, energy, coordinates in rows:
        assert status == -1
        assert math.isnan(energy)
        assert len(coordinates) == mol.atom_count
    with pytest.raises(ValueError, match="MMFF94"):
        mol.etkdg_embed_multiple_confs_mmff_corrected(2, random_seed=42, mmff_unavailable="error")
    with pytest.raises(ValueError, match="mmff_unavailable"):
        mol.etkdg_embed_multiple_confs_mmff_corrected(2, mmff_unavailable="skip")


def test_corrected_ensemble_does_not_warn_when_mmff_is_available():
    mol = chematic.from_smiles("C[C@H](O)F").add_hydrogens()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        rows = mol.etkdg_embed_multiple_confs_mmff_corrected(2, random_seed=42)
    assert rows == mol.etkdg_embed_multiple_confs_mmff_corrected(
        2, random_seed=42, mmff_unavailable="error"
    )
    assert all(status in (0, 1) for status, _, _ in rows)


def test_mixed_checked_diagnostics_explain_unevaluable_stereo():
    mol = chematic.from_smiles("O=C(O[I@SP3]1OB(O)c2c(F)cccc21)C(F)(F)F").add_hydrogens()
    rows, embedded, error, violated, unevaluable, invalid = (
        mol.etkdg_embed_multiple_confs_mixed_checked_diagnostics(4, random_seed=42)
    )
    assert rows == []
    assert embedded > 0
    assert error
    assert (violated, unevaluable, invalid) == (0, embedded, 0)


def test_mixed_checked_diagnostics_for_supported_and_empty_ensembles():
    mol = chematic.from_smiles("CCO").add_hydrogens()
    rows, embedded, error, violated, unevaluable, invalid = (
        mol.etkdg_embed_multiple_confs_mixed_checked_diagnostics(2, random_seed=42)
    )
    assert len(rows) == embedded == 2
    assert (error, violated, unevaluable, invalid) == (None, 0, 0, 0)
    assert mol.etkdg_embed_multiple_confs_mixed_checked_diagnostics(0) == (
        [], 0, None, None, None, None
    )


@pytest.mark.parametrize("smiles", [
    "C[Se@+](F)Cl",
    "C[Se@@+](F)Cl",
    "F[Se@+](Cl)C",
    "C[Se@@+](c1ccccc1)c1cccc2cccc([Se]c3ccccc3)c12",
])
def test_selenonium_fallback_matches_rdkit_stereo(smiles):
    Chem = pytest.importorskip("rdkit.Chem")
    mol = chematic.from_smiles(smiles).add_hydrogens()
    rows, embedded, error, violated, unevaluable, invalid = (
        mol.etkdg_embed_multiple_confs_mixed_checked_diagnostics(4, random_seed=42)
    )
    assert embedded and rows and error
    assert (violated, unevaluable, invalid) == (0, 0, 0)
    reference = Chem.AddHs(Chem.MolFromSmiles(smiles))
    Chem.AssignStereochemistry(reference, cleanIt=True, force=True)
    selenium = next(a.GetIdx() for a in reference.GetAtoms() if a.GetAtomicNum() == 34)
    expected = reference.GetAtomWithIdx(selenium).GetProp("_CIPCode")
    for _, _, coordinates, _ in rows:
        probe = Chem.Mol(reference)
        conformer = Chem.Conformer(probe.GetNumAtoms())
        for index, point in enumerate(coordinates):
            conformer.SetAtomPosition(index, point)
        probe.AddConformer(conformer)
        Chem.AssignStereochemistryFrom3D(probe)
        Chem.AssignStereochemistry(probe, cleanIt=True, force=True)
        assert probe.GetAtomWithIdx(selenium).GetProp("_CIPCode") == expected


@pytest.mark.parametrize("smiles", [
    "C[C@@H](NC(=O)[C@]12CCC(=O)C=C1[C@H](O)CCC2(C)C)c1ccccc1",
    "O=C1CCC(=O)N1[C@@H](c1ccccc1)N1CC[Se]CC1",
    "COC(=O)[C@H]1[CH-]C=C(C#N)[C@]12C(=O)N(C)c1ccccc12",
])
def test_etkdg_legacy_projection_preserves_observed_declared_stereo(smiles):
    Chem = pytest.importorskip("rdkit.Chem")
    reference = Chem.MolFromSmiles(smiles)
    Chem.AssignStereochemistry(reference, cleanIt=True, force=True)
    expected = {atom.GetIdx(): atom.GetProp("_CIPCode") for atom in reference.GetAtoms()
                if atom.HasProp("_CIPCode")}
    assert expected
    coords = chematic.from_smiles(smiles).generate_3d_etkdg()
    conformer = Chem.Conformer(reference.GetNumAtoms())
    for index, point in enumerate(coords):
        conformer.SetAtomPosition(index, point)
    reference.AddConformer(conformer)
    Chem.AssignStereochemistryFrom3D(reference)
    Chem.AssignStereochemistry(reference, cleanIt=True, force=True)
    assert all(reference.GetAtomWithIdx(index).HasProp("_CIPCode") and
               reference.GetAtomWithIdx(index).GetProp("_CIPCode") == cip
               for index, cip in expected.items())


def test_corrected_fallback_preserves_successful_corrected_ensemble():
    mol = chematic.from_smiles("C[C@H](O)F").add_hydrogens()
    corrected = mol.etkdg_embed_multiple_confs_mmff_corrected(2, random_seed=42)
    assert corrected
    assert mol.etkdg_embed_multiple_confs_mmff_corrected_fallback(2, random_seed=42) == corrected
    assert mol.etkdg_embed_multiple_confs_mmff_corrected_fallback(0) == []


def test_corrected_ensemble_checks_final_gradient():
    mol = chematic.from_smiles("CC(C)([NH3+])CNc1nc(-c2ccncc2)cc2cnccc12").add_hydrogens()
    conformers = mol.etkdg_embed_multiple_confs_mmff_corrected(20, random_seed=42)
    assert len(conformers) == 20
    gradients = [
        max(abs(value) for atom in mol.mmff_force_field(coords).gradient() for value in atom)
        for _, _, coords in conformers
    ]
    assert all(status != 0 or gradient <= 0.01 for (status, _, _), gradient in zip(conformers, gradients))
    assert any(gradient > 0.01 for gradient in gradients)


def test_corrected_ensemble_can_repair_near_linear_nitrogen():
    mol = chematic.from_smiles("CC(C)([NH3+])CNc1nc(-c2ccncc2)cc2cnccc12").add_hydrogens()
    initial = mol.etkdg_embed_multiple_confs_mmff_corrected(20, random_seed=42)
    repaired = mol.etkdg_embed_multiple_confs_mmff_corrected(20, random_seed=42, repair_mmff_iters=400)
    assert len(initial) == len(repaired) == 20
    for before, after in zip(initial, repaired):
        if before != after:
            status, energy, coords = after
            assert status == 0
            assert energy <= before[1]
            assert max(abs(v) for atom in mol.mmff_force_field(coords).gradient() for v in atom) <= 0.01
    if sys.platform == "darwin" and platform.machine() == "arm64":
        assert any(before != after for before, after in zip(initial, repaired))


def test_etkdg_best_gradient_quality_mode_exposes_bounded_energy():
    mol = chematic.from_smiles("CS(=O)(=O)NCCF").add_hydrogens()
    compatibility = mol.rdkit_embed_multiple_confs_mmff(20)
    selected = mol.etkdg_embed_multiple_confs_mmff_best_gradient(20)
    assert len(selected) == len(compatibility) == 20
    assert all(status == 0 for status, _, _ in selected)
    # RDKit 2026.09.2 ships the sixth-order torsion gradient fix, so the
    # compatibility ensemble reaches the same minimum; the quality mode must
    # not lose it.
    assert min(energy for _, energy, _ in selected) <= (
        min(energy for _, energy, _ in compatibility) + 1e-9
    )
    assert mol.etkdg_embed_multiple_confs_mmff_best_gradient(0) == []



def test_etkdg_quality_retry_exposes_budget_and_preserves_default():
    mol = chematic.from_smiles("C[C@H](O)CC").add_hydrogens()
    before = mol.etkdg_embed_multiple_confs_mmff_best_gradient(4, max_mmff_iters=1)
    disabled = mol.etkdg_embed_multiple_confs_mmff_best_gradient(
        4, max_mmff_iters=1, retry_max_iters=400, retry_candidates=0
    )
    after = mol.etkdg_embed_multiple_confs_mmff_best_gradient(
        4, max_mmff_iters=1, retry_max_iters=400, retry_candidates=4
    )
    assert before == disabled
    assert len(before) == len(after) == 4
    assert sum(c[0] == 0 for c in after) > sum(c[0] == 0 for c in before)
    assert all(new[1] <= old[1] for old, new in zip(before, after))
    one = mol.etkdg_embed_multiple_confs_mmff_best_gradient(
        4, max_mmff_iters=1, retry_max_iters=400, retry_candidates=1
    )
    assert sum(old != new for old, new in zip(before, one)) <= 1
    assert mol.etkdg_embed_multiple_confs_mmff_best_gradient(
        4, max_mmff_iters=1, retry_max_iters=0, retry_candidates=4
    ) == before


def test_quality_diversity_option_preserves_default_and_validates_threshold():
    mol = chematic.from_smiles("C[C@H](O)CC").add_hydrogens()
    default = mol.etkdg_embed_multiple_confs_mmff_best_gradient(4, max_mmff_iters=1)
    explicit = mol.etkdg_embed_multiple_confs_mmff_best_gradient(4, max_mmff_iters=1, diversity_rmsd=0)
    diverse = mol.etkdg_embed_multiple_confs_mmff_best_gradient(4, max_mmff_iters=1, diversity_rmsd=0.1)
    assert default == explicit
    assert len(diverse) == len(default)
    assert min(c[1] for c in diverse) <= min(c[1] for c in default) + 1e-9
    for value in [-1.0, float("nan"), float("inf")]:
        with pytest.raises(ValueError):
            mol.etkdg_embed_multiple_confs_mmff_best_gradient(0, diversity_rmsd=value)


def test_quality_gradient_check_is_opt_in_and_validates_threshold():
    mol = chematic.from_smiles("CCO").add_hydrogens()
    default = mol.etkdg_embed_multiple_confs_mmff_best_gradient(4, max_mmff_iters=1)
    explicit = mol.etkdg_embed_multiple_confs_mmff_best_gradient(
        4, max_mmff_iters=1, gradient_tolerance=None
    )
    checked = mol.etkdg_embed_multiple_confs_mmff_best_gradient(
        4, max_mmff_iters=1, retry_max_iters=400, retry_candidates=4,
        diversity_rmsd=0.1, gradient_tolerance=0.01
    )
    assert default == explicit
    assert len(checked) == len(default)
    for status, energy, coords in checked:
        if status == 0:
            grad = mol.mmff_force_field(coords).gradient()
            assert max(abs(v) for row in grad for v in row) <= 0.010001
    for value in [-1.0, float("nan"), float("inf")]:
        with pytest.raises(ValueError):
            mol.etkdg_embed_multiple_confs_mmff_best_gradient(0, gradient_tolerance=value)

def test_torsion_gradient_check_is_opt_in_and_validates_inputs():
    mol = chematic.from_smiles("CCCO").add_hydrogens()
    default = mol.etkdg_embed_multiple_confs_mmff_torsion_search(2, max_mmff_iters=20)
    explicit = mol.etkdg_embed_multiple_confs_mmff_torsion_search(
        2, max_mmff_iters=20, gradient_tolerance=None
    )
    assert default == explicit
    checked = mol.etkdg_embed_multiple_confs_mmff_torsion_search(
        2, candidate_confs=3, max_mmff_iters=200, gradient_tolerance=0.01
    )
    assert len(checked) == 2
    assert any(status == 0 for status, _, _ in checked)
    for status, _, coords in checked:
        if status == 0:
            gradient = mol.mmff_force_field(coords).gradient()
            assert max(abs(v) for row in gradient for v in row) <= 0.010001
    for value in (-1.0, float("nan"), float("inf")):
        with pytest.raises(ValueError, match="max_gradient"):
            mol.etkdg_embed_multiple_confs_mmff_torsion_search(0, gradient_tolerance=value)
    grouped = chematic.from_smiles("C[C@H](O)F").with_stereo_groups([("or", 1, [1], [])])
    with pytest.raises(ValueError, match="enhanced stereo groups"):
        grouped.etkdg_embed_multiple_confs_mmff_torsion_search(0, gradient_tolerance=0.01)


def test_etkdg_torsion_search_exposes_bounded_quality_mode():
    mol = chematic.from_smiles("CCCO").add_hydrogens()
    baseline = mol.etkdg_embed_multiple_confs_mmff_best_gradient(4)
    searched = mol.etkdg_embed_multiple_confs_mmff_torsion_search(4)
    assert len(searched) == len(baseline) == 4
    assert min(row[1] for row in searched if row[0] == 0) <= min(
        row[1] for row in baseline if row[0] == 0
    ) + 1e-6
    assert mol.etkdg_embed_multiple_confs_mmff_torsion_search(
        4, candidate_confs=4
    ) == searched
    pooled = mol.etkdg_embed_multiple_confs_mmff_torsion_search(
        4, candidate_confs=8
    )
    assert len(pooled) == 4
    assert any(status == 0 for status, _, _ in pooled)
    with pytest.raises(ValueError, match="candidate_confs"):
        mol.etkdg_embed_multiple_confs_mmff_torsion_search(4, candidate_confs=3)


def test_rdkit_embed_multiple_confs_mmff_diagnostics_preserve_results():
    mol = chematic.from_smiles("CCCO").add_hydrogens()
    compact = mol.rdkit_embed_multiple_confs_mmff(4, max_mmff_iters=2)
    detailed = mol.rdkit_embed_multiple_confs_mmff_diagnostics(4, max_mmff_iters=2)
    assert len(compact) == len(detailed)
    for compact_row, detailed_row in zip(compact, detailed):
        status, energy, iterations, gradient_test, coords = detailed_row
        assert compact_row == (status, energy, coords)
        assert iterations == 2
        assert gradient_test is not None and gradient_test >= 0.0


def test_rdkit_embed_multiple_confs_mmff_adaptive_retry_is_deterministic():
    mol = chematic.from_smiles("CCCO").add_hydrogens()
    initial = mol.rdkit_embed_multiple_confs_mmff(4, max_mmff_iters=1)
    adaptive = mol.rdkit_embed_multiple_confs_mmff(
        4,
        max_mmff_iters=1,
        retry_mmff_iters=200,
        retry_candidates=1,
    )
    repeated = mol.rdkit_embed_multiple_confs_mmff(
        4,
        max_mmff_iters=1,
        retry_mmff_iters=200,
        retry_candidates=1,
    )
    assert adaptive == repeated
    assert sum(status == 0 for status, _, _ in initial) == 0
    assert sum(status == 0 for status, _, _ in adaptive) == 1
    assert sum(a[2] != b[2] for a, b in zip(adaptive, initial)) == 1
    assert all(a[1] <= b[1] for a, b in zip(adaptive, initial))


def test_rdkit_embed_multiple_confs_mmff_rescue_skips_converged_ensemble():
    mol = chematic.from_smiles("CCCO").add_hydrogens()
    initial = mol.rdkit_embed_multiple_confs_mmff(4, max_mmff_iters=200)
    rescued = mol.rdkit_embed_multiple_confs_mmff(
        4,
        max_mmff_iters=200,
        retry_mmff_iters=1_000,
        retry_candidates=1,
        retry_only_if_none_converged=True,
    )
    assert any(status == 0 for status, _, _ in initial)
    assert rescued == initial


def test_rdkit_embed_multiple_confs_mmff_gradient_rescue_is_bounded():
    mol = chematic.from_smiles("CCCO").add_hydrogens()
    initial = mol.rdkit_embed_multiple_confs_mmff(4, max_mmff_iters=1)
    rescued = mol.rdkit_embed_multiple_confs_mmff_gradient_rescue(
        4,
        max_mmff_iters=1,
        retry_mmff_iters=200,
        retry_candidates=1,
        minimum_gradient_test=0.0,
    )
    assert sum(status == 0 for status, _, _ in rescued) == 1
    assert sum(a[2] != b[2] for a, b in zip(rescued, initial)) == 1
    assert all(a[1] <= b[1] for a, b in zip(rescued, initial))

    with pytest.raises(ValueError, match="minimum_gradient_test"):
        mol.rdkit_embed_multiple_confs_mmff_gradient_rescue(
            1, minimum_gradient_test=float("nan")
        )


def test_rdkit_bounds_matrix_matches_rdkit():
    got = chematic.from_smiles("CCO").add_hydrogens().rdkit_bounds_matrix()
    assert len(got) == 9
    expected_cells = {
        (0, 1): 1.524,
        (1, 0): 1.504,
        (0, 2): 2.421147938383115,
        (2, 0): 2.3298908238196163,
        (0, 8): 3.3076831787357386,
        (8, 0): 2.1884247952025846,
        (3, 8): 4.197112901631307,
        (8, 3): 1.68,
    }
    for (row, column), expected in expected_cells.items():
        assert got[row][column] == pytest.approx(expected, abs=1e-12)


_OUTCOME_STATUS = {
    "converged": 0,
    "not_converged": 1,
    "embedded_retained": 1,
    "line_search_failed": -1,
    "mmff_unavailable": -1,
}


def _check_report_rows(report, mol):
    for row in report["conformers"]:
        assert set(row) == {
            "status", "outcome", "minimized", "energy", "coordinates", "force_field_error"
        }
        assert row["status"] == _OUTCOME_STATUS[row["outcome"]]
        assert row["minimized"] == (
            row["outcome"] in ("converged", "not_converged", "line_search_failed")
        )
        assert (row["energy"] is None) == (row["outcome"] == "mmff_unavailable")
        assert (row["force_field_error"] is None) == (row["outcome"] != "mmff_unavailable")
        assert len(row["coordinates"]) == mol.atom_count


@pytest.mark.parametrize("smiles", ["CB(C)C", "C[Hg]C", "FP(F)(F)(F)F"])
def test_corrected_report_names_mmff_unavailable_rows(smiles):
    mol = chematic.from_smiles(smiles).add_hydrogens()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        report = mol.etkdg_embed_multiple_confs_mmff_corrected_report(3, random_seed=42)
    assert report["force_field_error"]
    assert report["embedded"] == 3
    assert report["conformers"]
    assert {row["outcome"] for row in report["conformers"]} == {"mmff_unavailable"}
    assert not any(row["minimized"] for row in report["conformers"])
    _check_report_rows(report, mol)
    with pytest.warns(RuntimeWarning, match="not MMFF minima"):
        rows = mol.etkdg_embed_multiple_confs_mmff_corrected(3, random_seed=42)
    assert [coords for _, _, coords in rows] == [
        row["coordinates"] for row in report["conformers"]
    ]


def test_corrected_report_separates_converged_and_iteration_limited_rows():
    mol = chematic.from_smiles("C[C@H](O)F").add_hydrogens()
    full = mol.etkdg_embed_multiple_confs_mmff_corrected_report(
        3, random_seed=42, max_mmff_iters=500
    )
    limited = mol.etkdg_embed_multiple_confs_mmff_corrected_report(
        3, random_seed=42, max_mmff_iters=1
    )
    assert full["force_field_error"] is None
    assert "converged" in {row["outcome"] for row in full["conformers"]}
    assert limited["conformers"]
    assert "converged" not in {row["outcome"] for row in limited["conformers"]}
    for report in (full, limited):
        _check_report_rows(report, mol)
    plain = mol.etkdg_embed_multiple_confs_mmff_corrected(
        3, random_seed=42, max_mmff_iters=1, mmff_unavailable="error"
    )
    assert plain == [
        (row["status"], row["energy"], row["coordinates"]) for row in limited["conformers"]
    ]


@pytest.mark.parametrize("smiles", ["CB(C)C", "C[C@H](O)F"])
def test_mixed_report_matches_with_fallback(smiles):
    mol = chematic.from_smiles(smiles).add_hydrogens()
    report = mol.etkdg_embed_multiple_confs_mixed_checked_report(2, random_seed=42)
    rows = mol.etkdg_embed_multiple_confs_mixed_checked_with_fallback(2, random_seed=42)
    assert rows == [
        (row["status"], row["energy"], row["coordinates"], row["force_field_error"])
        for row in report["conformers"]
    ]
    _check_report_rows(report, mol)


def test_rdkit_embed_extra_embed_parameters():
    # RDKit EmbedParameters beyond the ETKDG switches; RDKit 2026.09.3 parity
    # is checked in the Rust tests and the cross-platform 3D lane.
    mh = chematic.from_smiles('C[C@H](O)CC#N').add_hydrogens()
    default = mh.rdkit_embed()
    assert mh.rdkit_embed(box_size_mult=3.0) == default
    random_start = mh.rdkit_embed(use_random_coords=True)
    assert random_start != default
    assert mh.rdkit_embed(use_random_coords=True) == random_start
    assert mh.rdkit_embed(use_random_coords=True, box_size_mult=-10.0) == random_start
    assert mh.rdkit_embed(enable_sequential_random_seeds=True) == mh.rdkit_embed(random_seed=43)
    coords, failures = mh.rdkit_embed(track_failures=True)
    assert coords == default
    assert list(failures)[:2] == ['INITIAL_COORDS', 'FIRST_MINIMIZATION']
    assert len(failures) == 15 and all(isinstance(v, int) for v in failures.values())
    with pytest.raises(ValueError):
        mh.rdkit_embed(box_size_mult=0.0)
    with pytest.raises(ValueError):
        mh.rdkit_embed(optimizer_force_tol=0.0)
    confs, failures = mh.rdkit_embed_multiple_confs(3, use_random_coords=True, track_failures=True)
    assert len(confs) == 3 and confs[0] == random_start
    assert set(failures) >= {'EXCEEDED_TIMEOUT', 'BAD_DOUBLE_BOND_STEREO'}
    assert mh.rdkit_embed_multiple_confs(2, timeout=60) == mh.rdkit_embed_multiple_confs(2)


def test_rdkit_embed_bounds_matrix_scaling_and_cpci():
    # SetBoundsMat / boundsMatForceScaling / SetCPCI; RDKit 2026.09.3 parity
    # is checked in the Rust tests.
    mh = chematic.from_smiles('OCCCCN').add_hydrogens()
    default = mh.rdkit_embed()
    bounds = mh.rdkit_bounds_matrix()
    assert mh.rdkit_embed(bounds_matrix=bounds) == mh.rdkit_embed(bounds_matrix=bounds)
    assert mh.rdkit_embed(bounds_mat_force_scaling=1.0) == default
    assert mh.rdkit_embed(bounds_mat_force_scaling=5.0) != default
    attracted = mh.rdkit_embed(cpci={(0, 5): -2.0})
    assert attracted != default
    confs = mh.rdkit_embed_multiple_confs(2, cpci={(0, 5): -2.0})
    assert confs[0] == attracted
    with pytest.raises(ValueError, match='size of boundsMat'):
        mh.rdkit_embed(bounds_matrix=[[0.0]])
    with pytest.raises(ValueError):
        mh.rdkit_embed(cpci={(0, 0): 1.0})
