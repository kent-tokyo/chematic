"""compact_conformer_ensemble: energy-ranked, RMS-pruned subset of an ETKDG ensemble."""

import pytest

import chematic


def test_returns_distinct_low_energy_conformers():
    mh = chematic.from_smiles("CCCCOc1ccc(CC(=O)NCCN2CCOCC2)cc1").add_hydrogens()
    result = mh.compact_conformer_ensemble(5, candidates=20)
    assert result["embedded"] == 20
    assert result["force_field"] == "MMFF94"
    confs = result["conformers"]
    assert 1 <= len(confs) <= 5
    energies = [c["energy"] for c in confs if c["converged"]]
    assert energies == sorted(energies)
    assert len({c["candidate_index"] for c in confs}) == len(confs)
    assert all(len(c["coordinates"]) == mh.atom_count for c in confs)
    # The candidates are the RDKit-compatible ensemble, minimized.
    embedded = mh.rdkit_embed_multiple_confs(20, random_seed=42)
    first = confs[0]
    status, energy, coords = mh.rdkit_mmff_optimize(embedded[first["candidate_index"]], max_iters=500)
    assert max(abs(a - b) for p, q in zip(coords, first["coordinates"]) for a, b in zip(p, q)) < 1e-9


def test_uff_fallback_and_validation():
    mh = chematic.from_smiles("OB(O)c1ccccc1CCO").add_hydrogens()
    result = mh.compact_conformer_ensemble(3, candidates=6)
    assert result["force_field"] == "UFF"
    assert result["conformers"]
    with pytest.raises(ValueError):
        mh.compact_conformer_ensemble(0)
    with pytest.raises(ValueError):
        mh.compact_conformer_ensemble(3, rms_threshold=-1.0)


def test_untyped_uff_does_not_return_an_incomplete_force_field():
    for smiles in ("C[Xe]", "c1cc[se]c1"):
        mh = chematic.from_smiles(smiles).add_hydrogens()
        assert not mh.rdkit_uff_has_all_params()
        try:
            result = mh.compact_conformer_ensemble(1, candidates=1)
        except ValueError as exc:
            assert "UFF is missing parameters" in str(exc)
        else:
            assert result["embedded"] == 0
            assert result["force_field"] == "NOT_EVALUATED"
            assert result["conformers"] == []


def test_no_embedded_conformer_does_not_claim_a_force_field():
    mh = chematic.from_smiles("C12C3=C4C5=C1[Fe]23456789C%10C6=C7C8=C9%10").add_hydrogens()
    try:
        result = mh.compact_conformer_ensemble(1, candidates=1)
    except ValueError as exc:
        # If another platform embeds it, neither field can type the complex.
        assert "UFF is missing parameters" in str(exc)
    else:
        assert result["embedded"] == 0
        assert result["conformers"] == []
        assert result["force_field"] == "NOT_EVALUATED"


@pytest.mark.parametrize('smiles', ['FP(F)(F)(F)F', 'C[PH](F)(Cl)Br'])
def test_uff_candidates_match_independent_optimization(smiles):
    mh = chematic.from_smiles(smiles).add_hydrogens()
    embedded = mh.rdkit_embed_multiple_confs(8, random_seed=42)
    result = mh.compact_conformer_ensemble(
        8, candidates=8, random_seed=42, rms_threshold=0.0, max_iters=50
    )
    assert result['force_field'] == 'UFF'
    assert result['embedded'] == len(embedded) == 8
    assert len(result['conformers']) == 8
    for conf in result['conformers']:
        status, _, coords = mh.rdkit_uff_optimize(
            embedded[conf['candidate_index']], max_iters=50
        )
        assert conf['converged'] == (status == 0)
        assert max(abs(a - b) for p, q in zip(conf['coordinates'], coords)
                   for a, b in zip(p, q)) < 1e-9


@pytest.mark.parametrize('smiles', ['FP(F)(F)(F)F', 'C[PH](F)(Cl)Br'])
def test_uff_phosphorus_candidates_match_rdkit_same_coordinates(smiles):
    Chem = pytest.importorskip('rdkit.Chem')
    AllChem = pytest.importorskip('rdkit.Chem.AllChem')
    rdBase = pytest.importorskip('rdkit.rdBase')
    if rdBase.rdkitVersion != '2026.09.3':
        pytest.skip('comparison is pinned to RDKit 2026.09.3')
    mh = chematic.from_smiles(smiles).add_hydrogens()
    rdkit_mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert [atom[1] for atom in mh.atom_table] == [a.GetAtomicNum() for a in rdkit_mol.GetAtoms()]
    assert sorted((min(a, b), max(a, b), order) for a, b, order, _ in mh.bond_table) == sorted(
        (min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
         str(b.GetBondType())) for b in rdkit_mol.GetBonds()
    )
    embedded = mh.rdkit_embed_multiple_confs(8, random_seed=42)
    result = mh.compact_conformer_ensemble(
        8, candidates=8, random_seed=42, rms_threshold=0.0, max_iters=50
    )
    assert len(embedded) == len(result['conformers']) == 8
    for item in result['conformers']:
        mol = Chem.Mol(rdkit_mol)
        conformer = Chem.Conformer(mol.GetNumAtoms())
        for index, point in enumerate(embedded[item['candidate_index']]):
            conformer.SetAtomPosition(index, point)
        mol.AddConformer(conformer)
        field = AllChem.UFFGetMoleculeForceField(mol, vdwThresh=10.0, ignoreInterfragInteractions=True)
        status = field.Minimize(maxIts=50)
        assert item['converged'] == (status == 0)
        assert item['energy'] == pytest.approx(
            field.CalcEnergy(tuple(x for point in item['coordinates'] for x in point)),
            rel=1e-8, abs=1e-6
        )


def test_distance_dielectric_matches_rdkit_minimization():
    mh = chematic.from_smiles("OCCCCC(=O)NCCO").add_hydrogens()
    plain = mh.compact_conformer_ensemble(4, candidates=8)
    same = mh.compact_conformer_ensemble(4, candidates=8, dielectric="constant", dielectric_constant=1.0)
    assert plain == same
    screened = mh.compact_conformer_ensemble(4, candidates=8, dielectric="distance")
    filled = mh.compact_conformer_ensemble_with_fill(4, candidates=8, dielectric="distance")
    assert screened["conformers"][0] == filled["conformers"][0]
    energies = [c["energy"] for c in screened["conformers"] if c["converged"]]
    assert energies == sorted(energies)
    assert screened["conformers"][0]["energy"] != plain["conformers"][0]["energy"]
    with pytest.raises(ValueError):
        mh.compact_conformer_ensemble(4, dielectric="solvent")
    with pytest.raises(ValueError):
        mh.compact_conformer_ensemble(4, dielectric="distance", dielectric_constant=0.0)

    Chem = pytest.importorskip("rdkit.Chem")
    from rdkit.Chem import AllChem
    rd = Chem.AddHs(Chem.MolFromSmiles("OCCCCC(=O)NCCO"))
    assert rd.GetNumAtoms() == mh.atom_count
    first = screened["conformers"][0]
    start = mh.rdkit_embed_multiple_confs(8, random_seed=42)[first["candidate_index"]]
    conf = Chem.Conformer(rd.GetNumAtoms())
    for i, xyz in enumerate(start):
        conf.SetAtomPosition(i, xyz)
    rd.AddConformer(conf, assignId=True)
    props = AllChem.MMFFGetMoleculeProperties(rd)
    props.SetMMFFDielectricModel(2)
    props.SetMMFFDielectricConstant(4.0)
    ff = AllChem.MMFFGetMoleculeForceField(rd, props, nonBondedThresh=100.0, ignoreInterfragInteractions=True)
    ff.Minimize(maxIts=500)
    assert abs(ff.CalcEnergy() - first["energy"]) < 1e-5
    pos = ff.Positions()
    assert max(abs(pos[3 * i + k] - first["coordinates"][i][k]) for i in range(rd.GetNumAtoms()) for k in range(3)) < 1e-3


def test_basin_first_pick():
    mh = chematic.from_smiles("OCCCCC(=O)NCCO").add_hydrogens()
    energy = mh.compact_conformer_ensemble(4, candidates=12, dielectric="distance")
    same = mh.compact_conformer_ensemble(4, candidates=12, dielectric="distance", first="energy")
    assert energy == same
    basin = mh.compact_conformer_ensemble(4, candidates=12, dielectric="distance", first="basin")
    rest = [c["energy"] for c in basin["conformers"][1:] if c["converged"]]
    assert rest == sorted(rest)
    with pytest.raises(ValueError):
        mh.compact_conformer_ensemble(4, first="median")


def test_pose_accuracy_preset_is_compact10_with_distance_dielectric():
    mh = chematic.from_smiles("OCC(N)C(=O)O").add_hydrogens()
    preset = mh.pose_accuracy_conformers(random_seed=7)
    explicit = mh.compact_conformer_ensemble(10, dielectric="distance", random_seed=7)
    assert preset == explicit
    assert preset["embedded"] == 50
    assert 1 <= len(preset["conformers"]) <= 10
