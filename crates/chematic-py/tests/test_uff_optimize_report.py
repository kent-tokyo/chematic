import math
import pytest
import chematic

# Exposed development conformer, explicit atom order F,P,F,F,F,F.
PF5 = [
    [-1.3844552273407562, -0.690134412121943, 0.07232603745231586],
    [0.06466168847365972, -0.26589474222325105, 0.7855135716327553],
    [1.4527264243611118, -0.6618902254418425, -0.02330010833613937],
    [-0.804287823167449, 0.9397040657582041, -0.007997276566020041],
    [-0.11546498430229786, -0.3708101061429416, -0.8627033228897215],
    [0.7868199219757311, 1.0490254201717737, 0.0361610987068089],
]


def test_report_retains_status_and_cached_value_but_evaluates_returned_point():
    m = chematic.from_smiles('FP(F)(F)(F)F').add_hydrogens()
    status, energy, coords = m.rdkit_uff_optimize(PF5, max_iters=50)
    report = m.rdkit_uff_optimize_report(PF5, max_iters=50)
    assert report['status'] == status
    assert report['cached_energy'] == pytest.approx(energy)
    assert report['coordinates'] == coords
    assert math.isfinite(report['energy_at_position']) and math.isfinite(report['max_abs_gradient'])
    Chem = pytest.importorskip('rdkit.Chem')
    AllChem = pytest.importorskip('rdkit.Chem.AllChem')
    rd = Chem.AddHs(Chem.MolFromSmiles('FP(F)(F)(F)F'))
    assert [a[1] for a in m.atom_table] == [a.GetAtomicNum() for a in rd.GetAtoms()]
    assert sorted((min(a, b), max(a, b), order) for a, b, order, _ in m.bond_table) == sorted(
        (min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
         str(b.GetBondType())) for b in rd.GetBonds()
    )
    conformer = Chem.Conformer(rd.GetNumAtoms())
    for i, point in enumerate(PF5):
        conformer.SetAtomPosition(i, point)
    rd.AddConformer(conformer)
    field = AllChem.UFFGetMoleculeForceField(rd, vdwThresh=10.0, ignoreInterfragInteractions=True)
    flat = tuple(v for point in coords for v in point)
    assert report['energy_at_position'] == pytest.approx(field.CalcEnergy(flat), rel=1e-8, abs=1e-6)
    assert report['max_abs_gradient'] == pytest.approx(max(map(abs, field.CalcGrad(flat))), rel=1e-8, abs=1e-6)


def test_report_rejects_invalid_inputs_and_missing_parameters():
    m = chematic.from_smiles('FP(F)(F)(F)F')
    with pytest.raises(ValueError):
        m.rdkit_uff_optimize_report(PF5[:-1])
    with pytest.raises(ValueError):
        m.rdkit_uff_optimize_report([[float('nan'), 0, 0]] * 6)
    with pytest.raises(ValueError):
        m.rdkit_uff_optimize_report(PF5, vdw_thresh=0)
    xe = chematic.from_smiles('[Xe]')
    with pytest.raises(ValueError, match='missing parameters'):
        xe.rdkit_uff_optimize_report([[0, 0, 0]])
