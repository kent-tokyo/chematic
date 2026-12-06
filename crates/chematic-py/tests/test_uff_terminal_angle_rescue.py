import json
from pathlib import Path
import pytest
import chematic

FIXTURE = Path(__file__).resolve().parents[3] / 'validation/fixtures/uff-terminal-rescue-v1.json'
ROWS = json.loads(FIXTURE.read_text(encoding='utf-8'))['rows']


@pytest.mark.parametrize('row', ROWS, ids=lambda r: r['smiles'])
def test_rescue_uses_same_uff_field_and_meets_screen(row):
    Chem = pytest.importorskip('rdkit.Chem')
    AllChem = pytest.importorskip('rdkit.Chem.AllChem')
    m = chematic.from_smiles(row['smiles']).add_hydrogens()
    initial = row['coordinates']
    report = m.uff_terminal_angle_rescue(initial, max_iters=200, gradient_tolerance=0.01, max_trials=16)
    assert report['baseline']['max_abs_gradient'] > 10
    assert report['rescued'] and report['passes_screen']
    assert 0 < report['attempts'] <= 16
    assert report['result']['status'] == 0
    assert report['result']['max_abs_gradient'] <= 0.01
    assert report['result']['energy_at_position'] < report['baseline']['energy_at_position']
    check = m.check_geometry(report['coordinates'])
    assert not check['bond_violations'] and not check['nonbonded_clashes'] and not check['skipped_bonds']
    assert check['stereo']['n_violations'] == check['stereo']['n_unevaluable'] == 0
    rd = Chem.AddHs(Chem.MolFromSmiles(row['smiles']))
    assert [a[1] for a in m.atom_table] == [a.GetAtomicNum() for a in rd.GetAtoms()]
    assert sorted((min(a,b), max(a,b), order) for a,b,order,_ in m.bond_table) == sorted(
        (min(b.GetBeginAtomIdx(),b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(),b.GetEndAtomIdx()), str(b.GetBondType()))
        for b in rd.GetBonds())
    conformer = Chem.Conformer(rd.GetNumAtoms())
    for i, point in enumerate(initial):
        conformer.SetAtomPosition(i, point)
    rd.AddConformer(conformer)
    field = AllChem.UFFGetMoleculeForceField(rd, vdwThresh=10.0, ignoreInterfragInteractions=True)
    flat = tuple(v for point in report['coordinates'] for v in point)
    assert report['result']['energy_at_position'] == pytest.approx(field.CalcEnergy(flat), rel=1e-8, abs=1e-6)
    assert report['result']['max_abs_gradient'] == pytest.approx(max(map(abs, field.CalcGrad(flat))), rel=1e-6, abs=1e-5)


def test_refusals_are_explicit_and_trial_limit_is_enforced():
    m = chematic.from_smiles(ROWS[0]['smiles']).add_hydrogens()
    coords = ROWS[0]['coordinates']
    with pytest.raises(ValueError):
        m.uff_terminal_angle_rescue(coords[:-1])
    with pytest.raises(ValueError):
        m.uff_terminal_angle_rescue(coords, max_trials=0)
    with pytest.raises(ValueError):
        m.uff_terminal_angle_rescue(coords, gradient_tolerance=float('nan'))
    with pytest.raises(ValueError):
        chematic.from_smiles('C.C').add_hydrogens().uff_terminal_angle_rescue([[0, 0, 0]] * 10)
    with pytest.raises(ValueError, match='explicit hydrogens'):
        chematic.from_smiles('C').uff_terminal_angle_rescue([[0, 0, 0]])
    report = m.uff_terminal_angle_rescue(coords, max_trials=1)
    assert report['attempts'] <= 1
    if report['rescued']:
        assert report['passes_screen'] and report['result']['energy_at_position'] < report['baseline']['energy_at_position']
    else:
        assert report['result'] == report['baseline']
