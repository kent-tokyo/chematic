import importlib.util
import unittest
from pathlib import Path

try:
    import chematic  # noqa: F401
    from rdkit import Chem
    from rdkit.Chem import AllChem
except ImportError:
    probe = None
else:
    path = Path(__file__).resolve().parents[1] / 'ctfile_hub_loss_differential.py'
    spec = importlib.util.spec_from_file_location('ctfile_hub_loss_differential', path)
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)


@unittest.skipIf(probe is None, 'requires chematic and RDKit')
class CtfileLossProbeTests(unittest.TestCase):
    def block(self, smiles):
        mol = Chem.MolFromSmiles(smiles)
        AllChem.Compute2DCoords(mol)
        return Chem.MolToMolBlock(mol)

    def test_detects_charge_isotope_and_stereo_changes(self):
        original = probe.snapshot(self.block('[13CH3][C@H](F)[O-]'))
        changed = probe.snapshot(self.block('C[C@@H](F)O'))
        compared = probe.compare(original, changed)
        self.assertEqual(compared['atom_index_comparison'], 'available')
        self.assertEqual(compared['charge_changes'], [{'atom': 3, 'source': -1, 'output': 0}])
        self.assertEqual(compared['isotope_changes'], [{'atom': 0, 'source': 13, 'output': 0}])
        self.assertFalse(compared['isomeric_smiles_equal'])

    def test_comparison_refuses_atom_index_mapping_for_different_topology(self):
        original = probe.snapshot(self.block('CCO'))
        different = probe.snapshot(self.block('COC'))
        result = probe.compare(original, different)
        self.assertEqual(result['atom_index_comparison'], 'unavailable')
        self.assertNotIn('charge_changes', result)

    def test_sgroup_type_and_membership_are_measured(self):
        fixture = probe.ROOT / 'crates/chematic-mol/tests/fixtures/rdkit_sru_v2000.mol'
        source = probe.snapshot(fixture.read_text())
        output = dict(source)
        output['sgroups'] = []
        result = probe.compare(source, output)
        self.assertFalse(result['sgroups_equal'])
        self.assertEqual(result['source_sgroups'][0]['type'], 'SRU')
        self.assertEqual(result['source_sgroups'][0]['atoms'], [2, 3, 4])


if __name__ == '__main__':
    unittest.main()
