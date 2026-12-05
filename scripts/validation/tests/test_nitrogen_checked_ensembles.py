import gzip
import importlib.util
import json
from pathlib import Path

import unittest

try:
    import numpy as np
    import chematic
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
except ImportError:
    np = None
    chematic = None
    Chem = None
    rdCIPLabeler = None

ROOT = Path(__file__).resolve().parents[3]
path = ROOT / 'scripts/validation/nitrogen_checked_ensembles.py'
probe = None
if np is not None and chematic is not None and Chem is not None:
    spec = importlib.util.spec_from_file_location('nitrogen_checked_ensembles', path)
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)


@unittest.skipIf(probe is None, 'requires NumPy, RDKit, and chematic')
class NitrogenCheckedOracleTests(unittest.TestCase):
    def test_reconstructed_cip_depends_on_geometry(self):
        fixture = ROOT / 'benchmarks/2026-12-05-nitrogen-3d-diagnostics/candidate-checked.json.gz'
        with gzip.open(fixture, 'rt') as source:
            data = json.load(source)
        smiles = 'C1C[N@]2CC[C@H]1C2'
        row = next(row for row in data['rows'] if row['smiles'] == smiles and row['outputs'])
        conformer = row['outputs'][0]
        reference = Chem.AddHs(Chem.MolFromSmiles(smiles))
        rdCIPLabeler.AssignCIPLabels(reference)
        nitrogen = next(a for a in reference.GetAtoms() if a.GetAtomicNum() == 7 and a.HasProp('_CIPCode'))
        index = nitrogen.GetIdx()
        tags = {str(a.GetIdx()): str(a.GetChiralTag()) for a in reference.GetAtoms()
                if a.GetIdx() != index and a.GetChiralTag() in
                (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)}
        molecule = chematic.from_smiles(smiles).add_hydrogens()
        args = (molecule, reference, index, nitrogen.GetChiralTag(), probe.atom_labels(reference, index),
                probe.bond_labels(reference), tags)
        original = probe.analyze(*args, conformer)
        assert original['proxy_agrees']
        assert original['observed_other_atom_cip'] == {'5': None}
        assert original['reconstructed_other_atom_cip'] == {'5': 's'}
        statuses = lambda coordinates: {item['atom']: item['status'] for item in
                                       molecule.stereo_3d_diagnostics(coordinates)['atom_stereo']}
        assert statuses(conformer['coordinates']) == {2: 'satisfied', 5: 'satisfied'}

        # Reflect the tetrahedral carbon and its H about the plane of the three
        # other neighbors. This is a synthetic parity check, not a valid conformer.
        points = np.asarray(conformer['coordinates']).copy()
        a, b, c = points[[4, 6, 0]]
        normal = np.cross(b - a, c - a)
        normal /= np.linalg.norm(normal)
        for atom in (5, 15):
            points[atom] -= 2 * np.dot(points[atom] - a, normal) * normal
        reflected = dict(conformer, coordinates=points.tolist())
        result = probe.analyze(*args, reflected)
        assert result['proxy_agrees']
        assert result['observed_other_atom_tags'] != result['expected_other_atom_tags']
        assert result['reconstructed_other_atom_cip'] == {'5': 'r'}
        assert statuses(points.tolist()) == {2: 'satisfied', 5: 'violated'}

        # Mirror all coordinates: this flips local N and C parity, while the
        # relative pseudoasymmetric label stays s. Both checks must be retained.
        points = np.asarray(conformer['coordinates']).copy()
        points[:, 0] *= -1
        result = probe.analyze(*args, dict(conformer, coordinates=points.tolist()))
        assert not result['proxy_agrees']
        assert result['observed_other_atom_tags'] != result['expected_other_atom_tags']
        assert result['reconstructed_other_atom_cip'] == {'5': 's'}
        assert statuses(points.tolist()) == {2: 'violated', 5: 'violated'}
