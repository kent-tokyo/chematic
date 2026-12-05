"""Synthetic-only controls for archive accounting and blind graph screening."""
import tempfile
import unittest
import zipfile
from pathlib import Path

from rdkit import Chem
from blind_candidate_archive import classify, screen_archive, FIELDS
from blind_sdf_graph import graph_keys


def maps_for(*smiles):
    result = {field: set() for field in FIELDS}
    result['partial'] = set()
    for smiles in smiles:
        keys = graph_keys(Chem.MolFromSmiles(smiles))
        for field in FIELDS:
            if keys[field]:
                result[field].add(keys[field])
    return result


def block(smiles):
    return (Chem.MolToMolBlock(Chem.MolFromSmiles(smiles)) + '\n$$$$\n').encode()


def make_archive(path, *, invalid_count=False, duplicate=False):
    with zipfile.ZipFile(path, 'w') as z:
        for i in range(256):
            name = f'posebusters_ligands_256/{i:04d}_LIG_ligand.sdf'
            data = block('c1ccccc1' if i == 0 else 'CCO')
            if invalid_count and i == 1:
                data += b'$$$$\n'
            z.writestr(name, data)
        if duplicate:
            z.writestr('unexpected.txt', b'extra')
        z.writestr('__MACOSX/ignored', b'ignored')


class ArchiveTests(unittest.TestCase):
    def test_known_matches_and_incomplete_nonmatches(self):
        maps = maps_for('c1ccccc1')
        self.assertEqual(classify(graph_keys(Chem.MolFromSmiles('c1ccccc1')), maps),
                         ('excluded_overlap', 'exact_graph'))
        self.assertEqual(classify(graph_keys(Chem.MolFromSmiles('CCO')), maps),
                         ('unverified', 'incomplete_exposure_screen'))
        ethanol = graph_keys(Chem.MolFromSmiles('CCO'))
        maps['partial'].add(ethanol['exact_sha256'])
        self.assertEqual(classify(ethanol, maps), ('excluded_overlap', 'partial_exact_component'))

    def test_records_are_blind_and_accounted(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / 'a.zip'
            make_archive(p, invalid_count=True)
            rows = screen_archive(p, maps_for('c1ccccc1'))
            self.assertEqual(len(rows), 256)
            self.assertEqual(rows[0]['status'], 'excluded_overlap')
            self.assertEqual(rows[1]['reason'], 'invalid_sdf_record_count')
            self.assertEqual(rows[2]['status'], 'unverified')
            self.assertNotIn('LIG', str(rows))
            self.assertNotIn('0.0000', str(rows))

    def test_unexpected_member_refuses_archive(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / 'a.zip'
            make_archive(p, duplicate=True)
            with self.assertRaisesRegex(ValueError, 'unexpected candidate archive members'):
                screen_archive(p, maps_for())


if __name__ == '__main__':
    unittest.main()
