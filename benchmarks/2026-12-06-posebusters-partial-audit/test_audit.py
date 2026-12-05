"""Synthetic controls for conservative overlap classification."""
import hashlib
import json
import tempfile
import unittest
import zipfile
from pathlib import Path

from rdkit import Chem, RDLogger
from audit import candidate_members, identifier_flags, prior_identifiers, scaffold_keys

RDLogger.DisableLog('rdApp.*')


class AuditTests(unittest.TestCase):
    def test_raw_scaffolds_are_match_only_and_ignore_components(self):
        aromatic = scaffold_keys(Chem.MolFromSmiles('c1ccccc1'))
        substituted = scaffold_keys(Chem.MolFromSmiles('Cc1ccccc1'))
        salt = scaffold_keys(Chem.MolFromSmiles('c1ccccc1.[Na+]'))
        self.assertEqual(aromatic['status'], 'partial')
        self.assertEqual(aromatic['keys'], substituted['keys'])
        self.assertEqual(aromatic['keys'], salt['keys'])
        self.assertEqual(scaffold_keys(Chem.MolFromSmiles('CC'))['status'], 'empty')
        self.assertEqual(scaffold_keys(Chem.MolFromSmiles('*C'))['status'], 'unavailable')
        self.assertEqual(scaffold_keys(None)['status'], 'unavailable')

    def test_identifier_matching_is_case_normalized_and_separate(self):
        sources = {'x': {'pdb': {'1ABC'}, 'pairs': {('1ABC', 'LIG')}}}
        same = identifier_flags('posebusters_ligands_256/1abc_lig_ligand.sdf', sources)['x']
        pdb_only = identifier_flags('posebusters_ligands_256/1AbC_OTR_ligand.sdf', sources)['x']
        missing = identifier_flags('posebusters_ligands_256/2ABC_LIG_ligand.sdf', sources)['x']
        self.assertEqual(same, {'same_pdb': True, 'same_pdb_ligand': True})
        self.assertEqual(pdb_only, {'same_pdb': True, 'same_pdb_ligand': False})
        self.assertEqual(missing, {'same_pdb': False, 'same_pdb_ligand': False})
        with self.assertRaises(ValueError):
            identifier_flags('../1ABC_LIG_ligand.sdf', sources)

    def test_split_integrity_and_duplicate_names(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            path = root / 'split.json'
            rows = [{'index': 0, 'name': 'LIG_1ABC_A'}, {'index': 1, 'name': 'OTH_2ABC_A'}]
            path.write_text(json.dumps({'rows': rows}))
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            splits = {'a': ('split.json', digest, 2)}
            result = prior_identifiers(splits, root)
            self.assertIn(('1ABC', 'LIG'), result['a']['pairs'])
            path.write_text('{}')
            with self.assertRaisesRegex(ValueError, 'hash mismatch'):
                prior_identifiers(splits, root)
            rows[1]['name'] = rows[0]['name']
            path.write_text(json.dumps({'rows': rows}))
            splits = {'a': ('split.json', hashlib.sha256(path.read_bytes()).hexdigest(), 2)}
            with self.assertRaisesRegex(ValueError, 'duplicate'):
                prior_identifiers(splits, root)

    def test_archive_members_refuse_extra_or_duplicate(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / 'candidate.zip'
            with zipfile.ZipFile(path, 'w') as z:
                for i in range(256):
                    z.writestr(f'posebusters_ligands_256/{i:04d}_LIG_ligand.sdf', b'fixture')
                z.writestr('__MACOSX/ignore', b'fixture')
            with zipfile.ZipFile(path) as z:
                self.assertEqual(len(candidate_members(z)), 256)
            with zipfile.ZipFile(path, 'a') as z:
                z.writestr('unexpected.txt', b'fixture')
            with zipfile.ZipFile(path) as z, self.assertRaisesRegex(ValueError, 'unexpected'):
                candidate_members(z)


if __name__ == '__main__':
    unittest.main()
