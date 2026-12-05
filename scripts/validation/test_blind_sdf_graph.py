"""Coordinate-blind parsing and conservative graph-key tests."""
import unittest
from unittest.mock import patch

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

from blind_sdf_graph import BlindGraphError, classify_overlap, coordinate_blind_molblock, graph_keys, mol_from_blind_record


class BlindSdfGraphTests(unittest.TestCase):
    def setUp(self):
        RDLogger.DisableLog('rdApp.*')
        mol = Chem.AddHs(Chem.MolFromSmiles('C[C@H](O)c1ccccc1'))
        self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=42), 0)
        self.base = Chem.MolToMolBlock(mol).encode('ascii')

    def test_no_coordinate_or_property_reaches_rdkit(self):
        lines = self.base.decode('ascii').splitlines()
        lines[0] = 'SECRET_TITLE'
        lines[1] = 'SECRET_HEADER'
        lines[2] = 'SECRET_COMMENT'
        atom = lines[4]
        lines[4] = f'{999.1234:10.4f}{-777.4321:10.4f}{123.4567:10.4f}' + atom[30:]
        record = ('\n'.join(lines) + '\n>  <SECRET_PROPERTY>\nSECRET_VALUE\n\n$$$$\n').encode('ascii')
        clean = coordinate_blind_molblock(record)
        for token in ('SECRET_', '999.1234', '-777.4321', '123.4567', '$$$$'):
            self.assertNotIn(token, clean)
        with patch('blind_sdf_graph.Chem.MolFromMolBlock', wraps=Chem.MolFromMolBlock) as parse:
            mol = mol_from_blind_record(record)
        self.assertNotIn('SECRET_', parse.call_args.args[0])
        self.assertEqual(mol.GetNumAtoms(), Chem.MolFromMolBlock(self.base.decode(), removeHs=False).GetNumAtoms())
        for xyz in mol.GetConformer().GetPositions():
            self.assertTrue(all(value == 0.0 for value in xyz))
        self.assertEqual(graph_keys(mol), graph_keys(mol_from_blind_record(self.base)))

    def test_non_ascii_reference_fields_are_never_decoded(self):
        lines = self.base.splitlines()
        lines[0] = b'\xff title'
        lines[1] = b'\xfe header'
        lines[2] = b'\xfd comment'
        lines[4] = b'\xff' * 30 + lines[4][30:]
        record = b'\n'.join(lines) + b'\n> <PRIVATE>\n\xff\xfe\n\n$$$$\n'
        self.assertEqual(graph_keys(mol_from_blind_record(record)),
                         graph_keys(mol_from_blind_record(self.base)))

    def test_malformed_unsupported_and_ambiguous_graphs_fail_closed(self):
        with self.assertRaisesRegex(BlindGraphError, 'unsupported_ctab_format'):
            coordinate_blind_molblock(self.base.replace(b'V2000', b'V3000'))
        with self.assertRaisesRegex(BlindGraphError, 'missing_ctab_end'):
            coordinate_blind_molblock(self.base.replace(b'M  END', b'M  BAD'))
        annotated = self.base.replace(b'M  END', b'M  SCD   1 SECRET_VALUE\nM  END')
        with self.assertRaisesRegex(BlindGraphError, 'unsupported_ctab_property'):
            coordinate_blind_molblock(annotated)
        lines = self.base.splitlines()
        lines[4] += b' SECRET_VALUE'
        with self.assertRaisesRegex(BlindGraphError, 'unsupported_atom_extension'):
            coordinate_blind_molblock(b'\n'.join(lines))
        lines = self.base.splitlines()
        n_atoms = int(lines[3][:3])
        lines[4+n_atoms] += b' SECRET_VALUE'
        with self.assertRaisesRegex(BlindGraphError, 'invalid_bond_line'):
            coordinate_blind_molblock(b'\n'.join(lines))
        with self.assertRaisesRegex(BlindGraphError, 'multiple_components'):
            graph_keys(Chem.MolFromSmiles('CC.O'))
        with self.assertRaisesRegex(BlindGraphError, 'wildcard_or_isotope'):
            graph_keys(Chem.MolFromSmiles('[13CH4]'))
        with self.assertRaisesRegex(BlindGraphError, 'wildcard_or_isotope'):
            graph_keys(Chem.MolFromSmiles('*C'))
        with self.assertRaisesRegex(BlindGraphError, 'query_graph'):
            graph_keys(Chem.MolFromSmarts('C~C'))
        with self.assertRaisesRegex(BlindGraphError, 'radical_graph'):
            graph_keys(Chem.MolFromSmiles('[CH3]'))
        with self.assertRaisesRegex(BlindGraphError, 'unsupported_element'):
            graph_keys(Chem.MolFromSmiles('[Na+]'))
        acyclic = graph_keys(Chem.MolFromSmiles('CCO'))
        self.assertIsNone(acyclic['scaffold_sha256'])
        self.assertEqual(acyclic['scaffold_status'], 'empty')

    def test_scaffold_failure_is_not_reported_as_empty_or_unique(self):
        mol = Chem.MolFromSmiles('c1ccccc1')
        with patch('blind_sdf_graph.MurckoScaffold.MurckoScaffoldSmiles', side_effect=RuntimeError('bad any cast')):
            result = graph_keys(mol)
        self.assertEqual(result['scaffold_status'], 'unavailable')
        self.assertIsNone(result['scaffold_sha256'])
        self.assertIsNotNone(result['exact_sha256'])
        self.assertEqual(result['coarse_status'], 'ok')
        self.assertIsNotNone(result['coarse_sha256'])
        with patch('blind_sdf_graph.MurckoScaffold.MurckoScaffoldSmiles', return_value='c1ccccc1'):
            result = graph_keys(mol)
        self.assertEqual(result['scaffold_status'], 'ok')
        self.assertIsNotNone(result['scaffold_sha256'])

    def test_nonmatches_fail_closed_when_scaffold_or_prior_coverage_is_missing(self):
        candidate = {'exact_sha256': 'a' * 64, 'normalized_sha256': 'b' * 64,
                     'scaffold_sha256': 'c' * 64, 'scaffold_status': 'ok',
                     'coarse_sha256': '1' * 64, 'coarse_status': 'ok'}
        prior = {'exact_sha256': 'd' * 64, 'normalized_sha256': 'e' * 64,
                 'scaffold_sha256': 'f' * 64, 'scaffold_status': 'ok',
                 'coarse_sha256': '2' * 64, 'coarse_status': 'ok'}
        self.assertEqual(classify_overlap(candidate, [prior], exposure_complete=True)['status'],
                         'no_overlap_in_supplied_sources')
        self.assertEqual(classify_overlap(candidate, [prior], exposure_complete=False)['status'], 'unverified')
        self.assertEqual(classify_overlap(candidate, [], exposure_complete=True)['status'], 'unverified')
        self.assertEqual(classify_overlap({**candidate, 'scaffold_sha256': None, 'scaffold_status': 'empty'},
                                          [prior], exposure_complete=True)['status'], 'unverified')
        self.assertEqual(classify_overlap(candidate, [{**prior, 'scaffold_sha256': None,
                                                       'scaffold_status': 'unavailable'}],
                                          exposure_complete=True)['status'], 'unverified')
        self.assertEqual(classify_overlap(candidate, [{**prior, 'exact_sha256': 'a' * 64}],
                                          exposure_complete=False),
                         {'status': 'excluded_overlap', 'reason': 'exact_graph'})
        self.assertEqual(classify_overlap(candidate, [{**prior, 'normalized_sha256': 'b' * 64}],
                                          exposure_complete=True)['reason'], 'normalized_graph')
        self.assertEqual(classify_overlap(candidate, [{**prior, 'scaffold_sha256': 'c' * 64}],
                                          exposure_complete=True)['reason'], 'normalized_scaffold')
        self.assertEqual(classify_overlap(candidate, [{**prior, 'coarse_sha256': '1' * 64}],
                                          exposure_complete=False)['reason'], 'coarse_scaffold')
        with self.assertRaises(ValueError):
            classify_overlap(candidate, [{}], exposure_complete=True)

    def test_coarse_murcko_hash_can_exclude_but_cannot_clear_a_nonmatch(self):
        cyclohexane = graph_keys(Chem.MolFromSmiles('C1CCCCC1'))
        cyclohexanone = graph_keys(Chem.MolFromSmiles('O=C1CCCCC1'))
        self.assertNotEqual(cyclohexane['normalized_sha256'], cyclohexanone['normalized_sha256'])
        self.assertEqual(cyclohexane['coarse_sha256'], cyclohexanone['coarse_sha256'])
        self.assertEqual(classify_overlap(cyclohexane, [cyclohexanone], exposure_complete=True),
                         {'status': 'excluded_overlap', 'reason': 'coarse_scaffold'})
        # A nonmatch cannot be cleared if the ordinary scaffold backend is unavailable.
        with patch('blind_sdf_graph.MurckoScaffold.MurckoScaffoldSmiles', side_effect=RuntimeError):
            aromatic = graph_keys(Chem.MolFromSmiles('c1ccncc1'))
            other = graph_keys(Chem.MolFromSmiles('c1ccccc1'))
        self.assertEqual(classify_overlap(aromatic, [other], exposure_complete=True)['status'], 'unverified')

    def test_charge_and_tautomer_equivalence_keep_exact_key_distinct(self):
        acid = graph_keys(Chem.MolFromSmiles('O=C(O)c1ccccc1'))
        anion = graph_keys(Chem.MolFromSmiles('O=C([O-])c1ccccc1'))
        self.assertNotEqual(acid['exact_sha256'], anion['exact_sha256'])
        self.assertEqual(acid['normalized_sha256'], anion['normalized_sha256'])
        lactam = graph_keys(Chem.MolFromSmiles('O=c1cccc[nH]1'))
        lactim = graph_keys(Chem.MolFromSmiles('Oc1ccccn1'))
        self.assertEqual(lactam['normalized_sha256'], lactim['normalized_sha256'])


if __name__ == '__main__':
    unittest.main()
