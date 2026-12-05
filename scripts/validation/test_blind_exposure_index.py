"""Known-exposure ingestion must account for refusals and reject drift."""
import hashlib
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from blind_exposure_index import inputs, index_row
from blind_sdf_graph import BlindGraphError


class ExposureIndexTests(unittest.TestCase):
    def test_pinned_sources_and_strict_schemas(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / 'one.smi').write_text('CCO\nc1ccccc1\n')
            (root / 'two.json').write_text(json.dumps({'molecules': [{'smiles': 'CC'}]}))
            entries = [{'path': name, 'sha256': hashlib.sha256((root / name).read_bytes()).hexdigest()}
                       for name in ('one.smi', 'two.json')]
            draft = {'state': 'draft_not_sealed', 'exposure_inventory_complete': False,
                     'sealed_evaluation_ready': False, 'exposure_sources': entries}
            found = list(inputs(draft, root))
            self.assertEqual([len(row[2]) for row in found], [2, 1])
            with self.assertRaises(ValueError):
                list(inputs({**draft, 'exposure_inventory_complete': True}, root))
            with self.assertRaises(ValueError):
                list(inputs({**draft, 'exposure_sources': entries + [entries[0]]}, root))
            (root / 'one.smi').write_text('CCO changed\n')
            with self.assertRaises(ValueError):
                list(inputs(draft, root))
            entries[0]['sha256'] = hashlib.sha256((root / 'one.smi').read_bytes()).hexdigest()
            with self.assertRaises(ValueError):
                list(inputs(draft, root))
            with self.assertRaises(ValueError):
                list(inputs({**draft, 'exposure_sources': [{'path': '../escape.smi', 'sha256': 'x'}]}, root))

    def test_invalid_and_unsupported_graphs_are_accounted_for(self):
        self.assertEqual(index_row('not a smiles')['reason'], 'smiles_parse_failed')
        self.assertEqual(index_row('[13CH4]')['reason'], 'wildcard_or_isotope')
        with patch('blind_exposure_index.graph_keys', side_effect=BlindGraphError('test_reason')):
            self.assertEqual(index_row('CC')['reason'], 'test_reason')
        with patch('blind_exposure_index.graph_keys', side_effect=RuntimeError('sensitive details')):
            self.assertEqual(index_row('CC')['reason'], 'unexpected_graph_error')
        self.assertEqual(index_row('c1ccccc1')['status'], 'indexed')


if __name__ == '__main__':
    unittest.main()
