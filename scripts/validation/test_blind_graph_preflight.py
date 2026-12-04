"""Preparation-only manifest checks must reject drift and false attestation."""
import hashlib
import tempfile
import unittest
from pathlib import Path

from blind_graph_backend_selfcheck import check_draft


class BlindGraphPreflightTests(unittest.TestCase):
    def test_inventory_drift_and_false_attestation_are_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            data = root / 'exposure.smi'
            data.write_text('CCO\n')
            digest = hashlib.sha256(data.read_bytes()).hexdigest()
            draft = {'state': 'draft_not_sealed', 'sealed_evaluation_ready': False,
                     'candidate': {'wheel_sha256': 'candidate', 'source_build_attested': False}, 'comparator': {'wheel_sha256': 'rdkit'},
                     'graph_module_sha256': 'module', 'exposure_inventory_complete': False,
                     'candidate_source': {'unused_source_attested': False, 'overlap_audit_completed': False,
                                          'downloaded_or_parsed_in_this_preflight': False, 'sha256': None},
                     'exposure_sources': [{'path': 'exposure.smi', 'sha256': digest}]}
            self.assertEqual(check_draft(draft, root, 'candidate', 'rdkit', 'module'), {'exposure.smi': digest})
            with self.assertRaises(ValueError):
                check_draft({**draft, 'sealed_evaluation_ready': True}, root, 'candidate', 'rdkit', 'module')
            with self.assertRaises(ValueError):
                check_draft({**draft, 'candidate_source': {'unused_source_attested': True}}, root, 'candidate', 'rdkit', 'module')
            with self.assertRaises(ValueError):
                check_draft({**draft, 'candidate': {'wheel_sha256': 'candidate', 'source_build_attested': True}}, root, 'candidate', 'rdkit', 'module')
            with self.assertRaises(ValueError):
                check_draft(draft, root, 'different', 'rdkit', 'module')
            with self.assertRaises(ValueError):
                check_draft({**draft, 'exposure_sources': [{'path': '../outside', 'sha256': digest}]}, root, 'candidate', 'rdkit', 'module')
            data.write_text('CCN\n')
            with self.assertRaises(ValueError):
                check_draft(draft, root, 'candidate', 'rdkit', 'module')


if __name__ == '__main__':
    unittest.main()
