"""Cross-record controls for the prioritized Cleanup audit."""
import copy
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from scripts.checks.evidence import check_standardization_source_evidence as gate


class CleanupWitnessExportTest(unittest.TestCase):
    def test_only_the_exact_export_is_excluded(self):
        before, after = "prefix\n", "suffix\n"
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model = root / gate._MODEL_VIEW
            model.parent.mkdir(parents=True)
            model.write_text(before + gate._MODEL_VIEW_WRAPPER + after)
            baseline_model = hashlib.sha256((before + after).encode()).hexdigest()
            with patch.object(gate, "ROOT", root), patch.object(
                gate, "_MODEL_VIEW_BASE_SHA256", baseline_model
            ):
                for relative, (added, original) in gate._EXPORT_ONLY.items():
                    with self.subTest(relative=relative):
                        source = root / relative
                        expected = hashlib.sha256((before + original + after).encode()).hexdigest()
                        source.write_text(before + added + after)
                        self.assertEqual(gate.cleanup_witness_digest(relative), expected)
                        source.write_text(before + added + "changed\n" + after)
                        self.assertNotEqual(gate.cleanup_witness_digest(relative), expected)
                        source.write_text(before + added + after)
                        model.write_text(before + gate._MODEL_VIEW_WRAPPER + "changed\n" + after)
                        with self.assertRaises(AssertionError):
                            gate.cleanup_witness_digest(relative)
                        model.write_text(before + gate._MODEL_VIEW_WRAPPER.replace("false", "true") + after)
                        with self.assertRaises(AssertionError):
                            gate.cleanup_witness_digest(relative)
                        model.write_text(before + gate._MODEL_VIEW_WRAPPER + after)


class PriorityCleanupEvidenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records = [json.loads(path.read_text()) for path in (
            gate.PRIORITY_BASE, gate.RECORD, gate.PRIORITY_AUDIT, gate.PRIORITY_ROOTED,
            gate.PRIORITY_WHEEL, gate.PRIORITY_BASE_AUDIT,
        )]

    def test_current_records_agree(self):
        gate.check_priority_audit(*self.records)

    def test_other_wheel_cannot_be_substituted(self):
        records = copy.deepcopy(self.records)
        records[4]['wheel_sha256'] = '0' * 64
        with self.assertRaisesRegex(ValueError, 'wheel identities'):
            gate.check_priority_audit(*records)

    def test_different_candidate_output_is_rejected(self):
        records = copy.deepcopy(self.records)
        records[4]['rows'][0]['output'] = 'C'
        with self.assertRaisesRegex(ValueError, 'wheel/source output'):
            gate.check_priority_audit(*records)

    def test_formula_change_is_rejected(self):
        records = copy.deepcopy(self.records)
        records[4]['rows'][0]['reparsed_formula'] = 'H2O'
        with self.assertRaisesRegex(ValueError, 'wheel formula or charge'):
            gate.check_priority_audit(*records)

    def test_rooted_variant_change_is_rejected(self):
        records = copy.deepcopy(self.records)
        records[3]['cases'][0]['variants'][0]['chematic'] = 'C'
        with self.assertRaisesRegex(ValueError, 'rooted output'):
            gate.check_priority_audit(*records)

    def test_repeat_claim_must_match_observed_rdkit_strings(self):
        records = copy.deepcopy(self.records)
        row = records[2]['rows'][0]
        row['rdkit_second_cleanup_matches'] = not row['rdkit_second_cleanup_matches']
        with self.assertRaisesRegex(ValueError, 'repeat status'):
            gate.check_priority_audit(*records)

    def test_historical_graph_difference_cannot_be_reclassified_silently(self):
        records = copy.deepcopy(self.records)
        row = next(x for x in records[5]['rows'] if x['index'] == 65)
        row['charge_h_connectivity_isomorphic'] = True
        row['bond_isotope_graph_isomorphic'] = True
        with self.assertRaises(ValueError):
            gate.check_priority_audit(*records)


if __name__ == '__main__':
    unittest.main()
