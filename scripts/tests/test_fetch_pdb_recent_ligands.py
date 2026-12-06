"""Regression tests for selecting PDB structures without silent omissions."""
import importlib.util
import json
from pathlib import Path
import unittest
from unittest.mock import patch
import urllib.error

MODULE = Path(__file__).resolve().parents[1] / "benchmarks" / "fetch_pdb_recent_ligands.py"
spec = importlib.util.spec_from_file_location("fetch_pdb_recent_ligands", MODULE)
fetch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fetch)


class FetchPdbTest(unittest.TestCase):
    def test_best_resolution_after_first_fifty_and_multiple_batches(self):
        ids = [f"E{i:03d}" for i in range(125)]
        batches = []

        def response(_url, payload):
            batch = payload["variables"]["ids"]
            batches.append(batch)
            entries = [{"rcsb_id": entry,
                        "rcsb_entry_info": {"resolution_combined": [0.8 if entry == "E124" else 1.8]},
                        "rcsb_accession_info": {"initial_release_date": "2026-11-01"}}
                       for entry in reversed(batch)]
            return json.dumps({"data": {"entries": entries}}).encode()

        with patch.object(fetch, "search", return_value=ids), patch.object(fetch, "http", side_effect=response):
            rows = fetch.entries_with("TEST", 2.0)
        self.assertEqual([len(batch) for batch in batches], [100, 25])
        self.assertEqual(rows[0][:2], (0.8, "E124"))
        self.assertEqual(len(rows), 125)

    def test_incomplete_graphql_response_fails(self):
        with patch.object(fetch, "search", return_value=["E001", "E002"]), \
             patch.object(fetch, "http", return_value=b'{"data":{"entries":[]}}'):
            with self.assertRaisesRegex(RuntimeError, "did not cover"):
                fetch.entries_with("TEST", 2.0)

    def test_incomplete_component_metadata_fails(self):
        with patch.object(fetch, "http", return_value=b'{"data":{"chem_comps":[]}}'):
            with self.assertRaisesRegex(RuntimeError, "did not cover"):
                fetch.comp_info(["TEST"])

    def test_network_error_does_not_look_like_zero_results(self):
        with patch.object(fetch.urllib.request, "urlopen", side_effect=urllib.error.URLError("offline")):
            with self.assertRaisesRegex(RuntimeError, "giving up"):
                fetch.http("https://example.invalid", tries=1)


if __name__ == "__main__":
    unittest.main()
