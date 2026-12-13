import copy
import importlib.util
import unittest
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    "compare_etkdg_quality_runs",
    Path(__file__).resolve().parents[1] / "compare_etkdg_quality_runs.py",
)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def sample():
    stereo = {"specified": 1, "matched": 1, "inverted": [], "unassigned": []}
    return {
        "rdkit": "2026.09.3",
        "python": "3.12",
        "platform": "host",
        "symmetry_max_matches": 10000,
        "corpus_sha256": "abc",
        "sample_seed": 7,
        "embed_seed": 42,
        "sample_size": 2,
        "excluded": [{"index": 1, "smiles": "a.b", "reason": "fragments"}],
        "cases": [
            {
                "index": 0,
                "smiles": "C",
                "expected_stereo": {"a:0": "R"},
                "rdkit_stereo": stereo,
                "status": "ok",
                "max_unaligned_delta_A": 0.02,
                "rmsd_heavy_A": 0.02,
                "rmsd_heavy_symmetry_A": 0.02,
                "symmetry_mappings_truncated": False,
                "chematic_stereo": stereo,
            }
        ],
    }


class TestCompare(unittest.TestCase):
    def test_gains_and_errors_are_visible(self):
        baseline = sample()
        candidate = copy.deepcopy(baseline)
        candidate["cases"][0]["max_unaligned_delta_A"] = 0.0
        result = module.compare(baseline, candidate)
        self.assertEqual(result["metrics"]["max_unaligned_delta_A"]["gained"], [0])
        self.assertEqual(result["exact_coordinates"], {"baseline": 0, "candidate": 1})
        candidate["cases"][0] = {
            k: v
            for k, v in candidate["cases"][0].items()
            if k
            not in ("max_unaligned_delta_A", "rmsd_heavy_A", "rmsd_heavy_symmetry_A")
        }
        candidate["cases"][0]["status"] = "error"
        result = module.compare(baseline, candidate)
        self.assertEqual(result["candidate_errors"], [0])
        self.assertEqual(result["shared_successes"], 0)

    def test_rejects_reference_and_numeric_mismatches(self):
        baseline = sample()
        for mutate in (
            lambda x: x.update(platform="different"),
            lambda x: x.update(exclude_sample_seed=7),
            lambda x: x["cases"][0].update(smiles="N"),
            lambda x: x["cases"][0].update(max_unaligned_delta_A=float("nan")),
            lambda x: x["excluded"][0].update(index=0),
        ):
            candidate = copy.deepcopy(baseline)
            mutate(candidate)
            with self.assertRaises(ValueError):
                module.compare(baseline, candidate)


if __name__ == "__main__":
    unittest.main()
