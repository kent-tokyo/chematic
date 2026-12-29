"""Tests for scripts/checks/ci_changed_scope.py."""

import json
import unittest

from scripts.checks.ci_changed_scope import classify


class ClassifyTests(unittest.TestCase):
    def test_docs_and_lean_only_skip_code_lanes(self):
        out = classify(["docs/a.md", "formal/X.lean", "README.md", ".github/workflows/formal.yml"], False)
        self.assertEqual(out["code"], "false")
        self.assertEqual(out["deps"], "false")
        self.assertEqual(json.loads(out["codeql"]), ["actions"])

    def test_benchmark_data_and_ci_workflow_are_code(self):
        self.assertEqual(classify(["benchmarks/fixtures/ethanol.mol2"], False)["code"], "true")
        self.assertEqual(classify([".github/workflows/ci.yml"], False)["code"], "true")
        self.assertEqual(classify(["docs/reference/standardization-parents.md"], False)["code"], "true")

    def test_dependency_and_language_detection(self):
        out = classify(["crates/chematic-core/Cargo.toml", "crates/chematic-inchi/vendor/x.c", "scripts/a.py"], False)
        self.assertEqual(out["deps"], "true")
        self.assertEqual(out["crates"], "true")
        self.assertEqual(json.loads(out["codeql"]), ["c-cpp", "python", "rust"])

    def test_every_change_gets_a_codeql_analysis(self):
        out = classify(["docs/a.md", "README.md"], False)
        self.assertEqual(out["code"], "false")
        self.assertEqual(json.loads(out["codeql"]), ["actions"])

    def test_unknown_change_set_runs_everything(self):
        for out in (classify([], False), classify(["docs/a.md"], True)):
            self.assertEqual(out["code"], "true")
            self.assertEqual(len(json.loads(out["codeql"])), 5)


if __name__ == "__main__":
    unittest.main()
