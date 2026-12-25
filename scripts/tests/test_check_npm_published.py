import json
import unittest
from pathlib import Path

from scripts.release.check_npm_published import PublishedMismatch, already_published

ROOT = Path(__file__).resolve().parents[2]
HEAD = "a" * 40


def answer(code, payload):
    return lambda spec: (code, payload if isinstance(payload, str) else json.dumps(payload))


class CheckNpmPublished(unittest.TestCase):
    def check(self, view):
        return already_published("@s/p", "1.2.3", HEAD, view)

    def test_same_commit_is_skipped(self):
        self.assertTrue(self.check(answer(0, {"version": "1.2.3", "gitHead": HEAD})))

    def test_missing_version_is_published(self):
        self.assertFalse(self.check(answer(1, {"error": {"code": "E404"}})))

    def test_everything_else_fails(self):
        for view in [
            answer(0, {"version": "1.2.3", "gitHead": "b" * 40}),
            answer(0, {"version": "1.2.3"}),
            answer(0, {"version": "1.2.4", "gitHead": HEAD}),
            answer(0, ""),
            answer(0, []),
            answer(1, {"error": {"code": "E500"}}),
            answer(1, ""),
        ]:
            with self.assertRaises(PublishedMismatch):
                self.check(view)

    def test_workflow_checks_both_packages(self):
        workflow = (ROOT / ".github/workflows/publish-npm.yml").read_text(encoding="utf-8")
        self.assertEqual(workflow.count("check_npm_published.py"), 2)
        self.assertNotIn("npm view", workflow)


if __name__ == "__main__":
    unittest.main()
