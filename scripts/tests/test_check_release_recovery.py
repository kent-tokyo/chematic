import unittest
from pathlib import Path

from scripts.release.check_release_recovery import (
    MACOS_JOBS,
    REQUIRED,
    WORKFLOW,
    RecoveryRefused,
    check_run,
    check_unpublished,
    publication_urls,
)

ROOT = Path(__file__).resolve().parents[2]
TAG = "v1.2.3"
COMMIT = "a" * 40


def run(**changes):
    return {
        "head_sha": COMMIT,
        "head_branch": TAG,
        "event": "push",
        "path": WORKFLOW,
        "status": "completed",
        "conclusion": "failure",
        **changes,
    }


def jobs(**changes):
    results = {name: "success" for name in REQUIRED}
    for name in (*MACOS_JOBS["x86_64"], *MACOS_JOBS["aarch64"]):
        results[name] = "success"
    results["macos (x86_64, part 1)"] = "cancelled"
    results["Publish crates.io"] = "skipped"
    results.update(changes)
    return [{"name": name, "conclusion": result} for name, result in results.items()]


class CheckReleaseRecovery(unittest.TestCase):
    def test_only_the_missing_macos_wheels_are_rebuilt(self):
        self.assertEqual(check_run(run(), jobs(), TAG, COMMIT), ["x86_64"])
        arm = jobs(**{"macos (x86_64, part 1)": "success", "macos (aarch64, part 2)": "cancelled"})
        self.assertEqual(check_run(run(), arm, TAG, COMMIT), ["aarch64"])
        both = jobs(**{"macos (aarch64, part 2)": "cancelled"})
        self.assertEqual(check_run(run(), both, TAG, COMMIT), ["x86_64", "aarch64"])

    def test_mcp_bundle_is_built_again_so_it_may_have_failed(self):
        results = jobs(**{"MCPB / Build server (darwin)": "cancelled", "MCPB / Pack the bundle": "skipped"})
        self.assertEqual(check_run(run(), results, TAG, COMMIT), ["x86_64"])

    def test_wrong_or_unfinished_run_is_refused(self):
        for changes in [
            {"head_sha": "b" * 40},
            {"head_branch": "v1.2.4"},
            {"event": "workflow_dispatch"},
            {"path": ".github/workflows/ci.yml"},
            {"status": "in_progress", "conclusion": None},
            {"status": "queued", "conclusion": None},
            {"conclusion": "success"},
        ]:
            with self.subTest(changes), self.assertRaises(RecoveryRefused):
                check_run(run(**changes), jobs(), TAG, COMMIT)

    def test_any_other_unfinished_job_is_refused(self):
        for changes in [
            {"sdist": "failure"},
            {"windows (3.9)": "cancelled"},
            {"Release source qualified": "skipped"},
            {"Publish npm": "failure"},
            {"Publish npm": None},
            {"macos (x86_64, part 1)": "success"},
        ]:
            with self.subTest(changes), self.assertRaises(RecoveryRefused):
                check_run(run(), jobs(**changes), TAG, COMMIT)
        with self.assertRaises(RecoveryRefused):
            check_run(run(), [job for job in jobs() if job["name"] != "sdist"], TAG, COMMIT)

    def test_every_channel_must_answer_not_found(self):
        urls = publication_urls("1.2.3", ["chematic"], "o/r")
        self.assertEqual(len(urls), 6)
        check_unpublished(urls, lambda url: 404)
        for code in (200, 403, 429, 500):
            for bad in urls:
                with self.subTest(code=code, bad=bad), self.assertRaises(RecoveryRefused):
                    check_unpublished(urls, lambda url: code if url == bad else 404)

    def test_recovery_and_release_share_one_concurrency_group(self):
        workflow = (ROOT / WORKFLOW).read_text(encoding="utf-8")
        self.assertIn("group: release-${{ inputs.recover_tag || github.ref_name }}\n  cancel-in-progress: false", workflow)


if __name__ == "__main__":
    unittest.main()
