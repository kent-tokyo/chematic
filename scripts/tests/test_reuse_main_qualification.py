import unittest

from scripts.release.reuse_main_qualification import classify, decide

SHA = "a" * 40


def run(workflow, status="completed", conclusion="success", sha=SHA, event="push", branch="main"):
    return {
        "head_sha": sha,
        "event": event,
        "head_branch": branch,
        "path": f".github/workflows/{workflow}",
        "status": status,
        "conclusion": conclusion,
        "html_url": f"https://example.invalid/{workflow}",
    }


class FakeClock:
    def __init__(self):
        self.now = 0.0

    def __call__(self):
        return self.now

    def sleep(self, seconds):
        self.now += seconds


def fetcher(sequence):
    """sequence: workflow -> list of run lists, one per poll."""
    calls = {name: 0 for name in sequence}

    def fetch(path):
        name = path.split("/workflows/")[1].split("/")[0]
        index = min(calls[name], len(sequence[name]) - 1)
        calls[name] += 1
        return {"workflow_runs": sequence[name][index]}

    return fetch


class ClassifyTest(unittest.TestCase):
    def test_success_on_exact_main_push(self):
        self.assertEqual(classify([run("ci.yml")], SHA, "ci.yml")[0], "success")

    def test_ignores_other_commits_events_and_branches(self):
        runs = [
            run("ci.yml", sha="b" * 40),
            run("ci.yml", event="pull_request"),
            run("ci.yml", branch="feature"),
            run("coverage.yml"),
        ]
        self.assertEqual(classify(runs, SHA, "ci.yml")[0], "unusable")

    def test_success_wins_over_cancelled_attempt(self):
        runs = [run("ci.yml", conclusion="cancelled"), run("ci.yml")]
        self.assertEqual(classify(runs, SHA, "ci.yml")[0], "success")

    def test_active_run(self):
        runs = [run("ci.yml", status="in_progress", conclusion=None)]
        self.assertEqual(classify(runs, SHA, "ci.yml")[0], "active")


class DecideTest(unittest.TestCase):
    def decide(self, sequence, wait=600):
        clock = FakeClock()
        return decide(fetcher(sequence), "o/r", SHA, list(sequence), wait, 60, clock.sleep, clock)

    def test_all_successful_is_reused(self):
        reused, _ = self.decide({w: [[run(w)]] for w in ("ci.yml", "coverage.yml", "security.yml")})
        self.assertTrue(reused)

    def test_waits_for_running_workflow(self):
        reused, _ = self.decide({
            "ci.yml": [[run("ci.yml", "in_progress", None)], [run("ci.yml")]],
            "coverage.yml": [[run("coverage.yml")]],
        })
        self.assertTrue(reused)

    def test_failure_is_not_reused(self):
        reused, notes = self.decide({"ci.yml": [[run("ci.yml", conclusion="failure")]]})
        self.assertFalse(reused)
        self.assertIn("not reusable", notes[-1])

    def test_missing_run_is_not_reused(self):
        reused, _ = self.decide({"ci.yml": [[]]})
        self.assertFalse(reused)

    def test_timeout_is_not_reused(self):
        reused, notes = self.decide({"ci.yml": [[run("ci.yml", "queued", None)]]}, wait=180)
        self.assertFalse(reused)
        self.assertIn("timed out", notes[-1])


if __name__ == "__main__":
    unittest.main()
