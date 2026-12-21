import contextlib
import io
from pathlib import Path
import subprocess
import unittest
from unittest.mock import patch

from scripts.release import download_pypi_artifact as downloader

MISSING = "ERROR: No matching distribution found for chematic==1.3.7\n"


class DownloadTest(unittest.TestCase):
    def setUp(self):
        self.now = 0.0
        self.sleeps = []

    def sleep(self, seconds):
        self.sleeps.append(seconds)
        self.now += seconds

    def run_download(self, responses, *, kind="wheel", wait=30):
        with (
            patch.object(downloader.subprocess, "run", side_effect=responses) as pip,
            patch.object(downloader.time, "monotonic", side_effect=lambda: self.now),
            patch.object(downloader.time, "sleep", side_effect=self.sleep),
            contextlib.redirect_stdout(io.StringIO()),
            contextlib.redirect_stderr(io.StringIO()) as stderr,
        ):
            rc = downloader.download(
                "1.3.7", kind, Path("artifact"), wait_seconds=wait, poll_seconds=15
            )
        return rc, pip.call_args_list, stderr.getvalue()

    def test_retry_downloads_and_keeps_the_compatible_wheel(self):
        rc, attempts, _ = self.run_download([
            subprocess.CompletedProcess([], 1, stdout=MISSING),
            subprocess.CompletedProcess([], 0, stdout="Saved the wheel\n"),
        ])
        self.assertEqual(rc, 0)
        self.assertEqual(self.sleeps, [15])
        first, retry = attempts
        self.assertEqual(first.args, retry.args)
        command = retry.args[0]
        self.assertIn("--only-binary=:all:", command)
        self.assertIn("--no-cache-dir", command)
        self.assertEqual(command[command.index("--retries") + 1], "1")
        self.assertEqual(command[command.index("--timeout") + 1], "10")
        self.assertEqual(command[-3:], ["--dest", "artifact", "chematic==1.3.7"])

    def test_sdist_retries_without_falling_back_to_a_wheel(self):
        rc, attempts, _ = self.run_download([
            subprocess.CompletedProcess([], 1, stdout=MISSING),
            subprocess.CompletedProcess([], 0, stdout="Saved the source archive\n"),
        ], kind="sdist")
        self.assertEqual(rc, 0)
        self.assertEqual(len(attempts), 2)
        self.assertTrue(all("--no-binary=:all:" in call.args[0] for call in attempts))
        self.assertTrue(all("--only-binary=:all:" not in call.args[0] for call in attempts))

    def test_transport_or_build_failure_is_not_hidden_by_retry(self):
        for output in (
            "Could not fetch URL https://pypi.org/simple/chematic/: TLS verification failed\n"
            + MISSING,
            "WARNING: Retrying (Retry(total=0)) after connection broken by "
            "NameResolutionError: DNS failed\n" + MISSING,
            "ERROR: Preparing metadata did not run successfully.\n",
        ):
            with self.subTest(output=output):
                rc, attempts, stderr = self.run_download([
                    subprocess.CompletedProcess([], 1, stdout=output)
                ])
                self.assertEqual(rc, 1)
                self.assertEqual(len(attempts), 1)
                self.assertIn(output, stderr)
                self.assertFalse(self.sleeps)

    def test_missing_distribution_cannot_extend_the_budget(self):
        rc, attempts, stderr = self.run_download([
            subprocess.CompletedProcess([], 1, stdout=MISSING),
            subprocess.CompletedProcess([], 1, stdout=MISSING),
        ], wait=20)
        self.assertEqual(rc, 1)
        self.assertEqual(self.sleeps, [15, 5])
        self.assertEqual([call.kwargs["timeout"] for call in attempts], [20, 5])
        self.assertIn("within 20s", stderr)
        self.assertIn(MISSING, stderr)
