import io
import json
import subprocess
import tarfile
import tempfile
import unittest
import urllib.error
from pathlib import Path
from unittest.mock import patch

from scripts.release import publish_crates_safely as publish


MATCH = "a" * 64
OTHER = "b" * 64
COMMIT = "c" * 40


def observations(*values):
    iterator = iter(values)
    return lambda _name, _version: next(iterator)


def cargo_result(code, text=""):
    return subprocess.CompletedProcess(["cargo"], code, stdout=text)


class RegistryReconciliationTests(unittest.TestCase):
    def test_existing_matching_package_never_invokes_publish(self):
        calls = []
        publish.publish_one("demo", "1.2.3", MATCH, run=lambda name: calls.append(name),
                            observe=observations(("present", MATCH)), sleep=lambda _: None)
        self.assertEqual(calls, [])

    def test_existing_different_package_never_invokes_publish(self):
        calls = []
        with self.assertRaisesRegex(publish.PublicationError, "checksum differs"):
            publish.publish_one("demo", "1.2.3", MATCH, run=lambda name: calls.append(name),
                                observe=observations(("present", OTHER)), sleep=lambda _: None)
        self.assertEqual(calls, [])

    def test_uncertain_server_error_that_was_published_is_not_retried(self):
        calls = []
        def run(name):
            calls.append(name)
            return cargo_result(101, "500 Internal Server Error")
        publish.publish_one("demo", "1.2.3", MATCH, run=run,
                            observe=observations(("missing", None), ("unknown", None),
                                                 ("missing", None), ("present", MATCH)),
                            sleep=lambda _: None)
        self.assertEqual(calls, ["demo"])

    def test_retry_transient_error_after_repeated_missing_observations(self):
        calls, delays = [], []
        def run(name):
            calls.append(name)
            return cargo_result(101, "HTTP 500") if len(calls) == 1 else cargo_result(0)
        values = [("missing", None)] * 9 + [("present", MATCH)]
        publish.publish_one("demo", "1.2.3", MATCH, run=run,
                            observe=observations(*values), sleep=delays.append)
        self.assertEqual(calls, ["demo", "demo"])
        self.assertIn(30, delays)

    def test_unknown_registry_status_never_publishes(self):
        calls = []
        with self.assertRaisesRegex(publish.PublicationError, "unavailable"):
            publish.publish_one("demo", "1.2.3", MATCH, run=lambda name: calls.append(name),
                                observe=observations(*([("unknown", None)] * 9)), sleep=lambda _: None)
        self.assertEqual(calls, [])

    def test_ambiguous_error_with_unknown_status_does_not_retry(self):
        calls = []
        def run(name):
            calls.append(name)
            return cargo_result(101, "HTTP 500")
        with self.assertRaisesRegex(publish.PublicationError, "unavailable"):
            publish.publish_one("demo", "1.2.3", MATCH, run=run,
                                observe=observations(("missing", None), *([("unknown", None)] * 8)),
                                sleep=lambda _: None)
        self.assertEqual(calls, ["demo"])

    def test_mixed_unknown_and_missing_after_error_never_retries(self):
        calls = []
        def run(name):
            calls.append(name)
            return cargo_result(101, "HTTP 500")
        observations_after_error = [("missing", None)] * 3 + [("unknown", None)] + [("missing", None)] * 4
        with self.assertRaisesRegex(publish.PublicationError, "unavailable"):
            publish.publish_one("demo", "1.2.3", MATCH, run=run,
                                observe=observations(("missing", None), *observations_after_error),
                                sleep=lambda _: None)
        self.assertEqual(calls, ["demo"])

    def test_no_observations_never_implies_absence(self):
        state = publish.reconcile("demo", "1.2.3", MATCH, attempts=0,
                                  observe=lambda *_: self.fail("unexpected observation"),
                                  sleep=lambda _: self.fail("unexpected sleep"))
        self.assertEqual(state, "unknown")

    def test_unknown_then_missing_can_still_be_resolved_by_match(self):
        state = publish.reconcile("demo", "1.2.3", MATCH,
                                  observe=observations(("unknown", None), ("missing", None),
                                                       ("present", MATCH)),
                                  sleep=lambda _: None)
        self.assertEqual(state, "matched")

    def test_already_exists_without_verified_checksum_fails(self):
        calls = []
        def run(name):
            calls.append(name)
            return cargo_result(101, "already uploaded")
        with self.assertRaises(publish.PublicationError):
            publish.publish_one("demo", "1.2.3", MATCH, run=run,
                                observe=observations(*([("missing", None)] * 9)), sleep=lambda _: None)
        self.assertEqual(calls, ["demo"])

    def test_success_without_registry_confirmation_fails(self):
        with self.assertRaisesRegex(publish.PublicationError, "not confirmed"):
            publish.publish_one("demo", "1.2.3", MATCH, run=lambda _: cargo_result(0),
                                observe=observations(*([("missing", None)] * 9)), sleep=lambda _: None)

    def test_nontransient_failure_never_retries(self):
        calls = []
        def run(name):
            calls.append(name)
            return cargo_result(101, "authentication denied")
        with self.assertRaises(publish.PublicationError):
            publish.publish_one("demo", "1.2.3", MATCH, run=run,
                                observe=observations(*([("missing", None)] * 9)), sleep=lambda _: None)
        self.assertEqual(calls, ["demo"])

    def test_http_transient_classification_is_contextual(self):
        for text in ("HTTP 500", "500 Internal Server Error", "status code: 503",
                     "HTTP 429", "429 Too Many Requests"):
            with self.subTest(text=text):
                self.assertIsNotNone(publish.TRANSIENT.search(text))
        for text in ("authentication failed on port 500", "crate 503abc is invalid"):
            with self.subTest(text=text):
                self.assertIsNone(publish.TRANSIENT.search(text))

    def test_registry_api_checks_identity_yank_and_checksum(self):
        def response(obj):
            return io.BytesIO(json.dumps(obj).encode())
        valid = {"version": {"crate": "demo", "num": "1.2.3", "yanked": False, "checksum": MATCH}}
        with patch.object(publish.urllib.request, "urlopen", return_value=response(valid)):
            self.assertEqual(publish.registry_observation("demo", "1.2.3"), ("present", MATCH))
        for changes in ({"num": "1.2.4"}, {"crate": "other"}, {"yanked": True}, {"checksum": "x"}):
            bad = {"version": valid["version"] | changes}
            with patch.object(publish.urllib.request, "urlopen", return_value=response(bad)):
                self.assertEqual(publish.registry_observation("demo", "1.2.3"), ("unknown", None))
        for status, state in ((404, "missing"), (500, "unknown")):
            error = urllib.error.HTTPError("https://example.invalid", status, "error", {}, None)
            with patch.object(publish.urllib.request, "urlopen", side_effect=error):
                self.assertEqual(publish.registry_observation("demo", "1.2.3"), (state, None))


class PackageChecks(unittest.TestCase):
    def test_archive_commit_and_digest(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "pkg.crate"
            with tarfile.open(path, "w:gz") as archive:
                payload = json.dumps({"git": {"sha1": COMMIT}}).encode()
                info = tarfile.TarInfo("demo-1.2.3/.cargo_vcs_info.json")
                info.size = len(payload)
                archive.addfile(info, io.BytesIO(payload))
            self.assertEqual(publish.verify_archive(path, "demo", "1.2.3", COMMIT), publish.sha256_file(path))
            with self.assertRaisesRegex(publish.PublicationError, "commit differs"):
                publish.verify_archive(path, "demo", "1.2.3", "d" * 40)

    def test_packaging_retries_only_transient_errors(self):
        results = iter([cargo_result(1, "failed to select a version for the requirement"), cargo_result(0)])
        calls, delays = [], []
        def run(args):
            calls.append(args)
            return next(results)
        publish.package_with_retry("demo", "/tmp/target", run=run, sleep=delays.append)
        self.assertEqual(len(calls), 2)
        self.assertEqual(delays, [30])
        with self.assertRaises(publish.PublicationError):
            publish.package_with_retry("demo", "/tmp/target", run=lambda _: cargo_result(1, "invalid manifest"),
                                       sleep=lambda _: self.fail("must not retry"))


class ChemilvaPreflightTest(unittest.TestCase):
    def test_shims_require_published_chemilva(self):
        needed = publish.required_chemilva(["chematic-sds", "chematic-cli", "chematic-core"])
        self.assertEqual(needed, {"chemilva-sds": "0.1.0", "chemilva-cli": "0.1.0"})
        with self.assertRaises(publish.PublicationError):
            publish.require_chemilva_published(["chematic-sds"], observe=lambda *_: ("missing", None))
        publish.require_chemilva_published(["chematic-sds"], observe=lambda *_: ("present", "0" * 64))


if __name__ == "__main__":
    unittest.main()
