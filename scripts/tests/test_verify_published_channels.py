import base64
import hashlib
import json
import unittest
from unittest.mock import patch

from scripts.release import verify_published_channels as verify
from scripts.release.check_pypi_dist import expected_targets


VERSION = "1.3.10"
COMMIT = "a" * 40


def sample_distributions():
    tags = {
        "linux-x86_64": "manylinux2014_x86_64",
        "linux-aarch64": "manylinux2014_aarch64",
        "macos-x86_64": "macosx_10_12_x86_64",
        "macos-arm64": "macosx_11_0_arm64",
        "windows-amd64": "win_amd64",
    }
    names = [f"chematic-{VERSION}-cp{py}-cp{py}-{tags[p]}.whl" for py, p in sorted(expected_targets(VERSION))]
    names.append(f"chematic-{VERSION}.tar.gz")
    data = b"release artifact"
    digest = hashlib.sha256(data).hexdigest()
    urls = [{"filename": name, "packagetype": "bdist_wheel" if name.endswith(".whl") else "sdist",
             "url": f"https://example.invalid/{name}", "digests": {"sha256": digest}, "yanked": False}
            for name in names]
    return {"info": {"version": VERSION}, "urls": urls}, data


class ChannelChecks(unittest.TestCase):
    def test_pypi_requires_full_matrix_and_correct_types(self):
        meta, data = sample_distributions()
        def fetch(url):
            return json.dumps(meta).encode() if url == f"https://pypi.org/pypi/chematic/{VERSION}/json" else data
        with patch.object(verify, "fetch", side_effect=fetch):
            good = verify.check_pypi(VERSION)
            self.assertTrue(good["ok"])
            self.assertEqual((good["wheel_count"], good["sdist_count"]), (30, 1))
            meta["urls"][0]["packagetype"] = "sdist"
            self.assertFalse(verify.check_pypi(VERSION)["ok"])
            meta["urls"][0]["packagetype"] = "bdist_wheel"
            meta["urls"][0]["yanked"] = True
            self.assertFalse(verify.check_pypi(VERSION)["ok"])

    def test_pypi_rejects_duplicate_and_missing_targets_at_same_count(self):
        meta, data = sample_distributions()
        meta["urls"][0] = dict(meta["urls"][1])
        with patch.object(verify, "fetch", side_effect=lambda url: json.dumps(meta).encode() if url == f"https://pypi.org/pypi/chematic/{VERSION}/json" else data):
            result = verify.check_pypi(VERSION)
        self.assertFalse(result["ok"])
        self.assertIn("duplicate", result["layout_error"])

    def test_pypi_rejects_hash_and_version_mismatch(self):
        meta, data = sample_distributions()
        meta["urls"][0]["digests"] = {"sha256": "0" * 64}
        with patch.object(verify, "fetch", side_effect=lambda url: json.dumps(meta).encode() if url == f"https://pypi.org/pypi/chematic/{VERSION}/json" else data):
            self.assertFalse(verify.check_pypi(VERSION)["ok"])
            meta["urls"][0]["digests"]["sha256"] = hashlib.sha256(data).hexdigest()
            meta["info"]["version"] = "1.3.9"
            self.assertFalse(verify.check_pypi(VERSION)["ok"])

    def test_both_npm_names_are_verified(self):
        tarball = b"npm artifact"
        integrity = "sha512-" + base64.b64encode(hashlib.sha512(tarball).digest()).decode()
        package = "@kent-tokyo/chematic-lite"
        meta = {"name": package, "version": VERSION, "gitHead": COMMIT,
                "dist": {"tarball": "https://example.invalid/pkg.tgz", "integrity": integrity}}
        def fetch(url):
            return tarball if url.endswith("pkg.tgz") else json.dumps(meta).encode()
        with patch.object(verify, "fetch", side_effect=fetch):
            self.assertTrue(verify.check_npm(VERSION, COMMIT, package)["ok"])
            self.assertFalse(verify.check_npm(VERSION, COMMIT)["ok"])
            meta["dist"]["integrity"] = "sha512-bad"
            self.assertFalse(verify.check_npm(VERSION, COMMIT, package)["ok"])

    def test_release_must_be_public_and_tag_resolve_to_expected_commit(self):
        release = {"tag_name": "v1.3.10", "draft": False, "prerelease": False, "published_at": "2026-12-19T09:13:19Z"}
        commit = {"sha": COMMIT}
        with patch.object(verify, "fetch", side_effect=lambda url: json.dumps(release if "/releases/" in url else commit).encode()):
            self.assertTrue(verify.check_github_release(VERSION, COMMIT)["ok"])
            release["draft"] = True
            self.assertFalse(verify.check_github_release(VERSION, COMMIT)["ok"])
            release["draft"] = False
            commit["sha"] = "b" * 40
            self.assertFalse(verify.check_github_release(VERSION, COMMIT)["ok"])

    def test_empty_crate_list_and_channel_errors_fail_closed(self):
        with patch.object(verify, "publishable_crates", return_value=[]):
            self.assertFalse(verify.check_crates(VERSION, COMMIT)["ok"])
        self.assertEqual(verify.observe(lambda: (_ for _ in ()).throw(OSError("unavailable")))["ok"], False)


if __name__ == "__main__":
    unittest.main()
