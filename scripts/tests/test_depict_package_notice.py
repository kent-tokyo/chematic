"""Check the CoordGen license that a chematic-depict package user receives."""

import hashlib
import subprocess
import tarfile
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
# SHA-256 of LICENSE in schrodinger/coordgenlibs at d20e735d96480385b2e257522288004038a08cc9.
COORDGEN_LICENSE_SHA256 = "b123b11566a0194a1a6bd8eeaaa9acd47cd6846e3df17ecba572a43a0665ba28"


class DepictPackageTest(unittest.TestCase):
    def test_coordgen_license_in_archive(self):
        with tempfile.TemporaryDirectory() as target:
            # The notice can be checked before this version's workspace dependencies are published.
            subprocess.run(
                ["cargo", "package", "-p", "chematic-depict", "--allow-dirty", "--no-verify",
                 "--exclude-lockfile", "--target-dir", target],
                cwd=ROOT, check=True,
            )
            package, = (Path(target) / "package").glob("chematic-depict-*.crate")
            with tarfile.open(package, "r:gz") as archive:
                path = f"{package.stem}/THIRD_PARTY_NOTICES.md"
                self.assertIn(path, archive.getnames())
                notice = archive.extractfile(path).read().replace(b"\r\n", b"\n")

        self.assertIn(b"adamantane", notice)
        blocks = notice.split(b"```\n")[1::2]
        self.assertIn(COORDGEN_LICENSE_SHA256, [hashlib.sha256(block).hexdigest() for block in blocks],
                      "the package must contain the full CoordGen BSD 3-Clause license")
