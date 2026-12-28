import pytest

import chematic


def test_versions_tell_changed_fingerprints_apart():
    assert chematic.fingerprint_version("ecfp4") == 0x0001_0309
    for name in ("ecfp4_chiral", "mhfp", "layered_fp", "erg"):
        assert chematic.fingerprint_version(name) == 0x0001_0310
    with pytest.raises(ValueError):
        chematic.fingerprint_version("unknown")
